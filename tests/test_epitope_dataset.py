"""File and CLI regression coverage for evidence-preserving inputs."""
from dataclasses import replace
import json
from itertools import product

import pandas as pd
import pytest
from topiary import TopiaryResult, combine_sources

from vaxrank.cli.entry_point import run_cli
from vaxrank.candidate_epitope import CandidateEpitope
from vaxrank.epitope_config import EpitopeConfig
from vaxrank.epitope_dataset import EpitopeDataset, ANTIGEN_COLUMN
from vaxrank.epitope_dsl import attach_per_allele_scores
from vaxrank.epitope_io import load_predictions, save_predictions
from vaxrank.external_input import ExternalConstructOptions
from vaxrank.external_rescoring import prepare_reports
from vaxrank.native_serialization import to_native_json
from vaxrank.vaccine_antigen import (
    AminoAcidInterval, TargetableMask, TumorSpecificityAttestation, VaccineAntigen,
)

ALLELE = 'HLA-A*02:01'


def evidence(**columns):
    return TopiaryResult(pd.DataFrame({
        'peptide': ['SIINFEKL', 'GILGFVFTL'], 'allele': [ALLELE] * 2,
        'kind': ['pMHC_affinity'] * 2, 'value': [50., 500.],
        'prediction_method_name': ['model'] * 2, 'predictor_version': ['01'] * 2,
        'score': [None, 0.], 'n_flank': [None, ''], 'c_flank': ['', None],
        'prediction_id': ['original-one', 'original-two'],
        'details': [{'count': 0, 'known': False}, {'names': ['001', 'NA']}],
        'new_feature': [1., 100.], **columns,
    }), extra={'producer': {'run': '001', 'parameters': [False, None, 0]}})


def forbidden(*args, **kwargs):
    raise AssertionError('Original-only input must not instantiate a predictor')


def test_window_alternatives_shared_across_assembly_and_cta_replay(tmp_path):
    from topiary import read_tsv

    dataset = EpitopeDataset.from_topiary(evidence(), sample_name='patient')
    sequence = 'SIINFEKL' * 32
    alternatives = [
        dict(sequence='SIINFEKL', parent_window=dict(sequence=sequence, start=i, end=i + 8),
             source=dict(gene_id=gene, source_metadata=[['catalog', 'source-' + gene]]),
             selected=i == 0 and gene == 'A', input_order=index, target_score=0.0)
        for index, (i, gene) in enumerate(product(range(0, len(sequence), 8), ('A', 'B')))]
    regions = [dict(window_selection=dict(alternatives=alternatives), name=str(i)) for i in range(6)]
    products = [dict(components=region) for region in regions]
    graph = dict(inputs=[dict(candidates=regions)])
    saved = dict(products=to_native_json(products), source_graph=to_native_json(graph))
    audit = dict(selected_regions=regions, products=dict(peptide=products))
    dataset.selection.update(construct_assembly=dict(peptide=saved),
                             cta_product_audit=dict(payload=to_native_json(audit)))
    path = tmp_path / 'windows.parquet'
    dataset.save(path)
    assert path.stat().st_size < len(json.dumps(dataset.selection)) // 4
    assert EpitopeDataset.load(path).selection == dataset.selection

    tsv_path = tmp_path / 'windows.tsv'
    dataset.save(tsv_path)
    assert tsv_path.stat().st_size < len(json.dumps(dataset.selection)) // 4
    assert EpitopeDataset.load(tsv_path).selection == dataset.selection
    table = read_tsv(tsv_path)
    from vaxrank.text_io import DATASET_METADATA_V2
    assert DATASET_METADATA_V2 in table.extra
    # Corrupting the v2 compressed payload must fail loudly.
    table.extra[DATASET_METADATA_V2] = 'zstd-msgpack:not-valid-base64!!!'
    table.to_tsv(tsv_path)
    with pytest.raises(ValueError):
        EpitopeDataset.load(tsv_path)

    # Legacy v1 shared_window_evidence archives still verify checksums and load cleanly.
    from vaxrank.native_serialization import WindowAuditArchive
    v1_archive = WindowAuditArchive()
    v1_selection = {
        'construct_assembly': {
            'peptide': {'products': v1_archive.transform_json(to_native_json(products))},
        },
    }
    v1_path = tmp_path / 'legacy_v1_windows.tsv'
    v1_table = TopiaryResult(dataset.result.df.copy())
    v1_table.extra['vaxrank_epitope_dataset'] = {
        'schema': 'vaxrank.epitope_dataset.v1',
        'epitopes': [to_native_json(e) for e in dataset.epitopes],
        'selection': v1_selection,
        WindowAuditArchive.table: dict(v1_archive.records),
    }
    v1_table.to_tsv(v1_path)
    assert EpitopeDataset.load(v1_path).selection == {
        'construct_assembly': {'peptide': {'products': to_native_json(products)}},
    }
    key = next(k for k, v in v1_archive.records.items() if v == sequence)
    v1_table.extra['vaxrank_epitope_dataset'][WindowAuditArchive.table][key] = 'altered'
    v1_table.to_tsv(v1_path)
    with pytest.raises(ValueError, match='window evidence checksum'):
        EpitopeDataset.load(v1_path)
    del v1_table.extra['vaxrank_epitope_dataset'][WindowAuditArchive.table][key]
    v1_table.to_tsv(v1_path)
    with pytest.raises(ValueError, match='Missing or invalid native window evidence'):
        EpitopeDataset.load(v1_path)
    del v1_table.extra['vaxrank_epitope_dataset'][WindowAuditArchive.table]
    v1_table.extra['vaxrank_epitope_dataset']['selection'] = dataset.selection
    v1_table.to_tsv(v1_path)
    assert EpitopeDataset.load(v1_path).selection == dataset.selection


@pytest.mark.parametrize('suffix', ['parquet', 'csv', 'tsv', 'tsv.gz', 'legacy.tsv.gz'])
def test_typed_evidence_and_config_roundtrip(suffix, tmp_path):
    dataset = EpitopeDataset.from_topiary(evidence(), sample_name='patient')
    dataset.config = EpitopeConfig(score_expr='new_feature / affinity.value', min_epitope_score=0)
    dataset.epitopes = tuple(attach_per_allele_scores(
        dataset.epitopes, dataset.config, topiary_df=dataset.scoring_frame()))
    path = tmp_path / ('native.' + suffix)
    if suffix == 'legacy.tsv.gz':
        old = tmp_path / 'native.csv.gz'
        dataset.save(old)
        old.rename(path)
    else:
        dataset.save(path)
    if suffix == 'tsv.gz':
        from vaxrank.text_io import open_text_auto
        with open_text_auto(path) as stream:
            assert '\t' in next(line for line in stream if not line.startswith('#'))
    loaded = EpitopeDataset.load(path)
    before = dataset.result.df.astype(object)
    after = loaded.result.df[before.columns].astype(object)
    # Pandas versions choose different null sentinels for table strings.
    # Compare their meaning, retaining the distinction from '' and zero.
    pd.testing.assert_frame_equal(
        after.where(after.notna(), None), before.where(before.notna(), None))
    assert loaded.result.extra == dataset.result.extra
    assert loaded.config == dataset.config
    assert [to_native_json(e) for e in loaded.epitopes] == [to_native_json(e) for e in dataset.epitopes]
    assert loaded.result.df.prediction_id.tolist() == ['original-one', 'original-two']
    assert loaded.scoring_frame().prediction_id.tolist() == loaded.result.df.source_observation_id.tolist()
    rescored = attach_per_allele_scores(loaded.epitopes, loaded.config, topiary_df=loaded.scoring_frame())
    assert [e.per_allele_scores for e in rescored] == [e.per_allele_scores for e in dataset.epitopes]
    assert load_predictions(path) == list(loaded.epitopes)


@pytest.mark.parametrize('missing', [float('nan'), pd.NA])
def test_missing_flanks_become_native_nulls_without_losing_empty_strings(missing, tmp_path):
    source = evidence(n_flank=[missing, ''], c_flank=['', missing],
                      wt_peptide=['SIINFEKA', 'GILGFVFTA'], wt_value=[1000., 2000.],
                      wt_n_flank=[missing, ''], wt_c_flank=['', missing])
    dataset = EpitopeDataset.from_topiary(source, sample_name='patient')
    for candidate, expected in zip(dataset.epitopes, [(None, ''), ('', None)]):
        for peptide in (candidate, candidate.wt):
            assert (peptide.n_flank, peptide.c_flank) == expected
            assert [(p.n_flank, p.c_flank) for p in peptide.predictions_flat()] == [expected]
    path = tmp_path / 'native.tsv'
    dataset.save(path)
    assert load_predictions(path) == list(dataset.epitopes)


@pytest.mark.parametrize("suffix", ["csv", "csv.gz", "tsv.gz"])
def test_simple_table_and_native_cli_reload(tmp_path, monkeypatch, suffix):
    import mhctools.cli
    import vaxrank.cli.entry_point
    monkeypatch.setattr(mhctools.cli, 'predictors_from_args', forbidden)
    monkeypatch.setattr(vaxrank.cli.entry_point, 'annotate_predictions_with_processing', forbidden)
    source = tmp_path / 'table.tsv'
    evidence().to_tsv(source)
    native = tmp_path / f'native.{suffix}'
    first_report = tmp_path / f'first.{suffix}'
    run_cli(['--external-input', str(source), '--output-epitopes', str(native),
             '--output-neoepitope-report', str(first_report),
             '--config-value', 'epitopes.score_expr=new_feature / affinity.value'])
    second_report = tmp_path / 'second.csv'
    run_cli(['--external-input', str(native), '--output-neoepitope-report', str(second_report)])
    if suffix.endswith(".gz"):
        for path in (native, first_report):
            assert path.read_bytes().startswith(b"\x1f\x8b")
    first = pd.read_csv(first_report, sep="\t" if suffix == "tsv.gz" else ",")
    second = pd.read_csv(second_report)
    assert first.vaxrank_score.tolist() == second.vaxrank_score.tolist() == [0.2, 0.02]
    assert first['Construction limitation'].str.contains('missing antigen').all()
    assert len(load_predictions(native)) == 2


def test_legacy_native_payload_uses_shared_cli(tmp_path):
    candidates = EpitopeDataset.from_topiary(evidence(), sample_name='patient').epitopes
    candidates = tuple(replace(e, prediction_id='') for e in candidates)
    source = tmp_path / 'legacy.tsv'
    save_predictions(candidates, source)
    output = tmp_path / 'report.csv'
    run_cli(['--external-input', str(source), '--output-neoepitope-report', str(output),
             '--no-processing-aware-annotation'])
    assert len(pd.read_csv(output)) == 2


@pytest.mark.parametrize('with_predictions', [False, True])
@pytest.mark.parametrize('enriched', [False, True])
def test_native_candidates_without_predictions_survive_reload(
        with_predictions, enriched, tmp_path, monkeypatch):
    import mhctools.cli
    import vaxrank.cli.entry_point
    monkeypatch.setattr(mhctools.cli, 'predictors_from_args', forbidden)
    monkeypatch.setattr(vaxrank.cli.entry_point, 'annotate_predictions_with_processing', forbidden)
    unpredicted = CandidateEpitope(sequence='AAAAAAAA', prediction_id='payload-only')
    candidates = [unpredicted]
    if with_predictions:
        candidates.extend(EpitopeDataset.from_topiary(
            evidence(), sample_name='patient').epitopes)
    source = tmp_path / 'input.tsv'
    if enriched:
        EpitopeDataset.from_predictions(candidates).save(source)
    else:
        save_predictions(candidates, source)
    native = tmp_path / 'output.tsv'
    run_cli(['--external-input', str(source), '--output-epitopes', str(native)])
    loaded = EpitopeDataset.load(native)
    assert len(loaded.epitopes) == len(candidates)
    assert replace(loaded.epitopes[0], input_provenance=None) == unpredicted
    assert len(loaded.result.df) == (2 if with_predictions else 0)
    again = tmp_path / 'again.tsv'
    run_cli(['--external-input', str(native), '--output-epitopes', str(again)])
    assert load_predictions(again) == list(loaded.epitopes)


@pytest.mark.parametrize('kind', ['mutation', 'fusion', 'splice', 'CTA', 'ERV', 'viral'])
def test_explicit_antigens_survive_file_reload_and_build(kind, tmp_path):
    from .common import with_source_evidence
    from vaxrank.epitope_dataset import dataset_ranking_result
    from vaxrank.peptide import PeptideConstructConfig, assemble_peptide_constructs
    from vaxrank.mrna import RNAConstructConfig, assemble_mrna_constructs
    antigens = [VaccineAntigen(
        kind=kind, amino_acids=peptide,
        targetable_mask=TargetableMask((AminoAcidInterval(0, len(peptide)),)),
        tumor_specificity=TumorSpecificityAttestation(
            status='admitted', evidence_kind='synthetic_fixture',
            evidence_source='test_epitope_dataset', patient_specific=True,
            rationale_code='test_only'), source_identifier=peptide)
        for peptide in ('SIINFEKL', 'GILGFVFTL')]
    antigens = [with_source_evidence(a) for a in antigens]
    source = tmp_path / 'source.tsv'
    evidence(**{ANTIGEN_COLUMN: [to_native_json(a) for a in antigens]}).to_tsv(source)
    reports, frame, _ = prepare_reports([('topiary', source)],
        EpitopeConfig(score_expr='new_feature / affinity.value'))
    result = dataset_ranking_result(reports[0], reports[0].epitopes,
                                    options=ExternalConstructOptions())
    assert len(result.ranked) == 2
    assert result.ranked[0][1][0].target_epitope_score == pytest.approx(.2)
    native = tmp_path / 'native.tsv'
    frame.attrs['epitope_dataset'].save(native)
    reloaded, _, _ = prepare_reports([('epitopes', native)])
    again = dataset_ranking_result(reloaded[0], reloaded[0].epitopes,
                                   options=ExternalConstructOptions())
    assert [(source, p[0].target_epitope_score) for source, p in again.ranked] == [
        (source, p[0].target_epitope_score) for source, p in result.ranked]
    assembled = []
    for ranked in (result.ranked, again.ranked):
        peptides = assemble_peptide_constructs(ranked, options=PeptideConstructConfig(
            mode='minimal_epitope', min_antigen_length_aa=8))
        mrna = assemble_mrna_constructs(ranked, options=RNAConstructConfig(
            antigen_content='minimal_epitope', signal_peptide=None, include_mitd=False,
            optimize_linkers=False), host_taxon_id=9606)
        assert sorted(p.sequence for p in peptides) == sorted(a.amino_acids for a in antigens)
        assert all(any(a.amino_acids in r.cds_aa for r in mrna) for a in antigens)
        assert sorted(p.antigen_names[0] for p in peptides) == sorted(
            f'unknown_{kind}_{a.source_identifier}_epitope' for a in antigens)
        assembled.append(([p.sequence for p in peptides], [r.full_nt for r in mrna]))
    assert assembled[0] == assembled[1]
    ascii_report = tmp_path / 'report.txt'
    html_report = tmp_path / 'report.html'
    run_cli(['--external-input', str(native), '--output-ascii-report', str(ascii_report),
             '--output-html-report', str(html_report), '--report-candidate-details'])
    for report_path in (ascii_report, html_report):
        text = report_path.read_text()
        assert 'Antigen source' in text
        assert 'Recorded source identities' in text
        assert 'Source outcomes' in text
        assert 'Experimental antigen design' in text
        assert all(a.source_identifier in text for a in antigens)


def test_combined_sources_retain_all_observations_and_reject_missing_scope(tmp_path):
    first = tmp_path / 'a.tsv'
    second = tmp_path / 'b.tsv'
    evidence().to_tsv(first)
    evidence(new_feature=[5., 10.]).to_tsv(second)
    with pytest.raises(ValueError, match='requires declared'):
        prepare_reports([('topiary', first), ('topiary', second)])
    combined = combine_sources({'one': evidence(), 'two': evidence()}, sample_name='patient')
    dataset = EpitopeDataset.from_topiary(combined)
    assert len(dataset.epitopes) == 4
    assert len(dataset.result.df) == 4


def test_legacy_native_keeps_saved_custom_scores(tmp_path):
    candidates = EpitopeDataset.from_topiary(evidence(), sample_name='patient').epitopes
    candidates = tuple(replace(e, per_allele_scores={ALLELE: 123.}) for e in candidates)
    source = tmp_path / 'old.tsv'
    save_predictions(candidates, source)
    _, frame, loaded = prepare_reports([('epitopes', source)])
    assert [e.per_allele_scores for e in loaded] == [{ALLELE: 123.}] * 2
    native = tmp_path / 'new.tsv'
    frame.attrs['epitope_dataset'].save(native)
    _, _, again = prepare_reports([('epitopes', native)])
    assert [e.per_allele_scores for e in again] == [e.per_allele_scores for e in loaded]


def test_source_local_model_choices_survive_combined_reload(tmp_path):
    scope = dict(patient_id='patient', reference_assembly='GRCh38', mhc_alleles=[ALLELE])
    inputs = []
    for method, values in [('mhcflurry', [20., 40.]), ('netmhcpan', [200., 400.])]:
        path = tmp_path / (method + '.tsv')
        evidence(prediction_method_name=[method] * 2, value=values).to_tsv(path)
        inputs.append(('topiary', path))
    _, frame, before = prepare_reports(inputs, scopes=[scope, scope])
    dataset = frame.attrs['epitope_dataset']
    assert dataset.result.df.prediction_id.tolist() == ['original-one', 'original-two'] * 2
    path = tmp_path / 'combined.tsv'
    dataset.save(path)
    _, _, after = prepare_reports([('epitopes', path)])
    assert [e.per_allele_scores for e in after] == [e.per_allele_scores for e in before]
    assert len(after) == 4


def test_native_patient_conflict_is_rejected_before_scoring(tmp_path, monkeypatch):
    source = tmp_path / 'input.tsv'
    evidence().to_tsv(source)
    scope = dict(patient_id='patient', reference_assembly='GRCh38', mhc_alleles=[ALLELE])
    _, frame, _ = prepare_reports([('topiary', source)], scopes=[scope])
    native = tmp_path / 'native.tsv'
    frame.attrs['epitope_dataset'].save(native)
    import vaxrank.external_rescoring as module
    monkeypatch.setattr(module, 'attach_per_allele_scores', forbidden)
    with pytest.raises(ValueError, match='conflicting patient_id'):
        prepare_reports([('epitopes', native)], scopes=[{**scope, 'patient_id': 'another'}])


def test_normalized_wildtype_predictions_keep_their_own_provenance(tmp_path):
    dataset = EpitopeDataset.from_topiary(evidence(
        wt_peptide=['SIINFEKA', 'GILGFVFTA'], wt_value=[1000., 2000.],
        wt_score=[None, 0.], wt_prediction_method_name=['wt-model'] * 2,
        wt_predictor_version=['02'] * 2), sample_name='patient')
    path = tmp_path / 'native.tsv'
    dataset.save(path)
    wt = load_predictions(path)[0].wt
    assert wt.sequence == 'SIINFEKA'
    assert wt.predictions_flat()[0].predictor_name == 'wt-model'
    assert wt.predictions_flat()[0].predictor_version == '02'
    assert wt.predictions_flat()[0].score is None


def test_repeated_discoveries_select_once_without_summing_support(tmp_path):
    from types import SimpleNamespace
    from vaxrank.external_input import load_ranked_run
    from vaxrank.peptide import PeptideConstructConfig, assemble_peptide_constructs
    from vaxrank.mrna import RNAConstructConfig, assemble_mrna_constructs
    from .input_scope_helpers import write_input_manifest
    antigen = VaccineAntigen(
        kind='fusion', amino_acids='SIINFEKL',
        targetable_mask=TargetableMask((AminoAcidInterval(0, 8),)),
        tumor_specificity=TumorSpecificityAttestation(
            status='admitted', evidence_kind='synthetic_fixture',
            evidence_source='test_epitope_dataset', patient_specific=True,
            rationale_code='test_only'), source_identifier='fusion')
    paths = []
    for i, value in enumerate([50., 100.]):
        result = evidence(**{ANTIGEN_COLUMN: [to_native_json(antigen), None]})
        result.df = result.df.iloc[:1].copy()
        result.df['value'] = value
        result.df['n_rna_alt'] = 3
        path = tmp_path / f'input-{i}.tsv'
        result.to_tsv(path)
        paths.append(('topiary', str(path)))
    args = SimpleNamespace(input_manifest=write_input_manifest(tmp_path / 'inputs.json', paths),
                           duplicate_candidates='best')
    run = load_ranked_run(args)
    ranked, frame, candidates = run.ranked, run.report_df, run.predictions
    assert len(candidates) == 2
    assert len(ranked) == 1
    assert ranked[0][1][0].target_epitope_score == max(e.epitope_score for e in candidates)
    assert frame.attrs['epitope_dataset'].result.df.n_rna_alt.tolist() == [3, 3]
    assert len(frame.attrs['epitope_dataset'].selection['representatives']) == 1
    assert assemble_peptide_constructs(ranked, options=PeptideConstructConfig(
        mode='minimal_epitope', min_antigen_length_aa=8))
    assert assemble_mrna_constructs(ranked, options=RNAConstructConfig(
        antigen_content='minimal_epitope', signal_peptide=None, include_mitd=False,
        optimize_linkers=False), host_taxon_id=9606)
    native = tmp_path / 'native.parquet'
    frame.attrs['epitope_dataset'].save(native)
    again = load_ranked_run(SimpleNamespace(external_input=[str(native)]))
    assert len(again.ranked) == 1
    assert again.ranked[0][1][0].target_epitope_score == ranked[0][1][0].target_epitope_score


def test_original_allele_spelling_is_preserved_with_canonical_consumer_identity():
    dataset = EpitopeDataset.from_topiary(evidence(allele=['A0201', ALLELE]), sample_name='patient')
    assert dataset.result.df.allele.tolist() == ['A0201', ALLELE]
    assert dataset.scoring_frame().allele.tolist() == [ALLELE, ALLELE]
    assert all(e.patient_alleles == (ALLELE,) for e in dataset.epitopes)


def test_rna_only_rows_and_string_filters_survive_reload(tmp_path):
    combined = combine_sources({
        'predictions': evidence(status=['keep', 'drop']),
        'rna': pd.DataFrame({'protein_sequence': ['MAAASIINFEKL'], 'n_rna_alt': [0]})
    }, sample_name='patient')
    source = tmp_path / 'combined.tsv'
    combined.to_tsv(source)
    cfg = EpitopeConfig(filter_expr="status == 'keep'", score_expr='1 / affinity.value')
    _, frame, candidates = prepare_reports([('topiary', source)], cfg)
    assert [bool(e.per_allele_scores) for e in candidates] == [True, False]
    native = tmp_path / 'native.tsv'
    frame.attrs['epitope_dataset'].save(native)
    _, reloaded_frame, reloaded = prepare_reports([('epitopes', native)])
    assert [e.per_allele_scores for e in reloaded] == [e.per_allele_scores for e in candidates]
    assert len(reloaded_frame.attrs['epitope_dataset'].result.df) == 3


def test_topiary_additive_rescoring_retains_original_values_and_changes_only_chosen_policy(tmp_path):
    from topiary import rescore_candidates

    class Model:
        alleles = [ALLELE]
        uses_flanking_sequences = False
        calls = 0

        def kind_support(self):
            return {'pMHC_affinity': {'mhc_dependence': 'single_allele'}}

        def predict_dataframe(self, peptides, **kwargs):
            self.calls += 1
            return pd.DataFrame([
                dict(peptide=p, allele=ALLELE, kind='pMHC_affinity',
                     value=800. if p == 'SIINFEKL' else 10., score=.5,
                     prediction_method_name='testmodel', predictor_version='2') for p in peptides])

    model = Model()
    original = combine_sources({'original': evidence()}, sample_name='patient')
    result = rescore_candidates(original, model, prefix='new', use_flanks=False)
    calls = model.calls
    path = tmp_path / 'rescored.tsv'
    result.to_tsv(path)
    _, frame, candidates = prepare_reports([('topiary', path)], EpitopeConfig(score_expr='1 / affinity.value'))
    native = tmp_path / 'native.tsv'
    frame.attrs['epitope_dataset'].save(native)
    _, _, fresh = prepare_reports([('epitopes', native)], EpitopeConfig(
        score_expr='1 / new__testmodel__pMHC_affinity__value'))
    assert max(candidates, key=lambda e: e.epitope_score).sequence == 'SIINFEKL'
    assert max(fresh, key=lambda e: e.epitope_score).sequence == 'GILGFVFTL'
    assert frame.attrs['epitope_dataset'].result.df.value.tolist() == [50., 500.]
    assert model.calls == calls


@pytest.mark.parametrize('producer', ['direct', 'cache', 'scan'])
@pytest.mark.parametrize('kind,allele,value', [
    ('pMHC_presentation', ALLELE, None),
    ('antigen_processing', '', None),
    ('pMHC_affinity', ALLELE, 120.0),
])
def test_typed_prediction_producers_survive_native_replay(producer, kind, allele, value, tmp_path):
    """Real score-only producer records must survive admission-table ingestion."""
    from mhctools import Prediction, RandomBindingPredictor
    from topiary import CachedPredictor, TopiaryPredictor, from_predictions

    prediction = Prediction(kind=kind, peptide='SIINFEKLA', allele=allele,
                            value=value, score=0.42, percentile_rank=2.0,
                            predictor_name='test', predictor_version='1',
                            source_sequence_name='query', offset=0)
    frame = from_predictions([prediction])
    if producer == 'cache':
        frame = CachedPredictor(frame).predict_dataframe(['SIINFEKLA'])
    elif producer == 'scan':
        model = RandomBindingPredictor(alleles=[ALLELE], default_peptide_lengths=[9])
        model.predict_proteins_dataframe = lambda sequences: pd.DataFrame([prediction.to_row()])
        frame = TopiaryPredictor(models=model).predict_from_named_sequences({'query': 'SIINFEKLA'})
    dataset = EpitopeDataset.from_topiary(frame, sample_name='patient')
    path = tmp_path / 'native.tsv'
    dataset.save(path)
    for restored in [dataset, EpitopeDataset.load(path)]:
        leaves = [p for e in restored.epitopes for p in e.predictions_flat()]
        assert len(leaves) == 1
        leaf = leaves[0]
        assert (leaf.kind, leaf.value, leaf.score, leaf.percentile_rank) == (kind, value, 0.42, 2.0)
        assert leaf.measurement_context == prediction.measurement_context
        assert (leaf.predictor_name, leaf.predictor_version) == ('test', '1')


@pytest.mark.parametrize("bundle", [False, True])
@pytest.mark.parametrize("write_report", [False, True])
def test_rank_limit_uses_report_order_and_preserves_source_measurements(tmp_path, bundle, write_report):
    source = tmp_path / 'table.tsv'
    evidence().to_tsv(source)
    native = tmp_path / 'subset.tsv.gz'
    report = tmp_path / 'subset.csv.gz'
    outputs = ['--output-dir', str(tmp_path / 'bundle')] if bundle else []
    if write_report:
        outputs += ['--output-neoepitope-report', str(report)]
    run_cli([*outputs, '--external-input', str(source), '--output-epitopes', str(native),
             '--output-epitopes-max-rank', '1',
             '--no-processing-aware-annotation',
             '--config-value', 'epitopes.score_expr=new_feature / affinity.value'])
    if write_report:
        first = pd.read_csv(report)
        assert first['rank'].tolist() == [1]
        assert first.vaxrank_score.tolist() == [0.2]
    else:
        assert not report.exists()
    saved = EpitopeDataset.load(native)
    assert saved.result.df.prediction_id.tolist() == ['original-two']
    assert [e.sequence for e in saved.epitopes] == ['GILGFVFTL']
    assert saved.selection['prediction_subset']
    assert 'construct_assembly' not in saved.selection
    again = tmp_path / 'again.tsv.gz'
    run_cli(['--external-input', str(native), '--output-neoepitope-report', str(again),
             '--no-processing-aware-annotation'])
    assert pd.read_csv(again, sep='\t').vaxrank_score.tolist() == [0.2]


def test_epitope_field_archive_deduplicates_verifies_checksum_and_reads_legacy(tmp_path):
    """Regression for #1331: compact native epitope dicts share repeated fields and stay v1-compatible."""
    from mhctools.pred import MeasurementContext, Prediction
    from topiary import read_tsv
    from vaxrank.allele_evidence import AlleleAttribution
    from vaxrank.input_scope import InputProvenance, InputScope
    from vaxrank.vaccine_antigen import SelfReferenceMatch, SelfReferenceSource

    source_seq = 'M' + ('ACDEFGHIKLMNPQRSTVWY' * 15)
    provenance = InputProvenance(
        input_id='vcf_bam:test-shared-prov',
        source_format='vcf_bam',
        path='/work/coding.vcf.gz; /work/rna.bam',
        content_sha256='a' * 64,
        scope=InputScope(
            patient_id='COLO829',
            reference_assembly='GRCh38',
            mhc_alleles=('HLA-A*01:01', 'HLA-B*08:01'),
        ),
    )
    self_match = SelfReferenceMatch(
        peptide='ACDEFGHI',
        occurs=True,
        antigen_kind='mutation',
        sources=(
            SelfReferenceSource(
                gene_id='ENSG000001',
                transcript_id='ENST000001',
                protein_id='ENSP000001',
                gene_name='TEST1',
                species='homo_sapiens',
                transcript_biotype='protein_coding',
            ),
        ),
    )
    attrs = (
        AlleleAttribution(allele='HLA-A*01:01', source='from_input'),
        AlleleAttribution(allele='HLA-B*08:01', source='from_input'),
    )
    mc_aff = MeasurementContext(estimate_type='ml_predicted', unit='nM', transform='linear')
    mc_proc = MeasurementContext(estimate_type='ml_predicted')
    epitopes = []
    for i in range(60):
        pep = source_seq[i:i + 8]
        preds = (
            Prediction(
                kind='pMHC_affinity',
                score=0.5,
                value=120.0,
                percentile_rank=0.4,
                peptide=pep,
                allele='HLA-A*01:01',
                predictor_name='mhcflurry',
                predictor_version='2.5.45',
                measurement_context=mc_aff,
            ),
            Prediction(
                kind='antigen_processing',
                score=0.2,
                peptide=pep,
                allele='',
                predictor_name='mhcflurry',
                predictor_version='2.5.45',
                measurement_context=mc_proc,
            ),
        )
        epitopes.append(
            CandidateEpitope(
                sequence=pep,
                source_sequence=source_seq,
                offset=i,
                predictions=preds,
                source_class='mutation',
                overlaps_mutation=(i == 20),
                overlaps_targetable=(i == 20),
                occurs_in_reference=True,
                occurs_in_non_CTA_reference=True,
                self_reference_match=self_match,
                patient_alleles=('HLA-A*01:01', 'HLA-B*08:01'),
                prediction_id=f'direct:test:{i}:{pep}',
                input_provenance=provenance,
                per_allele_scores={'HLA-A*01:01': 0.5},
                allele_attributions=attrs,
            )
        )

    dataset = EpitopeDataset.from_predictions(epitopes)
    for ext in ('parquet', 'tsv.gz'):
        path = tmp_path / f'compact.{ext}'
        dataset.save(path)
        loaded = EpitopeDataset.load(path)
        assert len(loaded.epitopes) == len(epitopes)
        assert list(loaded.epitopes) == epitopes
        assert loaded.epitopes[0].input_provenance is loaded.epitopes[-1].input_provenance
        assert loaded.epitopes[0].allele_attributions is loaded.epitopes[-1].allele_attributions

    from vaxrank.dataset_codec import dataset_v2_summary_payload
    from vaxrank.text_io import DATASET_METADATA_V2

    table = read_tsv(tmp_path / 'compact.tsv.gz')
    payload = dataset_v2_summary_payload(table.extra[DATASET_METADATA_V2])
    block = payload['epitopes_v2']
    # Shared provenance, allele_attributions, patient_alleles, and 2 model signatures stored once.
    assert len(block['p']) == 1
    assert len(block['aa']) == 1
    assert len(block['a']) == 1
    assert len(block['m']) == 2

    # Legacy v1 archives (with shared_epitope_fields checksum check AND double-encoded JSON lists)
    # still validate and load cleanly via legacy_epitope_tsv.py.
    v1_table = TopiaryResult(dataset.result.df.copy())
    v1_table.extra['vaxrank_epitope_dataset'] = {
        'schema': 'vaxrank.epitope_dataset.v1',
        'epitopes': [to_native_json(e) for e in epitopes[:3]],
        'shared_epitope_fields': ['tampered'],
        'shared_epitope_fields_sha256': '0' * 64,
    }
    tampered_path = tmp_path / 'tampered_v1.tsv.gz'
    v1_table.to_tsv(tampered_path)
    with pytest.raises(ValueError, match='shared epitope fields checksum'):
        EpitopeDataset.load(tampered_path)

    v1_table.extra['vaxrank_epitope_dataset'].pop('shared_epitope_fields')
    v1_table.extra['vaxrank_epitope_dataset'].pop('shared_epitope_fields_sha256')
    legacy_path = tmp_path / 'legacy_v1.tsv.gz'
    v1_table.to_tsv(legacy_path)
    legacy_loaded = EpitopeDataset.load(legacy_path)
    assert list(legacy_loaded.epitopes) == epitopes[:3]


def test_detect_external_input_format_handles_huge_metadata_comment_line(tmp_path):
    """Regression for #1331: detect_external_input_format does not read multi-MB comment lines."""
    import gzip
    from vaxrank.external_rescoring import detect_external_input_format

    huge = tmp_path / 'huge_header.tsv.gz'
    with gzip.open(huge, 'wt', encoding='utf-8') as fh:
        fh.write('#topiary_version=6.37.0\n')
        fh.write('#vaxrank_epitope_dataset=json:{"schema":"vaxrank.epitope_dataset.v1","pad":"')
        fh.write('x' * 500_000)
        fh.write('"}\n')
        fh.write('peptide\tallele\nSIINFEKL\tHLA-A*02:01\n')
    assert detect_external_input_format(huge) == 'epitopes'

    # Also test a huge non-matching comment followed by a native epitope table header.
    other = tmp_path / 'huge_other_comment.tsv.gz'
    with gzip.open(other, 'wt', encoding='utf-8') as fh:
        fh.write('#custom_blob=' + ('y' * 200_000) + '\n')
        fh.write('allele\tpeptide_sequence\tic50\nHLA-A*02:01\tSIINFEKL\t50.0\n')
    assert detect_external_input_format(other) == 'epitopes'
