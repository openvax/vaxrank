"""Direct prediction is one scoped producer in the shared evidence workflow."""

import pytest
from types import SimpleNamespace
from pyensembl import EnsemblRelease
from varcode import Variant, VariantCollection

from vaxrank.cli.arg_parser import parse_vaxrank_args
from vaxrank.cli.entry_point import run_cli
from vaxrank.epitope_dataset import EpitopeDataset
from vaxrank.external_input import load_ranked_run
from vaxrank.mutant_protein_fragment import MutantProteinFragment
from vaxrank.vaccine_config import VaccineConfig
from .input_scope_helpers import write_input_manifest
from .test_core_logic_config import _make_epitope
from .test_epitope_dataset import evidence, forbidden


def test_direct_and_all_native_sources_share_prediction_design_and_report(direct, tmp_path, monkeypatch):
    from dataclasses import replace
    from .test_antigen_input import inputs as antigen_inputs
    from .test_external_rescoring import ContextPredictor, ALLELES
    native = antigen_inputs.__wrapped__()
    native.scope = replace(native.scope, annotation='ensembl:110')
    source = tmp_path / 'antigens.json'
    native.save(source)
    manifest = write_input_manifest(tmp_path / 'mixed.json', [('antigens', source)],
        patient_id='patient', sample_id='sample', annotation='ensembl:110')
    predictor = ContextPredictor()
    monkeypatch.setattr('mhctools.cli.predictors_from_args', lambda args: [predictor])
    monkeypatch.setattr('vaxrank.antigen_input.self_reference_matches',
        lambda peptides, antigen, genome: {p: antigen.self_reference_match(p, False) for p in peptides})
    saved, report = tmp_path / 'native.tsv', tmp_path / 'report.html'
    run_cli(['--vcf', str(direct[0]), '--bam', str(direct[1]), '--mhc-predictor', 'random',
        '--mhc-alleles', ','.join(ALLELES), '--ensembl-release', '110', '--input-manifest', manifest,
        '--output-epitopes', str(saved), '--output-html-report', str(report),
        '--vaccine-peptide-length', '10', '--no-processing-aware-annotation',
        '--config-text', 'epitopes.score_expr=1.0',
        '--config-text', 'vaccine_peptides.combined_score_expr=target_epitope_score'])
    data = EpitopeDataset.load(saved)
    assert data.mutation_fragments and predictor.calls and len(direct[3]) == 1
    assert {a.kind for a in data.antigens.values()} == {a.kind for a in native.antigens.values()}
    assert {p.source_format for p in data.provenance} == {'vcf_bam', 'antigens'}
    assert 'Antigen biology and targeting' in report.read_text()


@pytest.fixture
def direct(tmp_path, monkeypatch):
    import varcode.cli
    import mhctools.cli
    import vaxrank.cli.entry_point as entry
    variant = Variant('1', 100, 'A', 'T', genome=EnsemblRelease(110))
    fragment = MutantProteinFragment(
        variant=variant, gene_name='DIRECT', amino_acids='AASIINFEKLKK',
        mutant_amino_acid_start_offset=5, mutant_amino_acid_end_offset=6,
        supporting_reference_transcripts=[], n_overlapping_reads=30,
        n_alt_reads=12, n_ref_reads=18, n_alt_reads_supporting_protein_sequence=12,
        n_overlapping_fragments=20, n_alt_fragments=8, n_ref_fragments=12,
        n_alt_fragments_supporting_protein_sequence=8,
        rna_evidence_method='isovar')
    candidates = [_make_epitope('SIINFEKL', 25., source_sequence=fragment.amino_acids, offset=2)]
    vcf, bam = tmp_path / 'direct.vcf', tmp_path / 'direct.bam'
    vcf.write_text('synthetic VCF')
    bam.write_bytes(b'synthetic BAM')
    calls = []
    def predict(args, *, epitope_dataset, epitope_config_override, loaded_variants=None):
        calls.append(epitope_config_override)
        epitope_dataset.add_mutation(fragment, candidates)
        return SimpleNamespace(
            isovar_results=[SimpleNamespace(variant=variant)],
            variant_properties=lambda **kwargs: [{'is_coding_nonsynonymous': True,
                                                  'rna_support': True, 'dna_vaf': None}])
    import vaxrank.direct_input as direct_input
    monkeypatch.setattr(entry, 'run_vaxrank_from_parsed_args', predict)
    monkeypatch.setattr(direct_input, 'run_direct_variants', predict)
    monkeypatch.setattr(varcode.cli, 'variant_collection_from_args',
                        lambda args: VariantCollection([variant]))
    monkeypatch.setattr(mhctools.cli, 'predictors_from_args', forbidden)
    monkeypatch.setattr(entry, 'annotate_predictions_with_processing', forbidden)
    return vcf, bam, fragment, calls


def inputs(tmp_path, direct, **scope):
    vcf, bam, _, _ = direct
    table = tmp_path / 'table.tsv'
    evidence().to_tsv(table)
    manifest = write_input_manifest(tmp_path / 'inputs.json', [('topiary', table)], **scope)
    return ['--vcf', str(vcf), '--bam', str(bam), '--mhc-predictor', 'random',
            '--mhc-alleles', 'HLA-A*02:01', '--ensembl-release', '110',
            '--input-manifest', manifest, '--duplicate-candidates', 'best']


def test_mixed_cli_and_native_reload_keep_original_values_and_direct_context(direct, tmp_path):
    native, reloaded = tmp_path / 'saved.tsv', tmp_path / 'again.tsv'
    config = ['--config-value', 'vaccine_peptides.min_length=8',
              '--config-value', 'vaccine_peptides.preferred_length=12']
    run_cli(inputs(tmp_path, direct) + config + [
        '--output-epitopes', str(native), '--output-json-file', str(tmp_path / 'run.json'),
        '--output-passing-variants-csv', str(tmp_path / 'variants.csv')])
    import json
    assert json.loads((tmp_path / 'run.json').read_text())
    assert 'has_vaccine_peptide' in (tmp_path / 'variants.csv').read_text()
    dataset = EpitopeDataset.load(native)
    assert len(direct[3]) == 1
    assert len(dataset.epitopes) == 3
    assert sorted(dataset.result.df.value) == [25., 50., 500.]
    assert len(dataset.mutation_fragments) == 1
    fragment = next(iter(dataset.mutation_fragments.values()))
    assert fragment.n_rna_alt == 8
    assert fragment.rna_evidence_method == 'isovar'
    assert fragment.sequence_source_version == ''  # Synthetic producer is unknown.
    assert set(dataset.result.df.loc[
        dataset.result.df.input_format == 'vcf_bam', 'sequence_source_version']) == {''}
    assert fragment.variant == direct[2].variant
    assert next(p for p in dataset.provenance if p.source_format == 'vcf_bam').scope.annotation == 'ensembl:110'
    run_cli(['--external-input', str(native), '--output-epitopes', str(reloaded)] + config)
    again = EpitopeDataset.load(reloaded)
    assert [e.per_allele_scores for e in again.epitopes] == [e.per_allele_scores for e in dataset.epitopes]
    assert sorted(again.result.df.value) == [25., 50., 500.]
    assert len(direct[3]) == 1
    args = parse_vaxrank_args(['--external-input', str(reloaded)])
    vc = VaccineConfig(preferred_peptide_length=12, min_peptide_length=8)
    ranked = load_ranked_run(args, vaccine_config=vc).ranked
    assert len(ranked) == 1
    assert ranked[0][1][0].mutant_protein_fragment.n_rna_alt == 8
    assert ranked[0][1][0].amino_acids == fragment.amino_acids


@pytest.mark.parametrize('scope, message', [
    ({'patient_id': None}, 'patient_id'),
    ({'reference_assembly': 'GRCh37'}, 'reference_assembly'),
    ({'annotation': 'ensembl:109'}, 'annotation'),
    ({'mhc_alleles': ['HLA-B*07:02']}, 'alleles outside'),
    ({'mhc_alleles': None}, 'mhc_alleles'),
])
def test_scope_conflicts_precede_direct_prediction(direct, tmp_path, scope, message):
    with pytest.raises(ValueError, match=message):
        run_cli(inputs(tmp_path, direct, **scope) + ['--output-epitopes', str(tmp_path / 'no.tsv')])
    assert direct[3] == []
    assert not (tmp_path / 'no.tsv').exists()


def test_direct_prediction_flags_do_not_rescore_tables(direct, tmp_path):
    with pytest.raises(ValueError, match='--external-policy keep or augment'):
        run_cli(inputs(tmp_path, direct) + ['--external-policy', 'rescore',
                                          '--output-epitopes', str(tmp_path / 'no.tsv')])
    assert direct[3] == []


def test_direct_reports_native_and_exacto_additive_replay_retains_support(direct, tmp_path, monkeypatch):
    import mhctools.cli
    from .test_external_rescoring import ALLELES, INPUTS, ContextPredictor
    from .test_topiary_consumer import exacto_manifest

    argv = inputs(tmp_path, direct)
    table = tmp_path / 'table.tsv'
    native_input = tmp_path / 'native-input.tsv'
    EpitopeDataset.from_topiary(evidence(
        source_sequence_name=['native-a', 'native-b']), sample_name='fixture-patient').save(native_input)
    exacto_manifest(tmp_path / 'inputs.json',
        dict(format='topiary', path=str(table)),
        dict(format='epitopes', path=str(native_input)),
        *[dict(format=fmt, path=path) for fmt, path in INPUTS])
    argv[argv.index('--mhc-alleles') + 1] = ','.join(ALLELES)
    model = ContextPredictor()
    monkeypatch.setattr(mhctools.cli, 'predictors_from_args', lambda args: [model])
    saved = tmp_path / 'mixed.tsv'
    output = tmp_path / 'output'
    run_cli(argv + ['--external-policy', 'augment', '--external-peptide-only',
                   '--external-prediction-prefix', 'comparison',
                   '--output-epitopes', str(saved), '--output-dir', str(output),
                   '--no-processing-aware-annotation'])
    dataset = EpitopeDataset.load(saved)
    assert {p.source_format for p in dataset.provenance} == {
        'vcf_bam', 'topiary', 'epitopes', 'lens', 'pvacseq', 'exacto'}
    assert len(direct[3]) == 1 and model.calls
    assert len(dataset.direct_sources) == 1
    assert next(iter(dataset.mutation_fragments.values())).n_rna_alt == 8
    assert dataset.result.df.loc[dataset.result.df.input_format.eq('vcf_bam'), 'value'].eq(25.).all()
    assert dataset.result.df.comparison__unified__pMHC_affinity__score.notna().any()
    assert dataset.result.extra['candidate_rescoring']['comparison']['features']
    summary = (output / 'run_summary.txt').read_text()
    assert 'Added prediction namespace: comparison' in summary
    assert 'peptide only (flanks excluded)' in summary

    monkeypatch.setattr(mhctools.cli, 'predictors_from_args', forbidden)
    again = tmp_path / 'again.tsv'
    run_cli(['--external-input', str(saved), '--output-epitopes', str(again),
             '--no-processing-aware-annotation'])
    replay = EpitopeDataset.load(again)
    assert len(direct[3]) == 1
    assert next(iter(replay.mutation_fragments.values())).n_rna_alt == 8
    assert [e.prediction_group_key for e in replay.epitopes] == [e.prediction_group_key for e in dataset.epitopes]
    assert [e.per_allele_scores for e in replay.epitopes] == [e.per_allele_scores for e in dataset.epitopes]


@pytest.mark.parametrize('fmt', ['lens', 'pvacseq'])
def test_report_constructs_survive_common_native_export(tmp_path, fmt):
    from vaxrank.external_rescoring import prepare_reports
    from .test_external_rescoring import DATA
    source = DATA / (fmt + '_example.tsv')
    _, frame, _ = prepare_reports([(fmt, source)])
    native = tmp_path / 'saved.tsv'
    frame.attrs['epitope_dataset'].save(native)
    options = VaccineConfig(combined_score_expr='target_epitope_score')
    before = load_ranked_run(parse_vaxrank_args(['--external-input', f'{fmt}={source}']),
                             vaccine_config=options)
    after = load_ranked_run(parse_vaxrank_args(['--external-input', str(native)]),
                            vaccine_config=options)
    assert [(str(v), p[0].amino_acids, p[0].combined_score) for v, p in before.ranked] == [
        (str(v), p[0].amino_acids, p[0].combined_score) for v, p in after.ranked]
    assert before.ranked
    assert before.patient_info.num_somatic_variants == after.patient_info.num_somatic_variants


def test_shared_dsl_changes_duplicate_selection_and_constructs(direct, tmp_path):
    from vaxrank.epitope_dataset import ANTIGEN_COLUMN
    from vaxrank.epitope_config import EpitopeConfig
    from vaxrank.native_serialization import to_native_json
    from vaxrank.vaccine_antigen import (
        AminoAcidInterval, TargetableMask, TumorSpecificityAttestation, VaccineAntigen,
    )
    from vaxrank.peptide import assemble_peptide_constructs, PeptideConstructConfig
    from vaxrank.mrna import assemble_mrna_constructs, RNAConstructConfig
    argv = inputs(tmp_path, direct)
    antigens = [VaccineAntigen(
        kind='viral', amino_acids=sequence,
        targetable_mask=TargetableMask((AminoAcidInterval(0, len(sequence)),)),
        tumor_specificity=TumorSpecificityAttestation(
            status='admitted', evidence_kind='synthetic_fixture', evidence_source=__name__),
        source_identifier='table-' + sequence) for sequence in ('SIINFEKL', 'GILGFVFTL')]
    evidence(**{ANTIGEN_COLUMN: [to_native_json(a) for a in antigens]}).to_tsv(tmp_path / 'table.tsv')
    options = VaccineConfig(preferred_peptide_length=12, min_peptide_length=8,
                            combined_score_expr='target_epitope_score')
    selections = []
    for index, expression in enumerate(('1 / affinity.value', 'affinity.value')):
        args = parse_vaxrank_args(argv)
        # Real run_cli resolves the release before loading inputs.
        args.genome = EnsemblRelease(110)
        run = load_ranked_run(
            args, epitope_config=EpitopeConfig(score_expr=expression, min_epitope_score=0),
            vaccine_config=options)
        ranked, frame, patient = run.ranked, run.report_df, run.patient_info
        native = tmp_path / f'policy-{index}.parquet'
        frame.attrs['epitope_dataset'].save(native)
        reloaded = load_ranked_run(parse_vaxrank_args(['--external-input', str(native)]),
                                   vaccine_config=options)
        assert len(ranked) == len(reloaded.ranked) == 2
        assert patient.num_somatic_variants == reloaded.patient_info.num_somatic_variants
        # Direct + normalized discovery of SIINFEKL yields one credited
        # occurrence, never two doses or summed RNA support.
        selected = frame.loc[frame['Selected observation']]
        assert selected['Mutant peptide sequence'].tolist().count('SIINFEKL') == 1
        for assembly, config in (
            (assemble_peptide_constructs, PeptideConstructConfig(
                mode='minimal_epitope', min_antigen_length_aa=8)),
            (assemble_mrna_constructs, RNAConstructConfig(
                antigen_content='minimal_epitope', optimize_linkers=False, codon_species='h_sapiens')),
        ):
            original = assembly(ranked, options=config)
            again = assembly(reloaded.ranked, options=config)
            assert original and [c.sequence for c in original] == [c.sequence for c in again]
        selections.append([str(source) for source, _ in ranked])
    assert selections[0] != selections[1]
    assert len(direct[3]) == 2


def test_direct_and_both_report_adapters_keep_scope_and_counts(direct, tmp_path):
    from .test_external_rescoring import INPUTS
    argv = inputs(tmp_path, direct)
    write_input_manifest(tmp_path / 'inputs.json', INPUTS,
                         direct={'sample_id': 'direct-tumor', 'library_id': 'rna-1'})
    native = tmp_path / 'all.tsv'
    run_cli(argv + ['--output-epitopes', str(native)])
    dataset = EpitopeDataset.load(native)
    assert {p.source_format for p in dataset.provenance} == {'vcf_bam', 'lens', 'pvacseq'}
    direct_scope = next(p.scope for p in dataset.provenance if p.source_format == 'vcf_bam')
    assert direct_scope.sample_id == 'direct-tumor'
    assert direct_scope.library_id == 'rna-1'
    assert len(dataset.construction_reports) == 2
    assert len(dataset.direct_sources) == 1
    assert next(iter(dataset.mutation_fragments.values())).n_rna_alt == 8
    audit = load_ranked_run(
        parse_vaxrank_args(['--external-input', str(native)])).report_df
    legacy = audit.loc[audit.input_format.isin(['lens', 'pvacseq'])]
    assert not legacy.empty
    assert legacy['Selected observation'].isna().all()


def test_mixed_coverage_uses_declared_genotype():
    from vaxrank.cli.entry_point import resolve_target_alleles
    args = parse_vaxrank_args(['--vcf', 'test.vcf', '--bam', 'test.bam',
                              '--mhc-predictor', 'random', '--mhc-alleles', 'HLA-A*02:01'])
    args._declared_mhc_alleles = ['HLA-A*02:01', 'HLA-B*07:02']
    assert resolve_target_alleles(args) == args._declared_mhc_alleles


def test_native_direct_fragment_preserves_structural_variant(direct):
    from dataclasses import replace
    from varcode import StructuralVariant
    from vaxrank.native_serialization import from_native_json, to_native_json
    variant = StructuralVariant('1', 100, 'DEL', end=200, genome=EnsemblRelease(110))
    fragment = replace(direct[2], variant=variant)
    loaded = from_native_json(to_native_json(fragment), MutantProteinFragment)
    assert isinstance(loaded.variant, StructuralVariant)
    assert loaded.variant == variant
    assert loaded.amino_acids == fragment.amino_acids
    assert loaded.n_rna_alt == 8


def test_mixed_prediction_table_and_fusion_review_keep_source_evidence(direct, tmp_path, monkeypatch):
    """Two direct occurrences share a peptide. The fusion comes from a translated TSV."""
    import json
    from dataclasses import replace

    import pandas as pd
    import pyarrow.parquet as pq
    from mhctools import PeptideInput
    from mhctools.pred import Prediction
    from varcode import StructuralVariant

    from vaxrank.candidate_epitope import Peptide
    from vaxrank.cli import entry_point
    from .test_external_rescoring import ALLELES, ContextPredictor

    vcf, bam, fragment, _ = direct
    original = entry_point.run_vaxrank_from_parsed_args

    def predict(args, *, epitope_dataset, **kwargs):
        result = original(args, epitope_dataset=epitope_dataset, **kwargs)
        first, = epitope_dataset.epitopes
        processing = Prediction(kind='antigen_processing', peptide=first.sequence, allele='',
                                peptide_input=PeptideInput(first.sequence), cache_key='processing-key',
                                score=0.2, predictor_name='test', predictor_version='1')
        epitope_dataset.epitopes = (replace(
            first, predictions=(*first.predictions_flat(), processing),
            comparators={'wt': Peptide(sequence='SIISFEKL')}),)
        sv = StructuralVariant('1', 100, 'DEL', end=200, genome=fragment.variant.genome)
        epitope_dataset.add_mutation(replace(fragment, variant=sv, gene_name='DELETION',
                                             dna_effect_selection={'effect_type': 'Deletion'}), [first])
        return result

    monkeypatch.setattr(entry_point, 'run_vaxrank_from_parsed_args', predict)
    monkeypatch.setattr('mhctools.cli.predictors_from_args', lambda args: [ContextPredictor()])
    monkeypatch.setattr('vaxrank.antigen_input.self_reference_matches',
        lambda peptides, antigen, genome: {p: antigen.self_reference_match(p, False) for p in peptides})
    fusion = tmp_path / 'translated.tsv'
    fusion.write_text(
        'gene1\tgene2\tpeptide_sequence\tjunction_position\tjunction_reads\tspanning_fragments\t'
        'caller\tdna_reconciliation_status\tspecimen_id\tsequence_provenance\n'
        'TMPRSS2\tERG\tQWERTYIPASDFGHKLMNVCAFWQERTYI\t14\t18\t0\tpbfusion\tRNA_ONLY\tS1\tcaller\n')
    manifest = write_input_manifest(tmp_path / 'mixed.json', [('fusions', fusion)],
        annotation='ensembl:110', direct={'timepoint': 'baseline', 'library_id': 'rna-1'})
    native = tmp_path / 'native.parquet'
    dossier = tmp_path / 'dossier.json'
    run_cli(['--vcf', str(vcf), '--bam', str(bam), '--mhc-predictor', 'random',
             '--mhc-alleles', ','.join(ALLELES), '--ensembl-release', '110', '--input-manifest', manifest,
             '--output-epitopes', str(native), '--output-tumor-board-report', str(dossier),
             '--vaccine-peptide-length', '10', '--no-processing-aware-annotation',
             '--config-text', 'epitopes.score_expr=1.0',
             '--config-text', 'vaccine_peptides.combined_score_expr=target_epitope_score'])
    dataset = EpitopeDataset.load(native)
    cached, = [p for e in dataset.epitopes for p in e.predictions_flat() if p.cache_key]
    assert cached.peptide_input == PeptideInput('SIINFEKL') and cached.cache_key == 'processing-key'
    tsv = tmp_path / 'saved.tsv'
    dataset.save(tsv)
    for frame in (pq.read_table(native).to_pandas(), EpitopeDataset.load(tsv).result.df):
        small = frame[frame.gene_name == 'DIRECT']
        deletion = frame[frame.gene_name == 'DELETION']
        joined = frame[frame.gene_name == 'TMPRSS2--ERG']
        assert len(small) == 2 and len(deletion) == 1 and len(joined) > 0
        assert set(small.source_type) == {'variant:rna_assembled'}
        assert set(small.variant) == {fragment.variant.short_description}
        assert set(small.wt_peptide) == {'SIISFEKL'}
        assert small.contains_mutant_residues.all()
        assert set(small.input_timepoint) == {'baseline'} and set(small.input_library_id) == {'rna-1'}
        allele, = small.loc[small.kind == 'antigen_processing', 'allele']
        assert pd.isna(allele) or allele == ''
        assert small.loc[small.kind == 'antigen_processing', 'cache_key'].item() == 'processing-key'
        assert small.loc[small.kind == 'pMHC_affinity', 'cache_key'].isna().all()
        assert set(deletion.source_type) == {'variant:sv_rna_assembled'}
        assert set(deletion.effect_type) == {'Deletion'}
        assert deletion.wt_peptide.isna().all()
        assert set(joined.source_type) == {'fusion'} and joined.source_identifier.notna().all()
        assert joined.contains_mutant_residues.isna().all()
        assert joined.input_timepoint.isna().all() and joined.input_library_id.isna().all()
    replay = tmp_path / 'replay.json'
    run_cli(['--external-input', str(native), '--output-tumor-board-report', str(replay)])
    for report in (dossier, replay):
        record, = [r for r in json.loads(report.read_text())['candidates'] if r['source_kind'] == 'fusion']
        evidence = record['transcriptomic_integrity']
        assert evidence['junction_reads'] == 18 and evidence['spanning_fragments'] == 0
        assert evidence['n_rna_alt_reads'] is None and record['expression_score'] is None
        assert evidence['fusion_caller'] == 'pbfusion'
        assert evidence['sequence_provenance'] == 'caller' and evidence['specimen_id'] == 'S1'
        assert record['genomic_telemetry']['dna_reconciliation_status'] == 'RNA_ONLY'
        assert record['default_recommendation'] == 'Review'
        assert 'rna_only_fusion' in {f['flag'] for f in record['review_flags']}


def test_b16_mixed_cli_assembly_and_reload(tmp_path, mouse_genome, monkeypatch):
    """Exercise real VCF/BAM reconstruction and random-model prediction."""
    import numpy as np
    from .testing_helpers import data_path
    from vaxrank.peptide import assemble_peptide_constructs, PeptideConstructConfig
    from vaxrank.mrna import assemble_mrna_constructs, RNAConstructConfig
    table = tmp_path / 'mouse-table.tsv'
    evidence(allele=['H2-Kb', 'H2-Kb']).to_tsv(table)
    manifest = write_input_manifest(
        tmp_path / 'mouse-inputs.json', [('topiary', table)],
        reference_assembly=mouse_genome.reference_name, mhc_alleles=['H2-Kb', 'H2-Db'])
    native = tmp_path / 'mixed.tsv'
    common = ['--vaccine-peptide-length', '15', '--no-processing-aware-annotation',
              '--config-text', 'epitopes.score_expr=1 / affinity.value',
              '--min-epitope-score', '0']
    run_cli(['--vcf', data_path('b16.f10/b16.vcf'),
             '--bam', data_path('b16.f10/b16.combined.bam'),
             '--mhc-predictor', 'random', '--mhc-alleles', 'H2-Kb,H2-Db',
             '--peptide-lengths', '8', '--padding-around-mutation', '0',
             '--input-manifest', manifest, '--output-epitopes', str(native)] + common)
    import mhctools.cli
    monkeypatch.setattr(mhctools.cli, 'predictors_from_args', forbidden)
    reloaded = tmp_path / 'again.tsv'
    run_cli(['--external-input', str(native), '--output-epitopes', str(reloaded)] + common)
    before, after = EpitopeDataset.load(native), EpitopeDataset.load(reloaded)
    assert len(before.epitopes) > 2
    assert len(before.direct_sources) == 5
    assert before.mutation_fragments
    for first, second in zip(before.epitopes, after.epitopes):
        assert first.prediction_id == second.prediction_id
        assert first.per_allele_scores.keys() == second.per_allele_scores.keys()
        # Topiary #441 tracks decimal CSV/TSV parser rounding (native object
        # scores themselves are exact). Check the recomputed numeric result.
        np.testing.assert_allclose(list(first.per_allele_scores.values()),
                                   list(second.per_allele_scores.values()), rtol=1e-14, atol=0)
    options = VaccineConfig(preferred_peptide_length=15, min_peptide_length=15,
                            max_peptide_length=15)
    sequences = []
    for path in (native, reloaded):
        run = load_ranked_run(
            parse_vaxrank_args(['--external-input', str(path)]), vaccine_config=options)
        ranked, patient = run.ranked, run.patient_info
        assert patient.num_somatic_variants == 5
        peptide = assemble_peptide_constructs(ranked, options=PeptideConstructConfig())
        mrna = assemble_mrna_constructs(ranked, options=RNAConstructConfig(optimize_linkers=False))
        assert peptide and mrna
        sequences.append(([c.sequence for c in peptide], [c.sequence for c in mrna]))
    assert sequences[0] == sequences[1]


def test_direct_configured_alternative_windows_survive_reload(direct, tmp_path, monkeypatch):
    from dataclasses import replace
    import vaxrank.cli.entry_point as entry
    fragment = replace(direct[2], amino_acids='AAAAASIINFEKLAAAAAAA',
                       mutant_amino_acid_start_offset=8, mutant_amino_acid_end_offset=9)
    candidate = _make_epitope('SIINFEKL', 25., source_sequence=fragment.amino_acids, offset=5)
    def predict(args, *, epitope_dataset, epitope_config_override, loaded_variants=None):
        epitope_dataset.add_mutation(fragment, [candidate])
        return SimpleNamespace(isovar_results=[], variant_properties=lambda **kwargs: [])
    import vaxrank.direct_input as direct_input
    monkeypatch.setattr(entry, 'run_vaxrank_from_parsed_args', predict)
    monkeypatch.setattr(direct_input, 'run_direct_variants', predict)
    args = parse_vaxrank_args(inputs(tmp_path, direct))
    options = VaccineConfig(preferred_peptide_length=12, min_peptide_length=12,
                            max_peptide_length=12, max_vaccine_peptides_per_variant=3,
                            max_windows_per_antigen_source=None)
    run = load_ranked_run(args, vaccine_config=options)
    ranked, frame = run.ranked, run.report_df
    assert len(ranked) == 1
    assert len(ranked[0][1]) == 3
    native = tmp_path / 'alternatives.parquet'
    frame.attrs['epitope_dataset'].save(native)
    again = load_ranked_run(
        parse_vaxrank_args(['--external-input', str(native)]), vaccine_config=options).ranked
    assert [p.amino_acids for p in ranked[0][1]] == [p.amino_acids for p in again[0][1]]


def test_native_direct_replay_writes_passing_csv_after_type_exclusion(tmp_path, mouse_genome):
    import pandas as pd
    from .testing_helpers import data_path
    saved = tmp_path / 'saved.tsv'
    direct_csv = tmp_path / 'direct-passing.csv'
    common = ['--vcf', data_path('b16.f10/b16.vcf'),
              '--bam', data_path('b16.f10/b16.combined.bam'),
              '--mhc-predictor', 'random', '--mhc-alleles', 'H2-Kb,H2-Db',
              '--peptide-lengths', '8', '--padding-around-mutation', '0',
              '--vaccine-peptide-length', '15', '--min-epitope-score', '0',
              '--no-processing-aware-annotation']
    # Capture native evidence WITHOUT requesting --output-passing-variants-csv.
    run_cli(common + ['--output-epitopes', str(saved)])
    assert EpitopeDataset.load(saved).direct_sources
    # A direct run requesting --output-passing-variants-csv defines the full 11-column schema.
    run_cli(common + ['--exclude-antigen-type', 'mutation',
        '--output-passing-variants-csv', str(direct_csv), '--output-csv', str(tmp_path / 'direct-ranked.csv')])
    passing = tmp_path / 'replay-passing.csv'
    run_cli(['--external-input', str(saved), '--exclude-antigen-type', 'mutation',
        '--output-passing-variants-csv', str(passing), '--output-csv', str(tmp_path / 'ranked.csv'),
        '--no-processing-aware-annotation'])
    rows = pd.read_csv(passing)
    direct_rows = pd.read_csv(direct_csv)
    assert list(rows.columns) == list(direct_rows.columns)
    assert {
        'interferon_gamma_response', 'class1_mhc_presentation_pathway',
        'cancer_driver_gene', 'cancer_driver_variant',
    } <= set(rows.columns)
    pd.testing.assert_frame_equal(rows, direct_rows)
    assert len(rows) == 5 and not rows.has_vaccine_peptide.any()
    assert rows.rna_support.any()


def direct_args(direct, tmp_path, *extra):
    return ['--vcf', str(direct[0]), '--bam', str(direct[1]),
            '--mhc-predictor', 'random', '--mhc-alleles', 'HLA-A*02:01',
            '--ensembl-release', '110', '--no-processing-aware-annotation',
            '--config-value', 'vaccine_peptides.min_length=8',
            '--config-value', 'vaccine_peptides.preferred_length=12',
            '--output-csv', str(tmp_path / 'ranked.csv'), *extra]


@pytest.mark.parametrize('directory_bundle', [False, True])
def test_direct_metadata_export_creates_parent_directories(direct, tmp_path, directory_bundle):
    from vaxrank.cli.entry_point import (
        populate_default_output_paths, ranked_vaccine_peptides_with_metadata_from_parsed_args)
    target = tmp_path / 'missing' / 'deeper'
    args = parse_vaxrank_args(direct_args(direct, tmp_path,
        '--output-json-file', str(target / 'ranked.json'),
        '--output-passing-variants-csv', str(target / 'passing.csv')))
    if directory_bundle:
        args.output_dir = str(target)
        populate_default_output_paths(args)
    data = ranked_vaccine_peptides_with_metadata_from_parsed_args(args)
    assert data['patient_info'].num_variants_with_vaccine_peptides == 1
    assert (target / 'ranked.json').is_file()
    assert (target / 'passing.csv').is_file()
    assert len(direct[3]) == 1


@pytest.mark.parametrize('options,expected', [
    (['--exclude-antigen-type', 'mutation'], False),
    (['--max-sources', '0'], False), (['--max-sources', '1'], True)])
def test_single_direct_selection_matches_replay(direct, tmp_path, options, expected):
    import pandas as pd
    from vaxrank.cli.entry_point import ranked_vaccine_peptides_with_metadata_from_parsed_args
    original, saved, replay = (tmp_path / name for name in ('passing.csv', 'native.tsv', 'again.csv'))
    args = parse_vaxrank_args(direct_args(direct, tmp_path,
        '--output-passing-variants-csv', str(original), '--output-epitopes', str(saved), *options))
    data = ranked_vaccine_peptides_with_metadata_from_parsed_args(args)
    assert data['patient_info'].num_variants_with_vaccine_peptides == int(expected)
    rows = pd.read_csv(original)
    assert bool(rows.has_vaccine_peptide.iloc[0]) is expected
    assert rows.rna_support.iloc[0] and len(rows) == 1
    run_cli(['--external-input', str(saved), '--output-passing-variants-csv', str(replay),
             '--no-processing-aware-annotation'])
    assert original.read_bytes() == replay.read_bytes()
    assert len(direct[3]) == 1


@pytest.mark.parametrize('field', ['vcf', 'maf', 'json_variants'])
def test_direct_content_identity_includes_all_variant_files(tmp_path, field):
    from vaxrank.direct_input import direct_content_identity
    path = tmp_path / field
    path.write_text('first variant file')
    args = SimpleNamespace(**{field: [str(path)]})
    first, hashes = direct_content_identity(args, [])
    assert list(hashes) == [str(path)]
    path.write_text('second variant file')
    assert direct_content_identity(args, [])[0] != first


def test_inline_variant_identity_cannot_collide_with_same_rna_input(direct, tmp_path):
    from vaxrank.direct_input import direct_content_identity
    from vaxrank.construct_replay import pipeline_native_dataset
    from vaxrank.epitope_config import EpitopeConfig
    args = parse_vaxrank_args(direct_args(direct, tmp_path))
    args.vcf = []
    first = [direct[2].variant]
    second = [Variant('1', 200, 'C', 'G', genome=first[0].genome)]
    assert direct_content_identity(args, first)[0] != direct_content_identity(args, second)[0]
    assert pipeline_native_dataset(args, first, EpitopeConfig()).provenance[0].input_id != (
        pipeline_native_dataset(args, second, EpitopeConfig()).provenance[0].input_id)


def test_direct_variants_are_loaded_once_and_reports_do_not_change_ranking(direct, tmp_path, monkeypatch):
    import varcode.cli
    loads = []
    def load(args):
        loads.append(args)
        return VariantCollection([direct[2].variant])
    monkeypatch.setattr(varcode.cli, 'variant_collection_from_args', load)
    native = tmp_path / 'saved.tsv'
    first, second = tmp_path / 'csv-only.csv', tmp_path / 'with-evidence.csv'
    run_cli(direct_args(direct, tmp_path, '--output-csv', str(first)))
    assert len(loads) == len(direct[3]) == 1
    run_cli(direct_args(direct, tmp_path, '--output-csv', str(second), '--output-epitopes', str(native)))
    assert len(loads) == len(direct[3]) == 2
    assert first.read_bytes() == second.read_bytes()
    assert EpitopeDataset.load(native).provenance[0].source_format == 'vcf_bam'


@pytest.mark.parametrize('format', ['vcf', 'maf', 'json-variants', 'variant'])
def test_all_direct_variant_flags_share_the_common_loader(direct, tmp_path, format):
    flags = direct_args(direct, tmp_path)
    flags[:2] = ['--' + format, *(('1', '100', 'A', 'T') if format == 'variant' else (str(direct[0]),))]
    saved = tmp_path / 'native.tsv'
    run_cli(flags + ['--output-epitopes', str(saved)])
    data = EpitopeDataset.load(saved)
    assert len(data.direct_sources) == 1 and len(direct[3]) == 1
    assert next(iter(data.mutation_fragments.values())).variant == direct[2].variant



def test_direct_without_predictions_retains_outcomes_for_replay(direct, tmp_path, monkeypatch):
    import vaxrank.cli.entry_point as entry
    from vaxrank.input_coverage import record_direct_coverage
    from vaxrank.external_input import load_ranked_run
    predict = entry.run_vaxrank_from_parsed_args
    def empty(args, **kwargs):
        results = predict(args, **kwargs)
        dataset = kwargs['epitope_dataset']
        dataset.epitopes, dataset.antigens, dataset.mutation_fragments = (), {}, {}
        record_direct_coverage(dataset, results, kwargs['loaded_variants'], window_selection_performed=False)
        return results
    monkeypatch.setattr(entry, 'run_vaxrank_from_parsed_args', empty)
    saved = tmp_path / 'empty.tsv'
    run_cli(direct_args(direct, tmp_path, '--output-epitopes', str(saved)))
    dataset = EpitopeDataset.load(saved)
    assert not dataset.epitopes and len(dataset.direct_sources) == 1
    assert dataset.selection['source_evidence']
    run = load_ranked_run(parse_vaxrank_args(['--external-input', str(saved)]))
    ranked, patient = run.ranked, run.patient_info
    assert not ranked and patient.num_somatic_variants == 1
    assert patient.num_variants_with_vaccine_peptides == 0
    assert len(patient.input_coverage['sources']) == 1


def test_filter_unannotatable_variants_uses_o1_contig_set_without_gene_queries():
    """O(1) contig check drops unknown contigs without firing per-variant gene_names queries (#1418)."""
    from vaxrank.direct_input import filter_unannotatable_variants

    class FakeGenome:
        reference_name = "GRCh38"

        def __init__(self):
            self.contig_calls = 0

        def contigs(self):
            self.contig_calls += 1
            return ["1", "2", "X"]

    class FakeVariant:
        def __init__(self, contig, start, genome):
            self.contig = contig
            self.start = start
            self.genome = genome

        @property
        def gene_names(self):
            raise AssertionError("Should not query gene_names when genome.contigs() is available")

    genome = FakeGenome()
    v1 = FakeVariant("1", 100, genome)
    v2 = FakeVariant("chr14_GL000194v1_random", 200, genome)
    v3 = FakeVariant("X", 300, genome)

    kept = list(filter_unannotatable_variants([v1, v2, v3]))
    assert kept == [v1, v3]
    # genome.contigs() is consulted once per distinct genome, not once per variant.
    assert genome.contig_calls == 1

    # Fallback when custom mock genome lacks .contigs() still filters via ValueError cleanly.
    class LegacyGenome:
        reference_name = "legacy"

    class LegacyVariant:
        def __init__(self, contig, start, ok):
            self.contig = contig
            self.start = start
            self.genome = LegacyGenome()
            self._ok = ok

        @property
        def gene_names(self):
            if not self._ok:
                raise ValueError("bad contig")
            return ["G1"]

    lv1 = LegacyVariant("1", 10, True)
    lv2 = LegacyVariant("bad", 20, False)
    assert list(filter_unannotatable_variants([lv1, lv2])) == [lv1]


def test_hash_files_parallel_and_manifest_direct_file_sha256_skip_rehashing(tmp_path, monkeypatch):
    """Manifest direct.file_sha256 and hash_files_parallel avoid re-reading pre-hashed files (#1418)."""
    import hashlib
    from pathlib import Path
    from vaxrank.direct_input import direct_content_identity
    from vaxrank.file_digest import file_sha256, hash_files_parallel
    from vaxrank.input_scope import read_input_manifest

    f_bam = tmp_path / "tumor.bam"
    f_vcf = tmp_path / "somatic.vcf"
    f_bam.write_bytes(b"simulated multi-GB pacbio bam payload")
    f_vcf.write_bytes(b"##fileformat=VCFv4.2\n")
    bam_sha = hashlib.sha256(f_bam.read_bytes()).hexdigest()
    vcf_sha = hashlib.sha256(f_vcf.read_bytes()).hexdigest()

    assert file_sha256(f_bam) == bam_sha
    assert hash_files_parallel([f_bam, f_vcf]) == {
        str(f_bam.resolve()): bam_sha,
        str(f_vcf.resolve()): vcf_sha,
    }

    # Manifest with direct.file_sha256 resolves relative paths and rejects malformed digests.
    fusions_file = tmp_path / "fusions.tsv"
    fusions_file.write_text("gene1\tgene2\n", encoding="utf-8")
    manifest = tmp_path / "manifest.yaml"
    manifest.write_text(
        "schema: vaxrank.input_manifest.v1\n"
        "patient_id: P1\n"
        "reference_assembly: GRCh38\n"
        "annotation: ensembl:114\n"
        "mhc_alleles: [HLA-A*02:01]\n"
        "direct:\n"
        "  file_sha256:\n"
        f"    tumor.bam: {bam_sha}\n"
        "inputs:\n"
        "  - format: fusions\n"
        "    path: fusions.tsv\n",
        encoding="utf-8",
    )
    _specs, decls = read_input_manifest(manifest, include_direct=True)
    assert decls["file_sha256"] == {str(f_bam.resolve()): bam_sha}

    bad_manifest = tmp_path / "bad_manifest.yaml"
    bad_manifest.write_text(
        manifest.read_text(encoding="utf-8").replace(bam_sha, "not-a-sha256"),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="64-character lowercase hex SHA-256"):
        read_input_manifest(bad_manifest, include_direct=True)

    # Passing precomputed_hashes skips reading tumor.bam from disk while hashing somatic.vcf.
    hashed_paths: list[str] = []
    real_file_sha256 = file_sha256

    def spying_sha256(p, chunk_size=1024 * 1024):
        hashed_paths.append(str(Path(p).resolve()))
        return real_file_sha256(p, chunk_size=chunk_size)

    monkeypatch.setattr("vaxrank.file_digest.file_sha256", spying_sha256)
    args = SimpleNamespace(vcf=[str(f_vcf)], bam=str(f_bam))
    digest, hashes = direct_content_identity(args, [], precomputed_hashes=decls["file_sha256"])
    assert len(digest) == 64
    assert hashes == {
        str(f_vcf.resolve()): vcf_sha,
        str(f_bam.resolve()): bam_sha,
    }
    assert hashed_paths == [str(f_vcf.resolve())]


def test_direct_variant_fingerprint_payload_factors_shared_genome_once():
    import pyensembl
    from varcode import Variant
    from vaxrank.direct_input import (
        direct_content_identity,
        direct_variant_fingerprint_payload,
    )

    genome = pyensembl.ensembl_grch37
    v1 = Variant("1", 1000, "A", "G", genome=genome)
    v2 = Variant("1", 2000, "C", "T", genome=genome)
    v3 = Variant("1", 2000, "C", "A", genome=genome)

    genomes_json, entries = direct_variant_fingerprint_payload([v1, v2])
    assert len(genomes_json) == 1
    assert len(entries) == 2
    assert isinstance(entries[0], list) and entries[0][0] == 0
    assert isinstance(entries[1], list) and entries[1][0] == 0

    args = SimpleNamespace()
    d12, _ = direct_content_identity(args, [v1, v2])
    d13, _ = direct_content_identity(args, [v1, v3])
    assert d12 != d13
