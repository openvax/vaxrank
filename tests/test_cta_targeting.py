"""Current owner sequence roles affect targets and survive native replay."""

from dataclasses import replace
from types import SimpleNamespace

import pytest
from pyensembl import EnsemblRelease
from orfdata import ReferenceContext

from vaxrank.cta_targeting import admit_expression, apply_cta_targeting, peptide_containment, targeting_evidence
from vaxrank.cta_admission import CTAAdmissionPolicy
from vaxrank.cta_expression import CTAExpressionResult
from vaxrank.epitope_config import EpitopeConfig
from vaxrank.epitope_dataset import EpitopeDataset
from vaxrank.input_scope import InputScope, InputProvenance
from vaxrank.vaccine_antigen import VaccineAntigen, TargetableMask, AminoAcidInterval
from vaxrank.vaccine_peptide import VaccinePeptide

from .test_cta_expression import contract, PRAME, PRAME_TRANSCRIPT
from .test_core_logic_config import _make_epitope
from .test_isovar_inputs import attestation


@pytest.fixture
def bundle():
    context = ReferenceContext.from_genome(EnsemblRelease(115))
    reference = dict(taxon_id=9606, assembly_accession=context.assembly_accession,
        annotation_source='Ensembl', annotation_release='115',
        identifier_namespaces={'gene': 'Ensembl gene', 'transcript': 'Ensembl transcript',
                               'protein': 'Ensembl protein'}, reference_id='fixture-reference')
    rows = []
    def add(name, sequence, role, qualified=False, segments=None):
        rows.append(dict(record_id=name, sequence=sequence, shared_sequence=role,
            direct_target_candidate=qualified, valid_segments=segments or [dict(start=0, end=len(sequence))],
            occurrences=[dict(gene_id=PRAME if qualified else 'ENSG00000111111',
                gene_name='PRAME' if qualified else name, transcript_id=PRAME_TRANSCRIPT + '.3',
                direct_target_candidate=qualified)]))
    add('representative', 'SIINFEKLGILGFVFTL', 'allow', True)
    add('unsafe', 'AASIINFEKLGKK', 'exclude')
    add('uncertain', 'ACDEFGHIK', 'review')
    add('interrupted', 'GILGX FVF'.replace(' ', ''), 'exclude',
        segments=[dict(start=0, end=4), dict(start=5, end=8)])
    def segments(**kwargs):
        for row in rows:
            for interval in row['valid_segments']:
                yield dict(**interval, sequence=row['sequence'][interval['start']:interval['end']],
                    record_id=row['record_id'], shared_sequence=row['shared_sequence'],
                    occurrences=row['occurrences'])
    return SimpleNamespace(identity='oncoref:fixture', manifest={'reference': reference},
                           coverage={'fixture': True}, records=lambda: iter(rows), segments=segments)


def test_containment_respects_segment_boundaries_and_keeps_every_source(bundle):
    matches = peptide_containment(['SIINFEKL', 'GILGFVFTL', 'GILGFVF'], bundle)
    assert [m['role'] for m in matches['SIINFEKL']] == ['allow', 'exclude']
    assert [m['record_id'] for m in matches['GILGFVF']] == ['representative']
    assert matches['SIINFEKL'][1]['start'] == 2


def dataset():
    sequence = 'SIINFEKLGILGFVFTLACDEFGHIKLMNPQRSTV'
    antigen = VaccineAntigen(kind='CTA', amino_acids=sequence, source_identifier='cta', gene_name='PRAME',
        targetable_mask=TargetableMask((AminoAcidInterval(0, len(sequence)),)),
        tumor_specificity=attestation())
    epitopes = [replace(_make_epitope(p, ic50=20., offset=offset, source_sequence=sequence),
                       prediction_id=str(index), overlaps_targetable=True)
                for index, (p, offset) in enumerate([('SIINFEKL', 0), ('GILGFVFTL', 8),
                                                     ('ACDEFGHIK', 17), ('LMNPQRSTV', 26)])]
    result = EpitopeDataset.from_predictions(epitopes, config=EpitopeConfig(score_expr='1.0'),
        antigens={e.prediction_id: antigen for e in epitopes})
    result.provenance = (InputProvenance('input', 'antigens', '', '', InputScope(
        patient_id='patient', reference_assembly='GRCh38', annotation='ensembl:115',
        host_taxon_id=9606, mhc_alleles=('HLA-A*02:01',))),)
    return result


def test_target_decisions_drive_shared_selection_and_offline_replay(bundle, tmp_path):
    data = dataset()
    apply_cta_targeting(data, bundle)
    assert [targeting_evidence(e)['status'] for e in data.epitopes] == [
        'excluded', 'eligible', 'review', 'unassessed']
    assert [e.is_targetable for e in data.epitopes] == [False, True, False, False]
    peptide = VaccinePeptide(antigen=data.antigens['0'], epitopes=data.epitopes)
    assert [e.sequence for e in peptide.target_epitopes] == ['GILGFVFTL']
    assert peptide.self_epitopes[0].self_reference_match.sources[0].protein_id == 'unsafe'
    path = tmp_path / 'native.tsv'
    data.save(path)
    again = EpitopeDataset.load(path)
    assert again.epitopes == data.epitopes
    assert again.selection['source_evidence'] == data.selection['source_evidence']
    from vaxrank.antigen_biology import antigen_biology
    view = antigen_biology(peptide.antigen, peptides=[peptide])
    assert any('Unsafe' in row['status'] and 'unsafe' in row['sources'] for row in view['targeting'])
    assert 'mutant' not in view['sequence_html']


def test_target_reference_scope_mismatch_fails(bundle):
    data = dataset()
    data.provenance = (replace(data.provenance[0], scope=replace(data.provenance[0].scope,
                                                               annotation='ensembl:93')),)
    with pytest.raises(ValueError, match='annotation'):
        apply_cta_targeting(data, bundle)


def test_replay_preserves_cta_reference_under_score_overrides():
    from vaxrank.external_rescoring import report_config
    from msgspec.structs import replace as replace_config
    data = dataset()
    data.config = replace_config(data.config, cta_sequence_bundle='current')
    report = SimpleNamespace(dataset=data, source_format='epitopes')
    resolved = report_config([report], EpitopeConfig(score_expr='2.0'))
    assert resolved.score_expr == '2.0' and resolved.cta_sequence_bundle == 'current'
    with pytest.raises(ValueError, match='Saved CTA targeting'):
        report_config([report], EpitopeConfig(cta_sequence_bundle='/different/reference'))


def test_saved_current_alias_does_not_hide_different_bundle_identities(bundle):
    from copy import copy
    from vaxrank.external_rescoring import report_config
    from msgspec.structs import replace as replace_config
    first, second = dataset(), dataset()
    other = copy(bundle)
    other.identity = 'oncoref:other-release'
    for data, reference in ((first, bundle), (second, other)):
        apply_cta_targeting(data, reference)
        data.config = replace_config(data.config, cta_sequence_bundle='current')
    reports = [SimpleNamespace(dataset=data, source_format='epitopes') for data in (first, second)]
    with pytest.raises(ValueError, match='different sequence bundle identities'):
        report_config(reports)


def test_equivalent_bundle_paths_do_not_change_frozen_policy(bundle, monkeypatch):
    from copy import copy
    from msgspec.structs import replace as replace_config
    from vaxrank.external_rescoring import report_config
    from .test_epitope_dataset import forbidden
    reports = []
    for path in ('current', '/old-machine/bundle'):
        data = dataset()
        apply_cta_targeting(data, bundle)
        data.config = replace_config(data.config, cta_sequence_bundle=path)
        reports.append(SimpleNamespace(dataset=data, source_format='epitopes'))
    monkeypatch.setattr('vaxrank.cta_targeting.load_bundle', forbidden)
    assert report_config(reports).cta_sequence_bundle == 'current'
    # An explicit replacement locator must resolve to the same frozen bundle.
    monkeypatch.setattr('vaxrank.cta_targeting.load_bundle', lambda path: bundle)
    config = EpitopeConfig(cta_sequence_bundle='/new-machine/pinned-bundle')
    assert report_config(reports, config).cta_sequence_bundle == config.cta_sequence_bundle
    other = copy(bundle)
    other.identity = 'oncoref:different'
    monkeypatch.setattr('vaxrank.cta_targeting.load_bundle', lambda path: other)
    with pytest.raises(ValueError, match='Saved CTA targeting retains'):
        report_config(reports, config)


@pytest.mark.parametrize('admission_only', [False, True])
@pytest.mark.parametrize('saved_first', [False, True])
@pytest.mark.parametrize('same_bundle', [False, True])
def test_mixed_cta_admission_inherits_and_verifies_saved_bundle(
        bundle, tmp_path, monkeypatch, saved_first, same_bundle, admission_only):
    from copy import copy
    from dataclasses import asdict
    from topiary import TopiaryPredictor
    from vaxrank.cta_input import CTAExpressionSource, predict_cta_source
    from vaxrank.external_rescoring import read_reports
    from vaxrank.input_scope import scope_dict
    from .test_external_rescoring import ContextPredictor, ALLELES
    monkeypatch.setattr('vaxrank.cta_input.capture_local_hitlist_evidence', lambda *a, **k: {})
    monkeypatch.setattr('vaxrank.cta_targeting.load_bundle', lambda path: bundle)
    scope = replace(dataset().provenance[0].scope, sample_id='patient-001', mhc_alleles=tuple(ALLELES))
    options = {k: v for k, v in asdict(contract()).items() if k != 'sample_id'}
    options['min_expression'] = 2
    original = tmp_path / 'original.tsv'
    original.write_text('feature_id\tpatient_tpm\n' + PRAME + ('\t0\n' if admission_only else '\t10\n'))
    genome = EnsemblRelease(115)
    source = CTAExpressionSource.load(original, options=options, scope=scope, genome=genome,
                                      sequence_bundle='current')
    config = EpitopeConfig(score_expr='1.0', cta_sequence_bundle='current')
    report = predict_cta_source(source, TopiaryPredictor(models=[ContextPredictor()]),
                                genome=genome, epitope_config=config)
    if admission_only:
        assert not report.dataset.antigens and not report.dataset.epitopes
    native = tmp_path / 'native.tsv'
    report.dataset.save(native)
    fresh = tmp_path / 'fresh.tsv'
    fresh.write_text('feature_id\tpatient_tpm\n' + PRAME + '\t20\n')
    current = copy(bundle)
    if not same_bundle:
        current.identity = 'oncoref:changed-current'
    monkeypatch.setattr('vaxrank.cta_targeting.load_bundle', lambda path: current)
    inputs = [('epitopes', native), ('cta_expression', fresh)]
    scopes = [{}, {**scope_dict(scope), 'cta_expression': options}]
    if not saved_first:
        inputs.reverse()
        scopes.reverse()
    predictions = []
    def factory(scope):
        predictions.append(scope)
        return TopiaryPredictor(models=[ContextPredictor()])
    if same_bundle:
        reports = read_reports(inputs, scopes=scopes, genome=genome, antigen_predictor_factory=factory,
            epitope_config=EpitopeConfig(score_expr='2.0'))
        assert len(predictions) == 1
        assert all(r.dataset.config.cta_sequence_bundle == 'current' for r in reports)
        fresh_report = next(r for r in reports if r.source_format == 'cta_expression')
        assert {targeting_evidence(e)['bundle_id'] for e in fresh_report.epitopes} == {bundle.identity}
    else:
        with pytest.raises(ValueError, match='different OncoRef sequence bundle identities'):
            read_reports(inputs, scopes=scopes, genome=genome, antigen_predictor_factory=factory,
            epitope_config=EpitopeConfig(score_expr='2.0'))
        assert not predictions


def test_current_expression_admission_uses_qualified_sequence_and_preserves_missing(bundle, tmp_path):
    path = tmp_path / 'expression.tsv'
    path.write_text('feature_id\tpatient_tpm\n' + PRAME + '\t12\nENSG00000111111\tNaN\n')
    admission = admit_expression(path, contract(), CTAAdmissionPolicy(2, 'TPM'), bundle,
                                 dataset().provenance[0].scope)
    assert [d.status for d in admission.decisions] == ['admitted', 'unsafe_reference']
    assert admission.decisions[1].value is None
    antigen, = admission.admitted_antigens
    assert antigen.amino_acids == 'SIINFEKLGILGFVFTL' and antigen.protein_ids == ('representative',)
    saved = tmp_path / 'admission.json'
    admission.save(saved)
    assert CTAExpressionResult.load(saved) == admission


def test_identical_qualified_cta_sequences_keep_all_accessions_in_one_candidate(bundle, tmp_path):
    from copy import deepcopy
    records = list(bundle.records())
    duplicate = deepcopy(records[0])
    duplicate['record_id'] = 'equivalent-protein'
    duplicate['occurrences'][0]['transcript_id'] = 'ENST00000398742.2'
    records.append(duplicate)
    bundle.records = lambda: iter(records)
    path = tmp_path / 'expression.tsv'
    path.write_text('feature_id\tpatient_tpm\n' + PRAME + '\t12\n')
    admission = admit_expression(path, contract(), CTAAdmissionPolicy(2, 'TPM'), bundle,
                                 dataset().provenance[0].scope)
    antigen, = admission.admitted_antigens
    assert antigen.protein_ids == ('equivalent-protein', 'representative')
    assert len(antigen.transcript_ids) == len(admission.decisions[0].assessment.equivalent_occurrences) == 2


@pytest.mark.parametrize('reverse', [False, True])
@pytest.mark.parametrize('second_tpm', [1, 100])
def test_transcript_measurements_survive_prediction_and_replay(bundle, tmp_path, monkeypatch, reverse, second_tpm):
    from copy import deepcopy
    from topiary import TopiaryPredictor
    from vaxrank.cta_input import CTAExpressionSource, predict_cta_source
    from .test_external_rescoring import ContextPredictor, ALLELES
    records = list(bundle.records())
    duplicate = deepcopy(records[0])
    duplicate['record_id'] = 'equivalent-protein'
    duplicate['occurrences'][0]['transcript_id'] = 'ENST00000398742.2'
    records.append(duplicate)
    bundle.records = lambda: iter(records)
    rows = [(PRAME_TRANSCRIPT + '.3', 10), ('ENST00000398742.2', second_tpm)]
    path = tmp_path / 'expression.tsv'
    path.write_text('feature_id\tpatient_tpm\n' + ''.join('%s\t%s\n' % row
                    for row in (rows[::-1] if reverse else rows)))
    scope = replace(dataset().provenance[0].scope, sample_id='patient-001', mhc_alleles=tuple(ALLELES))
    admission = admit_expression(path, contract('transcript'), CTAAdmissionPolicy(2, 'TPM'), bundle, scope)
    assert len({d.assessment.antigen.source_identifier for d in admission.decisions}) == 2
    provenance = InputProvenance('transcripts', 'cta_expression', str(path), '', scope)
    source = CTAExpressionSource(admission, provenance, target_reference=bundle)
    monkeypatch.setattr('vaxrank.cta_input.capture_local_hitlist_evidence', lambda *args: {})
    report = predict_cta_source(source, TopiaryPredictor(models=[ContextPredictor()]),
        genome=EnsemblRelease(115), epitope_config=EpitopeConfig(score_expr='1.0'))
    native = tmp_path / 'predictions.tsv'
    report.dataset.save(native)
    restored = EpitopeDataset.load(native)
    measured = restored.result.df[['transcript_id', 'cta_expression_value']].drop_duplicates()
    assert dict(measured.itertuples(index=False, name=None)) == {
        name: value for name, value in rows if value >= 2}
    retained = restored.selection['antigen_inputs']['transcripts']
    assert len(retained) == 2
    assert {a['tumor_specificity']['status'] for a in retained.values()} == (
        {'admitted'} if second_tpm >= 2 else {'admitted', 'held_out'})


def test_host_snapshot_and_cta_policy_keep_independent_replayable_matches(bundle, tmp_path):
    from orfdata import Proteome
    from topiary import TopiaryPredictor
    from vaxrank import HostReference
    from vaxrank.antigen_input import predict_antigens
    from vaxrank.epitope_io import save_predictions, load_predictions
    from .test_host_reference import reference
    from .test_external_rescoring import ContextPredictor, ALLELES
    genome = EnsemblRelease(115)
    base = reference(extra=False)
    host = HostReference(Proteome(ReferenceContext.from_genome(genome),
        [replace(e, source='ensembl:115') for e in base.proteins]), coverage=None)
    fixture = dataset()
    provenance = replace(fixture.provenance[0], scope=replace(fixture.provenance[0].scope,
        sample_id='sample', mhc_alleles=tuple(ALLELES)))
    antigen = fixture.antigens['0']
    data = predict_antigens({'CTA': antigen, 'mutation': replace(antigen, kind='mutation')},
        TopiaryPredictor(models=[ContextPredictor()]), genome=genome, provenance=provenance,
        config=EpitopeConfig(score_expr='1.0'), host_reference=host, cta_bundle=bundle)
    path = tmp_path / 'native.tsv'
    data.save(path)
    restored = EpitopeDataset.load(path)
    assert restored.epitopes == data.epitopes
    assert all(e.host_reference_match.reference_sha256 == host.identity for e in restored.epitopes)
    cta = [e for e in restored.epitopes if restored.antigens[e.prediction_id].kind == 'CTA']
    assert all(e.self_reference_match.reference_sha256 == bundle.identity for e in cta)
    sliced = cta[0].sliced(0, len(cta[0].source_sequence))
    assert sliced.host_reference_match == cta[0].host_reference_match
    table = tmp_path / 'predictions.csv'
    save_predictions(restored.epitopes, table)
    assert [e.host_reference_match for e in load_predictions(table)] == [e.host_reference_match for e in restored.epitopes]
    # A separate policy reference must never excuse a tampered host identity.
    data.epitopes = (replace(data.epitopes[0], host_reference_match=replace(
        data.epitopes[0].host_reference_match, reference_sha256='wrong-host')), *data.epitopes[1:])
    data.save(path)
    with pytest.raises(ValueError, match='disagrees with its host reference'):
        EpitopeDataset.load(path)


def test_current_cta_cli_reports_unsafe_regions_and_replays_without_reference(bundle, tmp_path, monkeypatch):
    from .test_cta_input import argv
    from .test_external_rescoring import ContextPredictor
    from .test_epitope_dataset import forbidden
    from vaxrank.cli.entry_point import run_cli
    monkeypatch.setattr('vaxrank.cta_targeting.load_bundle', lambda path: bundle)
    monkeypatch.setattr('mhctools.cli.predictors_from_args', lambda args: [ContextPredictor()])
    monkeypatch.setattr('vaxrank.cli.entry_point.resolve_ensembl_release',
                        lambda args: setattr(args, 'genome', EnsemblRelease(115)))
    monkeypatch.setattr('vaxrank.cta_input.capture_local_hitlist_evidence', lambda *args: {})
    path = tmp_path / 'expression.tsv'
    path.write_text('feature_id\tpatient_tpm\n' + PRAME + '\t12\n')
    output, saved = tmp_path / 'output', tmp_path / 'native.tsv'
    args = argv(path, output)
    args[args.index('--ensembl-release') + 1] = '115'
    # Explicit report paths exercise the normal route without extra product audits.
    index = args.index('--output-dir')
    args[index:index + 2] = ['--output-html-report', str(output / 'report.html')]
    run_cli(args + ['--cta-sequence-bundle', 'current', '--output-epitopes', str(saved),
        '--vaccine-peptide-length', '16', '--config-text', 'epitopes.score_expr=1.0',
        '--config-text', 'vaccine_peptides.combined_score_expr=target_epitope_score'])
    native = EpitopeDataset.load(saved)
    assert any(targeting_evidence(e)['status'] == 'excluded' for e in native.epitopes)
    assert any(e.is_targetable for e in native.epitopes)
    assert 'Do not target: Unsafe containment' in (output / 'report.html').read_text()
    monkeypatch.setattr('vaxrank.cta_targeting.load_bundle', forbidden)
    monkeypatch.setattr('mhctools.cli.predictors_from_args', forbidden)
    run_cli(['--external-input', str(saved), '--output-html-report', str(output / 'replay.html'),
             '--no-processing-aware-annotation'])
    assert 'Do not target: Unsafe containment' in (output / 'replay.html').read_text()


@pytest.mark.parametrize('override', [False, True])
def test_admission_only_saved_cta_retains_reference_policy(bundle, monkeypatch, override):
    from vaxrank.external_rescoring import report_config
    data = EpitopeDataset.from_predictions((), config=EpitopeConfig(cta_sequence_bundle='current'))
    data.selection['source_evidence'] = {bundle.identity: {
        'schema': 'vaxrank.oncoref_target_reference.v1', 'manifest': bundle.manifest}}
    report = SimpleNamespace(dataset=data, source_format='epitopes')
    resolved = report_config([report], EpitopeConfig(score_expr='2.0') if override else None)
    assert resolved.cta_sequence_bundle == 'current'
    monkeypatch.setattr('vaxrank.cta_targeting.load_bundle',
                        lambda path: SimpleNamespace(identity='oncoref:different'))
    with pytest.raises(ValueError, match='Saved CTA targeting retains'):
        report_config([report], EpitopeConfig(cta_sequence_bundle='/different'))


def _target_selection_fixture():
    import hashlib
    context = ReferenceContext.from_genome(EnsemblRelease(115))
    reference = dict(
        taxon_id=9606, assembly_accession=context.assembly_accession,
        annotation_source='Ensembl', annotation_release='115',
        identifier_namespaces={'gene': 'Ensembl gene', 'transcript': 'Ensembl transcript',
                               'protein': 'Ensembl protein'}, reference_id='fixture-reference',
    )
    genes = {
        'CTA_GENE': ('ENSG00000185686', 'PRAME', 'SIINFEKLGILGFVFTL', 'allow', True),
        'RESCUED_CTA': ('ENSG00000046774', 'MAGEC2', 'MNPQRSTVWYACDEFGH', 'review', False),
        'CA_ONLY': ('ENSG00000186919', 'ZACN', 'KLMNPQRSTVWYACDEF', 'allow', True),
        'UNSCREENED': ('ENSG00000184478', 'OR56A3', 'ACDEFGHIKLMNPQRST', 'allow', True),
        'REVIEW_GENE': ('ENSG00000213973', 'ZNF99', 'VWXYZZZZZZZZZZZZZ'.replace('X', 'A').replace('Z', 'L'), 'allow', True),
        'NEWLY_UNSAFE': ('ENSG00000122136', 'OBP2A', 'AASIINFEKLGKK', 'allow', True),
    }
    rows = []
    for rec_id, (gid, sym, seq, role, qualified) in genes.items():
        rows.append(dict(
            record_id=rec_id,
            sequence=seq,
            sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),
            shared_sequence=role,
            direct_target_candidate=qualified,
            valid_segments=[dict(start=0, end=len(seq))],
            occurrences=[dict(
                gene_id=gid, gene_name=sym, transcript_id='ENST00000000001.1',
                direct_target_candidate=qualified, shared_sequence=role,
            )],
        ))

    def segments(**kwargs):
        for row in rows:
            for interval in row['valid_segments']:
                yield dict(**interval, sequence=row['sequence'][interval['start']:interval['end']],
                           record_id=row['record_id'], shared_sequence=row['shared_sequence'],
                           occurrences=row['occurrences'])

    bundle = SimpleNamespace(
        identity='oncoref:fixture-ts', manifest={'reference': reference},
        coverage={'fixture': True}, records=lambda: iter(rows), segments=segments,
    )
    ts_index = dict(
        policy_id='oncoref.target-selection.test.1',
        reference_id='fixture-reference',
        oncoref_version='1.43.0',
        by_gene={
            'ENSG00000185686': dict(
                entity_id='e1', protein_group_label='PRAME', category='CTA', subtype='',
                classification='CTA', decision_reason='Cancer and reproductive qualify',
                cta_tier='core',
                representative_sequence_sha256s=frozenset({rows[0]['sequence_sha256']}),
                representative_transcripts=frozenset({'ENST00000000001.1'}),
            ),
            'ENSG00000046774': dict(
                entity_id='e2', protein_group_label='MAGEC2', category='CTA', subtype='',
                classification='CTA', decision_reason='Cancer and reproductive qualify',
                cta_tier='core',
                representative_sequence_sha256s=frozenset({rows[1]['sequence_sha256']}),
                representative_transcripts=frozenset({'ENST00000000001.1'}),
            ),
            'ENSG00000186919': dict(
                entity_id='e3', protein_group_label='ZACN', category='Cancer Antigen only', subtype='',
                classification='Cancer Antigen only',
                decision_reason='Cancer tenfold qualifies; reproductive does not',
                cta_tier='',
                representative_sequence_sha256s=frozenset({rows[2]['sequence_sha256']}),
                representative_transcripts=frozenset({'ENST00000000001.1'}),
            ),
            'ENSG00000184478': dict(
                entity_id='e4', protein_group_label='OR56A3', category='Other', subtype='Unscreened tissue',
                classification='Other:Unscreened tissue',
                decision_reason='Normal home is olfactory epithelium',
                cta_tier='',
                representative_sequence_sha256s=frozenset({rows[3]['sequence_sha256']}),
                representative_transcripts=frozenset({'ENST00000000001.1'}),
            ),
            'ENSG00000213973': dict(
                entity_id='e5', protein_group_label='ZNF99', category='Other', subtype='Review',
                classification='Other:Review',
                decision_reason='Normal-expression evidence blocks admission',
                cta_tier='',
                representative_sequence_sha256s=frozenset({rows[4]['sequence_sha256']}),
                representative_transcripts=frozenset({'ENST00000000001.1'}),
            ),
            'ENSG00000122136': dict(
                entity_id='e6', protein_group_label='OBP2A', category='Unsafe', subtype='',
                classification='Unsafe',
                decision_reason='Published normal-tissue expression',
                cta_tier='',
                representative_sequence_sha256s=frozenset({rows[5]['sequence_sha256']}),
                representative_transcripts=frozenset({'ENST00000000001.1'}),
            ),
        },
    )
    return bundle, ts_index


def test_target_selection_admits_rescued_cta_and_blocks_other_and_unsafe(tmp_path):
    from vaxrank.antigen_biology import antigen_biology
    from vaxrank.coding_context import antigen_source_label

    bundle, ts_index = _target_selection_fixture()
    expr = tmp_path / 'expr.tsv'
    expr.write_text(
        'feature_id\tpatient_tpm\n'
        'ENSG00000185686\t20.0\n'
        'ENSG00000046774\t51.8\n'
        'ENSG00000186919\t25.3\n'
        'ENSG00000184478\t3.9\n'
        'ENSG00000213973\t8.8\n'
        'ENSG00000122136\t16.4\n'
    )
    scope = InputScope(
        patient_id='p1', reference_assembly='GRCh38', annotation='ensembl:115',
        host_taxon_id=9606, mhc_alleles=('HLA-A*02:01',),
    )

    cta_only = admit_expression(
        expr, contract(), CTAAdmissionPolicy(2.0, 'TPM'), bundle, scope,
        target_policy='target_selection', target_selection_index=ts_index,
    )
    by_id = {d.input_identifier: d for d in cta_only.decisions}
    assert by_id['ENSG00000185686'].status == 'admitted'
    assert by_id['ENSG00000046774'].status == 'admitted'  # Rescued MAGEC2 CTA
    assert by_id['ENSG00000186919'].status == 'not_current_cta'  # Cancer Antigen only excluded in CTA-only
    assert by_id['ENSG00000184478'].status == 'blocked_target_selection'
    assert by_id['ENSG00000184478'].gene_identity['target_selection_classification'] == 'Other:Unscreened tissue'
    assert by_id['ENSG00000213973'].status == 'blocked_target_selection'
    assert by_id['ENSG00000213973'].gene_identity['target_selection_classification'] == 'Other:Review'
    assert by_id['ENSG00000122136'].status == 'unsafe_reference'
    assert cta_only.target_reference['target_policy'] == 'target_selection'
    assert cta_only.target_reference['target_selection']['policy_id'] == 'oncoref.target-selection.test.1'

    with_ca = admit_expression(
        expr, contract(), CTAAdmissionPolicy(2.0, 'TPM'), bundle, scope,
        target_policy='target_selection_cancer_antigens', target_selection_index=ts_index,
    )
    ca_by_id = {d.input_identifier: d for d in with_ca.decisions}
    assert ca_by_id['ENSG00000186919'].status == 'admitted'
    assert ca_by_id['ENSG00000184478'].status == 'blocked_target_selection'
    assert ca_by_id['ENSG00000213973'].status == 'blocked_target_selection'
    assert ca_by_id['ENSG00000122136'].status == 'unsafe_reference'
    zacn = ca_by_id['ENSG00000186919'].assessment.antigen
    prame = ca_by_id['ENSG00000185686'].assessment.antigen
    assert antigen_source_label(zacn) == 'Cancer Antigen only'
    assert antigen_source_label(prame) == 'CTA'
    view = antigen_biology(zacn)
    assert ('OncoRef target class', 'Cancer Antigen only (oncoref.target-selection.test.1)') in view['facts']


def test_target_selection_containment_excludes_newly_unsafe_and_reviews_other():
    bundle, ts_index = _target_selection_fixture()
    data = dataset()
    # SIINFEKL is in PRAME (CTA) and OBP2A (newly Unsafe under target_selection!)
    # GILGFVFTL is only in PRAME (CTA)
    # ACDEFGHIK is in OR56A3 (Other:Unscreened tissue under target_selection -> review)
    # LMNPQRSTV is in OR56A3 (Other:Unscreened tissue -> review)
    apply_cta_targeting(data, bundle, target_policy='target_selection', target_selection_index=ts_index)
    statuses = [targeting_evidence(e)['status'] for e in data.epitopes]
    assert statuses == ['excluded', 'eligible', 'review', 'review']
    assert [e.is_targetable for e in data.epitopes] == [False, True, False, False]
    assert data.epitopes[0].occurs_in_non_CTA_reference is True
    assert data.epitopes[0].self_reference_match.sources[0].gene_name == 'OBP2A'
    assert data.epitopes[2].occurs_in_non_CTA_reference is False
    assert targeting_evidence(data.epitopes[1])['target_policy'] == 'target_selection'
    assert targeting_evidence(data.epitopes[1])['target_selection_policy_id'] == 'oncoref.target-selection.test.1'


def test_target_policy_config_validation_and_replay_consistency():
    from msgspec.structs import replace as replace_config
    from vaxrank.external_rescoring import report_config

    with pytest.raises(ValueError, match='Unknown cta_target_policy'):
        EpitopeConfig(cta_sequence_bundle='current', cta_target_policy='bogus')
    with pytest.raises(ValueError, match='cta_target_policy requires cta_sequence_bundle'):
        EpitopeConfig(cta_target_policy='target_selection')

    bundle, ts_index = _target_selection_fixture()
    first = dataset()
    apply_cta_targeting(first, bundle, target_policy='target_selection', target_selection_index=ts_index)
    first.config = replace_config(
        first.config, cta_sequence_bundle='current', cta_target_policy='target_selection')
    report = SimpleNamespace(dataset=first, source_format='epitopes')
    resolved = report_config([report], EpitopeConfig(score_expr='2.0'))
    assert resolved.cta_sequence_bundle == 'current'
    assert resolved.cta_target_policy == 'target_selection'
    with pytest.raises(ValueError, match='Saved CTA targeting retains its target policy'):
        report_config([report], EpitopeConfig(
            cta_sequence_bundle='current', cta_target_policy='target_selection_cancer_antigens'))


def test_topiary_oncoref_bundle_bridges(bundle):
    import pandas as pd
    from vaxrank.cta_targeting import cta_fragments_from_bundle, self_proteome_from_bundle

    self_proteome = self_proteome_from_bundle(
        bundle,
        peptide_lengths=(8, 9),
        include='exclude',
    )
    assert self_proteome.source == 'oncoref_bundle'
    matches = self_proteome.match_candidates(['SIINFEKL', 'GILGFVFTL'], max_mismatches=0).df
    by_peptide = matches.set_index('peptide').to_dict(orient='index')
    assert by_peptide['SIINFEKL']['self_peptide'] == 'SIINFEKL'
    assert by_peptide['SIINFEKL']['self_mismatches'] == 0
    assert by_peptide['SIINFEKL']['self_in_scope'] is True
    assert pd.isna(by_peptide['GILGFVFTL']['self_peptide'])

    fragments = cta_fragments_from_bundle(
        bundle,
        target_policy='direct_cta',
        include_roles=('allow',),
        sample_name='tumor-1',
    )
    assert len(fragments) == 1
    frag = fragments[0]
    assert frag.source_type == 'cta'
    assert frag.gene == 'PRAME'
    assert frag.sequence == 'SIINFEKLGILGFVFTL'
    assert frag.sample_name == 'tumor-1'
    assert frag.annotations['oncoref_bundle_id'] == 'oncoref:fixture'


def test_aa21_selenocysteine_bundle_containment_and_admit_expression_holdout(tmp_path):
    """#1104 AA21 compatibility: selenocysteine (U) inside OncoRef>=1.67 AA21
    valid_segments preserves Unsafe AA20 blacklisting on both flanks of U while
    holding out U-containing CTA representatives cleanly instead of crashing."""
    context = ReferenceContext.from_genome(EnsemblRelease(115))
    reference = dict(
        taxon_id=9606,
        assembly_accession=context.assembly_accession,
        annotation_source='Ensembl',
        annotation_release='115',
        identifier_namespaces={
            'gene': 'Ensembl gene',
            'transcript': 'Ensembl transcript',
            'protein': 'Ensembl protein',
        },
        reference_id='fixture-aa21-reference',
    )
    seleno_cta_id = 'ENSG00000186831'  # SELENOV
    seleno_cta_seq = 'SIINFEKLUGILGFVFTL'
    seleno_unsafe_seq = 'AASIINFEKLUGILGFVFTLKK'
    rows = [
        dict(
            record_id='seleno_cta',
            sequence=seleno_cta_seq,
            shared_sequence='allow',
            direct_target_candidate=True,
            valid_segments=[dict(start=0, end=len(seleno_cta_seq))],
            occurrences=[dict(
                gene_id=seleno_cta_id,
                gene_name='SELENOV',
                transcript_id='ENST00000338274.1',
                direct_target_candidate=True,
            )],
        ),
        dict(
            record_id='seleno_unsafe',
            sequence=seleno_unsafe_seq,
            shared_sequence='exclude',
            direct_target_candidate=False,
            valid_segments=[dict(start=0, end=len(seleno_unsafe_seq))],
            occurrences=[dict(
                gene_id='ENSG00000167468',
                gene_name='GPX4',
                transcript_id='ENST00000354171.1',
                direct_target_candidate=False,
            )],
        ),
    ]

    def segments(**kwargs):
        for row in rows:
            for interval in row['valid_segments']:
                yield dict(
                    **interval,
                    sequence=row['sequence'][interval['start']:interval['end']],
                    record_id=row['record_id'],
                    shared_sequence=row['shared_sequence'],
                    occurrences=row['occurrences'],
                )

    aa21_bundle = SimpleNamespace(
        identity='oncoref:aa21-fixture',
        manifest={'reference': reference, 'alphabet': 'AA21'},
        coverage={'fixture': True},
        records=lambda: iter(rows),
        segments=segments,
    )

    # AA20 peptides on both sides of U are still matched and excluded via Unsafe selenoprotein.
    matches = peptide_containment(['SIINFEKL', 'GILGFVFTL'], aa21_bundle)
    assert sorted(m['role'] for m in matches['SIINFEKL']) == ['allow', 'exclude']
    assert sorted(m['role'] for m in matches['GILGFVFTL']) == ['allow', 'exclude']

    # Qualified AA21 representative containing U holds out as noncanonical_protein_sequence
    # rather than crashing VaccineAntigen or leaking U to AA20 MHC predictors.
    expr = tmp_path / 'expr.tsv'
    expr.write_text(f'feature_id\tpatient_tpm\n{seleno_cta_id}\t15.0\n')
    scope = InputScope(
        patient_id='patient',
        sample_id='patient-001',
        reference_assembly=context.genome_build,
        annotation='ensembl:115',
        host_taxon_id=9606,
    )
    res = admit_expression(
        expr,
        contract(),
        CTAAdmissionPolicy(2.0, 'TPM'),
        aa21_bundle,
        scope,
    )
    assert len(res.decisions) == 1
    assert res.decisions[0].status == 'noncanonical_protein_sequence'
    assert res.decisions[0].gene_id == seleno_cta_id
    assert res.admitted_antigens == ()


def test_load_cta_selection_supports_multispecies_and_drops_dead_evidence_flags():
    from vaxrank.cta_targeting import load_cta_selection, load_selection_index

    human = load_cta_selection('human')
    assert 'ENSG00000185686' in human['direct_cta_gene_ids']
    assert 'evidence_flags' not in human['by_gene']['ENSG00000185686']

    mouse = load_cta_selection('mouse')
    assert mouse['species'] == 'mouse'
    assert len(mouse['direct_cta_gene_ids']) >= 100

    dog = load_cta_selection('dog')
    assert dog['species'] == 'dog'
    assert len(dog['direct_cta_gene_ids']) >= 80

    dog_ts = load_selection_index('target_selection', species='dog')
    assert dog_ts['species'] == 'dog'
    assert dog_ts['direct_cta_gene_ids'] >= dog['direct_cta_gene_ids']
