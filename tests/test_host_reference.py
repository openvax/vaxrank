"""Experimental host snapshots retain ORF sources through design and replay."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import shutil
from types import SimpleNamespace

from orfdata import Occurrence, ProteinSequence, ProteinSet, Proteome
from orfdata.reference import ReferenceContext
import pytest
from topiary import TopiaryPredictor

from vaxrank import HostReference
from vaxrank.cli.entry_point import run_cli
from vaxrank.construct_audit import audit_construct_sequence
from vaxrank.epitope_dataset import EpitopeDataset
from vaxrank.external_rescoring import read_reports
from vaxrank.input_scope import InputScope, read_input_manifest
from vaxrank.native_serialization import from_native_json, to_native_json
from vaxrank.reference_proteome import self_reference_matches

from . import test_antigen_input
from .test_construct_audit import RecordingPredictor, jlf_construct, JLF
from .test_antigen_manifest import design_options
from .test_epitope_dataset import forbidden

inputs = test_antigen_input.inputs
dependencies = test_antigen_input.dependencies


def reference(*, sequence='SIINFEKLA', extra=True, species='human', assembly=None):
    taxon, name, default_assembly = ((9606, 'homo_sapiens', 'GRCh38') if species == 'human'
                             else (10090, 'mus_musculus', 'GRCm38'))
    context = ReferenceContext(taxon, name, assembly or default_assembly, 'ensembl', '93')
    def occurrence(transcript, gene):
        return Occurrence(transcript, gene, gene, 'protein_coding', '1', '+', 0,
                          len(sequence) * 3, ((1, len(sequence) * 3),), transcript == 'source')
    entries = [ProteinSequence('protein', sequence, 'annotated', taxon, 'ensembl:93',
                             occurrences=(occurrence('annotated', 'CTA'),))]
    if extra:
        entries.append(ProteinSequence('uORF', sequence, 'extra_orf', taxon, 'catalog:fixture',
            orf_type='uORF', evidence=('ribosome',), evidence_detail={'fixture': 'not biological evidence'},
            occurrences=(occurrence('source', 'CTA'), occurrence('other', 'OTHER')),
            source_transcript_id='source', source_binding='synthetic binding history'))
    layers = [dict(role='host', kind='annotated', source='ensembl:93', reference=context.key)]
    if extra:
        layers.append(dict(role='host', kind='extra_orf', source='catalog:fixture',
                           reference=context.key, evidence={'kind': 'ribosome'}))
    return Proteome(context, entries, layers)


def test_noncanonical_matches_preserve_all_occurrences_and_annotation_exclusions(inputs):
    host = HostReference(reference())
    antigen = replace(inputs.antigens['CTA'], self_reference_excluded_gene_ids=('CTA',))
    match, = host.matches(['SIINFEKLA'], antigen).values()
    assert match.occurs and match.source_provenance_complete
    assert match.reference_sha256 == host.identity
    assert [(s.gene_id, s.transcript_id, s.orf_id, s.reference_occurrence) for s in match.sources] == [
        ('CTA', 'source', 'uORF', 0), ('OTHER', 'other', 'uORF', 1)]
    assert from_native_json(to_native_json(match), type(match)) == match
    annotated = HostReference(reference(extra=False))
    assert not annotated.matches(['SIINFEKLA'], antigen)['SIINFEKLA'].occurs
    assert host.identity != annotated.identity


@pytest.mark.parametrize("kind", ["ERV", "splice"])
def test_self_exclusion_requires_separate_gene_evidence_and_keeps_other_sources(inputs, kind):
    host = HostReference(reference())
    antigen = replace(inputs.antigens[kind], gene_id="CTA")
    decision = antigen.tumor_specificity
    assert not antigen.self_reference_excluded_gene_ids
    with pytest.raises(ValueError, match="Self-reference exclusion"):
        replace(antigen, self_reference_excluded_gene_ids=("CTA",))
    exclusion = replace(decision.evidence_records[0], evidence_kind="self_reference_exclusion", subject_id="CTA")
    for change in ({"sample_id": "other"}, {"subject_id": "OTHER"}, {"passed": False}):
        with pytest.raises(ValueError, match="Self-reference exclusion"):
            replace(antigen, self_reference_excluded_gene_ids=("CTA",), tumor_specificity=replace(
                decision, evidence_records=(*decision.evidence_records, replace(exclusion, **change))))
    reviewed = replace(antigen, self_reference_excluded_gene_ids=("CTA",), tumor_specificity=replace(
        decision, evidence_records=(*decision.evidence_records, exclusion)))
    with pytest.raises(ValueError, match="Self-reference exclusion"):
        replace(reviewed, self_reference_excluded_gene_ids=("OTHER",))
    match = host.matches(["SIINFEKLA"], reviewed)["SIINFEKLA"]
    assert match.occurs and "OTHER" in {s.gene_id for s in match.sources}
    assert not HostReference(reference(extra=False)).matches(["SIINFEKLA"], reviewed)["SIINFEKLA"].occurs


def test_viral_layers_never_count_as_host_self(inputs):
    proteome = reference().with_viral(ProteinSet(
        name='fixture virus', taxon_id=1234,
        proteins=(('viral', 'GILGFVFTL'),), source='synthetic'),
        host_taxon_ids=(9606,), host_source='synthetic')
    host = HostReference(proteome)
    assert any(e.kind == 'viral' for e in host.proteome)
    assert not host.matches(['GILGFVFTL'], inputs.antigens['viral'])['GILGFVFTL'].occurs


def test_snapshot_loading_pins_identity_and_detects_corruption(tmp_path):
    host = HostReference(reference())
    path = tmp_path / 'reference.json.gz'
    host.save(path)
    restored = HostReference.load({'path': path, 'identity': host.identity})
    assert restored.identity == host.identity
    assert restored.proteome.proteins[1].evidence_detail == host.proteome.proteins[1].evidence_detail
    assert restored.proteome.proteins[1].source_binding == 'synthetic binding history'
    with pytest.raises(ValueError, match='declared identity'):
        HostReference.load({'path': path, 'identity': '0' * 64})
    payload = json.loads(gzip.decompress(path.read_bytes()))
    payload['content']['entries'][0]['sequence'] = 'GILGFVFTL'
    path.write_text(json.dumps(payload))
    with pytest.raises(ValueError, match='identity'):
        HostReference.load(path)


def test_legacy_v4_snapshot_keeps_pinned_identity_for_replay(inputs, tmp_path):
    # Frozen by ORFdata 0.35.0 before its public class rename.
    path = Path(__file__).parent / 'data' / 'orfdata_snapshots' / 'v4-host.json'
    identity = '27dc279cae59f2c0ef18ef673cfcdc5759bc46a9f9484351989477a10debda30'
    host = HostReference.load({'path': path, 'identity': identity})
    assert host.identity == identity
    match = host.matches(['SIINFEKLA'], inputs.antigens['viral'])['SIINFEKLA']
    assert match.occurs and match.sources[0].gene_id == 'GENE1'
    replay_path = tmp_path / 'host.json.gz'
    host.save(replay_path)
    assert HostReference.load({'path': replay_path, 'identity': identity}).matches(
        ['SIINFEKLA'], inputs.antigens['viral']) == {'SIINFEKLA': match}


@pytest.mark.parametrize('claim', [dict(host_taxon_id=10090), dict(reference_assembly='GRCm38'),
                                  dict(annotation='ensembl:94'), dict(host_reference_sha256='0' * 64)])
def test_reference_disagreement_fails_early(claim):
    with pytest.raises(ValueError, match='conflicting'):
        HostReference(reference()).validate(InputScope(**claim))


def test_candidate_and_final_product_audit_share_the_exact_reference(inputs):
    peptide = JLF[-9:]
    host = HostReference(reference(sequence=peptide))
    record = jlf_construct()
    candidate = self_reference_matches([peptide], record.assessment_antigen(), host_reference=host)[peptide]
    audit = audit_construct_sequence(record, RecordingPredictor(), host_reference=host)
    final = audit.mhc_assessment.ligands[-1].self_reference_match
    assert final == candidate
    assert final.reference_sha256 == host.identity
    assert {s.orf_id for s in final.sources} == {'', 'uORF'}


@pytest.mark.parametrize('snapshot', [False, True])
def test_final_product_reference_validates_species_and_allows_an_explicit_hla_mouse(monkeypatch, snapshot):
    host = HostReference(reference(species='mouse'))
    reference_args = dict(host_reference=host)
    if not snapshot:
        reference_args = dict(genome=SimpleNamespace(
            species='mus_musculus', reference_name='GRCm38', release=93))
        monkeypatch.setattr('vaxrank.safety_assessment.self_reference_matches',
            lambda peptides, antigen, genome: {p: replace(antigen.self_reference_match(p, False),
                genome_release='93') for p in peptides})
    with pytest.raises(ValueError, match='conflicts with host'):
        audit_construct_sequence(jlf_construct(), RecordingPredictor(), **reference_args)
    audit = audit_construct_sequence(jlf_construct(), RecordingPredictor(),
                                    **reference_args, mhc_species='human')
    assert audit.mhc_status == 'predictions_returned'
    with pytest.raises(ValueError, match='conflicts with mhc_species'):
        audit_construct_sequence(jlf_construct(), RecordingPredictor(),
                                 **reference_args, mhc_species='dog')


def test_manifest_resolves_and_validates_snapshot_declaration(tmp_path):
    path = tmp_path / 'inputs.json'
    path.write_text(json.dumps(dict(schema='vaxrank.input_manifest.v1',
        host_reference='host.json.gz', inputs=[dict(format='antigens', path='antigens.json')])))
    specs = read_input_manifest(path)
    assert specs[0][2]['host_reference'] == str(tmp_path / 'host.json.gz')
    document = json.loads(path.read_text())
    document['host_reference'] = {'path': 'host.json.gz', 'identity': '0' * 64}
    path.write_text(json.dumps(document))
    assert read_input_manifest(path)[0][2]['host_reference']['path'] == str(tmp_path / 'host.json.gz')


def test_cli_predicts_with_snapshot_and_replays_after_relocation(inputs, dependencies, tmp_path, monkeypatch):
    _, _ = dependencies
    monkeypatch.setattr('vaxrank.cli.entry_point.resolve_ensembl_release',
                        lambda args: setattr(args, 'genome', None))
    source = tmp_path / 'source'
    source.mkdir()
    host = HostReference(reference())
    host.save(source / 'host.json.gz')
    replace(inputs, antigens={'viral': inputs.antigens['viral']}).save(source / 'antigens.json')
    manifest = source / 'inputs.json'
    manifest.write_text(json.dumps(dict(schema='vaxrank.input_manifest.v1',
        host_reference='host.json.gz', inputs=[dict(format='antigens', path='antigens.json')])))
    original = tmp_path / 'original'
    original.mkdir()
    saved = original / 'native.tsv'
    run_cli(['--input-manifest', str(manifest), '--mhc-predictor', 'random',
             '--output-epitopes', str(saved), '--no-processing-aware-annotation'])
    dataset = EpitopeDataset.load(saved)
    assert dataset.host_reference.identity == host.identity
    assert all(p.scope.host_reference_sha256 == host.identity for p in dataset.provenance)
    assert all(e.self_reference_match.reference_sha256 == host.identity for e in dataset.epitopes)
    moved = tmp_path / 'moved'
    shutil.copytree(original, moved)
    shutil.rmtree(original)
    shutil.rmtree(source)
    monkeypatch.setattr('mhctools.cli.predictors_from_args', forbidden)
    monkeypatch.setattr('pyensembl.Genome.transcripts', forbidden)
    replay = moved / 'replayed.tsv'
    run_cli(['--external-input', str(moved / 'native.tsv'), '--output-epitopes', str(replay),
             '--no-processing-aware-annotation'])
    restored = EpitopeDataset.load(replay)
    assert restored.host_reference.identity == host.identity
    assert restored.provenance == dataset.provenance
    assert restored.epitopes == dataset.epitopes
    resources = list(moved.glob('replayed.tsv.references/*'))
    assert len(resources) == 1
    resources[0].write_bytes(b'corrupt')
    with pytest.raises(ValueError, match='corrupt'):
        read_reports([('epitopes', replay)])


@pytest.mark.parametrize('reverse', [False, True])
def test_mixed_inputs_inherit_the_saved_snapshot_before_prediction(
        inputs, dependencies, tmp_path, reverse):
    model, _ = dependencies
    host = HostReference(reference())
    predictor = TopiaryPredictor(models=[model])
    saved = tmp_path / 'saved.tsv'
    replace(inputs, antigens={'viral': inputs.antigens['viral']}).predict(
        predictor, host_reference=host).save(saved)
    new = tmp_path / 'new.json'
    replace(inputs, antigens={'mutation': inputs.antigens['mutation']}).save(new)
    entries = [('antigens', new), ('epitopes', saved)]
    if reverse:
        entries.reverse()
    reports = read_reports(entries, antigen_predictor_factory=lambda scope: predictor)
    assert all(report.dataset.host_reference.identity == host.identity for report in reports)
    assert all(report.input_provenance.scope.host_reference_sha256 == host.identity for report in reports)


@pytest.mark.parametrize('snapshot', [False, True])
@pytest.mark.parametrize('saved', [False, True])
@pytest.mark.parametrize('reverse', [False, True])
def test_new_sequences_inherit_pooled_mhc_species_before_validation(
        inputs, dependencies, tmp_path, snapshot, saved, reverse):
    model, genome = dependencies
    genome.species, genome.reference_name = 'mus_musculus', 'GRCm38'
    genome.annotation_name, genome.annotation_version = 'ensembl', '93'
    reference_args = (dict(host_reference=reference(species='mouse')) if snapshot else dict(genome=genome))
    predictor = TopiaryPredictor(models=[model])
    entries = []
    for index, mhc_species in enumerate((None, 'human')):
        source = replace(inputs, antigens={str(index): inputs.antigens['viral']},
            scope=replace(inputs.scope, host_taxon_id=10090, reference_assembly='GRCm38',
                          mhc_species=mhc_species, sample_id=str(index)))
        fmt = 'epitopes' if saved and index else 'antigens'
        path = tmp_path / (str(index) + ('.tsv' if fmt == 'epitopes' else '.json'))
        if fmt == 'epitopes':
            source.predict(predictor, **reference_args).save(path)
        else:
            source.save(path)
        entries.append((fmt, path))
    if reverse:
        entries.reverse()
    reports = read_reports(entries, **reference_args, antigen_predictor_factory=lambda scope: predictor)
    for index, report in enumerate(reports):
        assert report.input_provenance.scope.mhc_species == ('Homo sapiens',)
        output = tmp_path / f'export-{index}.tsv'
        report.dataset.save(output)
        assert read_reports([('epitopes', output)])[0].input_provenance.scope.mhc_species == ('Homo sapiens',)


def test_snapshot_reference_supports_custom_assemblies_through_prediction_and_junctions(inputs, dependencies):
    from vaxrank.input_scope import validate_prediction_species
    model, _ = dependencies
    host = HostReference(reference(assembly='GCF_000001405.40'))
    source = replace(inputs, antigens={'viral': inputs.antigens['viral']},
                     scope=replace(inputs.scope, reference_assembly=host.scope.reference_assembly))
    dataset = source.predict(TopiaryPredictor(models=[model]), host_reference=host)
    args = SimpleNamespace(_design_dataset=dataset, _input_species_scope={})
    scope = validate_prediction_species(args, [], dataset.provenance[0].scope.mhc_alleles, 'Junction')
    assert scope.host_reference_sha256 == host.identity


def test_snapshot_supplies_species_metadata_without_an_alias_registry_entry(inputs, dependencies, tmp_path):
    from vaxrank.external_rescoring import prepare_reports
    model, _ = dependencies
    base = reference()
    context = ReferenceContext(9544, 'macaca_mulatta', 'Mmul_10', 'refseq', '103')
    host = HostReference(Proteome(context, [replace(e, taxon_id=9544) for e in base.proteins]))
    model.alleles = ['Mamu-A*01:01']
    source = replace(inputs, antigens={'viral': inputs.antigens['viral']}, scope=replace(inputs.scope,
        reference_assembly='Mmul_10', annotation='refseq:103', mhc_alleles=tuple(model.alleles)))
    dataset = source.predict(TopiaryPredictor(models=[model]), host_reference=host)
    saved = tmp_path / 'macaque.tsv'
    dataset.save(saved)
    _, frame, _ = prepare_reports([('epitopes', saved)])
    assert frame.attrs['epitope_dataset'].host_reference.identity == host.identity
    predictor = RecordingPredictor()
    original = predictor.predict_from_named_sequences
    predictor.predict_from_named_sequences = lambda sequences: original(sequences).assign(allele='Mamu-A*01:01')
    assert audit_construct_sequence(jlf_construct(), predictor, host_reference=host).mhc_status == 'predictions_returned'


def test_conflicting_snapshots_fail_before_predictor(inputs, dependencies, tmp_path):
    model, _ = dependencies
    paths = []
    for index, extra in enumerate((False, True)):
        path = tmp_path / f'{index}.tsv'
        replace(inputs, antigens={'viral': inputs.antigens['viral']}).predict(
            TopiaryPredictor(models=[model]), host_reference=reference(extra=extra)).save(path)
        paths.append(('epitopes', path))
    with pytest.raises(ValueError, match='conflicting host_reference'):
        read_reports(paths, antigen_predictor_factory=forbidden)


def test_host_snapshot_rejects_wrong_species_before_predictor(inputs, tmp_path):
    path = tmp_path / 'input.json'
    inputs.save(path)
    with pytest.raises(ValueError, match='conflicting reference_assembly'):
        read_reports([('antigens', path)], host_reference=reference(species='mouse'),
                     antigen_predictor_factory=forbidden)


def test_unpinned_prediction_evidence_cannot_change_self_reference_on_reload(inputs, dependencies, tmp_path):
    model, genome = dependencies
    saved = tmp_path / 'old.tsv'
    inputs.predict(TopiaryPredictor(models=[model]), genome=genome).save(saved)
    with pytest.raises(ValueError, match='saved predictions have no host_reference'):
        read_reports([('epitopes', saved)], host_reference=reference())


@pytest.mark.parametrize('assembly', ['GRCh38', 'custom-human-assembly'])
@pytest.mark.parametrize('modality', ['peptide', 'mrna'])
def test_product_design_with_snapshot_replays_offline(
        inputs, dependencies, tmp_path, monkeypatch, modality, assembly):
    monkeypatch.setattr('vaxrank.cli.entry_point.resolve_ensembl_release',
                        lambda args: setattr(args, 'genome', None))
    source = tmp_path / 'viral.json'
    replace(inputs, antigens={'viral': inputs.antigens['viral']},
            scope=replace(inputs.scope, reference_assembly=assembly)).save(source)
    snapshot = tmp_path / 'host.json.gz'
    HostReference(reference(assembly=assembly)).save(snapshot)
    original = tmp_path / 'original'
    run_cli(['--input-antigens', str(source), '--host-reference', str(snapshot),
             '--mhc-predictor', 'random'] + design_options(original, modality))
    saved = original / 'candidate_predictions.parquet'
    assert EpitopeDataset.load(saved).host_reference is not None
    source.unlink()
    snapshot.unlink()
    monkeypatch.setattr('mhctools.cli.predictors_from_args', forbidden)
    monkeypatch.setattr('pyensembl.Genome.transcripts', forbidden)
    replay = tmp_path / 'replay'
    run_cli(['--external-input', str(saved), '--output-dir', str(replay),
             '--no-processing-aware-annotation', '--pdf-backend', 'weasyprint'])
    assert (replay / 'manifest.json').read_bytes() == (original / 'manifest.json').read_bytes()
    for fasta in original.glob('*.fasta'):
        assert (replay / fasta.name).read_bytes() == fasta.read_bytes()


def test_reference_identity_invalidates_assembly_even_with_identical_sequences(tmp_path):
    from types import SimpleNamespace
    from vaxrank.construct_replay import _assembly_identity
    from vaxrank.peptide import PeptideConstructConfig
    from vaxrank.native_references import NativeReferences

    host = reference()
    changed = Proteome(host.reference, host.proteins, [
        *host.layers, dict(role='filter', description='different explicit selection', removed=0)])
    dataset = SimpleNamespace(host_reference=HostReference(host),
                              _assembly_references=NativeReferences(tmp_path / 'native.tsv'))
    args = SimpleNamespace(_design_dataset=dataset, _construct_policy={})
    before = _assembly_identity(args, [], PeptideConstructConfig(), None)
    dataset.host_reference = HostReference(changed)
    assert _assembly_identity(args, [], PeptideConstructConfig(), None) != before


def _naive_host_matches(host, peptides, antigen):
    from vaxrank.vaccine_antigen import SelfReferenceMatch

    peptides = tuple(dict.fromkeys(peptides))
    if not peptides:
        return {}
    sources = {peptide: [] for peptide in peptides}
    excluded = set(antigen.self_reference_excluded_gene_ids)
    for sequence, records in host._sources:
        retained = tuple(r for r in records if r.orf_id or r.gene_id not in excluded)
        for peptide in peptides:
            if peptide in sequence:
                sources[peptide].extend(retained)
    return {
        peptide: SelfReferenceMatch(
            peptide=peptide,
            occurs=bool(records),
            antigen_kind=antigen.kind,
            excluded_gene_ids=antigen.self_reference_excluded_gene_ids,
            sources=tuple(records),
            source_provenance_complete=True,
            genome_release=str(host.proteome.reference.annotation_version or ''),
            reference_sha256=host.identity,
        )
        for peptide, records in sources.items()
    }


def test_indexed_host_matches_exact_equivalence_across_exclusions_and_edge_cases(inputs):
    """#646: Aho-Corasick + cached per-peptide lookup matches naive scan identically."""
    context = ReferenceContext(9606, 'homo_sapiens', 'GRCh38', 'ensembl', '93')

    def occ(tx, gene, seq):
        return Occurrence(tx, gene, gene, 'protein_coding', '1', '+', 0,
                          len(seq) * 3, ((1, len(seq) * 3),), False)

    # Include repeated motif inside one sequence, overlapping motifs, shared sequence across
    # annotated + extra_orf, and a viral sequence that must never count as host self.
    s1 = 'MASIINFEKLGGSIINFEKLAA'
    s2 = 'GILGFVFTLWWWSIINFEK'
    s3 = 'MASIINFEKLGGSIINFEKLAA'
    entries = [
        ProteinSequence('P1', s1, 'annotated', 9606, 'ensembl:93',
                        occurrences=(occ('T1', 'G1', s1), occ('T2', 'G2', s1))),
        ProteinSequence('P2', s2, 'annotated', 9606, 'ensembl:93',
                        occurrences=(occ('T3', 'G1', s2),)),
        ProteinSequence('U1', s3, 'extra_orf', 9606, 'catalog:fixture',
                        orf_type='uORF', evidence=('ribosome',),
                        occurrences=(occ('T4', 'G1', s3),),
                        source_transcript_id='T1'),
    ]
    layers = [
        dict(role='host', kind='annotated', source='ensembl:93', reference=context.key),
        dict(role='host', kind='extra_orf', source='catalog:fixture',
             reference=context.key, evidence={'kind': 'ribosome'}),
    ]
    proteome = Proteome(context, entries, layers).with_viral(
        ProteinSet(
            name='fixture virus',
            taxon_id=1234,
            proteins=(('V1', 'VIRALNKMER'),),
            source='viral:fixture',
        ),
        host_taxon_ids=(9606,),
        host_source='viral:fixture',
    )
    host = HostReference(proteome)

    query_peptides = [
        'SIINFEKL',
        'SIINFEK',
        'GILGFVFTL',
        'LGGS',
        'VIRALNKMER',
        'YYYYYYYYY',
        'SIINFEKL',  # duplicate
    ]

    antigen_none_excluded = replace(inputs.antigens['CTA'], self_reference_excluded_gene_ids=())
    antigen_g1_excluded = replace(inputs.antigens['CTA'], self_reference_excluded_gene_ids=('G1',))
    antigen_both_excluded = replace(inputs.antigens['CTA'], self_reference_excluded_gene_ids=('G1', 'G2'))

    for antigen in (antigen_none_excluded, antigen_g1_excluded, antigen_both_excluded):
        # Batch multi-peptide query (exercises Aho-Corasick first, then cache on reuse)
        got_batch = host.matches(query_peptides, antigen)
        expected = _naive_host_matches(host, query_peptides, antigen)
        assert got_batch == expected

    # Single-peptide fast path on a fresh HostReference
    fresh_host = HostReference(proteome)
    for pep in ('SIINFEKL', 'GILGFVFTL', 'YYYYYYYYY', 'VIRALNKMER'):
        assert fresh_host.matches([pep], antigen_g1_excluded) == _naive_host_matches(
            fresh_host, [pep], antigen_g1_excluded
        )


def test_indexed_host_matches_scales_on_multi_thousand_protein_inventory(inputs):
    """#646: multi-peptide batch query over thousands of proteins runs fast and caches hits."""
    import time

    context = ReferenceContext(9615, 'canis_lupus_familiaris', 'CanFam3.1', 'refseq', '106')
    alphabet = 'ACDEFGHIKLMNPQRSTVWY'
    entries = []
    for idx in range(2500):
        # Deterministic 300-aa synthetic proteins with planted unique motifs.
        body = (alphabet[(idx % 20):] + alphabet[:(idx % 20)]) * 15
        seq = f'{body[:120]}K{alphabet[idx % 20]}{alphabet[(idx // 20) % 20]}{alphabet[(idx // 400) % 20]}FEKL{body[128:]}'
        occ = Occurrence(f'TX{idx}', f'G{idx}', f'G{idx}', 'protein_coding', '1', '+', 0,
                         len(seq) * 3, ((1, len(seq) * 3),), False)
        entries.append(ProteinSequence(f'XP_{idx}', seq, 'annotated', 9615, 'refseq:106', occurrences=(occ,)))
    layers = [dict(role='host', kind='annotated', source='refseq:106', reference=context.key)]
    host = HostReference(Proteome(context, entries, layers))

    peptides = [entries[i].sequence[120:129] for i in range(0, 2500, 12)] + ['WWWWWWWWW']
    antigen = replace(inputs.antigens['CTA'], self_reference_excluded_gene_ids=())

    t0 = time.monotonic()
    first = host.matches(peptides, antigen)
    cold_s = time.monotonic() - t0

    t1 = time.monotonic()
    second = host.matches(peptides, replace(antigen, self_reference_excluded_gene_ids=('G0',)))
    warm_s = time.monotonic() - t1

    assert first[peptides[0]].occurs is True
    assert first['WWWWWWWWW'].occurs is False
    assert second[peptides[0]].occurs is False  # G0 excluded on second call
    assert cold_s < 5.0
    assert warm_s < 0.5
