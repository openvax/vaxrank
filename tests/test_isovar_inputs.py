"""Producer contract replay, evidence gates and the common CLI/design path."""

from dataclasses import asdict, replace
from copy import deepcopy
from hashlib import sha256
from pathlib import Path
import gzip
import json

import pytest
from isovar import AlleleRead, ReadEvidence
from orfdata import TranscriptORF
from pyensembl import Genome
from pyensembl.species import find_species_by_name
from varcode import Variant

from vaxrank import (
    AntigenDataset, antigens_from_isovar,
    load_isovar_input,
)
from vaxrank.isovar_input import reconstruct_isovar_antigens
from vaxrank.isovar_options import IsovarAdmission, IsovarSourceOptions
from vaxrank.cli.entry_point import run_cli
from vaxrank.config.loader import load_vaxrank_config
from vaxrank.epitope_dataset import EpitopeDataset
from vaxrank.input_scope import InputScope, read_input_manifest
from vaxrank.isovar_input import ISOVAR_INPUT_SCHEMA
from vaxrank.vaccine_antigen import TumorSpecificityAttestation
from . import test_antigen_input


DATA = Path(__file__).parent / 'data/isovar'
dependencies = test_antigen_input.dependencies
inputs = test_antigen_input.inputs
MANIFEST = json.loads((DATA / 'manifest.json').read_text())


def result(name):
    raw = gzip.decompress((DATA / (name + '.json.gz')).read_bytes())
    assert sha256(raw).hexdigest() == MANIFEST['files'][name]['sha256']
    return json.loads(raw)


def attestation():
    return TumorSpecificityAttestation(status='admitted', evidence_kind='synthetic_test_assertion',
        evidence_source=__name__, patient_specific=True, rationale_code='test_only')


@pytest.mark.parametrize('name', MANIFEST['files'])
def test_every_released_result_preserves_source_and_all_decisions(name, tmp_path):
    producer = result(name)
    dataset = antigens_from_isovar(producer)
    assert all(not a.tumor_specificity.admits_construct for a in dataset.antigens.values())
    evidence, = dataset.source_evidence.values()
    assert evidence['isovar_result'] == producer
    assert len(evidence['decisions']) == len(dataset.antigens)
    identity, = dataset.source_evidence
    assert all(dict(a.source_metadata)['isovar_evidence_id'] == identity for a in dataset.antigens.values())
    assert all('isovar_result' not in dict(a.source_metadata) for a in dataset.antigens.values())
    path = tmp_path / 'antigens.json'
    dataset.save(path)
    assert AntigenDataset.load(path) == dataset
    producer['source'] = 'changed after adaptation'
    assert evidence['isovar_result'] != producer


def test_ncorf_masks_synonymous_and_tiled_support():
    dataset = antigens_from_isovar(result('ncorf'), tumor_specificity=attestation())
    antigen, = dataset.antigens.values()
    assert antigen.tumor_specificity.admits_construct
    assert antigen.amino_acids == 'MAAAAAVAAAA'
    assert [(i.start, i.end) for i in antigen.targetable_mask.intervals] == [(6, 7)]
    assert antigen.transcript_ids == ('T',) and antigen.protein_ids == ('noncoding_orf',)
    synonymous, = antigens_from_isovar(result('synonymous'), tumor_specificity=attestation()).antigens.values()
    assert not synonymous.targetable_mask.intervals and not synonymous.tumor_specificity.admits_construct
    tiled = antigens_from_isovar(result('tiled'), tumor_specificity=attestation())
    for a in tiled.antigens.values():
        coding = json.loads(dict(a.source_metadata)['isovar_candidate'])['coding_support']
        if json.loads(dict(a.source_metadata)['isovar_candidate'])['sequence_extent'] == 'complete_coding_candidate':
            assert coding['single_read_span_support']['fragments'] == 0
        assert coding['fully_tiled']


def test_supported_local_ncorfs_keep_all_real_colo829_alternatives():
    producer = result('colo829_dynll2')
    default = antigens_from_isovar(producer, tumor_specificity=attestation())
    assert len(default.antigens) == len(producer['protein_candidates']) == 300
    assert any(a.tumor_specificity.admits_construct for a in default.antigens.values())
    relaxed = antigens_from_isovar(producer, tumor_specificity=attestation(),
                                  options=IsovarSourceOptions(admission=IsovarAdmission(
                                      allow_partial=True)))
    assert set(relaxed.antigens) == set(default.antigens)
    assert relaxed.antigens == default.antigens
    strict = antigens_from_isovar(producer, somatic=True,
                                  options={'admission': {'allow_partial': False}})
    assert not any(a.tumor_specificity.admits_construct for a in strict.antigens.values())
    relaxed = antigens_from_isovar(producer, tumor_specificity=attestation(),
                                  options=IsovarSourceOptions(admission=IsovarAdmission(
                                      allow_partial=True, allow_ambiguous=True)))
    assert any(a.tumor_specificity.admits_construct for a in relaxed.antigens.values())
    assert all(a.gene_name == 'DYNLL2' and a.transcript_ids for a in relaxed.antigens.values())


def test_ncorf_frame_identity_is_independent_of_window_cropping():
    producer = result('ncorf')
    original, = producer['protein_candidates']
    cropped = deepcopy(original)
    # The producer frames each candidate separately. Removing noncoding
    # prefix changes local offsets, but cannot change the observed codons.
    cropped['candidate_id'] += ':rebased-window'
    cropped['nucleotide_sequence'] = cropped['nucleotide_sequence'][1:]
    for key in ('coding_interval', 'variant_cdna_interval'):
        cropped[key] = [value - 1 for value in cropped[key]]
    producer['protein_candidates'].append(cropped)
    producer['models'][0]['candidate_ids'].append(cropped['candidate_id'])
    dataset = antigens_from_isovar(producer, tumor_specificity=attestation())
    assert len(dataset.antigens) == 2
    assert {a.amino_acids for a in dataset.antigens.values()} == {original['protein_sequence']}
    assert all(a.tumor_specificity.admits_construct for a in dataset.antigens.values())
    phases = {json.loads(dict(a.source_metadata)['isovar_candidate'])['variant_codon_phase']
              for a in dataset.antigens.values()}
    assert phases == {1}


def test_sv_annotated_and_exploratory_frames_keep_junction_masks():
    producer = result('sv')
    dataset = antigens_from_isovar(producer, tumor_specificity=attestation(),
        options={'admission': {'allow_partial': True, 'allow_ambiguous': True, 'min_fragments': 1}})
    assert len(dataset.antigens) == 6
    antigen, = [a for key, a in dataset.antigens.items() if ':translation:' in key]
    translation, = producer['paths'][0]['translations']
    junction, = producer['paths'][0]['junctions']
    for start in range(len(antigen.amino_acids) - 8):
        expected = any(3 * start < b - translation['translation_start'] < 3 * (start + 9)
                       for b in junction['query_interval'])
        assert antigen.interval_is_targetable(start, start + 9) == expected
    assert antigen.kind == 'SV' and antigen.transcript_ids == ('D-201',)


def measured_occurrences(second=True):
    """Build a two-path isovar.sv_rna_candidates.v5 payload sharing one exploratory ORF."""
    producer = deepcopy(result('sv'))
    obs_keys = sorted(producer['observations'])[:2]
    producer['observations'][obs_keys[0]]['identity'] = ['rg', 'fragment-A', 64]
    producer['observations'][obs_keys[1]]['identity'] = ['rg', 'fragment-B', 64]
    path0 = deepcopy(producer['paths'][0])
    path0['translations'] = []
    orf = deepcopy(path0['exploratory_orfs']['candidates'][0])
    path0['exploratory_orfs']['candidates'] = [orf]
    path1 = deepcopy(path0)
    path1['path_id'] = path0['path_id'] + ':alt'
    for path, keys in ((path0, obs_keys), (path1, obs_keys[:1] if second else [])):
        path['exploratory_orfs']['candidates'][0]['full_interval_support']['witnesses'] = [
            {
                'observation': key,
                'observation_interval': [0, 100],
                'original_query_interval': [0, 100],
                'junction_links': [],
            }
            for key in keys
        ]
    producer['paths'] = [path0, path1]
    return producer


def test_exported_sv_occurrences_do_not_borrow_union_support():
    import isovar

    cset_dict = isovar.candidates_from_result(measured_occurrences()).to_dict()
    for candidate in cset_dict['candidates']:
        candidate['rna_support'] = None
    dataset = antigens_from_isovar(cset_dict, tumor_specificity=attestation(),
        options={'admission': {'allow_ambiguous': True, 'allow_partial': True, 'min_fragments': 1}})
    assert len(dataset.antigens) == 2
    assert all('rna_fragment_support_unavailable' in a.tumor_specificity.rationale_code
               for a in dataset.antigens.values())


def test_measured_sv_placements_use_their_own_support_and_keep_admission_gates():
    producer = measured_occurrences()
    dataset = antigens_from_isovar(producer, tumor_specificity=attestation(),
        options={'admission': {'allow_ambiguous': True, 'allow_partial': True, 'min_fragments': 2}})
    supports = []
    admitted = []
    unions = []
    for antigen in dataset.antigens.values():
        candidate = json.loads(dict(antigen.source_metadata)['isovar_candidate'])
        supports.append(candidate['occurrence_rna_support']['fragments'])
        unions.append(candidate['rna_support']['fragments'])
        admitted.append(antigen.tumor_specificity.admits_construct)
    assert supports == [2, 1] and unions == [2, 2] and admitted == [True, False]
    assert not any(a.tumor_specificity.admits_construct
                   for a in antigens_from_isovar(producer).antigens.values())
    for path in producer['paths']:
        path['frame_status'] = 'no_gene_anchor'
    assert not any(a.tumor_specificity.admits_construct for a in
                   antigens_from_isovar(producer, tumor_specificity=attestation()).antigens.values())


def test_measured_empty_sv_support_is_zero_and_not_unknown():
    from topiary import fragments_from_isovar

    fragments = fragments_from_isovar(measured_occurrences(second=False))
    assert [f.n_rna_alt_fragments_supporting_protein_sequence for f in fragments] == [2, 0]


def test_partially_measured_export_preserves_unmeasured_alternative():
    import isovar
    from topiary import fragments_from_isovar

    cset_dict = isovar.candidates_from_result(measured_occurrences()).to_dict()
    cset_dict['candidates'][1]['rna_support'] = None
    fragments = fragments_from_isovar(cset_dict)
    assert [f.n_rna_alt_fragments_supporting_protein_sequence for f in fragments] == [2, None]
    cset_dict['candidates'][1]['rna_support'] = 'not-a-dict'
    with pytest.raises((AttributeError, TypeError, ValueError)):
        antigens_from_isovar(cset_dict)


@pytest.mark.parametrize('field,value', [
    ('evidence_scope', ['another-patient', 'another-library']),
    ('reads', True), ('fragments', 99), ('evidence_set_id', 'different'),
    ('read_ids', ['duplicate', 'duplicate']),
])
def test_inconsistent_measured_support_fails_without_union_fallback(field, value):
    import isovar

    cset_dict = isovar.candidates_from_result(measured_occurrences()).to_dict()
    eid = next(iter(cset_dict['evidence_sets']))
    cset_dict['evidence_sets'][eid][field] = value
    with pytest.raises(ValueError):
        antigens_from_isovar(cset_dict)


def test_fresh_raw_and_offline_sv_exports_have_the_same_placement_support():
    import isovar
    from topiary import fragments_from_isovar

    raw = result('sv')
    # Standalone isovar.sv_rna_orfs.v4 exports were retired in isovar>=2.0.
    retired_v4 = isovar.export_sv_rna_orfs(raw)
    with pytest.raises(ValueError, match='Unsupported Isovar result schema'):
        antigens_from_isovar(retired_v4)

    # Unified RNACandidateSet offline export preserves exact placement support.
    offline_dict = isovar.candidates_from_result(raw).to_dict()
    offline = [
        f for f in fragments_from_isovar(offline_dict)
        if ':occurrence:' in f.annotations.get('isovar_candidate_id', '')
    ]
    raw_occurrences = [
        f for f in fragments_from_isovar(raw)
        if ':occurrence:' in f.annotations.get('isovar_candidate_id', '')
    ]
    assert [f.n_rna_alt_fragments_supporting_protein_sequence for f in offline] == [
        f.n_rna_alt_fragments_supporting_protein_sequence for f in raw_occurrences
    ]
    assert all(f.n_rna_alt_fragments_supporting_protein_sequence is not None for f in offline)


def test_isoform_reference_only_never_becomes_observed_protein():
    dataset = antigens_from_isovar(result('isoforms'), tumor_specificity=attestation())
    assert len(dataset.antigens) == 2
    assert sum(a.tumor_specificity.admits_construct for a in dataset.antigens.values()) == 1
    partial = antigens_from_isovar(result('isoforms_partial'), tumor_specificity=attestation(),
                                 options={'admission': {'allow_partial': True}})
    for a in partial.antigens.values():
        evidence = json.loads(dict(a.source_metadata)['isovar_candidate'])
        if evidence['origin'] == 'reference_model':
            assert not a.tumor_specificity.admits_construct
            assert 'coding_interval_not_observed' in a.tumor_specificity.rationale_code
        assert a.kind == 'isoform' and a.gene_id == 'G'


def test_viral_coding_keeps_foreign_source_and_partial_boundaries():
    dataset = antigens_from_isovar(result('viral'), tumor_specificity=attestation())
    e7, = [a for a in dataset.antigens.values() if 'NP_041326.1' in a.protein_ids]
    assert len(e7.amino_acids) == 98
    assert e7.kind == 'viral' and e7.species and e7.species != 'homo_sapiens'
    assert e7.tumor_specificity.admits_construct
    evidence = json.loads(dict(e7.source_metadata)['isovar_candidate'])
    assert evidence['reference_orfs'][0]['protein_matches_reference'] is True
    partial, = antigens_from_isovar(result('viral_partial'), tumor_specificity=attestation(),
        options={'admission': {'allow_partial': False}}).antigens.values()
    assert not partial.tumor_specificity.admits_construct
    assert partial.amino_acids.startswith('L') and len(partial.amino_acids) == 20


def test_invalid_translation_reference_attestations_and_controls_fail():
    damaged = result('ncorf')
    damaged['protein_candidates'][0]['protein_sequence'] = 'WRONG'
    with pytest.raises(ValueError, match='disagree'):
        antigens_from_isovar(damaged)
    with pytest.raises(ValueError, match='reference assemblies'):
        antigens_from_isovar(result('ncorf'), scope=InputScope(reference_assembly='other'))
    with pytest.raises(ValueError, match='unknown Isovar candidates'):
        antigens_from_isovar(result('ncorf'), candidate_attestations={'typo': attestation()})
    with pytest.raises(ValueError, match='saved Isovar result'):
        antigens_from_isovar(result('ncorf'), options={'reads': {'min_mapping_quality': 10}})
    with pytest.raises(ValueError, match='positive integer'):
        IsovarAdmission(min_fragments=0)
    import msgspec

    with pytest.raises((ValueError, msgspec.ValidationError), match='unknown field'):
        antigens_from_isovar(result('ncorf'), options={'admission': {'allow_partal': True}})
    for malformed in (False, [], {'admission': {'min_fragments': True}}):
        with pytest.raises((ValueError, msgspec.ValidationError)):
            antigens_from_isovar(result('ncorf'), options=malformed)


@pytest.fixture
def variant_inputs(tmp_path, request):
    # Tiny noncoding transcript adapted from Isovar's Apache-2.0 regression.
    parameter = getattr(request, 'param', 'GCC')
    competing = parameter == 'competing_frames'
    sequence = ('C' * 15 + 'ATGAATG' + 'GCC' * 10 + 'TAACCTAA' + 'G' * 15 if competing else
                'C' * 15 + 'ATG' + 'GCC' * 3 + parameter + 'GCC' * 6 + 'TAA' + 'G' * 15)
    attrs = 'gene_id "G"; gene_name "NONCODING"; transcript_id "T"; gene_biotype "lncRNA"; transcript_biotype "lncRNA";'
    gtf, fasta = tmp_path / 'reference.gtf', tmp_path / 'reference.fa'
    gtf.write_text(''.join(f'1\ttest\t{kind}\t100\t{99 + len(sequence)}\t.\t+\t.\t{attrs}{extra}\n'
                           for kind, extra in [('gene', ''), ('transcript', ''),
                                                ('exon', ' exon_id "E"; exon_number "1";')]))
    fasta.write_text('>T\n' + sequence + '\n')
    genome = Genome('test_assembly', 'test_annotation', '1', gtf_path_or_url=str(gtf),
                    transcript_fasta_paths_or_urls=[str(fasta)], cache_directory_path=str(tmp_path))
    genome.species = find_species_by_name('homo_sapiens')
    genome.index()
    reference = TranscriptORF.at(genome.transcript_by_id('T'), 15,
                                 orf_id='noncoding_orf', source='synthetic')
    references = [reference]
    if competing:
        references.append(TranscriptORF.at(genome.transcript_by_id('T'), 19,
            orf_id='shifted_orf', source='synthetic'))
    variant = Variant('1', 134, sequence[34], 'T', genome)
    reads = [AlleleRead(sequence[:34], 'T', sequence[35:], name='read' + str(i),
                       reference_blocks=[(0, len(sequence), 99, 99 + len(sequence))]) for i in range(2)]
    yield dict(variant=variant, read_evidence=ReadEvidence.from_variant_and_allele_reads(variant, reads),
               reference_orfs=references, sample_id='sample', source='synthetic')
    genome.close()


def start_region_result(inputs, offset):
    """Move the fixture's focal substitution to the reference start region."""
    from isovar import reconstruct_variant_orfs

    reference, = inputs['reference_orfs']
    sequence = reference.transcript.sequence
    var = Variant('1', 100 + offset, sequence[offset], 'T', inputs['variant'].genome)
    reads = [AlleleRead(sequence[:offset], 'T', sequence[offset + 1:], name='read' + str(i),
                        reference_blocks=[(0, len(sequence), 99, 99 + len(sequence))]) for i in range(2)]
    return reconstruct_variant_orfs(**dict(
        inputs, variant=var, read_evidence=ReadEvidence.from_variant_and_allele_reads(var, reads)))


def test_paired_initiation_follows_model_and_rna_candidate(variant_inputs, tmp_path):
    from vaxrank.antigen_biology import antigen_biology
    from vaxrank.antigen_report import antigen_evidence_sections

    producer = start_region_result(variant_inputs, 18)
    model, = producer['models']
    # A distinct reference model must not supply a comparison based on ORF name alone.
    producer['models'].insert(0, dict(model, model_id='other', candidate_ids=[], state='unresolved',
                                      dna_initiation={'reason': 'reference_allele_mismatch'}))
    dataset = antigens_from_isovar(producer)
    path = tmp_path / 'antigens.json'
    dataset.save(path)
    loaded = AntigenDataset.load(path)
    assert loaded.antigens
    for antigen in loaded.antigens.values():
        facts = dict(antigen_biology(antigen)['facts'])
        assert facts['Varcode DNA initiation'] == 'reference 98, mutant 78, change -20 (relative reporter units, noderer2014)'
        assert facts['Isovar RNA initiation'].startswith('focal allele restored 98, observed allele 78, change -20')
        details, = [dict(s['rows']) for s in antigen_evidence_sections(antigen)
                    if s['title'].startswith('Candidate RNA and coding evidence')]
        assert '95% bounds 89 to 108' in details['RNA with focal allele restored']
        assert '95% bounds 71 to 86' in details['RNA with observed allele']
        assert 'RNA path identity' not in details
        assert not antigen.tumor_specificity.admits_construct


@pytest.mark.parametrize('variant_inputs', ['competing_frames'], indirect=True)
def test_competing_frames_remain_ambiguous_after_window_rebasing(variant_inputs):
    from isovar import reconstruct_variant_orfs
    producer = reconstruct_variant_orfs(**variant_inputs)
    groups = {}
    for row in producer['protein_candidates']:
        groups.setdefault(row['rna_candidate_id'], []).append(row)
    competing = next(rows for rows in groups.values() if len({r['model_id'] for r in rows}) == 2)
    assert len(competing) == 2
    # Same producer proteins and mutation positions, with all noncoding prefix
    # removed. Their local coding starts now coincide despite distinct frames.
    for row in producer['protein_candidates']:
        prefix = row['coding_interval'][0]
        row['nucleotide_sequence'] = row['nucleotide_sequence'][prefix:]
        for key in ('coding_interval', 'variant_cdna_interval'):
            row[key] = [value - prefix for value in row[key]]
    dataset = antigens_from_isovar(producer, tumor_specificity=attestation(),
                                   options={'admission': {'allow_partial': True}})
    assert all(dataset.antigens[row['candidate_id']].tumor_specificity.admits_construct for row in competing)
    assert all(json.loads(dict(dataset.antigens[row['candidate_id']].source_metadata)[
        'isovar_candidate'])['competing_reference_frames'] == 2 for row in competing)
    relaxed = antigens_from_isovar(producer, tumor_specificity=attestation(),
        options={'admission': {'allow_partial': True, 'allow_ambiguous': True}})
    assert all(relaxed.antigens[row['candidate_id']].tumor_specificity.admits_construct for row in competing)


def test_live_python_api_uses_owner_controls_and_records_versions(variant_inputs):
    from vaxrank.antigen_biology import antigen_biology
    dataset = reconstruct_isovar_antigens('variant_orfs', inputs=variant_inputs,
        options={'protein': {'min_variant_sequence_coverage': 1, 'protein_sequence_preference': 'support'}},
        tumor_specificity=attestation())
    antigen, = dataset.antigens.values()
    assert antigen.tumor_specificity.admits_construct and antigen.amino_acids == 'MAAAAAVAAAA'
    facts = dict(antigen_biology(antigen)['facts'])
    assert 'change 0 (' in facts['Isovar RNA initiation']
    assert 'Varcode DNA initiation' not in facts
    evidence, = dataset.source_evidence.values()
    assert evidence['reconstruction']['controls']['protein']['min_variant_sequence_coverage'] == 1
    assert evidence['reconstruction']['controls']['protein']['max_protein_sequences_per_variant'] == 0
    assert evidence['reconstruction']['versions']['isovar']
    reference, = (m['reference'] for m in evidence['isovar_result']['models'])
    assert reference['resolved_transcript']['strand'] == '+'
    assert json.loads(dict(antigen.source_metadata)['isovar_candidate'])['reference_strand'] == '+'
    with pytest.raises(ValueError, match='unknown or inapplicable'):
        reconstruct_isovar_antigens('variant_orfs', inputs=variant_inputs, options={'protein': {'bogus': 1}})
    with pytest.raises(ValueError, match='ReadEvidence'):
        reconstruct_isovar_antigens('variant_orfs', inputs=variant_inputs,
                                    options={'reads': {'min_mapping_quality': 10}})


def test_manifest_yaml_cli_override_contract_and_relative_result(tmp_path):
    producer = tmp_path / 'producer.json'
    producer.write_text(json.dumps(result('colo829_dynll2')))
    path = tmp_path / 'source.json'
    path.write_text(json.dumps(dict(schema=ISOVAR_INPUT_SCHEMA, result=producer.name,
                                  tumor_specificity=asdict(attestation()))))
    from vaxrank.cli.arg_parser import choose_arg_parser
    argv = ['--input-isovar', str(path), '--set', 'isovar.sources.variant_orfs.admission.allow_partial=true']
    args = choose_arg_parser(argv).parse_args(argv)
    config = load_vaxrank_config(args)
    adapted = load_isovar_input(path, configured_sources=config['isovar']['sources'])
    direct = antigens_from_isovar(result('colo829_dynll2'), tumor_specificity=attestation(),
                                 options={'admission': {'allow_partial': True}})
    assert adapted == direct
    manifest = tmp_path / 'manifest.yaml'
    manifest.write_text('schema: vaxrank.input_manifest.v1\ninputs:\n'
                        '  - format: isovar\n    path: source.json\n'
                        '    isovar:\n      admission:\n        allow_partial: false\n')
    fmt, resolved_path, scope = read_input_manifest(manifest)[0]
    assert fmt == 'isovar' and resolved_path == str(path)
    overridden = load_isovar_input(path, options=scope['isovar'], configured_sources=config['isovar']['sources'])
    assert not any(a.tumor_specificity.admits_construct for a in overridden.antigens.values())


@pytest.mark.parametrize('name', ['ncorf', 'unresolved', 'start_loss', 'paired'])
def test_shared_cli_native_export_report_and_offline_replay(name, tmp_path, dependencies, monkeypatch, variant_inputs):
    path = tmp_path / (name + '.json')
    offsets = {'start_loss': 15, 'paired': 18}
    producer = start_region_result(variant_inputs, offsets[name]) if name in offsets else result(name)
    # Bind the synthetic producer to the shared deterministic host fixture.
    producer['variant']['reference_name'] = 'GRCh38'
    path.write_text(json.dumps(dict(schema=ISOVAR_INPUT_SCHEMA, result=producer,
        tumor_specificity=asdict(attestation()), scope=dict(patient_id='patient', sample_id='sample',
        reference_assembly='GRCh38', annotation='ensembl:93', mhc_alleles=['HLA-A*02:01', 'HLA-B*07:02']))))
    native, exported, ascii_path = tmp_path / 'predictions.tsv', tmp_path / 'antigens.json', tmp_path / 'report.txt'
    run_cli(['--input-isovar', str(path), '--mhc-predictor', 'random', '--ensembl-release', '93',
             '--output-antigens', str(exported), '--output-epitopes', str(native),
             '--output-ascii-report', str(ascii_path), '--report-candidate-details', '--no-processing-aware-annotation',
             '--vaccine-peptide-length', '10', '--config-text', 'epitopes.score_expr=1.0',
             '--config-text', 'vaccine_peptides.combined_score_expr=target_epitope_score'])
    dataset = AntigenDataset.load(exported)
    assert len(dataset.antigens) == len(producer['protein_candidates'])
    assert dataset.source_evidence
    saved = EpitopeDataset.load(native)
    assert AntigenDataset.from_epitope_dataset(saved).source_evidence == dataset.source_evidence
    assert ascii_path.exists()
    if name == 'unresolved':
        assert 'no_alt_reads' in ascii_path.read_text()
    elif name == 'ncorf':
        assert 'RNA reconstruction support — fragments: 2' in ascii_path.read_text()
        assert 'Reference ORF: noncoding_orf' in ascii_path.read_text()
        assert 'Construct admission: admitted' in ascii_path.read_text()
    replay = tmp_path / 'replay.json'
    html = tmp_path / 'replay.html'
    def forbidden(*args, **kwargs):
        raise AssertionError('Native report replay must not predict or reconstruct')
    monkeypatch.setattr('mhctools.cli.predictors_from_args', forbidden)
    monkeypatch.setattr('vaxrank.isovar_input.reconstruct_isovar_antigens', forbidden)
    run_cli(['--external-input', str(native), '--output-antigens', str(replay),
             '--output-html-report', str(html), '--report-candidate-details', '--no-processing-aware-annotation'])
    assert AntigenDataset.load(replay).source_evidence == dataset.source_evidence
    if name in offsets:
        for text in (ascii_path.read_text(), html.read_text()):
            assert 'Varcode DNA initiation' in text
            if name == 'start_loss':
                assert 'reference 98, mutant unavailable, change unavailable' in text
                assert 'Isovar RNA initiation' not in text
            else:
                assert 'reference 98, mutant 78, change -20' in text
                assert 'focal allele restored 98, observed allele 78, change -20' in text
    if name == 'ncorf':
        assert 'RNA reconstruction support — fragments</th><td>2</td>' in html.read_text()
        assert 'Reference ORF</th><td>noncoding_orf</td>' in html.read_text()


def test_live_bam_request_and_saved_replay_share_owner_contract(variant_inputs, tmp_path):
    import pysam
    variant = variant_inputs['variant']
    observed = variant_inputs['read_evidence'].alt_reads[0].sequence
    bam_path = tmp_path / 'input.bam'
    header = {'SQ': [{'SN': '1', 'LN': 1000}], 'RG': [{'ID': 'library', 'SM': 'sample'}]}
    with pysam.AlignmentFile(bam_path, 'wb', header=header) as bam:
        for index in range(2):
            read = pysam.AlignedSegment(bam.header)
            read.query_name = 'fragment' + str(index)
            read.query_sequence = observed
            read.reference_id, read.reference_start = 0, 99
            read.cigarstring = str(len(observed)) + 'M'
            read.mapping_quality = 60
            read.query_qualities = [30] * len(observed)
            read.set_tag('RG', 'library')
            bam.write(read)
    pysam.index(str(bam_path))
    path = tmp_path / 'request.json'
    request = dict(schema=ISOVAR_INPUT_SCHEMA, tumor_specificity=asdict(attestation()),
        options=dict(protein=dict(min_variant_sequence_coverage=1, protein_sequence_preference='support')),
        reconstruct=dict(family='variant_orfs', inputs=dict(
            bam=bam_path.name, variant=dict(contig='1', start=134, ref='C', alt='T'),
            reference_orfs=[dict(transcript_id='T', start=15, orf_id='noncoding_orf', source='synthetic')],
            sample_id='sample', source='synthetic')))
    path.write_text(json.dumps(request))
    live = load_isovar_input(path, genome=variant.genome)
    antigen, = live.antigens.values()
    assert antigen.amino_acids == 'MAAAAAVAAAA' and antigen.tumor_specificity.admits_construct
    evidence, = live.source_evidence.values()
    request.pop('reconstruct')
    request['result'] = evidence['isovar_result']
    request.pop('options')
    path.write_text(json.dumps(request))
    replay = load_isovar_input(path)
    assert replay.antigens == live.antigens
    assert next(iter(replay.source_evidence.values()))['isovar_result'] == evidence['isovar_result']


def test_one_catalog_request_reconstructs_vcf_without_per_variant_envelopes(variant_inputs, tmp_path):
    import hashlib
    import pysam
    from orfdata import ORFCatalog, ORFRecord
    reference, = variant_inputs['reference_orfs']
    catalog_path = tmp_path / 'catalog.json'
    exported = reference.to_dict()
    record = ORFRecord(orf_id='catalog-orf', gene_id='G', gene_name='NONCODING', transcript_id='T',
        contig='1', strand='+', coding_blocks=tuple(map(tuple, exported['coding_blocks'])),
        protein_sequence=exported['protein_sequence'], biotype='lncRNA_ORF', ribosome_studies=(), peptides=(),
        genome_build=reference.context.genome_build, species=reference.context.species,
        taxon_id=reference.context.taxon_id, reference_context=reference.context, source='synthetic')
    ORFCatalog([record], dict(
        genome_build=reference.context.genome_build, species=reference.context.species,
        taxon_id=reference.context.taxon_id, coordinates='1-based-inclusive',
        sources=['synthetic'])).save(catalog_path)
    bam_path = tmp_path / 'input.bam'
    sequence = variant_inputs['read_evidence'].alt_reads[0].sequence
    with pysam.AlignmentFile(bam_path, 'wb', header={'SQ': [{'SN': '1', 'LN': 1000}]}) as bam:
        for index in range(2):
            read = pysam.AlignedSegment(bam.header)
            read.query_name, read.query_sequence = 'read' + str(index), sequence
            read.reference_id, read.reference_start = 0, 99
            read.cigarstring, read.mapping_quality = str(len(sequence)) + 'M', 60
            read.query_qualities = [30] * len(sequence)
            bam.write(read)
    pysam.index(str(bam_path))
    (tmp_path / 'somatic.vcf').write_text('##fileformat=VCFv4.2\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t134\t.\tC\tT\t.\tPASS\t.\n')
    path = tmp_path / 'request.json'
    path.write_text(json.dumps(dict(schema=ISOVAR_INPUT_SCHEMA, somatic=True,
        scope=dict(sample_id='sample'), options=dict(protein=dict(min_variant_sequence_coverage=1)),
        reconstruct=dict(family='variant_orfs', inputs=dict(vcf='somatic.vcf', bam='input.bam',
            catalog=catalog_path.name, expected_sha256=hashlib.sha256(catalog_path.read_bytes()).hexdigest())))))
    data = load_isovar_input(path, genome=variant_inputs['variant'].genome)
    assert any(a.amino_acids == 'MAAAAAVAAAA' and a.tumor_specificity.admits_construct
               for a in data.antigens.values())
    assert all(json.loads(dict(a.source_metadata)['isovar_candidate'])['coding_reference']['kind'] == 'extra_orf'
               for a in data.antigens.values())
    evidence, = data.source_evidence.values()
    assert evidence['reconstruction']['request']['inputs']['vcf'] == 'somatic.vcf'


def test_catalog_and_single_variant_requests_forward_germline_and_co_somatic_phasing(variant_inputs, tmp_path):
    import hashlib
    import pysam
    from isovar import KnownVariants
    from orfdata import ORFCatalog, ORFRecord

    reference, = variant_inputs['reference_orfs']
    genome = variant_inputs['variant'].genome
    catalog_path = tmp_path / 'catalog.json'
    exported = reference.to_dict()
    record = ORFRecord(
        orf_id='catalog-orf', gene_id='G', gene_name='NONCODING', transcript_id='T',
        contig='1', strand='+', coding_blocks=tuple(map(tuple, exported['coding_blocks'])),
        protein_sequence=exported['protein_sequence'], biotype='lncRNA_ORF', ribosome_studies=(), peptides=(),
        genome_build=reference.context.genome_build, species=reference.context.species,
        taxon_id=reference.context.taxon_id, reference_context=reference.context, source='synthetic',
    )
    ORFCatalog([record], dict(
        genome_build=reference.context.genome_build, species=reference.context.species,
        taxon_id=reference.context.taxon_id, coordinates='1-based-inclusive',
        sources=['synthetic'],
    )).save(catalog_path)
    catalog_sha = hashlib.sha256(catalog_path.read_bytes()).hexdigest()

    # Build RNA reads carrying focal somatic 1:134 C>T, cis co-somatic 1:137 C>T,
    # and cis germline 1:140 C>T on the same haplotype (protein MAAAAAVVVAA).
    base_seq = list(variant_inputs['read_evidence'].alt_reads[0].sequence)
    assert base_seq[34] == 'T' and base_seq[37] == 'C' and base_seq[40] == 'C'
    base_seq[37] = 'T'
    base_seq[40] = 'T'
    phased_seq = ''.join(base_seq)
    bam_path = tmp_path / 'phased.bam'
    with pysam.AlignmentFile(bam_path, 'wb', header={'SQ': [{'SN': '1', 'LN': 1000}]}) as bam:
        for index in range(2):
            read = pysam.AlignedSegment(bam.header)
            read.query_name, read.query_sequence = 'read' + str(index), phased_seq
            read.reference_id, read.reference_start = 0, 99
            read.cigarstring, read.mapping_quality = str(len(phased_seq)) + 'M', 60
            read.query_qualities = [30] * len(phased_seq)
            bam.write(read)
    pysam.index(str(bam_path))

    vcf_header = '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
    (tmp_path / 'single_somatic.vcf').write_text(vcf_header + '1\t134\t.\tC\tT\t.\tPASS\t.\n')
    (tmp_path / 'pair_somatic.vcf').write_text(
        vcf_header + '1\t134\t.\tC\tT\t.\tPASS\t.\n1\t137\t.\tC\tT\t.\tPASS\t.\n'
    )
    (tmp_path / 'germline.vcf').write_text(vcf_header + '1\t140\t.\tC\tT\t.\tPASS\t.\n')
    (tmp_path / 'overlap_germline.vcf').write_text(vcf_header + '1\t134\t.\tC\tT\t.\tPASS\t.\n')

    # 1. Without germline/co-somatic context, both cis edits remain unexplained.
    unphased_req = tmp_path / 'unphased.json'
    unphased_req.write_text(json.dumps(dict(
        schema=ISOVAR_INPUT_SCHEMA, somatic=True, scope=dict(sample_id='sample'),
        options=dict(protein=dict(min_variant_sequence_coverage=1, max_transcript_mismatches=4)),
        reconstruct=dict(family='variant_orfs', inputs=dict(
            vcf='single_somatic.vcf', bam='phased.bam',
            catalog=catalog_path.name, expected_sha256=catalog_sha,
        )),
    )))
    unphased = load_isovar_input(unphased_req, genome=genome)
    assert unphased.antigens
    for unphased_antigen in unphased.antigens.values():
        unphased_cand = json.loads(dict(unphased_antigen.source_metadata)['isovar_candidate'])
        assert unphased_antigen.amino_acids == 'MAAAAAVVVAA'
        assert unphased_cand['unexplained_edit_count'] == 2
        assert unphased_cand['phased_germline_variants'] == []
        assert unphased_cand['phased_co_somatic_variants'] == []
    unphased_ev, = unphased.source_evidence.values()
    assert unphased_ev['isovar_result']['phasing_context']['supplied'] is False

    # 2. Catalogue reconstruction with germline_vcf + paired somatic VCF attributes
    #    both cis edits cleanly and preserves phasing provenance across save/reload.
    phased_req = tmp_path / 'phased.json'
    phased_req.write_text(json.dumps(dict(
        schema=ISOVAR_INPUT_SCHEMA, somatic=True, scope=dict(sample_id='sample'),
        options=dict(protein=dict(min_variant_sequence_coverage=1, max_transcript_mismatches=4)),
        reconstruct=dict(family='variant_orfs', inputs=dict(
            vcf='pair_somatic.vcf', germline_vcf='germline.vcf', bam='phased.bam',
            catalog=catalog_path.name, expected_sha256=catalog_sha,
        )),
    )))
    phased = load_isovar_input(phased_req, genome=genome)
    assert len(phased.source_evidence) == 2
    assert len(phased.antigens) >= 2
    observed_co_somatic_starts = set()
    for antigen in phased.antigens.values():
        assert antigen.amino_acids == 'MAAAAAVVVAA'
        cand = json.loads(dict(antigen.source_metadata)['isovar_candidate'])
        assert cand['unexplained_edit_count'] == 0
        assert [v['start'] for v in cand['phased_germline_variants']] == [140]
        assert len(cand['phased_co_somatic_variants']) == 1
        observed_co_somatic_starts.add(cand['phased_co_somatic_variants'][0]['start'])
        assert {e['origin'] for e in cand['observed_edits']} == {
            'nominated_variant', 'germline_variant', 'co_somatic_variant',
        }
    assert observed_co_somatic_starts == {134, 137}
    for evidence in phased.source_evidence.values():
        pctx = evidence['isovar_result']['phasing_context']
        assert pctx['supplied'] is True
        assert pctx['num_germline_variants'] == 1
        assert pctx['num_co_somatic_variants'] == 1
        assert [v['start'] for v in pctx['observed_germline_variants']] == [140]
        assert evidence['reconstruction']['germline_vcf'] == str((tmp_path / 'germline.vcf').resolve())
        assert evidence['reconstruction']['request']['inputs']['germline_vcf'] == 'germline.vcf'
    saved_path = tmp_path / 'phased_antigens.json'
    phased.save(saved_path)
    assert AntigenDataset.load(saved_path) == phased

    # 3. Single-variant variant_orfs request supports germline_vcf + co_somatic_variants.
    single_req = tmp_path / 'single_request.json'
    single_req.write_text(json.dumps(dict(
        schema=ISOVAR_INPUT_SCHEMA, somatic=True,
        options=dict(protein=dict(min_variant_sequence_coverage=1, max_transcript_mismatches=4)),
        reconstruct=dict(family='variant_orfs', inputs=dict(
            bam='phased.bam', variant=dict(contig='1', start=134, ref='C', alt='T'),
            germline_vcf='germline.vcf',
            co_somatic_variants=[dict(contig='1', start=137, ref='C', alt='T')],
            reference_orfs=[dict(transcript_id='T', start=15, orf_id='noncoding_orf', source='synthetic')],
            sample_id='sample', source='synthetic',
        )),
    )))
    single_phased = load_isovar_input(single_req, genome=genome)
    single_ev, = single_phased.source_evidence.values()
    assert single_ev['isovar_result']['phasing_context']['germline_source'] == str((tmp_path / 'germline.vcf').resolve())
    assert single_phased.antigens
    for single_antigen in single_phased.antigens.values():
        single_cand = json.loads(dict(single_antigen.source_metadata)['isovar_candidate'])
        assert single_cand['unexplained_edit_count'] == 0
        assert [v['start'] for v in single_cand['phased_germline_variants']] == [140]
        assert [v['start'] for v in single_cand['phased_co_somatic_variants']] == [137]

    # 4. Direct Python API accepts known_variants and rejects phasing keys in options.reconstruction.
    germline_var = Variant('1', 140, 'C', 'T', genome)
    co_somatic_var = Variant('1', 137, 'C', 'T', genome)
    known = KnownVariants(somatic=[variant_inputs['variant'], co_somatic_var], germline=[germline_var])
    with pysam.AlignmentFile(bam_path, 'rb') as bam:
        direct = reconstruct_isovar_antigens(
            'variant_orfs',
            inputs=dict(
                variant=variant_inputs['variant'], bam=bam,
                reference_orfs=variant_inputs['reference_orfs'],
                sample_id='sample', source='synthetic', known_variants=known,
            ),
            options=dict(protein=dict(min_variant_sequence_coverage=1, max_transcript_mismatches=4)),
            tumor_specificity=attestation(),
        )
    assert direct.antigens
    for direct_antigen in direct.antigens.values():
        direct_cand = json.loads(dict(direct_antigen.source_metadata)['isovar_candidate'])
        assert direct_cand['unexplained_edit_count'] == 0
        assert [v['start'] for v in direct_cand['phased_germline_variants']] == [140]
        assert [v['start'] for v in direct_cand['phased_co_somatic_variants']] == [137]
    with pytest.raises(ValueError, match='unknown or inapplicable'):
        reconstruct_isovar_antigens(
            'variant_orfs', inputs=variant_inputs,
            options=dict(reconstruction=dict(germline_variants=[germline_var])),
        )

    # 5. Catalogue validation rejects overlapping somatic/germline variants and unknown keys.
    overlap_req = tmp_path / 'overlap.json'
    overlap_req.write_text(json.dumps(dict(
        schema=ISOVAR_INPUT_SCHEMA, somatic=True, scope=dict(sample_id='sample'),
        reconstruct=dict(family='variant_orfs', inputs=dict(
            vcf='single_somatic.vcf', germline_vcf='overlap_germline.vcf', bam='phased.bam',
            catalog=catalog_path.name, expected_sha256=catalog_sha,
        )),
    )))
    with pytest.raises(ValueError, match='both somatic and germline'):
        load_isovar_input(overlap_req, genome=genome)

    bogus_req = tmp_path / 'bogus.json'
    bogus_req.write_text(json.dumps(dict(
        schema=ISOVAR_INPUT_SCHEMA, somatic=True, scope=dict(sample_id='sample'),
        reconstruct=dict(family='variant_orfs', inputs=dict(
            vcf='single_somatic.vcf', bam='phased.bam',
            catalog=catalog_path.name, expected_sha256=catalog_sha, bogus=1,
        )),
    )))
    with pytest.raises(ValueError, match='Catalogue reconstruction requires'):
        load_isovar_input(bogus_req, genome=genome)


def test_isovar_manifest_combines_fresh_sequences_and_saved_predictions(inputs, dependencies, tmp_path):
    from topiary import TopiaryPredictor
    from vaxrank.epitope_config import EpitopeConfig
    model, genome = dependencies
    old = replace(inputs, antigens={'viral': inputs.antigens['viral']})
    saved = old.predict(TopiaryPredictor(models=[model]), genome=genome,
                        config=EpitopeConfig(score_expr='1.0'))
    saved.save(tmp_path / 'saved.tsv')
    producer = result('ncorf')
    producer['variant']['reference_name'] = 'GRCh38'
    (tmp_path / 'source.json').write_text(json.dumps(dict(schema=ISOVAR_INPUT_SCHEMA,
        result=producer, tumor_specificity=asdict(attestation()))))
    manifest = tmp_path / 'manifest.json'
    manifest.write_text(json.dumps(dict(schema='vaxrank.input_manifest.v1', **asdict(inputs.scope),
        inputs=[dict(format='isovar', path='source.json'), dict(format='epitopes', path='saved.tsv')])))
    output = tmp_path / 'combined.tsv'
    run_cli(['--input-manifest', str(manifest), '--mhc-predictor', 'random', '--ensembl-release', '93',
             '--output-epitopes', str(output), '--no-processing-aware-annotation',
             '--config-text', 'epitopes.score_expr=1.0'])
    combined = EpitopeDataset.load(output)
    recovered = AntigenDataset.from_epitope_dataset(combined)
    assert len(recovered.antigens) == 2
    assert {a.kind for a in recovered.antigens.values()} == {'mutation', 'viral'}
    assert next(iter(recovered.source_evidence.values()))['isovar_result'] == producer
    original = {e.prediction_id: e.predictions_flat() for e in saved.epitopes}
    assert {e.prediction_id: e.predictions_flat() for e in combined.epitopes
            if e.prediction_id in original} == original


def test_fusion_live_api_and_existing_owner_json_input(tmp_path):
    from .test_isovar_fusion import example
    fusion, references, reads = example()
    inputs = dict(fusion=fusion, references=references, reads=reads)
    live = reconstruct_isovar_antigens('fusion', inputs=inputs, tumor_specificity=attestation())
    assert len(live.antigens) == 1
    assert next(iter(live.antigens.values())).tumor_specificity.admits_construct
    source = tmp_path / 'fusion-input.json'
    source.write_text(json.dumps(dict(fusion=asdict(fusion), references=[asdict(r) for r in references],
                                     reads=[asdict(r) for r in reads])))
    envelope = tmp_path / 'source.json'
    envelope.write_text(json.dumps(dict(schema=ISOVAR_INPUT_SCHEMA,
        reconstruct=dict(family='fusion', inputs=source.name), tumor_specificity=asdict(attestation()))))
    assert load_isovar_input(envelope).antigens == live.antigens
    stricter = reconstruct_isovar_antigens('fusion', inputs=inputs, options={'reconstruction': {'min_fragments': 3}})
    assert not stricter.antigens and stricter.source_evidence


@pytest.mark.parametrize('variant_inputs,table,amino', [('ATA', 2, 'M'), ('CTG', 3, 'T')],
                         indirect=['variant_inputs'])
def test_nonstandard_genetic_code_and_source_species_alias(variant_inputs, table, amino):
    from isovar import reconstruct_variant_orfs
    # These internal codons differ from table 1 (ATA=I, CTG=L).
    reference = variant_inputs['reference_orfs'][0]
    alternative = TranscriptORF.at(reference.transcript, 15, orf_id='alternate_code', source='synthetic',
                                   translation_table=table)
    producer = reconstruct_variant_orfs(**{**variant_inputs, 'reference_orfs': [alternative]})
    dataset = antigens_from_isovar(producer, species='Homo sapiens')
    assert dataset.antigens
    for a in dataset.antigens.values():
        assert a.amino_acids[4] == amino
        assert json.loads(dict(a.source_metadata)['isovar_candidate'])['translation_table'] == table
    producer['models'][0]['reference']['translation_table'] = 1
    with pytest.raises(ValueError, match='translation table disagrees'):
        antigens_from_isovar(producer)


def test_ordinary_protein_export_keeps_all_translation_and_support_evidence(tmp_path):
    from types import SimpleNamespace
    from . import test_isovar_support_contract as contract
    from isovar import export_protein_hypotheses
    reference = contract.reference.__wrapped__(tmp_path, SimpleNamespace(param='+'))
    raw = contract.reconstruct(tmp_path, reference,
                               [(contract.MUTANT, [(len(contract.MUTANT), 'M')], 0)] * 2)
    producer = export_protein_hypotheses([raw], sample_id='sample', source='synthetic')
    dataset = antigens_from_isovar(producer, tumor_specificity=attestation())
    antigen, = dataset.antigens.values()
    assert antigen.amino_acids == 'MAAAAQGGGG'
    assert antigen.interval_is_targetable(4, 8)
    assert next(iter(dataset.source_evidence.values()))['isovar_result'] == producer


def test_isovar_source_outcome_is_visible_even_without_proteins(tmp_path, dependencies):
    from vaxrank.isovar_antigens import isovar_evidence_summary
    dataset = antigens_from_isovar(result('unresolved'))
    text, = isovar_evidence_summary(dataset.source_evidence)
    assert '0 coding candidates' in text and 'no_alt_reads' in text


def _alignment(path, sequence, contig='1', start=0, cigar=None, count=2):
    import pysam
    header = {'SQ': [{'SN': contig, 'LN': 10000}], 'RG': [{'ID': 'library', 'SM': 'sample'}]}
    with pysam.AlignmentFile(path, 'wb', header=header) as bam:
        for index in range(count):
            read = pysam.AlignedSegment(bam.header)
            read.query_name = 'fragment' + str(index)
            read.query_sequence = sequence
            read.reference_id, read.reference_start = 0, start
            read.cigarstring = cigar or str(len(sequence)) + 'M'
            read.mapping_quality = 60
            read.query_qualities = [30] * len(sequence)
            read.set_tag('RG', 'library')
            bam.write(read)
    pysam.index(str(path))


def test_live_isoform_request(tmp_path):
    producer = result('isoforms')
    target = producer['targets'][0]
    reference = target['reference']
    exons = reference['exons']
    cigar = ''
    previous = exons[0][0]
    for start, end in exons:
        if start != previous:
            cigar += str(start - previous) + 'N'
        cigar += str(end - start) + 'M'
        previous = end
    bam = tmp_path / 'isoforms.bam'
    _alignment(bam, reference['sequence'], start=exons[0][0], cigar=cigar)
    path = tmp_path / 'input.json'
    path.write_text(json.dumps(dict(schema=ISOVAR_INPUT_SCHEMA,
        tumor_specificity=asdict(attestation()), options=dict(reconstruction=dict(max_paths=8)),
        reconstruct=dict(family='isoforms', inputs=dict(bam=bam.name, targets=producer['targets'],
                                                        sample_id='sample', source='synthetic')))))
    dataset = load_isovar_input(path)
    assert sum(a.tumor_specificity.admits_construct for a in dataset.antigens.values()) == 1
    evidence, = dataset.source_evidence.values()
    assert evidence['reconstruction']['controls']['reconstruction']['max_paths'] == 8


def test_live_viral_request_uses_exact_synthetic_reference(tmp_path, monkeypatch):
    from orfdata import ReferenceContext
    from orfdata.rna import SourceRNA

    # A synthetic foreign taxon exercises reference-qualified coding without
    # downloading a viral genome or changing a biological viral sequence.
    dna = 'ATG' + 'GCT' * 20 + 'TAA'
    context = ReferenceContext(999999, 'synthetic_fixture', 'fixture', 'fixture', '1',
                               sequence_sha256=sha256(dna.encode()).hexdigest())
    rna = SourceRNA('toy-rna', dna, context, 'synthetic test', contig='foreign',
                    strand='+', exons=((1, len(dna)),))
    model = TranscriptORF.at(rna, 0, orf_id='toy-protein', source=rna.source)
    monkeypatch.setattr('isovar.viral_sequences.viral_coding_references',
                        lambda genome, contigs: ([model], dict(provider='synthetic_fixture', contigs=[])))
    bam, fasta = tmp_path / 'foreign.bam', tmp_path / 'reference.fa'
    _alignment(bam, dna, contig='foreign')
    # BAM dictionary identity is explicit even for the unused trailing bases.
    fasta.write_text('>foreign\n' + dna + 'C' * (10000 - len(dna)) + '\n')
    path = tmp_path / 'input.json'
    path.write_text(json.dumps(dict(schema=ISOVAR_INPUT_SCHEMA, tumor_specificity=asdict(attestation()),
        options=dict(reconstruction=dict(reference_profile=None, max_paths=8)),
        reconstruct=dict(family='viral', inputs=dict(bam=bam.name, genome_fasta=fasta.name,
                         contigs=['foreign'], sample_id='sample', source='synthetic',
                         reference_cache='cache', scratch_dir='.')))))
    dataset = load_isovar_input(path)
    antigen, = dataset.antigens.values()
    assert antigen.kind == 'viral' and antigen.amino_acids == 'M' + 'A' * 20
    assert antigen.species == 'synthetic_fixture' and antigen.tumor_specificity.admits_construct
    evidence, = dataset.source_evidence.values()
    assert evidence['reconstruction']['controls']['reconstruction']['reference_profile'] is None


def test_live_sv_request_retains_absence_of_rna(tmp_path):
    import pysam
    producer = result('sv')
    bam = tmp_path / 'empty.bam'
    with pysam.AlignmentFile(bam, 'wb', header={'SQ': [{'SN': c, 'LN': 10000} for c in ('1', '2')]}):
        pass
    pysam.index(str(bam))
    event = dict(event_id=producer['event_id'], reference_name=producer['reference_name'],
                 donor=producer['donor'], acceptor=producer['acceptor'], sample_id='sample',
                 references=[],
                 regions=[], event_provenance={'source': 'synthetic'})
    event_path = tmp_path / 'event.json'
    event_path.write_text(json.dumps(event))
    path = tmp_path / 'input.json'
    path.write_text(json.dumps(dict(schema=ISOVAR_INPUT_SCHEMA,
        options=dict(reconstruction=dict(max_paths=4)),
        reconstruct=dict(family='sv', inputs=dict(bam=bam.name, event=event_path.name, source='synthetic')))))
    dataset = load_isovar_input(path)
    assert not dataset.antigens and dataset.source_evidence


def test_annotated_orf_nullable_code_preserves_native_producer_semantics():
    from isovar.rna_candidates import validate_translation
    validate_translation('ATGTTTTAA', 'MF', True, table=None)
    with pytest.raises(ValueError, match='disagree'):
        validate_translation('ATGTTTTAA', 'MM', True, table=None)
    with pytest.raises(ValueError, match='Unsupported'):
        validate_translation('ATGTTTTAA', 'MF', True, table=999)


def test_nc_orf_antigens_from_isovar_results_and_bundled_catalog_request(tmp_path, monkeypatch):
    """Isovar 1.106+ nc_orf_result payloads adapt cleanly into AntigenDataset."""
    from types import SimpleNamespace
    import isovar
    from vaxrank.isovar_input import nc_orf_antigens_from_isovar_results

    variant_orfs_result = result('ncorf')
    assessed = SimpleNamespace(
        nc_orf_result=dict(
            status='assessed',
            overlapping_models=1,
            bound_models=1,
            unresolved_models=[],
            result=variant_orfs_result,
        )
    )
    unassessed = SimpleNamespace(nc_orf_result=None)
    no_reads = SimpleNamespace(
        nc_orf_result=dict(status='no_alt_reads', overlapping_models=1, bound_models=None, result=None)
    )

    dataset = nc_orf_antigens_from_isovar_results(
        [unassessed, no_reads, assessed],
        somatic=True,
    )
    assert len(dataset.source_evidence) == 1
    assert len(dataset.antigens) == 1
    antigen, = dataset.antigens.values()
    assert antigen.amino_acids == variant_orfs_result['protein_candidates'][0]['protein_sequence']

    # Bundled catalog request in _reconstruct_catalog_input uses resolve_nc_orf_catalog
    # without requiring expected_sha256, and raises cleanly when genome doesn't match.
    req_path = tmp_path / 'bundled_request.json'
    req_path.write_text(json.dumps(dict(
        schema=ISOVAR_INPUT_SCHEMA,
        somatic=True,
        scope=dict(sample_id='sample'),
        reconstruct=dict(
            family='variant_orfs',
            inputs=dict(vcf='somatic.vcf', bam='reads.bam', catalog='bundled'),
        ),
    )))
    monkeypatch.setattr(isovar, 'resolve_nc_orf_catalog', lambda spec, genome=None: (None, None))
    with pytest.raises(ValueError, match='Bundled ORFdata ncORF catalogue does not match'):
        load_isovar_input(req_path, genome=SimpleNamespace(reference_name='GRCh37'))


def test_catalog_requests_bind_across_annotation_releases_on_same_assembly(variant_inputs, tmp_path):
    """Cross-release same-assembly ORFdata catalogs bind via varcode.bind_orf_reference."""
    from dataclasses import replace
    import hashlib
    from types import SimpleNamespace
    import pysam
    from orfdata import ORFCatalog, ORFRecord
    from vaxrank.isovar_input import _bind_catalog_orfs_for_transcript, _reference_orfs

    reference, = variant_inputs['reference_orfs']
    genome = variant_inputs['variant'].genome
    transcript = genome.transcript_by_id('T')
    other_release_ctx = replace(reference.context, annotation_version='999')
    exported = reference.to_dict()
    record = ORFRecord(
        orf_id='cross-release-orf',
        gene_id='G',
        gene_name='NONCODING',
        transcript_id='T',
        contig='1',
        strand='+',
        coding_blocks=tuple(map(tuple, exported['coding_blocks'])),
        protein_sequence=exported['protein_sequence'],
        biotype='lncRNA_ORF',
        ribosome_studies=(),
        peptides=(),
        genome_build=other_release_ctx.genome_build,
        species=other_release_ctx.species,
        taxon_id=other_release_ctx.taxon_id,
        reference_context=other_release_ctx,
        source='synthetic',
    )
    catalog_path = tmp_path / 'cross_release_catalog.json'
    catalog = ORFCatalog(
        [record],
        dict(
            genome_build=other_release_ctx.genome_build,
            species=other_release_ctx.species,
            taxon_id=other_release_ctx.taxon_id,
            coordinates='1-based-inclusive',
            sources=['synthetic'],
        ),
    )
    catalog.save(catalog_path)
    checksum = hashlib.sha256(catalog_path.read_bytes()).hexdigest()

    # Strict orfdata catalog.for_transcript rejects the cross-release pinned context,
    # whereas vaxrank's varcode.bind_orf_reference path binds it cleanly.
    with pytest.raises(ValueError):
        catalog.for_transcript(transcript)

    bound = _bind_catalog_orfs_for_transcript(catalog, transcript)
    assert len(bound) == 1
    assert bound[0].orf_id == 'cross-release-orf'

    # Single-variant _reference_orfs path succeeds across annotation releases.
    refs = _reference_orfs(
        [dict(transcript_id='T', catalog=catalog_path.name, expected_sha256=checksum)],
        genome,
        tmp_path,
    )
    assert len(refs) == 1
    assert refs[0].orf_id == 'cross-release-orf'

    # Full VCF + catalog _reconstruct_catalog_input path succeeds across annotation releases.
    bam_path = tmp_path / 'cross_release.bam'
    sequence = variant_inputs['read_evidence'].alt_reads[0].sequence
    with pysam.AlignmentFile(bam_path, 'wb', header={'SQ': [{'SN': '1', 'LN': 1000}]}) as bam:
        for index in range(2):
            read = pysam.AlignedSegment(bam.header)
            read.query_name, read.query_sequence = f'read{index}', sequence
            read.reference_id, read.reference_start = 0, 99
            read.cigarstring, read.mapping_quality = f'{len(sequence)}M', 60
            read.query_qualities = [30] * len(sequence)
            bam.write(read)
    pysam.index(str(bam_path))
    (tmp_path / 'somatic.vcf').write_text(
        '##fileformat=VCFv4.2\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
        '1\t134\t.\tC\tT\t.\tPASS\t.\n'
    )
    req_path = tmp_path / 'cross_release_request.json'
    req_path.write_text(json.dumps(dict(
        schema=ISOVAR_INPUT_SCHEMA,
        somatic=True,
        scope=dict(sample_id='sample'),
        options=dict(protein=dict(min_variant_sequence_coverage=1)),
        reconstruct=dict(
            family='variant_orfs',
            inputs=dict(
                vcf='somatic.vcf',
                bam='cross_release.bam',
                catalog=catalog_path.name,
                expected_sha256=checksum,
            ),
        ),
    )))
    data = load_isovar_input(req_path, genome=genome)
    assert any(a.amino_acids == 'MAAAAAVAAAA' for a in data.antigens.values())

    # Different assembly must still fail closed.
    other_assembly_genome = SimpleNamespace(
        reference_name='OTHER_BUILD',
        species=genome.species,
    )
    with pytest.raises(ValueError, match='assembly mismatch'):
        _bind_catalog_orfs_for_transcript(
            catalog,
            SimpleNamespace(id='T', genome=other_assembly_genome),
        )


def test_unified_rna_candidate_set_and_topiary_fragments_round_trip(tmp_path):
    """Unified Isovar RNACandidateSet and Topiary ProteinFragment bridge (#1087)."""
    import isovar
    from topiary import TopiaryPredictor, fragments_from_isovar
    from mhctools import RandomBindingPredictor
    from vaxrank.isovar_antigens import antigens_from_fragments
    from vaxrank.input_scope import InputScope

    ncorf_set = isovar.candidates_from_result(result('ncorf'))
    # Plain typed RNACandidateSet JSON (no schema string ceremony, isovar>=1.120.0).
    plain_json = tmp_path / 'rna_candidates.json'
    isovar.write_rna_candidates(ncorf_set, plain_json)
    assert 'schema' not in json.loads(plain_json.read_text())

    loaded_from_set = antigens_from_isovar(ncorf_set, tumor_specificity=attestation())
    loaded_from_file = load_isovar_input(plain_json)
    assert set(loaded_from_set.antigens) == set(loaded_from_file.antigens)
    antigen, = loaded_from_set.antigens.values()
    meta = dict(antigen.source_metadata)
    assert meta['topiary_fragment_id']
    assert meta['topiary_source_type'] == 'variant:ncorf_rna_assembled'
    assert antigen.tumor_specificity.admits_construct

    # Direct ProteinFragment -> antigens_from_fragments -> predict_from_fragments.
    fragments = fragments_from_isovar(ncorf_set)
    from_frags = antigens_from_fragments(fragments, tumor_specificity=attestation())
    assert set(from_frags.antigens) == set(loaded_from_set.antigens)
    projected = antigen.to_protein_fragment('ncorf-1', sample_name='tumor')
    assert projected.sequence == antigen.amino_acids
    assert projected.source_type == 'variant:ncorf_rna_assembled'
    assert projected.target_intervals == [(6, 7)]

    predictor = TopiaryPredictor(
        models=RandomBindingPredictor(alleles=['HLA-A*02:01']),
    )
    calls = []
    orig = predictor.predict_from_fragments

    def tracked(frags):
        calls.append(list(frags))
        return orig(frags)

    predictor.predict_from_fragments = tracked
    scoped = AntigenDataset(
        loaded_from_set.antigens,
        scope=InputScope(
            patient_id='p1',
            sample_id='tumor',
            reference_assembly='GRCh38',
            mhc_alleles=('HLA-A*02:01',),
        ),
        source_evidence=loaded_from_set.source_evidence,
    )
    from pyensembl import EnsemblRelease
    dataset = scoped.predict(predictor, genome=EnsemblRelease(93))
    assert len(calls) == 1
    assert len(calls[0]) == 1
    assert dataset.epitopes


def test_nc_orf_antigens_from_live_isovar_result_candidates():
    """Live IsovarResult.nc_orf_protein_candidates adapt via Topiary nc_orf_fragments_from_isovar_result."""
    from types import SimpleNamespace
    from vaxrank import AminoAcidInterval
    from vaxrank.isovar_input import nc_orf_antigens_from_isovar_results
    from vaxrank.input_scope import InputScope

    live_result = SimpleNamespace(
        variant=SimpleNamespace(
            contig='1',
            start=100,
            end=100,
            ref='G',
            alt='A',
            short_description='chr1 g.100G>A',
        ),
        nc_orf_result=None,
        nc_orf_protein_candidates=[
            dict(
                candidate_id='ncorf-live-1',
                orf_id='ORF_LIVE_1',
                orf_class='uORF',
                protein_sequence='MSLLQHLIGLAAA',
                mutation_interval=[1, 2],
                coding_support=dict(reads=14, fragments=9),
            ),
        ],
    )
    dataset = nc_orf_antigens_from_isovar_results(
        [live_result],
        scope=InputScope(sample_id='tumor-live'),
        somatic=True,
    )
    assert len(dataset.antigens) == 1
    antigen, = dataset.antigens.values()
    assert antigen.amino_acids == 'MSLLQHLIGLAAA'
    assert antigen.tumor_specificity.admits_construct
    assert antigen.targetable_mask.intervals == (AminoAcidInterval(1, 2),)
    assert dict(antigen.source_metadata)['topiary_source_type'] == 'variant:ncorf_rna_assembled'
