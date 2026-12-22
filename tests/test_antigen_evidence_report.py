"""Admission, sample support and catalog evidence remain separate in reports."""

from dataclasses import replace
import json

import pandas as pd
import pytest

from vaxrank import antigens_from_isovar
from vaxrank.antigen_biology import antigen_biology
from vaxrank.antigen_report import antigen_evidence_sections
from vaxrank.coding_context import isovar_candidates
from vaxrank.vaccine_antigen import TumorSpecificityEvidence

from .test_isovar_inputs import attestation, measured_occurrences, result
from .test_isovar_inputs import dependencies  # noqa: F401 -- shared deterministic predictor fixture
from .test_product_reports import render, template
from .test_report_clarity import ranked_pair


def rows(sections):
    return {label: value for section in sections for label, value in section['rows']}


@pytest.mark.parametrize('extension', ['html', 'txt'])
def test_research_admission_and_review_flag_do_not_claim_validation(extension):
    antigen, peptides = ranked_pair()[0]
    assumption = replace(antigen.tumor_specificity,
        evidence_kind='explicit_research_inclusion_assumption',
        rationale_code='research_only_not_clinically_adjudicated', requires_review=False)
    antigen = replace(antigen, tumor_specificity=assumption)
    peptides[0].antigen = antigen
    text = render(template([(antigen, peptides)], candidate_details=True), extension)
    assert 'Construct admission' in text and 'explicit_research_inclusion_assumption' in text
    assert 'does not by itself establish tumor specificity' in text
    assert 'completed scientific review is not recorded by this flag' in text
    assert 'Tumor specificity status' not in text and 'Requires review' not in text


def test_colo_partialness_support_and_catalog_have_distinct_subjects():
    data = antigens_from_isovar(result('colo829_dynll2'), tumor_specificity=attestation(),
        options={'admission': {'allow_partial': True, 'allow_ambiguous': True}})
    antigen = next(a for a in data.antigens.values() if a.tumor_specificity.admits_construct)
    candidate = json.loads(dict(antigen.source_metadata)['isovar_candidate'])
    sections = antigen_evidence_sections(antigen, data.source_evidence)
    displayed = rows(sections)
    assert displayed['Partial coding candidate'] == 'yes'
    assert displayed['Ambiguous coding interpretation'] == 'no'
    assert displayed['Allow partial coding candidates'] == 'yes'
    assert displayed['Allow ambiguous coding candidates'] == 'yes'
    assert displayed['RNA reconstruction support — fragments'] == candidate['rna_support']['fragments']
    assert displayed['Minimum coding-interval fragment depth'] == candidate['coding_support']['minimum_fragment_depth']
    reference = next(s for s in sections if s['title'] == 'Reference ORF evidence')
    assert 'not evidence observed in this sample' in reference['note']
    assert dict(reference['rows'])['Reference catalog'] == 'gencode_phase1'
    assert all('peptide-occurrence support' not in label for label in displayed)


def test_historical_candidate_does_not_invent_ambiguity_or_zero_support():
    data = antigens_from_isovar(result('ncorf'), tumor_specificity=attestation())
    antigen, = data.antigens.values()
    values = dict(antigen.source_metadata)
    candidate = json.loads(values['isovar_candidate'])
    for name in ('partial_coding_candidate', 'ambiguous_coding_candidate', 'rna_support'):
        candidate.pop(name)
    values['isovar_candidate'] = json.dumps(candidate)
    antigen = replace(antigen, source_metadata=tuple(values.items()))
    displayed = rows(antigen_evidence_sections(antigen))
    assert displayed['Partial coding candidate'] == 'no'  # explicit historical sequence_extent
    assert displayed['Ambiguous coding interpretation'] == 'Not recorded'
    assert displayed['Candidate RNA support'] == 'Not recorded'
    assert displayed['Allow partial coding candidates'] == 'Not recorded'
    assert displayed['Coding extent'] == 'complete_coding_candidate'
    candidate.pop('sequence_extent')
    values['isovar_candidate'] = json.dumps(candidate)
    antigen = replace(antigen, source_metadata=tuple(values.items()))
    assert rows(antigen_evidence_sections(antigen))['Partial coding candidate'] == 'Not recorded'


def test_sv_occurrence_does_not_borrow_union_counts():
    data = antigens_from_isovar(measured_occurrences(), tumor_specificity=attestation(),
        options={'admission': {'allow_ambiguous': True, 'allow_partial': True}})
    supports = []
    for antigen in data.antigens.values():
        candidate = json.loads(dict(antigen.source_metadata)['isovar_candidate'])
        displayed = rows(antigen_evidence_sections(antigen, data.source_evidence))
        assert displayed['ORF candidate union support — fragments'] == candidate['rna_support']['fragments']
        support = candidate['occurrence_rna_support'] or {}
        assert displayed['ORF occurrence support — fragments'] == support.get('fragments', 'Not recorded')
        supports.append(displayed['ORF occurrence support — fragments'])
    assert supports == [2, 1]


def test_sv_initiation_estimates_survive_import_without_admitting_unreviewed_sources(tmp_path):
    from isovar import candidates_from_result
    from vaxrank import AntigenDataset

    producer = result('sv')
    expected = {c.candidate_id: c.origin['initiation_efficiency']
                for c in candidates_from_result(producer) if 'initiation_efficiency' in c.origin}
    assert len(expected) == 5
    path = tmp_path / 'sv.json'
    antigens_from_isovar(producer).save(path)
    data = AntigenDataset.load(path)
    assert not any(a.tumor_specificity.admits_construct for a in data.antigens.values())
    for key, antigen in data.antigens.items():
        candidate, = isovar_candidates(antigen)
        facts = dict(antigen_biology(antigen)['facts'])
        if key not in expected:
            assert 'Predicted initiation efficiency' not in facts
            continue
        assert candidate['initiation_efficiency'] == expected[key]
        assert expected[key]['context'] in facts['Predicted initiation efficiency']


def test_sv_initiation_uses_each_recorded_occurrence_including_missing_and_zero():
    antigen = next(iter(antigens_from_isovar(measured_occurrences()).antigens.values()))
    candidate, = isovar_candidates(antigen)
    estimate = candidate.pop('initiation_efficiency')
    metadata = tuple(pair for pair in antigen.source_metadata if pair[0] != 'isovar_candidate')
    old = replace(antigen, source_metadata=metadata + (('isovar_candidate', json.dumps(candidate)),))
    assert 'Predicted initiation efficiency' not in dict(antigen_biology(old)['facts'])
    occurrences = [
        dict(candidate, path_id='A', initiation_efficiency=estimate),
        dict(candidate, path_id='B', initiation_efficiency=None),
        dict(candidate, path_id='C', initiation_efficiency=dict(estimate, efficiency=0, lower_bound=0)),
    ]
    merged = replace(antigen, source_metadata=metadata + tuple(
        ('isovar_candidate', json.dumps(c)) for c in occurrences))
    details = [dict(s['rows']) for s in antigen_evidence_sections(merged)
               if s['title'].startswith('Candidate RNA and coding evidence')]
    by_path = {d['RNA path identity']: d['Predicted initiation efficiency'] for d in details}
    assert by_path['A'].startswith('106 relative reporter units')
    assert by_path['B'] == 'Unavailable for this start'
    assert by_path['C'].startswith('0 relative reporter units')
    displayed = [v for k, v in antigen_biology(merged)['facts'] if k.startswith('Predicted initiation')]
    assert displayed == [d['Predicted initiation efficiency'] for d in details]


@pytest.mark.parametrize('change', [
    {'model': ' '}, {'context': None}, {'context': ['x']}, {'upper_bound': 1}, {'efficiency': '106'},
])
def test_malformed_initiation_evidence_fails_explicitly(change):
    antigen = next(iter(antigens_from_isovar(measured_occurrences()).antigens.values()))
    candidate, = isovar_candidates(antigen)
    candidate['initiation_efficiency'].update(change)
    invalid = replace(antigen, source_metadata=(('isovar_candidate', json.dumps(candidate)),))
    with pytest.raises(ValueError, match='initiation_efficiency'):
        antigen_biology(invalid)


def test_dna_and_rna_initiation_keep_distinct_baselines_and_validate_pairing():
    from vaxrank.coding_context import initiation_evidence

    antigen = next(iter(antigens_from_isovar(measured_occurrences()).antigens.values()))
    estimate = isovar_candidates(antigen)[0]['initiation_efficiency']
    candidate = dict(
        initiation_efficiency=estimate, reference_initiation_efficiency=None,
        initiation_efficiency_delta=None, initiation_model=estimate['model'],
        dna_initiation=dict(reference_initiation_efficiency=98, initiation_efficiency=106,
                            initiation_efficiency_delta=8, initiation_model=estimate['model']))
    rows = dict(initiation_evidence(candidate))
    assert 'change +8 (' in rows['Varcode DNA initiation']
    assert 'change unavailable' in rows['Isovar RNA initiation']
    with pytest.raises(ValueError, match='initiation_efficiency_delta'):
        initiation_evidence(dict(candidate, initiation_efficiency_delta=8))
    with pytest.raises(ValueError, match='Inconsistent RNA initiation model'):
        initiation_evidence(dict(candidate, initiation_model='other'))
    with pytest.raises(ValueError, match='Incomplete initiation comparison'):
        initiation_evidence(dict(dna_initiation={'initiation_efficiency': 1}))
    assert 'reference_allele_mismatch' in dict(initiation_evidence(
        dict(dna_initiation={'reason': 'reference_allele_mismatch'})))['Varcode DNA initiation']


def test_each_attestation_record_keeps_scope_units_and_provenance():
    antigen = ranked_pair()[0][0]
    records = (TumorSpecificityEvidence('catalog', 'reference-study', subject_id='ORF-A',
                                      evidence_version='v1', patient_specific=False),
               TumorSpecificityEvidence('expression', 'tumor-assay', subject_id='gene-A',
                                        sample_id='sample-A', patient_specific=True,
                                        numeric_value=12., unit='TPM', threshold=3., passed=True))
    antigen = replace(antigen, tumor_specificity=replace(antigen.tumor_specificity,
        patient_specific=True, evidence_records=records))
    sections = [s for s in antigen_evidence_sections(antigen)
                if s['title'].startswith('Admission evidence')]
    assert len(sections) == 2
    first, second = (dict(s['rows']) for s in sections)
    assert first['Source'] == 'reference-study' and first['Declared patient-specific'] == 'no'
    assert second['Source'] == 'tumor-assay' and second['Sample'] == 'sample-A'
    assert second['Value'] == 12 and second['Units'] == 'TPM' and second['Threshold'] == 3


def test_multiple_origins_are_retained_without_guessing_a_reference_pair():
    data = antigens_from_isovar(result('ncorf'), tumor_specificity=attestation())
    antigen, = data.antigens.values()
    evidence, = data.source_evidence.values()
    antigen = replace(antigen, source_metadata=antigen.source_metadata + (('isovar_evidence_id', 'other-origin'),))
    catalog = dict(data.source_evidence, **{'other-origin': dict(evidence,
        options={'admission': {'allow_partial': True, 'allow_ambiguous': True, 'min_fragments': 9}})})
    sections = antigen_evidence_sections(antigen, catalog)
    sources = [dict(s['rows']) for s in sections if s['title'].startswith('Recorded Isovar source')]
    assert len(sources) == 2
    assert {s['Minimum admission fragments'] for s in sources} == {2, 9}
    assert not any(s['title'] == 'Reference ORF evidence' for s in sections)
    assert sum('pairing is not uniquely recorded' in s['note'] for s in sections) == 2


@pytest.mark.parametrize('value', ['[1, 2]', 'invalid JSON'])
def test_malformed_reserved_candidate_metadata_has_an_actionable_error(value):
    antigen = replace(ranked_pair()[0][0], source_metadata=(('isovar_candidate', value),))
    with pytest.raises(ValueError, match='Invalid isovar_candidate report metadata'):
        antigen_evidence_sections(antigen)


def test_isoform_zero_support_does_not_claim_observed_coding_sequence():
    data = antigens_from_isovar(result('isoforms'))
    antigen = next(iter(data.antigens.values()))
    displayed = rows(antigen_evidence_sections(antigen, data.source_evidence))
    assert displayed['RNA reconstruction support — fragments'] == 0
    assert displayed['RNA sequence status'] == 'not_observed'
    assert displayed['All coding bases observed'] == 'no'
    assert displayed['RNA sequence origin'] == 'reference_model'


def test_viral_reference_attribution_is_separate_from_sample_support():
    data = antigens_from_isovar(result('viral'))
    antigen = next(iter(data.antigens.values()))
    sections = antigen_evidence_sections(antigen, data.source_evidence)
    reference = next(s for s in sections if s['title'].startswith('Coding reference'))
    assert dict(reference['rows'])['Source species'] == 'human_papillomavirus_16'
    assert dict(reference['rows'])['Reference catalog'] == 'NCBI RefSeq NC_001526.4'
    assert dict(reference['rows'])['Protein matches reference'] == 'Not recorded'
    assert 'separate from RNA evidence' in reference['note']
    assert rows(sections)['RNA reconstruction support — fragments'] == 2


@pytest.mark.parametrize('family', ['fusion', 'sv'])
def test_path_junction_support_and_partner_context_are_visible(family):
    if family == 'fusion':
        from isovar import reconstruct_fusion
        from .test_isovar_fusion import example
        producer = reconstruct_fusion(*example())
    else:
        producer = result('sv')
    data = antigens_from_isovar(producer)
    antigen = next(iter(data.antigens.values()))
    displayed = rows(antigen_evidence_sections(antigen, data.source_evidence))
    expected = producer['paths'][0]['junctions'][0]['direct_support']['fragments']
    assert displayed['Junction 1 direct support — fragments'] == expected
    if family == 'fusion':
        assert displayed['Donor compatible transcripts'] == 'donor'
        assert displayed['Acceptor compatible transcripts'] == 'acceptor'


def test_junction_evidence_follows_the_oriented_path_across_archives(tmp_path):
    from isovar import candidates_from_result
    from topiary import fragments_from_isovar
    from vaxrank import AntigenDataset

    producer = result('sv')
    path, = producer['paths']
    junction, = path['junctions']
    junction['path_support'] = dict(scope='built_direct_observations', anchor_bases=8,
        windows=dict(junction=dict(fragments=0), upstream=dict(unassessed='unplaced_flank')))
    first, second = junction['direct_observations'][:2]
    path['sequence_evidence'] = dict(splice_overlaps=[dict(
        junction_interval=junction['query_interval'], side='upstream', overlap_interval=[10, 57],
        splice_observation=first, junction_observation=second, transcript_ids=['TX1'])])
    portable = candidates_from_result(producer).to_dict()
    record, = portable['sv_path_rows']
    portable['sv_path_rows'] += [dict(record, event_id='reciprocal', direct_fragments=30),
                                 dict(record, path_id='unrelated', direct_fragments=60)]
    fragments = fragments_from_isovar(producer, allow_partial=True, allow_ambiguous=True)
    for source in (producer, portable, fragments):
        archive = tmp_path / 'antigens.json'
        antigens_from_isovar(source).save(archive)
        data = AntigenDataset.load(archive)
        assert len(data.antigens) == 6
        for antigen in data.antigens.values():
            sections = antigen_evidence_sections(antigen, data.source_evidence)
            evidence, = [s for s in sections if s['title'] == 'Recorded RNA path evidence']
            displayed = dict(evidence['rows'])
            assert displayed['Junction 1 direct support — fragments'] == 9
            assert displayed['Junction 1 exact window (junction) — fragments'] == 0
            assert displayed['Junction 1 exact window (upstream splice) — unassessed'] == 'unplaced_flank'
            assert 'Junction 1 exact window (upstream splice) — fragments' not in displayed
            assert displayed['Junction 1 upstream splice overlap (bases)'] == 47
            assert displayed['Junction 1 upstream compatible splice transcripts'] == 'TX1'
            assert displayed['Junction 1 upstream splice read'] == producer['observations'][first]['identity'][1]
            assert displayed['Junction 1 upstream junction read'] == producer['observations'][second]['identity'][1]
            assert not any(label.startswith('Junction 2') for label in displayed)
            assert not antigen.tumor_specificity.admits_construct

    del portable['sv_path_rows']
    legacy = antigens_from_isovar(portable)
    antigen = next(iter(legacy.antigens.values()))
    assert 'Junction 1 direct support — fragments' not in rows(
        antigen_evidence_sections(antigen, legacy.source_evidence))


def sv_audit(tmp_path, *, panel='matching'):
    """Assess a saved two-contig path, then compare an exactly matching product."""
    from types import SimpleNamespace

    import isovar
    import pysam
    from isovar.sv_rna_reconciliation import observed_products
    from pyensembl import Genome
    from .test_isovar_inputs import _alignment

    producer = result('sv')
    bam = tmp_path / 'support.bam'
    _alignment(bam, producer['paths'][0]['sequence'][15:400])
    with pysam.AlignmentFile(bam) as reads:
        assessment = isovar.assess_sv_rna_paths(producer, reads, [])
    path, = assessment['paths']
    genome = Genome(reference_name=producer['reference_name'], annotation_name='synthetic')
    transcript = SimpleNamespace(id='D--A', genome=genome)
    product, = observed_products(path, transcript, ('1', '2'))
    normals = []
    if panel == 'matching':
        normals.append(product)
    elif panel == 'partial':
        # Replace the second codon of this incomplete model (Leu to Ala).
        start = product.evidence['start_codon_offset']
        seq = product.cdna_sequence
        normals.append(replace(product, cdna_sequence=seq[:start + 3] + 'GCT' + seq[start + 6:],
                               protein_sequence='MA' + product.protein_sequence[2:]))
    reconciliation = isovar.reconcile_sv_rna_hypotheses(
        assessment, products=[product], normals=normals)
    return dict(schema='isovar.sv_rna_audit_event.v1', event_id=producer['event_id'],
                source_id='tumor', view_id='forward', status=producer['status'],
                reconstruction=producer, assessment=assessment, reconciliation=reconciliation)


def test_sv_audit_keeps_evidence_by_reading_and_distinguishes_missing_normals(tmp_path):
    from vaxrank import load_isovar_input

    for panel in ('matching', 'partial', 'missing'):
        snapshot = sv_audit(tmp_path, panel=panel)
        source = tmp_path / 'event.json'
        source.write_text(json.dumps(snapshot))
        data = load_isovar_input(source)
        evidence, = data.source_evidence.values()
        assert evidence['isovar_result'] == json.loads(source.read_text())
        assert not any(a.tumor_specificity.admits_construct for a in data.antigens.values())
        annotated = next(iter(data.antigens.values()))
        candidate, = isovar_candidates(annotated)
        assert candidate['translation_observed'] is False
        assert candidate['support_scope'] == 'minimum_direct_junction_fragments'
        displayed = rows(antigen_evidence_sections(annotated, data.source_evidence))
        assert displayed['Prediction [0] RNA placement'] == 'compatible'
        assert displayed['Assessment scope'] == 'path_only'
        assert displayed['Leading start'] == 20 and displayed['Access uncertain'] == 'yes'
        assert displayed['Start rank on this RNA path'] == 1
        assert displayed['Start codon exact fragments'] == '2'
        assert displayed['11-nt start context exact fragments'] == '0'
        assert displayed['203-nt start context exact fragments'] == 'unassessed'
        assert displayed['Start through stop exact fragments'] == '2'
        assert displayed['Junction 1 continuous fragments with start'] == '2'
        assert displayed['Translation observed'] == displayed['Somatic causation proven'] == 'no'
        if panel == 'matching':
            assert displayed['Normal product [0] RNA placement'] == 'compatible'
            assert displayed['Incomplete normal protein indices'] == '0'
            assert displayed['Peptide windows returned'] == 0
            assert displayed['Compared reading start (0-based)'] == 20
        elif panel == 'partial':
            assert displayed['Normal product [0] RNA placement'] == 'incompatible'
            assert displayed['Peptide windows ambiguous'] == 2
            assert 'Peptide windows novel' not in displayed
        else:
            assert displayed['Product comparison'] == 'unassessed'
            assert 'Peptide windows returned' not in displayed
        other = next(a for a in data.antigens.values() if isovar_candidates(a)[0]['coding_start'] == 101)
        alternate = rows(antigen_evidence_sections(other, data.source_evidence))
        assert alternate['Leading start'] == 20
        assert alternate['Candidate coding offset'] == 101
        assert alternate['Start rank on this RNA path'] == 6
        assert alternate['203-nt start context exact fragments'] == '0'
        assert alternate['11-nt start context exact fragments'] == '2'
        assert alternate['Reading comparison'] == 'unassessed'
        assert 'Peptide windows returned' not in alternate


@pytest.mark.parametrize('missing', ['missing_exact_matches', 'path_match_timeout', 'path_match_limit_reached'])
def test_sv_audit_incomplete_matches_keep_selection_without_claiming_fragment_counts(tmp_path, missing):
    audit = sv_audit(tmp_path)
    path, = audit['assessment']['paths']
    if missing == 'missing_exact_matches':
        del path['exact_matches']
    else:
        path[missing] = True
    data = antigens_from_isovar(audit)
    annotated = next(iter(data.antigens.values()))
    displayed = rows(antigen_evidence_sections(annotated, data.source_evidence))
    assert displayed['RNA support unavailable'] == missing
    assert displayed['Leading start'] == 20
    assert 'Start codon exact fragments' not in displayed


def test_sv_audit_optional_scorer_is_recorded_once_without_changing_candidate_decisions(tmp_path):
    from orfdata.models import SiteScore

    def local_score(sequence, start, codon, table):
        return SiteScore(model='test_model', value=0.25, units='test_units', provenance='fixture')

    audit = sv_audit(tmp_path)
    default = antigens_from_isovar(audit)
    scored = antigens_from_isovar(audit, extra_scorers=(local_score,))
    before, = default.source_evidence.values()
    after, = scored.source_evidence.values()
    assert default.source_evidence.keys() != scored.source_evidence.keys()
    assert before['decisions'] == after['decisions']
    assert list(default.antigens) == list(scored.antigens)
    record, = after['initiation_assessments']
    scores = next(s['scores'] for s in record['sites'] if s['start_offset'] == 20)
    extra, = [s for s in scores if s['model'] == 'test_model']
    assert (extra['value'], extra['units'], extra['provenance']) == (0.25, 'test_units', 'fixture')
    del after['initiation_assessments']
    original = next(iter(scored.antigens.values()))
    historical = rows(antigen_evidence_sections(original, scored.source_evidence))
    assert 'Leading start status' not in historical
    assert historical['Start codon exact fragments'] == '2'
    with pytest.raises(ValueError, match='completed Isovar SV audit'):
        antigens_from_isovar(result('sv'), extra_scorers=(local_score,))


def test_sv_audit_rejects_mixed_sources_paths_and_readings(tmp_path):
    from copy import deepcopy

    audit = sv_audit(tmp_path)
    for part, key in [('assessment', 'sample_id'), ('reconciliation', 'source'),
                      ('reconstruction', 'reference_name'), ('reconciliation', 'event_id')]:
        changed = deepcopy(audit)
        changed[part][key] = 'different'
        with pytest.raises(ValueError, match=key):
            antigens_from_isovar(changed)
    for key in ('path_id', 'sequence', 'blocks', 'proteins'):
        changed = deepcopy(audit)
        changed['assessment']['paths'][0][key] = 'different' if key in ('path_id', 'sequence') else []
        with pytest.raises(ValueError, match='SV audit path'):
            antigens_from_isovar(changed)
    audit['reconciliation']['product_comparison']['paths'][0]['matches'][0]['index'] = -1
    with pytest.raises(ValueError, match='product identity'):
        antigens_from_isovar(audit)


def test_prame_exon_order_and_paired_orf_products_survive_replay(tmp_path):
    import orfdata
    import pyensembl
    import varcode
    from vaxrank import antigens_from_variant, AntigenDataset

    genome = pyensembl.cached_release(93)
    tx = genome.transcript_by_id('ENST00000398741')
    record = orfdata.ORFRecord(orf_id='PRAME_test', gene_id=tx.gene_id, gene_name='PRAME',
        transcript_id=tx.id, contig=tx.contig, strand=tx.strand, coding_blocks=((22548390, 22548440),),
        protein_sequence='MSVGSRMISSLPSCLP', biotype='uORF', ribosome_studies=(), peptides=(),
        genome_build=genome.reference_name, species='human', taxon_id=9606, source='test_catalog')
    tumor = varcode.Variant('22', 22548437, 'T', 'C', genome)
    inherited = varcode.Variant('22', 22548443, 'A', 'C', genome)
    data = antigens_from_variant(tumor, extra_orfs=[record.bind(tx)], species='human',
                                 germline=varcode.GermlineContext.from_variants([inherited]))
    path = tmp_path / 'antigens.json'
    data.save(path)
    replay = AntigenDataset.load(path)
    assert replay == data
    evidence, = replay.source_evidence.values()
    model, = evidence['orf_models']
    transcript, first, second = replay.antigens.values()
    canonical = rows(antigen_evidence_sections(transcript, replay.source_evidence))
    assert canonical['Leading start'] == 250
    assert canonical['Frame-preserving start'] == 863
    assert canonical['Predicted canonical output'] == 'unknown'
    assert not transcript.protein_ids and first.protein_ids == second.protein_ids == (record.orf_id,)
    assert first.amino_acids == second.amino_acids and first.source_identifier != second.source_identifier
    assert all(not a.tumor_specificity.admits_construct for a in replay.antigens.values())
    locus, = evidence['exon_boundaries'][tx.id]
    assert locus['upstream'][0]['keeps'] == 'right' and locus['upstream'][0]['position'] == 22548438
    assert locus['downstream'][0]['keeps'] == 'left' and locus['downstream'][0]['position'] == 22548436
    changes = {}
    for antigen in (first, second):
        assert antigen.to_protein_fragment().source_type == 'variant:ncorf_reference'
        displayed = rows(antigen_evidence_sections(antigen, replay.source_evidence))
        assert displayed['Leading start status'] == 'unresolved_alternatives'
        assert displayed['Leading start'] == 'none selected'
        assert displayed['Access uncertain'] == 'yes'
        assert displayed['Frame-preserving start'] == 1463
        assert displayed['Product phase'] == displayed['Germline phase']
        assessment, = evidence['fragments'][antigen.source_identifier]['annotations']['initiation_assessments']
        assert assessment['leading_initiation']['alternative_offsets'] == [1, 57, 105, 307]
        site, = [p for p in assessment['paired_sites'] if p['alt_offset'] == 1463]
        reporter, = [d for d in site['score_deltas'] if d['model'] == 'noderer2014']
        assert reporter['delta'] == displayed['Predicted initiation efficiency change']
        outcome = model['outcomes'][displayed['ORF outcome (0-based)']]
        assert outcome['mutant']['protein_sequence'].startswith(antigen.amino_acids)
        assert outcome['baseline']['protein_sequence'].startswith(displayed['Reference protein window'])
        changes[displayed['Germline phase'].split()[-1]] = displayed['Predicted initiation efficiency change']
    assert changes == {'cis': 19, 'trans': 17}


@pytest.mark.parametrize('family', ['ncorf', 'sv', 'sv_audit', 'sv_portable', 'sv_exploratory', 'fusion', 'isoforms', 'viral'])
@pytest.mark.usefixtures('dependencies')
def test_source_evidence_survives_fresh_and_replayed_full_report(family, tmp_path, monkeypatch):
    from vaxrank.cli.entry_point import run_cli
    from vaxrank.epitope_dataset import EpitopeDataset
    if family == 'fusion':
        from isovar import reconstruct_fusion
        from .test_isovar_fusion import example
        producer = reconstruct_fusion(*example())
    elif family == 'sv_exploratory':
        producer = measured_occurrences()
    elif family == 'sv_audit':
        producer = sv_audit(tmp_path)
    elif family == 'sv_portable':
        from isovar import candidates_from_result
        producer = candidates_from_result(result('sv')).to_dict()
    else:
        producer = result(family)
    dataset = antigens_from_isovar(producer, tumor_specificity=attestation(),
        options={'admission': {'allow_partial': True, 'allow_ambiguous': True}})
    # Bind these test records to the deterministic host/predictor fixture.
    dataset.scope = replace(dataset.scope, patient_id='patient', reference_assembly='GRCh38',
        annotation='ensembl:93', mhc_alleles=('HLA-A*02:01', 'HLA-B*07:02'))
    source = tmp_path / 'source.json'
    native = tmp_path / ('predictions.tsv.gz' if family in ('sv_portable', 'sv_audit') else 'predictions.tsv')
    dataset.save(source)
    extra = (['--output-csv', str(tmp_path / 'ranked.csv'), '--output-xlsx-report', str(tmp_path / 'ranked.xlsx'),
              '--output-ascii-report', str(tmp_path / 'report.txt')] if family == 'sv_exploratory' else [])
    run_cli(['--input-antigens', str(source), '--mhc-predictor', 'random', '--ensembl-release', '93', *extra,
        '--output-epitopes', str(native), '--output-html-report', str(tmp_path / 'fresh.html'),
        '--report-candidate-details', '--no-processing-aware-annotation', '--vaccine-peptide-length', '10',
        '--config-text', 'epitopes.score_expr=1.0',
        '--config-text', 'vaccine_peptides.combined_score_expr=target_epitope_score'])
    assert EpitopeDataset.load(native).selection['source_evidence'] == dataset.source_evidence
    def forbidden(*args, **kwargs):
        raise AssertionError('Native report replay must not reconstruct or predict')
    monkeypatch.setattr('mhctools.cli.predictors_from_args', forbidden)
    monkeypatch.setattr('vaxrank.isovar_input.reconstruct_isovar_antigens', forbidden)
    monkeypatch.setattr('isovar.rna_initiation_evidence', forbidden)
    monkeypatch.setattr('isovar.assess_rna_initiation', forbidden)
    run_cli(['--external-input', str(native), '--output-html-report', str(tmp_path / 'replay.html'),
        '--report-candidate-details', '--no-processing-aware-annotation'])
    fresh, replay = ((tmp_path / (name + '.html')).read_text() for name in ('fresh', 'replay'))
    if family == 'sv_exploratory':
        value = '106 relative reporter units (95% bounds 97 to 115, noderer2014, context AGGACCATGTT)'
        for rendered in (fresh, replay, (tmp_path / 'report.txt').read_text()):
            assert value in rendered
            assert 'ORF occurrence index (0-based)' in rendered
        for table in (pd.read_csv(tmp_path / 'ranked.csv'), pd.read_excel(tmp_path / 'ranked.xlsx', sheet_name='All')):
            assert len(table) > 0
            assert all(value in cell for cell in table.biological_evidence)
    for text in (fresh, replay):
        if family == 'sv_audit':
            assert 'Normal product [0] RNA placement' in text
            assert 'Compared reading start (0-based)' in text
            assert 'Start through stop exact fragments' in text
            assert 'Observed RNA path initiation assessment' in text
            assert 'Frame-preserving start' in text and 'Predicted canonical output' in text
        if family == 'sv_portable':
            assert 'Junction 1 direct support — fragments' in text
        assert 'Candidate RNA and coding evidence' in text
        assert 'Recorded Isovar source' in text
        assert 'Construct admission' in text
        assert 'completed scientific review is not recorded' in text
    # Compare the complete candidate sections, including all evidence rows.
    def candidates(text):
        return text.split('<h2 id="candidate-details">', 1)[1].split('<section class="appendix">', 1)[0]
    assert candidates(fresh) == candidates(replay)
