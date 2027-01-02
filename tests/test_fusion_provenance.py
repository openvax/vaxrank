"""Regression tests for fusion completeness, units, sample ID, partners, and junction attestation.

Covers openvax/vaxrank#1185, #1186, #1187, #1188, and #1189.
"""

from hashlib import sha256
import json

import pytest
from isovar import RNACandidate, RNACandidateSet, RNASupport, write_rna_candidates

from vaxrank import (
    antigens_from_fusions,
    load_fusion_input,
)
from vaxrank.fusion_input import (
    FusionAdmissionPolicy,
    evaluate_antigen_admission,
    separate_target_antigens,
)
from vaxrank.antigen_input import AntigenDataset
from vaxrank.assembly_antigens import group_source_proteins, source_protein_record
from vaxrank.input_scope import InputScope
from vaxrank.vaccine_antigen import (
    ANTIGEN_KIND_FUSION,
    ANTIGEN_KIND_MUTATION,
    ATTESTATION_ADMITTED,
    ATTESTATION_HELD_OUT,
    SOURCE_PROTEIN_COMPLETE,
    SOURCE_PROTEIN_PARTIAL,
    SOURCE_PROTEIN_UNASSESSED,
    TumorSpecificityAttestation,
    TumorSpecificityEvidence,
)


def _dna_for_protein(protein: str, *, stop: bool = False) -> str:
    codons = {
        "A": "GCT",
        "C": "TGT",
        "D": "GAT",
        "E": "GAA",
        "F": "TTT",
        "G": "GGT",
        "H": "CAT",
        "I": "ATT",
        "K": "AAA",
        "L": "CTG",
        "M": "ATG",
        "N": "AAT",
        "P": "CCT",
        "Q": "CAA",
        "R": "CGT",
        "S": "TCT",
        "T": "ACT",
        "V": "GTT",
        "W": "TGG",
        "Y": "TAT",
    }
    return "".join(codons[aa] for aa in protein) + ("TAA" if stop else "")


def _isovar_fusion_candidate(
    *,
    candidate_id: str = "fusion-1",
    amino_acids: str = "MLAEMLGDLSAGLKTRVFL",
    target_intervals: tuple[tuple[int, int], ...] = ((10, 10),),
    completeness: str = "complete",
    partial: bool = False,
    starts_at_reference_start: bool | None = True,
    ends_with_stop_codon: bool = True,
    reads: int | None = 2,
    fragments: int | None = 1,
    gene_names: tuple[str, ...] = ("A", "B"),
    gene_ids: tuple[str, ...] = ("GENEA", "GENEB"),
    transcript_ids: tuple[str, ...] = ("TxA", "TxB"),
    origin: dict | None = None,
) -> RNACandidate:
    return RNACandidate(
        candidate_id=candidate_id,
        kind="fusion",
        amino_acids=amino_acids,
        nucleotide_sequence=_dna_for_protein(amino_acids, stop=ends_with_stop_codon),
        target_intervals=target_intervals,
        ends_with_stop_codon=ends_with_stop_codon,
        starts_at_reference_start=starts_at_reference_start,
        completeness=completeness,
        partial=partial,
        ambiguous=False,
        rna_support=RNASupport(reads=reads, fragments=fragments),
        gene_ids=gene_ids,
        gene_names=gene_names,
        transcript_ids=transcript_ids,
        origin=origin if origin is not None else {"fusion_id": "--".join(gene_names)},
    )


def _isovar_fusion_set(
    *candidates: RNACandidate,
    sample_id: str = "S",
) -> RNACandidateSet:
    return RNACandidateSet(
        candidates=tuple(candidates),
        sample_id=sample_id,
        source="isovar_fusion_test",
    )


# ---------------------------------------------------------------------------
# #1185 — Source protein completeness and cropped window offsets
# ---------------------------------------------------------------------------


def test_partial_isovar_fusion_not_marked_complete_from_object_or_gzip(tmp_path):
    """Partial Isovar fusions preserve partial status without fake full-protein digest (#1185)."""
    seq = "KLAEMLGDLSAGLKTRVFL"  # 19 aa
    cand = _isovar_fusion_candidate(
        amino_acids=seq,
        completeness="partial",
        partial=True,
        starts_at_reference_start=False,
        ends_with_stop_codon=False,
    )
    cand_set = _isovar_fusion_set(cand, sample_id="S")
    gz_path = tmp_path / "partial_fusion.json.gz"
    write_rna_candidates(cand_set, gz_path)

    for source in (cand_set, gz_path):
        ds = antigens_from_fusions(source)
        antigen = next(iter(ds.antigens.values()))
        assert antigen.source_protein_completeness == SOURCE_PROTEIN_PARTIAL
        assert antigen.source_protein_length is None
        assert antigen.source_protein_sha256 == ""
        assert antigen.source_protein_offset == 0
        assert source_protein_record(antigen) == {"completeness": "partial"}


def test_complete_unknown_partial_and_cropped_fusions_at_assembly_boundary():
    """Full, partial, unknown, and cropped fusions keep distinct assembly protein provenance (#1185)."""
    full_seq = "MKLAEMLGDLSAGLKTRVFLACDEFGHIKLMN"  # 32 aa, junction at 16
    complete_cand = _isovar_fusion_candidate(
        candidate_id="full-1",
        amino_acids=full_seq,
        target_intervals=((16, 16),),
        completeness="complete",
        partial=False,
        starts_at_reference_start=True,
        ends_with_stop_codon=True,
    )
    unknown_cand = _isovar_fusion_candidate(
        candidate_id="unk-1",
        amino_acids="KLAEMLGDLSAGLKTRVFL",
        target_intervals=((10, 10),),
        completeness="unknown",
        partial=True,
        starts_at_reference_start=None,
        ends_with_stop_codon=True,
    )
    partial_cand = _isovar_fusion_candidate(
        candidate_id="part-1",
        amino_acids="KLAEMLGDLSAGLKTRVFL",
        target_intervals=((10, 10),),
        completeness="partial",
        partial=True,
        starts_at_reference_start=False,
        ends_with_stop_codon=False,
    )

    # Uncropped Isovar complete, unknown, partial
    full_ds = antigens_from_fusions(_isovar_fusion_set(complete_cand))
    full_ag = next(iter(full_ds.antigens.values()))
    expected_sha = sha256(full_seq.encode("ascii")).hexdigest()
    assert full_ag.source_protein_completeness == SOURCE_PROTEIN_COMPLETE
    assert full_ag.source_protein_length == len(full_seq)
    assert full_ag.source_protein_sha256 == expected_sha
    assert full_ag.source_protein_offset == 0
    assert source_protein_record(full_ag) == {
        "completeness": "complete",
        "sha256": expected_sha,
        "length_aa": len(full_seq),
    }

    # Cropped Isovar complete retains true full-protein identity AND nonzero offset
    cropped_full_ds = antigens_from_fusions(
        _isovar_fusion_set(complete_cand),
        padding_around_junction=6,
    )
    cropped_full_ag = next(iter(cropped_full_ds.antigens.values()))
    assert len(cropped_full_ag.amino_acids) == 12
    assert cropped_full_ag.source_protein_offset == 10  # 16 - 6
    assert cropped_full_ag.source_protein_completeness == SOURCE_PROTEIN_COMPLETE
    assert cropped_full_ag.source_protein_length == len(full_seq)
    assert cropped_full_ag.source_protein_sha256 == expected_sha
    assert cropped_full_ag.targetable_mask.intervals[0].start == 6
    assert cropped_full_ag.targetable_mask.intervals[0].end == 6

    unk_ag = next(iter(antigens_from_fusions(_isovar_fusion_set(unknown_cand)).antigens.values()))
    assert unk_ag.source_protein_completeness == SOURCE_PROTEIN_UNASSESSED
    assert unk_ag.source_protein_length is None
    assert unk_ag.source_protein_sha256 == ""
    assert source_protein_record(unk_ag) == {"completeness": "unassessed"}

    part_ag = next(iter(antigens_from_fusions(_isovar_fusion_set(partial_cand)).antigens.values()))
    assert part_ag.source_protein_completeness == SOURCE_PROTEIN_PARTIAL
    assert part_ag.source_protein_length is None
    assert part_ag.source_protein_sha256 == ""
    assert source_protein_record(part_ag) == {"completeness": "partial"}

    # Tabular uncropped row has unassessed completeness; cropped tabular row becomes partial with exact offset
    tabular_row = {
        "gene1": "EIF3K",
        "gene2": "CYP39A1",
        "peptide_sequence": "ACDEFGHIKLMNPQ|RSTVWYACDEFGHIK",  # 14 | 15 -> len 29
        "supporting_reads": 12,
    }
    tab_uncropped = next(iter(antigens_from_fusions([tabular_row]).antigens.values()))
    assert tab_uncropped.source_protein_completeness == SOURCE_PROTEIN_UNASSESSED
    assert tab_uncropped.source_protein_offset == 0
    assert tab_uncropped.source_protein_length is None
    assert tab_uncropped.source_protein_sha256 == ""

    tab_cropped = next(
        iter(
            antigens_from_fusions([tabular_row], padding_around_junction=5).antigens.values()
        )
    )
    assert tab_cropped.source_protein_completeness == SOURCE_PROTEIN_PARTIAL
    assert tab_cropped.source_protein_offset == 9  # 14 - 5
    assert len(tab_cropped.amino_acids) == 10
    assert tab_cropped.source_protein_length is None
    assert tab_cropped.source_protein_sha256 == ""
    assert source_protein_record(tab_cropped) == {"completeness": "partial"}

    # Arriba unknown-flank '?' marks sequence partial even without padding crop,
    # trimming terminal unknown flanks while shifting offsets cleanly.
    arriba_partial_row = {
        "gene1": "EIF3K",
        "gene2": "CYP39A1",
        "peptide_sequence": "?ACDEFGHIKLMNPQ|RSTVWYACDEFGHIK?",
        "supporting_reads": 12,
    }
    arriba_partial = next(iter(antigens_from_fusions([arriba_partial_row]).antigens.values()))
    assert arriba_partial.amino_acids == "ACDEFGHIKLMNPQRSTVWYACDEFGHIK"
    assert arriba_partial.source_protein_offset == 1
    assert arriba_partial.targetable_mask.intervals[0].start == 14
    assert arriba_partial.targetable_mask.intervals[0].end == 14
    assert arriba_partial.source_protein_completeness == SOURCE_PROTEIN_PARTIAL
    assert arriba_partial.source_protein_length is None

    # Internal unknown codon '?' must not be silently deleted; fails loudly
    with pytest.raises(ValueError, match="non-canonical amino acids: X"):
        antigens_from_fusions([{
            "gene1": "EIF3K",
            "gene2": "CYP39A1",
            "peptide_sequence": "ACDE?GHIKLMNPQ|RSTVWYACDEFGHIK",
            "supporting_reads": 12,
        }])

    # Assembly grouping merges the two windows of the same complete protein,
    # but never merges partial or unassessed origins into one protein group.
    groups = group_source_proteins([
        {"source_identifier": "full-1", "source_protein": source_protein_record(full_ag)},
        {"source_identifier": "full-1-crop", "source_protein": source_protein_record(cropped_full_ag)},
        {"source_identifier": "part-1", "source_protein": source_protein_record(part_ag)},
        {"source_identifier": "tab-crop", "source_protein": source_protein_record(tab_cropped)},
        {"source_identifier": "unk-1", "source_protein": source_protein_record(unk_ag)},
    ])
    assert len(groups) == 4
    complete_group = [g for g in groups if g["completeness"] == "complete"]
    assert len(complete_group) == 1
    assert complete_group[0]["member_indices"] == [0, 1]
    assert complete_group[0]["length_aa"] == len(full_seq)


# ---------------------------------------------------------------------------
# #1186 — Separate typed evidence units for reads vs fragments (including 0)
# ---------------------------------------------------------------------------


def test_fusion_review_preserves_zero_unknown_and_concordant_calls_after_cropping():
    from vaxrank.tumor_board import build_tumor_board_dossier
    from vaxrank.vaccine_peptide import VaccinePeptide

    common = dict(gene1="A", gene2="B", peptide_sequence="KLAEMLGDLS|AGLKTRVFL",
                  spanning_fragments=2, caller="pbfusion", breakpoint2="2:300")
    rows = [
        dict(common, breakpoint1="1:100", junction_reads=0, dna_reconciliation_status="RNA_ONLY"),
        dict(common, breakpoint1="1:200", dna_reconciliation_status="DNA_RNA_CONCORDANT",
             dna_sv_id="SV2", dna_sv_type="BND", dna_distance_bp=0.0),
        dict(common, breakpoint1="1:400", junction_reads=5),
    ]
    dataset = antigens_from_fusions(rows, padding_around_junction=5)
    ranked = [(a, [VaccinePeptide(antigen=a)]) for a in dataset.antigens.values()]
    candidates = build_tumor_board_dossier(
        ranked, dna_vaf_by_variant={ranked[0][0].display_identifier: {"normal_alt_vaf": 0.8}},
    )["candidates"]
    first, second, third = sorted(candidates, key=lambda r: r["transcriptomic_integrity"]["fusion_breakpoint1"])
    assert first["transcriptomic_integrity"]["junction_reads"] == 0
    assert first["genomic_telemetry"]["dna_reconciliation_status"] == "RNA_ONLY"
    assert first["hard_gate_failures"] and first["default_recommendation"] == "Reject"
    flag, = [f for f in first["review_flags"] if f["flag"] == "rna_only_fusion"]
    assert flag["evidence_key"] in first["evidence_keys"]
    assert second["transcriptomic_integrity"]["junction_reads"] is None
    assert second["transcriptomic_integrity"]["spanning_fragments"] == 2
    assert second["genomic_telemetry"]["dna_sv_id"] == "SV2"
    assert second["genomic_telemetry"]["dna_distance_bp"] == 0
    assert third["genomic_telemetry"]["dna_reconciliation_status"] is None
    for other in (second, third):
        assert not any(f["flag"] == "rna_only_fusion" for f in other["review_flags"])
    with pytest.raises(ValueError, match="Conflicting fusion provenance"):
        antigens_from_fusions([rows[0], dict(rows[0], dna_reconciliation_status="DNA_RNA_CONCORDANT")])
    with pytest.raises(ValueError, match="dna_distance_bp"):
        antigens_from_fusions([dict(rows[1], dna_distance_bp=0.5)])


def test_fusion_evidence_pairs_read_and_fragment_counts_with_exact_units():
    """Reads and fragments carry distinct units across reads-only, fragments-only, both, and zero (#1186)."""
    # 1. Isovar with both reads=2 and fragments=1
    iso_both = antigens_from_fusions(
        _isovar_fusion_set(_isovar_fusion_candidate(reads=2, fragments=1))
    )
    ag_both = next(iter(iso_both.antigens.values()))
    assert ag_both.tumor_specificity.status == ATTESTATION_ADMITTED
    by_unit = {r.unit: r for r in ag_both.tumor_specificity.evidence_records}
    assert set(by_unit) == {"supporting_reads", "supporting_fragments"}
    assert by_unit["supporting_reads"].numeric_value == 2.0
    assert by_unit["supporting_reads"].passed is True
    assert by_unit["supporting_fragments"].numeric_value == 1.0
    assert by_unit["supporting_fragments"].passed is True

    # 2. Generic with both supporting_reads=30 and spanning_fragments=29
    gen_both = antigens_from_fusions([
        {
            "gene1": "A",
            "gene2": "B",
            "peptide_sequence": "KLAEMLGDLS|AGLKTRVFL",
            "supporting_reads": 30,
            "spanning_fragments": 29,
        }
    ])
    ag_gen_both = next(iter(gen_both.antigens.values()))
    gen_by_unit = {r.unit: r for r in ag_gen_both.tumor_specificity.evidence_records}
    assert set(gen_by_unit) == {"supporting_reads", "supporting_fragments"}
    assert gen_by_unit["supporting_reads"].numeric_value == 30.0
    assert gen_by_unit["supporting_fragments"].numeric_value == 29.0
    summary_both = next(iter(gen_both.source_evidence.values()))["candidates"][0]
    assert summary_both["n_rna_alt_reads"] == 30
    assert summary_both["n_rna_alt_fragments"] == 29

    # 3. Reads-only generic row emits ONLY supporting_reads (no fabricated fragment record)
    gen_reads_only = antigens_from_fusions([
        {
            "gene1": "A",
            "gene2": "B",
            "peptide_sequence": "KLAEMLGDLS|AGLKTRVFL",
            "supporting_reads": 30,
        }
    ])
    ag_reads = next(iter(gen_reads_only.antigens.values()))
    assert ag_reads.tumor_specificity.status == ATTESTATION_ADMITTED
    assert [(r.unit, r.numeric_value) for r in ag_reads.tumor_specificity.evidence_records] == [
        ("supporting_reads", 30.0)
    ]
    meta_reads = dict(ag_reads.source_metadata)
    assert meta_reads["n_rna_alt_reads"] == "30"
    assert "n_rna_alt_fragments" not in meta_reads
    summary_reads = next(iter(gen_reads_only.source_evidence.values()))["candidates"][0]
    assert summary_reads["n_rna_alt_reads"] == 30
    assert summary_reads["n_rna_alt_fragments"] is None

    # 4. Fragments-only generic row emits ONLY supporting_fragments
    gen_frags_only = antigens_from_fusions([
        {
            "gene1": "A",
            "gene2": "B",
            "peptide_sequence": "KLAEMLGDLS|AGLKTRVFL",
            "spanning_fragments": 17,
        }
    ])
    ag_frags = next(iter(gen_frags_only.antigens.values()))
    assert ag_frags.tumor_specificity.status == ATTESTATION_ADMITTED
    assert [(r.unit, r.numeric_value) for r in ag_frags.tumor_specificity.evidence_records] == [
        ("supporting_fragments", 17.0)
    ]
    meta_frags = dict(ag_frags.source_metadata)
    assert "n_rna_alt_reads" not in meta_frags
    assert meta_frags["n_rna_alt_fragments"] == "17"
    summary_frags = next(iter(gen_frags_only.source_evidence.values()))["candidates"][0]
    assert summary_frags["n_rna_alt_reads"] is None
    assert summary_frags["n_rna_alt_fragments"] == 17

    # 5. Measured zero (reads=0, fragments=0) preserves 0.0 with exact units and holds out admission
    iso_zero = antigens_from_fusions(
        _isovar_fusion_set(_isovar_fusion_candidate(reads=0, fragments=0))
    )
    ag_zero = next(iter(iso_zero.antigens.values()))
    assert ag_zero.tumor_specificity.status == ATTESTATION_HELD_OUT
    assert not ag_zero.tumor_specificity.admits_construct
    assert ag_zero.tumor_specificity.rationale_code == "zero_rna_fusion_support"
    zero_by_unit = {r.unit: r for r in ag_zero.tumor_specificity.evidence_records}
    assert zero_by_unit["supporting_reads"].numeric_value == 0.0
    assert zero_by_unit["supporting_reads"].passed is False
    assert zero_by_unit["supporting_fragments"].numeric_value == 0.0
    assert zero_by_unit["supporting_fragments"].passed is False
    summary_zero = next(iter(iso_zero.source_evidence.values()))["candidates"][0]
    assert summary_zero["n_rna_alt_reads"] == 0
    assert summary_zero["n_rna_alt_fragments"] == 0


# ---------------------------------------------------------------------------
# #1187 — Embedded Isovar sample ID takes precedence over filename fallback
# ---------------------------------------------------------------------------


def test_load_fusion_input_reads_embedded_isovar_sample_before_filename_fallback(tmp_path):
    """load_fusion_input preserves embedded Isovar sample_id for .json and .json.gz (#1187)."""
    cand_set = _isovar_fusion_set(_isovar_fusion_candidate(), sample_id="S")
    json_path = tmp_path / "fusions.json"
    gz_path = tmp_path / "fusions.json.gz"
    write_rna_candidates(cand_set, json_path)
    write_rna_candidates(cand_set, gz_path)

    for path in (json_path, gz_path):
        # No declared scope: embedded sample_id "S" wins over filename stem
        loaded = load_fusion_input(path)
        assert loaded.scope.sample_id == "S"
        ag = next(iter(loaded.antigens.values()))
        assert all(r.sample_id == "S" for r in ag.tumor_specificity.evidence_records)

        # Matching explicit scope succeeds
        matched = load_fusion_input(path, scope=InputScope(sample_id="S"))
        assert matched.scope.sample_id == "S"

        # Conflicting explicit scope still strictly fails
        with pytest.raises(ValueError, match="sample_id"):
            load_fusion_input(path, scope=InputScope(sample_id="WRONG_SAMPLE"))

    # Standard caller tables (no embedded sample_id) use explicit scope if given,
    # otherwise fall back to filename stem (stripping .gz cleanly)
    tsv_path = tmp_path / "patient_tumor.tsv"
    tsv_path.write_text(
        "fusion_name\tpeptide_sequence\tjunction_position\tsupporting_reads\tgene1\tgene2\n"
        "TMPRSS2--ERG\tQWERTYIPASDFGHKLMNVCAFWQERTYI\t14\t18\tTMPRSS2\tERG\n"
    )
    fallback_ds = load_fusion_input(tsv_path)
    assert fallback_ds.scope.sample_id == "patient_tumor"

    explicit_ds = load_fusion_input(tsv_path, scope=InputScope(sample_id="EXPLICIT_S"))
    assert explicit_ds.scope.sample_id == "EXPLICIT_S"


# ---------------------------------------------------------------------------
# #1188 — Preserve both fusion partner genes and transcripts through serialization
# ---------------------------------------------------------------------------


def test_fusion_preserves_both_partner_genes_and_transcripts_across_roundtrip(tmp_path):
    """Both Isovar and caller-table fusions retain ordered partner gene and transcript IDs (#1188)."""
    # 1. Isovar fusion candidate with two partner genes and transcripts
    cand_set = _isovar_fusion_set(
        _isovar_fusion_candidate(
            gene_names=("A", "B"),
            gene_ids=("GENEA", "GENEB"),
            transcript_ids=("TxA", "TxB"),
            origin={"fusion_id": "A--B"},
        ),
        sample_id="S",
    )
    iso_path = tmp_path / "isovar_pair.json.gz"
    write_rna_candidates(cand_set, iso_path)
    iso_ds = load_fusion_input(iso_path)

    saved_iso = tmp_path / "iso_dataset.json"
    iso_ds.save(saved_iso)
    reloaded_iso = AntigenDataset.load(saved_iso)

    ag_iso = next(iter(reloaded_iso.antigens.values()))
    assert ag_iso.gene_name == "A--B"
    # Singular gene_id stays empty when two partners exist (never collapses to partner 1)
    assert ag_iso.gene_id == ""
    assert ag_iso.transcript_ids == ("TxA", "TxB")
    meta_iso = dict(ag_iso.source_metadata)
    assert meta_iso["fusion_gene1"] == "A"
    assert meta_iso["fusion_gene2"] == "B"
    assert meta_iso["fusion_gene_id1"] == "GENEA"
    assert meta_iso["fusion_gene_id2"] == "GENEB"
    assert meta_iso["fusion_transcript_id1"] == "TxA"
    assert meta_iso["fusion_transcript_id2"] == "TxB"
    assert json.loads(meta_iso["gene_ids"]) == ["GENEA", "GENEB"]
    assert json.loads(meta_iso["fusion_gene_ids"]) == ["GENEA", "GENEB"]
    assert json.loads(meta_iso["fusion_gene_names"]) == ["A", "B"]
    assert json.loads(meta_iso["fusion_transcript_ids"]) == ["TxA", "TxB"]

    # 2. Caller table (Arriba) with two partner gene IDs and transcript IDs
    arriba_path = tmp_path / "arriba_pair.tsv"
    arriba_path.write_text(
        "#gene1\tgene2\tstrand1(gene/fusion)\tstrand2(gene/fusion)\tbreakpoint1\tbreakpoint2\t"
        "site1\tsite2\ttype\tsplit_reads1\tsplit_reads2\tdiscordant_mates\tcoverage1\tcoverage2\t"
        "confidence\treading_frame\ttags\tretained_protein_domains\tclosest_genomic_breakpoint1\t"
        "closest_genomic_breakpoint2\tgene_id1\tgene_id2\ttranscript_id1\ttranscript_id2\t"
        "direction1\tdirection2\tfilters\tfusion_transcript\tpeptide_sequence\tread_identifiers\n"
        "EIF3K\tCYP39A1\t+/+\t-/-\t19:38620000\t6:46630000\tCDS\tCDS\ttranslocation\t5\t4\t3\t20\t20\t"
        "high\tin-frame\t.\t.\t.\t.\tENSG00000178982\tENSG00000079101\tENST00000249330\tENST00000275016\t"
        "downstream\tupstream\t.\t.\tACDEFGHIKLMNPQ|RSTVWYACDEFGHIK\t.\n"
    )
    tab_ds = load_fusion_input(arriba_path)
    saved_tab = tmp_path / "tab_dataset.json"
    tab_ds.save(saved_tab)
    reloaded_tab = AntigenDataset.load(saved_tab)

    ag_tab = next(iter(reloaded_tab.antigens.values()))
    assert ag_tab.gene_name == "EIF3K--CYP39A1"
    assert ag_tab.gene_id == ""
    assert ag_tab.transcript_ids == ("ENST00000249330", "ENST00000275016")
    meta_tab = dict(ag_tab.source_metadata)
    assert meta_tab["fusion_gene_id1"] == "ENSG00000178982"
    assert meta_tab["fusion_gene_id2"] == "ENSG00000079101"
    assert meta_tab["fusion_transcript_id1"] == "ENST00000249330"
    assert meta_tab["fusion_transcript_id2"] == "ENST00000275016"
    assert json.loads(meta_tab["gene_ids"]) == ["ENSG00000178982", "ENSG00000079101"]
    assert json.loads(meta_tab["fusion_transcript_ids"]) == [
        "ENST00000249330",
        "ENST00000275016",
    ]


# ---------------------------------------------------------------------------
# #1189 — Reject unlocalized / unverified generic sequence from affirmative junction attestation
# ---------------------------------------------------------------------------


def test_generic_sequence_without_junction_cannot_acquire_junction_attestation():
    """Unlocalized fusion inputs fail closed or stay held out; supported junctions admit (#1189)."""
    # Bare generic sequence: no junction marker, no position, no read support, no sample.
    # Topiary>=6.30 fails closed before any fragment can acquire junction attestation.
    with pytest.raises(ValueError, match="junction marker or position"):
        antigens_from_fusions([
            {"gene1": "A", "gene2": "B", "peptide_sequence": "KLAEMLGDLSAGLKTRVFL"}
        ])

    # Read count alone without junction localization is likewise rejected
    with pytest.raises(ValueError, match="junction marker or position"):
        antigens_from_fusions([
            {
                "gene1": "A",
                "gene2": "B",
                "peptide_sequence": "KLAEMLGDLSAGLKTRVFL",
                "supporting_reads": 25,
            }
        ])

    # An unlocalized Isovar fusion spanning the full sequence without junction
    # coordinates enters Vaxrank but cannot acquire affirmative junction attestation
    unloc_iso_ds = antigens_from_fusions(
        _isovar_fusion_set(
            _isovar_fusion_candidate(
                amino_acids="MLAEMLGDLSAGLKTRVFL",
                target_intervals=((0, 19),),
                reads=25,
                fragments=12,
                origin={"fusion_id": "A--B"},
            ),
            sample_id="S",
        )
    )
    unloc_ag = next(iter(unloc_iso_ds.antigens.values()))
    assert unloc_ag.tumor_specificity.status == ATTESTATION_HELD_OUT
    assert not unloc_ag.tumor_specificity.admits_construct
    assert unloc_ag.tumor_specificity.requires_review is True
    assert unloc_ag.tumor_specificity.patient_specific is False
    assert unloc_ag.tumor_specificity.evidence_kind != "rna_fusion_junction"
    assert "missing_fusion_junction_localization" in unloc_ag.tumor_specificity.rationale_code
    assert all(r.passed is False for r in unloc_ag.tumor_specificity.evidence_records)

    # Localized junction without any RNA read/fragment support is also held out
    localized_unsupported_ds = antigens_from_fusions([
        {"gene1": "A", "gene2": "B", "peptide_sequence": "KLAEMLGDLS|AGLKTRVFL"}
    ])
    loc_unsup_ag = next(iter(localized_unsupported_ds.antigens.values()))
    assert loc_unsup_ag.tumor_specificity.status == ATTESTATION_HELD_OUT
    assert not loc_unsup_ag.tumor_specificity.admits_construct
    assert "missing_rna_fusion_support" in loc_unsup_ag.tumor_specificity.rationale_code
    # Narrow junction boundary mask is still preserved
    assert loc_unsup_ag.targetable_mask.intervals[0].start == 10
    assert loc_unsup_ag.targetable_mask.intervals[0].end == 10

    # Positive control: localized junction with RNA read support is admitted
    control_ds = antigens_from_fusions([
        {
            "gene1": "A",
            "gene2": "B",
            "peptide_sequence": "KLAEMLGDLS|AGLKTRVFL",
            "supporting_reads": 15,
        }
    ])
    ctrl_ag = next(iter(control_ds.antigens.values()))
    assert ctrl_ag.tumor_specificity.status == ATTESTATION_ADMITTED
    assert ctrl_ag.tumor_specificity.admits_construct
    assert ctrl_ag.tumor_specificity.patient_specific is True
    assert ctrl_ag.tumor_specificity.evidence_kind == "rna_fusion_junction"
    assert ctrl_ag.targetable_mask.intervals[0].start == 10
    assert ctrl_ag.targetable_mask.intervals[0].end == 10
    assert ctrl_ag.interval_is_targetable(5, 14)
    assert not ctrl_ag.interval_is_targetable(0, 10)
    assert not ctrl_ag.interval_is_targetable(10, 19)
    # Clean boundary at 10: among 8-mers starting at 2, 6, 10, only [6, 14) crosses (#1194)
    assert not ctrl_ag.interval_is_targetable(2, 10)
    assert ctrl_ag.interval_is_targetable(6, 14)
    assert not ctrl_ag.interval_is_targetable(10, 18)


def test_isovar_fusion_enforces_min_supporting_reads_and_preserves_disjoint_intervals():
    """Isovar fusion inputs honor min_supporting_reads (preferring fragments) and disjoint intervals."""
    cand_set = _isovar_fusion_set(
        _isovar_fusion_candidate(
            amino_acids="MLAEMLGDLSAGLKTRVFLACDEFGHIKLMNPQRSTVWYA",  # 40 aa
            target_intervals=((10, 10), (35, 36)),
            reads=2,
            fragments=1,
        ),
        sample_id="S",
    )
    # Threshold above measured fragment support (1 < 2 and 1 < 50) filters out the candidate
    assert len(antigens_from_fusions(cand_set, min_supporting_reads=50).antigens) == 0
    assert len(antigens_from_fusions(cand_set, min_supporting_reads=2).antigens) == 0

    # Threshold at measured fragment support retains both disjoint intervals cleanly
    kept = antigens_from_fusions(cand_set, min_supporting_reads=1)
    ag = next(iter(kept.antigens.values()))
    assert [(iv.start, iv.end) for iv in ag.targetable_mask.intervals] == [
        (10, 10),
        (35, 36),
    ]
    assert ag.interval_is_targetable(6, 14)
    assert not ag.interval_is_targetable(15, 25)
    assert ag.interval_is_targetable(31, 39)

    # Reads-only Isovar fusion falls back to read count cleanly
    reads_only_set = _isovar_fusion_set(
        _isovar_fusion_candidate(
            amino_acids="MLAEMLGDLSAGLKTRVFLACDEFGHIKLMNPQRSTVWYA",
            target_intervals=((10, 10), (35, 36)),
            reads=2,
            fragments=None,
        ),
        sample_id="S",
    )
    assert len(antigens_from_fusions(reads_only_set, min_supporting_reads=2).antigens) == 1
    assert len(antigens_from_fusions(reads_only_set, min_supporting_reads=3).antigens) == 0


# ---------------------------------------------------------------------------
# #1194 — Separate protein target overlap from antigen admission
# ---------------------------------------------------------------------------


def test_fixed_protein_overlap_stays_constant_while_admission_varies_by_evidence():
    """Hold protein and intervals fixed; vary absent, conflicting, and qualifying evidence (#1194)."""
    policy = FusionAdmissionPolicy(require_sample_id=True, min_supporting_reads=5)
    seq = "KLAEMLGDLS|AGLKTRVFL"  # clean boundary at 10

    # 1. Absent RNA support & sample
    absent_ds = antigens_from_fusions(
        [{"gene1": "A", "gene2": "B", "peptide_sequence": seq}],
        admission_policy=policy,
    )
    absent_ag = next(iter(absent_ds.antigens.values()))

    # 2. Qualifying support without sample attribution
    no_sample_ds = antigens_from_fusions(
        [{"gene1": "A", "gene2": "B", "peptide_sequence": seq, "supporting_reads": 12}],
        admission_policy=policy,
    )
    no_sample_ag = next(iter(no_sample_ds.antigens.values()))

    # 3. Qualifying sample-specific junction support (and no DNA event required)
    qualifying_ds = antigens_from_fusions(
        [{"gene1": "A", "gene2": "B", "peptide_sequence": seq, "supporting_reads": 12}],
        scope=InputScope(sample_id="TUMOR_1"),
        admission_policy=policy,
    )
    qualifying_ag = next(iter(qualifying_ds.antigens.values()))

    # 4. Conflicting declared sample vs recorded evidence sample
    conflicting_ag = evaluate_antigen_admission(
        qualifying_ag,
        policy=policy,
        declared_sample_id="TUMOR_OTHER",
    )

    # Overlap geometry at boundary 10 is identical across all four evidence states:
    # among 8-mers starting at 2, 6, 10, ONLY [6, 14) crosses.
    for ag in (absent_ag, no_sample_ag, qualifying_ag, conflicting_ag):
        assert ag.amino_acids == "KLAEMLGDLSAGLKTRVFL"
        assert [(iv.start, iv.end) for iv in ag.targetable_mask.intervals] == [(10, 10)]
        assert not ag.interval_is_targetable(2, 10)
        assert ag.interval_is_targetable(6, 14)
        assert not ag.interval_is_targetable(10, 18)

    # Admission decisions and machine-readable rationales vary strictly with evidence
    assert absent_ag.tumor_specificity.status == ATTESTATION_HELD_OUT
    assert "missing_rna_fusion_support" in absent_ag.tumor_specificity.rationale_code

    assert no_sample_ag.tumor_specificity.status == ATTESTATION_HELD_OUT
    assert "missing_sample_id" in no_sample_ag.tumor_specificity.rationale_code

    assert qualifying_ag.tumor_specificity.status == ATTESTATION_ADMITTED
    assert qualifying_ag.tumor_specificity.admits_construct
    assert qualifying_ag.origin is not None
    assert qualifying_ag.origin.rna_product == "fusion"
    assert qualifying_ag.origin.variants == ()  # missing DNA event does not exclude RNA fusion

    assert conflicting_ag.tumor_specificity.status == ATTESTATION_HELD_OUT
    assert not conflicting_ag.tumor_specificity.admits_construct
    assert "conflicting_evidence_samples" in conflicting_ag.tumor_specificity.rationale_code


def test_disjoint_fusion_and_substitution_targets_keep_evidence_separate():
    """For [(10, 10), (35, 36)], evidence for one target cannot silently attest the other (#1194)."""
    seq = "MLAEMLGDLSAGLKTRVFLACDEFGHIKLMNPQRSTVWYA"  # 40 aa
    cand_set = _isovar_fusion_set(
        _isovar_fusion_candidate(
            amino_acids=seq,
            target_intervals=((10, 10), (35, 36)),
            reads=8,
            fragments=4,
            origin={
                "fusion_id": "A--B",
                "coding_start": 0,
                "junctions": [
                    {
                        "query_interval": [30, 30],
                        "left": ["chr1", 1000, "+"],
                        "right": ["chr2", 2000, "+"],
                    }
                ],
                "variant": {
                    "contig": "2",
                    "start": 2075,
                    "ref": "G",
                    "alt": "A",
                    "reference_name": "GRCh38",
                },
            },
        ),
        sample_id="S",
    )

    # With fusion junction RNA support alone (no somatic variant attestation for (35, 36)),
    # compound admission under FusionAdmissionPolicy holds out for the unattested target.
    policy = FusionAdmissionPolicy(require_sample_id=True)
    held_compound = next(
        iter(antigens_from_fusions(cand_set, admission_policy=policy).antigens.values())
    )
    assert held_compound.tumor_specificity.status == ATTESTATION_HELD_OUT
    assert "unattested_non_junction_target" in held_compound.tumor_specificity.rationale_code
    assert [(iv.start, iv.end) for iv in held_compound.targetable_mask.intervals] == [
        (10, 10),
        (35, 36),
    ]

    # Separating targets keeps fusion (10, 10) admitted while substitution (35, 36) stays held out
    parts_fusion_only = separate_target_antigens(held_compound)
    assert set(parts_fusion_only) == {(10, 10), (35, 36)}
    fusion_part = parts_fusion_only[(10, 10)]
    sub_part = parts_fusion_only[(35, 36)]
    assert fusion_part.kind == ANTIGEN_KIND_FUSION
    assert fusion_part.tumor_specificity.admits_construct
    assert fusion_part.interval_is_targetable(6, 14)
    assert not fusion_part.interval_is_targetable(31, 39)
    assert sub_part.kind == ANTIGEN_KIND_MUTATION
    assert not sub_part.tumor_specificity.admits_construct
    assert sub_part.tumor_specificity.rationale_code == "missing_target_evidence"
    assert sub_part.interval_is_targetable(31, 39)
    assert not sub_part.interval_is_targetable(6, 14)

    # Supplying ONLY substitution attestation admits (35, 36) without admitting an unattested junction
    sub_attestation = TumorSpecificityAttestation(
        status=ATTESTATION_ADMITTED,
        evidence_kind="somatic_dna_variant",
        evidence_source="somatic_caller",
        patient_specific=True,
        rationale_code="somatic_snv_confirmed",
        evidence_records=(
            TumorSpecificityEvidence(
                evidence_kind="somatic_dna_variant",
                evidence_source="somatic_caller",
                sample_id="S",
                patient_specific=True,
                passed=True,
            ),
        ),
    )
    no_fusion_support = next(
        iter(
            antigens_from_fusions(
                _isovar_fusion_set(
                    _isovar_fusion_candidate(
                        amino_acids=seq,
                        target_intervals=((10, 10), (35, 36)),
                        reads=0,
                        fragments=0,
                        origin={
                            "fusion_id": "A--B",
                            "coding_start": 0,
                            "junctions": [
                                {
                                    "query_interval": [30, 30],
                                    "left": ["chr1", 1000, "+"],
                                    "right": ["chr2", 2000, "+"],
                                }
                            ],
                        },
                    ),
                    sample_id="S",
                )
            ).antigens.values()
        )
    )
    parts_sub_only = separate_target_antigens(
        no_fusion_support, target_attestations={(35, 36): sub_attestation}
    )
    assert not parts_sub_only[(10, 10)].tumor_specificity.admits_construct
    assert parts_sub_only[(35, 36)].tumor_specificity.admits_construct

    # Supplying BOTH fusion support AND substitution attestation admits the compound record
    admitted_compound = next(
        iter(
            antigens_from_fusions(
                cand_set,
                admission_policy=policy,
                target_attestations={(35, 36): sub_attestation},
            ).antigens.values()
        )
    )
    assert admitted_compound.tumor_specificity.admits_construct


def test_direct_and_reloaded_fusions_preserve_distinct_origins_and_partial_completeness(tmp_path):
    """Direct vs reloaded inputs keep identical origins, masks, units, completeness, and reasons (#1194)."""
    # Two fusions sharing the EXACT same amino-acid sequence from two distinct gene pairs/breakpoints,
    # plus a partial Isovar fusion.
    shared_seq = "ACDEFGHIKLMNPQ|RSTVWYACDEFGHIK"
    table_path = tmp_path / "identical_seq_fusions.tsv"
    table_path.write_text(
        "gene1\tgene2\tbreakpoint1\tbreakpoint2\tpeptide_sequence\tsupporting_reads\tspanning_fragments\n"
        f"GENE1\tGENE2\tchr1:1000:+\tchr2:2000:+\t{shared_seq}\t14\t11\n"
        f"GENE3\tGENE4\tchr3:3000:+\tchr4:4000:+\t{shared_seq}\t9\t7\n",
        encoding="utf-8",
    )
    direct_tab = load_fusion_input(table_path, scope=InputScope(sample_id="S1"))
    assert len(direct_tab.antigens) == 2
    saved_tab_path = tmp_path / "tab_reloaded.json"
    direct_tab.save(saved_tab_path)
    reloaded_tab = AntigenDataset.load(saved_tab_path)

    assert set(reloaded_tab.antigens) == set(direct_tab.antigens)
    # Identical sequences stay separate with distinct origins and partner provenance
    origins = [ag.origin for ag in reloaded_tab.antigens.values()]
    assert len({ag.amino_acids for ag in reloaded_tab.antigens.values()}) == 1
    assert origins[0] != origins[1]
    for key, direct_ag in direct_tab.antigens.items():
        reloaded_ag = reloaded_tab.antigens[key]
        assert reloaded_ag == direct_ag

    # Partial Isovar fusion direct vs reloaded preserves partial completeness, offset, and exact units
    partial_cand = _isovar_fusion_candidate(
        candidate_id="part-iso",
        amino_acids="KLAEMLGDLSAGLKTRVFL",
        target_intervals=((10, 10),),
        completeness="partial",
        partial=True,
        starts_at_reference_start=False,
        ends_with_stop_codon=False,
        reads=6,
        fragments=3,
    )
    partial_set = _isovar_fusion_set(partial_cand, sample_id="S2")
    direct_iso = antigens_from_fusions(partial_set, padding_around_junction=5)
    saved_iso_path = tmp_path / "iso_partial_reloaded.json"
    direct_iso.save(saved_iso_path)
    reloaded_iso = AntigenDataset.load(saved_iso_path)

    ag_direct = next(iter(direct_iso.antigens.values()))
    ag_reloaded = next(iter(reloaded_iso.antigens.values()))
    assert ag_reloaded == ag_direct
    assert ag_reloaded.source_protein_completeness == SOURCE_PROTEIN_PARTIAL
    assert ag_reloaded.source_protein_offset == 5  # 10 - 5
    assert ag_reloaded.source_protein_length is None
    assert ag_reloaded.source_protein_sha256 == ""
    assert {
        (r.unit, r.numeric_value) for r in ag_reloaded.tumor_specificity.evidence_records
    } == {("supporting_reads", 6.0), ("supporting_fragments", 3.0)}

