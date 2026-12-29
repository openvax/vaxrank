"""Regression tests for CTA boolean guards, normal-observation consistency, and Isovar filter/unresolved handling.

Covers openvax/vaxrank#1338, #1339, #1340, and #1341.
"""

from dataclasses import replace
import json

import numpy as np
import pandas as pd
import pytest
from isovar.rna_candidates import RNACandidate, RNACandidateSet, RNASupport
from topiary import ProteinFragment

from vaxrank.antigen_input import AntigenDataset
from vaxrank.cta_admission import CTAAdmissionPolicy, PatientTumorExpressionEvidence
from vaxrank.cta_expression import CTAExpressionDecision
from vaxrank.isovar_antigens import (
    antigens_from_fragments,
    antigens_from_isovar,
    isovar_evidence_summary,
)
from vaxrank.native_serialization import from_native_json
from vaxrank.normal_observations import (
    MatchedNormalObservation,
    STATE_MISSING,
    STATE_NOT_ASSESSED,
    STATE_OBSERVED_ALT,
    STATE_ZERO_ALT_ADEQUATE,
    adjudicate_somatic_attestation_with_normal,
    format_normal_product_summary,
    summarize_normal_assessment,
)
from vaxrank.vaccine_antigen import (
    TumorSpecificityAttestation,
    TumorSpecificityEvidence,
)


# ---------------------------------------------------------------------------
# #1338 — Reject boolean flags as quantitative CTA expression or thresholds
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "bad_bool",
    [
        True,
        False,
        np.bool_(True),
        np.bool_(False),
        pd.Series([True], dtype="boolean").iloc[0],
        pd.Series([False], dtype="boolean").iloc[0],
    ],
)
def test_cta_policy_expression_and_decisions_reject_boolean_scalars(bad_bool):
    """Python and NumPy/Pandas scalar booleans cannot satisfy CTA thresholds or measurements (#1338)."""
    with pytest.raises(ValueError, match="not boolean"):
        CTAAdmissionPolicy(bad_bool, "TPM")

    with pytest.raises(ValueError, match="not boolean"):
        PatientTumorExpressionEvidence(
            "ENSG00000000001", "T", bad_bool, "TPM", "table", "1", assay="RNA"
        )

    with pytest.raises(ValueError, match="not boolean"):
        CTAExpressionDecision("ENSG00000000001", bad_bool)

    with pytest.raises(ValueError, match="not boolean"):
        TumorSpecificityEvidence(
            evidence_kind="patient_tumor_expression",
            evidence_source="table",
            numeric_value=bad_bool,
            unit="TPM",
        )

    with pytest.raises(ValueError, match="not boolean"):
        TumorSpecificityEvidence(
            evidence_kind="patient_tumor_expression",
            evidence_source="table",
            threshold=bad_bool,
            unit="TPM",
        )


def test_cta_policy_and_expression_reject_booleans_at_deserialization():
    """JSON/native deserialization rejects boolean thresholds and expression values (#1338)."""
    policy_payload = json.dumps(
        {
            "__class__": {
                "__module__": "vaxrank.cta_admission",
                "__name__": "CTAAdmissionPolicy",
            },
            "min_tumor_expression": True,
            "expression_unit": "TPM",
        }
    )
    with pytest.raises(ValueError, match="not boolean"):
        from_native_json(policy_payload, CTAAdmissionPolicy)

    expr_payload = json.dumps(
        {
            "__class__": {
                "__module__": "vaxrank.cta_admission",
                "__name__": "PatientTumorExpressionEvidence",
            },
            "gene_id": "ENSG00000000001",
            "sample_id": "T",
            "value": True,
            "unit": "TPM",
            "evidence_source": "table",
            "evidence_version": "1",
            "assay": "RNA",
        }
    )
    with pytest.raises(ValueError, match="not boolean"):
        from_native_json(expr_payload, PatientTumorExpressionEvidence)

    with pytest.raises(ValueError, match="not boolean"):
        CTAAdmissionPolicy.from_dict({"min_tumor_expression": False, "expression_unit": "TPM"})


@pytest.mark.parametrize("bad_value", [None, pd.NA, "true", "false", "", float("nan"), float("inf"), float("-inf"), -0.5])
def test_cta_policy_and_expression_reject_missing_and_non_finite_values(bad_value):
    """Missing, non-numeric, negative, and non-finite inputs fail cleanly while 0 and positives work (#1338)."""
    with pytest.raises(ValueError):
        CTAAdmissionPolicy(bad_value, "TPM")
    with pytest.raises(ValueError):
        PatientTumorExpressionEvidence(
            "ENSG00000000001", "T", bad_value, "TPM", "table", "1", assay="RNA"
        )


def test_cta_preserves_measured_zero_and_requires_positive_threshold():
    """Measured zero expression is preserved; thresholds must be strictly positive (#1338)."""
    with pytest.raises(ValueError, match="greater than zero"):
        CTAAdmissionPolicy(0, "TPM")
    with pytest.raises(ValueError, match="greater than zero"):
        CTAAdmissionPolicy(0.0, "TPM")

    policy = CTAAdmissionPolicy(0.5, "TPM")
    assert policy.min_tumor_expression == 0.5

    zero = PatientTumorExpressionEvidence(
        "ENSG00000000001", "T", 0, "TPM", "table", "1", assay="RNA"
    )
    assert zero.value == 0.0
    assert zero.value < policy.min_tumor_expression

    positive = PatientTumorExpressionEvidence(
        "ENSG00000000001", "T", np.float64(2.5), "TPM", "table", "1", assay="RNA"
    )
    assert positive.value == 2.5
    assert positive.value >= policy.min_tumor_expression

    decision_zero = CTAExpressionDecision("ENSG00000000001", 0)
    assert decision_zero.value == 0.0
    decision_missing = CTAExpressionDecision("ENSG00000000001", None)
    assert decision_missing.value is None


# ---------------------------------------------------------------------------
# #1339 — Consistent matched-normal summary and adjudication policy
# ---------------------------------------------------------------------------


def test_normal_assessment_and_adjudication_agree_across_unassessed_missing_rna_and_clean_dna():
    """Summary and adjudication follow one explicit policy across all matched-normal states (#1339)."""
    somatic = TumorSpecificityAttestation("admitted", "declared_somatic_event", "input")

    # 1. No records -> explicitly not assessed; neither summary nor adjudication raises review.
    unassessed_summary = summarize_normal_assessment(somatic, [])
    unassessed_decision = adjudicate_somatic_attestation_with_normal(somatic, [])
    assert unassessed_summary["assessed"] is False
    assert unassessed_summary["normal_dna_state"] == STATE_NOT_ASSESSED
    assert unassessed_summary["normal_rna_state"] == STATE_NOT_ASSESSED
    assert unassessed_summary["conflict"] is False
    assert unassessed_summary["review_reasons"] == []
    assert unassessed_decision.status == "admitted"
    assert unassessed_decision.requires_review is False
    assert format_normal_product_summary(unassessed_summary)["headline"] == "Matched normal: not assessed."

    # 2. DNA library record with unknown counts -> assessed, DNA missing, review flagged (not held out).
    unknown_counts = [MatchedNormalObservation("DNA", "N", "pipeline")]
    missing_summary = summarize_normal_assessment(somatic, unknown_counts)
    missing_decision = adjudicate_somatic_attestation_with_normal(somatic, unknown_counts)
    assert missing_summary["assessed"] is True
    assert missing_summary["normal_dna_state"] == STATE_MISSING
    assert missing_summary["conflict"] is False
    assert missing_summary["review_reasons"] == ["matched_normal_dna_missing"]
    assert missing_decision.status == "admitted"
    assert missing_decision.requires_review is True
    assert "matched_normal_dna_missing" in missing_decision.rationale_code

    # 3. RNA-only observation -> assessed, DNA missing, review flagged (not held out).
    rna_only = [MatchedNormalObservation("RNA", "N_RNA", "pipeline", depth=30, alt_count=0)]
    rna_summary = summarize_normal_assessment(somatic, rna_only)
    rna_decision = adjudicate_somatic_attestation_with_normal(somatic, rna_only)
    assert rna_summary["assessed"] is True
    assert rna_summary["normal_dna_state"] == STATE_MISSING
    assert rna_summary["normal_rna_state"] == STATE_ZERO_ALT_ADEQUATE
    assert rna_summary["conflict"] is False
    assert rna_summary["review_reasons"] == ["matched_normal_dna_missing"]
    assert rna_decision.status == "admitted"
    assert rna_decision.requires_review is True

    # 4. Adequate DNA with measured zero -> assessed, clean, admitted without review.
    clean_dna = [MatchedNormalObservation("DNA", "N", "pipeline", depth=40, alt_count=0)]
    clean_summary = summarize_normal_assessment(somatic, clean_dna)
    clean_decision = adjudicate_somatic_attestation_with_normal(somatic, clean_dna)
    assert clean_summary["assessed"] is True
    assert clean_summary["normal_dna_state"] == STATE_ZERO_ALT_ADEQUATE
    assert clean_summary["conflict"] is False
    assert clean_summary["review_reasons"] == []
    assert clean_decision.status == "admitted"
    assert clean_decision.requires_review is False

    # 5. Observed normal ALT support -> conflict hold (distinct from missing-DNA review flag).
    alt_dna = [MatchedNormalObservation("DNA", "N", "pipeline", depth=40, alt_count=3)]
    conflict_summary = summarize_normal_assessment(somatic, alt_dna)
    conflict_decision = adjudicate_somatic_attestation_with_normal(somatic, alt_dna)
    assert conflict_summary["assessed"] is True
    assert conflict_summary["normal_dna_state"] == STATE_OBSERVED_ALT
    assert conflict_summary["conflict"] is True
    assert conflict_summary["conflict_reasons"] == ["observed_normal_dna_alt_support"]
    assert conflict_decision.status == "held_out"
    assert conflict_decision.requires_review is True


# ---------------------------------------------------------------------------
# #1340 — Explicit Isovar passes_all_filters=False blocks admission
# ---------------------------------------------------------------------------


def _sample_rna_candidate(candidate_id="x", *, origin=None, reasons=()):
    return RNACandidate(
        candidate_id=candidate_id,
        kind="variant",
        amino_acids="MAAAAAAAA",
        nucleotide_sequence="ATG" + "GCT" * 8 + "TAA",
        target_intervals=((3, 4),),
        ends_with_stop_codon=True,
        starts_at_reference_start=True,
        completeness="complete",
        partial=False,
        ambiguous=False,
        rna_support=RNASupport(reads=10, fragments=10),
        origin=origin if origin is not None else {},
        reasons=reasons,
    )


def _sample_fragment(fragment_id="x", *, annotations=None):
    return ProteinFragment(
        fragment_id=fragment_id,
        source_type="variant:rna_assembled",
        sequence="MAAAAAAAA",
        target_intervals=[(3, 4)],
        sample_name="T",
        n_rna_alt_reads_supporting_protein_sequence=10,
        n_rna_alt_fragments_supporting_protein_sequence=10,
        annotations={
            "isovar_candidate_id": fragment_id,
            "isovar_kind": "variant",
            **(annotations or {}),
        },
    )


def test_isovar_failed_filter_flag_blocks_admission_and_survives_replay(tmp_path):
    """Explicit passes_all_filters=False holds out candidate with or without isovar_filters_failed reason (#1340)."""
    base = _sample_rna_candidate()
    cs = RNACandidateSet(candidates=(base,), sample_id="T", source="rna")

    # 1. Flag alone (empty reasons) -> held out with single isovar_filters_failed reason, retained for reporting
    flag_only = replace(base, origin={"filters": {"passes_all_filters": False}}, reasons=())
    ds_flag = antigens_from_isovar(replace(cs, candidates=(flag_only,)).to_dict(), somatic=True)
    ag_flag = ds_flag.antigens["x"]
    assert ag_flag.tumor_specificity.status == "held_out"
    assert ag_flag.tumor_specificity.requires_review is True
    assert ag_flag.tumor_specificity.rationale_code == "isovar:isovar_filters_failed"
    ev_flag = next(iter(ds_flag.source_evidence.values()))
    assert ev_flag["decisions"][0]["reasons"] == ["isovar_filters_failed"]

    # Replay preserves the exact decision without duplicating the reason
    saved = tmp_path / "isovar_failed_filter.json"
    ds_flag.save(saved)
    reloaded = AntigenDataset.load(saved)
    assert reloaded.antigens["x"].tumor_specificity.status == "held_out"
    assert reloaded.antigens["x"].tumor_specificity.rationale_code == "isovar:isovar_filters_failed"
    assert next(iter(reloaded.source_evidence.values()))["decisions"][0]["reasons"] == [
        "isovar_filters_failed"
    ]

    # 2. Reason alone (no filters mapping) -> held out identically
    reason_only = replace(base, origin={}, reasons=("isovar_filters_failed",))
    ds_reason = antigens_from_isovar(replace(cs, candidates=(reason_only,)).to_dict(), somatic=True)
    assert ds_reason.antigens["x"].tumor_specificity.status == "held_out"
    assert next(iter(ds_reason.source_evidence.values()))["decisions"][0]["reasons"] == [
        "isovar_filters_failed"
    ]

    # 3. Both flag and reason -> held out with NO duplicate reason
    both = replace(
        base,
        origin={"filters": {"passes_all_filters": False}},
        reasons=("isovar_filters_failed",),
    )
    ds_both = antigens_from_isovar(replace(cs, candidates=(both,)).to_dict(), somatic=True)
    assert ds_both.antigens["x"].tumor_specificity.status == "held_out"
    assert ds_both.antigens["x"].tumor_specificity.rationale_code == "isovar:isovar_filters_failed"
    assert next(iter(ds_both.source_evidence.values()))["decisions"][0]["reasons"] == [
        "isovar_filters_failed"
    ]

    # 4. Contradictory pass flag + failure reason -> rejected loudly
    contradictory = replace(
        base,
        origin={"filters": {"passes_all_filters": True}},
        reasons=("isovar_filters_failed",),
    )
    with pytest.raises(ValueError, match="contradicts isovar_filters_failed"):
        antigens_from_isovar(replace(cs, candidates=(contradictory,)).to_dict(), somatic=True)

    # 5. Missing filter data -> admitted under somatic=True
    ds_missing = antigens_from_isovar(replace(cs, candidates=(base,)).to_dict(), somatic=True)
    assert ds_missing.antigens["x"].tumor_specificity.status == "admitted"


def test_direct_fragment_failed_filter_flag_and_contradiction_checks():
    """Direct ProteinFragment inputs enforce passes_all_filters=False and contradictions (#1340)."""
    # Flag alone on direct fragment (bypassing fragments_from_isovar)
    frag_flag = _sample_fragment(annotations={"isovar_passes_all_filters": False})
    ds_flag = antigens_from_fragments([frag_flag], somatic=True)
    assert ds_flag.antigens["x"].tumor_specificity.status == "held_out"
    assert next(iter(ds_flag.source_evidence.values()))["decisions"][0]["reasons"] == [
        "isovar_filters_failed"
    ]

    # Origin filter flag alone on direct fragment
    frag_origin_flag = _sample_fragment(
        annotations={"isovar_origin": {"filters": {"passes_all_filters": False}}}
    )
    ds_origin = antigens_from_fragments([frag_origin_flag], somatic=True)
    assert ds_origin.antigens["x"].tumor_specificity.status == "held_out"

    # Both flag and reason -> deduplicated
    frag_both = _sample_fragment(
        annotations={
            "isovar_passes_all_filters": False,
            "isovar_reasons": ["isovar_filters_failed"],
        }
    )
    ds_both = antigens_from_fragments([frag_both], somatic=True)
    assert next(iter(ds_both.source_evidence.values()))["decisions"][0]["reasons"] == [
        "isovar_filters_failed"
    ]

    # Contradictory pass flag + reason -> ValueError
    frag_bad = _sample_fragment(
        annotations={
            "isovar_passes_all_filters": True,
            "isovar_reasons": ["isovar_filters_failed"],
        }
    )
    with pytest.raises(ValueError, match="contradicts isovar_filters_failed"):
        antigens_from_fragments([frag_bad], somatic=True)

    # Conflicting annotation vs origin pass flags -> ValueError
    frag_conflict = _sample_fragment(
        annotations={
            "isovar_passes_all_filters": True,
            "isovar_origin": {"filters": {"passes_all_filters": False}},
        }
    )
    with pytest.raises(ValueError, match="Conflicting Isovar passes_all_filters"):
        antigens_from_fragments([frag_conflict], somatic=True)


# ---------------------------------------------------------------------------
# #1341 — isovar_evidence_summary surfaces unified unresolved outcomes
# ---------------------------------------------------------------------------


def test_isovar_evidence_summary_reports_unified_unresolved_outcomes_and_replay(tmp_path):
    """Unified unresolved entries appear separately from held-out coding candidates and survive replay (#1341)."""
    # 1. Empty run (no candidates, no unresolved)
    empty_cs = RNACandidateSet(candidates=(), sample_id="T", source="rna", unresolved=())
    empty_ds = antigens_from_isovar(empty_cs, somatic=True)
    (empty_text,) = isovar_evidence_summary(empty_ds.source_evidence)
    assert empty_text == "rna_candidates / T: 0 coding candidates, 0 admitted, 0 held out"
    assert "unresolved" not in empty_text

    # 2. Unresolved-only run
    unres_cs = RNACandidateSet(
        candidates=(),
        sample_id="T",
        source="rna",
        unresolved=(
            {"kind": "variant", "event_id": "v1", "reason": "no_reconstructed_protein_hypotheses"},
        ),
    )
    unres_ds = antigens_from_isovar(unres_cs, somatic=True)
    (unres_text,) = isovar_evidence_summary(unres_ds.source_evidence)
    assert "0 coding candidates, 0 admitted, 0 held out" in unres_text
    assert "1 unresolved (no_reconstructed_protein_hypotheses (1))" in unres_text

    # Replay preserves unresolved counts and reasons identically
    saved = tmp_path / "unresolved_replay.json"
    unres_ds.save(saved)
    reloaded = AntigenDataset.load(saved)
    assert isovar_evidence_summary(reloaded.source_evidence) == [unres_text]

    # 3. Mixed run: 1 admitted coding candidate + 1 held-out coding candidate + 1 unresolved event
    admitted_cand = _sample_rna_candidate("ok")
    held_cand = replace(
        _sample_rna_candidate("low"),
        rna_support=RNASupport(reads=0, fragments=0),
    )
    mixed_cs = RNACandidateSet(
        candidates=(admitted_cand, held_cand),
        sample_id="T",
        source="rna",
        unresolved=(
            {"kind": "variant", "event_id": "v2", "reason": "no_reconstructed_protein_hypotheses"},
        ),
    )
    mixed_ds = antigens_from_isovar(mixed_cs, somatic=True)
    (mixed_text,) = isovar_evidence_summary(mixed_ds.source_evidence)
    assert "2 coding candidates, 1 admitted, 1 held out" in mixed_text
    assert "1 unresolved (no_reconstructed_protein_hypotheses (1))" in mixed_text
    assert "insufficient_rna_fragments (1)" in mixed_text

    # 4. Unresolved outcome with no reason still counted explicitly
    no_reason_cs = RNACandidateSet(
        candidates=(),
        sample_id="T",
        source="rna",
        unresolved=({"kind": "variant", "event_id": "v3"},),
    )
    no_reason_ds = antigens_from_isovar(no_reason_cs, somatic=True)
    (no_reason_text,) = isovar_evidence_summary(no_reason_ds.source_evidence)
    assert "1 unresolved (unspecified_unresolved_outcome (1))" in no_reason_text

    # 5. Hybrid payload containing both unified `unresolved` and legacy `models` does not double-count
    hybrid_evidence = {
        "ev-hybrid": {
            "family": "variant_orfs",
            "decisions": [],
            "isovar_result": {
                "sample_id": "T",
                "models": [{"model_id": "m1", "reason": "no_alt_reads"}],
                "unresolved": [{"kind": "variant", "model_id": "m1", "reason": "no_alt_reads"}],
            },
        }
    }
    (hybrid_text,) = isovar_evidence_summary(hybrid_evidence)
    assert "1 unresolved (no_alt_reads (1))" in hybrid_text
    assert "(2)" not in hybrid_text


def test_report_ranking_highlights_emits_normal_dna_clean_badge():
    """Executive ranking highlights match STATE_ZERO_ALT_ADEQUATE so clean normal DNA renders."""
    from vaxrank.report import TemplateDataCreator
    from vaxrank.vaccine_antigen import AminoAcidInterval, TargetableMask, VaccineAntigen
    from vaxrank.vaccine_peptide import VaccinePeptide

    clean_ag = VaccineAntigen(
        kind="mutation",
        amino_acids="MAAAAAAAAKL",
        targetable_mask=TargetableMask((AminoAcidInterval(3, 4),)),
        tumor_specificity=TumorSpecificityAttestation(
            "admitted", "declared_somatic_event", "input"
        ),
        normal_observations=(
            MatchedNormalObservation("DNA", "N1", "dragen", depth=40, alt_count=0),
        ),
    )
    top = VaccinePeptide(antigen=clean_ag, epitopes=[])
    highlights = TemplateDataCreator._candidate_ranking_highlights(top)
    assert highlights["normal_badge"] == "Normal DNA clean"
    assert highlights["normal_flag"] == "clean"


def test_v2_dataset_preserves_numpy_ints_and_keeps_bool_distinct_from_int(tmp_path):
    """Constant NumPy int columns and mixed [True, 1] object columns round-trip cleanly in v2 Parquet and TSV."""
    from topiary import TopiaryResult
    from vaxrank.epitope_dataset import EpitopeDataset

    df = pd.DataFrame(
        {
            "input_host_taxon_id": pd.Series([9606, 9606], dtype="int64"),
            "input_source": pd.Series([True, 1], dtype="object"),
            "peptide": ["SIINFEKL", "GILGFVFTL"],
        }
    )
    ds = EpitopeDataset(result=TopiaryResult(df))
    for ext in (".parquet", ".tsv"):
        path = tmp_path / f"types{ext}"
        ds.save(path)
        loaded = EpitopeDataset.load(path)
        assert loaded.result.df["input_host_taxon_id"].tolist() == [9606, 9606]
        assert loaded.result.df["peptide"].tolist() == ["SIINFEKL", "GILGFVFTL"]
        # Both rows retain distinct values rather than collapsing bool True and int 1.
        vals = loaded.result.df["input_source"].tolist()
        assert len(vals) == 2
        assert str(vals[0]) != str(vals[1]) or type(vals[0]) is not type(vals[1])

