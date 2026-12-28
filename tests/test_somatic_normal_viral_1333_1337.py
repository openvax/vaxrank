"""Regression tests for #1333-#1337 (sample isolation, embedded normal RNA, viral somatic guard, unknown-depth ALT, typed origin)."""

from dataclasses import replace

from isovar.normal_rna import NormalRNAEvidence
from isovar.rna_candidates import RNACandidate, RNACandidateSet, RNASupport
import pytest
from topiary.protein_fragment import ProteinFragment

from vaxrank.antigen_input import AntigenDataset
from vaxrank.input_scope import InputScope
from vaxrank.isovar_antigens import antigens_from_fragments, antigens_from_isovar
from vaxrank.normal_observations import (
    ADEQUACY_MISSING,
    STATE_MISSING,
    STATE_OBSERVED_ALT,
    MatchedNormalObservation,
    adjudicate_somatic_attestation_with_normal,
    classify_somatic_origin_assertion,
    format_normal_product_summary,
    summarize_normal_assessment,
)
from vaxrank.vaccine_antigen import TumorSpecificityAttestation, TumorSpecificityEvidence


def _fragment(
    key: str,
    sample: str = "T1",
    *,
    source_type: str = "variant:rna_assembled",
    annotations: dict | None = None,
) -> ProteinFragment:
    ann = {"isovar_kind": "variant"} if annotations is None else dict(annotations)
    return ProteinFragment(
        fragment_id=key,
        sample_name=sample,
        sequence="ACDEFGHIK",
        source_type=source_type,
        annotations=ann,
        target_intervals=[(3, 4)],
        n_rna_alt_fragments_supporting_protein_sequence=10,
    )


# -- #1333: sample identity isolation across batches ------------------------


def test_antigens_from_fragments_rejects_conflicting_samples_regardless_of_order():
    a = _fragment("a", "T1")
    b = _fragment("b", "T2")
    for batch in ([a, b], [b, a]):
        with pytest.raises(ValueError, match="conflicting sample identities"):
            antigens_from_fragments(batch, somatic=True)

    # Explicit scope or source envelope disagreeing with a fragment fails loudly.
    with pytest.raises(ValueError, match="conflicting sample identities"):
        antigens_from_fragments([a], scope=InputScope(sample_id="T2"), somatic=True)
    with pytest.raises(ValueError, match="conflicting sample identities"):
        antigens_from_fragments(
            [a], source_result={"sample_id": "T2"}, somatic=True
        )
    with pytest.raises(ValueError, match="conflicting sample identities"):
        antigens_from_fragments(
            [_fragment("a", "")],
            source_result={"sample_id": "T1", "provenance": {"sample_id": "T2"}},
            somatic=True,
        )

    # Consistent single-sample batch where one fragment omits sample_name succeeds.
    omitted = _fragment("b", "")
    ds = antigens_from_fragments([a, omitted], somatic=True)
    assert ds.scope.sample_id == "T1"
    for ag in ds.antigens.values():
        assert ag.tumor_specificity.status == "admitted"
        assert ag.tumor_specificity.evidence_records[0].sample_id == "T1"

    # Patient-specific attestation disagreeing with resolved sample fails loudly.
    wrong_att = TumorSpecificityAttestation(
        status="admitted",
        evidence_kind="declared_somatic_event",
        evidence_source="caller",
        patient_specific=True,
        evidence_records=(
            TumorSpecificityEvidence(
                evidence_kind="somatic_origin_declaration",
                evidence_source="caller",
                sample_id="T2",
                patient_specific=True,
                passed=True,
            ),
        ),
    )
    with pytest.raises(ValueError, match="disagrees with Isovar sample_id"):
        antigens_from_fragments([a], tumor_specificity=wrong_att)


# -- #1334: Isovar normal_rna on Topiary fragments drives somatic conflict --


def test_embedded_isovar_normal_rna_drives_somatic_conflict_and_survives_replay(tmp_path):
    cand = RNACandidate(
        "x",
        "variant",
        "MAAAAAAAA",
        "ATG" + "GCT" * 8 + "TAA",
        ((3, 4),),
        True,
        True,
        "complete",
        False,
        False,
        RNASupport(reads=10, fragments=10),
    )
    control = NormalRNAEvidence("N.bam", "alt_observed", alt=3, ref=27, other=0)
    cs_with = RNACandidateSet(
        candidates=(replace(cand, origin={"normal_rna": control.to_record()}),),
        sample_id="T",
        source="rna",
    ).to_dict()
    cs_without = RNACandidateSet(candidates=(cand,), sample_id="T", source="rna").to_dict()
    explicit = [MatchedNormalObservation("RNA", "N.bam", "isovar", depth=30, alt_count=3)]

    ag_frag_only = antigens_from_isovar(cs_with, somatic=True).antigens["x"]
    ag_explicit_only = antigens_from_isovar(
        cs_without, somatic=True, normal_observations=explicit
    ).antigens["x"]
    ag_both = antigens_from_isovar(
        cs_with, somatic=True, normal_observations=explicit
    ).antigens["x"]

    for ag in (ag_frag_only, ag_explicit_only, ag_both):
        assert ag.tumor_specificity.status == "held_out"
        assert ag.tumor_specificity.requires_review is True
        assert len(ag.normal_observations) == 1
        assert ag.normal_observations[0].alt_count == 3
        assert ag.normal_observations[0].depth == 30
        assert "observed_normal_rna_alt_support" in ag.tumor_specificity.rationale_code

    # Conflicting explicit count for the same (RNA, N.bam, isovar) fails loudly.
    conflicting = [MatchedNormalObservation("RNA", "N.bam", "isovar", depth=30, alt_count=0)]
    with pytest.raises(ValueError, match="Conflicting matched-normal observation"):
        antigens_from_isovar(cs_with, somatic=True, normal_observations=conflicting)

    # Unknown ref/other counts do not synthesize depth=alt; depth stays None and ALT still holds.
    partial_control = NormalRNAEvidence("N.bam", "alt_observed", alt=3, ref=None, other=None)
    cs_partial = RNACandidateSet(
        candidates=(replace(cand, origin={"normal_rna": partial_control.to_record()}),),
        sample_id="T",
        source="rna",
    ).to_dict()
    ag_partial = antigens_from_isovar(cs_partial, somatic=True).antigens["x"]
    assert ag_partial.tumor_specificity.status == "held_out"
    assert ag_partial.normal_observations[0].depth is None
    assert ag_partial.normal_observations[0].alt_count == 3

    # Direct fragment lacking normal_rna_source records library identity ambiguity and requires review.
    unid_frag = _fragment(
        "x",
        "T",
        annotations={
            "isovar_kind": "variant",
            "normal_rna_source": "",
            "normal_rna_status": "alt_observed",
            "num_normal_alt_reads": 2,
            "num_normal_ref_reads": 20,
            "num_normal_other_reads": 0,
        },
    )
    ag_unid = antigens_from_fragments([unid_frag], somatic=True).antigens["x"]
    assert ag_unid.tumor_specificity.status == "held_out"
    assert ag_unid.tumor_specificity.requires_review is True
    assert "normal_rna_missing_library_identity" in ag_unid.tumor_specificity.rationale_code

    # Unassessed normal_rna status flags review without holding out an otherwise admitted variant.
    unassessed = NormalRNAEvidence("N.bam", "unassessed", alt=None, ref=None, other=None)
    cs_unassessed = RNACandidateSet(
        candidates=(replace(cand, origin={"normal_rna": unassessed.to_record()}),),
        sample_id="T",
        source="rna",
    ).to_dict()
    ag_unassessed = antigens_from_isovar(cs_unassessed, somatic=True).antigens["x"]
    assert ag_unassessed.tumor_specificity.status == "admitted"
    assert ag_unassessed.tumor_specificity.requires_review is True
    assert "normal_rna_unassessed" in ag_unassessed.tumor_specificity.rationale_code

    # Decision, rationale, and normal_observations survive AntigenDataset JSON replay.
    ds = antigens_from_isovar(cs_with, somatic=True)
    saved = tmp_path / "antigens.json"
    ds.save(saved)
    reloaded = AntigenDataset.load(saved).antigens["x"]
    assert reloaded.tumor_specificity == ag_frag_only.tumor_specificity
    assert reloaded.normal_observations == ag_frag_only.normal_observations


# -- #1335: somatic=True rejects viral / isoform / unknown provenance -------


def test_somatic_true_rejects_viral_isoform_unknown_and_conflicting_provenance():
    viral_no_ann = _fragment("v", "T", source_type="viral:rna_assembled", annotations={})
    with pytest.raises(ValueError, match="mutations, SVs and fusions"):
        antigens_from_fragments([viral_no_ann], somatic=True)

    isoform_no_ann = _fragment("i", "T", source_type="cta:isoform_rna_assembled", annotations={})
    with pytest.raises(ValueError, match="mutations, SVs and fusions"):
        antigens_from_fragments([isoform_no_ann], somatic=True)

    unknown_no_ann = _fragment("u", "T", source_type="custom:untyped", annotations={})
    with pytest.raises(ValueError, match="mutations, SVs and fusions"):
        antigens_from_fragments([unknown_no_ann], somatic=True)

    # Mixed batch containing a valid variant alongside a viral fallback is rejected.
    valid_var = _fragment("m", "T", source_type="variant:rna_assembled", annotations={"isovar_kind": "variant"})
    with pytest.raises(ValueError, match="mutations, SVs and fusions"):
        antigens_from_fragments([valid_var, viral_no_ann], somatic=True)

    # Contradictory isovar_kind vs source_type is rejected even without somatic=True.
    contradictory = _fragment(
        "c", "T", source_type="viral:rna_assembled", annotations={"isovar_kind": "variant"}
    )
    with pytest.raises(ValueError, match="Conflicting fragment provenance"):
        antigens_from_fragments([contradictory], somatic=False)

    # Truly empty somatic candidate set still succeeds.
    empty_cs = RNACandidateSet(candidates=(), sample_id="T", source="rna").to_dict()
    empty_ds = antigens_from_isovar(empty_cs, somatic=True)
    assert empty_ds.antigens == {}


# -- #1336: positive normal ALT with unknown depth stays observed_alt -------


@pytest.mark.parametrize("assay", ["DNA", "RNA"])
def test_positive_normal_alt_with_unknown_depth_triggers_conflict(assay):
    t = TumorSpecificityAttestation("admitted", "somatic_variant", "caller")
    obs = [MatchedNormalObservation(assay, "N", "caller", depth=None, alt_count=3)]
    assert obs[0].coverage_adequacy == ADEQUACY_MISSING
    assert obs[0].observation_state == STATE_OBSERVED_ALT

    summary = summarize_normal_assessment(t, obs)
    state_key = "normal_dna_state" if assay == "DNA" else "normal_rna_state"
    assert summary[state_key] == STATE_OBSERVED_ALT
    assert summary["conflict"] is True
    assert "observed_normal_alt_at_unknown_depth" in summary["review_reasons"]
    # Does not infer germline origin in prose.
    assert "do not establish germline origin" in summary["note"]

    held = adjudicate_somatic_attestation_with_normal(t, obs, conflict_policy="hold_for_review")
    assert held.status == "held_out"
    assert held.requires_review is True

    formatted = format_normal_product_summary(summary)
    assert "3/? (unknown depth)" in formatted["headline"]

    # Zero alt with unknown depth stays missing / unassessed (not observed_alt or zero_alt_adequate).
    zero_unknown = [MatchedNormalObservation(assay, "N", "caller", depth=None, alt_count=0)]
    assert zero_unknown[0].observation_state == STATE_MISSING
    zero_summary = summarize_normal_assessment(t, zero_unknown)
    assert zero_summary[state_key] == STATE_MISSING
    assert zero_summary["conflict"] is False

    # Dependent pipeline reporting 0 alt at adequate depth never hides positive unknown-depth ALT.
    combined = [
        MatchedNormalObservation(assay, "N", "pipe_a", depth=None, alt_count=3),
        MatchedNormalObservation(assay, "N", "pipe_b", depth=40, alt_count=0),
    ]
    comb_summary = summarize_normal_assessment(t, combined)
    assert comb_summary[state_key] == STATE_OBSERVED_ALT
    assert comb_summary["conflict"] is True
    assert adjudicate_somatic_attestation_with_normal(t, combined).status == "held_out"


# -- #1337: typed somatic origin assertion (no substring / rationale hacks) -


@pytest.mark.parametrize("policy", ["hold_for_review", "flag_for_review"])
def test_matched_normal_conflict_uses_typed_somatic_origin_not_substrings(policy):
    obs = [MatchedNormalObservation("DNA", "N", "caller", depth=40, alt_count=3)]
    ev_true = TumorSpecificityEvidence(
        "somatic_origin_declaration",
        "source",
        "v1",
        sample_id="T",
        patient_specific=True,
        passed=True,
    )

    somatic_att = TumorSpecificityAttestation(
        "admitted",
        "somatic_event",
        "source",
        patient_specific=True,
        rationale_code="unrelated_prose",
        evidence_records=(ev_true,),
    )
    reviewed_att = TumorSpecificityAttestation(
        "admitted",
        "reviewed_event",
        "source",
        patient_specific=True,
        rationale_code="completely_different_wording",
        evidence_records=(ev_true,),
    )
    non_somatic_att = TumorSpecificityAttestation(
        "admitted",
        "non_somatic",
        "source",
        patient_specific=False,
        rationale_code="mentions somatic word in free text",
        evidence_records=(),
    )

    expected_somatic_status = "held_out" if policy == "hold_for_review" else "admitted"
    for att in (somatic_att, reviewed_att):
        assert classify_somatic_origin_assertion(att) == (True, "somatic_declared")
        adj = adjudicate_somatic_attestation_with_normal(att, obs, conflict_policy=policy)
        assert adj.status == expected_somatic_status
        assert adj.requires_review is True
        # Changing rationale prose never changes admission status.
        reworded = replace(att, rationale_code="non_somatic_sounding_note")
        assert adjudicate_somatic_attestation_with_normal(
            reworded, obs, conflict_policy=policy
        ).status == expected_somatic_status

    assert classify_somatic_origin_assertion(non_somatic_att) == (False, "non_somatic")
    adj_non = adjudicate_somatic_attestation_with_normal(
        non_somatic_att, obs, conflict_policy=policy
    )
    assert adj_non.status == "admitted"
    assert adj_non.requires_review is False

    # Contradictory wrapper (non_somatic) + passed somatic declaration triggers review + conflict.
    contradictory = TumorSpecificityAttestation(
        "admitted",
        "non_somatic",
        "source",
        patient_specific=True,
        evidence_records=(ev_true,),
    )
    assert classify_somatic_origin_assertion(contradictory) == (True, "contradictory")
    adj_contra = adjudicate_somatic_attestation_with_normal(
        contradictory, obs, conflict_policy=policy
    )
    assert adj_contra.status == expected_somatic_status
    assert "contradictory_somatic_origin_assertion" in adj_contra.rationale_code

    # Unverified somatic declaration (passed=None) is flagged for review.
    unverified = TumorSpecificityAttestation(
        "admitted",
        "reviewed_event",
        "source",
        patient_specific=True,
        evidence_records=(replace(ev_true, passed=None),),
    )
    assert classify_somatic_origin_assertion(unverified) == (False, "unverified")
    adj_unver = adjudicate_somatic_attestation_with_normal(
        unverified, obs, conflict_policy=policy
    )
    assert adj_unver.requires_review is True
    assert "unverified_somatic_origin_assertion" in adj_unver.rationale_code
