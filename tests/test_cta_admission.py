import json
from types import SimpleNamespace

import pandas as pd
import pytest

from tests.common import STUB_ONCOREF_VERSION

from vaxrank.cta_admission import (
    CTA_REASON_CANONICAL_EXPRESSION_PASS,
    CTA_REASON_EXPLICIT_OVERRIDE,
    CTA_REASON_EXPRESSION_BELOW_THRESHOLD,
    CTA_REASON_NONCANONICAL_HELD_OUT,
    CTAAdmissionAssessment,
    CTAAdmissionError,
    CTAAdmissionPolicy,
    CTAOverrideEvidence,
    CTAReferenceResolution,
    PatientTumorExpressionEvidence,
    assess_cta_antigen,
    resolve_cta_reference_evidence,
)
from vaxrank.vaccine_antigen import (
    ATTESTATION_ADMITTED,
    ATTESTATION_HELD_OUT,
    ATTESTATION_OVERRIDDEN,
    TumorSpecificityEvidence,
)


PRAME = "ENSG00000185686"
HELD_OUT = "ENSG00000279804"
OTHER_CTA = "ENSG00000199999"


def _frame():
    rows = []
    for gene_id, symbol, canonical in (
        (PRAME, "PRAME", True),
        (HELD_OUT, "PRAMEF18", False),
        (OTHER_CTA, "OTHERCTA", False),
    ):
        rows.append({
            "Ensembl_Gene_ID": gene_id,
            "Symbol": symbol,
            "passes_filters": True,
            "never_expressed": not canonical,
            "specificity_status": (
                "canonical_default" if canonical else "canonical_low_expression"
            ),
            "specificity_action": (
                "include_default" if canonical else "exclude_default"
            ),
            "specificity_source_anchor": "derived:oncoref.cta.passes_filters",
            "specificity_rationale": "fixture",
            "restriction": "TESTIS",
            "restriction_confidence": "HIGH",
            "safety_flags": "",
            "source_databases": "CTpedia",
            "Canonical_Transcript_ID": f"ENST_{symbol}",
        })
    return pd.DataFrame(rows)


# These tests stub oncoref's data, so they stub its version too. Asserting
# the real installed version pinned the suite to one release of a dependency
# it does not otherwise care about, and every oncoref bump broke this test.
# What is worth asserting is that the recorded provenance comes from
# ``oncoref.__version__`` rather than being fabricated — which a sentinel
# checks and a literal cannot.
def _patch_oncoref(monkeypatch, *, frame=None, canonical=None, unfiltered=None):
    monkeypatch.setattr("oncoref.__version__", STUB_ONCOREF_VERSION)
    actual_frame = _frame() if frame is None else frame
    actual_canonical = {PRAME} if canonical is None else canonical
    actual_unfiltered = {PRAME, HELD_OUT, OTHER_CTA} if unfiltered is None else unfiltered
    # Match synthetic CTA curation directly on oncoref.antigens.table
    disp_rows = []
    for r in actual_frame.itertuples():
        is_cta = r.Ensembl_Gene_ID in actual_canonical
        is_nom = r.Ensembl_Gene_ID in actual_unfiltered
        disp_rows.append({
            "taxon_id": 9606,
            "species": "human",
            "entity_id": f"PEG:stub:{r.Ensembl_Gene_ID}",
            "entity_kind": "protein_equivalence_group",
            "protein_group_label": r.Symbol,
            "member_gene_ids": (r.Ensembl_Gene_ID,),
            "reference_id": "openvax:reference:v1:stub",
            "category": "CTA" if is_cta else "Other",
            "subtype": "" if is_cta else "Held",
            "classification": "CTA" if is_cta else "Other:Held",
            "assessment_status": "screened",
            "identity_translation_pass": True,
            "normal_screen_pass": bool(r.passes_filters),
            "is_cancer_antigen": not bool(r.never_expressed),
            "published_nomination": is_nom,
            "nomination_source_ids": (r.source_databases,) if r.source_databases else (),
            "reproductive_origin_class": r.restriction,
            "Unsafe_reasons": r.safety_flags,
            "decision_reason": r.specificity_rationale,
            "representative_transcripts": (r.Canonical_Transcript_ID,) if r.Canonical_Transcript_ID else (),
            "policy_id": "oncoref.target-selection.stub.1",
            "reasons": () if is_cta else ("Low/held fixture",),
            "source_snapshot_id": "sha256:" + "a" * 64,
            "direct_target_candidate": is_cta,
            "shared_sequence": "allow" if is_cta else "review",
            "role_policy_id": "oncoref.sequence-roles.stub.1",
        })
    disp_df = pd.DataFrame(disp_rows)
    monkeypatch.setattr("oncoref.antigens.table", lambda group="CTA", **kw: disp_df)
    from vaxrank.cta_targeting import _cached_antigens_catalog
    monkeypatch.setattr(
        "vaxrank.cta_targeting._cached_antigens_catalog",
        getattr(_cached_antigens_catalog, "__wrapped__", _cached_antigens_catalog),
    )
    # The CTA curation above is synthetic; supply a matching synthetic primary
    # ID registry while exercising the real public annotation resolver.
    from vaxrank.cta_identity import identity_digest
    by_id = {r.Ensembl_Gene_ID: (r.Symbol, "22", "115") for r in actual_frame.itertuples()}
    monkeypatch.setattr("oncoref.gene_identity._reference", lambda: (
        {}, by_id, {s: {g} for g, (s, _, _) in by_id.items()},
        identity_digest([]), identity_digest(sorted(by_id.items())), ("115",)))


def cta_genome():
    genes = {r.Ensembl_Gene_ID: SimpleNamespace(
        gene_id=r.Ensembl_Gene_ID, gene_name=r.Symbol, contig="22",
        start=1, end=100, strand="+", transcripts=()) for r in _frame().itertuples()}

    def lookup(gid):
        if gid not in genes:
            raise ValueError(gid)
        return genes[gid]
    return SimpleNamespace(
        species=SimpleNamespace(latin_name="homo_sapiens"), reference_name="GRCh38",
        release=93, annotation_name="ensembl", annotation_version=93,
        gene_ids=lambda: list(genes), gene_by_id=lookup, transcripts=lambda: ())


def _expression(gene_id=PRAME, value=5.0, unit="TPM"):
    return PatientTumorExpressionEvidence(
        gene_id=gene_id,
        sample_id="patient-tumor-1",
        value=value,
        unit=unit,
        evidence_source="RNA-seq workflow",
        evidence_version="1.2.3",
        assay="bulk RNA-seq",
    )


def _policy(minimum=5.0, unit="TPM"):
    return CTAAdmissionPolicy(
        min_tumor_expression=minimum,
        expression_unit=unit,
    )


def _assess(gene_id=PRAME, expression=None, policy=None, override=None):
    return assess_cta_antigen(
        amino_acids="ACDEFGHIKLMN",
        gene_id=gene_id,
        genome=cta_genome(),
        tumor_expression=expression or _expression(gene_id),
        policy=policy or _policy(),
        override_evidence=override,
    )


def test_canonical_cta_at_expression_threshold_is_admitted(monkeypatch):
    _patch_oncoref(monkeypatch)
    result = _assess()

    assert result.antigen.tumor_specificity.status == ATTESTATION_ADMITTED
    assert result.antigen.tumor_specificity.rationale_code == (
        CTA_REASON_CANONICAL_EXPRESSION_PASS
    )
    assert result.antigen.tumor_specificity.admits_construct
    assert result.antigen.targetable_mask.overlaps(0, 1)
    assert result.antigen.gene_name == "PRAME"
    assert result.antigen.transcript_ids == ("ENST_PRAME",)
    # Direct CTA admission excludes only screened direct CTAs (never non-CTA candidates).
    assert result.antigen.self_reference_excluded_gene_ids == (PRAME,)
    assert result.reference_evidence.canonical_default
    assert result.reference_evidence.oncoref_version == STUB_ONCOREF_VERSION
    records = result.antigen.tumor_specificity.evidence_records
    assert [record.evidence_kind for record in records] == [
        "oncoref_cta_membership", "patient_tumor_expression"
    ]
    assert records[1].numeric_value == records[1].threshold == 5.0

    payload = result.to_report_dict()
    assert json.loads(json.dumps(payload))["antigen"]["gene_name"] == "PRAME"
    assert CTAAdmissionAssessment.from_json(result.to_json()) == result


def test_public_cta_reference_resolution_keeps_two_cta_sets_distinct(monkeypatch):
    _patch_oncoref(monkeypatch)

    resolution = resolve_cta_reference_evidence(f"{PRAME}.7", genome=cta_genome())

    assert resolution.evidence.gene_id == PRAME
    assert resolution.evidence.canonical_default
    assert resolution.self_reference_excluded_gene_ids == (PRAME,)
    assert (
        resolution.evidence.canonical_gene_ids_sha256
        != resolution.evidence.unfiltered_gene_ids_sha256
    )
    assert CTAReferenceResolution.from_json(resolution.to_json()) == resolution


def test_cta_reference_resolution_rejects_mismatched_exclusions(monkeypatch):
    _patch_oncoref(monkeypatch)
    resolution = resolve_cta_reference_evidence(PRAME, genome=cta_genome())

    with pytest.raises(ValueError, match="disagree"):
        CTAReferenceResolution(
            evidence=resolution.evidence,
            self_reference_excluded_gene_ids=(PRAME, HELD_OUT),
        )


def test_expression_below_threshold_is_held_out_even_with_override(monkeypatch):
    _patch_oncoref(monkeypatch)
    result = _assess(
        expression=_expression(value=4.99),
        override=CTAOverrideEvidence("review", "2026-08", "clinical rationale"),
    )
    attestation = result.antigen.tumor_specificity
    assert attestation.status == ATTESTATION_HELD_OUT
    assert attestation.rationale_code == CTA_REASON_EXPRESSION_BELOW_THRESHOLD
    assert not attestation.admits_construct
    assert all(
        record.evidence_kind != "cta_admission_override"
        for record in attestation.evidence_records
    )


def test_noncanonical_cta_requires_explicit_versioned_override(monkeypatch):
    _patch_oncoref(monkeypatch)
    held = _assess(gene_id=HELD_OUT)
    assert held.antigen.tumor_specificity.status == ATTESTATION_HELD_OUT
    assert held.antigen.tumor_specificity.rationale_code == (
        CTA_REASON_NONCANONICAL_HELD_OUT
    )

    override = CTAOverrideEvidence(
        evidence_source="tumor board",
        evidence_version="protocol-7",
        rationale="orthogonal tumor-specificity evidence",
        evidence_id="review-123",
    )
    admitted = _assess(gene_id=HELD_OUT, override=override)
    attestation = admitted.antigen.tumor_specificity
    assert attestation.status == ATTESTATION_OVERRIDDEN
    assert attestation.rationale_code == CTA_REASON_EXPLICIT_OVERRIDE
    assert attestation.override_reason == override.rationale
    assert attestation.requires_review
    assert attestation.evidence_records[-1].evidence_kind == (
        "cta_admission_override"
    )


def test_gene_outside_unfiltered_oncoref_universe_is_not_a_cta(monkeypatch):
    _patch_oncoref(monkeypatch)
    with pytest.raises(CTAAdmissionError, match="Unverified annotation identity"):
        _assess(gene_id="ENSG_NOT_CTA")


@pytest.mark.parametrize(
    "expression, policy, message",
    [
        (_expression(gene_id=HELD_OUT), _policy(), "gene IDs differ"),
        (_expression(unit="nTPM"), _policy(unit="TPM"), "units do not match"),
    ],
)
def test_expression_must_match_cta_gene_and_policy_units(
    monkeypatch, expression, policy, message
):
    _patch_oncoref(monkeypatch)
    with pytest.raises(ValueError, match=message):
        _assess(expression=expression, policy=policy)


@pytest.mark.parametrize("value", [-1, float("nan"), float("inf")])
def test_invalid_quantitative_expression_fails(value):
    with pytest.raises(ValueError, match="finite and non-negative"):
        _expression(value=value)


def test_expression_policy_rejects_zero_threshold():
    with pytest.raises(ValueError, match="greater than zero"):
        _policy(minimum=0)


def test_oncoref_missing_or_empty_cta_reference_fails_closed(monkeypatch):
    _patch_oncoref(monkeypatch, canonical=set(), unfiltered=set())
    with pytest.raises(CTAAdmissionError, match="empty CTA reference"):
        _assess()

    _patch_oncoref(monkeypatch, canonical={OTHER_CTA}, unfiltered={OTHER_CTA})
    with pytest.raises(CTAAdmissionError, match="not in oncoref's CTA candidate universe"):
        _assess(gene_id=PRAME)


def test_generic_attestation_evidence_rejects_unversioned_quantitation():
    with pytest.raises(ValueError, match="requires units"):
        TumorSpecificityEvidence(
            evidence_kind="expression",
            evidence_source="fixture",
            numeric_value=1.0,
        )


def test_live_oncoref_prame_regression_uses_two_distinct_cta_sets():
    from vaxrank.cta_targeting import load_cta_selection
    from vaxrank.reference_proteome import cta_source_gene_ids_for_genome

    selection = load_cta_selection()
    result = _assess()
    assert PRAME in selection["direct_cta_gene_ids"]
    assert PRAME in selection["published_nomination_gene_ids"]
    assert len(selection["published_nomination_gene_ids"]) > len(selection["direct_cta_gene_ids"])
    assert result.antigen.tumor_specificity.status == ATTESTATION_ADMITTED
    assert set(result.antigen.self_reference_excluded_gene_ids) == cta_source_gene_ids_for_genome(
        cta_genome()
    )
