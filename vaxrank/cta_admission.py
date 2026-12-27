# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.

"""Direct-oncoref CTA admission and antigen construction."""

from __future__ import annotations

import hashlib
import json
import math
from dataclasses import asdict, dataclass
from typing import Optional

from serializable import DataclassSerializable

from .file_digest import is_sha256_digest
from .identifiers import normalize_ensembl_gene_id
from .cta_identity import (
    CTAAnnotationReference, cta_annotation_identity, identity_digest,
    snapshot_cta_annotation,
)
from .vaccine_antigen import (
    ANTIGEN_KIND_CTA,
    ATTESTATION_ADMITTED,
    ATTESTATION_HELD_OUT,
    ATTESTATION_OVERRIDDEN,
    AminoAcidInterval,
    TargetableMask,
    TumorSpecificityAttestation,
    TumorSpecificityEvidence,
    VaccineAntigen,
    is_boolean_scalar,
)


CTA_REASON_CANONICAL_EXPRESSION_PASS = "cta_canonical_expression_pass"
CTA_REASON_EXPRESSION_BELOW_THRESHOLD = "cta_expression_below_threshold"
CTA_REASON_NONCANONICAL_HELD_OUT = "cta_noncanonical_held_out"
CTA_REASON_EXPLICIT_OVERRIDE = "cta_explicit_evidence_override"


class CTAAdmissionError(RuntimeError):
    """Raised when CTA admission evidence cannot be resolved unambiguously."""


def parse_cta_expression_number(
    value,
    *,
    label: str,
    strictly_positive: bool = False,
) -> float:
    """Validate and convert a quantitative CTA expression value or threshold.

    Rejects Python and NumPy/PyArrow scalar booleans before numeric conversion
    so boolean flags from JSON or typed tables cannot satisfy quantitative CTA
    expression gates.
    """
    if is_boolean_scalar(value):
        raise ValueError(f"{label} must be numeric, not boolean")
    try:
        number = float(value)
    except (TypeError, ValueError) as error:
        raise ValueError(f"{label} must be numeric") from error
    if not math.isfinite(number) or number < 0:
        raise ValueError(f"{label} must be finite and non-negative")
    if strictly_positive and number <= 0:
        raise ValueError(f"{label} must be greater than zero")
    return number


@dataclass(frozen=True)
class CTAAdmissionPolicy(DataclassSerializable):
    """Run-specific quantitative tumor-expression admission rule."""

    min_tumor_expression: float
    expression_unit: str

    def __post_init__(self):
        minimum = parse_cta_expression_number(
            self.min_tumor_expression,
            label="Minimum tumor expression",
            strictly_positive=True,
        )
        object.__setattr__(self, "min_tumor_expression", minimum)
        if not self.expression_unit:
            raise ValueError("CTA expression policy requires an explicit unit")


@dataclass(frozen=True)
class PatientTumorExpressionEvidence(DataclassSerializable):
    gene_id: str
    sample_id: str
    value: float
    unit: str
    evidence_source: str
    evidence_version: str
    assay: str = ""
    measurement_level: str = "gene"
    transcript_id: str = ""
    input_identifier: str = ""
    input_sha256: str = ""

    def __post_init__(self):
        gene_id = normalize_ensembl_gene_id(self.gene_id)
        if not gene_id or not self.sample_id:
            raise ValueError("Tumor expression requires gene and patient sample IDs")
        if (
            not self.unit
            or not self.evidence_source
            or not self.evidence_version
            or not self.assay
        ):
            raise ValueError(
                "Tumor expression requires assay, units, and versioned provenance"
            )
        object.__setattr__(self, "gene_id", gene_id)
        if self.measurement_level not in {"gene", "transcript"}:
            raise ValueError("Tumor expression measurement level must be gene or transcript")
        if (self.measurement_level == "transcript") != bool(self.transcript_id):
            raise ValueError("Only transcript expression requires a measured transcript ID")
        if self.input_sha256 and not is_sha256_digest(self.input_sha256):
            raise ValueError("Tumor expression input_sha256 must be a SHA-256 digest")
        value = parse_cta_expression_number(
            self.value,
            label="Tumor expression",
            strictly_positive=False,
        )
        object.__setattr__(self, "value", value)


@dataclass(frozen=True)
class CTAOverrideEvidence(DataclassSerializable):
    evidence_source: str
    evidence_version: str
    rationale: str
    evidence_id: str = ""

    def __post_init__(self):
        if not self.evidence_source or not self.evidence_version or not self.rationale:
            raise ValueError("CTA override requires versioned evidence and rationale")


@dataclass(frozen=True)
class CTAReferenceEvidence(DataclassSerializable):
    gene_id: str
    gene_name: str
    canonical_default: bool
    unfiltered_candidate: bool
    passes_filters: bool
    never_expressed: bool
    specificity_status: str
    specificity_action: str
    specificity_source_anchor: str
    specificity_rationale: str
    restriction: str
    restriction_confidence: str
    safety_flags: str
    source_databases: str
    canonical_transcript_id: str
    oncoref_version: str
    oncoref_data_version: str
    oncoref_source_matrix_version: str
    canonical_gene_ids_sha256: str
    unfiltered_gene_ids_sha256: str
    source_row_sha256: str

    def __post_init__(self):
        object.__setattr__(
            self, "gene_id", normalize_ensembl_gene_id(self.gene_id)
        )
        for digest in (
            self.canonical_gene_ids_sha256,
            self.unfiltered_gene_ids_sha256,
            self.source_row_sha256,
        ):
            if not is_sha256_digest(digest):
                raise ValueError("CTA reference evidence requires SHA-256 provenance")


@dataclass(frozen=True)
class CTAReferenceResolution(DataclassSerializable):
    """Pinned oncoref evidence and its CTA self-reference exclusions."""

    evidence: CTAReferenceEvidence
    self_reference_excluded_gene_ids: tuple[str, ...]
    # Missing fields in old native files mean legacy, canonical-ID-only evidence.
    identity_contract_version: int = 0
    gene_identity: Optional[dict] = None
    annotation_reference_sha256: str = ""
    annotation_sha256: str = ""
    self_reference_excluded_gene_ids_sha256: str = ""

    def __post_init__(self):
        excluded_gene_ids = tuple(sorted({
            normalize_ensembl_gene_id(gene_id)
            for gene_id in self.self_reference_excluded_gene_ids
        }))
        source_id = self.evidence.gene_id
        if self.identity_contract_version:
            identity = self.gene_identity or {}
            if (self.identity_contract_version != 1
                    or identity.get("identity_contract_version") != 1
                    or identity.get("status") not in {"canonical", "alias"}
                    or identity.get("canonical_gene_id") != self.evidence.gene_id):
                raise ValueError("CTA reference requires verified annotation identity")
            source_id = identity["source_gene_id"]
            if any(not is_sha256_digest(d) for d in (
                    self.annotation_reference_sha256, self.annotation_sha256,
                    self.self_reference_excluded_gene_ids_sha256)):
                raise ValueError("CTA annotation identity requires SHA-256 provenance")
        elif (self.gene_identity is not None or self.annotation_reference_sha256
              or self.annotation_sha256 or self.self_reference_excluded_gene_ids_sha256):
            raise ValueError("Legacy CTA reference cannot claim annotation identity evidence")
        if not excluded_gene_ids or source_id not in excluded_gene_ids:
            raise ValueError(
                "CTA reference resolution must include its source gene"
            )
        excluded_digest = hashlib.sha256(json.dumps(
            list(excluded_gene_ids),
            sort_keys=True,
            separators=(",", ":"),
        ).encode("utf-8")).hexdigest()
        expected = (self.self_reference_excluded_gene_ids_sha256
                    if self.identity_contract_version else self.evidence.unfiltered_gene_ids_sha256)
        if excluded_digest != expected:
            raise ValueError(
                "CTA reference exclusions disagree with oncoref provenance"
            )
        object.__setattr__(
            self, "self_reference_excluded_gene_ids", excluded_gene_ids
        )


@dataclass(frozen=True)
class CTAAdmissionAssessment(DataclassSerializable):
    antigen: VaccineAntigen
    policy: CTAAdmissionPolicy
    tumor_expression: PatientTumorExpressionEvidence
    reference_evidence: CTAReferenceEvidence
    override_evidence: Optional[CTAOverrideEvidence] = None
    reference_resolution: Optional[CTAReferenceResolution] = None

    def __post_init__(self):
        if self.antigen.kind != ANTIGEN_KIND_CTA:
            raise ValueError("CTA assessment requires a CTA vaccine antigen")
        source_id = self.reference_evidence.gene_id
        if self.reference_resolution is not None:
            resolution = self.reference_resolution
            if resolution.evidence != self.reference_evidence:
                raise ValueError("CTA assessment and reference resolution disagree")
            if resolution.gene_identity is not None:
                source_id = resolution.gene_identity["source_gene_id"]
            if self.antigen.self_reference_excluded_gene_ids != resolution.self_reference_excluded_gene_ids:
                raise ValueError("CTA antigen and reference exclusions disagree")
        if self.antigen.gene_id != source_id or self.tumor_expression.gene_id != source_id:
            raise ValueError("CTA antigen and reference evidence genes differ")

    def to_report_dict(self) -> dict:
        return asdict(self)


def resolve_cta_reference_evidence(
        gene_id: str, *, genome,
        annotation_reference: Optional[CTAAnnotationReference] = None) -> CTAReferenceResolution:
    """Resolve one CTA against OncoRef's current ``oncoref.antigens`` catalog.

    Current direct CTA targets (``direct_cta_gene_ids``) determine default
    admission, while published nominations remain auditable as held-out
    candidates requiring explicit versioned override. When no explicit
    ``annotation_reference`` is supplied, self-reference exclusions are scoped
    to current direct CTAs (plus the evaluated candidate itself), avoiding
    blanket exclusions of Unsafe legacy nominations.
    """
    import oncoref
    from oncoref.version import DATA_VERSION, SOURCE_MATRIX_VERSION
    from .cta_targeting import load_cta_selection

    identity = oncoref.resolve_gene_identity(gene_id, genome=genome)
    if not identity.verified or identity.canonical_gene_id is None:
        raise CTAAdmissionError(f"Unverified annotation identity for {gene_id}: {identity.status}")
    gene_id = identity.canonical_gene_id
    selection = load_cta_selection()
    canonical_ids = frozenset(
        normalize_ensembl_gene_id(value)
        for value in selection["direct_cta_gene_ids"]
    )
    published_ids = frozenset(
        normalize_ensembl_gene_id(value)
        for value in selection.get("published_nomination_gene_ids", ())
    )
    candidate_ids = canonical_ids | published_ids
    if not canonical_ids or not candidate_ids:
        raise CTAAdmissionError("oncoref returned an empty CTA reference set")
    entry = selection["by_gene"].get(gene_id)
    if entry is None or gene_id not in candidate_ids:
        raise CTAAdmissionError(
            f"Gene {gene_id} is not in oncoref's CTA candidate universe"
        )
    if annotation_reference is None:
        annotation_reference = snapshot_cta_annotation(
            genome, candidate_gene_ids=(canonical_ids | {gene_id})
        )
        unfiltered_for_digest = candidate_ids
    else:
        unfiltered_for_digest = frozenset(annotation_reference.canonical_candidate_gene_ids)
    if (annotation_reference.annotation_assembly != identity.annotation_assembly
            or annotation_reference.annotation_release != identity.annotation_release
            or annotation_reference.annotation_species != identity.annotation_species):
        raise CTAAdmissionError("CTA reference uses a different annotation")
    recorded = next((r for r in annotation_reference.identities
                     if r["source_gene_id"] == identity.source_gene_id), None)
    facts = identity.as_dict()
    recorded_facts = {k: v for k, v in (recorded or {}).items() if k != "input_gene_id"}
    current_facts = {k: v for k, v in facts.items() if k != "input_gene_id"}
    if identity_digest(recorded_facts) != identity_digest(current_facts):
        raise CTAAdmissionError("CTA mapping changed since the annotation snapshot")
    if gene_id not in annotation_reference.canonical_candidate_gene_ids:
        raise CTAAdmissionError("CTA canonical membership changed during admission")

    canonical_default = gene_id in canonical_ids
    rep_tids = sorted({
        str(tid).split(".", 1)[0]
        for tid in (entry.get("representative_transcripts") or ())
        if str(tid).strip()
    })
    canonical_transcript_id = rep_tids[0] if rep_tids else ""
    passes_filters = bool(entry.get("normal_screen_pass", entry.get("category") != "Unsafe"))
    never_expressed = not bool(
        entry.get("is_cancer_antigen", entry.get("category") in {"CTA", "Cancer Antigen only"})
    )
    restriction = (
        entry.get("reproductive_origin_class")
        or entry.get("home_tissue")
        or entry.get("category")
        or ""
    )
    row_payload = {
        "Ensembl_Gene_ID": gene_id,
        "Symbol": entry.get("protein_group_label") or "",
        "passes_filters": str(passes_filters),
        "never_expressed": str(never_expressed),
        "specificity_status": entry.get("classification") or entry.get("category") or "",
        "specificity_action": "include_default" if canonical_default else "exclude_default",
        "specificity_source_anchor": entry.get("policy_id") or selection.get("policy_id") or "",
        "specificity_rationale": entry.get("decision_reason") or "",
        "restriction": restriction,
        "restriction_confidence": entry.get("assessment_status") or "",
        "safety_flags": entry.get("unsafe_reasons") or "",
        "source_databases": ";".join(entry.get("nomination_source_ids") or ()),
        "Canonical_Transcript_ID": canonical_transcript_id,
    }
    fingerprint_payloads = {
        "canonical": sorted(canonical_ids),
        "unfiltered": sorted(unfiltered_for_digest),
        "source_row": row_payload,
    }
    fingerprints = {
        name: hashlib.sha256(json.dumps(
            payload,
            sort_keys=True,
            separators=(",", ":"),
        ).encode("utf-8")).hexdigest()
        for name, payload in fingerprint_payloads.items()
    }
    evidence = CTAReferenceEvidence(
        gene_id=gene_id,
        gene_name=row_payload["Symbol"],
        canonical_default=canonical_default,
        unfiltered_candidate=True,
        passes_filters=passes_filters,
        never_expressed=never_expressed,
        specificity_status=row_payload["specificity_status"],
        specificity_action=row_payload["specificity_action"],
        specificity_source_anchor=row_payload["specificity_source_anchor"],
        specificity_rationale=row_payload["specificity_rationale"],
        restriction=row_payload["restriction"],
        restriction_confidence=row_payload["restriction_confidence"],
        safety_flags=row_payload["safety_flags"],
        source_databases=row_payload["source_databases"],
        canonical_transcript_id=row_payload["Canonical_Transcript_ID"],
        oncoref_version=oncoref.__version__,
        oncoref_data_version=DATA_VERSION,
        oncoref_source_matrix_version=SOURCE_MATRIX_VERSION,
        canonical_gene_ids_sha256=fingerprints["canonical"],
        unfiltered_gene_ids_sha256=fingerprints["unfiltered"],
        source_row_sha256=fingerprints["source_row"],
    )
    return CTAReferenceResolution(
        evidence=evidence,
        self_reference_excluded_gene_ids=annotation_reference.self_reference_excluded_gene_ids,
        identity_contract_version=annotation_reference.identity_contract_version,
        gene_identity=identity.as_dict(),
        annotation_reference_sha256=annotation_reference.fingerprint,
        annotation_sha256=annotation_reference.annotation_sha256,
        self_reference_excluded_gene_ids_sha256=annotation_reference.self_reference_excluded_gene_ids_sha256,
    )


def assess_cta_antigen(
    *,
    amino_acids: str,
    gene_id: str,
    genome,
    tumor_expression: PatientTumorExpressionEvidence,
    policy: CTAAdmissionPolicy,
    override_evidence: Optional[CTAOverrideEvidence] = None,
    transcript_ids: tuple[str, ...] = (),
    protein_ids: tuple[str, ...] = (),
    species: str = "Homo sapiens",
    source_identifier: str = "",
    reference_resolution: Optional[CTAReferenceResolution] = None,
    source_protein_completeness: str = "unassessed",
) -> CTAAdmissionAssessment:
    """Resolve oncoref CTA status and patient-expression construct admission."""
    input_gene_id = gene_id
    gene_id = normalize_ensembl_gene_id(gene_id)
    if tumor_expression.gene_id != gene_id:
        raise ValueError("CTA and tumor-expression gene IDs differ")
    if tumor_expression.unit != policy.expression_unit:
        raise ValueError(
            "CTA tumor-expression units do not match the admission policy"
        )
    if tumor_expression.measurement_level == "transcript":
        measured = tumor_expression.transcript_id.split(".")[0]
        if measured not in {value.split(".")[0] for value in transcript_ids}:
            raise ValueError("CTA transcript expression must select its measured transcript")
    reference_resolution = reference_resolution or resolve_cta_reference_evidence(input_gene_id, genome=genome)
    identity = reference_resolution.gene_identity or {}
    annotation_species, assembly, release = cta_annotation_identity(genome)
    if (identity.get("source_gene_id") != gene_id
            or identity.get("annotation_species") != annotation_species
            or identity.get("annotation_assembly") != assembly
            or identity.get("annotation_release") != release):
        raise ValueError("CTA admission requires matching annotation identity evidence")
    reference = reference_resolution.evidence
    expression_passes = tumor_expression.value >= policy.min_tumor_expression

    if reference.canonical_default and expression_passes:
        status = ATTESTATION_ADMITTED
        rationale_code = CTA_REASON_CANONICAL_EXPRESSION_PASS
        requires_review = False
        override_reason = ""
    elif not expression_passes:
        status = ATTESTATION_HELD_OUT
        rationale_code = CTA_REASON_EXPRESSION_BELOW_THRESHOLD
        requires_review = True
        override_reason = ""
    elif override_evidence is None:
        status = ATTESTATION_HELD_OUT
        rationale_code = CTA_REASON_NONCANONICAL_HELD_OUT
        requires_review = True
        override_reason = ""
    else:
        status = ATTESTATION_OVERRIDDEN
        rationale_code = CTA_REASON_EXPLICIT_OVERRIDE
        requires_review = True
        override_reason = override_evidence.rationale

    reference_record = TumorSpecificityEvidence(
        evidence_kind="oncoref_cta_membership",
        evidence_source="oncoref.antigens",
        evidence_version=reference.oncoref_version,
        subject_id=gene_id,
        passed=reference.canonical_default,
        details=(
            ("canonical_gene_id", reference.gene_id),
            ("identity_contract_version", str(reference_resolution.identity_contract_version)),
            ("annotation_reference_sha256", reference_resolution.annotation_reference_sha256),
            ("annotation_sha256", reference_resolution.annotation_sha256),
            ("source_exclusions_sha256", reference_resolution.self_reference_excluded_gene_ids_sha256),
            ("gene_identity", json.dumps(identity, sort_keys=True)),
            ("specificity_status", reference.specificity_status),
            ("specificity_action", reference.specificity_action),
            ("restriction", reference.restriction),
            ("restriction_confidence", reference.restriction_confidence),
            ("source_row_sha256", reference.source_row_sha256),
        ),
    )
    expression_record = TumorSpecificityEvidence(
        evidence_kind="patient_tumor_expression",
        evidence_source=tumor_expression.evidence_source,
        evidence_version=tumor_expression.evidence_version,
        subject_id=gene_id,
        sample_id=tumor_expression.sample_id,
        patient_specific=True,
        passed=expression_passes,
        numeric_value=tumor_expression.value,
        unit=tumor_expression.unit,
        threshold=policy.min_tumor_expression,
        details=tuple((name, value) for name, value in (
            ("assay", tumor_expression.assay),
            ("measurement_level", tumor_expression.measurement_level),
            ("transcript_id", tumor_expression.transcript_id),
            ("input_identifier", tumor_expression.input_identifier),
            ("input_sha256", tumor_expression.input_sha256),
        ) if value),
    )
    records = [reference_record, expression_record]
    if status == ATTESTATION_OVERRIDDEN and override_evidence is not None:
        records.append(TumorSpecificityEvidence(
            evidence_kind="cta_admission_override",
            evidence_source=override_evidence.evidence_source,
            evidence_version=override_evidence.evidence_version,
            subject_id=gene_id,
            passed=True,
            details=(
                ("evidence_id", override_evidence.evidence_id),
                ("rationale", override_evidence.rationale),
            ),
        ))

    antigen = VaccineAntigen(
        kind=ANTIGEN_KIND_CTA,
        amino_acids=amino_acids,
        targetable_mask=TargetableMask((
            AminoAcidInterval(0, len(amino_acids)),
        )),
        tumor_specificity=TumorSpecificityAttestation(
            status=status,
            evidence_kind="oncoref_cta_and_patient_tumor_expression",
            evidence_source="oncoref.antigens plus patient tumor expression",
            evidence_version=reference.oncoref_version,
            patient_specific=True,
            rationale_code=rationale_code,
            requires_review=requires_review,
            override_reason=override_reason,
            evidence_records=tuple(records),
        ),
        self_reference_excluded_gene_ids=(
            reference_resolution.self_reference_excluded_gene_ids
        ),
        gene_name=reference.gene_name,
        gene_id=gene_id,
        transcript_ids=transcript_ids or (
            (reference.canonical_transcript_id,)
            if reference.canonical_transcript_id and gene_id == reference.gene_id else ()
        ),
        protein_ids=protein_ids,
        species=species,
        source_identifier=source_identifier or gene_id,
        source_protein_completeness=source_protein_completeness,
    )
    return CTAAdmissionAssessment(
        antigen=antigen,
        policy=policy,
        tumor_expression=tumor_expression,
        reference_evidence=reference,
        override_evidence=override_evidence,
        reference_resolution=reference_resolution,
    )


def build_cta_vaccine_antigen(
    *,
    amino_acids: str,
    gene_id: str,
    genome,
    tumor_expression: PatientTumorExpressionEvidence,
    policy: CTAAdmissionPolicy,
    override_evidence: Optional[CTAOverrideEvidence] = None,
    transcript_ids: tuple[str, ...] = (),
    protein_ids: tuple[str, ...] = (),
    species: str = "Homo sapiens",
    source_identifier: str = "",
    source_protein_completeness: str = "unassessed",
) -> VaccineAntigen:
    """Build a CTA antigen while retaining evidence in its attestation."""
    return assess_cta_antigen(
        amino_acids=amino_acids,
        gene_id=gene_id,
        genome=genome,
        tumor_expression=tumor_expression,
        policy=policy,
        override_evidence=override_evidence,
        transcript_ids=transcript_ids,
        protein_ids=protein_ids,
        species=species,
        source_identifier=source_identifier,
        source_protein_completeness=source_protein_completeness,
    ).antigen
