"""Auditable expression-table admission for patient CTA vaccine targets.

This adapter selects reference proteins; RNA measurements remain gene or
transcript measurements. It does not infer protein abundance or read counts.
"""

from dataclasses import dataclass, replace
import csv
from fnmatch import fnmatchcase
import math
from pathlib import Path
import re
from typing import TYPE_CHECKING

import pandas as pd
from serializable import DataclassSerializable
from topiary import representative_transcript
from topiary.rna import load_expression

from .cta_admission import (
    CTAAdmissionAssessment, CTAAdmissionPolicy, CTAReferenceResolution,
    PatientTumorExpressionEvidence,
    assess_cta_antigen, resolve_cta_reference_evidence,
)
from .file_digest import file_sha256
from .native_serialization import from_native_json, to_native_json
from .cta_identity import CTAAnnotationReference, cta_annotation_identity, snapshot_cta_annotation
from .vaccine_antigen import VaccineAntigen

if TYPE_CHECKING:
    from .species_cta import SpeciesCTAAdmission


@dataclass(frozen=True)
class CTAExpressionInput(DataclassSerializable):
    """Explicit contract for one patient expression column (no unit inference)."""

    measurement_level: str
    id_column: str
    value_column: str
    expression_unit: str
    sample_id: str
    evidence_source: str
    evidence_version: str
    assay: str

    def __post_init__(self):
        if self.measurement_level not in {"gene", "transcript"}:
            raise ValueError("Expression measurement level must be gene or transcript")
        for name, value in self.to_dict().items():
            if not isinstance(value, str) or not value.strip():
                raise ValueError(f"Expression input requires {name}")
        if self.id_column == self.value_column:
            raise ValueError("Expression identifier and value columns must differ")

    @property
    def id_namespace(self):
        return f"ensembl_{self.measurement_level}_id"


@dataclass(frozen=True)
class CTATargetExclusionPolicy(DataclassSerializable):
    """Gene-symbol eligibility only; does not change the CTA self reference."""

    gene_patterns: tuple[str, ...] = ("MAGE*",)
    gene_exceptions: tuple[str, ...] = ("MAGEA4",)

    def __post_init__(self):
        for name in ("gene_patterns", "gene_exceptions"):
            if isinstance(getattr(self, name), str):
                raise ValueError(f"{name} must be a sequence, not a string")
            values = tuple(getattr(self, name))
            if any(not isinstance(v, str) or not v or v != v.strip() for v in values):
                raise ValueError(f"{name} requires nonempty gene symbols or patterns")
            object.__setattr__(self, name, tuple(sorted(set(values))))
        if any(any(c in v for c in "*?[]") for v in self.gene_exceptions):
            raise ValueError("Gene exceptions must be exact symbols")

    def excludes(self, gene_name):
        return (gene_name not in self.gene_exceptions
                and any(fnmatchcase(gene_name, p) for p in self.gene_patterns))


@dataclass(frozen=True)
class CTASequenceAssessment(DataclassSerializable):
    """Current OncoRef representative plus independent patient expression."""

    antigen: VaccineAntigen
    bundle_id: str
    record_id: str
    occurrence: dict
    reference_resolution: None = None
    equivalent_occurrences: tuple[dict, ...] = ()


@dataclass(frozen=True)
class CTACurrentSelectionAssessment(DataclassSerializable):
    """Current OncoRef selection-policy eligibility plus independent patient expression."""

    antigen: VaccineAntigen
    policy: CTAAdmissionPolicy
    tumor_expression: PatientTumorExpressionEvidence
    selection_policy: str
    policy_id: str
    role_policy_id: str = ""
    reference_id: str = ""
    source_snapshot_id: str = ""
    oncoref_version: str = ""
    entity_id: str = ""
    category: str = ""
    classification: str = ""
    assessment_status: str = ""
    reasons: tuple[str, ...] = ()
    shared_sequence: str = ""
    legacy_cta_label: dict | None = None
    reference_resolution: None = None


@dataclass(frozen=True)
class CTAExpressionDecision(DataclassSerializable):
    """One input feature, including rejected/unknown evidence and its reason."""

    input_identifier: str
    value: float | None
    gene_id: str = ""
    gene_name: str = ""
    transcript_id: str = ""
    status: str = ""
    assessment: "CTAAdmissionAssessment | SpeciesCTAAdmission | CTASequenceAssessment | CTACurrentSelectionAssessment | None" = None
    reference_resolution: CTAReferenceResolution | None = None
    gene_identity: dict | None = None

    def __post_init__(self):
        if self.value is not None and (not math.isfinite(self.value) or self.value < 0):
            raise ValueError("Expression decisions require finite non-negative values or None")
        if self.status == "admitted" and (
            self.assessment is None or not self.assessment.antigen.tumor_specificity.admits_construct
        ):
            raise ValueError("Admitted expression decisions require an admitted CTA assessment")


@dataclass(frozen=True)
class CTAExpressionResult(DataclassSerializable):
    """Persisted admission decisions with no expression/reference replay reads."""

    input_contract: CTAExpressionInput
    admission_policy: CTAAdmissionPolicy
    exclusion_policy: CTATargetExclusionPolicy
    input_sha256: str
    reference_assembly: str
    annotation_name: str
    annotation_version: str
    decisions: tuple[CTAExpressionDecision, ...]
    annotation_reference: CTAAnnotationReference | None = None
    target_reference: dict | None = None

    def __post_init__(self):
        if self.annotation_reference is None:
            # Older archives have no verified annotation contract. Never add
            # today's evidence or reinterpret their recorded decisions.
            if any((d.reference_resolution and d.reference_resolution.identity_contract_version)
                   or (d.assessment and getattr(d.assessment, "reference_resolution", None)
                       and getattr(d.assessment, "reference_resolution").identity_contract_version)
                   for d in self.decisions):
                raise ValueError("CTA identity decisions require their annotation reference")
            return
        reference = self.annotation_reference
        if (reference.annotation_assembly != self.reference_assembly
                or str(reference.annotation_release) != self.annotation_version):
            raise ValueError("CTA admission and annotation reference disagree")
        reference_fingerprint = reference.fingerprint
        for decision in self.decisions:
            resolution = decision.reference_resolution
            if resolution is not None:
                if (resolution.annotation_reference_sha256 != reference_fingerprint
                        or resolution.annotation_sha256 != reference.annotation_sha256
                        or resolution.evidence.unfiltered_gene_ids_sha256 != reference.canonical_candidate_gene_ids_sha256
                        or resolution.self_reference_excluded_gene_ids != reference.self_reference_excluded_gene_ids
                        or resolution.gene_identity != decision.gene_identity
                        or resolution.gene_identity is None
                        or resolution.gene_identity["source_gene_id"] != decision.gene_id
                        or (decision.assessment and getattr(decision.assessment, "reference_resolution", None) != resolution)):
                    raise ValueError("CTA decision and annotation identity evidence disagree")
            elif isinstance(decision.assessment, CTACurrentSelectionAssessment):
                antigen = decision.assessment.antigen
                details = dict(antigen.tumor_specificity.evidence_records[0].details)
                if (details.get("annotation_reference_sha256") != reference_fingerprint
                        or details.get("source_exclusions_sha256") != reference.self_reference_excluded_gene_ids_sha256
                        or antigen.self_reference_excluded_gene_ids != reference.self_reference_excluded_gene_ids
                        or not decision.gene_identity
                        or decision.gene_identity.get("source_gene_id") != decision.gene_id):
                    raise ValueError("CTA decision and annotation identity evidence disagree")

    @property
    def admitted_antigens(self):
        return tuple(d.assessment.antigen for d in self.decisions
                     if d.status == "admitted" and d.assessment is not None)

    def save(self, path):
        Path(path).write_text(to_native_json(self) + "\n")

    @classmethod
    def load(cls, path):
        return load_cta_expression_result(Path(path).read_text())


def load_cta_expression_result(payload):
    """Restore either admission contract without consulting live references."""
    from .species_cta import SpeciesCTAExpressionResult
    return from_native_json(payload, (CTAExpressionResult, SpeciesCTAExpressionResult))


def _feature_id(identifier, level):
    prefix = "ENSG" if level == "gene" else "ENST"
    if not isinstance(identifier, str) or not re.fullmatch(
            prefix + r"\d{11}(?:\.\d+)?", identifier):
        raise ValueError(f"Expected a human Ensembl {level} ID, got {identifier!r}")
    return identifier.split(".")[0]


def _expression_rows(path, contract, *, normalize=_feature_id):
    """Preflight omissions/invalid values before using Topiary's public loader."""
    if Path(path).suffix.lower() not in {".csv", ".tsv"}:
        raise ValueError("CTA expression input must be a CSV or TSV table")
    separator = "\t" if Path(path).suffix.lower() == ".tsv" else ","
    with Path(path).open(newline='') as stream:
        header = next(csv.reader((line for line in stream if line.strip() and not line.lstrip().startswith('#')),
                                 delimiter=separator), [])
    if len(set(header)) != len(header):
        raise ValueError('Expression input requires unique column names')
    raw = pd.read_csv(path, sep=separator, comment="#", dtype=str)
    missing = {contract.id_column, contract.value_column} - set(raw.columns)
    if missing:
        raise ValueError(f"Expression input is missing columns: {sorted(missing)}")
    # Topiary drops missing identifiers and coerces invalid numeric cells to
    # missing. Reject those cases here so no input feature disappears or an
    # invalid measurement becomes an unknown measurement silently.
    identifiers = raw[contract.id_column]
    normalized = [normalize(v, contract.measurement_level) for v in identifiers]
    if len(set(normalized)) != len(normalized):
        raise ValueError("Duplicate normalized expression feature IDs require explicit aggregation")
    for value in raw[contract.value_column].dropna():
        try:
            number = float(value)
        except ValueError as error:
            raise ValueError(f"Invalid expression measurement {value!r}") from error
        if not math.isfinite(number) or number < 0:
            raise ValueError("Expression measurements must be finite and non-negative")
    loaded = load_expression(path, id_col=contract.id_column,
                             val_cols=contract.value_column)
    if len(loaded) != len(raw):
        raise ValueError("Expression loader omitted input rows")
    return tuple(zip(identifiers, normalized, loaded[contract.value_column]))


def _legacy_cta_label(canonical_gene_id):
    """Return informational legacy OncoRef CTA metadata without affecting current eligibility."""
    try:
        from oncoref.cta import cta_evidence, cta_gene_ids, cta_unfiltered_gene_ids  # ty: ignore[missing-module-member]
        canonical_ids = {str(g).split(".")[0] for g in cta_gene_ids()}
        unfiltered_ids = {str(g).split(".")[0] for g in cta_unfiltered_gene_ids()}
        gid = str(canonical_gene_id).split(".")[0]
        if gid not in unfiltered_ids and gid not in canonical_ids:
            return None
        frame = cta_evidence()
        norm = frame["Ensembl_Gene_ID"].astype(str).str.split(".").str[0]
        rows = frame.loc[norm == gid]
        restriction = ""
        specificity_status = ""
        canonical_transcript_id = ""
        if len(rows) == 1:
            row = rows.iloc[0]
            restriction = "" if pd.isna(row.get("restriction")) else str(row.get("restriction"))
            specificity_status = "" if pd.isna(row.get("specificity_status")) else str(row.get("specificity_status"))
            canonical_transcript_id = (
                "" if pd.isna(row.get("Canonical_Transcript_ID")) else str(row.get("Canonical_Transcript_ID"))
            )
        return dict(
            legacy_canonical_default=gid in canonical_ids,
            legacy_unfiltered_candidate=gid in unfiltered_ids,
            legacy_restriction=restriction,
            legacy_specificity_status=specificity_status,
            legacy_canonical_transcript_id=canonical_transcript_id,
        )
    except Exception:
        return None


def _admit_current_cta_expression(
    path, *, input_contract, admission_policy, genome, exclusion_policy,
    fingerprint, reference, rows, selection_policy, selection_index=None,
    overrides=None,
):
    """Admit human CTA expression strictly under OncoRef's current selection policy."""
    from oncoref import resolve_gene_identity
    from .amino_acids import validate_amino_acid_sequence
    from .cta_identity import identity_digest
    from .cta_targeting import CURRENT_SELECTION_POLICIES, load_selection_index
    from .vaccine_antigen import (
        ANTIGEN_KIND_CTA,
        ATTESTATION_ADMITTED,
        ATTESTATION_HELD_OUT,
        AminoAcidInterval,
        TargetableMask,
        TumorSpecificityAttestation,
        TumorSpecificityEvidence,
    )

    if overrides:
        raise ValueError("Current OncoRef CTA selection policy cannot be combined with legacy admission overrides")
    if selection_policy not in CURRENT_SELECTION_POLICIES:
        raise ValueError(
            f"Unknown CTA selection_policy {selection_policy!r}; expected one of "
            f"{', '.join(CURRENT_SELECTION_POLICIES)} or 'legacy'"
        )
    selection = selection_index if selection_index is not None else load_selection_index(selection_policy)
    allowed_categories = (
        frozenset({"CTA", "Cancer Antigen only"})
        if selection_policy == "target_selection_cancer_antigens"
        else frozenset({"CTA"})
    )
    direct_cta_ids = frozenset(selection["direct_cta_gene_ids"])
    if not direct_cta_ids:
        raise ValueError("OncoRef current CTA selection returned an empty eligible CTA set")

    annotation_reference = snapshot_cta_annotation(genome, candidate_gene_ids=direct_cta_ids)
    transcript_ids = frozenset(genome.transcript_ids())
    policy_id = selection.get("policy_id", "")
    role_policy_id = selection.get("role_policy_id", "")
    reference_id = selection.get("reference_id", "")
    snapshot_id = selection.get("source_snapshot_id", "")
    oncoref_version = selection.get("oncoref_version", "")

    decisions = []
    for identifier, feature_id, abundance in rows:
        value = None if pd.isna(abundance) else float(abundance)
        decision = CTAExpressionDecision(identifier, value)
        transcript = None
        gene_id = feature_id
        if input_contract.measurement_level == "transcript":
            if feature_id not in transcript_ids:
                decisions.append(replace(decision, transcript_id=feature_id, status="unresolved_transcript"))
                continue
            transcript = genome.transcript_by_id(feature_id)
            gene_id = transcript.gene_id
        decision = replace(decision, gene_id=gene_id, transcript_id=feature_id if transcript else "")
        identity = resolve_gene_identity(identifier if transcript is None else gene_id, genome=genome)
        identity_dict = dict(identity.as_dict())
        if not identity.verified:
            status = (
                "unverified_identity"
                if identity.candidate_gene_ids or gene_id in direct_cta_ids
                else "not_cta"
            )
            decisions.append(replace(decision, status=status, gene_identity=identity_dict))
            continue

        canonical_id = identity.canonical_gene_id
        entry = selection["by_gene"].get(canonical_id)
        legacy_label = _legacy_cta_label(canonical_id)
        gene_name = (
            (entry.get("protein_group_label") if entry else "")
            or (genome.gene_by_id(gene_id).gene_name if gene_id in set(genome.gene_ids()) else "")
        )

        # Record current selection facts and legacy label strictly separately
        identity_dict.update(
            selection_policy=selection_policy,
            selection_policy_id=policy_id,
            selection_role_policy_id=role_policy_id,
            selection_reference_id=reference_id,
            selection_source_snapshot_id=snapshot_id,
            oncoref_version=oncoref_version,
            legacy_cta_label=legacy_label,
        )
        if entry is None or entry.get("category") == "Unassessed" or entry.get("assessment_status") == "unassessed":
            identity_dict.update(
                current_selection_category="Unassessed",
                current_selection_classification="Unassessed",
                current_selection_assessment_status=(entry.get("assessment_status") if entry else "unassessed"),
                current_selection_reasons=list(entry.get("reasons", ())) if entry else [],
            )
            decisions.append(replace(
                decision, gene_name=gene_name, status="unassessed_current_selection",
                gene_identity=identity_dict,
            ))
            continue

        category = entry["category"]
        classification = entry.get("classification") or category
        subtype = entry.get("subtype") or ""
        shared_sequence = entry.get("shared_sequence") or ""
        reasons = tuple(entry.get("reasons") or (
            (entry["decision_reason"],) if entry.get("decision_reason") else ()
        ))
        identity_dict.update(
            current_selection_entity_id=entry.get("entity_id", ""),
            current_selection_category=category,
            current_selection_subtype=subtype,
            current_selection_classification=classification,
            current_selection_assessment_status=entry.get("assessment_status", "screened"),
            current_selection_reasons=list(reasons),
            current_selection_shared_sequence=shared_sequence,
            target_selection_policy_id=policy_id,
            target_selection_category=category,
            target_selection_classification=classification,
            target_selection_reason="; ".join(reasons),
        )

        if category == "Unsafe" or shared_sequence == "exclude":
            decisions.append(replace(
                decision, gene_name=gene_name, status="unsafe_current_selection",
                gene_identity=identity_dict,
            ))
            continue
        if category == "Other":
            decisions.append(replace(
                decision, gene_name=gene_name, status="other_current_selection",
                gene_identity=identity_dict,
            ))
            continue
        eligible = category in allowed_categories and (
            selection_policy != "cta_selection"
            or (entry.get("direct_target_candidate") and shared_sequence == "allow")
        )
        if not eligible:
            decisions.append(replace(
                decision, gene_name=gene_name, status="not_current_cta",
                gene_identity=identity_dict,
            ))
            continue

        decision = replace(decision, gene_name=gene_name, gene_identity=identity_dict)
        if exclusion_policy.excludes(gene_name):
            decisions.append(replace(decision, status="excluded_target"))
            continue
        if value is None:
            decisions.append(replace(decision, status="unknown_expression"))
            continue

        selection_mode = "measured_transcript" if transcript else "annotation_representative_transcript"
        transcript_id = feature_id if transcript else ""
        if transcript is None:
            preferred_tid = ""
            if legacy_label and gene_id == canonical_id:
                preferred_tid = legacy_label.get("legacy_canonical_transcript_id") or ""
            if preferred_tid:
                transcript_id = preferred_tid
                selection_mode = "oncoref_canonical"
                if preferred_tid.split(".")[0] not in transcript_ids:
                    decisions.append(replace(decision, transcript_id=transcript_id, status="unresolved_transcript"))
                    continue
                transcript = genome.transcript_by_id(preferred_tid.split(".")[0])
            else:
                gene_obj = genome.gene_by_id(gene_id)
                try:
                    transcript = representative_transcript(gene_obj.transcripts)
                except AttributeError:
                    coding = [t for t in gene_obj.transcripts if getattr(t, "protein_sequence", None)]
                    transcript = (
                        min(coding, key=lambda t: (-len(t.protein_sequence), getattr(t, "transcript_id", "")))
                        if coding else None
                    )
                if transcript is None:
                    decisions.append(replace(decision, status="no_protein_sequence"))
                    continue
                transcript_id = transcript.transcript_id
                selection_mode = "annotation_representative_transcript"
        decision = replace(decision, transcript_id=transcript_id)
        if transcript.gene_id != gene_id:
            raise ValueError(f"Selected transcript {transcript_id} belongs to a different gene")
        versioned_id = identifier if input_contract.measurement_level == "transcript" else transcript_id
        if "." in versioned_id:
            version_str = versioned_id.split(".")[1]
            if str(transcript.transcript_version) != version_str:
                decisions.append(replace(decision, status="transcript_version_mismatch"))
                continue
        sequence = transcript.protein_sequence
        if not sequence:
            decisions.append(replace(decision, status="no_protein_sequence"))
            continue
        try:
            validate_amino_acid_sequence(sequence, "CTA reference protein")
        except ValueError:
            decisions.append(replace(decision, status="noncanonical_protein_sequence"))
            continue

        expression_passes = value >= admission_policy.min_tumor_expression
        measurement = PatientTumorExpressionEvidence(
            gene_id=gene_id,
            sample_id=input_contract.sample_id,
            value=value,
            unit=input_contract.expression_unit,
            evidence_source=input_contract.evidence_source,
            evidence_version=input_contract.evidence_version,
            assay=input_contract.assay,
            measurement_level=input_contract.measurement_level,
            transcript_id=identifier if input_contract.measurement_level == "transcript" else "",
            input_identifier=identifier,
            input_sha256=fingerprint,
        )
        selection_details = [
            ("canonical_gene_id", canonical_id),
            ("selection_policy", selection_policy),
            ("policy_id", policy_id),
            ("category", category),
            ("classification", classification),
            ("entity_id", entry.get("entity_id", "")),
            ("reference_id", reference_id),
            ("source_snapshot_id", snapshot_id),
            ("annotation_reference_sha256", annotation_reference.fingerprint),
            ("source_exclusions_sha256", annotation_reference.self_reference_excluded_gene_ids_sha256),
        ]
        if role_policy_id:
            selection_details.append(("role_policy_id", role_policy_id))
        if shared_sequence:
            selection_details.append(("shared_sequence", shared_sequence))
        if reasons:
            selection_details.append(("reasons", "; ".join(reasons)))
        if legacy_label is not None:
            selection_details.append(("legacy_canonical_default", str(legacy_label["legacy_canonical_default"])))
            if legacy_label.get("legacy_restriction"):
                selection_details.append(("legacy_restriction", legacy_label["legacy_restriction"]))

        selection_record = TumorSpecificityEvidence(
            evidence_kind="oncoref_current_cta_selection",
            evidence_source=f"oncoref.{selection_policy}",
            evidence_version=oncoref_version,
            subject_id=gene_id,
            passed=True,
            details=tuple((k, v) for k, v in selection_details if v),
        )
        expression_record = TumorSpecificityEvidence(
            evidence_kind="patient_tumor_expression",
            evidence_source=measurement.evidence_source,
            evidence_version=measurement.evidence_version,
            subject_id=gene_id,
            sample_id=measurement.sample_id,
            patient_specific=True,
            passed=expression_passes,
            numeric_value=measurement.value,
            unit=measurement.unit,
            threshold=admission_policy.min_tumor_expression,
            details=tuple(
                (name, val)
                for name, val in (
                    ("assay", measurement.assay),
                    ("measurement_level", measurement.measurement_level),
                    ("transcript_id", measurement.transcript_id),
                    ("input_identifier", measurement.input_identifier),
                    ("input_sha256", measurement.input_sha256),
                )
                if val
            ),
        )
        source_metadata = [
            ("expression_id_namespace", input_contract.id_namespace),
            ("reference_assembly", reference[0]),
            ("annotation_name", reference[1]),
            ("annotation_version", reference[2]),
            ("sequence_selection", selection_mode),
            ("oncoref_selection_policy", selection_policy),
            ("oncoref_target_policy", selection_policy),
            ("oncoref_target_selection_policy_id", policy_id),
            ("oncoref_target_selection_category", category),
            ("oncoref_target_selection_classification", classification),
        ]
        if role_policy_id:
            source_metadata.append(("oncoref_role_policy_id", role_policy_id))
        if reference_id:
            source_metadata.append(("oncoref_selection_reference_id", reference_id))
        if snapshot_id:
            source_metadata.append(("oncoref_selection_snapshot_id", snapshot_id))
        if entry.get("entity_id"):
            source_metadata.append(("oncoref_entity_id", entry["entity_id"]))
        if reasons:
            source_metadata.append(("oncoref_target_selection_reason", "; ".join(reasons)))
        if legacy_label is not None:
            legacy_summary = (
                f"{'legacy_canonical' if legacy_label['legacy_canonical_default'] else 'legacy_noncanonical'}"
                + (f" ({legacy_label['legacy_restriction']})" if legacy_label.get("legacy_restriction") else "")
            )
            source_metadata.append(("legacy_cta_label", legacy_summary))

        antigen = VaccineAntigen(
            kind=ANTIGEN_KIND_CTA,
            amino_acids=sequence,
            targetable_mask=TargetableMask((AminoAcidInterval(0, len(sequence)),)),
            tumor_specificity=TumorSpecificityAttestation(
                status=ATTESTATION_ADMITTED if expression_passes else ATTESTATION_HELD_OUT,
                evidence_kind="oncoref_current_cta_selection_and_patient_tumor_expression",
                evidence_source=f"oncoref.{selection_policy} plus patient tumor expression",
                evidence_version=oncoref_version,
                patient_specific=True,
                rationale_code="expressed_current_cta" if expression_passes else "cta_expression_below_threshold",
                requires_review=not expression_passes,
                evidence_records=(selection_record, expression_record),
            ),
            self_reference_excluded_gene_ids=annotation_reference.self_reference_excluded_gene_ids,
            gene_name=gene_name,
            gene_id=gene_id,
            transcript_ids=(transcript_id,),
            protein_ids=(transcript.protein_id,) if transcript.protein_id else (),
            species="Homo sapiens",
            source_identifier=f"{input_contract.sample_id}:{identifier}",
            source_metadata=tuple(source_metadata),
            source_protein_completeness="complete",
        )
        assessment = CTACurrentSelectionAssessment(
            antigen=antigen,
            policy=admission_policy,
            tumor_expression=measurement,
            selection_policy=selection_policy,
            policy_id=policy_id,
            role_policy_id=role_policy_id,
            reference_id=reference_id,
            source_snapshot_id=snapshot_id,
            oncoref_version=oncoref_version,
            entity_id=entry.get("entity_id", ""),
            category=category,
            classification=classification,
            assessment_status=entry.get("assessment_status", "screened"),
            reasons=reasons,
            shared_sequence=shared_sequence,
            legacy_cta_label=legacy_label,
        )
        status = "admitted" if antigen.tumor_specificity.admits_construct else "held_out"
        decisions.append(replace(decision, status=status, assessment=assessment))

    if fingerprint != file_sha256(path):
        raise ValueError("Expression input changed during admission")
    target_reference = dict(
        schema="vaxrank.oncoref_cta_selection_reference.v1",
        selection_policy=selection_policy,
        policy_id=policy_id,
        role_policy_id=role_policy_id,
        reference_id=reference_id,
        source_snapshot_id=snapshot_id,
        oncoref_version=oncoref_version,
        allowed_categories=sorted(allowed_categories),
        direct_cta_gene_ids_sha256=identity_digest(sorted(direct_cta_ids)),
    )
    return CTAExpressionResult(
        input_contract,
        admission_policy,
        exclusion_policy,
        fingerprint,
        *reference,
        tuple(decisions),
        annotation_reference,
        target_reference=target_reference,
    )


def admit_cta_expression(path, *, input_contract, admission_policy, genome=None,
                         exclusion_policy=None, host_reference=None, overrides=None,
                         evidence_snapshot=None, restriction_policy=None, restriction_evidence=None,
                         selection_policy=None, selection_index=None):
    """Intersect patient gene/transcript expression with current OncoRef CTAs.

    Defaults to OncoRef's current versioned selection policy (``cta_selection``)
    for human Ensembl inputs, keeping ``CTA``, ``Unsafe``, ``Other``, and
    ``Unassessed`` strictly distinct and eliminating blanket legacy nomination
    exemptions from the normal/self background. Pass ``selection_policy='legacy'``
    only when explicitly exercising historical membership.

    Canonical gene inputs choose the OncoRef canonical transcript (or longest
    coding transcript in the source annotation). Alternate genes choose the
    longest available protein in the source annotation, with transcript ID
    breaking ties; this is reference selection, not isoform RNA. Transcript
    inputs choose only the measured transcript. Measurements are never pooled
    across features, including identical protein sequences. Human inputs use
    Ensembl identifiers and annotation; nonhuman inputs use a mapped
    host-reference snapshot and species evidence.
    """
    from oncoref import resolve_gene_identity

    if host_reference is not None:
        from .host_reference import HostReference
        host_reference = HostReference.load(host_reference)
        if genome is not None:
            host_reference.proteome.reference.validate_genome(genome)
        if host_reference.scope.host_taxon_id != 9606 or restriction_policy is not None:
            from .species_cta import admit_species_cta_expression
            return admit_species_cta_expression(
                path, input_contract=input_contract, admission_policy=admission_policy,
                host_reference=host_reference, exclusion_policy=exclusion_policy,
                overrides=overrides, evidence_snapshot=evidence_snapshot,
                restriction_policy=restriction_policy, restriction_evidence=restriction_evidence)
    if restriction_policy is not None or restriction_evidence is not None:
        raise ValueError('Common CTA restriction requires its explicit policy and mapped host_reference')
    if genome is None:
        raise ValueError('Human CTA expression requires a host annotation')
    if evidence_snapshot is not None:
        raise ValueError('Human CTA expression uses its annotation-bound OncoRef reference')

    if input_contract.expression_unit != admission_policy.expression_unit:
        raise ValueError("Expression input units do not match the CTA admission policy")
    _, assembly, _ = cta_annotation_identity(genome)
    reference = (str(assembly), str(genome.annotation_name),
                 str(genome.annotation_version))
    if any(v in {"", "None"} for v in reference):
        raise ValueError("CTA expression admission requires a versioned genome reference")
    exclusion_policy = exclusion_policy or CTATargetExclusionPolicy()
    fingerprint = file_sha256(path)
    rows = _expression_rows(path, input_contract)

    effective_policy = "cta_selection" if selection_policy is None else selection_policy
    if effective_policy != "legacy":
        return _admit_current_cta_expression(
            path,
            input_contract=input_contract,
            admission_policy=admission_policy,
            genome=genome,
            exclusion_policy=exclusion_policy,
            fingerprint=fingerprint,
            reference=reference,
            rows=rows,
            selection_policy=effective_policy,
            selection_index=selection_index,
            overrides=overrides,
        )
    annotation_reference = snapshot_cta_annotation(genome, legacy=True)
    candidate_ids = set(annotation_reference.canonical_candidate_gene_ids)
    if not candidate_ids:
        raise ValueError("OncoRef returned an empty CTA candidate universe")
    # Establish annotation availability before resolving individual features.
    # A missing cache or malformed annotation must fail, not masquerade as
    # unknown transcripts in an otherwise successful, empty admission run.
    transcript_ids = frozenset(genome.transcript_ids())
    decisions = []
    used_overrides = set()
    for identifier, feature_id, abundance in rows:
        value = None if pd.isna(abundance) else float(abundance)
        decision = CTAExpressionDecision(identifier, value)
        transcript = None
        gene_id = feature_id
        if input_contract.measurement_level == "transcript":
            if feature_id not in transcript_ids:
                decisions.append(replace(decision, transcript_id=feature_id,
                                         status="unresolved_transcript"))
                continue
            transcript = genome.transcript_by_id(feature_id)
            gene_id = transcript.gene_id
        decision = replace(decision, gene_id=gene_id,
                           transcript_id=feature_id if transcript else "")
        identity = resolve_gene_identity(identifier if transcript is None else gene_id, genome=genome)
        decision = replace(decision, gene_identity=identity.as_dict())
        if not identity.verified:
            status = ("unverified_identity" if identity.candidate_gene_ids or gene_id in candidate_ids
                      else "not_cta")
            decisions.append(replace(decision, status=status))
            continue
        if identity.canonical_gene_id not in candidate_ids:
            decisions.append(replace(decision, status="not_cta"))
            continue
        cta = resolve_cta_reference_evidence(
            identifier if transcript is None else gene_id, genome=genome,
            annotation_reference=annotation_reference)
        decision = replace(decision, gene_name=cta.evidence.gene_name,
                           reference_resolution=cta)
        if exclusion_policy.excludes(decision.gene_name):
            decisions.append(replace(decision, status="excluded_target"))
            continue
        if value is None:
            decisions.append(replace(decision, status="unknown_expression"))
            continue
        selection = "measured_transcript" if transcript else "oncoref_canonical"
        transcript_id = (feature_id if transcript else cta.evidence.canonical_transcript_id)
        if transcript is None and gene_id != cta.evidence.gene_id:
            transcript = representative_transcript(genome.gene_by_id(gene_id).transcripts)
            if transcript is None:
                decisions.append(replace(decision, status="no_protein_sequence"))
                continue
            transcript_id = transcript.transcript_id
            selection = "annotation_representative_transcript"
        if not transcript_id:
            decisions.append(replace(decision, status="missing_canonical_transcript"))
            continue
        decision = replace(decision, transcript_id=transcript_id)
        if transcript is None:
            if transcript_id.split(".")[0] not in transcript_ids:
                decisions.append(replace(decision, status="unresolved_transcript"))
                continue
            transcript = genome.transcript_by_id(transcript_id.split(".")[0])
        if transcript.gene_id != gene_id:
            raise ValueError(f"Selected transcript {transcript_id} belongs to a different gene")
        versioned_id = identifier if input_contract.measurement_level == "transcript" else transcript_id
        if "." in versioned_id:
            version = versioned_id.split(".")[1]
            if str(transcript.transcript_version) != version:
                decisions.append(replace(decision, status="transcript_version_mismatch"))
                continue
        sequence = transcript.protein_sequence
        if not sequence:
            decisions.append(replace(decision, status="no_protein_sequence"))
            continue
        from .amino_acids import validate_amino_acid_sequence
        try:
            validate_amino_acid_sequence(sequence, "CTA reference protein")
        except ValueError:
            decisions.append(replace(decision, status="noncanonical_protein_sequence"))
            continue
        measurement = PatientTumorExpressionEvidence(
            gene_id=gene_id, sample_id=input_contract.sample_id, value=value,
            unit=input_contract.expression_unit,
            evidence_source=input_contract.evidence_source,
            evidence_version=input_contract.evidence_version, assay=input_contract.assay,
            measurement_level=input_contract.measurement_level,
            transcript_id=identifier if input_contract.measurement_level == "transcript" else "",
            input_identifier=identifier, input_sha256=fingerprint)
        assessment = assess_cta_antigen(
            amino_acids=sequence, gene_id=gene_id, genome=genome, tumor_expression=measurement,
            policy=admission_policy, transcript_ids=(transcript_id,),
            reference_resolution=cta,
            override_evidence=(overrides or {}).get(gene_id),
            protein_ids=(transcript.protein_id,) if transcript.protein_id else (),
            source_identifier=f"{input_contract.sample_id}:{identifier}",
            source_protein_completeness="complete")
        if gene_id in (overrides or {}):
            used_overrides.add(gene_id)
        metadata = (
            ("expression_id_namespace", input_contract.id_namespace),
            ("reference_assembly", reference[0]), ("annotation_name", reference[1]),
            ("annotation_version", reference[2]),
            ("sequence_selection", selection),
        )
        assessment = replace(assessment, antigen=replace(
            assessment.antigen, source_metadata=metadata))
        status = "admitted" if assessment.antigen.tumor_specificity.admits_construct else "held_out"
        decisions.append(replace(decision, status=status, assessment=assessment))
    if set(overrides or {}) != used_overrides:
        raise ValueError('CTA overrides do not match resolved expression targets')
    if fingerprint != file_sha256(path):
        raise ValueError("Expression input changed during admission")
    return CTAExpressionResult(input_contract, admission_policy, exclusion_policy,
                               fingerprint, *reference, tuple(decisions), annotation_reference)
