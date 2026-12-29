# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Non-mutating assessment and lossless reporting of explicit constructs."""

from collections.abc import Collection, Mapping
from dataclasses import dataclass, field
import json
import os
from pathlib import Path
import tempfile
from typing import Any, Optional, Sequence

import jinja2
import pandas as pd
from serializable import DataclassSerializable

from .cleavage_profile import CleavageIntervalEvidence, CleavageProfile
from .construct_half_life import (
    ConstructHalfLifeAssessment,
    assess_construct_half_life,
)
from .construct_sequence import ConstructSequence
from .native_serialization import from_native_json, to_native_json
from .oncovirus import LigandSourceClassification, OncovirusCatalog, ligand_source
from .risk_ligand import PatientHLARiskLigandIndex
from .safety_assessment import (
    AntigenSafetyAssessment,
    ConstructBoundary,
    SafetyAssessmentError,
    SafetyPrediction,
    WindowSafetyAssessment,
    assess_antigen_safety,
    assess_vaccine_antigen_window,
)
from .vaccine_antigen import SelfReferenceSource, VaccineAntigen

ALL_PROCESSING_COMPARTMENTS = (
    "proteasomal",
    "extracellular_serum",
    "endolysosomal",
)

_COMPARTMENT_ALIASES = {
    "proteasomal": frozenset({"proteasomal"}),
    "extracellular_serum": frozenset({"extracellular_serum", "extracellular", "serum", "plasma"}),
    "endolysosomal": frozenset({"endolysosomal"}),
}


def _cleavage_profile_matches_construct_chemistry(
    profile: CleavageProfile,
    construct: ConstructSequence,
) -> bool:
    """Verify that ``profile.peptide`` chemistry matches ``construct.chemical_modifications`` (#1315)."""
    peptide = profile.peptide
    mods = construct.chemical_modifications
    if not mods:
        allowed_terms = (
            {"free"}
            if profile.status == "observations_returned"
            else {"free", "unknown"}
        )
        return (
            peptide.n_term in allowed_terms
            and peptide.c_term in allowed_terms
            and not peptide.attachments
        )
    if (
        profile.status != "observations_returned"
        and peptide.n_term == "unknown"
        and peptide.c_term == "unknown"
        and not peptide.attachments
    ):
        return True
    seq_len = len(construct.sequence)
    if (
        peptide.n_term in ("free", "unknown")
        and peptide.c_term in ("free", "unknown")
        and not peptide.attachments
    ):
        return False
    for mod in mods:
        if mod.start == 0 and mod.end == 0:
            if peptide.n_term in ("free", "unknown") and not peptide.attachments:
                return False
        elif mod.start == seq_len and mod.end == seq_len:
            if peptide.c_term in ("free", "unknown") and not peptide.attachments:
                return False
        else:
            if not peptide.attachments:
                return False
    return True


def _assessed_compartments(cleavage_profiles: tuple[CleavageProfile, ...]) -> set[str]:
    observed: set[str] = set()
    for profile in cleavage_profiles:
        if profile.status != "observations_returned":
            continue
        model_compartments = set(profile.model.compartments)
        for canonical, aliases in _COMPARTMENT_ALIASES.items():
            if model_compartments & aliases:
                observed.add(canonical)
    return observed


def _expected_unassessed_compartments(cleavage_profiles: tuple[CleavageProfile, ...]) -> tuple[str, ...]:
    assessed = _assessed_compartments(cleavage_profiles)
    return tuple(c for c in ALL_PROCESSING_COMPARTMENTS if c not in assessed)


@dataclass(frozen=True)
class ConstructAudit(DataclassSerializable):
    """Observed prediction inventory, never a clinical safety verdict.

    ``predictions_returned`` does not promise complete model/HLA/length coverage.
    Processing compartments remain separately unassessed until site-resolved
    evidence is provided; MHC binding and half-life numbers cannot fill that gap.
    """

    construct: ConstructSequence
    mhc_status: str
    mhc_assessment: Optional[WindowSafetyAssessment] = None
    reason_codes: tuple[str, ...] = field(default_factory=tuple)
    error_message: str = ""
    unassessed_processing_compartments: tuple[str, ...] = ALL_PROCESSING_COMPARTMENTS
    half_life_assessment: Optional[ConstructHalfLifeAssessment] = None
    cleavage_profiles: tuple[CleavageProfile, ...] = field(default_factory=tuple)
    near_self_assessment: Optional[AntigenSafetyAssessment] = None
    oncovirus_catalog_source: str = ""
    oncovirus_catalog_sha256: str = ""
    ligand_source_classifications: tuple[LigandSourceClassification, ...] = field(default_factory=tuple)

    def __post_init__(self):
        object.__setattr__(self, "reason_codes", tuple(self.reason_codes))
        object.__setattr__(self, "unassessed_processing_compartments",
                           tuple(self.unassessed_processing_compartments))
        cleavage_profiles = tuple(self.cleavage_profiles)
        object.__setattr__(self, "cleavage_profiles", cleavage_profiles)
        ligand_classifications = tuple(self.ligand_source_classifications)
        object.__setattr__(self, "ligand_source_classifications", ligand_classifications)
        for item in ligand_classifications:
            if not isinstance(item, LigandSourceClassification):
                raise ValueError(
                    "Construct audit ligand_source_classifications must contain "
                    "LigandSourceClassification records"
                )
        if not isinstance(self.construct, ConstructSequence):
            raise ValueError("Construct audit requires a ConstructSequence")
        if self.mhc_status not in {"unassessed", "failed", "no_predictions", "predictions_returned"}:
            raise ValueError("Unknown construct MHC assessment status")
        if self.mhc_status in {"unassessed", "failed"}:
            if self.mhc_assessment is not None or not self.reason_codes:
                raise ValueError("Unassessed/failed audit needs reasons and no prediction inventory")
        else:
            if not isinstance(self.mhc_assessment, WindowSafetyAssessment):
                raise ValueError("Construct audit requires its prediction inventory")
            if (self.mhc_assessment.antigen != self.construct.assessment_antigen()
                    or self.mhc_assessment.window_start_offset != 0
                    or self.mhc_assessment.window_end_offset != len(self.construct.sequence)):
                raise ValueError("Audit predictions do not describe the complete final construct")
            if bool(self.mhc_assessment.ligands) != (self.mhc_status == "predictions_returned"):
                raise ValueError("Audit MHC status disagrees with its prediction inventory")
        if self.mhc_status == "failed" and not self.error_message:
            raise ValueError("A failed construct audit requires an error message")
        if self.half_life_assessment is not None:
            if not isinstance(self.half_life_assessment, ConstructHalfLifeAssessment):
                raise ValueError("Construct audit half_life_assessment must be ConstructHalfLifeAssessment")
            if (self.half_life_assessment.construct_identity != self.construct.cache_identity
                    or self.half_life_assessment.sequence != self.construct.sequence):
                raise ValueError("Half-life assessment does not describe the complete final construct")
        for profile in cleavage_profiles:
            if not isinstance(profile, CleavageProfile):
                raise ValueError("Construct audit cleavage_profiles must contain CleavageProfile records")
            if profile.peptide.sequence != self.construct.sequence:
                raise ValueError("Cleavage profile does not describe the complete final construct")
            if not _cleavage_profile_matches_construct_chemistry(profile, self.construct):
                raise ValueError(
                    "Cleavage profile peptide chemistry disagrees with construct chemical modifications"
                )
        if self.near_self_assessment is not None:
            if not isinstance(self.near_self_assessment, AntigenSafetyAssessment):
                raise ValueError(
                    "Construct audit near_self_assessment must be an AntigenSafetyAssessment"
                )
            if self.mhc_assessment is None or self.near_self_assessment.window_assessment != self.mhc_assessment:
                raise ValueError(
                    "Construct audit near_self_assessment must match mhc_assessment"
                )
        # A compartment may only leave unassessed_processing_compartments when
        # site-resolved CleavageProfile observations exist for it; MHC binding
        # and whole-peptide half-life numbers never fill that gap.
        required_unassessed = set(_expected_unassessed_compartments(cleavage_profiles))
        if not required_unassessed.issubset(set(self.unassessed_processing_compartments)):
            raise ValueError("Processing remains unassessed without site-resolved evidence")
        if not set(self.unassessed_processing_compartments).issubset(set(ALL_PROCESSING_COMPARTMENTS)):
            raise ValueError("Unknown processing compartment in unassessed_processing_compartments")


def _classify_construct_ligands(
    construct: ConstructSequence,
    viral_catalog: Optional[OncovirusCatalog],
    assessment: Optional[WindowSafetyAssessment] = None,
) -> tuple[str, str, tuple[LigandSourceClassification, ...]]:
    """Classify emitted ligands (or the construct sequence) against *viral_catalog*."""
    if viral_catalog is None:
        return "", "", ()
    classifications: list[LigandSourceClassification] = []
    seen: set[str] = set()
    if assessment is not None and assessment.ligands:
        for ligand in assessment.ligands:
            if ligand.peptide in seen:
                continue
            seen.add(ligand.peptide)
            # Non-target construct-edit/junction artifacts (overlaps_targetable=False
            # or crossing a construct boundary) must never be mislabeled as on_target_* (#1316).
            on_target_antigen = (
                construct.native_antigen
                if (ligand.overlaps_targetable and not ligand.crosses_construct_boundary)
                else None
            )
            classifications.append(
                ligand_source(
                    ligand.peptide,
                    viral_catalog=viral_catalog,
                    self_reference_match=ligand.self_reference_match,
                    antigen=on_target_antigen,
                )
            )
    elif construct.sequence:
        try:
            classifications.append(
                ligand_source(
                    construct.sequence,
                    viral_catalog=viral_catalog,
                    antigen=construct.native_antigen,
                )
            )
        except ValueError:
            # Non-canonical residues in the construct sequence cannot be queried
            # against canonical viral protein records; keep catalog provenance.
            pass
    return (
        viral_catalog.source,
        viral_catalog.fasta_sha256,
        tuple(classifications),
    )


def audit_construct_sequence(
    construct,
    mhc_predictor=None,
    *,
    genome=None,
    reference_proteome=None,
    host_reference=None,
    mhc_species=None,
    half_life_predictor=None,
    cleavage_profiles=(),
    plifepred2_value_verified_hours=False,
    risk_ligand_index: Optional[PatientHLARiskLigandIndex] = None,
    viral_catalog: Optional[OncovirusCatalog] = None,
):
    """Assess the actual final context through Topiary and existing self policy.

    Native-context predictions are deliberately not accepted as an argument.
    Genomes retain full self-source provenance; membership-only reference inputs
    stay explicitly incomplete. Optional ``half_life_predictor`` scores the
    complete final construct via ``TopiaryPredictor.predict_from_named_peptides``
    without affecting MHC predictions or ranking. Optional site-resolved
    ``cleavage_profiles`` are validated against the final construct sequence.
    Optional ``risk_ligand_index`` attaches opt-in near-self tissue-risk
    similarity evidence via ``assess_antigen_safety`` when MHC assessment
    succeeds. Optional ``viral_catalog`` classifies emitted construct ligands
    (or the construct sequence when MHC assessment is not run) against the
    supplied oncovirus reference catalog. No ranking, filtering or
    manufacturing occurs.
    """
    profiles = tuple(cleavage_profiles)
    unassessed_compartments = _expected_unassessed_compartments(profiles)
    half_life_assessment = (
        assess_construct_half_life(
            construct,
            half_life_predictor,
            plifepred2_value_verified_hours=plifepred2_value_verified_hours,
        )
        if half_life_predictor is not None
        else None
    )
    reason = construct.sequence_prediction_unassessed_reason
    if reason is None and mhc_predictor is None:
        reason = "mhc_predictor_not_requested"
    if reason is None and genome is None and reference_proteome is None and host_reference is None:
        reason = "self_reference_unavailable"
    if reason:
        cat_source, cat_sha, ligand_classes = _classify_construct_ligands(
            construct, viral_catalog
        )
        return ConstructAudit(
            construct,
            "unassessed",
            reason_codes=(reason,),
            unassessed_processing_compartments=unassessed_compartments,
            half_life_assessment=half_life_assessment,
            cleavage_profiles=profiles,
            oncovirus_catalog_source=cat_source,
            oncovirus_catalog_sha256=cat_sha,
            ligand_source_classifications=ligand_classes,
        )
    if host_reference is not None:
        from .host_reference import HostReference
        host_reference = HostReference.load(host_reference)
        host_reference.validate_antigen(construct.native_antigen)
    antigen = construct.assessment_antigen()
    boundaries = tuple(ConstructBoundary(offset, "construct_edit", "construct_edit")
                       for offset in construct.modification_boundaries)
    try:
        assessment = assess_vaccine_antigen_window(
            mhc_predictor, antigen, genome=genome,
            reference_proteome=reference_proteome, host_reference=host_reference,
            mhc_species=mhc_species,
            construct_boundaries=boundaries)
    except SafetyAssessmentError as error:
        cat_source, cat_sha, ligand_classes = _classify_construct_ligands(
            construct, viral_catalog
        )
        return ConstructAudit(
            construct,
            "failed",
            reason_codes=("mhc_prediction_failed",),
            error_message=str(error),
            unassessed_processing_compartments=unassessed_compartments,
            half_life_assessment=half_life_assessment,
            cleavage_profiles=profiles,
            oncovirus_catalog_source=cat_source,
            oncovirus_catalog_sha256=cat_sha,
            ligand_source_classifications=ligand_classes,
        )
    near_self_assessment = (
        assess_antigen_safety(assessment, risk_ligand_index)
        if risk_ligand_index is not None
        else None
    )
    cat_source, cat_sha, ligand_classes = _classify_construct_ligands(
        construct, viral_catalog, assessment=assessment
    )
    return ConstructAudit(
        construct,
        "predictions_returned" if assessment.ligands else "no_predictions",
        mhc_assessment=assessment,
        reason_codes=assessment.reason_codes,
        unassessed_processing_compartments=unassessed_compartments,
        half_life_assessment=half_life_assessment,
        cleavage_profiles=profiles,
        near_self_assessment=near_self_assessment,
        oncovirus_catalog_source=cat_source,
        oncovirus_catalog_sha256=cat_sha,
        ligand_source_classifications=ligand_classes,
    )


def same_filesystem_target(path_a: str | Path, path_b: str | Path) -> bool:
    """Return True when two paths resolve to the same canonical path or inode (including hard links)."""
    expanded_a = os.path.expanduser(os.fspath(path_a))
    expanded_b = os.path.expanduser(os.fspath(path_b))
    canon_a = os.path.realpath(os.path.abspath(expanded_a))
    canon_b = os.path.realpath(os.path.abspath(expanded_b))
    if canon_a == canon_b:
        return True
    if os.path.exists(expanded_a) and os.path.exists(expanded_b):
        try:
            return os.path.samefile(expanded_a, expanded_b)
        except OSError:
            return False
    return False


def publish_text_files(entries: Sequence[tuple[str | Path, str]]) -> None:
    """Validate, stage, and publish UTF-8 text outputs with rollback on failure (#1202)."""
    normalized: list[tuple[Path, str]] = [
        (Path(os.path.expanduser(os.fspath(dest))), text)
        for dest, text in entries
    ]
    for idx, (dest, _text) in enumerate(normalized):
        if dest.exists() and dest.is_dir():
            raise IsADirectoryError(f"Output path is a directory: {str(dest)!r}")
        if dest.parent.exists() and not dest.parent.is_dir():
            raise NotADirectoryError(f"Output parent is not a directory: {str(dest.parent)!r}")
        for prev_dest, _ in normalized[:idx]:
            if same_filesystem_target(prev_dest, dest):
                raise ValueError(
                    f"Output destinations must be distinct files ({str(prev_dest)!r} and {str(dest)!r})"
                )

    originals: list[bytes | None] = []
    staged: list[tuple[Path, Path]] = []
    try:
        for dest, text in normalized:
            dest.parent.mkdir(parents=True, exist_ok=True)
            originals.append(dest.read_bytes() if dest.exists() else None)
            tmp_path: Path | None = None
            try:
                with tempfile.NamedTemporaryFile(
                    mode="w",
                    encoding="utf8",
                    dir=dest.parent,
                    prefix=f".{dest.name}.",
                    suffix=".tmp",
                    delete=False,
                ) as handle:
                    tmp_path = Path(handle.name)
                    handle.write(text)
            except BaseException:
                if tmp_path is not None:
                    tmp_path.unlink(missing_ok=True)
                raise
            staged.append((tmp_path, dest))
    except BaseException:
        for tmp_path, _dest in staged:
            tmp_path.unlink(missing_ok=True)
        raise

    published: list[tuple[Path, bytes | None]] = []
    try:
        for (tmp_path, dest), orig_bytes in zip(staged, originals):
            os.replace(tmp_path, dest)
            published.append((dest, orig_bytes))
    except BaseException:
        for tmp_path, _dest in staged[len(published):]:
            tmp_path.unlink(missing_ok=True)
        for dest, orig_bytes in reversed(published):
            try:
                if orig_bytes is None:
                    dest.unlink(missing_ok=True)
                else:
                    dest.write_bytes(orig_bytes)
            except OSError:
                pass
        raise


def save_risk_ligand_index(index: PatientHLARiskLigandIndex, path) -> None:
    """Write a lossless native JSON file for a PatientHLARiskLigandIndex."""
    if not isinstance(index, PatientHLARiskLigandIndex):
        raise ValueError("Expected a PatientHLARiskLigandIndex instance")
    publish_text_files([(path, to_native_json(index))])


def load_risk_ligand_index(path) -> PatientHLARiskLigandIndex:
    """Load a PatientHLARiskLigandIndex from native JSON."""
    try:
        loaded = from_native_json(Path(path).read_text(encoding="utf8"), PatientHLARiskLigandIndex)
    except (TypeError, ValueError) as error:
        raise ValueError(f"Invalid risk ligand index {str(path)!r}: {error}") from error
    return loaded


def save_construct_sequences(constructs, path):
    """Write a lossless allowlisted native file for explicit construct inputs."""
    records = list(constructs)
    if any(not isinstance(record, ConstructSequence) for record in records):
        raise ValueError("Construct input file requires ConstructSequence records")
    Path(path).write_text(to_native_json(records), encoding="utf8")


def load_construct_sequences(path):
    """Load attributed constructs without allowing input-selected imports."""
    try:
        records = from_native_json(Path(path).read_text(encoding="utf8"), list)
        for i, record in enumerate(records):
            if not isinstance(record, ConstructSequence):
                raise ValueError(f"Record {i + 1} is not a ConstructSequence")
        return records
    except (TypeError, ValueError) as error:
        raise ValueError(f"Invalid construct input {str(path)!r}: {error}") from error


DEFAULT_STRONG_SELF_FILTERS: tuple[tuple[str, str], ...] = (
    ("pMHC_affinity", "affinity.percentile_rank < 0.5"),
    ("pMHC_presentation", "presentation.percentile_rank < 0.5"),
)

DEFAULT_STRONG_SELF_POLICY = (
    "Separate pMHC_affinity and pMHC_presentation percentile_rank < 0.5 "
    "(strict Topiary DSL; no ranking changes)"
)


@dataclass(frozen=True)
class TargetLigandCleavageOverlay(DataclassSerializable):
    """Exact internal and boundary cleavage observations for one intended ligand span."""

    ligand: str
    start: int
    end: int
    model_name: str
    model_version: str
    compartments: tuple[str, ...]
    profile_status: str
    interval: CleavageIntervalEvidence
    padded_internal_bonds: tuple[int, ...] = field(default_factory=tuple)
    n_boundary_padded: bool = False
    c_boundary_padded: bool = False
    terminal_output: Optional[float] = None
    limitations: str = ""
    reason_codes: tuple[str, ...] = field(default_factory=tuple)

    def __post_init__(self):
        if not self.ligand or not isinstance(self.ligand, str):
            raise ValueError("TargetLigandCleavageOverlay requires a non-empty ligand sequence")
        if type(self.start) is not int or type(self.end) is not int or self.end - self.start != len(self.ligand):
            raise ValueError("TargetLigandCleavageOverlay coordinates must match ligand length")
        if not isinstance(self.interval, CleavageIntervalEvidence):
            raise ValueError("TargetLigandCleavageOverlay requires CleavageIntervalEvidence")
        object.__setattr__(self, "compartments", tuple(self.compartments))
        object.__setattr__(self, "padded_internal_bonds", tuple(self.padded_internal_bonds))
        object.__setattr__(self, "reason_codes", tuple(self.reason_codes))


@dataclass(frozen=True)
class NonTargetSelfFinding(DataclassSerializable):
    """One strong non-target ligand matching non-CTA self protein(s) or incomplete provenance."""

    peptide: str
    start: int
    end: int
    overlaps_intended_ligand: bool
    crosses_construct_boundary: bool
    predictions: tuple[SafetyPrediction, ...]
    non_cta_sources: tuple[SelfReferenceSource, ...]
    cta_sources: tuple[SelfReferenceSource, ...] = field(default_factory=tuple)
    shared_with_cta: bool = False
    source_provenance_complete: bool = True

    def __post_init__(self):
        if not self.peptide:
            raise ValueError("NonTargetSelfFinding requires a non-empty peptide")
        if type(self.start) is not int or type(self.end) is not int or self.end - self.start != len(self.peptide):
            raise ValueError("NonTargetSelfFinding coordinates must match peptide length")
        predictions = tuple(self.predictions)
        non_cta = tuple(self.non_cta_sources)
        cta = tuple(self.cta_sources)
        if not predictions:
            raise ValueError("NonTargetSelfFinding requires at least one flagged prediction")
        if not non_cta and self.source_provenance_complete:
            raise ValueError(
                "NonTargetSelfFinding requires non-CTA self sources or incomplete self provenance"
            )
        object.__setattr__(self, "predictions", predictions)
        object.__setattr__(self, "non_cta_sources", non_cta)
        object.__setattr__(self, "cta_sources", cta)
        object.__setattr__(self, "shared_with_cta", bool(non_cta and cta))


@dataclass(frozen=True)
class ConstructComparisonEntry(DataclassSerializable):
    """One native context or final construct row in a side-by-side comparison report."""

    name: str
    entry_kind: str
    sequence: str
    modality: str
    mhc_status: str
    provider: str = ""
    vaccine_version: str = ""
    sequence_scope: str = ""
    chemistry_basis: str = ""
    construct: Optional[ConstructSequence] = None
    native_antigen: Optional[VaccineAntigen] = None
    reason_codes: tuple[str, ...] = field(default_factory=tuple)
    unassessed_processing_compartments: tuple[str, ...] = ALL_PROCESSING_COMPARTMENTS
    cleavage_profiles: tuple[CleavageProfile, ...] = field(default_factory=tuple)
    target_cleavage_overlays: tuple[TargetLigandCleavageOverlay, ...] = field(default_factory=tuple)
    non_target_self_findings: tuple[NonTargetSelfFinding, ...] = field(default_factory=tuple)
    near_self_assessment: Optional[AntigenSafetyAssessment] = None
    half_life_assessment: Optional[ConstructHalfLifeAssessment] = None
    rna_evidence: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self):
        if not self.name:
            raise ValueError("ConstructComparisonEntry requires a non-empty name")
        if self.entry_kind not in {"native_context", "final_construct"}:
            raise ValueError(
                f"ConstructComparisonEntry.entry_kind must be 'native_context' or 'final_construct', got {self.entry_kind!r}"
            )
        if not self.sequence:
            raise ValueError("ConstructComparisonEntry requires a non-empty sequence")
        object.__setattr__(self, "reason_codes", tuple(self.reason_codes))
        object.__setattr__(
            self, "unassessed_processing_compartments", tuple(self.unassessed_processing_compartments)
        )
        object.__setattr__(self, "cleavage_profiles", tuple(self.cleavage_profiles))
        object.__setattr__(self, "target_cleavage_overlays", tuple(self.target_cleavage_overlays))
        object.__setattr__(self, "non_target_self_findings", tuple(self.non_target_self_findings))
        object.__setattr__(self, "rna_evidence", dict(self.rna_evidence or {}))


@dataclass(frozen=True)
class ConstructComparisonReport(DataclassSerializable):
    """Reproducible comparison inventory across native contexts and documented constructs.

    Separates native-sequence reconstruction, construct edits/chemistry,
    processing-model evidence, non-CTA self-ligand findings, tissue-risk
    hypotheses, and explicit unassessed coverage. Never a safety verdict.
    """

    title: str
    entries: tuple[ConstructComparisonEntry, ...]
    variant_id: str = ""
    intended_ligands: tuple[str, ...] = field(default_factory=tuple)
    strong_ligand_policy: str = DEFAULT_STRONG_SELF_POLICY
    policy_source: str = ""
    alleles: tuple[str, ...] = field(default_factory=tuple)
    excluded_alleles: tuple[str, ...] = field(default_factory=tuple)
    typing_notes: str = ""
    unassessed_coverage: dict[str, Any] = field(default_factory=dict)
    provenance: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self):
        if not self.title:
            raise ValueError("ConstructComparisonReport requires a non-empty title")
        entries = tuple(self.entries)
        if any(not isinstance(entry, ConstructComparisonEntry) for entry in entries):
            raise ValueError("ConstructComparisonReport.entries must contain ConstructComparisonEntry records")
        object.__setattr__(self, "entries", entries)
        object.__setattr__(self, "intended_ligands", tuple(self.intended_ligands))
        object.__setattr__(self, "alleles", tuple(self.alleles))
        object.__setattr__(self, "excluded_alleles", tuple(self.excluded_alleles))
        object.__setattr__(self, "unassessed_coverage", dict(self.unassessed_coverage or {}))
        object.__setattr__(self, "provenance", dict(self.provenance or {}))


def resolve_intended_ligand_spans(
    sequence: str,
    intended_ligands: Sequence[str | tuple[str, int, int]],
) -> tuple[tuple[str, int, int], ...]:
    """Resolve explicit intended target ligand spans within *sequence* without guessing.

    Parameters
    ----------
    sequence : str
        Complete amino-acid sequence of the native context or final construct.
    intended_ligands : sequence of str or (peptide, start, end)
        Intended ligand peptides (must occur uniquely in ``sequence``) or
        explicit half-open coordinate tuples ``(peptide, start, end)``.

    Returns
    -------
    tuple of (str, int, int)
        Validated ``(ligand, start, end)`` spans in input order.
    """
    spans: list[tuple[str, int, int]] = []
    seen: set[tuple[str, int, int]] = set()
    for item in intended_ligands:
        if isinstance(item, str):
            ligand = item.strip()
            if not ligand:
                raise ValueError("Intended ligand peptide must be non-empty")
            offsets = [
                idx
                for idx in range(len(sequence) - len(ligand) + 1)
                if sequence[idx:idx + len(ligand)] == ligand
            ]
            if len(offsets) != 1:
                raise ValueError(
                    f"Intended ligand {ligand!r} must occur uniquely in sequence "
                    f"(found {len(offsets)} occurrence(s)); supply explicit coordinates if repeated"
                )
            span = (ligand, offsets[0], offsets[0] + len(ligand))
        else:
            ligand, start, end = item
            if (
                not isinstance(ligand, str)
                or not ligand
                or type(start) is not int
                or type(end) is not int
                or not (0 <= start < end <= len(sequence))
                or sequence[start:end] != ligand
            ):
                raise ValueError(
                    f"Explicit intended ligand span {item!r} does not match sequence slice"
                )
            span = (ligand, start, end)
        if span not in seen:
            seen.add(span)
            spans.append(span)
    return tuple(spans)


def target_ligand_cleavage_overlays(
    sequence: str,
    cleavage_profiles: Sequence[CleavageProfile],
    *,
    intended_ligands: Sequence[str | tuple[str, int, int]],
) -> tuple[TargetLigandCleavageOverlay, ...]:
    """Overlay exact internal and boundary cleavage observations onto intended target ligands.

    Parameters
    ----------
    sequence : str
        Complete amino-acid sequence matching every supplied cleavage profile.
    cleavage_profiles : sequence of CleavageProfile
        Site-resolved processing observations over ``sequence``.
    intended_ligands : sequence of str or (peptide, start, end)
        Explicit intended target ligands to overlay.

    Returns
    -------
    tuple of TargetLigandCleavageOverlay
        One overlay per ``(intended_ligand, cleavage_profile)`` pair, separating
        internal target-disrupting bonds from N/C boundaries and flagging
        missing-context padded bonds.
    """
    if not intended_ligands:
        return ()
    spans = resolve_intended_ligand_spans(sequence, intended_ligands)
    if not cleavage_profiles:
        return ()
    overlays: list[TargetLigandCleavageOverlay] = []
    for ligand, start, end in spans:
        for profile in cleavage_profiles:
            if profile.peptide.sequence != sequence:
                raise ValueError(
                    f"Cleavage profile for model {profile.model.name!r} does not match sequence"
                )
            interval = profile.interval_evidence(start, end)
            padded_set = set(profile.padded_bonds)
            padded_internal = tuple(
                site.bond for site in interval.internal_sites if site.bond in padded_set
            )
            overlays.append(
                TargetLigandCleavageOverlay(
                    ligand=ligand,
                    start=start,
                    end=end,
                    model_name=profile.model.name,
                    model_version=profile.model.version,
                    compartments=tuple(profile.model.compartments),
                    profile_status=profile.status,
                    interval=interval,
                    padded_internal_bonds=padded_internal,
                    n_boundary_padded=start in padded_set,
                    c_boundary_padded=end in padded_set,
                    terminal_output=profile.terminal_output,
                    limitations=getattr(profile.model, "limitations", "") or "",
                    reason_codes=profile.reason_codes,
                )
            )
    return tuple(overlays)


def non_target_self_findings(
    assessment: Optional[WindowSafetyAssessment],
    *,
    intended_ligands: Sequence[str | tuple[str, int, int]] = (),
    cta_gene_ids: Optional[Collection[str]] = None,
    filter_specs: Sequence[tuple[str, str]] = DEFAULT_STRONG_SELF_FILTERS,
) -> tuple[NonTargetSelfFinding, ...]:
    """Identify strong non-target self ligands through non-CTA source genes using Topiary DSL.

    Parameters
    ----------
    assessment : WindowSafetyAssessment or None
        Complete-window MHC and exact-self inventory.
    intended_ligands : sequence of str or (peptide, start, end), optional
        Explicit intended target ligands. Exact intended occurrences are
        excluded from non-target findings; when omitted, ligands overlapping
        ``targetable_mask`` are excluded instead.
    cta_gene_ids : collection of str, optional
        Pinned CTA gene IDs. Ligands matching *any* source gene outside this
        set (including sequences shared between CTA and non-CTA genes) are
        flagged, preserving both CTA and non-CTA sources. When ``None``, all
        self-reference sources are treated conservatively as non-CTA.
    filter_specs : sequence of (kind, topiary_expr), optional
        Explicit per-kind Topiary DSL filter expressions (default: separate
        ``affinity.percentile_rank < 0.5`` and ``presentation.percentile_rank < 0.5``).

    Returns
    -------
    tuple of NonTargetSelfFinding
        Ordered non-target self findings with full gene/transcript/protein/biotype
        provenance and explicit ``shared_with_cta`` attribution.
    """
    if assessment is None or not assessment.ligands or not filter_specs:
        return ()

    from topiary.ranking import apply_filter, parse

    intended_spans = (
        resolve_intended_ligand_spans(assessment.window_sequence, intended_ligands)
        if intended_ligands
        else ()
    )
    intended_exact = {(start, ligand) for ligand, start, _ in intended_spans}
    cta_ids = frozenset(cta_gene_ids) if cta_gene_ids is not None else frozenset()

    rows = [
        {
            "peptide": ligand.peptide,
            "peptide_offset": ligand.window_start_offset,
            "peptide_length": len(ligand.peptide),
            "kind": pred.kind,
            "prediction_method_name": pred.predictor_name,
            "predictor_version": pred.predictor_version,
            "allele": pred.allele,
            "score": pred.score,
            "value": pred.value,
            "percentile_rank": pred.percentile_rank,
        }
        for ligand in assessment.ligands
        for pred in ligand.predictions
    ]
    if not rows:
        return ()
    frame = pd.DataFrame(rows)
    group_keys = [
        "peptide",
        "peptide_offset",
        "kind",
        "prediction_method_name",
        "predictor_version",
        "allele",
    ]
    flagged_keys: set[tuple[Any, ...]] = set()
    for kind, expr in filter_specs:
        subset = frame[frame["kind"] == kind]
        if subset.empty:
            continue
        filtered = apply_filter(subset, parse(expr), group_keys=group_keys)
        if not filtered.empty:
            flagged_keys.update(filtered[group_keys].itertuples(index=False, name=None))
    if not flagged_keys:
        return ()

    findings: list[NonTargetSelfFinding] = []
    for ligand in assessment.ligands:
        if intended_spans:
            if (ligand.window_start_offset, ligand.peptide) in intended_exact:
                continue
        elif ligand.overlaps_targetable:
            continue
        flagged_preds = tuple(
            pred
            for pred in ligand.predictions
            if (
                ligand.peptide,
                ligand.window_start_offset,
                pred.kind,
                pred.predictor_name,
                pred.predictor_version,
                pred.allele,
            )
            in flagged_keys
        )
        if not flagged_preds:
            continue
        match = ligand.self_reference_match
        non_cta = tuple(s for s in match.sources if s.gene_id not in cta_ids)
        cta = tuple(s for s in match.sources if s.gene_id in cta_ids)
        if not non_cta and not (match.occurs and not match.source_provenance_complete):
            continue
        overlaps_intended = (
            any(
                ligand.window_start_offset < end and start < ligand.window_end_offset
                for _, start, end in intended_spans
            )
            if intended_spans
            else ligand.overlaps_targetable
        )
        findings.append(
            NonTargetSelfFinding(
                peptide=ligand.peptide,
                start=ligand.window_start_offset,
                end=ligand.window_end_offset,
                overlaps_intended_ligand=overlaps_intended,
                crosses_construct_boundary=ligand.crosses_construct_boundary,
                predictions=flagged_preds,
                non_cta_sources=non_cta,
                cta_sources=cta,
                shared_with_cta=bool(non_cta and cta),
                source_provenance_complete=match.source_provenance_complete,
            )
        )
    return tuple(findings)


def load_cta_gene_ids(path: str | Path) -> frozenset[str]:
    """Load a pinned set of CTA gene IDs from a JSON list/object or newline-delimited text file."""
    text = Path(path).read_text(encoding="utf8").strip()
    if not text:
        return frozenset()
    if text[0] in "[{":
        parsed = json.loads(text)
        if isinstance(parsed, dict):
            raw_ids = parsed.get("gene_ids")
            if not isinstance(raw_ids, list):
                raise ValueError(f"CTA catalog JSON object {str(path)!r} must define a 'gene_ids' list")
        elif isinstance(parsed, list):
            raw_ids = parsed
        else:
            raise ValueError(f"Invalid CTA catalog JSON in {str(path)!r}")
        return frozenset(str(gid).strip() for gid in raw_ids if str(gid).strip())
    return frozenset(
        line.strip()
        for line in text.splitlines()
        if line.strip() and not line.strip().startswith("#")
    )


def comparison_entry_from_audit(
    audit: ConstructAudit,
    *,
    intended_ligands: Sequence[str | tuple[str, int, int]] = (),
    cta_gene_ids: Optional[Collection[str]] = None,
    filter_specs: Sequence[tuple[str, str]] = DEFAULT_STRONG_SELF_FILTERS,
    chemistry_basis: str = "",
    sequence_scope: str = "",
    rna_evidence: Optional[Mapping[str, Any]] = None,
) -> ConstructComparisonEntry:
    """Convert a :class:`ConstructAudit` into a :class:`ConstructComparisonEntry`."""
    construct = audit.construct
    overlays = target_ligand_cleavage_overlays(
        construct.sequence,
        audit.cleavage_profiles,
        intended_ligands=intended_ligands,
    )
    findings = non_target_self_findings(
        audit.mhc_assessment,
        intended_ligands=intended_ligands,
        cta_gene_ids=cta_gene_ids,
        filter_specs=filter_specs,
    )
    return ConstructComparisonEntry(
        name=construct.name,
        entry_kind="final_construct",
        sequence=construct.sequence,
        modality=construct.modality,
        mhc_status=audit.mhc_status,
        provider=construct.evidence.provider,
        vaccine_version=construct.evidence.vaccine_version,
        sequence_scope=sequence_scope,
        chemistry_basis=chemistry_basis,
        construct=construct,
        native_antigen=construct.native_antigen,
        reason_codes=audit.reason_codes,
        unassessed_processing_compartments=audit.unassessed_processing_compartments,
        cleavage_profiles=audit.cleavage_profiles,
        target_cleavage_overlays=overlays,
        non_target_self_findings=findings,
        near_self_assessment=audit.near_self_assessment,
        half_life_assessment=audit.half_life_assessment,
        rna_evidence=dict(rna_evidence or {}),
    )


def build_construct_comparison_report(
    audits: Sequence[ConstructAudit] = (),
    *,
    entries: Sequence[ConstructComparisonEntry] = (),
    title: str = "Construct sequence audit comparison",
    variant_id: str = "",
    intended_ligands: Sequence[str | tuple[str, int, int]] = (),
    cta_gene_ids: Optional[Collection[str]] = None,
    filter_specs: Sequence[tuple[str, str]] = DEFAULT_STRONG_SELF_FILTERS,
    strong_ligand_policy: str = DEFAULT_STRONG_SELF_POLICY,
    policy_source: str = "",
    alleles: Sequence[str] = (),
    excluded_alleles: Sequence[str] = (),
    typing_notes: str = "",
    unassessed_coverage: Optional[Mapping[str, Any]] = None,
    provenance: Optional[Mapping[str, Any]] = None,
) -> ConstructComparisonReport:
    """Build a structured :class:`ConstructComparisonReport` from audits and/or native entries."""
    combined_entries = list(entries)
    for audit in audits:
        if not isinstance(audit, ConstructAudit):
            raise ValueError("build_construct_comparison_report expects ConstructAudit instances")
        combined_entries.append(
            comparison_entry_from_audit(
                audit,
                intended_ligands=intended_ligands,
                cta_gene_ids=cta_gene_ids,
                filter_specs=filter_specs,
            )
        )
    ligand_labels = tuple(
        item if isinstance(item, str) else item[0] for item in intended_ligands
    )
    resolved_alleles = tuple(alleles)
    if not resolved_alleles:
        seen_alleles: list[str] = []
        for audit in audits:
            if audit.mhc_assessment is not None:
                for req in audit.mhc_assessment.prediction_requests:
                    if req.allele not in seen_alleles:
                        seen_alleles.append(req.allele)
        resolved_alleles = tuple(seen_alleles)
    return ConstructComparisonReport(
        title=title,
        entries=tuple(combined_entries),
        variant_id=variant_id,
        intended_ligands=ligand_labels,
        strong_ligand_policy=strong_ligand_policy,
        policy_source=policy_source,
        alleles=resolved_alleles,
        excluded_alleles=tuple(excluded_alleles),
        typing_notes=typing_notes,
        unassessed_coverage=dict(unassessed_coverage or {}),
        provenance=dict(provenance or {}),
    )


def render_construct_comparison_html(report: ConstructComparisonReport) -> str:
    """Render an escaped HTML comparison report for *report*."""
    if not isinstance(report, ConstructComparisonReport):
        raise ValueError("Expected a ConstructComparisonReport instance")
    from mhctools.pred import value_unit

    environment = jinja2.Environment(
        loader=jinja2.PackageLoader("vaxrank", "templates"),
        autoescape=jinja2.select_autoescape(("html", "xml")),
    )
    return environment.get_template("construct_comparison.html").render(
        report=report,
        value_unit=value_unit,
    )


def write_construct_comparison_report(
    report: ConstructComparisonReport,
    *,
    json_path,
    html_path=None,
) -> None:
    """Write a lossless native JSON comparison report and optional escaped HTML report."""
    if not isinstance(report, ConstructComparisonReport):
        raise ValueError("Expected a ConstructComparisonReport instance")
    entries: list[tuple[str | Path, str]] = [(json_path, to_native_json(report))]
    if html_path is not None:
        entries.append((html_path, render_construct_comparison_html(report)))
    publish_text_files(entries)


def write_construct_audits(
    audits,
    *,
    json_path,
    html_path=None,
    extra_outputs: Sequence[tuple[str | Path, str]] = (),
    intended_ligands: Sequence[str | tuple[str, int, int]] = (),
    cta_gene_ids: Optional[Collection[str]] = None,
    filter_specs: Sequence[tuple[str, str]] = DEFAULT_STRONG_SELF_FILTERS,
):
    """Write the full native graph and an escaped, source-aware review report."""
    audits = list(audits)
    if any(not isinstance(audit, ConstructAudit) for audit in audits):
        raise ValueError("Construct report requires ConstructAudit records")
    payload = to_native_json(audits)
    entries: list[tuple[str | Path, str]] = [(json_path, payload)]
    if html_path is not None:
        from mhctools.pred import value_unit

        target_overlays_by_idx = [
            target_ligand_cleavage_overlays(
                audit.construct.sequence,
                audit.cleavage_profiles,
                intended_ligands=intended_ligands,
            )
            if intended_ligands
            else ()
            for audit in audits
        ]
        self_findings_by_idx = [
            non_target_self_findings(
                audit.mhc_assessment,
                intended_ligands=intended_ligands,
                cta_gene_ids=cta_gene_ids,
                filter_specs=filter_specs,
            )
            for audit in audits
        ]
        environment = jinja2.Environment(
            loader=jinja2.PackageLoader("vaxrank", "templates"),
            autoescape=jinja2.select_autoescape(("html", "xml")),
        )
        rendered = environment.get_template("construct_audit.html").render(
            audits=audits,
            target_overlays_by_idx=target_overlays_by_idx,
            self_findings_by_idx=self_findings_by_idx,
            value_unit=value_unit,
        )
        entries.append((html_path, rendered))
    entries.extend(extra_outputs)
    publish_text_files(entries)
