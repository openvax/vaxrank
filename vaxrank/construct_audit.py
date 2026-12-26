# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Non-mutating assessment and lossless reporting of explicit constructs."""

from dataclasses import dataclass, field
import os
from pathlib import Path
import tempfile
from typing import Optional, Sequence

import jinja2
from serializable import DataclassSerializable

from .cleavage_profile import CleavageProfile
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
    WindowSafetyAssessment,
    assess_antigen_safety,
    assess_vaccine_antigen_window,
)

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


def write_construct_audits(
    audits,
    *,
    json_path,
    html_path=None,
    extra_outputs: Sequence[tuple[str | Path, str]] = (),
):
    """Write the full native graph and an escaped, source-aware review report."""
    audits = list(audits)
    if any(not isinstance(audit, ConstructAudit) for audit in audits):
        raise ValueError("Construct report requires ConstructAudit records")
    payload = to_native_json(audits)
    entries: list[tuple[str | Path, str]] = [(json_path, payload)]
    if html_path is not None:
        environment = jinja2.Environment(
            loader=jinja2.PackageLoader("vaxrank", "templates"),
            autoescape=jinja2.select_autoescape(("html", "xml")),
        )
        rendered = environment.get_template("construct_audit.html").render(audits=audits)
        entries.append((html_path, rendered))
    entries.extend(extra_outputs)
    publish_text_files(entries)
