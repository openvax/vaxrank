# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Policy-driven vaccine safety enforcement, window repair, and exclusion reports.

Implements the product-level safety layer for ``openvax/vaxrank#311`` on top of
Vaxrank's existing evidence primitives (:mod:`vaxrank.tissue_risk`,
:mod:`vaxrank.risk_ligand`, :mod:`vaxrank.near_self`,
:mod:`vaxrank.safety_assessment`, and :mod:`vaxrank.construct_audit`):

1. :class:`SafetyPolicyConfig` defines the single source of truth for
   ``off`` / ``audit`` / ``enforce`` modes, binding/presentation thresholds,
   Hamming/BLOSUM62 near-self distance rules, window shift/trim bounds, and
   final-construct rescanning.
2. :func:`evaluate_window_safety` screens every threshold-meeting emitted
   ligand (exact-self / non-target flanks and vital-organ near-self target
   ligands).
3. :func:`repair_antigen_window` performs deterministic shift-then-trim window
   repair, rescanning every alternative window in a single batched predictor
   call so newly created boundary ligands are always caught.
4. :func:`enforce_safety_on_antigen_candidates` preserves an immutable
   counterfactual baseline, keeps ``audit`` byte-identical to ``off``, and
   applies hard repairs/exclusions in ``enforce`` mode.
5. :func:`rescan_final_constructs` scans final peptide SLPs and translated
   mRNA/DNA ORFs (including linkers, junctions, signal peptides, MITD, and
   chemical/solubility edits) and fails closed in ``enforce`` mode if any
   unsafe ligand appears.
6. :func:`write_safety_exclusion_reports` writes separate counterfactual HTML,
   CSV, and JSON safety reports with breakdowns by action, reason, tissue,
   allele, and model.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Callable, Mapping, Sequence
from dataclasses import asdict, dataclass, field, replace
import csv
import json
import logging
import math
from pathlib import Path
from typing import Any, Optional

import jinja2
from serializable import DataclassSerializable
from topiary import TopiaryPredictor

from .amino_acids import STANDARD_AMINO_ACIDS
from .construct_audit import ConstructAudit, audit_construct_sequence
from .construct_sequence import (
    ConstructChemicalModification,
    ConstructEvidence,
    ConstructSequence,
)
from .essential_self_ligands import (
    DEFAULT_ESSENTIAL_TISSUE_TIERS,
    DEFAULT_MIN_ESSENTIAL_NTPM,
    DEFAULT_MIN_MS_OBSERVATIONS,
    DEFAULT_VALIDATED_LIGAND_LENGTHS,
    HITLIST_STATUS_CAPTURED,
    VALID_ESSENTIAL_TISSUE_TIERS,
    ValidatedEssentialSelfIndex,
    ValidatedEssentialSelfLigand,
    extend_validated_essential_self_index,
    extract_candidate_kmers,
    query_validated_essential_self_ligands,
    resolve_host_species,
    species_is_human,
)
from .identifiers import normalize_ensembl_gene_id
from .near_self import (
    BLOSUM62,
    DEFAULT_NEAR_SELF_COMPARATOR,
    NEAR_SELF_REASON_PREDICTION_COVERAGE,
    NEAR_SELF_REASON_QUERY_OUTSIDE_INDEX,
    NearSelfAssessment,
    NearSelfQuery,
    assess_near_self_queries,
)
from .reference_proteome import ReferenceProteome, self_reference_matches
from .risk_ligand import (
    PatientHLARiskLigandIndex,
    RISK_COMBINATION_INTERSECTION,
    RISK_COMBINATION_UNION,
    RiskLigandSelectionPolicy,
    RiskPercentileThreshold,
    build_targeted_risk_ligand_index,
    resolve_tissue_risk_protein_sequences,
)
from .safety_assessment import (
    ConstructBoundary,
    EmittedSafetyLigand,
    MHCRequest,
    SafetyAssessmentError,
    WindowSafetyAssessment,
    assess_vaccine_antigen_window,
    safety_assessment_from_prediction_frame,
)
from .tissue_risk import (
    DEFAULT_HPA_LEVELS,
    DEFAULT_HPA_RELIABILITIES,
    HPAReferenceProvenance,
    TissueRiskAssessment,
    derive_tissue_risk_proteins,
)
from .vaccine_antigen import VaccineAntigen


logger = logging.getLogger(__name__)

SAFETY_MODES = ("off", "avoid", "audit", "enforce")
SAFETY_CTA_SETS = ("screened", "unfiltered")

DOCUMENTED_SAFETY_ASSUMPTIONS: tuple[str, ...] = (
    "HPA IHC abundance is a proxy for tissue antigen supply, not direct evidence of MHC presentation.",
    "Predicted binding and presentation are model-dependent; the 1.0% rank cutoff is a policy threshold, not a biological boundary.",
    "Hamming and BLOSUM62 similarity is a conservative screening heuristic and cannot establish presence or absence of TCR cross-reactivity.",
    "CTA source exclusion is an antigen-policy decision; sequence sharing through a non-CTA vital-organ protein still triggers safety review.",
    "Only the resolved tissues, proteins, isoforms, patient alleles, peptide lengths, and predictor models in provenance are assessed.",
    "Negative or missing IHC evidence is not proof of absent expression in normal tissues.",
    "Final peptide edits and concatenated mRNA junctions can create new boundary ligands, requiring post-assembly ORF rescanning.",
    "Automated safety screening reduces predictable off-target risk but does not replace tumor-board review or experimental cross-reactivity testing.",
)


class SafetyEnforcementError(RuntimeError):
    """Raised when safety enforcement fails closed on unsafe constructs or missing coverage."""


def _normalize_conservative_pairs(
    pairs: Sequence[Any],
) -> tuple[tuple[str, str], ...]:
    normalized: set[tuple[str, str]] = set()
    for pair in pairs:
        if isinstance(pair, str):
            text = pair.strip().upper().replace("/", "").replace("-", "").replace(":", "")
            if len(text) != 2:
                raise ValueError(
                    f"Conservative residue pair {pair!r} must specify two canonical amino acids"
                )
            left, right = text[0], text[1]
        elif isinstance(pair, Sequence) and len(pair) == 2:
            left = str(pair[0]).strip().upper()
            right = str(pair[1]).strip().upper()
        else:
            raise ValueError(
                f"Conservative residue pair {pair!r} must be a 2-residue string or (aa1, aa2) pair"
            )
        if left not in STANDARD_AMINO_ACIDS or right not in STANDARD_AMINO_ACIDS:
            raise ValueError(
                f"Conservative residue pair ({left!r}, {right!r}) must use canonical amino acids"
            )
        if left == right:
            raise ValueError(
                f"Conservative residue pair ({left!r}, {right!r}) must contain two distinct residues"
            )
        a, b = (left, right) if left < right else (right, left)
        normalized.add((a, b))
    return tuple(sorted(normalized))


def is_conservative_substitution(
    left: str,
    right: str,
    *,
    min_blosum62_score: int = 2,
    additional_pairs: Sequence[tuple[str, str]] = (),
) -> bool:
    """Return True if substituting ``left`` and ``right`` is conservative.

    Default conservative threshold is ``BLOSUM62(left, right) >= 2`` (which
    classifies Leu/Ile as conservative, score ``+2``), extended symmetrically
    by any explicit ``additional_pairs``.
    """
    a = str(left).strip().upper()
    b = str(right).strip().upper()
    if a not in STANDARD_AMINO_ACIDS or b not in STANDARD_AMINO_ACIDS:
        raise ValueError(f"Expected canonical amino acids, got {left!r} and {right!r}")
    if a == b:
        return False
    key = (a, b) if a < b else (b, a)
    if additional_pairs and key in _normalize_conservative_pairs(additional_pairs):
        return True
    return BLOSUM62.score(a, b) >= int(min_blosum62_score)


@dataclass(frozen=True)
class SafetyPolicyConfig(DataclassSerializable):
    """Unified configuration for vaccine safety avoidance, auditing, and enforcement."""

    mode: str = "avoid"
    essential_tissue_tiers: tuple[str, ...] = DEFAULT_ESSENTIAL_TISSUE_TIERS
    min_essential_ntpm: float = DEFAULT_MIN_ESSENTIAL_NTPM
    min_ms_observations: int = DEFAULT_MIN_MS_OBSERVATIONS
    match_patient_alleles: bool = True
    min_target_score_fraction: float = 0.95
    hitlist_release_path: Optional[str] = None
    binding_percentile_max: float = 1.0
    presentation_percentile_max: float = 1.0
    model_combination: str = RISK_COMBINATION_UNION
    min_distance: int = 2
    conservative_min_distance: int = 3
    conservative_blosum62_min_score: int = 2
    additional_conservative_pairs: tuple[tuple[str, str], ...] = ()
    allow_shift: bool = True
    allow_trim: bool = True
    max_shift_aa: Optional[int] = None
    min_repaired_length_aa: int = 15
    preserve_required_safe_targets: bool = True
    rescan_final_construct: bool = True
    cta_set: str = "screened"
    additional_cta_gene_ids: tuple[str, ...] = ()
    force_negative_gene_ids: tuple[str, ...] = ()
    tissue_groups: Optional[tuple[str, ...]] = None
    additional_tissues: tuple[str, ...] = ()
    excluded_tissues: tuple[str, ...] = ()
    ihc_levels: tuple[str, ...] = DEFAULT_HPA_LEVELS
    ihc_reliabilities: tuple[str, ...] = DEFAULT_HPA_RELIABILITIES

    def __post_init__(self):
        raw_mode = self.mode
        if raw_mode is False:
            raw_mode = "off"
        elif raw_mode is True:
            raise ValueError(
                f"Unknown safety mode True; expected one of {SAFETY_MODES}"
            )
        mode = str(raw_mode).strip().lower()
        if mode not in SAFETY_MODES:
            raise ValueError(
                f"Unknown safety mode {self.mode!r}; expected one of {SAFETY_MODES}"
            )
        object.__setattr__(self, "mode", mode)

        tiers = tuple(dict.fromkeys(
            str(t).strip().lower() for t in self.essential_tissue_tiers if str(t).strip()
        ))
        unknown_tiers = set(tiers) - set(VALID_ESSENTIAL_TISSUE_TIERS)
        if not tiers or unknown_tiers:
            raise ValueError(
                f"essential_tissue_tiers must be a non-empty subset of {VALID_ESSENTIAL_TISSUE_TIERS}; "
                f"got {self.essential_tissue_tiers!r}"
            )
        object.__setattr__(self, "essential_tissue_tiers", tiers)

        if (
            isinstance(self.min_essential_ntpm, bool)
            or not math.isfinite(float(self.min_essential_ntpm))
            or float(self.min_essential_ntpm) < 0.0
        ):
            raise ValueError(
                f"min_essential_ntpm must be finite and >= 0; got {self.min_essential_ntpm!r}"
            )
        object.__setattr__(self, "min_essential_ntpm", float(self.min_essential_ntpm))

        if (
            isinstance(self.min_ms_observations, bool)
            or not isinstance(self.min_ms_observations, int)
            or self.min_ms_observations < 1
        ):
            raise ValueError(
                f"min_ms_observations must be a positive integer; got {self.min_ms_observations!r}"
            )
        if not isinstance(self.match_patient_alleles, bool):
            raise ValueError("match_patient_alleles must be a boolean")
        if (
            isinstance(self.min_target_score_fraction, bool)
            or not math.isfinite(float(self.min_target_score_fraction))
            or not (0.0 < float(self.min_target_score_fraction) <= 1.0)
        ):
            raise ValueError(
                "min_target_score_fraction must be finite and in (0, 1]; "
                f"got {self.min_target_score_fraction!r}"
            )
        object.__setattr__(
            self,
            "min_target_score_fraction",
            float(self.min_target_score_fraction),
        )
        if self.hitlist_release_path is not None:
            cleaned_path = str(self.hitlist_release_path).strip()
            object.__setattr__(self, "hitlist_release_path", cleaned_path or None)

        combo = str(self.model_combination).strip().lower()
        combo_aliases = {
            "any": RISK_COMBINATION_UNION,
            "union": RISK_COMBINATION_UNION,
            "all": RISK_COMBINATION_INTERSECTION,
            "intersection": RISK_COMBINATION_INTERSECTION,
        }
        if combo not in combo_aliases:
            raise ValueError(
                f"Unknown model_combination {self.model_combination!r}; "
                "expected 'union'/'any' or 'intersection'/'all'"
            )
        object.__setattr__(self, "model_combination", combo_aliases[combo])

        for field_name in ("binding_percentile_max", "presentation_percentile_max"):
            val = getattr(self, field_name)
            if isinstance(val, bool) or not math.isfinite(float(val)) or not (0.0 < float(val) <= 100.0):
                raise ValueError(f"{field_name} must be finite and in (0, 100]; got {val!r}")
            object.__setattr__(self, field_name, float(val))

        if isinstance(self.min_distance, bool) or not isinstance(self.min_distance, int) or self.min_distance < 1:
            raise ValueError("min_distance must be an integer >= 1")
        if (
            isinstance(self.conservative_min_distance, bool)
            or not isinstance(self.conservative_min_distance, int)
            or self.conservative_min_distance < self.min_distance
        ):
            raise ValueError("conservative_min_distance must be an integer >= min_distance")
        if isinstance(self.conservative_blosum62_min_score, bool) or not isinstance(
            self.conservative_blosum62_min_score, int
        ):
            raise ValueError("conservative_blosum62_min_score must be an integer")
        object.__setattr__(
            self,
            "additional_conservative_pairs",
            _normalize_conservative_pairs(self.additional_conservative_pairs),
        )

        if self.max_shift_aa is not None:
            if (
                isinstance(self.max_shift_aa, bool)
                or not isinstance(self.max_shift_aa, int)
                or self.max_shift_aa < 0
            ):
                raise ValueError("max_shift_aa must be None or a non-negative integer")
        if (
            isinstance(self.min_repaired_length_aa, bool)
            or not isinstance(self.min_repaired_length_aa, int)
            or self.min_repaired_length_aa < 1
        ):
            raise ValueError("min_repaired_length_aa must be a positive integer")

        cta_set = str(self.cta_set).strip().lower()
        if cta_set not in SAFETY_CTA_SETS:
            raise ValueError(
                f"Unknown cta_set {self.cta_set!r}; expected one of {SAFETY_CTA_SETS}"
            )
        object.__setattr__(self, "cta_set", cta_set)

        object.__setattr__(
            self,
            "additional_cta_gene_ids",
            tuple(sorted({normalize_ensembl_gene_id(g) for g in self.additional_cta_gene_ids if str(g).strip()})),
        )
        object.__setattr__(
            self,
            "force_negative_gene_ids",
            tuple(sorted({normalize_ensembl_gene_id(g) for g in self.force_negative_gene_ids if str(g).strip()})),
        )
        if self.tissue_groups is not None:
            groups = tuple(sorted({str(g).strip() for g in self.tissue_groups if str(g).strip()}))
            object.__setattr__(self, "tissue_groups", groups or None)
        object.__setattr__(
            self,
            "additional_tissues",
            tuple(sorted({str(t).strip() for t in self.additional_tissues if str(t).strip()})),
        )
        object.__setattr__(
            self,
            "excluded_tissues",
            tuple(sorted({str(t).strip() for t in self.excluded_tissues if str(t).strip()})),
        )
        object.__setattr__(
            self,
            "ihc_levels",
            tuple(sorted({str(lv).strip() for lv in self.ihc_levels if str(lv).strip()})),
        )
        object.__setattr__(
            self,
            "ihc_reliabilities",
            tuple(sorted({str(r).strip() for r in self.ihc_reliabilities if str(r).strip()})),
        )

    @property
    def is_active(self) -> bool:
        return self.mode != "off"

    @property
    def uses_predicted_near_self(self) -> bool:
        return self.mode in ("audit", "enforce")

    @property
    def risk_search_radius(self) -> int:
        return max(0, self.min_distance - 1, self.conservative_min_distance - 1)

    def threshold_by_kind(self) -> dict[str, float]:
        return {
            "pMHC_affinity": self.binding_percentile_max,
            "pMHC_presentation": self.presentation_percentile_max,
        }

    def validated_self_query_kwargs(self) -> dict[str, Any]:
        """Return keyword arguments forwarded to :func:`query_validated_essential_self_ligands`."""
        return {
            "match_patient_alleles": self.match_patient_alleles,
            "min_ms_observations": self.min_ms_observations,
            "hitlist_path": self.hitlist_release_path,
            "min_essential_ntpm": self.min_essential_ntpm,
            "tissue_tiers": self.essential_tissue_tiers,
            "tissue_groups": self.tissue_groups,
            "additional_tissues": self.additional_tissues,
            "excluded_tissues": self.excluded_tissues,
        }

    def selection_policy(
        self,
        kinds: Optional[Sequence[str]] = None,
    ) -> RiskLigandSelectionPolicy:
        """Build the matching :class:`RiskLigandSelectionPolicy`.

        When ``kinds`` is supplied (for example ``('pMHC_affinity',)`` for an
        affinity-only predictor), only the matching configured threshold kinds
        are required for coverage accounting.
        """
        all_thresholds = {
            "pMHC_affinity": RiskPercentileThreshold("pMHC_affinity", self.binding_percentile_max),
            "pMHC_presentation": RiskPercentileThreshold(
                "pMHC_presentation", self.presentation_percentile_max
            ),
        }
        if kinds is None:
            selected = tuple(all_thresholds.values())
        else:
            ordered = [k for k in ("pMHC_affinity", "pMHC_presentation") if k in set(kinds)]
            if not ordered:
                raise ValueError(
                    f"No supported MHC safety threshold kinds in {tuple(kinds)!r}; "
                    f"expected subset of {tuple(all_thresholds)}"
                )
            selected = tuple(all_thresholds[k] for k in ordered)
        return RiskLigandSelectionPolicy(
            thresholds=selected,
            combination=self.model_combination,
        )

    @classmethod
    def resolve(
        cls,
        value: Optional["SafetyPolicyConfig | Mapping[str, Any]"],
    ) -> "SafetyPolicyConfig":
        """Normalize ``None``, a mapping, or an existing :class:`SafetyPolicyConfig`."""
        if value is None:
            return cls()
        if isinstance(value, cls):
            return value
        if not isinstance(value, Mapping):
            raise TypeError(f"Expected SafetyPolicyConfig or mapping, got {type(value).__name__}")
        valid_fields = set(cls.__dataclass_fields__)
        unknown = set(value) - valid_fields
        if unknown:
            raise ValueError(f"Unknown safety policy fields: {sorted(unknown)}")
        tuple_fields = frozenset({
            "essential_tissue_tiers",
            "additional_cta_gene_ids",
            "force_negative_gene_ids",
            "tissue_groups",
            "additional_tissues",
            "excluded_tissues",
            "ihc_levels",
            "ihc_reliabilities",
            "additional_conservative_pairs",
        })
        nullable_fields = frozenset({"max_shift_aa", "tissue_groups", "hitlist_release_path"})
        kwargs: dict[str, Any] = {}
        for k, v in value.items():
            if v is None and k not in nullable_fields:
                continue
            kwargs[k] = tuple(v) if (k in tuple_fields and isinstance(v, list)) else v
        return cls(**kwargs)


@dataclass(frozen=True)
class ConservativeSubstitutionDetail(DataclassSerializable):
    position: int
    target_residue: str
    risk_residue: str
    blosum62_score: int
    conservative: bool


@dataclass(frozen=True)
class SafetyLigandFinding(DataclassSerializable):
    """One threshold-meeting emitted ligand that violates the safety policy."""

    peptide: str
    allele: str
    window_start_offset: int
    window_end_offset: int
    overlaps_targetable: bool
    violation_code: str
    triggering_kinds: tuple[str, ...]
    predictor_identities: tuple[str, ...]
    best_percentile_rank: Optional[float] = None
    exact_self_gene_ids: tuple[str, ...] = ()
    exact_self_gene_names: tuple[str, ...] = ()
    nearest_risk_peptide: str = ""
    nearest_risk_distance: Optional[int] = None
    substitutions: tuple[ConservativeSubstitutionDetail, ...] = ()
    risk_gene_ids: tuple[str, ...] = ()
    risk_gene_names: tuple[str, ...] = ()
    risk_tissue_groups: tuple[str, ...] = ()
    risk_hpa_tissues: tuple[str, ...] = ()
    crossed_boundaries: tuple[int, ...] = ()


@dataclass(frozen=True)
class WindowSafetyDecision(DataclassSerializable):
    """Policy verdict on one concrete antigen or construct window."""

    window_start: int
    window_end: int
    sequence: str
    safe: bool
    reason_codes: tuple[str, ...]
    safe_target_peptides: tuple[str, ...]
    unsafe_target_findings: tuple[SafetyLigandFinding, ...]
    unsafe_non_target_findings: tuple[SafetyLigandFinding, ...]
    hard_coverage_gaps: tuple[str, ...] = ()
    advisory_coverage_notes: tuple[str, ...] = ()

    @property
    def all_findings(self) -> tuple[SafetyLigandFinding, ...]:
        return self.unsafe_non_target_findings + self.unsafe_target_findings


@dataclass(frozen=True)
class RepairAlternativeRecord(DataclassSerializable):
    """One shift or trim alternative inspected during window repair."""

    action: str
    window_start: int
    window_end: int
    sequence: str
    target_score: float
    safe: bool
    preserves_required_targets: bool
    reason_codes: tuple[str, ...]


@dataclass(frozen=True)
class WindowRepairOutcome(DataclassSerializable):
    """Counterfactual record comparing baseline and post-safety window."""

    candidate_id: str
    gene_name: str
    action: str  # kept | shifted | trimmed | excluded
    baseline_start: int
    baseline_end: int
    baseline_sequence: str
    baseline_target_score: float
    final_start: Optional[int]
    final_end: Optional[int]
    final_sequence: Optional[str]
    final_target_score: Optional[float]
    baseline_decision: WindowSafetyDecision
    final_decision: Optional[WindowSafetyDecision]
    preserved_safe_targets: tuple[str, ...]
    removed_unsafe_ligands: tuple[str, ...]
    reason_codes: tuple[str, ...]
    alternatives_evaluated: tuple[RepairAlternativeRecord, ...] = ()


@dataclass(frozen=True)
class FinalConstructSafetyScan(DataclassSerializable):
    """Post-assembly safety scan of a final peptide SLP or translated mRNA ORF."""

    construct_id: str
    modality: str
    sequence: str
    safe: bool
    audit_status: str
    reason_codes: tuple[str, ...]
    findings: tuple[SafetyLigandFinding, ...]
    boundary_findings: tuple[SafetyLigandFinding, ...] = ()


@dataclass(frozen=True)
class SafetyEnforcementResult(DataclassSerializable):
    """Complete immutable safety enforcement output and counterfactual audit."""

    mode: str
    policy: SafetyPolicyConfig
    outcomes: tuple[WindowRepairOutcome, ...] = ()
    excluded_candidate_ids: tuple[str, ...] = ()
    final_construct_scans: tuple[FinalConstructSafetyScan, ...] = ()
    summary_by_action: dict[str, int] = field(default_factory=dict)
    summary_by_reason: dict[str, int] = field(default_factory=dict)
    summary_by_tissue_group: dict[str, int] = field(default_factory=dict)
    summary_by_allele: dict[str, int] = field(default_factory=dict)
    summary_by_model: dict[str, int] = field(default_factory=dict)
    provenance: dict[str, Any] = field(default_factory=dict)
    assumptions: tuple[str, ...] = DOCUMENTED_SAFETY_ASSUMPTIONS

    def to_report_dict(self) -> dict[str, Any]:
        return json.loads(json.dumps(asdict(self)))


def _threshold_meeting_alleles(
    ligand: EmittedSafetyLigand,
    policy: SafetyPolicyConfig,
) -> dict[str, tuple[tuple[str, ...], tuple[str, ...], Optional[float]]]:
    """Return per-allele (triggering_kinds, predictor_ids, best_rank) meeting policy."""
    thresholds = policy.threshold_by_kind()
    required_kinds = set(thresholds)
    by_allele: dict[str, list[Any]] = {}
    for pred in ligand.predictions:
        if pred.kind in thresholds:
            by_allele.setdefault(pred.allele, []).append(pred)

    meeting: dict[str, tuple[tuple[str, ...], tuple[str, ...], Optional[float]]] = {}
    for allele, preds in sorted(by_allele.items()):
        passing_preds = [
            pred for pred in preds
            if pred.percentile_rank is not None
            and pred.percentile_rank <= thresholds[pred.kind]
        ]
        passing_kinds = {pred.kind for pred in passing_preds}
        matched = (
            bool(passing_kinds)
            if policy.model_combination == RISK_COMBINATION_UNION
            else required_kinds <= passing_kinds
        )
        if not matched:
            continue
        best_rank = min(
            (pred.percentile_rank for pred in passing_preds if pred.percentile_rank is not None),
            default=None,
        )
        pred_ids = tuple(sorted({
            f"{pred.kind}|{pred.predictor_name}|{pred.predictor_version}"
            for pred in passing_preds
        }))
        meeting[allele] = (tuple(sorted(passing_kinds)), pred_ids, best_rank)
    return meeting


def evaluate_window_safety(
    window_assessment: WindowSafetyAssessment,
    *,
    risk_index: Optional[PatientHLARiskLigandIndex] = None,
    policy: Optional[SafetyPolicyConfig | Mapping[str, Any]] = None,
    require_complete_coverage: Optional[bool] = None,
) -> WindowSafetyDecision:
    """Evaluate a complete :class:`WindowSafetyAssessment` against ``policy``.

    Screens every threshold-meeting emitted ligand (not just the top-ranked
    epitope):

    - Non-target or exact-self ligands meeting the binding/presentation
      percentile cutoff fail immediately.
    - Target ligands failing the Hamming/BLOSUM62 near-self distance gate
      against ``risk_index`` fail with full gene/tissue/substitution evidence.
    """
    resolved = SafetyPolicyConfig.resolve(
        policy if policy is not None else SafetyPolicyConfig(mode="enforce")
    )
    enforce_coverage = (
        resolved.mode == "enforce"
        if require_complete_coverage is None
        else bool(require_complete_coverage)
    )

    unsafe_non_target: list[SafetyLigandFinding] = []
    unsafe_target: list[SafetyLigandFinding] = []
    hard_gaps: list[str] = []
    advisory_notes: list[str] = []
    reason_codes: list[str] = []

    if window_assessment.prediction_requests and window_assessment.prediction_coverage_gaps:
        hard_gaps.extend(window_assessment.prediction_coverage_reason_codes)

    target_entries: list[
        tuple[EmittedSafetyLigand, str, tuple[str, ...], tuple[str, ...], Optional[float]]
    ] = []
    for ligand in window_assessment.ligands:
        allele_hits = _threshold_meeting_alleles(ligand, resolved)
        if not allele_hits:
            continue
        is_exact_self = bool(ligand.occurs_in_self_reference)
        exact_gene_ids = tuple(sorted({
            src.gene_id for src in ligand.self_reference_match.sources if src.gene_id
        }))
        exact_gene_names = tuple(sorted({
            src.gene_name for src in ligand.self_reference_match.sources if src.gene_name
        }))
        crossed = tuple(b.offset for b in ligand.crossed_construct_boundaries)

        if not ligand.overlaps_targetable or is_exact_self:
            vcode = (
                "exact_self_ligand"
                if is_exact_self
                else "non_target_flank_or_junction_ligand"
            )
            for allele, (kinds, pred_ids, best_rank) in allele_hits.items():
                unsafe_non_target.append(SafetyLigandFinding(
                    peptide=ligand.peptide,
                    allele=allele,
                    window_start_offset=ligand.window_start_offset,
                    window_end_offset=ligand.window_end_offset,
                    overlaps_targetable=ligand.overlaps_targetable,
                    violation_code=vcode,
                    triggering_kinds=kinds,
                    predictor_identities=pred_ids,
                    best_percentile_rank=best_rank,
                    exact_self_gene_ids=exact_gene_ids,
                    exact_self_gene_names=exact_gene_names,
                    crossed_boundaries=crossed,
                ))
            continue

        for allele, (kinds, pred_ids, best_rank) in allele_hits.items():
            target_entries.append((ligand, allele, kinds, pred_ids, best_rank))

    failed_target_keys: set[tuple[str, str]] = set()
    if target_entries and risk_index is not None:
        queries = tuple(
            NearSelfQuery(peptide=lig.peptide, allele=allele)
            for lig, allele, _, _, _ in target_entries
        )
        assessments: tuple[NearSelfAssessment, ...] = assess_near_self_queries(
            queries,
            risk_index,
            comparator=DEFAULT_NEAR_SELF_COMPARATOR,
        )
        for (ligand, allele, kinds, pred_ids, best_rank), ns in zip(target_entries, assessments):
            for reason in ns.reason_codes:
                if reason in (
                    NEAR_SELF_REASON_QUERY_OUTSIDE_INDEX,
                    NEAR_SELF_REASON_PREDICTION_COVERAGE,
                ):
                    hard_gaps.append(f"{reason}:{allele}:{len(ligand.peptide)}")
                elif reason == "risk_protein_resolution_gap":
                    advisory_notes.append(reason)
            d = ns.nearest_distance
            if d is None:
                continue
            violating_hits = []
            vcode = ""
            if d < resolved.min_distance:
                vcode = f"near_self_distance_{d}"
                violating_hits = list(ns.nearest_hits)
            elif d < resolved.conservative_min_distance:
                for hit in ns.nearest_hits:
                    has_conservative = any(
                        is_conservative_substitution(
                            sub.target_residue,
                            sub.risk_residue,
                            min_blosum62_score=resolved.conservative_blosum62_min_score,
                            additional_pairs=resolved.additional_conservative_pairs,
                        )
                        for sub in hit.substitutions
                    )
                    if has_conservative:
                        violating_hits.append(hit)
                if violating_hits:
                    vcode = f"near_self_conservative_distance_{d}"
            if violating_hits:
                failed_target_keys.add((ligand.peptide, allele))
                crossed = tuple(b.offset for b in ligand.crossed_construct_boundaries)
                for hit in violating_hits:
                    sub_details = tuple(
                        ConservativeSubstitutionDetail(
                            position=sub.position,
                            target_residue=sub.target_residue,
                            risk_residue=sub.risk_residue,
                            blosum62_score=sub.matrix_score,
                            conservative=is_conservative_substitution(
                                sub.target_residue,
                                sub.risk_residue,
                                min_blosum62_score=resolved.conservative_blosum62_min_score,
                                additional_pairs=resolved.additional_conservative_pairs,
                            ),
                        )
                        for sub in hit.substitutions
                    )
                    risk_gene_ids = tuple(sorted({s.gene_id for s in hit.risk_ligand.sources}))
                    risk_gene_names = tuple(sorted({s.gene_name for s in hit.risk_ligand.sources if s.gene_name}))
                    tissue_groups = tuple(sorted({
                        ev.tissue_group for s in hit.risk_ligand.sources for ev in s.tissue_evidence
                    }))
                    hpa_tissues = tuple(sorted({
                        ev.hpa_tissue for s in hit.risk_ligand.sources for ev in s.tissue_evidence
                    }))
                    unsafe_target.append(SafetyLigandFinding(
                        peptide=ligand.peptide,
                        allele=allele,
                        window_start_offset=ligand.window_start_offset,
                        window_end_offset=ligand.window_end_offset,
                        overlaps_targetable=True,
                        violation_code=vcode,
                        triggering_kinds=kinds,
                        predictor_identities=pred_ids,
                        best_percentile_rank=best_rank,
                        nearest_risk_peptide=hit.risk_ligand.peptide,
                        nearest_risk_distance=hit.hamming_distance,
                        substitutions=sub_details,
                        risk_gene_ids=risk_gene_ids,
                        risk_gene_names=risk_gene_names,
                        risk_tissue_groups=tissue_groups,
                        risk_hpa_tissues=hpa_tissues,
                        crossed_boundaries=crossed,
                    ))

    safe_targets = tuple(sorted({
        lig.peptide
        for lig, allele, _, _, _ in target_entries
        if (lig.peptide, allele) not in failed_target_keys
    }))

    for finding in unsafe_non_target + unsafe_target:
        reason_codes.append(finding.violation_code)
    if enforce_coverage and hard_gaps:
        reason_codes.append("incomplete_safety_coverage")

    dedup_reasons = tuple(sorted(set(reason_codes)))
    dedup_hard_gaps = tuple(sorted(set(hard_gaps)))
    dedup_advisory = tuple(sorted(set(advisory_notes)))
    safe = (
        not unsafe_non_target
        and not unsafe_target
        and not (enforce_coverage and dedup_hard_gaps)
    )
    return WindowSafetyDecision(
        window_start=window_assessment.window_start_offset,
        window_end=window_assessment.window_end_offset,
        sequence=window_assessment.window_sequence,
        safe=safe,
        reason_codes=dedup_reasons,
        safe_target_peptides=safe_targets,
        unsafe_target_findings=tuple(unsafe_target),
        unsafe_non_target_findings=tuple(unsafe_non_target),
        hard_coverage_gaps=dedup_hard_gaps,
        advisory_coverage_notes=dedup_advisory,
    )


def _default_window_target_score(
    window_assessment: WindowSafetyAssessment,
    decision: WindowSafetyDecision,
) -> float:
    """Fallback target score summing best finite score across safe target peptides."""
    safe_set = set(decision.safe_target_peptides)
    if not safe_set:
        return 0.0
    best_by_key: dict[tuple[str, str], float] = {}
    for lig in window_assessment.ligands:
        if not lig.overlaps_targetable or lig.peptide not in safe_set:
            continue
        for pred in lig.predictions:
            if pred.score is not None and math.isfinite(pred.score):
                key = (lig.peptide, pred.allele)
                best_by_key[key] = max(best_by_key.get(key, 0.0), float(pred.score))
            elif pred.percentile_rank is not None and math.isfinite(pred.percentile_rank):
                key = (lig.peptide, pred.allele)
                inv_rank = 1.0 / (float(pred.percentile_rank) + 0.01)
                best_by_key[key] = max(best_by_key.get(key, 0.0), inv_rank)
    return sum(best_by_key.values())


def enumerate_repair_window_spans(
    antigen: VaccineAntigen,
    *,
    baseline_start: int,
    baseline_end: int,
    policy: SafetyPolicyConfig,
) -> tuple[list[tuple[int, int]], list[tuple[int, int]]]:
    """Enumerate allowed ``(shift_spans, trim_spans)`` covering targetable residues."""
    seq_len = len(antigen.amino_acids)
    base_len = baseline_end - baseline_start
    shift_spans: list[tuple[int, int]] = []
    trim_spans: list[tuple[int, int]] = []

    if policy.allow_shift:
        for start in range(0, seq_len - base_len + 1):
            end = start + base_len
            if start == baseline_start and end == baseline_end:
                continue
            if policy.max_shift_aa is not None and abs(start - baseline_start) > policy.max_shift_aa:
                continue
            if antigen.interval_is_targetable(start, end):
                shift_spans.append((start, end))

    if policy.allow_trim:
        min_len = min(base_len, policy.min_repaired_length_aa)
        for length in range(base_len - 1, min_len - 1, -1):
            for start in range(0, seq_len - length + 1):
                end = start + length
                if policy.max_shift_aa is not None and abs(start - baseline_start) > policy.max_shift_aa:
                    continue
                if antigen.interval_is_targetable(start, end):
                    trim_spans.append((start, end))

    return shift_spans, trim_spans


def repair_antigen_window(
    antigen: VaccineAntigen,
    *,
    baseline_start: int,
    baseline_end: int,
    mhc_predictor,
    genome=None,
    host_reference=None,
    reference_proteome: Optional[ReferenceProteome] = None,
    risk_index: Optional[PatientHLARiskLigandIndex] = None,
    policy: Optional[SafetyPolicyConfig | Mapping[str, Any]] = None,
    required_target_peptides: Sequence[str] = (),
    target_scorer: Optional[Callable[[WindowSafetyAssessment, WindowSafetyDecision], float]] = None,
    prediction_requests: tuple[MHCRequest, ...] = (),
    candidate_id: Optional[str] = None,
) -> WindowRepairOutcome:
    """Assess a baseline window and deterministically shift, trim, or exclude it.

    Rescans every shift and trim alternative in a single batched predictor call
    with exact cut boundaries so newly created boundary ligands are always
    caught. Fixed-length safe shifts are strictly preferred over trimming.
    """
    resolved = SafetyPolicyConfig.resolve(
        policy if policy is not None else SafetyPolicyConfig(mode="enforce")
    )
    scorer = target_scorer or _default_window_target_score
    cid = candidate_id or antigen.source_identifier or antigen.gene_name or "candidate"
    gene_name = antigen.gene_name or antigen.source_identifier or ""

    baseline_assessment = assess_vaccine_antigen_window(
        mhc_predictor,
        antigen,
        genome=genome,
        host_reference=host_reference,
        reference_proteome=reference_proteome,
        window_start=baseline_start,
        window_end=baseline_end,
        prediction_requests=prediction_requests,
    )
    baseline_decision = evaluate_window_safety(
        baseline_assessment,
        risk_index=risk_index,
        policy=resolved,
    )
    baseline_score = float(scorer(baseline_assessment, baseline_decision))
    required_set = set(required_target_peptides)

    if baseline_decision.safe:
        return WindowRepairOutcome(
            candidate_id=cid,
            gene_name=gene_name,
            action="kept",
            baseline_start=baseline_start,
            baseline_end=baseline_end,
            baseline_sequence=baseline_decision.sequence,
            baseline_target_score=baseline_score,
            final_start=baseline_start,
            final_end=baseline_end,
            final_sequence=baseline_decision.sequence,
            final_target_score=baseline_score,
            baseline_decision=baseline_decision,
            final_decision=baseline_decision,
            preserved_safe_targets=baseline_decision.safe_target_peptides,
            removed_unsafe_ligands=(),
            reason_codes=(),
            alternatives_evaluated=(),
        )

    shift_spans, trim_spans = enumerate_repair_window_spans(
        antigen,
        baseline_start=baseline_start,
        baseline_end=baseline_end,
        policy=resolved,
    )
    all_spans = [("shifted", s, e) for s, e in shift_spans] + [
        ("trimmed", s, e) for s, e in trim_spans
    ]
    if not all_spans:
        removed = tuple(sorted({f.peptide for f in baseline_decision.all_findings}))
        return WindowRepairOutcome(
            candidate_id=cid,
            gene_name=gene_name,
            action="excluded",
            baseline_start=baseline_start,
            baseline_end=baseline_end,
            baseline_sequence=baseline_decision.sequence,
            baseline_target_score=baseline_score,
            final_start=None,
            final_end=None,
            final_sequence=None,
            final_target_score=None,
            baseline_decision=baseline_decision,
            final_decision=None,
            preserved_safe_targets=(),
            removed_unsafe_ligands=removed,
            reason_codes=tuple(sorted(set(baseline_decision.reason_codes) | {"no_safe_repair_window"})),
            alternatives_evaluated=(),
        )

    # Batch-predict all candidate repair windows in one predictor call with
    # exact window boundaries so flank-aware models see true cut termini.
    named_windows = {
        f"repair_{idx}_{start}_{end}": antigen.amino_acids[start:end]
        for idx, (_act, start, end) in enumerate(all_spans)
    }
    predictor = (
        mhc_predictor
        if isinstance(mhc_predictor, TopiaryPredictor)
        else TopiaryPredictor(models=[mhc_predictor])
    )
    try:
        batch_df = predictor.predict_from_named_sequences(named_windows)
    except Exception as error:
        raise SafetyEnforcementError(
            f"MHC prediction failed during safety window repair for {cid!r}: {error}"
        ) from error

    grouped_frames: dict[str, Any] = {}
    all_peptides: list[str] = []
    if batch_df is not None and not batch_df.empty:
        all_peptides = list(dict.fromkeys(batch_df["peptide"]))
        for name, grp in batch_df.groupby("source_sequence_name", sort=False):
            grouped_frames[str(name)] = grp

    matches = None
    if genome is not None or host_reference is not None:
        matches = (
            host_reference.matches(tuple(all_peptides), antigen)
            if host_reference is not None
            else self_reference_matches(tuple(all_peptides), antigen, genome)
        )
    genome_release = (
        str(host_reference.proteome.reference.annotation_version or "")
        if host_reference is not None
        else str(getattr(genome, "release", "") or "")
    )

    evaluated_records: list[RepairAlternativeRecord] = []
    safe_shifts: list[tuple[tuple, str, int, int, float, WindowSafetyDecision]] = []
    safe_trims: list[tuple[tuple, str, int, int, float, WindowSafetyDecision]] = []
    base_len = baseline_end - baseline_start

    for idx, (act, start, end) in enumerate(all_spans):
        win_key = f"repair_{idx}_{start}_{end}"
        win_df = grouped_frames.get(win_key)
        assessment = safety_assessment_from_prediction_frame(
            win_df,
            antigen=antigen,
            reference_proteome=reference_proteome,
            self_reference_results=matches,
            window_start=start,
            window_end=end,
            genome_release=genome_release,
            expected_source_name=win_key,
            prediction_requests=prediction_requests,
        )
        decision = evaluate_window_safety(
            assessment,
            risk_index=risk_index,
            policy=resolved,
        )
        score = float(scorer(assessment, decision))
        has_safe_target = bool(decision.safe_target_peptides)
        preserves_req = (
            required_set <= set(decision.safe_target_peptides)
            if resolved.preserve_required_safe_targets
            else True
        )
        alt_reasons = list(decision.reason_codes)
        if not has_safe_target:
            alt_reasons.append("no_safe_target_epitope_retained")
        if not preserves_req:
            alt_reasons.append("required_safe_target_lost")
        evaluated_records.append(RepairAlternativeRecord(
            action=act,
            window_start=start,
            window_end=end,
            sequence=decision.sequence,
            target_score=score,
            safe=decision.safe and has_safe_target and preserves_req,
            preserves_required_targets=preserves_req,
            reason_codes=tuple(sorted(set(alt_reasons))),
        ))
        if decision.safe and has_safe_target and preserves_req:
            length_delta = abs(base_len - (end - start))
            shift_dist = abs(start - baseline_start)
            sort_key = (-score, length_delta, shift_dist, start, end, decision.sequence)
            bucket = safe_shifts if act == "shifted" else safe_trims
            bucket.append((sort_key, act, start, end, score, decision))

    chosen_bucket = safe_shifts if safe_shifts else safe_trims
    baseline_unsafe = {f.peptide for f in baseline_decision.all_findings}
    if chosen_bucket:
        chosen_bucket.sort(key=lambda item: item[0])
        _, chosen_action, fin_start, fin_end, fin_score, fin_decision = chosen_bucket[0]
        return WindowRepairOutcome(
            candidate_id=cid,
            gene_name=gene_name,
            action=chosen_action,
            baseline_start=baseline_start,
            baseline_end=baseline_end,
            baseline_sequence=baseline_decision.sequence,
            baseline_target_score=baseline_score,
            final_start=fin_start,
            final_end=fin_end,
            final_sequence=fin_decision.sequence,
            final_target_score=fin_score,
            baseline_decision=baseline_decision,
            final_decision=fin_decision,
            preserved_safe_targets=fin_decision.safe_target_peptides,
            removed_unsafe_ligands=tuple(sorted(baseline_unsafe)),
            reason_codes=baseline_decision.reason_codes,
            alternatives_evaluated=tuple(evaluated_records),
        )

    return WindowRepairOutcome(
        candidate_id=cid,
        gene_name=gene_name,
        action="excluded",
        baseline_start=baseline_start,
        baseline_end=baseline_end,
        baseline_sequence=baseline_decision.sequence,
        baseline_target_score=baseline_score,
        final_start=None,
        final_end=None,
        final_sequence=None,
        final_target_score=None,
        baseline_decision=baseline_decision,
        final_decision=None,
        preserved_safe_targets=(),
        removed_unsafe_ligands=tuple(sorted(baseline_unsafe)),
        reason_codes=tuple(sorted(set(baseline_decision.reason_codes) | {"no_safe_repair_window"})),
        alternatives_evaluated=tuple(evaluated_records),
    )


def summarize_enforcement_result(
    mode: str,
    policy: SafetyPolicyConfig,
    outcomes: Sequence[WindowRepairOutcome],
    final_scans: Sequence[FinalConstructSafetyScan] = (),
    provenance: Optional[dict[str, Any]] = None,
) -> SafetyEnforcementResult:
    """Aggregate window-repair outcomes and final-construct scans into a summary."""
    by_action: Counter[str] = Counter()
    by_reason: Counter[str] = Counter()
    by_tissue_group: Counter[str] = Counter()
    by_allele: Counter[str] = Counter()
    by_model: Counter[str] = Counter()

    excluded_ids: list[str] = []
    for outcome in outcomes:
        by_action[outcome.action] += 1
        if outcome.action == "excluded":
            excluded_ids.append(outcome.candidate_id)
        for reason in outcome.reason_codes:
            by_reason[reason] += 1
        for finding in outcome.baseline_decision.all_findings:
            by_allele[finding.allele] += 1
            for tg in finding.risk_tissue_groups:
                by_tissue_group[tg] += 1
            for model_id in finding.predictor_identities:
                by_model[model_id] += 1

    for scan in final_scans:
        if not scan.safe:
            for reason in scan.reason_codes:
                by_reason[f"final_construct:{reason}"] += 1
        for finding in scan.findings:
            by_allele[finding.allele] += 1
            for tg in finding.risk_tissue_groups:
                by_tissue_group[tg] += 1
            for model_id in finding.predictor_identities:
                by_model[model_id] += 1

    return SafetyEnforcementResult(
        mode=mode,
        policy=policy,
        outcomes=tuple(outcomes),
        excluded_candidate_ids=tuple(excluded_ids),
        final_construct_scans=tuple(final_scans),
        summary_by_action=dict(sorted(by_action.items())),
        summary_by_reason=dict(sorted(by_reason.items())),
        summary_by_tissue_group=dict(sorted(by_tissue_group.items())),
        summary_by_allele=dict(sorted(by_allele.items())),
        summary_by_model=dict(sorted(by_model.items())),
        provenance=dict(provenance or {}),
    )


def enforce_safety_on_antigen_candidates(
    candidates: Sequence[tuple[VaccineAntigen, int, int]],
    *,
    mhc_predictor=None,
    genome=None,
    host_reference=None,
    reference_proteome: Optional[ReferenceProteome] = None,
    risk_index: Optional[PatientHLARiskLigandIndex] = None,
    validated_self_index: Optional[ValidatedEssentialSelfIndex] = None,
    epitopes_by_index: Optional[Mapping[int, Sequence[Any]]] = None,
    mhc_alleles: Sequence[str] = (),
    peptide_lengths: Sequence[int] = (),
    candidate_ids: Optional[Sequence[str]] = None,
    policy: Optional[SafetyPolicyConfig | Mapping[str, Any]] = None,
    required_targets_by_index: Optional[Mapping[int, Sequence[str]]] = None,
    target_scorer: Optional[Callable[[WindowSafetyAssessment, WindowSafetyDecision], float]] = None,
    prediction_requests: tuple[MHCRequest, ...] = (),
    provenance: Optional[dict[str, Any]] = None,
) -> tuple[list[tuple[VaccineAntigen, int, int]], SafetyEnforcementResult]:
    """Run safety avoidance, counterfactual auditing, or strict enforcement across windows.

    Parameters
    ----------
    candidates : Sequence[tuple[VaccineAntigen, int, int]]
        Ordered baseline ``(antigen, start, end)`` windows establishing the
        immutable counterfactual baseline.
    policy : SafetyPolicyConfig or mapping, optional
        Safety configuration (``mode``: ``'avoid'``, ``'off'``, ``'audit'``,
        or ``'enforce'``).

    Returns
    -------
    tuple[list[tuple[VaccineAntigen, int, int]], SafetyEnforcementResult]
        In ``off`` or ``audit`` mode, the returned candidate list is identical
        to ``candidates``. In ``avoid`` mode, windows are shifted or trimmed to
        avoid validated essential-tissue self ligands without dropping
        candidates. In ``enforce`` mode, repaired windows replace unsafe
        baselines and unrepairable candidates are omitted.
    """
    resolved = SafetyPolicyConfig.resolve(policy)
    baseline_list = list(candidates)
    run_prov = dict(provenance or {})
    run_prov["safety_mode"] = resolved.mode
    if risk_index is not None:
        run_prov["risk_index_cache_identity_sha256"] = risk_index.provenance.cache_identity_sha256
        run_prov["risk_index_alleles"] = list(risk_index.alleles)
        run_prov["risk_index_peptide_lengths"] = list(risk_index.peptide_lengths)
        run_prov["risk_index_retained_ligands"] = risk_index.coverage.retained_ligand_count

    if resolved.mode == "off":
        return baseline_list, summarize_enforcement_result(
            "off", resolved, (), (), provenance=run_prov
        )

    req_map = required_targets_by_index or {}
    if resolved.mode == "avoid":
        resolved_self_index = validated_self_index
        if resolved_self_index is None:
            query_lengths = tuple(sorted(
                set(DEFAULT_VALIDATED_LIGAND_LENGTHS)
                | {int(x) for x in peptide_lengths if int(x) > 0}
            ))
            kmers = extract_candidate_kmers(
                (ant.amino_acids for ant, _, _ in baseline_list),
                peptide_lengths=query_lengths,
            )
            resolved_self_index = query_validated_essential_self_ligands(
                kmers,
                patient_alleles=mhc_alleles,
                peptide_lengths=query_lengths,
                species=resolve_host_species(genome=genome, host_reference=host_reference),
                **resolved.validated_self_query_kwargs(),
            )
        run_prov.update({
            "strategy": "oncoref_essential_hitlist_validated_self",
            "hitlist_status": resolved_self_index.status,
            "hitlist_source": resolved_self_index.hitlist_source,
            "hitlist_version": resolved_self_index.hitlist_version,
            "essential_gene_count": resolved_self_index.essential_gene_count,
            "matched_validated_ligand_count": len(resolved_self_index.ligands),
            **resolved_self_index.provenance,
        })
        if resolved_self_index.status != HITLIST_STATUS_CAPTURED:
            return baseline_list, summarize_enforcement_result(
                "avoid", resolved, (), (), provenance=run_prov
            )
        ep_map = epitopes_by_index or {}
        avoid_outcomes: list[WindowRepairOutcome] = []
        avoid_candidates: list[tuple[VaccineAntigen, int, int]] = []
        for idx, (antigen, start, end) in enumerate(baseline_list):
            cid = (
                candidate_ids[idx]
                if candidate_ids is not None and idx < len(candidate_ids)
                else (antigen.source_identifier or f"{antigen.gene_name or 'antigen'}_{idx}")
            )
            outcome = avoid_validated_essential_self_in_window(
                antigen,
                baseline_start=start,
                baseline_end=end,
                self_index=resolved_self_index,
                policy=resolved,
                epitopes=ep_map.get(idx, ()),
                required_target_peptides=req_map.get(idx, ()),
                candidate_id=cid,
            )
            avoid_outcomes.append(outcome)
            if (
                outcome.action in ("shifted", "trimmed")
                and outcome.final_start is not None
                and outcome.final_end is not None
            ):
                avoid_candidates.append((antigen, outcome.final_start, outcome.final_end))
            else:
                avoid_candidates.append((antigen, start, end))
        return avoid_candidates, summarize_enforcement_result(
            "avoid", resolved, avoid_outcomes, (), provenance=run_prov
        )

    outcomes: list[WindowRepairOutcome] = []
    final_candidates: list[tuple[VaccineAntigen, int, int]] = []

    for idx, (antigen, start, end) in enumerate(baseline_list):
        cid = (
            candidate_ids[idx]
            if candidate_ids is not None and idx < len(candidate_ids)
            else (antigen.source_identifier or f"{antigen.gene_name or 'antigen'}_{idx}")
        )
        outcome = repair_antigen_window(
            antigen,
            baseline_start=start,
            baseline_end=end,
            mhc_predictor=mhc_predictor,
            genome=genome,
            host_reference=host_reference,
            reference_proteome=reference_proteome,
            risk_index=risk_index,
            policy=resolved,
            required_target_peptides=req_map.get(idx, ()),
            target_scorer=target_scorer,
            prediction_requests=prediction_requests,
            candidate_id=cid,
        )
        outcomes.append(outcome)
        if resolved.mode == "enforce":
            if outcome.action != "excluded" and outcome.final_start is not None and outcome.final_end is not None:
                final_candidates.append((antigen, outcome.final_start, outcome.final_end))
        else:
            final_candidates.append((antigen, start, end))

    result = summarize_enforcement_result(
        resolved.mode, resolved, outcomes, (), provenance=run_prov
    )
    return final_candidates, result


def _unresolved_construct_assessment_antigen(
    construct: ConstructSequence,
    targetable_intervals: Optional[Sequence[tuple[int, int]]] = None,
) -> VaccineAntigen:
    """Build a complete-sequence assessment antigen for an emitted multi-block construct."""
    from .vaccine_antigen import (
        ANTIGEN_KIND_MUTATION,
        ATTESTATION_ADMITTED,
        AminoAcidInterval,
        TargetableMask,
        TumorSpecificityAttestation,
    )

    intervals = (
        tuple(AminoAcidInterval(s, e) for s, e in targetable_intervals)
        if targetable_intervals
        else (AminoAcidInterval(0, len(construct.sequence)),)
    )
    return VaccineAntigen(
        kind=ANTIGEN_KIND_MUTATION,
        amino_acids=construct.sequence,
        targetable_mask=TargetableMask(intervals),
        tumor_specificity=TumorSpecificityAttestation(
            status=ATTESTATION_ADMITTED,
            evidence_kind="emitted_construct_rescan",
            evidence_source="vaxrank safety rescan",
            patient_specific=True,
            rationale_code="final_construct_safety_rescan",
        ),
        source_identifier=construct.name,
    )


def rescan_final_constructs(
    constructs: Sequence[ConstructSequence],
    *,
    mhc_predictor=None,
    genome=None,
    host_reference=None,
    reference_proteome: Optional[ReferenceProteome] = None,
    risk_index: Optional[PatientHLARiskLigandIndex] = None,
    validated_self_index: Optional[ValidatedEssentialSelfIndex] = None,
    mhc_alleles: Sequence[str] = (),
    peptide_lengths: Sequence[int] = (),
    policy: Optional[SafetyPolicyConfig | Mapping[str, Any]] = None,
    boundaries_by_name: Optional[Mapping[str, Sequence[ConstructBoundary]]] = None,
    prediction_requests: tuple[MHCRequest, ...] = (),
) -> tuple[FinalConstructSafetyScan, ...]:
    """Rescan final peptide SLPs and translated mRNA/DNA ORFs after assembly.

    In ``avoid`` mode, performs a non-blocking advisory scan for Hitlist
    MS-validated essential-tissue self ligands without requiring an MHC
    predictor. In ``audit`` / ``enforce`` modes, every translated element
    (antigens, linkers, junctions, signal peptides, MITD trafficking domains,
    and peptide solubility edits) is scanned through
    :func:`vaxrank.construct_audit.audit_construct_sequence` (for single-antigen
    resolved constructs) or directly via
    :func:`vaxrank.safety_assessment.assess_vaccine_antigen_window` (for
    multi-block emitted ORFs or when explicit ``boundaries_by_name`` are
    supplied) and checked against ``policy``. Unmodeled chemical modifications
    (such as C-terminal amidation) remain explicitly unassessed. In ``enforce``
    mode, any newly created unsafe ligand or failed/incomplete scan raises
    :class:`SafetyEnforcementError`.
    """
    resolved = SafetyPolicyConfig.resolve(policy)
    if resolved.mode == "off" or not resolved.rescan_final_construct:
        return ()

    if resolved.mode == "avoid":
        query_lengths = tuple(sorted(
            set(DEFAULT_VALIDATED_LIGAND_LENGTHS)
            | {int(x) for x in peptide_lengths if int(x) > 0}
        ))
        kmers = extract_candidate_kmers(
            (c.sequence for c in constructs),
            peptide_lengths=query_lengths,
        )
        host_species = resolve_host_species(genome=genome, host_reference=host_reference)
        if validated_self_index is not None:
            resolved_self_index = extend_validated_essential_self_index(
                validated_self_index,
                kmers,
                patient_alleles=mhc_alleles,
                peptide_lengths=query_lengths,
                species=host_species,
                **resolved.validated_self_query_kwargs(),
            )
        else:
            resolved_self_index = query_validated_essential_self_ligands(
                kmers,
                patient_alleles=mhc_alleles,
                peptide_lengths=query_lengths,
                species=host_species,
                **resolved.validated_self_query_kwargs(),
            )
        if resolved_self_index.status != HITLIST_STATUS_CAPTURED:
            return ()
        return scan_constructs_for_validated_essential_self_ligands(
            constructs,
            resolved_self_index,
            boundaries_by_name=boundaries_by_name,
        )

    resolved_genome = genome
    if isinstance(resolved_genome, str):
        try:
            import pyensembl
            resolved_genome = pyensembl.genome_for_reference_name(resolved_genome)
        except Exception:
            resolved_genome = None

    boundary_map = boundaries_by_name or {}
    scans: list[FinalConstructSafetyScan] = []
    unsafe_ids: list[str] = []
    for construct in constructs:
        explicit_boundaries = tuple(boundary_map.get(construct.name, ()))
        use_direct_scan = bool(explicit_boundaries) or (
            construct.mapping_status == "unresolved"
            and not construct.chemical_modifications
        )
        if use_direct_scan:
            if construct.chemical_modifications:
                audit_status = "unassessed"
                mhc_assessment = None
                audit_reasons = ("unsupported_chemical_modifications",)
            elif mhc_predictor is None:
                audit_status = "unassessed"
                mhc_assessment = None
                audit_reasons = ("mhc_predictor_not_requested",)
            elif resolved_genome is None and reference_proteome is None and host_reference is None:
                audit_status = "unassessed"
                mhc_assessment = None
                audit_reasons = ("self_reference_unavailable",)
            else:
                scan_antigen = (
                    construct.assessment_antigen()
                    if construct.mapping_status == "resolved"
                    else _unresolved_construct_assessment_antigen(construct)
                )
                boundaries = (
                    explicit_boundaries
                    if explicit_boundaries
                    else tuple(
                        ConstructBoundary(offset, "construct_edit", "construct_edit")
                        for offset in construct.modification_boundaries
                    )
                )
                try:
                    mhc_assessment = assess_vaccine_antigen_window(
                        mhc_predictor,
                        scan_antigen,
                        genome=resolved_genome,
                        reference_proteome=reference_proteome,
                        host_reference=host_reference,
                        construct_boundaries=boundaries,
                        prediction_requests=prediction_requests,
                    )
                    audit_status = (
                        "predictions_returned" if mhc_assessment.ligands else "no_predictions"
                    )
                    audit_reasons = mhc_assessment.reason_codes
                except SafetyAssessmentError as error:
                    audit_status = "failed"
                    mhc_assessment = None
                    audit_reasons = (f"safety_assessment_error:{error}",)
        else:
            audit: ConstructAudit = audit_construct_sequence(
                construct,
                mhc_predictor=mhc_predictor,
                genome=resolved_genome,
                host_reference=host_reference,
                reference_proteome=reference_proteome,
                risk_ligand_index=risk_index,
            )
            audit_status = audit.mhc_status
            mhc_assessment = audit.mhc_assessment
            audit_reasons = audit.reason_codes

        if audit_status in ("failed", "unassessed") or mhc_assessment is None:
            reasons = tuple(sorted(set(audit_reasons) | {f"audit_{audit_status}"}))
            scan = FinalConstructSafetyScan(
                construct_id=construct.name,
                modality=construct.modality,
                sequence=construct.sequence,
                safe=False,
                audit_status=audit_status,
                reason_codes=reasons,
                findings=(),
                boundary_findings=(),
            )
            scans.append(scan)
            unsafe_ids.append(construct.name)
            continue

        decision = evaluate_window_safety(
            mhc_assessment,
            risk_index=risk_index,
            policy=resolved,
        )
        all_findings = decision.all_findings
        boundary_findings = tuple(f for f in all_findings if f.crossed_boundaries)
        scan = FinalConstructSafetyScan(
            construct_id=construct.name,
            modality=construct.modality,
            sequence=construct.sequence,
            safe=decision.safe,
            audit_status=audit_status,
            reason_codes=decision.reason_codes,
            findings=all_findings,
            boundary_findings=boundary_findings,
        )
        scans.append(scan)
        if not decision.safe:
            unsafe_ids.append(construct.name)

    if resolved.mode == "enforce" and unsafe_ids:
        raise SafetyEnforcementError(
            "Final translated construct safety rescan failed for construct(s): "
            + ", ".join(unsafe_ids)
        )
    return tuple(scans)


def construct_boundaries_for_blocks(
    blocks: Sequence[tuple[str, str]],
) -> tuple[ConstructBoundary, ...]:
    """Build half-open :class:`ConstructBoundary` records between ``(label, seq)`` blocks."""
    boundaries: list[ConstructBoundary] = []
    offset = 0
    for idx, (label, seq) in enumerate(blocks):
        offset += len(seq)
        if idx + 1 < len(blocks) and offset > 0:
            next_label = blocks[idx + 1][0]
            boundaries.append(
                ConstructBoundary(offset=offset, left_source=label, right_source=next_label)
            )
    return tuple(boundaries)


def resolve_safety_tissue_risk(
    policy: Optional[SafetyPolicyConfig | Mapping[str, Any]] = None,
    *,
    hpa_frame=None,
    provenance: Optional[HPAReferenceProvenance] = None,
) -> TissueRiskAssessment:
    """Derive the :class:`TissueRiskAssessment` matching ``policy``."""
    resolved = SafetyPolicyConfig.resolve(policy)
    return derive_tissue_risk_proteins(
        hpa_frame=hpa_frame,
        provenance=provenance,
        tissue_group_names=resolved.tissue_groups,
        allowed_levels=resolved.ihc_levels,
        allowed_reliabilities=resolved.ihc_reliabilities,
        additional_tissues=resolved.additional_tissues,
        excluded_tissues=resolved.excluded_tissues,
        cta_set=resolved.cta_set,
        additional_cta_gene_ids=resolved.additional_cta_gene_ids,
        force_negative_gene_ids=resolved.force_negative_gene_ids,
    )


def construct_sequences_from_emitted_products(
    products: Mapping[str, Sequence[Any]],
) -> tuple[ConstructSequence, ...]:
    """Convert emitted peptide/mRNA construct objects into :class:`ConstructSequence` records."""
    from .version import __version__

    evidence = ConstructEvidence(
        "vaxrank safety rescan",
        "documented",
        "Emitted final construct sequence",
        vaccine_version=__version__,
    )
    records: list[ConstructSequence] = []
    for modality, items in (products or {}).items():
        norm_mod = str(modality).strip().lower()
        if norm_mod not in ("mrna", "peptide"):
            norm_mod = "peptide"
        for idx, product in enumerate(items or ()):
            if norm_mod == "mrna":
                seq = (
                    getattr(product, "cds_aa", None)
                    or getattr(product, "protein_sequence", None)
                    or ""
                )
                if isinstance(seq, str):
                    seq = seq.rstrip("*")
            else:
                seq = (
                    getattr(product, "sequence", None)
                    or getattr(product, "amino_acids", None)
                    or ""
                )
            if not isinstance(seq, str) or not seq:
                continue
            name = str(getattr(product, "name", "") or f"{norm_mod}_{idx}")
            components = getattr(product, "components", None) or {}
            modifications: list[ConstructChemicalModification] = []
            if norm_mod == "peptide" and isinstance(components, Mapping):
                if components.get("n_terminal_acetylation"):
                    modifications.append(
                        ConstructChemicalModification(0, 0, "N-terminal acetylation", evidence)
                    )
                if components.get("c_terminal_amidation"):
                    modifications.append(
                        ConstructChemicalModification(
                            len(seq), len(seq), "C-terminal amidation", evidence
                        )
                    )
            records.append(ConstructSequence(
                f"{norm_mod}:{name}",
                seq,
                norm_mod,
                evidence,
                mapping_status="unresolved",
                mapping_reason="emitted_construct_rescan",
                chemical_modifications=tuple(modifications),
            ))
    return tuple(records)


def slice_mutant_protein_fragment(fragment: Any, start: int, end: int) -> Any:
    """Slice a :class:`MutantProteinFragment` to half-open coordinates ``[start, end)``."""
    from .rna_support import slice_rna_support

    amino_acids = fragment.amino_acids[start:end]
    mut_start = min(len(amino_acids), max(0, fragment.mutant_amino_acid_start_offset - start))
    mut_end = min(len(amino_acids), max(0, fragment.mutant_amino_acid_end_offset - start))
    protein_start = (
        None
        if fragment.protein_start_offset is None
        else fragment.protein_start_offset + start
    )
    sliced = replace(
        fragment,
        amino_acids=amino_acids,
        rna_support=slice_rna_support(fragment.rna_support, start, end),
        protein_start_offset=protein_start,
        mutant_amino_acid_start_offset=mut_start,
        mutant_amino_acid_end_offset=mut_end,
    )
    if hasattr(fragment, "_predicted_effect_cache"):
        sliced._predicted_effect_cache = fragment._predicted_effect_cache
    if hasattr(fragment, "_global_start_pos_cache"):
        sliced._global_start_pos_cache = fragment._global_start_pos_cache
    return sliced


def _findings_for_validated_self_hits(
    hits: Sequence[tuple[int, int, ValidatedEssentialSelfLigand]],
    *,
    self_index: ValidatedEssentialSelfIndex,
    antigen: Optional[VaccineAntigen] = None,
    window_start: int = 0,
    boundaries: Sequence[ConstructBoundary] = (),
) -> tuple[SafetyLigandFinding, ...]:
    """Convert encoded Hitlist essential-tissue self-ligand hits into ``SafetyLigandFinding``s."""
    source_tag = (
        f"hitlist|{self_index.hitlist_version or 'local'}|{self_index.hitlist_source or 'local'}"
    )
    findings: list[SafetyLigandFinding] = []
    for rel_start, rel_end, lig in hits:
        overlaps_target = (
            antigen.interval_is_targetable(window_start + rel_start, window_start + rel_end)
            if antigen is not None
            else False
        )
        crossed = tuple(
            b.offset for b in boundaries if rel_start < b.offset < rel_end
        )
        if lig.matched_patient_alleles:
            alleles_to_emit = lig.matched_patient_alleles
        elif len(lig.observed_alleles) == 1:
            alleles_to_emit = lig.observed_alleles
        elif lig.observed_alleles:
            alleles_to_emit = ("human_mhc",)
        else:
            alleles_to_emit = ("human_mhc",)
        for allele in alleles_to_emit:
            findings.append(
                SafetyLigandFinding(
                    peptide=lig.peptide,
                    allele=allele,
                    window_start_offset=rel_start,
                    window_end_offset=rel_end,
                    overlaps_targetable=overlaps_target,
                    violation_code="validated_essential_self_ligand",
                    triggering_kinds=("hitlist_ms_validated",),
                    predictor_identities=(source_tag,),
                    best_percentile_rank=None,
                    exact_self_gene_ids=lig.gene_ids,
                    exact_self_gene_names=lig.gene_names,
                    nearest_risk_peptide=lig.peptide,
                    nearest_risk_distance=0,
                    risk_gene_ids=lig.gene_ids,
                    risk_gene_names=lig.gene_names,
                    risk_tissue_groups=lig.essential_tissue_groups,
                    risk_hpa_tissues=lig.essential_tissues,
                    crossed_boundaries=crossed,
                )
            )
    return tuple(findings)


def _target_score_and_peptides_for_span(
    epitopes: Sequence[Any],
    start: int,
    end: int,
    encoded_self_peptides: set[str],
) -> tuple[float, tuple[str, ...], int]:
    """Compute safe target score, safe target peptides, and total target count inside ``[start, end)``.

    Target epitopes that are themselves encoded validated essential-tissue self
    ligands (including peptides in a CTA antigen that map to a safety-list
    tissue gene) are excluded from ``safe_targets`` and receive no safe target
    score credit, so shifting or trimming off an unsafe self ligand is never
    penalized as losing safe target coverage.
    """
    target_peps: set[str] = set()
    safe_targets: set[str] = set()
    per_allele_sum = 0.0
    ms_increments: dict[str, float] = {}
    for ep in epitopes:
        if not getattr(ep, "is_targetable", False) or getattr(ep, "occurs_in_self_reference", False):
            continue
        ep_start = getattr(ep, "offset", None)
        ep_seq = str(getattr(ep, "sequence", "") or "")
        if ep_start is None or not ep_seq:
            continue
        ep_end = int(ep_start) + len(ep_seq)
        if int(ep_start) < start or ep_end > end:
            continue
        target_peps.add(ep_seq)
        if ep_seq in encoded_self_peptides:
            continue
        safe_targets.add(ep_seq)
        per_allele_scores = getattr(ep, "per_allele_scores", None) or {}
        per_allele_sum += sum(float(v) for v in per_allele_scores.values())
        inc = float(getattr(ep, "ms_increment", 0.0) or 0.0)
        if inc > ms_increments.get(ep_seq, 0.0):
            ms_increments[ep_seq] = inc
    return per_allele_sum + sum(ms_increments.values()), tuple(sorted(safe_targets)), len(target_peps)


def avoid_validated_essential_self_in_window(
    antigen: VaccineAntigen,
    *,
    baseline_start: int,
    baseline_end: int,
    self_index: ValidatedEssentialSelfIndex,
    policy: Optional[SafetyPolicyConfig | Mapping[str, Any]] = None,
    epitopes: Sequence[Any] = (),
    required_target_peptides: Sequence[str] = (),
    candidate_id: Optional[str] = None,
) -> WindowRepairOutcome:
    """Try to avoid encoding Hitlist-validated essential-tissue self ligands in one window.

    Uses only exact substring matching against ``self_index`` and the existing
    target epitopes on ``antigen`` (no extra MHC predictor calls). Never drops a
    candidate: if every alternative window still encodes a validated self ligand,
    retains the window with the fewest encoded validated self ligands (or the
    baseline window with ``action='retained_with_warning'``).

    Parameters
    ----------
    antigen : VaccineAntigen
        Full parent antigen sequence and targetable intervals.
    baseline_start, baseline_end : int
        Half-open coordinates of the baseline selected window inside ``antigen``.
    self_index : ValidatedEssentialSelfIndex
        Candidate-scoped Hitlist validated essential-tissue self-ligand index.
    policy : SafetyPolicyConfig or mapping, optional
        Safety policy controlling shift/trim bounds and target-score retention.
    epitopes : sequence of CandidateEpitope, optional
        Scored epitopes anchored to ``antigen.amino_acids`` (used to preserve
        target neoepitopes without re-running MHC predictors).
    required_target_peptides : sequence of str, optional
        Optional target epitope sequences that must remain encoded.
    candidate_id : str, optional
        Identifier used in reports and logs.

    Returns
    -------
    WindowRepairOutcome
    """
    resolved = SafetyPolicyConfig.resolve(
        policy if policy is not None else SafetyPolicyConfig(mode="avoid")
    )
    cid = candidate_id or antigen.source_identifier or antigen.gene_name or "candidate"
    gene_name = antigen.gene_name or antigen.source_identifier or ""
    required_set = set(required_target_peptides)

    def _decision_for_span(
        start: int,
        end: int,
    ) -> tuple[WindowSafetyDecision, float, int, int]:
        seq = antigen.amino_acids[start:end]
        hits = self_index.find_encoded_ligands(seq)
        encoded_peps = {lig.peptide for _, _, lig in hits}
        findings = _findings_for_validated_self_hits(
            hits,
            self_index=self_index,
            antigen=antigen,
            window_start=start,
            boundaries=(),
        )
        unsafe_target = tuple(f for f in findings if f.overlaps_targetable)
        unsafe_non_target = tuple(f for f in findings if not f.overlaps_targetable)
        score, safe_targets, n_targets = _target_score_and_peptides_for_span(
            epitopes, start, end, encoded_peps
        )
        reasons = tuple(sorted({f.violation_code for f in findings}))
        decision = WindowSafetyDecision(
            window_start=start,
            window_end=end,
            sequence=seq,
            safe=not findings,
            reason_codes=reasons,
            safe_target_peptides=safe_targets,
            unsafe_target_findings=unsafe_target,
            unsafe_non_target_findings=unsafe_non_target,
        )
        return decision, score, n_targets, len(encoded_peps)

    baseline_decision, baseline_score, baseline_n_targets, baseline_n_self = _decision_for_span(
        baseline_start, baseline_end
    )
    if baseline_decision.safe:
        return WindowRepairOutcome(
            candidate_id=cid,
            gene_name=gene_name,
            action="kept",
            baseline_start=baseline_start,
            baseline_end=baseline_end,
            baseline_sequence=baseline_decision.sequence,
            baseline_target_score=baseline_score,
            final_start=baseline_start,
            final_end=baseline_end,
            final_sequence=baseline_decision.sequence,
            final_target_score=baseline_score,
            baseline_decision=baseline_decision,
            final_decision=baseline_decision,
            preserved_safe_targets=baseline_decision.safe_target_peptides,
            removed_unsafe_ligands=(),
            reason_codes=(),
            alternatives_evaluated=(),
        )

    shift_spans, trim_spans = enumerate_repair_window_spans(
        antigen,
        baseline_start=baseline_start,
        baseline_end=baseline_end,
        policy=resolved,
    )
    all_spans = [("shifted", s, e) for s, e in shift_spans] + [
        ("trimmed", s, e) for s, e in trim_spans
    ]
    base_len = baseline_end - baseline_start
    baseline_self_peps = {f.peptide for f in baseline_decision.all_findings}
    baseline_n_safe = len(baseline_decision.safe_target_peptides)
    score_floor = baseline_score * resolved.min_target_score_fraction - 1e-9

    evaluated_records: list[RepairAlternativeRecord] = []
    # Tiered milquetoast buckets:
    # 0: 0 self ligands + retains >= min_target_score_fraction
    # 1: 0 self ligands + preserves target epitope(s)
    # 2: fewer self ligands than baseline + retains >= min_target_score_fraction
    # 3: fewer self ligands than baseline + preserves target epitope(s)
    candidates_ranked: list[tuple[tuple, str, int, int, float, WindowSafetyDecision]] = []

    for act, start, end in all_spans:
        decision, score, n_targets, n_self = _decision_for_span(start, end)
        if baseline_n_safe > 0:
            has_target = len(decision.safe_target_peptides) > 0
        elif baseline_n_targets > 0:
            has_target = n_targets > 0
        else:
            has_target = antigen.interval_is_targetable(start, end)
        preserves_req = (
            required_set <= set(decision.safe_target_peptides)
            if (resolved.preserve_required_safe_targets and required_set)
            else True
        )
        alt_reasons = list(decision.reason_codes)
        if not has_target:
            alt_reasons.append("no_target_epitope_retained")
        if not preserves_req:
            alt_reasons.append("required_safe_target_lost")
        evaluated_records.append(
            RepairAlternativeRecord(
                action=act,
                window_start=start,
                window_end=end,
                sequence=decision.sequence,
                target_score=score,
                safe=decision.safe and has_target and preserves_req,
                preserves_required_targets=preserves_req,
                reason_codes=tuple(sorted(set(alt_reasons))),
            )
        )
        if not (has_target and preserves_req):
            continue
        if n_self >= baseline_n_self:
            continue
        retains_score = (score >= score_floor) if baseline_score > 0.0 else True
        if n_self == 0:
            tier = 0 if retains_score else 1
        else:
            tier = 2 if retains_score else 3
        is_trim = 0 if act == "shifted" else 1
        length_delta = abs(base_len - (end - start))
        shift_dist = abs(start - baseline_start)
        sort_key = (tier, n_self, is_trim, -score, length_delta, shift_dist, start, end, decision.sequence)
        candidates_ranked.append((sort_key, act, start, end, score, decision))

    if candidates_ranked:
        candidates_ranked.sort(key=lambda item: item[0])
        _, chosen_action, fin_start, fin_end, fin_score, fin_decision = candidates_ranked[0]
        remaining_peps = {f.peptide for f in fin_decision.all_findings}
        removed_peps = tuple(sorted(baseline_self_peps - remaining_peps))
        return WindowRepairOutcome(
            candidate_id=cid,
            gene_name=gene_name,
            action=chosen_action,
            baseline_start=baseline_start,
            baseline_end=baseline_end,
            baseline_sequence=baseline_decision.sequence,
            baseline_target_score=baseline_score,
            final_start=fin_start,
            final_end=fin_end,
            final_sequence=fin_decision.sequence,
            final_target_score=fin_score,
            baseline_decision=baseline_decision,
            final_decision=fin_decision,
            preserved_safe_targets=fin_decision.safe_target_peptides,
            removed_unsafe_ligands=removed_peps,
            reason_codes=baseline_decision.reason_codes,
            alternatives_evaluated=tuple(evaluated_records),
        )

    # Milquetoast fallback: keep baseline window with explicit warning instead of dropping candidate.
    return WindowRepairOutcome(
        candidate_id=cid,
        gene_name=gene_name,
        action="retained_with_warning",
        baseline_start=baseline_start,
        baseline_end=baseline_end,
        baseline_sequence=baseline_decision.sequence,
        baseline_target_score=baseline_score,
        final_start=baseline_start,
        final_end=baseline_end,
        final_sequence=baseline_decision.sequence,
        final_target_score=baseline_score,
        baseline_decision=baseline_decision,
        final_decision=baseline_decision,
        preserved_safe_targets=baseline_decision.safe_target_peptides,
        removed_unsafe_ligands=(),
        reason_codes=tuple(sorted(set(baseline_decision.reason_codes) | {"unavoidable_validated_essential_self"})),
        alternatives_evaluated=tuple(evaluated_records),
    )


def scan_constructs_for_validated_essential_self_ligands(
    constructs: Sequence[ConstructSequence],
    self_index: ValidatedEssentialSelfIndex,
    *,
    boundaries_by_name: Optional[Mapping[str, Sequence[ConstructBoundary]]] = None,
) -> tuple[FinalConstructSafetyScan, ...]:
    """Scan emitted peptide SLPs and translated mRNA ORFs for Hitlist essential-tissue self ligands.

    Non-blocking advisory scan used in ``avoid`` mode: records every encoded
    validated essential-tissue self ligand (highlighting boundary/junction hits)
    without raising :class:`SafetyEnforcementError`.
    """
    boundary_map = boundaries_by_name or {}
    scans: list[FinalConstructSafetyScan] = []
    for construct in constructs:
        explicit_boundaries = tuple(boundary_map.get(construct.name, ()))
        boundaries = (
            explicit_boundaries
            if explicit_boundaries
            else tuple(
                ConstructBoundary(offset, "construct_edit", "construct_edit")
                for offset in construct.modification_boundaries
            )
        )
        hits = self_index.find_encoded_ligands(construct.sequence)
        findings = _findings_for_validated_self_hits(
            hits,
            self_index=self_index,
            antigen=None,
            window_start=0,
            boundaries=boundaries,
        )
        boundary_findings = tuple(f for f in findings if f.crossed_boundaries)
        reasons = tuple(sorted({f.violation_code for f in findings}))
        scans.append(
            FinalConstructSafetyScan(
                construct_id=construct.name,
                modality=construct.modality,
                sequence=construct.sequence,
                safe=not findings,
                audit_status="hitlist_validated_self_scan",
                reason_codes=reasons,
                findings=findings,
                boundary_findings=boundary_findings,
            )
        )
    return tuple(scans)


def resolve_parent_window_context(
    top_vp: Any,
    dataset: Any = None,
) -> Optional[tuple[VaccineAntigen, Any, tuple[Any, ...], int, int]]:
    """Recover full parent ``(antigen, fragment, epitopes, start, end)`` for a selected ``VaccinePeptide``.

    When ``window_selection_audit['parent_window']`` and/or ``dataset`` retain
    the longer parent sequence (e.g. a 33–49 aa RNA-assembled fragment from
    which a 25-mer window was chosen), returns that full parent context so
    safety window repair can shift along the full parent rather than only
    trimming the already-sliced window.
    """
    vp_frag = getattr(top_vp, "mutant_protein_fragment", None)
    vp_antigen = getattr(top_vp, "antigen", None)
    if vp_antigen is None and vp_frag is not None:
        vp_antigen = VaccineAntigen.from_mutant_protein_fragment(vp_frag)
    if vp_antigen is None:
        return None

    vp_seq = getattr(top_vp, "amino_acids", "") or vp_antigen.amino_acids
    audit = getattr(top_vp, "window_selection_audit", None) or {}
    parent_win = audit.get("parent_window") if isinstance(audit, Mapping) else None

    if (
        isinstance(parent_win, Mapping)
        and isinstance(parent_win.get("sequence"), str)
        and isinstance(parent_win.get("start"), int)
        and isinstance(parent_win.get("end"), int)
    ):
        parent_seq = parent_win["sequence"]
        p_start = int(parent_win["start"])
        p_end = int(parent_win["end"])
        if (
            0 <= p_start < p_end <= len(parent_seq)
            and parent_seq[p_start:p_end] == vp_seq
            and len(parent_seq) > len(vp_seq)
            and dataset is not None
        ):
            matched_antigen = None
            matched_frag = None
            antigens_map = getattr(dataset, "antigens", None) or {}
            frags_map = getattr(dataset, "mutation_fragments", None) or {}
            for key, cand_ant in antigens_map.items():
                if getattr(cand_ant, "amino_acids", None) == parent_seq:
                    cand_frag = frags_map.get(key)
                    if (
                        vp_antigen.gene_name
                        and cand_ant.gene_name
                        and cand_ant.gene_name != vp_antigen.gene_name
                    ):
                        continue
                    matched_antigen = cand_ant
                    matched_frag = cand_frag
                    break
            if matched_antigen is not None:
                parent_epitopes = tuple(
                    ep
                    for ep in (getattr(dataset, "epitopes", None) or ())
                    if getattr(ep, "source_sequence", None) == parent_seq
                )
                if parent_epitopes or not getattr(top_vp, "epitopes", ()):
                    return (
                        matched_antigen,
                        matched_frag,
                        parent_epitopes,
                        p_start,
                        p_end,
                    )

    if vp_seq == vp_antigen.amino_acids:
        start, end = 0, len(vp_antigen.amino_acids)
    else:
        pos = vp_antigen.amino_acids.find(vp_seq)
        if pos >= 0:
            start, end = pos, pos + len(vp_seq)
        else:
            start, end = 0, len(vp_antigen.amino_acids)
    return vp_antigen, vp_frag, tuple(getattr(top_vp, "epitopes", ()) or ()), start, end


def _rebuild_repaired_vaccine_peptide(
    top_vp: Any,
    *,
    base_antigen: VaccineAntigen,
    base_frag: Any,
    base_epitopes: Sequence[Any],
    final_start: int,
    final_end: int,
) -> Any:
    """Construct a repaired ``VaccinePeptide`` sliced to ``[final_start, final_end)``."""
    repaired_antigen = base_antigen.sliced(final_start, final_end)
    repaired_frag = (
        slice_mutant_protein_fragment(base_frag, final_start, final_end)
        if base_frag is not None
        else None
    )
    repaired_epitopes = []
    for epitope in base_epitopes:
        if getattr(epitope, "source_sequence", None) == base_antigen.amino_acids:
            sliced_ep = epitope.sliced(final_start, final_end)
            if sliced_ep is not None:
                repaired_epitopes.append(sliced_ep)
        elif getattr(epitope, "sequence", "") in repaired_antigen.amino_acids:
            repaired_epitopes.append(epitope)
    updated_audit = dict(getattr(top_vp, "window_selection_audit", None) or {})
    updated_audit["parent_window"] = {
        "sequence": base_antigen.amino_acids,
        "start": final_start,
        "end": final_end,
    }
    raw_source_win = updated_audit.get("source_window")
    if isinstance(raw_source_win, Mapping):
        updated_source_win = dict(raw_source_win)
        updated_source_win["start"] = final_start
        updated_source_win["end"] = final_end
        raw_req_targets = updated_source_win.get("required_targets")
        if isinstance(raw_req_targets, list):
            kept_req = []
            for item in raw_req_targets:
                if (
                    isinstance(item, (list, tuple))
                    and len(item) >= 3
                    and isinstance(item[0], str)
                    and isinstance(item[2], int)
                ):
                    if final_start <= item[2] and item[2] + len(item[0]) <= final_end:
                        kept_req.append(list(item))
                else:
                    kept_req.append(item)
            updated_source_win["required_targets"] = kept_req
        updated_audit["source_window"] = updated_source_win
    return top_vp.__class__(
        mutant_protein_fragment=repaired_frag,
        epitopes=repaired_epitopes,
        num_target_epitopes_to_keep=top_vp.num_target_epitopes_to_keep,
        sort_epitopes_by=top_vp.sort_epitopes_by,
        manufacturability_thresholds=top_vp.manufacturability_thresholds,
        manufacturability_rules=top_vp.manufacturability_rules,
        manufacturability_process_profile=top_vp.manufacturability_process_profile,
        combined_score_expr=top_vp.combined_score_expr,
        ranking_rules=top_vp.ranking_rules,
        antigen=repaired_antigen,
        window_selection_audit=updated_audit,
    )


@dataclass(frozen=True)
class SafetyRunState:
    """Typed outcome of evaluating a vaccine safety policy on ranked candidates.

    Retains both the predicted near-self ``risk_index`` (``audit`` / ``enforce``
    modes) and the Hitlist ``validated_self_index`` (``avoid`` mode) so
    downstream final-construct rescanning can reuse them without duplicate disk
    scans.
    """

    ranked: list[tuple[Any, list[Any]]]
    result: SafetyEnforcementResult
    risk_index: Optional[PatientHLARiskLigandIndex] = None
    validated_self_index: Optional[ValidatedEssentialSelfIndex] = None


def run_safety_policy(
    ranked_variants_with_vaccine_peptides: Sequence[tuple[Any, list[Any]]],
    *,
    policy: SafetyPolicyConfig,
    mhc_predictor=None,
    genome=None,
    host_reference=None,
    reference_proteome: Optional[ReferenceProteome] = None,
    risk_index: Optional[PatientHLARiskLigandIndex] = None,
    validated_self_index: Optional[ValidatedEssentialSelfIndex] = None,
    dataset: Any = None,
    mhc_alleles: Sequence[str] = (),
    peptide_lengths: Sequence[int] = (),
    prediction_requests: tuple[MHCRequest, ...] = (),
) -> SafetyRunState:
    """Run safety avoidance, counterfactual auditing, or strict enforcement over ranked variants."""
    baseline_ranked = list(ranked_variants_with_vaccine_peptides)
    if not policy.is_active:
        return SafetyRunState(
            ranked=baseline_ranked,
            result=summarize_enforcement_result("off", policy, (), ()),
            risk_index=risk_index,
            validated_self_index=validated_self_index,
        )

    resolved_genome = genome
    if isinstance(resolved_genome, str):
        try:
            import pyensembl
            resolved_genome = pyensembl.genome_for_reference_name(resolved_genome)
        except Exception:
            resolved_genome = None
    if resolved_genome is None:
        for variant, _vps in baseline_ranked:
            cand_genome = getattr(variant, "genome", None)
            if cand_genome is not None:
                resolved_genome = cand_genome
                break

    window_contexts: list[tuple[int, int, str, VaccineAntigen, Any, tuple[Any, ...], int, int]] = []
    for v_idx, (_variant, vps) in enumerate(baseline_ranked):
        n_windows = len(vps)
        for w_idx, vp in enumerate(vps):
            ctx = resolve_parent_window_context(vp, dataset=dataset)
            if ctx is None:
                continue
            parent_ant, parent_frag, parent_eps, start, end = ctx
            base_cid = parent_ant.source_identifier or f"{parent_ant.gene_name or 'antigen'}_{v_idx}"
            cid = f"{base_cid}#w{w_idx + 1}" if n_windows > 1 else base_cid
            window_contexts.append(
                (v_idx, w_idx, cid, parent_ant, parent_frag, parent_eps, start, end)
            )

    host_species = resolve_host_species(genome=resolved_genome, host_reference=host_reference)

    if policy.mode == "avoid":
        query_lengths = tuple(sorted(
            set(DEFAULT_VALIDATED_LIGAND_LENGTHS)
            | {int(x) for x in peptide_lengths if int(x) > 0}
        ))
        resolved_self_index = validated_self_index
        if resolved_self_index is None:
            candidate_kmers = extract_candidate_kmers(
                (ctx[3].amino_acids for ctx in window_contexts),
                peptide_lengths=query_lengths,
            )
            resolved_self_index = query_validated_essential_self_ligands(
                candidate_kmers,
                patient_alleles=mhc_alleles,
                peptide_lengths=query_lengths,
                species=host_species,
                **policy.validated_self_query_kwargs(),
            )

        avoid_prov = {
            "safety_mode": "avoid",
            "strategy": "oncoref_essential_hitlist_validated_self",
            "hitlist_status": resolved_self_index.status,
            "hitlist_source": resolved_self_index.hitlist_source,
            "hitlist_path": resolved_self_index.hitlist_path,
            "hitlist_version": resolved_self_index.hitlist_version,
            "essential_gene_count": resolved_self_index.essential_gene_count,
            "min_essential_ntpm": resolved_self_index.min_essential_ntpm,
            "matched_validated_ligand_count": len(resolved_self_index.ligands),
            **resolved_self_index.provenance,
        }
        if resolved_self_index.status != HITLIST_STATUS_CAPTURED:
            return SafetyRunState(
                ranked=baseline_ranked,
                result=summarize_enforcement_result("avoid", policy, (), (), provenance=avoid_prov),
                validated_self_index=resolved_self_index,
            )

        outcomes: list[WindowRepairOutcome] = []
        outcome_by_key: dict[
            tuple[int, int], tuple[WindowRepairOutcome, VaccineAntigen, Any, tuple[Any, ...]]
        ] = {}
        for v_idx, w_idx, cid, parent_ant, parent_frag, parent_eps, start, end in window_contexts:
            outcome = avoid_validated_essential_self_in_window(
                parent_ant,
                baseline_start=start,
                baseline_end=end,
                self_index=resolved_self_index,
                policy=policy,
                epitopes=parent_eps,
                candidate_id=cid,
            )
            outcomes.append(outcome)
            outcome_by_key[(v_idx, w_idx)] = (outcome, parent_ant, parent_frag, parent_eps)

        updated_ranked: list[tuple[Any, list[Any]]] = []
        for v_idx, (variant, vps) in enumerate(baseline_ranked):
            new_vps: list[Any] = []
            for w_idx, vp in enumerate(vps):
                entry = outcome_by_key.get((v_idx, w_idx))
                if entry is None:
                    new_vps.append(vp)
                    continue
                outcome, parent_ant, parent_frag, parent_eps = entry
                if (
                    outcome.action in ("shifted", "trimmed")
                    and outcome.final_start is not None
                    and outcome.final_end is not None
                ):
                    logger.info(
                        "Safety avoidance (%s) for %s: avoided validated essential-tissue self ligand(s) %s",
                        outcome.action,
                        outcome.candidate_id,
                        ", ".join(outcome.removed_unsafe_ligands) or "(none)",
                    )
                    new_vps.append(
                        _rebuild_repaired_vaccine_peptide(
                            vp,
                            base_antigen=parent_ant,
                            base_frag=parent_frag,
                            base_epitopes=parent_eps,
                            final_start=outcome.final_start,
                            final_end=outcome.final_end,
                        )
                    )
                else:
                    if outcome.action == "retained_with_warning":
                        logger.warning(
                            "Safety avoidance could not eliminate validated essential-tissue self "
                            "ligand(s) %s from %s while preserving target epitopes; retaining window.",
                            ", ".join(sorted({f.peptide for f in outcome.baseline_decision.all_findings})),
                            outcome.candidate_id,
                        )
                    new_vps.append(vp)
            updated_ranked.append((variant, new_vps))

        result = summarize_enforcement_result("avoid", policy, outcomes, (), provenance=avoid_prov)
        return SafetyRunState(
            ranked=updated_ranked,
            result=result,
            validated_self_index=resolved_self_index,
        )

    if mhc_predictor is None:
        if policy.mode == "enforce":
            raise SafetyEnforcementError(
                "Safety mode 'enforce' requires an active MHC predictor for complete-window scanning."
            )
        return SafetyRunState(
            ranked=baseline_ranked,
            result=summarize_enforcement_result(
                "audit",
                policy,
                (),
                (),
                provenance={"safety_status": "unassessed_no_mhc_predictor"},
            ),
        )
    if resolved_genome is None and host_reference is None and reference_proteome is None:
        if policy.mode == "enforce":
            raise SafetyEnforcementError(
                "Safety mode 'enforce' requires a genome, host reference, or reference proteome."
            )
        return SafetyRunState(
            ranked=baseline_ranked,
            result=summarize_enforcement_result(
                "audit",
                policy,
                (),
                (),
                provenance={"safety_status": "unassessed_no_host_reference"},
            ),
        )

    candidates = [
        (parent_ant, start, end)
        for _v_idx, _w_idx, _cid, parent_ant, _frag, _eps, start, end in window_contexts
    ]
    candidate_ids = [ctx[2] for ctx in window_contexts]

    provenance: dict[str, Any] = {}
    resolved_risk_index = risk_index
    if resolved_risk_index is None and resolved_genome is not None:
        if species_is_human(species=host_species, patient_alleles=mhc_alleles) and mhc_alleles:
            lengths = tuple(sorted({int(x) for x in peptide_lengths if int(x) > 0})) or (8, 9, 10, 11)
            query_peptides: set[str] = set()
            for antigen, _s, _e in candidates:
                seq = antigen.amino_acids
                for length in lengths:
                    for off in range(0, len(seq) - length + 1):
                        if antigen.interval_is_targetable(off, off + length):
                            query_peptides.add(seq[off:off + length])
            observed_kinds = {
                kind
                for _v, vps in baseline_ranked
                for vp in vps
                for ep in getattr(vp, "epitopes", ()) or ()
                for kind in getattr(ep, "predictions", {}) or ()
                if kind in ("pMHC_affinity", "pMHC_presentation")
            }
            tissue_risk = resolve_safety_tissue_risk(policy)
            risk_seqs = resolve_tissue_risk_protein_sequences(tissue_risk, resolved_genome)
            resolved_risk_index = build_targeted_risk_ligand_index(
                mhc_predictor,
                risk_seqs,
                query_peptides=sorted(query_peptides),
                alleles=tuple(mhc_alleles),
                peptide_lengths=lengths,
                max_mismatches=policy.risk_search_radius,
                selection_policy=policy.selection_policy(
                    kinds=sorted(observed_kinds) if observed_kinds else None
                ),
            )
            provenance["vital_organ_tissue_risk"] = "oncoref_hpa_targeted_hamming"
            provenance["tissue_risk_gene_count"] = len(tissue_risk.proteins)
            provenance["hpa_source_name"] = tissue_risk.hpa_provenance.source_name
            provenance["hpa_version"] = tissue_risk.hpa_provenance.hpa_version
            provenance["hpa_source_path"] = tissue_risk.hpa_provenance.source_path
            provenance["hpa_source_sha256"] = tissue_risk.hpa_provenance.source_sha256
        elif host_species:
            provenance["vital_organ_tissue_risk"] = f"unavailable_non_human_species:{host_species.lower()}"

    _final_candidates, result = enforce_safety_on_antigen_candidates(
        candidates,
        mhc_predictor=mhc_predictor,
        genome=resolved_genome,
        host_reference=host_reference,
        reference_proteome=reference_proteome,
        risk_index=resolved_risk_index,
        candidate_ids=candidate_ids,
        policy=policy,
        prediction_requests=prediction_requests,
        provenance=provenance,
    )

    if policy.mode != "enforce":
        return SafetyRunState(
            ranked=baseline_ranked,
            result=result,
            risk_index=resolved_risk_index,
        )

    enforce_outcome_by_key = {
        (window_contexts[i][0], window_contexts[i][1]): (
            outcome,
            window_contexts[i][3],
            window_contexts[i][4],
            window_contexts[i][5],
        )
        for i, outcome in enumerate(result.outcomes)
    }
    enforced_ranked: list[tuple[Any, list[Any]]] = []
    for v_idx, (variant, vps) in enumerate(baseline_ranked):
        new_vps = []
        for w_idx, vp in enumerate(vps):
            entry = enforce_outcome_by_key.get((v_idx, w_idx))
            if entry is None:
                new_vps.append(vp)
                continue
            outcome, base_antigen, base_frag, base_eps = entry
            if outcome.action == "excluded":
                continue
            if (
                outcome.action in ("shifted", "trimmed")
                and outcome.final_start is not None
                and outcome.final_end is not None
            ):
                new_vps.append(
                    _rebuild_repaired_vaccine_peptide(
                        vp,
                        base_antigen=base_antigen,
                        base_frag=base_frag,
                        base_epitopes=base_eps,
                        final_start=outcome.final_start,
                        final_end=outcome.final_end,
                    )
                )
            else:
                new_vps.append(vp)
        if new_vps:
            enforced_ranked.append((variant, new_vps))

    return SafetyRunState(
        ranked=enforced_ranked,
        result=result,
        risk_index=resolved_risk_index,
    )


def apply_safety_policy_to_ranked_variants(
    ranked_variants_with_vaccine_peptides: Sequence[tuple[Any, list[Any]]],
    *,
    policy: SafetyPolicyConfig,
    mhc_predictor=None,
    genome=None,
    host_reference=None,
    reference_proteome: Optional[ReferenceProteome] = None,
    risk_index: Optional[PatientHLARiskLigandIndex] = None,
    validated_self_index: Optional[ValidatedEssentialSelfIndex] = None,
    dataset: Any = None,
    mhc_alleles: Sequence[str] = (),
    peptide_lengths: Sequence[int] = (),
    prediction_requests: tuple[MHCRequest, ...] = (),
) -> tuple[list[tuple[Any, list[Any]]], SafetyEnforcementResult, Optional[PatientHLARiskLigandIndex]]:
    """Run safety policy and return the legacy 3-tuple ``(ranked, result, risk_index)``."""
    state = run_safety_policy(
        ranked_variants_with_vaccine_peptides,
        policy=policy,
        mhc_predictor=mhc_predictor,
        genome=genome,
        host_reference=host_reference,
        reference_proteome=reference_proteome,
        risk_index=risk_index,
        validated_self_index=validated_self_index,
        dataset=dataset,
        mhc_alleles=mhc_alleles,
        peptide_lengths=peptide_lengths,
        prediction_requests=prediction_requests,
    )
    return state.ranked, state.result, state.risk_index


def write_safety_exclusion_reports(
    result: SafetyEnforcementResult,
    *,
    html_path: Optional[str | Path] = None,
    csv_path: Optional[str | Path] = None,
    json_path: Optional[str | Path] = None,
) -> dict[str, str]:
    """Write separate counterfactual safety-exclusion HTML, CSV, and JSON reports."""
    written: dict[str, str] = {}

    if json_path is not None:
        out_json = Path(json_path)
        out_json.parent.mkdir(parents=True, exist_ok=True)
        out_json.write_text(
            json.dumps(result.to_report_dict(), indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        written["json"] = str(out_json)

    if csv_path is not None:
        out_csv = Path(csv_path)
        out_csv.parent.mkdir(parents=True, exist_ok=True)
        fieldnames = [
            "candidate_id",
            "gene_name",
            "mode",
            "action",
            "baseline_start",
            "baseline_end",
            "baseline_length",
            "baseline_sequence",
            "baseline_target_score",
            "final_start",
            "final_end",
            "final_length",
            "final_sequence",
            "final_target_score",
            "preserved_safe_targets",
            "removed_unsafe_ligands",
            "reason_codes",
            "alleles",
            "risk_genes",
            "risk_tissue_groups",
            "min_risk_distance",
            "alternatives_evaluated",
        ]
        with out_csv.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames)
            writer.writeheader()
            for o in result.outcomes:
                findings = o.baseline_decision.all_findings
                dists = [f.nearest_risk_distance for f in findings if f.nearest_risk_distance is not None]
                writer.writerow({
                    "candidate_id": o.candidate_id,
                    "gene_name": o.gene_name,
                    "mode": result.mode,
                    "action": o.action,
                    "baseline_start": o.baseline_start,
                    "baseline_end": o.baseline_end,
                    "baseline_length": len(o.baseline_sequence),
                    "baseline_sequence": o.baseline_sequence,
                    "baseline_target_score": f"{o.baseline_target_score:.6g}",
                    "final_start": "" if o.final_start is None else o.final_start,
                    "final_end": "" if o.final_end is None else o.final_end,
                    "final_length": "" if o.final_sequence is None else len(o.final_sequence),
                    "final_sequence": o.final_sequence or "",
                    "final_target_score": "" if o.final_target_score is None else f"{o.final_target_score:.6g}",
                    "preserved_safe_targets": ";".join(o.preserved_safe_targets),
                    "removed_unsafe_ligands": ";".join(o.removed_unsafe_ligands),
                    "reason_codes": ";".join(o.reason_codes),
                    "alleles": ";".join(sorted({f.allele for f in findings})),
                    "risk_genes": ";".join(sorted({g for f in findings for g in f.risk_gene_names or f.risk_gene_ids})),
                    "risk_tissue_groups": ";".join(sorted({t for f in findings for t in f.risk_tissue_groups})),
                    "min_risk_distance": "" if not dists else min(dists),
                    "alternatives_evaluated": len(o.alternatives_evaluated),
                })
        written["csv"] = str(out_csv)

    if html_path is not None:
        out_html = Path(html_path)
        out_html.parent.mkdir(parents=True, exist_ok=True)
        template_dir = Path(__file__).parent / "templates"
        env = jinja2.Environment(
            loader=jinja2.FileSystemLoader(str(template_dir)),
            autoescape=jinja2.select_autoescape(["html"]),
        )
        template = env.get_template("safety_exclusions.html")
        rendered = template.render(result=result)
        out_html.write_text(rendered, encoding="utf-8")
        written["html"] = str(out_html)

    return written
