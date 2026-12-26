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

"""Tumor single-cell evidence by timepoint for standard reports (#995).

Inventories all tumor single-cell visits and fractions (e.g. T1/T2/T3 short-read
scRNA, barcoded long-read ONT/PacBio, and separately sorted CD45-negative
fractions), tracks auditable malignant-cell barcode assignment provenance,
keeps sorted vs unsorted populations and cell-level vs subcluster pseudobulk
estimates distinct, separates exact alternate/junction support from whole-gene
expression, keeps read/molecule/barcode/malignant-cell/physical-region counts
distinct, and prominently flags incomplete assessments so a bulk-only run can
never silently stand in for a full report.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
import json
import math
from pathlib import Path
import re
from typing import Any

from .longitudinal_observations import (
    OBS_STATE_BELOW_THRESHOLD,
    OBS_STATE_DETECTED,
    OBS_STATE_UNASSESSED,
    AssayObservation,
)
from .longitudinal_support import _timepoint_sort_key

SCHEMA = "vaxrank.tumor_single_cell_report.v1"

VALID_INVENTORY_STATUSES = frozenset({
    "analyzed",
    "inventoried_only",
    "unavailable",
    "excluded",
})

VALID_ESTIMATION_LEVELS = frozenset({
    "cell_level",
    "subcluster_pseudobulk",
    "assay_level_unannotated",
})

VALID_TARGET_KINDS = frozenset({
    "cta",
    "expression",
    "mutation",
    "junction",
    "isoform",
})

CD45_SORT_ONLY_METHODS = frozenset({
    "cd45_negative_sort",
    "cd45_sort_only",
    "sort_only",
    "facs_only",
})

CD45_SORT_LIMITATION_NOTE = (
    "A CD45-negative sort alone does not identify malignant cells (stromal, "
    "endothelial, and non-hematopoietic parenchymal populations remain); "
    "assay-level evidence is retained with this explicit limitation."
)


def _clean_str(value: Any) -> str:
    if value is None:
        return ""
    return str(value).strip()


def _clean_tuple(values: Any) -> tuple[str, ...]:
    if not values:
        return ()
    if isinstance(values, str):
        values = [part.strip() for part in values.split(";") if part.strip()]
    return tuple(str(v).strip() for v in values if v is not None and str(v).strip())


def _opt_nonneg_int(value: Any, name: str) -> int | None:
    if value is None or value == "":
        return None
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise ValueError(f"{name} must be a non-negative integer or None, got {value!r}")
    return value


def _opt_float(value: Any, name: str, *, lo: float | None = None, hi: float | None = None) -> float | None:
    if value is None or value == "":
        return None
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a finite number or None, got {value!r}")
    f = float(value)
    if not math.isfinite(f):
        raise ValueError(f"{name} must be finite, got {value!r}")
    if lo is not None and f < lo:
        raise ValueError(f"{name} must be >= {lo}, got {value!r}")
    if hi is not None and f > hi:
        raise ValueError(f"{name} must be <= {hi}, got {value!r}")
    return f


@dataclass(frozen=True)
class SingleCellSpecimenInventory:
    """One inventoried tumor single-cell specimen/assay/fraction entry."""

    specimen_id: str
    timepoint: str
    assay: str
    sorted_fraction: str = "unsorted"
    status: str = "inventoried_only"
    used_in_ranking: bool = False
    status_reason: str = ""
    timepoint_order: int | None = None
    region_id: str = ""
    library_id: str = ""
    source_receipt: str = ""
    limitations: tuple[str, ...] = ()

    def __post_init__(self):
        if not self.specimen_id or not self.specimen_id.strip():
            raise ValueError("SingleCellSpecimenInventory requires a non-empty specimen_id")
        if not self.timepoint or not self.timepoint.strip():
            raise ValueError("SingleCellSpecimenInventory requires a non-empty timepoint")
        if not self.assay or not self.assay.strip():
            raise ValueError("SingleCellSpecimenInventory requires a non-empty assay")
        if self.status not in VALID_INVENTORY_STATUSES:
            raise ValueError(
                f"Invalid inventory status {self.status!r}; expected one of {sorted(VALID_INVENTORY_STATUSES)}"
            )
        if self.used_in_ranking and self.status != "analyzed":
            raise ValueError(
                f"Specimen {self.specimen_id!r} cannot be used_in_ranking=True with status={self.status!r}"
            )
        if self.status in ("unavailable", "excluded") and not self.status_reason.strip():
            raise ValueError(
                f"Specimen {self.specimen_id!r} with status={self.status!r} requires a non-empty status_reason"
            )
        object.__setattr__(self, "sorted_fraction", _clean_str(self.sorted_fraction) or "unsorted")
        object.__setattr__(self, "limitations", _clean_tuple(self.limitations))

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> SingleCellSpecimenInventory:
        from . import cells

        raw_used = data.get("used_in_ranking", False)
        return cls(
            specimen_id=_clean_str(data.get("specimen_id")),
            timepoint=_clean_str(data.get("timepoint")),
            assay=_clean_str(data.get("assay")),
            sorted_fraction=_clean_str(data.get("sorted_fraction")) or "unsorted",
            status=_clean_str(data.get("status")) or "inventoried_only",
            used_in_ranking=False if raw_used is None else cells.parse_strict_bool(
                raw_used, name="used_in_ranking"
            ),
            status_reason=_clean_str(data.get("status_reason")),
            timepoint_order=_opt_nonneg_int(data.get("timepoint_order"), "timepoint_order"),
            region_id=_clean_str(data.get("region_id")),
            library_id=_clean_str(data.get("library_id")),
            source_receipt=_clean_str(data.get("source_receipt")),
            limitations=_clean_tuple(data.get("limitations")),
        )

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["limitations"] = list(self.limitations)
        return d


@dataclass(frozen=True)
class MalignantCellAssignment:
    """Auditable malignant-cell barcode assignment provenance per specimen."""

    specimen_id: str
    timepoint: str
    sorted_fraction: str = "unsorted"
    annotation_available: bool = False
    annotation_method: str = "unavailable"
    qc_summary: str = ""
    total_assayed_barcodes: int | None = None
    evaluable_malignant_cells: int | None = None
    ambiguous_cells: int | None = None
    non_malignant_cells: int | None = None
    malignant_subclusters: tuple[str, ...] = ()
    ambiguity_notes: tuple[str, ...] = ()
    limitation: str = ""
    assay_level_summary: str = ""
    barcode_assignment_sha256: str = ""

    def __post_init__(self):
        if not self.specimen_id or not self.specimen_id.strip():
            raise ValueError("MalignantCellAssignment requires a non-empty specimen_id")
        if not self.timepoint or not self.timepoint.strip():
            raise ValueError("MalignantCellAssignment requires a non-empty timepoint")
        fraction = _clean_str(self.sorted_fraction) or "unsorted"
        object.__setattr__(self, "sorted_fraction", fraction)
        method = _clean_str(self.annotation_method) or "unavailable"
        object.__setattr__(self, "annotation_method", method)
        total = _opt_nonneg_int(self.total_assayed_barcodes, "total_assayed_barcodes")
        mal = _opt_nonneg_int(self.evaluable_malignant_cells, "evaluable_malignant_cells")
        amb = _opt_nonneg_int(self.ambiguous_cells, "ambiguous_cells")
        non_mal = _opt_nonneg_int(self.non_malignant_cells, "non_malignant_cells")
        if total is not None:
            parts = sum(v for v in (mal, amb, non_mal) if v is not None)
            if parts > total:
                raise ValueError(
                    f"Specimen {self.specimen_id!r}: malignant+ambiguous+non_malignant ({parts}) "
                    f"exceeds total_assayed_barcodes ({total})"
                )
        notes = list(_clean_tuple(self.ambiguity_notes))
        limitation = _clean_str(self.limitation)
        available = bool(self.annotation_available)
        # Hard scientific guard: a CD45-negative sort alone does NOT identify malignant cells.
        norm_fraction = re.sub(r"[\s\-]+", "_", fraction.lower()).strip("_")
        if (
            norm_fraction in ("cd45_negative", "cd45", "cd45_neg")
            and (fraction.lower().endswith("-") or norm_fraction in ("cd45_negative", "cd45_neg"))
            and method.lower() in CD45_SORT_ONLY_METHODS
        ):
            available = False
            mal = None
            if CD45_SORT_LIMITATION_NOTE not in notes:
                notes.append(CD45_SORT_LIMITATION_NOTE)
            if not limitation:
                limitation = CD45_SORT_LIMITATION_NOTE
        if not available and not limitation:
            limitation = "Malignant-cell barcode annotation or count matrix unavailable; assay-level evidence retained."
        object.__setattr__(self, "annotation_available", available)
        object.__setattr__(self, "evaluable_malignant_cells", mal)
        object.__setattr__(self, "malignant_subclusters", _clean_tuple(self.malignant_subclusters))
        object.__setattr__(self, "ambiguity_notes", tuple(notes))
        object.__setattr__(self, "limitation", limitation)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> MalignantCellAssignment:
        from . import cells

        raw_avail = data.get("annotation_available", False)
        return cls(
            specimen_id=_clean_str(data.get("specimen_id")),
            timepoint=_clean_str(data.get("timepoint")),
            sorted_fraction=_clean_str(data.get("sorted_fraction")) or "unsorted",
            annotation_available=False if raw_avail is None else cells.parse_strict_bool(
                raw_avail, name="annotation_available"
            ),
            annotation_method=_clean_str(data.get("annotation_method")) or "unavailable",
            qc_summary=_clean_str(data.get("qc_summary")),
            total_assayed_barcodes=_opt_nonneg_int(data.get("total_assayed_barcodes"), "total_assayed_barcodes"),
            evaluable_malignant_cells=_opt_nonneg_int(data.get("evaluable_malignant_cells"), "evaluable_malignant_cells"),
            ambiguous_cells=_opt_nonneg_int(data.get("ambiguous_cells"), "ambiguous_cells"),
            non_malignant_cells=_opt_nonneg_int(data.get("non_malignant_cells"), "non_malignant_cells"),
            malignant_subclusters=_clean_tuple(data.get("malignant_subclusters")),
            ambiguity_notes=_clean_tuple(data.get("ambiguity_notes")),
            limitation=_clean_str(data.get("limitation")),
            assay_level_summary=_clean_str(data.get("assay_level_summary")),
            barcode_assignment_sha256=_clean_str(data.get("barcode_assignment_sha256")),
        )

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["malignant_subclusters"] = list(self.malignant_subclusters)
        d["ambiguity_notes"] = list(self.ambiguity_notes)
        return d


@dataclass(frozen=True)
class SingleCellTargetTimepointEvidence:
    """Target x timepoint x assay x fraction single-cell evidence record.

    Separates:
    - sorted vs unsorted populations (`sorted_fraction`),
    - cell-level estimates vs subcluster pseudobulk (`estimation_level`,
      `subcluster_pseudobulk_values`),
    - exact alternate/junction support vs whole-gene expression,
    - long-read counts: reads, molecules, barcodes, malignant cells, and
      physical regions.
    """

    target_id: str
    gene_name: str
    target_kind: str
    timepoint: str
    specimen_id: str
    assay: str
    sorted_fraction: str = "unsorted"
    region_id: str = ""
    library_id: str = ""
    timepoint_order: int | None = None
    estimation_level: str = "cell_level"
    used_in_ranking: bool = False
    # Cell-level expression / CTA metrics
    expressing_malignant_cells: int | None = None
    evaluable_malignant_cells: int | None = None
    detection_power: float | None = None
    ci_lower: float | None = None
    ci_upper: float | None = None
    uncertainty_note: str = ""
    # Malignant subcluster metrics (distinct from cell-level fraction)
    malignant_subclusters_supporting: int | None = None
    malignant_subclusters_total: int | None = None
    subcluster_pseudobulk_values: dict[str, float] = field(default_factory=dict)
    subcluster_pseudobulk_unit: str = ""
    # Paralog / multimapping / shared-product attribution
    paralog_ambiguous: bool = False
    multimapping_ambiguous: bool = False
    ambiguity_notes: tuple[str, ...] = ()
    shared_product_genes: tuple[str, ...] = ()
    # Mutation / junction / isoform exact-alt vs whole-gene separation
    whole_gene_expressing_cells: int | None = None
    exact_alt_supporting_cells: int | None = None
    exact_alt_evaluable_cells: int | None = None
    # Long-read distinct counts (never conflated!)
    long_read_resolution: str = ""
    long_read_reads: int | None = None
    long_read_molecules: int | None = None
    long_read_barcodes: int | None = None
    long_read_malignant_cells: int | None = None
    physical_regions_positive: int | None = None
    physical_regions_assessed: int | None = None

    def __post_init__(self):
        if not self.target_id or not self.target_id.strip():
            raise ValueError("SingleCellTargetTimepointEvidence requires a non-empty target_id")
        if self.target_kind not in VALID_TARGET_KINDS:
            raise ValueError(
                f"Invalid target_kind {self.target_kind!r}; expected one of {sorted(VALID_TARGET_KINDS)}"
            )
        if self.estimation_level not in VALID_ESTIMATION_LEVELS:
            raise ValueError(
                f"Invalid estimation_level {self.estimation_level!r}; "
                f"expected one of {sorted(VALID_ESTIMATION_LEVELS)}"
            )
        object.__setattr__(self, "sorted_fraction", _clean_str(self.sorted_fraction) or "unsorted")
        expr_n = _opt_nonneg_int(self.expressing_malignant_cells, "expressing_malignant_cells")
        eval_n = _opt_nonneg_int(self.evaluable_malignant_cells, "evaluable_malignant_cells")
        if expr_n is not None and eval_n is not None and expr_n > eval_n:
            raise ValueError(
                f"{self.target_id} ({self.timepoint}): expressing_malignant_cells ({expr_n}) "
                f"exceeds evaluable_malignant_cells ({eval_n})"
            )
        sub_pos = _opt_nonneg_int(self.malignant_subclusters_supporting, "malignant_subclusters_supporting")
        sub_tot = _opt_nonneg_int(self.malignant_subclusters_total, "malignant_subclusters_total")
        if sub_pos is not None and sub_tot is not None and sub_pos > sub_tot:
            raise ValueError(
                f"{self.target_id} ({self.timepoint}): malignant_subclusters_supporting ({sub_pos}) "
                f"exceeds malignant_subclusters_total ({sub_tot})"
            )
        alt_n = _opt_nonneg_int(self.exact_alt_supporting_cells, "exact_alt_supporting_cells")
        alt_eval = _opt_nonneg_int(self.exact_alt_evaluable_cells, "exact_alt_evaluable_cells")
        if alt_n is not None and alt_eval is not None and alt_n > alt_eval:
            raise ValueError(
                f"{self.target_id} ({self.timepoint}): exact_alt_supporting_cells ({alt_n}) "
                f"exceeds exact_alt_evaluable_cells ({alt_eval})"
            )
        reg_pos = _opt_nonneg_int(self.physical_regions_positive, "physical_regions_positive")
        reg_tot = _opt_nonneg_int(self.physical_regions_assessed, "physical_regions_assessed")
        if reg_pos is not None and reg_tot is not None and reg_pos > reg_tot:
            raise ValueError(
                f"{self.target_id} ({self.timepoint}): physical_regions_positive ({reg_pos}) "
                f"exceeds physical_regions_assessed ({reg_tot})"
            )
        _opt_float(self.detection_power, "detection_power", lo=0.0, hi=1.0)
        _opt_float(self.ci_lower, "ci_lower", lo=0.0, hi=1.0)
        _opt_float(self.ci_upper, "ci_upper", lo=0.0, hi=1.0)
        for field_name in (
            "whole_gene_expressing_cells",
            "long_read_reads",
            "long_read_molecules",
            "long_read_barcodes",
            "long_read_malignant_cells",
        ):
            _opt_nonneg_int(getattr(self, field_name), field_name)
        pb = {
            str(k).strip(): float(v)
            for k, v in (self.subcluster_pseudobulk_values or {}).items()
            if str(k).strip() and v is not None and math.isfinite(float(v))
        }
        object.__setattr__(self, "subcluster_pseudobulk_values", pb)
        object.__setattr__(self, "ambiguity_notes", _clean_tuple(self.ambiguity_notes))
        object.__setattr__(self, "shared_product_genes", _clean_tuple(self.shared_product_genes))

    @property
    def expressing_fraction(self) -> float | None:
        if self.expressing_malignant_cells is None or not self.evaluable_malignant_cells:
            return None
        return self.expressing_malignant_cells / self.evaluable_malignant_cells

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> SingleCellTargetTimepointEvidence:
        from . import cells

        def _opt_bool(key: str) -> bool:
            raw = data.get(key, False)
            return False if raw is None else cells.parse_strict_bool(raw, name=key)

        return cls(
            target_id=_clean_str(data.get("target_id")),
            gene_name=_clean_str(data.get("gene_name")),
            target_kind=_clean_str(data.get("target_kind")) or "expression",
            timepoint=_clean_str(data.get("timepoint")),
            specimen_id=_clean_str(data.get("specimen_id")),
            assay=_clean_str(data.get("assay")),
            sorted_fraction=_clean_str(data.get("sorted_fraction")) or "unsorted",
            region_id=_clean_str(data.get("region_id")),
            library_id=_clean_str(data.get("library_id")),
            timepoint_order=_opt_nonneg_int(data.get("timepoint_order"), "timepoint_order"),
            estimation_level=_clean_str(data.get("estimation_level")) or "cell_level",
            used_in_ranking=_opt_bool("used_in_ranking"),
            expressing_malignant_cells=_opt_nonneg_int(data.get("expressing_malignant_cells"), "expressing_malignant_cells"),
            evaluable_malignant_cells=_opt_nonneg_int(data.get("evaluable_malignant_cells"), "evaluable_malignant_cells"),
            detection_power=_opt_float(data.get("detection_power"), "detection_power", lo=0.0, hi=1.0),
            ci_lower=_opt_float(data.get("ci_lower"), "ci_lower", lo=0.0, hi=1.0),
            ci_upper=_opt_float(data.get("ci_upper"), "ci_upper", lo=0.0, hi=1.0),
            uncertainty_note=_clean_str(data.get("uncertainty_note")),
            malignant_subclusters_supporting=_opt_nonneg_int(data.get("malignant_subclusters_supporting"), "malignant_subclusters_supporting"),
            malignant_subclusters_total=_opt_nonneg_int(data.get("malignant_subclusters_total"), "malignant_subclusters_total"),
            subcluster_pseudobulk_values=dict(data.get("subcluster_pseudobulk_values") or {}),
            subcluster_pseudobulk_unit=_clean_str(data.get("subcluster_pseudobulk_unit")),
            paralog_ambiguous=_opt_bool("paralog_ambiguous"),
            multimapping_ambiguous=_opt_bool("multimapping_ambiguous"),
            ambiguity_notes=_clean_tuple(data.get("ambiguity_notes")),
            shared_product_genes=_clean_tuple(data.get("shared_product_genes")),
            whole_gene_expressing_cells=_opt_nonneg_int(data.get("whole_gene_expressing_cells"), "whole_gene_expressing_cells"),
            exact_alt_supporting_cells=_opt_nonneg_int(data.get("exact_alt_supporting_cells"), "exact_alt_supporting_cells"),
            exact_alt_evaluable_cells=_opt_nonneg_int(data.get("exact_alt_evaluable_cells"), "exact_alt_evaluable_cells"),
            long_read_resolution=_clean_str(data.get("long_read_resolution")),
            long_read_reads=_opt_nonneg_int(data.get("long_read_reads"), "long_read_reads"),
            long_read_molecules=_opt_nonneg_int(data.get("long_read_molecules"), "long_read_molecules"),
            long_read_barcodes=_opt_nonneg_int(data.get("long_read_barcodes"), "long_read_barcodes"),
            long_read_malignant_cells=_opt_nonneg_int(data.get("long_read_malignant_cells"), "long_read_malignant_cells"),
            physical_regions_positive=_opt_nonneg_int(data.get("physical_regions_positive"), "physical_regions_positive"),
            physical_regions_assessed=_opt_nonneg_int(data.get("physical_regions_assessed"), "physical_regions_assessed"),
        )

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["expressing_fraction"] = self.expressing_fraction
        d["ambiguity_notes"] = list(self.ambiguity_notes)
        d["shared_product_genes"] = list(self.shared_product_genes)
        return d


@dataclass(frozen=True)
class DesignComparisonChange:
    """One product difference (or context-only note) between baseline and scRNA-informed designs."""

    target_id: str
    change_type: str  # "added" | "removed" | "reordered" | "unchanged"
    baseline_rank: int | None = None
    single_cell_rank: int | None = None
    sequence: str = ""
    reason: str = ""

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> DesignComparisonChange:
        return cls(
            target_id=_clean_str(data.get("target_id")),
            change_type=_clean_str(data.get("change_type")) or "unchanged",
            baseline_rank=_opt_nonneg_int(data.get("baseline_rank"), "baseline_rank"),
            single_cell_rank=_opt_nonneg_int(data.get("single_cell_rank"), "single_cell_rank"),
            sequence=_clean_str(data.get("sequence")),
            reason=_clean_str(data.get("reason")),
        )

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class SingleCellDesignComparison:
    """Comparison of archive baseline vs single-cell-informed design on the same budget."""

    baseline_label: str
    single_cell_label: str
    declared_budget: dict[str, Any]
    policy_name: str = ""
    baseline_products: tuple[str, ...] = ()
    single_cell_products: tuple[str, ...] = ()
    changes: tuple[DesignComparisonChange, ...] = ()
    context_only: bool = False
    summary_note: str = ""

    def __post_init__(self):
        object.__setattr__(self, "baseline_products", _clean_tuple(self.baseline_products))
        object.__setattr__(self, "single_cell_products", _clean_tuple(self.single_cell_products))
        changed = tuple(self.baseline_products) != tuple(self.single_cell_products)
        object.__setattr__(self, "context_only", not changed)
        if not self.summary_note:
            if not changed:
                note = (
                    "Single-cell evidence added longitudinal/cellular context without "
                    "changing emitted products on the declared budget."
                )
            else:
                added = [p for p in self.single_cell_products if p not in self.baseline_products]
                removed = [p for p in self.baseline_products if p not in self.single_cell_products]
                note = (
                    f"Same-budget single-cell-informed design changed emitted products "
                    f"(+{len(added)} added, -{len(removed)} removed)."
                )
            object.__setattr__(self, "summary_note", note)

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> SingleCellDesignComparison:
        return cls(
            baseline_label=_clean_str(data.get("baseline_label")) or "Archive baseline",
            single_cell_label=_clean_str(data.get("single_cell_label")) or "Single-cell-informed",
            declared_budget=dict(data.get("declared_budget") or {}),
            policy_name=_clean_str(data.get("policy_name")),
            baseline_products=_clean_tuple(data.get("baseline_products")),
            single_cell_products=_clean_tuple(data.get("single_cell_products")),
            changes=tuple(
                c if isinstance(c, DesignComparisonChange) else DesignComparisonChange.from_dict(c)
                for c in (data.get("changes") or ())
            ),
            summary_note=_clean_str(data.get("summary_note")),
        )

    def to_dict(self) -> dict[str, Any]:
        return dict(
            baseline_label=self.baseline_label,
            single_cell_label=self.single_cell_label,
            declared_budget=dict(self.declared_budget),
            policy_name=self.policy_name,
            baseline_products=list(self.baseline_products),
            single_cell_products=list(self.single_cell_products),
            changes=[c.to_dict() for c in self.changes],
            context_only=self.context_only,
            summary_note=self.summary_note,
        )


@dataclass(frozen=True)
class TumorSingleCellReport:
    """Complete tumor single-cell audit section carried in reports and native archives."""

    patient_id: str = ""
    expected_visits: tuple[str, ...] = ("T1", "T2", "T3")
    inventory: tuple[SingleCellSpecimenInventory, ...] = ()
    malignant_assignments: tuple[MalignantCellAssignment, ...] = ()
    target_evidence: tuple[SingleCellTargetTimepointEvidence, ...] = ()
    design_comparison: SingleCellDesignComparison | None = None
    archived_scope_note: str = ""
    limitations: tuple[str, ...] = ()

    def __post_init__(self):
        object.__setattr__(self, "expected_visits", _clean_tuple(self.expected_visits))
        object.__setattr__(self, "limitations", _clean_tuple(self.limitations))

    @property
    def ordered_timepoints(self) -> list[str]:
        seen: dict[str, int | None] = {}
        expected_rank = {visit: idx for idx, visit in enumerate(self.expected_visits)}
        for visit in self.expected_visits:
            seen.setdefault(visit, None)
        for item in self.inventory:
            if item.timepoint not in seen or seen[item.timepoint] is None:
                seen[item.timepoint] = item.timepoint_order
        for item in self.target_evidence:
            if item.timepoint not in seen or seen[item.timepoint] is None:
                seen[item.timepoint] = item.timepoint_order
        if expected_rank and all(tp in expected_rank for tp in seen):
            return sorted(seen, key=lambda tp: expected_rank[tp])
        if expected_rank:
            def _expected_key(tp: str) -> tuple[int, float, tuple]:
                if tp in expected_rank:
                    return (0, float(expected_rank[tp]), _timepoint_sort_key(tp))
                order_val = seen[tp]
                if order_val is not None:
                    return (0, float(order_val), _timepoint_sort_key(tp))
                return (1, 0.0, _timepoint_sort_key(tp))

            return sorted(seen, key=_expected_key)
        if all(seen[tp] is not None for tp in seen):
            return sorted(
                seen,
                key=lambda tp: (
                    seen[tp] if seen[tp] is not None else 0,
                    _timepoint_sort_key(tp),
                ),
            )
        return sorted(seen, key=lambda tp: _timepoint_sort_key(tp))

    @property
    def missing_or_incomplete_items(self) -> list[str]:
        issues: list[str] = []
        if not self.inventory:
            issues.append(
                "No tumor single-cell inputs were supplied (bulk-only assessment; "
                "cannot stand in for a complete tumor single-cell report)."
            )
            return issues
        analyzed_visits = {item.timepoint for item in self.inventory if item.status == "analyzed"}
        for visit in self.expected_visits:
            if visit not in analyzed_visits:
                issues.append(f"Expected tumor single-cell visit {visit} has no analyzed single-cell input.")
        for item in self.inventory:
            if item.status != "analyzed":
                issues.append(
                    f"{item.timepoint} {item.specimen_id} ({item.assay}, {item.sorted_fraction}): "
                    f"{item.status}" + (f" — {item.status_reason}" if item.status_reason else "")
                )
        for assign in self.malignant_assignments:
            if not assign.annotation_available:
                issues.append(
                    f"{assign.timepoint} {assign.specimen_id} ({assign.sorted_fraction}): "
                    f"malignant-cell annotation unavailable — {assign.limitation}"
                )
        return issues

    @property
    def is_complete(self) -> bool:
        return bool(self.inventory) and not self.missing_or_incomplete_items

    @property
    def completeness_status(self) -> str:
        if not self.inventory:
            return "bulk_only_incomplete"
        return "complete" if self.is_complete else "incomplete"

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> TumorSingleCellReport:
        if data.get("schema") and data["schema"] != SCHEMA:
            raise ValueError(f"Unsupported tumor single-cell schema {data['schema']!r}; expected {SCHEMA!r}")
        comp = data.get("design_comparison")
        return cls(
            patient_id=_clean_str(data.get("patient_id")),
            expected_visits=_clean_tuple(data.get("expected_visits")) or ("T1", "T2", "T3"),
            inventory=tuple(
                i if isinstance(i, SingleCellSpecimenInventory) else SingleCellSpecimenInventory.from_dict(i)
                for i in (data.get("inventory") or ())
            ),
            malignant_assignments=tuple(
                a if isinstance(a, MalignantCellAssignment) else MalignantCellAssignment.from_dict(a)
                for a in (data.get("malignant_assignments") or ())
            ),
            target_evidence=tuple(
                t if isinstance(t, SingleCellTargetTimepointEvidence) else SingleCellTargetTimepointEvidence.from_dict(t)
                for t in (data.get("target_evidence") or ())
            ),
            design_comparison=(
                None if comp is None
                else comp if isinstance(comp, SingleCellDesignComparison)
                else SingleCellDesignComparison.from_dict(comp)
            ),
            archived_scope_note=_clean_str(data.get("archived_scope_note")),
            limitations=_clean_tuple(data.get("limitations")),
        )

    def to_dict(self) -> dict[str, Any]:
        return dict(
            schema=SCHEMA,
            patient_id=self.patient_id,
            completeness_status=self.completeness_status,
            is_complete=self.is_complete,
            missing_or_incomplete_items=self.missing_or_incomplete_items,
            expected_visits=list(self.expected_visits),
            ordered_timepoints=self.ordered_timepoints,
            archived_scope_note=self.archived_scope_note,
            limitations=list(self.limitations),
            inventory=[item.to_dict() for item in self.inventory],
            malignant_assignments=[item.to_dict() for item in self.malignant_assignments],
            target_evidence=[item.to_dict() for item in self.target_evidence],
            design_comparison=self.design_comparison.to_dict() if self.design_comparison is not None else None,
        )

    def save(self, path: str | Path) -> Path:
        out = Path(path)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(self.to_dict(), indent=2, sort_keys=True) + "\n", encoding="utf-8")
        return out

    @classmethod
    def load(cls, path: str | Path) -> TumorSingleCellReport:
        return cls.from_dict(json.loads(Path(path).read_text(encoding="utf-8")))


def build_incomplete_single_cell_report(
    *,
    patient_id: str = "",
    expected_visits: tuple[str, ...] = ("T1", "T2", "T3"),
    archived_scope_note: str = "",
    reason: str = "No tumor single-cell evidence file was supplied to this run.",
) -> TumorSingleCellReport:
    """Explicit incomplete report so a bulk-only run never silently passes as full."""
    return TumorSingleCellReport(
        patient_id=patient_id,
        expected_visits=expected_visits,
        archived_scope_note=archived_scope_note,
        limitations=(reason,),
    )


def build_sid_single_cell_inventory(
    catalog_path: str | Path | None = None,
    *,
    analyzed_specimen_ids: set[str] | frozenset[str] = frozenset(),
    used_in_ranking_ids: set[str] | frozenset[str] = frozenset(),
) -> TumorSingleCellReport:
    """Inventory Sid's public tumor single-cell visits (T1/T2/T3 short-read, ONT
    barcoded long-read, and T3 separately sorted CD45-negative fraction).

    Uses ``vaxrank/testdata/sid-recipe/catalog.json`` (public metadata only;
    never stores private read-level data or barcode assignments).
    """
    if catalog_path is None:
        from .testdata.sid import recipe_directory
        catalog_path = recipe_directory() / "catalog.json"
    catalog = json.loads(Path(catalog_path).read_text(encoding="utf-8"))
    assets = catalog.get("assets", {})

    def _find_asset_receipt(fragment: str) -> str:
        for url in sorted(assets):
            if fragment in url:
                asset = assets[url].get("asset") or {}
                return f"{asset.get('id', '')[:16]}:{asset.get('key', url)}"
        return ""

    entries = [
        SingleCellSpecimenInventory(
            specimen_id="Sid_T1_scRNA_short_unsorted",
            timepoint="T1",
            timepoint_order=1,
            region_id="T1_primary",
            assay="scrna_short_read",
            sorted_fraction="unsorted",
            status="analyzed" if "Sid_T1_scRNA_short_unsorted" in analyzed_specimen_ids else "unavailable",
            used_in_ranking="Sid_T1_scRNA_short_unsorted" in used_in_ranking_ids,
            status_reason="" if "Sid_T1_scRNA_short_unsorted" in analyzed_specimen_ids else (
                "Short-read 10x scRNA matrix/barcodes for T1 not supplied in this offline run."
            ),
            library_id="IPISRC044_T1_scRNA_10x",
            source_receipt="sid-public-inventory:T1_short_read_scrna",
        ),
        SingleCellSpecimenInventory(
            specimen_id="Sid_T1_scRNA_ONT_unsorted",
            timepoint="T1",
            timepoint_order=1,
            region_id="T1_primary",
            assay="scrna_long_read_ont",
            sorted_fraction="unsorted",
            status="analyzed" if "Sid_T1_scRNA_ONT_unsorted" in analyzed_specimen_ids else "inventoried_only",
            used_in_ranking="Sid_T1_scRNA_ONT_unsorted" in used_in_ranking_ids,
            status_reason="" if "Sid_T1_scRNA_ONT_unsorted" in analyzed_specimen_ids else (
                "Public barcoded ONT long-read BAM inventoried in catalog.json (dedup/tagged); "
                "local read-level barcode evaluation not supplied to this run."
            ),
            library_id="IPISRC044_T1_sclrs_ONT_dedup",
            source_receipt=_find_asset_receipt("IPISRC044_T1_sclrs_ONT_dedup.bam") or "sid-public-inventory:T1_ont",
        ),
        SingleCellSpecimenInventory(
            specimen_id="Sid_T2_scRNA_short_unsorted",
            timepoint="T2",
            timepoint_order=2,
            region_id="T2_recurrence",
            assay="scrna_short_read",
            sorted_fraction="unsorted",
            status="analyzed" if "Sid_T2_scRNA_short_unsorted" in analyzed_specimen_ids else "unavailable",
            used_in_ranking="Sid_T2_scRNA_short_unsorted" in used_in_ranking_ids,
            status_reason="" if "Sid_T2_scRNA_short_unsorted" in analyzed_specimen_ids else (
                "Short-read 10x scRNA matrix/barcodes for T2 not supplied in this offline run."
            ),
            library_id="IPISRC044_T2_scRNA_10x",
            source_receipt="sid-public-inventory:T2_short_read_scrna",
        ),
        SingleCellSpecimenInventory(
            specimen_id="Sid_T2_scRNA_ONT_unsorted",
            timepoint="T2",
            timepoint_order=2,
            region_id="T2_recurrence",
            assay="scrna_long_read_ont",
            sorted_fraction="unsorted",
            status="analyzed" if "Sid_T2_scRNA_ONT_unsorted" in analyzed_specimen_ids else "inventoried_only",
            used_in_ranking="Sid_T2_scRNA_ONT_unsorted" in used_in_ranking_ids,
            status_reason="" if "Sid_T2_scRNA_ONT_unsorted" in analyzed_specimen_ids else (
                "Public barcoded ONT long-read BAM inventoried in catalog.json (dedup/tagged); "
                "local read-level barcode evaluation not supplied to this run."
            ),
            library_id="IPISRC044_T2_sclrs_ONT_dedup",
            source_receipt=_find_asset_receipt("IPISRC044_T2_sclrs_ONT_dedup.bam") or "sid-public-inventory:T2_ont",
        ),
        SingleCellSpecimenInventory(
            specimen_id="Sid_T3_scRNA_short_unsorted",
            timepoint="T3",
            timepoint_order=3,
            region_id="T3_metastasis",
            assay="scrna_short_read",
            sorted_fraction="unsorted",
            status="analyzed" if "Sid_T3_scRNA_short_unsorted" in analyzed_specimen_ids else "unavailable",
            used_in_ranking="Sid_T3_scRNA_short_unsorted" in used_in_ranking_ids,
            status_reason="" if "Sid_T3_scRNA_short_unsorted" in analyzed_specimen_ids else (
                "Short-read 10x scRNA matrix/barcodes for T3 unsorted population not supplied."
            ),
            library_id="IPISRC044_T3_scRNA_10x_unsorted",
            source_receipt="sid-public-inventory:T3_short_read_scrna_unsorted",
        ),
        SingleCellSpecimenInventory(
            specimen_id="Sid_T3_scRNA_ONT_unsorted",
            timepoint="T3",
            timepoint_order=3,
            region_id="T3_metastasis",
            assay="scrna_long_read_ont",
            sorted_fraction="unsorted",
            status="analyzed" if "Sid_T3_scRNA_ONT_unsorted" in analyzed_specimen_ids else "unavailable",
            used_in_ranking="Sid_T3_scRNA_ONT_unsorted" in used_in_ranking_ids,
            status_reason="" if "Sid_T3_scRNA_ONT_unsorted" in analyzed_specimen_ids else (
                "T3 barcoded ONT long-read tumor RNA not supplied in this offline run."
            ),
            library_id="IPISRC044_T3_sclrs_ONT_unsorted",
            source_receipt="sid-public-inventory:T3_ont_unsorted",
        ),
        SingleCellSpecimenInventory(
            specimen_id="Sid_T3_scRNA_CD45neg_sorted",
            timepoint="T3",
            timepoint_order=3,
            region_id="T3_metastasis",
            assay="scrna_short_read",
            sorted_fraction="cd45_negative",
            status="analyzed" if "Sid_T3_scRNA_CD45neg_sorted" in analyzed_specimen_ids else "unavailable",
            used_in_ranking="Sid_T3_scRNA_CD45neg_sorted" in used_in_ranking_ids,
            status_reason="" if "Sid_T3_scRNA_CD45neg_sorted" in analyzed_specimen_ids else (
                "Separately sorted T3 CD45-negative single-cell fraction not supplied in this offline run."
            ),
            library_id="IPISRC044_T3_scRNA_CD45neg",
            source_receipt="sid-public-inventory:T3_cd45_negative_sorted",
            limitations=(CD45_SORT_LIMITATION_NOTE,),
        ),
    ]
    return TumorSingleCellReport(
        patient_id="Sid",
        expected_visits=("T1", "T2", "T3"),
        inventory=tuple(entries),
        limitations=(
            "Inventory reflects public Sid tumor single-cell visits (T1/T2/T3 short-read, "
            "barcoded ONT long-read, and T3 CD45-negative sorted fraction); supply analyzed "
            "single-cell evidence JSON via --tumor-single-cell-evidence for full assessment.",
        ),
    )


def compare_baseline_vs_single_cell(
    baseline_products: list[dict[str, Any]] | tuple[dict[str, Any], ...],
    single_cell_products: list[dict[str, Any]] | tuple[dict[str, Any], ...],
    *,
    declared_budget: dict[str, Any],
    baseline_label: str = "Archive baseline",
    single_cell_label: str = "Single-cell-informed",
    policy_name: str = "",
    reasons_by_target: dict[str, str] | None = None,
) -> SingleCellDesignComparison:
    """Compare baseline and single-cell-informed designs on the same declared budget."""
    reasons_by_target = dict(reasons_by_target or {})
    base_ids = [str(p["target_id"]) for p in baseline_products]
    sc_ids = [str(p["target_id"]) for p in single_cell_products]
    base_rank = {tid: idx + 1 for idx, tid in enumerate(base_ids)}
    sc_rank = {tid: idx + 1 for idx, tid in enumerate(sc_ids)}
    seq_by_id = {
        str(p["target_id"]): str(p.get("sequence", ""))
        for p in list(baseline_products) + list(single_cell_products)
    }

    changes: list[DesignComparisonChange] = []
    seen = list(dict.fromkeys(base_ids + sc_ids))
    for tid in seen:
        b = base_rank.get(tid)
        s = sc_rank.get(tid)
        if b is None and s is not None:
            ctype = "added"
            default_reason = "Promoted under single-cell-informed selection on the same budget."
        elif b is not None and s is None:
            ctype = "removed"
            default_reason = "Removed under single-cell-informed selection on the same budget."
        elif b != s:
            ctype = "reordered"
            default_reason = f"Reordered from rank {b} to {s} under single-cell evidence."
        else:
            ctype = "unchanged"
            default_reason = "Retained at same rank; single-cell evidence provides supporting context."
        changes.append(
            DesignComparisonChange(
                target_id=tid,
                change_type=ctype,
                baseline_rank=b,
                single_cell_rank=s,
                sequence=seq_by_id.get(tid, ""),
                reason=reasons_by_target.get(tid, default_reason),
            )
        )
    return SingleCellDesignComparison(
        baseline_label=baseline_label,
        single_cell_label=single_cell_label,
        declared_budget=dict(declared_budget),
        policy_name=policy_name,
        baseline_products=tuple(base_ids),
        single_cell_products=tuple(sc_ids),
        changes=tuple(changes),
    )


def to_assay_observations(
    report: TumorSingleCellReport,
    *,
    min_expressing_fraction: float = 0.05,
    min_evaluable_cells: int = 20,
) -> list[AssayObservation]:
    """Bridge tumor single-cell evidence into #993 cross-assay observations.

    Preserves specimen_id, region_id, timepoint, sorted_fraction (never merging
    sorted and unsorted), and estimation_level / uncertainty caveats.
    """
    observations: list[AssayObservation] = []
    for ev in report.target_evidence:
        notes = list(ev.ambiguity_notes)
        if ev.uncertainty_note:
            notes.append(ev.uncertainty_note)
        if ev.paralog_ambiguous:
            notes.append("Paralog ambiguity flagged")
        if ev.multimapping_ambiguous:
            notes.append("Multimapping ambiguity flagged")
        if ev.shared_product_genes:
            notes.append("Shared product attribution: " + ", ".join(ev.shared_product_genes))
        if ev.estimation_level == "subcluster_pseudobulk":
            notes.append("Subcluster pseudobulk estimate (distinct from cell-level fraction)")
        elif ev.estimation_level == "assay_level_unannotated":
            notes.append("Assay-level unannotated evidence (malignant cells not confirmed)")

        if ev.target_kind in ("mutation", "junction", "isoform"):
            # Strictly emit exact alternate support (never conflated with whole-gene expression!)
            has_alt = (
                (ev.exact_alt_supporting_cells is not None and ev.exact_alt_supporting_cells > 0)
                or (ev.long_read_molecules is not None and ev.long_read_molecules > 0)
                or (ev.long_read_reads is not None and ev.long_read_reads > 0)
            )
            evaluable = ev.exact_alt_evaluable_cells
            if evaluable is None and ev.long_read_malignant_cells is not None:
                evaluable = ev.long_read_malignant_cells
            state = (
                OBS_STATE_DETECTED
                if has_alt
                else OBS_STATE_BELOW_THRESHOLD
                if evaluable and evaluable >= min_evaluable_cells
                else OBS_STATE_UNASSESSED
            )
            observations.append(
                AssayObservation(
                    target_id=ev.target_id,
                    assay=ev.assay,
                    target_resolution="exact_alternate_allele" if ev.target_kind == "mutation" else "exact_junction_or_isoform",
                    measurement_type="exact_alt_support",
                    patient_id=report.patient_id,
                    timepoint=ev.timepoint,
                    timepoint_order=ev.timepoint_order,
                    region_id=ev.region_id or ev.specimen_id,
                    specimen_id=ev.specimen_id,
                    sorted_fraction=ev.sorted_fraction,
                    library_id=ev.library_id or ev.specimen_id,
                    value=float(ev.exact_alt_supporting_cells) if ev.exact_alt_supporting_cells is not None else (
                        float(ev.long_read_molecules) if ev.long_read_molecules is not None else None
                    ),
                    numerator=float(ev.exact_alt_supporting_cells) if ev.exact_alt_supporting_cells is not None else None,
                    denominator=float(evaluable) if evaluable is not None else None,
                    unit="supporting_cells" if ev.exact_alt_supporting_cells is not None else "molecules",
                    coverage_or_power=float(evaluable) if evaluable is not None else None,
                    adequately_powered=(evaluable >= min_evaluable_cells) if evaluable is not None else None,
                    explicit_state=state,
                    uncertainty_notes=tuple(dict.fromkeys(notes)),
                    metadata={
                        "estimation_level": ev.estimation_level,
                        "whole_gene_expressing_cells": ev.whole_gene_expressing_cells,
                        "long_read_reads": ev.long_read_reads,
                        "long_read_molecules": ev.long_read_molecules,
                        "long_read_barcodes": ev.long_read_barcodes,
                        "long_read_malignant_cells": ev.long_read_malignant_cells,
                        "physical_regions_positive": ev.physical_regions_positive,
                        "physical_regions_assessed": ev.physical_regions_assessed,
                        "used_in_ranking": ev.used_in_ranking,
                    },
                )
            )
        else:
            frac = ev.expressing_fraction
            evaluable = ev.evaluable_malignant_cells
            adequate = (
                ev.estimation_level == "cell_level"
                and evaluable is not None
                and evaluable >= min_evaluable_cells
            )
            if frac is not None and frac >= min_expressing_fraction:
                state = OBS_STATE_DETECTED
            elif adequate and frac is not None:
                state = OBS_STATE_BELOW_THRESHOLD
            else:
                state = OBS_STATE_UNASSESSED
            observations.append(
                AssayObservation(
                    target_id=ev.target_id,
                    assay=ev.assay,
                    target_resolution="malignant_cell_expression" if ev.estimation_level == "cell_level" else ev.estimation_level,
                    measurement_type="expressing_malignant_fraction",
                    patient_id=report.patient_id,
                    timepoint=ev.timepoint,
                    timepoint_order=ev.timepoint_order,
                    region_id=ev.region_id or ev.specimen_id,
                    specimen_id=ev.specimen_id,
                    sorted_fraction=ev.sorted_fraction,
                    library_id=ev.library_id or ev.specimen_id,
                    value=frac,
                    numerator=float(ev.expressing_malignant_cells) if ev.expressing_malignant_cells is not None else None,
                    denominator=float(evaluable) if evaluable is not None else None,
                    unit="malignant_cell_fraction",
                    coverage_or_power=ev.detection_power,
                    adequately_powered=adequate,
                    threshold=min_expressing_fraction,
                    ci_lower=ev.ci_lower,
                    ci_upper=ev.ci_upper,
                    explicit_state=state,
                    uncertainty_notes=tuple(dict.fromkeys(notes)),
                    metadata={
                        "estimation_level": ev.estimation_level,
                        "malignant_subclusters_supporting": ev.malignant_subclusters_supporting,
                        "malignant_subclusters_total": ev.malignant_subclusters_total,
                        "subcluster_pseudobulk_values": dict(ev.subcluster_pseudobulk_values),
                        "used_in_ranking": ev.used_in_ranking,
                    },
                )
            )
    return observations


def build_tumor_single_cell_view(report_data: dict[str, Any] | TumorSingleCellReport | None) -> dict[str, Any] | None:
    """Build template-ready view for HTML, printable PDF, and ASCII reports."""
    if not report_data:
        return None
    report = (
        report_data
        if isinstance(report_data, TumorSingleCellReport)
        else TumorSingleCellReport.from_dict(report_data)
    )
    ordered = report.ordered_timepoints

    # Group target evidence by (target_id, gene_name, target_kind) -> timepoint -> list[ev]
    grouped: dict[tuple[str, str, str], dict[str, list[SingleCellTargetTimepointEvidence]]] = {}
    meta_by_target: dict[tuple[str, str, str], dict[str, Any]] = {}
    for ev in report.target_evidence:
        key = (ev.target_id, ev.gene_name, ev.target_kind)
        grouped.setdefault(key, {}).setdefault(ev.timepoint, []).append(ev)
        meta = meta_by_target.setdefault(
            key,
            {"paralog": False, "multimapping": False, "shared_genes": set(), "notes": set(), "used_in_ranking": False},
        )
        meta["paralog"] = meta["paralog"] or ev.paralog_ambiguous
        meta["multimapping"] = meta["multimapping"] or ev.multimapping_ambiguous
        meta["shared_genes"].update(ev.shared_product_genes)
        meta["notes"].update(ev.ambiguity_notes)
        meta["used_in_ranking"] = meta["used_in_ranking"] or ev.used_in_ranking

    def _format_cell(entries: list[SingleCellTargetTimepointEvidence]) -> str:
        if not entries:
            return "Not assessed"
        parts = []
        # Keep sorted and unsorted fractions explicitly separated side by side!
        for ev in sorted(entries, key=lambda e: (e.sorted_fraction != "unsorted", e.sorted_fraction, e.assay)):
            header = f"[{ev.assay} | {ev.sorted_fraction}]"
            details = []
            if ev.target_kind in ("cta", "expression"):
                if ev.expressing_malignant_cells is not None and ev.evaluable_malignant_cells is not None:
                    pct = 100.0 * ev.expressing_malignant_cells / ev.evaluable_malignant_cells if ev.evaluable_malignant_cells else 0.0
                    ci = (
                        f" (95% CI {100.0 * ev.ci_lower:.1f}-{100.0 * ev.ci_upper:.1f}%)"
                        if ev.ci_lower is not None and ev.ci_upper is not None
                        else ""
                    )
                    details.append(
                        f"cell-level: {ev.expressing_malignant_cells}/{ev.evaluable_malignant_cells} "
                        f"({pct:.1f}%){ci}"
                    )
                elif ev.estimation_level == "assay_level_unannotated":
                    details.append("assay-level only (malignant cells unannotated)")
                if ev.detection_power is not None:
                    details.append(f"power={ev.detection_power:.2f}")
                if ev.malignant_subclusters_supporting is not None and ev.malignant_subclusters_total is not None:
                    details.append(
                        f"subclusters: {ev.malignant_subclusters_supporting}/{ev.malignant_subclusters_total}"
                    )
                if ev.subcluster_pseudobulk_values:
                    pb_unit = f" {ev.subcluster_pseudobulk_unit}" if ev.subcluster_pseudobulk_unit else ""
                    pb_text = ", ".join(f"{k}={v:.3g}{pb_unit}" for k, v in sorted(ev.subcluster_pseudobulk_values.items()))
                    details.append(f"pseudobulk: {pb_text}")
            else:
                if ev.exact_alt_supporting_cells is not None:
                    denom = f"/{ev.exact_alt_evaluable_cells}" if ev.exact_alt_evaluable_cells is not None else ""
                    details.append(f"exact alt cells: {ev.exact_alt_supporting_cells}{denom}")
                if ev.whole_gene_expressing_cells is not None:
                    details.append(f"whole-gene cells: {ev.whole_gene_expressing_cells}")
            # Long-read distinct counts (always labeled separately!)
            lr_bits = []
            if ev.long_read_reads is not None:
                lr_bits.append(f"reads={ev.long_read_reads}")
            if ev.long_read_molecules is not None:
                lr_bits.append(f"molecules={ev.long_read_molecules}")
            if ev.long_read_barcodes is not None:
                lr_bits.append(f"barcodes={ev.long_read_barcodes}")
            if ev.long_read_malignant_cells is not None:
                lr_bits.append(f"malignant_cells={ev.long_read_malignant_cells}")
            if ev.physical_regions_positive is not None or ev.physical_regions_assessed is not None:
                lr_bits.append(
                    f"regions={ev.physical_regions_positive if ev.physical_regions_positive is not None else '?'}/"
                    f"{ev.physical_regions_assessed if ev.physical_regions_assessed is not None else '?'}"
                )
            if lr_bits:
                res_lbl = f" ({ev.long_read_resolution})" if ev.long_read_resolution else ""
                details.append(f"long-read{res_lbl}: " + ", ".join(lr_bits))
            if ev.uncertainty_note:
                details.append(ev.uncertainty_note)
            if not ev.used_in_ranking:
                details.append("inventory/context only")
            parts.append(f"{header} " + "; ".join(details))
        return " || ".join(parts)

    target_rows = []
    for key in sorted(grouped):
        tid, gene, kind = key
        tp_map = grouped[key]
        meta = meta_by_target[key]
        flags = []
        if meta["paralog"]:
            flags.append("paralog-ambiguous")
        if meta["multimapping"]:
            flags.append("multimapping-ambiguous")
        target_rows.append(dict(
            target_id=tid,
            gene_name=gene or tid,
            target_kind=kind,
            used_in_ranking=meta["used_in_ranking"],
            ambiguity_flags=flags,
            shared_product_genes=sorted(meta["shared_genes"]),
            notes=sorted(meta["notes"]),
            cells=[_format_cell(tp_map.get(tp, [])) for tp in ordered],
        ))

    return dict(
        schema=SCHEMA,
        patient_id=report.patient_id,
        completeness_status=report.completeness_status,
        is_complete=report.is_complete,
        missing_or_incomplete_items=report.missing_or_incomplete_items,
        ordered_timepoints=ordered,
        archived_scope_note=report.archived_scope_note,
        limitations=list(report.limitations),
        inventory=[item.to_dict() for item in report.inventory],
        malignant_assignments=[item.to_dict() for item in report.malignant_assignments],
        target_rows=target_rows,
        design_comparison=report.design_comparison.to_dict() if report.design_comparison is not None else None,
    )
