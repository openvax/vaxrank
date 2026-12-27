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

"""Consumer for shared specimen/aliquot tumor purity evidence (``openvax2.purity_evidence.v1``).

Loads and validates ``openvax2.purity_evidence.v1`` JSON records produced by
``openvax2`` or upstream expression/DNA tools (such as Trufflepig or PURPLE)
and resolves an explicit tumor purity input for Vaxrank's direct DNA CCF
estimator (``vaxrank.clonality.build_direct_dna_clonality_records``).

Design invariants:
- Never conflate RNA-derived tumor content with DNA tumor cell fraction;
  RNA-derived estimates require explicit ``allow_rna_purity_proxy=True``.
- Never silently average across assays, discordant DNA callers, or differently
  enriched/scoped aliquots.
- Never silently coerce missing (``None``) estimates to ``0.0``.
- Preserve distinction between calibrated confidence/credible intervals and
  uncalibrated model ranges or heuristic bands.
"""

from __future__ import annotations

import json
import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

PURITY_EVIDENCE_SCHEMA = "openvax2.purity_evidence.v1"
PURITY_EVIDENCE_SCHEMA_VERSION = 1

VALID_ASSAYS: tuple[str, ...] = (
    "dna_wgs",
    "dna_wes",
    "dna_targeted_panel",
    "dna_long_read",
    "rna_bulk",
    "rna_scrna",
    "pathology",
    "other",
)
VALID_MODALITIES: tuple[str, ...] = ("dna", "rna", "pathology", "other")
ASSAY_TO_MODALITY: dict[str, str] = {
    "dna_wgs": "dna",
    "dna_wes": "dna",
    "dna_targeted_panel": "dna",
    "dna_long_read": "dna",
    "rna_bulk": "rna",
    "rna_scrna": "rna",
    "pathology": "pathology",
    "other": "other",
}
VALID_QUANTITIES: tuple[str, ...] = (
    "dna_tumor_cell_fraction",
    "rna_tumor_content_estimate",
    "rna_malignant_cell_fraction",
    "pathology_tumor_cellularity",
    "other",
)
QUANTITY_TO_MODALITY: dict[str, str] = {
    "dna_tumor_cell_fraction": "dna",
    "rna_tumor_content_estimate": "rna",
    "rna_malignant_cell_fraction": "rna",
    "pathology_tumor_cellularity": "pathology",
}
VALID_UNITS: tuple[str, ...] = (
    "fraction_of_cells",
    "fraction_of_nuclei",
    "fraction_of_rna_reference_calibrated",
    "fraction_of_transcriptome",
    "fraction_of_barcoded_cells",
    "other",
)
VALID_UNCERTAINTY_STATUSES: tuple[str, ...] = (
    "interval",
    "point_only_unquantified",
    "unavailable",
    "not_applicable",
)
VALID_INTERVAL_TYPES: tuple[str, ...] = (
    "calibrated_confidence_interval",
    "credible_interval",
    "bootstrap_interval",
    "random_effects_interval",
    "model_range",
    "method_spread",
    "expert_range",
    "uncalibrated_heuristic",
)
NON_CALIBRATED_INTERVAL_TYPES: frozenset[str] = frozenset({
    "model_range",
    "method_spread",
    "expert_range",
    "uncalibrated_heuristic",
})
VALID_QC_STATUSES: tuple[str, ...] = ("pass", "warn", "fail", "unavailable", "unknown")
VALID_CONFLICT_POLICIES: tuple[str, ...] = ("fail_ambiguous", "precedence")
DEFAULT_DNA_METHOD_PRECEDENCE: tuple[str, ...] = ("purple", "facets", "purecn", "sequenza")


def _opt_str(value: Any) -> str | None:
    if value is None:
        return None
    text = str(value).strip()
    return text if text else None


def _opt_float(value: Any, *, field_name: str) -> float | None:
    if value is None or value == "":
        return None
    if isinstance(value, bool):
        raise TypeError(f"{field_name} must be a number, not bool")
    try:
        num = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{field_name} must be a finite float, got {value!r}") from exc
    if not math.isfinite(num):
        raise ValueError(f"{field_name} must be finite, got {value!r}")
    return num


def _str_tuple(values: Any) -> tuple[str, ...]:
    if not values:
        return ()
    if isinstance(values, (str, bytes)) or not isinstance(values, Sequence):
        raise TypeError(f"Expected a sequence of strings, got {type(values).__name__}")
    return tuple(str(v).strip() for v in values if str(v).strip())


def _json_loads_unique_keys(text: str, *, label: str) -> Any:
    def _unique_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for key, val in pairs:
            if key in out:
                raise ValueError(f"Duplicate key {key!r} in {label}")
            out[key] = val
        return out

    return json.loads(text, object_pairs_hook=_unique_pairs)


@dataclass(frozen=True)
class _ParsedEstimate:
    estimate_id: str
    specimen_id: str
    aliquot_id: str | None
    fraction: str | None
    collection_timepoint: str | None
    anatomic_region: str | None
    assay: str
    modality: str
    quantity: str
    units: str
    point_estimate: float | None
    uncertainty_status: str
    uncertainty_lower: float | None
    uncertainty_upper: float | None
    interval_type: str | None
    confidence_level: float | None
    is_calibrated_ci: bool
    method_name: str
    method_version: str | None
    qc_status: str
    qc_flags: tuple[str, ...]
    qc_caveats: tuple[str, ...]

    @property
    def is_usable_for_ccf(self) -> bool:
        return (
            self.point_estimate is not None
            and 0.0 < self.point_estimate <= 1.0
            and self.qc_status != "fail"
        )

    @property
    def interval(self) -> tuple[float, float] | None:
        if (
            self.uncertainty_status == "interval"
            and self.uncertainty_lower is not None
            and self.uncertainty_upper is not None
        ):
            return (self.uncertainty_lower, self.uncertainty_upper)
        return None

    @property
    def purity_source_label(self) -> str:
        method_label = (
            f"{self.method_name}@{self.method_version}"
            if self.method_version
            else self.method_name
        )
        return f"{method_label}:{self.estimate_id}"


def _parse_estimate(raw: Any, *, record_specimen_id: str) -> _ParsedEstimate:
    if not isinstance(raw, Mapping):
        raise TypeError("Each purity estimate must be a JSON object")

    estimate_id = _opt_str(raw.get("estimate_id"))
    if not estimate_id:
        raise ValueError("Purity estimate is missing non-empty 'estimate_id'")

    specimen = raw.get("specimen")
    if not isinstance(specimen, Mapping):
        raise TypeError(f"Estimate {estimate_id!r} field 'specimen' must be a JSON object")
    est_specimen_id = _opt_str(specimen.get("specimen_id"))
    if not est_specimen_id:
        raise ValueError(f"Estimate {estimate_id!r} specimen is missing non-empty 'specimen_id'")
    if est_specimen_id != record_specimen_id:
        raise ValueError(
            f"Estimate {estimate_id!r} specimen_id={est_specimen_id!r} "
            f"does not match record specimen_id={record_specimen_id!r}"
        )

    assay = str(raw.get("assay") or "").strip().lower()
    if assay not in VALID_ASSAYS:
        raise ValueError(f"Estimate {estimate_id!r} has invalid assay={raw.get('assay')!r}")
    expected_mod = ASSAY_TO_MODALITY[assay]
    modality = str(_opt_str(raw.get("modality")) or expected_mod).strip().lower()
    if modality not in VALID_MODALITIES:
        raise ValueError(f"Estimate {estimate_id!r} has invalid modality={raw.get('modality')!r}")
    if assay != "other" and modality != expected_mod:
        raise ValueError(
            f"Estimate {estimate_id!r} modality={modality!r} conflicts with assay={assay!r} "
            f"(expected {expected_mod!r})"
        )

    quantity = str(raw.get("quantity") or "").strip().lower()
    if quantity not in VALID_QUANTITIES:
        raise ValueError(f"Estimate {estimate_id!r} has invalid quantity={raw.get('quantity')!r}")
    expected_qty_mod = QUANTITY_TO_MODALITY.get(quantity)
    if expected_qty_mod is not None and modality != expected_qty_mod:
        raise ValueError(
            f"Estimate {estimate_id!r} quantity={quantity!r} requires modality={expected_qty_mod!r}; "
            f"got modality={modality!r}"
        )

    units = str(raw.get("units") or "").strip().lower()
    if units not in VALID_UNITS:
        raise ValueError(f"Estimate {estimate_id!r} has invalid units={raw.get('units')!r}")

    unc = raw.get("uncertainty")
    if not isinstance(unc, Mapping):
        raise TypeError(f"Estimate {estimate_id!r} field 'uncertainty' must be a JSON object")
    unc_status = str(unc.get("status") or "").strip().lower()
    if unc_status not in VALID_UNCERTAINTY_STATUSES:
        raise ValueError(
            f"Estimate {estimate_id!r} uncertainty.status must be one of {VALID_UNCERTAINTY_STATUSES}; "
            f"got {unc.get('status')!r}"
        )
    unc_lo = _opt_float(unc.get("lower"), field_name=f"{estimate_id}.uncertainty.lower")
    unc_hi = _opt_float(unc.get("upper"), field_name=f"{estimate_id}.uncertainty.upper")
    unc_conf = _opt_float(
        unc.get("confidence_level"), field_name=f"{estimate_id}.uncertainty.confidence_level"
    )
    itype = _opt_str(unc.get("interval_type"))
    if itype is not None:
        itype = itype.lower()
        if itype not in VALID_INTERVAL_TYPES:
            raise ValueError(
                f"Estimate {estimate_id!r} uncertainty.interval_type must be one of "
                f"{VALID_INTERVAL_TYPES}; got {unc.get('interval_type')!r}"
            )
    raw_is_cal = unc.get("is_calibrated_ci", False)
    if raw_is_cal is None:
        is_cal = False
    elif isinstance(raw_is_cal, bool):
        is_cal = raw_is_cal
    else:
        raise TypeError(
            f"Estimate {estimate_id!r} uncertainty.is_calibrated_ci must be a JSON boolean "
            f"(true/false), got {type(raw_is_cal).__name__}: {raw_is_cal!r}"
        )

    if unc_status == "interval":
        if unc_lo is None or unc_hi is None:
            raise ValueError(
                f"Estimate {estimate_id!r} uncertainty.status='interval' requires lower and upper bounds"
            )
        if not (0.0 <= unc_lo <= unc_hi <= 1.0):
            raise ValueError(
                f"Estimate {estimate_id!r} uncertainty bounds must satisfy "
                f"0.0 <= lower <= upper <= 1.0; got [{unc_lo}, {unc_hi}]"
            )
        if itype is None:
            raise ValueError(
                f"Estimate {estimate_id!r} uncertainty.status='interval' requires interval_type"
            )
        if itype in NON_CALIBRATED_INTERVAL_TYPES and is_cal:
            raise ValueError(
                f"Estimate {estimate_id!r} interval_type={itype!r} is not a calibrated confidence "
                f"interval and cannot set is_calibrated_ci=True"
            )
        if unc_conf is not None and not (0.0 < unc_conf < 1.0):
            raise ValueError(
                f"Estimate {estimate_id!r} confidence_level must be in (0.0, 1.0); got {unc_conf!r}"
            )
    else:
        if unc_lo is not None or unc_hi is not None:
            raise ValueError(
                f"Estimate {estimate_id!r} uncertainty.status={unc_status!r} must not carry bounds"
            )
        if is_cal:
            raise ValueError(
                f"Estimate {estimate_id!r} uncertainty.status={unc_status!r} cannot set is_calibrated_ci=True"
            )

    point_estimate = _opt_float(raw.get("point_estimate"), field_name=f"{estimate_id}.point_estimate")
    if point_estimate is not None:
        if not (0.0 <= point_estimate <= 1.0):
            raise ValueError(
                f"Estimate {estimate_id!r} point_estimate must be in [0.0, 1.0]; got {point_estimate!r}"
            )
        if unc_status == "interval":
            assert unc_lo is not None and unc_hi is not None
            if point_estimate < unc_lo - 1e-9 or point_estimate > unc_hi + 1e-9:
                raise ValueError(
                    f"Estimate {estimate_id!r} point_estimate ({point_estimate}) must lie within "
                    f"uncertainty interval [{unc_lo}, {unc_hi}]"
                )
    elif unc_status not in ("unavailable", "not_applicable"):
        raise ValueError(
            f"Estimate {estimate_id!r} has missing point_estimate (null) and requires "
            f"uncertainty.status='unavailable' or 'not_applicable'; got {unc_status!r}"
        )

    method = raw.get("method")
    if not isinstance(method, Mapping):
        raise TypeError(f"Estimate {estimate_id!r} field 'method' must be a JSON object")
    method_name = _opt_str(method.get("name"))
    if not method_name:
        raise ValueError(f"Estimate {estimate_id!r} method is missing non-empty 'name'")
    method_version = _opt_str(method.get("version"))

    qc_raw = raw.get("qc")
    if qc_raw is None:
        qc_status = "unknown"
        qc_flags: tuple[str, ...] = ()
        qc_caveats: tuple[str, ...] = ()
    else:
        if not isinstance(qc_raw, Mapping):
            raise TypeError(f"Estimate {estimate_id!r} field 'qc' must be a JSON object")
        qc_status = str(qc_raw.get("status") or "unknown").strip().lower()
        if qc_status not in VALID_QC_STATUSES:
            raise ValueError(
                f"Estimate {estimate_id!r} qc.status must be one of {VALID_QC_STATUSES}; "
                f"got {qc_raw.get('status')!r}"
            )
        qc_flags = _str_tuple(qc_raw.get("flags"))
        qc_caveats = _str_tuple(qc_raw.get("caveats"))

    return _ParsedEstimate(
        estimate_id=estimate_id,
        specimen_id=est_specimen_id,
        aliquot_id=_opt_str(specimen.get("aliquot_id")),
        fraction=_opt_str(specimen.get("fraction")),
        collection_timepoint=_opt_str(specimen.get("collection_timepoint")),
        anatomic_region=_opt_str(specimen.get("anatomic_region")),
        assay=assay,
        modality=modality,
        quantity=quantity,
        units=units,
        point_estimate=point_estimate,
        uncertainty_status=unc_status,
        uncertainty_lower=unc_lo,
        uncertainty_upper=unc_hi,
        interval_type=itype,
        confidence_level=unc_conf,
        is_calibrated_ci=is_cal,
        method_name=method_name,
        method_version=method_version,
        qc_status=qc_status,
        qc_flags=qc_flags,
        qc_caveats=qc_caveats,
    )


def _validate_record_mapping(
    payload: Mapping[str, Any],
) -> tuple[str, tuple[_ParsedEstimate, ...], tuple[dict[str, Any], ...]]:
    if not isinstance(payload, Mapping):
        raise TypeError("Purity evidence payload must be a JSON object")

    schema = _opt_str(payload.get("schema"))
    if schema != PURITY_EVIDENCE_SCHEMA:
        raise ValueError(
            f"Unsupported purity evidence schema={schema!r}; expected {PURITY_EVIDENCE_SCHEMA!r}"
        )
    raw_ver = payload.get("schema_version")
    if isinstance(raw_ver, bool) or raw_ver != PURITY_EVIDENCE_SCHEMA_VERSION:
        raise ValueError(
            f"Unsupported purity evidence schema_version={raw_ver!r}; "
            f"expected {PURITY_EVIDENCE_SCHEMA_VERSION}"
        )
    specimen_id = _opt_str(payload.get("specimen_id"))
    if not specimen_id:
        raise ValueError("Purity evidence record must have a non-empty 'specimen_id'")

    raw_estimates = payload.get("estimates")
    if not isinstance(raw_estimates, list):
        raise TypeError("Purity evidence field 'estimates' must be a JSON list")

    parsed: list[_ParsedEstimate] = []
    seen_ids: set[str] = set()
    for item in raw_estimates:
        est = _parse_estimate(item, record_specimen_id=specimen_id)
        if est.estimate_id in seen_ids:
            raise ValueError(f"Duplicate estimate_id {est.estimate_id!r} in purity evidence record")
        seen_ids.add(est.estimate_id)
        parsed.append(est)

    raw_conflicts = payload.get("conflicts") or []
    if not isinstance(raw_conflicts, list):
        raise TypeError("Purity evidence field 'conflicts' must be a JSON list")
    conflicts: list[dict[str, Any]] = []
    for item in raw_conflicts:
        if not isinstance(item, Mapping):
            raise TypeError("Each entry in 'conflicts' must be a JSON object")
        kind = _opt_str(item.get("kind"))
        summary = _opt_str(item.get("summary"))
        eids = _str_tuple(item.get("estimate_ids"))
        if not kind or not summary or not eids:
            raise ValueError("Each conflict must carry non-empty 'kind', 'estimate_ids', and 'summary'")
        conflicts.append({
            "kind": kind,
            "estimate_ids": list(eids),
            "max_difference": _opt_float(
                item.get("max_difference"), field_name="conflict.max_difference"
            ),
            "summary": summary,
        })

    return specimen_id, tuple(parsed), tuple(conflicts)


def _detect_conflicts(
    estimates: Sequence[_ParsedEstimate],
    *,
    discordance_threshold: float,
) -> list[dict[str, Any]]:
    usable = [e for e in estimates if e.point_estimate is not None and e.qc_status != "fail"]
    conflicts: list[dict[str, Any]] = []

    fractions = sorted({e.fraction for e in usable if e.fraction is not None})
    if len(fractions) > 1:
        frac_ests = [e for e in usable if e.fraction is not None]
        pts = [float(e.point_estimate) for e in frac_ests if e.point_estimate is not None]
        conflicts.append({
            "kind": "different_enrichment_fractions",
            "estimate_ids": [e.estimate_id for e in frac_ests],
            "max_difference": round(max(pts) - min(pts), 4) if len(pts) >= 2 else None,
            "summary": (
                f"Estimates span distinct enrichment/sorting fractions ({', '.join(fractions)}); "
                "do not pool or transfer purity across differently enriched aliquots."
            ),
        })

    by_aliquot_mod: dict[tuple[str | None, str | None, str], list[_ParsedEstimate]] = {}
    for est in usable:
        by_aliquot_mod.setdefault((est.aliquot_id, est.fraction, est.modality), []).append(est)
    for (aliquot_id, _fraction, modality), group in by_aliquot_mod.items():
        if len(group) < 2:
            continue
        pts = [float(e.point_estimate) for e in group if e.point_estimate is not None]
        diff = round(max(pts) - min(pts), 4)
        if diff >= discordance_threshold:
            conflicts.append({
                "kind": "same_aliquot_discordance",
                "estimate_ids": [e.estimate_id for e in group],
                "max_difference": diff,
                "summary": (
                    f"{modality.upper()} estimates on aliquot={aliquot_id or '<unspecified>'} "
                    f"disagree by {diff:.2f} (threshold {discordance_threshold:.2f})."
                ),
            })

    by_fraction: dict[str | None, list[_ParsedEstimate]] = {}
    for est in usable:
        by_fraction.setdefault(est.fraction, []).append(est)
    for fraction, group in by_fraction.items():
        modalities = sorted({e.modality for e in group})
        if len(modalities) < 2:
            continue
        pts = [float(e.point_estimate) for e in group if e.point_estimate is not None]
        diff = round(max(pts) - min(pts), 4)
        if diff >= discordance_threshold:
            conflicts.append({
                "kind": "cross_assay_discordance",
                "estimate_ids": [e.estimate_id for e in group],
                "max_difference": diff,
                "summary": (
                    f"Cross-assay estimates ({', '.join(modalities)}) for "
                    f"fraction={fraction or 'unsorted/unspecified'} disagree by {diff:.2f} "
                    "(assays measure distinct biological quantities and must not be averaged)."
                ),
            })

    return conflicts


def _matches_target(
    est: _ParsedEstimate,
    *,
    target_aliquot_id: str | None,
    target_fraction: str | None,
    target_timepoint: str | None,
    target_region: str | None,
) -> bool:
    return (
        (target_aliquot_id is None or est.aliquot_id == target_aliquot_id)
        and (target_fraction is None or est.fraction == target_fraction)
        and (target_timepoint is None or est.collection_timepoint == target_timepoint)
        and (target_region is None or est.anatomic_region == target_region)
    )


def _estimate_scope_key(est: _ParsedEstimate) -> tuple[str | None, str | None, str | None, str | None]:
    """Identify the biological sampling scope of a purity estimate (aliquot, fraction, timepoint, region)."""
    return (est.aliquot_id, est.fraction, est.collection_timepoint, est.anatomic_region)


def _format_scope_key(scope_key: tuple[str | None, str | None, str | None, str | None]) -> str:
    aid, frac, tp, reg = scope_key
    return (
        f"{aid or '<unspecified>'}"
        + (f" ({frac})" if frac else "")
        + (f" @{tp}" if tp else "")
        + (f" [{reg}]" if reg else "")
    )


def _method_rank(est: _ParsedEstimate, precedence: Sequence[str]) -> tuple[int, int, str]:
    m = est.method_name.lower()
    prec_lower = [str(p).strip().lower() for p in precedence]
    idx = prec_lower.index(m) if m in prec_lower else len(prec_lower)
    qc_rank = 0 if est.qc_status == "pass" else (1 if est.qc_status in ("unknown", "warn") else 2)
    return (idx, qc_rank, est.estimate_id)


@dataclass(frozen=True)
class ResolvedPurityEvidence:
    """Resolved tumor purity evidence ready for Vaxrank direct DNA CCF estimation.

    Attributes
    ----------
    status : str
        Selection outcome: ``"matched_dna_aliquot"`` or ``"rna_proxy_fallback"``.
    specimen_id : str
        Specimen identifier from the evidence record.
    aliquot_id : str
        Aliquot identifier of the selected estimate (``""`` if unspecified).
    fraction : str or None
        Enrichment/sorting fraction of the selected estimate, if recorded.
    estimate_id : str
        Selected ``estimate_id`` within the evidence record.
    tumor_purity : float
        Selected point purity estimate in ``(0.0, 1.0]``.
    purity_ci : tuple of (float, float) or None
        Lower and upper uncertainty bounds from the selected estimate, if an
        interval was supplied.
    purity_modality : str
        Modality tag passed to ``estimate_direct_dna_ccf``: ``"dna"`` or
        ``"rna_proxy"``.
    purity_source : str
        Human- and machine-readable provenance tag
        (``"<method>[@<version>]:<estimate_id>"``).
    assay : str
        Assay identifier from the selected estimate (e.g. ``"dna_wgs"``,
        ``"rna_bulk"``).
    quantity : str
        Biological quantity measured (e.g. ``"dna_tumor_cell_fraction"``,
        ``"rna_tumor_content_estimate"``).
    units : str
        Units of the measured quantity.
    interval_type : str or None
        Interval semantics (e.g. ``"calibrated_confidence_interval"`` vs.
        ``"model_range"``).
    is_calibrated_ci : bool
        True only when ``purity_ci`` is a calibrated statistical confidence or
        credible interval.
    allow_rna_purity_proxy : bool
        True when an RNA-derived purity proxy was explicitly authorized.
    qc_status : str
        QC status of the selected estimate.
    qc_flags : tuple of str
        QC flags attached to the selected estimate.
    qc_caveats : tuple of str
        Human-readable caveats attached to the selected estimate.
    conflicts : tuple of dict
        Detected and recorded conflicts across estimates in the record.
    warnings : tuple of str
        Consumer selection warnings (for example, cross-assay discordance or
        non-calibrated RNA proxy intervals).
    source_path : str or None
        Filesystem path from which the evidence record was loaded, if any.
    """

    status: str
    specimen_id: str
    aliquot_id: str
    fraction: str | None
    estimate_id: str
    tumor_purity: float
    purity_ci: tuple[float, float] | None
    purity_modality: str
    purity_source: str
    assay: str
    quantity: str
    units: str
    interval_type: str | None
    is_calibrated_ci: bool
    allow_rna_purity_proxy: bool
    qc_status: str = "unknown"
    qc_flags: tuple[str, ...] = field(default_factory=tuple)
    qc_caveats: tuple[str, ...] = field(default_factory=tuple)
    conflicts: tuple[dict[str, Any], ...] = field(default_factory=tuple)
    warnings: tuple[str, ...] = field(default_factory=tuple)
    source_path: str | None = None

    def to_direct_ccf_kwargs(self) -> dict[str, Any]:
        """Return keyword arguments for ``build_direct_dna_clonality_records``."""
        return {
            "tumor_purity": self.tumor_purity,
            "purity_source": self.purity_source,
            "purity_modality": self.purity_modality,
            "purity_ci": self.purity_ci,
            "allow_rna_purity_proxy": self.allow_rna_purity_proxy,
            "specimen_id": self.specimen_id,
            "aliquot_id": self.aliquot_id,
        }

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-serializable provenance summary dictionary."""
        return {
            "schema": PURITY_EVIDENCE_SCHEMA,
            "status": self.status,
            "specimen_id": self.specimen_id,
            "aliquot_id": self.aliquot_id or None,
            "fraction": self.fraction,
            "estimate_id": self.estimate_id,
            "value": self.tumor_purity,
            "ci": list(self.purity_ci) if self.purity_ci is not None else None,
            "modality": self.purity_modality,
            "source": self.purity_source,
            "assay": self.assay,
            "quantity": self.quantity,
            "units": self.units,
            "interval_type": self.interval_type,
            "is_calibrated_ci": self.is_calibrated_ci,
            "allow_rna_purity_proxy": self.allow_rna_purity_proxy,
            "qc_status": self.qc_status,
            "qc_flags": list(self.qc_flags),
            "qc_caveats": list(self.qc_caveats),
            "conflicts": list(self.conflicts),
            "warnings": list(self.warnings),
            "evidence_path": self.source_path,
        }


def load_purity_evidence_file(path: str | Path) -> dict[str, Any]:
    """Load and validate an ``openvax2.purity_evidence.v1`` JSON file.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to a JSON file conforming to ``openvax2.purity_evidence.v1``.

    Returns
    -------
    dict
        Validated raw JSON object payload.
    """
    file_path = Path(path)
    text = file_path.read_text(encoding="utf-8")
    payload = _json_loads_unique_keys(text, label=str(file_path))
    if not isinstance(payload, dict):
        raise TypeError(f"Purity evidence file {file_path} must contain a JSON object")
    _validate_record_mapping(payload)
    return payload


def resolve_purity_evidence(
    record_or_path: str | Path | Mapping[str, Any],
    *,
    target_aliquot_id: str | None = None,
    target_fraction: str | None = None,
    target_timepoint: str | None = None,
    target_region: str | None = None,
    allow_rna_purity_proxy: bool = False,
    conflict_policy: str = "fail_ambiguous",
    discordance_threshold: float = 0.15,
    preferred_dna_methods: Sequence[str] = DEFAULT_DNA_METHOD_PRECEDENCE,
) -> ResolvedPurityEvidence:
    """Resolve an ``openvax2.purity_evidence.v1`` record for direct DNA CCF estimation.

    Selection policy:
    1. Prefer a matched DNA aliquot estimate (``modality == "dna"``).
    2. Refuse ambiguous multi-aliquot or differently enriched DNA estimates
       unless disambiguated with ``target_aliquot_id`` / ``target_fraction``.
    3. Refuse discordant same-aliquot DNA estimates under
       ``conflict_policy="fail_ambiguous"`` rather than silently averaging.
    4. Fall back to an RNA-derived purity proxy only when
       ``allow_rna_purity_proxy=True``, preserving its quantity, units,
       interval calibration flag, and caveats for CCF sensitivity propagation.

    Parameters
    ----------
    record_or_path : str, pathlib.Path, or Mapping
        Path to an ``openvax2.purity_evidence.v1`` JSON file or an in-memory
        mapping with that schema.
    target_aliquot_id : str, optional
        Aliquot identifier to match (e.g. from the tumor DNA library).
    target_fraction : str, optional
        Enrichment/sorting fraction to match (e.g. ``"unsorted_bulk"`` or
        ``"epcam_enriched"``).
    target_timepoint : str, optional
        Collection timepoint to match.
    target_region : str, optional
        Anatomic region to match.
    allow_rna_purity_proxy : bool, default False
        Explicitly authorize RNA-derived tumor content as a fallback proxy when
        no matched DNA purity estimate is available.
    conflict_policy : {"fail_ambiguous", "precedence"}, default "fail_ambiguous"
        How to handle discordant estimates within the same aliquot and modality.
    discordance_threshold : float, default 0.15
        Absolute purity difference above which estimates are flagged as
        discordant.
    preferred_dna_methods : sequence of str, optional
        Caller precedence order used to pick among concordant DNA estimates (or
        when ``conflict_policy="precedence"``).

    Returns
    -------
    ResolvedPurityEvidence
        Resolved purity estimate and provenance metadata.
    """
    policy_norm = str(conflict_policy or "fail_ambiguous").strip().lower()
    if policy_norm not in VALID_CONFLICT_POLICIES:
        raise ValueError(
            f"conflict_policy must be one of {VALID_CONFLICT_POLICIES}; got {conflict_policy!r}"
        )

    source_path: str | None = None
    if isinstance(record_or_path, (str, Path)):
        source_path = str(record_or_path)
        payload: Mapping[str, Any] = load_purity_evidence_file(record_or_path)
    elif isinstance(record_or_path, Mapping):
        payload = record_or_path
    else:
        raise TypeError(
            "record_or_path must be a file path or mapping, "
            f"got {type(record_or_path).__name__}"
        )

    specimen_id, estimates, recorded_conflicts = _validate_record_mapping(payload)

    t_aliquot = _opt_str(target_aliquot_id)
    t_fraction = _opt_str(target_fraction)
    t_timepoint = _opt_str(target_timepoint)
    t_region = _opt_str(target_region)

    detected_conflicts = _detect_conflicts(
        estimates, discordance_threshold=float(discordance_threshold)
    )
    existing_keys = {(c["kind"], tuple(c["estimate_ids"])) for c in detected_conflicts}
    for conflict in recorded_conflicts:
        key = (conflict["kind"], tuple(conflict["estimate_ids"]))
        if key not in existing_keys:
            detected_conflicts.append(conflict)

    usable = [e for e in estimates if e.is_usable_for_ccf]
    if not usable:
        raise ValueError(
            f"Purity evidence record for specimen {specimen_id!r} contains no usable tumor "
            "purity estimate with positive point_estimate and non-failed QC "
            "(missing estimates are never coerced to 0.0)."
        )

    warnings_list: list[str] = []
    dna_usable = [e for e in usable if e.modality == "dna"]
    dna_matched = [
        e
        for e in dna_usable
        if _matches_target(
            e,
            target_aliquot_id=t_aliquot,
            target_fraction=t_fraction,
            target_timepoint=t_timepoint,
            target_region=t_region,
        )
    ]

    if dna_matched:
        distinct_dna_scopes = {_estimate_scope_key(e) for e in dna_matched}
        if len(distinct_dna_scopes) > 1:
            aliquot_desc = ", ".join(
                _format_scope_key(scope_key)
                for scope_key in sorted(
                    distinct_dna_scopes,
                    key=lambda item: tuple(x or "" for x in item),
                )
            )
            raise ValueError(
                f"Ambiguous DNA purity aliquots/timepoints/regions in specimen {specimen_id!r}: "
                f"{aliquot_desc}. Specify --purity-aliquot-id (or target_aliquot_id / "
                "target_fraction / target_timepoint / target_region) so differently scoped "
                "estimates are never conflated."
            )

        pts = [float(e.point_estimate) for e in dna_matched if e.point_estimate is not None]
        if (
            len(dna_matched) > 1
            and (max(pts) - min(pts)) >= discordance_threshold
            and policy_norm == "fail_ambiguous"
        ):
            raise ValueError(
                f"Matched DNA purity estimates in specimen {specimen_id!r} disagree by "
                f"{max(pts) - min(pts):.2f} ({[e.estimate_id for e in dna_matched]}); "
                "refusing silent averaging across discordant DNA callers."
            )

        chosen = min(dna_matched, key=lambda e: _method_rank(e, preferred_dna_methods))
        assert chosen.point_estimate is not None
        if any(c["kind"] == "cross_assay_discordance" for c in detected_conflicts):
            warnings_list.append(
                "Cross-assay purity discordance detected; selected matched DNA aliquot "
                "without averaging across assays."
            )
        if chosen.interval is not None and not chosen.is_calibrated_ci:
            warnings_list.append(
                f"Selected DNA purity interval ({chosen.interval_type}) is not a calibrated "
                "confidence interval."
            )
        return ResolvedPurityEvidence(
            status="matched_dna_aliquot",
            specimen_id=specimen_id,
            aliquot_id=chosen.aliquot_id or "",
            fraction=chosen.fraction,
            estimate_id=chosen.estimate_id,
            tumor_purity=chosen.point_estimate,
            purity_ci=chosen.interval,
            purity_modality="dna",
            purity_source=chosen.purity_source_label,
            assay=chosen.assay,
            quantity=chosen.quantity,
            units=chosen.units,
            interval_type=chosen.interval_type,
            is_calibrated_ci=chosen.is_calibrated_ci,
            allow_rna_purity_proxy=False,
            qc_status=chosen.qc_status,
            qc_flags=chosen.qc_flags,
            qc_caveats=chosen.qc_caveats,
            conflicts=tuple(detected_conflicts),
            warnings=tuple(warnings_list),
            source_path=source_path,
        )

    if dna_usable:
        available = ", ".join(
            sorted({
                f"{e.aliquot_id or '<unspecified>'}"
                + f" (fraction={e.fraction or '<unspecified>'}, "
                + f"timepoint={e.collection_timepoint or '<unspecified>'}, "
                + f"region={e.anatomic_region or '<unspecified>'})"
                for e in dna_usable
            })
        )
        raise ValueError(
            f"No DNA purity estimate in specimen {specimen_id!r} matched "
            f"target_aliquot_id={t_aliquot!r}, target_fraction={t_fraction!r}, "
            f"target_timepoint={t_timepoint!r}, target_region={t_region!r} "
            f"(available DNA aliquots: {available}); refusing to silently borrow DNA purity "
            "from a differently scoped aliquot."
        )

    rna_usable = [e for e in usable if e.modality == "rna"]
    if rna_usable:
        if not allow_rna_purity_proxy:
            raise ValueError(
                f"Purity evidence record for specimen {specimen_id!r} contains only RNA-derived "
                "tumor content estimates (not DNA tumor cell fraction). Pass "
                "--allow-rna-purity-proxy (or allow_rna_purity_proxy=True) to explicitly opt "
                "in to RNA-proxy fallback with uncertainty propagation."
            )

        # Preserve explicit specimen scope restrictions (fraction, timepoint,
        # region) through RNA-proxy fallback (#1181). Only aliquot ID may
        # differ between DNA and RNA aliquots within an already matched scope.
        rna_scope_matched = [
            e
            for e in rna_usable
            if _matches_target(
                e,
                target_aliquot_id=None,
                target_fraction=t_fraction,
                target_timepoint=t_timepoint,
                target_region=t_region,
            )
        ]
        if not rna_scope_matched:
            available = ", ".join(
                sorted({
                    f"{e.aliquot_id or '<unspecified>'}"
                    + f" (fraction={e.fraction or '<unspecified>'}, "
                    + f"timepoint={e.collection_timepoint or '<unspecified>'}, "
                    + f"region={e.anatomic_region or '<unspecified>'})"
                    for e in rna_usable
                })
            )
            raise ValueError(
                f"No RNA purity proxy estimate in specimen {specimen_id!r} matched "
                f"target_fraction={t_fraction!r}, target_timepoint={t_timepoint!r}, "
                f"target_region={t_region!r} (available RNA estimates: {available}); "
                "refusing to bypass explicit specimen scope constraints."
            )

        if t_aliquot is None:
            rna_pool = rna_scope_matched
        else:
            rna_exact = [e for e in rna_scope_matched if e.aliquot_id == t_aliquot]
            if rna_exact:
                rna_pool = rna_exact
            else:
                distinct_rna_scopes = {_estimate_scope_key(e) for e in rna_scope_matched}
                if len(distinct_rna_scopes) == 1:
                    rna_pool = rna_scope_matched
                    warnings_list.append(
                        f"RNA proxy estimate {rna_scope_matched[0].estimate_id!r} comes from aliquot "
                        f"{rna_scope_matched[0].aliquot_id!r} (distinct from requested target aliquot "
                        f"{t_aliquot!r})."
                    )
                else:
                    raise ValueError(
                        f"Multiple RNA aliquots/fractions/timepoints/regions exist in specimen "
                        f"{specimen_id!r} within the matched scope and none matched "
                        f"target_aliquot_id={t_aliquot!r}; specify --purity-aliquot-id (or "
                        "target_timepoint / target_region) to select an unambiguous RNA proxy."
                    )

        if len({_estimate_scope_key(e) for e in rna_pool}) > 1:
            raise ValueError(
                f"Multiple RNA aliquots/fractions/timepoints/regions match in specimen "
                f"{specimen_id!r}; specify --purity-aliquot-id (or target_aliquot_id / "
                "target_fraction / target_timepoint / target_region) so differently scoped "
                "estimates are never conflated."
            )

        pts = [float(e.point_estimate) for e in rna_pool if e.point_estimate is not None]
        if (
            len(rna_pool) > 1
            and (max(pts) - min(pts)) >= discordance_threshold
            and policy_norm == "fail_ambiguous"
        ):
            raise ValueError(
                f"RNA purity proxy estimates in specimen {specimen_id!r} disagree by "
                f"{max(pts) - min(pts):.2f}; refusing silent averaging."
            )

        chosen = min(
            rna_pool,
            key=lambda e: (
                0 if e.qc_status == "pass" else (1 if e.qc_status in ("unknown", "warn") else 2),
                0 if e.interval is not None else 1,
                e.estimate_id,
            ),
        )
        assert chosen.point_estimate is not None
        warnings_list.append(
            f"Using RNA-derived tumor content proxy ({chosen.quantity}, units={chosen.units}) "
            f"for DNA CCF estimation because allow_rna_purity_proxy=True; RNA tumor content "
            "is not identical to DNA cellularity."
        )
        if chosen.interval is not None and not chosen.is_calibrated_ci:
            warnings_list.append(
                f"RNA proxy interval ({chosen.interval_type}) is not a calibrated confidence "
                "interval; CCF bounds reflect sensitivity across the reported purity range."
            )
        elif chosen.interval is None:
            warnings_list.append(
                "RNA proxy lacks a quantitative uncertainty interval; direct DNA CCF will "
                "propagate a conservative fallback purity uncertainty band."
            )

        return ResolvedPurityEvidence(
            status="rna_proxy_fallback",
            specimen_id=specimen_id,
            aliquot_id=chosen.aliquot_id or "",
            fraction=chosen.fraction,
            estimate_id=chosen.estimate_id,
            tumor_purity=chosen.point_estimate,
            purity_ci=chosen.interval,
            purity_modality="rna_proxy",
            purity_source=chosen.purity_source_label,
            assay=chosen.assay,
            quantity=chosen.quantity,
            units=chosen.units,
            interval_type=chosen.interval_type,
            is_calibrated_ci=chosen.is_calibrated_ci,
            allow_rna_purity_proxy=True,
            qc_status=chosen.qc_status,
            qc_flags=chosen.qc_flags,
            qc_caveats=chosen.qc_caveats,
            conflicts=tuple(detected_conflicts),
            warnings=tuple(warnings_list),
            source_path=source_path,
        )

    modalities_seen = ", ".join(sorted({e.modality for e in usable}))
    raise ValueError(
        f"Purity evidence record for specimen {specimen_id!r} contains only non-DNA/non-RNA "
        f"estimates (modalities: {modalities_seen}); no matched DNA purity (or opted-in RNA "
        "proxy) is available for direct DNA CCF estimation."
    )
