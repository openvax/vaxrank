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

"""Unified per-assay observation model across specimens, regions, aliquots & timepoints (#993).

Reconciles longitudinal bulk DNA, bulk RNA, short-read scRNA, and barcoded long-read RNA
observations without conflating assays, double-counting repeated pipelines over one library,
or inflating biological region denominators when sorted/enriched aliquots derive from the
same specimen/region.
"""

from __future__ import annotations

from collections import OrderedDict, defaultdict
import csv
from dataclasses import dataclass
import json
import math
from pathlib import Path
from typing import Any

from .longitudinal_support import _timepoint_sort_key


OBS_STATE_DETECTED = "detected"
OBS_STATE_BELOW_THRESHOLD = "assessed_below_threshold"
OBS_STATE_UNASSESSED = "unassessed"
OBS_STATE_DISCORDANT = "discordant"

VALID_OBS_STATES = frozenset({
    OBS_STATE_DETECTED,
    OBS_STATE_BELOW_THRESHOLD,
    OBS_STATE_UNASSESSED,
    OBS_STATE_DISCORDANT,
})

VALID_TARGET_RESOLUTIONS = frozenset({
    "gene",
    "transcript",
    "allele",
    "junction",
    "exact_window",
    "shared_sequence",
    "unknown",
})

CANONICAL_ASSAYS = {
    "dna": "bulk_dna",
    "wes": "bulk_dna",
    "wgs": "bulk_dna",
    "bulk_dna": "bulk_dna",
    "rna": "bulk_rna",
    "bulk_rna": "bulk_rna",
    "bulk_short_read": "bulk_rna",
    "bulk_long_read": "bulk_rna",
    "scrna": "scrna_short_read",
    "scrna_short_read": "scrna_short_read",
    "short_read_5prime": "scrna_short_read",
    "short_read_3prime": "scrna_short_read",
    "smartseq2": "scrna_short_read",
    "scrna_generic": "scrna_short_read",
    "scrna_long_read": "scrna_long_read",
    "long_read_ont": "scrna_long_read",
    "long_read_pacbio": "scrna_long_read",
}

DEFAULT_MIN_POWER_BY_ASSAY = {
    "bulk_dna": 10.0,         # >= 10 DNA reads at locus
    "bulk_rna": 10.0,         # >= 10 RNA reads/fragments or explicit expression table
    "scrna_short_read": 5.0,  # >= 5 covered/assessed malignant cells
    "scrna_long_read": 5.0,   # >= 5 covered/assessed malignant cells
}

UNSORTED_FRACTIONS = frozenset({"", "unsorted", "bulk", "whole", "whole_tumor"})


def normalize_assay_name(assay: str | None) -> str:
    raw = str(assay or "").strip()
    if not raw:
        return "unknown"
    return CANONICAL_ASSAYS.get(raw.lower(), raw.lower())


def _opt_float(val: Any) -> float | None:
    if val is None or isinstance(val, bool):
        return None
    if isinstance(val, (int, float)):
        f = float(val)
        return f if math.isfinite(f) else None
    text = str(val).strip()
    if not text or text.lower() in {"na", "nan", "none", "null", "."}:
        return None
    try:
        f = float(text)
    except ValueError:
        return None
    return f if math.isfinite(f) else None


def _opt_int(val: Any) -> int | None:
    f = _opt_float(val)
    return int(round(f)) if f is not None else None


def _opt_bool(val: Any) -> bool | None:
    if val is None:
        return None
    if isinstance(val, bool):
        return val
    text = str(val).strip().lower()
    if text in {"true", "1", "yes"}:
        return True
    if text in {"false", "0", "no"}:
        return False
    return None


@dataclass(frozen=True)
class AssayObservation:
    """One atomic per-assay observation with full specimen/region/aliquot/pipeline provenance."""

    target_id: str
    assay: str = "unknown"
    target_resolution: str = "unknown"
    measurement_type: str = ""
    patient_id: str = ""
    timepoint: str = ""
    timepoint_order: int | None = None
    region_id: str = ""
    specimen_id: str = ""
    aliquot_id: str = ""
    sorted_fraction: str = ""
    library_id: str = ""
    pipeline_group: str = ""
    source_receipt: str = ""
    value: float | None = None
    numerator: float | None = None
    denominator: float | None = None
    unit: str = ""
    coverage_or_power: float | None = None
    adequately_powered: bool | None = None
    threshold: float | None = None
    ci_lower: float | None = None
    ci_upper: float | None = None
    explicit_state: str = ""
    presence_only_ccf_unknown: bool = False
    uncertainty_notes: tuple[str, ...] = ()

    def __post_init__(self):
        if not str(self.target_id or "").strip():
            raise ValueError("AssayObservation requires a non-empty target_id")
        res = str(self.target_resolution or "unknown").strip().lower() or "unknown"
        if res not in VALID_TARGET_RESOLUTIONS:
            raise ValueError(
                f"Invalid target_resolution {res!r}; expected one of {sorted(VALID_TARGET_RESOLUTIONS)}"
            )
        object.__setattr__(self, "target_resolution", res)
        object.__setattr__(self, "assay", normalize_assay_name(self.assay))
        if self.explicit_state and self.explicit_state not in VALID_OBS_STATES:
            raise ValueError(f"Invalid explicit_state {self.explicit_state!r}")

    @property
    def biological_region_key(self) -> str:
        """Biological region identity: enriched aliquots of the same region/specimen stay grouped."""
        if self.region_id:
            return self.region_id
        if self.specimen_id:
            return self.specimen_id
        if self.library_id:
            return self.library_id
        return "unknown_region"

    @property
    def is_enriched_aliquot(self) -> bool:
        return str(self.sorted_fraction or "").strip().lower() not in UNSORTED_FRACTIONS

    @property
    def is_explicit_zero(self) -> bool:
        if self.value is not None and self.value == 0.0:
            return True
        if self.numerator is not None and self.numerator == 0.0:
            return True
        return False

    @property
    def effective_power(self) -> float | None:
        if self.coverage_or_power is not None:
            return self.coverage_or_power
        if self.denominator is not None:
            return self.denominator
        return None

    def is_adequately_powered(self, min_power: float | None = None) -> bool:
        if self.adequately_powered is not None:
            return bool(self.adequately_powered)
        if self.explicit_state == OBS_STATE_UNASSESSED:
            return False
        power = self.effective_power
        if power is None:
            # Explicit scalar expression (e.g. TPM with no read denominator) with a measured value
            if self.value is not None and self.assay == "bulk_rna" and self.unit.upper() in {"TPM", "FPKM", "CPM"}:
                return True
            return False
        cutoff = (
            float(min_power)
            if min_power is not None
            else DEFAULT_MIN_POWER_BY_ASSAY.get(self.assay, 1.0)
        )
        return float(power) >= cutoff

    def resolved_state(self, min_power: float | None = None) -> str:
        """Classify this single observation into detected / below_threshold / unassessed / discordant."""
        if self.explicit_state in VALID_OBS_STATES:
            return self.explicit_state

        # Presence-only alt reads with missing CCF still supports detection (#992)
        if self.presence_only_ccf_unknown and self.numerator is not None and self.numerator > 0:
            return OBS_STATE_DETECTED

        measured = self.value if self.value is not None else self.numerator
        if measured is None:
            return OBS_STATE_UNASSESSED

        thresh = self.threshold if self.threshold is not None else 0.0
        # Positive threshold uses >=; zero threshold uses > 0 (so explicit 0 is below threshold!)
        passed = (measured >= thresh) if thresh > 0.0 else (measured > 0.0)
        if passed:
            return OBS_STATE_DETECTED
        if self.is_adequately_powered(min_power=min_power):
            return OBS_STATE_BELOW_THRESHOLD
        return OBS_STATE_UNASSESSED

    def to_dict(self) -> dict[str, Any]:
        return OrderedDict([
            ("target_id", self.target_id),
            ("assay", self.assay),
            ("target_resolution", self.target_resolution),
            ("measurement_type", self.measurement_type),
            ("patient_id", self.patient_id),
            ("timepoint", self.timepoint),
            ("timepoint_order", self.timepoint_order),
            ("region_id", self.region_id),
            ("specimen_id", self.specimen_id),
            ("aliquot_id", self.aliquot_id),
            ("sorted_fraction", self.sorted_fraction),
            ("library_id", self.library_id),
            ("pipeline_group", self.pipeline_group),
            ("source_receipt", self.source_receipt),
            ("value", self.value),
            ("numerator", self.numerator),
            ("denominator", self.denominator),
            ("unit", self.unit),
            ("coverage_or_power", self.coverage_or_power),
            ("adequately_powered", self.adequately_powered),
            ("threshold", self.threshold),
            ("ci_lower", self.ci_lower),
            ("ci_upper", self.ci_upper),
            ("explicit_state", self.explicit_state),
            ("presence_only_ccf_unknown", self.presence_only_ccf_unknown),
            ("uncertainty_notes", list(self.uncertainty_notes)),
        ])

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> AssayObservation:
        notes = data.get("uncertainty_notes") or ()
        if isinstance(notes, str):
            notes = tuple(s.strip() for s in notes.split(";") if s.strip())
        else:
            notes = tuple(str(s) for s in notes if str(s).strip())
        return cls(
            target_id=str(data.get("target_id") or ""),
            assay=str(data.get("assay") or "unknown"),
            target_resolution=str(data.get("target_resolution") or "unknown"),
            measurement_type=str(data.get("measurement_type") or ""),
            patient_id=str(data.get("patient_id") or ""),
            timepoint=str(data.get("timepoint") or ""),
            timepoint_order=_opt_int(data.get("timepoint_order")),
            region_id=str(data.get("region_id") or ""),
            specimen_id=str(data.get("specimen_id") or ""),
            aliquot_id=str(data.get("aliquot_id") or ""),
            sorted_fraction=str(data.get("sorted_fraction") or ""),
            library_id=str(data.get("library_id") or ""),
            pipeline_group=str(data.get("pipeline_group") or ""),
            source_receipt=str(data.get("source_receipt") or ""),
            value=_opt_float(data.get("value")),
            numerator=_opt_float(data.get("numerator")),
            denominator=_opt_float(data.get("denominator")),
            unit=str(data.get("unit") or ""),
            coverage_or_power=_opt_float(data.get("coverage_or_power")),
            adequately_powered=_opt_bool(data.get("adequately_powered")),
            threshold=_opt_float(data.get("threshold")),
            ci_lower=_opt_float(data.get("ci_lower")),
            ci_upper=_opt_float(data.get("ci_upper")),
            explicit_state=str(data.get("explicit_state") or ""),
            presence_only_ccf_unknown=bool(_opt_bool(data.get("presence_only_ccf_unknown")) or False),
            uncertainty_notes=notes,
        )


def _timepoint_ordering(tp: str, order_map: dict[str, int]) -> tuple:
    if tp in order_map:
        return (0, order_map[tp], _timepoint_sort_key(tp))
    return (1, 0, _timepoint_sort_key(tp))


def reconcile_library_observations(
    observations: list[AssayObservation],
    *,
    min_power: float | None = None,
) -> dict[str, Any]:
    """Reconcile repeat pipelines / technical replicates over ONE library without double-counting."""
    states = [obs.resolved_state(min_power=min_power) for obs in observations]
    state_set = set(states)
    pipelines = sorted({obs.pipeline_group or "default" for obs in observations})
    notes: list[str] = []
    for obs in observations:
        for note in obs.uncertainty_notes:
            if note not in notes:
                notes.append(note)

    presence_only_ccf_unknown = any(obs.presence_only_ccf_unknown for obs in observations)
    explicit_zero = any(obs.is_explicit_zero for obs in observations) and OBS_STATE_DETECTED not in state_set

    if OBS_STATE_DISCORDANT in state_set or (
        OBS_STATE_DETECTED in state_set and OBS_STATE_BELOW_THRESHOLD in state_set
    ):
        resolved = OBS_STATE_DISCORDANT
        rule = "pipeline_discordance" if len(pipelines) > 1 else "replicate_discordance"
        notes.append(f"conflicting_pipelines:{','.join(pipelines)}")
    elif OBS_STATE_DETECTED in state_set:
        resolved = OBS_STATE_DETECTED
        rule = "library_pipeline_consensus" if len(observations) > 1 else "single_observation"
    elif OBS_STATE_BELOW_THRESHOLD in state_set:
        resolved = OBS_STATE_BELOW_THRESHOLD
        rule = "library_pipeline_consensus" if len(observations) > 1 else "single_observation"
    else:
        resolved = OBS_STATE_UNASSESSED
        rule = "unpowered_or_missing"

    values = [obs.value for obs in observations if obs.value is not None]
    numerators = [obs.numerator for obs in observations if obs.numerator is not None]
    ci_lows = [obs.ci_lower for obs in observations if obs.ci_lower is not None]
    ci_highs = [obs.ci_upper for obs in observations if obs.ci_upper is not None]
    if len(values) > 1 and min(values) != max(values):
        ci_lows.append(min(values))
        ci_highs.append(max(values))

    representative_value = (
        max(values) if values else (max(numerators) if numerators else None)
    )
    return dict(
        state=resolved,
        resolution_rule=rule,
        pipelines=pipelines,
        library_id=observations[0].library_id,
        aliquot_id=observations[0].aliquot_id,
        sorted_fraction=observations[0].sorted_fraction,
        is_enriched_aliquot=any(obs.is_enriched_aliquot for obs in observations),
        representative_value=representative_value,
        explicit_zero=explicit_zero,
        presence_only_ccf_unknown=presence_only_ccf_unknown,
        ci_lower=min(ci_lows) if ci_lows else None,
        ci_upper=max(ci_highs) if ci_highs else None,
        uncertainty_notes=notes,
        contributing_observations=[obs.to_dict() for obs in observations],
    )


def resolve_region_timepoint(
    observations: list[AssayObservation],
    *,
    min_power: float | None = None,
) -> dict[str, Any]:
    """Resolve one biological region x timepoint x target x assay x measurement_type.

    Groups repeat pipelines per library first, then combines aliquots/sorted fractions
    from the same biological region without adding extra biological regions.
    """
    by_lib: dict[tuple[str, str, str], list[AssayObservation]] = defaultdict(list)
    for obs in observations:
        lib_key = (obs.specimen_id, obs.aliquot_id, obs.library_id)
        by_lib[lib_key].append(obs)

    lib_resolutions = [
        reconcile_library_observations(group, min_power=min_power)
        for _k, group in sorted(by_lib.items())
    ]

    states = {lr["state"] for lr in lib_resolutions}
    unsorted_states = {lr["state"] for lr in lib_resolutions if not lr["is_enriched_aliquot"]}
    enriched_states = {lr["state"] for lr in lib_resolutions if lr["is_enriched_aliquot"]}

    notes: list[str] = []
    for lr in lib_resolutions:
        for n in lr["uncertainty_notes"]:
            if n not in notes:
                notes.append(n)

    if OBS_STATE_DISCORDANT in states:
        region_state = OBS_STATE_DISCORDANT
        rule = "library_discordance_retained"
    elif OBS_STATE_DETECTED in states and OBS_STATE_BELOW_THRESHOLD in states:
        # Enriched/sorted fraction detecting what unsorted bulk missed is expected purity enrichment
        if OBS_STATE_DETECTED in enriched_states and OBS_STATE_DETECTED not in unsorted_states:
            region_state = OBS_STATE_DETECTED
            rule = "enriched_aliquot_detected_same_region"
            notes.append("detected_in_enriched_aliquot_only")
        else:
            region_state = OBS_STATE_DISCORDANT
            rule = "within_region_aliquot_discordance"
            notes.append("conflicting_aliquots_same_region")
    elif OBS_STATE_DETECTED in states:
        region_state = OBS_STATE_DETECTED
        rule = (
            "multi_aliquot_same_region_consensus"
            if len(lib_resolutions) > 1
            else lib_resolutions[0]["resolution_rule"]
        )
    elif OBS_STATE_BELOW_THRESHOLD in states:
        region_state = OBS_STATE_BELOW_THRESHOLD
        rule = (
            "multi_aliquot_same_region_consensus"
            if len(lib_resolutions) > 1
            else lib_resolutions[0]["resolution_rule"]
        )
    else:
        region_state = OBS_STATE_UNASSESSED
        rule = "region_unassessed"

    vals = [lr["representative_value"] for lr in lib_resolutions if lr["representative_value"] is not None]
    ci_lows = [lr["ci_lower"] for lr in lib_resolutions if lr["ci_lower"] is not None]
    ci_highs = [lr["ci_upper"] for lr in lib_resolutions if lr["ci_upper"] is not None]
    aliquots = sorted({lr["aliquot_id"] or lr["sorted_fraction"] or "bulk" for lr in lib_resolutions})

    return dict(
        region_key=observations[0].biological_region_key,
        state=region_state,
        resolution_rule=rule,
        aliquots=aliquots,
        library_count=len(lib_resolutions),
        explicit_zero=all(lr["explicit_zero"] for lr in lib_resolutions)
        and region_state == OBS_STATE_BELOW_THRESHOLD,
        presence_only_ccf_unknown=any(lr["presence_only_ccf_unknown"] for lr in lib_resolutions),
        value=max(vals) if vals else None,
        ci_lower=min(ci_lows) if ci_lows else None,
        ci_upper=max(ci_highs) if ci_highs else None,
        uncertainty_notes=notes,
        libraries=lib_resolutions,
    )


class UnifiedObservationBundle:
    """Lossless, replayable container of per-assay longitudinal observations (#993)."""

    SCHEMA_VERSION = "vaxrank.longitudinal_observations.v1"

    def __init__(self, observations: list[AssayObservation] | tuple[AssayObservation, ...] = ()):
        self.observations: tuple[AssayObservation, ...] = tuple(observations)

    def _timepoint_order_map(self) -> dict[str, int]:
        order_map: dict[str, int] = {}
        for obs in self.observations:
            if obs.timepoint and obs.timepoint_order is not None:
                if obs.timepoint in order_map and order_map[obs.timepoint] != obs.timepoint_order:
                    raise ValueError(
                        f"Conflicting timepoint_order for {obs.timepoint!r}: "
                        f"{order_map[obs.timepoint]} vs {obs.timepoint_order}"
                    )
                order_map[obs.timepoint] = obs.timepoint_order
        return order_map

    def ordered_timepoints(self) -> list[str]:
        order_map = self._timepoint_order_map()
        tps = {obs.timepoint for obs in self.observations if obs.timepoint}
        return sorted(tps, key=lambda tp: _timepoint_ordering(tp, order_map))

    def summarize(self, *, min_power: float | None = None) -> dict[str, Any]:
        """Resolve every target x assay across ordered visits and biological regions."""
        order_map = self._timepoint_order_map()
        all_timepoints = self.ordered_timepoints()
        latest_scheduled = all_timepoints[-1] if all_timepoints else ""

        # Track biological regions sampled per (timepoint, assay)
        sampled_regions_by_tp_assay: dict[tuple[str, str], set[str]] = defaultdict(set)
        for obs in self.observations:
            if obs.timepoint:
                sampled_regions_by_tp_assay[(obs.timepoint, obs.assay)].add(
                    obs.biological_region_key
                )

        # Group observations by (target_id, assay)
        by_target_assay: dict[tuple[str, str], list[AssayObservation]] = defaultdict(list)
        for obs in self.observations:
            by_target_assay[(obs.target_id, obs.assay)].append(obs)

        records: dict[str, dict[str, Any]] = OrderedDict()
        for (target_id, assay), obs_list in sorted(by_target_assay.items()):
            resolutions_seen = sorted({o.target_resolution for o in obs_list})
            mtypes_seen = sorted({o.measurement_type for o in obs_list if o.measurement_type})

            by_tp_region: dict[tuple[str, str], list[AssayObservation]] = defaultdict(list)
            for obs in obs_list:
                by_tp_region[(obs.timepoint, obs.biological_region_key)].append(obs)

            tp_summaries: list[dict[str, Any]] = []
            tp_keys = sorted(
                {obs.timepoint for obs in obs_list if obs.timepoint},
                key=lambda tp: _timepoint_ordering(tp, order_map),
            )
            latest_assessed_tp = ""
            latest_detected_tp = ""
            any_ccf_unknown_presence = False
            any_discordant = False
            all_caveats: list[str] = []

            for tp in tp_keys:
                region_keys = sorted(
                    {rk for (t, rk) in by_tp_region if t == tp}
                    | sampled_regions_by_tp_assay.get((tp, assay), set())
                )
                region_resolutions = []
                per_region_values: dict[str, float] = {}
                for rk in region_keys:
                    r_obs = by_tp_region.get((tp, rk))
                    if r_obs:
                        r_res = resolve_region_timepoint(r_obs, min_power=min_power)
                    else:
                        r_res = dict(
                            region_key=rk,
                            state=OBS_STATE_UNASSESSED,
                            resolution_rule="region_not_assessed_for_target",
                            aliquots=[],
                            library_count=0,
                            explicit_zero=False,
                            presence_only_ccf_unknown=False,
                            value=None,
                            ci_lower=None,
                            ci_upper=None,
                            uncertainty_notes=[],
                            libraries=[],
                        )
                    region_resolutions.append(r_res)
                    if r_res["value"] is not None:
                        per_region_values[rk] = float(r_res["value"])
                    any_ccf_unknown_presence |= bool(r_res["presence_only_ccf_unknown"])
                    for n in r_res["uncertainty_notes"]:
                        if n not in all_caveats:
                            all_caveats.append(n)

                n_pos = sum(1 for r in region_resolutions if r["state"] == OBS_STATE_DETECTED)
                n_below = sum(1 for r in region_resolutions if r["state"] == OBS_STATE_BELOW_THRESHOLD)
                n_disc = sum(1 for r in region_resolutions if r["state"] == OBS_STATE_DISCORDANT)
                n_unassessed = sum(1 for r in region_resolutions if r["state"] == OBS_STATE_UNASSESSED)
                n_assessed = n_pos + n_below + n_disc

                if n_disc > 0:
                    tp_state = OBS_STATE_DISCORDANT
                    any_discordant = True
                elif n_pos > 0:
                    tp_state = OBS_STATE_DETECTED
                elif n_below > 0:
                    tp_state = OBS_STATE_BELOW_THRESHOLD
                else:
                    tp_state = OBS_STATE_UNASSESSED

                if n_assessed > 0:
                    latest_assessed_tp = tp
                if n_pos > 0:
                    latest_detected_tp = tp

                vals_list = list(per_region_values.values())
                tp_summaries.append(dict(
                    timepoint=tp,
                    state=tp_state,
                    regions_positive=n_pos,
                    regions_adequately_assessed=n_assessed,
                    regions_unassessed=n_unassessed,
                    regions_discordant=n_disc,
                    sampled_regions=region_keys,
                    per_region_values=per_region_values,
                    region_mean=(sum(vals_list) / len(vals_list)) if vals_list else None,
                    region_min=min(vals_list) if vals_list else None,
                    regions=region_resolutions,
                ))

            # Detect geographic sampling change across visits
            geo_changed = False
            geo_note = ""
            assessed_tps = [t for t in tp_summaries if t["regions_adequately_assessed"] > 0]
            if len(assessed_tps) >= 2:
                first_regions = set(assessed_tps[0]["sampled_regions"])
                last_regions = set(assessed_tps[-1]["sampled_regions"])
                if first_regions != last_regions:
                    geo_changed = True
                    geo_note = (
                        f"geographic sampling changed: "
                        f"{','.join(sorted(first_regions))} -> {','.join(sorted(last_regions))}"
                    )
                    if geo_note not in all_caveats:
                        all_caveats.append(geo_note)

            # Powered-only 'lost' classification:
            # ONLY 'lost_in_latest' when previously detected AND latest_adequately_assessed > latest_detected
            # with adequately powered assessed_below_threshold evidence for the SAME target & assay.
            latest_assessed_obj = next(
                (t for t in reversed(tp_summaries) if t["timepoint"] == latest_assessed_tp),
                None,
            )
            if not latest_assessed_tp:
                trajectory = "unassessed"
            elif latest_detected_tp and latest_detected_tp == latest_assessed_tp:
                if latest_scheduled and latest_assessed_tp != latest_scheduled:
                    trajectory = (
                        "present_ccf_unknown_latest_visit_unassessed"
                        if any_ccf_unknown_presence
                        else "detected_earlier_latest_visit_unassessed"
                    )
                elif any_ccf_unknown_presence:
                    trajectory = "present_ccf_unknown"
                else:
                    trajectory = "persistent" if sum(1 for t in tp_summaries if t["regions_positive"] > 0) > 1 else "detected_in_latest"
            elif (
                latest_detected_tp
                and latest_assessed_obj is not None
                and latest_assessed_obj["state"] == OBS_STATE_BELOW_THRESHOLD
                and latest_assessed_obj["regions_adequately_assessed"] > 0
            ):
                trajectory = "lost_in_latest"
            elif any_discordant:
                trajectory = "discordant"
            else:
                trajectory = "assessed_below_threshold"

            if any_ccf_unknown_presence and "alt_reads_present_ccf_unknown" not in all_caveats:
                all_caveats.append("alt_reads_present_ccf_unknown")

            target_entry = records.setdefault(
                target_id,
                dict(
                    target_id=target_id,
                    assays=OrderedDict(),
                ),
            )
            target_entry["assays"][assay] = dict(
                assay=assay,
                target_resolutions=resolutions_seen,
                measurement_types=mtypes_seen,
                latest_scheduled_timepoint=latest_scheduled,
                latest_adequately_assessed_timepoint=latest_assessed_tp or None,
                latest_detected_timepoint=latest_detected_tp or None,
                trajectory=trajectory,
                geographic_sampling_changed=geo_changed,
                geographic_sampling_note=geo_note,
                presence_only_ccf_unknown=any_ccf_unknown_presence,
                caveats=all_caveats,
                timepoints=tp_summaries,
            )

        return dict(
            schema_version=self.SCHEMA_VERSION,
            ordered_timepoints=all_timepoints,
            latest_scheduled_timepoint=latest_scheduled,
            targets=records,
        )

    def to_dict(self) -> dict[str, Any]:
        return dict(
            schema_version=self.SCHEMA_VERSION,
            observations=[obs.to_dict() for obs in self.observations],
            summary=self.summarize(),
        )

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> UnifiedObservationBundle:
        raw_obs = data.get("observations") or ()
        return cls([AssayObservation.from_dict(item) for item in raw_obs])


def load_longitudinal_observations(path: str | Path) -> UnifiedObservationBundle:
    """Load unified per-assay observations from JSON or TSV/CSV."""
    p = Path(path)
    text = p.read_text(encoding="utf-8")
    if p.suffix.lower() == ".json":
        payload = json.loads(text)
        if isinstance(payload, dict) and "observations" in payload:
            return UnifiedObservationBundle.from_dict(payload)
        if isinstance(payload, list):
            return UnifiedObservationBundle([AssayObservation.from_dict(r) for r in payload])
        raise ValueError(f"Unsupported longitudinal observations JSON structure in {p}")
    delimiter = "\t" if p.suffix.lower() in {".tsv", ".tab"} else ","
    reader = csv.DictReader(text.splitlines(), delimiter=delimiter)
    return UnifiedObservationBundle([AssayObservation.from_dict(row) for row in reader])


def observations_from_sample_clonality(
    target_id: str,
    sample_observations,
) -> list[AssayObservation]:
    """Convert SampleClonalityObservation items into unified AssayObservation records."""
    out: list[AssayObservation] = []
    for sobs in sample_observations or ():
        s_gen = getattr(sobs, "genomic", None)
        s_exp = getattr(sobs, "expressional", None)
        tp = getattr(sobs, "timepoint_label", "") or ""
        tp_idx = getattr(sobs, "timepoint_index", None)
        region = getattr(sobs, "region_label", "") or getattr(sobs, "sample_id", "") or ""
        sample_id = getattr(sobs, "sample_id", "") or ""

        ccf = getattr(s_gen, "dna_ccf", None) if s_gen is not None else None
        alt_reads = (
            getattr(sobs, "alt_reads", None)
            if getattr(sobs, "alt_reads", None) is not None
            else (getattr(s_gen, "alt_reads", None) if s_gen is not None else None)
        )
        depth = (
            getattr(sobs, "depth", None)
            if getattr(sobs, "depth", None) is not None
            else (getattr(s_gen, "depth", None) if s_gen is not None else None)
        )
        if s_gen is not None or alt_reads is not None or depth is not None:
            presence_only = bool(ccf is None and alt_reads is not None and alt_reads > 0)
            out.append(AssayObservation(
                target_id=target_id,
                assay="bulk_dna",
                target_resolution="allele",
                measurement_type="dna_ccf" if ccf is not None else "dna_alt_reads",
                timepoint=tp,
                timepoint_order=tp_idx,
                region_id=region,
                specimen_id=sample_id,
                library_id=sample_id,
                pipeline_group=getattr(s_gen, "primary_source", "") if s_gen is not None else "",
                value=ccf,
                numerator=alt_reads,
                denominator=depth,
                unit="CCF" if ccf is not None else "reads",
                coverage_or_power=depth,
                presence_only_ccf_unknown=presence_only,
            ))
        if s_exp is not None:
            assay_name = normalize_assay_name(getattr(s_exp, "assay_platform", "") or "scrna_short_read")
            out.append(AssayObservation(
                target_id=target_id,
                assay=assay_name,
                target_resolution=getattr(s_exp, "evidence_resolution", "gene") or "gene",
                measurement_type="scrna_malignant_fraction",
                timepoint=tp,
                timepoint_order=tp_idx,
                region_id=region,
                specimen_id=sample_id,
                library_id=sample_id,
                value=getattr(s_exp, "malignant_cell_fraction", None),
                numerator=getattr(s_exp, "positive_malignant_cells", None),
                denominator=getattr(s_exp, "covered_malignant_cells", None),
                unit="cell_fraction",
                coverage_or_power=getattr(s_exp, "covered_malignant_cells", None),
            ))
    return out


def observations_from_clonality_bundle(bundle) -> list[AssayObservation]:
    """Convert ClonalityBundle records into unified AssayObservation records."""
    out: list[AssayObservation] = []
    if bundle is None:
        return out
    records = getattr(bundle, "records", None) or {}
    for target_id, rec in records.items():
        genomic = getattr(rec, "genomic", None)
        if genomic is not None:
            ccf = getattr(genomic, "dna_ccf", None)
            alt_reads = getattr(genomic, "alt_reads", None)
            depth = getattr(genomic, "depth", None)
            presence_only = bool(ccf is None and alt_reads is not None and alt_reads > 0)
            out.append(AssayObservation(
                target_id=target_id,
                assay="bulk_dna",
                target_resolution="allele",
                measurement_type="dna_ccf" if ccf is not None else "dna_alt_reads",
                timepoint="T0",
                timepoint_order=0,
                region_id="primary",
                pipeline_group=getattr(genomic, "primary_source", "") or "",
                value=ccf,
                numerator=alt_reads,
                denominator=depth,
                unit="CCF" if ccf is not None else "reads",
                coverage_or_power=depth,
                presence_only_ccf_unknown=presence_only,
            ))
        expr = getattr(rec, "expressional", None)
        if expr is not None:
            assay_name = normalize_assay_name(getattr(expr, "assay_platform", "") or "scrna_short_read")
            out.append(AssayObservation(
                target_id=target_id,
                assay=assay_name,
                target_resolution=getattr(expr, "evidence_resolution", "gene") or "gene",
                measurement_type="scrna_malignant_fraction",
                timepoint="T0",
                timepoint_order=0,
                region_id="primary",
                value=getattr(expr, "malignant_cell_fraction", None),
                numerator=getattr(expr, "positive_malignant_cells", None),
                denominator=getattr(expr, "covered_malignant_cells", None),
                unit="cell_fraction",
                coverage_or_power=getattr(expr, "covered_malignant_cells", None),
            ))
    return out
