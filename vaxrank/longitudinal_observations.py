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

"""Assay measurements by target, specimen, region and visit."""

from __future__ import annotations

import csv
import json
import math
from collections import defaultdict
from dataclasses import asdict, dataclass, field, fields
from pathlib import Path

from . import cells
from .longitudinal_support import _timepoint_sort_key

OBS_STATE_DETECTED = "detected"
OBS_STATE_BELOW_THRESHOLD = "assessed_below_threshold"
OBS_STATE_UNASSESSED = "unassessed"
OBS_STATE_DISCORDANT = "discordant"

VALID_OBS_STATES = frozenset(
    {
        OBS_STATE_DETECTED,
        OBS_STATE_BELOW_THRESHOLD,
        OBS_STATE_UNASSESSED,
        OBS_STATE_DISCORDANT,
    }
)

UNSORTED_FRACTIONS = {"", "unsorted", "bulk", "whole", "whole_tumor"}


@dataclass(frozen=True)
class AssayObservation:
    """A measurement and the material and method used to obtain it."""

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

    minimum_power: float | None = None
    metadata: dict = field(default_factory=dict)

    def __post_init__(self):
        if not self.target_id:
            raise ValueError("An assay observation needs a target_id")
        if self.explicit_state and self.explicit_state not in VALID_OBS_STATES:
            raise ValueError(f"Unknown observation state {self.explicit_state!r}")

    @classmethod
    def from_dict(cls, row):
        values = dict(row)
        metadata = dict(values.pop("metadata", {}) or {})
        if cells.missing(values.get("target_id")):
            raise ValueError("An assay observation needs a target_id")
        kwargs = {}
        for f in fields(cls):
            if f.name not in values:
                continue
            value = values.pop(f.name)
            if f.name == "uncertainty_notes":
                notes = value.split(";") if isinstance(value, str) else value or ()
                kwargs[f.name] = tuple(str(n).strip() for n in notes if str(n).strip())
            elif cells.missing(value):
                continue
            elif f.type in ("float | None", "int | None"):
                number = float(value)
                if not math.isfinite(number) or (
                    f.type == "int | None" and not number.is_integer()
                ):
                    raise ValueError(f"Invalid {f.name}: {value!r}")
                kwargs[f.name] = int(number) if f.type == "int | None" else number
            elif f.type in ("bool | None", "bool"):
                flag = cells.boolean(value, default=None)
                if flag is None:
                    raise ValueError(f"Invalid {f.name}: {value!r}")
                kwargs[f.name] = flag
            else:
                kwargs[f.name] = str(value).strip()
        return cls(**kwargs, metadata={**metadata, **values})

    def resolved_state(self, min_power=None):
        if self.explicit_state and not (min_power is not None and self.explicit_state == OBS_STATE_BELOW_THRESHOLD):
            return self.explicit_state
        if self.presence_only_ccf_unknown and (self.numerator or 0) > 0:
            return OBS_STATE_DETECTED
        measured = self.value
        if measured is None and self.unit in ("reads", "fragments", "cells"):
            measured = self.numerator
        if measured is None:
            return OBS_STATE_UNASSESSED
        detected = (
            measured >= self.threshold
            if self.threshold is not None and self.threshold > 0
            else measured > 0
        )
        if detected:
            return OBS_STATE_DETECTED
        limit = self.minimum_power if min_power is None else min_power
        if self.adequately_powered is True and min_power is None:
            return OBS_STATE_BELOW_THRESHOLD
        if (
            self.adequately_powered is not False
            and self.coverage_or_power is not None
            and limit is not None
            and self.coverage_or_power >= limit
        ):
            return OBS_STATE_BELOW_THRESHOLD
        return OBS_STATE_UNASSESSED


def load_longitudinal_observations(path):
    path = Path(path)
    with path.open(encoding="utf-8", newline="") as stream:
        if path.suffix.lower() == ".json":
            rows = json.load(stream)
            if isinstance(rows, dict):
                rows = rows["observations"]
        else:
            rows = csv.DictReader(
                stream, delimiter="," if path.suffix.lower() == ".csv" else "\t"
            )
        return [AssayObservation.from_dict(row) for row in rows]


def _consensus(states):
    states = set(states) - {OBS_STATE_UNASSESSED}
    if OBS_STATE_DISCORDANT in states or len(states) > 1:
        return OBS_STATE_DISCORDANT
    return next(iter(states), OBS_STATE_UNASSESSED)


def _region(region, indexed, min_power):
    libraries = defaultdict(list)
    for index, obs in indexed:
        libraries[
            obs.specimen_id, obs.aliquot_id, obs.sorted_fraction, obs.library_id
        ].append((index, obs))
    results = []
    for (specimen, aliquot, fraction, library), rows in sorted(libraries.items()):
        values = [o.value for _, o in rows if o.value is not None]
        state = _consensus(o.resolved_state(min_power) for _, o in rows)
        results.append(
            dict(
                specimen=specimen,
                aliquot=aliquot,
                sorted_fraction=fraction,
                library_id=library,
                state=state,
                observations=[i for i, _ in rows],
                resolution_rule="consensus across measurements of the same library",
                value=values[0] if values and len(set(values)) == 1 else None,
            )
        )
    states = [r["state"] for r in results]
    state = _consensus(states)
    rule = "consensus across sampled aliquots"
    if state == OBS_STATE_DISCORDANT and OBS_STATE_DISCORDANT not in states:
        positive = [r for r in results if r["state"] == OBS_STATE_DETECTED]
        if positive and all(
            r["sorted_fraction"].lower() not in UNSORTED_FRACTIONS for r in positive
        ):
            state = OBS_STATE_DETECTED
            rule = "detected in an enriched fraction only"
    values = {r["value"] for r in results if r["value"] is not None}
    return dict(
        region_key=region,
        state=state,
        resolution_rule=rule,
        libraries=results,
        value=next(iter(values))
        if len(values) == 1 and state != OBS_STATE_DISCORDANT
        else None,
    )


def summarize_observations(observations, *, min_power=None, patient_id=None):
    """Summarize one patient's visits. Each measurement keeps its resolution and units."""
    patients = {o.patient_id for o in observations if o.patient_id}
    if len(patients) > 1 or (patient_id and patients and patient_id not in patients):
        raise ValueError(
            "Longitudinal observations must belong to the patient being ranked"
        )
    order = {}
    visits = set()
    sampled = defaultdict(set)
    series = defaultdict(lambda: defaultdict(list))
    for i, o in enumerate(observations):
        if o.timepoint:
            visits.add(o.timepoint)
        if o.timepoint_order is not None and o.timepoint:
            if order.setdefault(o.timepoint, o.timepoint_order) != o.timepoint_order:
                raise ValueError(f"Conflicting order for visit {o.timepoint!r}")
        if o.region_id:
            sampled[o.timepoint].add(o.region_id)
        key = o.target_id, o.target_resolution, o.assay, o.measurement_type, o.unit
        series[key][o.timepoint, o.region_id].append((i, o))
    ordered = sorted(
        visits, key=lambda t: (order.get(t, float("inf")), _timepoint_sort_key(t))
    )
    # A partial or tied explicit order cannot identify the latest scheduled visit.
    chronological = not order or (len(order) == len(visits) and len(set(order.values())) == len(order))
    latest = ordered[-1] if ordered and chronological else None
    targets = defaultdict(list)
    for (target, resolution, assay, measure, unit), groups in sorted(series.items()):
        timeline = []
        for tp in ordered + ([""] if any(not t for t, _ in groups) else []):
            region_ids = sampled[tp] | {r for t, r in groups if t == tp}
            regions = [
                _region(r, groups.get((tp, r), ()), min_power)
                for r in sorted(region_ids)
            ]
            states = {r["state"] for r in regions}
            # Distinct regions may legitimately have different values at one visit.
            state = next(
                (
                    v
                    for v in (
                        OBS_STATE_DISCORDANT,
                        OBS_STATE_DETECTED,
                        OBS_STATE_BELOW_THRESHOLD,
                    )
                    if v in states
                ),
                OBS_STATE_UNASSESSED,
            )
            known = [r for r in regions if r["region_key"]]
            assessed = [
                r
                for r in known
                if r["state"] in (OBS_STATE_BELOW_THRESHOLD, OBS_STATE_DETECTED)
            ]
            vals = [r["value"] for r in assessed if r["value"] is not None]
            timeline.append(
                dict(
                    timepoint=tp,
                    state=state,
                    regions=regions,
                    regions_positive=sum(
                        r["state"] == OBS_STATE_DETECTED for r in known
                    ),
                    regions_adequately_assessed=len(assessed),
                    regions_unassessed=sum(
                        r["state"] == OBS_STATE_UNASSESSED for r in known
                    ),
                    regions_discordant=sum(
                        r["state"] == OBS_STATE_DISCORDANT for r in known
                    ),
                    region_min=min(vals) if vals else None,
                    region_mean=sum(vals) / len(vals) if vals else None,
                )
            )
        assessed = [
            t
            for t in timeline
            if t["timepoint"]
            and t["state"] in (OBS_STATE_DETECTED, OBS_STATE_BELOW_THRESHOLD)
        ]
        positive = [t for t in assessed if t["state"] == OBS_STATE_DETECTED]
        last = assessed[-1] if assessed and chronological else None
        detected = positive[-1] if positive and chronological else None

        def sites(visit, state):
            return {
                r["region_key"]
                for r in visit["regions"]
                if r["state"] == state and r["region_key"]
            }

        geographic_change = len({frozenset(sampled[t]) for t in ordered if sampled[t]}) > 1
        if not chronological:
            trajectory = "visit_order_unknown"
        elif any(
            t["state"] == OBS_STATE_DISCORDANT and t["timepoint"] == latest
            for t in timeline
        ):
            trajectory = "discordant"
        elif not last or last["timepoint"] != latest:
            trajectory = "latest_unassessed"
        elif last is detected:
            trajectory = "persistent" if len(positive) > 1 else "detected_in_latest"
        elif (
            detected
            and sites(detected, OBS_STATE_DETECTED)
            and sites(detected, OBS_STATE_DETECTED)
            <= sites(last, OBS_STATE_BELOW_THRESHOLD)
        ):
            trajectory = "lost_in_latest"
        else:
            trajectory = "assessed_below_threshold"
        targets[target].append(
            dict(
                target_id=target,
                assay=assay,
                target_resolution=resolution,
                measurement_type=measure,
                unit=unit,
                timepoints=timeline,
                trajectory=trajectory,
                latest_scheduled_timepoint=latest,
                latest_adequately_assessed_timepoint=last["timepoint"]
                if last
                else None,
                latest_detected_timepoint=detected["timepoint"] if detected else None,
                geographic_sampling_changed=geographic_change,
                presence_only_ccf_unknown=any(
                    o.presence_only_ccf_unknown
                    for rows in groups.values()
                    for _, o in rows
                ),
            )
        )
    return dict(
        ordered_timepoints=ordered,
        latest_scheduled_timepoint=latest,
        targets=dict(targets),
    )


def observation_report(observations, *, patient_id=None, min_power=None):
    return dict(
        observations=[
            dict(asdict(o), uncertainty_notes=list(o.uncertainty_notes))
            for o in observations
        ],
        summary=summarize_observations(
            observations, patient_id=patient_id, min_power=min_power
        ),
    )


def canonical_observations(row, source_receipt, policy):
    """Extract the measured quantities before the clonality loader aggregates regions."""
    common = {
        key: row[key]
        for key in (
            "patient_id",
            "aliquot_id",
            "sorted_fraction",
            "library_id",
            "pipeline_group",
            "source_receipt",
            "uncertainty_notes",
        )
        if key in row
    }
    common["metadata"] = {"input_type": "canonical_clonality"}
    order = row.get("timepoint_index")
    common.update(
        target_id=row.get("antigen_id") or row.get("mutation_id"),
        timepoint=row.get("timepoint_label")
        or (f"T{order}" if not cells.missing(order) else ""),
        timepoint_order=order,
        region_id=row.get("region_label"),
        specimen_id=row.get("specimen_id") or row.get("sample_id"),
    )
    common.setdefault("source_receipt", str(source_receipt))
    common.setdefault("pipeline_group", row.get("source_tool"))
    alt = cells.first(row, "alt_reads")
    depth = cells.first(row, "depth")
    ccf = cells.first(row, "dna_ccf", "ccf")
    mt = cells.first(row, "mt_heteroplasmy_tumor")
    rows = []
    if any(v is not None for v in (ccf, depth, alt, mt)):
        dna = dict(
            common,
            target_resolution=row.get("target_resolution") or "allele",
            assay="bulk_dna",
            measurement_type="heteroplasmy" if mt is not None else "dna_ccf",
            unit="fraction",
            value=mt if mt is not None else ccf,
            numerator=alt,
            denominator=depth,
            coverage_or_power=depth,
            minimum_power=policy.min_latest_depth_for_loss,
            ci_lower=row.get("ci_lower"),
            ci_upper=row.get("ci_upper"),
        )
        if ccf is None and mt is None and alt is not None:
            dna["presence_only_ccf_unknown"] = float(alt) > 0
            if (
                float(alt) == 0
                and depth is not None
                and float(depth) >= policy.min_latest_depth_for_loss
            ):
                dna["explicit_state"] = OBS_STATE_BELOW_THRESHOLD
        rows.append(dna)
    if cells.first(row, "scrna_clonality", "scrna_power") is not None:
        rows.append(
            dict(
                common,
                target_resolution=row.get("scrna_level") or "allele_or_junction",
                assay=row.get("scrna_platform") or "scrna",
                measurement_type="scrna_clonality",
                unit="fraction",
                value=row.get("scrna_clonality"),
                coverage_or_power=row.get("scrna_power"),
                minimum_power=policy.min_scrna_detection_power,
            )
        )
    return rows


def collect_observations(paths, saved, clonality, patient_id):
    if paths:
        observations = [o for path in paths for o in load_longitudinal_observations(path)]
    else:
        observations = [
            AssayObservation.from_dict(raw) for raw in (saved or {}).get("observations", ())
            if clonality is None or raw.get("metadata", {}).get("input_type") != "canonical_clonality"
        ]
    for record in clonality.records.values() if clonality else ():
        observations.extend(AssayObservation.from_dict(raw)
                            for raw in record.provenance.get("assay_observations", ()))
    return (
        observation_report(observations, patient_id=patient_id)
        if observations
        else None
    )


def candidate_assessments(report, antigen, source):
    """Match observations at the resolution at which the target was measured."""
    targets = ((report or {}).get("summary") or {}).get("targets", {})
    if not targets or antigen is None:
        return []
    genes = {getattr(antigen, "gene_id", ""), getattr(antigen, "gene_name", "")}
    transcripts = set(getattr(antigen, "transcript_ids", ()))
    sources = {
        getattr(antigen, "source_identifier", ""),
        getattr(source, "short_description", ""),
    }
    sequence = getattr(antigen, "amino_acids", "")
    matches = []
    for target in (genes | transcripts | sources | {sequence}) - {"", None}:
        for series in targets.get(target, ()):
            resolution = series["target_resolution"]
            if resolution == "gene":
                match = target in genes
            elif resolution in ("transcript", "isoform"):
                match = target in transcripts
            elif resolution in ("shared_sequence", "exact_window"):
                match = target == sequence
            else:
                match = target in sources
            if match:
                matches.append(series)
    return sorted(
        matches,
        key=lambda s: (s["target_id"], s["assay"], s["measurement_type"], s["unit"]),
    )
