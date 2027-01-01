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
from typing import Any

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
        kwargs: dict[str, Any] = {}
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
        required = self.minimum_power
        if min_power is not None:
            required = max(required, min_power) if required is not None else min_power
        measured_power = self.coverage_or_power is not None and required is not None
        powered = self.adequately_powered is not False and (
            self.coverage_or_power >= required if measured_power else self.adequately_powered is True)
        if min_power is not None and (not measured_power or not powered):
            return OBS_STATE_UNASSESSED
        if self.explicit_state == OBS_STATE_BELOW_THRESHOLD and not powered:
            return OBS_STATE_UNASSESSED
        if self.explicit_state:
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
        return OBS_STATE_BELOW_THRESHOLD if powered else OBS_STATE_UNASSESSED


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
    results: list[dict[str, Any]] = []
    for (specimen, aliquot, fraction, library), rows in sorted(libraries.items()):
        resolved_rows = [(i, o, o.resolved_state(min_power)) for i, o in rows]
        state = _consensus(s for _, _, s in resolved_rows)
        values = [
            o.value
            for _, o, s in resolved_rows
            if o.value is not None and s == state and state != OBS_STATE_DISCORDANT
        ]
        results.append(
            dict(
                specimen=specimen,
                aliquot=aliquot,
                sorted_fraction=fraction,
                library_id=library,
                state=state,
                observations=[i for i, _, _ in resolved_rows],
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
    values = {
        r["value"]
        for r in results
        if r["value"] is not None and r["state"] == state
    }
    return dict(
        region_key=region,
        state=state,
        resolution_rule=rule,
        libraries=results,
        value=next(iter(values))
        if len(values) == 1 and state != OBS_STATE_DISCORDANT
        else None,
    )


def summarize_observations(observations, *, min_power=None, patient_id=None, sampling_visits=()):
    """Summarize one patient's visits, including sites sampled for other targets."""
    observations = list(observations)
    patients = set()
    order = {}
    visits = set()
    sampled = defaultdict(set)
    series = defaultdict(lambda: defaultdict(list))

    def add_visit(patient_id, timepoint, timepoint_order, region_id):
        if patient_id:
            patients.add(patient_id)
        if timepoint:
            visits.add(timepoint)
            if timepoint_order is not None and order.setdefault(timepoint, timepoint_order) != timepoint_order:
                raise ValueError(f"Conflicting order for visit {timepoint!r}")
        if region_id:
            sampled[timepoint].add(region_id)

    for visit in sampling_visits:
        add_visit(visit["patient_id"], visit["timepoint"], visit["timepoint_order"], visit["region_id"])
    for i, o in enumerate(observations):
        add_visit(o.patient_id, o.timepoint, o.timepoint_order, o.region_id)
        key = o.target_id, o.target_resolution, o.assay, o.measurement_type, o.unit, o.threshold
        series[key][o.timepoint, o.region_id].append((i, o))
    if len(patients) > 1 or (patient_id and patients and patient_id not in patients):
        raise ValueError("Longitudinal observations must belong to the patient being ranked")
    ordered = sorted(
        visits, key=lambda t: (order.get(t, float("inf")), _timepoint_sort_key(t))
    )
    # A partial or tied explicit order cannot identify the latest scheduled visit.
    chronological = not order or (len(order) == len(visits) and len(set(order.values())) == len(order))
    latest = ordered[-1] if ordered and chronological else None
    targets = defaultdict(list)
    for key, groups in sorted(series.items(), key=lambda item: (
            item[0][:-1], item[0][-1] is not None, item[0][-1])):
        target, resolution, assay, measure, unit, threshold = key
        assay_power = min_power.get(assay) if isinstance(min_power, dict) else min_power
        timeline: list[dict[str, Any]] = []
        for tp in ordered + ([""] if any(not t for t, _ in groups) else []):
            region_ids = sampled[tp] | {r for t, r in groups if t == tp}
            regions = [
                _region(r, groups.get((tp, r), ()), assay_power)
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

        # A later sample can resolve a prior detection only at the same named site.
        outstanding = set()
        for visit in timeline:
            if not visit["timepoint"]:
                continue
            for region in visit["regions"]:
                site = region["region_key"]
                if region["state"] == OBS_STATE_DETECTED:
                    outstanding.add(site)
                elif region["state"] == OBS_STATE_BELOW_THRESHOLD and site:
                    outstanding.discard(site)
        latest_positive = {r["region_key"] for t in timeline if t["timepoint"] == latest
                           for r in t["regions"] if r["state"] == OBS_STATE_DETECTED}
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
            if len(positive) > 1:
                trajectory = "persistent"
            elif any(t["state"] == OBS_STATE_BELOW_THRESHOLD for t in assessed[:-1]):
                trajectory = "emergent_latest"
            else:
                trajectory = "detected_in_latest"
        elif detected:
            trajectory = "prior_sites_unassessed" if outstanding else "lost_in_latest"
        else:
            trajectory = "assessed_below_threshold"
        targets[target].append(
            dict(
                target_id=target,
                assay=assay,
                target_resolution=resolution, threshold=threshold,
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
                unresolved_positive_regions=sorted(outstanding - latest_positive),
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


def observation_report(observations, *, patient_id=None, min_power=None, sampling_visits=()):
    observations = list(observations)
    return dict(
        observations=[
            dict(asdict(o), uncertainty_notes=list(o.uncertainty_notes))
            for o in observations
        ],
        summary=summarize_observations(
            observations, patient_id=patient_id, min_power=min_power, sampling_visits=sampling_visits
        ),
        **({"sampling_visits": list(sampling_visits)} if sampling_visits else {}),
    )


def sample_observations(target_id, sample, policy):
    """Read the assay values of one clonality input before regional aggregation."""
    common = dict(target_id=target_id, timepoint=sample.timepoint_label, timepoint_order=sample.timepoint_index,
                  region_id=sample.region_label, specimen_id=sample.sample_id,
                  metadata={"input_type": "canonical_clonality"})
    common.update(sample.provenance)
    dna, rna = sample.genomic, sample.expressional
    alt = sample.alt_reads if sample.alt_reads is not None else getattr(dna, "alt_reads", None)
    depth = sample.depth if sample.depth is not None else getattr(dna, "depth", None)
    if dna is not None or depth is not None or alt is not None or (rna is None and sample.present is not None):
        mt = dna is not None and dna.compartment == "mitochondrial"
        value = getattr(dna, "mt_heteroplasmy_tumor" if mt else "dna_ccf", None)
        state = ""
        if value is None:
            if sample.present is True or (alt or 0) > 0:
                state = OBS_STATE_DETECTED
            elif (sample.present is False or alt == 0) and depth is not None and depth >= policy.min_latest_depth_for_loss:
                state = OBS_STATE_BELOW_THRESHOLD
        yield dict(common, assay="bulk_dna", target_resolution=common.get("target_resolution", "allele"),
                   measurement_type="heteroplasmy" if mt else "dna_ccf", unit="fraction",
                   value=value, numerator=alt, denominator=depth, coverage_or_power=depth,
                   minimum_power=policy.min_latest_depth_for_loss,
                   threshold=0.02 if not mt else None,
                   explicit_state=state,
                   presence_only_ccf_unknown=bool(value is None and not mt and (alt or 0) > 0),
                   ci_lower=getattr(dna, "ci_lower", None), ci_upper=getattr(dna, "ci_upper", None))
    if rna:
        covered = rna.n_covered_tumor_cells or None
        yield dict(common, assay=rna.assay_platform, target_resolution=rna.measurement_level,
                   measurement_type="scrna_clonality", unit=rna.selected_scale,
                   value=rna.selected_clonality, coverage_or_power=rna.detection_power,
                   numerator=rna.n_expressing_tumor_cells if covered else None, denominator=covered,
                   threshold=0.02,
                   ci_lower=rna.selected_ci_lower, ci_upper=rna.selected_ci_upper,
                   minimum_power=policy.min_scrna_detection_power)


def all_positive_sites_reassessed(rows):
    observations = [AssayObservation.from_dict(row) for row in rows]
    if any(o.resolved_state() == OBS_STATE_DETECTED and not (o.region_id and o.timepoint) for o in observations):
        return False
    assessments = summarize_observations(observations)
    previously_detected = [s for series in assessments["targets"].values() for s in series
                           if s["latest_detected_timepoint"]]
    return bool(previously_detected) and all(s["trajectory"] == "lost_in_latest" for s in previously_detected)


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
    visits = clonality.sampling_visits if clonality else ()
    return (
        observation_report(observations, patient_id=patient_id, sampling_visits=visits)
        if observations or visits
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
    if getattr(source, "contig", None) and getattr(source, "start", None) is not None:
        from .clonality import _variant_key
        sources.add(_variant_key(source.contig, source.start, source.ref, source.alt))
    sequence = getattr(antigen, "amino_acids", "")
    matches = []
    for target in (genes | transcripts | sources | {sequence}) - {"", None}:
        for series in targets.get(target, ()):
            resolution = series["target_resolution"]
            if resolution in (
                "gene",
                "malignant_cell_expression",
                "subcluster_pseudobulk",
                "bulk_gene_expression",
            ):
                match = target in genes or target in sources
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
