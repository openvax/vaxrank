"""Select candidate windows using recorded measurements from the same patient."""

from dataclasses import asdict, dataclass, field, replace
import math

from .longitudinal_observations import AssayObservation, candidate_assessments, summarize_observations
from .selection_policy import canonical_digest
from .clonality import VALID_ASSAY_PLATFORMS


DISCOVERY = "any_time_discovery"
LATEST = "latest_assessed_support"
PERSISTENCE = "persistence"


@dataclass
class LongitudinalPolicy:
    name: str = DISCOVERY
    required_assays: list[str] = field(default_factory=list)
    required_timepoints: list[str] = field(default_factory=list)
    required_regions: list[str] = field(default_factory=list)
    resolution: str = ""
    measurement: str = ""
    min_visits: int | None = None
    min_regions: int = 0
    min_power: dict[str, float] = field(default_factory=dict)
    carry_forward: bool = False
    unknown_handling: str = "exclude"
    conflict_handling: str = "exclude"

    def __post_init__(self):
        if self.name not in (DISCOVERY, LATEST, PERSISTENCE):
            raise ValueError(f"Unknown longitudinal policy {self.name!r}")
        required_visit_count = len(set(self.required_timepoints))
        if self.min_visits is None:
            self.min_visits = required_visit_count if required_visit_count else 2
        if self.min_visits < 1 or self.min_regions < 0:
            raise ValueError("Longitudinal visit and region requirements must be positive visits and nonnegative regions")
        if required_visit_count and self.min_visits > required_visit_count:
            raise ValueError("min_visits cannot exceed the number of distinct required_timepoints")
        if any(not math.isfinite(v) or v < 0 for v in self.min_power.values()):
            raise ValueError("Minimum assay power must be finite and nonnegative")
        if self.unknown_handling not in ("exclude", "retain_lower_tier") or self.conflict_handling not in ("exclude", "retain_with_flag"):
            raise ValueError("Unsupported handling for unknown or conflicting longitudinal evidence")
        if self.name == LATEST and self.required_timepoints:
            raise ValueError("Use the persistence policy to require named historical visits")


def policy_from_args(args, saved, observations):
    name = getattr(args, "longitudinal_policy", None)
    # An explicit policy name starts a new definition. Otherwise a replay may
    # override individual settings while keeping the rest of its saved policy.
    options = dict(saved or {}) if name is None else {"name": name}
    used = name is not None
    for key in ("required_assays", "required_timepoints", "required_regions", "resolution",
                "measurement", "min_visits", "min_regions", "carry_forward", "unknown_handling", "conflict_handling"):
        value = getattr(args, "longitudinal_" + key, None)
        if value is not None:
            used = True
            options[key] = [v.strip() for v in value.split(",") if v.strip()] if key.startswith("required_") else value
    if (getattr(args, "longitudinal_required_timepoints", None) is not None
            and getattr(args, "longitudinal_min_visits", None) is None):
        options.pop("min_visits", None)
    power_args = getattr(args, "longitudinal_min_power", None)
    if power_args:
        used = True
        limits = {}
        assays = options.get("required_assays") or sorted({
            row["assay"] for group in ("observations", "sampling_visits")
            for row in (observations or {}).get(group, ())
        })
        for token in power_args:
            assay, sep, value = token.partition("=")
            if not sep:
                if len(assays) != 1:
                    raise ValueError("Specify minimum power as ASSAY=NUMBER when multiple assay scales are possible")
                assay, value = assays[0], token
            if not assay or assay in limits:
                raise ValueError("Specify one minimum power per named assay")
            limits[assay] = float(value)
        options["min_power"] = limits
    if not (used or observations or saved):
        return None
    if not observations and options.get("name", DISCOVERY) != DISCOVERY:
        raise ValueError("A longitudinal selection policy needs assay observations or a saved native observation table")
    return LongitudinalPolicy(**options)


def _visit_evidence(visit, required_regions):
    sites = {r["region_key"]: r["state"] for r in visit["regions"]}
    positive = {site for site, state in sites.items() if site and state == "detected"}
    if not required_regions:
        unassessed = {site for site, state in sites.items() if site and state == "unassessed"}
        return visit["state"], positive, unassessed
    positive.intersection_update(required_regions)
    unassessed = {site for site in required_regions if sites.get(site, "unassessed") == "unassessed"}
    states = {sites.get(site, "unassessed") for site in required_regions}
    if "discordant" in states:
        return "discordant", positive, unassessed
    if "assessed_below_threshold" in states:
        return "assessed_below_threshold", positive, unassessed
    return ("detected" if states == {"detected"} else "unassessed"), positive, unassessed


def _series_decision(series, policy):
    latest = series["latest_scheduled_timepoint"]
    visits = {t["timepoint"]: _visit_evidence(t, policy.required_regions)
              for t in series["timepoints"] if t["timepoint"]}
    state = {t: v[0] for t, v in visits.items()}
    assessed = [t for t in visits if state[t] in ("detected", "assessed_below_threshold")]
    positives = [t for t in assessed if state[t] == "detected"]
    last = assessed[-1] if assessed and latest else None
    last_positive = positives[-1] if positives and latest else None
    latest_state = state.get(latest, "unassessed")
    status = latest_state
    carried = False
    considered = policy.required_timepoints or list(visits)
    if not latest:
        status = "unassessed"
    elif policy.name == PERSISTENCE:
        selected = [t for t in considered if state.get(t) == "detected"]
        sites = set().union(*(visits[t][1] for t in selected))
        unassessed_visits = [t for t in considered if state.get(t, "unassessed") == "unassessed"]
        unassessed_sites = set().union(*(visits[t][2] for t in considered if t in visits))
        required = {state.get(t, "unassessed") for t in policy.required_timepoints}
        unresolved_gap = (
            (len(set(selected)) < policy.min_visits and bool(unassessed_visits))
            or (len(sites) < policy.min_regions and bool(unassessed_sites - sites))
        )
        can_meet_visits = len(set(selected)) + len(set(unassessed_visits)) >= policy.min_visits
        can_meet_regions = len(sites | unassessed_sites) >= policy.min_regions
        if any(state.get(t) == "discordant" for t in considered):
            status = "discordant"
        elif "assessed_below_threshold" in required:
            status = "assessed_below_threshold"
        elif "unassessed" in required or not assessed:
            status = "unassessed"
        elif len(set(selected)) >= policy.min_visits and len(sites) >= policy.min_regions:
            status = "detected"
        elif unresolved_gap and can_meet_visits and can_meet_regions:
            status = "unassessed"
        else:
            status = "insufficient_persistence"
    elif latest_state == "unassessed" and policy.carry_forward and last and last == last_positive:
        # A more recent conflict blocks carrying an older positive across it.
        since_last = list(state)[list(state).index(last) + 1:]
        if any(state[t] == "discordant" for t in since_last):
            status = "discordant"
        else:
            status, carried = "detected", True
    if policy.name == LATEST and status == "detected":
        tp_target = last if carried else latest
        pos_regions, unassessed_regions = visits[tp_target][1], visits[tp_target][2]
        if len(pos_regions) < policy.min_regions:
            if unassessed_regions and len(pos_regions | unassessed_regions) >= policy.min_regions:
                status = "unassessed"
            else:
                status = "insufficient_regions"
    libraries = sorted({lib["library_id"] for visit in series["timepoints"] for region in visit["regions"]
                        if not policy.required_regions or region["region_key"] in policy.required_regions
                        for lib in region["libraries"] if lib["library_id"]})
    return dict(libraries=libraries, assay=series["assay"], resolution=series["target_resolution"], target=series["target_id"],
                measurement=series["measurement_type"], unit=series["unit"], threshold=series["threshold"],
                trajectory=series["trajectory"], latest_scheduled=latest, latest_assessed=last,
                last_positive=last_positive, latest_state=latest_state, positive_visits=positives,
                positive_regions_by_visit={t: sorted(visits[t][1]) for t in positives},
                unresolved_positive_regions=series["unresolved_positive_regions"], status=status, carried_forward=carried)


def _tier(row, policy):
    if row["status"] == "detected":
        return 1 if row["carried_forward"] else 0
    if row["status"] == "discordant" and policy.conflict_handling == "retain_with_flag":
        return 2
    if row["status"] == "unassessed" and policy.unknown_handling == "retain_lower_tier":
        return 2
    return 3


def _window_decision(window, source, report, policy):
    series = candidate_assessments(report, window.antigen, source)
    matches = [s for s in series
               if (not policy.required_assays or s["assay"] in policy.required_assays)
               and (not policy.resolution or policy.resolution == s["target_resolution"])
               and (not policy.measurement or policy.measurement == s["measurement_type"])]
    findings = [_series_decision(s, policy) for s in matches]
    for assay in policy.required_assays:
        if not any(row["assay"] == assay for row in findings):
            findings.append(dict(assay=assay, status="unassessed", carried_forward=False))
    if policy.name == DISCOVERY:
        tier, reason = 0, "Retained in the original discovery ranking"
    else:
        # Each required assay must independently satisfy its conditions within a
        # single target, measurement and detection threshold.
        groups = policy.required_assays or [None]
        tiers = [min((_tier(r, policy) for r in findings if assay is None or r["assay"] == assay),
                     default=2 if policy.unknown_handling == "retain_lower_tier" else 3) for assay in groups]
        tier = max(tiers)
        reason = {0: "Meets measured support requirements", 1: "Earlier positive carried forward",
                  2: "Retained for review", 3: "Does not meet measured support requirements"}[tier]
    dna_visits = sorted({s["latest_detected_timepoint"] for s in series
                         if s["assay"] in ("bulk_dna", "dna") and s["latest_detected_timepoint"]})
    rna_assays = (VALID_ASSAY_PLATFORMS - {"unknown"}) | {"rna", "bulk_rna", "scrna"}
    rna = [s for s in series if s["assay"].lower() in rna_assays or s["measurement_type"] == "scrna_clonality"]
    expression_note = ""
    if dna_visits and not any(s["latest_adequately_assessed_timepoint"] and
                              s["latest_adequately_assessed_timepoint"] == s["latest_scheduled_timepoint"] for s in rna):
        expression_note = f"DNA detected at {', '.join(dna_visits)}. Expression at the latest visit is unassessed."
    return dict(expression_note=expression_note, sequence=window.amino_acids, source_identifier=window.antigen.source_identifier, original_score=float(window.combined_score),
                tier=tier, eligible=tier < 3, reason=reason, assessments=findings)


def apply_longitudinal_policy(ranked, observations, policy, args, *, state=None):
    report = observations or {"summary": {}, "observations": []}
    raw = report["observations"]
    if policy.min_power:
        samples = [AssayObservation.from_dict(row) for row in raw]
        report = {"summary": summarize_observations(
            samples, min_power=policy.min_power, sampling_visits=report.get("sampling_visits", ()),
        )}
    decisions, accepted = [], []
    for rank, (source, windows) in enumerate(ranked, 1):
        if not windows:
            continue
        rows = [_window_decision(w, source, report, policy) for w in windows]
        identifier = (getattr(source, "short_description", "") or windows[0].antigen.display_identifier)
        decision = dict(source_identifier=identifier, gene=windows[0].antigen.gene_name, original_rank=rank,
                        original_score=rows[0]["original_score"], windows=rows, selected_rank=None)
        decisions.append(decision)
        keep = [(r, w) for r, w in zip(rows, windows) if r["eligible"]]
        if keep:
            if policy.name != DISCOVERY:
                keep.sort(key=lambda item: (item[0]["tier"], -item[0]["original_score"]))
            windows = [w if policy.name == DISCOVERY else replace(
                w, window_selection_audit={**w.window_selection_audit, "longitudinal_tier": r["tier"]})
                for r, w in keep]
            accepted.append((keep[0][0]["tier"], -keep[0][0]["original_score"], decision, source, windows))
    if policy.name != DISCOVERY:
        accepted.sort(key=lambda item: (item[0], item[1], item[2]["original_rank"]))
    for rank, (_, _, decision, _, _) in enumerate(accepted, 1):
        decision["selected_rank"] = rank
    audit = dict(policy=asdict(policy), observations_sha256=canonical_digest(raw), decisions=decisions)
    dataset = (
        state.dataset
        if state is not None and state.dataset is not None
        else getattr(args, "_design_dataset", None)
    )
    if dataset is not None:
        from .construct_replay import design_digest
        audit["candidates_sha256"] = design_digest(args, [
            (src, [(w.antigen, tuple(w.epitopes), w.mutant_protein_fragment, w.combined_score) for w in windows])
            for src, windows in ranked], state=state)
    return [(source, windows) for _, _, _, source, windows in accepted], audit
