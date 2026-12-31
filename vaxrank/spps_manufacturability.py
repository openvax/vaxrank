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

"""Chemistry-parameterized SPPS manufacturability and portfolio delivery risk.

Single-peptide, process-agnostic physicochemical descriptors and source-assay
calibrated probability models live in :mod:`topiary.properties`
(``topiary>=6.70.0``, ``pepsynth v0.5.0`` model schema ``2.0``). This module
owns the **process-aware** layer on the Vaxrank side of the boundary
(openvax/vaxrank#1404, openvax/vaxrank#174):

1. :class:`SppsProcessProfile` parameterizes synthesis chemistry, resin,
   coupling reagent, RP-HPLC purity specification, formulation storage mode,
   and optional synthetic mitigations (pseudoprolines, backbone Asp
   protection, ``His(Boc)``).
2. :class:`ManufacturabilityAssessment` evaluates a peptide across four
   orthogonal risk axes (``synthesis_risk``, ``chiral_risk``,
   ``purification_risk``, ``stability_risk``), pairs them with a
   process-matched ``predicted_failure_probability`` (source-assay calibrated;
   clinical GMP target calibration remains unestablished), surfaces
   empirically verified 90%–100% precision failure cliffs
   (``hard_stop_reasons``), flags 20–30 aa / MS-blind-spot regimes
   (``out_of_distribution_flags``), and emits concrete ``chemist_advisories``.
3. :class:`PortfolioDeliveryForecast` computes exact Poisson-binomial delivery
   probabilities (e.g. ``P(>= 16 of 20 delivered)``) and the minimum order
   size required to hit a target vaccine pool size at a chosen confidence
   level.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, replace
from functools import lru_cache
import math
from typing import Any, Iterable, Mapping, Sequence

import pandas as pd
from topiary import add_peptide_properties, peptide_properties

from .config.defaults import (
    SPPS_COUPLINGS,
    SPPS_FORMULATIONS,
    SPPS_PROCESS_PROFILE_NAMES,
    SPPS_RESINS,
    SPPS_SYNTHESIS_MODES,
)

VALID_SYNTHESIS_MODES = frozenset(SPPS_SYNTHESIS_MODES)
VALID_RESINS = frozenset(SPPS_RESINS)
VALID_COUPLINGS = frozenset(SPPS_COUPLINGS)
VALID_FORMULATIONS = frozenset(SPPS_FORMULATIONS)

# Exact Topiary property names requested in a single scalar or batch pass.
SPPS_TOPIARY_PROPERTIES: tuple[str, ...] = (
    "length",
    "hydrophobicity",
    "max_7mer_hydrophobicity",
    "cterm_7mer_hydrophobicity",
    "cterm_10mer_hydrophobicity",
    "hplc_retention_index",
    "isoelectric_point",
    "net_charge_ph7",
    "abs_net_charge_per_residue",
    "distance_from_neutral_pi",
    "max_uncharged_run",
    "max_beta_branched_run",
    "c_terminal_cysteine",
    "c_terminal_histidine",
    "c_terminal_proline",
    "c_terminal_pro_pro",
    "dkp_prone_cterm",
    "n_terminal_glutamine",
    "n_terminal_glutamate",
    "n_terminal_cysteine",
    "n_terminal_asparagine",
    "n_terminal_methionine",
    "difficult_nterm",
    "cysteine_count",
    "internal_cysteine_count",
    "histidine_count",
    "internal_histidine_count",
    "methionine_count",
    "tryptophan_count",
    "oxidation_prone_count",
    "asp_pro_bonds",
    "asn_gly_count",
    "asp_gly_count",
    "aspartimide_motif_count",
    "aspartimide_cycle_exposure",
    "odd_cysteine_count",
    "min_asn_deamidation_t50_days",
    "fast_deamidation_sites",
    "on_resin_aggregation_prob",
    "solution_aggregation_prob",
    "protected_insolubility_prob",
    "ambient_batch_failure_prob",
    "jpt_spot_unrecovered_prob",
    "crg_filtered_absence_prob",
    "aqueous_21d_degradation_prob",
)
_SPPS_TOPIARY_INCLUDE: list[str] = list(SPPS_TOPIARY_PROPERTIES)

_BOOL_PROPERTIES = frozenset({
    "c_terminal_cysteine",
    "c_terminal_histidine",
    "c_terminal_proline",
    "c_terminal_pro_pro",
    "dkp_prone_cterm",
    "n_terminal_glutamine",
    "n_terminal_glutamate",
    "n_terminal_cysteine",
    "n_terminal_asparagine",
    "n_terminal_methionine",
    "difficult_nterm",
    "odd_cysteine_count",
})
_INT_PROPERTIES = frozenset({
    "length",
    "max_uncharged_run",
    "max_beta_branched_run",
    "cysteine_count",
    "internal_cysteine_count",
    "histidine_count",
    "internal_histidine_count",
    "methionine_count",
    "tryptophan_count",
    "oxidation_prone_count",
    "asp_pro_bonds",
    "asn_gly_count",
    "asp_gly_count",
    "aspartimide_motif_count",
    "fast_deamidation_sites",
})


def _clamp01(value: float) -> float:
    if not math.isfinite(value):
        return 0.0
    if value <= 0.0:
        return 0.0
    if value >= 1.0:
        return 1.0
    return float(value)


def _noisy_or(*risks: float) -> float:
    survive = 1.0
    for risk in risks:
        r = _clamp01(risk)
        survive *= 1.0 - r
    return _clamp01(1.0 - survive)


def _normalize_property_value(name: str, value: Any) -> float | int | bool:
    if name in _BOOL_PROPERTIES:
        return bool(value)
    if name in _INT_PROPERTIES:
        return int(value)
    val = float(value)
    return val if math.isfinite(val) else 0.0


@dataclass(frozen=True)
class SppsProcessProfile:
    """Explicit solid-phase peptide synthesis and formulation context.

    Parameters
    ----------
    name : str
        Profile name (preset or custom label).
    synthesis_mode : str
        One of ``'batch_fmoc'``, ``'microwave_fmoc'``, ``'fast_flow_afps'``,
        or ``'spot_cellulose'``.
    resin : str
        Solid support chemistry: ``'wang'``, ``'2ctc'`` (2-chlorotrityl
        chloride), ``'rink_amide'``, or ``'cellulose_ester'``.
    coupling : str
        Activation chemistry: ``'uronium_base'`` (HBTU/HATU/DIEA),
        ``'carbodiimide_oxyma'`` (DIC/Oxyma), or ``'pyaop'``.
    purity_spec_percent : float
        Target RP-HPLC purity specification (0–100, default 95.0).
    formulation : str
        Storage/delivery state: ``'lyophilized'``, ``'aqueous_acidic'``, or
        ``'aqueous_neutral'``.
    use_pseudoprolines : bool
        Whether Ser/Thr pseudoproline dipeptides are available to disrupt
        on-resin beta-sheet aggregation.
    use_backbone_asp_protection : bool
        Whether backbone-protected Asp (e.g. ``Asp(OMpe)`` / ``Dmb-Gly``) is
        used to suppress aspartimide formation.
    use_his_boc : bool
        Whether ``Fmoc-His(Boc)-OH`` (or equivalent low-epimerization side
        chain protection) is used.
    max_failure_probability : float
        Threshold at or above which a peptide is categorized as
        ``'high_risk'`` (default 0.50: fewer than 50/50 odds of delivery).
    """

    name: str = "gmp_batch_wang"
    synthesis_mode: str = "batch_fmoc"
    resin: str = "wang"
    coupling: str = "uronium_base"
    purity_spec_percent: float = 95.0
    formulation: str = "lyophilized"
    use_pseudoprolines: bool = False
    use_backbone_asp_protection: bool = False
    use_his_boc: bool = False
    max_failure_probability: float = 0.50

    def __post_init__(self) -> None:
        if not self.name or not isinstance(self.name, str):
            raise ValueError(f"SppsProcessProfile.name must be a non-empty string; got {self.name!r}")
        if self.synthesis_mode not in VALID_SYNTHESIS_MODES:
            raise ValueError(
                f"Unknown synthesis_mode {self.synthesis_mode!r}. "
                f"Expected one of {sorted(VALID_SYNTHESIS_MODES)}."
            )
        if self.resin not in VALID_RESINS:
            raise ValueError(
                f"Unknown resin {self.resin!r}. "
                f"Expected one of {sorted(VALID_RESINS)}."
            )
        if self.coupling not in VALID_COUPLINGS:
            raise ValueError(
                f"Unknown coupling {self.coupling!r}. "
                f"Expected one of {sorted(VALID_COUPLINGS)}."
            )
        if self.formulation not in VALID_FORMULATIONS:
            raise ValueError(
                f"Unknown formulation {self.formulation!r}. "
                f"Expected one of {sorted(VALID_FORMULATIONS)}."
            )
        if (
            isinstance(self.purity_spec_percent, bool)
            or not math.isfinite(self.purity_spec_percent)
            or not (0.0 <= self.purity_spec_percent <= 100.0)
        ):
            raise ValueError(
                f"purity_spec_percent must be in [0, 100]; got {self.purity_spec_percent!r}"
            )
        if (
            isinstance(self.max_failure_probability, bool)
            or not math.isfinite(self.max_failure_probability)
            or not (0.0 < self.max_failure_probability <= 1.0)
        ):
            raise ValueError(
                f"max_failure_probability must be in (0, 1]; got {self.max_failure_probability!r}"
            )

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


SPPS_PROCESS_PROFILES: dict[str, SppsProcessProfile] = {
    "gmp_batch_wang": SppsProcessProfile(
        name="gmp_batch_wang",
        synthesis_mode="batch_fmoc",
        resin="wang",
        coupling="uronium_base",
        purity_spec_percent=95.0,
        formulation="lyophilized",
        use_pseudoprolines=False,
        use_backbone_asp_protection=False,
        use_his_boc=False,
        max_failure_probability=0.50,
    ),
    "gmp_batch_2ctc": SppsProcessProfile(
        name="gmp_batch_2ctc",
        synthesis_mode="batch_fmoc",
        resin="2ctc",
        coupling="carbodiimide_oxyma",
        purity_spec_percent=95.0,
        formulation="lyophilized",
        use_pseudoprolines=True,
        use_backbone_asp_protection=True,
        use_his_boc=True,
        max_failure_probability=0.50,
    ),
    "gmp_batch_rink": SppsProcessProfile(
        name="gmp_batch_rink",
        synthesis_mode="batch_fmoc",
        resin="rink_amide",
        coupling="carbodiimide_oxyma",
        purity_spec_percent=95.0,
        formulation="lyophilized",
        use_pseudoprolines=False,
        use_backbone_asp_protection=False,
        use_his_boc=False,
        max_failure_probability=0.50,
    ),
    "fast_flow_afps": SppsProcessProfile(
        name="fast_flow_afps",
        synthesis_mode="fast_flow_afps",
        resin="rink_amide",
        coupling="pyaop",
        purity_spec_percent=95.0,
        formulation="lyophilized",
        use_pseudoprolines=False,
        use_backbone_asp_protection=False,
        use_his_boc=False,
        max_failure_probability=0.50,
    ),
    "jpt_spot": SppsProcessProfile(
        name="jpt_spot",
        synthesis_mode="spot_cellulose",
        resin="cellulose_ester",
        coupling="carbodiimide_oxyma",
        purity_spec_percent=70.0,
        formulation="lyophilized",
        use_pseudoprolines=False,
        use_backbone_asp_protection=False,
        use_his_boc=False,
        max_failure_probability=0.50,
    ),
    "screening_crude": SppsProcessProfile(
        name="screening_crude",
        synthesis_mode="batch_fmoc",
        resin="wang",
        coupling="carbodiimide_oxyma",
        purity_spec_percent=70.0,
        formulation="aqueous_acidic",
        use_pseudoprolines=False,
        use_backbone_asp_protection=False,
        use_his_boc=False,
        max_failure_probability=0.50,
    ),
}

if tuple(SPPS_PROCESS_PROFILES) != SPPS_PROCESS_PROFILE_NAMES:
    raise RuntimeError(
        "SPPS_PROCESS_PROFILES keys %r must match config.defaults.SPPS_PROCESS_PROFILE_NAMES %r"
        % (tuple(SPPS_PROCESS_PROFILES), SPPS_PROCESS_PROFILE_NAMES)
    )


def resolve_spps_process_profile(
    profile: str | SppsProcessProfile | Mapping[str, Any] | None = None,
    *,
    purity_spec_percent: float | None = None,
    max_failure_probability: float | None = None,
) -> SppsProcessProfile:
    """Resolve a preset name, mapping, or :class:`SppsProcessProfile`.

    Parameters
    ----------
    profile : str, SppsProcessProfile, Mapping, or None
        Preset name in :data:`SPPS_PROCESS_PROFILES`, an explicit
        :class:`SppsProcessProfile`, or a dict (optionally containing
        ``'name'`` matching a preset to override specific fields). ``None``
        defaults to ``'gmp_batch_wang'``.
    purity_spec_percent : float, optional
        Optional purity target override (e.g. from ``PeptideConstructConfig.purity_percent``).
    max_failure_probability : float, optional
        Optional high-risk failure-probability threshold override.

    Returns
    -------
    SppsProcessProfile
    """
    if profile is None:
        resolved = SPPS_PROCESS_PROFILES["gmp_batch_wang"]
    elif isinstance(profile, SppsProcessProfile):
        resolved = profile
    elif isinstance(profile, str):
        key = profile.strip()
        if key not in SPPS_PROCESS_PROFILES:
            raise ValueError(
                f"Unknown SPPS process profile {profile!r}. "
                f"Available presets: {sorted(SPPS_PROCESS_PROFILES)}."
            )
        resolved = SPPS_PROCESS_PROFILES[key]
    elif isinstance(profile, Mapping):
        valid_fields = set(SppsProcessProfile.__dataclass_fields__)
        unknown = sorted(set(profile) - valid_fields)
        if unknown:
            raise ValueError(f"Unknown SppsProcessProfile field(s): {', '.join(unknown)}")
        base_name = profile.get("name")
        if isinstance(base_name, str) and base_name in SPPS_PROCESS_PROFILES:
            base = SPPS_PROCESS_PROFILES[base_name].to_dict()
        else:
            base = SppsProcessProfile().to_dict()
        for key, value in profile.items():
            if value is not None:
                base[key] = value
        resolved = SppsProcessProfile(**base)
    else:
        raise TypeError(
            f"Expected SPPS process profile name, mapping, SppsProcessProfile, or None; "
            f"got {type(profile).__name__}"
        )

    updates: dict[str, Any] = {}
    if purity_spec_percent is not None:
        updates["purity_spec_percent"] = float(purity_spec_percent)
    if max_failure_probability is not None:
        updates["max_failure_probability"] = float(max_failure_probability)
    return replace(resolved, **updates) if updates else resolved


def normalize_process_profile_spec(
    profile: str | SppsProcessProfile | Mapping[str, Any] | None,
) -> str | dict[str, Any] | None:
    """Validate and canonicalize a process profile for JSON/YAML serialization.

    Returns ``None`` when unset, the preset name ``str`` when the resolved
    profile matches a built-in preset verbatim, or a validated full dict when
    custom chemistry/formulation overrides are present.
    """
    if profile is None:
        return None
    resolved = resolve_spps_process_profile(profile)
    preset = SPPS_PROCESS_PROFILES.get(resolved.name)
    if preset is not None and resolved == preset:
        return resolved.name
    return resolved.to_dict()


def apply_process_profile_overrides(
    base_profile: str | SppsProcessProfile | Mapping[str, Any] | None = None,
    *,
    synthesis_mode: str | None = None,
    resin: str | None = None,
    coupling: str | None = None,
    purity_spec_percent: float | None = None,
    formulation: str | None = None,
    use_pseudoprolines: bool | None = None,
    use_backbone_asp_protection: bool | None = None,
    use_his_boc: bool | None = None,
    max_failure_probability: float | None = None,
) -> str | dict[str, Any] | None:
    """Layer non-None chemistry/formulation overrides onto ``base_profile``.

    Returns ``None`` when both ``base_profile`` and all overrides are ``None``
    (preserving default unset semantics for replay), a preset name ``str`` if
    the result matches a preset verbatim, or a validated dict otherwise.
    """
    raw_overrides = {
        "synthesis_mode": synthesis_mode,
        "resin": resin,
        "coupling": coupling,
        "purity_spec_percent": purity_spec_percent,
        "formulation": formulation,
        "use_pseudoprolines": use_pseudoprolines,
        "use_backbone_asp_protection": use_backbone_asp_protection,
        "use_his_boc": use_his_boc,
        "max_failure_probability": max_failure_probability,
    }
    active = {k: v for k, v in raw_overrides.items() if v is not None}
    if not active:
        return normalize_process_profile_spec(base_profile)
    resolved = resolve_spps_process_profile(base_profile)
    updated = replace(resolved, **active)
    return normalize_process_profile_spec(updated)


def extract_cli_process_profile_overrides(
    args: Any,
    *,
    explicit_attrs: Iterable[str] | None = None,
) -> dict[str, Any]:
    """Extract non-None SPPS chemistry/formulation CLI overrides from ``args``."""
    attr_to_field = (
        ("peptide_synthesis_mode", "synthesis_mode"),
        ("peptide_resin", "resin"),
        ("peptide_coupling", "coupling"),
        ("peptide_formulation", "formulation"),
        ("peptide_pseudoprolines", "use_pseudoprolines"),
        ("peptide_backbone_asp_protection", "use_backbone_asp_protection"),
        ("peptide_his_boc", "use_his_boc"),
        ("peptide_max_failure_probability", "max_failure_probability"),
    )
    allowed = set(explicit_attrs) if explicit_attrs is not None else None
    overrides: dict[str, Any] = {}
    for attr, field_name in attr_to_field:
        if allowed is not None and attr not in allowed:
            continue
        val = getattr(args, attr, None)
        if val is not None:
            overrides[field_name] = val
    return overrides


@dataclass(frozen=True)
class ManufacturabilityAssessment:
    """Process-parameterized manufacturability evaluation for one peptide.

    Attributes
    ----------
    sequence : str
        Evaluated peptide amino acid sequence.
    process_profile : str
        Name of the :class:`SppsProcessProfile` used for evaluation.
    synthesis_risk : float
        On-resin coupling, aggregation, DKP cleavage, and aspartimide risk in ``[0, 1]``.
    chiral_risk : float
        Mechanistic epimerization / beta-elimination risk in ``[0, 1]`` (explicitly
        independent of MS-derived models because D/L stereoisomers are isobaric).
    purification_risk : float
        RP-HPLC retention, >95% purity dropout, solubility, and solution
        aggregation risk in ``[0, 1]``.
    stability_risk : float
        Formulation-parameterized chemical and storage stability risk in ``[0, 1]``.
    predicted_failure_probability : float
        Calibrated process-matched probability that the peptide fails delivery.
    predicted_success_probability : float
        Complement ``1.0 - predicted_failure_probability``.
    risk_tier : str
        One of ``'hard_stop'``, ``'high_risk'``, ``'moderate_risk'``, or
        ``'high_confidence'``.
    hard_stop_reasons : tuple[str, ...]
        Empirically verified 90%–100% precision failure cliffs triggered by this peptide.
    out_of_distribution_flags : tuple[str, ...]
        Regimes where open MS synthesis datasets lack coverage (20–30 aa batch
        blind spots and MS-masked chiral liabilities).
    chemist_advisories : tuple[str, ...]
        Concrete, chemistry-specific mitigation recommendations.
    properties : dict[str, float | int | bool]
        Raw Topiary descriptor snapshot queried for this assessment.
    """

    sequence: str
    process_profile: str
    synthesis_risk: float
    chiral_risk: float
    purification_risk: float
    stability_risk: float
    predicted_failure_probability: float
    predicted_success_probability: float
    risk_tier: str
    hard_stop_reasons: tuple[str, ...]
    out_of_distribution_flags: tuple[str, ...]
    chemist_advisories: tuple[str, ...]
    properties: dict[str, float | int | bool]

    def summary_dict(self) -> dict[str, Any]:
        """Compact JSON-serializable summary for construct manifests and reports."""
        return {
            "process_profile": self.process_profile,
            "synthesis_risk": round(self.synthesis_risk, 4),
            "chiral_risk": round(self.chiral_risk, 4),
            "purification_risk": round(self.purification_risk, 4),
            "stability_risk": round(self.stability_risk, 4),
            "predicted_failure_probability": round(self.predicted_failure_probability, 4),
            "predicted_success_probability": round(self.predicted_success_probability, 4),
            "risk_tier": self.risk_tier,
            "hard_stop_reasons": list(self.hard_stop_reasons),
            "out_of_distribution_flags": list(self.out_of_distribution_flags),
            "chemist_advisories": list(self.chemist_advisories),
        }

    def to_dict(self) -> dict[str, Any]:
        """Full JSON-serializable assessment including underlying Topiary descriptors."""
        return {
            "sequence": self.sequence,
            **self.summary_dict(),
            "properties": dict(self.properties),
        }


def evaluate_assessment_from_properties(
    sequence: str,
    props: Mapping[str, Any],
    profile: SppsProcessProfile,
) -> ManufacturabilityAssessment:
    """Compute a :class:`ManufacturabilityAssessment` from raw Topiary properties.

    Parameters
    ----------
    sequence : str
        Peptide amino acid sequence.
    props : Mapping[str, Any]
        Mapping containing :data:`SPPS_TOPIARY_PROPERTIES` from Topiary.
    profile : SppsProcessProfile
        Resolved synthesis and formulation profile.

    Returns
    -------
    ManufacturabilityAssessment
    """
    clean = {
        name: _normalize_property_value(name, props[name])
        for name in SPPS_TOPIARY_PROPERTIES
    }
    length = int(clean["length"])
    max_7mer = float(clean["max_7mer_hydrophobicity"])
    hplc_ret = float(clean["hplc_retention_index"])
    dist_pi = float(clean["distance_from_neutral_pi"])
    abs_q_per_res = float(clean["abs_net_charge_per_residue"])
    max_beta_run = int(clean["max_beta_branched_run"])
    c_cys = bool(clean["c_terminal_cysteine"])
    c_his = bool(clean["c_terminal_histidine"])
    c_pro = bool(clean["c_terminal_proline"])
    c_pro_pro = bool(clean["c_terminal_pro_pro"])
    dkp_cterm = bool(clean["dkp_prone_cterm"])
    n_gln = bool(clean["n_terminal_glutamine"])
    n_glu = bool(clean["n_terminal_glutamate"])
    n_cys = bool(clean["n_terminal_cysteine"])
    n_asn = bool(clean["n_terminal_asparagine"])
    cys_count = int(clean["cysteine_count"])
    int_cys = int(clean["internal_cysteine_count"])
    int_his = int(clean["internal_histidine_count"])
    met_count = int(clean["methionine_count"])
    trp_count = int(clean["tryptophan_count"])
    ox_count = int(clean["oxidation_prone_count"])
    asp_pro = int(clean["asp_pro_bonds"])
    asn_gly = int(clean["asn_gly_count"])
    asp_gly = int(clean["asp_gly_count"])
    aspartimide_exp = float(clean["aspartimide_cycle_exposure"])
    odd_cys = bool(clean["odd_cysteine_count"])
    min_asn_t50 = float(props.get("min_asn_deamidation_t50_days", math.inf))
    fast_deam = int(clean["fast_deamidation_sites"])

    on_resin_prob = _clamp01(float(clean["on_resin_aggregation_prob"]))
    sol_agg_prob = _clamp01(float(clean["solution_aggregation_prob"]))
    prot_insol_prob = _clamp01(float(clean["protected_insolubility_prob"]))
    batch_fail_prob = _clamp01(float(clean["ambient_batch_failure_prob"]))
    jpt_unrec_prob = _clamp01(float(clean["jpt_spot_unrecovered_prob"]))
    # CRG filtered-stability-table absence model (pepsynth v0.5.0 / topiary>=6.70.0):
    # calibrated on JPT tryptic source recovery and used as a transfer proxy
    # for high-purity isolation risk (clinical GMP target calibration unestablished).
    crg_absence_prob = _clamp01(float(clean["crg_filtered_absence_prob"]))
    aq_21d_prob = _clamp01(float(clean["aqueous_21d_degradation_prob"]))

    # --- 1. On-resin synthesis risk ---
    if profile.synthesis_mode == "fast_flow_afps":
        base_synth = on_resin_prob
    elif profile.synthesis_mode == "spot_cellulose":
        base_synth = jpt_unrec_prob
    elif profile.synthesis_mode == "microwave_fmoc":
        base_synth = _clamp01(0.85 * batch_fail_prob)
    else:
        base_synth = batch_fail_prob

    if profile.use_pseudoprolines and profile.synthesis_mode != "spot_cellulose":
        agg_component = 0.5 * on_resin_prob
        steric_pen = 0.08 if max_beta_run >= 5 else 0.0
    else:
        agg_component = on_resin_prob
        steric_pen = 0.25 if max_beta_run >= 4 else (0.10 if max_beta_run >= 3 else 0.0)

    if profile.resin == "2ctc":
        dkp_pen = 0.0
    elif profile.resin in ("wang", "cellulose_ester"):
        if c_pro_pro:
            dkp_pen = 0.55
        elif dkp_cterm or c_pro:
            dkp_pen = 0.20
        else:
            dkp_pen = 0.0
    else:
        dkp_pen = 0.15 if c_pro_pro else (0.05 if dkp_cterm else 0.0)

    if profile.use_backbone_asp_protection:
        aspartimide_pen = 0.0
    else:
        heat_mult = 1.25 if profile.synthesis_mode in ("microwave_fmoc", "fast_flow_afps") else 1.0
        aspartimide_pen = _clamp01(
            min(0.45, heat_mult * (0.015 * aspartimide_exp + 0.10 * asp_gly))
        )

    synthesis_risk = _noisy_or(
        base_synth,
        0.35 * agg_component,
        dkp_pen,
        aspartimide_pen,
        steric_pen,
    )

    # --- 2. Chiral integrity risk (mechanistic; invisible to MS models) ---
    if c_cys:
        cterm_cys_risk = 0.10 if profile.resin == "2ctc" else 0.85
    else:
        cterm_cys_risk = 0.0

    if c_his:
        if profile.resin == "2ctc" or profile.use_his_boc:
            cterm_his_risk = 0.10
        elif profile.coupling == "uronium_base":
            cterm_his_risk = 0.75
        else:
            cterm_his_risk = 0.40
    else:
        cterm_his_risk = 0.0

    heat_epim = 1.35 if profile.synthesis_mode in ("microwave_fmoc", "fast_flow_afps") else 1.0
    int_cys_unit = 0.06 if profile.coupling == "uronium_base" else 0.02
    int_his_unit = (
        0.01
        if profile.use_his_boc
        else (0.05 if profile.coupling == "uronium_base" else 0.02)
    )
    internal_chiral_risk = _clamp01(
        min(0.50, heat_epim * (int_cys * int_cys_unit + int_his * int_his_unit))
    )
    chiral_risk = _noisy_or(cterm_cys_risk, cterm_his_risk, internal_chiral_risk)

    # --- 3. Purification, solubility & solution aggregation risk ---
    # crg_filtered_absence_prob is a JPT tryptic LC-MS table-absence transfer
    # proxy (pepsynth v0.5.0 / topiary>=6.70.0; clinical GMP calibration
    # unestablished), so keep it as a conservative secondary signal alongside
    # biophysical solubility, RP-HPLC retention, GRAVY, pI, and oxidation.
    high_purity = profile.purity_spec_percent >= 95.0
    base_purif = (
        max(sol_agg_prob, 0.5 * crg_absence_prob)
        if high_purity
        else max(0.75 * sol_agg_prob, 0.25 * crg_absence_prob)
    )
    retention_pen = (
        0.95 if hplc_ret > 100.0 else (0.75 if hplc_ret > 80.0 else (0.30 if hplc_ret > 60.0 else 0.0))
    )
    hydro_patch_pen = (
        0.90 if max_7mer > 3.8 else (0.50 if max_7mer > 3.0 else (0.20 if max_7mer > 2.5 else 0.0))
    )
    neutral_pi_low_q = dist_pi <= 1.0 and abs_q_per_res < 0.05
    pi_pen = 0.25 if neutral_pi_low_q else 0.0
    mwc_count = met_count + trp_count + cys_count
    ox_purif_pen = 0.0
    if high_purity:
        if mwc_count >= 6:
            ox_purif_pen = 0.90
        elif mwc_count >= 5 or met_count >= 4:
            ox_purif_pen = 0.70
        elif mwc_count >= 4 or met_count >= 3:
            ox_purif_pen = 0.35
    purification_risk = _noisy_or(
        base_purif,
        0.25 * prot_insol_prob,
        retention_pen,
        hydro_patch_pen,
        pi_pen,
        ox_purif_pen,
    )

    # --- 4. Formulation-parameterized chemical & storage stability risk ---
    n_cys_pen = 0.35 if n_cys else 0.0
    disulfide_pen = (
        0.35 if (cys_count >= 2 or (odd_cys and cys_count >= 1)) else 0.0
    )
    if cys_count == 1 and not n_cys:
        disulfide_pen = 0.15
    ox_stab_pen = _clamp01(min(0.45, 0.08 * met_count + 0.05 * trp_count))

    if profile.formulation == "aqueous_acidic":
        n_gln_pen = 0.45 if n_gln else (0.18 if n_glu else 0.0)
        asp_pro_pen = _clamp01(min(0.65, 0.35 * asp_pro))
        deam_pen = _clamp01(min(0.25, 0.06 * fast_deam))
        aq_base = aq_21d_prob
    elif profile.formulation == "aqueous_neutral":
        n_gln_pen = 0.30 if n_gln else (0.10 if n_glu else 0.0)
        if n_asn:
            n_gln_pen = _noisy_or(n_gln_pen, 0.15)
        asp_pro_pen = _clamp01(min(0.25, 0.10 * asp_pro))
        if asn_gly >= 2:
            deam_pen = 0.90
        elif asn_gly == 1 or (math.isfinite(min_asn_t50) and min_asn_t50 < 5.0):
            deam_pen = 0.65
        elif fast_deam >= 1:
            deam_pen = 0.40
        else:
            deam_pen = 0.0
        aq_base = aq_21d_prob
    else:
        # Lyophilized dry vial attenuates hydrolysis/deamidation until reconstitution.
        n_gln_pen = 0.15 if n_gln else (0.05 if n_glu else 0.0)
        asp_pro_pen = _clamp01(min(0.30, 0.15 * asp_pro))
        deam_pen = _clamp01(min(0.25, 0.08 * asn_gly + 0.04 * fast_deam))
        aq_base = 0.25 * aq_21d_prob

    stability_risk = _noisy_or(
        aq_base,
        n_cys_pen,
        disulfide_pen,
        ox_stab_pen,
        n_gln_pen,
        asp_pro_pen,
        deam_pen,
    )

    # --- 5. Empirically verified 90%–100% precision hard-stop failure cliffs ---
    hard_stops: list[str] = []
    if hplc_ret > 100.0:
        hard_stops.append("extreme_hplc_retention_gt_100")
    if max_7mer > 3.8:
        hard_stops.append("extreme_7mer_hydrophobicity_gt_3.8")
    if profile.synthesis_mode == "spot_cellulose" and hplc_ret > 80.0:
        hard_stops.append("spot_extreme_hplc_retention_gt_80")
    if high_purity and mwc_count >= 6:
        hard_stops.append("extreme_oxidation_burden_mwc_ge_6")
    if profile.formulation == "aqueous_neutral" and asn_gly >= 2:
        hard_stops.append("extreme_neutral_deamidation_ng_ge_2")

    # --- 6. Process-matched failure probability estimate ---
    # Keep predicted_failure_probability grounded strictly in the process-matched
    # synthesis model (never overridden by the uncalibrated CRG tryptic LC-MS
    # filtered-table absence proxy; openvax/pepsynth#7).
    if profile.synthesis_mode == "spot_cellulose":
        p_fail = jpt_unrec_prob
        if c_pro_pro and profile.resin == "cellulose_ester":
            p_fail = max(p_fail, 0.60)
    elif profile.synthesis_mode == "fast_flow_afps":
        p_fail = on_resin_prob
    else:
        batch_p = 0.85 * batch_fail_prob if profile.synthesis_mode == "microwave_fmoc" else batch_fail_prob
        if profile.use_pseudoprolines:
            batch_p *= 0.85
        p_fail = batch_p
        if c_pro_pro and profile.resin == "wang":
            p_fail = max(p_fail, 0.55)

    if hard_stops:
        p_fail = max(p_fail, 0.90)
    p_fail = _clamp01(p_fail)
    p_succeed = _clamp01(1.0 - p_fail)

    # --- 7. Out-of-distribution & MS blind-spot flags ---
    ood_flags: list[str] = []
    if c_his and profile.resin != "2ctc" and not profile.use_his_boc:
        ood_flags.append("c_terminal_histidine_ms_blind_spot")
    if c_cys and profile.resin != "2ctc":
        ood_flags.append("c_terminal_cysteine_ms_blind_spot")
    if length >= 20 and hplc_ret > 80.0:
        ood_flags.append("long_slp_high_hplc_retention_gt_80")
    if length >= 20 and asp_gly >= 1 and not profile.use_backbone_asp_protection:
        ood_flags.append("long_slp_asp_gly_aspartimide_exposure")
    if length >= 20 and cys_count >= 2:
        ood_flags.append("long_slp_multiple_cysteines")

    # --- 8. Risk tier ---
    if hard_stops:
        risk_tier = "hard_stop"
    elif p_fail >= profile.max_failure_probability or chiral_risk >= 0.70:
        risk_tier = "high_risk"
    elif (
        p_fail >= 0.25
        or max(synthesis_risk, chiral_risk, purification_risk, stability_risk) >= 0.50
    ):
        risk_tier = "moderate_risk"
    else:
        risk_tier = "high_confidence"

    # --- 9. Actionable process-specific chemist advisories ---
    advisories: list[str] = []
    if c_cys and profile.resin != "2ctc":
        advisories.append(
            "Switch to 2-chlorotrityl chloride (2-CTC) resin to suppress "
            "C-terminal Cys racemization and piperidine beta-elimination."
        )
    if c_his and profile.resin != "2ctc" and not profile.use_his_boc:
        advisories.append(
            "Switch to 2-CTC resin or Fmoc-His(Boc)-OH with DIC/Oxyma coupling "
            "to suppress C-terminal His epimerization."
        )
    if c_pro_pro and profile.resin in ("wang", "cellulose_ester"):
        advisories.append(
            "Shift window C-terminus off Pro-Pro or switch to 2-CTC resin to "
            "prevent diketopiperazine (DKP) premature cleavage."
        )
    if (asp_gly >= 1 or aspartimide_exp >= 15.0) and not profile.use_backbone_asp_protection:
        advisories.append(
            "Use Fmoc-Asp(OMpe)-OH or Dmb-Gly backbone protection (or 0.1 M Oxyma "
            "in piperidine) to suppress aspartimide formation."
        )
    if on_resin_prob >= 0.50 and not profile.use_pseudoprolines and profile.synthesis_mode != "fast_flow_afps":
        advisories.append(
            "Insert Ser/Thr pseudoproline dipeptides or use fast-flow AFPS to "
            "disrupt on-resin beta-sheet aggregation."
        )
    if hplc_ret > 80.0 or max_7mer > 3.0:
        advisories.append(
            "Shift vaccine window to reduce hydrophobic patch / Guo RP-HPLC "
            "retention, or verify co-solvent solubility before GMP release."
        )
    if neutral_pi_low_q:
        advisories.append(
            "Peptide pI is near neutral pH with low net charge; formulate away "
            "from pI or shift window to add charged flanking residues."
        )
    if n_cys:
        advisories.append(
            "Avoid N-terminal Cys (thiazolidine and oxidative dimerization risk) "
            "by shifting window or adding an N-terminal spacer."
        )
    if n_gln and profile.formulation != "lyophilized":
        advisories.append(
            "N-terminal Gln cyclizes to pyroglutamate in solution; acetylate "
            "N-terminus or shift window off Gln."
        )
    if asp_pro >= 1 and profile.formulation == "aqueous_acidic":
        advisories.append(
            "Asp-Pro bond is labile to acid hydrolysis; switch counterion from "
            "TFA to acetate/HCl or lyophilize."
        )
    if (asn_gly >= 1 or fast_deam >= 1) and profile.formulation == "aqueous_neutral":
        advisories.append(
            "Fast neutral-pH Asn deamidation site detected; lyophilize and "
            "reconstitute in mildly acidic buffer (pH <= 5.5) or shift window."
        )
    if ox_count >= 5 or mwc_count >= 4:
        advisories.append(
            "High oxidation-prone residue burden (Met/Trp/Cys); deoxygenate "
            "purification buffers and minimize cleavage-time oxidation."
        )

    return ManufacturabilityAssessment(
        sequence=sequence,
        process_profile=profile.name,
        synthesis_risk=synthesis_risk,
        chiral_risk=chiral_risk,
        purification_risk=purification_risk,
        stability_risk=stability_risk,
        predicted_failure_probability=p_fail,
        predicted_success_probability=p_succeed,
        risk_tier=risk_tier,
        hard_stop_reasons=tuple(hard_stops),
        out_of_distribution_flags=tuple(ood_flags),
        chemist_advisories=tuple(advisories),
        properties=clean,
    )


@lru_cache(maxsize=8192)
def _cached_assessment(
    sequence: str,
    profile: SppsProcessProfile,
) -> ManufacturabilityAssessment:
    props = peptide_properties(sequence, include=_SPPS_TOPIARY_INCLUDE)
    return evaluate_assessment_from_properties(sequence, props, profile)


def assess_peptide_manufacturability(
    sequence: str,
    profile: str | SppsProcessProfile | Mapping[str, Any] | None = None,
    *,
    purity_spec_percent: float | None = None,
    max_failure_probability: float | None = None,
) -> ManufacturabilityAssessment:
    """Assess SPPS manufacturability for one peptide under ``profile``.

    Parameters
    ----------
    sequence : str
        Peptide amino acid sequence.
    profile : str, SppsProcessProfile, Mapping, or None
        Process profile preset name, explicit profile, or override mapping.
        Defaults to ``'gmp_batch_wang'``.
    purity_spec_percent : float, optional
        Optional purity target override (0–100).
    max_failure_probability : float, optional
        Optional high-risk cutoff override in ``(0, 1]``.

    Returns
    -------
    ManufacturabilityAssessment
    """
    resolved = resolve_spps_process_profile(
        profile,
        purity_spec_percent=purity_spec_percent,
        max_failure_probability=max_failure_probability,
    )
    return _cached_assessment(str(sequence), resolved)


def assess_peptides_manufacturability_batch(
    sequences: Iterable[str],
    profile: str | SppsProcessProfile | Mapping[str, Any] | None = None,
    *,
    purity_spec_percent: float | None = None,
    max_failure_probability: float | None = None,
) -> dict[str, ManufacturabilityAssessment]:
    """Vectorized SPPS manufacturability evaluation via Topiary batch kernels.

    Parameters
    ----------
    sequences : Iterable[str]
        Peptide amino acid sequences (deduplicated internally while preserving order).
    profile : str, SppsProcessProfile, Mapping, or None
        Process profile preset name, explicit profile, or override mapping.
    purity_spec_percent : float, optional
        Optional purity target override (0–100).
    max_failure_probability : float, optional
        Optional high-risk cutoff override in ``(0, 1]``.

    Returns
    -------
    dict[str, ManufacturabilityAssessment]
        Mapping from each unique sequence to its assessment.
    """
    unique = list(dict.fromkeys(str(seq) for seq in sequences))
    if not unique:
        return {}
    resolved = resolve_spps_process_profile(
        profile,
        purity_spec_percent=purity_spec_percent,
        max_failure_probability=max_failure_probability,
    )
    df = add_peptide_properties(
        pd.DataFrame({"peptide": unique}),
        include=_SPPS_TOPIARY_INCLUDE,
    )
    columns = {name: df[name].tolist() for name in SPPS_TOPIARY_PROPERTIES}
    results: dict[str, ManufacturabilityAssessment] = {}
    for idx, seq in enumerate(unique):
        row = {name: columns[name][idx] for name in SPPS_TOPIARY_PROPERTIES}
        results[seq] = evaluate_assessment_from_properties(seq, row, resolved)
    return results


# ---------------------------------------------------------------------------
# Exact Poisson-binomial portfolio delivery forecasting
# ---------------------------------------------------------------------------


def poisson_binomial_pmf(success_probs: Sequence[float]) -> list[float]:
    """Exact probability mass function of independent Bernoulli successes.

    Parameters
    ----------
    success_probs : Sequence[float]
        Per-peptide synthesis/delivery success probabilities in ``[0, 1]``.

    Returns
    -------
    list[float]
        Length ``N + 1`` list where element ``k`` is ``P(X == k)``.
    """
    pmf = [1.0]
    for raw_p in success_probs:
        if isinstance(raw_p, bool) or not math.isfinite(raw_p) or not (0.0 <= raw_p <= 1.0):
            raise ValueError(f"Success probability must be finite and in [0, 1]; got {raw_p!r}")
        p = float(raw_p)
        q = 1.0 - p
        next_pmf = [0.0] * (len(pmf) + 1)
        for k, prob in enumerate(pmf):
            next_pmf[k] += prob * q
            next_pmf[k + 1] += prob * p
        pmf = next_pmf
    return pmf


def poisson_binomial_prob_at_least(
    success_probs: Sequence[float],
    target_successes: int,
) -> float:
    """Exact ``P(X >= target_successes)`` for heterogeneous success probabilities.

    Parameters
    ----------
    success_probs : Sequence[float]
        Per-peptide success probabilities in ``[0, 1]``.
    target_successes : int
        Minimum number of delivered peptides required.

    Returns
    -------
    float
        Probability in ``[0, 1]``.
    """
    if target_successes <= 0:
        return 1.0
    if target_successes > len(success_probs):
        return 0.0
    pmf = poisson_binomial_pmf(success_probs)
    return _clamp01(sum(pmf[target_successes:]))


def min_order_size_for_target(
    mean_success_prob: float,
    *,
    target_successes: int = 16,
    confidence: float = 0.90,
    max_order_size: int = 200,
) -> int | None:
    """Minimum peptides to order so ``P(delivered >= target_successes) >= confidence``.

    Assumes additional candidate peptides share ``mean_success_prob``.

    Parameters
    ----------
    mean_success_prob : float
        Expected per-peptide delivery probability in ``(0, 1]``.
    target_successes : int, default 16
        Required number of successfully manufactured peptides.
    confidence : float, default 0.90
        Target portfolio delivery confidence in ``(0, 1)``.
    max_order_size : int, default 200
        Upper search bound; returns ``None`` if unreachable within this bound.

    Returns
    -------
    int or None
    """
    if target_successes <= 0:
        return 0
    if (
        isinstance(mean_success_prob, bool)
        or not math.isfinite(mean_success_prob)
        or not (0.0 <= mean_success_prob <= 1.0)
    ):
        raise ValueError(f"mean_success_prob must be in [0, 1]; got {mean_success_prob!r}")
    if (
        isinstance(confidence, bool)
        or not math.isfinite(confidence)
        or not (0.0 < confidence < 1.0)
    ):
        raise ValueError(f"confidence must be in (0, 1); got {confidence!r}")
    if mean_success_prob == 0.0:
        return None
    if mean_success_prob == 1.0:
        return target_successes if target_successes <= max_order_size else None

    # Incrementally extend the exact binomial PMF for O(max_order_size^2) worst case.
    pmf = [1.0]
    p = float(mean_success_prob)
    q = 1.0 - p
    for n in range(1, max_order_size + 1):
        next_pmf = [0.0] * (n + 1)
        for k, prob in enumerate(pmf):
            next_pmf[k] += prob * q
            next_pmf[k + 1] += prob * p
        pmf = next_pmf
        if n >= target_successes and sum(pmf[target_successes:]) >= confidence:
            return n
    return None


@dataclass(frozen=True)
class PortfolioDeliveryForecast:
    """Exact Poisson-binomial delivery forecast for a selected peptide vaccine pool.

    Attributes
    ----------
    n_ordered : int
        Number of peptide constructs submitted for synthesis.
    target_successes : int
        Clinical delivery target (e.g. 16 of 20 peptides delivered).
    confidence : float
        Confidence level used for ``recommended_order_size`` (default 0.90).
    mean_success_probability : float
        Arithmetic mean of per-peptide predicted success probabilities.
    expected_successes : float
        Expected number of delivered peptides ``sum(p_i)``.
    prob_at_least_target : float
        Exact ``P(delivered >= target_successes)``.
    prob_at_least_16 : float
        Exact ``P(delivered >= 16)`` (standard PGV-001 16/20 clinical benchmark).
    prob_at_least_18 : float
        Exact ``P(delivered >= 18)``.
    high_risk_count : int
        Number of ordered peptides with ``predicted_failure_probability >= max_failure_probability``.
    hard_stop_count : int
        Number of ordered peptides triggering a 90%–100% precision hard-stop cliff.
    recommended_order_size : int or None
        Minimum peptides to order at ``mean_success_probability`` to reach
        ``P(delivered >= target_successes) >= confidence``.
    process_profile : str or None
        Process profile name when computed from :class:`ManufacturabilityAssessment` objects.
    """

    n_ordered: int
    target_successes: int
    confidence: float
    mean_success_probability: float
    expected_successes: float
    prob_at_least_target: float
    prob_at_least_16: float
    prob_at_least_18: float
    high_risk_count: int
    hard_stop_count: int
    recommended_order_size: int | None
    process_profile: str | None = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "n_ordered": self.n_ordered,
            "target_successes": self.target_successes,
            "confidence": self.confidence,
            "mean_success_probability": round(self.mean_success_probability, 4),
            "expected_successes": round(self.expected_successes, 2),
            "prob_at_least_target": round(self.prob_at_least_target, 4),
            "prob_at_least_16": round(self.prob_at_least_16, 4),
            "prob_at_least_18": round(self.prob_at_least_18, 4),
            "high_risk_count": self.high_risk_count,
            "hard_stop_count": self.hard_stop_count,
            "recommended_order_size": self.recommended_order_size,
            **({"process_profile": self.process_profile} if self.process_profile else {}),
        }


def forecast_portfolio_delivery(
    assessments_or_probs: Sequence[ManufacturabilityAssessment | float],
    *,
    target_successes: int = 16,
    confidence: float = 0.90,
    max_failure_probability: float = 0.50,
) -> PortfolioDeliveryForecast:
    """Compute exact Poisson-binomial portfolio delivery metrics for a vaccine pool.

    Parameters
    ----------
    assessments_or_probs : Sequence[ManufacturabilityAssessment | float]
        Either :class:`ManufacturabilityAssessment` objects or raw per-peptide
        success probabilities in ``[0, 1]``.
    target_successes : int, default 16
        Target minimum number of successfully manufactured peptides.
    confidence : float, default 0.90
        Target confidence level for ``recommended_order_size``.
    max_failure_probability : float, default 0.50
        Cutoff for counting ``high_risk_count`` peptides (``1 - p_i >= cutoff``).

    Returns
    -------
    PortfolioDeliveryForecast
    """
    probs: list[float] = []
    high_risk = 0
    hard_stops = 0
    profiles: set[str] = set()
    for item in assessments_or_probs:
        if isinstance(item, ManufacturabilityAssessment):
            p = item.predicted_success_probability
            probs.append(p)
            if item.predicted_failure_probability >= max_failure_probability or item.risk_tier in (
                "high_risk",
                "hard_stop",
            ):
                high_risk += 1
            if item.hard_stop_reasons:
                hard_stops += 1
            profiles.add(item.process_profile)
        else:
            p = float(item)
            if isinstance(item, bool) or not math.isfinite(p) or not (0.0 <= p <= 1.0):
                raise ValueError(f"Success probability must be in [0, 1]; got {item!r}")
            probs.append(p)
            if (1.0 - p) >= max_failure_probability:
                high_risk += 1

    n = len(probs)
    if n == 0:
        return PortfolioDeliveryForecast(
            n_ordered=0,
            target_successes=target_successes,
            confidence=confidence,
            mean_success_probability=0.0,
            expected_successes=0.0,
            prob_at_least_target=1.0 if target_successes <= 0 else 0.0,
            prob_at_least_16=0.0,
            prob_at_least_18=0.0,
            high_risk_count=0,
            hard_stop_count=0,
            recommended_order_size=None,
            process_profile=None,
        )

    pmf = poisson_binomial_pmf(probs)
    expected = sum(probs)
    mean_p = expected / n
    prob_target = 1.0 if target_successes <= 0 else (
        _clamp01(sum(pmf[target_successes:])) if target_successes <= n else 0.0
    )
    prob_16 = _clamp01(sum(pmf[16:])) if n >= 16 else 0.0
    prob_18 = _clamp01(sum(pmf[18:])) if n >= 18 else 0.0
    rec_n = min_order_size_for_target(
        mean_p,
        target_successes=target_successes,
        confidence=confidence,
    )
    profile_label = next(iter(profiles)) if len(profiles) == 1 else (
        "mixed" if len(profiles) > 1 else None
    )
    return PortfolioDeliveryForecast(
        n_ordered=n,
        target_successes=target_successes,
        confidence=confidence,
        mean_success_probability=mean_p,
        expected_successes=expected,
        prob_at_least_target=prob_target,
        prob_at_least_16=prob_16,
        prob_at_least_18=prob_18,
        high_risk_count=high_risk,
        hard_stop_count=hard_stops,
        recommended_order_size=rec_n,
        process_profile=profile_label,
    )
