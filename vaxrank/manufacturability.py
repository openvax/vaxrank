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

"""
Scoring functions for determining which sequences are easy to manufacture using
solid-phase synthesis.

Per-peptide physicochemical property computation is delegated to Topiary's
scalar ``topiary.peptide_properties`` helper and batch
``topiary.add_peptide_properties`` (``topiary>=5.128.0``, see
openvax/vaxrank#360). Vaxrank owns the synthesis thresholds, configurable rule
registry, and lexicographic sort policy.

For more information see: https://github.com/hammerlab/vaxrank/issues/2
"""

from collections import namedtuple
from functools import lru_cache
from typing import NamedTuple

import pandas as pd
from topiary import add_peptide_properties, peptide_properties

from .spps_manufacturability import (
    SPPS_PROCESS_PROFILES,
    ManufacturabilityAssessment,
    PortfolioDeliveryForecast,
    SppsProcessProfile,
    apply_process_profile_overrides,
    assess_peptide_manufacturability,
    assess_peptides_manufacturability_batch,
    forecast_portfolio_delivery,
    min_order_size_for_target,
    normalize_process_profile_spec,
    poisson_binomial_pmf,
    poisson_binomial_prob_at_least,
    resolve_spps_process_profile,
)

# Mapping from Vaxrank ManufacturabilityScores field name ->
# (topiary.properties column name, native Python converter).
_TOPIARY_MANUFACTURABILITY_FIELDS = (
    ("cterm_7mer_gravy_score", "cterm_7mer_hydrophobicity", float),
    ("max_7mer_gravy_score", "max_7mer_hydrophobicity", float),
    ("difficult_n_terminal_residue", "difficult_nterm", bool),
    ("c_terminal_cysteine", "c_terminal_cysteine", bool),
    ("c_terminal_proline", "c_terminal_proline", bool),
    ("cysteine_count", "cysteine_count", int),
    ("n_terminal_asparagine", "n_terminal_asparagine", bool),
    ("n_terminal_methionine", "n_terminal_methionine", bool),
    ("aspartate_proline_bond_count", "asp_pro_bonds", int),
)
_TOPIARY_INCLUDE = [col for _, col, _ in _TOPIARY_MANUFACTURABILITY_FIELDS]
_STANDARD_AMINO_ACIDS = tuple("ACDEFGHIKLMNPQRSTVWY")


def _load_hydropathy_dict() -> dict[str, float]:
    return {
        aa: float(peptide_properties(aa, include=["hydrophobicity"])["hydrophobicity"])
        for aa in _STANDARD_AMINO_ACIDS
    }


# Amino Acid Hydropathy Score (Kyte & Doolittle 1982), sourced from Topiary.
hydropathy_dict: dict[str, float] = _load_hydropathy_dict()


class ManufacturabilityScores(NamedTuple):
    """Per-peptide solid-phase synthesis properties sourced from Topiary."""

    cterm_7mer_gravy_score: float
    max_7mer_gravy_score: float
    difficult_n_terminal_residue: bool
    c_terminal_cysteine: bool
    c_terminal_proline: bool
    cysteine_count: int
    n_terminal_asparagine: bool
    n_terminal_methionine: bool
    aspartate_proline_bond_count: int

    @classmethod
    def from_amino_acids(cls, amino_acids: str) -> "ManufacturabilityScores":
        return _scores_for_peptide(str(amino_acids))

    @classmethod
    def from_amino_acids_batch(
        cls, sequences
    ) -> dict[str, "ManufacturabilityScores"]:
        """Vectorized batch evaluation via ``topiary.add_peptide_properties``."""
        unique = list(dict.fromkeys(str(seq) for seq in sequences))
        if not unique:
            return {}
        return _compute_scores_batch(unique)


def _compute_scores_batch(sequences: list[str]) -> dict[str, ManufacturabilityScores]:
    df = add_peptide_properties(
        pd.DataFrame({"peptide": sequences}),
        include=_TOPIARY_INCLUDE,
    )
    cterm = df["cterm_7mer_hydrophobicity"].tolist()
    max7 = df["max_7mer_hydrophobicity"].tolist()
    diff_n = df["difficult_nterm"].tolist()
    c_cys = df["c_terminal_cysteine"].tolist()
    c_pro = df["c_terminal_proline"].tolist()
    cys_n = df["cysteine_count"].tolist()
    n_asn = df["n_terminal_asparagine"].tolist()
    n_met = df["n_terminal_methionine"].tolist()
    dp_n = df["asp_pro_bonds"].tolist()
    results: dict[str, ManufacturabilityScores] = {}
    for idx, seq in enumerate(sequences):
        results[seq] = ManufacturabilityScores(
            cterm_7mer_gravy_score=float(cterm[idx]),
            max_7mer_gravy_score=float(max7[idx]),
            difficult_n_terminal_residue=bool(diff_n[idx]),
            c_terminal_cysteine=bool(c_cys[idx]),
            c_terminal_proline=bool(c_pro[idx]),
            cysteine_count=int(cys_n[idx]),
            n_terminal_asparagine=bool(n_asn[idx]),
            n_terminal_methionine=bool(n_met[idx]),
            aspartate_proline_bond_count=int(dp_n[idx]),
        )
    return results


@lru_cache(maxsize=8192)
def _scores_for_peptide(amino_acids: str) -> ManufacturabilityScores:
    props = peptide_properties(amino_acids, include=_TOPIARY_INCLUDE)
    return ManufacturabilityScores(
        cterm_7mer_gravy_score=float(props["cterm_7mer_hydrophobicity"]),
        max_7mer_gravy_score=float(props["max_7mer_hydrophobicity"]),
        difficult_n_terminal_residue=bool(props["difficult_nterm"]),
        c_terminal_cysteine=bool(props["c_terminal_cysteine"]),
        c_terminal_proline=bool(props["c_terminal_proline"]),
        cysteine_count=int(props["cysteine_count"]),
        n_terminal_asparagine=bool(props["n_terminal_asparagine"]),
        n_terminal_methionine=bool(props["n_terminal_methionine"]),
        aspartate_proline_bond_count=int(props["asp_pro_bonds"]),
    )


def gravy_score(amino_acids: str) -> float:
    """Mean amino acid hydropathy averaged across residues of a peptide."""
    if not amino_acids:
        return 0.0
    return float(
        peptide_properties(str(amino_acids), include=["hydrophobicity"])[
            "hydrophobicity"
        ]
    )


def max_kmer_gravy_score(amino_acids: str, k: int) -> float:
    """Max GRAVY score of any k-mer window in ``amino_acids``."""
    if k == 7:
        return ManufacturabilityScores.from_amino_acids(amino_acids).max_7mer_gravy_score
    if len(amino_acids) < k:
        return gravy_score(amino_acids)
    return max(
        gravy_score(amino_acids[i:i + k])
        for i in range(len(amino_acids) - k + 1)
    )


def max_7mer_gravy_score(amino_acids: str) -> float:
    return ManufacturabilityScores.from_amino_acids(amino_acids).max_7mer_gravy_score


def cterm_kmer_gravy_score(amino_acids: str, k: int) -> float:
    """Mean hydropathy of last k residues on the C-terminus of the peptide."""
    if k == 7:
        return ManufacturabilityScores.from_amino_acids(amino_acids).cterm_7mer_gravy_score
    if not amino_acids or k <= 0:
        return 0.0
    return gravy_score(amino_acids[-k:])


def cterm_7mer_gravy_score(amino_acids: str) -> float:
    return ManufacturabilityScores.from_amino_acids(amino_acids).cterm_7mer_gravy_score


def difficult_n_terminal_residue(amino_acids: str) -> bool:
    """Is the N-terminus one of {Gln, Glu, Cys}?"""
    return ManufacturabilityScores.from_amino_acids(amino_acids).difficult_n_terminal_residue


def c_terminal_proline(amino_acids: str) -> bool:
    """Is the right-most (C-terminal) amino acid a proline?"""
    return ManufacturabilityScores.from_amino_acids(amino_acids).c_terminal_proline


def c_terminal_cysteine(amino_acids: str) -> bool:
    """Is the right-most (C-terminal) amino acid a cysteine?"""
    return ManufacturabilityScores.from_amino_acids(amino_acids).c_terminal_cysteine


def c_terminal_histidine(amino_acids: str) -> bool:
    """Is the right-most (C-terminal) amino acid a histidine (racemization risk, vaxrank#174)?"""
    return bool(
        peptide_properties(str(amino_acids), include=["c_terminal_histidine"])[
            "c_terminal_histidine"
        ]
    )


def c_terminal_pro_pro(amino_acids: str) -> bool:
    """Does the peptide end in Pro-Pro (high DKP cleavage risk on ester resins)?"""
    return bool(
        peptide_properties(str(amino_acids), include=["c_terminal_pro_pro"])[
            "c_terminal_pro_pro"
        ]
    )


def n_terminal_asparagine(amino_acids: str) -> bool:
    """Is the N-terminal residue an asparagine?"""
    return ManufacturabilityScores.from_amino_acids(amino_acids).n_terminal_asparagine


def n_terminal_methionine(amino_acids: str) -> bool:
    """Is the N-terminal residue a methionine (oxidation risk, vaxrank#188)?"""
    return ManufacturabilityScores.from_amino_acids(amino_acids).n_terminal_methionine


def aspartate_proline_bond_count(amino_acids: str) -> int:
    """Count the number of Asp-Pro (DP) bonds susceptible to acid hydrolysis."""
    return ManufacturabilityScores.from_amino_acids(amino_acids).aspartate_proline_bond_count


def cysteine_count(amino_acids: str) -> int:
    """Count the number of cysteine residues in the peptide."""
    return ManufacturabilityScores.from_amino_acids(amino_acids).cysteine_count


def combine_scoring_functions(*scoring_functions):
    """Build a namedtuple class whose fields mirror ``scoring_functions``."""
    names = [fn.__name__ for fn in scoring_functions]

    class CombinedManufacturabilityScores(namedtuple("ManufacturabilityScores", names)):
        @classmethod
        def from_amino_acids(cls, amino_acids):
            return cls(*[fn(amino_acids) for fn in scoring_functions])

    return CombinedManufacturabilityScores


# Registry of manufacturability rules used to build the lexicographic
# sort tuple in VaccinePeptide. Each rule takes (scores, thresholds) and
# returns one numeric value to minimize.
#
# Thresholds is a dict with keys:
#   max_c_terminal_hydropathy, min_kmer_hydropathy,
#   max_kmer_hydropathy_low_priority, max_kmer_hydropathy_high_priority


def _cysteine_count_rule(scores, _thresholds):
    return scores.cysteine_count


def _cterm_hydropathy_rule(scores, thresholds):
    return max(
        0,
        scores.cterm_7mer_gravy_score - thresholds["max_c_terminal_hydropathy"],
    )


def _max_hydropathy_high_rule(scores, thresholds):
    return max(
        0,
        scores.max_7mer_gravy_score - thresholds["max_kmer_hydropathy_high_priority"],
    )


def _difficult_n_terminal_rule(scores, _thresholds):
    return scores.difficult_n_terminal_residue


def _c_terminal_cysteine_rule(scores, _thresholds):
    return scores.c_terminal_cysteine


def _c_terminal_proline_rule(scores, _thresholds):
    return scores.c_terminal_proline


def _n_terminal_asparagine_rule(scores, _thresholds):
    return scores.n_terminal_asparagine


def _n_terminal_methionine_rule(scores, _thresholds):
    return scores.n_terminal_methionine


def _aspartate_proline_rule(scores, _thresholds):
    return scores.aspartate_proline_bond_count


def _max_hydropathy_low_rule(scores, thresholds):
    return max(
        0,
        scores.max_7mer_gravy_score - thresholds["max_kmer_hydropathy_low_priority"],
    )


def _min_hydropathy_rule(scores, thresholds):
    return max(
        0,
        thresholds["min_kmer_hydropathy"] - scores.max_7mer_gravy_score,
    )


# Process-aware and Topiary-extended rules evaluated against a
# ManufacturabilityAssessment (queried lazily only when requested).
_RISK_TIER_RANK = {
    "high_confidence": 0,
    "moderate_risk": 1,
    "high_risk": 2,
    "hard_stop": 3,
}


def _hard_stop_cliff_rule(assessment, _thresholds):
    return len(assessment.hard_stop_reasons)


def _risk_tier_rule(assessment, _thresholds):
    return _RISK_TIER_RANK.get(assessment.risk_tier, 3)


def _predicted_failure_probability_rule(assessment, _thresholds):
    return round(assessment.predicted_failure_probability, 3)


def _synthesis_risk_rule(assessment, _thresholds):
    return round(assessment.synthesis_risk, 3)


def _chiral_risk_rule(assessment, _thresholds):
    return round(assessment.chiral_risk, 3)


def _purification_risk_rule(assessment, _thresholds):
    return round(assessment.purification_risk, 3)


def _stability_risk_rule(assessment, _thresholds):
    return round(assessment.stability_risk, 3)


def _c_terminal_histidine_rule(assessment, _thresholds):
    return bool(assessment.properties["c_terminal_histidine"])


def _c_terminal_pro_pro_rule(assessment, _thresholds):
    return bool(assessment.properties["c_terminal_pro_pro"])


def _n_terminal_cysteine_rule(assessment, _thresholds):
    return bool(assessment.properties["n_terminal_cysteine"])


def _n_terminal_glutamine_rule(assessment, _thresholds):
    return bool(assessment.properties["n_terminal_glutamine"])


def _n_terminal_glutamate_rule(assessment, _thresholds):
    return bool(assessment.properties["n_terminal_glutamate"])


def _methionine_count_rule(assessment, _thresholds):
    return int(assessment.properties["methionine_count"])


def _oxidation_prone_count_rule(assessment, _thresholds):
    return int(assessment.properties["oxidation_prone_count"])


def _hplc_retention_index_rule(assessment, _thresholds):
    return round(max(0.0, float(assessment.properties["hplc_retention_index"]) - 60.0), 3)


def _asn_gly_count_rule(assessment, _thresholds):
    return int(assessment.properties["asn_gly_count"])


def _fast_deamidation_sites_rule(assessment, _thresholds):
    return int(assessment.properties["fast_deamidation_sites"])


def _neutral_pi_low_charge_rule(assessment, _thresholds):
    dist_pi = float(assessment.properties["distance_from_neutral_pi"])
    abs_q = float(assessment.properties["abs_net_charge_per_residue"])
    return int(dist_pi <= 1.0 and abs_q < 0.05)


def _aspartimide_cycle_exposure_rule(assessment, _thresholds):
    return round(float(assessment.properties["aspartimide_cycle_exposure"]), 3)


ASSESSMENT_MANUFACTURABILITY_RULES = {
    "hard_stop_cliff": _hard_stop_cliff_rule,
    "risk_tier": _risk_tier_rule,
    "predicted_failure_probability": _predicted_failure_probability_rule,
    "synthesis_risk": _synthesis_risk_rule,
    "chiral_risk": _chiral_risk_rule,
    "purification_risk": _purification_risk_rule,
    "stability_risk": _stability_risk_rule,
    "c_terminal_histidine": _c_terminal_histidine_rule,
    "c_terminal_pro_pro": _c_terminal_pro_pro_rule,
    "n_terminal_cysteine": _n_terminal_cysteine_rule,
    "n_terminal_glutamine": _n_terminal_glutamine_rule,
    "n_terminal_glutamate": _n_terminal_glutamate_rule,
    "methionine_count": _methionine_count_rule,
    "oxidation_prone_count": _oxidation_prone_count_rule,
    "hplc_retention_index": _hplc_retention_index_rule,
    "asn_gly_count": _asn_gly_count_rule,
    "fast_deamidation_sites": _fast_deamidation_sites_rule,
    "neutral_pi_low_charge": _neutral_pi_low_charge_rule,
    "aspartimide_cycle_exposure": _aspartimide_cycle_exposure_rule,
}

MANUFACTURABILITY_RULE_REGISTRY = {
    "cysteine_count": _cysteine_count_rule,
    "cterm_hydropathy": _cterm_hydropathy_rule,
    "max_hydropathy_high": _max_hydropathy_high_rule,
    "difficult_n_terminal": _difficult_n_terminal_rule,
    "c_terminal_cysteine": _c_terminal_cysteine_rule,
    "c_terminal_proline": _c_terminal_proline_rule,
    "n_terminal_asparagine": _n_terminal_asparagine_rule,
    "n_terminal_methionine": _n_terminal_methionine_rule,
    "aspartate_proline": _aspartate_proline_rule,
    "max_hydropathy_low": _max_hydropathy_low_rule,
    "min_hydropathy": _min_hydropathy_rule,
    **ASSESSMENT_MANUFACTURABILITY_RULES,
}

# Historical Vaxrank 1.x–4.1.0 10-rule tie-break order (preserved under the
# 'openvax-v1' preset and pinned by builtin:openvax-v1). Do not reorder
# without updating openvax-v1 parity tests.
OPENVAX_V1_MANUFACTURABILITY_RULES = (
    "cysteine_count",
    "cterm_hydropathy",
    "max_hydropathy_high",
    "difficult_n_terminal",
    "c_terminal_cysteine",
    "c_terminal_proline",
    "n_terminal_asparagine",
    "aspartate_proline",
    "max_hydropathy_low",
    "min_hydropathy",
)

# Data-grounded, process-parameterized default rule set built from calibrated
# pepsynth v0.4.0 models and orthogonal mechanistic axes (vaxrank#1404).
DEFAULT_MANUFACTURABILITY_RULES = (
    "hard_stop_cliff",
    "risk_tier",
    "predicted_failure_probability",
    "chiral_risk",
    "purification_risk",
    "synthesis_risk",
    "stability_risk",
)

# Alias kept for callers importing DATA_GROUNDED_MANUFACTURABILITY_RULES (4.1.0).
DATA_GROUNDED_MANUFACTURABILITY_RULES = DEFAULT_MANUFACTURABILITY_RULES

MANUFACTURABILITY_RULE_PRESETS = {
    "default": DEFAULT_MANUFACTURABILITY_RULES,
    "openvax-v1": OPENVAX_V1_MANUFACTURABILITY_RULES,
}


def resolve_manufacturability_rules(rules) -> tuple[str, ...]:
    """Resolve a rule preset name, comma-separated string, or rule sequence.

    Parameters
    ----------
    rules : str, Sequence[str], or None
        ``None`` or ``'default'`` resolves to :data:`DEFAULT_MANUFACTURABILITY_RULES`
        (the data-grounded process-aware rule set). ``'openvax-v1'`` resolves to
        :data:`OPENVAX_V1_MANUFACTURABILITY_RULES` (the historical 2017 10-rule
        tuple). Comma-separated strings (e.g. from CLI) and explicit rule lists
        are validated against :data:`MANUFACTURABILITY_RULE_REGISTRY`.

    Returns
    -------
    tuple[str, ...]
    """
    if rules is None:
        return DEFAULT_MANUFACTURABILITY_RULES
    if isinstance(rules, str):
        stripped = rules.strip()
        if not stripped:
            raise ValueError("Manufacturability rules specification cannot be empty.")
        if stripped in MANUFACTURABILITY_RULE_PRESETS:
            return MANUFACTURABILITY_RULE_PRESETS[stripped]
        names = [tok.strip() for tok in stripped.split(",") if tok.strip()]
    else:
        names = [str(item).strip() for item in rules]
        if len(names) == 1 and names[0] in MANUFACTURABILITY_RULE_PRESETS:
            return MANUFACTURABILITY_RULE_PRESETS[names[0]]
    for rule_name in names:
        if rule_name not in MANUFACTURABILITY_RULE_REGISTRY:
            raise ValueError(
                f"Unknown manufacturability rule '{rule_name}'. "
                f"Presets: {sorted(MANUFACTURABILITY_RULE_PRESETS)}. "
                f"Available rules: {sorted(MANUFACTURABILITY_RULE_REGISTRY)}"
            )
    return tuple(names)


def compute_manufacturability_tuple(
    scores,
    thresholds,
    rules=None,
    *,
    sequence=None,
    process_profile=None,
    assessment=None,
):
    """Apply the ordered rule list against a ManufacturabilityScores instance.

    ``rules`` defaults to ``DEFAULT_MANUFACTURABILITY_RULES`` (the data-grounded
    rule set; pass ``'openvax-v1'`` or ``OPENVAX_V1_MANUFACTURABILITY_RULES`` for
    the historical 10-rule tuple). Process-aware rules in
    ``ASSESSMENT_MANUFACTURABILITY_RULES`` evaluate against ``assessment`` (or
    compute one lazily from ``sequence`` and ``process_profile``).
    """
    resolved_rules = resolve_manufacturability_rules(rules)
    tuple_values = []
    resolved_assessment = assessment
    for rule_name in resolved_rules:
        fn = MANUFACTURABILITY_RULE_REGISTRY[rule_name]
        if rule_name in ASSESSMENT_MANUFACTURABILITY_RULES:
            if resolved_assessment is None:
                if sequence is None:
                    raise ValueError(
                        f"Manufacturability rule '{rule_name}' requires either "
                        f"'sequence' or 'assessment' to be supplied."
                    )
                resolved_assessment = assess_peptide_manufacturability(
                    sequence, process_profile
                )
            tuple_values.append(fn(resolved_assessment, thresholds))
        else:
            tuple_values.append(fn(scores, thresholds))
    return tuple(tuple_values)


__all__ = [
    "ASSESSMENT_MANUFACTURABILITY_RULES",
    "DATA_GROUNDED_MANUFACTURABILITY_RULES",
    "DEFAULT_MANUFACTURABILITY_RULES",
    "MANUFACTURABILITY_RULE_PRESETS",
    "MANUFACTURABILITY_RULE_REGISTRY",
    "ManufacturabilityAssessment",
    "ManufacturabilityScores",
    "OPENVAX_V1_MANUFACTURABILITY_RULES",
    "PortfolioDeliveryForecast",
    "SPPS_PROCESS_PROFILES",
    "SppsProcessProfile",
    "apply_process_profile_overrides",
    "aspartate_proline_bond_count",
    "assess_peptide_manufacturability",
    "assess_peptides_manufacturability_batch",
    "c_terminal_cysteine",
    "c_terminal_histidine",
    "c_terminal_pro_pro",
    "c_terminal_proline",
    "combine_scoring_functions",
    "compute_manufacturability_tuple",
    "cterm_7mer_gravy_score",
    "cterm_kmer_gravy_score",
    "cysteine_count",
    "difficult_n_terminal_residue",
    "forecast_portfolio_delivery",
    "gravy_score",
    "hydropathy_dict",
    "max_7mer_gravy_score",
    "max_kmer_gravy_score",
    "min_order_size_for_target",
    "n_terminal_asparagine",
    "n_terminal_methionine",
    "normalize_process_profile_spec",
    "poisson_binomial_pmf",
    "poisson_binomial_prob_at_least",
    "resolve_manufacturability_rules",
    "resolve_spps_process_profile",
]
