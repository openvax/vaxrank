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
}

# Legacy ordering preserved byte-for-byte: this is the exact tuple order
# `peptide_synthesis_difficulty_score_tuple` produced before rules were
# made configurable. Do not reorder without updating parity tests.
DEFAULT_MANUFACTURABILITY_RULES = (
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


def compute_manufacturability_tuple(scores, thresholds, rules=None):
    """Apply the ordered rule list against a ManufacturabilityScores instance.

    ``rules`` defaults to ``DEFAULT_MANUFACTURABILITY_RULES`` (the legacy
    order). Each entry must be a key in ``MANUFACTURABILITY_RULE_REGISTRY``.
    """
    if rules is None:
        rules = DEFAULT_MANUFACTURABILITY_RULES
    tuple_values = []
    for rule_name in rules:
        try:
            fn = MANUFACTURABILITY_RULE_REGISTRY[rule_name]
        except KeyError:
            raise ValueError(
                f"Unknown manufacturability rule '{rule_name}'. "
                f"Available: {sorted(MANUFACTURABILITY_RULE_REGISTRY)}"
            ) from None
        tuple_values.append(fn(scores, thresholds))
    return tuple(tuple_values)
