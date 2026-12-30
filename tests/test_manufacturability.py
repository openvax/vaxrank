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

import pytest

from vaxrank.manufacturability import (
    DEFAULT_MANUFACTURABILITY_RULES,
    MANUFACTURABILITY_RULE_REGISTRY,
    ManufacturabilityScores,
    OPENVAX_V1_MANUFACTURABILITY_RULES,
    compute_manufacturability_tuple,
)


DEFAULT_THRESHOLDS = {
    "max_c_terminal_hydropathy": 1.5,
    "min_kmer_hydropathy": 0.0,
    "max_kmer_hydropathy_low_priority": 1.5,
    "max_kmer_hydropathy_high_priority": 2.5,
}

def test_c_terminal_proline():
    scores = ManufacturabilityScores.from_amino_acids("A" * 6 + "P")
    assert scores.c_terminal_proline

    scores = ManufacturabilityScores.from_amino_acids("A" * 7)
    assert not scores.c_terminal_proline


def test_n_terminal_cysteine():
    scores = ManufacturabilityScores.from_amino_acids("C" + 6 * "A")
    assert scores.difficult_n_terminal_residue

    scores = ManufacturabilityScores.from_amino_acids(7 * "A")
    assert not scores.difficult_n_terminal_residue


def test_n_terminal_glutamic_acid():
    scores = ManufacturabilityScores.from_amino_acids("E" + 6 * "A")
    assert scores.difficult_n_terminal_residue

    scores = ManufacturabilityScores.from_amino_acids(7 * "A")
    assert not scores.difficult_n_terminal_residue


def test_n_terminal_glutamine():
    scores = ManufacturabilityScores.from_amino_acids("Q" + 6 * "A")
    assert scores.difficult_n_terminal_residue

    scores = ManufacturabilityScores.from_amino_acids(7 * "A")
    assert not scores.difficult_n_terminal_residue


def test_asp_pro_bond_count():
    scores = ManufacturabilityScores.from_amino_acids("A" * 7)
    assert scores.aspartate_proline_bond_count == 0

    scores = ManufacturabilityScores.from_amino_acids("DP" + "A" * 7 + "DP")
    assert scores.aspartate_proline_bond_count == 2


def test_cysteine_count():
    scores = ManufacturabilityScores.from_amino_acids("C" * 7)
    assert scores.cysteine_count == 7


def test_cterm_7mer_gravy_score():
    scores = ManufacturabilityScores.from_amino_acids("QLFY" + "A" * 7)
    # hydropathy of alanine is 1.8 from Kyte & Doolittle 1982
    assert scores.cterm_7mer_gravy_score == pytest.approx(1.8)


def test_max_7mer_gravy_score():
    scores = ManufacturabilityScores.from_amino_acids("H" * 3 + "A" * 7)
    # hydropathy of alanine is 1.8, histidine is -3.2
    # from Kyte & Doolittle 1982
    assert scores.max_7mer_gravy_score == pytest.approx(1.8)


def _legacy_manufacturability_tuple(scores, thresholds):
    """Inline replica of the legacy 10-entry tuple — parity baseline."""
    cterm_7mer_gravy = scores.cterm_7mer_gravy_score
    max_7mer_gravy = scores.max_7mer_gravy_score
    return (
        scores.cysteine_count,
        max(0, cterm_7mer_gravy - thresholds["max_c_terminal_hydropathy"]),
        max(0, max_7mer_gravy - thresholds["max_kmer_hydropathy_high_priority"]),
        scores.difficult_n_terminal_residue,
        scores.c_terminal_cysteine,
        scores.c_terminal_proline,
        scores.n_terminal_asparagine,
        scores.aspartate_proline_bond_count,
        max(0, max_7mer_gravy - thresholds["max_kmer_hydropathy_low_priority"]),
        max(0, thresholds["min_kmer_hydropathy"] - max_7mer_gravy),
    )


@pytest.mark.parametrize("seq", [
    "A" * 25,
    "C" * 7 + "A" * 18,
    "Q" + "A" * 23 + "P",
    "DP" + "A" * 21 + "NP",
    "H" * 3 + "A" * 22,
])
def test_openvax_v1_rules_match_legacy_tuple(seq):
    scores = ManufacturabilityScores.from_amino_acids(seq)
    legacy = _legacy_manufacturability_tuple(scores, DEFAULT_THRESHOLDS)
    registry_tuple = compute_manufacturability_tuple(
        scores, DEFAULT_THRESHOLDS, rules="openvax-v1"
    )
    assert legacy == registry_tuple
    assert compute_manufacturability_tuple(
        scores, DEFAULT_THRESHOLDS, rules=OPENVAX_V1_MANUFACTURABILITY_RULES
    ) == legacy


def test_rule_registry_covers_default_and_openvax_v1_orders():
    for rule_name in DEFAULT_MANUFACTURABILITY_RULES:
        assert rule_name in MANUFACTURABILITY_RULE_REGISTRY
    for rule_name in OPENVAX_V1_MANUFACTURABILITY_RULES:
        assert rule_name in MANUFACTURABILITY_RULE_REGISTRY


def test_rule_registry_unknown_rule_raises():
    scores = ManufacturabilityScores.from_amino_acids("A" * 25)
    with pytest.raises(ValueError, match="Unknown manufacturability rule"):
        compute_manufacturability_tuple(scores, DEFAULT_THRESHOLDS, rules=["bogus"])


def test_rule_registry_reorders_and_filters():
    scores = ManufacturabilityScores.from_amino_acids("C" * 3 + "A" * 22)
    # Only two rules, reversed from default order.
    result = compute_manufacturability_tuple(
        scores,
        DEFAULT_THRESHOLDS,
        rules=["cterm_hydropathy", "cysteine_count"],
    )
    assert len(result) == 2
    # cysteine_count should now be at index 1
    assert result[1] == scores.cysteine_count


def test_n_terminal_methionine_flag():
    """N-terminal Met flagged as True; other residues flagged False.
    (Manufacturer concern — oxidation risk. See vaxrank#188.)"""
    assert ManufacturabilityScores.from_amino_acids("M" + "A" * 6).n_terminal_methionine
    assert not ManufacturabilityScores.from_amino_acids("A" * 7).n_terminal_methionine
    # Internal M doesn't count
    assert not ManufacturabilityScores.from_amino_acids("AMAAAAA").n_terminal_methionine


def test_n_terminal_methionine_is_opt_in_not_in_default_rules():
    """Legacy parity: n_terminal_methionine must NOT appear in the default
    rule tuple. Users opt in through manufacturability.rules config."""
    assert "n_terminal_methionine" not in DEFAULT_MANUFACTURABILITY_RULES
    assert "n_terminal_methionine" in MANUFACTURABILITY_RULE_REGISTRY


def test_n_terminal_methionine_rule_in_registry_drives_sort():
    """Using the rule via the registry: N-term M peptide gets a worse
    score than an otherwise-identical N-term A peptide."""
    met_scores = ManufacturabilityScores.from_amino_acids("M" + "A" * 24)
    ala_scores = ManufacturabilityScores.from_amino_acids("A" * 25)
    met_tuple = compute_manufacturability_tuple(
        met_scores, DEFAULT_THRESHOLDS, rules=["n_terminal_methionine"],
    )
    ala_tuple = compute_manufacturability_tuple(
        ala_scores, DEFAULT_THRESHOLDS, rules=["n_terminal_methionine"],
    )
    # Lexicographic: smaller tuple = better, so methionine peptide sorts worse
    assert met_tuple > ala_tuple


def test_topiary_delegation_numeric_parity_native_types_and_batch():
    """Verify Topiary-backed ManufacturabilityScores matches Kyte-Doolittle
    definitions, returns native Python scalar types, and matches batch evaluation (#360).
    """
    import pandas as pd
    from topiary import add_peptide_properties
    from vaxrank.manufacturability import (
        cterm_7mer_gravy_score,
        gravy_score,
        hydropathy_dict,
        max_7mer_gravy_score,
    )

    peptides = [
        "MKLAVSLLTVAGVLAFHAAGGSIIN",
        "QLFYAAAAAAA",
        "HHHAAAAAAA",
        "C" * 3 + "DP" + "N" * 5 + "P",
        "N" + "A" * 10 + "C",
        "SIINFEKL",
    ]
    batch = ManufacturabilityScores.from_amino_acids_batch(peptides)
    topiary_df = add_peptide_properties(
        pd.DataFrame({"peptide": peptides}),
        groups=["manufacturability"],
    )
    assert len(hydropathy_dict) == 20
    assert hydropathy_dict["I"] == pytest.approx(4.5)
    assert hydropathy_dict["R"] == pytest.approx(-4.5)

    for idx, seq in enumerate(peptides):
        single = ManufacturabilityScores.from_amino_acids(seq)
        assert batch[seq] == single
        row = topiary_df.iloc[idx]
        assert type(single.cterm_7mer_gravy_score) is float
        assert type(single.max_7mer_gravy_score) is float
        assert type(single.difficult_n_terminal_residue) is bool
        assert type(single.c_terminal_cysteine) is bool
        assert type(single.c_terminal_proline) is bool
        assert type(single.cysteine_count) is int
        assert type(single.n_terminal_asparagine) is bool
        assert type(single.n_terminal_methionine) is bool
        assert type(single.aspartate_proline_bond_count) is int

        assert single.cterm_7mer_gravy_score == pytest.approx(float(row["cterm_7mer_hydrophobicity"]))
        assert single.max_7mer_gravy_score == pytest.approx(float(row["max_7mer_hydrophobicity"]))
        assert single.difficult_n_terminal_residue is bool(row["difficult_nterm"])
        assert single.c_terminal_cysteine is bool(row["c_terminal_cysteine"])
        assert single.c_terminal_proline is bool(row["c_terminal_proline"])
        assert single.cysteine_count == int(row["cysteine_count"])
        assert single.n_terminal_asparagine is bool(row["n_terminal_asparagine"])
        assert single.n_terminal_methionine is bool(row["n_terminal_methionine"])
        assert single.aspartate_proline_bond_count == int(row["asp_pro_bonds"])

        assert cterm_7mer_gravy_score(seq) == pytest.approx(single.cterm_7mer_gravy_score)
        assert max_7mer_gravy_score(seq) == pytest.approx(single.max_7mer_gravy_score)
        assert gravy_score(seq) == pytest.approx(float(row["hydrophobicity"]))
