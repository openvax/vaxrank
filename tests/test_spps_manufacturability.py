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

"""Tests for chemistry-parameterized SPPS manufacturability and portfolio delivery."""

from types import SimpleNamespace

import pytest
from topiary import net_charge_at_ph as topiary_net_charge_at_ph
from varcode import Variant

import vaxrank
from vaxrank.manufacturability import (
    DATA_GROUNDED_MANUFACTURABILITY_RULES,
    DEFAULT_MANUFACTURABILITY_RULES,
    MANUFACTURABILITY_RULE_PRESETS,
    MANUFACTURABILITY_RULE_REGISTRY,
    ManufacturabilityScores,
    OPENVAX_V1_MANUFACTURABILITY_RULES,
    c_terminal_histidine,
    c_terminal_pro_pro,
    compute_manufacturability_tuple,
    resolve_manufacturability_rules,
)
from vaxrank.manufacturability_config import ManufacturabilityConfig
from vaxrank.peptide import PeptideConstructConfig, assemble_peptide_constructs
from vaxrank.peptide_pools import net_charge_at_ph
from vaxrank.report_display import compact_manufacturability
from vaxrank.spps_manufacturability import (
    SPPS_PROCESS_PROFILES,
    SppsProcessProfile,
    assess_peptide_manufacturability,
    assess_peptides_manufacturability_batch,
    forecast_portfolio_delivery,
    min_order_size_for_target,
    poisson_binomial_pmf,
    poisson_binomial_prob_at_least,
    resolve_spps_process_profile,
)
from vaxrank.vaccine_peptide import VaccinePeptide


DEFAULT_THRESHOLDS = {
    "max_c_terminal_hydropathy": 1.5,
    "min_kmer_hydropathy": 0.0,
    "max_kmer_hydropathy_low_priority": 1.5,
    "max_kmer_hydropathy_high_priority": 2.5,
}


def _make_vp(
    amino_acids,
    *,
    gene_name="GENE",
    rules=None,
    process_profile=None,
):
    fragment = SimpleNamespace(
        amino_acids=amino_acids,
        gene_name=gene_name,
        mutant_amino_acid_start_offset=0,
        mutant_amino_acid_end_offset=len(amino_acids),
        supporting_reference_transcripts=(),
        n_alt_reads=10,
        n_alt_reads_supporting_protein_sequence=10,
        n_mutant_amino_acids=1,
        mutation_distance_from_edge=5,
    )
    return VaccinePeptide(
        mutant_protein_fragment=fragment,
        epitopes=[],
        manufacturability_rules=rules,
        manufacturability_process_profile=process_profile,
    )


def test_process_profile_presets_and_validation():
    for name, profile in SPPS_PROCESS_PROFILES.items():
        assert profile.name == name
        assert resolve_spps_process_profile(name) == profile

    overridden = resolve_spps_process_profile(
        {"name": "gmp_batch_wang", "formulation": "aqueous_neutral"},
        purity_spec_percent=98.0,
    )
    assert overridden.resin == "wang"
    assert overridden.formulation == "aqueous_neutral"
    assert overridden.purity_spec_percent == 98.0

    with pytest.raises(ValueError, match="Unknown SPPS process profile"):
        resolve_spps_process_profile("nonexistent_chemistry")
    with pytest.raises(ValueError, match="Unknown resin"):
        SppsProcessProfile(name="bad", resin="magic_beads")
    with pytest.raises(ValueError, match="max_failure_probability"):
        SppsProcessProfile(name="bad", max_failure_probability=0.0)


def test_c_terminal_histidine_and_cys_chiral_risk_parameterized_by_chemistry():
    """Issue #174 & #1404: C-terminal His/Cys epimerization is mechanistic and
    must be high on Wang + uronium coupling, low on 2-CTC / His(Boc)."""
    his_seq = "KLAEGRSTVDKLAEGRSTVDKLAEH"
    cys_seq = "KLAEGRSTVDKLAEGRSTVDKLAEC"
    clean_seq = "KLAEGRSTVDKLAEGRSTVDKLAEA"

    assert c_terminal_histidine(his_seq) is True
    assert c_terminal_histidine(clean_seq) is False

    wang_his = assess_peptide_manufacturability(his_seq, "gmp_batch_wang")
    ctc_his = assess_peptide_manufacturability(his_seq, "gmp_batch_2ctc")
    assert wang_his.chiral_risk >= 0.75
    assert ctc_his.chiral_risk <= 0.15
    assert "c_terminal_histidine_ms_blind_spot" in wang_his.out_of_distribution_flags
    assert "c_terminal_histidine_ms_blind_spot" not in ctc_his.out_of_distribution_flags
    assert any("2-CTC" in adv or "His(Boc)" in adv for adv in wang_his.chemist_advisories)

    wang_cys = assess_peptide_manufacturability(cys_seq, "gmp_batch_wang")
    ctc_cys = assess_peptide_manufacturability(cys_seq, "gmp_batch_2ctc")
    assert wang_cys.chiral_risk >= 0.85
    assert ctc_cys.chiral_risk <= 0.15
    assert any("2-CTC" in adv for adv in wang_cys.chemist_advisories)


def test_c_terminal_pro_pro_dkp_parameterized_by_resin():
    """C-terminal Pro-Pro causes severe DKP cleavage on ester resins (Wang /
    JPT cellulose ester) and is suppressed on 2-CTC."""
    pp_seq = "KLAEGRSTVDKLAEPP"
    assert c_terminal_pro_pro(pp_seq) is True
    assert c_terminal_pro_pro("KLAEGRSTVDKLAEPA") is False

    wang = assess_peptide_manufacturability(pp_seq, "gmp_batch_wang")
    jpt = assess_peptide_manufacturability(pp_seq, "jpt_spot")
    ctc = assess_peptide_manufacturability(pp_seq, "gmp_batch_2ctc")
    assert wang.synthesis_risk > ctc.synthesis_risk + 0.20
    assert jpt.predicted_failure_probability >= 0.60
    assert any("diketopiperazine" in adv for adv in wang.chemist_advisories)


def test_formulation_parameterizes_deamidation_and_acid_hydrolysis():
    """Asn-Gly deamidation drives aqueous_neutral risk (with >=2 NG as a hard
    stop), while N-term Gln and Asp-Pro drive aqueous_acidic risk; lyophilized
    storage attenuates aqueous degradation."""
    ng_seq = "KLAENGSTVDKLAENGSTVD"
    dry_ng = assess_peptide_manufacturability(ng_seq, "gmp_batch_wang")
    acid_ng = assess_peptide_manufacturability(
        ng_seq,
        {"name": "gmp_batch_wang", "formulation": "aqueous_acidic"},
    )
    neut_ng = assess_peptide_manufacturability(
        ng_seq,
        {"name": "gmp_batch_wang", "formulation": "aqueous_neutral"},
    )
    assert neut_ng.stability_risk > acid_ng.stability_risk
    assert neut_ng.stability_risk > dry_ng.stability_risk
    assert "extreme_neutral_deamidation_ng_ge_2" in neut_ng.hard_stop_reasons
    assert neut_ng.risk_tier == "hard_stop"
    assert "extreme_neutral_deamidation_ng_ge_2" not in dry_ng.hard_stop_reasons

    qdp_seq = "QLAEDPSTVDKLAEDPSTVD"
    dry_qdp = assess_peptide_manufacturability(qdp_seq, "gmp_batch_wang")
    acid_qdp = assess_peptide_manufacturability(
        qdp_seq,
        {"name": "gmp_batch_wang", "formulation": "aqueous_acidic"},
    )
    assert acid_qdp.stability_risk > dry_qdp.stability_risk
    assert any("Asp-Pro" in adv for adv in acid_qdp.chemist_advisories)
    assert any("pyroglutamate" in adv for adv in acid_qdp.chemist_advisories)


def test_hard_stop_cliffs_vs_probabilistic_hydrophobicity():
    """Verified 90-100% precision cliffs trigger hard_stop, while moderate
    GRAVY (3.0-3.5) remains probabilistic rather than falsely hard-stopped."""
    extreme_hydro = "IIIIIIIIIIIIIILLLLLLLLLLL"
    hard = assess_peptide_manufacturability(extreme_hydro, "gmp_batch_wang")
    assert hard.risk_tier == "hard_stop"
    assert "extreme_hplc_retention_gt_100" in hard.hard_stop_reasons
    assert "extreme_7mer_hydrophobicity_gt_3.8" in hard.hard_stop_reasons
    assert hard.predicted_failure_probability >= 0.90

    ox_heavy = "KMGWCKMGWCKAEGRSTVD"
    gmp_ox = assess_peptide_manufacturability(ox_heavy, "gmp_batch_wang")
    crude_ox = assess_peptide_manufacturability(ox_heavy, "screening_crude")
    assert "extreme_oxidation_burden_mwc_ge_6" in gmp_ox.hard_stop_reasons
    assert "extreme_oxidation_burden_mwc_ge_6" not in crude_ox.hard_stop_reasons

    moderate_gravy = "DKERSTVVVVAAAKDERS"
    mod = assess_peptide_manufacturability(moderate_gravy, "gmp_batch_wang")
    assert 3.0 < float(mod.properties["max_7mer_hydrophobicity"]) < 3.8
    assert mod.hard_stop_reasons == ()


def test_scalar_and_batch_assessment_exact_parity():
    seqs = [
        "SIINFEKL",
        "KLAEGRSTVDKLAEGRSTVDKLAEH",
        "KLAENGSTVDKLAENGSTVD",
        "KLAEGRSTVDKLAEPP",
        "IIIIIIIIIIIIIILLLLLLLLLLL",
    ]
    batch = assess_peptides_manufacturability_batch(seqs, "gmp_batch_wang")
    assert list(batch.keys()) == seqs
    for seq in seqs:
        single = assess_peptide_manufacturability(seq, "gmp_batch_wang")
        assert batch[seq] == single


def test_poisson_binomial_portfolio_delivery_math():
    """Exact Poisson-binomial matches known PGV-001 / Truex clinical math."""
    # Baseline 67% clinical batch rate across 20 peptides:
    # E = 13.4, P(>=16/20) = 15.9%, need 28 ordered for >=90% chance of >=16.
    p67 = [0.67] * 20
    pmf = poisson_binomial_pmf(p67)
    assert len(pmf) == 21
    assert sum(pmf) == pytest.approx(1.0, abs=1e-12)
    f67 = forecast_portfolio_delivery(p67, target_successes=16, confidence=0.90)
    assert f67.expected_successes == pytest.approx(13.4, abs=1e-6)
    assert f67.prob_at_least_16 == pytest.approx(0.1592, abs=1e-3)
    assert f67.recommended_order_size == 28

    # Filtered 90% pool across 20 peptides: P(>=16/20) = 95.7%, N=20 suffices.
    f90 = forecast_portfolio_delivery([0.90] * 20, target_successes=16, confidence=0.90)
    assert f90.prob_at_least_16 == pytest.approx(0.9568, abs=1e-3)
    assert f90.recommended_order_size == 20
    assert min_order_size_for_target(0.90, target_successes=16, confidence=0.90) == 20
    assert poisson_binomial_prob_at_least([0.5, 0.5], 1) == pytest.approx(0.75)

    # Heterogeneous probabilities: 18 easy (0.95) + 2 hard (0.20)
    hetero = forecast_portfolio_delivery(
        [0.95] * 18 + [0.20] * 2,
        target_successes=16,
        max_failure_probability=0.50,
    )
    assert hetero.high_risk_count == 2
    assert hetero.expected_successes == pytest.approx(17.5)
    assert 0.85 < hetero.prob_at_least_16 < 0.99


def test_data_grounded_rules_are_default_and_openvax_v1_preserves_legacy():
    """Data-grounded rules are now the default; 'openvax-v1' preserves the
    historical 10-rule tie-break order."""
    assert DEFAULT_MANUFACTURABILITY_RULES == DATA_GROUNDED_MANUFACTURABILITY_RULES
    assert resolve_manufacturability_rules(None) == DEFAULT_MANUFACTURABILITY_RULES
    assert resolve_manufacturability_rules("default") == DEFAULT_MANUFACTURABILITY_RULES
    assert resolve_manufacturability_rules("openvax-v1") == OPENVAX_V1_MANUFACTURABILITY_RULES
    assert MANUFACTURABILITY_RULE_PRESETS["default"] == DEFAULT_MANUFACTURABILITY_RULES
    assert MANUFACTURABILITY_RULE_PRESETS["openvax-v1"] == OPENVAX_V1_MANUFACTURABILITY_RULES
    for rule in DEFAULT_MANUFACTURABILITY_RULES:
        assert rule in MANUFACTURABILITY_RULE_REGISTRY
    assert "c_terminal_histidine" in MANUFACTURABILITY_RULE_REGISTRY
    assert "c_terminal_histidine" not in OPENVAX_V1_MANUFACTURABILITY_RULES

    clean_vp = _make_vp(
        "KLAEGRSTVDKLAEGRSTVDKLAEA",
        process_profile="gmp_batch_wang",
    )
    his_vp = _make_vp(
        "KLAEGRSTVDKLAEGRSTVDKLAEH",
        process_profile="gmp_batch_wang",
    )
    cliff_vp = _make_vp(
        "IIIIIIIIIIIIIILLLLLLLLLLL",
        process_profile="gmp_batch_wang",
    )
    # Default (no explicit rules=) already uses the data-grounded rules.
    assert clean_vp.lexicographic_sort_key() < his_vp.lexicographic_sort_key()
    assert his_vp.lexicographic_sort_key() < cliff_vp.lexicographic_sort_key()
    assert his_vp.manufacturability_assessment().chiral_risk >= 0.75
    assert his_vp.manufacturability_assessment("gmp_batch_2ctc").chiral_risk <= 0.15

    # Missing sequence on an assessment-backed rule fails early and loudly.
    scores = ManufacturabilityScores.from_amino_acids("KLAEGRSTVDKLAEA")
    with pytest.raises(ValueError, match="requires either 'sequence' or 'assessment'"):
        compute_manufacturability_tuple(
            scores, DEFAULT_THRESHOLDS, rules=("c_terminal_histidine",)
        )


def test_symmetric_yaml_cli_and_python_expressiveness(tmp_path):
    """YAML, CLI, and Python API can all express identical custom chemistry
    profiles and rule presets ('default', 'openvax-v1', or custom rule lists)."""
    from vaxrank.cli.arg_parser import make_vaxrank_arg_parser
    from vaxrank.cli.entry_point import _peptide_construct_options
    from vaxrank.cli.vaccine_config_args import manufacturability_config_from_args
    from vaxrank.config.loader import load_vaxrank_config

    # 1. Python API
    py_mfg = ManufacturabilityConfig(
        process_profile={
            "name": "gmp_batch_wang",
            "resin": "2ctc",
            "formulation": "aqueous_neutral",
            "use_pseudoprolines": True,
            "use_backbone_asp_protection": True,
            "use_his_boc": True,
        },
        max_failure_probability=0.40,
        rules="openvax-v1",
    )
    assert py_mfg.rules == OPENVAX_V1_MANUFACTURABILITY_RULES
    py_prof = py_mfg.resolved_process_profile(purity_spec_percent=98.0)

    # 2. YAML config
    cfg_path = tmp_path / "custom_spps.yaml"
    cfg_path.write_text(
        "peptide:\n"
        "  purity_percent: 98.0\n"
        "  manufacturability:\n"
        "    process_profile:\n"
        "      name: gmp_batch_wang\n"
        "      resin: 2ctc\n"
        "      formulation: aqueous_neutral\n"
        "      use_pseudoprolines: true\n"
        "      use_backbone_asp_protection: true\n"
        "      use_his_boc: true\n"
        "    max_failure_probability: 0.40\n"
        "    rules: openvax-v1\n"
    )
    parser = make_vaxrank_arg_parser()
    yaml_args = parser.parse_args(["--mhc-predictor", "random", "--config", str(cfg_path)])
    yaml_mfg = manufacturability_config_from_args(yaml_args)
    assert yaml_mfg == py_mfg
    assert yaml_mfg.resolved_process_profile(purity_spec_percent=98.0) == py_prof
    yaml_opts = _peptide_construct_options(yaml_args)
    assert resolve_spps_process_profile(
        yaml_opts.process_profile,
        purity_spec_percent=yaml_opts.purity_percent,
        max_failure_probability=yaml_opts.max_failure_probability,
    ) == py_prof

    # 3. CLI flags alone (no YAML)
    cli_args = parser.parse_args([
        "--mhc-predictor", "random",
        "--peptide-purity-percent", "98.0",
        "--peptide-process-profile", "gmp_batch_wang",
        "--peptide-resin", "2ctc",
        "--peptide-formulation", "aqueous_neutral",
        "--peptide-pseudoprolines",
        "--peptide-backbone-asp-protection",
        "--peptide-his-boc",
        "--peptide-max-failure-probability", "0.40",
        "--peptide-manufacturability-rules", "openvax-v1",
    ])
    cli_mfg = manufacturability_config_from_args(cli_args)
    assert cli_mfg == py_mfg
    cli_opts = _peptide_construct_options(cli_args)
    assert resolve_spps_process_profile(
        cli_opts.process_profile,
        purity_spec_percent=cli_opts.purity_percent,
        max_failure_probability=cli_opts.max_failure_probability,
    ) == py_prof

    # 4. builtin:openvax-v1 stays pinned to the historical 10-rule tuple
    openvax_v1_cfg = load_vaxrank_config(config_path="builtin:openvax-v1")
    assert tuple(openvax_v1_cfg["peptide"]["manufacturability"]["rules"]) == OPENVAX_V1_MANUFACTURABILITY_RULES


def test_assemble_peptide_constructs_attaches_assessment_and_portfolio_forecast():
    seqs = [
        "KLAEGRSTVDKLAEGRSTVD",
        "KLAEGRSTVDKLAEGRSTVH",
        "IIIIIIIIIIIIIILLLLLL",
    ]
    pairs = [
        (Variant("1", 100 + i, "A", "T"), [_make_vp(seq, gene_name=f"G{i}")])
        for i, seq in enumerate(seqs)
    ]
    audit = {}
    constructs = assemble_peptide_constructs(
        pairs,
        options=PeptideConstructConfig(process_profile="gmp_batch_wang"),
        selection_audit=audit,
    )
    assert len(constructs) == 3
    assert constructs[0].manufacturability["process_profile"] == "gmp_batch_wang"
    assert 0.0 <= constructs[0].manufacturability["predicted_success_probability"] <= 1.0
    assert constructs[2].manufacturability["risk_tier"] == "hard_stop"
    assert "portfolio_delivery_forecast" in audit
    forecast = audit["portfolio_delivery_forecast"]
    assert forecast["n_ordered"] == 3
    assert forecast["hard_stop_count"] == 1
    assert forecast["process_profile"] == "gmp_batch_wang"

    # Compact table stays single-line and omits verbose list/nested fields.
    compact = dict(compact_manufacturability(constructs[2].manufacturability))
    assert "P(succeed)" in compact
    assert compact["Risk"] == "hard stop"
    assert "chemist advisories" not in compact
    assert "hard stop reasons" not in compact


def test_peptide_pools_net_charge_matches_topiary_exactly():
    for seq in ("", "SIINFEKL", "KRRRRK", "DDDDDEEE", "ACHMNPQWY"):
        for ph in (5.5, 7.0, 7.4, 8.5):
            for acet, amid in ((False, False), (True, False), (True, True)):
                expected = round(
                    float(
                        topiary_net_charge_at_ph(
                            seq,
                            ph=ph,
                            n_term_acetylated=acet,
                            c_term_amidated=amid,
                        )
                    ),
                    2,
                )
                expected = 0.0 if expected == 0.0 else expected
                assert (
                    net_charge_at_ph(
                        seq,
                        ph=ph,
                        n_terminal_acetylation=acet,
                        c_terminal_amidation=amid,
                    )
                    == expected
                )


def test_manufacturability_config_and_public_exports():
    cfg = ManufacturabilityConfig(
        process_profile="gmp_batch_2ctc",
        max_failure_probability=0.40,
        rules=DATA_GROUNDED_MANUFACTURABILITY_RULES,
    )
    assert cfg.process_profile == "gmp_batch_2ctc"
    assert cfg.max_failure_probability == 0.40

    with pytest.raises(ValueError, match="Unknown SPPS process profile"):
        ManufacturabilityConfig(process_profile="bogus")
    with pytest.raises(ValueError, match="max_failure_probability"):
        ManufacturabilityConfig(max_failure_probability=1.5)

    # Top-level lazy public exports work cleanly.
    assert vaxrank.assess_peptide_manufacturability is assess_peptide_manufacturability
    assert vaxrank.forecast_portfolio_delivery is forecast_portfolio_delivery
    assert vaxrank.SPPS_PROCESS_PROFILES is SPPS_PROCESS_PROFILES

    # topiary>=6.70.0 / pepsynth v0.5.0 schema 2.0: crg_filtered_absence_prob
    # replaces retired gmp_purity_risk_prob and must NOT override the
    # process-matched ambient_batch_failure_prob in predicted_failure_probability
    # (openvax/pepsynth#7).
    assessment = assess_peptide_manufacturability("SIINFEKL", "gmp_batch_wang")
    assert "crg_filtered_absence_prob" in assessment.properties
    assert "gmp_purity_risk_prob" not in assessment.properties
    assert 0.0 <= float(assessment.properties["crg_filtered_absence_prob"]) <= 1.0
    assert assessment.predicted_failure_probability == pytest.approx(
        float(assessment.properties["ambient_batch_failure_prob"]),
        abs=1e-12,
    )

    better = assess_peptide_manufacturability("SVIRTLSTIDDVEDRENEKGR", "gmp_batch_wang")
    worse = assess_peptide_manufacturability("LISVIRTLSTIDDVEDRENEK", "gmp_batch_wang")
    assert better.predicted_failure_probability < worse.predicted_failure_probability
    assert better.purification_risk < worse.purification_risk
    assert better.synthesis_risk < worse.synthesis_risk
