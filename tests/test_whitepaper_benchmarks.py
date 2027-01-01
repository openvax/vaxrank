"""Offline verification tests for the Vaxrank technical report, preprint, benchmarks, and figures."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
TECHNICAL_REPORT_MD = REPO_ROOT / "docs" / "technical-report.md"
WHITEPAPER_MD = REPO_ROOT / "docs" / "whitepaper.md"
TECH_REPORT_FIGURES_DIR = REPO_ROOT / "docs" / "assets" / "technical-report" / "figures"
WHITEPAPER_FIGURES_DIR = REPO_ROOT / "docs" / "assets" / "whitepaper"
TECH_REPORT_PDF = REPO_ROOT / "docs" / "assets" / "technical-report" / "vaxrank-technical-report.pdf"
TECH_REPORT_BUILDER = REPO_ROOT / "scripts" / "build_technical_report.py"

PREPRINT_DIR = REPO_ROOT / "preprint"
PREPRINT_MANUSCRIPT_MD = PREPRINT_DIR / "manuscript.md"
PREPRINT_BUILDER = PREPRINT_DIR / "build_preprint.py"
PREPRINT_FIGURES_DIR = PREPRINT_DIR / "figures"
PREPRINT_LATEX_DIR = PREPRINT_DIR / "latex"

BENCHMARK_SCRIPT = REPO_ROOT / "examples" / "whitepaper" / "run_benchmarks.py"
BENCHMARK_JSON = REPO_ROOT / "examples" / "whitepaper" / "benchmark_results.json"

EXPECTED_FIGURES = (
    "fig1_openvax_stack.svg",
    "fig2_hcc1395_full_exome.svg",
    "fig3_sid_platform_and_policies.svg",
    "fig4_epitope_landscape.svg",
    "fig5_cta_genome_wide_self.svg",
    "fig6_construct_design_and_pooling.svg",
)

SPPS_FIGURES = (
    "fig7_spps_failure_vs_guo_retention.svg",
    "fig8_spps_failure_vs_max_7mer_gravy.svg",
    "fig9_spps_failure_vs_peptide_length.svg",
    "fig10_spps_failure_vs_oxidation_burden.svg",
    "fig11_spps_portfolio_delivery_curve.svg",
)

OFFLINE_SMOKE_FIGURES = (
    "fig1_openvax_stack.svg",
    "fig2_cross_dataset_funnel.svg",
    "fig3_sid_platform_and_policies.svg",
    "fig4_epitope_landscape.svg",
    "fig5_construct_design_and_pooling.svg",
    "fig6_phasing_germline_and_longitudinal.svg",
)


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_technical_report_and_committed_figures_integrity():
    """Verify docs/technical-report.md, whitepaper redirect, benchmark JSON, and compact SVGs."""
    text = TECHNICAL_REPORT_MD.read_text(encoding="utf-8")
    assert "# Vaxrank: Designing personalized cancer vaccines" in text
    assert "### Abstract" in text
    assert "## Running Vaxrank and the OpenVax Stack" in text
    assert "## Ranking Antigens, Self-Screening, and Construct Design" in text
    assert "## Evaluation Across Public Cancer Cohorts" in text
    assert "## Limitations" in text
    assert "<!-- PART: SUPPLEMENT -->" in text
    assert "<!-- PART: APPENDICES -->" in text

    redirect = WHITEPAPER_MD.read_text(encoding="utf-8")
    assert "technical-report.md" in redirect

    for fig_name in EXPECTED_FIGURES + SPPS_FIGURES:
        assert f"assets/technical-report/figures/{fig_name}" in text
        for fig_dir in (TECH_REPORT_FIGURES_DIR, WHITEPAPER_FIGURES_DIR):
            fig_path = fig_dir / fig_name
            assert fig_path.is_file(), f"Missing committed figure {fig_path}"
            content = fig_path.read_text(encoding="utf-8")
            assert "<svg" in content and "</svg>" in content
            # Keep committed figures lightweight vector assets (<150 KB each; cf. #791)
            assert fig_path.stat().st_size < 150_000

    mfg_doc = (REPO_ROOT / "docs" / "manufacturability.md").read_text(encoding="utf-8")
    for fig_name in SPPS_FIGURES:
        assert f"assets/technical-report/figures/{fig_name}" in mfg_doc

    assert TECH_REPORT_PDF.is_file()
    assert TECH_REPORT_PDF.read_bytes().startswith(b"%PDF-")
    assert TECH_REPORT_PDF.stat().st_size > 50_000

    data = json.loads(BENCHMARK_JSON.read_text(encoding="utf-8"))
    assert data["schema_version"] == "vaxrank.whitepaper.benchmarks.v1"
    for key in (
        "sid",
        "siha",
        "hcc1395",
        "colo829",
        "wlos0001",
        "b16",
        "cta",
        "cis_and_germline",
        "construct_design",
        "longitudinal_and_normal",
        "construct_audit",
        "hcc1395_full_exome",
        "cta_genome_wide",
    ):
        assert key in data
    # Verify real NetMHCpan metrics recorded for every live benchmark
    assert data["predictor_backend"] == "netmhcpan"
    assert data["siha"]["admitted_without_attestation"] == 0
    assert data["siha"]["admitted_complete_orfs"] == 1
    assert data["siha"]["held_out_partial_orfs"] == 12
    assert data["siha"]["epitope_metrics"]["best_ic50_peptide"] == "RAHYNIVTF"
    assert data["hcc1395"]["cdna_rna_translated"] == 1
    assert data["hcc1395"]["direct_rna_ranked_peptides"] == 0
    assert data["colo829"]["zero_rna_control_ranked"] == 0
    assert data["cta"]["admitted_count"] == 3
    assert data["cta"]["held_out_count"] == 3
    assert data["cta"]["rejected_count"] == 1

    # Verify modules 8-11 quantitative invariants
    cis = data["cis_and_germline"]
    assert all(row["matches_expected"] for row in cis["cis_mnv_cases"])
    assert cis["unphased_same_codon_guard"]["skipped_unphased_same_codon"] == 2
    assert cis["unphased_same_codon_guard"]["dna_emitted_after_guard"] == 0
    germ = cis["germline_self_proteome"]
    assert germ["plain_ref_catches_germline_self"] is False
    assert germ["germline_overlay_catches_germline_self"] is True
    assert germ["germline_overlay_preserves_somatic_neoepitope"] is True

    cd = data["construct_design"]
    pool3 = [r for r in cd["peptide_pool_sweep"] if r["num_pools"] == 3][0]
    assert pool3["partitioned_same_allele_pairs"] == 0
    assert pool3["cys_max_per_pool"] == 1
    assert cd["manufacturability_scalar_parity"]["scalar_equals_batch"] == 9
    mrna = cd["mrna_joint_optimization"]
    assert mrna["solver"] == "held_karp_dp"
    assert mrna["optimized_burden_strong"] == 0
    assert mrna["biotite_translation_verified"] is True

    ln = data["longitudinal_and_normal"]
    normal_by_state = {r["normal_dna_state"]: r for r in ln["matched_normal_cases"]}
    assert normal_by_state["zero_alt_adequate_coverage"]["attestation_status"] == "admitted"
    assert normal_by_state["low_coverage"]["review_reasons"] == ["matched_normal_dna_low_coverage"]
    assert normal_by_state["observed_alt_support"]["attestation_status"] == "held_out"
    long_by_id = {r["target_id"]: r for r in ln["longitudinal_cases"]}
    assert long_by_id["ARHGAP5_SNV"]["trajectory"] == "persistent"
    assert long_by_id["NAXD_SNV"]["trajectory"] == "latest_unassessed"
    assert long_by_id["NAXD_SNV"]["presence_only_ccf_unknown"] is True
    assert long_by_id["NAXD_SNV"]["latest_region_mean"] is None
    assert long_by_id["SMG5_SNV"]["trajectory"] == "lost_in_latest"

    audit = data["construct_audit"]
    assert audit["n_audited_constructs"] == 3
    assert all(c["mhc_status"] == "predictions_returned" for c in audit["constructs"])

    # Verify full-exome SEQC2 HCC1395 v1.2 and genome-wide OncoRef CTA benchmarks
    hcc_exome = data["hcc1395_full_exome"]
    assert hcc_exome["total_wgs_variants"] == 41482
    assert hcc_exome["exonic_variants"] == 1116
    assert hcc_exome["skipped_unphased_same_codon"] == 12
    assert hcc_exome["translated_coding_variants"] == 368
    assert hcc_exome["ranked_candidates"] == 192
    assert hcc_exome["strong_binders_variants_le_50nm"] == 32
    assert hcc_exome["binders_variants_le_500nm"] == 111
    assert len(hcc_exome["mrna_10_cds_naive"]["synthesis_flags"]) == 2
    assert hcc_exome["mrna_10_cds_synthesis_safe"]["synthesis_flags"] == []

    cta_gw = data["cta_genome_wide"]
    assert cta_gw["evaluated_protein_coding_ctas"] == 621
    assert cta_gw["ctas_with_exact_non_cta_collision"] == 308
    assert cta_gw["total_colliding_9mers"] == 18422


def test_technical_report_html_renderer():
    """Verify scripts/build_technical_report.py renders valid HTML from docs/technical-report.md."""
    pytest.importorskip("markdown")
    mod = _load_module("vaxrank_build_technical_report", TECH_REPORT_BUILDER)
    html = mod.render_report_html(TECHNICAL_REPORT_MD.read_text(encoding="utf-8"))
    assert "Vaxrank: Designing personalized cancer vaccines" in html
    dated = mod.render_report_html(
        "# Vaxrank\nSubtitle\nAuthors\nAffiliations\n**March 12, 2028** · **Vaxrank v5.0**\n### Abstract"
    )
    assert "Living Technical Report · March 2028" in dated
    assert "abstract-box" in html
    assert "part-break" in html
    assert 'href="https://openvax.github.io/vaxrank/unified-antigen-workflow/#erv-and-splice-evidence"' in html
    assert 'href="https://openvax.github.io/vaxrank/assets/technical-report/' in html
    assert 'src="assets/technical-report/figures/' in html
    assert "fig5_cta_genome_wide_self.svg" in html
    assert "fig6_construct_design_and_pooling.svg" in html


def test_preprint_snapshot_integrity_and_latex_renderer():
    """Verify frozen preprint manuscript, figures, LaTeX sources, PDFs, and pure-Python TeX renderer."""
    md_text = PREPRINT_MANUSCRIPT_MD.read_text(encoding="utf-8")
    assert "### Abstract" in md_text
    assert "<!-- PART: SUPPLEMENT -->" in md_text

    for fig_svg in EXPECTED_FIGURES:
        pdf_name = Path(fig_svg).with_suffix(".pdf").name
        assert f"figures/{pdf_name}" in md_text
        fig_pdf = PREPRINT_FIGURES_DIR / pdf_name
        assert fig_pdf.is_file(), f"Missing preprint vector figure {fig_pdf}"
        assert fig_pdf.read_bytes().startswith(b"%PDF-")

    for stem in ("main", "supplement", "combined"):
        tex_path = PREPRINT_LATEX_DIR / f"{stem}.tex"
        pdf_path = PREPRINT_DIR / f"vaxrank-preprint-{stem}.pdf"
        assert tex_path.is_file(), f"Missing LaTeX source {tex_path}"
        assert r"\documentclass" in tex_path.read_text(encoding="utf-8")
        assert pdf_path.is_file(), f"Missing compiled preprint PDF {pdf_path}"
        assert pdf_path.read_bytes().startswith(b"%PDF-")
        assert pdf_path.stat().st_size > 20_000

    # Pure-Python LaTeX rendering smoke (runs in CI without XeLaTeX installed)
    mod = _load_module("vaxrank_build_preprint", PREPRINT_BUILDER)
    main_md, supp_md = (s.strip() for s in md_text.split(mod.SUPPLEMENT_MARKER, 1))
    abstract_tex, main_body_tex = mod.md_body_to_tex(main_md, is_supplement=False)
    _, supp_body_tex = mod.md_body_to_tex(supp_md, is_supplement=True)
    assert "Vaxrank 3.x" in abstract_tex
    assert r"\includegraphics" in main_body_tex
    assert r"\begin{tabularx}" in supp_body_tex
    doc_tex = mod.build_latex_document(
        eyebrow="PREPRINT",
        meta_tex="Test",
        running_left="Rubinsteyn et al.",
        running_right="Preprint",
        abstract_tex=abstract_tex,
        main_body_tex=main_body_tex,
        supp_body_tex=supp_body_tex,
    )
    assert r"\end{document}" in doc_tex


def test_wip_preprint_4_2_snapshot_integrity():
    """Verify the dated Vaxrank 4.2 WiP preprint includes all 11 vector figures and compiles cleanly."""
    wip_dir = REPO_ROOT / "preprints" / "2026-12-30-vaxrank-4.2"
    md_text = (wip_dir / "manuscript.md").read_text(encoding="utf-8")
    assert "### Abstract" in md_text
    assert "<!-- PART: SUPPLEMENT -->" in md_text
    for fig_svg in EXPECTED_FIGURES + SPPS_FIGURES:
        pdf_name = Path(fig_svg).with_suffix(".pdf").name
        assert f"figures/{pdf_name}" in md_text
        fig_pdf = wip_dir / "figures" / pdf_name
        assert fig_pdf.is_file(), f"Missing WiP preprint vector figure {fig_pdf}"
        assert fig_pdf.read_bytes().startswith(b"%PDF-")
    for stem in ("main", "supplement", "combined"):
        pdf_path = wip_dir / f"vaxrank-preprint-{stem}.pdf"
        assert pdf_path.is_file() and pdf_path.read_bytes().startswith(b"%PDF-")
    mod = _load_module("vaxrank_build_preprint_4_2", wip_dir / "build_preprint.py")
    main_md, supp_md = (s.strip() for s in md_text.split(mod.SUPPLEMENT_MARKER, 1))
    abstract_tex, main_body_tex = mod.md_body_to_tex(main_md, is_supplement=False)
    _, supp_body_tex = mod.md_body_to_tex(supp_md, is_supplement=True)
    assert "Vaxrank 4.2" in abstract_tex
    assert "HLA-B*08:01" in main_body_tex
    assert r"\textit{08:01" not in main_body_tex
    assert r"\begin{tabularx}" in supp_body_tex


def test_whitepaper_benchmark_script_offline_smoke(tmp_path):
    """Run examples/whitepaper/run_benchmarks.py in fast offline smoke mode."""
    pytest.importorskip("matplotlib")
    mod = _load_module("vaxrank_whitepaper_benchmarks", BENCHMARK_SCRIPT)

    out_dir = tmp_path / "wp_out"
    fig_dir = tmp_path / "wp_figs"
    rc = mod.main([
        "--offline-smoke",
        "--output-dir", str(out_dir),
        "--figures-dir", str(fig_dir),
    ])
    assert rc == 0
    smoke_json = json.loads((out_dir / "benchmark_results.json").read_text(encoding="utf-8"))
    assert smoke_json["predictor_backend"] == "random"
    assert smoke_json["siha"]["admitted_without_attestation"] == 0
    assert smoke_json["siha"]["admitted_complete_orfs"] == 1
    assert smoke_json["hcc1395"]["direct_rna_ranked_peptides"] == 0
    assert smoke_json["colo829"]["zero_rna_control_ranked"] == 0
    assert smoke_json["cta"]["admitted_count"] == 3
    assert smoke_json["cta"]["rejected_count"] == 1
    assert smoke_json["cis_and_germline"]["unphased_same_codon_guard"]["skipped_unphased_same_codon"] == 2
    parity = smoke_json["construct_design"]["manufacturability_scalar_parity"]
    assert parity["n_constructs"] >= 6
    assert parity["scalar_equals_batch"] == parity["n_constructs"]
    assert smoke_json["construct_audit"]["n_audited_constructs"] == 3
    for fig_name in OFFLINE_SMOKE_FIGURES:
        svg_path = fig_dir / fig_name
        assert svg_path.is_file() and svg_path.stat().st_size > 1000

    # Also exercise the full-exome and genome-wide CTA figure renderers from committed JSON
    committed = json.loads(BENCHMARK_JSON.read_text(encoding="utf-8"))
    fig2_exome = fig_dir / "fig2_hcc1395_full_exome.svg"
    fig5_cta = fig_dir / "fig5_cta_genome_wide_self.svg"
    fig6_construct = fig_dir / "fig6_construct_design_and_pooling.svg"
    mod._render_fig2_hcc1395_full_exome(fig2_exome, committed["hcc1395_full_exome"])
    mod._render_fig6_cta_genome_wide_self(fig5_cta, committed["cta_genome_wide"])
    mod._render_fig5_construct_design_and_pooling(
        fig6_construct,
        committed["construct_design"],
        hcc_exome=committed["hcc1395_full_exome"],
    )
    for extra_svg in (fig2_exome, fig5_cta, fig6_construct):
        assert extra_svg.is_file() and extra_svg.stat().st_size > 1000
