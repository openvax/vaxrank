"""Offline verification tests for the Vaxrank whitepaper, benchmarks, and SVG figures."""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
WHITEPAPER_MD = REPO_ROOT / "docs" / "whitepaper.md"
FIGURES_DIR = REPO_ROOT / "docs" / "assets" / "whitepaper"
BENCHMARK_SCRIPT = REPO_ROOT / "examples" / "whitepaper" / "run_benchmarks.py"
BENCHMARK_JSON = REPO_ROOT / "examples" / "whitepaper" / "benchmark_results.json"

EXPECTED_FIGURES = (
    "fig1_openvax_stack.svg",
    "fig2_cross_dataset_funnel.svg",
    "fig3_sid_platform_and_policies.svg",
    "fig4_epitope_landscape.svg",
)


def test_whitepaper_and_committed_figures_integrity():
    """Verify docs/whitepaper.md, committed benchmark JSON, and compact vector SVGs."""
    text = WHITEPAPER_MD.read_text(encoding="utf-8")
    assert "## Abstract" in text
    assert "## 2. The OpenVax Stack and Library Responsibilities" in text
    assert "## 3. Multi-Dataset Benchmarks Across Antigen Categories" in text

    for fig_name in EXPECTED_FIGURES:
        assert f"assets/whitepaper/{fig_name}" in text
        fig_path = FIGURES_DIR / fig_name
        assert fig_path.is_file(), f"Missing committed figure {fig_path}"
        content = fig_path.read_text(encoding="utf-8")
        assert "<svg" in content and "</svg>" in content
        # Keep committed figures lightweight vector assets (<150 KB each; cf. #791)
        assert fig_path.stat().st_size < 150_000

    data = json.loads(BENCHMARK_JSON.read_text(encoding="utf-8"))
    assert data["schema_version"] == "vaxrank.whitepaper.benchmarks.v1"
    for key in ("sid", "siha", "hcc1395", "colo829", "wlos0001", "b16", "cta"):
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


def test_whitepaper_benchmark_script_offline_smoke(tmp_path):
    """Run examples/whitepaper/run_benchmarks.py in fast offline smoke mode."""
    pytest.importorskip("matplotlib")
    spec = importlib.util.spec_from_file_location("vaxrank_whitepaper_benchmarks", BENCHMARK_SCRIPT)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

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
    for fig_name in EXPECTED_FIGURES:
        svg_path = fig_dir / fig_name
        assert svg_path.is_file() and svg_path.stat().st_size > 1000
