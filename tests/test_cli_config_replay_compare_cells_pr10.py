"""Regression tests for PR 10: CLI, config, replay, compare, text_io, and cells (#1289-#1303)."""

from __future__ import annotations

import gzip
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from vaxrank import cells, rank_inputs, replay_saved_design
from vaxrank.cli import entry_point, mhc_status_cli
from vaxrank.cli.arg_parser import check_args, parse_vaxrank_args
from vaxrank.cli.data_cli import _resolve_prebake_genome
from vaxrank.cli.discoverability import resolve_command_line
from vaxrank.compare import compare_runs, load_run_bundle
from vaxrank.config.loader import load_vaxrank_config
from vaxrank.patient_info import PatientInfo
from vaxrank.text_io import native_table_separator

REPO_ROOT = Path(__file__).resolve().parents[1]
LENS_FIXTURE = REPO_ROOT / "tests" / "data" / "epitope_fixtures" / "lens_example.tsv"


# ---------------------------------------------------------------------------
# #1289 — rank_inputs() and replay_saved_design() wire epitopes: and evidence.ms:
# ---------------------------------------------------------------------------


def test_rank_inputs_and_replay_apply_yaml_epitopes_section_1289(tmp_path):
    cfg = tmp_path / "custom_epitopes.yaml"
    cfg.write_text(
        "epitopes:\n"
        "  min_score: 0.42\n"
        "  scoring_mode: percentile_rank\n"
        "vaccine_peptides:\n"
        "  min_length: 15\n",
        encoding="utf-8",
    )

    run = rank_inputs(LENS_FIXTURE, vaccine_types=["peptide"], config=cfg)
    assert run.epitope_config is not None
    assert run.epitope_config.min_epitope_score == pytest.approx(0.42)
    assert run.epitope_config.scoring_mode == "percentile_rank"

    saved_tsv = tmp_path / "saved_predictions.tsv"
    assert run.dataset is not None
    run.dataset.save(saved_tsv)

    override_cfg = tmp_path / "replay_override.yaml"
    override_cfg.write_text(
        "epitopes:\n"
        "  min_score: 0.15\n"
        "  scoring_mode: affinity\n",
        encoding="utf-8",
    )
    replayed = replay_saved_design(saved_tsv, vaccine_types=["peptide"], config=override_cfg)
    assert replayed.epitope_config is not None
    assert replayed.epitope_config.min_epitope_score == pytest.approx(0.15)
    assert replayed.epitope_config.scoring_mode == "affinity"


def test_rank_inputs_wires_evidence_ms_from_yaml_1289(tmp_path, monkeypatch):
    cfg = tmp_path / "ms_policy.yaml"
    cfg.write_text(
        "evidence:\n"
        "  ms:\n"
        "    parameters:\n"
        "      gain: 0.35\n"
        "epitopes:\n"
        "  min_score: 0.25\n",
        encoding="utf-8",
    )
    captured = {}

    def _fake_load_unified_run(request, epitope_config, options, genome, *, state=None, direct_runner=None):
        captured["epitope_config"] = epitope_config
        return SimpleNamespace(epitope_config=epitope_config)

    monkeypatch.setattr("vaxrank.external_rescoring.load_unified_run", _fake_load_unified_run)
    rank_inputs(LENS_FIXTURE, config=cfg)
    ec = captured["epitope_config"]
    assert ec is not None
    assert ec.min_epitope_score == pytest.approx(0.25)
    assert ec.ms_evidence == {"parameters": {"gain": 0.35}}


# ---------------------------------------------------------------------------
# #1291 — Legacy --input-json-file replay preserves saved design args
# ---------------------------------------------------------------------------


def test_legacy_json_replay_preserves_saved_design_args_1291(tmp_path):
    saved_json = tmp_path / "saved.json"
    out_html = tmp_path / "replayed.html"
    payload = {
        "variants": [],
        "patient_info": PatientInfo(
            patient_id="PT-42",
            vcf_paths=[],
            bam_path="",
            mhc_alleles=["HLA-A*02:01"],
            num_somatic_variants=0,
            num_coding_effect_variants=0,
            num_variants_with_rna_support=0,
            num_variants_with_vaccine_peptides=0,
        ),
        "args": {
            "vaccine_type": ["mrna"],
            "manufacturability": False,
            "wt_epitopes": True,
            "peptide_linker": "GGGGS",
            "mrna_linker": "AAY",
            "output_patient_id": "PT-42",
            "output_html_report": str(tmp_path / "old_report.html"),
        },
    }
    saved_json.write_text(entry_point.serialize_json_nan_tolerant(payload), encoding="utf-8")

    # Replay without design flags: saved design args must survive intact.
    args = parse_vaxrank_args([
        "--input-json-file", str(saved_json),
        "--output-html-report", str(out_html),
    ])
    data = entry_point.ranked_vaccine_peptides_with_metadata_from_parsed_args(args)
    assert data["args"]["vaccine_type"] == ["mrna"]
    assert data["args"]["manufacturability"] is False
    assert data["args"]["wt_epitopes"] is True
    assert data["args"]["peptide_linker"] == "GGGGS"
    assert data["args"]["mrna_linker"] == "AAY"
    assert data["args"]["output_patient_id"] == "PT-42"
    assert data["args"]["output_html_report"] == str(out_html)
    assert args.vaccine_type == ["mrna"]
    assert args.manufacturability is False
    assert args.peptide_linker == "GGGGS"
    # Saved output path must never leak onto runtime args.
    assert args.output_html_report == str(out_html)

    # Explicit CLI overrides must still win over saved values.
    override_args = parse_vaxrank_args([
        "--input-json-file", str(saved_json),
        "--vaccine-type", "peptide",
        "--include-manufacturability-in-report",
        "--peptide-linker", "GPGPG",
        "--output-html-report", str(out_html),
    ])
    override_data = entry_point.ranked_vaccine_peptides_with_metadata_from_parsed_args(override_args)
    assert override_data["args"]["vaccine_type"] == ["peptide"]
    assert override_data["args"]["manufacturability"] is True
    assert override_data["args"]["peptide_linker"] == "GPGPG"
    assert override_data["args"]["wt_epitopes"] is True


# ---------------------------------------------------------------------------
# #1292 — load_vaxrank_config handles empty YAML mapping sections
# ---------------------------------------------------------------------------


def test_load_vaxrank_config_accepts_empty_yaml_sections_1292(tmp_path):
    empty_sections = tmp_path / "empty_sections.yaml"
    empty_sections.write_text(
        "vaccine_peptides:\n"
        "epitopes:\n"
        "peptide:\n"
        "mrna:\n"
        "isovar:\n"
        "evidence:\n",
        encoding="utf-8",
    )
    loaded = load_vaxrank_config(config_path=str(empty_sections))
    assert isinstance(loaded, dict)

    loaded_with_override = load_vaxrank_config(
        config_path=str(empty_sections),
        set_overrides=[
            "vaccine_peptides.min_length=20",
            "epitopes.selection_policy.min_score=0.5",
        ],
    )
    assert loaded_with_override["vaccine_peptides"]["min_length"] == 20
    assert loaded_with_override["epitopes"]["selection_policy"]["min_score"] == pytest.approx(0.5)

    bad_section = tmp_path / "bad_section.yaml"
    bad_section.write_text("vaccine_peptides: 123\n", encoding="utf-8")
    with pytest.raises(ValueError):
        load_vaxrank_config(config_path=str(bad_section))


# ---------------------------------------------------------------------------
# #1295 — vaxrank compare longitudinal selection diff for single-modality runs
# ---------------------------------------------------------------------------


def test_compare_longitudinal_selection_single_modality_manifest_json_1295(tmp_path):
    def _write_single_modality_dir(name: str, sequences: list[str], policy_name: str) -> Path:
        run_dir = tmp_path / name
        run_dir.mkdir()
        manifest = [
            {
                "modality": "peptide",
                "construct_id": f"pep_{idx}",
                "sequence": seq,
                "antigens": [
                    {
                        "aa": seq,
                        "sources": [{"source_identifier": f"SRC_{idx}", "candidate_sequence": seq}],
                    }
                ],
            }
            for idx, seq in enumerate(sequences, start=1)
        ]
        (run_dir / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
        policy = {
            "effective_design": {"vaccine_types": ["peptide"]},
            "effective_vaccine_peptides": {},
            "effective_epitopes": {},
            "effective_constructs": {},
            "longitudinal_selection": {
                "policy": {"name": policy_name},
                "candidates_sha256": "abc123",
                "observations_sha256": "def456",
                "decisions": [
                    {
                        "source_identifier": f"SRC_{idx}",
                        "selected_rank": idx,
                        "windows": [
                            {
                                "source_identifier": f"SRC_{idx}",
                                "sequence": seq,
                                "eligible": True,
                                "reason": "retained",
                                "assessments": [],
                            }
                        ],
                    }
                    for idx, seq in enumerate(sequences, start=1)
                ],
            },
        }
        (run_dir / "selection_policy.json").write_text(json.dumps(policy), encoding="utf-8")
        return run_dir

    dir_a = _write_single_modality_dir("run_a", ["ACDEFGHIKLMNPQ"], "baseline")
    dir_b = _write_single_modality_dir("run_b", ["ACDEFGHIKLMNPQ", "QRSTVWYACDEFGH"], "expanded")

    bundle_a = load_run_bundle(dir_a)
    bundle_b = load_run_bundle(dir_b)
    assert "manifest_json" in bundle_a["files_loaded"]
    assert "peptide_manifest" not in bundle_a["files_loaded"]

    diff = compare_runs(bundle_a, bundle_b)
    longitudinal = diff["longitudinal_selection"]
    assert longitudinal is not None
    assert "peptide" in longitudinal["modalities"]
    assert "mrna" not in longitudinal["modalities"]
    by_seq = {row["sequence"]: row["change"] for row in longitudinal["modalities"]["peptide"]}
    assert by_seq == {
        "ACDEFGHIKLMNPQ": "shared",
        "QRSTVWYACDEFGH": "gained",
    }


# ---------------------------------------------------------------------------
# #1296 & #1297 — --cancer-type conflict and --min-proxy-expression-tpm finite
# ---------------------------------------------------------------------------


def test_cancer_type_conflicts_with_reference_fallback_never_1296(tmp_path):
    vcf = tmp_path / "variants.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n", encoding="utf-8")
    out_csv = tmp_path / "out.csv"

    with pytest.raises(ValueError, match="--reference-fallback never"):
        check_args(parse_vaxrank_args([
            "--vcf", str(vcf),
            "--mhc-predictor", "random",
            "--mhc-alleles", "HLA-A*02:01",
            "--cancer-type", "SKCM",
            "--reference-fallback", "never",
            "--output-csv", str(out_csv),
        ]))

    parsed = parse_vaxrank_args([
        "--vcf", str(vcf),
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--cancer-type", "SKCM",
        "--output-csv", str(out_csv),
    ])
    check_args(parsed)
    assert parsed.reference_fallback == "always"


@pytest.mark.parametrize("bad_tpm", ["inf", "-inf", "nan", "-1.0"])
def test_min_proxy_expression_tpm_rejects_non_finite_and_negative_1297(tmp_path, bad_tpm):
    vcf = tmp_path / "variants.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n", encoding="utf-8")
    out_csv = tmp_path / "out.csv"

    with pytest.raises(ValueError, match="finite non-negative"):
        check_args(parse_vaxrank_args([
            "--vcf", str(vcf),
            "--mhc-predictor", "random",
            "--mhc-alleles", "HLA-A*02:01",
            "--cancer-type", "SKCM",
            f"--min-proxy-expression-tpm={bad_tpm}",
            "--output-csv", str(out_csv),
        ]))


# ---------------------------------------------------------------------------
# #1298 — vaxrank replay routes .json.gz to --input-json-file
# ---------------------------------------------------------------------------


def test_replay_subcommand_routes_json_gz_to_input_json_file_1298():
    handled, argv = resolve_command_line(["replay", "saved.json.gz", "--output-html-report", "out.html"])
    assert handled is False
    assert argv == ["--input-json-file", "saved.json.gz", "--output-html-report", "out.html"]

    handled_upper, argv_upper = resolve_command_line(["replay", "SAVED.JSON.GZ"])
    assert handled_upper is False
    assert argv_upper == ["--input-json-file", "SAVED.JSON.GZ"]

    handled_tsv, argv_tsv = resolve_command_line(["replay", "candidate_predictions.tsv.gz"])
    assert handled_tsv is False
    assert argv_tsv == ["--external-input", "candidate_predictions.tsv.gz"]


# ---------------------------------------------------------------------------
# #1299 — vaxrank mhc-status orphan scRNA flags & I/O path collisions
# ---------------------------------------------------------------------------


def test_mhc_status_cli_rejects_orphan_scrna_flags_and_path_collisions_1299(tmp_path, capsys):
    t1k_file = tmp_path / "t1k.tsv"
    t1k_file.write_text("HLA-A\t2\tHLA-A*02:01\t100.0\t50.0\t.\t0\t0\n", encoding="utf-8")
    out_json = tmp_path / "status.json"
    ntpm_out = tmp_path / "ntpm.tsv"
    summary_out = tmp_path / "summary.json"

    for extra in (
        ["--output-tumor-ntpm", str(ntpm_out)],
        ["--output-scrna-summary", str(summary_out)],
        ["--scrna-chemistry", "10x_5p"],
        ["--scrna-tumor-markers", "EPCAM,KRT18"],
    ):
        with pytest.raises(SystemExit) as excinfo:
            mhc_status_cli.run(["--from-t1k", str(t1k_file), "--output", str(out_json), *extra])
        assert excinfo.value.code == 2
        assert "--scrna-counts and --scrna-clusters" in capsys.readouterr().err

    # Input/output collision must fail without overwriting input file.
    original_content = t1k_file.read_text(encoding="utf-8")
    with pytest.raises(SystemExit) as excinfo:
        mhc_status_cli.run(["--from-t1k", str(t1k_file), "--output", str(t1k_file)])
    assert excinfo.value.code == 2
    assert "collides with input" in capsys.readouterr().err
    assert t1k_file.read_text(encoding="utf-8") == original_content

    # Output/output collision must fail.
    counts = tmp_path / "counts.tsv"
    clusters = tmp_path / "clusters.tsv"
    counts.write_text("gene\tbc1\n", encoding="utf-8")
    clusters.write_text("barcode\tcluster\n", encoding="utf-8")
    with pytest.raises(SystemExit) as excinfo:
        mhc_status_cli.run([
            "--scrna-counts", str(counts),
            "--scrna-clusters", str(clusters),
            "--output", str(out_json),
            "--output-scrna-summary", str(out_json),
        ])
    assert excinfo.value.code == 2
    assert "Output path collision" in capsys.readouterr().err


# ---------------------------------------------------------------------------
# #1301 — vaxrank data prebake validates genome/release/species consistency
# ---------------------------------------------------------------------------


def test_data_prebake_genome_species_release_validation_1301():
    with pytest.raises(ValueError, match="conflicts with --ensembl-release"):
        _resolve_prebake_genome(SimpleNamespace(genome="GRCh37", ensembl_release=112, species=None))

    with pytest.raises(ValueError, match="conflicts with --genome"):
        _resolve_prebake_genome(SimpleNamespace(genome="GRCh38", ensembl_release=None, species="mus_musculus"))

    with pytest.raises(ValueError, match="conflicts with --ensembl-release"):
        _resolve_prebake_genome(SimpleNamespace(genome="110", ensembl_release=112, species=None))

    resolved = _resolve_prebake_genome(
        SimpleNamespace(genome="GRCh38", ensembl_release=112, species="human")
    )
    assert resolved.release == 112
    assert resolved.reference_name == "GRCh38"
    assert resolved.species.latin_name == "homo_sapiens"


# ---------------------------------------------------------------------------
# #1302 — native_table_separator handles nonexistent .tsv.gz/.TSV and .txt
# ---------------------------------------------------------------------------


def test_native_table_separator_nonexistent_tsv_and_txt_sniffing_1302(tmp_path):
    assert native_table_separator(tmp_path / "missing.tsv.gz") == "\t"
    assert native_table_separator(tmp_path / "MISSING.TSV") == "\t"
    assert native_table_separator(tmp_path / "missing.TSV.GZ") == "\t"

    tsv_txt = tmp_path / "table.txt"
    tsv_txt.write_text("# comment\ngene\tvalue\tpvalue\nTP53\t10.0\t0.01\n", encoding="utf-8")
    assert native_table_separator(tsv_txt) == "\t"

    tsv_txt_gz = tmp_path / "table.txt.gz"
    with gzip.open(tsv_txt_gz, "wt", encoding="utf-8") as handle:
        handle.write("gene\tvalue\tpvalue\nTP53\t10.0\t0.01\n")
    assert native_table_separator(tsv_txt_gz) == "\t"

    csv_txt = tmp_path / "comma.txt"
    csv_txt.write_text("gene,value,pvalue\nTP53,10.0,0.01\n", encoding="utf-8")
    assert native_table_separator(csv_txt) == ","


# ---------------------------------------------------------------------------
# #1303 — cells.number rejects booleans and non-finite numbers/strings
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "bad_value",
    [True, False, np.bool_(True), np.bool_(False), "inf", "-inf", "Infinity", "-nan", "NaN", float("inf"), float("-inf")],
)
def test_cells_number_rejects_bool_and_non_finite_1303(bad_value):
    assert cells.number(bad_value) is None
    assert cells.number(bad_value, default=-1.0) == -1.0


def test_cells_number_accepts_finite_scalars_1303():
    assert cells.number(0) == 0.0
    assert cells.number("3.5") == pytest.approx(3.5)
    assert cells.number(-42) == -42.0
