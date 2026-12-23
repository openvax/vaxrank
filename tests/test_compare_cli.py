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

"""Tests for ``vaxrank compare`` run-to-run diff CLI (openvax/vaxrank#920)."""

import csv
import json
from pathlib import Path

import pytest

from vaxrank.cli.entry_point import main as vaxrank_main
from vaxrank.compare import (
    ComparePolicy,
    _kendall_tau_b,
    _spearman_rho,
    compare_runs,
    load_run_bundle,
    render_comparison_ascii,
    render_comparison_html,
    write_comparison_outputs,
)
from vaxrank.config import load_vaxrank_config


def _write_ranked_csv(path: Path, rows: list[dict]) -> None:
    fieldnames = [
        "source_rank", "window_rank", "source_kind", "variant_types",
        "rna_product", "source_identifier", "gene_name", "amino_acids",
        "chr", "pos", "ref", "alt", "combined_score", "expression_score",
        "target_epitope_score", "biological_evidence", "cta_targeting",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for r in rows:
            full = {k: "" for k in fieldnames}
            full.update(r)
            writer.writerow(full)


def _write_run_bundle(
    root: Path,
    rows: list[dict],
    *,
    peptide_manifest: list[dict] | None = None,
    mrna_manifest: list[dict] | None = None,
    selection_policy: dict | None = None,
) -> Path:
    root.mkdir(parents=True, exist_ok=True)
    _write_ranked_csv(root / "ranked_candidates.csv", rows)
    if peptide_manifest is not None:
        (root / "peptide").mkdir(parents=True, exist_ok=True)
        (root / "peptide" / "manifest.json").write_text(
            json.dumps(peptide_manifest, indent=2), encoding="utf-8"
        )
    if mrna_manifest is not None:
        (root / "mrna").mkdir(parents=True, exist_ok=True)
        (root / "mrna" / "manifest.json").write_text(
            json.dumps(mrna_manifest, indent=2), encoding="utf-8"
        )
    if selection_policy is not None:
        (root / "selection_policy.json").write_text(
            json.dumps(selection_policy, indent=2), encoding="utf-8"
        )
    return root


def test_compare_policy_validation_and_yaml(tmp_path):
    pol = ComparePolicy()
    assert pol.top_k_values == (5, 10, 20)
    assert pol.primary_top_k == 10
    assert pol.include_pdf is False

    # primary_top_k automatically included in top_k_values
    pol2 = ComparePolicy(top_k_values=(3, 5), primary_top_k=7)
    assert pol2.top_k_values == (3, 5, 7)

    with pytest.raises(ValueError, match="top_k_values"):
        ComparePolicy(top_k_values=())
    with pytest.raises(ValueError, match="top_k_values"):
        ComparePolicy(top_k_values=(True,))
    with pytest.raises(ValueError, match="top_k_values"):
        ComparePolicy(top_k_values="10")
    with pytest.raises(ValueError, match="expression_fold_change_threshold"):
        ComparePolicy(expression_fold_change_threshold=1.0)
    with pytest.raises(ValueError, match="Unknown compare policy"):
        ComparePolicy.resolve({"bogus": 1})

    cfg_path = tmp_path / "compare_policy.yaml"
    cfg_path.write_text(
        "compare:\n"
        "  top_k_values: [3, 5, 15]\n"
        "  primary_top_k: 5\n"
        "  score_relative_change_threshold: 0.15\n"
        "  expression_fold_change_threshold: 2.0\n"
        "  rank_shift_highlight_threshold: 2\n"
    )
    loaded = load_vaxrank_config(config_path=str(cfg_path))
    resolved = ComparePolicy.resolve(loaded["compare"])
    assert resolved.top_k_values == (3, 5, 15)
    assert resolved.primary_top_k == 5
    assert resolved.score_relative_change_threshold == 0.15
    assert resolved.expression_fold_change_threshold == 2.0
    assert resolved.rank_shift_highlight_threshold == 2


def test_rank_correlation_helpers():
    assert _spearman_rho([1, 2, 3, 4], [1, 2, 3, 4]) == pytest.approx(1.0)
    assert _spearman_rho([1, 2, 3, 4], [4, 3, 2, 1]) == pytest.approx(-1.0)
    assert _kendall_tau_b([1, 2, 3, 4], [1, 2, 3, 4]) == pytest.approx(1.0)
    assert _kendall_tau_b([1, 2, 3, 4], [4, 3, 2, 1]) == pytest.approx(-1.0)
    assert _spearman_rho([1], [1]) is None
    assert _kendall_tau_b([1], [1]) is None


def test_compare_runs_attribution_and_construct_diffs(tmp_path):
    run_a = _write_run_bundle(
        tmp_path / "dna_only",
        rows=[
            {
                "source_rank": 1, "window_rank": 1, "source_kind": "variant",
                "source_identifier": "TP53_p.R175H", "gene_name": "TP53",
                "amino_acids": "EVVRHCPHHERCSDSDGLAPPQHLI",
                "chr": "17", "pos": 7675088, "ref": "C", "alt": "T",
                "combined_score": 12.0, "expression_score": 4.0,
                "target_epitope_score": 3.0,
                "biological_evidence": "DNA-only proxy expression",
            },
            {
                "source_rank": 2, "window_rank": 1, "source_kind": "variant",
                "source_identifier": "FSGENE_p.L10fs", "gene_name": "FSGENE",
                "amino_acids": "PSWSLLDLKTGSCTSRWESAWSGLS",
                "chr": "1", "pos": 1000, "ref": "CA", "alt": "C",
                "combined_score": 9.0, "expression_score": 3.0,
                "target_epitope_score": 3.0,
                "biological_evidence": "DNA-only proxy expression",
            },
            {
                "source_rank": 3, "window_rank": 1, "source_kind": "variant",
                "source_identifier": "UNEXPRESSED_p.A1V", "gene_name": "UNEXPRESSED",
                "amino_acids": "MKLPVQRSTVWYACDEFGHIKLMNP",
                "chr": "2", "pos": 2000, "ref": "G", "alt": "A",
                "combined_score": 6.0, "expression_score": 2.0,
                "target_epitope_score": 3.0,
                "biological_evidence": "DNA-only proxy expression",
            },
            # Secondary window row (window_rank=2) must be ignored for primary target rank
            {
                "source_rank": 1, "window_rank": 2, "source_kind": "variant",
                "source_identifier": "TP53_p.R175H", "gene_name": "TP53",
                "amino_acids": "VVRHCPHHERCSDSDGLAPPQHLIR",
                "chr": "17", "pos": 7675088, "ref": "C", "alt": "T",
                "combined_score": 11.5, "expression_score": 4.0,
                "target_epitope_score": 2.8,
            },
        ],
        peptide_manifest=[
            {"modality": "peptide", "name": "peptide_001", "sequence": "EVVRHCPHHERCSDSDGLAPPQHLI",
             "antigen_names": ["TP53_p.R175H"], "pool": 1},
            {"modality": "peptide", "name": "peptide_002", "sequence": "PSWSLLDLKTGSCTSRWESAWSGLS",
             "antigen_names": ["FSGENE_p.L10fs"], "pool": 2},
            {"modality": "peptide", "name": "peptide_003", "sequence": "MKLPVQRSTVWYACDEFGHIKLMNP",
             "antigen_names": ["UNEXPRESSED_p.A1V"], "pool": 1},
        ],
        mrna_manifest=[
            {
                "modality": "mrna", "name": "mrna_001",
                "antigen_names": ["TP53_p.R175H", "FSGENE_p.L10fs"],
                "antigens": [
                    {"name": "TP53_p.R175H", "aa": "EVVRHCPHHERCSDSDGLAPPQHLI", "gene_names": ["TP53"]},
                    {"name": "FSGENE_p.L10fs", "aa": "PSWSLLDLKTGSCTSRWESAWSGLS", "gene_names": ["FSGENE"]},
                ],
            }
        ],
        selection_policy={"name": "openvax-v1", "sha256": "aaa111"},
    )

    run_b = _write_run_bundle(
        tmp_path / "rna_backed",
        rows=[
            {
                "source_rank": 1, "window_rank": 1, "source_kind": "variant",
                "source_identifier": "TP53_p.R175H", "gene_name": "TP53",
                "amino_acids": "EVVRHCPHHERCSDSDGLAPPQHLI",
                "chr": "chr17", "pos": 7675088, "ref": "C", "alt": "T",
                "combined_score": 18.0, "expression_score": 6.0,
                "target_epitope_score": 3.0,
                "biological_evidence": "RNA-supported 36 alt reads",
                "rna_product": "translated",
            },
            {
                "source_rank": 2, "window_rank": 1, "source_kind": "variant",
                "source_identifier": "KRAS_p.G12D", "gene_name": "KRAS",
                "amino_acids": "MTEYKLVVVGADGVGKSALTIQLIQ",
                "chr": "chr12", "pos": 25245350, "ref": "C", "alt": "T",
                "combined_score": 14.0, "expression_score": 5.0,
                "target_epitope_score": 2.8,
                "biological_evidence": "RNA-supported 25 alt reads",
                "rna_product": "translated",
            },
            {
                "source_rank": 3, "window_rank": 1, "source_kind": "variant",
                "source_identifier": "FSGENE_p.L10fs", "gene_name": "FSGENE",
                "amino_acids": "GPHDLLWAHSGRDRPWSGKESTGAI",
                "chr": "chr1", "pos": 1000, "ref": "CA", "alt": "C",
                "combined_score": 1.2, "expression_score": 4.8,
                "target_epitope_score": 0.25,
                "biological_evidence": "RNA-supported 23 alt reads",
                "rna_product": "translated",
            },
        ],
        peptide_manifest=[
            {"modality": "peptide", "name": "peptide_001", "sequence": "EVVRHCPHHERCSDSDGLAPPQHLI",
             "antigen_names": ["TP53_p.R175H"], "pool": 1},
            {"modality": "peptide", "name": "peptide_002", "sequence": "MTEYKLVVVGADGVGKSALTIQLIQ",
             "antigen_names": ["KRAS_p.G12D"], "pool": 2},
            {"modality": "peptide", "name": "peptide_003", "sequence": "GPHDLLWAHSGRDRPWSGKESTGAI",
             "antigen_names": ["FSGENE_p.L10fs"], "pool": 1},
        ],
        mrna_manifest=[
            {
                "modality": "mrna", "name": "mrna_001",
                "antigen_names": ["TP53_p.R175H", "KRAS_p.G12D", "FSGENE_p.L10fs"],
                "antigens": [
                    {"name": "TP53_p.R175H", "aa": "EVVRHCPHHERCSDSDGLAPPQHLI", "gene_names": ["TP53"]},
                    {"name": "KRAS_p.G12D", "aa": "MTEYKLVVVGADGVGKSALTIQLIQ", "gene_names": ["KRAS"]},
                    {"name": "FSGENE_p.L10fs", "aa": "GPHDLLWAHSGRDRPWSGKESTGAI", "gene_names": ["FSGENE"]},
                ],
            }
        ],
        selection_policy={"name": "tesla-recognition-v1", "sha256": "bbb222"},
    )

    comp = compare_runs(
        run_a, run_b,
        policy=ComparePolicy(top_k_values=(2, 3), primary_top_k=3),
        label_a="DNA-only",
        label_b="RNA-backed",
    )
    assert comp["schema"] == "vaxrank.comparison.v1"
    assert comp["policies_differ"] is True
    rp = comp["rank_preservation"]
    assert rp["shared_target_count"] == 2
    assert rp["only_in_a_count"] == 1
    assert rp["only_in_b_count"] == 1
    assert rp["spearman_rho"] == pytest.approx(1.0)
    assert rp["kendall_tau_b"] == pytest.approx(1.0)
    assert rp["top_k"]["3"]["overlap_count"] == 2
    assert rp["top_k"]["3"]["exact_sequence_matches"] == 1
    assert rp["top_k"]["3"]["shifted_window_matches"] == 1

    # Check attributions
    by_key = {row["target_key"]: row for row in comp["targets"]}
    fs_row = by_key["1:1000:CA>C"]
    assert fs_row["sequence_match"] == "shifted"
    assert "peptide_window_shift" in fs_row["attribution"]
    assert "expression_source_change_rna_vs_proxy" in fs_row["attribution"]
    assert "epitope_score_shift" in fs_row["attribution"]

    assert [r["gene_name"] for r in comp["gained_in_top_k"]] == ["KRAS"]
    assert "gained_with_rna_or_filter_inclusion" in comp["gained_in_top_k"][0]["attribution"]
    assert [r["gene_name"] for r in comp["lost_from_top_k"]] == ["UNEXPRESSED"]
    assert "dropped_without_rna_support" in comp["lost_from_top_k"][0]["attribution"]

    # Construct diffs
    pep_diff = comp["construct_diffs"]["peptide"]
    assert pep_diff["exact_match_count"] == 1
    assert pep_diff["shifted_window_count"] == 1
    assert pep_diff["added_count"] == 1
    assert pep_diff["dropped_count"] == 1

    mrna_diff = comp["construct_diffs"]["mrna"]
    assert mrna_diff["exact_match_count"] == 1
    assert mrna_diff["shifted_window_count"] == 1
    assert mrna_diff["added_count"] == 1
    assert mrna_diff["dropped_count"] == 0

    # Renderers + writers
    ascii_txt = render_comparison_ascii(comp)
    assert "Vaxrank Run Comparison" in ascii_txt
    assert "KRAS" in ascii_txt
    assert "UNEXPRESSED" in ascii_txt

    html_txt = render_comparison_html(comp)
    assert "<!DOCTYPE html>" in html_txt
    assert "peptide_window_shift" in html_txt
    assert "PSWSLLDLKTGSCTSRWESAWSGLS" in html_txt
    assert "GPHDLLWAHSGRDRPWSGKESTGAI" in html_txt
    assert "MTEYKLVVVGADGVGKSALTIQLIQ" in html_txt

    out_dir = tmp_path / "diff_out"
    written = write_comparison_outputs(comp, out_dir)
    for kind in ("json", "csv", "ascii", "html"):
        assert Path(written[kind]).is_file()
    loaded_json = json.loads(Path(written["json"]).read_text())
    assert loaded_json["schema"] == "vaxrank.comparison.v1"


def test_compare_cli_via_vaxrank_main(tmp_path, capsys):
    csv_a = tmp_path / "run_a.csv"
    csv_b = tmp_path / "run_b.csv"
    _write_ranked_csv(csv_a, [
        {"source_rank": 1, "window_rank": 1, "source_identifier": "G1_p.A1V",
         "gene_name": "G1", "amino_acids": "AAAAAAAAAAAAAAAAAAAAAAAAA",
         "combined_score": 10.0, "expression_score": 2.0, "target_epitope_score": 5.0},
        {"source_rank": 2, "window_rank": 1, "source_identifier": "G2_p.B2L",
         "gene_name": "G2", "amino_acids": "BBBBBBBBBBBBBBBBBBBBBBBBB",
         "combined_score": 8.0, "expression_score": 2.0, "target_epitope_score": 4.0},
    ])
    _write_ranked_csv(csv_b, [
        {"source_rank": 1, "window_rank": 1, "source_identifier": "G2_p.B2L",
         "gene_name": "G2", "amino_acids": "BBBBBBBBBBBBBBBBBBBBBBBBB",
         "combined_score": 15.0, "expression_score": 5.0, "target_epitope_score": 3.0},
        {"source_rank": 2, "window_rank": 1, "source_identifier": "G1_p.A1V",
         "gene_name": "G1", "amino_acids": "AAAAAAAAAAAAAAAAAAAAAAAAA",
         "combined_score": 10.0, "expression_score": 2.0, "target_epitope_score": 5.0},
    ])

    out_dir = tmp_path / "cli_out"
    vaxrank_main([
        "compare", str(csv_a), str(csv_b),
        "--label-a", "Baseline", "--label-b", "Candidate",
        "--top-k", "1,2", "--primary-top-k", "1",
        "--output-dir", str(out_dir),
    ])
    stdout = capsys.readouterr().out
    assert "Baseline" in stdout
    assert "Candidate" in stdout
    assert (out_dir / "comparison_summary.json").is_file()
    assert (out_dir / "comparable_targets.csv").is_file()
    assert (out_dir / "comparison_report.html").is_file()

    # JSON stdout mode without --output-dir
    vaxrank_main(["compare", str(csv_a), str(csv_b), "--json"])
    payload = json.loads(capsys.readouterr().out)
    assert payload["rank_preservation"]["spearman_rho"] == pytest.approx(-1.0)


def test_load_run_bundle_errors_cleanly(tmp_path):
    with pytest.raises(FileNotFoundError):
        load_run_bundle(tmp_path / "missing")
    empty = tmp_path / "empty_dir"
    empty.mkdir()
    with pytest.raises(ValueError, match="No ranked candidates CSV"):
        load_run_bundle(empty)


def test_compare_preserves_an_empty_ranked_export(tmp_path):
    directory = tmp_path / "empty"
    directory.mkdir()
    ranked = directory / "ranked_candidates.csv"
    _write_ranked_csv(ranked, [])
    baseline = tmp_path / "baseline.csv"
    _write_ranked_csv(baseline, [{"source_identifier": "A", "source_rank": 1}])

    def assert_empty_ranking(path):
        result = compare_runs(path, baseline)
        assert result["run_a"]["ranked_count"] == 0
        assert result["rank_preservation"]["shared_target_count"] == 0
        assert [row["target_key"] for row in result["gained_in_top_k"]] == ["A"]

    assert_empty_ranking(ranked)
    assert_empty_ranking(directory)
    (directory / "candidate_predictions.tsv").write_text("source_identifier\tscore\nA\t1\n")
    assert_empty_ranking(directory)
    ranked.unlink()
    assert compare_runs(directory, baseline)["rank_preservation"]["shared_target_count"] == 1


def test_unrecognized_csv_is_not_a_successful_empty_ranking(tmp_path):
    path = tmp_path / "ranked_candidates.csv"
    path.write_text("unrelated_column\n")
    with pytest.raises(ValueError, match="Unrecognized ranked CSV header"):
        load_run_bundle(path)


def test_compare_pdf_requires_output_dir(tmp_path, capsys):
    csv_a = tmp_path / "a.csv"
    csv_b = tmp_path / "b.csv"
    _write_ranked_csv(csv_a, [
        {"source_rank": 1, "window_rank": 1, "source_identifier": "G1",
         "gene_name": "G1", "amino_acids": "AAAAAAAAAAAAAAAAAAAAAAAAA",
         "combined_score": 5.0},
    ])
    _write_ranked_csv(csv_b, [
        {"source_rank": 1, "window_rank": 1, "source_identifier": "G1",
         "gene_name": "G1", "amino_acids": "AAAAAAAAAAAAAAAAAAAAAAAAA",
         "combined_score": 5.0},
    ])
    with pytest.raises(SystemExit) as exc:
        vaxrank_main(["compare", str(csv_a), str(csv_b), "--pdf"])
    assert exc.value.code == 2
    assert "--output-dir" in capsys.readouterr().err


def test_compare_manifest_only_duplicate_slots_and_empty_jaccard(tmp_path):
    man_a = tmp_path / "a_manifest.json"
    man_b = tmp_path / "b_manifest.json"
    man_a.write_text(json.dumps([
        {"modality": "peptide", "name": "peptide_001", "sequence": "ACDEFGHIKLMNPQRSTVWYACDEF", "antigen_names": ["A1"]},
        {"modality": "peptide", "name": "peptide_002", "sequence": "ACDEFGHIKLMNPQRSTVWYACDEF", "antigen_names": ["A2"]},
    ]))
    man_b.write_text(json.dumps([
        {"modality": "peptide", "name": "peptide_001", "sequence": "ACDEFGHIKLMNPQRSTVWYACDEF", "antigen_names": ["A1"]},
    ]))
    comp = compare_runs(man_a, man_b)
    assert comp["rank_preservation"]["top_k"]["10"]["jaccard"] is None
    pep = comp["construct_diffs"]["peptide"]
    assert pep["slot_count_a"] == 2
    assert pep["slot_count_b"] == 1
    assert pep["exact_match_count"] == 1
    assert pep["dropped_count"] == 1
    assert pep["exact_match_count"] + pep["shifted_window_count"] + pep["dropped_count"] == pep["slot_count_a"]
    # Render cleanly when jaccard is None
    assert "Jaccard n/a" in render_comparison_ascii(comp)
    assert "<!DOCTYPE html>" in render_comparison_html(comp)


def test_compare_reads_effective_policies_emitted_by_native_writer(tmp_path):
    from vaxrank.epitope_dataset import EpitopeDataset
    from .test_epitope_dataset import evidence

    paths = [tmp_path / "a.tsv", tmp_path / "b.tsv"]
    for path, digest in zip(paths, ["a" * 64, "b" * 64]):
        dataset = EpitopeDataset.from_topiary(evidence(), sample_name="demo")
        dataset.selection["run_configuration"] = {"effective_sha256": digest}
        dataset.save(path)

    result = compare_runs(*paths)
    assert result["run_a"]["policy"]["effective_sha256"] == "a" * 64
    assert result["run_b"]["policy"]["effective_sha256"] == "b" * 64
    assert result["policies_differ"]


def test_compare_candidate_predictions_tsv_inputs(tmp_path):
    tsv_a = tmp_path / "a.tsv"
    tsv_b = tmp_path / "b.tsv"
    tsv_a.write_text(
        "# comment metadata\n"
        "source_identifier\tgene_name\tpeptide\tscore\n"
        "TP53_p.R175H\tTP53\tHMTEVVRHC\t0.9\n"
        "KRAS_p.G12D\tKRAS\tVVVGADGVG\t0.4\n"
    )
    tsv_b.write_text(
        "# comment metadata\n"
        "source_identifier\tgene_name\tpeptide\tscore\n"
        "KRAS_p.G12D\tKRAS\tVVVGADGVG\t0.95\n"
        "TP53_p.R175H\tTP53\tHMTEVVRHC\t0.5\n"
    )
    comp = compare_runs(tsv_a, tsv_b, policy=ComparePolicy(top_k_values=(1, 2), primary_top_k=1))
    assert comp["rank_preservation"]["shared_target_count"] == 2
    assert comp["rank_preservation"]["spearman_rho"] == pytest.approx(-1.0)
    assert [r["gene_name"] for r in comp["gained_in_top_k"]] == ["KRAS"]


def test_compare_flat_tsv_prefers_coordinates_over_source_label(tmp_path):
    ranked = tmp_path / "ranked.csv"
    _write_ranked_csv(ranked, [{"chr": "1", "pos": 10, "ref": "A", "alt": "C",
                                "source_identifier": "source1", "amino_acids": "LONGPEPTIDE"}])
    table = tmp_path / "prediction.tsv"
    table.write_text("source_identifier\tchr\tpos\tref\talt\tpeptide\tscore\n"
                     "source1\tchr1\t10\tA\tC\tPEPTIDE\t1\n")
    target, = compare_runs(ranked, table)["targets"]
    assert (target["target_key"], target["status"]) == ("1:10:A>C", "shared")
    assert target["sequence_match"] == "n/a"
    assert "peptide_window_shift" not in target["attribution"]


def test_native_source_identity_preserves_distinct_sources_with_the_same_sequence(tmp_path):
    from dataclasses import replace
    from vaxrank.epitope_dataset import EpitopeDataset
    from .test_epitope_dataset import evidence
    from .test_vaccine_antigen import cta_antigen

    sequence = "SIINFEKLGILGFVFTL"
    dataset = EpitopeDataset.from_topiary(
        evidence(source_sequence_name=[sequence] * 2, source_sequence=[sequence] * 2,
                 peptide_offset=[0, 8]), sample_name="demo")
    antigens = [replace(cta_antigen(sequence), protein_ids=(name,)) for name in ("P1", "P2")]
    dataset.antigens.update(zip(dataset.scoring_frame().prediction_id, antigens))
    # Force the native writer to store the first antigen by shared-record reference.
    dataset.antigens["another-observation"] = antigens[0]
    table = tmp_path / "native.tsv"
    dataset.save(table)
    ranked = tmp_path / "ranked.csv"
    _write_ranked_csv(ranked, [{"source_identifier": a.display_identifier, "amino_acids": sequence}
                               for a in antigens])
    result = compare_runs(ranked, table)
    assert {r["target_key"] for r in result["targets"]} == {"P1", "P2"}
    assert result["rank_preservation"]["shared_target_count"] == 2


def test_compare_parses_native_tsv_dataset_header_ic50_sort_and_linked_peptide_slots(tmp_path):
    from vaxrank.compare import _extract_peptide_slots, _load_predictions_tsv, _policy_summary

    tsv = tmp_path / "candidate_predictions.tsv"
    meta = {
        "selection": {
            "run_configuration": {
                "effective_sha256": "deadbeef1234",
                "effective_vaccine_peptides": {"combined_score_expr": "target_epitope_score * 2"},
                "effective_design": {"vaccine_types": ["mrna"], "max_ranked_sources": 20},
            }
        }
    }
    tsv.write_text(
        f"#vaxrank_dataset=json:{json.dumps(meta)}\n"
        "source_identifier\tgene_name\tpeptide\tkind\tvalue\n"
        "STRONG_p.A1V\tSTRONG\tSIINFEKL\tpMHC_affinity\t15.0\n"
        "WEAK_p.B2L\tWEAK\tAAAAAAAA\tpMHC_affinity\t25000.0\n"
    )
    records, policy_meta, basis = _load_predictions_tsv(tsv)
    assert basis == "Minimum prediction value (pmhc_affinity)"
    # Lower IC50 value (15 nM) MUST rank #1 ahead of 25,000 nM!
    assert [r["gene_name"] for r in records] == ["STRONG", "WEAK"]
    ps = _policy_summary(policy_meta)
    assert ps["effective_sha256"] == "deadbeef1234"
    assert ps["combined_score_expr"] == "target_epitope_score * 2"
    assert ps["vaccine_types"] == ["mrna"]

    # Multi-antigen linked peptide construct expands per-antigen slots
    linked_manifest = [{
        "modality": "peptide",
        "name": "peptide_001",
        "sequence": "ACDEFGHIKAAAAMNPQRSTVW",
        "antigen_names": ["G1_p.A1V", "G2_p.B2L"],
        "pool": 1,
        "antigens": [
            {"name": "G1_p.A1V", "aa": "ACDEFGHIK"},
            {"name": "G2_p.B2L", "aa": "MNPQRSTVW"},
        ],
    }]
    slots = _extract_peptide_slots(linked_manifest)
    assert len(slots) == 2
    assert [s["antigen_label"] for s in slots] == ["G1_p.A1V", "G2_p.B2L"]
    assert [s["sequence"] for s in slots] == ["ACDEFGHIK", "MNPQRSTVW"]



def test_prediction_order_cannot_explain_source_rank_changes(tmp_path):
    ranked = tmp_path / "ranked.csv"
    _write_ranked_csv(ranked, [
        {"source_identifier": "A", "source_rank": 1, "combined_score": 8},
        {"source_identifier": "B", "source_rank": 2, "combined_score": 0.9},
    ])
    predictions = tmp_path / "predictions.tsv"
    predictions.write_text("source_identifier\tscore\nA\t0.8\nB\t0.9\n")
    result = compare_runs(ranked, predictions, policy={"primary_top_k": 1})
    assert result["rank_preservation"]["shared_target_count"] == 2
    assert result["rank_preservation"]["spearman_rho"] is None
    assert result["rank_preservation"]["kendall_tau_b"] is None
    assert result["targets"][0]["score_b"] == 0.8
    assert all(row["attribution"] == ["incomparable_rankings"] for row in result["targets"])
    for render in (render_comparison_ascii, render_comparison_html):
        report = render(result)
        assert "Recorded source ranking" in report
        assert "Maximum prediction row score" in report


def test_compare_uses_cli_recorded_source_ranking(tmp_path):
    from vaxrank.cli.entry_point import run_cli
    from vaxrank.epitope_dataset import EpitopeDataset
    from .test_source_windows_allocation import mixed_source_table

    source = tmp_path / "source.tsv"
    mixed_source_table(source)
    ranked = tmp_path / "ranked.csv"
    native = tmp_path / "predictions.tsv"
    run_cli(["--external-input", str(source), "--output-csv", str(ranked),
             "--output-epitopes", str(native), "--no-processing-aware-annotation",
             "--config-text", "epitopes.score_expr=1 / affinity.value"])
    result = compare_runs(ranked, native)
    assert result["rank_preservation"]["spearman_rho"] == 1
    assert result["run_a"]["ranked_count"] == result["run_b"]["ranked_count"] == 3
    for row in result["targets"]:
        assert row["attribution"] == ["unchanged"]
        assert row["score_b"] == pytest.approx(row["score_a"])
        assert row["sequence_match"] == "exact"

    # An explicitly empty selection still carries the original prediction rows.
    dataset = EpitopeDataset.load(native)
    dataset.selection["source_ranking"] = []
    dataset.save(native)
    assert load_run_bundle(native)["ranked"] == []


def test_mixed_prediction_metrics_keep_identity_without_assigning_ranks(tmp_path):
    table = tmp_path / "mixed.tsv"
    table.write_text("source_identifier\tkind\tvalue\nA\tpMHC_affinity\t300\nB\tpresentation\t0.8\n")
    result = compare_runs(table, table)
    assert result["rank_preservation"]["shared_target_count"] == 2
    assert result["rank_preservation"]["spearman_rho"] is None
    assert result["run_a"]["ranked_count"] == 0
    assert all(row["rank_a"] is None and row["score_b"] is None for row in result["targets"])


def test_compare_prefers_embedded_policy_over_stale_sidecars_and_keeps_legacy_fallback(
    tmp_path, caplog
):
    """Stale loose selection_policy.json cannot clobber embedded metadata (#1166)."""
    import logging
    import shutil
    from vaxrank.cli.entry_point import run_cli

    fixture = Path(__file__).parent / "data" / "epitope_fixtures" / "lens_example.tsv"
    run_a = tmp_path / "a"
    run_b_root_stale = tmp_path / "b_root_stale"
    run_b_sub_stale = tmp_path / "b_sub_stale"
    run_c_matching = tmp_path / "c_matching"
    policy_export = tmp_path / "exported_policy"

    run_a.mkdir()
    run_cli([
        "--external-input", str(fixture),
        "--output-epitopes", str(run_a / "candidate_predictions.tsv"),
        "--output-policy-dir", str(policy_export),
        "--no-processing-aware-annotation",
        "--log-path", str(tmp_path / "gen.log"),
    ])

    # 1. Stale root-level selection_policy.json next to identical candidate_predictions.tsv
    run_b_root_stale.mkdir()
    shutil.copy(run_a / "candidate_predictions.tsv", run_b_root_stale / "candidate_predictions.tsv")
    (run_b_root_stale / "selection_policy.json").write_text('{"name": "unrelated"}\n')

    with caplog.at_level(logging.WARNING, logger="vaxrank.compare"):
        res_root = compare_runs(run_a, run_b_root_stale)
    assert res_root["policies_differ"] is False
    assert res_root["run_b"]["policy"] == res_root["run_a"]["policy"]
    assert res_root["run_b"]["policy_source"] == "embedded_predictions_tsv"
    assert len(res_root["policy_warnings"]) == 1
    assert "Ignoring conflicting sidecar policy file" in res_root["policy_warnings"][0]
    assert "Warning: Ignoring conflicting sidecar policy file" in render_comparison_ascii(res_root)

    # 2. Stale policy/selection_policy.json subdirectory sidecar
    run_b_sub_stale.mkdir()
    shutil.copy(run_a / "candidate_predictions.tsv", run_b_sub_stale / "candidate_predictions.tsv")
    (run_b_sub_stale / "policy").mkdir()
    (run_b_sub_stale / "policy" / "selection_policy.json").write_text('{"name": "stale_subdir"}\n')
    res_sub = compare_runs(run_a, run_b_sub_stale)
    assert res_sub["policies_differ"] is False
    assert res_sub["run_b"]["policy"] == res_sub["run_a"]["policy"]
    assert len(res_sub["policy_warnings"]) == 1
    assert "policy/selection_policy.json" in res_sub["policy_warnings"][0]

    # 3. Matching exported policy produces zero warnings
    run_c_matching.mkdir()
    shutil.copy(run_a / "candidate_predictions.tsv", run_c_matching / "candidate_predictions.tsv")
    shutil.copy(policy_export / "selection_policy.json", run_c_matching / "selection_policy.json")
    res_match = compare_runs(run_a, run_c_matching)
    assert res_match["policies_differ"] is False
    assert res_match["policy_warnings"] == []

    # 4. Legacy directory with NO embedded candidate_predictions.tsv still uses sidecar fallback
    legacy_dir = _write_run_bundle(
        tmp_path / "legacy_dir",
        rows=[{
            "source_rank": 1, "window_rank": 1, "source_kind": "variant",
            "source_identifier": "TP53_p.R175H", "gene_name": "TP53",
            "amino_acids": "EVVRHCPHHERCSDSDGLAPPQHLI",
            "combined_score": 10.0, "expression_score": 2.0, "target_epitope_score": 5.0,
        }],
        selection_policy={"effective_sha256": "legacy-sha", "effective_vaccine_peptides": {"combined_score_expr": "sqrt(n_rna_alt) * target_epitope_score"}},
    )
    legacy_bundle = load_run_bundle(legacy_dir)
    assert legacy_bundle["policy_source"] == "sidecar_selection_policy"
    assert legacy_bundle["policy"]["effective_sha256"] == "legacy-sha"
    assert legacy_bundle["policy_warnings"] == []
