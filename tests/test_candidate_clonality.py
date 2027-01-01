"""Cohort summaries and candidate evidence share the same grouping rules."""

import gzip
import json
from types import SimpleNamespace

import pytest

from vaxrank import load_candidate_clonality
from vaxrank.clonality import (
    CallerClonalityEstimate,
    ClonalityBundle,
    ClonalityPolicy,
    apply_clonality_to_ranked,
    combine_genomic_callers,
    combine_sample_clonality,
    detect_and_load_clonality_file,
    merge_clonality_records,
)
from vaxrank.longitudinal_observations import collect_observations
from vaxrank.report import build_clonality_report_view


def test_scoped_clonality_keeps_cohort_counts_and_global_visits(tmp_path):
    table = tmp_path / "cohort.tsv.gz"
    table.write_bytes(gzip.compress((
        "antigen_id\tmutation_id\tsample_id\tcluster_id\tregion_label\ttimepoint_index\tdna_ccf\tdepth\talt_reads\tci_lower\tclonal_probability\n"
        "\t9:82927102:G:T\t001\t01\tR1\t0\t0.93\t60\t27\t0.8\t1\n"
        "lost\t\t001\t01\tR1\t0\t0.87\t60\t15\t\t\n"
        "lost\t\t002\t01\tR1\t0\t0.87\t60\t15\t\t\n"
        "lost\t\t003\t\tR1\t1\t\t60\t0\t\t\n"
        "other\t\t004\t03\tR2\t2\t0.98\t50\t22\t0.3\t0.9\n"
        "missing\t\t005\t04\tR1\t0\t.\t\t\t\t\n"
        "lowprob\t\t006\t03\tR1\t0\t0.98\t\t\t\t0.2\n"
        "rounded\t\t007\t07\tR1\t0\t0.84999\t\t\t\t\n"
    ).encode()))
    ranked = [(SimpleNamespace(contig="chr9", start=82927102, ref="G", alt="T"), [])]
    full = ClonalityBundle(records=detect_and_load_clonality_file(table))
    scoped = load_candidate_clonality([table], ranked)
    assert scoped.records == {"9:82927102:G:T": full.records["9:82927102:G:T"]}
    saved = json.loads(json.dumps(scoped.to_dict()))
    restored = ClonalityBundle.from_dict(saved)
    assert restored.to_dict() == saved
    assert restored.summary() == {**full.summary(), "cluster_counts": {"01": 1, "03": 2, "07": 1}}
    assert restored.summary()["longitudinal_trajectories"] == {"lost_in_latest": 1}
    assert restored.summary()["n_antigens"] == 6
    for bundle in (scoped, restored):
        _, audit = apply_clonality_to_ranked(ranked, bundle)
        view = build_clonality_report_view({"clonality": bundle.to_dict(), "clonality_audit": audit})
        assert view["total_records"] == 6 and view["matched_candidate_count"] == 1
        assert view["cluster_counts"] == {"01": 1, "03": 2, "07": 1}
        observations = collect_observations([], None, bundle, None)
        assert len(observations["observations"]) == 1
        series = observations["summary"]["targets"]["9:82927102:G:T"]
        assert series == collect_observations([], None, full, None)["summary"]["targets"]["9:82927102:G:T"]
        assert series[0]["latest_scheduled_timepoint"] == "T2"


@pytest.mark.parametrize("mode", ["gate", "tier", "weight", "annotate"])
def test_imported_direct_and_reselected_candidates_share_decisions(tmp_path, mode):
    from vaxrank.vaccine_antigen import AminoAcidInterval, VaccineAntigen
    from .test_vaccine_antigen import admitted_attestation

    table = tmp_path / "observations.json"
    table.write_text(json.dumps([
        {"antigen_id": "Phip", "dna_ccf": 0.9, "source_tool": "pyclone_vi"},
        {"antigen_id": "Wdr13", "dna_ccf": 0.10},
        {"antigen_id": "shared", "dna_ccf": 0.1, "scrna_clonality": 0.15},
        {"antigen_id": "MT", "contig": "MT", "mt_heteroplasmy_tumor": 0.4},
    ]))
    other = tmp_path / "second.tsv"
    other.write_text("antigen_id\tdna_ccf\nshared\t0.9\nignored\t0.8\n")
    policy = ClonalityPolicy(mode=mode)
    dna = combine_genomic_callers([CallerClonalityEstimate(source_tool="direct_cn", ccf=0.15)])
    direct = {"Phip": combine_sample_clonality("Phip", genomic=dna)}
    full = ClonalityBundle(policy, merge_clonality_records(
        [detect_and_load_clonality_file(p, policy=policy) for p in (table, other)] + [direct], policy))
    antigen = VaccineAntigen.from_assembled_mutation_sequence(
        amino_acids="ACDEFGHIKLMNPQRST", targetable_intervals=(AminoAcidInterval(3, 4),),
        tumor_specificity=admitted_attestation(),
        gene_name="Wdr13", source_identifier="Wdr13")
    dataset = SimpleNamespace(antigens={"another": antigen}, mutation_fragments={}, construction_reports=[])
    ranked = [(SimpleNamespace(short_description="Phip"), [])]
    scoped = load_candidate_clonality([table, other], ranked, dataset=dataset,
                                      policy=policy, direct_records=direct)
    assert set(scoped.records) == {"Phip", "Wdr13"}
    assert scoped.records["Phip"].genomic.primary_source == "pyclone_vi"
    assert scoped.summary() == {**full.summary(), "cluster_counts": {}}
    replay = ClonalityBundle.from_dict(json.loads(json.dumps(scoped.to_dict())))
    changed = [(SimpleNamespace(short_description="Wdr13"), [])] + ranked
    assert apply_clonality_to_ranked(changed, replay) == apply_clonality_to_ranked(changed, full)


@pytest.mark.parametrize("row, message", [
    ("P1\tT1\t1\tmaybe", "present"),
    ("P1\tT1\t2\t1", "Conflicting order"),
    ("P2\tT1\t1\t1", "patient"),
])
def test_unmatched_rows_still_validate(tmp_path, row, message):
    path = tmp_path / "cohort.tsv"
    path.write_text("antigen_id\tdna_ccf\tpatient_id\ttimepoint_label\ttimepoint_index\tpresent\n"
                    "Phip\t0.9\tP1\tT1\t1\t1\n"
                    f"unmatched\t0.2\t{row}\n")
    with pytest.raises(ValueError, match=message):
        bundle = load_candidate_clonality([path], [("Phip", [])])
        collect_observations([], None, bundle, "P1")


def test_b16_native_replay_applies_saved_gate_until_overridden(tmp_path):
    from vaxrank.cli.entry_point import run_cli
    from vaxrank.epitope_dataset import EpitopeDataset

    cohort = tmp_path / "calls.tsv"
    cohort.write_text("antigen_id\tdna_ccf\tcluster_id\n9:82927102:G:T\t0.10\t01\n"
                      "X:8125624:C:A\t0.95\t02\nunmatched\t0.92\t03\n")
    native = tmp_path / "first.parquet"
    initial = tmp_path / "first.json"
    run_cli([
        "--vcf", "tests/data/b16.f10/b16.vcf", "--bam", "tests/data/b16.f10/b16.combined.bam",
        "--mhc-predictor", "random", "--mhc-alleles", "H2-Kb,H2-Db", "--mhc-peptide-lengths", "8",
        "--vaccine-peptide-length", "15", "--padding-around-mutation", "0", "--min-epitope-score", "1e-100",
        "--no-processing-aware-annotation", "--clonality-input", str(cohort), "--clonality-mode", "gate",
        "--output-epitopes", str(native), "--output-json-file", str(initial),
    ])
    saved = EpitopeDataset.load(native).selection
    assert len(saved["clonality_audit"]["dropped"]) == 1
    assert saved["clonality"]["summary"]["n_antigens"] == 3
    assert "unmatched" not in saved["clonality"]["records"]
    cohort.unlink()
    for mode, extra in (("gate", []), ("annotate", ["--clonality-mode", "annotate"])):
        report = tmp_path / f"{mode}.json"
        archive = tmp_path / f"{mode}.parquet"
        run_cli(["--external-input", str(native), "--no-processing-aware-annotation",
                 "--output-json-file", str(report), "--output-epitopes", str(archive), *extra])
        replay = EpitopeDataset.load(archive).selection
        audit = replay["clonality_audit"]
        assert audit["mode"] == mode
        assert audit["input_paths"] == [str(cohort)]
        assert len(audit["dropped"]) == (1 if mode == "gate" else 0)
        assert replay["clonality"]["summary"]["cluster_counts"] == {"01": 1, "02": 1, "03": 1}
        assert len(json.loads(report.read_text())["variants"]) == (
            len(json.loads(initial.read_text())["variants"]) + int(mode == "annotate")
        )
