"""Longitudinal selection through native replay and actual product manifests."""

import json
from types import SimpleNamespace

import pytest

from vaxrank.cli.entry_point import run_cli
from vaxrank.compare import compare_runs, load_run_bundle, render_comparison_ascii, render_comparison_html
from vaxrank.epitope_dataset import EpitopeDataset
from vaxrank.longitudinal_observations import AssayObservation, observation_report
from vaxrank.longitudinal_policy import LongitudinalPolicy, apply_longitudinal_policy, policy_from_args


def source_table(tsv_path):
    from dataclasses import replace
    import pandas as pd
    from topiary import TopiaryResult
    from vaxrank.epitope_dataset import ANTIGEN_COLUMN
    from vaxrank.native_serialization import to_native_json
    from .test_vaccine_antigen import cta_antigen

    # Build a 4-target offline Topiary TSV representing early-lost, missing-later,
    # persistent-2-region, and late-emergent targets with distinct 25-aa peptide windows.

    specs = [
        ("EARLY_LOST", "G_EARLY", "MQSIINFEKLAASTVWYFGHIKLMN", 2, 10, 10.0),
        ("MISSING_LATER", "G_MISS", "MQGILGFVFTLASTVWYFGHIKLMN", 2, 11, 20.0),
        ("PERSISTENT_2REG", "G_PERS", "MQNLVPMVATVASTVWYFGHIKLMN", 2, 11, 30.0),
        ("LATE_EMERGENT", "G_EMER", "MQGLLGATCMFASTVWYFGHIKLMN", 2, 11, 40.0),
    ]
    rows = []
    for sid, gene, full_seq, start, end, ic50 in specs:
        antigen = replace(
            cta_antigen(full_seq),
            gene_name=gene,
            gene_id=f"ENSG_{gene}",
            source_identifier=sid,
            protein_ids=(sid,),
        )
        rows.append(dict(
            peptide=full_seq[start:end],
            allele="HLA-A*02:01",
            kind="pMHC_affinity",
            value=ic50,
            prediction_method_name="synthetic",
            predictor_version="1",
            source_sequence=full_seq,
            peptide_offset=start,
            prediction_id=f"{sid}-0",
            sample_name="synthetic-patient",
            host_species="human",
            **{ANTIGEN_COLUMN: to_native_json(antigen)},
        ))
    TopiaryResult(pd.DataFrame(rows)).to_tsv(tsv_path)

    return [entry[2] for entry in specs]


def measurements():
    def row(target, visit, site, value, **kwargs):
        return dict(target_id=target, target_resolution="allele", assay="bulk_dna",
                    timepoint=visit, region_id=site, value=value, adequately_powered=True, **kwargs)
    return [
        row("EARLY_LOST", "T1", "R1", .9), row("EARLY_LOST", "T2", "R1", 0),
        row("MISSING_LATER", "T1", "R1", .8),
        row("PERSISTENT_2REG", "T1", "R1", .7, library_id="L1", pipeline_group="caller1"),
        row("PERSISTENT_2REG", "T1", "R1", .7, library_id="L1", pipeline_group="caller2"),
        row("PERSISTENT_2REG", "T2", "R2", .6),
        row("LATE_EMERGENT", "T1", "R2", 0), row("LATE_EMERGENT", "T2", "R2", .8),
    ]


def manifests(directory):
    return {m: [a['aa'] for p in json.loads((directory / m / 'manifest.json').read_text())
                for a in p['antigens']] for m in ('peptide', 'mrna')}


def test_policy_changes_actual_products_and_replays(tmp_path):
    source, obs = tmp_path / "inputs.tsv", tmp_path / "obs.json"
    sequences = source_table(source)
    obs.write_text(json.dumps(measurements()))
    common = ["--external-input", str(source), "--vaccine-type", "peptide", "mrna",
              "--vaccine-peptide-length", "25", "--peptide-max-constructs", "2",
              "--mrna-antigens-per-construct", "2", "--mrna-max-constructs", "1",
              "--mrna-no-optimize-linkers", "--no-processing-aware-annotation",
              "--config-text", "epitopes.score_expr=1 / affinity.value"]
    baseline, discovery, latest, persistence, replay = [tmp_path / name for name in
        ("baseline", "discovery", "latest", "persistence", "replay")]
    run_cli([*common, "--output-dir", str(baseline)])
    common += ["--longitudinal-observations", str(obs)]
    run_cli([*common, "--output-dir", str(discovery), "--longitudinal-policy", "any_time_discovery"])
    run_cli([*common, "--output-dir", str(latest), "--longitudinal-policy", "latest_assessed_support",
             "--output-html-report", str(tmp_path / "report.html"), "--output-ascii-report", str(tmp_path / "report.txt")])
    run_cli([*common, "--output-dir", str(persistence), "--longitudinal-policy", "persistence",
             "--longitudinal-min-visits", "2", "--longitudinal-min-regions", "2", "--longitudinal-required-assays", "bulk_dna"])
    assert manifests(baseline) == manifests(discovery) == {m: sequences[:2] for m in ("peptide", "mrna")}
    assert manifests(latest) == {m: sequences[2:] for m in ("peptide", "mrna")}
    assert manifests(persistence) == {m: [sequences[2]] for m in ("peptide", "mrna")}
    native = latest / "candidate_predictions.parquet"
    saved = EpitopeDataset.load(native).selection
    audit = saved["longitudinal_selection"]
    assert [d["selected_rank"] for d in audit["decisions"]] == [None, None, 1, 2]
    assert audit["decisions"][1]["windows"][0]["assessments"][0]["last_positive"] == "T1"
    run_cli(["--external-input", str(native), "--output-dir", str(replay), "--no-processing-aware-annotation"])
    again = EpitopeDataset.load(replay / "candidate_predictions.parquet").selection
    assert again["longitudinal_selection"] == audit
    assert manifests(replay) == manifests(latest)
    restored = tmp_path / "rediscovered"
    run_cli(["--external-input", str(native), "--output-dir", str(restored),
             "--longitudinal-policy", "any_time_discovery", "--no-processing-aware-annotation"])
    assert manifests(restored) == manifests(discovery)
    carried = tmp_path / "carried"
    run_cli([*common, "--output-dir", str(carried), "--longitudinal-policy", "latest_assessed_support",
             "--longitudinal-carry-forward"])
    # MISSING_LATER has a higher raw score but fits neither capped product after the two current positives.
    assert manifests(carried) == manifests(latest)
    assert all(r["change"] == "shared" for changes in compare_runs(latest, carried)[
        "longitudinal_selection"]["modalities"].values() for r in changes)
    for setting in ("effective_constructs", "effective_vaccine_peptides"):
        altered = load_run_bundle(latest)
        altered["policy"][setting] = {"combined_score_expr": "42"}
        diff = compare_runs(discovery, altered)
        assert not diff["longitudinal_selection"]["matched_inputs_and_design"]
        assert all("decisions_a" not in r for changes in diff["longitudinal_selection"]["modalities"].values()
                   for r in changes)
    result = compare_runs(discovery, latest)
    comparison = result["longitudinal_selection"]
    assert comparison["matched_inputs_and_design"]
    for m in ("peptide", "mrna"):
        changes = comparison["modalities"][m]
        assert {r["sequence"] for r in changes if r["change"] == "lost"} == set(sequences[:2])
        assert {r["sequence"] for r in changes if r["change"] == "gained"} == set(sequences[2:])
        assert all(r["decisions_a"] and r["decisions_b"] for r in changes)
    assert "latest_assessed_support" in render_comparison_ascii(result)
    assert "latest_assessed_support" in render_comparison_html(result)
    for filename in ("report.html", "report.txt"):
        text = (tmp_path / filename).read_text()
        assert "latest_assessed_support" in text and "EARLY_LOST" in text
        assert "carried forward" not in text.lower()
        assert "L1" in text and "Expression at the latest visit is unassessed" in text
    from weasyprint import HTML
    doc = HTML(filename=str(tmp_path / "report.html")).render()
    assert all(box.position_x + box.width <= page.width + 2 for page in doc.pages
               for box in page._page_box.descendants() if getattr(box, "width", 0))


def test_policy_handles_conflict_power_and_window_resolution():
    from .test_source_windows_allocation import windows
    _, choices = windows()
    source = choices[0].antigen
    first, second = choices[0], choices[2]
    seq = first.amino_acids
    rows = [AssayObservation(target_id=seq, target_resolution="exact_window", assay="rna", value=1,
                             coverage_or_power=5, timepoint="T1", region_id="liver"),
            AssayObservation(target_id=seq, target_resolution="exact_window", assay="dna", value=0,
                             adequately_powered=True, timepoint="T2", region_id="lung")]
    def select(policy, extra=()):
        return apply_longitudinal_policy([(source, [first, second])], observation_report(rows + list(extra)),
                                         LongitudinalPolicy(**policy), SimpleNamespace())
    conditions = dict(name="latest_assessed_support", required_assays=["rna"], carry_forward=True)
    kept, audit = select(conditions)
    assert [w.amino_acids for _, ws in kept for w in ws] == [first.amino_acids]
    assert audit["decisions"][0]["windows"][0]["assessments"][0]["carried_forward"]
    assert not select(dict(conditions, min_power={"rna": 10}))[0]
    assert not select(dict(conditions, required_assays=["rna", "dna"]))[0]
    negative = AssayObservation(target_id=seq, target_resolution="exact_window", assay="rna", value=0,
                                adequately_powered=True, timepoint="T2", region_id="lung")
    kept, audit = select(conditions, [negative])
    assert not kept
    assert audit["decisions"][0]["windows"][0]["assessments"][0]["unresolved_positive_regions"] == ["liver"]
    from dataclasses import replace
    kept, audit = select(conditions, [negative, replace(negative, value=1)])
    assert not kept and audit["decisions"][0]["windows"][0]["assessments"][0]["status"] == "discordant"
    assert select(dict(conditions, conflict_handling="retain_with_flag"), [negative, replace(negative, value=1)])[0]
    assert not select(dict(name="persistence", required_timepoints=["T1", "T2"], required_assays=["rna"]))[0]
    with pytest.raises(ValueError, match="finite"):
        LongitudinalPolicy(min_power={"rna": float("nan")})


def test_carried_forward_secondary_window_cannot_displace_current_window():
    from vaxrank.assembly_antigens import rank_assembly_windows
    from vaxrank.window_selection import select_source_windows
    from .test_source_windows_allocation import windows

    full, choices = windows()
    selected = select_source_windows(choices)
    strong, current = selected[:2]
    rows = [AssayObservation(target_id=w.amino_acids, target_resolution="exact_window", assay="rna",
                             value=1, adequately_powered=True, region_id="liver", timepoint=visit)
            for w, visit in ((strong, "T1"), (current, "T2"))]
    ranked, _ = apply_longitudinal_policy([(full.antigen, selected)], observation_report(rows),
        LongitudinalPolicy(name="latest_assessed_support", carry_forward=True), SimpleNamespace())
    assert strong.combined_score > current.combined_score
    assert [ws[0].amino_acids for _, ws in rank_assembly_windows(ranked)] == [current.amino_acids, strong.amino_acids]


def test_persistence_unassessed_visits_and_single_required_timepoint():
    from .test_source_windows_allocation import windows

    _, choices = windows()
    source = choices[0].antigen
    window = choices[0]
    seq = window.amino_acids
    rows = [
        AssayObservation(target_id=seq, target_resolution="exact_window", assay="bulk_dna",
                         value=0.8, adequately_powered=True, timepoint="T1", region_id="R1"),
        AssayObservation(target_id="OTHER", target_resolution="exact_window", assay="bulk_dna",
                         value=0.5, adequately_powered=True, timepoint="T2", region_id="R2"),
    ]
    report = observation_report(rows)

    # T1 positive + T2 unassessed is unresolved under persistence (not proven insufficient).
    kept_excl, audit_excl = apply_longitudinal_policy(
        [(source, [window])], report,
        LongitudinalPolicy(name="persistence", required_assays=["bulk_dna"], unknown_handling="exclude"),
        SimpleNamespace(),
    )
    assert not kept_excl
    assert audit_excl["decisions"][0]["windows"][0]["assessments"][0]["status"] == "unassessed"

    kept_ret, audit_ret = apply_longitudinal_policy(
        [(source, [window])], report,
        LongitudinalPolicy(name="persistence", required_assays=["bulk_dna"], unknown_handling="retain_lower_tier"),
        SimpleNamespace(),
    )
    assert len(kept_ret) == 1
    assert audit_ret["decisions"][0]["windows"][0]["tier"] == 2

    # An adequate negative at T2 is measured insufficient persistence, not retained as unknown.
    neg_report = observation_report(rows + [
        AssayObservation(target_id=seq, target_resolution="exact_window", assay="bulk_dna",
                         value=0.0, adequately_powered=True, timepoint="T2", region_id="R1"),
    ])
    kept_neg, audit_neg = apply_longitudinal_policy(
        [(source, [window])], neg_report,
        LongitudinalPolicy(name="persistence", required_assays=["bulk_dna"], unknown_handling="retain_lower_tier"),
        SimpleNamespace(),
    )
    assert not kept_neg
    assert audit_neg["decisions"][0]["windows"][0]["assessments"][0]["status"] == "insufficient_persistence"

    # Positive at R1 in both T1 and T2 while R2 is unassessed leaves min_regions=2 unassessed.
    pos_r1_both = observation_report(rows + [
        AssayObservation(target_id=seq, target_resolution="exact_window", assay="bulk_dna",
                         value=0.7, adequately_powered=True, timepoint="T2", region_id="R1"),
    ])
    kept_reg, audit_reg = apply_longitudinal_policy(
        [(source, [window])], pos_r1_both,
        LongitudinalPolicy(name="persistence", required_assays=["bulk_dna"], min_visits=2,
                           min_regions=2, unknown_handling="retain_lower_tier"),
        SimpleNamespace(),
    )
    assert len(kept_reg) == 1
    assert audit_reg["decisions"][0]["windows"][0]["assessments"][0]["status"] == "unassessed"

    # A single required timepoint defaults min_visits to 1 instead of silently requiring 2.
    single_tp = LongitudinalPolicy(name="persistence", required_timepoints=["T1"], required_assays=["bulk_dna"])
    assert single_tp.min_visits == 1
    kept_single, _ = apply_longitudinal_policy([(source, [window])], report, single_tp, SimpleNamespace())
    assert len(kept_single) == 1

    # Replay overriding --longitudinal-required-timepoints recalculates min_visits unless explicitly set.
    replayed = policy_from_args(
        SimpleNamespace(longitudinal_required_timepoints="T1"),
        {"name": "persistence", "min_visits": 2, "required_assays": ["bulk_dna"]},
        report,
    )
    assert replayed.min_visits == 1 and replayed.required_timepoints == ["T1"]

    with pytest.raises(ValueError, match="min_visits"):
        LongitudinalPolicy(name="persistence", required_timepoints=["T1"], min_visits=2)


def test_longitudinal_selection_ascii_report_does_not_html_escape(tmp_path):
    source, obs = tmp_path / "inputs.tsv", tmp_path / "obs.json"
    source_table(source)
    obs.write_text(json.dumps([
        dict(target_id="EARLY_LOST", target_resolution="allele", assay="bulk_dna",
             measurement_type="dna&rna", unit="reads<10", timepoint="T1",
             region_id="liver&lung", value=0.9, adequately_powered=True),
        dict(target_id="EARLY_LOST", target_resolution="allele", assay="bulk_dna",
             measurement_type="dna&rna", unit="reads<10", timepoint="T2",
             region_id="brain", value=0.0, adequately_powered=True),
    ]))
    txt_report, html_report = tmp_path / "report.txt", tmp_path / "report.html"
    run_cli([
        "--external-input", str(source),
        "--longitudinal-observations", str(obs),
        "--longitudinal-policy", "latest_assessed_support",
        "--no-processing-aware-annotation",
        "--config-text", "epitopes.score_expr=1 / affinity.value",
        "--output-dir", str(tmp_path / "out"),
        "--output-ascii-report", str(txt_report),
        "--output-html-report", str(html_report),
    ])
    txt = txt_report.read_text(encoding="utf-8")
    html = html_report.read_text(encoding="utf-8")
    assert "(dna&rna, reads<10)" in txt
    assert "liver&lung" in txt
    assert "&amp;" not in txt and "&lt;" not in txt
    assert "dna&amp;rna" in html and "reads&lt;10" in html and "liver&amp;lung" in html
