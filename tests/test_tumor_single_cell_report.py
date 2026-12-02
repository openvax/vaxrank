"""Offline multi-assay tumor single-cell reporting regressions (#995).

Exercises:
1. Synthetic multi-assay T1/T2/T3 fixture (short-read scRNA unsorted, barcoded
   ONT long-read, and separately sorted T3 CD45-negative fraction side-by-side).
2. Auditable malignant-cell barcode assignment metadata + hard scientific guard
   that a CD45-negative sort alone never identifies malignant cells.
3. CTA/expression cell-level vs subcluster pseudobulk separation, detection
   power/uncertainty, paralog/multimapping ambiguity, shared-product attribution,
   and mutation/junction exact alternate support vs whole-gene expression with
   all five distinct long-read counts (reads, molecules, barcodes, malignant
   cells, physical regions).
4. HTML, printable WeasyPrint PDF, ASCII TXT, machine-readable JSON audit,
   offline native archive replay, and prominent incomplete-assessment banner when
   single-cell inputs are missing.
5. Same-budget archive baseline vs single-cell-informed design comparison
   (both product-changed and context-only non-change cases).
6. Public Sid catalog inventory verification against vaxrank/testdata/sid-recipe/catalog.json.
"""

from __future__ import annotations

import json

import pytest

from vaxrank.cli.entry_point import run_cli
from vaxrank.longitudinal_observations import (
    OBS_STATE_BELOW_THRESHOLD,
    OBS_STATE_DETECTED,
    observation_report,
)
from vaxrank.tumor_single_cell import (
    CD45_SORT_LIMITATION_NOTE,
    SCHEMA,
    MalignantCellAssignment,
    SingleCellSpecimenInventory,
    SingleCellTargetTimepointEvidence,
    TumorSingleCellReport,
    build_sid_single_cell_inventory,
    build_tumor_single_cell_view,
    compare_baseline_vs_single_cell,
    to_assay_observations,
)

from .test_cta_targeting import dataset as _sample_dataset


def _synthetic_multi_assay_report(*, context_only: bool = False) -> TumorSingleCellReport:
    inventory = (
        SingleCellSpecimenInventory(
            specimen_id="SYN_T1_scRNA_unsorted",
            timepoint="T1",
            timepoint_order=1,
            region_id="lesion_A",
            assay="scrna_short_read",
            sorted_fraction="unsorted",
            status="analyzed",
            used_in_ranking=True,
            library_id="SYN_T1_10x",
            source_receipt="synthetic:T1_10x",
        ),
        SingleCellSpecimenInventory(
            specimen_id="SYN_T1_ONT_unsorted",
            timepoint="T1",
            timepoint_order=1,
            region_id="lesion_A",
            assay="scrna_long_read_ont",
            sorted_fraction="unsorted",
            status="analyzed",
            used_in_ranking=False,
            library_id="SYN_T1_ONT",
            source_receipt="synthetic:T1_ONT",
        ),
        SingleCellSpecimenInventory(
            specimen_id="SYN_T2_scRNA_unsorted",
            timepoint="T2",
            timepoint_order=2,
            region_id="lesion_B",
            assay="scrna_short_read",
            sorted_fraction="unsorted",
            status="analyzed",
            used_in_ranking=True,
            library_id="SYN_T2_10x",
            source_receipt="synthetic:T2_10x",
        ),
        SingleCellSpecimenInventory(
            specimen_id="SYN_T2_ONT_unsorted",
            timepoint="T2",
            timepoint_order=2,
            region_id="lesion_B",
            assay="scrna_long_read_ont",
            sorted_fraction="unsorted",
            status="analyzed",
            used_in_ranking=True,
            library_id="SYN_T2_ONT",
            source_receipt="synthetic:T2_ONT",
        ),
        SingleCellSpecimenInventory(
            specimen_id="SYN_T3_scRNA_unsorted",
            timepoint="T3",
            timepoint_order=3,
            region_id="lesion_C",
            assay="scrna_short_read",
            sorted_fraction="unsorted",
            status="analyzed",
            used_in_ranking=True,
            library_id="SYN_T3_10x_unsorted",
            source_receipt="synthetic:T3_10x_unsorted",
        ),
        SingleCellSpecimenInventory(
            specimen_id="SYN_T3_scRNA_CD45neg",
            timepoint="T3",
            timepoint_order=3,
            region_id="lesion_C",
            assay="scrna_short_read",
            sorted_fraction="cd45_negative",
            status="analyzed",
            used_in_ranking=False,
            library_id="SYN_T3_10x_cd45neg",
            source_receipt="synthetic:T3_10x_cd45neg",
            limitations=("Kept distinct from T3 unsorted fraction; malignant confirmation verified via inferCNV.",),
        ),
        SingleCellSpecimenInventory(
            specimen_id="SYN_T3_ONT_unsorted",
            timepoint="T3",
            timepoint_order=3,
            region_id="lesion_C",
            assay="scrna_long_read_ont",
            sorted_fraction="unsorted",
            status="analyzed",
            used_in_ranking=True,
            library_id="SYN_T3_ONT",
            source_receipt="synthetic:T3_ONT",
        ),
    )

    assignments = (
        MalignantCellAssignment(
            specimen_id="SYN_T1_scRNA_unsorted",
            timepoint="T1",
            sorted_fraction="unsorted",
            annotation_available=True,
            annotation_method="inferCNV+lineage_markers+somatic_barcodes",
            qc_summary="min_genes=500, max_mito=15%, doublets removed",
            total_assayed_barcodes=1200,
            evaluable_malignant_cells=400,
            ambiguous_cells=50,
            non_malignant_cells=750,
            malignant_subclusters=("M1", "M2"),
        ),
        MalignantCellAssignment(
            specimen_id="SYN_T2_scRNA_unsorted",
            timepoint="T2",
            sorted_fraction="unsorted",
            annotation_available=True,
            annotation_method="inferCNV+lineage_markers+somatic_barcodes",
            qc_summary="min_genes=500, max_mito=15%, doublets removed",
            total_assayed_barcodes=1000,
            evaluable_malignant_cells=320,
            ambiguous_cells=40,
            non_malignant_cells=640,
            malignant_subclusters=("M1", "M3"),
        ),
        MalignantCellAssignment(
            specimen_id="SYN_T3_scRNA_unsorted",
            timepoint="T3",
            sorted_fraction="unsorted",
            annotation_available=True,
            annotation_method="inferCNV+lineage_markers+somatic_barcodes",
            qc_summary="min_genes=500, max_mito=15%, doublets removed",
            total_assayed_barcodes=900,
            evaluable_malignant_cells=180,
            ambiguous_cells=30,
            non_malignant_cells=690,
            malignant_subclusters=("M1", "M3"),
        ),
        MalignantCellAssignment(
            specimen_id="SYN_T3_scRNA_CD45neg",
            timepoint="T3",
            sorted_fraction="cd45_negative",
            annotation_available=True,
            annotation_method="inferCNV+stromal_exclusion_after_cd45_sort",
            qc_summary="min_genes=500, max_mito=15%; stromal fibroblasts excluded",
            total_assayed_barcodes=700,
            evaluable_malignant_cells=520,
            ambiguous_cells=25,
            non_malignant_cells=155,
            malignant_subclusters=("M1", "M3"),
            ambiguity_notes=("CD45-negative enrichment increased malignant yield; non-malignant stroma excluded separately.",),
        ),
    )

    target_evidence = (
        # CTA target: PRAME (persistent across T1/T2/T3 unsorted + T3 CD45-negative side-by-side)
        SingleCellTargetTimepointEvidence(
            target_id="CTA:PRAME",
            gene_name="PRAME",
            target_kind="cta",
            timepoint="T1",
            timepoint_order=1,
            specimen_id="SYN_T1_scRNA_unsorted",
            region_id="lesion_A",
            assay="scrna_short_read",
            sorted_fraction="unsorted",
            estimation_level="cell_level",
            used_in_ranking=True,
            expressing_malignant_cells=160,
            evaluable_malignant_cells=400,
            detection_power=0.98,
            ci_lower=0.35,
            ci_upper=0.45,
            malignant_subclusters_supporting=2,
            malignant_subclusters_total=2,
            subcluster_pseudobulk_values={"M1": 42.5, "M2": 31.0},
            subcluster_pseudobulk_unit="nTPM",
            paralog_ambiguous=True,
            multimapping_ambiguous=True,
            ambiguity_notes=("Short-read 3' UMI multimapping with PRAMEF family paralogs flagged.",),
            shared_product_genes=("PRAME", "PRAMEF10"),
        ),
        SingleCellTargetTimepointEvidence(
            target_id="CTA:PRAME",
            gene_name="PRAME",
            target_kind="cta",
            timepoint="T2",
            timepoint_order=2,
            specimen_id="SYN_T2_scRNA_unsorted",
            region_id="lesion_B",
            assay="scrna_short_read",
            sorted_fraction="unsorted",
            estimation_level="cell_level",
            used_in_ranking=True,
            expressing_malignant_cells=112,
            evaluable_malignant_cells=320,
            detection_power=0.96,
            ci_lower=0.30,
            ci_upper=0.40,
            malignant_subclusters_supporting=2,
            malignant_subclusters_total=2,
            subcluster_pseudobulk_values={"M1": 38.0, "M3": 24.5},
            subcluster_pseudobulk_unit="nTPM",
            paralog_ambiguous=True,
            shared_product_genes=("PRAME", "PRAMEF10"),
        ),
        SingleCellTargetTimepointEvidence(
            target_id="CTA:PRAME",
            gene_name="PRAME",
            target_kind="cta",
            timepoint="T3",
            timepoint_order=3,
            specimen_id="SYN_T3_scRNA_unsorted",
            region_id="lesion_C",
            assay="scrna_short_read",
            sorted_fraction="unsorted",
            estimation_level="cell_level",
            used_in_ranking=True,
            expressing_malignant_cells=54,
            evaluable_malignant_cells=180,
            detection_power=0.91,
            ci_lower=0.23,
            ci_upper=0.37,
            malignant_subclusters_supporting=2,
            malignant_subclusters_total=2,
            subcluster_pseudobulk_values={"M1": 29.0, "M3": 19.2},
            subcluster_pseudobulk_unit="nTPM",
            paralog_ambiguous=True,
            shared_product_genes=("PRAME", "PRAMEF10"),
        ),
        SingleCellTargetTimepointEvidence(
            target_id="CTA:PRAME",
            gene_name="PRAME",
            target_kind="cta",
            timepoint="T3",
            timepoint_order=3,
            specimen_id="SYN_T3_scRNA_CD45neg",
            region_id="lesion_C",
            assay="scrna_short_read",
            sorted_fraction="cd45_negative",
            estimation_level="cell_level",
            used_in_ranking=False,
            expressing_malignant_cells=172,
            evaluable_malignant_cells=520,
            detection_power=0.99,
            ci_lower=0.29,
            ci_upper=0.37,
            malignant_subclusters_supporting=2,
            malignant_subclusters_total=2,
            subcluster_pseudobulk_values={"M1": 33.4, "M3": 21.8},
            subcluster_pseudobulk_unit="nTPM",
            paralog_ambiguous=True,
            shared_product_genes=("PRAME", "PRAMEF10"),
        ),
        # Mutation + barcoded long-read junction target: exact alt support vs whole-gene expression
        # and all 5 distinct long-read counts (reads, molecules, barcodes, malignant cells, regions)
        SingleCellTargetTimepointEvidence(
            target_id="MUT:KTN1:fs",
            gene_name="KTN1",
            target_kind="mutation",
            timepoint="T2",
            timepoint_order=2,
            specimen_id="SYN_T2_ONT_unsorted",
            region_id="lesion_B",
            assay="scrna_long_read_ont",
            sorted_fraction="unsorted",
            estimation_level="cell_level",
            used_in_ranking=True,
            whole_gene_expressing_cells=210,
            exact_alt_supporting_cells=18,
            exact_alt_evaluable_cells=85,
            long_read_resolution="barcode_linked_allele",
            long_read_reads=142,
            long_read_molecules=47,
            long_read_barcodes=22,
            long_read_malignant_cells=18,
            physical_regions_positive=1,
            physical_regions_assessed=1,
            uncertainty_note="Exact frameshift allele confirmed on barcoded ONT reads; distinct from whole-gene expression.",
        ),
        SingleCellTargetTimepointEvidence(
            target_id="MUT:KTN1:fs",
            gene_name="KTN1",
            target_kind="mutation",
            timepoint="T3",
            timepoint_order=3,
            specimen_id="SYN_T3_ONT_unsorted",
            region_id="lesion_C",
            assay="scrna_long_read_ont",
            sorted_fraction="unsorted",
            estimation_level="cell_level",
            used_in_ranking=True,
            whole_gene_expressing_cells=140,
            exact_alt_supporting_cells=11,
            exact_alt_evaluable_cells=60,
            long_read_resolution="barcode_linked_allele",
            long_read_reads=89,
            long_read_molecules=31,
            long_read_barcodes=14,
            long_read_malignant_cells=11,
            physical_regions_positive=1,
            physical_regions_assessed=1,
        ),
        # Lost target: expressed in T1, absent in malignant cells at T3
        SingleCellTargetTimepointEvidence(
            target_id="CTA:MAGEA4",
            gene_name="MAGEA4",
            target_kind="cta",
            timepoint="T1",
            timepoint_order=1,
            specimen_id="SYN_T1_scRNA_unsorted",
            region_id="lesion_A",
            assay="scrna_short_read",
            sorted_fraction="unsorted",
            estimation_level="cell_level",
            used_in_ranking=True,
            expressing_malignant_cells=80,
            evaluable_malignant_cells=400,
            detection_power=0.95,
            malignant_subclusters_supporting=1,
            malignant_subclusters_total=2,
        ),
        SingleCellTargetTimepointEvidence(
            target_id="CTA:MAGEA4",
            gene_name="MAGEA4",
            target_kind="cta",
            timepoint="T3",
            timepoint_order=3,
            specimen_id="SYN_T3_scRNA_unsorted",
            region_id="lesion_C",
            assay="scrna_short_read",
            sorted_fraction="unsorted",
            estimation_level="cell_level",
            used_in_ranking=True,
            expressing_malignant_cells=0,
            evaluable_malignant_cells=180,
            detection_power=0.91,
            malignant_subclusters_supporting=0,
            malignant_subclusters_total=2,
        ),
    )

    baseline = [
        {"target_id": "CTA:PRAME", "sequence": "SIINFEKLGILGFVFTL"},
        {"target_id": "CTA:MAGEA4", "sequence": "ACDEFGHIKLMNPQRST"},
    ]
    if context_only:
        sc_products = list(baseline)
        reasons = {
            "CTA:PRAME": "Confirmed persistent in malignant cells across T1-T3 (unsorted and CD45-negative).",
            "CTA:MAGEA4": "Retained under discovery budget; T3 single-cell loss recorded as longitudinal context.",
        }
        policy_name = "any_time_discovery"
    else:
        sc_products = [
            {"target_id": "CTA:PRAME", "sequence": "SIINFEKLGILGFVFTL"},
            {"target_id": "MUT:KTN1:fs", "sequence": "VKCVGSVARSPDCLGDC"},
        ]
        reasons = {
            "CTA:PRAME": "Retained: persistent in malignant cells across T1/T2/T3.",
            "CTA:MAGEA4": "Removed under latest_assessed_support: 0/180 malignant cells at T3.",
            "MUT:KTN1:fs": "Promoted on same budget: exact frameshift confirmed on T2/T3 barcoded ONT malignant cells.",
        }
        policy_name = "latest_assessed_support"

    comparison = compare_baseline_vs_single_cell(
        baseline,
        sc_products,
        declared_budget={"vaccine_type": "peptide", "max_constructs": 2},
        baseline_label="Archive baseline (bulk-only)",
        single_cell_label="Single-cell-informed",
        policy_name=policy_name,
        reasons_by_target=reasons,
    )
    return TumorSingleCellReport(
        patient_id="SYN-SID",
        expected_visits=("T1", "T2", "T3"),
        inventory=inventory,
        malignant_assignments=assignments,
        target_evidence=target_evidence,
        design_comparison=comparison,
        archived_scope_note="Synthetic multi-assay CI fixture covering T1/T2/T3 short-read, barcoded ONT, and T3 CD45-negative sorted fractions.",
    )


def test_cd45_negative_sort_alone_never_identifies_malignant_cells():
    """A CD45-negative sort alone cannot claim malignant-cell identification;
    assay-level evidence is retained with an explicit limitation.
    """
    assign = MalignantCellAssignment(
        specimen_id="T3_CD45neg_unannotated",
        timepoint="T3",
        sorted_fraction="cd45_negative",
        annotation_available=True,
        annotation_method="cd45_negative_sort",
        total_assayed_barcodes=650,
        evaluable_malignant_cells=650,
        assay_level_summary="PRAME detected in 185/650 unsorted-stroma+tumor CD45-negative barcodes",
    )
    assert assign.annotation_available is False
    assert assign.evaluable_malignant_cells is None
    assert CD45_SORT_LIMITATION_NOTE in assign.limitation
    assert CD45_SORT_LIMITATION_NOTE in assign.ambiguity_notes
    assert "185/650" in assign.assay_level_summary


def test_multi_assay_single_cell_observations_and_distinct_counts():
    """Verify #993 cross-assay observation conversion keeps sorted vs unsorted,
    cell-level vs pseudobulk, exact alt vs whole-gene, and all 5 long-read counts distinct.
    """
    report = _synthetic_multi_assay_report(context_only=False)
    assert report.is_complete is True
    assert report.completeness_status == "complete"
    assert report.ordered_timepoints == ["T1", "T2", "T3"]

    obs = to_assay_observations(report)
    summary = observation_report(obs, patient_id="SYN-SID")
    assert set(summary["summary"]["targets"]) == {"CTA:PRAME", "MUT:KTN1:fs", "CTA:MAGEA4"}

    # Sorted vs unsorted populations at T3 stay completely distinct
    prame_t3 = [o for o in obs if o.target_id == "CTA:PRAME" and o.timepoint == "T3"]
    assert {o.sorted_fraction for o in prame_t3} == {"unsorted", "cd45_negative"}
    assert len(prame_t3) == 2

    # Mutation exact-alt support stays distinct from whole-gene expression and retains all 5 LR counts
    ktn1_t2 = next(o for o in obs if o.target_id == "MUT:KTN1:fs" and o.timepoint == "T2")
    assert ktn1_t2.target_resolution == "exact_alternate_allele"
    assert ktn1_t2.metadata["whole_gene_expressing_cells"] == 210
    assert ktn1_t2.metadata["long_read_reads"] == 142
    assert ktn1_t2.metadata["long_read_molecules"] == 47
    assert ktn1_t2.metadata["long_read_barcodes"] == 22
    assert ktn1_t2.metadata["long_read_malignant_cells"] == 18
    assert ktn1_t2.metadata["physical_regions_positive"] == 1
    assert ktn1_t2.metadata["physical_regions_assessed"] == 1

    # MAGEA4 T1 detected -> T3 assessed below threshold in malignant cells
    mage_by_tp = {o.timepoint: o for o in obs if o.target_id == "CTA:MAGEA4"}
    assert mage_by_tp["T1"].explicit_state == OBS_STATE_DETECTED
    assert mage_by_tp["T3"].explicit_state == OBS_STATE_BELOW_THRESHOLD

    # Same-budget comparison tests both product-changed and context-only cases
    assert report.design_comparison.context_only is False
    change_map = {c.target_id: c.change_type for c in report.design_comparison.changes}
    assert change_map == {"CTA:PRAME": "unchanged", "CTA:MAGEA4": "removed", "MUT:KTN1:fs": "added"}

    ctx_report = _synthetic_multi_assay_report(context_only=True)
    assert ctx_report.design_comparison.context_only is True
    assert "without changing emitted products" in ctx_report.design_comparison.summary_note


def test_cli_renders_html_pdf_txt_audit_json_and_replays_offline(tmp_path, monkeypatch):
    """End-to-end CLI generates HTML, printable WeasyPrint PDF, ASCII TXT,
    machine-readable tumor_single_cell_audit.json, and survives offline replay.
    """
    from dataclasses import replace

    saved_native = tmp_path / "seed_native.tsv"
    ds = _sample_dataset()
    ds.provenance = tuple(
        replace(p, scope=replace(p.scope, patient_id="SYN-SID")) for p in ds.provenance
    )
    ds.save(saved_native)

    sc_report = _synthetic_multi_assay_report(context_only=False)
    sc_input = tmp_path / "tumor_sc.json"
    sc_report.save(sc_input)

    out_dir = tmp_path / "report_out"
    html_out = out_dir / "report.html"
    txt_out = out_dir / "report.txt"
    pdf_out = out_dir / "report.pdf"
    native_out = out_dir / "replayed_native.tsv"

    def _forbid_predictor(*_args, **_kwargs):
        raise AssertionError("Native replay must not re-run MHC predictors")

    monkeypatch.setattr("mhctools.cli.predictors_from_args", _forbid_predictor)

    run_cli([
        "--input-epitopes", str(saved_native),
        "--tumor-single-cell-evidence", str(sc_input),
        "--no-processing-aware-annotation",
        "--output-patient-id", "SYN-SID",
        "--output-dir", str(out_dir),
        "--output-epitopes", str(native_out),
        "--output-html-report", str(html_out),
        "--output-ascii-report", str(txt_out),
        "--output-pdf-report", str(pdf_out),
        "--pdf-backend", "weasyprint",
    ])

    audit_path = out_dir / "tumor_single_cell_audit.json"
    assert audit_path.is_file()
    audit = json.loads(audit_path.read_text(encoding="utf-8"))
    assert audit["schema"] == SCHEMA
    assert audit["is_complete"] is True
    assert audit["ordered_timepoints"] == ["T1", "T2", "T3"]

    # Printable PDF created with non-empty PDF header
    assert pdf_out.is_file()
    assert pdf_out.read_bytes().startswith(b"%PDF")

    html_body = html_out.read_text(encoding="utf-8")
    txt_body = txt_out.read_text(encoding="utf-8")
    for body in (html_body, txt_body):
        assert "Tumor single-cell evidence by timepoint" in body
        assert "cd45_negative" in body
        assert "unsorted" in body
        assert "pseudobulk" in body
        assert "paralog-ambiguous" in body
        assert "PRAMEF10" in body
        assert "reads=142, molecules=47, barcodes=22, malignant_cells=18, regions=1/1" in body
        assert "whole-gene cells: 210" in body
        assert "Same-budget" in body or "same declared budget" in body
        assert "MUT:KTN1:fs" in body

    # Second offline replay from native_out WITHOUT passing --tumor-single-cell-evidence
    # retains the saved single-cell evidence and archived scope verbatim!
    replay_dir = tmp_path / "replay_out"
    replay_txt = replay_dir / "replay.txt"
    run_cli([
        "--input-epitopes", str(native_out),
        "--no-processing-aware-annotation",
        "--output-dir", str(replay_dir),
        "--output-ascii-report", str(replay_txt),
    ])
    replay_body = replay_txt.read_text(encoding="utf-8")
    assert "Tumor single-cell evidence by timepoint" in replay_body
    assert "reads=142, molecules=47, barcodes=22, malignant_cells=18, regions=1/1" in replay_body
    assert (replay_dir / "tumor_single_cell_audit.json").is_file()


def test_missing_single_cell_inputs_prominently_flag_incomplete_assessment(tmp_path, monkeypatch):
    """Running with --require-tumor-single-cell and no single-cell input must
    prominently flag INCOMPLETE ASSESSMENT so bulk-only cannot silently stand in.
    """
    saved_native = tmp_path / "bulk_only.tsv"
    _sample_dataset().save(saved_native)

    monkeypatch.setattr(
        "mhctools.cli.predictors_from_args",
        lambda *a, **k: pytest.fail("Replay must not call predictors"),
    )

    out_dir = tmp_path / "incomplete_out"
    html_out = out_dir / "incomplete.html"
    txt_out = out_dir / "incomplete.txt"
    run_cli([
        "--input-epitopes", str(saved_native),
        "--require-tumor-single-cell",
        "--tumor-single-cell-expected-visits", "T1,T2,T3",
        "--no-processing-aware-annotation",
        "--output-patient-id", "Sid",
        "--output-dir", str(out_dir),
        "--output-html-report", str(html_out),
        "--output-ascii-report", str(txt_out),
    ])

    audit = json.loads((out_dir / "tumor_single_cell_audit.json").read_text(encoding="utf-8"))
    assert audit["is_complete"] is False
    assert audit["completeness_status"] == "bulk_only_incomplete"
    assert audit["missing_or_incomplete_items"]

    for body in (html_out.read_text(encoding="utf-8"), txt_out.read_text(encoding="utf-8")):
        assert "INCOMPLETE ASSESSMENT" in body
        assert "bulk-only" in body.lower()


def test_public_sid_catalog_inventory_covers_t1_t2_t3_short_long_and_cd45neg(tmp_path, monkeypatch):
    """Verify public Sid inventory builder against vaxrank/testdata/sid-recipe/catalog.json
    and smoke-test the standard Sid report recipe runner without private read/barcode data.
    """
    sid_inv = build_sid_single_cell_inventory()
    assert sid_inv.patient_id == "Sid"
    assert sid_inv.ordered_timepoints == ["T1", "T2", "T3"]
    assert sid_inv.is_complete is False  # Inventory-only without analyzed local matrices
    by_spec = {item.specimen_id: item for item in sid_inv.inventory}
    assert {item.timepoint for item in sid_inv.inventory} == {"T1", "T2", "T3"}
    assert "Sid_T1_scRNA_short_unsorted" in by_spec
    assert "Sid_T1_scRNA_ONT_unsorted" in by_spec
    assert "Sid_T2_scRNA_short_unsorted" in by_spec
    assert "Sid_T2_scRNA_ONT_unsorted" in by_spec
    assert "Sid_T3_scRNA_short_unsorted" in by_spec
    assert "Sid_T3_scRNA_ONT_unsorted" in by_spec
    assert "Sid_T3_scRNA_CD45neg_sorted" in by_spec
    assert by_spec["Sid_T3_scRNA_CD45neg_sorted"].sorted_fraction == "cd45_negative"
    assert by_spec["Sid_T3_scRNA_short_unsorted"].sorted_fraction == "unsorted"
    assert by_spec["Sid_T1_scRNA_ONT_unsorted"].status == "inventoried_only"
    assert "IPISRC044_T1_sclrs_ONT_dedup.bam" in by_spec["Sid_T1_scRNA_ONT_unsorted"].source_receipt
    assert "IPISRC044_T2_sclrs_ONT_dedup.bam" in by_spec["Sid_T2_scRNA_ONT_unsorted"].source_receipt

    view = build_tumor_single_cell_view(sid_inv)
    assert view["is_complete"] is False
    assert len(view["inventory"]) == 7

    # Smoke-test standard Sid recipe script offline
    from examples.osteosarc_test_data.run_sid_standard_report import run_standard_sid_report

    saved_native = tmp_path / "sid_seed.tsv"
    _sample_dataset().save(saved_native)
    monkeypatch.setattr(
        "mhctools.cli.predictors_from_args",
        lambda *a, **k: pytest.fail("Replay must not call predictors"),
    )
    outputs = run_standard_sid_report(
        input_epitopes=saved_native,
        output_dir=tmp_path / "sid_recipe_out",
    )
    assert outputs["html"].is_file()
    assert outputs["txt"].is_file()
    assert outputs["pdf"].is_file() and outputs["pdf"].read_bytes().startswith(b"%PDF")
    assert outputs["audit_json"].is_file()
    txt = outputs["txt"].read_text(encoding="utf-8")
    assert "INCOMPLETE ASSESSMENT" in txt
    assert "Sid_T3_scRNA_CD45neg_sorted" in txt
    assert "Sid_T1_scRNA_ONT_unsorted" in txt
