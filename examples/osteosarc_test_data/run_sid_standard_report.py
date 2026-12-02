"""Standard Sid report recipe with tumor single-cell evidence by timepoint (#995).

Inventories all public Sid tumor single-cell visits (T1, T2, T3 short-read scRNA
and barcoded ONT long-read tumor RNA, plus the separately sorted T3 CD45-negative
fraction), runs Vaxrank with ``#993`` cross-assay assessment and optional ``#994``
same-budget policy comparison, and renders HTML, printable PDF, plain-text ASCII,
and machine-readable ``tumor_single_cell_audit.json``.

Private read-level data and per-barcode assignments stay local and are never
committed or attached to issues.
"""

from __future__ import annotations

import argparse
from dataclasses import replace
from pathlib import Path

from vaxrank.cli.entry_point import run_cli
from vaxrank.tumor_single_cell import (
    TumorSingleCellReport,
    build_sid_single_cell_inventory,
)


def prepare_sid_single_cell_report(
    evidence_path: str | Path | None = None,
    *,
    catalog_path: str | Path | None = None,
    archived_scope_note: str = "",
) -> TumorSingleCellReport:
    """Load supplied Sid single-cell evidence or build the public Sid inventory."""
    if evidence_path is not None:
        report = TumorSingleCellReport.load(evidence_path)
        if archived_scope_note and not report.archived_scope_note:
            report = replace(report, archived_scope_note=archived_scope_note)
        return report
    report = build_sid_single_cell_inventory(catalog_path=catalog_path)
    if archived_scope_note:
        report = replace(report, archived_scope_note=archived_scope_note)
    return report


def run_standard_sid_report(
    *,
    input_epitopes: str | Path,
    output_dir: str | Path,
    single_cell_evidence: str | Path | None = None,
    catalog_path: str | Path | None = None,
    longitudinal_policy: str | None = None,
    extra_cli_args: list[str] | None = None,
) -> dict[str, Path]:
    """Run the standard Sid report recipe and return generated artifact paths."""
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    sc_report = prepare_sid_single_cell_report(
        single_cell_evidence,
        catalog_path=catalog_path,
        archived_scope_note=(
            "Historical native-evidence replay; single-cell inventory and limitations "
            "are recorded explicitly alongside archived predictions."
        ),
    )
    sc_json = out / "tumor_single_cell_input.json"
    sc_report.save(sc_json)

    html_path = out / "sid_standard_report.html"
    txt_path = out / "sid_standard_report.txt"
    pdf_path = out / "sid_standard_report.pdf"
    native_out = out / "sid_standard_predictions.tsv"

    argv = [
        "--input-epitopes", str(input_epitopes),
        "--tumor-single-cell-evidence", str(sc_json),
        "--require-tumor-single-cell",
        "--tumor-single-cell-expected-visits", "T1,T2,T3",
        "--no-processing-aware-annotation",
        "--output-patient-id", "Sid",
        "--output-dir", str(out),
        "--output-epitopes", str(native_out),
        "--output-html-report", str(html_path),
        "--output-ascii-report", str(txt_path),
        "--output-pdf-report", str(pdf_path),
        "--pdf-backend", "weasyprint",
    ]
    if longitudinal_policy:
        argv += ["--longitudinal-policy", longitudinal_policy]
    if extra_cli_args:
        argv += list(extra_cli_args)

    run_cli(argv)
    return {
        "html": html_path,
        "txt": txt_path,
        "pdf": pdf_path,
        "audit_json": out / "tumor_single_cell_audit.json",
        "native_epitopes": native_out,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Run the standard Sid report recipe with tumor single-cell coverage (#995)."
    )
    parser.add_argument("--input-epitopes", required=True, help="Saved native Vaxrank epitope archive.")
    parser.add_argument("--output-dir", required=True, help="Output directory for HTML/PDF/TXT/JSON artifacts.")
    parser.add_argument(
        "--tumor-single-cell-evidence",
        default=None,
        help="Optional analyzed tumor single-cell JSON (schema vaxrank.tumor_single_cell_report.v1). "
             "When omitted, the public Sid T1/T2/T3 inventory is emitted with a prominent incomplete warning.",
    )
    parser.add_argument(
        "--longitudinal-policy",
        choices=("any_time_discovery", "latest_assessed_support", "persistence"),
        default=None,
        help="Optional #994 longitudinal selection policy applied on the declared construct budget.",
    )
    args = parser.parse_args(argv)
    run_standard_sid_report(
        input_epitopes=args.input_epitopes,
        output_dir=args.output_dir,
        single_cell_evidence=args.tumor_single_cell_evidence,
        longitudinal_policy=args.longitudinal_policy,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
