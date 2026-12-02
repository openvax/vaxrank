# Standard Sid Report Recipe & Policy Comparisons

This directory contains the reproducible Sid osteosarcoma workflows:

1. **Standard Sid Report with Tumor Single-Cell Evidence (`run_sid_standard_report.py`, #995):**
   Inventories all public Sid tumor single-cell visits — T1, T2, and T3 short-read
   scRNA, barcoded long-read ONT tumor RNA, and the separately sorted T3
   CD45-negative fraction — and renders HTML, printable PDF (WeasyPrint),
   plain-text ASCII, and machine-readable `tumor_single_cell_audit.json`.

   ```bash
   python -m examples.osteosarc_test_data.run_sid_standard_report \
     --input-epitopes /path/to/sid_native_predictions.tsv \
     --tumor-single-cell-evidence /path/to/sid_tumor_single_cell.json \
     --longitudinal-policy latest_assessed_support \
     --output-dir output/sid_standard_report
   ```

   You can also pass the same flags directly to the `vaxrank` CLI:

   ```bash
   vaxrank \
     --input-epitopes /path/to/sid_native_predictions.tsv \
     --tumor-single-cell-evidence /path/to/sid_tumor_single_cell.json \
     --require-tumor-single-cell \
     --tumor-single-cell-expected-visits T1,T2,T3 \
     --output-dir output/sid_standard_report
   ```

   **Incomplete-assessment guardrail:** Running without `--tumor-single-cell-evidence`
   (while passing `--require-tumor-single-cell` or using `run_sid_standard_report.py`)
   prominently marks the report `INCOMPLETE ASSESSMENT` across HTML, PDF, TXT, and
   `tumor_single_cell_audit.json` so a bulk-only run can never silently stand in for
   a full single-cell report.

   **Privacy boundary:** Keep private read-level data and per-barcode assignments
   local; never commit them to the repository or attach them to GitHub issues.

2. **Named Selection Policy Comparison (`compare_policies.py`):**

   ```bash
   python -m examples.osteosarc_test_data.compare_policies --output NEW_DIR
   ```
