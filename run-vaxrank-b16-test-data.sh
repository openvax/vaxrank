#!/usr/bin/env bash

set -euo pipefail
# macOS strips inherited dyld paths when starting the system bash.
if [[ "$(uname)" == Darwin && -d /opt/homebrew/lib &&
      ":${DYLD_FALLBACK_LIBRARY_PATH:-}:" != *:/opt/homebrew/lib:* ]]; then
  export DYLD_FALLBACK_LIBRARY_PATH="/opt/homebrew/lib${DYLD_FALLBACK_LIBRARY_PATH:+:$DYLD_FALLBACK_LIBRARY_PATH}"
fi
set -x
vaxrank \
    --download-reference-genome-data \
    --vcf tests/data/b16.f10/b16.vcf \
    --bam tests/data/b16.f10/b16.combined.bam \
    --vaccine-peptide-length 15 \
    --mhc-predictor random \
    --mhc-alleles H2-Kb,H2-Db \
    --mhc-peptide-lengths 8 \
    --padding-around-mutation 0 \
    --min-epitope-score 10e-100 \
    --num-epitopes-per-vaccine-peptide 5 \
    --output-ascii-report vaccine-peptides-report.txt \
    --output-html-report vaccine-peptides-report.html \
    --output-pdf-report vaccine-peptides-report.pdf \
    --output-xlsx-report vaccine-peptides-report.xlsx \
    --output-neoepitope-report neoepitope-report.xlsx \
    --output-json-file vaccine-peptides-report.json \
    --output-csv vaccine-peptides.csv \
    --output-passing-variants-csv vaccine-peptides-all-passing.csv \
    --output-reviewed-by "John Doe,Jane Doe" \
    --output-final-review "All the Does" \
    --output-patient-id "Test Patient"
