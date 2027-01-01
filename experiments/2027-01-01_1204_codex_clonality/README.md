# Candidate clonality evidence and cohort totals

Does restricting detailed records to eligible candidates reduce memory and archive size without changing the cohort summary or candidate decisions? The experiment log has no earlier comparison for this reader. Compare the complete 4.11.0 reader (df29291) and the scoped reader on one deterministic, synthetic canonical TSV with 42,000 distinct identifiers and 181 candidates. Use the same CPU and environment for each process. Run a 512-row smoke case first, then three pairs.

Require identical summary counts, matched records and gate decisions and at least a 90% reduction in the primary metric, uncompressed JSON bytes of the clonality bundle. Also measure elapsed load and merge time, serialization time and peak process memory. Stop on mismatch, 2 GiB of resident memory per process or five minutes of local compute. This comparison does not estimate end-to-end runtime.

## Results

The [release measurements](results.tsv) use 4.11.0 (`df29291`) and 4.12.0 (`35fad4a`). All pairs matched, including the [smoke input](manifest.tsv). The pilot preceded the addition of assay names to the saved visit schedule. The final comparison checks the resulting serialized size. Times include reading the table. Serialization includes building the nested dictionary and compact JSON encoding. Both paths compute the comparison digest over the full cohort counts, kept identifiers, annotated candidate records and dropped candidates.

| Metric | 4.11.0 median (range) | 4.12.0 median (range) |
|---|---:|---:|
| JSON bytes | 67,507,743 | 292,239 |
| Load and merge, seconds | 1.170 (1.169–1.240) | 0.099 (0.098–0.099) |
| Serialize, seconds | 0.848 (0.846–0.849) | 0.00253 (0.00250–0.00253) |
| Peak process resident memory, MiB | 372.23 (371.88–373.62) | 124.27 (123.98–124.28) |

Keep candidate details and cohort summaries. Bundle size fell by 99.57%. The baseline ran first in each pair, so disk caching may favor the scoped reader. This synthetic input has one DNA estimate per identifier. Repeated visits, multiple callers and mixed assays still require the full aggregation rules. Repeat on a longitudinal cohort before projecting these savings onto other workloads. There was no paid compute.

## Reproduction

Use an Apple M1 Pro with 32 GB of memory, macOS 26.5, Python 3.12.6, NumPy 2.6.0 and PyArrow 27.0.0. The input generator uses integer cycles with no random sampling. Run from a repository-local environment with the project installed.

```bash
set -e
root="$PWD"
scratch=$(mktemp -d)
mkdir "$scratch/baseline" "$scratch/scoped"
git archive df29291 vaxrank | tar -xf - -C "$scratch/baseline"
git archive 35fad4a vaxrank | tar -xf - -C "$scratch/scoped"
export PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 512 42000; do
    mkdir "$scratch/$n"
    cd "$scratch/$n"
    for pair in 1 2 3; do
        for reader in baseline scoped; do
            PYTHONPATH="$scratch/$reader" "$root/.venv/bin/python" \
                "$root/experiments/2027-01-01_1204_codex_clonality/measure.py" "$n" > "$reader.tsv"
        done
        cat baseline.tsv scoped.tsv
        test "$(cut -f8 baseline.tsv scoped.tsv | sort -u | wc -l)" -eq 1
        if test "$n" -eq 512; then break; fi
    done
done
cd "$root"
rm -r "$scratch"
```
