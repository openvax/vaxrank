# Window selection on long translated sequences

Can the changes for [#1420](https://github.com/openvax/vaxrank/issues/1420) shorten post-prediction selection while returning the same decisions? The baseline is Vaxrank 4.9.0 (`bfb38b8`). The only change is the implementation of selection. The earlier informal timing has no saved input manifest. This repeat pairs identical seeded inputs and checks selection, scores, order and coordinates.

Measure elapsed seconds inside `vaccine_peptides_from_epitopes` for 15–35 residue windows, with 25 preferred. Require identical decision digests and at least a twofold reduction in median time on the dense 707-residue fixture. Smoke-test 60 residues, then run three paired repetitions on dense and sparse 707-residue fixtures in fresh processes with one CPU thread per numerical library. Stop on a mismatch, a test failure or after ten minutes of compute. The fixture represents enumeration cost, not patient data, predictor accuracy or end-to-end runtime.

The first pass matched the baseline on all decisions. Sparse cases still ran the synthesis model on every eligible length, including lengths already behind on utility or distance from the preferred length. Repeat the paired comparison after applying those existing priority fields first. Retain the first pass as a separate result. Use the same seed, criteria and budget.

The first comparison after changing tie-break evaluation stopped on a mismatch. The selected sequence was identical, but refreshing the audit removed its parent offset before recording required targets. Restoring parent coordinates before reading positioned content fixed the 60-residue smoke comparison. Repeat with that fix and an explicit source-position regression test.

## Results

The [verified runs](results.tsv) matched all six baseline decision digests. The selected sequences, scores, source coordinates, required targets, selected ordering keys and all alternative rows agree. Alternative ordering keys are excluded from the digest because 4.10 records null for comparisons it skips. The tests separately require keys on selected windows.

| Fixture | Windows | 4.9.0 median (range), s | 4.10.0 median (range), s | Speedup |
| --- | ---: | ---: | ---: | ---: |
| Dense | 14,238 | 7.370 (7.361–7.427) | 1.705 (1.669–1.723) | 4.32× |
| Sparse | 2,478 | 1.097 (1.095–1.132) | 0.166 (0.162–0.168) | 6.61× |

The dense case exceeded the twofold threshold. Retain the changes. The sparse first pass had one slow run of 1.534 s. The laptop also ran unrelated work, and each pair ran the baseline first. Single-host timings cannot establish savings on the COLO829 pipeline. The next test should measure enumeration and output phases on that workload with the same predictors and outputs.

## Reproduction

The [input manifest](manifest.tsv) describes synthetic 707-residue sequences generated with Python random seed 7. Each eligible position from offset 20 carries a nine-residue epitope at the indicated step, with one allele scoring 0.8. See the [fixture](../../tests/test_perf_1420.py) and [measurement script](measure.py). No external data or paid compute was used.

Run from the checkout containing the 4.10.0 changes (measured code `a86fc84`). The baseline imports only the archived 4.9.0 package. The fixture and driver remain identical across versions. Use Python 3.12.6, macOS 26.5 arm64, Apple M1 Pro, 32 GB memory. Installed packages included NumPy 2.6.0, pandas 3.1.2, Topiary 6.70.0, mhctools 4.55.0, PyEnsembl 2.48.9, Varcode 15.21.14, Isovar 2.41.1 and msgspec 0.23.0.

```bash
set -e
baseline=$(mktemp -d)
git archive bfb38b8 vaxrank | tar -xf - -C "$baseline"
export PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export DYLD_FALLBACK_LIBRARY_PATH=/opt/homebrew/lib
driver=experiments/2027-01-01_1014_codex_wave3-windows/measure.py
for root in "$baseline" "$PWD"; do
    PYTHONPATH="$root" .venv/bin/python "$driver" 60 1
done
for step in 1 97; do
    for repeat in 1 2 3; do
        for root in "$baseline" "$PWD"; do
            PYTHONPATH="$root" .venv/bin/python "$driver" 707 "$step"
        done
    done
done
rm -r "$baseline"
```
