# Engineering lessons

## 2027-01-01 · Source windows · Required targets lost their parent offset

Replacing the selection audit before computing positioned target content changed a retained epitope from its source position to its local offset. Sequence and score comparisons alone missed the error. Keep the parent interval available throughout selection and compare required target positions on windows beginning after residue zero. The [regression test](../tests/test_perf_1420.py) and [paired results](../experiments/2027-01-01_1014_codex_wave3-windows/README.md) cover this case.
