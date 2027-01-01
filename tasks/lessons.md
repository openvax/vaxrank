# Engineering lessons

## 2027-01-01 · Source windows · Required targets lost their parent offset

Replacing the selection audit before computing positioned target content changed a retained epitope from its source position to its local offset. Sequence and score comparisons alone missed the error. Keep the parent interval available throughout selection and compare required target positions on windows beginning after residue zero. The [regression test](../tests/test_perf_1420.py) and [paired results](../experiments/2027-01-01_1014_codex_wave3-windows/README.md) cover this case.

## 2027-01-01 · Reference cache · Equal k-mer sets had different source indices

An existing memory-mapped directory passed reuse checks when length bounds matched, even for different protein sequences. Set equality also misses reordered duplicates. Compare ordered sequence bytes, including separators, before reusing a target. The [regression test](../tests/test_compact_kmer_index.py) checks the old reader, replacement, and unchanged input for [#1430](https://github.com/openvax/vaxrank/issues/1430).
