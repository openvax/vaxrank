# Engineering lessons

## 2027-01-01 · Direct RNA input · Accepted flags stopped at the parent BAM

The shared CLI parsed the RNA fetch policy, but the direct runner omitted it
from reconstruction and export. Opening the parent BAM with the requested
thread count also left reopened worker handles at the default. Pass the
same settings to both execution paths and the saved run configuration.
The [B16 regression](../tests/test_upstream_exports_1192.py) checks the
Isovar call and reads the exported events for single and pooled inputs
([#1432](https://github.com/openvax/vaxrank/issues/1432)).

## 2027-01-01 · Source windows · Required targets lost their parent offset

Replacing the selection audit before computing positioned target content changed a retained epitope from its source position to its local offset. Sequence and score comparisons alone missed the error. Keep the parent interval available throughout selection and compare required target positions on windows beginning after residue zero. The [regression test](../tests/test_perf_1420.py) and [paired results](../experiments/2027-01-01_1014_codex_wave3-windows/README.md) cover this case.

## 2027-01-01 · Reference cache · Equal k-mer sets had different source indices

An existing memory-mapped directory passed reuse checks when length bounds matched, even for different protein sequences. Set equality also misses reordered duplicates. Compare ordered sequence bytes, including separators, before reusing a target. The [regression test](../tests/test_compact_kmer_index.py) checks the old reader, replacement, and unchanged input for [#1430](https://github.com/openvax/vaxrank/issues/1430).

## 2027-01-01 · Native replay · Saved gate decisions disagreed with ranked sources

The native reader restored a clonality audit without applying the saved policy to the newly ranked sources. A B16 replay returned three sources after the original gate retained two. Preserve policy and provenance, then regenerate decisions against the current selection. The [regression test](../tests/test_candidate_clonality.py) replays with the original file removed and checks both the default and an explicit override ([#1433](https://github.com/openvax/vaxrank/issues/1433)).

## 2027-01-01 · Report exports · Native subsets depended on an optional table

The reader skipped the report frame when no per-allele file was requested. A native rank limit then received zero occurrence keys. Request the frame whenever either consumer needs its ordering. The [rank-limit test](../tests/test_epitope_dataset.py) checks the same saved prediction IDs with and without a companion table in individual and directory exports ([#1437](https://github.com/openvax/vaxrank/issues/1437)).

## 2027-01-01 · Fusion provenance · Identical sequences hid distinct junction evidence

Gene pairs and translated sequences can match across distinct breakpoints. Associate caller metadata with the original Topiary fragment identifier before cropping. Keep caller counts separate from evidence for a particular translation. The [cropped fusion test](../tests/test_fusion_provenance.py) distinguishes missing support from zero and checks conflicting provenance ([#1436](https://github.com/openvax/vaxrank/issues/1436)).

## 2027-01-01 · Native archives · A prediction with peptide input failed to reload

The compact decoder requested a generic object where the reader requires the declared type. Decode the saved input as `PeptideInput`. Exercise optional predictor fields through write, read and review replay in the [mixed export test](../tests/test_direct_input.py) ([#1441](https://github.com/openvax/vaxrank/issues/1441)).
