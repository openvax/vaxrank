# Exact source lookup across peptide lengths

Can a shared Topiary protein index retain all source matches while reducing Vaxrank's indexing code? No earlier entry in the experiment log measures this lookup. The baseline is Vaxrank 4.10.0 (21fa73e). Change only the index implementation, keeping input bytes, prefix format and queries fixed.

Use the local Ensembl release 93 human GRCh38 protein FASTA in file order, preserving repeats. Sample seeded queries of length 3, 4, 8, 9, 11, 15, 25 and 35, including misses and shared substrings. Smoke-test the first 512 records before using the full file. Compare exact matching entry IDs against direct search on the smoke set. Hash every result for the paired comparison.

The primary metric is median warm lookup time for identical query batches in three paired runs. Require matching results and at most 10% extra warm time. Record cold build time, peak process resident memory, cache size and reload time. Stop on divergent matches, 3 GiB of resident memory per process or 15 minutes of local compute. No external compute or paid data.

The first full pair matched but exceeded the warm lookup limit (0.857 s versus 0.287 s). Each occurrence triggered Python bisection, including frequent four-letter hits. Stop this comparison. Repeat with NumPy mapping batches of matching positions to records. Keep the inputs and thresholds fixed, retain the first pair and check the small fixture again.

The batched lookup recovered warm time (0.306 s against 0.297 s in one pair). NumPy still promotes the entire array of record starts to match Python integer positions for every multi-hit query. Retain this trial. Check matching position and record offset dtypes instead, with the same fixtures and three paired repetitions.

After three matching pairs with the new lookup, the downstream wrapper gained a fix for stale target reuse (#1430), a shared source constructor and a revised mapped reader. Preserve the prior pairs and repeat the fixed protocol on the resulting commit. Check the old and new cache readers against both writers before accepting the change.
