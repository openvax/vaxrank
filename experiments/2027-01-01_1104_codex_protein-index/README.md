# Exact source lookup across peptide lengths

Can a shared Topiary protein index retain all source matches while reducing Vaxrank's indexing code? No earlier entry in the experiment log measures this lookup. The baseline is Vaxrank 4.10.0 (21fa73e). Change only the index implementation, keeping input bytes, prefix format and queries fixed.

Use the local Ensembl release 93 human GRCh38 protein FASTA in file order, preserving repeats. Sample seeded queries of length 3, 4, 8, 9, 11, 15, 25 and 35, including misses and shared substrings. Smoke-test the first 512 records before using the full file. Compare exact matching entry IDs against direct search on the smoke set. Hash every result for the paired comparison.

The primary metric is median warm lookup time for identical query batches in three paired runs. Require matching results and at most 10% extra warm time. Record cold build time, peak process resident memory, cache size and reload time. Stop on divergent matches, 3 GiB of resident memory per process or 15 minutes of local compute. No external compute or paid data.

## Release results

The [release rows](results.tsv) compare 4.10.0 with Vaxrank `789ed4b` and [Topiary `692eaf1`](https://github.com/openvax/topiary/pull/1057) on the [same input](manifest.tsv). The 512-record smoke comparison took 9.29 ms on 4.10.0 and 9.33 ms on the new path. Every ordered source result agreed with exhaustive search. Both versions read compressed and mapped files from both writers. All five mapped files were byte-identical on the smoke input. All three full-reference pairs matched, and the large-reference implementation did not change between the two Topiary revisions.

| Measure | 4.10.0 median (range) | 4.11.0 median (range) |
| --- | ---: | ---: |
| First lookup including construction, s | 0.651 (0.634–0.681) | 0.438 (0.395–0.470) |
| Warm source lookup for all queries, s | 0.288 (0.286–0.291) | 0.281 (0.268–0.282) |
| Peak process resident memory, MiB | 1,453 (1,419–1,457) | 432 (432–433) |
| Mapped save, s | 0.099 (0.071–0.144) | 0.177 (0.068–0.206) |
| Mapped reopen, s | 0.028 (0.014–0.043) | 0.021 (0.016–0.052) |

Retain the updated dispatch. Median peak process memory fell by 70%. Warm lookup improved by 9, 7 and 19 ms in the three pairs. The mapped cache occupied 206,442,872 bytes in both versions. Save time increased in two pairs and decreased in one. Measuring on an idle disk with alternating execution order would help separate write time from background load.

These measurements cover index operations only. Peak memory includes input loading, compiler startup, temporary allocations and mapped pages. The processes shared operating system and compiler caches. Other local jobs were active during testing.

## Earlier trials

The first full pair matched but exceeded the warm lookup limit (0.857 s versus 0.287 s). Mapping each occurrence to a record with Python bisection was expensive on common prefixes. Batching positions with NumPy reduced the warm time to 0.306 s against 0.297 s in the next pair. Matching the position dtype to the record offsets avoided promoting the entire array of record starts on multi-hit queries. All three pairs matched with median warm time of 0.269 s against 0.287 s.

The [pre_cutoff rows](results.tsv) repeat the protocol after fixing stale cache reuse ([#1430](https://github.com/openvax/vaxrank/issues/1430)) and revising the mapped reader. These use Topiary `1826873`. All three pairs matched across 3,588 queries on 107,844 records. Warm lookup remained within budget. First lookup on 512 records rose from 9 to 267 ms.

## Reproduction

Run from the Vaxrank checkout using the Python environment with Topiary 6.74.0 installed. The measured system used Python 3.12.6, NumPy 2.6.0 and Parakeet 2.5.0 on macOS 26.5 arm64, Apple M1 Pro, 32 GB. Use the existing Ensembl 93 FASTA from the PyEnsembl cache. The driver preserves source order and uses Python random seed 1427 for protein, offset and query selection. Baseline runs precede candidate runs in each pair.

```bash
set -e
baseline=$(mktemp -d)
git archive 21fa73e vaxrank | tar -xf - -C "$baseline"
export PYTHONHASHSEED=0 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
driver=experiments/2027-01-01_1104_codex_protein-index/measure.py
for limit in 512 0 0 0; do
    for tree in "$baseline" "$PWD"; do
        PYTHONPATH="$tree" .venv/bin/python "$driver" \
            ~/Library/Caches/pyensembl/GRCh38/ensembl93/*pep.all.fa.gz "$limit"
    done
done
rm -r "$baseline"
```

## Small-reference follow-up

The 512-record smoke case exposed an extra 258 ms of native backend startup. Compare Topiary's NumPy and Parakeet prefix builders on prefixes of the same FASTA (512, 2,048, 8,192 and 16,384 records). Time the first dispatch in a fresh process for each backend, three pairs per size. Require identical position and offset digests. Prefer NumPy for small buffers where the median first call wins by at least half, with a conservative upper bound on temporary memory. Stop after two minutes of compute or any mismatch. Retest both the small and complete reference if the backend choice changes.

The first pilot favored NumPy at 104,035 and 605,449 bytes. Parakeet won at 2,870,051 and 6,016,949 bytes. Use a provisional 1 MiB cutoff, sorting positions in the low word for 32-bit NumPy arrays. Recheck both builders on all four sizes, then recheck the public path on the small and full inputs. Keep the lower-memory native path for the full reference.

The [builder measurements](prefix.tsv) include the initial stable sort and the revised packed sort. In the revised version, NumPy took 0.010 and 0.032 seconds on the two smallest buffers. Parakeet took 0.266 and 0.281 seconds. At 2.87 MB NumPy still took about half the native startup time. By 6.02 MB their medians were 0.308 and 0.300 seconds. Keep the conservative 1 MiB cutoff to limit the size of temporary sort arrays. The position and offset digests were identical for each size. To reproduce, run the script below with each Topiary revision in the same environment as the driver above.

```bash
for count in 512 2048 8192 16384; do
    for repeat in 1 2 3; do
        for backend in numpy parakeet; do
            .venv/bin/python experiments/2027-01-01_1104_codex_protein-index/prefix.py \
                ~/Library/Caches/pyensembl/GRCh38/ensembl93/*pep.all.fa.gz "$count" "$backend"
        done
    done
done
```
