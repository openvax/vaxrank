# Post-MHC window selection across direct and deferred ranking (#1442)

## Question

After Wave 3 window pruning (`#1426` / `4.10.0`), is post-MHC window selection still a material CPU and memory bottleneck on realistic multi-length (8–11mer), multi-allele (5-HLA) mixed-source workloads (SNVs, long frameshifts, fusions, and CTAs), and can lazy interval-based scoring without eager `VaccinePeptide` / `MutantProteinFragment` / `VaccineAntigen` / `CandidateEpitope` allocation eliminate the bottleneck serially while preserving bit-for-bit identical decisions? Secondarily, once repeated per-window allocation is removed, does bounded multi-process source parallelism beat serial execution on the same host when spawn, pickle transfer, and ordered reduction are included?

## Baseline and change

- **Baseline**: Vaxrank `4.13.2` (`511078e770cf140a9e10f25eca1cf16190ccf7e8`), loaded from a clean `git archive` snapshot so fixture, driver, and dependencies are strictly matched.
- **Single change**: Exact interval-based window scoring (`IndexedParentEpitopes`, `select_source_window_intervals`, `select_policy_window_intervals`, `select_score_fraction_window_intervals`) shared across `vaccine_peptides_from_epitopes` and `optimize_peptide_windows` / `optimize_antigen_windows`, plus avoiding unused `ManufacturabilityScores` evaluation when all active manufacturability rules are assessment-only, and narrowing `select_source_windows` contenders by cheap leading ranking rules before calling the synthesis model.
- **Scope note**: Full cloud WGS COLO829 BAM/VCF inputs (`r30`/`r31`) are not present on this laptop; this experiment pairs (1) the exact Wave 3 707-aa dense and sparse 9-mer fixtures (`#1426`), (2) a realistic 707-aa 8–11mer 5-allele frameshift, (3) a 68-source mixed dataset (`dataset_ranking_result`: 50 SNVs, 5 frameshifts 150–500 aa, 10 fusions, 3 CTAs 250–500 aa; 12,418 epitopes / 62,090 allele rows) comparing baseline serial, candidate serial, and candidate bounded multiprocessing (`workers=2, 4`), and (4) the local public COLO829 selected VCF+BAM fixture (`tests/data/hcc1395_colo829_original/`) with disjoint stage timers (load, Isovar, prediction, dataset construction, selection, exports). Full COLO829 cloud verification remains tracked under `openvax/magnetar#366`.

## Metrics, thresholds, budget, and stop conditions

- **Primary metric**: Median and worst-case wall-clock seconds over 3 paired repetitions in fresh processes with `PYTHONHASHSEED=0` and `OPENBLAS_NUM_THREADS=OMP_NUM_THREADS=VECLIB_MAXIMUM_THREADS=MKL_NUM_THREADS=1`, alongside process CPU seconds and peak RSS (MiB).
- **Success threshold**: >= 3× speedup on median selection wall time for both the 707-aa 8–11mer source and the 68-source mixed `dataset_ranking_result` workload, lower or unchanged peak RSS, and 100% matching decision digests (selected sequences, ranks, combined/target/utility scores, `source_window`, `parent_window`, `decision`, and non-`ordering_key` alternative rows).
- **Compute budget**: <= 15 minutes total wall time on local Apple Silicon MacBook (no paid cloud compute).
- **Stop condition**: Stop immediately on any decision digest mismatch, unit-test failure, or RSS regression > 10%.

## Environment and reproduction

- **Hardware**: Apple Silicon (`arm64`, macOS 26.5), local laptop; `PYTHONHASHSEED=0`, `OPENBLAS_NUM_THREADS=OMP_NUM_THREADS=VECLIB_MAXIMUM_THREADS=MKL_NUM_THREADS=1`.
- **Dependencies**: Python 3.12.6, `topiary 6.74.0`, `mhctools 4.55.0`, `isovar 2.47.1`, `varcode 15.21.17`, `pyensembl 2.48.9`, `mhcgnomes 3.108.0`, `numpy 2.6.0`, `pandas 3.1.2`, `pyarrow 27.0.0`, `msgspec 0.23.0`.
- **Driver**: `experiments/2027-01-02_1305_antigravity_window-selection/measure.py` (3 paired repetitions alternating archived baseline `511078e` via `PYTHONPATH=/tmp/vaxrank_base_1442` and candidate `4.14.0` via `PYTHONPATH=.`).
- **Artifacts**: [`manifest.tsv`](manifest.tsv), [`results.tsv`](results.tsv), [`colo829_local_control.tsv`](colo829_local_control.tsv).

## Results

### Paired selection benchmarks (3 fresh-process repeats per variant)

Every baseline/candidate pair produced identical SHA-256 decision digests across all 6 runs per fixture (0.0 ULP score drift, matching sequences, ranks, `source_window`, `parent_window`, `decision`, and non-`ordering_key` audit rows):

| Benchmark | Version | Sources | Epitopes | Windows | Digest (prefix) | Median wall (s) | Worst wall (s) | Median CPU (s) | Median RSS (MiB) | Worst RSS (MiB) | Median speedup |
|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `wave3_707_step1` | 4.13.2 | 1 | 679 | 14,238 | `9d225e99c628` | 2.029 | 2.187 | 2.008 | 398.4 | 400.0 | — |
| `wave3_707_step1` | 4.14.0 | 1 | 679 | 14,238 | `9d225e99c628` | 0.420 | 0.618 | 0.308 | 252.8 | 252.8 | **4.83× wall / 6.52× CPU** (-37% RSS) |
| `wave3_707_step97` | 4.13.2 | 1 | 7 | 2,478 | `b5478c1a5d11` | 0.235 | 0.247 | 0.193 | 205.2 | 209.5 | — |
| `wave3_707_step97` | 4.14.0 | 1 | 7 | 2,478 | `b5478c1a5d11` | 0.059 | 0.091 | 0.046 | 199.9 | 200.3 | **3.98× wall / 4.20× CPU** |
| `frameshift_707_8to11_5hla` | 4.13.2 | 1 | 2,732 | 14,288 | `f02ae30993a9` | 7.534 | 7.972 | 6.576 | 916.9 | 1,174.0 | — |
| `frameshift_707_8to11_5hla` | 4.14.0 | 1 | 2,732 | 14,288 | `f02ae30993a9` | 0.372 | 0.896 | 0.368 | 292.9 | 294.3 | **20.25× wall / 17.87× CPU** (-68% RSS) |
| `mixed_68_serial` | 4.13.2 | 68 | 12,418 | 77,353 | `ecf41495310d` | 34.060 | 39.684 | 31.326 | 1,307.0 | 1,312.4 | — |
| `mixed_68_serial` | 4.14.0 | 68 | 12,418 | 77,353 | `ecf41495310d` | 2.605 | 5.674 | 2.401 | 437.6 | 467.4 | **13.08× wall / 13.04× CPU** (-67% RSS) |

### Negative result: source-level multiprocessing vs. optimized serial

On the 55 mutation sources from the 68-source mixed workload (`mixed_55mut_mp2` / `mixed_55mut_mp4`, 7,700 epitopes, 50,925 windows, exact digest `e6ce86c49b4a`), `ProcessPoolExecutor` including worker spawn, pickle serialization, and ordered reduction was **1.86×–2.08× slower** than running all 68 sources serially on `4.14.0`:

| Mode | Sources | Median wall (s) | Worst wall (s) | Main-process CPU (s) | Main-process RSS (MiB) |
|---|---:|---:|---:|---:|---:|
| `mixed_68_serial` (`4.14.0`) | 68 | **2.605** | 5.674 | 2.401 | 437.6 |
| `mixed_55mut_mp2` (`4.14.0`) | 55 | 4.836 | 4.982 | 0.645 | 393.2 |
| `mixed_55mut_mp4` (`4.14.0`) | 55 | 5.421 | 5.780 | 0.666 | 389.7 |

**Decision**: Do not add a source-level multiprocessing pool to post-MHC window selection; keep serial interval-based selection.

### Local COLO829 disjoint stage control (3 paired repeats)

On the bundled COLO829 selected VCF + CCLE BAM fixture (`tests/data/hcc1395_colo829_original/`, 8 variants, seeded `RandomBindingPredictor`, 8–11mers, 5 HLA alleles), all 6 runs produced identical SHA-256 digest `6de7232a8124`:

| Version | `load_s` med | `isovar_s` med | `predict_s` med | `select_s` med (max) | `rank_s` med | `export_s` med | Peak RSS med (MiB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `4.13.2` | 0.031 | 5.334 | 0.688 | 2.490 (3.336) | 0.000 | 0.651 | 462.1 |
| `4.14.0` | 0.030 | 7.213 | 1.211 | **0.370 (0.504)** | 0.000 | 0.489 | 435.4 |

Post-MHC `select_s` dropped from **2.490 s** (worst 3.336 s) to **0.370 s** (worst 0.504 s) — a **6.73× median speedup** (6.62× worst-case), while median RSS fell from 462.1 to 435.4 MiB.

## Precision finding and confounders

- **Floating-point precision**: Prefix-sum subtraction (`prefix[b] - prefix[a]`) in `float64` drifted by ~`7.7e-13` and risked flipping exact equal-score ties; using Python 3.12 compensated `sum(map(itemgetter(1), items))` over pre-ranked parent epitope tuples preserved bit-exact digests across every fixture and regression test.
- **Confounders**: Local laptop thermal throttling caused visible spread in `isovar_s` and one `mixed_68_serial` repeat (`5.674 s` wall vs `2.717 s` CPU); CPU time ratios (`13.04×` mixed, `17.87×` frameshift, `6.52×` dense 9-mer) confirm the speedup is algorithmic rather than noise.
- **What would change the conclusion**: Full cloud WGS COLO829 runs (`r30`/`r31`, ~197k epitope rows, tracked under `openvax/magnetar#366`) with very large numbers of long frameshift/fusion sources (`>500` long sources) or enabled `serum_weight > 0` / per-window RNA support (which currently take the fallback materialization path) could still expose post-MHC selection cost; if disjoint stage logs on full COLO829 show selection remaining >10% of wall time, extend interval scoring to those fallback paths or evaluate process pooling only above a measured work threshold.
