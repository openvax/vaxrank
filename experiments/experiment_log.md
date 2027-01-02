# Experiment log

## 2027-01-02 · Post-MHC window selection across direct and deferred ranking (#1442)

Is post-MHC window selection still a material bottleneck on 8–11mer 5-HLA mixed-source workloads after `#1426`, and does lazy interval scoring beat source multiprocessing? Against `4.13.2` (`511078e`), three paired runs matched every SHA-256 decision digest across all 5 fixtures (0.0 ULP drift via Python 3.12 compensated `sum`): median wall fell from 34.060 to 2.605 s (13.08×, RSS 1,307 to 438 MiB) on 68 mixed sources (12,418 epitopes / 77,353 windows), from 7.534 to 0.372 s (20.25×, RSS 917 to 293 MiB) on a 707-aa 8–11mer 5-HLA frameshift, and from 2.490 to 0.370 s (6.73×) on the local COLO829 control. Source-level `ProcessPoolExecutor` (`mp2`/`mp4`: 4.836 / 5.421 s on 55 mutations) was slower than optimized serial (2.605 s on all 68 sources). Retain serial lazy interval selection and disjoint stage logging. Next, profile post-ranking export latency (`#1443`) and re-verify full WGS COLO829 stage logs in `openvax/magnetar#366`. [Protocol, negative result and paired data](2027-01-02_1305_antigravity_window-selection/README.md)

## 2027-01-01 · Candidate clonality evidence

Can cohort summaries and candidate decisions survive smaller archives? [Three paired runs](experiments/2027-01-01_1204_codex_clonality/README.md) on 42,000 synthetic rows matched 4.11.0 (`df29291`). The bundle shrank from 67,507,743 to 292,239 bytes for 181 candidates. Median load time fell from 1.170 to 0.099 seconds. Retain scoped evidence. Next compare cohorts dominated by repeated visits.

## 2027-01-01 · Ordered protein source lookup

Can one Topiary index support arbitrary-length exact matches without losing sources? All 3,588 queries on 107,844 Ensembl 93 protein records matched 4.10.0 (`21fa73e`). Median warm time fell from 0.288 to 0.281 seconds and median process peak from 1,453 to 432 MiB. Retain the shared index. NumPy restored 9 ms startup on the small fixture. Recheck slower cache saves on an idle machine. [Protocol, negative result and paired data](2027-01-01_1104_codex_protein-index/README.md)

## 2027-01-01 · Post-prediction window selection

Can Vaxrank reduce selection time without changing decisions? Against 4.9.0 (`bfb38b8`), median time for a synthetic 707-residue source fell from 7.370 to 1.705 seconds with dense targets and from 1.097 to 0.166 seconds with sparse targets. Keep the implementation after fixing a parent-offset regression and confirming matching decisions in all six pairs. Next, measure both selection and output on COLO829. [Protocol and results](2027-01-01_1014_codex_wave3-windows/README.md)
