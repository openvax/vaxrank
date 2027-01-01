# Experiment log

## 2027-01-01 · Ordered protein source lookup

Can one Topiary index support arbitrary-length exact matches without losing sources? All 3,588 queries on 107,844 Ensembl 93 protein records matched 4.10.0 (`21fa73e`). Median warm time fell from 0.288 to 0.281 seconds and median process peak from 1,453 to 432 MiB. Retain the shared index. NumPy restored 9 ms startup on the small fixture. Recheck slower cache saves on an idle machine. [Protocol, negative result and paired data](2027-01-01_1104_codex_protein-index/README.md)

## 2027-01-01 · Post-prediction window selection

Can Vaxrank reduce selection time without changing decisions? Against 4.9.0 (`bfb38b8`), median time for a synthetic 707-residue source fell from 7.370 to 1.705 seconds with dense targets and from 1.097 to 0.166 seconds with sparse targets. Keep the implementation after fixing a parent-offset regression and confirming matching decisions in all six pairs. Next, measure both selection and output on COLO829. [Protocol and results](2027-01-01_1014_codex_wave3-windows/README.md)
