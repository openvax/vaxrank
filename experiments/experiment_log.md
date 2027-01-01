# Experiment log

## 2027-01-01 · Post-prediction window selection

Can Vaxrank reduce selection time without changing decisions? Against 4.9.0 (`bfb38b8`), median time for a synthetic 707-residue source fell from 7.370 to 1.705 seconds with dense targets and from 1.097 to 0.166 seconds with sparse targets. Keep the implementation after fixing a parent-offset regression and confirming matching decisions in all six pairs. Next, measure both selection and output on COLO829. [Protocol and results](2027-01-01_1014_codex_wave3-windows/README.md)
