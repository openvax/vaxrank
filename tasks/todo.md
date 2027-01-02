## Forward RNA fetch and worker options in direct runs (#1432)

Codex owns [#1432](https://github.com/openvax/vaxrank/issues/1432). Forward
the requested skip policy and per-handle decompression setting to both Isovar
execution paths and the saved configuration for single and pooled libraries.
Use Isovar 2.47.1 for the validated policy and per-event skip provenance.
[PR #1440](https://github.com/openvax/vaxrank/pull/1440) passed 48 focused
tests, including all four [B16 cases](../tests/test_upstream_exports_1192.py).
A mixed CLI run with the published wheel kept six rows, identified one
unassessed locus and reloaded three RNA candidates. Verify the full local
suite and CI before merging and publishing 4.13.1.

## Offline predictor discovery and shared options (openvax/mhctools#961)

- Codex owns the Vaxrank CLI update. Use the shared MHCTools registry and keep Isovar and predictor workers independent.
- Requires [MHCTools 4.55.0](https://github.com/openvax/mhctools/pull/987) and shares the catalog with [Topiary](https://github.com/openvax/topiary/pull/1018). Check loading and replay with optional predictors and both current and prior allele and length spellings.
- Verify offline listing, help, completion and forwarding to live and cached runs before release.
- [PR #1408](https://github.com/openvax/vaxrank/pull/1408) removed the worker adapter and connected `vaxrank list-predictors`. All 123 help, completion, flag, worker, cache and replay tests passed. The local wheel checks passed with model imports, networking and child processes blocked during listing.

## Repeated Ensembl loads in local tests

- Owner is Codex. Keep local test runs inside the memory budget and reuse immutable human and mouse references.
- Use existing PyEnsembl APIs on installed references before workers start. Keep tests using custom annotations independent.
- Verify the worker guard and representative reference and replay tests. Review the diff before release.
- Verified the local shell guard with the runner lock held. All 14 selected runner tests passed. All 73 reference and replay tests passed again with the shared release 93 fixture. The next step is CI on the versioned branch.

## Safety enforcement engine, targeted risk-ligand index, and counterfactual reports (openvax/vaxrank#311)

- Owner: Antigravity (`vaxrank 4.3.0`).
- Goal: Deliver the scalable two-stage Parakeet/`SelfProteome` risk-ligand index (`build_targeted_risk_ligand_index`), policy-driven safety evaluation (`off`/`audit`/`enforce`), deterministic shift-then-trim window repair, post-assembly final-construct rescanning (peptide SLPs and translated mRNA ORFs), counterfactual HTML/CSV/JSON exclusion reports, and symmetric CLI/YAML/Python configuration. Keep `mode: off` as the non-breaking default in `4.3.0` while validating `audit`/`enforce` on real cohorts before flipping the default in a follow-up.
- Dependencies: `oncoref>=1.67.18` (`oncoref#503` closed), `topiary>=6.70.0` (`SelfProteome.match_candidates` + Parakeet), existing `tissue_risk.py`, `risk_ligand.py`, `near_self.py`, `safety_assessment.py`, and `construct_audit.py`.
- Acceptance tests: Exact equivalence between targeted and brute-force risk-ligand index within Hamming radius 2; Hamming 0/1/conservative-2/nonconservative-2/3 matrix (including Leu/Ile); PRAME CTA exemption vs shared non-CTA risk protein; MAGE-A3/Titin cross-reactivity control; fixed-length shift preferred over trim; boundary-ligand rescan during repair and final SLP/mRNA construct scan; `audit` byte-parity with `off`; fail-closed coverage enforcement; CLI/YAML/Python symmetry; full CI green and PyPI deploy.
- Status: Shipped in `4.3.0` (PR #1409, live on PyPI).

## Milquetoast default safety via OncoRef essential-tissue genes and Hitlist validated MHC ligands (openvax/vaxrank#311)

- Owner: Antigravity (`vaxrank 4.4.0`).
- Goal: Make default vaccine safety (`vaccine_peptides.safety.mode: "avoid"`) conservative, evidence-grounded, and non-disruptive: resolve essential adult human tissues (`vital` tier via `oncoref.tissue_tiers`, or explicit `tissue_groups`) and their highly expressed genes (`oncoref.hpa.hpa_rna_consensus`, default `nTPM >= 50.0`, excluding screened direct CTAs), query locally installed Hitlist MS-validated MHC ligands for those genes (Hitlist v2 release `hitlist.open_release` or v1 dataset bundle, read-only, no downloads, fast candidate-kmer pushdown), and try to avoid encoding those validated self epitopes by shifting then trimming candidate windows (preserving target neoepitopes, never dropping candidates or crashing, graceful no-op when Hitlist is not installed or species is non-human) and scanning final peptide/mRNA constructs.
- Dependencies: `oncoref>=1.67.18` (`tissue_tiers`, `normal_tissues`, `hpa.hpa_rna_consensus`, `safety_tissue_mapping_table`), `hitlist>=2.151.0` (local v2 release or v1 bundle), `mhcgnomes` allele/species normalization, `vaxrank/safety_enforcement.py`.
- Acceptance tests: OncoRef essential tissue & high-expression gene resolution (retaining Titin/MYH6/MBP/ALB/OSTC/NAXD, excluding PRAME/MAGEA3/CTAG1B); Hitlist v2 release and v1 bundle pushdown queries plus missing-Hitlist and non-human graceful no-op; window avoidance shifting COLO829 `NAXD` off `AQQPALIHGY`/`QQPALIHGY` without trimming, trimming HCC1395 `OSTC` off `NLKLKKPP` on `HLA-B*08:01` while leaving non-`B*08:01` untouched, and retaining unavoidable candidates with advisory warning (`retained_with_warning`); final SLP/mRNA construct scanning; CLI/YAML/Python symmetry with default `mode: "avoid"`; full lint, test suite, PR CI green, merge, and PyPI deploy (`4.4.0`).
- Status: Shipped in `4.4.0` (PR #1410) and `4.5.0` (PR #1411, removed CTA exemptions from `avoid` mode; tracked upstreaming vital-tissue genes in `pirl-unc/oncoref#978`). Patch `4.5.1` (PR #1413) screens all multi-window `vps[1:]` candidates, keeps `source_window` audit coordinates synchronized on repair, filters Hitlist v2 to `eligibility_status == 'admitted'`, `is_predicted_restriction == False`, and non-mutant MHCs (with empty-list `mhc_ids` fallback), replaces manual `"homo_sapiens"` string checks with `mhcgnomes`-backed `resolve_host_species` / `species_is_human`, and deduplicates CLI construct rescanning through `rescan_final_constructs`. Patch `4.5.2` (PR #1415) fixes `openvax/vaxrank#1412` and `openvax/vaxrank#1414`.

## Critical-path refactoring & Magnetar speedup roadmap (`#1418`, `#1417`, `#1419`, `#1416`)

- Owner: Antigravity (`4.6.0+`).
- Goal: Simplify critical-path code and remove duplicate scans/hashing/legacy branches across 4 focused PRs (`#1418` direct-input provenance + `SafetyRunState` + PyArrow Hitlist v2; `#1417` `construct_replay` single `msgspec` snapshot; `#1419` `entry_point` DAG concurrency + PyArrow CSV/clonality; `#1416` single-pass exon-filtered `--germline-vcf` + Parakeet `SelfProteome` consolidation).
- Status: Shipped PR 1 (`#1418`, `vaxrank 4.6.0`, PR #1421), PR 2 (`#1417`, `vaxrank 4.7.0`, PR #1422), PR 3 (`#1419`, `vaxrank 4.8.0`, PR #1423), and PR 4 (`#1416`, `vaxrank 4.9.0`, PR #1424).

## [#1420 · Wave 3 CPU bottlenecks after batched MHC prediction](https://github.com/openvax/vaxrank/issues/1420)

Codex is completing Vaxrank 4.10.0 on top of 4.9.0 and the existing Topiary and mhctools interfaces.
Prune windows by coordinate before building objects, reuse compiled score expressions, batch serum evaluations and overlap independent report writes with assembly.
Preserve selection, evidence, source coordinates, JSON encoding and writer failures. Record a null ordering key for alternatives that never entered a tie-break.
Verify against [paired fixtures](../experiments/2027-01-01_1014_codex_wave3-windows/README.md), lint, the test suite, B16 exports and GitHub CI before merging and deploying.
[PR #1426](https://github.com/openvax/vaxrank/pull/1426) also fixes [#1425](https://github.com/openvax/vaxrank/issues/1425) in the report header.
All six paired decision digests matched, including parent positions after the [offset fix](lessons.md). Lint, types, the version check, 238 focused tests and the B16 report and construct exports passed. The bundled run produced 3 ranked windows, 26 prediction rows in both formats, 3 peptide constructs and 1 mRNA construct. Check the [PR results](https://github.com/openvax/vaxrank/pull/1426/checks) before merging and publishing 4.10.0.

## [#1427 · Share reference-proteome indexing with Topiary](https://github.com/openvax/vaxrank/issues/1427)

Codex owns the cross-repository change. Recover all matching source records, in the original coordinate system, without materializing a table for each query length.
[Topiary #1055](https://github.com/openvax/topiary/issues/1055) supplies exact lookup over bytes or mapped arrays. Vaxrank keeps its length policy and cache formats. Topiary #1054 fixed the configured backend probe in the upstream tree.
Compare both engines on the [same Ensembl reference](../experiments/2027-01-01_1104_codex_protein-index/README.md), replay an existing cache, check repeats and exclusions, and exercise reference and germline tests.

[Topiary PR #1057](https://github.com/openvax/topiary/pull/1057) provides the index. All three final full-reference pairs matched across 3,588 queries. Cross-version reads of the compressed and mapped formats passed in both directions on 512 records. Ordered cache reuse now covers [#1430](https://github.com/openvax/vaxrank/issues/1430), and an Ensembl 93 germline overlay retained its sources through serialization. The B16 report smoke test passed with the candidate wheel. Verify installation with the published dependency before the downstream release.

[PR #1431](https://github.com/openvax/vaxrank/pull/1431) uses the published [Topiary 6.74.0](https://pypi.org/project/topiary/6.74.0/). Check the [full CI results](https://github.com/openvax/vaxrank/pull/1431/checks) before publishing Vaxrank 4.11.0.

## [#1428 · Load clonality evidence for matched candidates](https://github.com/openvax/vaxrank/issues/1428)

Codex owns the 4.12.0 change. Retain the complete cohort totals and sampling schedule while limiting serialized details to candidates that can be ranked or replayed. Use the existing canonical table reader, classifier, caller reconciliation and longitudinal aggregation. Share identifier lookup across scoring and reports. Keep the complete Python readers available. Compare against 4.11.0 on a large canonical table and verify duplicate samples, unmatched input validation, direct evidence, native reranking and the B16 reports. The [paired test](../experiments/2027-01-01_1204_codex_clonality/README.md) matched all summaries and gate decisions. All 79 local tests passed, including the [saved gate regression](https://github.com/openvax/vaxrank/issues/1433). [PR #1434](https://github.com/openvax/vaxrank/pull/1434) passed [CI](https://github.com/openvax/vaxrank/actions/runs/53171670571) and shipped as [4.12.0](https://pypi.org/project/vaxrank/4.12.0/). Both artifact hashes matched the release tag.

## [#1429 · Route legacy report JSON through RankedRun](https://github.com/openvax/vaxrank/issues/1429)

Codex owns the follow-up after #1428. Load historical JSON into RankedRun with explicit limits on available evidence, retain saved arguments and patient metadata, and use the same output dispatch as native inputs. Verify replay, empty results, unsupported overrides and exports, per-allele reports and directory defaults without fresh prediction. All 582 targeted tests passed. B16 replay preserved ranked rows, FASTA, order form and manifest byte for byte. Coverage includes the [unsupported policy export](https://github.com/openvax/vaxrank/issues/1435) and [native rank limits](https://github.com/openvax/vaxrank/issues/1437) with and without a companion report. [PR #1438](https://github.com/openvax/vaxrank/pull/1438) is ready for the [release checks](https://github.com/openvax/vaxrank/pull/1438/checks) before publishing 4.13.0.

## [#1436 · Preserve fusion junction evidence and RNA-only provenance](https://github.com/openvax/vaxrank/issues/1436)

Codex owns the Vaxrank report change. Match Magnetar records to Topiary fragment identifiers, including after cropping. Keep junction reads and DNA reconciliation separate from variant read counts. Verify missing and zero support, distinct breakpoints, manifest import, replay, review flags and hard rejection precedence. The source contract is [Magnetar's translated table](https://github.com/openvax/magnetar/blob/9bef83a14abcc3ab959db35ac15afbb7ef3735e5/magnetar/fusion_reconcile.py#L117-L144). Reproduced on 4.13.1. The [mixed manifest](../tests/test_direct_input.py) now preserves 18 junction reads and zero spanning fragments through native replay. [Cropped calls](../tests/test_fusion_provenance.py) keep distinct breakpoints and rejection precedence.

## [#1439 · Source metadata coverage in epitope Parquet exports](https://github.com/openvax/vaxrank/issues/1439)

Codex owns the table change. Use Topiary's existing fragment projection for direct evidence and preserve original producer data on import. Compare native TSV and Parquet rows for variants, structural variants, fusion calls and allele-independent measurements. Check missing fields, explicit sample scope and replay. The prerequisite fixes shipped in [Isovar 2.47.1](https://github.com/openvax/isovar/pull/1164) and [Vaxrank 4.13.1](https://github.com/openvax/vaxrank/pull/1440). The mixed-source test reproduced the missing source type on 4.13.1 and caught a [compact archive decoding error](https://github.com/openvax/vaxrank/issues/1441). Both export formats now pass the same assertions. All 338 targeted tests and lint passed. [PR #1444](https://github.com/openvax/vaxrank/pull/1444) passed CI and shipped as [4.13.2](https://pypi.org/project/vaxrank/4.13.2/).

## [#1442 · Profile and shorten post-MHC window selection](https://github.com/openvax/vaxrank/issues/1442)

- Owner: Antigravity (`vaxrank 4.14.0`, branch `perf/1442-window-selection`).
- Goal: Profile disjoint post-MHC stages across direct (`core_logic.py`) and deferred (`epitope_dataset.py` / `optimize_antigen_windows`) selection on realistic 8–11mer multi-allele mixed workloads, eliminate eager `VaccinePeptide` / `MutantProteinFragment` / `VaccineAntigen` / `CandidateEpitope` allocation and duplicate `peptide_properties` calls across discarded candidate windows via exact interval scoring (`IndexedParentEpitopes` + lazy window selection), and compare optimized serial execution against bounded source-level multiprocessing.
- Dependencies: `vaxrank 4.13.2` (`511078e`), existing `topiary` / `mhctools` / `isovar` interfaces (no upstream bumps required).
- Acceptance tests: Bit-for-bit parity on dense and sparse long fragments (single-allele 9-mer and multi-allele 8–11mer), equal-score ties, duplicate target sequences, non-CTA self trimming, MS increments, `num_target_epitopes_to_keep` truncation, repeated source IDs, empty sources, custom DSL expressions/rules, failing tasks, paired 3-repeat experiment benchmarks (`experiments/2027-01-02_1305_antigravity_window-selection/`), real COLO829-selected and B16 end-to-end checks, full `./lint.sh` + `./test.sh`, GitHub CI green, and PyPI deploy (`4.14.0`). Note: full WGS COLO829 cloud worker verification remains tracked under `openvax/magnetar#366`.
- Status: Implemented on `perf/1442-window-selection` (`4.14.0`). Paired 3-repeat benchmarks (`experiments/2027-01-02_1305_antigravity_window-selection/README.md`) matched 100% of SHA-256 decision digests against `4.13.2` (`511078e`): median selection wall dropped 13.08× (34.060 s -> 2.605 s; RSS 1,307 -> 438 MiB) on 68 mixed sources, 20.25× (7.534 s -> 0.372 s; RSS 917 -> 293 MiB) on a 707-aa 8–11mer 5-HLA frameshift, and 6.73× (2.490 s -> 0.370 s) on the local COLO829 control; source multiprocessing (`mp2`/`mp4`) was slower than optimized serial (4.836/5.421 s vs 2.605 s) and rejected. Next: full `./lint.sh`, `./test.sh`, B16 smoke, PR CI, merge, and PyPI deploy (`4.14.0`).
