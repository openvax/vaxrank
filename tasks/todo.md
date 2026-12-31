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
- Status: Implemented `build_targeted_risk_ligand_index`, tissue-risk overrides, `vaxrank/safety_enforcement.py`, `vaxrank/templates/safety_exclusions.html`, YAML/CLI/Python config symmetry, `docs/safety-enforcement.md`, updated `docs/technical-report.md` (v4.3.0) + PDF, and `tests/test_safety_enforcement.py`. Running final lint, test verification, PR CI, merge, and PyPI deploy (`4.3.0`).
