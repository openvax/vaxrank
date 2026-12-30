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
