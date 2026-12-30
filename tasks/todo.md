## Repeated Ensembl loads in local tests

- Owner is Codex. Keep local test runs inside the memory budget and reuse immutable human and mouse references.
- Use existing PyEnsembl APIs on installed references before workers start. Keep tests using custom annotations independent.
- Verify the worker guard and representative reference and replay tests. Review the diff before release.
- Verified the local shell guard with the runner lock held. All 14 selected runner tests passed. All 73 reference and replay tests passed again with the shared release 93 fixture. The next step is CI on the versioned branch.
