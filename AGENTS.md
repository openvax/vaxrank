# AGENTS.md — vaxrank

Guide for coding agents working in `vaxrank`. Read this before touching code.
---

## Golden Rules

1. **Never commit to `main`.** Always `git checkout -b <feature-branch>` before editing and land via PR.
2. **Every PR bumps the version.** Even doc-only or tooling PRs get at minimum a patch bump in `vaxrank/version.py`, committed in the PR itself.
3. **"Done" means merged AND deployed to PyPI.** Never stop at merge. After CI is green and the PR merges, pull a clean `main` and run `./deploy.sh --ci-verified` without a version argument (verifies GitHub CI passed on the exact `HEAD` tree, runs `./lint.sh`, and delegates build/upload/tag to `release_deploy.py` in ~30s without contending on the local cross-repo pytest lock). Use plain `./deploy.sh` when deploying without verified GitHub CI. Verify the new version is live on PyPI (`pip index versions vaxrank`). Skipping deploy = task not done.
4. **File problems as issues — don't silently work around them.** If you hit a bug here or in a sibling OpenVax / PIRL-UNC repo, open a GitHub issue on the owning repo and link it from the PR.
5. **After a PR ships, triage and look for the next block of work.** Close superseded issues as you notice them, then read open issues across the relevant OpenVax repos and prioritize foundational changes that unblock downstream libraries.
---

## OpenVax Ecosystem Standards

- **Universal dependency floors**: Python **3.11+**, **NumPy 2+ (`numpy>=2,<3`)**, and **Pandas 3+ (`pandas>=3,<4`)** (for packages that use NumPy/Pandas). Do not add or preserve Python <3.11, NumPy 1.x, or Pandas 2.x compatibility shims.
- **Reuse shared OpenVax libraries**:
  - Use **`datacache`** for downloading, caching, and managing external files or datasets — do not reimplement ad-hoc download/cache logic.
  - Use **`mhcgnomes`** for parsing, normalizing, and classifying MHC allele, gene, and species names — never use `startswith("HLA-")` or string/regex hacks (alleles are not always human).
  - Reuse sibling OpenVax libraries (`pyensembl`, `varcode`, `isovar`, `mhctools`, `topiary`, `mhcseqs`, `gtfparse`, `serializable`, `orfdata`, `oncoref`, etc.) rather than duplicating their logic downstream.
- **Simple Python API + thin CLI**: Design a clean, composable Python API first, and expose user workflows through the `vaxrank` CLI (`vaxrank.cli.entry_point:main`) calling that API. Avoid proliferating one-off scripts in `scripts/` or the repo root — promote reusable workflows into the library API and CLI, and delete superseded one-offs.
- **Living Technical Report & Preprints**:
  - Maintain a **living Technical Report** (e.g., `docs/technical-report.md` or `docs/technical-report/`) covering architecture, scientific methods, data sources, benchmarks/validation, and design decisions. Stamp it with the **package version and date** whenever updated so it stays synchronized with the code.
  - Keep **preprints** (e.g., `preprints/<YYYY-MM-DD>-<slug>/` or `paper/`) as frozen, dated point-in-time snapshots for bioRxiv/JOSS/journal submissions. Do not retroactively mutate a published preprint snapshot to track later code changes — evolve the living Technical Report instead and cut a new dated snapshot when preparing a new submission or revision.
---

## Code Style & Testing (OpenVax Conventions)

- **Design**: Prefer small, focused modules organized around domain concepts, clean pure functions, and lightweight immutable/slotted value objects (`dataclass(frozen=True)`, `__slots__`, or `Serializable`) over deep inheritance or speculative abstractions. Keep diffs small and blast radius minimal; find root causes and remove legacy workarounds decisively.
- **Public API**: Export reusable domain logic explicitly from `vaxrank/__init__.py` (`__all__`) with **NumPy-style docstrings** (`Parameters` / `Returns`). Use `logging.getLogger(__name__)` rather than `print()` in library code.
- **Testing** (pre-LLM OpenVax style):
  - Write plain top-level `def test_*():` pytest functions with plain `assert` statements — avoid `unittest.TestCase` and unnecessary `class Test*` wrappers.
  - Prefer testing against real domain objects and small, realistic biological fixtures (under `tests/data/` or `tests/fixtures/`) over heavy `unittest.mock.patch` mocking of internals.
  - Include a regression test for every bugfix where feasible.
  - Avoid tautological tests (e.g., reasserting `pyproject.toml` dependency lists or checking only that a symbol is exported without exercising its behavior).
- **Scientific domain knowledge**: Before changing code or curated data that expresses immunology or genomics semantics, check primary sources (papers, IPD-MHC, IMGT/HLA, UniProt, GenBank, Ensembl/GTF specs). If existing code contradicts primary literature, flag the inconsistency rather than guessing.
---

## Design Preferences & Anti-Slop Rules

- **No private-helper sprawl or weird sidecars**: I hate private helpers: give real logic properly structured, non-private functions with clear responsibility and public APIs. Don't hide useful behavior in `_private` helpers, weird edge-case fields (like `_bind`), or random sidecar/top-level modules (put test/fixture builders under `tests/` or `data/`, not package root).
- **Kill dead shims, empty extras, and weird knobs**: Don't keep empty `pyproject.toml` extras, legacy aliases, or bizarre flags (`allow_ambiguous`, `--help-all` when `--help` should already show it) "just in case." Don't be lazy and hide behind frozen-hash/receipt excuses to keep ugly or misleading names; care about clean, uniform scientific semantics over hash ceremony.
- **Real data subsets & biological sanity checks**: Synthetic unit tests miss real bugs. Add compact unit tests on real data subsets and sanity-check rules against canonical positive controls (e.g., any rule system that throws out a clinically validated positive like PRAME is being too cautious). Get rid of wasted, pointless, or brittle wall-clock tests.
- **Fail early and loudly**: Never silently drop, misalign, or fall back when inputs fall outside what's supported; keep machine-parsed identifiers clean (no spaces or parens in FASTA/output names). Self-review every PR diff and check downstream OpenVax impact even when CI is green.
- **Stop generating gigabytes of waste**: Clean up temporary worktrees, scratch clones, duplicate MkDocs builds, and multi-GB `output/` or `.cache/` folders inside repos and `/tmp`. Extract what you need and delete the rest; reuse `datacache` and shared caches instead of re-downloading per task.
- **Version data separately & release bottom-up**: Version curated datasets as separate checksummed data releases (fetched via `datacache`) instead of coupling them to Python library versions. When changes span repos, merge and deploy upstream deps first (`datacache`/`gtfparse`/`serializable`/`mhcgnomes` -> `pyensembl`/`orfdata`/`mhctools` -> `varcode`/`isovar`/`topiary` -> `vaxrank`), and keep any shared dev venv clean and distinct from repo-local release environments.
- **Don't be a slop machine (docs, figures, CLIs)**: De-slop prose: cut promotional hype (*"one-line change"*) and em-dash filler, and link/explain sibling packages and domain jargon on first mention. Keep living Technical Reports and preprints in Markdown -> PDF with independent, readable single-panel figures (not squished multi-panel grids). Keep CLI `--help` complete, naming consistent, and colors/tab-completion subtle and uniform across libraries.
---

## Planning and lesson history

Keep a routine fix, its reproducer and verification in the issue or PR. Before changing
a public contract, migrating data, coordinating dependent PRs or handing work off,
add an issue-titled section to `tasks/todo.md`. Record the owner, goal, dependencies,
approach, acceptance tests and next step. Update the last verified step as work proceeds.
Link the final PR and evidence. Revise the plan if an assumption fails.

Search `tasks/lessons.md` by component and symptom before starting. Create the file
on the first durable correction or recurring failure. Append a dated entry headed
`YYYY-MM-DD · component · symptom` with the cause, scope, new practice and a link
to the test, issue or run that supports it. Keep one-off choices in their PR.
Link a reversal both ways with “supersedes” and “superseded by” and preserve the
old reasoning. Use `git log -p -- tasks/lessons.md` to trace changes. Promote an
explicit standing preference or repeated lesson into this guide or a regression test.

## Writing for scientists

Write public names, help and examples for computational biologists and immunologists.
Use established terms and spell out unfamiliar abbreviations on first use. Prefer
`binding_affinity_nm` to `score` for an affinity in nanomolar units. Name the quantity,
unit and denominator. Avoid terse local abbreviations and analogies borrowed from physics.
Check scientific claims against the original paper, specification or curated record.
Cite the exact table, accession or version and explain any conflicting evidence.

## Local checks

On a laptop, run one heavy suite at a time. Check available memory and existing
workers first. Use `TEST_SH_MAX=1 ./test.sh` under load. Keep the wrapper's memory
and load checks enabled and avoid unbounded `pytest -n auto`.

## Experiments and benchmarks

1. Search `experiments/experiment_log.md` by question and dataset. Read the linked
   baseline and latest failed or negative run. Check whether inputs, split, metric
   and compute budget match. Record what makes a repeat useful.
2. For a new comparison, create `experiments/YYYY-MM-DD_HHMM_agent_slug/README.md`
   before launch. State the question, baseline run ID, one change, primary metric,
   success threshold, budget and stop condition. Keep routine test output in the PR.
3. Save the command, commit, dependencies, hardware and seeds. Use a readable
   `manifest.tsv` with one row per input, including source, release, checksum, split,
   filters, counts and units. Smoke-test on a small subset, then run the control
   and candidate with matched inputs and resources.
4. Save artifact links, costs, failures and per-run results. Compare paired changes
   and variation, flag confounders and say what would change the conclusion. Prepend
   one entry per family to the log, creating it as needed. Include date, question,
   baseline, result with units, decision, next test and a link to the README.

## Verification & Scripts

Before merging, compare the proposed version with the latest base and published
release, check downstream compatibility and run the release checks in a repository-local
environment. Recheck the version and CI if the base changes.

Before considering any task complete:

1. **`./lint.sh`** — runs `ruff check` + `ty check --error-on-warning` (must pass)
2. **`./test.sh`** — runs pytest with coverage (must pass; **never run raw `pytest -n auto` locally**)
3. For CLI/report changes: run `./run-vaxrank-b16-test-data.sh` or equivalent smoke test
4. For a PR: **CI must be green on GitHub** (including `check_release_version.py`), then merge, then **`./deploy.sh`**.

### Scripts

- `./develop.sh` — editable install (uses `uv` if available, else pip)
- `./lint.sh` — `ruff check` + `ty check --error-on-warning` on `vaxrank/` (and `ruff check` on `tests/` and helper scripts; no `ruff format` step)
- `./test.sh` — pytest with coverage (handles macOS arm64 WeasyPrint `DYLD_FALLBACK_LIBRARY_PATH=/opt/homebrew/lib`, serializes concurrent local OpenVax test runs via `/tmp/openvax-pytest-<uid>.lock` with optional `OPENVAX_TEST_LOCK_TIMEOUT` and 60s wait heartbeats, prunes stale failed `vaxrank-pytest.*` temp directories and cleans up on `INT`/`TERM`, caps `-n` to available RAM, pins BLAS/OpenMP threads to 1, and adds `--max-worker-restart=0` under xdist). **Never run raw `pytest -n auto` locally** — use `./test.sh` (serial by default, or `./test.sh -n 2`).
- `./deploy.sh [--dry-run] [--ci-verified] [version]` — optional version assertion → lint → test (or `scripts/verify_ci_green.py` exact-tree GitHub CI check under `--ci-verified`) → `release_deploy.py` build → twine upload → annotated manifest tag → push (`--dry-run` stops before upload/tag/push). Always use `release_deploy.py` (never raw `git tag`) so release tags record artifact SHA-256 manifests.
- `release_deploy.py` — coordinates build/upload/tag through an owned remote ref; verifies annotated release-tag artifact hashes before accepting an already published release. Never steal another deploy's claim or rebuild an interrupted release's original artifacts.
- `bash scripts/pip_install.sh <args>` — bounded CI install retries bypassing pip's cache
- `./run-vaxrank-b16-test-data.sh` — end-to-end smoke on B16 test data
---

## Repo Specifics (vaxrank)

- **macOS arm64 note**: `test.sh`/`deploy.sh` re-export `DYLD_FALLBACK_LIBRARY_PATH=/opt/homebrew/lib` so WeasyPrint finds Pango/Cairo — invoke the scripts, not `pytest` directly.
- **Project layout**: `vaxrank/` (library + CLI), `vaxrank/templates/` & `vaxrank/data/` (Jinja templates + static data), `tests/`, `pyproject.toml` + `requirements.txt`, `vaxrank/version.py` (single source of truth for version).
- Supported platforms: Linux + macOS (no Windows guarantee).
---

## Domain Rules (vaxrank specifics)

- **Allele parsing**: use `mhcgnomes`. Never `startswith("HLA-")` or other string hacks — alleles aren't always human.
- **CandidateEpitope prediction**: go through `mhctools` / `topiary`, not MHCflurry directly.
- **Filtering + ranking**: use the topiary DSL (integrated in 2.1.0). Don't add ad-hoc filters inside vaxrank that duplicate topiary predicates.
- **Variants → peptides**: `varcode` for annotation (`transcript_model` is the registry default). Use the supported Varcode range in [requirements.txt](requirements.txt). Use `isovar` for RNA-backed variant peptides. Preserve native candidate outcomes and patient baselines; do not force the legacy `fast` annotator to bypass them. There's a DNA-only fallback (2.3.0) and a prediction cache — use them, don't bypass.
- **Provenance**: carry gene name, gene ID, transcript, source species wherever peptides flow. Flanking context is not unique — a peptide can map to multiple source genes.
- **Reports**: Jinja templates → WeasyPrint PDF / ASCII / Excel. Keep report logic in templates + small Python glue, not sprawling formatters.
