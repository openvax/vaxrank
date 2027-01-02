# Analysis outputs and figures

Analysis outputs are requested with their own flags, with or without construct
files.

## Analysis reports

Tables of ranked candidates, predicted epitopes and applicable
manufacturability metrics (for peptide designs, including calibrated
`P(succeed)`, risk tier, hard-stop flags, chemist advisories, and exact
Poisson-binomial `portfolio_delivery_forecast` in `selection_audit`; see
[Peptide manufacturability](manufacturability.md)).

The console run summary and human-readable reports use the same rule for
resolved provenance. Patient alleles and host-species scope inferred or copied
from an input are shown; parser snapshots, assembly graphs and other runtime
state remain internal. A leading underscore is storage convention, not the
classification rule.

| Flag | Output |
|---|---|
| `--output-ascii-report` | Plain-text summary |
| `--output-html-report` | HTML report |
| `--output-pdf-report` | PDF report (WeasyPrint default; legacy `--pdf-backend=pdfkit` opt-in) |
| `--output-xlsx-report` | Ranked candidate windows: All sheet and one sheet per source |
| `--output-csv` | The same ranked candidate rows and columns as the workbook |
| `--output-epitopes` | Native prediction evidence and design state: Parquet (`.parquet`, default) or TSV/CSV with optional gzip |
| `--output-neoepitope-report` | Ranked prediction rows, CSV or TSV with optional gzip, or XLSX |
| `--output-json-file` | Explicit legacy ranked-object JSON export |
| `--output-policy-dir` | Optional resolved configuration and policy decision/evidence tables |
| `--output-isovar-csv` | Direct-run Isovar per-variant RNA summary table (CSV or TSV, aligned with `isovar run`) |
| `--output-rna-candidates` | Direct-run replayable Isovar `RNACandidateSet` (`.json` or `.json.gz`, reloadable with `--input-isovar`) |
| `--output-effects-json` | Direct-run complete pre-selection Varcode DNA effects archive (`varcode.dna.v1`, `stage="input"`) |
| `--output-phase-refined-effects-json` | Direct-run RNA phase-refined Varcode DNA effects archive (`varcode.dna.v1`, `stage="phase_refined"`) |
| `--output-topiary-tsv` | Native pre-ranking Topiary prediction table (`.tsv`/`.csv`, optional `.gz`) before Vaxrank scoring, self-checks, admission, and ranking |
| `--output-tumor-board-report` | Structured 6-layer tumor-board report as YAML (`.yaml`/`.yml`) or JSON (`.json`) with deterministic hard safety gates, explicit MHC LOH masking, and review flags (alias: `--output-tumor-board-dossier`) |
| `--interactive-review-html` | Embed self-contained offline tumor-board review UI into HTML report (exports `tumor_board_overrides.json` for `--selection-overrides` replay) |

CSV/XLSX candidate rows use one schema for VCF/BAM, external and native inputs.
`source_rank` orders the ranked source groups; `window_rank` orders candidate
windows within each group. Source kind, identifiers, genes, transcripts, species
and zero-based, end-exclusive targetable intervals accompany each sequence.
Mutation coordinates and expression scores are blank when no mutation fragment
is available. Scores retain their numeric precision. These are candidate windows;
manifests and FASTAs describe the emitted products. Empty results still write
headers and an empty `All` worksheet.

With `--output-dir`, the default bundle is `ranked_candidates.csv`,
`candidate_predictions.parquet`, `vaccine_report.txt`, `vaccine_report.pdf` and
the modality construct files. Native evidence retains source provenance,
configuration and policy decisions; legacy 3.x `candidate_predictions.tsv`
archives remain readable for replay. `--output-policy-dir DIR` additionally
writes `DIR/selection_policy.json` and `DIR/policy_evidence/` for inspecting
individual criteria. Removing those optional exports does not prevent native
replay. Checksum-verified `candidate_predictions.parquet.references/` (or
`.tsv.references/`) resources, when present, are required for portable
annotation/reference access; keep them with the dataset.

When WeasyPrint cannot load its native libraries, Vaxrank warns and skips
the automatic PDF. An explicit `--output-pdf-report` request checks the
renderer before prediction and stops immediately if it is unavailable.

Vaxrank stores repeated window alternatives, source records and parent
protein sequences once per native prediction archive or `cta_design.json`.
Each archive carries its own `shared_window_evidence` table when needed.
`replay_saved_design`, `rank_inputs`, and `load_predictions` (backed by
`vaxrank.epitope_dataset.EpitopeDataset.load` and `from_native_json`) resolve
the references and check their contents before replay, while still reading
earlier inline and legacy `.tsv` records.

For large runs, set `--output-epitopes candidates.tsv.gz` and
`--output-neoepitope-report predictions.csv.gz`. Both options accept
`.csv.gz` and `.tsv.gz`. The native file can be replayed directly.

For a smaller prediction-only export, `--output-epitopes-max-rank 100`
keeps the first 100 rows by global Vaxrank report rank. The native subset
retains all measurements and alleles for each selected epitope occurrence,
so it can have more than 100 rows. It supports prediction rescoring and
omits the full design and assembly state. Omit the limit to replay the
original design. The limit leaves ranking and constructed products unchanged.

Migration from earlier output bundles:

- `--output-csv` now always exports ranked windows. To export prediction evidence
  from external/native input, use `--output-neoepitope-report predictions.csv`.
- `source_rank` / `window_rank` replace the mutation-specific `variant_rank` /
  `peptide_rank` column names. The workbook no longer repeats rank in an unnamed column.
- Default runs no longer write `input_provenance.json`, a sibling `.policy/`
  directory or legacy ranked JSON. Explicit `--output-json-file` still works.
- `--input-json-file` reads a ranked report, including gzip-compressed JSON.
  It preserves patient information and saved design settings. Explicit command-line
  choices take precedence. The per-allele table includes only affinity measurements
  saved on ranked windows. Replay uses no new predictors by default.
- Ranked JSON lacks the complete prediction dataset and selection policy.
  Use `--external-input` with a native dataset for `--output-epitopes`,
  `--output-epitopes-max-rank` or `--output-policy-dir`. A native rank limit
  selects the same occurrences with or without `--output-neoepitope-report`.

### Native source fields

In native Parquet and TSV exports, each measurement belongs to a peptide
occurrence. The same sequence can have distinct sources. Use the prediction
identifier to group measurements for an occurrence, including processing
measurements that have no allele.

| Fields | When a value is available |
| --- | --- |
| `source_type`, `source_identifier` | The source record supplies a fragment classification and identifier. Direct variant and fusion inputs retain their [Topiary](https://github.com/openvax/topiary) classification. |
| `variant`, `effect`, `effect_type` | The source supplies the corresponding variant description, effect description or effect class. A class alone need not have a description. |
| `wt_peptide`, `wt_peptide_length` | An explicit wild-type comparator exists for the occurrence. |
| `contains_mutant_residues` | The direct mutation fragment has an overlap result. For a fusion junction this field can be null. |
| `input_timepoint`, `input_library_id` | The input declares a timepoint or library identifier. Other inputs in the same run can omit either. |
| `cache_key` | The predictor supplied a cache key for this measurement. |

A missing value means the field was unavailable or inapplicable. A measured
zero stays zero. Replaying an older archive cannot recover fields the archive omitted.

## Joint protein collections

The Python API exports retained source proteins, evidence and Vaxrank's
selection state to ORFdata without running prediction or ranking again:

```python
from orfdata import ReferenceContext
from vaxrank import to_proteome

reference = ReferenceContext(9606, "human", "GRCh38", "Ensembl", "115")
patient = to_proteome(
    results,
    sample_id="tumor-1",
    source="vaxrank-run-1",
    reference=reference,
)
joint = reference_transcriptome.proteome(nc_orf_sources="all").merge(patient)
joint.write_fasta("joint.fasta")
joint.save("joint.proteome.json.gz")
```

To convert RNA-backed results again without the original reads, save Isovar's
portable hypotheses with the same sample and run IDs:

```python
from pathlib import Path
from vaxrank.vaxrank_results import VaxrankResults

Path("results.json").write_text(
    results.to_json(sample_id="tumor-1", source="vaxrank-run-1")
)
restored = VaxrankResults.from_json(Path("results.json").read_text())
replayed = to_proteome(
    restored, sample_id="tumor-1", source="vaxrank-run-1", reference=reference
)
assert replayed.identity == patient.identity
```

This JSON retains the source hypotheses and evidence for ORFdata replay. It
does not reconstruct live Isovar read objects.

Every retained Isovar alternative comes through Isovar's own adapter. Vaxrank
adds an export path and its recorded fragment/selection state without creating
a second source protein. DNA-predicted and supplied fragments keep their exact
window and mutation intervals; they are not presented as reconstructed
full-length proteins. Unknown source references remain unknown and require
ORFdata's explicit compatibility policy when composed with a known host.

## Reviewing a vaccine design

With `--output-dir`, one `vaccine_report.txt` and `vaccine_report.pdf` summarize
all emitted modalities. The product section shows exact sequences, lengths,
antigen placements and source mappings; the candidate table links ranked source
windows to the products that use them. Historical files without source mappings
say that the information is unavailable. Successful empty designs explicitly
report zero products.

The report follows input coverage, emitted products and selection reasons, candidate ranking, source
outcomes, optional candidate evidence, then methods and provenance.
`--report-candidate-details` adds annotated source windows and paired epitope/WT
comparisons after the source outcomes. Without that flag, the report retains
its compact, annotation-free ranking view. Candidate evidence and manufactured
product coverage remain separately labeled.

Detailed reports group candidates only when their recorded evidence agrees,
including source support, admission, coding context, target masks, flanks,
comparators and unrounded prediction values. Exact repeated tables are displayed
once and linked from every group that uses them. A shared prediction table can
accompany different source/window contexts; it does not make those observations
equivalent or independent. Recorded source sequences, offsets and flank strings
remain in the window-context tables. Empty flank strings do not establish a
biological sequence endpoint.

Short identifiers (`S1` for a source, `G1` for an evidence group and `E1` for a
table) are local navigation aids. Full source identities and saved antigen
labels appear under methods/provenance. Native prediction IDs, every source
record, CSV/XLSX candidate rows, product sequences and manifest mappings remain
unchanged. Grouping is a report view, not a ranking or filtering operation.

Target highlighting follows recorded intervals (including disjoint regions and
deletion junctions). WT differences are marked for equal-length recorded pairs;
unequal-length pairs are not given an invented alignment. WT is a comparator,
not evidence of an observed patient-normal protein. Product highlights require
unambiguous placement and agreement among the linked source masks.

The predictor overview describes evidence actually available in the reported
candidates, including imported results. Missing MHCflurry results are explicit;
disabled Pepsickle is distinguished from missing or partial cleavage evidence.
NetMHCpan presentation is labeled **Score_EL**, while MHCflurry presentation and
processing retain their model names. Presentation scores run higher-is-stronger;
presentation percentile ranks run lower-is-stronger. These model outputs are
separate from Vaxrank's configured ranking score and from Pepsickle cleavage
annotations. The report's score guide defines each quantity.

The per-row WT affinity must match the target's allele, predictor and version;
a missing matching value is reported as unavailable. Gene/antigen names lead
product headings, with stable product IDs retained for manifest/order-form lookup.
Report-only commands without `--output-dir` show candidate results and state
that no construct files were emitted. HTML/PDF styling is bundled locally.

### Fusion evidence in the review dossier

For translated fusion tables, `transcriptomic_integrity` reports the caller,
junction reads, spanning fragments, breakpoints, specimen and sequence provenance
when available. The read and fragment counts stay separate. They do not supply
an expression score or the variant-specific `n_rna_alt_reads`.

`genomic_telemetry` records the [DNA reconciliation status from Magnetar](https://github.com/openvax/magnetar/blob/9bef83a14abcc3ab959db35ac15afbb7ef3735e5/magnetar/fusion_reconcile.py#L346-L379)
and any matched structural variant identifier, type and distance in base pairs.
An explicit `RNA_ONLY` status adds the `rna_only_fusion` flag and prompts
`Review`. A hard rejection still takes precedence. An absent status remains
unknown and does not trigger this flag.

### Selection explanations

Effective settings come from the native dataset's resolved run configuration
and actual modality assembly configuration. Saved assembly settings take
precedence: a saved peptide cap of 10 remains 10 even when a replay parser has a
default of 20. The Methods table labels raw invocation arguments separately.

Candidate calculations show the actual combined-score expression, bound RNA
values and units, and retained target contributions by allele. Binding,
presentation, comparator and processing annotations do not automatically
contribute to that expression. Admission and window constraints can act
separately. The optional window utility deduplicates sequence/allele pairs;
the ordinary target-epitope score sums retained occurrences.

Window decision references link products and candidates to recorded coordinates,
constraints, ordering keys and a labeled preview of alternatives. New selections
record score-fraction/lexicographic choices as well as optional window-utility
choices. Exact-sequence deduplication precedes construct limits; distinct
overlapping sequences can occupy separate slots without representing separate
source events. New assembly audits distinguish final capacity exclusion from
window eligibility failure. Linker sections show actual per-junction choices and
the recorded whole-construct burden comparison, or why prediction was skipped.
A zero self/serum weight does not establish a completed assessment.

Historical missing decisions remain explicitly unavailable. Report generation
never reruns selectors or changes product manifests. Native replay preserves
saved assembly records; new explanatory metadata is checksummed with the
products but does not invalidate an otherwise identical historical assembly.
No additional decision sidecar is required.

Length settings retain their existing semantics: without window refinement,
the minimum antigen length is a warning threshold. A single antigen exceeding
a packer's length target can still be emitted with a warning. The report shows
actual product lengths as well as these settings.

## Neoepitope report

A per-(peptide, allele) table in XLSX or CSV, chosen by file extension. Request
it explicitly for VCF/BAM, external or native input; it supplements the ranked
candidate table and native prediction dataset.

| Flag | Output |
|---|---|
| `--output-neoepitope-report` | XLSX (default) or CSV (by extension) |

## Comparing runs

Compare two saved runs (for example, different selection policies or RNA vs
DNA-only reconstructions) with `vaxrank compare`:

```sh
vaxrank compare RUN_A RUN_B --output-dir compare_out/
```

`vaxrank compare` reports rank-preservation statistics, per-target Top-K
gained/lost attribution tables, and peptide/mRNA construct diffs. Pass `--json`
for machine-readable JSON on stdout or `--pdf` to also render
`comparison_report.pdf`.

## Auditing assembled constructs

Run a non-mutating post-assembly audit on an explicit `ConstructSequence` JSON
or an emitted peptide/mRNA `manifest.json` with `vaxrank audit`:

```sh
vaxrank audit peptide/manifest.json -o audit.json --output-html audit.html \
    --pepsickle --serum-peptidases
```

Optional flags add whole-peptide half-life caches (`--half-life-cache`) and
opt-in complete-construct MHC, exact-self, and tissue-risk near-self safety
inventories (`--mhc-cache` or `--predictor`, `--genome` or `--host-reference`,
`--risk-ligand-index`, and `--tissue-risk-predictions`). Auditing records
evidence without modifying biological candidate ranking.

## Local caches and test data

Inspect, prebake, or prune local reference caches and verify or export the
shared Sid regression dataset with `vaxrank data`:

```sh
vaxrank data dirs
vaxrank data status
vaxrank data prebake --genome GRCh38 --ensembl-release 112
vaxrank data test-data --output /tmp/sid-retrieval-tests --offline
```

See [TEST_DATA.md](https://github.com/openvax/vaxrank/blob/main/TEST_DATA.md)
for the Sid test data provenance and offline verification contract.
