# Choosing and combining inputs

Vaxrank accepts variants, scored reports and saved evidence. Experimental antigen
and CTA expression inputs use the same scoring, selection and construct outputs.

| Input | Entry point | Supplies |
| --- | --- | --- |
| Somatic variants + tumor RNA | `--vcf` (SNVs/indels/SVs), `--bam`, `--mhc-predictor`, `--mhc-alleles` | Isovar protein context and new predictions |
| RNA fusion callers | `--fusions PATH` (repeatable, auto-detected) | Arriba, STAR-Fusion, generic/pVACfuse/INTEGRATE TSV, or Isovar fusion JSON |
| LENS / pVACseq / Topiary / Exacto / saved Vaxrank evidence | `--external-input PATH` (repeatable, auto-detected) | Reported peptides, context, normalized predictions, or native replay evidence |
| Resolved antigens (experimental) | `--input-antigens JSON` or manifest `format: antigens` | Sequences, targetable intervals and admission evidence |
| CTA expression (experimental) | `--gene-expression FILE` (with `--cta-*` options) or manifest `format: cta_expression` | Patient expression with [declared columns, units and threshold](antigen-inputs.md#add-cta-expression) |

Table-only candidates can be ranked. Construction also requires sequence context
and admission evidence. Unresolved sequence hypotheses stay in upstream tables.

## Flag reference

| Flag | Purpose |
|---|---|
| `--input-manifest PATH` | YAML/JSON input list with shared and per-input scope |
| `--fusions PATH` | Repeatable auto-detected RNA fusion input (Arriba, STAR-Fusion, generic TSV, or Isovar JSON) |
| `--external-input PATH` | Repeatable auto-detected report (`lens`, `pvacseq`, `topiary`, `epitopes`, `exacto`, `fusions`, `antigens`, `isovar`; optional `FORMAT=PATH`) |
| `--duplicate-candidates error\|best\|worst` | Choose a representative among duplicate observations; default requires scores to agree |
| `--external-policy keep\|augment\|rescore` | Reuse predictions (`keep`, default), add named features (`augment`), or replace legacy report predictions (`rescore`) |
| `--output-input-predictions PATH` | Save original predictions separately |

A manifest replaces individual input flags. Direct `--vcf`/`--bam` inputs can
still be added alongside it.

## Patient expression and cancer type

```sh
vaxrank --vcf somatic.vcf --genome 115 --bam tumor.bam \
  --gene-expression patient.tsv --cancer-type SKCM \
  --mhc-predictor netmhcpan --mhc-alleles 'HLA-A*02:01' --output-dir results
```

For direct variant inputs, supplying patient TPM enables
`--reference-fallback always` by default. Measured alternate RNA support
takes precedence. A fallback sequence with zero alternate reads uses
patient gene TPM while the recorded read count stays zero; under default
multiplicative expression scoring, zero-read DNA-only loci at `0.0` TPM
are skipped before MHC prediction (pass `--min-proxy-expression-tpm 0`
to retain them, or a positive floor such as `1.0`). Use
`--reference-fallback rna_alt` (with optional `--fallback-min-alt-reads`,
distinct from Isovar's `--min-alt-rna-reads`) to require measured alternate
support for fallback. An explicit `never` conflicts with the patient fallback
table.

With patient expression, `--cancer-type` supplies the OncoRef cancer code
and lineage for reports, native evidence and the tumor board report.
Missing patient measurements stay missing. Cohort median TPM is used only
for DNA-only variants when a cancer type is supplied without patient
expression. Standalone CTA expression retains its own admission rules.

## Declare the scope of combined reports

A single VCF/BAM run or imported report needs no manifest:

```sh
vaxrank --vcf somatic.vcf --bam tumor.bam \
  --mhc-predictor netmhcpan --mhc-alleles 'HLA-A*02:01,HLA-B*07:02' \
  --output-csv ranked.csv
```

Combining reports requires a shared **patient, reference assembly and MHC allele
set**. Save this as `inputs.yaml`:

```yaml
schema: vaxrank.input_manifest.v1
patient_id: patient-001
reference_assembly: GRCh38
mhc_alleles: ['HLA-A*02:01', 'HLA-B*07:02']
inputs:
  - format: lens
    path: patient.lens.tsv
    sample_id: tumor-biopsy
    library_id: tumor-rna-1
  - format: pvacseq
    path: patient.all_epitopes.tsv
    sample_id: tumor-biopsy
    library_id: tumor-rna-1
```

`format` selects the input adapter, not the file extension. Paths are relative
to the manifest. Shared fields can appear at the top level or on each input:

- `patient_id`, `reference_assembly`, `annotation` and `mhc_alleles` must agree
  wherever declared. Use the exact assembly name and, if known,
  `annotation: ensembl:110` with the producer's release.
- `sample_id`, `library_id` and `timepoint` may differ per input.
- `rna_evidence_extent` optionally declares `whole_library`, `regional_subset`
  or `targeted` evidence per input. This is a user declaration, not an inference
  from the filename or read count. Omit it when the extent is unknown.
- Optional unknown fields may be omitted or `null`. `--output-patient-id` is
  only a display label, not a declaration for combining evidence.

An explicit `--ensembl-release` must match the declared assembly and annotation.
Assembly alone does not imply the producer's annotation release. Producer
columns with these names are checked on every row, including LENS assembly
markers; manifest values cannot override conflicts. An `mhc_alleles` table cell
uses a JSON list. Conflicts fail before models or exports run.

Report alleles may cover a subset of the declared genotype. Vaxrank uses
[MHCgnomes](https://github.com/openvax/mhcgnomes) to normalize allele names and
rejects reported alleles outside that set. Inferred coverage cannot satisfy
the typing requirement for combining reports.

## Rank using original predictions

```sh
vaxrank --input-manifest inputs.yaml --external-policy keep \
  --output-csv original-ranked.csv --output-input-predictions originals.tsv
```

`keep` is the default. It applies Vaxrank's filters and scoring to saved
measurements, retaining both pooled `rank` and within-source `source_rank`.
Different models are not automatically calibrated. CSV and
`--output-neoepitope-report report.xlsx` contain per-peptide/allele results.

For saved reports, `--mhc-alleles` or `--mhc-alleles-file` can declare patient
typing without running a predictor. The declaration must agree with typing in
the manifest and reports. New `antigens` or `cta_expression` entries still
require a predictor and host annotation.

### Credit peptide-level evidence to alleles

With `--allele-free-evidence all` (default), a processing score can contribute
to every declared allele. Without typing, each peptide occurrence keeps its
reported alleles. An occurrence with no pairing can use the alleles observed
elsewhere in that report before filtering. Vaxrank marks inferred typing in
the patient record and keeps broadcast credits separate from measured pairs.

`from_input` credits only reported pairs. `selected` takes the highest-ranked
allele and `top:N` takes up to N. With one rankable allele, `top:3` credits
just that allele. With none, both ranking modes fall back to `all`.
`--allele-selection-axis auto` uses the prediction kind with more finite
allele values, preferring presentation over affinity on ties.

Choose ranking signals with the Topiary DSL:

```sh
vaxrank --external-input patient.lens.tsv \
  --config-text 'epitopes.filter_expr=(affinity.value < 500) & (gene_tpm > 1)' \
  --config-text 'epitopes.score_expr=affinity.logistic_normalized(350, 150)' \
  --output-csv expression-ranked.csv
```

Unqualified `affinity` uses each source's selected method. A qualified reference
such as `affinity[mhcflurry]` requires that method in every scored table. Check
that the chosen features exist across inputs.

### Construct selection and final order

`vaccine_peptides.combined_score_expr` orders constructs across direct and
imported inputs, before optional HLA-coverage selection:

- Direct inputs generate windows, apply `score_fraction_of_best`, then select
  with `vaccine_peptides.ranking_rules`.
- External inputs select the reported context containing their strongest
  eligible epitope. Only compatible epitopes from that context enter a construct.
- Where sources offer the same variant or antigen, final ranking selects one
  source's construct. Counts and predictions remain with that source.

By default, `require_target_epitopes_in_variant` excludes constructs with no
target epitopes, including known-self-only constructs. Their observations remain
in the reports.

The mutation default is `sqrt(n_rna_alt) * target_epitope_score`. Antigens without
mutation counts default to `target_epitope_score`. To use binding alone across
sources:

```sh
--config-text 'vaccine_peptides.combined_score_expr=target_epitope_score'
```

The mutation DSL retains its legacy numeric zero for unavailable counts;
provenance distinguishes missing from measured zero. Custom expressions using
unavailable mutation fields fail for other antigen kinds.

Exact score ties use RNA support only when all tied counts share stated units
and derivation, then target-epitope score, then input order. Counts are never
summed across discoveries or converted from reads to fragments. CSV/Excel
`rank` columns are epitope ranks, separate from construct order.

## Generate common predictions and re-rank

```sh
vaxrank --input-manifest inputs.yaml --external-policy rescore \
  --mhc-predictor mhcflurry --mhc-alleles 'HLA-A*02:01,HLA-B*07:02' \
  --config-text 'epitopes.filter_expr=affinity[mhcflurry].value < 500' \
  --config-text 'epitopes.score_expr=affinity[mhcflurry].logistic_normalized(350, 150)' \
  --output-csv fresh-ranked.csv --output-input-predictions originals.tsv \
  --output-epitopes fresh.tsv
```

`fresh` is supported for LENS/pVACseq. It predicts reported peptides with their
available flanks on the requested allele set, within any declared genotype. It
can add peptide/allele pairs but cannot recover omitted peptides or extend
context. Haplotype models retain their genotype and deconvolved presenter;
allele-free models retain their scope.

Fresh predictions populate the active candidates. Matching original values
appear in `Input ...` report columns and `input_...` scoring features. Keep the
separate original export: alleles outside the fresh set have no fresh report row.

## Combine direct VCF/BAM with tables

```sh
vaxrank --vcf somatic.vcf --bam tumor.bam \
  --mhc-predictor netmhcpan --mhc-alleles 'HLA-A*02:01,HLA-B*07:02' \
  --input-manifest inputs.yaml --duplicate-candidates best \
  --output-epitopes combined.tsv --output-csv ranked.csv
```

Shared manifest declarations also apply to direct inputs. An optional `direct:`
object sets their sample/library/timepoint. Reference and allele compatibility
are checked before prediction.

Predictor, Isovar, DNA fallback and cache settings apply to direct candidates;
imported tables retain their measurements unless additive scoring is requested.
Direct fragments, counts, comparators and reference classifications are saved
before window selection. Reload `combined.tsv` with `--external-input` to repeat
scoring and construction without VCF/BAM or models. Use the same vaccine
configuration to reproduce window selection.

## Construct outputs and provenance

Add `--vaccine-type peptide mrna --output-dir vaccines` for constructs and
ASCII/PDF reports. Native CTA/viral reports use retained provenance. Mutation
reports need `--ensembl-release N` when transcript annotation is missing; use
the producer's release. New sequence prediction requires host annotation.
These rules are the same for single files and manifests.

External inputs use the shared mRNA linker by default. Explicit junction
prediction has independent model and allele settings; see
[junction linker optimization](vaccine-designs.md#junction-linker-optimization).

LENS supplies reported context windows. pVACseq generally supplies the epitope
alone. Vaxrank does not fetch its separate mutant/wild-type FASTAs. LENS CTA/self
construction requires an explicit [source opt-in](how-it-works.md#lens-source-labels).
LENS splice and ERV rows stay available for review. Construct selection requires
[evidence in the antigen record](unified-antigen-workflow.md#erv-and-splice-evidence).

Native exports retain source rows, scope, content hashes, producer declarations,
manifest assertions, comparators and RNA units/derivation. Output directories
include `candidate_predictions.parquet` for replay and `ranked_candidates.csv` for
reviewing source windows (legacy 3.x `candidate_predictions.tsv` archives remain
readable). `--output-neoepitope-report predictions.csv` exports
prediction evidence with scope columns and `input_provenance_json`. See the
[evidence model](unified_evidence.md) for identities and source relationships.

## Reload or rank a normalized table

```sh
vaxrank --external-input candidates.tsv --output-epitopes saved.parquet --output-csv ranked.csv
vaxrank replay saved.parquet --output-csv reloaded.csv
```

Topiary tables use `peptide`, `allele`, `kind`, `value` and optional prediction
and annotation columns. Its CSV/TSV/Parquet writers preserve typed metadata and
unknown versus empty flanks. Enriched Vaxrank exports add native candidates, the
evidence frame, scoring policy and antigen references.

In Python, `load_predictions(path)` returns candidates, and
`replay_saved_design(path)` / `rank_inputs(path)` return a `RankedRun` exposing
the full evidence dataset (`run.dataset`). Older candidate-only files remain
readable, but cannot recover construction evidence they did not save.

## Replay a saved vaccine design

```sh
vaxrank --external-input candidates.tsv --output-dir design \
  --output-epitopes design/native.tsv --peptide-max-constructs 1 \
  --mrna-poly-a-length 73 --mrna-no-optimize-linkers
vaxrank --external-input design/native.tsv --output-dir replay
```

A native file saved with construct outputs retains actual products, assembly
settings, source mappings and audits. Unchanged replay reuses those products
without prediction, codon optimization or annotation downloads, including
optimized linkers and their provenance.

A successful native run with zero candidates is also replayable. It retains its
input scope and settings, and writes empty product manifests when construct
outputs are requested. It does not acquire predictions or create placeholder
evidence. Empty external tables and legacy prediction-only files do not carry
this dataset contract and are rejected.

Current YAML and explicit CLI options override saved defaults. Changed sources,
policies or assembly settings invalidate retained products and audits. Combined
designs need compatible settings or explicit overrides, and are assembled anew.
Checksums detect altered product payloads. Older exports without saved products
can reconstruct from available evidence but cannot recover exact historical
products or omitted settings.

`--max-sources` (older spelling `--max-mutations-in-report`) keeps only
the top N ranked sources before assembly, so it changes the constructs, not
only the report; evidence for the other sources stays in the native file. Move sibling reference bundles with the table
as described in [Moving native mutation datasets](native-references.md).

## Saved scoring policies

Native reload restores saved epitope policies unless explicitly overridden.
Combining different policies requires one explicit policy. Source-local model
preferences survive export, as do all observations after duplicate selection.

Table-only candidates need a `VaccineAntigen` for construction: sequence,
targetable mask and admission evidence. Supply `vaxrank_antigen_json` with a
matching `peptide_offset`, or inspect `run.dataset.antigens` (or
`AntigenDataset.from_epitope_dataset(run.dataset)`) in Python. Missing or
held-out evidence appears in `Construction limitation`.

Add named prediction features without replacing originals:

```sh
vaxrank --external-input candidates.tsv \
  --external-policy augment --external-prediction-prefix comparison \
  --mhc-predictor mhcflurry --mhc-alleles 'HLA-A*02:01,HLA-B*07:02' \
  --config-value 'epitopes.score_expr=comparison__mhcflurry__pMHC_affinity__score' \
  --output-epitopes comparison.tsv --output-csv ranked.csv
```

The prefix must be unique. Features affect ranking only when the DSL selects
them; omit the config override to retain the current formula. Model, version,
units and invocation metadata survive export. Additive inference scores existing
peptide/allele candidates; it creates neither new windows nor allele assignments
for allele-free Exacto observations.

Fresh and additive inference retain distinct occurrence flanks and comparator
contexts. `--external-peptide-only` explicitly discards flanks for inference.
When a native candidate has a source window, Vaxrank derives current inference
flanks from that exact sequence and local peptide offset. Its saved
`n_flank`/`c_flank` fields remain historical prediction metadata: replay never
rewrites them, and a sliced source window is interpreted at its rebased offset.
Without a source window, `None` still means unknown context and `""` a known
sequence terminus.
`--prediction-cache predictions.tsv` accepts contextual Topiary output with one
configured fallback model. The same cache policy applies to direct variants,
native antigen and CTA proteins, and fresh/additive external occurrences. Each
stage first validates its patient genotype and source scope, then queries exact
peptide, endpoint, genotype and flanking context. A reusable cache may contain
other genotypes; those rows never expand the current patient repertoire.
Distinct contexts stay distinct, and unknown flanks do not stand in for known
sequence termini. Missing coverage invokes the configured model, and Topiary
requires matching model/version/endpoint evidence before adding its results.
Cached measurements and input source identities remain unchanged. The explicit
`--external-peptide-only` mode instead queries without flanks; it does not reuse
context-dependent measurements as peptide-only results.

Original-only native replay needs neither a model nor a cache. Optional
processing annotation requires `--processing-aware-annotation`.

## Native Exacto inputs

Exacto peptide-variant, primary-structure and translation tables, including gzip,
use Topiary's native reader:

```yaml
schema: vaxrank.input_manifest.v1
patient_id: patient-001
reference_assembly: GRCh38
mhc_alleles: [HLA-A*02:01, HLA-B*07:02]
inputs:
  - format: exacto
    path: peptide-variants.tsv
    sample_id: tumor-rna
    library_id: tumor-long-reads
    exacto:
      primary_structures: primary-structures.tsv
      transcript_read_support: transcript-read-support.tsv
      read_set_id: tumor-bam-read-names
      tag: exacto-run-001
  - format: pvacseq
    path: pvacseq.tsv
```

Companion paths are relative to the manifest. Optional `schema` selects the
native schema; extra fields remain in metadata. Read-support companions require
library and read-set identities. Counts remain transcript-level evidence with
exact read membership, not variant support or TPM.

Without primary structures, context and geometry remain unknown. Full ORFs and
partial translations stay distinct. Exacto supplies no tumor-specificity
admission, reference comparator or pMHC prediction; construction needs those in
enriched evidence. ORF-only records can be exported without candidate peptides.

Inspect event, ORF, occurrence and RNA relationships through
`dataset.evidence_views()`. Shared sequence alone does not merge ORFs or transfer
another source's prediction, admission or support. Legacy report IDs remain in
`vaxrank_prediction_id` when additive inference normalizes evidence.

## Evidence model

See [Evidence and provenance](unified_evidence.md) for the data model.
Run `vaxrank config` for current configuration defaults.

## Coverage in design reports

HTML, PDF and text reports lead with input coverage, then emitted products,
ranking, source outcomes, optional candidate details, and methods/provenance.
The source ledger retains held-out antigens, records without retained predictions,
producer-unresolved ORF models, and sources that did not reach the ranked list.
LENS source-policy exclusions and unparseable external sources appear explicitly.
CTA expression decisions retain their measurement level, units, sample and assay.
Reasons can overlap; they must not be added as disjoint losses.

The family table counts recorded source identities, deduplicated by the shared
ranker's identity rules. These are not counts of independent events, reference
models, RNA reconstructions or unique vaccine products. The producer table and
actual product section report those different units separately. A family with
no supplied evidence recorded has not thereby been screened and excluded.
Retained epitope records do not establish complete prediction coverage.

New direct VCF/BAM runs retain parsed variant counts and per-variant outcomes
in the native source-evidence catalog, before shared ranking and product
assembly. Replay preserves those original observations. Different observations
of the same input remain separate histories; do not sum them. Historical files
without this metadata show unknown original denominators. The report does not
reconstruct upstream VCF counts from surviving antigens.

Original receipts and current replay-container declarations are displayed
separately. Neither later manifests nor unknown scope fields overwrite the
original sample, library, timepoint or reference record. All of this uses the
existing native dataset; no additional evidence sidecar is required.

## Inspect a saved design without copying its prediction table

Use `--no-output-epitopes` to keep the report/product bundle while disabling its
default native evidence export:

```sh
vaxrank replay saved/candidate_predictions.parquet \
  --output-dir review --no-output-epitopes \
  --output-html-report review/report.html
```

This writes the usual product files, text/PDF reports and ranked CSV, plus the
requested HTML report. It does not rewrite `candidate_predictions.parquet`.
Original native inputs and their reference bundles remain the evidence source;
keep them together. Effective policy, saved product mappings and replay checks
remain active. Changing design controls can still request a new assembly;
this flag only controls the native output file. It cannot be combined with an
explicit `--output-epitopes PATH`. Without it, the default output bundle is
unchanged.

The Python report API can also render existing products directly: pass the
retained product objects to `TemplateDataCreator(products=...)` and then call
`make_html_report`, `make_pdf_report` or `make_ascii_report`. Report rendering
itself does not export native evidence.

## Reading event kind and coding context

An additional variant ORF can describe a mutation in an annotated CDS or in a
noncanonical ORF. Reports keep these dimensions separate: for example,
`mutation / noncanonical dORF`. The Isovar producer's reference kind, ORF type,
ORF ID, catalog, reference identity and source transcript travel with the
candidate and its product source mappings. Catalog context does not establish
translation or tumor specificity in this sample.

Candidate CSV/XLSX exports retain `source_kind` and add `coding_context` plus
the structured `coding_references` JSON column. A shared product can have
multiple coding contexts; neither the first display name nor a shared peptide
sequence erases the other origins. Historical exports recover context only
from an unambiguous linked reference model; otherwise the report says
`coding context not recorded`. Rendering historical products does not rewrite
their saved names, sequences or manifests.

## Assay observations by visit

Use `--longitudinal-observations PATH` for each JSON, TSV, or CSV file from the same patient.
JSON accepts a list of rows or an object with an `observations` list. For example, these rows
record cancer cell fraction (CCF) and alternate reads from two visits to the same lesion.

```json
[
  {"patient_id":"P1","target_id":"variant-A","target_resolution":"allele","assay":"bulk_dna","measurement_type":"dna_ccf","unit":"fraction","region_id":"left","timepoint":"baseline","timepoint_order":1,"value":0.4},
  {"patient_id":"P1","target_id":"variant-A","target_resolution":"allele","assay":"bulk_dna","measurement_type":"dna_ccf","unit":"fraction","region_id":"left","timepoint":"relapse","timepoint_order":2,"numerator":3,"denominator":27,"presence_only_ccf_unknown":true}
]
```

Use the same target identifier as the input candidate, transcript, gene, or exact sequence,
as appropriate for the stated resolution. Specify a numeric `timepoint_order` for each
named visit when the labels do not encode their chronological order. Include `specimen_id`,
`aliquot_id`, `sorted_fraction`, `library_id`, `pipeline_group`, and `source_receipt` when
available. Repeated measurements from one library retain their provenance. Each known
region counts once per visit for each measurement.

A below-threshold call requires a value and either `adequately_powered: true` or a measured
`coverage_or_power` at or above the assay's `minimum_power`. Use `threshold` for the detection
cutoff in the units of the value. Supply `ci_lower`, `ci_upper`, and `uncertainty_notes` for
reported uncertainty. The native prediction archive preserves the raw rows and their
assessments for report replay.

A negative measurement applies to the sampled site. For example, a positive baseline biopsy
of the liver followed by an adequately powered negative lung biopsy leaves the liver finding
unresolved. The report names both sites. The clonality gate leaves the patient's current
fraction unknown in this case. A site-matched negative requires reassessment of the previously
positive sites with the same measurement. Older archives retain their sampled-site results.
When their regional totals cannot support the original loss call, replay keeps that original
call in provenance and marks current clonality unassessed.
