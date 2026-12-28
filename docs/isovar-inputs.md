# Isovar ORFs as Vaxrank inputs

Vaxrank 3.47 adds `--input-isovar` and `format: isovar` manifest entries. They
accept saved Isovar evidence or invoke a released Isovar reconstruction API,
then use the same Topiary prediction, selection, peptide/mRNA design, reports,
and native replay as [other antigen inputs](antigen-inputs.md).

Requires Isovar **2.20.0+**, Varcode **15.8.0+**, Topiary **6.17.0+**, ORFdata **0.72.0+**, and their compatible dependencies.
All six Isovar target families and unified `isovar.RNACandidateSet` payloads
flow through `isovar.candidates_from_result` and `topiary.fragments_from_isovar`
into `vaxrank.antigens_from_isovar`.
Unknown payloads and contradictory sequences, coordinates or declarations fail.
The existing `--vcf`/`--bam` workflow remains available (and automatically
routes structural variants from `--vcf` and bundled ncORFs through Isovar).

For human annotation, `--genome 115` selects [Ensembl release 115](https://sep2025.archive.ensembl.org/index.html)
on GRCh38. Use an assembly-qualified pin such as `--genome GRCm38:102` for mouse.
The human pin `--genome GRCh38:93` selects release 93. If `--ensembl-release`
is also supplied, it must agree with that pin; conflicting values fail before
inputs are read. Use an unpinned assembly, such as `--genome GRCh38`, when
selecting the annotation release with `--ensembl-release`. This rule is shared
by direct variant inputs and imported reports.
For mRNA linker optimization, select `--mrna-junction-predictor` explicitly,
as with other native sequence inputs; the candidate predictor alone does not
request new junction predictions.

[Patient-background comparisons](patient-background-comparisons.md) are an
explicit alternative to annotation-reference comparators for direct RNA and
saved protein-hypothesis inputs. They retain the exact somatic reversion policy,
germline background, nucleotide/transcript alternatives and phase uncertainty.

## Multiple RNA alignments

For technical libraries from the same sample, repeat `--bam` with
`--rna-combine-alignment-files`. Isovar checks reference compatibility and
keeps read names distinct across libraries. Supply a sample identity with
`--pooled-sample-id` or `--rna-sample-id`. Repeated alignments without an
explicit grouping policy fail before prediction.

```sh
vaxrank --vcf somatic.vcf --bam long.bam --bam short.cram \
  --cram-reference genome.fa --rna-combine-alignment-files --pooled-sample-id tumor \
  --mhc-predictor netmhcpan --mhc-alleles 'HLA-A*02:01' --output-dir results
```

Use `--rna-multiple-samples` for separate samples with the same variant
inputs and genotype. Each file gets its own ranking under
`--output-dir/SAMPLE_ID/`. Isovar derives IDs from filenames. For explicit
IDs or multiple libraries per sample, replace the BAM and grouping flags
with `--sample-manifest samples.tsv`. Isovar accepts JSON, CSV or TSV and
resolves relative paths from the manifest's directory.

```text
sample_id	library_id	path
early	short	early.bam
early	long	early.cram
late	short	late.bam
```

With separate samples, use `--mhc-allele-status 'status/{sample_id}.json'`
for stock-specific evidence. A fixed path applies to all samples. Each
explicit output file, policy directory or log path must contain
`{sample_id}`, for example `--output-csv 'ranked-{sample_id}.csv'`.
Default log files are named `python.SAMPLE_ID.log`.

### Matched-normal RNA controls

For direct variant inputs, add `--normal-bam normal.bam` alongside the tumor
`--bam`. An indexed normal CRAM can use its own `--normal-cram-reference genome.fa`.
Each biological sample takes one normal, including a sample with multiple
tumor libraries. For the manifest above use
`--normal-bam 'controls/{sample_id}.bam'` to pair `early` with `controls/early.bam`
and `late` with `controls/late.bam`. Vaxrank checks both paths before processing.
Paths are relative to the working directory. The optional FASTA can use the
same placeholder or one shared path.

Inspect `--output-isovar-csv` or the saved direct-source variant properties
for `normal_rna_source`, `normal_rna_status`, `num_normal_alt_reads`,
`num_normal_ref_reads` and `num_normal_other_reads`. Normal observations leave
tumor support, phasing and ranking unchanged. A zero alternate count without
coverage is uninformative. Unresolved contigs and unsupported events such as
structural variants have unavailable counts. Normal RNA evidence alone cannot
establish somatic or germline origin. Use `--germline-vcf` for normal DNA calls.

## Supported sources

| Family | Producer / accepted result | Candidate interpretation |
| --- | --- | --- |
| `variant_orfs` | `reconstruct_variant_orfs`; `isovar.variant_rna_orfs.v2` | Every supplied ordinary CDS/ncORF model and RNA alternative. Kind `mutation`; targetable amino-acid change comes from `mutation_interval`. |
| `sv` | `reconstruct_sv_rna`, `isovar.sv_rna_candidates.v5` or a completed `isovar.sv_rna_audit_event.v1` | Annotated-frame translations and exploratory ATG ORFs stay separate. Kind `SV` targets observed altered junction boundaries. |
| `fusion` | `reconstruct_fusion`; `isovar.fusion_rna.v3` | All fusion coding hypotheses, with split-codon/junction masks. Kind `fusion`. |
| `viral` | `reconstruct_viral_sequences`; `isovar.viral_sequences.v1` | Observed, reference-anchored coding predictions. Kind `viral`; source species and protein IDs remain separate from the host reference. |
| `isoforms` | `reconstruct_antigen_isoforms`; `isovar.antigen_isoforms.v1` | All annotated competitors and observed alternatives. Kind `isoform`; a reference model with unobserved coding bases cannot be admitted. |
| `protein_hypotheses` | `export_protein_hypotheses`; `isovar.protein_hypotheses.v2` | All ordinary variant protein hypotheses, translations, filter outcomes, phasing and support evidence. Kind `mutation`. Live export accepts typed `IsovarResult` objects in Python; the CLI replays an exported result. |

Native variant-ORF v2 candidates record their effective `translation_table`
separately from the source model's possibly undeclared code. Vaxrank uses
Isovar's public `variant_orf_translation_table` reader for validation and frame
grouping, retains `translation_table_source`, and preserves the original model
record. A missing v2 code or a conflict with its explicit source declaration
is rejected. Legacy `isovar.variant_rna_orfs.v1` and `isovar.sv_rna_orfs.v4`
exports were retired in Isovar 2.0.0 and are rejected.

Code selection does not establish read origin. A nuclear NuMT-like carrier
uses its nuclear context; mitochondrial sequence similarity alone does not
select table 2 or exclude ambiguous nuclear/mitochondrial placement.

No adapter picks the longest ORF or highest-ranked Isovar protein in advance.
Synonymous ncORF results and stop-only changes without a targetable residue or
internal junction stay in the evidence with an explicit held-out reason. An
internal zero-width deletion boundary requires residues on both sides.

SV targeting is currently **junction-spanning**. It does not label an entire
host ORF, inserted segment or downstream tail as tumor-specific merely because
a path crosses an SV. Isovar's supplied-reference peptide comparisons remain
available in the source evidence, separately from Vaxrank's host-self assessment.

### Observed RNA paths and modeled products

Pass a completed Isovar SV audit event JSON or JSON.gz to `--input-isovar`
or use it as the envelope's `result`. Vaxrank checks the event, sample,
assembly, source and path identities across the reconstruction, assessment
and reconciliation. Incomplete events without a reconstruction cannot supply
candidates. The archive retains the full input for offline replay.

For a new comparison, use Isovar on the saved assessment. Here `products`
contains Varcode predictions or paired outcomes and `normals` contains
normal transcripts or realized products. Retain the original audit separately
if you need its original hypothesis panel.

```python
from isovar import reconcile_sv_rna_hypotheses
from vaxrank import antigens_from_isovar

comparison = reconcile_sv_rna_hypotheses(
    audit["assessment"], products=products, normals=normals,
    peptide_lengths=(8, 9, 10, 11),
)
antigens = antigens_from_isovar(dict(audit, reconciliation=comparison))
antigens.save("review.json")
```

Use `--report-candidate-details` to review each model's RNA placement.
Vaxrank shows peptide differences only for a matching path, coding start
and protein sequence. A matching normal can explain an apparent difference.
An incomplete panel limits the comparison, and a missing panel leaves it
unassessed. A compatible RNA path alone establishes neither translation nor
the cause of the junction.

Isovar counts distinct fragments covering the proposed start codon,
11- and 203-base contexts, start through stop and start through each junction.
Each count requires continuous exact support on one read end. A clipped
context is unassessed. A complete context with no exact match has count
zero. Vaxrank saves these measurements without reopening alignments.

## Saved result input

Use a JSON envelope to supply patient scope and independent admission evidence:

```json
{
  "schema": "vaxrank.isovar_input.v1",
  "scope": {
    "patient_id": "patient-1",
    "sample_id": "tumor-1",
    "reference_assembly": "GRCh38",
    "annotation": "ensembl:110",
    "mhc_alleles": ["HLA-A*02:01"]
  },
  "result": "isovar-result.json.gz",
  "options": {
    "admission": {
      "allow_partial": false,
      "allow_ambiguous": false,
      "min_fragments": 2
    }
  }
}
```

```bash
vaxrank --input-isovar source.json --ensembl-release 110 \
  --mhc-predictor random --no-processing-aware-annotation \
  --output-dir review --output-antigens review/antigens.json
```

`random` is a software smoke-test predictor. Choose a configured scientific
predictor for an analysis. This example supplies no tumor-specificity evidence,
so its candidates remain held out. RNA assembly alone does not admit a target.

`result` may be an inline object or a relative JSON/JSON.gz path. A raw producer
file is also accepted directly; declare the patient/reference/genotype in an
input manifest. All relative paths resolve beside the file declaring them.
A manifest can combine Isovar, saved predictions and other native antigens:

```yaml
schema: vaxrank.input_manifest.v1
patient_id: patient-1
reference_assembly: GRCh38
annotation: ensembl:110
mhc_alleles: [HLA-A*02:01]
inputs:
  - format: isovar
    path: source.json
    isovar:
      admission:
        allow_partial: true
  - format: epitopes
    path: earlier-predictions.tsv
```

Declare each source's sample/library correctly. Do not load a result alongside
its own native prediction export: that duplicates candidate identities.

## Admission and uncertainty

`IsovarAdmission` is shared by Python, source files, YAML and CLI overrides:

| Control | Default | Meaning |
| --- | --- | --- |
| `allow_partial` | `true` | Permit a supported local coding window. Missing termini remain missing; set false to require completeness. |
| `allow_ambiguous` | `false` | Permit unresolved frames within a model or exploratory SV frames. Distinct supplied ORF models remain separate without this opt-in. |
| `min_fragments` | `2` | Minimum producer-scoped RNA fragments; positive integer. Does not mean molecules, TPM, independent libraries, or protein expression. |

Somatic mutation, SV and fusion inputs can declare `"somatic": true` in the
envelope. This records called-event provenance without a handwritten attestation.
Other sources still require an independent admission assertion.
They do not bypass absent targetable content, unobserved isoform coding bases,
unavailable support, failed producer filters, or the minimum support gate.
Relaxing partialness does not relax frame ambiguity.
For variant ORFs, frames are compared within each RNA candidate and reference model using the
resolved carrier transcript's strand, the focal allele's codon phase (0, 1 or 2 in
transcript orientation), and the translation table. Trimming a noncoding
prefix cannot change this comparison. Candidate evidence records
`reference_strand` and `variant_codon_phase` so the decision can be inspected.
ORFdata 0.42.1 exports `resolved_transcript.strand` for every ORF kind, including
annotated CDSs and `TranscriptORF.at` placements. This carrier field is authoritative,
including an explicit `null` for unknown orientation. Historical snapshots without
the field retain their original source-model strand fallback.
For unknown orientation (`reference_strand: null`), phase comparisons can establish a shared frame only within the same
identified transcript and reference. Distinct reference models are retained as
separate coding interpretations; their coexistence is not an unresolved frame.

The envelope accepts the existing `TumorSpecificityAttestation` record as
`tumor_specificity`, applying to every candidate in that source, or a
`candidate_attestations` object keyed by exact candidate ID. Prefer the latter
when a review supports only particular products. An attestation carries its
status, evidence kind/source/version, rationale, patient scope and evidence
records. A held-out or missing attestation never becomes admitted automatically.
Use a source-wide assertion only when its evidence covers **every** candidate.
The original requested assertion survives even when a reconstruction gate holds
that candidate out.

For viral/isoform inputs, an admitted source assertion makes the observed coding
region targetable. It does not add host-gene exclusions to the self reference.
The same exact-self checks and downstream Topiary DSL policies still apply.
An overlapping viral CDS is not automatically proof of the sample's translated
product. Reference annotation, RNA coverage, initiation and protein translation
are distinct claims.

Alternative Isovar candidate IDs do not imply distinct vaccine products.
Identical emitted sequences share a design slot, with all contributing source
mappings retained; related but different windows remain alternatives from the
same recorded event. See [distinct sequences and source mappings](vaccine-designs.md#distinct-sequences-and-source-mappings).

Support retains its original units and scope:

- Variant ORFs: assembled RNA fragments; coding tiling and single-read spans are
  retained separately. Tiling does not establish end-to-end phase.
- Annotated SV products: the minimum direct fragment count across their altered
  junctions; this is not a whole-protein spanning-read count.
- Exploratory SV products: full-interval, junction-linked witnesses for the
  particular occurrence from the native `isovar.sv_rna_candidates.v5`
  observation ledger.
- Viral/isoform products: sequence-supporting fragments, with coding-base
  coverage and whole-CDS segments retained separately.
- Ordinary protein exports: raw assembly support. Optional fractional catalog
  support and abundance estimates are retained without replacing raw counts.

Each SV occurrence carries its own measured support separately from the
candidate union. Vaxrank validates its scope, identities and counts and uses
only that placement's fragments. A measured empty set is zero. Overlapping sets
are not independent evidence, and an unsupported alternative cannot borrow the
union. Explicit inconsistent fields fail instead of falling back.
All ambiguity, partial-sequence and tumor-specificity gates still apply.
Admission opt-ins do not bypass evidence validation: contradictory source scopes
or measured counts are input errors even when ambiguous products are allowed.

### Reading initiation estimates

Small variants can have two recorded comparisons. **Varcode DNA initiation**
compares the mutant and reference sequences for the identified ORF model.
**Isovar RNA initiation** compares the observed RNA with the same RNA after
restoring only the focal allele. Other observed edits remain in both RNA
sequences, so the two baselines can differ.

The change is the alternate estimate minus its own baseline. Zero means the
estimates agree. If either estimate is missing, the change is unavailable.
The **Source outcomes** section retains DNA predictions even for a lost start
with no RNA candidate. Candidate details show the paired RNA contexts and
bounds when recorded. Replay never reconstructs a missing comparison.

For exploratory SV open reading frames, **Predicted initiation efficiency**
describes the start on one RNA path. The [Noderer et al. model](https://doi.org/10.15252/msb.20145136)
reports relative reporter units with 95% bounds. Values can exceed 100.
The prediction alone cannot establish translation in the patient and has no
effect on Vaxrank admission or ranking.

Use `--report-candidate-details` to see the RNA path ID and zero-based
occurrence index beside each prediction. The ranked CSV and Excel reports
include the estimate in `biological_evidence`. Replay uses the saved model,
sequence context, estimate and bounds. An explicit null appears as
“Unavailable for this start”. Older records without the field omit the row.

### Competing translation starts

For a completed SV audit, `--input-isovar` assesses each observed RNA path
once. For DNA, `antigens_from_variant` uses the paired products selected by
[Topiary](https://github.com/openvax/topiary) for each transcript and ORF
outcome. The candidate report keeps three conclusions separate.

- **Leading start** identifies the best-supported site when the model can
  choose one. An unresolved choice retains the alternatives.
- **Frame-preserving start** identifies a site that retains the reference
  reading frame. It can differ from the leading start.
- **Predicted canonical output** describes the direction of change relative
  to a paired baseline. An RNA path alone supplies no such baseline.

Offsets count from zero on each oriented sequence. A reported site rank
applies to the whole path. Only a matching coding offset receives that rank.
Read counts describe coverage and do not select a start. Missing or truncated
searches leave start support unavailable.

The archive retains selection reasons, model disagreements and scores for
the selected sites and alternatives. To include the optional
[TITER](https://pmc.ncbi.nlm.nih.gov/articles/PMC5870772/) model, install
`orfdata[titer]` and supply verified local weights through ORFdata.

```python
from orfdata.models import titer_site_scorer
from vaxrank import antigens_from_isovar, antigens_from_variant

scorers = (titer_site_scorer(weights_dir=weights_dir, download=False),)
dna = antigens_from_variant(variant, germline=germline, extra_scorers=scorers)
rna = antigens_from_isovar(audit, extra_scorers=scorers)
```

Replaying saved antigens or native epitope tables requires no weights or
alignment files. Historical records without an assessment omit this section.
Initiation assessments do not alter the selected proteins, construct
admission or vaccine ranking.

## Reconstruction requests and controls

Replace `result` with exactly one `reconstruct` object:

```json
{
  "schema": "vaxrank.isovar_input.v1",
  "reconstruct": {
    "family": "variant_orfs",
    "inputs": {
      "bam": "tumor.bam",
      "sample_id": "tumor-1",
      "source": "RNA-library-1",
      "variant": {"contig": "1", "start": 12345, "ref": "C", "alt": "T"},
      "reference_orfs": [
        {"transcript_id": "TRANSCRIPT_ID", "catalog": "orfs.json.gz", "expected_sha256": "CATALOG_SHA256"}
      ]
    }
  },
  "options": {
    "reads": {"min_mapping_quality": 10},
    "protein": {"min_variant_sequence_coverage": 2, "protein_sequence_preference": "balanced"},
    "admission": {"allow_partial": true}
  }
}
```

This is a contract template: replace the locus/transcript/catalog placeholders
and add the same patient scope used above. Reference ORFs are validated against
the selected annotation. Catalogue discovery/downloads are not implicit.
Supply all competing models you intend to assess; an empty model list retains
an unresolved result instead of guessing a frame.

`inputs` may be an inline object or an existing JSON/JSON.gz file. Python accepts
the corresponding typed objects. CLI alignment requests use Isovar's indexed
BAM/CRAM opener; provide `num_rna_decompression_threads` in `inputs` to control
reading, and optional `cram_reference` (or `reference_filename`) when decoding
CRAM inputs whose header `UR:` or `REF_PATH`/`REF_CACHE` cannot be used. Python
callers can also supply already-opened alignment objects. Scratch/reference
cache directories belong in `inputs`, not in reconstruction controls.

| Family | CLI `inputs` contract |
| --- | --- |
| `variant_orfs` | `bam`, `sample_id`, `source`, `variant`, `reference_orfs`. Each reference entry names `transcript_id` plus either `catalog`/`expected_sha256`, `annotated: true`, or the source-defined `TranscriptORF.at` arguments (`start`, `orf_id`, `source`, optional expected `protein`, `translation_table`, etc.). The host annotation is required. |
| `sv` | `bam`, `source`, `event`. `event` is an inline object or relative file following Isovar's `sv_rna_input_from_dict` contract: event/sample/reference identity, oriented donor/acceptor, regions, references and event provenance. |
| `fusion` | Isovar's existing `fusion_from_dict` input (`fusion`, `references`, `reads`, optional `reference_names`). No new BAM assembly is implied. |
| `viral` | `bam`, `genome_fasta`, `sample_id`, `source`, optional `contigs`, `reference_cache`, `scratch_dir`. The FASTA must match the alignment reference; it never fills missing RNA. For a custom reference set `reconstruction.reference_profile: null` and explicit contigs. |
| `isoforms` | `bam`, `sample_id`, `source`, `targets`, optional `reference_identity`, `scratch_dir`. Targets are serialized `IsoformTarget` records with `FusionReference` objects; include annotated competitors. `isoform_targets_from_genome` can prepare these in Python. |

`options` has four sections. `admission` is the typed policy above;
`reconstruction` uses the selected public producer's optional JSON-valued
controls with their **actual installed defaults**. `reads` configures
`ReadCollector` for `variant_orfs`, `sv`, `viral` and `isoforms`; `protein` configures
`ProteinSequenceCreator` for `variant_orfs`. Required data objects cannot be
passed as controls. Unknown/inapplicable names and incompatible types fail.
Saved results reject reconstruction/read/protein controls rather than pretending
to rerun with them.

Common controls are listed below; see the corresponding Isovar public function's
docstring for its full definition. Vaxrank retains the resolved values and
producer package versions in every live result's evidence.

Viral and targeted-isoform reconstruction inherit
`ReadCollector.for_rna_paths()` defaults from Isovar: MAPQ-zero and secondary
alignments, and reads without base qualities, remain eligible; duplicate-marked
reads and soft-clipped bases are excluded. Override these through `options.reads`
to apply the same policy to discovery and complete-input support. The resolved
policy is recorded even when no override is supplied. A Python `read_collector`
object is not accepted in `inputs`; for callbacks or custom read-end profiles,
run Isovar directly and replay the resulting evidence.

| Section / producer | Useful controls |
| --- | --- |
| `reads` / `ReadCollector` | `min_mapping_quality`, `use_secondary_alignments`, `use_duplicate_reads`, `soft_clips`, `use_reads_without_base_qualities`, `merge_overlapping_fragments`, `infer_read_ends`, `trim_adapters`, `trim_poly_a`, `read_end_profile` (`null` or `"auto"`) |
| `protein` / `ProteinSequenceCreator` | `protein_sequence_length`, `protein_context_peptide_length`, `protein_sequence_preference`, `min_variant_sequence_coverage`, `min_protein_sequence_support_fraction`, `min_transcript_prefix_length`, `max_transcript_mismatches`, `count_mismatches_after_variant`, `variant_sequence_assembly`, `min_assembly_overlap_size` |
| `reconstruction` / SV | `min_anchor_bases`, `min_overlap`, `min_alternative_fragments`, `min_alternative_fraction`, `min_local_variant_fraction`, `max_records`, `max_queries`, `max_paths`, `max_extension_segments`, `assemble`, `include_regional_candidates`, `exon_anchored_clips`, `breakpoint_window`, `max_breakpoint_shift`, `annotated_junction_tolerance`, `min_orf_amino_acids`, `max_orf_candidates`, `dense_support`, `max_evidence_groups`, `inclusion_min_*`, `inclusion_mapq_255_is_unique`, `peptide_lengths` |
| `reconstruction` / fusion | `min_fragments`, `peptide_lengths` |
| `reconstruction` / viral | `reference_profile`, `max_discovery_reads`, `max_paths`, `min_overlap` |
| `reconstruction` / isoforms | `max_discovery_reads`, `max_paths`, `min_overlap` |
| `reconstruction` / protein export (Python) | `partial_read_support`, `support_max_edits`, `support_min_overlap` |

`variant_orfs` keeps every supplied reference model; a nonzero
`max_protein_sequences_per_variant` is rejected. Source-supported genetic codes
are validated where the producer supplies them. Fusion/SV/targeted-isoform
contracts currently use table 1. Python callbacks, custom `ReadEndProfile` or
`ClipReference` objects and external Salmon execution are not serialized into a
source request (use `read_end_profile: "auto"` for bounded held-out adapter
inference). Call the owning Isovar API directly for custom objects, then adapt
its result. Existing `add_isoform_abundances` results retain their quantification
and provenance.

Source-specific YAML and CLI overrides use the same names:

```yaml
isovar:
  sources:
    variant_orfs:
      admission:
        allow_partial: true
        allow_ambiguous: false
      protein:
        protein_sequence_preference: support
    sv:
      reconstruction:
        max_paths: 128
```

```bash
vaxrank --input-isovar source.json --config analysis.yaml \
  --set isovar.sources.variant_orfs.admission.min_fragments=3 \
  --ensembl-release 110 --mhc-predictor random --output-dir review
```

`--set` aliases the existing `--config-value`. Effective precedence, from low
to high, is producer/policy defaults, source-file options, family options in
YAML with CLI overrides applied, then per-entry manifest options. This allows a
specific manifest entry to declare an intentional exception to a family policy.
The resolved policy is always retained. Family options apply only to inputs of
that family; ordinary VCF/BAM RNA-context controls remain under their existing
`isovar` keys.

## Python and replay

To review a DNA prediction with additional reading frames, pass bound
ORFdata models to `antigens_from_variant`. Topiary retains the transcript
and separate phase outcomes. Varcode orders candidate exon boundaries
nearest first on each side in transcript orientation. The recorded baseline
and mutant products remain paired even when two outcomes encode the same
protein. These predictions start held out of construct design.

```python
from vaxrank import antigens_from_variant

models = antigens_from_variant(
    variant, extra_orfs=[record.bind(transcript)], germline=germline,
    scope=patient_scope, species="human",
)
models.save("models.json")
```

Load `models.json` with `--input-antigens`. For RNA-supported candidates
use the Isovar adapter directly.

```python
from vaxrank import (
    IsovarAdmission, IsovarSourceOptions,
    antigens_from_isovar, reconstruct_isovar_antigens,
)

# Existing producer result; no annotation or reconstruction is performed.
antigens = antigens_from_isovar(
    result, scope=patient_scope,
    candidate_attestations=reviewed_candidates,
    options=IsovarSourceOptions(admission=IsovarAdmission(allow_partial=True)),
)
antigens.save("antigens.json")

# Typed reference models/read evidence; Isovar owns reconstruction.
antigens = reconstruct_isovar_antigens(
    "variant_orfs",
    inputs=dict(variant=variant, read_evidence=read_evidence,
                reference_orfs=reference_orfs, sample_id="tumor-1", source="RNA-1"),
    options={"protein": {"protein_sequence_preference": "support"}},
    scope=patient_scope, candidate_attestations=reviewed_candidates,
)
predictions = antigens.predict(topiary_predictor, genome=host_genome)
```

Use `load_isovar_input(path, genome=...)` to load the exact CLI source contract
from Python. Predicting new sequences requires the same host annotation or
frozen `HostReference` and MHC repertoire as other antigen inputs.

`AntigenDataset.source_evidence` stores each complete producer result once,
keyed by its content identity, plus admission decisions and live reconstruction
settings/versions. Antigen metadata links to that identity and candidate/model/
path/translation identifiers. Native prediction exports retain this evidence,
including unmeasured proteins, reference-only models and inputs with no proteins.
RNA witnesses, reference comparisons, producer limitations, genetic codes and
phase/abundance evidence are not replaced by summary counts.

`--output-antigens` exports the resolved catalog and source evidence;
`--output-epitopes` retains predictions and design state for offline replay.
Reports and run summaries include Isovar source outcomes and held-out reasons.
Replaying native predictions needs neither the original BAM nor Isovar reference
catalogues. Re-predicting an antigen export still needs a compatible host-self
reference. A no-protein result produces an empty candidate catalog with evidence,
not a fabricated negative-expression or viral-absence claim.

## Evidence interpretation and validation

RNA-backed coding predictions do not establish translation or tumor specificity.
This separation is consistent with studies distinguishing noncanonical ORF
prediction from translation/functional evidence ([Prensner et al., 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8195866/)).
Genetic-code validation follows the producer's declared translation table and
[NCBI's CDS genetic-code conventions](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi).

Offline regression fixtures pin Isovar 1.61.0 outputs, including the complete
COLO829 DYNLL2 result with 300 alternatives, synthetic ncORFs, SV paths, viral
coding and competing isoforms. The viral fixture is synthetic RNA from a public
reference; it is **not** the original SiHa sample. A bounded real SiHa fixture
remains tracked in [Isovar #531](https://github.com/openvax/isovar/issues/531) and
[Vaxrank #656](https://github.com/openvax/vaxrank/issues/656).
