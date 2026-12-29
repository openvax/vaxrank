# Sid construct audit

Vaxrank 3.166.0 · December 29, 2026

This audit covers the independently documented [DYNC1H1 p.Val314Ile pilot](https://osteosarc.com/variant/DYNC1H1-chr14-101980529/)
([openvax/vaxrank#423](https://github.com/openvax/vaxrank/issues/423)).
It separates four distinct questions: native-sequence reconstruction from
original RNA reads, documented construct edits and chemistry, processing-model
evidence (target-disrupting internal cuts vs boundary processing), and
non-target non-CTA self-ligand screening. It cannot establish how a vaccine was
historically ranked, manufactured, presented, or tolerated.

## Run the audit

From the Vaxrank checkout with development dependencies installed, run

```bash
./test.sh -k 'osteosarc_construct or test_testdata_sid'
```

The same comparison logic is exposed for arbitrary constructs via the library
API (`target_ligand_cleavage_overlays`, `non_target_self_findings`,
`build_construct_comparison_report`, `write_construct_comparison_report`) and
the CLI:

```bash
vaxrank audit constructs.json \
  --output-json audit.json --output-html audit.html \
  --comparison-json comparison.json --comparison-html comparison.html \
  --intended-ligand KRFHATISF --cta-catalog-ids cta_gene_ids.json \
  --mhc-cache predictions.tsv --genome 114 --pepsickle --serum-peptidases
```

The first test run retrieves the checksummed [openvax-v3 release](https://github.com/iskandr/osteosarc/releases/tag/openvax-v3)
through Osteosarc. Subsequent runs can use the shared cache offline. The tests
disable network access during reconstruction and prediction replay. They need
neither a licensed NetMHCpan installation nor a Pepsickle worker.

## Four documented sequences

The [published variant page](https://osteosarc.com/variant/DYNC1H1-chr14-101980529/)
identifies two peptide sequences and two mRNA antigen segments. The fixture
[documented.json](tests/data/osteosarc/construct_audit/documented.json)
records their source, the intended ligand, the mutation and the additions
independently of the RNA reconstruction. Coordinates are zero-based and
half-open.

| Record | Scope checked | Intended target `KRFHATISF` span | Key Pepsickle 0.1.3 & conditional CPN observations | Strong non-target non-CTA self flags (`<0.5%` NetMHCpan 4.2c rank) |
| --- | --- | --- | --- | --- |
| `dync1h1-cegat` | Documented 18-aa peptide (`KHGKRFHATISFDTDTGL`) | `[3, 12)` | C-boundary `F\|D` 0.911 (padded); unpadded internal `I\|S` 0.515; CPN `G\|L` (bond 17) `not_matched` (conditional) | None in requested 5-allele Class I scope (not a safety clearance) |
| `dync1h1-jlf-v2-v3` | Documented 24-aa peptide with C-terminal `KK` (`GKRFHATISFDTDTGLKQALETKK`) | `[1, 10)` | C-boundary `F\|D` 0.911 (unpadded); N-side internal bonds context-padded; CPN `K\|K` (bond 23) `matched` (conditional on bare C-terminus) | **`DTGLKQAL`** `@12`: `HLA-B*08:01` EL rank `0.47`, 30 Ensembl 114 `DYNC1H1` transcripts (8 `protein_coding`, 22 `nonsense_mediated_decay`) |
| `dync1h1-mrna-minimal` | Documented 9-aa intended ligand segment (`KRFHATISF`) | `[0, 9)` | N/C boundaries `sequence_endpoint`; all 8 internal bonds context-padded; terminal output sentinel `0`; CPN `unassessed` | None in requested 5-allele Class I scope |
| `dync1h1-mrna-long` | Documented 30-aa mRNA antigen segment (`VLLTLDILKHGKRFHATISFDTDTGLKQAL`) | `[11, 20)` | Unpadded C-boundary `F\|D` 0.911, N-boundary `G\|K` 0.308, internal `K\|R` 0.805 / `F\|H` 0.550 / `I\|S` 0.515; CPN `unassessed` | **`DTGLKQAL`** `@22`: `HLA-B*08:01` EL rank `0.47`, 30 Ensembl 114 `DYNC1H1` transcripts (8 `protein_coding`, 22 `nonsense_mediated_decay`) |

The added lysines have no RNA coordinates. Their reported rationale is
separate from the observed sequence. The assay comparators (`ISFDTDTGL`,
`RFHATISF`) do not define additional constructs. Padded-context Pepsickle
differences are missing-context model artifacts rather than experimentally
established cleavage resistance.

## Explicitly unassessed coverage

- **Remaining Sid cohort:** Only 1 of 44 vaccine variants (`DYNC1H1-chr14-101980529`) is audited here; the remaining 43 variants remain unassessed.
- **Unresolved DYNC1H1 construct details:** JLF V1 exact sequence, complete historical mRNA products (UTRs, signal peptide, MITD, linkers), and final peptide chemical modifications remain unresolved.
- **Models and compartments:** Class II HLA, the clinical `HLA-A*01:11N` null allele (kept separate from the DRAGEN homozygosity discrepancy and never substituted), endolysosomal processing, quantitative extracellular/serum kinetics and half-life, near-self/TCR cross-reactivity, and normal-tissue presentation remain unassessed.
- **RNA corpus outcomes:** All 164 Isovar 1.8.1 RNA products across 44 loci are retained in the inventory (141 audited upstream, 10 `acquisition_failed`, 5 `missing_index`, 8 `no_genomic_coordinates`); missing RNA support is not proof of absent expression.

## Two distinct sources of evidence

**RNA reconstruction.** The [shared recipe](TEST_DATA.md) selects 692
alignment records across nine bulk, short-read single-cell, ONT and PacBio
sources spanning T0 to T3. The tests open each indexed member through
`sid_reads` and compare every SAM field and its multiplicity with the
historical selection. The recipe also checks native numeric tags. The
shared bundle supplies the header and order. The source BAMs and specimen
headers stay out of this repository.

Each source is reconstructed independently against the existing selection
reference. A missing window stays missing. Current Isovar retains reads with
[missing base qualities](https://samtools.github.io/hts-specs/SAMv1.pdf).
The selected PacBio cohort has 20 alternate reads under that policy.
Passing `--require-base-qualities` reproduces the two alternate reads under
the historical policy. Those two reads support reconstruction but fail the
three-read ranking requirement.
Selected records cannot estimate allele frequencies, cell fractions or
independent biological replicates. The [inventory](tests/data/osteosarc/construct_audit/rna.json)
retains the original status of all 164 sources, including the 23 without an
assessment.

**Full-region replay.** The archived model outputs were computed from full
regional inputs for nine native contexts and four documented sequences.
They cannot be recreated from the selected reads. The test joins each
regional checksum to its source and compares all returned prediction values,
lengths, alleles and positions with the current window assessment. The
[clinical typing](https://osteosarc.com/data/) includes a null allele. The
archive has five class I alleles and no class II predictions. The audit keeps
the clinical and [computational](https://osteosarc.com/dragen/hla/) typing
records separate.

The replay checks the original strict percentile-rank filter independently
for binding affinity and presentation. It keeps the transcript and protein
identities of exact reference matches. The intended ligand spans nine
residues, while the mutation occupies one. The terminal model output at a
sequence endpoint cannot stand in for an observed bond. The enzyme observations
are conditional on the recorded terminal chemistry. These tests do not
measure serum kinetics, tissue expression, presentation or clinical safety.

## Archive provenance

The independent record and model sources come from
[the historical Vaxrank audit](https://github.com/openvax/vaxrank/tree/8f2d874425025d1a56af890753ffa548058e0848/tests/data/osteosarc/construct_audit).
The [compact prediction manifest](tests/data/osteosarc/construct_audit/predictions.json)
pins the original generator, input and output hashes, package versions and the
executable. It retains a digest of the complete 24,880-entry model asset index
using compact, key-sorted JSON. The raw index is recoverable at the linked
commit. The shared read recipe cannot derive those model versions or outputs.

The compressed test fixture preserves the observations. Three retired
container types (`SequenceContextAudit`, `SequenceContext` and `ContextLigand`)
are represented as plain mappings. Vaxrank still decodes the typed predictions,
cleavage profiles, constructs and self matches through its native reader.
The tests write and read back current JSON and HTML reports for the four
documented sequences. The historical package versions identify the archived
run, independently of the versions installed for replay.
