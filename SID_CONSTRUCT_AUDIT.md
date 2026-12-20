# Sid construct audit

Vaxrank 3.139.3 · December 19, 2026

This regression covers one documented [DYNC1H1 p.Val314Ile case](https://osteosarc.com/variant/DYNC1H1-chr14-101980529/).
It checks whether selected RNA evidence supports each **native** sequence and
whether Vaxrank can replay the archived observations at the correct positions.
It cannot establish how a vaccine was ranked, manufactured or tolerated.

## Run the audit

From the Vaxrank checkout with development dependencies installed, run

```bash
./test.sh -k 'osteosarc_construct or test_testdata_sid'
```

The first run retrieves the checksummed [openvax-v3 release](https://github.com/iskandr/osteosarc/releases/tag/openvax-v3)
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

| Record | Scope checked |
| --- | --- |
| CeGaT | Documented peptide sequence |
| JLF V2/V3 | Native sequence with two additional C-terminal lysines |
| mRNA minimal | Intended ligand only |
| mRNA long | Documented antigen segment |

The added lysines have no RNA coordinates. Their reported rationale is
separate from the observed sequence. The assay comparators do not define
additional constructs. JLF V1, the complete mRNA products and the final
chemical modifications remain unresolved.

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
