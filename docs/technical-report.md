# Vaxrank: Designing personalized cancer vaccines

Selecting tumor antigens and designing peptide and mRNA vaccines from somatic variants, tumor RNA, and MHC binding predictions

**Alex Rubinsteyn\*, Julia Kodysh, Isaac Hodes, Tim O'Donnell, John P. Finnigan, Nina Bhardwaj, Jeff Hammerbacher**

*OpenVax; Personalized Immunotherapy Research Lab (PIRL), Lineberger Comprehensive Cancer Center, University of North Carolina at Chapel Hill, Chapel Hill, NC, USA; Tisch Cancer Institute, Icahn School of Medicine at Mount Sinai, New York, NY, USA · \*Correspondence: alex.rubinsteyn@unc.edu*

**January 1, 2027** · **Vaxrank v4.13.2** · [Download Technical Report PDF](assets/technical-report/vaxrank-technical-report.pdf) · [WiP Preprint v4.2 PDF](https://github.com/openvax/vaxrank/blob/main/preprints/2026-12-30-vaxrank-4.2/vaxrank-preprint-main.pdf) · [Frozen v3.112 Preprint PDF](https://github.com/openvax/vaxrank/blob/main/preprint/vaxrank-preprint-main.pdf) · [Benchmark Data](https://github.com/openvax/vaxrank/blob/main/examples/whitepaper/benchmark_results.json)

The T1K genotype importer now uses the quality of each allele before computing RNA abundance ratios. It rejects nonpositive or missing quality and reports unresolved allele alternatives. See the [T1K output specification](https://github.com/mourisl/T1K#inputoutput).

### Abstract

Therapeutic vaccines targeting tumor-specific antigens are an established modality in personalized cancer immunotherapy. Vaxrank is an open-source computational tool for ranking tumor antigens and designing synthetic long peptide (SLP) or mRNA vaccine constructs from somatic variant calls, aligned tumor RNA-seq reads, and patient MHC alleles. Building on the original Vaxrank 1.x release used in the Mount Sinai PGV001 clinical trials, Vaxrank 4.x extends support beyond single-nucleotide variants to indels, frameshifts, phased multi-nucleotide variants, structural rearrangements, viral oncoproteins, and cancer–testis antigens (CTAs) across humans, dogs, and mice, while also importing upstream epitope tables from [LENS](https://gitlab.com/landscape-of-effective-neoantigens-software) or [pVACseq](https://github.com/griffithlab/pVACtools) when desired.

We evaluate Vaxrank with [NetMHCpan](https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/) 4.2c on the full-genome SEQC2 HCC1395 v1.2 breast cancer reference set (41,482 somatic calls, 368 coding variants, 192 ranked neoantigens), a multi-platform human osteosarcoma dataset (Sid, 44 loci across 164 RNA products), four additional public tumor RNA datasets across three species, and a genome-wide exact self-proteome screen of all 621 canonical human CTAs in [OncoRef](https://github.com/pirl-unc/oncoref). Nearly half of canonical CTAs (308/621; 49.6%) share at least one exact 9-mer with a non-CTA normal human protein, including actin-paralog sharing across 92.7% of `POTEF`, and the full-annotation comparison exposed an Ensembl alternate-haplotype gene-aliasing bug affecting 15 CTAs ([pirl-unc/oncoref#875](https://github.com/pirl-unc/oncoref/issues/875)). For construct design, partitioning 20 HCC1395 SLPs across 4 injection pools reduces same-MHC-allele pairs by 80.3% (427 to 84), and synthesis-safe coding optimization lowers peak 50-nt GC on a 10-antigen mRNA construct from 88% to 68% while clearing all synthesis violations. Vaxrank is freely available at [github.com/openvax/vaxrank](https://github.com/openvax/vaxrank) under the Apache 2.0 license (`pip install vaxrank`).

### Introduction

Mutated cancer proteins recognized by T cells, known as neoantigens, are an important component of a tumor-specific immune response [1–5]. Therapeutic vaccination against tumor antigens aims to induce or expand T cells against proteins expressed by a patient's tumor. Because few somatic mutations are shared across patients, most neoantigen vaccines are personalized by sequencing tumor and matched normal tissue and selecting mutated protein sequences predicted to be presented on tumor cells by major histocompatibility complex (MHC) molecules.

The first release of Vaxrank [1] was built for the Personalized Genomic Vaccine (PGV001) Phase I clinical trials at the Icahn School of Medicine at Mount Sinai [2, 3]. Given somatic variants, aligned tumor RNA-seq reads, and a patient's HLA type, Vaxrank assembled local mutant coding sequences from RNA reads via [Isovar](https://github.com/openvax/isovar), predicted MHC binding across overlapping peptides, ranked mutations by combining RNA support with predicted MHC binding, and positioned flanking amino acids to avoid residues that complicate solid-phase peptide synthesis.

Recent cancer vaccine trials have broadened both the antigen classes targeted and the manufacturing formats used [4–6]. Clinical programs now combine somatic SNVs with indels, frameshifts, phased multi-nucleotide variants, gene fusions, viral oncoproteins, and shared cancer–testis antigens (CTAs); formulate multi-pool SLPs or concatenated mRNA constructs; and require germline-aware self-proteome screening, multi-platform RNA verification, and cross-species MHC support for translational veterinary and preclinical studies. Vaxrank 4.x expands the original workflow to cover these tasks from somatic variants and tumor RNA reads through final vaccine constructs.

### Related work

Several open-source tools address overlapping parts of neoantigen discovery and vaccine design. [pVACtools](https://github.com/griffithlab/pVACtools) (`pVACseq`, `pVACfuse`, and `pVACvector`) [7] is widely used for filtering and visualizing somatic and fusion neoantigens from VEP-annotated VCFs and includes a vector-ordering module for concatenated DNA or mRNA vaccines. [LENS](https://gitlab.com/landscape-of-effective-neoantigens-software) [8] is a Nextflow workflow that discovers candidate epitopes across SNVs, indels, fusions, splice variants, endogenous retroviruses, CTAs, and viruses directly from sequencing reads. [MuPeXI](https://services.healthtech.dtu.dk/services/MuPeXI-1.2/) [9], [Neopepsee](https://github.com/secims/Neopepsee) [10], and [nextNEOpi](https://github.com/icbi-lab/nextNEOpi) [11] automate end-to-end short-peptide neoantigen prioritization from exome and RNA-seq data. On the construct-engineering side, Schubert and Kohlbacher [12] and Dorigatti and Schubert [13] formalized joint epitope ordering and spacer selection for string-of-beads vaccines, while [DNA Chisel](https://github.com/Edinburgh-Genome-Foundry/DnaChisel) [14] and [LinearDesign](https://github.com/LinearDesignSoftware/LinearDesign) [15] optimize mRNA coding sequences for synthesis constraints or secondary-structure stability.

Vaxrank differs from discovery-only pipelines in two ways. First, in its primary mode (somatic VCF + aligned tumor RNA-seq BAM + patient MHC alleles), Vaxrank assembles mutant protein sequences directly from tumor RNA reads via [Isovar](https://github.com/openvax/isovar) rather than relying solely on reference-transcript annotations and gene-level TPM tables, so co-occurring somatic or germline variants in phase on the same transcript appear directly in the translated sequence. Second, Vaxrank carries antigen selection through downstream construct engineering, including SLP manufacturability scoring, multi-pool partitioning, exact junction-minimizing mRNA ordering, and synthesis-checked coding sequence optimization. Because some clinical groups already run [LENS](https://gitlab.com/landscape-of-effective-neoantigens-software) or [pVACseq](https://github.com/griffithlab/pVACtools) upstream, Vaxrank also provides optional import modes for their output tables so those predictions can feed directly into Vaxrank's self-screening, construct design, and reporting steps.

## Running Vaxrank and the OpenVax Stack

*Architecture*

In its primary workflow, the user supplies somatic variants (`--vcf`), an indexed tumor RNA-seq BAM (`--bam`), patient MHC alleles (`--mhc-alleles`), a binding predictor (`--mhc-predictor`), and the vaccine modality (`--vaccine-type peptide`, `mrna`, or both), with an optional patient germline VCF for personalized self-screening:

```sh
vaxrank \
    --vcf somatic-variants.vcf \
    --bam tumor-rna.bam \
    --mhc-predictor netmhcpan \
    --mhc-alleles 'HLA-A*01:01,HLA-B*08:01' \
    --vaccine-type peptide \
    --output-dir vaccine_out/ \
    --output-pdf-report vaccine-peptides.pdf
```

For [multiple RNA alignments](isovar-inputs.md#multiple-rna-alignments), Isovar pools technical libraries only within a declared sample. Vaxrank ranks separate samples independently and records the sample identity and each library path in the native evidence.

A numeric genome argument selects a human Ensembl release. With [patient expression](input-workflows.md#patient-expression-and-cancer-type), the cancer type supplies OncoRef lineage context for reporting. The default mixed score uses measured alternate RNA support where present and patient gene TPM for zero-read DNA fallback. Supplying patient expression excludes cohort TPM from this calculation.

For transcript-weighted nascent synthesis ranking ([`vaxrank/protein_synthesis.py`](https://github.com/openvax/vaxrank/blob/main/vaxrank/protein_synthesis.py)), Vaxrank adopts the four-quantity abundance vocabulary shared with [ORFdata](https://github.com/openvax/orfdata) (`>=0.85.0`), [Isovar](https://github.com/openvax/isovar) (`>=2.36.2`), and [Topiary](https://github.com/openvax/topiary) (`>=6.49.0`): coding-transcript linear mRNA (`peptide_tpm`, `alt_tpm`), turnover-free per-mRNA translation efficiency and rates with explicit `ln_` / `log2_` / `linear_` scale prefixes (`translation_rate`, `log2_translation_efficiency`, `ln_translation_efficiency`) separated from ORFdata natural-log compositional regression residual weights (`relative_translation_weight`, `ln_translation_efficiency_residual`), nascent protein synthesis flux (`protein_synthesis_rate`, `alt_protein_synthesis_rate`, `relative_protein_synthesis_rate`), and steady-state MS proteomics (`protein_abundance`, strictly distinct from turnover-free synthesis). Opt-in policies (`protein-synthesis-odds-v1` and `protein-synthesis-inv-rank-v1`) and `protein_synthesis_epitope_config()` / `protein_synthesis_vaccine_config()` score epitopes in uncompressed odds or inverse-rank (`inv_rank` / `inv_rank_geomean`) space with `mhcgnomes`-backed `HLA-C 0.35x` weighting and `log2(1 + protein_synthesis_rate)`, summing non-negative epitope scores directly to the mutation level via `target_epitope_score`.

Vaxrank 4.x writes native evidence archives in compact Parquet v2 format (`candidate_predictions.parquet`, retaining read compatibility with legacy 3.x `.tsv`/`.tsv.gz` archives), supports columnar HLA-LOH / allele-status fast replay without full object deserialization, exposes a clean Python entry-point API (`rank_inputs`, `replay_saved_design`, `RankedRun`, `RunState`), and organizes CLI discoverability through parser-registered help topics (`vaxrank help [TOPIC]`) and dedicated subcommands (`vaxrank config`, `vaxrank policies`, `vaxrank replay`, `vaxrank compare`, `vaxrank audit`, `vaxrank mhc-status`, `vaxrank data`). Direct variant runs cache DNA-fallback provenance lookups, pre-filter pure-MHC policies before self-proteome and wild-type comparator queries, reuse initialized MHC predictor models across unified input stages, and pre-filter deep-intronic germline variants against PyEnsembl's covering exon index.

Vaxrank 4.12.0 stores detailed clonality evidence for candidate sources, including those eligible for later selection. Cohort counts cover all merged antigen identifiers. Sampled visits and regions remain available even when a measurement concerns another target. Replaying native evidence reapplies the saved clonality policy unless the caller overrides it. The original input tables remain the source for full-cohort detail.

In Vaxrank 4.13.0, `RankedRun.from_report_json` restores patient information and ranked windows for the same report writers used by native inputs. The per-allele table includes only saved affinity measurements. Replay runs no predictors by default. A complete prediction dataset and selection policy cannot be recovered from ranked JSON.

Vaxrank 4.13.2 preserves [source metadata](outputs.md#native-source-fields) for each peptide occurrence in native exports. The review dossier reports fusion junction reads and spanning fragments separately. An explicit RNA-only call in the [DNA reconciliation record](outputs.md#fusion-evidence-in-the-review-dossier) prompts review unless a hard rejection applies. Missing counts and reconciliation status remain unknown.

Vaxrank probes the WeasyPrint text renderer before prediction. Missing libraries stop an explicit PDF request and produce a warning for an automatic PDF. Both native evidence and ranked predictions support [gzip output](outputs.md#analysis-reports). A rank-limited export carries prediction evidence for a subset of occurrences and omits the original product design.

[MHCtools selects the Pepsickle interpreter](mhc-predictors.md#pepsickle-runtime) for processing annotation. MHCtools returns the scores and verified model identity together. Vaxrank compares the software version and weight digest with the initial model check. A mismatch stops annotation. Successful annotations and cleavage audits record the worker package version and the SHA-256 digest of its weights. Replay preserves this evidence even if the original interpreter is unavailable.

The [Sid regression suite](https://github.com/openvax/vaxrank/blob/main/TEST_DATA.md) verifies 67 cohorts against a pinned shared manifest. The 49 indexed retrieval cases have distinct Vaxrank filenames. Five separate selection cohorts use a regenerated NetMHCpan 4.2c cache. All 6,140 scores and percentile ranks matched the previous cache.

The [Sid construct audit](https://github.com/openvax/vaxrank/blob/main/SID_CONSTRUCT_AUDIT.md) compares four documented `DYNC1H1 p.Val314Ile` sequences with nine multimodal RNA sources (PacBio, ONT, short-read single-cell, and bulk T0–T3) from the shared `openvax-v3` test data and replays archived full-region NetMHCpan 4.2c, Pepsickle 0.1.3, and conditional CPN predictions through Vaxrank's structured construct comparison API (`target_ligand_cleavage_overlays`, `non_target_self_findings`, `build_construct_comparison_report`, `vaxrank audit --intended-ligand --comparison-html`). The pilot separates internal target-disrupting Pepsickle sites (`K|R` 0.805, `F|H` 0.550, `I|S` 0.515 unpadded) from the C-terminal boundary (`F|D` 0.911), flags the downstream non-target `DYNC1H1` self ligand `DTGLKQAL` (`HLA-B*08:01` EL rank 0.47; 8 `protein_coding` and 22 `nonsense_mediated_decay` Ensembl 114 transcripts) in JLF V2/V3 and the 30-aa mRNA segment, and enumerates all 43 unassessed Sid variants, unresolved terminal chemistry, Class II, and 164 RNA-product outcomes. Selected reads support offline regression testing only and do not establish allele frequency, presentation, or clinical safety.

Optional import modes accept precomputed epitope tables from [LENS](https://gitlab.com/landscape-of-effective-neoantigens-software) (`--external-input`), [pVACseq](https://github.com/griffithlab/pVACtools) (`--external-input`), Exacto, or auto-detected external sources (`--external-input`, with `--external-policy keep|augment|rescore`), as well as [Topiary](https://github.com/openvax/topiary) tables, saved Vaxrank archives (`--external-input`), CTA expression tables, and [Isovar](https://github.com/openvax/isovar) RNA assemblies across SNVs/indels, non-canonical ORFs, structural variants, fusions, viral ORFs, and splice isoforms (Figure 1). Output can be written as PDF, HTML, plain text, Excel spreadsheets, peptide or mRNA FASTA files, or clinical review dossiers.

Rather than re-implementing genomics and immunology utilities inside one package, Vaxrank builds on modular OpenVax libraries (Table 1): [PyEnsembl](https://github.com/openvax/pyensembl) for genome annotations and `_PAR_Y`-safe Ensembl identifiers, [Varcode](https://github.com/openvax/varcode) for variant consequence modeling and cis-haplotype collapse, [Isovar](https://github.com/openvax/isovar) for tumor RNA read assembly into typed `RNACandidateSet` records across all six RNA target families, [MHCgnomes](https://github.com/pirl-unc/mhcgnomes) for species-agnostic MHC allele parsing, [MHCtools](https://github.com/openvax/mhctools) for predictor wrappers ([NetMHCpan](https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/) [16], [MHCflurry](https://github.com/openvax/mhcflurry) [17], NetMHCIIpan, MixMHCpred, and Pepsickle), [Topiary](https://github.com/openvax/topiary) for the shared `ProteinFragment` target-space pipeline, external-source ingestion, hybrid bulk/cohort expression lookups, `SelfProteome` matching, and declarative scoring, [OncoRef](https://github.com/pirl-unc/oncoref) [18] for CTA and normal-tissue safety annotations, and [Hitlist](https://github.com/pirl-unc/hitlist) for mass-spectrometry immunopeptidomics evidence (`samples.parquet` condition provenance, perturbation/APM gating, and the HLA Ligand Atlas [19]).

![Vaxrank workflow across the OpenVax stack](assets/technical-report/figures/fig1_openvax_stack.svg)

*Figure 1. Overview of the Vaxrank workflow across the OpenVax stack. Primary runs start from somatic variants (VCF), tumor RNA-seq alignments (BAM), patient MHC alleles, and optional germline variants; optional import paths accept precomputed LENS or pVACseq tables, viral ORFs, or CTA expression.*

Vaxrank 4.1.1 uses the [MHCTools CLI registry](mhc-predictors.md)
to list predictors offline and complete names. The parser forwards prediction
worker settings independently of RNA processing and preserves the same
lengths for cached and live predictions.

**Table 1.** OpenVax libraries tested with Vaxrank `v4.4.0` alongside the versions evaluated in `examples/whitepaper/benchmark_results.json` (`v3.112.0`).

| Layer | Library | Benchmarked (`3.112.0`) | Tested (`4.4.0`) | Responsibility |
| :--- | :--- | :--- | :--- | :--- |
| **Reference & Evidence** | [PyEnsembl](https://github.com/openvax/pyensembl) | `2.44.7` | `2.48.8` | Assembly-matched Ensembl GTF/FASTA annotations, chunked `gtf_stream`, `_PAR_Y`-safe IDs, and proteomes (`GRCh38`, `GRCm38`, `CanFam3.1`). |
| **Reference & Evidence** | [OncoRef](https://github.com/pirl-unc/oncoref) | `1.64.1` | `1.67.38` | Multi-species CTA classifications, verified sequence bundles, and normal-tissue expression profiles across HPA, GTEx, TCGA, TARGET, and Beat AML [18]. |
| **Reference & Evidence** | [Hitlist](https://github.com/pirl-unc/hitlist) | `2.99.0` | `2.226.0` | Curated mass-spectrometry immunopeptidomics datasets (`ci-corpus-v12`, `samples.parquet` condition provenance, HLA Ligand Atlas [19], MAPTAC Class II). |
| **Reference & Evidence** | [ORFdata](https://github.com/openvax/orfdata) & [Osteosarc](https://github.com/iskandr/osteosarc) | `0.63.5` / `0.15.15` | `0.86.2` / `0.15.18` | Non-canonical ORF catalogs, initiation/translation tables, and the public CC0 Sid osteosarcoma regional read cohort. |
| **Reference & Evidence** | [PirlyGenes](https://github.com/openvax/pirlygenes) & [DataCache](https://github.com/openvax/datacache) | `6.4.5` / `1.38+` | `6.5.3` / `2.1.2` | Tumor/normal reference expression matrices and checksummed local file caching. |
| **Variant & RNA** | [Varcode](https://github.com/openvax/varcode) | `14.7.2` | `15.21.12` | Somatic SNV, indel, and VCF 4.5 structural-variant consequence modeling, cis-haplotype collapse, and matched-normal germline context. |
| **Variant & RNA** | [Isovar](https://github.com/openvax/isovar) | `1.107.7` | `2.41.1` | Multi-worker tumor RNA-seq local translation into unified `RNACandidateSet` records across SNVs/indels, ncORFs, SVs, fusions, viral ORFs, and isoforms with orthogonal soft-clip and adapter screening. |
| **Immunogenicity** | [MHCgnomes](https://github.com/pirl-unc/mhcgnomes) | `3.103.6` | `3.108.0` | Species-agnostic MHC allele parsing and normalization (`HLA`, `DLA`, `H2`, `Mamu`), separating expressed and null alleles. |
| **Immunogenicity** | [MHCtools](https://github.com/openvax/mhctools) | `4.14.6` | `4.55.0` | Uniform Python interface to NetMHCpan [16], NetMHCIIpan, MHCflurry [17], MixMHCpred, Class I processing/presentation composites, TAP-SMM, DeepTAP, ERAMER, and Pepsickle. |
| **Immunogenicity** | [Topiary](https://github.com/openvax/topiary) | `5.128.0` | `6.70.0` | Shared `ProteinFragment` target space, external-source ingestion, hybrid expression lookups, standardized abundance vocabulary, OncoRef `SelfProteome`, Parquet I/O, declarative epitope scoring, and 164 Parakeet-accelerated peptide physicochemical properties with source-calibrated `pepsynth v0.5.0` synthesis, recovery, and stability models. |
| **Vaccine Design** | **Vaxrank** | `3.112.0` | `4.4.0` | Antigen admission and ranking, germline-aware self-proteome screening, default validated essential-tissue self-epitope avoidance and opt-in near-self safety enforcement, Parquet v2 replay archives, columnar LOH rescoring, data-grounded chemistry-parameterized SPPS manufacturability and portfolio delivery forecasting, multi-pool SLP formulation, mRNA construct design, and reporting. |

## Ranking Antigens, Self-Screening, and Construct Design

*Methods*

### Ranking mutations and antigens

In the default `openvax-v1` scoring mode (retained from Vaxrank 1.x [1] for backward compatibility), each expressed coding mutation is ranked by multiplying its tumor RNA read support by the aggregate predicted MHC binding of overlapping non-self peptides:

```text
RankingScore      = ExpressionScore * TotalBindingScore
ExpressionScore   = sqrt(# RNA reads supporting variant allele)
TotalBindingScore = sum_{s in subsequences} sum_{a in alleles} BindingScore(s, a)
```

By default, `BindingScore` applies a logistic transformation to predicted binding affinity (midpoint 350 nM, width 150 nM) as a smooth proxy for T-cell recognition. Only peptides overlapping targetable residues (mutated amino acids, fusion junctions, or admitted viral/CTA spans) and absent from the host self-proteome contribute to `TotalBindingScore`.

Users can keep `openvax-v1` or switch to named [Topiary](https://github.com/openvax/topiary) scoring policies that incorporate eluted-ligand presentation (`presentation-v1`), blended presentation and affinity (`presentation-ba-v1`), C-terminal proteasomal cleavage (`presentation-ba-cterm-v1`), and [Hitlist](https://github.com/pirl-unc/hitlist) mass-spectrometry evidence (attaching `samples.parquet` condition context and excluding drug-treated, cytokine-stimulated, APM-perturbed, or modified-peptide elutions from baseline presentation boosts). When DNA-only fallback is enabled without tumor RNA, variants can be ranked by `TotalBindingScore` alone or paired with patient bulk-RNA gene expression or [OncoRef](https://github.com/pirl-unc/oncoref) cohort surrogate expression via `topiary.rna`, while unphased somatic variants landing in the same codon are skipped with a warning rather than translating separate single-SNV peptides. Starting in Vaxrank `3.111.0`, mutant sequences and surviving wild-type comparators are batched across all variants into two deduplicated predictor calls instead of invoking external CLI predictors twice per variant; starting in Vaxrank `3.126.0`, all six [Isovar](https://github.com/openvax/isovar) RNA target families flow through `isovar.candidates_from_result` and `topiary.fragments_from_isovar` into `TopiaryPredictor.predict_from_fragments()`.

### Attributing peptide-level evidence

Vaxrank records which alleles receive credit for a peptide-level measurement, such as a processing score. This is a scoring policy. The original measurement remains allele-free. Model-based assignment of ligands in multi-allelic data is described in [NNAlign_MA](https://pmc.ncbi.nlm.nih.gov/articles/PMC6885703/) and [NetMHCpan 4.1](https://pubmed.ncbi.nlm.nih.gov/32406916/).

The eligible set comes from declared patient typing or the configured prediction panel. Without typing, each peptide occurrence keeps its reported pairings. Only an unpaired occurrence can use the unfiltered report's observed alleles. By default, all eligible alleles receive credit. With `top:N`, one to N finite results form a complete selection even if the patient has more alleles. With zero rankable alleles, `top:N` and `selected` fall back to all eligible alleles. The [input guide](input-workflows.md#credit-peptide-level-evidence-to-alleles) describes the configuration.

### Self-proteome screening and non-somatic antigen admission

Every candidate peptide is checked against an exact k-mer index built from all translated biotypes of the matching Ensembl release. When a patient germline VCF is supplied, germline-translated peptides are overlaid on the self-reference check without altering shared reference caches. For shared cancer–testis antigens, [OncoRef](https://github.com/pirl-unc/oncoref) CTA genes are excluded from the self index so CTA epitopes are not discarded against themselves, while any peptide matching a non-CTA normal human protein verbatim is still removed.

Vaxrank 4.11.0 uses [Topiary's protein sequence index](https://github.com/openvax/topiary/pull/1057) for exact matching in reference proteins and patient germline overlays. One ordered sequence buffer supports all query lengths. The index compares each complete query within a single record and returns all matching record numbers. Vaxrank then resolves the associated genes, transcripts and proteins and applies source exclusions. Identical sequences from different genes retain their separate origins. The compressed and memory-mapped formats from 4.10.0 remain readable.

Starting in Vaxrank 4.4.0 (refined in 4.5.0 to remove all cancer-testis antigen exemptions from safety-list tissue screening), default vaccine safety screening operates conservatively on direct experimental evidence rather than speculative near-self predictions (mode avoid, configured alongside off, audit, and enforce under the vaccine safety settings). Essential adult human tissues are resolved from the reviewed vital tier of [OncoRef](https://github.com/pirl-unc/oncoref) (22 Human Protein Atlas consensus RNA tissues covering heart muscle, brain subregions, spinal cord, retina, liver, lung, pancreas, kidney, bone marrow, adrenal gland, pituitary gland, small intestine, duodenum, skeletal muscle, and smooth muscle), retaining all genes expressed at 50 nTPM or higher (7,073 of 20,162 Human Protein Atlas v25.1 consensus RNA genes, 35.1%, with zero screened cancer-testis antigens exceeding 10 nTPM in vital tissues). No cancer-testis antigen exemption is applied: even when a peptide occurs inside a cancer-testis antigen, that specific peptide is treated as unsafe whenever it is encoded by a gene expressed in a safety-list tissue. Candidate k-mers across each antigen and emitted construct are queried read-only against the locally installed [Hitlist](https://github.com/pirl-unc/hitlist) mass-spectrometry immunopeptidomics corpus via candidate pushdown to identify experimentally observed, non-contaminant human MHC ligands from those highly expressed essential-tissue genes compatible with the patient's MHC alleles. Whenever a candidate window encodes one of those validated self epitopes (in wild-type flanking sequence or inside a shared cancer-testis antigen region), Vaxrank shifts then trims the window along the full parent antigen to avoid encoding the self ligand while preserving safe target epitopes and never dropping candidates; when local Hitlist data is absent or the species is non-human, screening records the unavailability status and leaves selection unchanged. Teams requiring stricter predicted near-self screening against Human Protein Atlas immunohistochemistry vital-organ proteins can still opt into counterfactual auditing or hard enforcement using a Parakeet-accelerated [Topiary](https://github.com/openvax/topiary) self-proteome Hamming pre-filter, merged native-flank MHC scoring, BLOSUM62 conservative distance gating, and fail-closed post-assembly construct rescanning (see the [Safety screening guide](safety-enforcement.md)).

Non-somatic candidates (viral ORFs, CTAs, endogenous retroviruses, splice isoforms, and externally supplied fusion assemblies) are never admitted from tumor RNA presence alone. Admission requires explicit domain criteria, such as canonical [OncoRef](https://github.com/pirl-unc/oncoref) CTA status plus quantitative tumor TPM for CTAs, or complete-ORF verification for viral RNA assemblies.

For endogenous retroviruses (ERVs), the expression decision must identify the locus, consistent with the mapping of [CT-RCC HERV-E transcripts](https://pmc.ncbi.nlm.nih.gov/articles/PMC4873424/). For splice junctions, Vaxrank requires separate assessments of tumor-specific expression and cause for the same junction. This distinction follows [Lang et al.](https://academic.oup.com/bioinformaticsadvances/article/4/1/vbae080/7684965), who evaluated splice consequences and junction expression in tumor and healthy samples. The target mask must map to the recorded translated boundary or split codon.

Both categories use the [same admission record](unified-antigen-workflow.md#erv-and-splice-evidence). Vaxrank checks the identity, provenance and outcome of supplied decisions. It does not independently establish tumor specificity from expression counts. LENS rows without these decisions remain report-only. Excluding a source gene from the host reference requires separate evidence for that gene.

Vaxrank passes literal and symbolic insertions and deletions to [Isovar](https://github.com/openvax/isovar/pull/898) with their original VCF identifiers. Isovar can examine the breakpoints of a large deletion without retrieving the intervening reference DNA. For a given event orientation and RNA path, reports distinguish direct fragment support from exact matches across the junction and nearby annotated splices. An unassessed window retains its reason. An observed count of zero remains zero. Overlapping reads can link a splice to the junction without a single read covering the full interval. These observations share a [junction record](https://github.com/openvax/isovar/pull/896) across translations of the path and do not add to candidate scores.

For long deletions, [Isovar 2.22.0](https://github.com/openvax/isovar/pull/901) keeps fragment identities separate across pooled tumor libraries and assesses matched-normal RNA independently. In a 1,200-base deletion test, the literal and symbolic VCF records each yielded six supporting tumor fragments across two libraries. The control had one deletion read, one splice skip and one full-length alignment. Only the deletion read counted as alternate support. Without a resolved reference for the symbolic call, reference and other counts remained blank. Replaying each compressed archive without the input alignments reproduced its variant table byte for byte.

[Structural-variant audit events](isovar-inputs.md#observed-rna-paths-and-modeled-products) link RNA paths to predicted and normal products. A local reading inherits a comparison only when its path, coding start and amino acid sequence agree. Isovar counts fragments supporting a proposed start, its context, the interval through a junction and the interval through a stop. An unavailable context remains unassessed. These measurements describe RNA sequence support and cannot establish translation or somatic causation.

For DNA predictions, Vaxrank records Varcode's ordered exon boundaries by transcript. Topiary keeps additional open reading frames and their paired baseline and mutant products distinct. In a GRCh38 PRAME regression test, two phase assignments encoded the same alternate protein but differed in predicted initiation efficiency. Both assignments survived archive replay.

Vaxrank reports [Noderer et al. (2014, Table S2)](https://doi.org/10.15252/msb.20145136) initiation predictions in relative reporter units, which may exceed 100. Each exploratory structural-variant open reading frame retains its RNA path and occurrence. For small variants, Varcode compares the mutant sequence with the reference model. Isovar compares each eligible RNA sequence with the same sequence after restoring the focal allele. The signed change is the alternate estimate minus its paired baseline. If either estimate is missing, the change is unavailable. These predictions cannot establish translation in the patient and do not enter Vaxrank scoring or admission.

For [competing translation starts](isovar-inputs.md#competing-translation-starts), Topiary records ORFdata's leading site, frame-preserving site and predicted direction of canonical protein output separately. Varcode supplies paired DNA products and Isovar assesses each observed RNA path independently. Vaxrank preserves unresolved alternatives, uncertainty about access to the start and conflicts between models. An optional local [TITER](https://pmc.ncbi.nlm.nih.gov/articles/PMC5870772/) scorer contributes context scores. The exploratory scanning-flux model does not enter ranking.

In the PRAME fixture, the annotated transcript had a provisional lead at offset 250 and a frame-preserving start at 863. Both additional ORF outcomes retained unresolved alternatives. In the RNA audit fixture, positions 20 and 101 ranked first and sixth on the same path. These zero-based offsets test whether evidence remains attached to the original product across replay. They do not identify which protein a patient expressed.

For class II mass spectrometry, Vaxrank keeps the reported restriction separate from a predicted allele pair. The [Solleder et al.](https://pubmed.ncbi.nlm.nih.gov/35494241/) control ([IEDB assay 21531059](https://www.iedb.org/assay/21531059)) contains one modified peptide observation. A sample-level prediction for HLA-DPA1*01:03/DPB1*02:01 does not establish an experimental restriction or add a second observation. The control was checked with Hitlist 2.182.0 and PyArrow 27.0.0. The release environment also used MHCseqs 2.62.0.

### Manufacturability, peptide pooling, and mRNA construct design

Long peptides (typically 25–30 aa) offer practical advantages for dendritic-cell uptake and cross-presentation, yet solid-phase peptide synthesis (SPPS) fails on roughly one-third of clinical neoantigen orders under conventional heuristics [2, 24]. In Vaxrank 1.x [1], window placement around each targetable region minimized a fixed 10-element tuple targeting cysteine count, hydrophobic 7-mer stretches (overall and C-terminal), N-terminal glutamine/glutamic acid/cysteine/asparagine, C-terminal cysteine/proline, and aspartate–proline bonds. Manufacturability guides window placement rather than altering biological antigen rank, and optional self-trimming (weight 0.25) shortens flanking regions when doing so removes wild-type self-epitopes while preserving target epitope score.

Starting in Vaxrank 4.1.0 and promoted to the default window-selection rule set in Vaxrank 4.2.0 (preserving the historical 2017 tie-breaker under the `openvax-v1` preset), solid-phase manufacturability is separated cleanly across three repositories. Open empirical synthesis and stability datasets (~430,000 peptides across PepSySco ambient batch [25], JPT SPOT HLA-II and tryptic recovery [26], CRG 21-day aqueous stability, AI4Aggregation/Peptimizer fast-flow synthesis [27, 28], Truex clinical SLPs [24], and Robinson neutral-pH Asn/Gln deamidation kinetics [29]) are curated and audited in [pepsynth](https://github.com/openvax/pepsynth) v0.5.0 (model schema 2.0). [Topiary](https://github.com/openvax/topiary) (6.70.0 and later) computes 164 process-agnostic single-peptide descriptors and seven source-assay calibrated L2 probability models accelerated in batch by Parakeet (using `crg_filtered_absence_prob` explicitly as an uncalibrated CRG filtered-table transfer proxy rather than a clinical GMP purity probability). Vaxrank then applies an explicit synthesis and formulation process profile (ambient or microwave batch Fmoc on Wang, 2-chlorotrityl chloride, or Rink Amide resin; fast-flow automated flow peptide synthesis; JPT SPOT cellulose ester; or crude screening, with optional pseudoproline, backbone Asp, and Boc-protected His mitigations, equally configurable across CLI flags, YAML, and Python). Each peptide is scored on four orthogonal risk axes (on-resin synthesis, mechanistic chiral epimerization including C-terminal Cys and His independent of mass-spectrometry models, reverse-phase HPLC purification and solubility, and formulation-gated chemical stability), paired with empirically verified 90%–100% precision hard-stop failure cliffs, out-of-distribution flags for 20–30 aa clinical blind spots, and chemistry-matched advisories. At peptide pool assembly time, Vaxrank evaluates an exact Poisson-binomial delivery forecast under an independent-trial assumption across all emitted constructs, reporting expected delivered peptides, the probability of delivering at least 16 of 20 constructs, high-risk and hard-stop counts, and the minimum order size required for 90% delivery confidence (noting that clinical GMP target calibration remains unestablished). SPPS heuristics are automatically omitted for mRNA constructs, whose manufacturing constraints are governed instead by in vitro transcription nucleotide quality control and junction optimization (see the [Peptide manufacturability guide](manufacturability.md)).

When SLP vaccines are divided across multiple injection sites, Vaxrank partitions peptides into pools to separate constructs competing for the same MHC allele (strong ≤ 0.5% rank weight 3.0, medium ≤ 2.0% rank weight 1.0, allele-competition weight 100.0), disperse cysteine-containing peptides to reduce disulfide cross-linking (weight 10.0), and balance GRAVY (weight 2.0) and net charge (weight 1.0) at formulation pH.

For concatenated mRNA vaccines, Vaxrank assembles FixVac/iNeST-style constructs (5' UTR, signal peptide, linked antigens, MITD trafficking domain, 3' UTR, and poly(A) tail). To minimize unintended chimeric epitopes spanning antigen boundaries [12, 13], Vaxrank uses exact Held-Karp dynamic programming (`n ≤ 12`, local search above) to jointly choose antigen order and per-junction linkers. Coding sequences can be optimized with [DNA Chisel](https://github.com/Edinburgh-Genome-Foundry/DnaChisel) [14] (enforcing 35–68% 50-nt window GC, max 5-nt homopolymers, uridine depletion, and T7 terminator avoidance), [LinearDesign](https://github.com/LinearDesignSoftware/LinearDesign) [15], or an opt-in NVIDIA CodonFM backend (`80m`–`5b-cdwt`), followed by independent translation verification with [Biotite](https://www.biotite-python.org/) [20]. Whole assembled constructs can also be audited via `vaxrank audit` for MHC presentation, proteolytic processing coverage, and optional whole-peptide serum half-life without altering biological ranking.

## Evaluation Across Public Cancer Cohorts

*Results*

### Full-exome SEQC2 HCC1395 v1.2 breast cancer evaluation

We first evaluated Vaxrank at whole-exome scale on the high-confidence GRCh38 somatic truth set for the SEQC2 breast cancer reference cell line **HCC1395/BL** [21] (39,560 SNVs and 1,922 indels; 41,482 total WGS calls) using its published Class I HLA genotype (`HLA-A*29:02`, `HLA-B*08:01`, `HLA-B*45:01`, `HLA-C*06:02`, `HLA-C*07:01`) and [NetMHCpan](https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/) 4.2c (Figure 2; Supplementary Table S2).

![Full-exome SEQC2 HCC1395 v1.2 evaluation with NetMHCpan 4.2c](assets/technical-report/figures/fig2_hcc1395_full_exome.svg)

*Figure 2. Full-exome evaluation on the SEQC2 HCC1395 v1.2 somatic truth set with NetMHCpan 4.2c. (a) Variant filtering funnel from 41,482 whole-genome calls to 32 strong-binder neoantigens (IC50 ≤ 50 nM). (b) Breakdown of 192 ranked neoantigen candidates across missense SNVs, frameshifts, in-frame deletions, and stop-loss mutations.*

Projecting the 41,482 WGS calls onto protein-coding exons yielded 1,116 exonic variants. During coding annotation, Vaxrank's unphased same-codon check held out **12 somatic SNVs across 6 same-codon collisions** (`PRSS22`, `FKTN`, `ATP8A2`, `DBN1`, `TRIB1`, and `KNL1`) rather than translating single-SNV peptides without phase. The remaining **368 protein-altering variants** comprised 317 missense substitutions, 19 frameshifts, 17 premature stops, 9 in-frame deletions, 3 stop-losses, and 3 complex substitutions.

NetMHCpan 4.2c produced **192 ranked neoantigen candidates** (170 missense substitutions, 13 frameshifts, 6 in-frame deletions, and 3 stop-loss extensions), including **111 variants with IC50 ≤ 500 nM** and **32 strong-binder variants (IC50 ≤ 50 nM)**. Four variant classes appeared among the top 10 ranked candidates: `OR51L1` stop-loss (`VLRRRTSVL`, 5.54 nM, presentation 0.888, `HLA-B*08:01`), `SYNE3` substitution, `MUC16` frameshift (`YRKGLPLPI`, 28.08 nM, `HLA-C*06:02`), `GPR68` frameshift, `NPW`, `SELENOO`, `DNAH10`, `ENPP2` (`STEERHFLY`, 21.00 nM, `HLA-A*29:02`), `CYBRD1`, and `ALG5` in-frame deletion. Across all ranked 25-aa windows, exact GRCh38 self-proteome matching removed **108 of 446 (24.2%)** predicted window 9-mers.

### Sid (`IPISRC044`) osteosarcoma: multi-platform RNA and selection policies

To assess RNA translation across sequencing platforms and compare window-selection policies, we evaluated the public CC0 **Sid (`IPISRC044`)** human osteosarcoma cohort (44 loci across 164 catalogued RNA products, 6,197 completed rows; clinical Class I HLA with null allele `HLA-A*01:11N` retained in metadata and excluded from prediction; Figure 3).

![Sid human osteosarcoma platform coverage and self-trimming](assets/technical-report/figures/fig3_sid_platform_and_policies.svg)

*Figure 3. Sid (`IPISRC044`) human osteosarcoma evaluation. (a) RNA ORF recovery across Illumina (134 products), ONT (6 products), and PacBio (1 product) libraries, counted separately by platform. (b) Non-CTA self-epitope score reduction from self-trimming (`w = 0.25`) under `presentation-ba-v1` at 100% target score retention.*

Illumina libraries recovered alternate RNA evidence for 41/44 loci and validated local protein windows for **39/44** (37 exact). ONT long-read products recovered alt evidence for 36/44 loci and validated protein windows for **30/44** (29 exact), while the single genomic-coordinate PacBio product recovered **3/44**. Among complex loci, **12 RNA-verified antigens** passed admission (in-frame deletions `GTF3C5` and `RNF213`; frameshifts `TECPR1`, `GLIS3`, and `KTN1`; RNA-phased compound haplotypes `MAP2` and `NTF3`; long-read phased `CD109` and `ZNF436`; and multi-transcript `DYNC1H1` and `NAV2`), while **9 structural-variant junctions** were held out because no translated RNA junction was observed.

Across 7 pinned selection-policy cases (6 eligible; `H1-2` excluded by RNA filters), `openvax-v1` reproduced historical scores with 100% parity. Switching to `presentation-v1` or `presentation-ba-v1` shifted window boundaries on 3 of 6 cases (`DYNC1H1 CeGaT`, `EXOC4 JLF`, `EXOC4 CeGaT`). Enabling self-trimming (`w = 0.25`) shortened the 30-aa `DYNC1H1` window to 21 aa (`KHGKRFHATISFDTDTGLKQA`), reducing non-CTA self-epitope score by **60.6%** under `presentation-ba-v1` (`0.2143 → 0.0844`, and by **63.6%** under `presentation-v1`) while retaining **100%** of target score. Pepsickle C-terminal cleavage coverage dropped to **5.9%** on the 9-aa `DYNC1H1 minimal` context versus 66.3–77.4% on longer windows, so Vaxrank keeps cleavage as an optional annotation rather than a hard filter.

### Viral, long-read RNA, cis-phasing, and cross-species cohorts

We evaluated five additional public RNA-backed datasets covering viral oncoproteins, long-read RNA sequencing, cis-phased melanoma variants, and non-human species (Table 2; Figure 4; Supplementary Table S3).

**Table 2.** Public cancer datasets, reference assemblies, and MHC alleles evaluated across cohorts.

| Cohort | Antigen Category | Species & Assembly | Primary Data Source | MHC Alleles & Provenance |
| :--- | :--- | :--- | :--- | :--- |
| **SEQC2 HCC1395/BL (Full)** | Full-Exome SNV, Indel, Frameshift, Stop-Loss | Human (`GRCh38`, Ensembl 93) | SEQC2 v1.2 truth VCFs [21] (41,482 WGS calls) | `HLA-A*29:02`, `HLA-B*08:01`, `HLA-B*45:01`, `HLA-C*06:02`, `HLA-C*07:01` (`CVCL_1249`) |
| **Sid (`IPISRC044`)** | SNV, Indel, Frameshift, Phased Haplotype, SV Audit | Human (`GRCh38`) | [AWS Open Data `sid-osteosarc` (CC0)](https://registry.opendata.aws/sid-osteosarc/) via [Osteosarc](https://github.com/iskandr/osteosarc) | Clinical Class I (5 expressed alleles; clinical null `HLA-A*01:11N` unpredicted) |
| **SiHa (`GSM4785628`)** | Viral Oncoprotein (HPV16 E7) | Human (`GRCh38`) + HPV16 | [GEO GSM4785628](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4785628) / [SRA SRR12650977](https://www.ncbi.nlm.nih.gov/sra/SRR12650977) via [Isovar](https://github.com/openvax/isovar) | `HLA-A*24:02`, `HLA-B*40:02`, `HLA-C*03:04` (`CVCL_0032`, homozygous) |
| **HCC1395/BL (ONT RNA)** | Long-Read ONT cDNA vs Direct RNA | Human (`GRCh38`, Ensembl 93) | SEQC2 + `PRJNA934933` (`SRR23456710`, `SRR23456709`) [21] | `CVCL_1249` Class I alleles |
| **COLO829/BL** | Somatic SNV, Cis-MNV, & Germline Overlay | Human (`GRCh38`, Ensembl 93) | SMaHT VCF + CCLE RNA `SRR8615617` (`PTBP3`, `KATNA1`, `PRC1`) | `HLA-A*01:01`, `HLA-B*08:01`, `HLA-B*40:02`, `HLA-C*03:04`, `HLA-C*07:06` (`CVCL_1137`) |
| **Canine `WLOS_0001`** | Cross-Species Somatic SNV (`TP53`) | Dog (`CanFam3.1`, Ensembl 98) | Gardner et al. (2019) [22], tumor RNA `SRR8691780` | `DLA-88*501:01`, `DLA-88*034:01` (*native DLA unpublished; TP53-only self*) |
| **Mouse `B16-F10`** | Murine Somatic SNV & Frameshift | Mouse (`GRCm38`, Ensembl 93) | Castle et al. (2012) [23] fixture (`tests/data/b16.f10`) | `H2-K*b`, `H2-D*b` (C57BL/6 H-2b haplotype) |

![Cross-cohort epitope affinity and self-proteome filtering](assets/technical-report/figures/fig4_epitope_landscape.svg)

*Figure 4. Cross-cohort predicted binding affinity and self-proteome filtering. (a) Strongest non-self epitope affinity from NetMHCpan 4.2c across antigen classes. (b) Fraction of predicted window 9-mers retained versus removed by exact matching against the host reference proteome.*

In **SiHa (`GSM4785628`)**, Isovar produced 13 viral coding predictions from tumor RNA: one complete 98-aa HPV16 E7 ORF carrying the sample's L28F substitution relative to RefSeq `NP_041326.1`, and 12 partial fragments. Without an explicit viral admission policy, Vaxrank admitted 0 of 13. With viral admission requiring complete ORFs, Vaxrank admitted only the complete 98-aa E7 protein (preserving L28F) and recovered the canonical HPV16 E7 49–57 epitope `RAHYNIVTF` (**38.55 nM**, presentation 0.6847, `HLA-C*03:04`) with 0 GRCh38 self hits.

In **HCC1395/BL** long-read RNA, ONT cDNA (`SRR23456710`) reconstructed `PRDX5 p.F157L` (22 alt reads, 6 fragments) while excluding untranslated `OSTC`; 8 of 17 predicted window 9-mers matched GRCh38 self and were removed, and the strongest mutant 9-mer (`LLADPTGAL`, 6,518.20 nM) fell above the default 5,000 nM cutoff. On partial ONT direct RNA (`SRR23456709`), Isovar yielded 0 translations and Vaxrank emitted 0 peptides rather than silently falling back to DNA.

In **COLO829/BL** (SMaHT VCF + CCLE RNA `SRR8615617`), 7 of 8 somatic loci translated in RNA and 6 ranked below 5,000 nM (led by `ARHGAP5 p.T437I`, `EMKEKFKKI`, **82.47 nM**, presentation 0.8804, `HLA-B*08:01`), with 11 of 22 predicted window 9-mers removed as self. On real COLO829 dipyrimidine mutations, cis-haplotype collapse resolved `PTBP3` to `p.P43F` (removing false single-SNV calls `p.P43L` and `p.P43S`) and `KATNA1` to `p.P241L` (removing `p.P241S`). On `PRC1`, overlaying the patient germline variant (`chr15:90970444 T>C`, `p.Y511C`) caught the germline 9-mer `GTVCHSPVS` (absent from canonical GRCh38) while keeping the compound somatic epitope `PIFEGTVCH`.

Across non-human cohorts, Vaxrank assembled mutant `TP53` from 297 alt / 107 ref RNA reads in canine osteosarcoma **`WLOS_0001`** (`SRR8691780` [22]), parsed `DLA-88*501:01` and `DLA-88*034:01` via [MHCgnomes](https://github.com/pirl-unc/mhcgnomes), and filtered 13/17 wild-type 9-mers. In mouse **`B16-F10`** (`H2-K*b`, `H2-D*b` [23]), unexpressed loci were excluded and `Phip p.T441N` (`VIHAVNNM`, 470.34 nM, `H2-K*b`) ranked above `Wdr13 p.S460I` (`SAPVLDVIV`, `H2-D*b`).

### Genome-wide self-proteome audit of canonical human CTAs

Shared cancer–testis antigens are often used when tumors carry few clonal neoantigens, but tissue-restricted gene expression does not guarantee peptide-level uniqueness when CTAs belong to paralog families. We screened all **621 primary-assembly protein-coding canonical human CTAs** in [OncoRef](https://github.com/pirl-unc/oncoref) `1.64.1` (278,438 unique 9-mers) against the **10,025,998 unique 9-mers** of the Ensembl 93 primary-assembly non-CTA human proteome (Figure 5; Table 3).

![Genome-wide exact non-CTA self-proteome audit of canonical CTAs](assets/technical-report/figures/fig5_cta_genome_wide_self.svg)

*Figure 5. Genome-wide exact non-CTA self-proteome audit of 621 canonical human CTAs in OncoRef `1.64.1`. (a) Distribution of canonical CTAs by fraction of 9-mers matching non-CTA normal human proteins. (b) Collision rates and matched non-CTA partner genes for clinical CTAs versus high-collision paralog CTAs.*

Across the genome, **308 of 621 canonical CTAs (49.6%)** share at least one exact 9-mer with a non-CTA normal protein, accounting for **18,422 of 278,438 unique 9-mers (6.62%)**. Twelve canonical CTAs have > 75% of their 9-mers identical to non-CTA proteins: **`POTEF`** shares **964/1,040 (92.7%)** with skeletal, vascular smooth-muscle, and beta actin (`ACTA1`, `ACTA2`, `ACTB`) through its POTE–actin domain, **`GK3P`** shares 87.5% with glycerol kinase (`GK`), and **`RGPD4`** shares 87.1% with `RANBP2`, while testis-specific poly(A) polymerase **`PAPOLB`** shares 41.2% with ubiquitous `PAPOLA` and `PAPOLG`. Even well-studied clinical CTAs have occasional non-CTA paralog matches (`PRAME` 7/501 = 1.4%; `MAGEA1` 3/301 = 1.0%; `MAGEA3` 2/306 = 0.7%; `MAGEA4` 2/309 = 0.6%), whereas `CTAG1B` (NY-ESO-1) and `SSX2` have none (Table 3). Under NetMHCpan 4.2c (`HLA-A*02:01`, `HLA-A*24:02`, `HLA-B*07:02`), exact non-CTA screening removes 6/111 predicted `PRAME` 9-mers and 2/42 `MAGEA4` 9-mers while preserving canonical binders `NLTHVLYPV` (6.66 nM), `KVLEHVVRV` (13.34 nM), and `RLLEFYLAM` (19.21 nM).

**Table 3.** Exact non-CTA 9-mer collisions in notable canonical OncoRef CTAs (primary assembly `GRCh38` / Ensembl 93; 10,025,998 non-CTA 9-mers).

| Gene | Total 9-mers | Exact Non-CTA Hits | Collision Rate | Top Matched Non-CTA Genes |
| :--- | :--- | :--- | :--- | :--- |
| **`POTEF`** | `1,040` | `964` | **92.7%** | `ACTA1`, `ACTA2`, `ACTB`, `ACTBL2` |
| **`GK3P`** | `545` | `477` | **87.5%** | `GK` |
| **`RGPD4`** | `1,750` | `1,525` | **87.1%** | `GCC2`, `RANBP2`, `RGPD1`, `RGPD2` |
| **`PAPOLB`** | `629` | `259` | **41.2%** | `PAPOLA`, `PAPOLG` |
| **`PRAME`** | `501` | `7` | `1.4%` | `PRAMEF10`, `PRAMEF17`, `PRAMEF25` |
| **`MAGEA1`** | `301` | `3` | `1.0%` | `MAGEC3`, `MAGEL2` |
| **`MAGEA3`** | `306` | `2` | `0.7%` | `MAGEC3`, `MAGEL2` |
| **`MAGEA4`** | `309` | `2` | `0.6%` | `MAGEC3`, `MAGEL2` |
| **`SSX2`** | `215` | `0` | `0.0%` | None |
| **`CTAG1B`** | `172` | `0` | `0.0%` | None |

Comparing the primary-assembly scan with the full Ensembl 93 release (including alternate haplotype and patch contigs `CHR_HSCHR*`) also uncovered a gene-aliasing bug ([pirl-unc/oncoref#875](https://github.com/pirl-unc/oncoref/issues/875)): 25 alt-contig Ensembl 93 gene IDs across 15 canonical CTAs (including `NLRP7`, `CTAGE1`, `CTAGE6`, and `C6orf10`) were left unmapped during CTA exclusion, causing 100% of `NLRP7` (1,029/1,029) and `CTAGE1` (737/737) 9-mers to collide with their own alternate-haplotype copies. This bug was fixed upstream in OncoRef `1.66.1` (Vaxrank now requires `oncoref>=1.66.2`, and exposes `self_proteome_from_bundle()` and `cta_fragments_from_bundle()` backed by verified OncoRef sequence bundles via Topiary `6.9.0`).

### Multi-pool SLP formulation and mRNA construct design

We tested peptide pooling and mRNA assembly on realistic vaccine sizes using the top-ranked **HCC1395** neoantigens alongside **COLO829** (Figure 6; Table 4; Supplementary Table S4).

![Multi-pool SLP partitioning and mRNA coding-sequence QC](assets/technical-report/figures/fig6_construct_design_and_pooling.svg)

*Figure 6. Construct design benchmarks on HCC1395 neoantigens. (a) Multi-pool partitioning of the top 20 HCC1395 25-aa SLPs across 1–4 injection pools reduces same-MHC-allele binder pairs by 80.3% (427 to 84) and disperses cysteine-containing peptides (3 to 1 per pool). (b) On a 10-antigen HCC1395 FixVac mRNA construct (1,536 nt), DNA Chisel synthesis-safe optimization lowers peak 50-nt window GC from 88% to 68%, trims homopolymers from 7 nt to 4 nt, and clears both synthesis flags.*

Partitioning the **top 20 HCC1395 25-aa SLPs** across 1 to 4 pools cut same-MHC-allele binder pairs from **427** (1 pool) to **198** (-53.6%, 2 pools), **122** (-71.4%, 3 pools), and **84** (-80.3%, 4 pools), while reducing maximum cysteine-containing peptides per pool from **3 to 1** by 3 pools in **0.03 s** (Table 4). On the smaller 9-peptide COLO829 + CTA set, 3 pools eliminate all same-allele pairs (`10 → 0`).

**Table 4.** Multi-pool SLP partitioning of the top 20 HCC1395 25-aa neoantigens (pH 7.0).

| Pools | Constructs | Same-Allele Pairs | Reduction vs. 1 Pool | Max Cys / Pool | GRAVY / Charge Spread |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `1` | `20` | `427` | `0.0%` | `3` | `0.000` / `0.000` |
| `2` | `20` | `198` | **-53.6%** | `2` | `0.130` / `0.290` |
| `3` | `20` | `122` | **-71.4%** | `1` | `0.160` / `0.460` |
| `4` | `20` | `84` | **-80.3%** | `1` | `0.210` / `1.650` |

Assembling the **top 10 HCC1395 neoantigens** into a FixVac-style mRNA construct (`tPA` signal peptide, linkers, `HLA_B` MITD, `HBB` 5' UTR, `HBB_FI` 3' UTR, 120-nt poly(A); `1,536 nt` total, `1,098 nt` CDS / `365 aa`) shows why highest-frequency codon selection fails manufacturing checks (Supplementary Table S4). Picking the most frequent human codon per residue (CAI `1.000`) produces **69.9% overall GC**, an **88% peak 50-nt GC window**, and a **7-nt cytosine homopolymer**, triggering **2 synthesis flags** (local GC > 68% and homopolymer > 5 nt). Enabling [DNA Chisel](https://github.com/Edinburgh-Genome-Foundry/DnaChisel) synthesis-safe optimization brings overall GC to **63.8%**, lowers peak 50-nt GC to **68%** (range 50–68%), trims max homopolymer length to **4 nt**, maintains CAI **0.900**, yields **0 synthesis flags** and **0 T7 terminators**, and passes [Biotite](https://www.biotite-python.org/) translation verification in **13.4 s**.

Junction neo-epitope reduction depends on the boundary sequences of the selected antigens. On a **5-antigen COLO829** FixVac construct (`1,107 nt`), joint Held-Karp DP reordering and per-junction linker selection (`AAA`, `G3S`) eliminated both strong neo-junction binders (**`2 → 0`**, -100%) and halved mild+strong binders (**`4 → 2`**, -50%), whereas fixed-order linker swapping left all 4 unchanged. On the **10-antigen HCC1395** construct (whose frameshift and stop-loss termini sit next to the fixed `tPA` and `HLA_B` MITD domains), Held-Karp DP reordered the antigens but reached a floor of `2` strong and `4` mild+strong junction binders, which Vaxrank reports explicitly in the construct summary.

### Empirical solid-phase peptide synthesis failure risk and portfolio delivery

To ground Vaxrank's default peptide manufacturability rules empirically rather than relying on hand-tuned cutoffs, we evaluated synthesis failure, LC-MS recovery loss, on-resin aggregation, and 21-day aqueous degradation curves across **201,784 unique canonical peptides** curated in [pepsynth](https://github.com/openvax/pepsynth) using Topiary 6.70.0 descriptors (Figures 7–11). Across all four experimental platforms, failure risk increases steeply with global reverse-phase HPLC retention, local hydrophobic patch intensity, chain length, and cumulative oxidation-prone residue burden, while separating gradual probabilistic slopes from empirically verified 90%–100% precision hard-stop cliffs.

![Empirical failure rate versus Guo reverse-phase HPLC retention index](assets/technical-report/figures/fig7_spps_failure_vs_guo_retention.svg)

*Figure 7. Empirical synthesis and LC-MS recovery failure rate versus Guo reverse-phase HPLC retention index across PepSySco ambient batch synthesis (N = 1,771), JPT SPOT HLA-II recovery (N = 73,464), and JPT tryptic recovery (N = 124,955), with shaded 95% Wilson confidence intervals. Vertical dashed lines mark the SPOT-specific hard stop (Guo > 80; 97.1% empirical failure) and universal hard stop (Guo > 100; 90.2%–100% failure).*

Global reverse-phase HPLC retention (Guo index) is the strongest cross-platform failure correlate (Figure 7). In PepSySco ambient batch synthesis [25], empirical failure climbs from **2.4%** (Guo 10–20) to **16.0%** (40–50), **43.8%** (60–70), and **53.9%** (70–80). On JPT SPOT cellulose membranes [26], unrecovered rates rise from **5.5%** (10–20) to **48.6%** (60–70), **64.9%** (70–80), and **97.1%** above Guo 80 (100% in both the 80–90 and > 100 bins), while JPT tryptic recovery losses climb from **15.9%** (20–30) to **58.4%** (80–90), **73.8%** (90–100), and **90.2%** above Guo 100. Vaxrank accordingly places a universal hard stop at Guo > 100 and a SPOT-specific hard stop at Guo > 80.

![Empirical failure rate versus peak 7-mer GRAVY](assets/technical-report/figures/fig8_spps_failure_vs_max_7mer_gravy.svg)

*Figure 8. Empirical synthesis and recovery failure rate versus maximum 7-mer Kyte–Doolittle GRAVY hydropathy across PepSySco ambient batch, JPT SPOT HLA-II, and JPT tryptic cohorts (shaded 95% Wilson intervals). Peak 7-mer GRAVY above 3.0 represents a probabilistic risk zone (~60% PepSySco failure), whereas GRAVY above 3.8 crosses the verified 95.8%–96.2% hard-stop cliff.*

Local hydrophobic patches measured by peak 7-mer Kyte–Doolittle GRAVY demonstrate why probabilistic risk must be separated from hard exclusions (Figure 8). Crossing Vaxrank's legacy 2017 high-priority threshold (2.5) raises ambient batch failure to **39.6%** (2.5–3.0 bin), and exceeding 3.0 yields **60.0%** overall failure in PepSySco (50.0% in 3.0–3.4; 34.1% in JPT SPOT HLA-II; 32.8% in JPT tryptic), leaving roughly 40% of high-scoring sequences still manufacturable. Only above **GRAVY > 3.8** does empirical failure jump to **96.2%** in JPT SPOT HLA-II (25/26 unrecovered; 95.8% overall verified precision), justifying a hard stop at 3.8 while retaining 3.0 as a continuous purification risk penalty.

![Empirical failure and on-resin aggregation versus peptide length](assets/technical-report/figures/fig9_spps_failure_vs_peptide_length.svg)

*Figure 9. Empirical failure and fast-flow on-resin aggregation rates as a function of peptide length across PepSySco ambient batch (N = 1,771), JPT SPOT HLA-II (N = 73,464), JPT tryptic (N = 124,955), and 90 °C fast-flow AFPS UV peak-broadening aggregation (N = 820). Shaded amber marks the 20–30 aa clinical SLP regime where open ambient-batch MS training data are sparse.*

Chain elongation failure scales sharply with length across all processes (Figure 9). PepSySco ambient batch failure rises from **1.3%** for 9-mers to **19.5%** for 15-mers; JPT SPOT HLA-II unrecovered rates increase from **4.4%** (10–12 aa) to **14.2%** (15 aa) and **20.2%** (23–25 aa); JPT tryptic recovery losses climb from **9.1%** (9 aa) to **19.1%** (15 aa) and **39.8%** (26–31 aa); and fast-flow AFPS on-resin aggregation [27, 28] rises monotonically from **31.8%** (6–9 aa) to **60.0%** (16–18 aa) and **83.7%** (26–34 aa). Because open ambient-batch mass-spectrometry libraries under-sample 20–30 aa clinical SLPs and cannot detect isobaric D/L stereoisomers (such as C-terminal His or Cys epimerization), Vaxrank attaches explicit out-of-distribution flags for long peptides entering high-retention, unprotected Asp-Gly, or multi-cysteine regimes and computes chiral risk mechanistically rather than from mass-spectrometry models.

![Empirical failure and 21-day degradation versus oxidation burden](assets/technical-report/figures/fig10_spps_failure_vs_oxidation_burden.svg)

*Figure 10. Empirical LC-MS recovery failure and CRG 21-day aqueous degradation rates across cumulative oxidation-prone residue counts (Met + Trp + Cys). At >= 95% purity specifications, six or more oxidation-prone residues trigger a verified 95.8% failure hard stop.*

Cumulative oxidation-prone residue burden (Met + Trp + Cys) drives monotonic purification failure at high purity (Figure 10). Across 124,955 JPT tryptic peptides, empirical recovery failure increases at every step from **12.2%** (0 residues) to **24.9%** (1), **41.6%** (2), **62.1%** (3), **78.4%** (4), **87.9%** (5), and **95.8%** (>= 6 residues; 68/71 unrecovered), anchoring Vaxrank's >= 95% purity hard stop at six or more Met, Trp, or Cys residues.

![Exact Poisson-binomial portfolio delivery probability across order sizes](assets/technical-report/figures/fig11_spps_portfolio_delivery_curve.svg)

*Figure 11. Exact Poisson-binomial probability of delivering at least 16 clinical vaccine peptides as a function of order size N across five per-peptide success regimes, from the historical 67.0% unfiltered clinical GMP baseline (Truex 2020 / PGV001) to risk-filtered pools reaching 89.5%–95.0% per-peptide success.*

Modeling vaccine synthesis at the pool level quantifies the clinical return of pre-order risk triage (Figure 11). Under the historical clinical GMP baseline of **67.0%** per-peptide success [2, 24], ordering a standard 20-peptide pool achieves only a **15.9%** exact probability of delivering at least 16 peptides, requiring **28 peptides ordered** to exceed 90% delivery confidence. Even unfiltered PepSySco 15-mers (80.5% success) reach only **65.1%** at N = 20 (requiring N = 23 for 90% confidence). Filtering out the highest-risk 10% or 30% of candidates lifts per-peptide delivery from 80.5% to **84.5%** and **89.5%**, raising the exact probability of delivering >= 16 of 20 constructs to **81.2%** and **94.8%**, respectively.

### Performance

Table 5 reports wall-clock runtimes on an Apple Silicon MacBook (10-core, 32 GB RAM) for the full SEQC2 HCC1395 v1.2 evaluation. Loading 41,482 WGS calls, projecting to 1,116 exonic variants, annotating 368 coding variants, and running the same-codon check took **40.9 s** total. Batched NetMHCpan 4.2c prediction across all 368 variants and 5 HLA alleles took **18.1 s** (41× faster than the **747.2 s** required when invoking NetMHCpan per variant; batched mutant and wild-type prediction is the default as of Vaxrank `3.111.0`). Twenty-peptide multi-pool SLP partitioning took **0.03 s**, and 10-antigen mRNA junction and coding-sequence optimization took **13.4 s**.

**Table 5.** Wall-clock performance on full-genome SEQC2 HCC1395 v1.2 (Apple Silicon, NetMHCpan 4.2c, 5 HLA alleles).

| Stage | Input Size | Wall Time (s) | Notes |
| :--- | :--- | :--- | :--- |
| **Load WGS truth VCFs** | 41,482 calls (SNV + indel) | `2.4` | SEQC2 v1.2 via `datacache` + `varcode` |
| **Exome exon projection** | 41,482 → 1,116 exonic | `15.9` | PyEnsembl GRCh38 coding exon intervals |
| **Coding annotation + cis check** | 1,116 → 368 coding (12 skipped) | `22.7` | Varcode translation + 6 same-codon collisions |
| **NetMHCpan 4.2c (batched)** | 368 variants × 5 alleles | `18.1` | Batched Topiary call (vs. `747.2 s` per-variant) |
| **20-SLP multi-pool sweep** | 20 SLPs × 1–4 pools | `0.03` | Default pool-partitioning weights |
| **10-antigen mRNA assembly** | 10 antigens (`1,536 nt`) | `13.4` | Held-Karp DP + DNA Chisel synthesis-safe + Biotite check |

## Limitations

*Discussion*

Predicted MHC binding and presentation remain only a loose proxy for T-cell immunogenicity [1]. Even when a peptide is presented by a patient's MHC molecules, current models cannot reliably predict whether reactive T-cell receptors exist in the patient's repertoire or whether vaccination will yield an effective anti-tumor response.

Tumor RNA read counts also reflect sequencing depth, tumor purity, and transcript decay rather than steady-state protein abundance, so clonality estimates (`--tumor-purity`, `--cn-segments`), single-cell expression, and MHC or antigen-processing loss checks should be incorporated when available. Exact self-proteome screening is bounded by the reference annotation and germline variants supplied (as shown by the unmapped Ensembl 93 alt-haplotype CTA copies in [OncoRef #875](https://github.com/pirl-unc/oncoref/issues/875)), and Class II or non-human MHC predictors remain less densely trained than human Class I models. Finally, whole-peptide half-life models and codon language models are formulation aids rather than substitutes for experimental validation.

<!-- PART: SUPPLEMENT -->

## Supplementary Information

*Supplementary Information*

**Table S1.** Summary of real-cohort and genome-wide benchmarks in `examples/whitepaper/benchmark_results.json` (NetMHCpan 4.2c).

| Module | Benchmark | Primary Quantitative Result | Key Finding |
| :--- | :--- | :--- | :--- |
| `1` | SEQC2 HCC1395 v1.2 (Full Exome) | 41,482 WGS → 368 coding → 192 ranked (`32` ≤ 50 nM, `111` ≤ 500 nM) | 12 unphased same-codon SNVs skipped (6 genes); 108/446 (24.2%) self 9-mers removed |
| `2` | Sid (`IPISRC044`) Osteosarcoma | 39/44 ILMN, 30/44 ONT, 3/44 PacBio ORFs; 12 complex admitted; 9 SV held out | Platform denominators kept separate; self-trim cuts non-CTA self `-60.6%` at 100% target |
| `3` | Genome-Wide OncoRef CTAs (n = 621) | 308/621 (49.6%) CTAs share ≥ 1 exact non-CTA 9-mer (18,422/278,438 = 6.62%) | `POTEF` 92.7% actin collision; caught `oncoref#875` alt-contig aliasing gap (15 CTAs) |
| `4` | SiHa (`GSM4785628`) HPV16 E7 | 1/13 complete ORF admitted; `RAHYNIVTF` 38.55 nM (`HLA-C*03:04`); 0 self hits | 0/13 without admission policy; 12 partials held out; sample L28F preserved |
| `5` | HCC1395/BL ONT cDNA vs dRNA | cDNA `PRDX5 p.F157L` translated (best 6,518.20 nM, 8 self filtered); dRNA 0 ranked | No silent DNA fallback on 0-translation direct RNA |
| `6` | COLO829/BL SMaHT + CCLE RNA | 7/8 translated, 6 ranked; top `ARHGAP5 p.T437I` `EMKEKFKKI` 82.47 nM; cis-MNV + `PRC1` | `PTBP3`/`KATNA1` single-SNV errors collapsed; `PRC1` germline overlay catches `GTVCHSPVS` |
| `7` | Canine `WLOS_0001` & Mouse `B16-F10` | Dog `TP53` 297 alt / 107 ref (`DLA-88`); Mouse `Phip p.T441N` 470.34 nM (`H2-K*b`) | Cross-species MHC parsing (`mhcgnomes`) and self-proteome screening |
| `8` | SLP Pooling & mRNA Design | 20 HCC1395 SLPs: `427 → 84` pairs (-80.3%); 10-Ag mRNA: `88% → 68%` window GC | DNA Chisel clears both synthesis flags; COLO829 5-Ag Held-Karp DP cuts strong `2 → 0` |

**Table S2.** Top 12 ranked neoantigen candidates from full-exome SEQC2 HCC1395 v1.2 (NetMHCpan 4.2c, `HLA-A*29:02`, `HLA-B*08:01`, `HLA-B*45:01`, `HLA-C*06:02`, `HLA-C*07:01`).

| Rank | Gene & Variant Class | Target Score | Best Non-Self 9-mer (Allele) | IC50 (nM) | Presentation |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `1` | `OR51L1` (StopLoss) | `5.293` | `VLRRRTSVL` (`HLA-B*08:01`) | `5.54` | `0.8880` |
| `2` | `SYNE3` (Substitution) | `4.385` | `DLMLRMAEA` (`HLA-B*08:01`) | `66.85` | `0.8282` |
| `3` | `MUC16` (FrameShift) | `3.742` | `YRKGLPLPI` (`HLA-C*06:02`) | `28.08` | `0.8464` |
| `4` | `GPR68` (FrameShift) | `3.531` | `QLVSRRPVL` (`HLA-B*08:01`) | `66.32` | `0.6875` |
| `5` | `NPW` (Substitution) | `3.466` | `MGLRRSRYL` (`HLA-B*08:01`) | `32.69` | `0.7156` |
| `6` | `SELENOO` (Substitution) | `3.199` | `NMRRKLGLV` (`HLA-B*08:01`) | `38.24` | `0.4095` |
| `7` | `DNAH10` (Substitution) | `3.132` | `KRNAFTRFF` (`HLA-C*07:01`) | `27.89` | `0.7207` |
| `8` | `ENPP2` (Substitution) | `2.910` | `STEERHFLY` (`HLA-A*29:02`) | `21.00` | `0.8983` |
| `9` | `CYBRD1` (Substitution) | `2.723` | `IFSLRNPAY` (`HLA-A*29:02`) | `44.21` | `0.7961` |
| `10` | `ALG5` (Deletion) | `2.684` | `NCSAFLLPY` (`HLA-A*29:02`) | `134.69` | `0.1465` |
| `11` | `ZNF548` (Substitution) | `2.635` | `VVFEYVAIY` (`HLA-A*29:02`) | `13.33` | `0.9450` |
| `12` | `TTI1` (Substitution) | `2.615` | `LVYSHTLAF` (`HLA-A*29:02`) | `27.38` | `0.7254` |

**Table S3.** Ranked COLO829/BL somatic neoantigens (`SMaHT` VCF + `CCLE SRR8615617`, NetMHCpan 4.2c, `HLA-A*01:01`, `HLA-B*08:01`, `HLA-B*40:02`, `HLA-C*03:04`, `HLA-C*07:06`).

| Rank | Gene & Variant Effect | Alt RNA Reads (Fragments) | Best Non-Self 9-mer (Allele) | Affinity IC50 (nM) | Presentation Score |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `1` | `ARHGAP5 p.T437I` | `337` (`229`) | `EMKEKFKKI` (`HLA-B*08:01`) | `82.47` | `0.8804` |
| `2` | `NAXD p.P205S` | `94` (`59`) | `VLTSNHVEF` (`HLA-C*03:04`) | `834.67` | `0.1308` |
| `3` | `SEMA4C p.R407W` | `44` (`29`) | `VGPWWSRPL` (`HLA-C*03:04`) | `1,081.29` | `0.0245` |
| `4` | `EPB41L2 p.P568S` | `165` (`10`) | `LMKDFSGAA` (`HLA-B*08:01`) | `1,281.95` | `0.0140` |
| `5` | `SMG5 p.P549L` | `297` (`201`) | `PPRGRSEAL` (`HLA-B*08:01`) | `1,374.85` | `0.2785` |
| `6` | `SYT14 p.S682F` | `5` (`5`) | `FQMSVSEMS` (`HLA-B*40:02`) | `4,796.30` | `0.0005` |

**Table S4.** FixVac-style mRNA coding-sequence QC and Held-Karp DP junction optimization across HCC1395 (10 antigens) and COLO829 (5 antigens).

| Design Strategy | Construct | GC % (50-nt Window) | Homopolymer / T7 | Synthesis Flags & Junctions |
| :--- | :--- | :--- | :--- | :--- |
| **Best-codon baseline** | HCC1395 10-Ag (`1,536 nt`) | `69.9%` (`50–88%`) | `7 nt` (`Cx7`) / `0` | **2 flags** (50-nt GC > 68%, homopolymer > 5 nt); CAI `1.000` |
| **DNA Chisel synthesis-safe** | HCC1395 10-Ag (`1,536 nt`) | **`63.8%` (`50–68%`)** | **`4 nt`** / `0` | **0 flags**; CAI `0.900`; Biotite PASS; `2` strong / `4` mild+strong |
| **Fixed `(G4S)2` linker** | COLO829 5-Ag (`1,107 nt`) | Baseline | — | `2` strong / `4` mild+strong neo-junctions |
| **Joint Held-Karp DP** | COLO829 5-Ag (`1,107 nt`) | `70.6%` | `6 nt` / `0` | **`0` strong (-100%) / `2` mild+strong (-50%)**; Biotite PASS |

<!-- PART: APPENDICES -->

## Appendix A: Software Verification and Safety Contracts

*Appendix A*

Separate from the empirical cohort benchmarks above, Vaxrank's CI test suite enforces deterministic checks on clinical edge cases:

- **CTA admission matrix:** Against [OncoRef](https://github.com/pirl-unc/oncoref) `1.64.1` at a `5.0 TPM` threshold, canonical CTAs at or above 5 TPM (`PRAME`, `MAGEA4`, `CTAG1B`) are admitted; low-expression `PRAME` (`1.0 TPM`), `BIRC5` (normal-tissue expression), and `CTAG2` (somatic leak) are held out for review; and non-CTA genes such as `ALB` are rejected with an error.
- **Matched-normal RNA**. In direct variant runs, `--normal-bam` records separate Isovar counts for small variants. The control does not contribute to tumor expression, assembly or ranking. The [input guide](isovar-inputs.md#matched-normal-rna-controls) describes pairing and coverage status.
- **Matched-normal coverage:** Normal DNA with `0/45x` coverage is admitted without warning, underpowered `0/4x` is flagged as low coverage, and `4/50x` alt support is automatically held out.
- **Longitudinal biopsies:** Persistent targets (`T0=0.88 → T2=0.81`) and adequately powered loss (`0.42 → 0.0` at `60x`) are separated from qualitative detection followed by an underpowered `0/3x` biopsy, which remains unassessed rather than acquiring a cancer cell fraction of `0.0`.
- **Input validation:** Incompatible CLI combinations (such as requesting sibling epitopes on a `--external-input` export that has no flanking sequence) raise an immediate error, and FASTA construct identifiers omit spaces and parentheses.

- **Window selection** checks epitope coordinates before constructing candidate windows. For each source region, Vaxrank applies the configured score fraction and window policy before evaluating synthesis tie-breaks. The audit records a null `ordering_key` when a window never reached that comparison. Selected windows retain their ranking keys and target positions in the parent sequence.

- **Native archive replay** preserves the order, scores and source coordinates of every candidate window. Storing shared window evidence once per file reduced a two-source CTA test archive with 10,000 measurement rows from 429.25 MB to 59.90 MB. The decoded epitope, antigen and selection records matched the original archive.

## Appendix B: Reproducing Benchmarks, Figures, and PDFs

*Appendix B*

All numbers in `examples/whitepaper/benchmark_results.json`, all eleven vector SVGs (`fig1`–`fig11`) in `docs/assets/technical-report/figures/`, the living Technical Report PDF, and the frozen preprint PDFs can be reproduced from the repository:

```bash
# 1. Run local cohort benchmarks and export SVG figures with NetMHCpan 4.2c
python examples/whitepaper/run_benchmarks.py --predictor netmhcpan

# Fast offline smoke verification (RandomBindingPredictor, writes to /tmp)
python examples/whitepaper/run_benchmarks.py --offline-smoke --output-dir /tmp/vaxrank-smoke

# 2. Rebuild the living Technical Report PDF (WeasyPrint)
DYLD_FALLBACK_LIBRARY_PATH=/opt/homebrew/lib python scripts/build_technical_report.py

# 3. Rebuild the frozen XeLaTeX preprint PDFs (main, supplement, combined)
python preprint/build_preprint.py --sync-figures

# 4. Run lint, static type checks, and tests
./lint.sh && ./test.sh
```

## References

*Back matter*

1. Rubinsteyn, A., Hodes, I., Kodysh, J. & Hammerbacher, J. Vaxrank: A computational tool for designing personalized cancer vaccines. *bioRxiv* 142919 (2017). https://doi.org/10.1101/142919
2. Saxena, M., Marron, T. U., Kodysh, J., Finnigan, J. P., Gleeson, E. M., Kamphorst, A. O., Tuballes, K., Guo, R., Sabado, R. L., Meseck, M., O'Donnell, T., Sebra, R. P., Parekh, S., Gnjatic, S., Rubinsteyn, A., Hammerbacher, J. & Bhardwaj, N. Personalized cancer vaccine PGV001 in patients with high-risk malignancies: Phase I clinical trial results. *Cancer Discovery* 15(5), 930–947 (2025).
3. Kodysh, J. & Rubinsteyn, A. OpenVax: An open-source computational pipeline for cancer neoantigen prediction. *Methods in Molecular Biology* 2120, 147–160 (2020). https://doi.org/10.1007/978-1-0716-0327-7_10
4. Sahin, U. et al. Personalized RNA mutanome vaccines mobilize poly-specific therapeutic immunity against cancer. *Nature* 547, 222–226 (2017).
5. Ott, P. A. et al. An immunogenic personal neoantigen vaccine for patients with melanoma. *Nature* 547, 217–221 (2017).
6. Saxena, M., Anker, J. F., Kodysh, J. et al. Atezolizumab plus personalized neoantigen vaccination in urothelial cancer: a phase 1 trial. *Nature Cancer* 6(6), 988–999 (2025).
7. Hundal, J., Kiwala, S., McMichael, J., Miller, C. A., Xia, H., Wollam, A. T., Liu, C. J., Zhao, S., Feng, Y.-Y., Graubert, A. P., Wollam, A. Z., Neichin, J., Neveau, M., Walker, J., Gillanders, W. E., Mardis, E. R., Griffith, O. L. & Griffith, M. pVACtools: a computational toolkit to identify and visualize cancer neoantigens. *Cancer Immunology Research* 8(3), 409–420 (2020). https://doi.org/10.1158/2326-6066.CIR-19-0401
8. Vensko, S. P. II, Olsen, K., Bortone, D., Smith, C. C., Chai, S., Beckabir, W., Fini, M., Rubinsteyn, A. & Vincent, B. G. LENS: Landscape of Effective Neoantigens Software. *Bioinformatics* 39(6), btad322 (2023). https://doi.org/10.1093/bioinformatics/btad322
9. Bjerregaard, A.-M., Nielsen, M., Hadrup, S. R., Szallasi, Z. & Eklund, A. C. MuPeXI: prediction of neo-epitopes from tumor sequencing data. *Cancer Immunology, Immunotherapy* 66, 1123–1130 (2017). https://doi.org/10.1007/s00262-017-2001-3
10. Kim, S. et al. Neopepsee: accurate genome-level prediction of neoantigens by harnessing sequence and amino acid immunogenicity information. *Annals of Oncology* 29(4), 1030–1036 (2018). https://doi.org/10.1093/annonc/mdy022
11. Rieder, D. et al. nextNEOpi: a comprehensive pipeline for computational neoantigen prediction. *Bioinformatics* 38(4), 1131–1132 (2022). https://doi.org/10.1093/bioinformatics/btab759
12. Schubert, B. & Kohlbacher, O. Designing string-of-beads vaccines with optimal spacers. *Genome Medicine* 8, 9 (2016). https://doi.org/10.1186/s13073-016-0263-6
13. Dorigatti, E. & Schubert, B. Joint epitope selection and spacer design for string-of-beads vaccines. *Bioinformatics* 36(Suppl 2), i782–i789 (2020). https://doi.org/10.1093/bioinformatics/btaa790
14. Zulkower, V. & Rosser, S. DNA Chisel, a versatile sequence optimizer. *Bioinformatics* 36, 4508–4509 (2020). https://doi.org/10.1093/bioinformatics/btaa558
15. Zhang, H., Zhang, L., Lin, A. et al. Algorithm for optimized mRNA design improves stability and immunogenicity. *Nature* 621, 396–403 (2023). https://doi.org/10.1038/s41586-023-06127-z
16. Reynisson, B., Alvarez, B., Paul, S., Peters, B. & Nielsen, M. NetMHCpan-4.1 and NetMHCIIpan-4.0: improved predictions of MHC antigen presentation by concurrent motif deconvolution and integration of MS MHC eluted ligand data. *Nucleic Acids Research* 48, W449–W454 (2020).
17. O'Donnell, T. J., Rubinsteyn, A. & Laserson, U. MHCflurry 2.0: Improved pan-allele prediction of MHC class I-presented peptides by incorporating antigen processing. *Cell Systems* 11, 42–48 (2020).
18. Rubinsteyn, A. OncoRef: anatomy-aware cancer–testis antigen and normal-tissue reference data across humans, dogs, and mice. *OpenVax / PIRL-UNC* (2026). https://github.com/pirl-unc/oncoref
19. Marcu, A. et al. HLA Ligand Atlas: a benign reference of HLA-presented peptides to improve T-cell-based cancer immunotherapy. *Journal for ImmunoTherapy of Cancer* 9, e002071 (2021).
20. Kunzmann, P. & Hamacher, K. Biotite: a unifying open source computational biology framework in Python. *BMC Bioinformatics* 19, 346 (2018).
21. Fang, L. T. et al. Establishing community reference samples, data and call sets for benchmarking cancer mutation detection using whole-genome sequencing. *Nature Biotechnology* 39, 1151–1160 (2021). https://doi.org/10.1038/s41587-021-00993-6
22. Gardner, H. L. et al. Canine osteosarcoma genome sequencing identifies recurrent mutations in DMD and the histone methyltransferase gene SETD2. *Communications Biology* 2, 266 (2019). https://doi.org/10.1038/s42003-019-0487-2
23. Castle, J. C. et al. Exploiting the mutanome for tumor vaccination. *Cancer Research* 72, 1081–1091 (2012). https://doi.org/10.1158/0008-5472.CAN-11-3722
24. Truex, N. L., Holden, R. L., Wang, B.-Y., Chen, P.-G., Hanna, S., Hu, Z., Shetty, K., Olive, O., Neuberg, D., Hacohen, N., Keskin, D. B., Ott, P. A., Wu, C. J. & Pentelute, B. L. Automated flow synthesis of tumor neoantigen peptides for personalized immunotherapy. *Scientific Reports* 10, 723 (2020). https://doi.org/10.1038/s41598-020-58565-2
25. Gutman, E., Kosaloglu-Yalcin, Z., Peters, B. & Sette, A. PepSySco: predicting the synthesizability of peptides from their amino acid sequence. *ACS Omega* 7(27), 23771–23781 (2022). https://doi.org/10.1021/acsomega.2c02425
26. Wilhelm, M., Zolg, D. P., Graber, M., Gessulat, S., Schmidt, T., Schnatbaum, K., Schwencke-Westphal, C., Seifert, P., Krätzig, N. d. A., Zerweck, J., Knaute, T., Bräunlein, E., Samaras, P., Lautenbacher, L., Klaeger, S., Wenschuh, H., Rad, R., Del Conte, R., Krackhardt, A. M., Reimer, U. & Kuster, B. Deep learning boosts sensitivity of mass spectrometry-based immunopeptidomics. *Nature Communications* 12, 3346 (2021). https://doi.org/10.1038/s41467-021-23713-9
27. Tamás, K., Alberts, M., Laino, T. & Hartrampf, N. Predicting on-resin aggregation in solid-phase peptide synthesis (AI4Aggregation). *Nature Chemistry* (2026). https://doi.org/10.5281/zenodo.14824562
28. Mohapatra, S., Hartrampf, N., Poskus, M., Loas, A., Gómez-Bombarelli, R. & Pentelute, B. L. Deep learning for prediction and optimization of fast-flow peptide synthesis. *ACS Central Science* 6(12), 2277–2286 (2020). https://doi.org/10.1021/acscentsci.0c00979
29. Robinson, N. E. & Robinson, A. B. Prediction of protein deamidation rates from primary and three-dimensional structure. *Proceedings of the National Academy of Sciences* 98(8), 4367–4372 (2001). https://doi.org/10.1073/pnas.071066498
