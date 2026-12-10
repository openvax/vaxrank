# Vaxrank: Multi-Modality Therapeutic Cancer Vaccine Design Across the OpenVax Stack

Evidence-separated antigen admission, self-proteome safety, and multi-modality construct engineering evaluated across seven public cohorts and three species

**Alex Rubinsteyn\*, Julia Kodysh, Isaac Hodes, Tim O'Donnell, John P. Finnigan, Nina Bhardwaj, Jeff Hammerbacher**

*OpenVax; Personalized Immunotherapy Research Lab (PIRL), Lineberger Comprehensive Cancer Center, University of North Carolina at Chapel Hill, Chapel Hill, NC, USA; Tisch Cancer Institute, Icahn School of Medicine at Mount Sinai, New York, NY, USA · \*Correspondence: alex.rubinsteyn@unc.edu*

**December 2026** · **Vaxrank v3.109.0** · [Download Technical Report PDF](assets/technical-report/vaxrank-technical-report.pdf) · [Preprint PDF (Main)](https://github.com/openvax/vaxrank/blob/main/preprint/vaxrank-preprint-main.pdf) · [Preprint PDF (Combined)](https://github.com/openvax/vaxrank/blob/main/preprint/vaxrank-preprint-combined.pdf) · [Benchmark Data](https://github.com/openvax/vaxrank/blob/main/examples/whitepaper/benchmark_results.json)

### Abstract

Therapeutic cancer vaccines must compress noisy, multi-assay patient tumor data into a compact set of immunogenic, tumor-specific, manufacturable synthetic long peptide (SLP) or mRNA constructs. Early neoantigen pipelines conflated variant calling, RNA transcription, MHC presentation, normal-tissue safety, and manufacturing heuristics—creating silent clinical failure modes such as synthesizing untranslated structural junctions, emitting nonexistent single-SNV peptides from split cis-somatic multi-nucleotide variants (MNVs), leaking patient germline variants as neoepitopes, or concatenating antigens across immunogenic neo-junctions.

Here we present **Vaxrank 3.x** (`v3.109.0`), the multi-modality vaccine-design and clinical-reporting engine of the [OpenVax](https://github.com/openvax) ecosystem. Vaxrank enforces strict separation of five scientific claims—(1) genomic alteration or exogenous source identity, (2) sample-specific RNA translation and cis-phasing, (3) proteolytic processing and species-agnostic MHC presentation, (4) fail-closed tumor-specificity admission with germline-aware exact self-proteome/tissue-risk screening, and (5) clinical construct engineering, longitudinal persistence gating, and predictor-free lossless replay—unified behind the `VaccineAntigen` model spanning somatic SNVs, indels, frameshifts, phased haplotypes, structural variants/fusions, viral oncoproteins, cancer–testis antigens (CTAs), ERVs, non-canonical ORFs (ncORFs), and splice isoforms.

Across **eleven reproducible public benchmarks** spanning **seven antigen categories and three species** (`Homo sapiens`, `Canis lupus familiaris`, `Mus musculus`) scored with NetMHCpan 4.2c, Vaxrank validates multi-platform RNA ORF recovery (39/44 Illumina, 30/44 ONT, 3/44 PacBio) and self-trimming (-60.6% to -63.6% non-CTA self-score at 100% target retention) in **Sid (`IPISRC044`)** osteosarcoma while holding out 9 untranslated SV junctions; admits only the complete 98-aa HPV16 E7 ORF (`RAHYNIVTF`, 38.55 nM, `HLA-C*03:04`, preserving L28F) in **SiHa** while holding out 12 partials; separates ONT cDNA `PRDX5 p.F157L` from 0-translation direct RNA in **HCC1395/BL**; ranks 6/7 RNA-translated neoantigens in **COLO829/BL** (`ARHGAP5 p.T437I`, `EMKEKFKKI`, 82.47 nM); collapses split cis-MNVs (`PTBP3 p.P43F`, `KATNA1 p.P241L`), guards unphased same-codon DNA variants (`2/2` skipped), and screens germline `PRC1 p.Y511C` (`GTVCHSPVS`) via patient germline overlays; enforces fail-closed **OncoRef** CTA admission (removing 6/111 `PRAME` and 2/42 `MAGEA4` exact non-CTA self-hits; rejecting `ALB`); validates canine `WLOS_0001` and murine `B16-F10`; eliminates 100% of same-allele SLP collisions (`10 → 0`) across 3 pools; and eliminates 100% of strong mRNA neo-junction epitopes (`2 → 0`) via Held-Karp exact dynamic programming.

### Introduction

Personalized and shared therapeutic cancer vaccines face a sharply asymmetric clinical cost of error. Omitting one marginal candidate rarely compromises a 10–20-antigen vaccine, whereas spending payload capacity on an unexpressed variant, an untranslated structural junction, an unphased single-SNV artifact, or a self-cross-reactive peptide wastes limited synthesis slots and risks off-tumor autoimmune toxicity [1–4].

The original Vaxrank 1.x implementation [1]—developed alongside the Mount Sinai PGV001 clinical peptide vaccine trials [2, 3]—introduced RNA-backed mutant protein assembly (`isovar`) and solid-phase peptide manufacturability scoring for somatic SNVs and short indels. Over the past decade, however, therapeutic cancer vaccine design has expanded dramatically in scope: modern trials combine somatic SNVs, complex indels, frameshifts, phased haplotypes, structural rearrangements, viral oncoproteins, non-canonical ORFs (ncORFs), and shared cancer–testis antigens (CTAs); deploy both multi-pool synthetic long peptides (SLPs) and multi-epitope mRNA constructs with UTR, signal-peptide, trafficking, linker, and codon engineering; and integrate matched-normal coverage auditing, longitudinal multi-biopsy tracking, single-cell tumor clonality, and mass-spectrometry immunopeptidomics [4–10].

Vaxrank 3.x (`v3.109.0`) rebuilds the entire design engine around six architectural principles:

1. **Five separate scientific claims, never conflated.** DNA/source identity (`varcode`), sample-specific RNA translation (`isovar`), MHC presentation and processing (`mhctools`, `topiary`, `hitlist`), tumor-specificity admission and exact self-proteome safety (`oncoref`, `reference_proteome`), and clinical construct design (`peptide`, `peptide_pools`, `mrna`, `mrna_cds`, `construct_audit`) remain distinct, typed records throughout the pipeline.
2. **Unified `VaccineAntigen` data model.** Every antigen modality enters construct design as a `VaccineAntigen` carrying explicit `TargetableMask` amino-acid intervals, `AntigenOrigin` provenance, `RNAFeatureEvidence`, `MatchedNormalObservation` records, and a mandatory `TumorSpecificityAttestation`.
3. **Fail-closed admission and phasing gates.** Non-somatic antigens (`viral`, `CTA`, `ERV`, `splice`, supplied `fusion` assemblies) are never auto-admitted by RNA presence alone. Unphased same-codon somatic variants on DNA-only fallback paths are held out fail-closed rather than emitting ghost single-SNV peptides.
4. **Germline-aware exact self-proteome and normal-tissue safety.** Every candidate peptide is screened against an assembly-matched compact k-mer index spanning all translated host biotypes plus patient germline translations (`GermlineProteomeOverlay`), with CTA-universe exclusion (`occurs_in_non_CTA_reference`) and OncoRef normal-tissue IHC/single-cell risk attribution.
5. **Species-agnostic MHC and construct engineering.** All allele parsing flows through [MHCgnomes](https://github.com/pirl-unc/mhcgnomes) (`HLA`, `H2`, `DLA`, `Mamu`), preserving null alleles (`HLA-A*01:11N`) in provenance while excluding them from prediction. Construct design covers multi-pool SLP formulation, Held-Karp exact DP mRNA antigen-order and linker optimization, DnaChisel and opt-in isolated NVIDIA CodonFM CDS optimization, Biotite independent translation verification, and non-mutating whole-construct half-life and cleavage auditing (`vaxrank audit`).
6. **Lossless native persistence and predictor-free replay.** Runs persist a typed `EpitopeDataset` (`candidate_predictions.tsv` + metadata + SHA-256 receipts) enabling completely offline report rendering (`--input-epitopes`), policy comparison (`vaxrank compare`), and construct replay without re-running MHC predictors.

## The OpenVax Stack and Typed Interfaces

*Architecture*

Vaxrank sits at the top of a modular, versioned OpenVax software stack in which each library owns a narrow scientific contract (Figure 1; Table 1). Improvements in variant consequence modeling, RNA phasing, MHC nomenclature, immunopeptidomics, or normal-tissue safety propagate into Vaxrank through typed Python interfaces without duplicating domain heuristics.

![OpenVax Software Architecture and Typed Data Handoffs into Vaxrank](assets/technical-report/figures/fig1_openvax_stack.svg)

*Figure 1. OpenVax software architecture and typed data handoffs into Vaxrank v3.109.0. Four layers separate reference/evidence atlases, variant/RNA reconstruction, species-agnostic immunogenicity scoring, and multi-modality vaccine construct design and auditing.*

**Table 1.** OpenVax software stack and tested library versions in the Vaxrank `v3.109.0` benchmark snapshot.

| Layer | Library | Tested Version | Primary Responsibility & Typed Handoff to Vaxrank |
| :--- | :--- | :--- | :--- |
| **Reference & Evidence** | [PyEnsembl](https://github.com/openvax/pyensembl) | `2.44.7` | Assembly-matched Ensembl GTF/FASTA annotations, transcripts, and full-proteome k-mer references (`GRCh38`, `GRCm38`, `CanFam3.1`). |
| **Reference & Evidence** | [OncoRef](https://github.com/pirl-unc/oncoref) | `1.64.1` | Multi-species `CTA = CA ∩ RA` specificity classifications, normal-tissue safety tiers, and HPA IHC / single-cell profiles across HPA, GTEx, TCGA, TARGET, and Beat AML. |
| **Reference & Evidence** | [Hitlist](https://github.com/openvax/hitlist) | `2.99.0` | Curated mass-spectrometry immunopeptidomics evidence (HLA Ligand Atlas, Abelin MAPTAC Class II, cancer elutions) with allele-attribution and intervention/elution condition provenance. |
| **Reference & Evidence** | [ORFdata](https://github.com/pirl-unc/orfdata) & [Osteosarc](https://github.com/iskandr/osteosarc) | `0.63.5` / `0.15.15` | Non-canonical ORF (ncORF/uORF) catalogs (`varcode.bind_orf_reference`) and checksummed public Sid osteosarcoma (`sid-osteosarc`) regional read cohorts. |
| **Reference & Evidence** | [PirlyGenes](https://github.com/openvax/pirlygenes) & [DataCache](https://github.com/openvax/datacache) | `6.4.5` / `1.38+` | Tumor/normal reference expression matrices, cohort proxy lookups, and SHA-256 verified cache management. |
| **Variant & RNA** | [Varcode](https://github.com/openvax/varcode) | `14.7.2` | Somatic SNV/indel/SV consequence modeling (`EffectCandidate`, `MutantTranscript`), cis-haplotype collapse (`collapse_cis=True`, `effect.refine()`), `GermlineContext`, and opt-in DNA-only fallback. |
| **Variant & RNA** | [Isovar](https://github.com/openvax/isovar) | `1.107.7` | Tumor RNA-seq read assembly, co-somatic & germline phasing (`variant_orfs`), bundled ncORF screening, `viral-rna` ORF discovery, and fusion/SV junction verification. |
| **Immunogenicity** | [MHCgnomes](https://github.com/pirl-unc/mhcgnomes) | `3.103.6` | Species-agnostic MHC allele parsing, normalization, and expressed-vs-null allele boundaries (`HLA`, `DLA`, `H2`, `Mamu`). |
| **Immunogenicity** | [MHCtools](https://github.com/openvax/mhctools) | `4.14.6` | Predictor wrappers for NetMHCpan 4.2, NetMHCIIpan, MHCflurry (`2.5.38`), MixMHCpred, and Pepsickle cleavage inference. |
| **Immunogenicity** | [Topiary](https://github.com/openvax/topiary) | `5.128.0` | Declarative scoring/filtering DSL (`affinity`, `presentation`, `cleavage`, `foreignness`), cached contextual scans, whole-peptide half-life (`predict_from_named_peptides`), and zero-DataFrame scalar `peptide_properties()`. |
| **Vaccine Design** | **Vaxrank** | `3.109.0` | Unified antigen admission, germline-aware self-proteome & IHC safety gating, longitudinal/scRNA tracking, multi-pool SLP & Held-Karp DP mRNA assembly (DnaChisel/CodonFM/Biotite), `vaxrank audit`, clinical reports, and lossless replay. |

## Multi-Dataset Benchmarks Across Seven Antigen Categories and Three Species

*Results*

To evaluate Vaxrank end-to-end across realistic tumor biology and safety boundaries, we executed **eleven reproducible benchmark modules** via `examples/whitepaper/run_benchmarks.py` on **Vaxrank `3.109.0`** with **NetMHCpan 4.2c** (9-mers for human and canine; 8–9-mers for murine `H2-K*b`/`H2-D*b`), covering six public cancer datasets plus an OncoRef shared-CTA admission panel across three species (Table 2; Figure 2).

**Table 2.** Public cancer datasets, species assemblies, and MHC genotype provenance evaluated in the Vaxrank `v3.109.0` benchmark suite.

| Benchmark | Antigen Category | Species & Assembly | Primary Data Source | MHC Alleles & Provenance |
| :--- | :--- | :--- | :--- | :--- |
| **Sid (`IPISRC044`)** | SNV, Indel, Frameshift, Phased Haplotype, Fusion/SV Audit | Human (`GRCh38`) | [AWS Open Data `sid-osteosarc` (CC0)](https://registry.opendata.aws/sid-osteosarc/) via `osteosarc` | Patient clinical Class I (5 expressed alleles; clinical null `HLA-A*01:11N` explicitly unpredicted) |
| **SiHa (`GSM4785628`)** | Viral Oncoprotein (HPV16 E7) | Human (`GRCh38`) + HPV16 | [GEO GSM4785628](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4785628) / [SRA SRR12650977](https://www.ncbi.nlm.nih.gov/sra/SRR12650977) via `isovar` | `HLA-A*24:02`, `HLA-B*40:02`, `HLA-C*03:04` (Cellosaurus `CVCL_0032`, homozygous) |
| **HCC1395/BL** | Matched-Normal Somatic SNV (ONT cDNA vs Direct RNA) | Human (`GRCh38`, Ensembl 93) | SEQC2 truth VCF + `PRJNA934933` (`SRR23456710`, `SRR23456709`); proteogenomics [11] | `HLA-A*29:02`, `HLA-B*08:01`, `HLA-B*45:01`, `HLA-C*06:02`, `HLA-C*07:01` (`CVCL_1249`) |
| **COLO829/BL** | Matched-Normal Somatic SNV, Cis-MNV, & Germline Overlay | Human (`GRCh38`, Ensembl 93) | SMaHT truth VCF + CCLE RNA `SRR8615617` (`PTBP3`, `KATNA1`, `PRC1` phasing/germline) | `HLA-A*01:01`, `HLA-B*08:01`, `HLA-B*40:02`, `HLA-C*03:04`, `HLA-C*07:06` (`CVCL_1137`) |
| **Canine `WLOS_0001`** | Cross-Species Somatic SNV (`TP53`) | Dog (`CanFam3.1`, Ensembl 98) | Gardner et al. (2019) [12], tumor RNA `SRR8691780` | Illustrative `DLA-88*501:01`, `DLA-88*034:01` (*native DLA unpublished; TP53-only self reference*) |
| **Mouse `B16-F10`** | Murine Somatic SNV & Frameshift | Mouse (`GRCm38`, Ensembl 93) | Castle et al. (2012) [13] fixture (`tests/data/b16.f10`) | `H2-K*b`, `H2-D*b` (C57BL/6 H-2b haplotype) |
| **OncoRef CTA Panel** | Shared Self / Cancer–Testis Antigens (CTA) | Human (`GRCh38`, Ensembl 93) | OncoRef `1.64.1` (HPA, GTEx, TCGA, TARGET, Beat AML) | Illustrative HLA-I panel (`HLA-A*02:01`, `HLA-A*24:02`, `HLA-B*07:02`; cutoff `5.0 TPM`) |

![Cross-Dataset Antigen Admission and Fail-Closed Evidence Gating](assets/technical-report/figures/fig2_cross_dataset_funnel.svg)

*Figure 2. Cross-dataset antigen admission and fail-closed evidence gating across public cancer benchmarks. Green bars show RNA- or source-verified admitted targets; hatched gray bars show candidates explicitly held out or rejected by untranslated, partial-ORF, low-expression, or non-canonical safety gates.*

### Sid (`IPISRC044`) human osteosarcoma: multi-platform ORFs and selection policies

The public CC0 Sid osteosarcoma corpus exercises Vaxrank across multi-platform sequencing and named selection policies (Figure 3):

- **Cross-platform RNA ORF audit (44 loci × 164 catalogued products; 6,197 completed rows):** Illumina bulk/single-cell libraries (134 completed products) recover alternate RNA evidence for 41/44 loci and validated local protein windows for **39/44** (37 exact, 6 non-exact across products). ONT long reads (6 completed products) recover alt evidence for 36/44 and validated protein windows for **30/44** (29 exact, 1 non-exact). The single genomic-coordinate PacBio product recovers **3/44**. Libraries and platforms are never pooled as biological replicates because preparation chemistry, depth, and deduplication differ fundamentally across assays.
- **Complex-variant admission vs. structural-variant holdouts:** Twelve RNA-verified complex antigens—spanning in-frame deletions (`GTF3C5`, `RNF213`), assembly-dependent frameshifts (`TECPR1`, `GLIS3`, `KTN1`), RNA-phased compound haplotypes (`MAP2`, `NTF3`), long-read phased contexts (`CD109`, `ZNF436`), and multi-transcript loci (`DYNC1H1`, `NAV2`)—pass evidence gating, while **9 structural-variant junctions** (`FOXO3::STRADA/CCDC47`, `PARD3B::CDKN2B`, `AMPH`, `DLG5`, `AFF3`, `KEAP1`, `GABBR1::SLC29A1`, `OTUD7A::FMN1`, and an unnamed chr21 junction) remain explicitly held out (`no_translation`). Two additional pinned fusion cases (`ATP5MG::KMT2A`, `TPST1::CRCP`) validate Vaxrank's junction-spanning `TargetableMask`.
- **Selection policies and self-trimming (7 pinned cases; 6 eligible, `H1-2` excluded by RNA filters):** Across cached NetMHCpan 4.2c, MHCflurry presentation, and Pepsickle cleavage outputs, `openvax-v1` reproduces historical scores with 100% parity. Switching to `presentation-v1` or `presentation-ba-v1` shifts window boundaries on 3 of 6 eligible cases (`DYNC1H1 CeGaT`, `EXOC4 JLF`, `EXOC4 CeGaT`). Enabling **self-trimming (`w = 0.25`)** under `presentation-ba-v1` trims the 30-aa `DYNC1H1` long window to 21 aa (`KHGKRFHATISFDTDTGLKQA`), **reducing non-CTA self-epitope score by 60.6%** (`0.2143 → 0.0844`; and by **63.6%** under `presentation-v1`, `0.4086 → 0.1488`) while retaining **100% of target epitope score**. Pepsickle C-terminal cleavage coverage drops to **5.9%** on the 9-aa `DYNC1H1 minimal` context (vs. 66.3–77.4% on longer windows), explaining why Vaxrank treats cleavage as a context-gated annotation rather than an unconditional ranking filter.

![Sid Human Osteosarcoma Platform Coverage and Selection Policy Benchmarks](assets/technical-report/figures/fig3_sid_platform_and_policies.svg)

*Figure 3. Sid (`IPISRC044`) human osteosarcoma multi-platform RNA ORF recovery (A) and selection-policy self-epitope reduction via self-trimming at 100% target-score retention (B).*

### SiHa (`GSM4785628`) HPV16 E7: sample-derived viral provenance and admission gates

Replaying Isovar's bounded 23-fragment original-read slice of SiHa-1 cervical carcinoma RNA (`isovar viral-rna`) yields **13 viral coding predictions**: 1 complete local 98-aa HPV16 E7 ORF and 12 partial E6/E7/E1 fragments. The sample-derived E7 carries a real **L28F** substitution relative to canonical RefSeq `NP_041326.1` (L28), which Vaxrank preserves verbatim rather than substituting reference sequence. Without an explicit `TumorSpecificityAttestation`, Vaxrank admits **0 of 13** predictions (`rna_is_not_tumor_specificity`). With an explicit viral attestation and `allow_partial=False`, Vaxrank admits **exactly 1 of 13** (the complete 98-aa E7 ORF) and holds out all 12 partial fragments. On SiHa's homozygous Class I genotype (`HLA-A*24:02`, `HLA-B*40:02`, `HLA-C*03:04`), NetMHCpan 4.2c identifies 7 predicted 9-mer epitopes with **0 exact matches** in the human GRCh38 proteome (1 strong binder ≤ 50 nM, 4 binders ≤ 500 nM), led by the canonical HPV16 E7 49–57 epitope **`RAHYNIVTF`** (**IC50 = 38.55 nM**, presentation score **0.6847**, `HLA-C*03:04`).

### HCC1395/BL, COLO829/BL, Canine `WLOS_0001`, and Mouse `B16-F10`

- **HCC1395/BL (SEQC2 + `PRJNA934933` ONT cDNA vs. direct RNA):** On ONT cDNA (`SRR23456710`), Vaxrank reconstructs **`PRDX5 p.F157L`** (`chr11 g.64320895T>C`, 22 alt reads, 6 supporting fragments → `GKVRLLADPTGALGKETDLLLDDSL`, corroborated by proteogenomics [11]) while excluding untranslated `OSTC` (2 alt reads, 0 proteins). Of 17 predicted 9-mers, **8 flanking wild-type 9-mers** are screened out by exact GRCh38 self-proteome matching; the best mutant 9-mer (`LLADPTGAL`, `HLA-B*08:01`) has **IC50 = 6,518.20 nM** and is properly held out by the default `< 5,000 nM` cutoff (`0 ranked`). On ONT direct RNA (`SRR23456709`), despite 18 alt reads at `PRDX5`, Isovar emits 0 default translations and Vaxrank emits 0 vaccine peptides without silent DNA fallback.
- **COLO829/BL (SMaHT + CCLE `SRR8615617`):** Seven of 8 somatic loci translate in RNA (`ARHGAP5`, `NAXD`, `SEMA4C`, `EPB41L2`, `SMG5`, `TNPO1`, `SYT14`) while `SH3BP4` and a cross-sample 0-RNA control remain excluded. Six of 7 RNA-translated variants produce `< 5,000 nM` NetMHCpan 9-mers, led by **`ARHGAP5 p.T437I`** (`337 alt reads`, `229 fragments`, **`EMKEKFKKI`**, `HLA-B*08:01`, **IC50 = 82.47 nM**, presentation **0.8804**, combined score `15.26`), followed by `NAXD p.P205S` (`VLTSNHVEF`, 834.67 nM), `SEMA4C p.R407W`, `EPB41L2 p.P568S`, `SMG5 p.P549L`, and `SYT14 p.S682F`. Across 22 predicted window epitopes, 11 flanking self 9-mers are screened out and 11 mutant non-self 9-mers are retained.
- **Canine `WLOS_0001` (`CanFam3.1` / Ensembl 98):** From Gardner et al.'s matched-normal `TP53` call (`5:32563056 G>A`) and tumor RNA `SRR8691780`, Vaxrank reconstructs `RPILTIITLEDSSGNVLGRNSFEVCVCACPGRDRRTEEENFHKKGEPCP` (`297 alt / 107 ref` reads). Scoring on illustrative `DLA-88*501:01` and `DLA-88*034:01` (`mhcgnomes` native DLA parsing) screens out 13 wild-type 9-mers and yields best mutant 9-mer `NSFEVCVCA` (**IC50 = 8,572.35 nM**), properly withheld at `< 5,000 nM`.
- **Mouse `B16-F10` (`GRCm38` / Ensembl 93, `H2-K*b`, `H2-D*b`):** Across the 5-variant Castle et al. fixture [13], unexpressed loci are filtered out and NetMHCpan 4.2c ranks **`Phip p.T441N`** (`17 alt reads`, 8-mer **`VIHAVNNM`** on `H2-K*b`, **IC50 = 470.34 nM**, presentation `0.4871`) ahead of **`Wdr13 p.S460I`** (`25 alt reads`, 9-mer `SAPVLDVIV` on `H2-D*b`, presentation `0.5371`).

### OncoRef CTA admission and exact non-CTA self-proteome enforcement

Evaluating seven shared-antigen cases against OncoRef `1.64.1` (`5.0 TPM` threshold) exercises all four safety outcomes (Table 3; Figure 4). Even after excluding all **2,698** OncoRef CTA source genes from self-reference screening, Vaxrank's exact non-CTA human proteome k-mer screen still removes **6 of 111 `PRAME` 9-mers** and **2 of 42 `MAGEA4` 9-mers** that occur verbatim in non-CTA normal human proteins—demonstrating why sequence-level self-screening remains indispensable even for canonically restricted CTAs.

**Table 3.** OncoRef CTA admission outcomes and exact non-CTA self-proteome screening (`HLA-A*02:01`, `HLA-A*24:02`, `HLA-B*07:02`; `5.0 TPM` threshold).

| Gene | Tumor TPM | OncoRef Status | Gate Outcome | Rationale Code | Best Non-CTA Epitope & Self Hits Removed |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`PRAME`** | `25.0` | `canonical_default` | **Admitted** | `cta_canonical_expression_pass` | **`NLTHVLYPV`** (`6.66 nM`, `A*02:01`); **6/111** 9-mers screened out |
| **`MAGEA4`** | `25.0` | `canonical_default` | **Admitted** | `cta_canonical_expression_pass` | **`KVLEHVVRV`** (`13.34 nM`, pres `0.9884`, `A*02:01`); **2/42** screened out |
| **`CTAG1B`** | `25.0` | `canonical_default` | **Admitted** | `cta_canonical_expression_pass` | **`RLLEFYLAM`** (`19.21 nM`, `A*02:01`; `APRGPHGGA` `B*07:02` pres `0.7859`); 0/39 |
| **`PRAME`** | `1.0` | `canonical_default` | **Held out** | `cta_expression_below_threshold` | Below quantitative expression threshold |
| **`BIRC5`** | `25.0` | `excluded_normal_expression` | **Held out** | `cta_noncanonical_held_out` | Held for clinical review (normal-tissue expression) |
| **`CTAG2`** | `25.0` | `excluded_somatic_leak` | **Held out** | `cta_noncanonical_held_out` | Held for clinical review (somatic-leak review gate) |
| **`ALB`** | `25.0` | Not in CTA universe | **Rejected** | `not_in_oncoref_cta_universe` | Fail-closed `CTAAdmissionError` |

![Cross-Category Epitope Affinity Landscape and Exact Self-Proteome Safety Filtering](assets/technical-report/figures/fig4_epitope_landscape.svg)

*Figure 4. Cross-category NetMHCpan 4.2c top non-self epitope affinity landscape (A) and exact host self-proteome filtering across all predicted window epitopes (B).*

## Multi-Modality Construct Engineering: SLP Pools, Joint mRNA Optimization, and Whole-Construct Audits

*Results*

Selecting ranked antigens is only half of clinical vaccine manufacturing. Synthesized peptide vaccines must be partitioned across anatomical injection pools to avoid MHC-loading competition and disulfide cross-linking, while concatenated mRNA vaccines must avoid creating immunogenic chimeric neo-junctions and synthesis-blocking nucleotide motifs (Figure 5; Table 4).

![Multi-Modality Construct Engineering: SLP Formulation Pooling and Joint mRNA Junction Optimization](assets/technical-report/figures/fig5_construct_design_and_pooling.svg)

*Figure 5. Multi-modality construct engineering on COLO829 and admitted CTA antigens. (A) Multi-pool SLP formulation eliminates same-MHC-allele binder pairs (`10 → 0`) and disperses cysteine-containing peptides (`3 → 1`) by 3 pools. (B) Held-Karp exact DP joint antigen-order and per-junction linker optimization eliminates strong neo-junction binders (`2 → 0`) and halves total mild+strong junction binders (`4 → 2`) on a 5-antigen FixVac-style mRNA construct.*

### Multi-pool SLP formulation and scalar `topiary.peptide_properties`

Partitioning **9 assembled 25-aa SLPs** (the 6 ranked COLO829 somatic SLPs plus the top 25-aa windows of admitted `PRAME`, `MAGEA4`, and `CTAG1B`) with `PeptidePoolPolicy` across 1 to 4 injection pools demonstrates rapid elimination of formulation collisions (Table 4). Moving from 1 pool to 2 pools cuts same-MHC-allele binder pairs by **70%** (`10 → 3`) with tight GRAVY (`0.11`) and net-charge (`0.04`) balance; moving to 3 pools eliminates **100%** of same-allele pairs (`10 → 0`) and reduces maximum cysteine-containing peptides per pool from **3 to 1** (eliminating intra-pool disulfide pairing). Per-peptide manufacturability scoring (`ManufacturabilityScores.from_amino_acids`) delegates directly to Topiary `5.128.0`'s pure-Python scalar `peptide_properties()` helper, achieving **9/9 exact parity** with vectorized DataFrame batch evaluation with zero DataFrame allocation overhead.

**Table 4.** Multi-pool SLP formulation sweep on 9 COLO829 + admitted CTA 25-mer constructs (`PeptidePoolPolicy` defaults, pH 7.0).

| Pools | Constructs | Same-Allele Pairs (1-Pool → Partitioned) | Max Cys / Pool | GRAVY / Charge Spread |
| :--- | :--- | :--- | :--- | :--- |
| `1` | `9` | `10 → 10` (0% reduction) | `3` | `0.000` / `0.000` (baseline) |
| `2` | `9` | `10 → 3` (**-70%**) | `2` | `0.110` / `0.040` |
| `3` | `9` | `10 → 0` (**-100%**) | `1` | `0.110` / `0.350` |
| `4` | `9` | `10 → 0` (**-100%**) | `1` | `0.540` / `0.500` |

### Joint mRNA antigen-order and linker optimization, CDS QC, and CodonFM

Assembling the top 5 ranked COLO829 somatic antigens (`ARHGAP5`, `NAXD`, `SEMA4C`, `EPB41L2`, `SMG5`) into a FixVac-style concatenated mRNA construct (`tPA` signal peptide + 5 antigens + linkers + `HLA_B` MITD + `HBB` 5' UTR + tandem `HBB_FI` 3' UTR + 120-nt poly(A)) under NetMHCpan 4.2c reveals why joint optimization outperforms linker swapping alone:

- **Shared `(G4S)2` linker in ranked order:** creates **2 strong** (≤ 0.5% rank) and **4 total mild+strong** (≤ 2.0% rank) chimeric neo-junction 9-mers across antigen and trafficking boundaries.
- **Per-junction linker swap in fixed order:** retains **2 strong** and **4 mild+strong** binders because fixed antigen adjacency constrains the boundary flanking residues.
- **Joint Held-Karp exact DP (`optimize_order=True`, `optimize_linkers=True`):** reorders the 5 antigens (`SMG5`, `SEMA4C`, `NAXD`, `EPB41L2`, `ARHGAP5`) and selects per-junction linkers (`AAA`, `G3S`, `G3S`, `G3S`, `G3S`), **eliminating 100% of strong neo-junction binders (`2 → 0`)** and cutting total mild+strong junction binders by **50% (`4 → 2`)**.
- **CDS sequence QC and independent Biotite verification:** The resulting `1,107 nt` mRNA (`669 nt` CDS / `222 aa` encoded protein) passes independent Biotite reverse-complement/translation verification (`validate_translated_construct`), with **0 T7 terminators**, **0 synthesis flags**, uridine fraction **11.96%** (`UU = 6`), max homopolymer **6 nt**, GC **70.6%** (windowed 44–86%), and CAI **1.000**. For expression-tuned mRNA design beyond DnaChisel, Vaxrank `v3.108+` also provides an opt-in isolated subprocess backend (`--mrna-codon-method codonfm`) supporting all six published NVIDIA Encodon checkpoints (`80m` through `5b-cdwt`) in `rerank` and `iterative` modes with strict amino-acid translation verification.

### Whole-construct safety, cleavage, and half-life auditing (`vaxrank audit`)

Separating construct auditing from biological ranking prevents uncalibrated pharmacokinetic heuristics from distorting epitope selection. Running `audit_construct_sequence` (`vaxrank audit`) on the top 3 assembled 25-aa COLO829 SLPs (`peptide_001_ARHGAP5_SNV`, `peptide_002_NAXD_SNV`, `peptide_003_SEMA4C_SNV`) returns `predictions_returned` (`17` 9-mer ligands assessed across each complete final construct) while explicitly recording all three proteolytic compartments (`proteasomal`, `extracellular_serum`, `endolysosomal`) in `unassessed_processing_compartments` until site-resolved `CleavageProfile` observations are supplied. Optional whole-peptide serum/blood half-life prediction integrates cleanly through Topiary's allele-free `predict_from_named_peptides` interface (`vaxrank/construct_half_life.py`) with zero default biological ranking weight.

## Genomic Phasing, Germline Proteome Safety, and Assay-Honest Clinical Evidence

*Results*

Four recurrent clinical failure modes in cancer vaccine pipelines arise upstream or downstream of MHC prediction: split cis-somatic MNVs, unphased same-codon variants, patient germline polymorphisms absent from the reference genome, and underpowered normal or follow-up biopsies collapsed to zero (Figure 6).

![Genomic Phasing, Germline Proteome Overlay, and Assay-Honest Clinical Evidence Gating](assets/technical-report/figures/fig6_phasing_germline_and_longitudinal.svg)

*Figure 6. Genomic phasing, germline self-proteome screening, and assay-honest clinical evidence states. (A) Real COLO829 cis-MNVs (`PTBP3`, `KATNA1`), fail-closed DNA-only unphased same-codon guard, and patient germline `PRC1 p.Y511C` self-screening. (B) Matched-normal coverage adequacy and longitudinal persistence states explicitly separate adequate zero from low-coverage or unassessed libraries.*

- **Cis-somatic MNV collapse (`COLO829 PTBP3` and `KATNA1`):** Standard VCF callers emit adjacent UV-induced dipyrimidine substitutions as two separate SNV rows. On `PTBP3` (`chr9:112297849 G>A` + `chr9:112297850 G>A`), independent annotation predicts two nonexistent ghost substitutions (`p.P43L`, `p.P43S`); Vaxrank + Varcode `14.7.2` (`collapse_cis=True`, `top_collapsed_effect_for_variant`) collapses both records into **1 joint entry** (`p.P43F`). On `KATNA1` (`chr6:149603275 G>A` + `chr6:149603276 G>A`), cis collapse eliminates the ghost `p.P241S` call and emits the true `p.P241L` protein sequence with an exact cis-aware wild-type comparator.
- **Unphased same-codon fail-closed guard:** When two somatic variants land in the same coding codon on a DNA-only/fallback path without molecular phasing (`reconcile_cis_somatic_isovar_results(..., allow_dna_only_fallback=True)`), Vaxrank skips **2/2** unphased variants (`0` ghost peptides emitted) and emits an explicit warning rather than fabricating single-SNV peptides.
- **Patient germline self-proteome overlay (`COLO829 PRC1 p.Y511C`):** On `PRC1` (`chr15:90970444 T>C`), the germline-translated 9-mer `GTVCHSPVS` is absent from canonical GRCh38 (`ReferenceProteome.contains("GTVCHSPVS") == False`), causing reference-only pipelines to misclassify patient self as foreign. Attaching `GermlineProteomeOverlay.from_variants([germ])` catches `GTVCHSPVS` (`True`) without mutating the shared Ensembl cache while preserving the compound somatic neoepitope `PIFEGTVCH` (`False`).
- **Matched-normal coverage adequacy and longitudinal persistence (`v3.95–3.107`):** `summarize_normal_assessment` and `adjudicate_somatic_attestation_with_normal` strictly distinguish `0/45x` normal DNA (`zero_alt_adequate_coverage`, `admitted`, 0 flags) from underpowered `0/4x` normal DNA (`low_coverage`, explicit `matched_normal_dna_low_coverage` review flag) and `4/50x` normal alt support (`observed_alt_support`, automatically `held_out`). Across longitudinal biopsies (`summarize_observations`), persistent `ARHGAP5_SNV` (`T0=0.88 → T2=0.81`) is separated from site-matched adequately powered loss (`SMG5_SNV`, `T0=0.42 → T2=0.0` at `60x`), while qualitative detection with unknown CCF followed by an underpowered `0/3x` biopsy (`NAXD_SNV`) remains `latest_unassessed` with `presence_only_ccf_unknown=True` and `region_mean=None`—never silently acquiring a false CCF of `0.0`.

## Discussion and Scientific Limitations

*Discussion*

Vaxrank 3.x demonstrates that rigorous scientific boundaries—separating genomic alteration, RNA translation, MHC presentation, normal-tissue safety, and manufacturing—can be engineered into a fast, reproducible, multi-species vaccine-design engine without sacrificing clinical usability. At the same time, four fundamental scientific limitations must remain front and center in clinical review:

1. **In silico presentation is not T-cell immunogenicity.** Predicted MHC affinity (`IC50`), eluted-ligand presentation scores, Hitlist MS observations, and proteasomal cleavage annotations enrich for presented pMHC complexes but do not establish TCR repertoire availability, priming efficiency, or tumor lysis.
2. **RNA read support is not protein copy number or clonal uniformity.** Short-read RNA depth reflects library preparation, tumor purity, and nonsense-mediated decay rather than steady-state protein abundance; direct DNA CCF clonality (`--tumor-purity`, `--cn-segments`), tumor single-cell expression (`scrna_tumor`), and MHC/APM-loss screening (`apm_variants`, `mhc_expression`) should be integrated whenever available.
3. **Reference and genotype completeness govern safety claims.** Exact self-proteome screening is bounded by the supplied assembly-matched annotation and patient germline VCF (for instance, the compact canine `WLOS_0001` fixture screens only three `TP53` transcripts, and non-human or Class II binding models remain less densely trained than human Class I models).
4. **Pharmacokinetic and expression models remain advisory.** Whole-construct serum half-life estimates and deep codon language models (CodonFM) are valuable formulation and expression aids, but neither replaces empirical stability, solubility, or protein-expression validation.

## Detailed Methods

*Methods*

### Unified antigen data model and admission contracts

Every antigen source—VCF + RNA BAM (`isovar`), DNA-only fallback (`varcode`), LENS/pVACseq/Exacto external reports, viral RNA ORFs, OncoRef CTAs, or native `EpitopeDataset` archives—normalizes onto `VaccineAntigen` (`vaxrank/vaccine_antigen.py`). `TargetableMask` records zero-based, half-open amino-acid intervals carrying tumor-targetable sequence (mutated residues for SNVs/indels/frameshifts, junction-spanning spans for SVs/fusions, and full coding spans for admitted viral/CTA ORFs). `TumorSpecificityAttestation` records status (`admitted`, `held_out`, `overridden`), evidence kind, source provenance, and quantitative `TumorSpecificityEvidence` records.

### Scoring DSL, self-proteome indexing, and FASTA/replay contracts

Epitope filtering and scoring execute through Topiary `5.128.0`'s declarative DSL (`vaxrank/epitope_dsl.py`), supporting named policies (`openvax-v1`, `presentation-v1`, `presentation-ba-v1`, `presentation-ba-cterm-v1`) and Hitlist `2.3+` MS provenance gating. Exact host self-screening builds a compact k-mer index (`vaxrank/reference_proteome.py`) across all translated biotypes of the assembly-matched Ensembl release, optionally augmented by `GermlineProteomeOverlay` (patient germline translations) and `orfdata` bundled ncORFs without mutating shared caches. Construct antigen identifiers (`vaxrank/vaccine_library.py`, `vaxrank/assembly_antigens.py`) use a unified space- and parenthesis-free grammar (`GENE_SNV`, `GENE_SNV_1:100_A>T`, `XAGE1A_CTA/XAGE1B_CTA`, `SVGENE_SV_BND`) with `;`-delimited FASTA header fields (`antigens=`, `genes=`) across both peptide and mRNA writers, while `vaxrank/construct_replay.py` preserves offline checksum-verified replay of both current and pre-3.108.3 historical native archives.

### Multi-modality construct assembly and optimization

- **Peptide constructs (`vaxrank/peptide.py`, `vaxrank/peptide_pools.py`):** Support SLP (`mutation_spanning`), minimal-epitope, and concatenated multi-epitope modes. Multi-pool partitioning minimizes a deterministic weighted objective over same-MHC-allele competitor pairs (strong ≤ 0.5% rank weight 3.0, medium ≤ 2.0% rank weight 1.0, allele competition weight 100.0), intra-pool cysteine pairs (weight 10.0), max 7-mer GRAVY variance (weight 2.0), and Henderson-Hasselbalch net-charge variance at formulation pH (weight 1.0) under balanced pool cardinalities.
- **mRNA constructs (`vaxrank/mrna.py`, `vaxrank/junction_swap.py`, `vaxrank/mrna_cds.py`):** Support FixVac/iNeST modular architectures (5' UTR, signal peptide, concatenated antigens with per-junction linkers, MITD trafficking domain, 3' UTR, segmented or unsegmented poly(A)). Joint antigen-order and linker optimization solves exact Held-Karp dynamic programming (`n ≤ 12`, 2-opt/Or-opt above) over precomputed `(antigen_i, linker, antigen_j)` junction neo-epitope costs. CDS optimization supports DnaChisel (GC/uridine/homopolymer/T7/restriction constraints), LinearDesign, and opt-in isolated CodonFM (Encodon `80m`–`5b-cdwt`), followed by independent Biotite translation validation.

<!-- PART: SUPPLEMENT -->

## Supplementary Information

*Supplementary Information*

**Table S1.** Summary of all eleven reproducible benchmark modules in `examples/whitepaper/benchmark_results.json` (`vaxrank 3.109.0`, NetMHCpan 4.2c).

| Module | Benchmark | Primary Quantitative Result | Safety / Audit Contract Verified |
| :--- | :--- | :--- | :--- |
| 1 | Sid (`IPISRC044`) Osteosarcoma | 39/44 ILMN, 30/44 ONT, 3/44 PacBio ORFs; 12 complex admitted; 9 SV held out; -60.6% self-score on self-trim | Platform denominators never pooled; `HLA-A*01:11N` unpredicted; 100% target retention |
| 2 | SiHa (`GSM4785628`) HPV16 E7 | 1/13 complete ORF admitted; `RAHYNIVTF` 38.55 nM (`HLA-C*03:04`); 0 self hits | 0/13 admitted without attestation; 12 partial ORFs held out; L28F preserved |
| 3 | HCC1395/BL ONT cDNA vs dRNA | cDNA `PRDX5 p.F157L` translated (best 6,518.20 nM, 8 self filtered); dRNA 0 ranked | No silent DNA fallback on 0-translation direct RNA |
| 4 | COLO829/BL SMaHT + CCLE RNA | 7/8 translated, 6 ranked; top `ARHGAP5 p.T437I` `EMKEKFKKI` 82.47 nM (pres 0.8804) | `SH3BP4` & 0-RNA cross-sample control excluded; 11/22 self 9-mers screened |
| 5 | Canine `WLOS_0001` `TP53` | 297 alt / 107 ref RNA reads; best `NSFEVCVCA` 8,572.35 nM (`DLA-88*501:01`) | Native `mhcgnomes` DLA parsing; 13/17 self 9-mers screened |
| 6 | Mouse `B16-F10` (`GRCm38`) | 4/5 expressed; top `Phip p.T441N` `VIHAVNNM` 470.34 nM (`H2-K*b`) | Unexpressed control excluded; murine `H2` 8–9-mer support |
| 7 | OncoRef CTA Panel (`1.64.1`) | 3/7 admitted (`PRAME` 6.66 nM, `MAGEA4` 13.34 nM, `CTAG1B` 19.21 nM) | 6/111 `PRAME` & 2/42 `MAGEA4` exact non-CTA self hits removed; `ALB` rejected |
| 8 | Cis-MNV & Germline Safety | `PTBP3 p.P43F`, `KATNA1 p.P241L`; 2/2 unphased DNA skipped; `PRC1` `GTVCHSPVS` caught | Zero ghost single-SNV peptides; germline overlay isolated from shared cache |
| 9 | Multi-Pool SLP & Joint mRNA | 3 pools: `10 → 0` same-allele pairs, `3 → 1` max Cys; mRNA DP: `2 → 0` strong junctions | 9/9 scalar `topiary.peptide_properties` parity; Biotite CDS translation pass |
| 10 | Matched-Normal & Longitudinal | `0/45x` adequate vs `0/4x` low-cov flag vs `4/50x` held out; `NAXD` unknown CCF preserved | Never conflates underpowered or unassessed libraries with zero |
| 11 | Whole-Construct Audit | 3/3 COLO829 SLPs audited (`17` 9-mer ligands each) | Processing compartments explicitly marked unassessed without site-resolved cleavage |

**Table S2.** COLO829/BL top ranked somatic neoantigens (`SMaHT` VCF + `CCLE SRR8615617`, NetMHCpan 4.2c, `HLA-A*01:01`, `HLA-B*08:01`, `HLA-B*40:02`, `HLA-C*03:04`, `HLA-C*07:06`).

| Rank | Gene & Variant Effect | Alt RNA Reads (Fragments) | Best Non-Self 9-mer (Allele) | Affinity IC50 (nM) | Presentation Score |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 1 | `ARHGAP5 p.T437I` | `337` (`229`) | `EMKEKFKKI` (`HLA-B*08:01`) | `82.47` | `0.8804` |
| 2 | `NAXD p.P205S` | `94` (`59`) | `VLTSNHVEF` (`HLA-C*03:04`) | `834.67` | `0.1308` |
| 3 | `SEMA4C p.R407W` | `44` (`29`) | `VGPWWSRPL` (`HLA-C*03:04`) | `1,081.29` | `0.0245` |
| 4 | `EPB41L2 p.P568S` | `165` (`10`) | `LMKDFSGAA` (`HLA-B*08:01`) | `1,281.95` | `0.0140` |
| 5 | `SMG5 p.P549L` | `297` (`201`) | `PPRGRSEAL` (`HLA-B*08:01`) | `1,374.85` | `0.2785` |
| 6 | `SYT14 p.S682F` | `5` (`5`) | `FQMSVSEMS` (`HLA-B*40:02`) | `4,796.30` | `0.0005` |

<!-- PART: APPENDICES -->

## Appendix A: Modality Registry, CLI Contract, and Reproducibility

*Appendix A*

### Single-source modality registry and CLI surfaces

Vaxrank `3.109.0` centralizes vaccine modalities in `vaxrank/modalities.py::known_modalities()` (`peptide`, `mrna`), wired uniformly across argument parsing, construct dispatch, config schema validation, replay identity tracking (including `--mrna-codonfm-model` and `--mrna-codonfm-mode`), `vaxrank compare`, and clinical reporting. Explicit input validation rejects silent no-ops—for example, passing `--num-epitopes-per-vaccine-peptide` on `--input-pvacseq` (where pVACseq supplies no flanking source window, so `source_sequence == peptide` and each construct holds at most one epitope peptide) raises an immediate `ValueError`.

### Reproducing benchmarks, figures, technical report, and snapshot preprint

All benchmark numbers in `examples/whitepaper/benchmark_results.json`, all six vector SVG figures in `docs/assets/technical-report/figures/`, the living Technical Report PDF, and the frozen XeLaTeX snapshot preprint PDFs are deterministically reproducible from the repository:

```bash
# 1. Re-run all 11 benchmarks + 6 vector SVG figures with NetMHCpan 4.2c
python examples/whitepaper/run_benchmarks.py --predictor netmhcpan

# Fast offline CI smoke verification (RandomBindingPredictor, writes to /tmp)
python examples/whitepaper/run_benchmarks.py --offline-smoke --output-dir /tmp/vaxrank-smoke

# 2. Rebuild the living Technical Report PDF (WeasyPrint)
DYLD_FALLBACK_LIBRARY_PATH=/opt/homebrew/lib python scripts/build_technical_report.py

# 3. Rebuild the frozen XeLaTeX snapshot preprint PDFs (main, supplement, combined)
python preprint/build_preprint.py --sync-figures

# 4. Run full lint, static typing, and test verification
./lint.sh && ./test.sh
```

## References

*Back matter*

1. Rubinsteyn, A., Hodes, I., Kodysh, J. & Hammerbacher, J. Vaxrank: A computational tool for designing personalized cancer vaccines. *bioRxiv* 142919 (2017). https://doi.org/10.1101/142919
2. Saxena, M., Marron, T. U., Kodysh, J., Finnigan, J. P., Gleeson, E. M., Kamphorst, A. O., Tuballes, K., Guo, R., Sabado, R. L., Meseck, M., O'Donnell, T., Sebra, R. P., Parekh, S., Gnjatic, S., Rubinsteyn, A., Hammerbacher, J. & Bhardwaj, N. Personalized cancer vaccine PGV001 in patients with high-risk malignancies: Phase I clinical trial results. *Cancer Discovery* (2025).
3. Kodysh, J. & Rubinsteyn, A. OpenVax: An open-source computational pipeline for cancer neoantigen prediction. *Methods in Molecular Biology* 2120, 147–160 (2020). https://doi.org/10.1007/978-1-0716-0327-7_10
4. Sahin, U. et al. Personalized RNA mutanome vaccines mobilize poly-specific therapeutic immunity against cancer. *Nature* 547, 222–226 (2017).
5. Ott, P. A. et al. An immunogenic personal neoantigen vaccine for patients with melanoma. *Nature* 547, 217–221 (2017).
6. Reynisson, B., Alvarez, B., Paul, S., Peters, B. & Nielsen, M. NetMHCpan-4.1 and NetMHCIIpan-4.0: improved predictions of MHC antigen presentation by concurrent motif deconvolution and integration of MS MHC eluted ligand data. *Nucleic Acids Research* 48, W449–W454 (2020).
7. O'Donnell, T. J., Rubinsteyn, A. & Laserson, U. MHCflurry 2.0: Improved pan-allele prediction of MHC class I-presented peptides by incorporating antigen processing. *Cell Systems* 11, 42–48 (2020).
8. Marcu, A. et al. HLA Ligand Atlas: a benign reference of HLA-presented peptides to improve T-cell-based cancer immunotherapy. *Journal for ImmunoTherapy of Cancer* 9, e002071 (2021).
9. Zulkower, V. & Rosser, S. DNA Chisel, a versatile sequence optimizer. *Bioinformatics* 36, 4508–4509 (2020).
10. Kunzmann, P. & Hamacher, K. Biotite: a unifying open source computational biology framework in Python. *BMC Bioinformatics* 19, 346 (2018).
11. SEQC2 / HCC1395 proteogenomics corroboration of `PRDX5 p.F157L`. *PMC12853167* (2026). https://pmc.ncbi.nlm.nih.gov/articles/PMC12853167/
12. Gardner, H. L. et al. Canine osteosarcoma genome sequencing identifies recurrent mutations in DMD and the histone methyltransferase gene SETD2. *Communications Biology* 2, 266 (2019). https://doi.org/10.1038/s42003-019-0487-2
13. Castle, J. C. et al. Exploiting the mutanome for tumor vaccination. *Cancer Research* 72, 1081–1091 (2012). https://doi.org/10.1158/0008-5472.CAN-11-3722
14. Rubinsteyn, A. A multi-modal, anatomy-aware definition of safe cancer–testis antigens across humans, dogs, and mice (OncoRef). *OpenVax / PIRL-UNC* (2026). https://github.com/pirl-unc/oncoref
