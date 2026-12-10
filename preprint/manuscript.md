# Vaxrank: Multi-Modality Therapeutic Cancer Vaccine Design Across the OpenVax Stack

Evidence-separated antigen admission, self-proteome safety, and multi-modality construct engineering evaluated across seven public cohorts and three species

Alex Rubinsteyn*, Julia Kodysh, Isaac Hodes, Tim O'Donnell, John P. Finnigan, Nina Bhardwaj, Jeff Hammerbacher

OpenVax; Personalized Immunotherapy Research Lab (PIRL), Lineberger Comprehensive Cancer Center, University of North Carolina at Chapel Hill, Chapel Hill, NC, USA; Tisch Cancer Institute, Icahn School of Medicine at Mount Sinai, New York, NY, USA

### Abstract

Therapeutic cancer vaccines must compress noisy, multi-assay tumor genomics into a compact set of immunogenic, tumor-specific, manufacturable synthetic long peptide (SLP) or mRNA constructs. Early neoantigen pipelines conflated variant calling, RNA transcription, MHC presentation, normal-tissue safety, and manufacturing heuristics—exposing clinical workflows to silent failure modes such as synthesizing untranslated structural junctions, fabricating nonexistent single-SNV peptides from split cis-somatic multi-nucleotide variants (MNVs), misclassifying patient germline variants as neoepitopes, or concatenating antigens across immunogenic neo-junctions.

Here we present **Vaxrank 3.x** (`v3.109.0`), the multi-modality vaccine-design and clinical-reporting engine of the OpenVax ecosystem. Vaxrank separates five scientific claims—genomic alteration or source identity, sample-specific RNA translation and cis-phasing, proteolytic processing and species-agnostic MHC presentation, fail-closed tumor-specificity admission with germline-aware exact self-proteome screening, and clinical construct engineering with predictor-free lossless replay—unified behind the `VaccineAntigen` model spanning somatic SNVs, indels, frameshifts, phased haplotypes, structural variants/fusions, viral oncoproteins, cancer–testis antigens (CTAs), ERVs, non-canonical ORFs, and splice isoforms.

Across **eleven reproducible public benchmarks** spanning **seven antigen categories and three species** (*Homo sapiens*, *Canis lupus familiaris*, *Mus musculus*) scored with NetMHCpan 4.2c, Vaxrank validates multi-platform RNA ORF recovery (39/44 Illumina, 30/44 ONT, 3/44 PacBio) and self-trimming (-60.6% to -63.6% non-CTA self-score at 100% target retention) in **Sid** osteosarcoma while holding out 9 untranslated SV junctions; admits only the complete 98-aa HPV16 E7 ORF (`RAHYNIVTF`, 38.55 nM) in **SiHa** while holding out 12 partials; separates ONT cDNA `PRDX5 p.F157L` from 0-translation direct RNA in **HCC1395/BL**; ranks 6/7 RNA-translated neoantigens in **COLO829/BL** (`ARHGAP5 p.T437I`, 82.47 nM); collapses split cis-MNVs (`PTBP3 p.P43F`, `KATNA1 p.P241L`), guards unphased same-codon DNA variants (`2/2` skipped), and screens germline `PRC1 p.Y511C` (`GTVCHSPVS`) via patient germline overlays; enforces fail-closed **OncoRef** CTA admission (removing 6/111 `PRAME` and 2/42 `MAGEA4` exact non-CTA self-hits; rejecting `ALB`); validates canine `WLOS_0001` and murine `B16-F10`; eliminates 100% of same-allele SLP collisions (`10 → 0`) across 3 pools; and eliminates 100% of strong mRNA neo-junction epitopes (`2 → 0`) via Held-Karp exact dynamic programming.

### Introduction

Personalized and shared therapeutic cancer vaccines carry a sharply asymmetric clinical cost of error. Omitting one marginal candidate rarely compromises a 10–20-antigen vaccine, whereas committing limited payload capacity to an unexpressed variant, an untranslated structural junction, an unphased single-SNV artifact, or a self-cross-reactive peptide wastes synthesis slots and risks off-tumor autoimmune toxicity [1–4].

The original Vaxrank 1.x release [1], developed alongside the Mount Sinai PGV001 personalized peptide vaccine trials [2, 3], introduced tumor RNA-backed mutant protein reconstruction (`isovar`) and solid-phase manufacturability scoring for somatic SNVs and short indels. Contemporary cancer vaccine clinical programs, however, routinely combine somatic SNVs, complex indels, frameshifts, phased haplotypes, structural rearrangements, viral oncoproteins, non-canonical ORFs (ncORFs), and shared cancer–testis antigens (CTAs); manufacture both multi-pool synthetic long peptides (SLPs) and concatenated mRNA constructs with modular UTRs, signal peptides, trafficking domains, linkers, and codon engineering; and require matched-normal coverage auditing, longitudinal multi-biopsy tracking, single-cell clonality attribution, and immunopeptidomics integration [4–10].

Vaxrank 3.x (`v3.109.0`) re-architects vaccine design around six formal engineering contracts:

- **Five strictly separated scientific claims.** Genomic alteration or exogenous source identity (`varcode`), sample-specific RNA translation and cis-phasing (`isovar`), proteolytic processing and species-agnostic MHC presentation (`mhctools`, `topiary`, `hitlist`), fail-closed tumor-specificity admission and germline-aware exact self-proteome safety (`oncoref`, `reference_proteome`), and clinical construct engineering (`peptide`, `peptide_pools`, `mrna`, `mrna_cds`, `construct_audit`) remain typed, inspectable records from ingestion through clinical reporting.
- **Unified `VaccineAntigen` representation.** Every antigen source enters construct selection as a `VaccineAntigen` carrying explicit half-open `TargetableMask` amino-acid intervals, `AntigenOrigin` provenance, `RNAFeatureEvidence`, `MatchedNormalObservation` records, and a mandatory `TumorSpecificityAttestation`.
- **Fail-closed admission and phasing boundaries.** Non-somatic antigens (`viral`, `CTA`, `ERV`, `splice`, supplied `fusion` assemblies) are never auto-admitted by RNA presence alone. Unphased same-codon somatic variants on DNA-only fallback paths are skipped fail-closed rather than fabricating single-SNV ghost peptides.
- **Germline-aware exact self-proteome and normal-tissue safety.** Every candidate epitope is screened against an assembly-matched compact k-mer index spanning all translated host biotypes plus patient germline translations (`GermlineProteomeOverlay`), with CTA-universe exclusion (`occurs_in_non_CTA_reference`) and OncoRef normal-tissue immunohistochemistry and single-cell risk attribution.
- **Species-agnostic MHC and multi-modality construct engineering.** All MHC allele parsing flows through MHCgnomes (`HLA`, `DLA`, `H2`, `Mamu`), preserving null alleles (`HLA-A*01:11N`) in provenance while excluding them from prediction. Construct engineering spans balanced multi-pool SLP formulation, Held-Karp exact DP mRNA antigen-order and linker optimization, DnaChisel and opt-in isolated NVIDIA CodonFM CDS optimization, Biotite independent translation verification, and non-mutating whole-construct audits (`vaxrank audit`).
- **Lossless native persistence and predictor-free replay.** Every run persists a typed `EpitopeDataset` (`candidate_predictions.tsv` + metadata + SHA-256 receipts) enabling offline report rendering (`--input-epitopes`), policy comparison (`vaxrank compare`), and construct replay without re-running MHC predictors.

## The OpenVax Stack and Typed Interfaces

*Architecture*

Vaxrank sits at the apex of a versioned, modular OpenVax ecosystem in which each library enforces a focused scientific contract (Figure 1; Table 1). Advances in variant consequence modeling, RNA phasing, MHC nomenclature, mass-spectrometry immunopeptidomics, or normal-tissue safety flow into Vaxrank through typed Python interfaces without duplicating domain logic across repositories.

![OpenVax Software Architecture and Typed Data Handoffs into Vaxrank](figures/fig1_openvax_stack.pdf)

*Figure 1. OpenVax software architecture and typed data handoffs into Vaxrank v3.109.0. Four modular layers separate reference/evidence atlases, variant and RNA protein reconstruction, species-agnostic immunogenicity prediction and declarative ranking, and multi-modality construct design, auditing, and lossless replay.*

**Table 1.** OpenVax software stack and tested library versions in the Vaxrank `v3.109.0` frozen benchmark snapshot.

| Layer | Library | Tested Version | Primary Responsibility & Typed Handoff to Vaxrank |
| :--- | :--- | :--- | :--- |
| **Reference & Evidence** | PyEnsembl | `2.44.7` | Assembly-matched Ensembl GTF/FASTA annotations, transcripts, and full-proteome k-mer references (`GRCh38`, `GRCm38`, `CanFam3.1`). |
| **Reference & Evidence** | OncoRef | `1.64.1` | Multi-species `CTA = CA ∩ RA` specificity classifications, normal-tissue safety tiers, and HPA IHC/single-cell profiles across HPA, GTEx, TCGA, TARGET, and Beat AML [14]. |
| **Reference & Evidence** | Hitlist | `2.99.0` | Curated mass-spectrometry immunopeptidomics evidence (HLA Ligand Atlas [8], Abelin MAPTAC Class II, cancer elutions) with allele and elution-condition provenance. |
| **Reference & Evidence** | ORFdata & Osteosarc | `0.63.5` / `0.15.15` | Non-canonical ORF (ncORF/uORF) catalogs (`varcode.bind_orf_reference`) and checksummed public Sid osteosarcoma (`sid-osteosarc`) regional read cohorts. |
| **Reference & Evidence** | PirlyGenes & DataCache | `6.4.5` / `1.38+` | Tumor/normal reference expression matrices, cohort proxy lookups, and SHA-256 verified reference cache management. |
| **Variant & RNA** | Varcode | `14.7.2` | Somatic SNV/indel/SV consequence modeling (`EffectCandidate`, `MutantTranscript`), cis-haplotype collapse (`collapse_cis=True`), `GermlineContext`, and opt-in DNA-only fallback. |
| **Variant & RNA** | Isovar | `1.107.7` | Tumor RNA-seq read assembly, co-somatic & germline phasing (`variant_orfs`), bundled ncORF screening, `viral-rna` ORF discovery, and fusion/SV junction verification. |
| **Immunogenicity** | MHCgnomes | `3.103.6` | Species-agnostic MHC allele parsing, normalization, and expressed-vs-null allele boundaries (`HLA`, `DLA`, `H2`, `Mamu`). |
| **Immunogenicity** | MHCtools | `4.14.6` | Predictor wrappers for NetMHCpan 4.2 [6], NetMHCIIpan, MHCflurry (`2.5.38`) [7], MixMHCpred, and Pepsickle cleavage inference. |
| **Immunogenicity** | Topiary | `5.128.0` | Declarative scoring/filtering DSL (`affinity`, `presentation`, `cleavage`, `foreignness`), cached contextual scans, whole-peptide half-life (`predict_from_named_peptides`), and scalar `peptide_properties()`. |
| **Vaccine Design** | **Vaxrank** | `3.109.0` | Unified antigen admission, germline-aware self-proteome & IHC safety gating, longitudinal/scRNA tracking, multi-pool SLP & Held-Karp DP mRNA assembly (DnaChisel/CodonFM/Biotite), `vaxrank audit`, clinical reports, and lossless replay. |

## Multi-Dataset Benchmarks Across Seven Antigen Categories and Three Species

*Results*

To evaluate Vaxrank end-to-end across clinical biology and fail-closed safety boundaries, we ran **eleven reproducible benchmark modules** via `examples/whitepaper/run_benchmarks.py` on **Vaxrank `3.109.0`** with **NetMHCpan 4.2c** (9-mers for human and canine; 8–9-mers for murine `H2-K*b`/`H2-D*b`), spanning six public cancer datasets and an OncoRef shared-CTA admission panel across three species (Table 2; Figure 2; Supplementary Table S1).

**Table 2.** Public cancer datasets, species assemblies, and MHC genotype provenance evaluated in the Vaxrank `v3.109.0` benchmark suite.

| Benchmark | Antigen Category | Species & Assembly | Primary Data Source | MHC Alleles & Provenance |
| :--- | :--- | :--- | :--- | :--- |
| **Sid (`IPISRC044`)** | SNV, Indel, Frameshift, Phased Haplotype, Fusion/SV Audit | Human (`GRCh38`) | AWS Open Data `sid-osteosarc` (CC0) via `osteosarc` | Clinical Class I (5 expressed alleles; clinical null `HLA-A*01:11N` explicitly unpredicted) |
| **SiHa (`GSM4785628`)** | Viral Oncoprotein (HPV16 E7) | Human (`GRCh38`) + HPV16 | GEO `GSM4785628` / SRA `SRR12650977` via `isovar` | `HLA-A*24:02`, `HLA-B*40:02`, `HLA-C*03:04` (Cellosaurus `CVCL_0032`, homozygous) |
| **HCC1395/BL** | Matched-Normal Somatic SNV (ONT cDNA vs Direct RNA) | Human (`GRCh38`, Ensembl 93) | SEQC2 truth VCF + `PRJNA934933` (`SRR23456710`, `SRR23456709`) [11] | `HLA-A*29:02`, `HLA-B*08:01`, `HLA-B*45:01`, `HLA-C*06:02`, `HLA-C*07:01` (`CVCL_1249`) |
| **COLO829/BL** | Matched-Normal Somatic SNV, Cis-MNV, & Germline Overlay | Human (`GRCh38`, Ensembl 93) | SMaHT truth VCF + CCLE RNA `SRR8615617` (`PTBP3`, `KATNA1`, `PRC1`) | `HLA-A*01:01`, `HLA-B*08:01`, `HLA-B*40:02`, `HLA-C*03:04`, `HLA-C*07:06` (`CVCL_1137`) |
| **Canine `WLOS_0001`** | Cross-Species Somatic SNV (`TP53`) | Dog (`CanFam3.1`, Ensembl 98) | Gardner et al. (2019) [12], tumor RNA `SRR8691780` | Illustrative `DLA-88*501:01`, `DLA-88*034:01` (*native DLA unpublished; TP53-only self reference*) |
| **Mouse `B16-F10`** | Murine Somatic SNV & Frameshift | Mouse (`GRCm38`, Ensembl 93) | Castle et al. (2012) [13] fixture (`tests/data/b16.f10`) | `H2-K*b`, `H2-D*b` (C57BL/6 H-2b haplotype) |
| **OncoRef CTA Panel** | Shared Self / Cancer–Testis Antigens (CTA) | Human (`GRCh38`, Ensembl 93) | OncoRef `1.64.1` (HPA, GTEx, TCGA, TARGET, Beat AML) [14] | Illustrative HLA-I panel (`HLA-A*02:01`, `HLA-A*24:02`, `HLA-B*07:02`; cutoff `5.0 TPM`) |

![Cross-Dataset Antigen Admission and Fail-Closed Evidence Gating](figures/fig2_cross_dataset_funnel.pdf)

*Figure 2. Cross-dataset antigen admission and fail-closed evidence gating across public cancer benchmarks. Green bars show RNA- or source-verified admitted targets; hatched gray bars show candidates explicitly held out or rejected by untranslated, partial-ORF, low-expression, or non-canonical safety gates.*

### Sid (`IPISRC044`) human osteosarcoma: multi-platform ORFs and selection policies

The CC0 Sid osteosarcoma corpus evaluates multi-platform RNA reconstruction, complex-variant admission, and named selection policies (Figure 3):

- **Cross-platform RNA ORF audit (44 loci × 164 catalogued products; 6,197 completed rows):** Illumina bulk/single-cell libraries (134 completed products) recover alternate RNA evidence for 41/44 loci and validated local protein windows for **39/44** (37 exact, 6 non-exact across products). ONT long reads (6 completed products) recover alt evidence for 36/44 and validated protein windows for **30/44** (29 exact, 1 non-exact). The single genomic-coordinate PacBio product recovers **3/44**. Libraries and platforms are never pooled into shared denominators because preparation chemistry, depth, and deduplication differ fundamentally across assays.
- **Complex-variant admission vs. structural-variant holdouts:** Twelve RNA-verified complex antigens—spanning in-frame deletions (`GTF3C5`, `RNF213`), assembly-dependent frameshifts (`TECPR1`, `GLIS3`, `KTN1`), RNA-phased compound haplotypes (`MAP2`, `NTF3`), long-read phased contexts (`CD109`, `ZNF436`), and multi-transcript loci (`DYNC1H1`, `NAV2`)—pass evidence gating, while **9 structural-variant junctions** (`FOXO3::STRADA/CCDC47`, `PARD3B::CDKN2B`, `AMPH`, `DLG5`, `AFF3`, `KEAP1`, `GABBR1::SLC29A1`, `OTUD7A::FMN1`, and an unnamed chr21 junction) remain explicitly held out (`no_translation`). Two additional pinned fusion cases (`ATP5MG::KMT2A`, `TPST1::CRCP`) exercise junction-spanning `TargetableMask` intervals.
- **Selection policies and self-trimming (7 pinned cases; 6 eligible, `H1-2` excluded by RNA filters):** Across cached NetMHCpan 4.2c, MHCflurry presentation, and Pepsickle cleavage outputs, `openvax-v1` reproduces historical scores with 100% parity. Switching to `presentation-v1` or `presentation-ba-v1` shifts window boundaries on 3 of 6 eligible cases (`DYNC1H1 CeGaT`, `EXOC4 JLF`, `EXOC4 CeGaT`). Enabling **self-trimming (`w = 0.25`)** under `presentation-ba-v1` trims the 30-aa `DYNC1H1` long window to 21 aa (`KHGKRFHATISFDTDTGLKQA`), **reducing non-CTA self-epitope score by 60.6%** (`0.2143 → 0.0844`; and by **63.6%** under `presentation-v1`, `0.4086 → 0.1488`) while retaining **100% of target epitope score**. Pepsickle C-terminal cleavage coverage drops to **5.9%** on the 9-aa `DYNC1H1 minimal` context (versus 66.3–77.4% on longer windows), explaining why Vaxrank treats cleavage as a context-gated annotation rather than an unconditional ranking filter.

![Sid Human Osteosarcoma Platform Coverage and Selection Policy Benchmarks](figures/fig3_sid_platform_and_policies.pdf)

*Figure 3. Sid (`IPISRC044`) human osteosarcoma multi-platform RNA ORF recovery across Illumina, ONT, and PacBio products (A) and selection-policy self-epitope reduction via self-trimming at 100% target-score retention (B).*

### SiHa (`GSM4785628`), HCC1395/BL, COLO829/BL, Canine `WLOS_0001`, and Mouse `B16-F10`

- **SiHa (`GSM4785628`) HPV16 E7:** Replaying Isovar's bounded 23-fragment original-read slice of SiHa-1 cervical carcinoma RNA (`isovar viral-rna`) produces **13 viral coding predictions**: 1 complete 98-aa HPV16 E7 ORF (carrying the real sample **L28F** substitution relative to canonical RefSeq `NP_041326.1`) and 12 partial E6/E7/E1 fragments. Without a `TumorSpecificityAttestation`, Vaxrank admits **0 of 13** (`rna_is_not_tumor_specificity`). With an explicit viral attestation and `allow_partial=False`, Vaxrank admits **exactly 1 of 13** (the complete 98-aa E7 ORF) and holds out all 12 partials. On SiHa's homozygous Class I genotype (`HLA-A*24:02`, `HLA-B*40:02`, `HLA-C*03:04`), NetMHCpan 4.2c identifies 7 predicted 9-mers with **0 exact GRCh38 self-matches** (1 strong binder ≤ 50 nM, 4 binders ≤ 500 nM), led by the canonical HPV16 E7 49–57 epitope **`RAHYNIVTF`** (**IC50 = 38.55 nM**, presentation **0.6847**, `HLA-C*03:04`).
- **HCC1395/BL (ONT cDNA vs. direct RNA):** On ONT cDNA (`SRR23456710`), Vaxrank reconstructs **`PRDX5 p.F157L`** (`22 alt reads`, `6 fragments` → `GKVRLLADPTGALGKETDLLLDDSL`, corroborated by proteogenomics [11]) while excluding untranslated `OSTC` (`2 alt reads`, 0 proteins). Of 17 predicted 9-mers, **8 wild-type flanking 9-mers** are removed by exact GRCh38 self-matching; the best mutant 9-mer (`LLADPTGAL`, `HLA-B*08:01`) has **IC50 = 6,518.20 nM** and is withheld by the `< 5,000 nM` threshold (`0 ranked`). On ONT direct RNA (`SRR23456709`), despite 18 alt reads at `PRDX5`, Isovar yields 0 default translations and Vaxrank emits 0 vaccine peptides without silent DNA fallback.
- **COLO829/BL (SMaHT + CCLE `SRR8615617`):** Seven of 8 somatic loci translate in RNA while `SH3BP4` and a cross-sample 0-RNA control are excluded. Six of 7 translated loci produce `< 5,000 nM` NetMHCpan 9-mers (Supplementary Table S2), led by **`ARHGAP5 p.T437I`** (`337 alt reads`, `229 fragments`, **`EMKEKFKKI`**, `HLA-B*08:01`, **IC50 = 82.47 nM**, presentation **0.8804**, combined score `15.26`), followed by `NAXD p.P205S` (`VLTSNHVEF`, 834.67 nM), `SEMA4C p.R407W` (`VGPWWSRPL`, 1,081.29 nM), `EPB41L2 p.P568S` (`LMKDFSGAA`, 1,281.95 nM), `SMG5 p.P549L` (`PPRGRSEAL`, 1,374.85 nM), and `SYT14 p.S682F` (`FQMSVSEMS`, 4,796.30 nM). Across 22 predicted window 9-mers, 11 flanking self 9-mers are filtered and 11 mutant non-self 9-mers are retained.
- **Canine `WLOS_0001` (`CanFam3.1`) and Mouse `B16-F10` (`GRCm38`):** In canine osteosarcoma (`TP53` `5:32563056 G>A`, `SRR8691780` [12]), Vaxrank assembles mutant protein from `297 alt / 107 ref` RNA reads, parses `DLA-88*501:01` and `DLA-88*034:01` natively through MHCgnomes, screens out 13/17 wild-type 9-mers, and withholds best mutant 9-mer `NSFEVCVCA` (**8,572.35 nM**) at `< 5,000 nM`. In mouse `B16-F10` (`H2-K*b`, `H2-D*b` [13]), unexpressed loci are excluded and NetMHCpan 4.2c ranks **`Phip p.T441N`** (`17 alt reads`, 8-mer **`VIHAVNNM`**, **470.34 nM**, `H2-K*b`) ahead of **`Wdr13 p.S460I`** (`25 alt reads`, 9-mer `SAPVLDVIV`, `H2-D*b`, presentation `0.5371`).

### OncoRef CTA admission and exact non-CTA self-proteome enforcement

Evaluating seven shared-antigen cases against OncoRef `1.64.1` (`5.0 TPM` threshold) exercises all four CTA safety outcomes (Table 3; Figure 4). Crucially, even after excluding all **2,698** OncoRef CTA genes from the self-reference universe, exact non-CTA human proteome k-mer screening still eliminates **6 of 111 `PRAME` 9-mers** and **2 of 42 `MAGEA4` 9-mers** that match non-CTA human proteins verbatim—confirming that sequence-level self-screening remains essential even for canonically restricted CTAs.

**Table 3.** OncoRef CTA admission outcomes and exact non-CTA self-proteome screening (`HLA-A*02:01`, `HLA-A*24:02`, `HLA-B*07:02`; `5.0 TPM` threshold).

| Gene | Tumor TPM | OncoRef Status | Gate Outcome | Rationale Code | Best Non-CTA Epitope & Self Hits Removed |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`PRAME`** | `25.0` | `canonical_default` | **Admitted** | `cta_canonical_expression_pass` | **`NLTHVLYPV`** (`6.66 nM`, `A*02:01`); **6/111** 9-mers screened out |
| **`MAGEA4`** | `25.0` | `canonical_default` | **Admitted** | `cta_canonical_expression_pass` | **`KVLEHVVRV`** (`13.34 nM`, pres `0.9884`, `A*02:01`); **2/42** screened out |
| **`CTAG1B`** | `25.0` | `canonical_default` | **Admitted** | `cta_canonical_expression_pass` | **`RLLEFYLAM`** (`19.21 nM`, `A*02:01`; `APRGPHGGA` `B*07:02`); 0/39 |
| **`PRAME`** | `1.0` | `canonical_default` | **Held out** | `cta_expression_below_threshold` | Below quantitative expression threshold |
| **`BIRC5`** | `25.0` | `excluded_normal_expression` | **Held out** | `cta_noncanonical_held_out` | Held for clinical review (normal-tissue expression) |
| **`CTAG2`** | `25.0` | `excluded_somatic_leak` | **Held out** | `cta_noncanonical_held_out` | Held for clinical review (somatic-leak review gate) |
| **`ALB`** | `25.0` | Not in CTA universe | **Rejected** | `not_in_oncoref_cta_universe` | Fail-closed `CTAAdmissionError` |

![Cross-Category Epitope Affinity Landscape and Exact Self-Proteome Safety Filtering](figures/fig4_epitope_landscape.pdf)

*Figure 4. Cross-category NetMHCpan 4.2c top non-self epitope affinity landscape (A) and exact host self-proteome filtering across all predicted window epitopes (B).*

## Multi-Modality Construct Engineering: SLP Pools, Joint mRNA Optimization, and Whole-Construct Audits

*Results*

Selecting ranked antigens is necessary but insufficient for clinical manufacturing. Peptide vaccines must be partitioned across injection pools to avoid MHC-loading competition and disulfide cross-linking, whereas concatenated mRNA vaccines must prevent chimeric neo-junction epitopes and synthesis-blocking nucleotide motifs (Figure 5; Table 4; Supplementary Table S4).

![Multi-Modality Construct Engineering: SLP Formulation Pooling and Joint mRNA Junction Optimization](figures/fig5_construct_design_and_pooling.pdf)

*Figure 5. Multi-modality construct engineering on COLO829 and admitted CTA antigens. (A) Multi-pool SLP formulation eliminates same-MHC-allele binder collisions (`10 → 0`) and disperses cysteine-containing peptides (`3 → 1`) by 3 pools. (B) Held-Karp exact DP joint antigen-order and per-junction linker optimization eliminates strong neo-junction binders (`2 → 0`) and halves total mild+strong junction binders (`4 → 2`) on a 5-antigen FixVac-style mRNA construct.*

### Multi-pool SLP formulation and scalar `topiary.peptide_properties`

Partitioning **9 assembled 25-aa SLPs** (the 6 ranked COLO829 somatic SLPs plus the top 25-aa windows of admitted `PRAME`, `MAGEA4`, and `CTAG1B`) across 1 to 4 injection pools with `PeptidePoolPolicy` eliminates formulation collisions rapidly (Table 4). Splitting into 2 pools reduces same-MHC-allele binder pairs by **70%** (`10 → 3`) with tight GRAVY (`0.11`) and net-charge (`0.04`) balance; splitting into 3 pools eliminates **100%** of same-allele pairs (`10 → 0`) and reduces maximum cysteine-containing peptides per pool from **3 to 1** (preventing intra-pool disulfide pairing). Per-peptide manufacturability scoring delegates directly to Topiary `5.128.0`'s pure-Python scalar `peptide_properties()` helper, achieving **9/9 exact parity** with DataFrame batch evaluation without DataFrame allocation overhead.

**Table 4.** Multi-pool SLP formulation sweep on 9 COLO829 + admitted CTA 25-mer constructs (`PeptidePoolPolicy` defaults, pH 7.0).

| Pools | Constructs | Same-Allele Pairs (1-Pool → Partitioned) | Max Cys / Pool | GRAVY / Charge Spread |
| :--- | :--- | :--- | :--- | :--- |
| `1` | `9` | `10 → 10` (0% reduction) | `3` | `0.000` / `0.000` (baseline) |
| `2` | `9` | `10 → 3` (**-70%**) | `2` | `0.110` / `0.040` |
| `3` | `9` | `10 → 0` (**-100%**) | `1` | `0.110` / `0.350` |
| `4` | `9` | `10 → 0` (**-100%**) | `1` | `0.540` / `0.500` |

### Joint mRNA optimization, CDS QC, CodonFM, and whole-construct auditing

Assembling the top 5 ranked COLO829 somatic antigens (`ARHGAP5`, `NAXD`, `SEMA4C`, `EPB41L2`, `SMG5`) into a FixVac-style mRNA construct (`tPA` signal peptide + 5 antigens + linkers + `HLA_B` MITD + `HBB` 5' UTR + tandem `HBB_FI` 3' UTR + 120-nt poly(A)) scored with NetMHCpan 4.2c demonstrates why joint antigen-order and linker optimization outperforms fixed-order linker swapping (Supplementary Table S4):

- **Shared `(G4S)2` linker in ranked order:** introduces **2 strong** (≤ 0.5% rank) and **4 total mild+strong** (≤ 2.0% rank) chimeric neo-junction 9-mers across antigen and trafficking boundaries.
- **Fixed-order per-junction linker swap:** retains **2 strong** and **4 mild+strong** binders because fixed antigen adjacency constrains boundary flanking residues.
- **Joint Held-Karp exact DP (`optimize_order=True`, `optimize_linkers=True`):** reorders the 5 antigens (`SMG5`, `SEMA4C`, `NAXD`, `EPB41L2`, `ARHGAP5`) and selects per-junction linkers (`AAA`, `G3S`, `G3S`, `G3S`, `G3S`), **eliminating 100% of strong neo-junction binders (`2 → 0`)** and reducing total mild+strong binders by **50% (`4 → 2`)**.
- **CDS sequence QC, Biotite verification, and CodonFM:** The resulting `1,107 nt` mRNA (`669 nt` CDS / `222 aa` encoded protein) passes independent Biotite reverse-complement/translation validation [10], with **0 T7 terminators**, **0 synthesis flags**, uridine fraction **11.96%** (`UU = 6`), max homopolymer **6 nt**, GC **70.6%** (windowed 44–86%), and CAI **1.000**. Beyond DnaChisel [9], Vaxrank `v3.108+` integrates an opt-in isolated subprocess backend (`--mrna-codon-method codonfm`) supporting all six published NVIDIA Encodon checkpoints (`80m` through `5b-cdwt`) with strict amino-acid verification.
- **Non-mutating whole-construct audits (`vaxrank audit`):** Running `audit_construct_sequence` on the top 3 assembled 25-aa COLO829 SLPs returns `predictions_returned` (`17` 9-mer ligands assessed per construct) while explicitly listing all three proteolytic compartments (`proteasomal`, `extracellular_serum`, `endolysosomal`) in `unassessed_processing_compartments` until site-resolved `CleavageProfile` data are supplied. Optional whole-peptide serum/blood half-life prediction connects via Topiary's allele-free `predict_from_named_peptides` interface with zero default biological ranking weight.

## Genomic Phasing, Germline Proteome Safety, and Assay-Honest Clinical Evidence

*Results*

Four recurrent clinical failure modes occur upstream or downstream of MHC prediction: split cis-somatic MNVs, unphased same-codon variants, patient germline polymorphisms absent from the reference genome, and underpowered normal or follow-up biopsies silently collapsed to zero (Figure 6; Supplementary Table S3).

![Genomic Phasing, Germline Proteome Overlay, and Assay-Honest Clinical Evidence Gating](figures/fig6_phasing_germline_and_longitudinal.pdf)

*Figure 6. Genomic phasing, germline self-proteome screening, and assay-honest clinical evidence states. (A) Real COLO829 cis-MNVs (`PTBP3`, `KATNA1`), fail-closed DNA-only unphased same-codon guard, and patient germline `PRC1 p.Y511C` self-screening. (B) Matched-normal coverage adequacy and longitudinal persistence states explicitly separate adequate zero from low-coverage or unassessed libraries.*

- **Cis-somatic MNV collapse (`COLO829 PTBP3` and `KATNA1`):** Standard VCF callers emit adjacent UV-induced dipyrimidine substitutions as two separate SNV rows. On `PTBP3` (`chr9:112297849 G>A` + `chr9:112297850 G>A`), independent annotation predicts two nonexistent ghost substitutions (`p.P43L`, `p.P43S`); Vaxrank + Varcode `14.7.2` (`collapse_cis=True`, `top_collapsed_effect_for_variant`) collapses both rows into **1 joint entry** (`p.P43F`). On `KATNA1` (`chr6:149603275 G>A` + `chr6:149603276 G>A`), cis collapse eliminates the ghost `p.P241S` call and emits the true `p.P241L` protein sequence alongside an exact cis-aware wild-type comparator.
- **Unphased same-codon fail-closed guard:** When two somatic variants occupy the same coding codon on a DNA-only fallback path without molecular phasing (`reconcile_cis_somatic_isovar_results(..., allow_dna_only_fallback=True)`), Vaxrank skips **2/2** unphased variants (`0` ghost peptides emitted) with an explicit warning.
- **Patient germline self-proteome overlay (`COLO829 PRC1 p.Y511C`):** On `PRC1` (`chr15:90970444 T>C`), the germline-translated 9-mer `GTVCHSPVS` is absent from canonical GRCh38 (`contains == False`), causing reference-only pipelines to misclassify patient self as foreign. Attaching `GermlineProteomeOverlay.from_variants([germ])` catches `GTVCHSPVS` (`True`) without mutating the shared Ensembl cache while preserving the compound somatic neoepitope `PIFEGTVCH` (`False`).
- **Matched-normal coverage adequacy and longitudinal persistence:** `summarize_normal_assessment` and `adjudicate_somatic_attestation_with_normal` cleanly separate `0/45x` normal DNA (`zero_alt_adequate_coverage`, `admitted`, 0 flags) from underpowered `0/4x` normal DNA (`low_coverage`, explicit `matched_normal_dna_low_coverage` review flag) and `4/50x` normal alt support (`observed_alt_support`, automatically `held_out`). Across longitudinal biopsies (`summarize_observations`), persistent `ARHGAP5_SNV` (`T0=0.88 → T2=0.81`) is separated from adequately powered loss (`SMG5_SNV`, `T0=0.42 → T2=0.0` at `60x`), whereas qualitative detection with unknown CCF followed by an underpowered `0/3x` biopsy (`NAXD_SNV`) remains `latest_unassessed` with `presence_only_ccf_unknown=True` and `region_mean=None`—never silently acquiring a false CCF of `0.0`.

## Discussion

*Discussion*

Vaxrank 3.x shows that formal scientific boundaries—separating genomic alteration, RNA translation, MHC presentation, normal-tissue safety, and clinical construct manufacturing—can be enforced in a fast, multi-species vaccine-design engine without sacrificing usability or reproducibility. Four scientific limitations remain essential to communicate during clinical tumor-board review:

- **In silico presentation is not T-cell immunogenicity.** Predicted MHC affinity (`IC50`), eluted-ligand presentation scores, Hitlist MS observations, and proteasomal cleavage annotations enrich for presented pMHC complexes but do not prove TCR repertoire availability, priming efficiency, or tumor lysis.
- **RNA read support is not protein abundance or clonal uniformity.** Short-read RNA depth reflects library preparation, tumor purity, and nonsense-mediated decay rather than steady-state protein copy number; direct DNA CCF clonality (`--tumor-purity`, `--cn-segments`), single-cell tumor expression (`scrna_tumor`), and MHC/APM-loss screening (`apm_variants`, `mhc_expression`) should be integrated whenever available.
- **Reference and genotype completeness bound safety claims.** Exact self-proteome screening is governed by the supplied assembly-matched annotation and patient germline VCF (for example, the compact canine `WLOS_0001` fixture screens only three `TP53` transcripts, and non-human or Class II binding models remain less densely trained than human Class I models).
- **Pharmacokinetic and expression models remain advisory.** Whole-construct serum half-life estimates and deep codon language models (CodonFM) provide useful formulation and expression guidance, but neither replaces empirical stability, solubility, or expression validation.

## Methods

*Methods*

### Unified antigen model, scoring DSL, and replay contracts

Every antigen source—VCF + RNA BAM (`isovar`), DNA-only fallback (`varcode`), LENS/pVACseq/Exacto reports, viral RNA ORFs, OncoRef CTAs, or native `EpitopeDataset` archives—normalizes onto `VaccineAntigen` (`vaxrank/vaccine_antigen.py`). `TargetableMask` records half-open amino-acid intervals carrying tumor-targetable sequence, while `TumorSpecificityAttestation` records gate status (`admitted`, `held_out`, `overridden`), evidence kind, provenance, and quantitative `TumorSpecificityEvidence` records. Epitope filtering and scoring execute through Topiary `5.128.0`'s declarative DSL (`vaxrank/epitope_dsl.py`), supporting named policies (`openvax-v1`, `presentation-v1`, `presentation-ba-v1`, `presentation-ba-cterm-v1`) and Hitlist `2.3+` MS elution-condition provenance gating. Exact host self-screening builds an assembly-matched compact k-mer index (`vaxrank/reference_proteome.py`) across all translated biotypes, augmented without cache mutation by `GermlineProteomeOverlay` and `orfdata` ncORFs. Unified space- and parenthesis-free antigen identifiers (`GENE_SNV`, `XAGE1A_CTA/XAGE1B_CTA`) and `;`-delimited FASTA headers apply consistently across peptide and mRNA writers while preserving lossless offline replay (`vaxrank/construct_replay.py`).

### Multi-modality construct assembly and optimization

Peptide formulation (`vaxrank/peptide.py`, `vaxrank/peptide_pools.py`) supports SLP, minimal-epitope, and concatenated multi-epitope designs. Multi-pool partitioning minimizes a deterministic weighted objective over same-MHC-allele competitor pairs (strong ≤ 0.5% rank weight 3.0, medium ≤ 2.0% rank weight 1.0, allele competition weight 100.0), intra-pool cysteine pairs (weight 10.0), max 7-mer GRAVY spread (weight 2.0), and Henderson-Hasselbalch net-charge spread at formulation pH (weight 1.0) under balanced pool sizes. Concatenated mRNA assembly (`vaxrank/mrna.py`, `vaxrank/junction_swap.py`, `vaxrank/mrna_cds.py`) supports FixVac/iNeST modular architectures, solving exact Held-Karp dynamic programming (`n ≤ 12`, 2-opt/Or-opt above) over precomputed `(antigen_i, linker, antigen_j)` junction neo-epitope costs, followed by DnaChisel, LinearDesign, or isolated CodonFM CDS optimization and independent Biotite translation verification.

### Reproducibility and code availability

Vaxrank is released under the Apache 2.0 license at `https://github.com/openvax/vaxrank` (PyPI: `vaxrank==3.109.0`). All eleven benchmarks, committed `examples/whitepaper/benchmark_results.json`, all six vector figures, the living technical report (`docs/technical-report.md`), and this frozen snapshot preprint (`preprint/manuscript.md`, `preprint/build_preprint.py`) are reproducible directly from the repository; see Supplementary Methods for exact commands.

## References

*References*

1. Rubinsteyn, A., Hodes, I., Kodysh, J. & Hammerbacher, J. Vaxrank: A computational tool for designing personalized cancer vaccines. *bioRxiv* 142919 (2017). https://doi.org/10.1101/142919
2. Saxena, M., Marron, T. U., Kodysh, J., Finnigan, J. P., Gleeson, E. M., Kamphorst, A. O., Tuballes, K., Guo, R., Sabado, R. L., Meseck, M., O'Donnell, T., Sebra, R. P., Parekh, S., Gnjatic, S., Rubinsteyn, A., Hammerbacher, J. & Bhardwaj, N. Personalized cancer vaccine PGV001 in patients with high-risk malignancies: Phase I clinical trial results. *Cancer Discovery* 15(5), 930–947 (2025).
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

<!-- PART: SUPPLEMENT -->

## Supplementary Methods

*Supplementary Information*

### Reproducible benchmark execution and artifact verification

All quantitative numbers in the main manuscript and Supplementary Tables S1–S4 are generated deterministically by `examples/whitepaper/run_benchmarks.py` on **Vaxrank `3.109.0`** with **NetMHCpan 4.2c** (`mhctools 4.14.6`, `topiary 5.128.0`, `varcode 14.7.2`, `isovar 1.107.7`, `mhcgnomes 3.103.6`, `oncoref 1.64.1`, `hitlist 2.99.0`, `orfdata 0.63.5`, `osteosarc 0.15.15`, `pyensembl 2.44.7`) and committed to `examples/whitepaper/benchmark_results.json`:

- **Full live NetMHCpan 4.2c benchmark and vector SVG generation:** `python examples/whitepaper/run_benchmarks.py --predictor netmhcpan` (exports all six compact vector SVGs to `docs/assets/technical-report/figures/` and `docs/assets/whitepaper/`).
- **Offline CI smoke verification:** `python examples/whitepaper/run_benchmarks.py --offline-smoke --output-dir /tmp/vaxrank-smoke` (verifies all eleven modules and six figures using `RandomBindingPredictor` with zero network or NetMHCpan dependency).
- **Living Technical Report PDF (WeasyPrint):** `DYLD_FALLBACK_LIBRARY_PATH=/opt/homebrew/lib python scripts/build_technical_report.py` compiles `docs/technical-report.md` into `docs/assets/technical-report/vaxrank-technical-report.pdf`.
- **Frozen Preprint PDFs (XeLaTeX):** `python preprint/build_preprint.py --sync-figures` converts all referenced SVGs to vector PDFs in `preprint/figures/`, writes inspectable LaTeX sources to `preprint/latex/{main,supplement,combined}.tex`, and compiles `preprint/vaxrank-preprint-{main,supplement,combined}.pdf`.

### Modality registry and fail-closed CLI validation

Vaxrank `3.109.0` centralizes supported vaccine modalities in `vaxrank/modalities.py::known_modalities()` (`peptide`, `mrna`), shared across CLI argument parsing, construct dispatch, YAML config schema validation, replay identity tracking (including `--mrna-codonfm-model` and `--mrna-codonfm-mode`), `vaxrank compare`, and clinical reporting. Silent no-op flag combinations are rejected explicitly at parse time; for example, passing `--num-epitopes-per-vaccine-peptide` with `--input-pvacseq` raises an immediate `ValueError` because pVACseq exports provide no flanking source window (`source_sequence == peptide`), limiting each construct to a single epitope peptide.

## Supplementary Tables

*Supplementary Tables*

**Table S1.** Complete summary of all eleven reproducible benchmark modules in `examples/whitepaper/benchmark_results.json` (`vaxrank 3.109.0`, NetMHCpan 4.2c).

| Module | Benchmark | Primary Quantitative Result | Safety / Audit Contract Verified |
| :--- | :--- | :--- | :--- |
| `1` | Sid (`IPISRC044`) Osteosarcoma | 39/44 ILMN, 30/44 ONT, 3/44 PacBio ORFs; 12 complex admitted; 9 SV held out; -60.6% self-score on self-trim | Platform denominators never pooled; `HLA-A*01:11N` unpredicted; 100% target retention |
| `2` | SiHa (`GSM4785628`) HPV16 E7 | 1/13 complete ORF admitted; `RAHYNIVTF` 38.55 nM (`HLA-C*03:04`); 0 self hits | 0/13 admitted without attestation; 12 partial ORFs held out; L28F preserved |
| `3` | HCC1395/BL ONT cDNA vs dRNA | cDNA `PRDX5 p.F157L` translated (best 6,518.20 nM, 8 self filtered); dRNA 0 ranked | No silent DNA fallback on 0-translation direct RNA |
| `4` | COLO829/BL SMaHT + CCLE RNA | 7/8 translated, 6 ranked; top `ARHGAP5 p.T437I` `EMKEKFKKI` 82.47 nM (pres 0.8804) | `SH3BP4` & 0-RNA cross-sample control excluded; 11/22 self 9-mers screened |
| `5` | Canine `WLOS_0001` `TP53` | 297 alt / 107 ref RNA reads; best `NSFEVCVCA` 8,572.35 nM (`DLA-88*501:01`) | Native `mhcgnomes` DLA parsing; 13/17 self 9-mers screened |
| `6` | Mouse `B16-F10` (`GRCm38`) | 4/5 expressed; top `Phip p.T441N` `VIHAVNNM` 470.34 nM (`H2-K*b`) | Unexpressed control excluded; murine `H2` 8–9-mer support |
| `7` | OncoRef CTA Panel (`1.64.1`) | 3/7 admitted (`PRAME` 6.66 nM, `MAGEA4` 13.34 nM, `CTAG1B` 19.21 nM) | 6/111 `PRAME` & 2/42 `MAGEA4` exact non-CTA self hits removed; `ALB` rejected |
| `8` | Cis-MNV & Germline Safety | `PTBP3 p.P43F`, `KATNA1 p.P241L`; 2/2 unphased DNA skipped; `PRC1` `GTVCHSPVS` caught | Zero ghost single-SNV peptides; germline overlay isolated from shared cache |
| `9` | Multi-Pool SLP & Joint mRNA | 3 pools: `10 → 0` same-allele pairs, `3 → 1` max Cys; mRNA DP: `2 → 0` strong junctions | 9/9 scalar `topiary.peptide_properties` parity; Biotite CDS translation pass |
| `10` | Matched-Normal & Longitudinal | `0/45x` adequate vs `0/4x` low-cov flag vs `4/50x` held out; `NAXD` unknown CCF preserved | Never conflates underpowered or unassessed libraries with zero |
| `11` | Whole-Construct Audit | 3/3 COLO829 SLPs audited (`17` 9-mer ligands each) | Processing compartments explicitly marked unassessed without site-resolved cleavage |

**Table S2.** Complete ranked COLO829/BL somatic neoantigens (`SMaHT` truth VCF + `CCLE SRR8615617`, NetMHCpan 4.2c, `HLA-A*01:01`, `HLA-B*08:01`, `HLA-B*40:02`, `HLA-C*03:04`, `HLA-C*07:06`).

| Rank | Gene & Effect | Alt Reads (Frags) | Best Non-Self 9-mer (Allele) | IC50 (nM) | Pres. |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `1` | `ARHGAP5 p.T437I` | `337` (`229`) | `EMKEKFKKI` (`HLA-B*08:01`) | `82.47` | `0.8804` |
| `2` | `NAXD p.P205S` | `94` (`59`) | `VLTSNHVEF` (`HLA-C*03:04`) | `834.67` | `0.1308` |
| `3` | `SEMA4C p.R407W` | `44` (`29`) | `VGPWWSRPL` (`HLA-C*03:04`) | `1,081.29` | `0.0245` |
| `4` | `EPB41L2 p.P568S` | `165` (`10`) | `LMKDFSGAA` (`HLA-B*08:01`) | `1,281.95` | `0.0140` |
| `5` | `SMG5 p.P549L` | `297` (`201`) | `PPRGRSEAL` (`HLA-B*08:01`) | `1,374.85` | `0.2785` |
| `6` | `SYT14 p.S682F` | `5` (`5`) | `FQMSVSEMS` (`HLA-B*40:02`) | `4,796.30` | `0.0005` |

*Notes: `SH3BP4` (untranslated in CCLE RNA) and a cross-sample 0-RNA control variant are excluded before ranking. Across all 6 ranked windows, 11 of 22 predicted 9-mers match the wild-type GRCh38 proteome and are filtered out.*

**Table S3.** Genomic phasing, germline self-proteome overlay, matched-normal adequacy, and longitudinal persistence verification cases (Modules 8 and 10).

| Case | Variant / Input | Naive / Reference Outcome | Vaxrank 3.109.0 Outcome |
| :--- | :--- | :--- | :--- |
| **Cis-MNV (`PTBP3`)** | `chr9:112297849 G>A` + `112297850 G>A` | Emits 2 ghost effects (`p.P43L`, `p.P43S`) | Collapsed to **1 entry (`p.P43F`)**; both ghosts eliminated |
| **Cis-MNV (`KATNA1`)** | `chr6:149603275 G>A` + `149603276 G>A` | Emits ghost `p.P241S` + `p.P241L` | Collapsed to **1 entry (`p.P241L`)**; exact cis WT comparator |
| **Unphased DNA Guard** | 2 unphased same-codon somatic SNVs | Fabricates 2 single-SNV peptides | **2/2 skipped fail-closed** (`0` peptides emitted) + warning |
| **Germline Overlay (`PRC1`)** | Germline `chr15:90970444 T>C` (`p.Y511C`) | Plain GRCh38 misses `GTVCHSPVS` (`False`) | Overlay catches `GTVCHSPVS` (`True`); preserves somatic `PIFEGTVCH` |
| **Normal DNA `0/45x`** | `alt=0`, `depth=45` | Treated identically to `0/4x` | `zero_alt_adequate_coverage` → `admitted` (`0` review flags) |
| **Normal DNA `0/4x`** | `alt=0`, `depth=4` | Silently passed as clean somatic | `low_coverage` → `admitted` + `matched_normal_dna_low_coverage` flag |
| **Normal DNA `4/50x`** | `alt=4`, `depth=50` | Risk of germline/CHIP leakage | `observed_alt_support` → automatically `held_out` |
| **Longitudinal `NAXD_SNV`** | Qualitative `T0` + underpowered `0/3x` `T2` | Coerced to `CCF = 0.0` (false loss) | `latest_unassessed`, `presence_only_ccf_unknown=True`, `region_mean=None` |

**Table S4.** Five-antigen COLO829 FixVac-style mRNA construct junction optimization strategies and final CDS QC metrics (Module 9; NetMHCpan 4.2c).

| Design Strategy | Order | Chosen Linkers | Strong / Mild Junctions | CDS QC & Verification |
| :--- | :--- | :--- | :--- | :--- |
| **Default shared linker** | Ranked (`ARHGAP5` → `SMG5`) | `(G4S)2` × 5 | `2` strong / `4` mild+strong | Baseline unoptimized boundaries |
| **Fixed-order linker swap** | Ranked (`ARHGAP5` → `SMG5`) | Best per-junction | `2` strong / `4` mild+strong | Adjacency constrains flanking residues |
| **Joint Held-Karp DP** | `SMG5`, `SEMA4C`, `NAXD`, `EPB41L2`, `ARHGAP5` | `AAA`, `G3S`, `G3S`, `G3S`, `G3S` | **`0` strong (-100%) / `2` mild+strong (-50%)** | `1,107 nt` (`669 nt` CDS / `222 aa`), Biotite verified, `0` T7, `0` flags, `U=11.96%` (`UU=6`), `GC=70.6%`, `CAI=1.000` |
