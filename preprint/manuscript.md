# Vaxrank: Designing personalized cancer vaccines

Selecting tumor antigens and designing peptide and mRNA vaccines from somatic variants, tumor RNA, and MHC binding predictions

Alex Rubinsteyn*, Julia Kodysh, Isaac Hodes, Tim O'Donnell, John P. Finnigan, Nina Bhardwaj, Jeff Hammerbacher

OpenVax; Personalized Immunotherapy Research Lab (PIRL), Lineberger Comprehensive Cancer Center, University of North Carolina at Chapel Hill, Chapel Hill, NC, USA; Tisch Cancer Institute, Icahn School of Medicine at Mount Sinai, New York, NY, USA

### Abstract

Therapeutic vaccines targeting tumor-specific antigens are an established approach to personalized cancer immunotherapy. Vaxrank is an open-source computational tool for selecting vaccine antigens and designing synthetic long peptide (SLP) or mRNA vaccine constructs from tumor somatic variants, tumor RNA sequencing data, and patient MHC alleles. Building on the original Vaxrank 1.x release developed for the Mount Sinai PGV001 clinical trials, Vaxrank 3.x expands beyond single-nucleotide variants and short indels to support phased haplotypes, structural variants and fusions, viral oncoproteins, cancer–testis antigens (CTAs), and non-canonical open reading frames across humans, dogs, and mice.

To avoid common clinical failure modes—such as selecting untranslated structural junctions, fabricating single-SNV peptides from split multi-nucleotide variants, overlooking patient germline polymorphisms, or introducing immunogenic linker junctions—Vaxrank keeps genomic calling, RNA translation, MHC presentation, self-proteome screening, and construct assembly as separate, auditable steps. We evaluate Vaxrank across eleven reproducible public benchmarks spanning seven cohorts and three species using NetMHCpan 4.2c. Vaxrank is freely available at `https://github.com/openvax/vaxrank` under the Apache 2.0 license and can be installed from the Python Package Index (`pip install vaxrank`).

### Introduction

Mutated cancer proteins recognized by T cells, known as neoantigens, are an important component of a tumor-specific immune response [1–5]. Therapeutic vaccination against tumor antigens attempts to mobilize an antigen-specific T-cell response against proteins expressed by a patient's tumor. Because few somatic mutations are shared across patients, most neoantigen vaccines must be personalized by sequencing tumor and normal samples and prioritizing mutated protein sequences likely to be presented on tumor cells by major histocompatibility complex (MHC) molecules.

The original version of Vaxrank [1] was written for the Personalized Genomic Vaccine (PGV001) Phase I clinical trials at the Icahn School of Medicine at Mount Sinai [2, 3]. Given somatic variants, aligned tumor RNA-seq reads, and a patient's HLA type, Vaxrank assembled local mutant coding sequences from RNA reads via Isovar, predicted MHC binding across overlapping peptides, ranked mutations by combining RNA support with predicted MHC binding, and chose flanking amino acids to make long peptides easier to synthesize by solid-phase chemistry.

Over the past several years, therapeutic cancer vaccine trials have grown more complex. Clinical programs now combine somatic SNVs with indels, frameshifts, phased haplotypes, structural rearrangements, viral oncoproteins, non-canonical ORFs, and shared cancer–testis antigens; manufacture both multi-pool synthetic long peptides (SLPs) and concatenated mRNA constructs; and incorporate matched-normal coverage checks, longitudinal biopsies, single-cell clonality, and mass-spectrometry immunopeptidomics [4–10].

Vaxrank 3.x extends the original tool to handle these workflows while keeping every decision transparent and auditable:

- **Separate evidence stages.** Variant annotation (`varcode`), tumor RNA assembly and phasing (`isovar`), MHC presentation and processing (`mhctools`, `topiary`, `hitlist`), self-proteome and normal-tissue safety (`oncoref`, `reference_proteome`), and construct assembly (`peptide`, `peptide_pools`, `mrna`, `mrna_cds`, `construct_audit`) remain separate typed records rather than being collapsed into one opaque score.
- **One antigen model across sources.** Somatic mutations, fusions, viral ORFs, CTAs, and imported predictions from LENS or pVACseq all convert to `VaccineAntigen` objects carrying explicit targetable residue intervals, provenance, and a tumor-specificity attestation.
- **Explicit admission gates.** Non-somatic antigens (viral proteins, CTAs, ERVs, splice variants, and supplied fusion assemblies) are never admitted from RNA presence alone. On DNA-only paths without phasing, unphased variants landing in the same codon are skipped rather than emitting single-SNV ghost peptides.
- **Germline-aware self screening and species-agnostic MHC.** Candidate peptides are checked against an exact k-mer index of the assembly-matched host proteome augmented with patient germline variants (`GermlineProteomeOverlay`). All MHC alleles are parsed with MHCgnomes (`HLA`, `DLA`, `H2`, `Mamu`), preserving null alleles (`HLA-A*01:11N`) in provenance without predicting on them.
- **Offline replay.** Every run can save a native `EpitopeDataset` (`candidate_predictions.tsv` plus metadata and SHA-256 checksums) so reports, policy comparisons (`vaxrank compare`), and construct designs can be replayed without re-running MHC predictors.

## The OpenVax Stack

*Architecture*

To run Vaxrank from somatic variants and tumor RNA, the user supplies a VCF (`--vcf`), an indexed tumor RNA BAM (`--bam`), patient MHC alleles (`--mhc-alleles`), a binding predictor (`--mhc-predictor`), and the target modality (`--vaccine-type peptide` or `mrna`). Vaxrank also accepts upstream prediction tables from LENS (`--input-lens`), pVACseq (`--input-pvacseq`), Topiary, or saved Vaxrank archives (`--input-epitopes`), as well as CTA expression tables and viral RNA assemblies. Output can be written as PDF, HTML, plain text, Excel spreadsheets, peptide or mRNA FASTA files, and tumor-board review dossiers.

Rather than re-implementing genomics and immunology utilities inside one package, Vaxrank sits at the top of the modular OpenVax stack (Figure 1; Table 1). Each library owns one clear responsibility, so improvements in variant consequence modeling, RNA phasing, MHC nomenclature, immunopeptidomics, or normal-tissue safety flow directly into Vaxrank.

![OpenVax Software Architecture and Typed Data Handoffs into Vaxrank](figures/fig1_openvax_stack.pdf)

*Figure 1. OpenVax software stack and typed data handoffs into Vaxrank. Reference atlases, variant and RNA reconstruction, MHC prediction and ranking, and vaccine construct design are separated into modular libraries.*

**Table 1.** OpenVax libraries and tested versions in the Vaxrank benchmark suite (`benchmark_results.json`).

| Layer | Library | Tested Version | Primary Responsibility & Typed Handoff to Vaxrank |
| :--- | :--- | :--- | :--- |
| **Reference & Evidence** | PyEnsembl | `2.44.7` | Assembly-matched Ensembl GTF/FASTA annotations, transcripts, and full-proteome k-mer references (`GRCh38`, `GRCm38`, `CanFam3.1`). |
| **Reference & Evidence** | OncoRef | `1.64.1` | Multi-species `CTA = CA ∩ RA` specificity classifications, normal-tissue safety tiers, and HPA IHC/single-cell profiles across HPA, GTEx, TCGA, TARGET, and Beat AML [14]. |
| **Reference & Evidence** | Hitlist | `2.99.0` | Curated mass-spectrometry immunopeptidomics evidence (HLA Ligand Atlas [8], Abelin MAPTAC Class II, cancer elutions) with allele and elution-condition provenance. |
| **Reference & Evidence** | ORFdata & Osteosarc | `0.63.5` / `0.15.15` | Non-canonical ORF catalogs (`varcode.bind_orf_reference`) and checksummed public Sid osteosarcoma (`sid-osteosarc`) regional read cohorts. |
| **Reference & Evidence** | PirlyGenes & DataCache | `6.4.5` / `1.38+` | Tumor/normal reference expression matrices, cohort proxy lookups, and SHA-256 verified reference cache management. |
| **Variant & RNA** | Varcode | `14.7.2` | Somatic SNV/indel/SV consequence modeling (`EffectCandidate`, `MutantTranscript`), cis-haplotype collapse (`collapse_cis=True`), `GermlineContext`, and opt-in DNA-only fallback. |
| **Variant & RNA** | Isovar | `1.107.7` | Tumor RNA-seq read assembly, co-somatic & germline phasing (`variant_orfs`), bundled ncORF screening, `viral-rna` ORF discovery, and fusion/SV junction verification. |
| **Immunogenicity** | MHCgnomes | `3.103.6` | Species-agnostic MHC allele parsing, normalization, and expressed-vs-null allele boundaries (`HLA`, `DLA`, `H2`, `Mamu`). |
| **Immunogenicity** | MHCtools | `4.14.6` | Predictor wrappers for NetMHCpan 4.2 [6], NetMHCIIpan, MHCflurry (`2.5.38`) [7], MixMHCpred, and Pepsickle cleavage inference. |
| **Immunogenicity** | Topiary | `5.128.0` | Declarative scoring/filtering DSL (`affinity`, `presentation`, `cleavage`, `foreignness`), cached contextual scans, whole-peptide half-life (`predict_from_named_peptides`), and scalar `peptide_properties()`. |
| **Vaccine Design** | **Vaxrank** | `3.109.1` | Unified antigen admission, germline-aware self-proteome & IHC safety gating, longitudinal/scRNA tracking, multi-pool SLP & Held-Karp DP mRNA assembly (DnaChisel/CodonFM/Biotite), `vaxrank audit`, clinical reports, and replay. |

## Ranking Antigens, Self-Screening, and Construct Design

*Methods*

### Ranking mutations and antigens

In the default `openvax-v1` scoring mode—carried forward from Vaxrank 1.x [1] for backward compatibility—each expressed coding mutation is ranked by combining its tumor RNA read support with the aggregate predicted MHC binding of overlapping non-self peptides:

$$\text{RankingScore} = \text{ExpressionScore} \cdot \text{TotalBindingScore}$$

$$\text{ExpressionScore} = \sqrt{\text{\# RNA reads supporting variant allele}}$$

$$\text{TotalBindingScore} = \sum_{s \in \text{subsequences}} \sum_{a \in \text{alleles}} \text{BindingScore}(s, a)$$

By default, `BindingScore` is a logistic transformation of predicted affinity that loosely approximates the probability of T-cell response. Only subsequences overlapping targetable residues (mutated amino acids, fusion junctions, or admitted viral/CTA spans) and absent from the host self-proteome contribute to `TotalBindingScore`.

In Vaxrank 3.x, filtering and ranking execute through Topiary's declarative DSL (`vaxrank/epitope_dsl.py`). Users can retain `openvax-v1` or choose named policies incorporating eluted-ligand presentation (`presentation-v1`), blended presentation and affinity (`presentation-ba-v1`), C-terminal cleavage context (`presentation-ba-cterm-v1`), and Hitlist mass-spectrometry evidence while excluding drug- or cytokine-perturbed elutions from baseline presentation boosts.

### Self-proteome screening and tumor-specificity admission

Every candidate peptide is screened against a compact k-mer index built from all translated biotypes of the matching Ensembl release (`vaxrank/reference_proteome.py`). When patient germline variants are available, `GermlineProteomeOverlay` adds germline-translated peptides to the self check without mutating shared Ensembl caches. For admitted cancer–testis antigens, Vaxrank excludes OncoRef's CTA gene universe from the self index so CTA epitopes are not discarded against themselves, while still removing any peptide that matches a non-CTA normal human protein verbatim (`occurs_in_non_CTA_reference`).

Non-somatic antigens—viral ORFs, CTAs, ERVs, splice isoforms, and supplied fusion assemblies—are held out unless paired with an explicit `TumorSpecificityAttestation` backed by domain criteria (such as OncoRef canonical status and quantitative tumor TPM for CTAs, or complete-ORF verification for viral assemblies).

### Manufacturability, peptide pools, and mRNA assembly

Long peptides have favorable immunological properties, but they are harder to synthesize using solid-phase chemistry. As in Vaxrank 1.x, Vaxrank chooses the amino-acid window around each targetable region to avoid cysteine residues, hydrophobic 7-mer stretches (overall and at the C-terminus), N-terminal glutamine/glutamic acid/cysteine/asparagine, C-terminal cysteine/proline, and asparagine–proline bonds. Per-peptide physicochemical scoring uses Topiary's scalar `peptide_properties()` helper directly without constructing DataFrames. Manufacturability influences window placement rather than biological rank; optional self-trimming (`w = 0.25`) can also shorten flanking sequence to shed wild-type self-epitopes while preserving target epitopes.

When peptide vaccines are split across injection sites (`vaxrank/peptide_pools.py`), `PeptidePoolPolicy` partitions constructs across pools to separate peptides competing for the same MHC allele (strong ≤ 0.5% rank weight 3.0, medium ≤ 2.0% rank weight 1.0, allele competition weight 100.0), disperse cysteine-containing peptides (weight 10.0), and balance GRAVY (weight 2.0) and Henderson–Hasselbalch net charge (weight 1.0) at formulation pH.

For concatenated mRNA vaccines (`vaxrank/mrna.py`, `vaxrank/junction_swap.py`, `vaxrank/mrna_cds.py`), Vaxrank assembles modular FixVac/iNeST architectures (5' UTR, signal peptide, linked antigens, MITD trafficking domain, 3' UTR, and poly(A) tail). To avoid creating unintended chimeric neo-epitopes across junctions, Vaxrank solves exact Held-Karp dynamic programming (`n ≤ 12`, local search above) to jointly choose antigen order and per-junction linkers. Coding sequences can be optimized with DnaChisel [9], LinearDesign, or an opt-in isolated NVIDIA CodonFM backend (`80m`–`5b-cdwt`), followed by independent translation verification via Biotite [10].

Finally, `vaxrank audit` (`vaxrank/construct_audit.py`) inspects complete assembled constructs for MHC presentation, proteolytic processing coverage, and optional whole-peptide serum half-life (via Topiary's `predict_from_named_peptides`) without altering biological ranking.

## Evaluation Across Public Cancer Cohorts

*Results*

To test Vaxrank end-to-end across realistic tumor data, we ran eleven reproducible benchmark modules (`examples/whitepaper/run_benchmarks.py`) using NetMHCpan 4.2c (9-mers for human and dog; 8–9-mers for mouse) across six public cancer datasets and an OncoRef CTA admission panel spanning three species (Table 2; Figure 2; Supplementary Table S1).

**Table 2.** Public cancer datasets, reference assemblies, and MHC alleles evaluated in the benchmark suite.

| Benchmark | Antigen Category | Species & Assembly | Primary Data Source | MHC Alleles & Provenance |
| :--- | :--- | :--- | :--- | :--- |
| **Sid (`IPISRC044`)** | SNV, Indel, Frameshift, Phased Haplotype, Fusion/SV Audit | Human (`GRCh38`) | AWS Open Data `sid-osteosarc` (CC0) via `osteosarc` | Patient clinical Class I (5 expressed alleles; clinical null `HLA-A*01:11N` unpredicted) |
| **SiHa (`GSM4785628`)** | Viral Oncoprotein (HPV16 E7) | Human (`GRCh38`) + HPV16 | GEO `GSM4785628` / SRA `SRR12650977` via `isovar` | `HLA-A*24:02`, `HLA-B*40:02`, `HLA-C*03:04` (Cellosaurus `CVCL_0032`, homozygous) |
| **HCC1395/BL** | Matched-Normal Somatic SNV (ONT cDNA vs Direct RNA) | Human (`GRCh38`, Ensembl 93) | SEQC2 truth VCF + `PRJNA934933` (`SRR23456710`, `SRR23456709`) [11] | `HLA-A*29:02`, `HLA-B*08:01`, `HLA-B*45:01`, `HLA-C*06:02`, `HLA-C*07:01` (`CVCL_1249`) |
| **COLO829/BL** | Matched-Normal Somatic SNV, Cis-MNV, & Germline Overlay | Human (`GRCh38`, Ensembl 93) | SMaHT truth VCF + CCLE RNA `SRR8615617` (`PTBP3`, `KATNA1`, `PRC1`) | `HLA-A*01:01`, `HLA-B*08:01`, `HLA-B*40:02`, `HLA-C*03:04`, `HLA-C*07:06` (`CVCL_1137`) |
| **Canine `WLOS_0001`** | Cross-Species Somatic SNV (`TP53`) | Dog (`CanFam3.1`, Ensembl 98) | Gardner et al. (2019) [12], tumor RNA `SRR8691780` | Illustrative `DLA-88*501:01`, `DLA-88*034:01` (*native DLA unpublished; TP53-only self reference*) |
| **Mouse `B16-F10`** | Murine Somatic SNV & Frameshift | Mouse (`GRCm38`, Ensembl 93) | Castle et al. (2012) [13] fixture (`tests/data/b16.f10`) | `H2-K*b`, `H2-D*b` (C57BL/6 H-2b haplotype) |
| **OncoRef CTA Panel** | Shared Self / Cancer–Testis Antigens (CTA) | Human (`GRCh38`, Ensembl 93) | OncoRef `1.64.1` (HPA, GTEx, TCGA, TARGET, Beat AML) [14] | Illustrative HLA-I panel (`HLA-A*02:01`, `HLA-A*24:02`, `HLA-B*07:02`; cutoff `5.0 TPM`) |

![Cross-Dataset Antigen Admission and Fail-Closed Evidence Gating](figures/fig2_cross_dataset_funnel.pdf)

*Figure 2. Antigen admission across public cancer benchmarks. Green bars show RNA- or source-verified targets admitted for ranking; hatched bars show candidates held out or rejected by untranslated, partial-ORF, low-expression, or non-canonical safety gates.*

### Sid (`IPISRC044`) osteosarcoma: multi-platform RNA and selection policies

The public CC0 Sid osteosarcoma dataset tests multi-platform RNA reconstruction, complex variants, and selection policies (Figure 3). Across 44 loci and 164 catalogued RNA products (6,197 completed rows), Illumina libraries recover alternate RNA evidence for 41/44 loci and validated local protein windows for 39/44 (37 exact). ONT long-read products recover alt evidence for 36/44 loci and validated protein windows for 30/44 (29 exact), while the single genomic-coordinate PacBio product recovers 3/44. Platforms and libraries are kept in separate denominators rather than pooled as biological replicates.

Among complex candidates, 12 RNA-verified antigens pass evidence gating—including in-frame deletions (`GTF3C5`, `RNF213`), frameshifts (`TECPR1`, `GLIS3`, `KTN1`), RNA-phased haplotypes (`MAP2`, `NTF3`), long-read phased contexts (`CD109`, `ZNF436`), and multi-transcript loci (`DYNC1H1`, `NAV2`). By contrast, 9 structural-variant junctions (`FOXO3::STRADA/CCDC47`, `PARD3B::CDKN2B`, `AMPH`, `DLG5`, `AFF3`, `KEAP1`, `GABBR1::SLC29A1`, `OTUD7A::FMN1`, and a chr21 junction) remain held out because no translated RNA junction is observed (`no_translation`). Two additional pinned fusion cases (`ATP5MG::KMT2A`, `TPST1::CRCP`) exercise junction-spanning targetable masks.

Across 7 pinned policy cases (6 eligible; `H1-2` excluded by RNA filters), `openvax-v1` reproduces historical scores with 100% parity. Switching to `presentation-v1` or `presentation-ba-v1` shifts window boundaries on 3 of 6 eligible cases (`DYNC1H1 CeGaT`, `EXOC4 JLF`, `EXOC4 CeGaT`). Turning on self-trimming (`w = 0.25`) under `presentation-ba-v1` shortens the 30-aa `DYNC1H1` window to 21 aa (`KHGKRFHATISFDTDTGLKQA`), lowering non-CTA self-epitope score by 60.6% (`0.2143 → 0.0844`, and by 63.6% under `presentation-v1`, `0.4086 → 0.1488`) while keeping 100% of the target epitope score. Pepsickle C-terminal cleavage coverage drops to 5.9% on the 9-aa `DYNC1H1 minimal` context versus 66.3–77.4% on longer windows, which is why Vaxrank treats cleavage as a context-gated annotation rather than a hard filter.

![Sid Human Osteosarcoma Platform Coverage and Selection Policy Benchmarks](figures/fig3_sid_platform_and_policies.pdf)

*Figure 3. Sid (`IPISRC044`) osteosarcoma RNA ORF recovery across Illumina, ONT, and PacBio products (A) and self-epitope score reduction from self-trimming at 100% target-score retention (B).*

### Viral, somatic, and cross-species cohorts

In **SiHa (`GSM4785628`)**, Isovar's bounded 23-fragment RNA slice yields 13 viral coding predictions: one complete 98-aa HPV16 E7 ORF carrying the sample's L28F substitution relative to RefSeq `NP_041326.1`, plus 12 partial fragments. Without an explicit attestation, Vaxrank admits 0 of 13 (`rna_is_not_tumor_specificity`). With a viral attestation and `allow_partial=False`, it admits only the complete 98-aa E7 ORF (preserving L28F) and holds out all 12 partials. On SiHa's homozygous HLA genotype (`HLA-A*24:02`, `HLA-B*40:02`, `HLA-C*03:04`), NetMHCpan 4.2c finds 7 9-mer epitopes with 0 exact GRCh38 self matches, led by the canonical HPV16 E7 49–57 epitope `RAHYNIVTF` (38.55 nM, presentation score 0.6847, `HLA-C*03:04`).

In **HCC1395/BL**, ONT cDNA (`SRR23456710`) reconstructs `PRDX5 p.F157L` (`chr11 g.64320895T>C`, 22 alt reads, 6 fragments, corroborated by proteogenomics [11]) while excluding untranslated `OSTC`. Eight of 17 predicted 9-mers are wild-type flanking peptides removed by exact GRCh38 self-matching; the best mutant 9-mer (`LLADPTGAL`, `HLA-B*08:01`) has IC50 = 6,518.20 nM and is withheld by the default `< 5,000 nM` cutoff. On ONT direct RNA (`SRR23456709`), despite 18 alt reads at `PRDX5`, Isovar produces 0 default translations and Vaxrank emits 0 peptides rather than falling back silently to DNA.

In **COLO829/BL** (SMaHT truth VCF + CCLE RNA `SRR8615617`), 7 of 8 somatic loci translate in RNA while `SH3BP4` and a 0-RNA cross-sample control are excluded. Six translated loci produce `< 5,000 nM` binders (Supplementary Table S2), led by `ARHGAP5 p.T437I` (337 alt reads, 229 fragments, `EMKEKFKKI`, `HLA-B*08:01`, 82.47 nM, presentation 0.8804) and `NAXD p.P205S` (`VLTSNHVEF`, 834.67 nM). Half of all 22 predicted window 9-mers (11/22) match the wild-type human proteome and are filtered out.

Across non-human species, Vaxrank reconstructs mutant `TP53` (`5:32563056 G>A`, 297 alt / 107 ref RNA reads) in canine osteosarcoma **`WLOS_0001`** (`CanFam3.1` [12]), parses illustrative `DLA-88*501:01` and `DLA-88*034:01` via MHCgnomes, removes 13/17 wild-type 9-mers, and withholds best mutant 9-mer `NSFEVCVCA` (8,572.35 nM) at `< 5,000 nM`. In mouse **`B16-F10`** (`GRCm38`, `H2-K*b`, `H2-D*b` [13]), unexpressed loci are excluded and NetMHCpan 4.2c ranks `Phip p.T441N` (8-mer `VIHAVNNM`, 470.34 nM, `H2-K*b`) ahead of `Wdr13 p.S460I` (`SAPVLDVIV`, `H2-D*b`, presentation 0.5371).

### OncoRef CTA admission and non-CTA self-screening

Testing seven shared-antigen cases against OncoRef `1.64.1` at a `5.0 TPM` threshold exercises all four admission outcomes (Table 3; Figure 4). Even after excluding all 2,698 OncoRef CTA genes from the self-reference index, exact non-CTA proteome screening still removes 6 of 111 `PRAME` 9-mers and 2 of 42 `MAGEA4` 9-mers that occur verbatim in normal non-CTA human proteins.

**Table 3.** OncoRef CTA admission outcomes and exact non-CTA self-proteome screening (`HLA-A*02:01`, `HLA-A*24:02`, `HLA-B*07:02`; `5.0 TPM` threshold).

| Gene | Tumor TPM | OncoRef Status | Gate Outcome | Rationale Code | Best Non-CTA Epitope & Self Hits Removed |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`PRAME`** | `25.0` | `canonical_default` | **Admitted** | `cta_canonical_expression_pass` | `NLTHVLYPV` (`6.66 nM`, `A*02:01`); **6/111** 9-mers screened out |
| **`MAGEA4`** | `25.0` | `canonical_default` | **Admitted** | `cta_canonical_expression_pass` | `KVLEHVVRV` (`13.34 nM`, pres `0.9884`, `A*02:01`); **2/42** screened out |
| **`CTAG1B`** | `25.0` | `canonical_default` | **Admitted** | `cta_canonical_expression_pass` | `RLLEFYLAM` (`19.21 nM`, `A*02:01`; `APRGPHGGA` `B*07:02`); 0/39 |
| **`PRAME`** | `1.0` | `canonical_default` | **Held out** | `cta_expression_below_threshold` | Below quantitative expression threshold |
| **`BIRC5`** | `25.0` | `excluded_normal_expression` | **Held out** | `cta_noncanonical_held_out` | Held for clinical review (normal-tissue expression) |
| **`CTAG2`** | `25.0` | `excluded_somatic_leak` | **Held out** | `cta_noncanonical_held_out` | Held for clinical review (somatic-leak review gate) |
| **`ALB`** | `25.0` | Not in CTA universe | **Rejected** | `not_in_oncoref_cta_universe` | Fail-closed `CTAAdmissionError` |

![Cross-Category Epitope Affinity Landscape and Exact Self-Proteome Safety Filtering](figures/fig4_epitope_landscape.pdf)

*Figure 4. Top non-self epitope affinity from NetMHCpan 4.2c across antigen categories (A) and the fraction of predicted window epitopes removed by exact host self-proteome matching (B).*

### Multi-pool peptide formulation, mRNA junction optimization, and audits

We evaluated construct design on 9 assembled 25-aa SLPs (the 6 ranked COLO829 somatic peptides plus 25-aa windows around the top epitopes of admitted `PRAME`, `MAGEA4`, and `CTAG1B`; Figure 5; Table 4). Splitting the 9 peptides from 1 pool into 2 pools cuts same-MHC-allele binder pairs by 70% (`10 → 3`) with low GRAVY (`0.11`) and charge (`0.04`) spread. Splitting into 3 pools eliminates all same-allele pairs (`10 → 0`) and reduces maximum cysteine-containing peptides per pool from 3 to 1. Scalar `topiary.peptide_properties()` matches batch DataFrame manufacturability scoring on 9 of 9 constructs.

![Multi-Modality Construct Engineering: SLP Formulation Pooling and Joint mRNA Junction Optimization](figures/fig5_construct_design_and_pooling.pdf)

*Figure 5. Construct design benchmarks on COLO829 and CTA antigens. (A) Multi-pool SLP partitioning eliminates same-MHC-allele collisions (`10 → 0`) and spreads cysteine-containing peptides (`3 → 1`) by 3 pools. (B) Joint Held-Karp DP antigen-order and linker optimization eliminates strong neo-junction binders (`2 → 0`) and halves total mild+strong binders (`4 → 2`) on a 5-antigen FixVac-style mRNA construct.*

**Table 4.** Multi-pool SLP partitioning of 9 COLO829 + admitted CTA 25-mer constructs (`PeptidePoolPolicy` defaults, pH 7.0).

| Pools | Constructs | Same-Allele Pairs (1-Pool → Partitioned) | Max Cys / Pool | GRAVY / Charge Spread |
| :--- | :--- | :--- | :--- | :--- |
| `1` | `9` | `10 → 10` (0% reduction) | `3` | `0.000` / `0.000` (baseline) |
| `2` | `9` | `10 → 3` (**-70%**) | `2` | `0.110` / `0.040` |
| `3` | `9` | `10 → 0` (**-100%**) | `1` | `0.110` / `0.350` |
| `4` | `9` | `10 → 0` (**-100%**) | `1` | `0.540` / `0.500` |

Assembling the top 5 COLO829 somatic antigens (`ARHGAP5`, `NAXD`, `SEMA4C`, `EPB41L2`, `SMG5`) into a FixVac-style mRNA construct (`tPA` signal peptide, linkers, `HLA_B` MITD, `HBB` 5' UTR, `HBB_FI` 3' UTR, 120-nt poly(A)) with a fixed `(G4S)2` linker in ranked order creates 2 strong (≤ 0.5% rank) and 4 mild+strong (≤ 2.0% rank) chimeric neo-junction 9-mers (Supplementary Table S4). Swapping linkers while keeping the original order still leaves 2 strong and 4 mild+strong binders. Joint Held-Karp DP optimization reorders the antigens (`SMG5`, `SEMA4C`, `NAXD`, `EPB41L2`, `ARHGAP5`) and selects per-junction linkers (`AAA`, `G3S`, `G3S`, `G3S`, `G3S`), eliminating both strong neo-junction binders (`2 → 0`) and halving mild+strong binders (`4 → 2`). The resulting `1,107 nt` mRNA (`669 nt` CDS, `222 aa`) passes independent Biotite translation verification with 0 T7 terminators, 0 synthesis flags, 11.96% uridine (`UU = 6`), max homopolymer 6 nt, 70.6% GC (44–86% windows), and CAI 1.000.

Running `vaxrank audit` on the top 3 assembled 25-aa COLO829 SLPs returns `predictions_returned` (17 9-mers assessed per construct) while listing all three proteolytic compartments (`proteasomal`, `extracellular_serum`, `endolysosomal`) as explicitly unassessed until site-resolved cleavage observations are supplied.

### Cis-phasing, germline self-screening, and clinical evidence states

Four additional safety checks address common upstream and downstream pitfalls (Figure 6; Supplementary Table S3):

![Genomic Phasing, Germline Proteome Overlay, and Assay-Honest Clinical Evidence Gating](figures/fig6_phasing_germline_and_longitudinal.pdf)

*Figure 6. Genomic phasing, germline self-screening, and clinical evidence states. (A) COLO829 cis-MNV collapse (`PTBP3`, `KATNA1`), unphased same-codon DNA guard, and germline `PRC1 p.Y511C` screening. (B) Matched-normal coverage adequacy and longitudinal persistence states keep adequate zero separate from low-coverage or unassessed biopsies.*

- **Cis-somatic MNV collapse:** On COLO829 `PTBP3` (`chr9:112297849 G>A` + `112297850 G>A`), independent variant annotation produces two nonexistent substitutions (`p.P43L`, `p.P43S`); Vaxrank + Varcode `14.7.2` collapses both records into the true single change `p.P43F`. On `KATNA1` (`chr6:149603275 G>A` + `149603276 G>A`), cis collapse removes the ghost `p.P241S` call and emits `p.P241L`.
- **Unphased same-codon guard:** When two somatic SNVs fall in the same codon on a DNA-only fallback path without phasing (`allow_dna_only_fallback=True`), Vaxrank skips 2 of 2 unphased variants (0 ghost peptides emitted) with a warning.
- **Germline proteome overlay:** On COLO829 `PRC1` (`chr15:90970444 T>C`, germline `p.Y511C`), the patient germline 9-mer `GTVCHSPVS` is absent from canonical GRCh38 (`False`). Attaching `GermlineProteomeOverlay` catches `GTVCHSPVS` (`True`) while keeping the compound somatic epitope `PIFEGTVCH` (`False`).
- **Matched-normal and longitudinal evidence:** Normal DNA with `0/45x` coverage is marked `zero_alt_adequate_coverage` (`admitted`, 0 flags), underpowered `0/4x` is flagged `low_coverage` (`matched_normal_dna_low_coverage`), and `4/50x` alt support is automatically `held_out` (`observed_alt_support`). Across longitudinal biopsies, persistent `ARHGAP5_SNV` (`T0=0.88 → T2=0.81`) and adequately powered loss (`SMG5_SNV`, `0.42 → 0.0` at `60x`) are separated from qualitative detection followed by an underpowered `0/3x` biopsy (`NAXD_SNV`), which stays `latest_unassessed` (`presence_only_ccf_unknown=True`, `region_mean=None`) rather than acquiring a false CCF of `0.0`.

## Limitations

*Discussion*

It is important to note that predicted MHC binding and presentation remain only a loose proxy for T-cell immunogenicity [1]. Even when a peptide is genuinely presented by a patient's MHC molecules, current models cannot reliably predict whether a patient has reactive T-cell receptors or whether vaccination will generate an effective anti-tumor response.

Similarly, tumor RNA read counts reflect library depth, tumor purity, and transcript decay rather than steady-state protein abundance, so clonality estimates (`--tumor-purity`, `--cn-segments`), single-cell expression, and MHC/antigen-processing loss checks should be included whenever available. Exact self-proteome screening is only as complete as the reference annotation and germline calls supplied (for example, the compact canine `WLOS_0001` fixture screens only three `TP53` transcripts, and non-human or Class II predictors are less densely trained than human Class I models). Finally, whole-peptide half-life predictions and codon language models (CodonFM) are formulation aids rather than substitutes for wet-lab validation.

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

### Reproducing the benchmarks and PDFs

All benchmark numbers in the main text and Supplementary Tables S1–S4 are generated by `examples/whitepaper/run_benchmarks.py` with NetMHCpan 4.2c (`mhctools 4.14.6`, `topiary 5.128.0`, `varcode 14.7.2`, `isovar 1.107.7`, `mhcgnomes 3.103.6`, `oncoref 1.64.1`, `hitlist 2.99.0`, `orfdata 0.63.5`, `osteosarc 0.15.15`, `pyensembl 2.44.7`) and stored in `examples/whitepaper/benchmark_results.json`:

- **Full NetMHCpan 4.2c benchmarks and SVG figures:** `python examples/whitepaper/run_benchmarks.py --predictor netmhcpan` (writes all six vector SVGs to `docs/assets/technical-report/figures/` and `docs/assets/whitepaper/`).
- **Offline smoke run:** `python examples/whitepaper/run_benchmarks.py --offline-smoke --output-dir /tmp/vaxrank-smoke` (exercises all eleven modules and six figures using `RandomBindingPredictor` without network access or NetMHCpan).
- **Living Technical Report PDF (WeasyPrint):** `DYLD_FALLBACK_LIBRARY_PATH=/opt/homebrew/lib python scripts/build_technical_report.py` builds `docs/assets/technical-report/vaxrank-technical-report.pdf` from `docs/technical-report.md`.
- **Preprint PDFs (XeLaTeX):** `python preprint/build_preprint.py --sync-figures` converts referenced SVGs to vector PDFs in `preprint/figures/`, writes `preprint/latex/{main,supplement,combined}.tex`, and compiles `preprint/vaxrank-preprint-{main,supplement,combined}.pdf`.

### Modality registry and explicit CLI validation

Supported vaccine modalities (`peptide`, `mrna`) are defined once in `vaxrank/modalities.py::known_modalities()` and shared across CLI parsing, construct assembly, YAML validation, replay identity tracking (including `--mrna-codonfm-model` and `--mrna-codonfm-mode`), `vaxrank compare`, and reporting. Silent no-op flag combinations fail early—for example, passing `--num-epitopes-per-vaccine-peptide` with `--input-pvacseq` raises a `ValueError` because pVACseq exports provide no flanking source window (`source_sequence == peptide`), limiting each construct to a single epitope.

## Supplementary Tables

*Supplementary Tables*

**Table S1.** Summary of all eleven benchmark modules in `examples/whitepaper/benchmark_results.json` (NetMHCpan 4.2c).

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

**Table S2.** Ranked COLO829/BL somatic neoantigens (`SMaHT` truth VCF + `CCLE SRR8615617`, NetMHCpan 4.2c, `HLA-A*01:01`, `HLA-B*08:01`, `HLA-B*40:02`, `HLA-C*03:04`, `HLA-C*07:06`).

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

| Case | Variant / Input | Naive / Reference Outcome | Vaxrank Outcome |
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
