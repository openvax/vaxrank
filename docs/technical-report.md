# Vaxrank: Designing personalized cancer vaccines

Selecting tumor antigens and designing peptide and mRNA vaccines from somatic variants, tumor RNA, and MHC binding predictions

**Alex Rubinsteyn\*, Julia Kodysh, Isaac Hodes, Tim O'Donnell, John P. Finnigan, Nina Bhardwaj, Jeff Hammerbacher**

*OpenVax; Personalized Immunotherapy Research Lab (PIRL), Lineberger Comprehensive Cancer Center, University of North Carolina at Chapel Hill, Chapel Hill, NC, USA; Tisch Cancer Institute, Icahn School of Medicine at Mount Sinai, New York, NY, USA · \*Correspondence: alex.rubinsteyn@unc.edu*

**December 2026** · **Vaxrank v3.110.0** · [Download Technical Report PDF](assets/technical-report/vaxrank-technical-report.pdf) · [Preprint PDF (Main)](https://github.com/openvax/vaxrank/blob/main/preprint/vaxrank-preprint-main.pdf) · [Preprint PDF (Combined)](https://github.com/openvax/vaxrank/blob/main/preprint/vaxrank-preprint-combined.pdf) · [Benchmark Data](https://github.com/openvax/vaxrank/blob/main/examples/whitepaper/benchmark_results.json)

### Abstract

Therapeutic vaccines targeting tumor-specific antigens are a widely studied form of personalized cancer immunotherapy. Vaxrank is an open-source computational tool for selecting vaccine antigens and designing synthetic long peptide (SLP) or mRNA vaccine constructs from tumor somatic variants, tumor RNA sequencing data, and patient MHC alleles. Building on the original Vaxrank 1.x release used in the Mount Sinai PGV001 clinical trials, Vaxrank 3.x expands beyond single-nucleotide variants to support indels, frameshifts, phased haplotypes, structural variants, viral oncoproteins, and cancer–testis antigens (CTAs) across humans, dogs, and mice.

We evaluate Vaxrank using NetMHCpan 4.2c across a full-genome breast cancer reference set (SEQC2 HCC1395 v1.2: 41,482 somatic calls, 368 coding variants, 192 ranked neoantigens), a multi-platform human osteosarcoma cohort (Sid, 44 loci across 164 RNA products), four additional public tumor RNA datasets spanning three species, and a genome-wide exact self-proteome audit of all 621 canonical human CTAs in OncoRef. The CTA audit shows that 49.6% of canonical CTAs share exact 9-mers with non-CTA normal proteins—including actin-paralog sharing across 92.7% of `POTEF`—and surfaced an Ensembl alt-haplotype gene-aliasing gap affecting 15 CTAs (`pirl-unc/oncoref#875`). On clinical-scale construct design, multi-pool partitioning reduces same-MHC-allele collisions among 20 HCC1395 SLPs by 80.3% (427 to 84 pairs across 4 pools), and synthesis-safe mRNA optimization lowers peak 50-nt GC from 88% to 68% while removing all synthesis flags. Vaxrank is freely available at [github.com/openvax/vaxrank](https://github.com/openvax/vaxrank) under the Apache 2.0 license (`pip install vaxrank`).

### Introduction

Mutated cancer proteins recognized by T cells, known as neoantigens, are an important component of a tumor-specific immune response [1–5]. Therapeutic vaccination against tumor antigens attempts to mobilize an antigen-specific T-cell response against proteins expressed by a patient's tumor. Because few somatic mutations are shared across patients, most neoantigen vaccines must be personalized by sequencing tumor and normal samples and prioritizing mutated protein sequences likely to be presented on tumor cells by major histocompatibility complex (MHC) molecules.

The original version of Vaxrank [1] was written for the Personalized Genomic Vaccine (PGV001) Phase I clinical trials at the Icahn School of Medicine at Mount Sinai [2, 3]. Given somatic variants, aligned tumor RNA-seq reads, and a patient's HLA type, Vaxrank assembled local mutant coding sequences from RNA reads via Isovar, predicted MHC binding across overlapping peptides, ranked mutations by combining RNA support with predicted MHC binding, and chose flanking amino acids to make long peptides easier to synthesize by solid-phase chemistry.

Over the past several years, therapeutic cancer vaccine programs have grown more complex. Clinical designs now combine somatic SNVs with indels, frameshifts, phased multi-nucleotide variants, structural rearrangements, viral oncoproteins, non-canonical ORFs, and shared cancer–testis antigens; manufacture both multi-pool synthetic long peptides (SLPs) and concatenated mRNA constructs; and incorporate matched-normal coverage checks, longitudinal biopsies, single-cell clonality, and mass-spectrometry immunopeptidomics [4–10].

Vaxrank 3.x extends the original tool to handle these workflows while keeping the underlying decisions transparent and easy to audit:

- **Separate evidence stages.** Variant annotation (`varcode`), tumor RNA assembly and phasing (`isovar`), MHC presentation and processing (`mhctools`, `topiary`, `hitlist`), self-proteome and normal-tissue safety (`oncoref`, `reference_proteome`), and construct assembly (`peptide`, `peptide_pools`, `mrna`, `mrna_cds`, `construct_audit`) are stored as separate typed records rather than folded into a single opaque score.
- **One antigen model across sources.** Somatic mutations, fusions, viral ORFs, CTAs, and imported predictions from LENS or pVACseq all convert to `VaccineAntigen` objects carrying explicit targetable residue intervals, provenance, and a tumor-specificity attestation.
- **Explicit admission gates.** Non-somatic antigens (viral proteins, CTAs, ERVs, splice variants, and supplied fusion assemblies) are never admitted from RNA presence alone. On DNA-only paths without phasing, unphased variants landing in the same codon are skipped rather than emitting single-SNV ghost peptides.
- **Germline-aware self screening and species-agnostic MHC.** Candidate peptides are checked against an exact k-mer index of the assembly-matched host proteome augmented with patient germline variants (`GermlineProteomeOverlay`). All MHC alleles are parsed with MHCgnomes (`HLA`, `DLA`, `H2`, `Mamu`), preserving null alleles (`HLA-A*01:11N`) in provenance without predicting on them.
- **Offline replay.** Every run can save a native `EpitopeDataset` (`candidate_predictions.tsv` plus metadata and SHA-256 checksums) so reports, policy comparisons (`vaxrank compare`), and construct designs can be replayed without re-running MHC predictors.

## Running Vaxrank and the OpenVax Stack

*Architecture*

To generate a vaccine design from somatic variants and tumor RNA, the user supplies a VCF, an indexed tumor RNA BAM, patient MHC alleles, a binding predictor, and the target vaccine modality (`peptide`, `mrna`, or both):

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

Vaxrank also accepts upstream prediction tables from LENS (`--input-lens`), pVACseq (`--input-pvacseq`), Topiary, or saved Vaxrank archives (`--input-epitopes`), as well as CTA expression tables and viral RNA assemblies. Output can be written as PDF, HTML, plain text, Excel spreadsheets, peptide/mRNA FASTA files, or tumor-board review dossiers.

Rather than re-implementing genomics and immunology utilities inside one package, Vaxrank sits at the top of the modular OpenVax stack (Figure 1; Table 1). Each library owns one well-defined responsibility, so improvements in variant consequence modeling, RNA phasing, MHC nomenclature, mass-spectrometry evidence, or normal-tissue safety flow directly into Vaxrank.

![OpenVax Software Architecture and Data Flow into Vaxrank](assets/technical-report/figures/fig1_openvax_stack.svg)

*Figure 1. OpenVax software stack and data flow into Vaxrank. Reference atlases, variant annotation and RNA reconstruction, MHC prediction and ranking, and vaccine construct design are separated into modular libraries.*

**Table 1.** OpenVax libraries and versions evaluated in the Vaxrank `v3.110.0` benchmark suite (`benchmark_results.json`).

| Layer | Library | Tested Version | Responsibility & Handoff to Vaxrank |
| :--- | :--- | :--- | :--- |
| **Reference & Evidence** | [PyEnsembl](https://github.com/openvax/pyensembl) | `2.44.7` | Assembly-matched Ensembl GTF/FASTA annotations, transcripts, and full-proteome k-mer references (`GRCh38`, `GRCm38`, `CanFam3.1`). |
| **Reference & Evidence** | [OncoRef](https://github.com/pirl-unc/oncoref) | `1.64.1` | Multi-species `CTA = CA ∩ RA` specificity classifications, normal-tissue safety tiers, and HPA IHC / single-cell profiles across HPA, GTEx, TCGA, TARGET, and Beat AML [14]. |
| **Reference & Evidence** | [Hitlist](https://github.com/openvax/hitlist) | `2.99.0` | Curated mass-spectrometry immunopeptidomics evidence (HLA Ligand Atlas [8], Abelin MAPTAC Class II, cancer elutions) with allele and elution-condition provenance. |
| **Reference & Evidence** | [ORFdata](https://github.com/pirl-unc/orfdata) & [Osteosarc](https://github.com/iskandr/osteosarc) | `0.63.5` / `0.15.15` | Non-canonical ORF catalogs (`varcode.bind_orf_reference`) and checksummed public Sid osteosarcoma (`sid-osteosarc`) regional read cohorts. |
| **Reference & Evidence** | [PirlyGenes](https://github.com/openvax/pirlygenes) & [DataCache](https://github.com/openvax/datacache) | `6.4.5` / `1.38+` | Tumor/normal reference expression matrices, cohort proxy lookups, and SHA-256 verified cache management. |
| **Variant & RNA** | [Varcode](https://github.com/openvax/varcode) | `14.7.2` | Somatic SNV/indel/SV consequence modeling (`EffectCandidate`, `MutantTranscript`), cis-haplotype collapse (`collapse_cis=True`), `GermlineContext`, and opt-in DNA-only fallback. |
| **Variant & RNA** | [Isovar](https://github.com/openvax/isovar) | `1.107.7` | Tumor RNA-seq read assembly, co-somatic & germline phasing (`variant_orfs`), bundled ncORF screening, `viral-rna` ORF discovery, and fusion/SV junction verification. |
| **Immunogenicity** | [MHCgnomes](https://github.com/pirl-unc/mhcgnomes) | `3.103.6` | Species-agnostic MHC allele parsing, normalization, and expressed-vs-null allele boundaries (`HLA`, `DLA`, `H2`, `Mamu`). |
| **Immunogenicity** | [MHCtools](https://github.com/openvax/mhctools) | `4.14.6` | Predictor wrappers for NetMHCpan 4.2 [6], NetMHCIIpan, MHCflurry (`2.5.38`) [7], MixMHCpred, and Pepsickle cleavage inference. |
| **Immunogenicity** | [Topiary](https://github.com/openvax/topiary) | `5.128.0` | Declarative scoring/filtering DSL (`affinity`, `presentation`, `cleavage`, `foreignness`), cached contextual scans, whole-peptide half-life (`predict_from_named_peptides`), and scalar `peptide_properties()`. |
| **Vaccine Design** | **Vaxrank** | `3.110.0` | Unified antigen admission, germline-aware self-proteome & IHC safety gating, longitudinal/scRNA tracking, multi-pool SLP & Held-Karp DP mRNA assembly (DnaChisel/CodonFM/Biotite), `vaxrank audit`, clinical reports, and replay. |

## Ranking Antigens, Self-Screening, and Construct Design

*Methods*

### Ranking mutations and antigens

In the default `openvax-v1` scoring mode—carried forward from Vaxrank 1.x [1] for backward compatibility—each expressed coding mutation is ranked by combining its tumor RNA read support with the aggregate predicted MHC binding of overlapping non-self peptides:

```text
RankingScore      = ExpressionScore * TotalBindingScore
ExpressionScore   = sqrt(# RNA reads supporting variant allele)
TotalBindingScore = sum_{s in subsequences} sum_{a in alleles} BindingScore(s, a)
```

By default, `BindingScore` is a logistic transformation of predicted affinity that loosely reflects the probability of T-cell recognition. Only subsequences overlapping targetable residues (mutated amino acids, fusion junctions, or admitted viral/CTA spans) and absent from the host self-proteome contribute to `TotalBindingScore`.

In Vaxrank 3.x, filtering and ranking are expressed through Topiary's declarative DSL (`vaxrank/epitope_dsl.py`). Users can keep `openvax-v1` or switch to named policies that incorporate eluted-ligand presentation (`presentation-v1`), blended presentation and affinity (`presentation-ba-v1`), C-terminal cleavage context (`presentation-ba-cterm-v1`), and Hitlist mass-spectrometry evidence while excluding drug- or cytokine-perturbed elutions from baseline presentation boosts. When DNA-only fallback is explicitly enabled without tumor RNA, variants are ranked by `TotalBindingScore` alone, and unphased somatic variants falling in the same coding codon are skipped with a warning rather than emitting nonexistent single-SNV peptides.

### Self-proteome screening and tumor-specificity admission

Every candidate peptide is screened against a compact k-mer index built from all translated biotypes of the matching Ensembl release (`vaxrank/reference_proteome.py`). When patient germline variants are available, `GermlineProteomeOverlay` adds germline-translated peptides to the self check without mutating shared Ensembl caches. For admitted cancer–testis antigens, Vaxrank excludes OncoRef's CTA gene universe from the self index so CTA epitopes are not discarded against themselves, while still removing any peptide that matches a non-CTA normal human protein verbatim (`occurs_in_non_CTA_reference`).

Non-somatic antigens—viral ORFs, CTAs, ERVs, splice isoforms, and supplied fusion assemblies—are held out unless paired with an explicit `TumorSpecificityAttestation` backed by domain criteria (such as OncoRef canonical status and quantitative tumor TPM for CTAs, or complete-ORF verification for viral assemblies).

### Manufacturability, peptide pools, and mRNA assembly

Long peptides are attractive immunologically, but they can be hard to synthesize by solid-phase chemistry. As in Vaxrank 1.x, Vaxrank selects the amino-acid window around each targetable region to avoid cysteine residues, hydrophobic 7-mer stretches (overall and at the C-terminus), N-terminal glutamine/glutamic acid/cysteine/asparagine, C-terminal cysteine/proline, and asparagine–proline bonds. Per-peptide physicochemical scoring uses Topiary's scalar `peptide_properties()` helper directly without constructing intermediate DataFrames. Manufacturability affects window placement rather than biological rank; optional self-trimming (`w = 0.25`) can also shorten flanking regions to shed wild-type self-epitopes while preserving target epitopes.

For clinical peptide vaccines split across multiple injection sites (`vaxrank/peptide_pools.py`), `PeptidePoolPolicy` partitions constructs across pools to separate peptides competing for the same MHC allele (strong ≤ 0.5% rank weight 3.0, medium ≤ 2.0% rank weight 1.0, allele competition weight 100.0), disperse cysteine-containing peptides to prevent disulfide cross-linking (weight 10.0), and balance GRAVY (weight 2.0) and net charge (weight 1.0) at formulation pH.

For concatenated mRNA vaccines (`vaxrank/mrna.py`, `vaxrank/junction_swap.py`, `vaxrank/mrna_cds.py`), Vaxrank assembles modular FixVac/iNeST architectures (5' UTR, signal peptide, linked antigens, MITD trafficking domain, 3' UTR, and poly(A) tail). Because concatenating antigens can create unintended chimeric epitopes across junctions, Vaxrank solves exact Held-Karp dynamic programming (`n ≤ 12`, local search above) to jointly pick antigen order and per-junction linkers that minimize predicted neo-junction binders. Coding sequences can be optimized with DnaChisel [9] (using `MRNACDSOptimizationPolicy.synthesis_safe()` to enforce 35–68% 50-nt window GC, max 5-nt homopolymers, uridine depletion, and T7 terminator avoidance), LinearDesign, or an opt-in isolated NVIDIA CodonFM backend (`80m`–`5b-cdwt`), followed by independent translation verification via Biotite [10].

Finally, `vaxrank audit` (`vaxrank/construct_audit.py`) inspects complete assembled constructs for MHC presentation, proteolytic processing coverage, and optional whole-peptide serum half-life (via Topiary's `predict_from_named_peptides`) without altering biological ranking.

## Evaluation Across Public Cancer Cohorts

*Results*

### Full-exome SEQC2 HCC1395 v1.2 breast cancer evaluation

To test Vaxrank at realistic whole-exome scale, we ran the full high-confidence GRCh38 somatic truth set for the SEQC2 breast cancer reference line **HCC1395/BL** [11] (39,560 SNVs and 1,922 indels; 41,482 total WGS calls) on its published Class I HLA genotype (`HLA-A*29:02`, `HLA-B*08:01`, `HLA-B*45:01`, `HLA-C*06:02`, `HLA-C*07:01`) using NetMHCpan 4.2c (Figure 2; Supplementary Table S2).

![Full-Exome SEQC2 HCC1395 v1.2 Evaluation with NetMHCpan 4.2c](assets/technical-report/figures/fig2_hcc1395_full_exome.svg)

*Figure 2. Full-exome evaluation on the SEQC2 HCC1395 v1.2 somatic truth set with NetMHCpan 4.2c. (A) Filtering funnel from 41,482 whole-genome truth calls to 32 strong-binder neoantigens (IC50 ≤ 50 nM). (B) Distribution of 192 ranked neoantigen candidates across missense SNVs, frameshifts, in-frame deletions, and stop-loss mutations.*

Projecting the 41,482 WGS calls onto protein-coding exons yields 1,116 exonic variants. During coding annotation, Vaxrank's unphased same-codon guard automatically caught and held out **12 somatic SNVs across 6 real same-codon collisions** (`PRSS22`, `FKTN`, `ATP8A2`, `DBN1`, `TRIB1`, and `KNL1`) rather than fabricating single-SNV peptides. The remaining **368 protein-altering variants** comprised 317 missense substitutions, 19 frameshifts, 17 premature stops, 9 in-frame deletions, 3 stop-losses, and 3 complex substitutions.

Scoring all 368 coding variants with NetMHCpan 4.2c produced **192 ranked neoantigen candidates** (170 missense substitutions, 13 frameshifts, 6 in-frame deletions, and 3 stop-loss extensions), including **111 variants with IC50 ≤ 500 nM** and **32 strong-binder variants (IC50 ≤ 50 nM)**. Four variant classes appeared in the top 10 ranked candidates: `OR51L1` stop-loss (`VLRRRTSVL`, 5.54 nM, presentation 0.888, `HLA-B*08:01`), `SYNE3` substitution, `MUC16` frameshift (`YRKGLPLPI`, 28.08 nM, `HLA-C*06:02`), `GPR68` frameshift, `NPW`, `SELENOO`, `DNAH10`, `ENPP2` (`STEERHFLY`, 21.00 nM, `HLA-A*29:02`), `CYBRD1`, and `ALG5` in-frame deletion. Across all ranked 25-aa windows, exact GRCh38 self-proteome matching removed **108 of 446 (24.2%)** predicted window 9-mers.

### Sid (`IPISRC044`) osteosarcoma: multi-platform RNA and selection policies

The public CC0 Sid osteosarcoma dataset tests multi-platform RNA reconstruction, complex variants, and selection policies (Figure 3). Across 44 loci and 164 catalogued RNA products (6,197 completed rows), Illumina libraries recover alternate RNA evidence for 41/44 loci and validated local protein windows for **39/44** (37 exact). ONT long-read products recover alt evidence for 36/44 loci and validated protein windows for **30/44** (29 exact), while the single genomic-coordinate PacBio product recovers **3/44**. Platforms and libraries are kept in separate denominators rather than pooled as biological replicates.

Among complex candidates, **12 RNA-verified antigens** pass admission—including in-frame deletions (`GTF3C5`, `RNF213`), frameshifts (`TECPR1`, `GLIS3`, `KTN1`), RNA-phased haplotypes (`MAP2`, `NTF3`), long-read phased contexts (`CD109`, `ZNF436`), and multi-transcript loci (`DYNC1H1`, `NAV2`). By contrast, **9 structural-variant junctions** (`FOXO3::STRADA/CCDC47`, `PARD3B::CDKN2B`, `AMPH`, `DLG5`, `AFF3`, `KEAP1`, `GABBR1::SLC29A1`, `OTUD7A::FMN1`, and a chr21 junction) remain held out because no translated RNA junction is observed (`no_translation`). Two additional pinned fusion cases (`ATP5MG::KMT2A`, `TPST1::CRCP`) exercise junction-spanning targetable masks.

Across 7 pinned policy cases (6 eligible; `H1-2` excluded by RNA filters), `openvax-v1` reproduces historical scores with 100% parity. Switching to `presentation-v1` or `presentation-ba-v1` shifts window boundaries on 3 of 6 eligible cases (`DYNC1H1 CeGaT`, `EXOC4 JLF`, `EXOC4 CeGaT`). Turning on self-trimming (`w = 0.25`) under `presentation-ba-v1` shortens the 30-aa `DYNC1H1` window to 21 aa (`KHGKRFHATISFDTDTGLKQA`), lowering non-CTA self-epitope score by **60.6%** (`0.2143 → 0.0844`, and by **63.6%** under `presentation-v1`, `0.4086 → 0.1488`) while keeping **100%** of the target epitope score. Pepsickle C-terminal cleavage coverage drops to **5.9%** on the 9-aa `DYNC1H1 minimal` context versus 66.3–77.4% on longer windows, which is why Vaxrank treats cleavage as a context-gated annotation rather than a hard filter.

![Sid Human Osteosarcoma Platform Coverage and Selection Policy Benchmarks](assets/technical-report/figures/fig3_sid_platform_and_policies.svg)

*Figure 3. Sid (`IPISRC044`) osteosarcoma RNA ORF recovery across Illumina, ONT, and PacBio products (A) and self-epitope score reduction from self-trimming at 100% target-score retention (B).*

### Viral, long-read RNA, cis-phasing, and cross-species cohorts

We evaluated five additional public RNA-backed cohorts spanning viral oncoproteins, long-read RNA sequencing, cis-phased melanoma variants, and non-human species (Table 2; Figure 4; Supplementary Table S3).

**Table 2.** Public cancer datasets, reference assemblies, and MHC alleles evaluated across cohorts.

| Cohort | Antigen Category | Species & Assembly | Primary Data Source | MHC Alleles & Provenance |
| :--- | :--- | :--- | :--- | :--- |
| **SEQC2 HCC1395/BL (Full)** | Full-Exome SNV, Indel, Frameshift, Stop-Loss | Human (`GRCh38`, Ensembl 93) | SEQC2 v1.2 truth VCFs [11] (41,482 WGS calls) | `HLA-A*29:02`, `HLA-B*08:01`, `HLA-B*45:01`, `HLA-C*06:02`, `HLA-C*07:01` (`CVCL_1249`) |
| **Sid (`IPISRC044`)** | SNV, Indel, Frameshift, Phased Haplotype, SV Audit | Human (`GRCh38`) | [AWS Open Data `sid-osteosarc` (CC0)](https://registry.opendata.aws/sid-osteosarc/) via `osteosarc` | Patient clinical Class I (5 expressed alleles; clinical null `HLA-A*01:11N` unpredicted) |
| **SiHa (`GSM4785628`)** | Viral Oncoprotein (HPV16 E7) | Human (`GRCh38`) + HPV16 | [GEO GSM4785628](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4785628) / [SRA SRR12650977](https://www.ncbi.nlm.nih.gov/sra/SRR12650977) via `isovar` | `HLA-A*24:02`, `HLA-B*40:02`, `HLA-C*03:04` (`CVCL_0032`, homozygous) |
| **HCC1395/BL (ONT RNA)** | Long-Read ONT cDNA vs Direct RNA | Human (`GRCh38`, Ensembl 93) | SEQC2 + `PRJNA934933` (`SRR23456710`, `SRR23456709`) [11] | `CVCL_1249` Class I alleles |
| **COLO829/BL** | Somatic SNV, Cis-MNV, & Germline Overlay | Human (`GRCh38`, Ensembl 93) | SMaHT truth VCF + CCLE RNA `SRR8615617` (`PTBP3`, `KATNA1`, `PRC1`) | `HLA-A*01:01`, `HLA-B*08:01`, `HLA-B*40:02`, `HLA-C*03:04`, `HLA-C*07:06` (`CVCL_1137`) |
| **Canine `WLOS_0001`** | Cross-Species Somatic SNV (`TP53`) | Dog (`CanFam3.1`, Ensembl 98) | Gardner et al. (2019) [12], tumor RNA `SRR8691780` | Illustrative `DLA-88*501:01`, `DLA-88*034:01` (*native DLA unpublished; TP53-only self*) |
| **Mouse `B16-F10`** | Murine Somatic SNV & Frameshift | Mouse (`GRCm38`, Ensembl 93) | Castle et al. (2012) [13] fixture (`tests/data/b16.f10`) | `H2-K*b`, `H2-D*b` (C57BL/6 H-2b haplotype) |

![Cross-Category Epitope Affinity Landscape and Exact Self-Proteome Safety Filtering](assets/technical-report/figures/fig4_epitope_landscape.svg)

*Figure 4. Top non-self epitope affinity from NetMHCpan 4.2c across antigen categories (A) and the fraction of predicted window epitopes removed by exact host self-proteome matching (B).*

- **SiHa (`GSM4785628`) HPV16 E7:** Isovar's bounded 23-fragment RNA slice yields 13 viral coding predictions: one complete 98-aa HPV16 E7 ORF carrying the sample's L28F substitution relative to RefSeq `NP_041326.1`, plus 12 partial fragments. Without an explicit attestation, Vaxrank admits 0 of 13 (`rna_is_not_tumor_specificity`). With a viral attestation and `allow_partial=False`, it admits only the complete 98-aa E7 ORF (preserving L28F) and holds out all 12 partials, recovering the canonical HPV16 E7 49–57 epitope `RAHYNIVTF` (**38.55 nM**, presentation 0.6847, `HLA-C*03:04`) with 0 exact GRCh38 self hits.
- **HCC1395/BL ONT cDNA vs. direct RNA:** ONT cDNA (`SRR23456710`) reconstructs `PRDX5 p.F157L` (`chr11 g.64320895T>C`, 22 alt reads, 6 fragments) while excluding untranslated `OSTC`. Eight of 17 predicted 9-mers are removed by exact GRCh38 self-matching; the best mutant 9-mer (`LLADPTGAL`, `HLA-B*08:01`) has IC50 = 6,518.20 nM and is withheld at `< 5,000 nM`. On ONT direct RNA (`SRR23456709`), despite 18 alt reads at `PRDX5`, Isovar produces 0 default translations and Vaxrank emits 0 peptides rather than falling back silently to DNA.
- **COLO829/BL (RNA, cis-MNVs, and germline overlay):** Seven of 8 somatic loci translate in CCLE RNA (`SRR8615617`) while `SH3BP4` and a 0-RNA cross-sample control are excluded. Six translated loci produce `< 5,000 nM` binders (Supplementary Table S3), led by `ARHGAP5 p.T437I` (`EMKEKFKKI`, **82.47 nM**, presentation 0.8804, `HLA-B*08:01`) and `NAXD p.P205S` (`VLTSNHVEF`, 834.67 nM), with 11/22 predicted window 9-mers screened out as self. On real COLO829 dipyrimidine substitutions, cis-haplotype collapse removes ghost single-SNV predictions on `PTBP3` (`p.P43L`/`p.P43S` → `p.P43F`) and `KATNA1` (`p.P241S` → `p.P241L`). On `PRC1`, attaching the patient germline variant (`chr15:90970444 T>C`, `p.Y511C`) via `GermlineProteomeOverlay` catches germline 9-mer `GTVCHSPVS` (missed by canonical GRCh38) while preserving compound somatic epitope `PIFEGTVCH`.
- **Canine `WLOS_0001` and Mouse `B16-F10`:** In canine osteosarcoma (`TP53`, `5:32563056 G>A`, `SRR8691780` [12]), Vaxrank reconstructs mutant protein from 297 alt / 107 ref RNA reads, parses `DLA-88*501:01` and `DLA-88*034:01` via MHCgnomes, and filters 13/17 wild-type 9-mers. In mouse `B16-F10` (`GRCm38`, `H2-K*b`, `H2-D*b` [13]), unexpressed loci are excluded and NetMHCpan 4.2c ranks `Phip p.T441N` (`VIHAVNNM`, 470.34 nM, `H2-K*b`) ahead of `Wdr13 p.S460I` (`SAPVLDVIV`, `H2-D*b`, presentation 0.5371).

### Genome-wide self-proteome audit of canonical human CTAs

Shared cancer–testis antigens are attractive vaccine targets when tumors lack abundant clonal neoantigens, but gene-level tissue restriction does not guarantee peptide-level uniqueness when CTAs belong to multi-gene paralog families. We screened all **621 primary-assembly protein-coding canonical human CTAs** in OncoRef `1.64.1` (278,438 unique 9-mers) against the **10,025,998 unique 9-mers** of the Ensembl 93 primary-assembly non-CTA human proteome (Figure 5; Table 3).

![Genome-Wide Exact Non-CTA Self-Proteome Audit of OncoRef Canonical CTAs](assets/technical-report/figures/fig5_cta_genome_wide_self.svg)

*Figure 5. Genome-wide exact non-CTA self-proteome audit of 621 canonical human CTAs in OncoRef `1.64.1`. (A) Distribution of canonical CTAs by fraction of 9-mers matching non-CTA normal human proteins. (B) Collision rates and matched non-CTA partner genes for clinical CTAs versus high-collision paralog CTAs.*

Across the genome, **308 of 621 canonical CTAs (49.6%)** share at least one exact 9-mer with a non-CTA normal human protein, representing **18,422 of 278,438 unique 9-mers (6.62%)**. Twelve canonical CTAs have > 75% of their 9-mers matching non-CTA proteins verbatim—most strikingly **`POTEF`** (**964/1,040 = 92.7%** matching skeletal, vascular smooth-muscle, and beta actin `ACTA1`, `ACTA2`, and `ACTB` due to its POTE–actin domain), **`GK3P`** (87.5% matching glycerol kinase `GK`), and **`RGPD4`** (87.1% matching `RANBP2`), while testis-specific poly(A) polymerase **`PAPOLB`** shares 41.2% of its 9-mers with ubiquitous `PAPOLA` and `PAPOLG`. Even clinically established CTAs contain occasional non-CTA paralog hits (`PRAME` 7/501 = 1.4%; `MAGEA1` 3/301 = 1.0%; `MAGEA3` 2/306 = 0.7%; `MAGEA4` 2/309 = 0.6%), whereas `CTAG1B` (NY-ESO-1) and `SSX2` have zero exact non-CTA 9-mer collisions (Table 3). Under NetMHCpan 4.2c (`HLA-A*02:01`, `HLA-A*24:02`, `HLA-B*07:02`), exact non-CTA screening removes 6/111 predicted `PRAME` 9-mers and 2/42 `MAGEA4` 9-mers while retaining canonical binders `NLTHVLYPV` (6.66 nM), `KVLEHVVRV` (13.34 nM), and `RLLEFYLAM` (19.21 nM).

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

Comparing the primary-assembly scan against the full Ensembl 93 release (including alternate haplotype and patch contigs `CHR_HSCHR*`) also uncovered an upstream gene-identity bug ([pirl-unc/oncoref#875](https://github.com/pirl-unc/oncoref/issues/875)): 25 alt-haplotype/patch Ensembl 93 gene IDs across 15 canonical CTAs (including `NLRP7`, `CTAGE1`, `CTAGE6`, and `C6orf10`) were left unmapped during CTA exclusion resolution, causing 100% of `NLRP7` (1,029/1,029) and `CTAGE1` (737/737) 9-mers to collide with their own alt-contig copies.

### Clinical-scale SLP pooling and synthesis-safe mRNA construct design

We evaluated multi-pool peptide formulation and mRNA assembly at realistic clinical vaccine sizes using the top-ranked **HCC1395** neoantigens alongside **COLO829** (Figure 6; Table 4).

![Clinical-Scale Construct Design: Multi-Pool SLPs and Synthesis-Safe mRNA](assets/technical-report/figures/fig6_construct_design_and_pooling.svg)

*Figure 6. Clinical-scale construct design benchmarks. (A) Multi-pool partitioning of the top 20 HCC1395 25-aa SLPs across 1–4 injection pools reduces same-MHC-allele binder pairs by 80.3% (`427 → 84`) and disperses cysteine-containing peptides (`3 → 1` per pool). (B) On a 10-antigen HCC1395 FixVac mRNA construct (`1,536 nt`), DnaChisel synthesis-safe optimization reduces peak 50-nt window GC from 88% to 68%, trims homopolymers from 7 nt to 4 nt, and eliminates both commercial synthesis flags.*

Partitioning the **top 20 HCC1395 25-aa SLPs** across 1 to 4 injection pools cuts same-MHC-allele binder pairs from **427** (single pool) to **198** (-53.6%, 2 pools), **122** (-71.4%, 3 pools), and **84** (-80.3%, 4 pools), while reducing maximum cysteine-containing peptides per pool from **3 to 1** by 3 pools (eliminating intra-pool disulfide pairing) in **0.03 s** (Table 4). On the smaller 9-peptide COLO829 + CTA set, 3 pools eliminate 100% of same-allele pairs (`10 → 0`) and scalar `topiary.peptide_properties()` matches batch DataFrame scoring on 9 of 9 constructs.

**Table 4.** Multi-pool SLP partitioning of the top 20 HCC1395 25-aa neoantigens (`PeptidePoolPolicy` defaults, pH 7.0).

| Pools | Constructs | Same-Allele Pairs | Reduction vs. 1 Pool | Max Cys / Pool | GRAVY / Charge Spread |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `1` | `20` | `427` | `0.0%` | `3` | `0.000` / `0.000` |
| `2` | `20` | `198` | **-53.6%** | `2` | `0.130` / `0.290` |
| `3` | `20` | `122` | **-71.4%** | `1` | `0.160` / `0.460` |
| `4` | `20` | `84` | **-80.3%** | `1` | `0.210` / `1.650` |

Assembling the **top 10 HCC1395 neoantigens** into a FixVac-style mRNA construct (`tPA` signal peptide, linkers, `HLA_B` MITD, `HBB` 5' UTR, `HBB_FI` 3' UTR, 120-nt poly(A); `1,536 nt` total, `1,098 nt` CDS / `365 aa`) shows why naive codon optimization fails manufacturing checks (Supplementary Table S4). Selecting the highest-frequency human codon per amino acid (`use_best_codon`, CAI `1.000`) produces **69.9% overall GC**, a **88% peak 50-nt GC window**, and a **7-nt cytosine homopolymer**, triggering **2 synthesis flags** (`max_50nt_gc=0.88>0.68`, `homopolymer_Cx7>5`). Enabling `MRNACDSOptimizationPolicy.synthesis_safe()` with DnaChisel brings overall GC to **63.8%**, lowers peak 50-nt window GC by 20 percentage points to **68%** (range 50–68%), reduces max homopolymer length to **4 nt**, maintains high CAI (**0.900**), yields **0 synthesis flags** and **0 T7 terminators**, and passes independent Biotite translation verification in **13.4 s**.

Junction neo-epitope reduction depends on antigen boundary motifs. On the **5-antigen COLO829** FixVac construct (`1,107 nt`), joint Held-Karp DP antigen reordering and per-junction linker selection (`AAA`, `G3S`) eliminates **100% of strong neo-junction binders (`2 → 0`)** and halves mild+strong binders (`4 → 2`), whereas fixed-order linker swapping leaves all 4 unchanged. On the **10-antigen HCC1395** construct (which includes anchor-dense frameshift and stop-loss termini adjacent to the fixed `tPA` and `HLA_B` MITD domains), Held-Karp DP reorders the construct (`reordered=True`) but hits an irreducible floor of `2` strong / `4` mild+strong junction binders—showing why reporting residual junction burden explicitly in the output dossier remains important even after optimization.

### Performance

Table 5 reports wall-clock runtimes for the full SEQC2 HCC1395 v1.2 evaluation on an Apple Silicon MacBook (10-core, 32 GB RAM). Loading all 41,482 WGS calls, projecting to 1,116 exonic variants, annotating 368 coding variants, and applying the cis-somatic guard took **40.9 s** combined. Running NetMHCpan 4.2c across all 368 variants × 5 HLA alleles took **18.1 s** in a single batched Topiary call (versus **747.2 s** when invoking NetMHCpan as one subprocess per variant), while 20-peptide multi-pool SLP partitioning took **0.03 s** and 10-antigen mRNA Held-Karp DP + DnaChisel synthesis-safe optimization took **13.4 s**.

**Table 5.** Wall-clock performance on full-genome SEQC2 HCC1395 v1.2 (Apple Silicon, NetMHCpan 4.2c, 5 HLA alleles).

| Stage | Input Size | Wall Time (s) | Notes |
| :--- | :--- | :--- | :--- |
| **Load WGS truth VCFs** | 41,482 calls (SNV + indel) | `2.4` | SEQC2 v1.2 via `datacache` + `varcode` |
| **Exome exon projection** | 41,482 → 1,116 exonic | `15.9` | PyEnsembl GRCh38 coding exon intervals |
| **Coding annotation + cis guard** | 1,116 → 368 coding (12 skipped) | `22.7` | Varcode translation + 6 same-codon collisions |
| **NetMHCpan 4.2c (batched)** | 368 variants × 5 alleles | `18.1` | Single batched Topiary call (vs. `747.2 s` per-variant) |
| **20-SLP multi-pool sweep** | 20 SLPs × 1–4 pools | `0.03` | `PeptidePoolPolicy` default weights |
| **10-antigen mRNA assembly** | 10 antigens (`1,536 nt`) | `13.4` | Held-Karp DP + DnaChisel synthesis-safe + Biotite check |

## Limitations

*Discussion*

It is important to note that predicted MHC binding and presentation remain only a loose proxy for T-cell immunogenicity [1]. Even when a peptide is genuinely presented by a patient's MHC molecules, current models cannot reliably predict whether a patient has reactive T-cell receptors or whether vaccination will generate an effective anti-tumor response.

Similarly, tumor RNA read counts reflect library depth, tumor purity, and transcript decay rather than steady-state protein abundance, so clonality estimates (`--tumor-purity`, `--cn-segments`), single-cell expression, and MHC/antigen-processing loss checks should be included whenever available. Exact self-proteome screening is only as complete as the reference annotation and germline calls supplied—as our discovery of unmapped Ensembl 93 alt-haplotype CTA copies ([pirl-unc/oncoref#875](https://github.com/pirl-unc/oncoref/issues/875)) illustrates—and non-human or Class II predictors remain less densely trained than human Class I models. Finally, whole-peptide half-life predictions and codon language models (CodonFM) are formulation aids rather than substitutes for wet-lab validation.

<!-- PART: SUPPLEMENT -->

## Supplementary Information

*Supplementary Information*

**Table S1.** Summary of real-cohort and genome-wide benchmarks in `examples/whitepaper/benchmark_results.json` (NetMHCpan 4.2c).

| Module | Benchmark | Primary Quantitative Result | Key Finding |
| :--- | :--- | :--- | :--- |
| `1` | SEQC2 HCC1395 v1.2 (Full Exome) | 41,482 WGS → 368 coding → 192 ranked (`32` ≤ 50 nM, `111` ≤ 500 nM) | 12 unphased same-codon SNVs caught (6 genes); 108/446 (24.2%) self 9-mers removed |
| `2` | Sid (`IPISRC044`) Osteosarcoma | 39/44 ILMN, 30/44 ONT, 3/44 PacBio ORFs; 12 complex admitted; 9 SV held out | Platform denominators kept separate; self-trim cuts non-CTA self `-60.6%` at 100% target |
| `3` | Genome-Wide OncoRef CTAs (n = 621) | 308/621 (49.6%) CTAs share ≥ 1 exact non-CTA 9-mer (18,422/278,438 = 6.62%) | `POTEF` 92.7% actin collision; caught `oncoref#875` alt-contig aliasing gap (15 CTAs) |
| `4` | SiHa (`GSM4785628`) HPV16 E7 | 1/13 complete ORF admitted; `RAHYNIVTF` 38.55 nM (`HLA-C*03:04`); 0 self hits | 0/13 without attestation; 12 partials held out; sample L28F preserved |
| `5` | HCC1395/BL ONT cDNA vs dRNA | cDNA `PRDX5 p.F157L` translated (best 6,518.20 nM, 8 self filtered); dRNA 0 ranked | No silent DNA fallback on 0-translation direct RNA |
| `6` | COLO829/BL SMaHT + CCLE RNA | 7/8 translated, 6 ranked; top `ARHGAP5 p.T437I` `EMKEKFKKI` 82.47 nM; cis-MNV + `PRC1` | `PTBP3`/`KATNA1` ghosts collapsed; `PRC1` germline overlay catches `GTVCHSPVS` |
| `7` | Canine `WLOS_0001` & Mouse `B16-F10` | Dog `TP53` 297 alt / 107 ref (`DLA-88`); Mouse `Phip p.T441N` 470.34 nM (`H2-K*b`) | Cross-species MHC parsing (`mhcgnomes`) and self-proteome screening |
| `8` | Clinical-Scale SLP & mRNA Design | 20 HCC1395 SLPs: `427 → 84` pairs (-80.3%); 10-Ag mRNA: `88% → 68%` window GC | DnaChisel removes both synthesis flags; COLO829 5-Ag Held-Karp DP cuts strong `2 → 0` |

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

**Table S4.** FixVac-style mRNA CDS synthesis QC and Held-Karp DP junction optimization across HCC1395 (10 antigens) and COLO829 (5 antigens).

| Design Strategy | Construct | GC % (50-nt Window) | Homopolymer / T7 | Synthesis Flags & Junctions |
| :--- | :--- | :--- | :--- | :--- |
| **Naive `use_best_codon`** | HCC1395 10-Ag (`1,536 nt`) | `69.9%` (`50–88%`) | `7 nt` (`Cx7`) / `0` | **2 flags** (`max_50nt_gc=0.88>0.68`, `Cx7>5`); CAI `1.000` |
| **DnaChisel `synthesis_safe`** | HCC1395 10-Ag (`1,536 nt`) | **`63.8%` (`50–68%`)** | **`4 nt`** / `0` | **0 flags**; CAI `0.900`; Biotite PASS; `2` strong / `4` mild+strong |
| **Shared `(G4S)2` linker** | COLO829 5-Ag (`1,107 nt`) | Baseline | — | `2` strong / `4` mild+strong neo-junctions |
| **Joint Held-Karp DP** | COLO829 5-Ag (`1,107 nt`) | `70.6%` | `6 nt` / `0` | **`0` strong (-100%) / `2` mild+strong (-50%)**; Biotite PASS |

<!-- PART: APPENDICES -->

## Appendix A: Software Verification and Safety Contracts

*Appendix A*

Separate from the empirical cohort benchmarks above, Vaxrank includes deterministic contract tests (recorded in `benchmark_results.json` and enforced by CI) verifying that clinical edge cases are never silently coerced:

- **CTA admission outcomes (7-case matrix):** Against OncoRef `1.64.1` at a `5.0 TPM` threshold, canonical CTAs ≥ 5 TPM (`PRAME`, `MAGEA4`, `CTAG1B`) are admitted (`cta_canonical_expression_pass`); low-expression `PRAME` (`1.0 TPM`) is held out (`cta_expression_below_threshold`); `BIRC5` (`excluded_normal_expression`) and `CTAG2` (`excluded_somatic_leak`) are held out for clinical review (`cta_noncanonical_held_out`); and non-CTA `ALB` raises `CTAAdmissionError` (`not_in_oncoref_cta_universe`).
- **Matched-normal coverage states:** Normal DNA with `0/45x` coverage is marked `zero_alt_adequate_coverage` (`admitted`, 0 flags); underpowered `0/4x` is flagged `low_coverage` (`matched_normal_dna_low_coverage`); and `4/50x` alt support is automatically `held_out` (`observed_alt_support`).
- **Longitudinal biopsy states:** Persistent `ARHGAP5_SNV` (`T0=0.88 → T2=0.81`) and adequately powered loss (`SMG5_SNV`, `0.42 → 0.0` at `60x`) are separated from qualitative detection followed by an underpowered `0/3x` biopsy (`NAXD_SNV`), which stays `latest_unassessed` (`presence_only_ccf_unknown=True`, `region_mean=None`) rather than acquiring a false CCF of `0.0`.
- **Whole-construct audit (`vaxrank audit`):** Auditing the top 3 assembled 25-aa COLO829 SLPs returns `predictions_returned` (17 9-mers assessed per construct) while listing all three proteolytic compartments (`proteasomal`, `extracellular_serum`, `endolysosomal`) as explicitly unassessed until site-resolved cleavage observations are supplied.
- **Modality registry and explicit input checks:** Supported vaccine modalities (`peptide`, `mrna`) are defined in one place (`vaxrank/modalities.py::known_modalities()`) and shared across CLI parsing, construct assembly, YAML validation, replay identity tracking, and reporting. Silent no-op combinations are rejected early—for instance, passing `--num-epitopes-per-vaccine-peptide` with `--input-pvacseq` raises an immediate `ValueError` because pVACseq exports provide no flanking protein window (`source_sequence == peptide`). Construct antigen names follow a space- and parenthesis-free grammar (`GENE_SNV`, `XAGE1A_CTA/XAGE1B_CTA`) with `;`-delimited FASTA header fields (`antigens=`, `genes=`).

## Appendix B: Reproducing Benchmarks, Figures, and PDFs

*Appendix B*

All numbers in `examples/whitepaper/benchmark_results.json`, all six vector SVGs in `docs/assets/technical-report/figures/`, the living Technical Report PDF, and the frozen preprint PDFs can be reproduced from the repository:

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
6. Reynisson, B., Alvarez, B., Paul, S., Peters, B. & Nielsen, M. NetMHCpan-4.1 and NetMHCIIpan-4.0: improved predictions of MHC antigen presentation by concurrent motif deconvolution and integration of MS MHC eluted ligand data. *Nucleic Acids Research* 48, W449–W454 (2020).
7. O'Donnell, T. J., Rubinsteyn, A. & Laserson, U. MHCflurry 2.0: Improved pan-allele prediction of MHC class I-presented peptides by incorporating antigen processing. *Cell Systems* 11, 42–48 (2020).
8. Marcu, A. et al. HLA Ligand Atlas: a benign reference of HLA-presented peptides to improve T-cell-based cancer immunotherapy. *Journal for ImmunoTherapy of Cancer* 9, e002071 (2021).
9. Zulkower, V. & Rosser, S. DNA Chisel, a versatile sequence optimizer. *Bioinformatics* 36, 4508–4509 (2020).
10. Kunzmann, P. & Hamacher, K. Biotite: a unifying open source computational biology framework in Python. *BMC Bioinformatics* 19, 346 (2018).
11. Fang, L. T. et al. Establishing community reference samples, data and call sets for benchmarking cancer mutation detection using whole-genome sequencing. *Nature Biotechnology* 39, 1151–1160 (2021). https://doi.org/10.1038/s41587-021-00993-6
12. Gardner, H. L. et al. Canine osteosarcoma genome sequencing identifies recurrent mutations in DMD and the histone methyltransferase gene SETD2. *Communications Biology* 2, 266 (2019). https://doi.org/10.1038/s42003-019-0487-2
13. Castle, J. C. et al. Exploiting the mutanome for tumor vaccination. *Cancer Research* 72, 1081–1091 (2012). https://doi.org/10.1158/0008-5472.CAN-11-3722
14. Rubinsteyn, A. A multi-modal, anatomy-aware definition of safe cancer–testis antigens across humans, dogs, and mice (OncoRef). *OpenVax / PIRL-UNC* (2026). https://github.com/pirl-unc/oncoref
