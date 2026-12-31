# Vaxrank: Designing personalized cancer vaccines

Selecting tumor antigens and designing peptide and mRNA vaccines from somatic variants, tumor RNA, and MHC binding predictions

Alex Rubinsteyn*, Julia Kodysh, Isaac Hodes, Tim O'Donnell, John P. Finnigan, Nina Bhardwaj, Jeff Hammerbacher

OpenVax; Personalized Immunotherapy Research Lab (PIRL), Lineberger Comprehensive Cancer Center, University of North Carolina at Chapel Hill, Chapel Hill, NC, USA; Tisch Cancer Institute, Icahn School of Medicine at Mount Sinai, New York, NY, USA

### Abstract

Therapeutic vaccines targeting tumor-specific antigens are an established modality in personalized cancer immunotherapy. Vaxrank is an open-source computational tool for ranking tumor antigens and designing synthetic long peptide (SLP) or mRNA vaccine constructs from somatic variant calls, aligned tumor RNA-seq reads, and patient MHC alleles. Building on the original Vaxrank 1.x release used in the Mount Sinai PGV001 clinical trials, Vaxrank 4.2 extends support beyond single-nucleotide variants to indels, frameshifts, phased multi-nucleotide variants, structural rearrangements, viral oncoproteins, and cancer–testis antigens (CTAs) across humans, dogs, and mice, while also importing upstream epitope tables from LENS or pVACseq when desired.

We evaluate Vaxrank with NetMHCpan 4.2c on the full-genome SEQC2 HCC1395 v1.2 breast cancer reference set (41,482 somatic calls, 368 coding variants, 192 ranked neoantigens), a multi-platform human osteosarcoma dataset (Sid, 44 loci across 164 RNA products), four additional public tumor RNA datasets across three species, a genome-wide exact self-proteome screen of all 621 canonical human CTAs in OncoRef, and an empirical solid-phase peptide synthesis (SPPS) benchmark across 201,784 unique peptides curated in pepsynth v0.5.0. Nearly half of canonical CTAs (308/621; 49.6%) share at least one exact 9-mer with a non-CTA normal human protein, including actin-paralog sharing across 92.7% of POTEF, and full-annotation comparison exposed an Ensembl alternate-haplotype gene-aliasing bug affecting 15 CTAs. For peptide manufacturing, replacing Vaxrank's 2017 heuristics with chemistry-parameterized models separates probabilistic local-hydrophobicity risk (peak 7-mer GRAVY > 3.0: ~60% ambient-batch failure) from verified 90%–100% precision hard stops (Guo reverse-phase HPLC retention > 100, peak 7-mer GRAVY > 3.8, and >= 6 oxidation-prone Met/Trp/Cys residues at >= 95% purity), while exact Poisson-binomial modeling under an independent-trial assumption shows that dropping top-30% predicted-risk candidates raises the probability of delivering at least 16 of 20 clinical peptides from 15.9% (67.0% baseline) to 94.8%. Partitioning 20 HCC1395 SLPs across 4 injection pools reduces same-MHC-allele pairs by 80.3% (427 to 84), and synthesis-safe coding optimization lowers peak 50-nt GC on a 10-antigen mRNA construct from 88% to 68% while clearing all synthesis violations. Vaxrank is available under the Apache 2.0 license at [github.com/openvax/vaxrank](https://github.com/openvax/vaxrank) and on PyPI.

### Introduction

Mutated cancer proteins recognized by T cells, known as neoantigens, are an important component of a tumor-specific immune response [1–5]. Therapeutic vaccination against tumor antigens aims to induce or expand T cells against proteins expressed by a patient's tumor. Because few somatic mutations are shared across patients, most neoantigen vaccines are personalized by sequencing tumor and matched normal tissue and selecting mutated protein sequences predicted to be presented on tumor cells by major histocompatibility complex (MHC) molecules.

The first release of Vaxrank [1] was built for the Personalized Genomic Vaccine (PGV001) Phase I clinical trials at the Icahn School of Medicine at Mount Sinai [2, 3]. Given somatic variants, aligned tumor RNA-seq reads, and a patient's HLA type, Vaxrank assembled local mutant coding sequences from RNA reads via [Isovar](https://github.com/openvax/isovar), predicted MHC binding across overlapping peptides, ranked mutations by combining RNA support with predicted MHC binding, and positioned flanking amino acids to avoid residues that complicate solid-phase peptide synthesis.

Recent cancer vaccine trials have broadened both the antigen classes targeted and the manufacturing formats used [4–6]. Clinical programs now combine somatic SNVs with indels, frameshifts, phased multi-nucleotide variants, gene fusions, viral oncoproteins, and shared cancer–testis antigens (CTAs); formulate multi-pool SLPs or concatenated mRNA constructs; and require germline-aware self-proteome screening, multi-platform RNA verification, data-grounded peptide manufacturing triage, and cross-species MHC support for translational veterinary and preclinical studies. Vaxrank 4.2 expands the original workflow to cover these tasks from raw somatic variants and tumor RNA reads through final vaccine constructs.

### Related work

Several open-source pipelines address overlapping parts of neoantigen discovery and vaccine design. [pVACtools](https://github.com/griffithlab/pVACtools) (pVACseq, pVACfuse, and pVACvector) [7] is widely used for filtering and visualizing somatic and fusion neoantigens from VEP-annotated VCFs and includes a vector-ordering module for concatenated DNA or mRNA vaccines. [LENS](https://gitlab.com/landscape-of-effective-neoantigens-software) [8] is a Nextflow workflow that discovers candidate epitopes across SNVs, indels, fusions, splice variants, endogenous retroviruses, CTAs, and viruses directly from sequencing reads. [MuPeXI](https://services.healthtech.dtu.dk/services/MuPeXI-1.2/) [9], [Neopepsee](https://github.com/secims/Neopepsee) [10], and [nextNEOpi](https://github.com/icbi-lab/nextNEOpi) [11] automate end-to-end short-peptide neoantigen prioritization from exome and RNA-seq data. On the construct-engineering side, Schubert and Kohlbacher [12] and Dorigatti and Schubert [13] formalized joint epitope ordering and spacer selection for string-of-beads vaccines, while [DNA Chisel](https://github.com/Edinburgh-Genome-Foundry/DnaChisel) [14] and [LinearDesign](https://github.com/LinearDesignSoftware/LinearDesign) [15] optimize mRNA coding sequences for synthesis constraints or secondary-structure stability. For solid-phase peptide synthesis, PepSySco [25], automated flow synthesis UV modeling [27, 28], and large-scale synthetic HLA/tryptic proteomics libraries [26] provide empirical synthesis and recovery benchmarks that Vaxrank 4.2 integrates through Topiary and pepsynth.

Vaxrank differs from discovery-only pipelines in two ways. First, in its primary mode (somatic VCF + aligned tumor RNA-seq BAM + patient MHC alleles), Vaxrank assembles mutant protein sequences directly from tumor RNA reads via [Isovar](https://github.com/openvax/isovar) rather than relying solely on reference-transcript annotations and gene-level TPM tables, so co-occurring somatic or germline variants in phase on the same transcript are reflected directly in the translated sequence. Second, Vaxrank carries antigen selection through downstream construct engineering, including chemistry-parameterized SLP manufacturability assessment and portfolio delivery forecasting, multi-pool partitioning, exact junction-minimizing mRNA ordering, and synthesis-checked coding sequence optimization. Because some clinical groups already run [LENS](https://gitlab.com/landscape-of-effective-neoantigens-software) or [pVACseq](https://github.com/griffithlab/pVACtools) upstream, Vaxrank also provides optional import modes for their output tables so those predictions can feed directly into Vaxrank's self-screening, construct design, and reporting steps.

## Workflow and the OpenVax Stack

*Architecture*

In its primary workflow, Vaxrank takes somatic variants, aligned tumor RNA-seq reads, patient MHC alleles, a binding predictor, and the target vaccine modality (peptide, mRNA, or both), with an optional patient germline VCF for personalized self-screening (Figure 1). Optional import modes accept precomputed epitope tables from [LENS](https://gitlab.com/landscape-of-effective-neoantigens-software), [pVACseq](https://github.com/griffithlab/pVACtools), [Topiary](https://github.com/openvax/topiary), or saved Vaxrank Parquet v2 evidence archives, as well as viral RNA ORFs, gene fusions, and CTA expression tables. Outputs include PDF, HTML, plain text, and Excel reports, structured tumor-board review reports, peptide or mRNA FASTA files, vendor order forms, and checksummed Parquet archives for offline replay and fast columnar MHC allele-loss rescoring.

![Vaxrank workflow across the OpenVax stack](figures/fig1_openvax_stack.pdf)

*Figure 1. Overview of the Vaxrank workflow across the OpenVax stack. Primary runs start from somatic variants (VCF), tumor RNA-seq alignments (BAM), patient MHC alleles, and optional germline variants; optional import paths accept precomputed LENS or pVACseq tables, viral ORFs, or CTA expression.*

Rather than re-implementing genomics and immunology utilities inside one package, Vaxrank delegates each upstream step to a focused OpenVax library (Table 1): [PyEnsembl](https://github.com/openvax/pyensembl) for genome annotations and proteomes, [Varcode](https://github.com/openvax/varcode) for variant consequence modeling and cis-haplotype collapse, [Isovar](https://github.com/openvax/isovar) for tumor RNA read assembly and phasing, [MHCgnomes](https://github.com/pirl-unc/mhcgnomes) for species-agnostic MHC allele parsing, [MHCtools](https://github.com/openvax/mhctools) for predictor wrappers ([NetMHCpan](https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/) 4.2c [16], [MHCflurry](https://github.com/openvax/mhcflurry) 2.x [17], NetMHCIIpan, MixMHCpred, and Pepsickle 0.1.3), [Topiary](https://github.com/openvax/topiary) for shared protein-fragment target intervals, declarative scoring, and 164 Parakeet-accelerated single-peptide physicochemical descriptors and calibrated synthesis/stability models trained on [pepsynth](https://github.com/openvax/pepsynth), [OncoRef](https://github.com/pirl-unc/oncoref) [18] for CTA and normal-tissue safety annotations, and [Hitlist](https://github.com/pirl-unc/hitlist) for mass-spectrometry immunopeptidomics evidence (including the HLA Ligand Atlas [19]).

**Table 1.** OpenVax libraries and versions integrated in Vaxrank 4.2.0 (cohort benchmarks in Sections 4.1–4.5 were collected on Vaxrank 3.112.0 with NetMHCpan 4.2c; SPPS empirical curves in Section 4.6 were computed on Topiary descriptors and pepsynth).

| Layer | Library | Version | Responsibility |
| :--- | :--- | :--- | :--- |
| **Reference & Evidence** | [PyEnsembl](https://github.com/openvax/pyensembl) | 2.48.8 | Assembly-matched Ensembl GTF/FASTA annotations, transcripts, and proteomes (GRCh38, GRCm38, CanFam3.1). |
| **Reference & Evidence** | [OncoRef](https://github.com/pirl-unc/oncoref) | 1.67.38 | Multi-species CTA classifications, verified sequence bundles, and normal-tissue expression profiles across HPA, GTEx, TCGA, TARGET, and Beat AML [18]. |
| **Reference & Evidence** | [Hitlist](https://github.com/pirl-unc/hitlist) | 2.226.0 | Curated mass-spectrometry immunopeptidomics datasets (HLA Ligand Atlas [19], MAPTAC Class II, tumor elutions with condition provenance). |
| **Reference & Evidence** | [pepsynth](https://github.com/openvax/pepsynth) | 0.5.0 | Curated empirical SPPS synthesis, LC-MS recovery, on-resin aggregation, and 21-day aqueous stability benchmarks (~430k peptides) and source-calibrated L2 models (schema 2.0). |
| **Reference & Evidence** | [ORFdata](https://github.com/openvax/orfdata) & [Osteosarc](https://github.com/iskandr/osteosarc) | 0.86.2 / 0.15.18 | Non-canonical ORF catalogs, translation tables, and the public CC0 Sid osteosarcoma regional read cohort. |
| **Variant & RNA** | [Varcode](https://github.com/openvax/varcode) | 15.21.12 | Somatic SNV, indel, and structural-variant consequence modeling, cis-haplotype collapse, and germline context. |
| **Variant & RNA** | [Isovar](https://github.com/openvax/isovar) | 2.39.5 | Tumor RNA-seq local translation, co-somatic and germline phasing, viral RNA ORF assembly, fusion verification, and multi-platform soft-clip screening. |
| **Immunogenicity** | [MHCgnomes](https://github.com/pirl-unc/mhcgnomes) | 3.108.0 | Species-agnostic MHC allele parsing and normalization (HLA, DLA, H2, Mamu), separating expressed and null alleles. |
| **Immunogenicity** | [MHCtools](https://github.com/openvax/mhctools) | 4.55.0 | Uniform Python interface to NetMHCpan 4.2c [16], NetMHCIIpan, MHCflurry [17], MixMHCpred, and Pepsickle 0.1.3. |
| **Immunogenicity** | [Topiary](https://github.com/openvax/topiary) | 6.70.0 | Shared protein-fragment pipeline, declarative epitope scoring, cached predictions, and 164 Parakeet-accelerated single-peptide descriptors with 7 source-calibrated synthesis, recovery, and stability models. |
| **Vaccine Design** | **Vaxrank** | 4.2.0 | Antigen ranking, germline-aware self-proteome screening, Parquet v2 replay, columnar LOH rescoring, chemistry-parameterized SPPS manufacturability and portfolio delivery forecasting, multi-pool SLP formulation, mRNA construct design, and reporting. |

## Methods

*Methods*

### Ranking mutations and antigens

In the openvax-v1 scoring mode (retained from Vaxrank 1.x [1] for backward compatibility), each expressed coding mutation is ranked by multiplying its tumor RNA read support by the aggregate predicted MHC binding of overlapping non-self peptides:

$$\text{RankingScore} = \text{ExpressionScore} \cdot \text{TotalBindingScore}$$

$$\text{ExpressionScore} = \sqrt{\text{\# RNA reads supporting variant allele}}$$

$$\text{TotalBindingScore} = \sum_{s \in \text{subsequences}} \sum_{a \in \text{alleles}} \text{BindingScore}(s, a)$$

By default, BindingScore applies a logistic transformation to predicted binding affinity (midpoint 350 nM, width 150 nM) as a smooth proxy for T-cell recognition. Only peptides overlapping targetable residues (mutated amino acids, fusion junctions, or admitted viral/CTA spans) and absent from the host self-proteome contribute to TotalBindingScore.

Users can keep openvax-v1 or switch to named [Topiary](https://github.com/openvax/topiary) scoring policies that incorporate eluted-ligand presentation, blended presentation and affinity, C-terminal proteasomal cleavage, nascent protein synthesis flux, and [Hitlist](https://github.com/pirl-unc/hitlist) mass-spectrometry evidence (excluding drug- or cytokine-perturbed elutions from baseline presentation boosts). When DNA-only fallback is enabled without tumor RNA, variants are ranked by TotalBindingScore alone (or paired with patient bulk-RNA TPM), and unphased somatic variants landing in the same codon are skipped with a warning rather than translating separate single-SNV peptides. Mutant sequences and surviving wild-type comparators are batched across all variants into deduplicated predictor calls rather than invoking external CLI predictors per variant.

### Self-proteome screening and non-somatic antigen admission

Every candidate peptide is checked against an exact k-mer index built from all translated biotypes of the matching Ensembl release. When a patient germline VCF is supplied, germline-translated peptides are overlaid on the self-reference check without altering shared reference caches. For shared cancer–testis antigens, [OncoRef](https://github.com/pirl-unc/oncoref) CTA genes are excluded from the self index so CTA epitopes are not discarded against themselves, while any peptide matching a non-CTA normal human protein verbatim is still removed.

Non-somatic candidates (viral ORFs, CTAs, endogenous retroviruses, splice isoforms, and externally supplied fusion assemblies) are never admitted from tumor RNA presence alone. Admission requires explicit domain criteria, such as canonical [OncoRef](https://github.com/pirl-unc/oncoref) CTA status plus quantitative tumor TPM for CTAs, or complete-ORF verification for viral RNA assemblies.

### Chemistry-parameterized peptide manufacturability and portfolio delivery

Long peptides (typically 25–30 aa) offer practical advantages for dendritic-cell uptake and cross-presentation, but roughly one-third of clinical neoantigen SLPs fail conventional commercial solid-phase peptide synthesis (SPPS) or high-purity release [2, 24]. Vaxrank 1.x [1] used a fixed 10-element tie-breaker assuming ambient batch synthesis on Wang resin. Starting in Vaxrank 4.2, the default window-selection rule set uses a chemistry-parameterized, data-grounded assessment (preserving the 2017 tie-breaker under the openvax-v1 preset). Manufacturability guides flanking-window placement without altering biological antigen rank, and optional self-trimming (weight 0.25) shortens flanking regions when doing so removes wild-type self-epitopes while preserving target epitope score.

Responsibilities split cleanly across three layers. Empirical synthesis and stability datasets (~430,000 peptides across PepSySco ambient batch [25], JPT SPOT HLA-II and tryptic LC-MS recovery [26], CRG 21-day aqueous stability, AI4Aggregation and Peptimizer fast-flow synthesis [27, 28], Truex clinical SLPs [24], and Robinson neutral-pH Asn/Gln deamidation kinetics [29]) are curated and audited for censoring and mass-spectrometry blind spots in pepsynth v0.5.0 (model schema 2.0). Topiary 6.70.0 computes 164 process-agnostic single-peptide descriptors and seven source-assay calibrated L2 probability models accelerated in batch by Parakeet (explicitly modeling CRG filtered stability-table absence as a recovery transfer proxy whose clinical GMP target calibration remains unestablished). Vaxrank 4.2 layers an explicit synthesis and formulation profile onto those descriptors, parameterizing synthesis mode (ambient batch Fmoc, microwave Fmoc, 90 °C fast-flow automated flow peptide synthesis, or SPOT cellulose), solid support resin (Wang, 2-chlorotrityl chloride, Rink Amide, or cellulose ester), activation chemistry (uronium/base, carbodiimide/Oxyma, or PyAOP), RP-HPLC purity specification, formulation state (lyophilized, aqueous acidic, or aqueous neutral), and synthetic mitigations (Ser/Thr pseudoprolines, backbone Asp protection, and Boc-protected histidine), with identical expressiveness across CLI flags, YAML configuration, and Python.

Each candidate peptide is evaluated across four orthogonal risk axes in [0, 1] (on-resin synthesis risk, strictly mechanistic chiral epimerization risk decoupled from mass-spectrometry datasets because D- and L-histidine or cysteine are isobaric, RP-HPLC purification and solubility risk, and formulation-gated chemical stability risk), paired with a source-calibrated process-matched failure probability estimate, verified 90%–100% precision hard-stop cliffs, out-of-distribution flags for 20–30 aa clinical blind spots, and chemistry-matched advisories. At vaccine pool assembly time, Vaxrank evaluates an exact Poisson-binomial dynamic program under an independent-trial assumption over the heterogeneous per-peptide success probabilities $p_1, \dots, p_N$:

$$P\!\left(\sum_{i=1}^{N} X_i \ge K\right) = \sum_{k=K}^{N} \Pr\!\left(\sum_{i=1}^{N} X_i = k\right), \quad X_i \sim \text{Bernoulli}(p_i)$$

reporting expected delivered peptides, exact probabilities of delivering at least 16 or 18 constructs, high-risk and hard-stop counts, and the minimum order size required for 90% delivery confidence. Solid-phase synthesis heuristics do not apply to translated mRNA polyepitopes and are omitted automatically for mRNA-only runs.

### Peptide pooling and mRNA construct design

When SLP vaccines are divided across multiple injection sites, Vaxrank partitions peptides into pools to separate constructs competing for the same MHC allele (strong <= 0.5% rank weight 3.0, medium <= 2.0% rank weight 1.0, allele-competition weight 100.0), disperse cysteine-containing peptides to reduce disulfide cross-linking (weight 10.0), and balance GRAVY (weight 2.0) and net charge (weight 1.0) at formulation pH.

For concatenated mRNA vaccines, Vaxrank assembles FixVac/iNeST-style constructs (5' UTR, signal peptide, linked antigens, MITD trafficking domain, 3' UTR, and poly(A) tail). To minimize unintended chimeric epitopes spanning antigen boundaries [12, 13], Vaxrank uses exact Held-Karp dynamic programming ($n \le 12$, local search above) to jointly choose antigen order and per-junction linkers. Coding sequences can be optimized with [DNA Chisel](https://github.com/Edinburgh-Genome-Foundry/DnaChisel) [14] (enforcing 35–68% 50-nt window GC, max 5-nt homopolymers, uridine depletion, and T7 terminator avoidance), [LinearDesign](https://github.com/LinearDesignSoftware/LinearDesign) [15], or an opt-in NVIDIA CodonFM backend, followed by independent translation verification with [Biotite](https://www.biotite-python.org/) [20].

## Results

*Results*

### Full-exome SEQC2 HCC1395 v1.2 breast cancer evaluation

We first evaluated Vaxrank at whole-exome scale on the high-confidence GRCh38 somatic truth set for the SEQC2 breast cancer reference cell line **HCC1395/BL** [21] (39,560 SNVs and 1,922 indels; 41,482 total WGS calls) using its published Class I HLA genotype (HLA-A*29:02, HLA-B*08:01, HLA-B*45:01, HLA-C*06:02, HLA-C*07:01) and [NetMHCpan](https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/) 4.2c (Figure 2; Supplementary Table S2).

![Full-exome SEQC2 HCC1395 v1.2 evaluation with NetMHCpan 4.2c](figures/fig2_hcc1395_full_exome.pdf)

*Figure 2. Full-exome evaluation on the SEQC2 HCC1395 v1.2 somatic truth set with NetMHCpan 4.2c. (a) Variant filtering funnel from 41,482 whole-genome calls to 32 strong-binder neoantigens (IC50 <= 50 nM). (b) Breakdown of 192 ranked neoantigen candidates across missense SNVs, frameshifts, in-frame deletions, and stop-loss mutations.*

Projecting the 41,482 WGS calls onto protein-coding exons yielded 1,116 exonic variants. During coding annotation, Vaxrank's unphased same-codon check held out **12 somatic SNVs across 6 same-codon collisions** (PRSS22, FKTN, ATP8A2, DBN1, TRIB1, and KNL1) rather than translating single-SNV peptides without phase. The remaining **368 protein-altering variants** comprised 317 missense substitutions, 19 frameshifts, 17 premature stops, 9 in-frame deletions, 3 stop-losses, and 3 complex substitutions.

NetMHCpan 4.2c produced **192 ranked neoantigen candidates** (170 missense substitutions, 13 frameshifts, 6 in-frame deletions, and 3 stop-loss extensions), including **111 variants with IC50 <= 500 nM** and **32 strong-binder variants (IC50 <= 50 nM)**. Four variant classes appeared among the top 10 ranked candidates: OR51L1 stop-loss (VLRRRTSVL, 5.54 nM, presentation 0.888, HLA-B*08:01), SYNE3 substitution, MUC16 frameshift (YRKGLPLPI, 28.08 nM, HLA-C*06:02), GPR68 frameshift, NPW, SELENOO, DNAH10, ENPP2 (STEERHFLY, 21.00 nM, HLA-A*29:02), CYBRD1, and ALG5 in-frame deletion. Across all ranked 25-aa windows, exact GRCh38 self-proteome matching removed **108 of 446 (24.2%)** predicted window 9-mers.

### Sid (IPISRC044) osteosarcoma: multi-platform RNA and selection policies

To assess RNA translation across sequencing platforms and compare window-selection policies, we evaluated the public CC0 **Sid (IPISRC044)** human osteosarcoma cohort (44 loci across 164 catalogued RNA products, 6,197 completed rows; clinical Class I HLA with null allele HLA-A*01:11N retained in metadata and excluded from prediction; Figure 3).

![Sid human osteosarcoma platform coverage and self-trimming](figures/fig3_sid_platform_and_policies.pdf)

*Figure 3. Sid (IPISRC044) human osteosarcoma evaluation. (a) RNA ORF recovery across Illumina (134 products), ONT (6 products), and PacBio (1 product) libraries, counted separately by platform. (b) Non-CTA self-epitope score reduction from self-trimming (weight 0.25) under blended presentation and affinity scoring at 100% target score retention.*

Illumina libraries recovered alternate RNA evidence for 41/44 loci and validated local protein windows for **39/44** (37 exact). ONT long-read products recovered alt evidence for 36/44 loci and validated protein windows for **30/44** (29 exact), while the single genomic-coordinate PacBio product recovered **3/44**. Among complex loci, **12 RNA-verified antigens** passed admission (in-frame deletions GTF3C5 and RNF213; frameshifts TECPR1, GLIS3, and KTN1; RNA-phased compound haplotypes MAP2 and NTF3; long-read phased CD109 and ZNF436; and multi-transcript DYNC1H1 and NAV2), while **9 structural-variant junctions** were held out because no translated RNA junction was observed.

Across 7 pinned selection-policy cases (6 eligible; H1-2 excluded by RNA filters), openvax-v1 reproduced historical scores with 100% parity. Switching to eluted-ligand presentation or blended presentation-and-affinity policies shifted window boundaries on 3 of 6 cases (DYNC1H1 CeGaT, EXOC4 JLF, EXOC4 CeGaT). Enabling self-trimming (weight 0.25) shortened the 30-aa DYNC1H1 window to 21 aa (KHGKRFHATISFDTDTGLKQA), reducing non-CTA self-epitope score by **60.6%** under blended presentation and affinity (0.2143 to 0.0844, and by **63.6%** under presentation alone) while retaining **100%** of target score. Pepsickle 0.1.3 C-terminal cleavage coverage dropped to **5.9%** on the 9-aa DYNC1H1 minimal context versus 66.3–77.4% on longer windows, so Vaxrank keeps cleavage as an optional annotation rather than a hard filter.

### Viral, long-read RNA, cis-phasing, and cross-species cohorts

We evaluated five additional public RNA-backed datasets covering viral oncoproteins, long-read RNA sequencing, cis-phased melanoma variants, and non-human species (Table 2; Figure 4; Supplementary Table S3).

**Table 2.** Public cancer datasets, reference assemblies, and MHC alleles evaluated across cohorts.

| Cohort | Antigen Category | Species & Assembly | Primary Data Source | MHC Alleles & Provenance |
| :--- | :--- | :--- | :--- | :--- |
| **SEQC2 HCC1395/BL (Full)** | Full-Exome SNV, Indel, Frameshift, Stop-Loss | Human (GRCh38, Ensembl 93) | SEQC2 v1.2 truth VCFs [21] (41,482 WGS calls) | HLA-A*29:02, HLA-B*08:01, HLA-B*45:01, HLA-C*06:02, HLA-C*07:01 (CVCL_1249) |
| **Sid (IPISRC044)** | SNV, Indel, Frameshift, Phased Haplotype, SV Audit | Human (GRCh38) | AWS Open Data sid-osteosarc (CC0) via Osteosarc | Clinical Class I (5 expressed alleles; clinical null HLA-A*01:11N unpredicted) |
| **SiHa (GSM4785628)** | Viral Oncoprotein (HPV16 E7) | Human (GRCh38) + HPV16 | GEO GSM4785628 / SRA SRR12650977 via Isovar | HLA-A*24:02, HLA-B*40:02, HLA-C*03:04 (CVCL_0032, homozygous) |
| **HCC1395/BL (ONT RNA)** | Long-Read ONT cDNA vs Direct RNA | Human (GRCh38, Ensembl 93) | SEQC2 + PRJNA934933 (SRR23456710, SRR23456709) [21] | CVCL_1249 Class I alleles |
| **COLO829/BL** | Somatic SNV, Cis-MNV, & Germline Overlay | Human (GRCh38, Ensembl 93) | SMaHT VCF + CCLE RNA SRR8615617 (PTBP3, KATNA1, PRC1) | HLA-A*01:01, HLA-B*08:01, HLA-B*40:02, HLA-C*03:04, HLA-C*07:06 (CVCL_1137) |
| **Canine WLOS_0001** | Cross-Species Somatic SNV (TP53) | Dog (CanFam3.1, Ensembl 98) | Gardner et al. (2019) [22], tumor RNA SRR8691780 | DLA-88*501:01, DLA-88*034:01 (*native DLA unpublished; TP53-only self*) |
| **Mouse B16-F10** | Murine Somatic SNV & Frameshift | Mouse (GRCm38, Ensembl 93) | Castle et al. (2012) [23] fixture | H2-K*b, H2-D*b (C57BL/6 H-2b haplotype) |

![Cross-cohort epitope affinity and self-proteome filtering](figures/fig4_epitope_landscape.pdf)

*Figure 4. Cross-cohort predicted binding affinity and self-proteome filtering. (a) Strongest non-self epitope affinity from NetMHCpan 4.2c across antigen classes. (b) Fraction of predicted window 9-mers retained versus removed by exact matching against the host reference proteome.*

In **SiHa (GSM4785628)**, Isovar produced 13 viral coding predictions from tumor RNA: one complete 98-aa HPV16 E7 ORF carrying the sample's L28F substitution relative to RefSeq NP_041326.1, and 12 partial fragments. Without an explicit viral admission policy, Vaxrank admitted 0 of 13. With viral admission requiring complete ORFs, Vaxrank admitted only the complete 98-aa E7 protein (preserving L28F) and recovered the canonical HPV16 E7 49–57 epitope RAHYNIVTF (**38.55 nM**, presentation 0.6847, HLA-C*03:04) with 0 GRCh38 self hits.

In **HCC1395/BL** long-read RNA, ONT cDNA (SRR23456710) reconstructed PRDX5 p.F157L (22 alt reads, 6 fragments) while excluding untranslated OSTC; 8 of 17 predicted window 9-mers matched GRCh38 self and were removed, and the strongest mutant 9-mer (LLADPTGAL, 6,518.20 nM) fell above the default 5,000 nM cutoff. On partial ONT direct RNA (SRR23456709), Isovar yielded 0 translations and Vaxrank emitted 0 peptides rather than silently falling back to DNA.

In **COLO829/BL** (SMaHT VCF + CCLE RNA SRR8615617), 7 of 8 somatic loci translated in RNA and 6 ranked below 5,000 nM (led by ARHGAP5 p.T437I, EMKEKFKKI, **82.47 nM**, presentation 0.8804, HLA-B*08:01), with 11 of 22 predicted window 9-mers removed as self. On real COLO829 dipyrimidine mutations, cis-haplotype collapse resolved PTBP3 to p.P43F (removing false single-SNV calls p.P43L and p.P43S) and KATNA1 to p.P241L (removing p.P241S). On PRC1, overlaying the patient germline variant (chr15:90970444 T>C, p.Y511C) caught the germline 9-mer GTVCHSPVS (absent from canonical GRCh38) while keeping the compound somatic epitope PIFEGTVCH.

Across non-human cohorts, Vaxrank assembled mutant TP53 from 297 alt / 107 ref RNA reads in canine osteosarcoma **WLOS_0001** (SRR8691780 [22]), parsed DLA-88*501:01 and DLA-88*034:01 via [MHCgnomes](https://github.com/pirl-unc/mhcgnomes), and filtered 13/17 wild-type 9-mers. In mouse **B16-F10** (H2-K*b, H2-D*b [23]), unexpressed loci were excluded and Phip p.T441N (VIHAVNNM, 470.34 nM, H2-K*b) ranked above Wdr13 p.S460I (SAPVLDVIV, H2-D*b).

### Genome-wide self-proteome audit of canonical human CTAs

Shared cancer–testis antigens are often used when tumors carry few clonal neoantigens, but tissue-restricted gene expression does not guarantee peptide-level uniqueness when CTAs belong to paralog families. We screened all **621 primary-assembly protein-coding canonical human CTAs** in [OncoRef](https://github.com/pirl-unc/oncoref) 1.64.1 (278,438 unique 9-mers) against the **10,025,998 unique 9-mers** of the Ensembl 93 primary-assembly non-CTA human proteome (Figure 5; Table 3).

![Genome-wide exact non-CTA self-proteome audit of canonical CTAs](figures/fig5_cta_genome_wide_self.pdf)

*Figure 5. Genome-wide exact non-CTA self-proteome audit of 621 canonical human CTAs in OncoRef 1.64.1. (a) Distribution of canonical CTAs by fraction of 9-mers matching non-CTA normal human proteins. (b) Collision rates and matched non-CTA partner genes for clinical CTAs versus high-collision paralog CTAs.*

Across the genome, **308 of 621 canonical CTAs (49.6%)** share at least one exact 9-mer with a non-CTA normal protein, accounting for **18,422 of 278,438 unique 9-mers (6.62%)**. Twelve canonical CTAs have > 75% of their 9-mers identical to non-CTA proteins: **POTEF** shares **964/1,040 (92.7%)** with skeletal, vascular smooth-muscle, and beta actin (ACTA1, ACTA2, ACTB) through its POTE–actin domain, **GK3P** shares 87.5% with glycerol kinase (GK), and **RGPD4** shares 87.1% with RANBP2, while testis-specific poly(A) polymerase **PAPOLB** shares 41.2% with ubiquitous PAPOLA and PAPOLG. Even well-studied clinical CTAs have occasional non-CTA paralog matches (PRAME 7/501 = 1.4%; MAGEA1 3/301 = 1.0%; MAGEA3 2/306 = 0.7%; MAGEA4 2/309 = 0.6%), whereas CTAG1B (NY-ESO-1) and SSX2 have none (Table 3). Under NetMHCpan 4.2c (HLA-A*02:01, HLA-A*24:02, HLA-B*07:02), exact non-CTA screening removes 6/111 predicted PRAME 9-mers and 2/42 MAGEA4 9-mers while preserving canonical binders NLTHVLYPV (6.66 nM), KVLEHVVRV (13.34 nM), and RLLEFYLAM (19.21 nM).

**Table 3.** Exact non-CTA 9-mer collisions in notable canonical OncoRef CTAs (primary assembly GRCh38 / Ensembl 93; 10,025,998 non-CTA 9-mers).

| Gene | Total 9-mers | Exact Non-CTA Hits | Collision Rate | Top Matched Non-CTA Genes |
| :--- | :--- | :--- | :--- | :--- |
| **POTEF** | 1,040 | 964 | **92.7%** | ACTA1, ACTA2, ACTB, ACTBL2 |
| **GK3P** | 545 | 477 | **87.5%** | GK |
| **RGPD4** | 1,750 | 1,525 | **87.1%** | GCC2, RANBP2, RGPD1, RGPD2 |
| **PAPOLB** | 629 | 259 | **41.2%** | PAPOLA, PAPOLG |
| **PRAME** | 501 | 7 | 1.4% | PRAMEF10, PRAMEF17, PRAMEF25 |
| **MAGEA1** | 301 | 3 | 1.0% | MAGEC3, MAGEL2 |
| **MAGEA3** | 306 | 2 | 0.7% | MAGEC3, MAGEL2 |
| **MAGEA4** | 309 | 2 | 0.6% | MAGEC3, MAGEL2 |
| **SSX2** | 215 | 0 | 0.0% | None |
| **CTAG1B** | 172 | 0 | 0.0% | None |

Comparing the primary-assembly scan with the full Ensembl 93 release (including alternate haplotype and patch contigs) also uncovered a gene-aliasing bug in [OncoRef](https://github.com/pirl-unc/oncoref/issues/875): 25 alt-contig Ensembl 93 gene IDs across 15 canonical CTAs (including NLRP7, CTAGE1, CTAGE6, and C6orf10) were left unmapped during CTA exclusion, causing 100% of NLRP7 (1,029/1,029) and CTAGE1 (737/737) 9-mers to collide with their own alternate-haplotype copies. This bug was fixed upstream in OncoRef 1.66.1.

### Multi-pool SLP formulation and mRNA construct design

We tested peptide pooling and mRNA assembly on realistic vaccine sizes using the top-ranked **HCC1395** neoantigens alongside **COLO829** (Figure 6; Table 4; Supplementary Table S4).

![Multi-pool SLP partitioning and mRNA coding-sequence QC](figures/fig6_construct_design_and_pooling.pdf)

*Figure 6. Construct design benchmarks on HCC1395 neoantigens. (a) Multi-pool partitioning of the top 20 HCC1395 25-aa SLPs across 1–4 injection pools reduces same-MHC-allele binder pairs by 80.3% (427 to 84) and disperses cysteine-containing peptides (3 to 1 per pool). (b) On a 10-antigen HCC1395 FixVac mRNA construct (1,536 nt), DNA Chisel synthesis-safe optimization lowers peak 50-nt window GC from 88% to 68%, trims homopolymers from 7 nt to 4 nt, and clears both synthesis flags.*

Partitioning the **top 20 HCC1395 25-aa SLPs** across 1 to 4 pools cut same-MHC-allele binder pairs from **427** (1 pool) to **198** (-53.6%, 2 pools), **122** (-71.4%, 3 pools), and **84** (-80.3%, 4 pools), while reducing maximum cysteine-containing peptides per pool from **3 to 1** by 3 pools in **0.03 s** (Table 4).

**Table 4.** Multi-pool SLP partitioning of the top 20 HCC1395 25-aa neoantigens (pH 7.0).

| Pools | Constructs | Same-Allele Pairs | Reduction vs. 1 Pool | Max Cys / Pool | GRAVY / Charge Spread |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 1 | 20 | 427 | 0.0% | 3 | 0.000 / 0.000 |
| 2 | 20 | 198 | **-53.6%** | 2 | 0.130 / 0.290 |
| 3 | 20 | 122 | **-71.4%** | 1 | 0.160 / 0.460 |
| 4 | 20 | 84 | **-80.3%** | 1 | 0.210 / 1.650 |

Assembling the **top 10 HCC1395 neoantigens** into a FixVac-style mRNA construct (tPA signal peptide, linkers, HLA-B MITD, HBB 5' UTR, HBB-FI 3' UTR, 120-nt poly(A); 1,536 nt total, 1,098 nt CDS / 365 aa) shows why highest-frequency codon selection fails manufacturing checks (Supplementary Table S4). Picking the most frequent human codon per residue (CAI 1.000) produces **69.9% overall GC**, an **88% peak 50-nt GC window**, and a **7-nt cytosine homopolymer**, triggering **2 synthesis flags** (local GC > 68% and homopolymer > 5 nt). Enabling [DNA Chisel](https://github.com/Edinburgh-Genome-Foundry/DnaChisel) synthesis-safe optimization brings overall GC to **63.8%**, lowers peak 50-nt GC to **68%** (range 50–68%), trims max homopolymer length to **4 nt**, maintains CAI **0.900**, yields **0 synthesis flags** and **0 T7 terminators**, and passes [Biotite](https://www.biotite-python.org/) translation verification in **13.4 s**.

Junction neo-epitope reduction depends on the boundary sequences of the selected antigens. On a **5-antigen COLO829** FixVac construct (1,107 nt), joint Held-Karp DP reordering and per-junction linker selection (AAA, G3S) eliminated both strong neo-junction binders (**2 to 0**, -100%) and halved mild+strong binders (**4 to 2**, -50%), whereas fixed-order linker swapping left all 4 unchanged. On the **10-antigen HCC1395** construct (whose frameshift and stop-loss termini sit next to the fixed tPA and HLA-B MITD domains), Held-Karp DP reordered the antigens but reached a floor of 2 strong and 4 mild+strong junction binders, which Vaxrank reports explicitly in the construct summary.

### Empirical solid-phase peptide synthesis failure risk and portfolio delivery

To ground Vaxrank 4.2's default peptide manufacturability engine empirically rather than relying on hand-tuned 2017 heuristics, we analyzed synthesis failure, LC-MS recovery loss, on-resin aggregation, and 21-day aqueous degradation curves across **201,784 unique canonical peptides** curated in [pepsynth](https://github.com/openvax/pepsynth) v0.5.0 using Topiary 6.70.0 descriptors (Figures 7–11; Supplementary Table S5).

![Empirical failure rate versus Guo reverse-phase HPLC retention index](figures/fig7_spps_failure_vs_guo_retention.pdf)

*Figure 7. Empirical synthesis and LC-MS recovery failure rate versus Guo reverse-phase HPLC retention index across PepSySco ambient batch synthesis (N = 1,771), JPT SPOT HLA-II recovery (N = 73,464), and JPT tryptic recovery (N = 124,955), with shaded 95% Wilson confidence intervals. Vertical dashed lines mark the SPOT-specific hard stop (Guo > 80; 97.1% empirical failure) and universal hard stop (Guo > 100; 90.2%–100% failure).*

Global reverse-phase HPLC retention (Guo index) is the strongest cross-platform correlate of synthesis and recovery failure (Figure 7). In PepSySco ambient batch synthesis [25], empirical failure climbs from **2.4%** (Guo 10–20) to **16.0%** (40–50), **43.8%** (60–70), and **53.9%** (70–80). On JPT SPOT cellulose membranes [26], unrecovered rates rise from **5.5%** (10–20) to **48.6%** (60–70), **64.9%** (70–80), and **97.1%** above Guo 80 (100% in both the 80–90 and > 100 bins), while JPT tryptic recovery losses climb from **15.9%** (20–30) to **58.4%** (80–90), **73.8%** (90–100), and **90.2%** above Guo 100. Vaxrank accordingly enforces a universal hard stop at Guo > 100 and a SPOT-specific hard stop at Guo > 80.

![Empirical failure rate versus peak 7-mer GRAVY](figures/fig8_spps_failure_vs_max_7mer_gravy.pdf)

*Figure 8. Empirical synthesis and recovery failure rate versus maximum 7-mer Kyte–Doolittle GRAVY hydropathy across PepSySco ambient batch, JPT SPOT HLA-II, and JPT tryptic cohorts (shaded 95% Wilson intervals). Peak 7-mer GRAVY above 3.0 represents a probabilistic risk zone (~60% PepSySco failure), whereas GRAVY above 3.8 crosses the verified 95.8%–96.2% hard-stop cliff.*

Peak 7-mer Kyte–Doolittle GRAVY illustrates why continuous risk scoring must be separated from hard exclusions (Figure 8). Above Vaxrank's legacy 2017 high-priority threshold (2.5), ambient batch failure rises to **39.6%** (2.5–3.0 bin), and above 3.0 overall PepSySco failure reaches **60.0%** (50.0% in 3.0–3.4; 34.1% in JPT SPOT HLA-II; 32.8% in JPT tryptic). Because roughly 40% of sequences above 3.0 still succeed, GRAVY > 3.0 enters the continuous purification risk axis rather than triggering an automatic exclusion. Only above **GRAVY > 3.8** does empirical failure cross the verified hard-stop cliff (**96.2%** in JPT SPOT HLA-II, 25/26 unrecovered; 95.8% overall precision).

![Empirical failure and on-resin aggregation versus peptide length](figures/fig9_spps_failure_vs_peptide_length.pdf)

*Figure 9. Empirical failure and fast-flow on-resin aggregation rates as a function of peptide length across PepSySco ambient batch (N = 1,771), JPT SPOT HLA-II (N = 73,464), JPT tryptic (N = 124,955), and 90 °C fast-flow AFPS UV peak-broadening aggregation (N = 820). Shaded amber highlights the 20–30 aa clinical SLP regime where open ambient-batch mass-spectrometry training data are sparse.*

Chain length compounds synthesis difficulty across every process (Figure 9). PepSySco ambient batch failure increases from **1.3%** for 9-mers to **19.5%** for 15-mers; JPT SPOT HLA-II unrecovered rates rise from **4.4%** (10–12 aa) to **14.2%** (15 aa) and **20.2%** (23–25 aa); JPT tryptic recovery losses climb from **9.1%** (9 aa) to **19.1%** (15 aa) and **39.8%** (26–31 aa); and fast-flow AFPS on-resin aggregation [27, 28] climbs monotonically from **31.8%** (6–9 aa) to **60.0%** (16–18 aa) and **83.7%** (26–34 aa). Because open ambient-batch mass-spectrometry libraries under-sample 20–30 aa clinical SLPs and cannot detect isobaric D/L stereoisomers (such as C-terminal histidine or cysteine epimerization), Vaxrank attaches explicit out-of-distribution flags for long peptides entering high-retention, unprotected Asp-Gly, or multi-cysteine regimes and scores chiral risk mechanistically independent of mass-spectrometry models.

![Empirical failure and 21-day degradation versus oxidation burden](figures/fig10_spps_failure_vs_oxidation_burden.pdf)

*Figure 10. Empirical LC-MS recovery failure and CRG 21-day aqueous degradation rates across cumulative oxidation-prone residue counts (Met + Trp + Cys). At >= 95% purity specifications, six or more oxidation-prone residues trigger a verified 95.8% failure hard stop.*

Cumulative oxidation-prone residue burden (Met + Trp + Cys) drives strictly monotonic purification loss (Figure 10). Across 124,955 JPT tryptic peptides, empirical failure increases at every step from **12.2%** (0 residues) to **24.9%** (1), **41.6%** (2), **62.1%** (3), **78.4%** (4), **87.9%** (5), and **95.8%** (>= 6 residues; 68/71 unrecovered), anchoring Vaxrank's >= 95% purity hard stop at six or more oxidation-prone residues.

![Exact Poisson-binomial portfolio delivery probability across order sizes](figures/fig11_spps_portfolio_delivery_curve.pdf)

*Figure 11. Exact Poisson-binomial probability of delivering at least 16 clinical vaccine peptides as a function of order size N across five per-peptide success regimes, from the historical 67.0% unfiltered clinical GMP baseline (Truex 2020 / PGV001) to risk-filtered pools reaching 89.5%–95.0% per-peptide success.*

Exact Poisson-binomial pool modeling translates per-peptide calibration directly into clinical batch planning (Figure 11). At the historical unfiltered clinical GMP baseline of **67.0%** per-peptide success [2, 24], ordering 20 peptides gives only a **15.9%** probability of delivering at least 16 peptides, requiring **28 peptides ordered** to exceed 90% delivery confidence. Even unfiltered PepSySco 15-mers (80.5% success) reach only **65.1%** at N = 20 (requiring N = 23 for 90% confidence). Removing the highest-risk 10% or 30% of candidates raises mean per-peptide success from 80.5% to **84.5%** and **89.5%**, lifting the exact probability of delivering >= 16 of 20 constructs to **81.2%** and **94.8%**, respectively.

### Performance

Table 5 reports wall-clock runtimes on an Apple Silicon MacBook (10-core, 32 GB RAM) for the full SEQC2 HCC1395 v1.2 evaluation. Loading 41,482 WGS calls, projecting to 1,116 exonic variants, annotating 368 coding variants, and running the same-codon check took **40.9 s** total. Batched NetMHCpan 4.2c prediction across all 368 variants and 5 HLA alleles took **18.1 s** (41× faster than the **747.2 s** required when invoking NetMHCpan per variant). Twenty-peptide multi-pool SLP partitioning took **0.03 s**, and 10-antigen mRNA junction and coding-sequence optimization took **13.4 s**.

**Table 5.** Wall-clock performance on full-genome SEQC2 HCC1395 v1.2 (Apple Silicon, NetMHCpan 4.2c, 5 HLA alleles).

| Stage | Input Size | Wall Time (s) | Notes |
| :--- | :--- | :--- | :--- |
| **Load WGS truth VCFs** | 41,482 calls (SNV + indel) | 2.4 | SEQC2 v1.2 via DataCache + Varcode |
| **Exome exon projection** | 41,482 to 1,116 exonic | 15.9 | PyEnsembl GRCh38 coding exon intervals |
| **Coding annotation + cis check** | 1,116 to 368 coding (12 skipped) | 22.7 | Varcode translation + 6 same-codon collisions |
| **NetMHCpan 4.2c (batched)** | 368 variants × 5 alleles | 18.1 | Batched Topiary call (vs. 747.2 s per-variant) |
| **20-SLP multi-pool sweep** | 20 SLPs × 1–4 pools | 0.03 | Default pool-partitioning weights |
| **10-antigen mRNA assembly** | 10 antigens (1,536 nt) | 13.4 | Held-Karp DP + DNA Chisel synthesis-safe + Biotite check |

## Limitations

*Discussion*

Predicted MHC binding and presentation remain only a loose proxy for T-cell immunogenicity [1]. Even when a peptide is presented by a patient's MHC molecules, current models cannot reliably predict whether reactive T-cell receptors exist in the patient's repertoire or whether vaccination will yield an effective anti-tumor response.

Tumor RNA read counts also reflect sequencing depth, tumor purity, and transcript decay rather than steady-state protein abundance, so clonality estimates, single-cell expression, and MHC or antigen-processing loss checks should be incorporated when available. Exact self-proteome screening is bounded by the reference annotation and germline variants supplied (as shown by the unmapped Ensembl 93 alt-haplotype CTA copies in OncoRef), and Class II or non-human MHC predictors remain less densely trained than human Class I models. For SPPS manufacturability, open ambient-batch datasets under-represent 20–30 aa clinical GMP purified peptides and cannot observe stereochemical epimerization directly by mass spectrometry; Vaxrank mitigates these gaps through explicit out-of-distribution flags and mechanistic chiral scoring, but prospective GMP batch calibration remains important. Finally, whole-peptide half-life models and codon language models are formulation aids rather than substitutes for experimental validation.

## References

*References*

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

<!-- PART: SUPPLEMENT -->

## Supplementary Methods

*Supplementary Information*

### Reproducing the benchmarks and PDFs

Cohort benchmark numbers in Tables S1–S4 are stored in the repository benchmark JSON generated with NetMHCpan 4.2c (Vaxrank 3.112.0, Varcode 14.7.2, Isovar 1.107.7, MHCtools 4.14.6, Topiary 5.128.0, MHCgnomes 3.103.6, OncoRef 1.64.1, Hitlist 2.99.0, ORFdata 0.63.5, Osteosarc 0.15.15, PyEnsembl 2.44.7). Empirical SPPS failure curves in Figures 7–11 and Table S5 are computed directly from curated pepsynth Parquet tables with Topiary 6.70.0 and Vaxrank 4.2.0:

- **SEQC2 HCC1395 v1.2 truth VCFs:** fetched and cached automatically via DataCache from the NCBI SEQC2 FTP release.
- **pepsynth empirical SPPS datasets:** curated public synthesis, LC-MS recovery, fast-flow UV aggregation, and 21-day aqueous stability benchmarks archived in [openvax/pepsynth](https://github.com/openvax/pepsynth) v0.5.0.
- **Living Technical Report PDF (WeasyPrint):** built from the living technical report Markdown via the repository technical-report build script.
- **Working Preprint PDFs (XeLaTeX):** compiled from this directory's manuscript Markdown and vector PDF figures via XeLaTeX.

## Supplementary Tables

*Supplementary Tables*

**Table S1.** Summary of real-cohort and genome-wide benchmarks (NetMHCpan 4.2c).

| Module | Benchmark | Primary Quantitative Result | Key Finding |
| :--- | :--- | :--- | :--- |
| 1 | SEQC2 HCC1395 v1.2 (Full Exome) | 41,482 WGS to 368 coding to 192 ranked (32 <= 50 nM, 111 <= 500 nM) | 12 unphased same-codon SNVs skipped (6 genes); 108/446 (24.2%) self 9-mers removed |
| 2 | Sid (IPISRC044) Osteosarcoma | 39/44 Illumina, 30/44 ONT, 3/44 PacBio ORFs; 12 complex admitted; 9 SV held out | Platform denominators kept separate; self-trim cuts non-CTA self -60.6% at 100% target |
| 3 | Genome-Wide OncoRef CTAs (n = 621) | 308/621 (49.6%) CTAs share >= 1 exact non-CTA 9-mer (18,422/278,438 = 6.62%) | POTEF 92.7% actin collision; caught alt-contig aliasing gap affecting 15 CTAs |
| 4 | SiHa (GSM4785628) HPV16 E7 | 1/13 complete ORF admitted; RAHYNIVTF 38.55 nM (HLA-C*03:04); 0 self hits | 0/13 without admission policy; 12 partials held out; sample L28F preserved |
| 5 | HCC1395/BL ONT cDNA vs direct RNA | cDNA PRDX5 p.F157L translated (best 6,518.20 nM, 8 self filtered); direct RNA 0 ranked | No silent DNA fallback on 0-translation direct RNA |
| 6 | COLO829/BL SMaHT + CCLE RNA | 7/8 translated, 6 ranked; top ARHGAP5 p.T437I EMKEKFKKI 82.47 nM; cis-MNV + PRC1 | PTBP3/KATNA1 single-SNV errors collapsed; PRC1 germline overlay catches GTVCHSPVS |
| 7 | Canine WLOS_0001 & Mouse B16-F10 | Dog TP53 297 alt / 107 ref (DLA-88); Mouse Phip p.T441N 470.34 nM (H2-K*b) | Cross-species MHC parsing (MHCgnomes) and self-proteome screening |
| 8 | SLP Pooling & mRNA Design | 20 HCC1395 SLPs: 427 to 84 pairs (-80.3%); 10-Ag mRNA: 88% to 68% window GC | DNA Chisel clears both synthesis flags; COLO829 5-Ag Held-Karp DP cuts strong 2 to 0 |
| 9 | Empirical SPPS Failure & Portfolio Risk | 201,784 unique peptides (pepsynth v0.5.0); Guo > 100 & GRAVY > 3.8: 90–100% failure | Risk filtering lifts P(>= 16 of 20 delivered) from 15.9% (67% baseline) to 94.8% |

**Table S2.** Top 12 ranked neoantigen candidates from full-exome SEQC2 HCC1395 v1.2 (NetMHCpan 4.2c, HLA-A*29:02, HLA-B*08:01, HLA-B*45:01, HLA-C*06:02, HLA-C*07:01).

| Rank | Gene & Variant Class | Target Score | Best Non-Self 9-mer (Allele) | IC50 (nM) | Presentation |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 1 | OR51L1 (StopLoss) | 5.293 | VLRRRTSVL (HLA-B*08:01) | 5.54 | 0.8880 |
| 2 | SYNE3 (Substitution) | 4.385 | DLMLRMAEA (HLA-B*08:01) | 66.85 | 0.8282 |
| 3 | MUC16 (FrameShift) | 3.742 | YRKGLPLPI (HLA-C*06:02) | 28.08 | 0.8464 |
| 4 | GPR68 (FrameShift) | 3.531 | QLVSRRPVL (HLA-B*08:01) | 66.32 | 0.6875 |
| 5 | NPW (Substitution) | 3.466 | MGLRRSRYL (HLA-B*08:01) | 32.69 | 0.7156 |
| 6 | SELENOO (Substitution) | 3.199 | NMRRKLGLV (HLA-B*08:01) | 38.24 | 0.4095 |
| 7 | DNAH10 (Substitution) | 3.132 | KRNAFTRFF (HLA-C*07:01) | 27.89 | 0.7207 |
| 8 | ENPP2 (Substitution) | 2.910 | STEERHFLY (HLA-A*29:02) | 21.00 | 0.8983 |
| 9 | CYBRD1 (Substitution) | 2.723 | IFSLRNPAY (HLA-A*29:02) | 44.21 | 0.7961 |
| 10 | ALG5 (Deletion) | 2.684 | NCSAFLLPY (HLA-A*29:02) | 134.69 | 0.1465 |
| 11 | ZNF548 (Substitution) | 2.635 | VVFEYVAIY (HLA-A*29:02) | 13.33 | 0.9450 |
| 12 | TTI1 (Substitution) | 2.615 | LVYSHTLAF (HLA-A*29:02) | 27.38 | 0.7254 |

**Table S3.** Ranked COLO829/BL somatic neoantigens (SMaHT VCF + CCLE SRR8615617, NetMHCpan 4.2c, HLA-A*01:01, HLA-B*08:01, HLA-B*40:02, HLA-C*03:04, HLA-C*07:06).

| Rank | Gene & Effect | Alt Reads (Fragments) | Best Non-Self 9-mer (Allele) | IC50 (nM) | Presentation |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 1 | ARHGAP5 p.T437I | 337 (229) | EMKEKFKKI (HLA-B*08:01) | 82.47 | 0.8804 |
| 2 | NAXD p.P205S | 94 (59) | VLTSNHVEF (HLA-C*03:04) | 834.67 | 0.1308 |
| 3 | SEMA4C p.R407W | 44 (29) | VGPWWSRPL (HLA-C*03:04) | 1,081.29 | 0.0245 |
| 4 | EPB41L2 p.P568S | 165 (10) | LMKDFSGAA (HLA-B*08:01) | 1,281.95 | 0.0140 |
| 5 | SMG5 p.P549L | 297 (201) | PPRGRSEAL (HLA-B*08:01) | 1,374.85 | 0.2785 |
| 6 | SYT14 p.S682F | 5 (5) | FQMSVSEMS (HLA-B*40:02) | 4,796.30 | 0.0005 |

**Table S4.** FixVac-style mRNA coding-sequence QC and Held-Karp DP junction optimization across HCC1395 (10 antigens) and COLO829 (5 antigens).

| Design Strategy | Construct | GC % (50-nt Window) | Homopolymer / T7 | Synthesis Flags & Junctions |
| :--- | :--- | :--- | :--- | :--- |
| **Best-codon baseline** | HCC1395 10-Ag (1,536 nt) | 69.9% (50–88%) | 7 nt (Cx7) / 0 | **2 flags** (50-nt GC > 68%, homopolymer > 5 nt); CAI 1.000 |
| **DNA Chisel synthesis-safe** | HCC1395 10-Ag (1,536 nt) | **63.8% (50–68%)** | **4 nt** / 0 | **0 flags**; CAI 0.900; Biotite PASS; 2 strong / 4 mild+strong |
| **Fixed (G4S)2 linker** | COLO829 5-Ag (1,107 nt) | Baseline | None | 2 strong / 4 mild+strong neo-junctions |
| **Joint Held-Karp DP** | COLO829 5-Ag (1,107 nt) | 70.6% | 6 nt / 0 | **0 strong (-100%) / 2 mild+strong (-50%)**; Biotite PASS |

**Table S5.** Verified empirical SPPS hard-stop cliffs and exact Poisson-binomial portfolio delivery probabilities under an independent-trial assumption (pepsynth v0.5.0, Topiary 6.70.0, Vaxrank 4.2.0).

| Rule / Scenario | Condition / Scope | Empirical Rate | Vaxrank 4.2 Action |
| :--- | :--- | :--- | :--- |
| **Extreme RP-HPLC retention** | Guo retention index > 100 (all processes) | 90.2%–100% failure | Universal hard stop |
| **SPOT cellulose retention** | Guo retention index > 80 (SPOT cellulose) | 97.1% failure | Process-specific hard stop |
| **Extreme hydrophobic patch** | Peak 7-mer GRAVY > 3.8 | 95.8%–96.2% failure | Universal hard stop |
| **Moderate hydrophobic patch** | Peak 7-mer GRAVY > 3.0 | ~60.0% PepSySco failure | Continuous purification penalty (not hard stop) |
| **High oxidation burden** | Met + Trp + Cys >= 6 at >= 95% purity | 95.8% tryptic failure | High-purity hard stop |
| **Neutral aqueous deamidation** | >= 2 Asn-Gly sites in aqueous neutral buffer | > 90% decay (t50 ~ 1 d) | Formulation-gated hard stop |
| **Portfolio delivery (N = 20)** | 67.0% baseline vs. 89.5% risk-filtered pool | P(>= 16): 15.9% vs. 94.8% | Exact Poisson-binomial pool forecast |
