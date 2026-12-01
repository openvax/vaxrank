# Vaxrank: Multi-Modality Therapeutic Cancer Vaccine Design Across the OpenVax Stack

**Version:** Vaxrank 3.93.0 · **Stack:** OpenVax (`varcode 13.4.4`, `isovar 1.97.2`, `mhctools 4.14.0`, `topiary 5.122.4`, `mhcgnomes 3.103.2`, `oncoref 1.58.2`, `hitlist 2.42.0`, `orfdata 0.63.2`, `osteosarc 0.15.14`, `pirlygenes 6.4.3`, `pyensembl 2.44.2`) · **License:** Apache-2.0

---

## Abstract

Therapeutic cancer vaccines require selecting a compact set of immunogenic, tumor-specific, manufacturable peptide or mRNA constructs from noisy, multi-assay patient tumor data. **Vaxrank** is the vaccine-design and clinical-reporting engine of the [OpenVax](https://github.com/openvax) software ecosystem. Rather than collapsing genomics, RNA expression, antigen processing, MHC binding, and normal-tissue safety into an opaque monolithic score, Vaxrank enforces a strict separation of five distinct scientific claims: (1) genomic alteration or exogenous source identity, (2) sample-specific RNA transcription and coding-frame verification, (3) proteolytic processing and species-agnostic MHC presentation, (4) explicit tumor-specificity admission and exact self-proteome / tissue-risk screening, and (5) clinical construct assembly, longitudinal/clonal prioritization, and lossless predictor-free replay.

We describe Vaxrank 3.x's unified `VaccineAntigen` architecture, its typed interfaces across the OpenVax stack, and reproducible benchmarks spanning **seven antigen categories across three species** (`Homo sapiens`, `Canis lupus familiaris`, `Mus musculus`) using six public cancer datasets plus OncoRef shared-antigen safety gates. In the public **Sid (`IPISRC044`) human osteosarcoma** corpus (44 vaccine loci across 164 RNA products), Illumina, ONT, and PacBio establish validated local protein windows for 39, 30, and 3 loci respectively; 12 RNA-verified complex antigens (indels, frameshifts, phased haplotypes) pass admission while 9 untranslated structural-variant junctions remain held out, and self-trimming under presentation/affinity blending reduces non-CTA self-epitope scores by up to 61% while retaining 100% of target score. Across independent public benchmarks scored with NetMHCpan 4.2c, Vaxrank admits only the single complete 98-aa HPV16 E7 ORF (carrying sample-derived L28F vs canonical `NP_041326.1`) in **SiHa** cervical carcinoma while holding out 12 partial ORFs and recovering the canonical E7 49–57 epitope `RAHYNIVTF` (38.6 nM, `HLA-C*03:04`); distinguishes ONT cDNA translation of `PRDX5 p.F157L` from 0-translation ONT direct RNA in **HCC1395/BL**; ranks 6 of 7 RNA-translated somatic neoantigens in **COLO829/BL** led by `ARHGAP5 p.T437I` (`EMKEKFKKI`, 82.5 nM, `HLA-B*08:01`); validates cross-species pipelines on canine **WLOS_0001** `TP53` (`CanFam3.1`) and murine **B16-F10** (`Phip p.T441N` `VIHAVNNM`, 470.3 nM, `H2-K*b`); and enforces fail-closed **OncoRef** cancer-testis antigen (CTA) admission, admitting `PRAME`, `CTAG1B` (NY-ESO-1), and `MAGEA4` (recovering the clinically targeted HLA-A\*02:01 epitopes `NLTHVLYPV` 6.7 nM, `RLLEFYLAM` 19.2 nM, and `KVLEHVVRV` 13.3 nM while still screening out 6 exact non-CTA self-proteome hits in `PRAME`), holding out low-TPM `PRAME`, `BIRC5`, and `CTAG2`, and rejecting `ALB`.

---

## 1. Purpose and Design Principles

Personalized and shared cancer vaccines face an asymmetric clinical failure mode: omitting a weak candidate rarely harms a patient, whereas manufacturing an unexpressed variant, a mis-translated structural junction, or a self-cross-reactive peptide wastes precious vaccine payload capacity or risks off-tumor autoimmune toxicity. Vaxrank 3.x is designed around six core engineering and scientific principles:

1. **Five separate evidence claims, never conflated.**
   - *DNA / source identity* (`varcode`, external callers, or viral/CTA catalogs) establishes what alteration or gene exists.
   - *Sample-specific RNA translation* (`isovar`) establishes whether tumor RNA reads actually span the locus in frame and what local protein sequence is produced (preserving phased cis-variants, indels, and splice junctions). RNA support is never silently equated to protein abundance, MHC presentation, or tumor specificity.
   - *Antigen processing & MHC presentation* (`mhctools`, `topiary`, `hitlist`) scores overlapping peptides across patient-specific alleles and optional mass-spectrometry immunopeptidomics evidence.
   - *Tumor specificity & self-reference safety* (`oncoref`, `reference_proteome`, `tissue_risk`) verifies whether an antigen class is clinically admitted and screens every candidate peptide against all annotated host protein sequences (including NMD, IG/TR, and alternative biotypes) plus gene-level Human Protein Atlas (HPA) normal-tissue IHC risk.
   - *Construct design & longitudinal manufacturability* (`vaccine_peptide`, `peptide`, `mrna`, `clonality`, `longitudinal_support`) selects non-overlapping synthesis windows, enforces category allocations/caps, accounts for multi-timepoint persistence and MHC-loss/APM variants, and optimizes mRNA coding sequences via [DnaChisel](https://github.com/Edinburgh-Genome-Foundry/DnaChisel).

2. **Unified `VaccineAntigen` data model across antigen modalities.**
   Early neoantigen tools (including Vaxrank 1.x; [Rubinsteyn et al., 2017](https://doi.org/10.1101/142919)) handled only single-nucleotide variants and short indels. Vaxrank 3.x unifies **somatic SNVs, indels, frameshifts, structural variants/fusions, viral oncoproteins, cancer-testis/shared antigens (CTAs), ERVs, and splice/isoform antigens** behind `VaccineAntigen`, carrying explicit `targetable_mask` intervals (e.g., mutated residues for SNVs, junction-spanning intervals for fusions, full coding spans for admitted viral/CTA ORFs), `AntigenOrigin` provenance, and a mandatory `TumorSpecificityAttestation`.

3. **Fail-closed admission gates.**
   Non-somatic and expression-derived targets (`viral`, `CTA`, `ERV`, `SPLICE`, supplied `fusion` assemblies) are **never** auto-admitted by RNA presence alone. Viral ORFs require explicit tumor-specificity attestation and distinguish complete ORFs from partial fragments (`allow_partial=False`). Shared CTAs require both [OncoRef](https://github.com/openvax/oncoref) canonical specificity status and patient tumor expression above a configured quantitative threshold, raising a hard error on normal-tissue genes outside the CTA universe. External LENS `SPLICE`, `CTA/SELF`, and `ERV` rows remain visible in reports but require explicit CLI/YAML opt-in (recorded as audited overrides) before entering vaccine constructs.

4. **Exact self-proteome and normal-tissue safety enforcement.**
   Every candidate peptide is screened against a compact k-mer index built over the entire assembly-matched reference proteome (all translated biotypes, not just canonical UniProt isoforms). For somatic and viral antigens, any exact match anywhere in the host reference proteome is excluded from target epitopes (`occurs_in_reference`). For admitted CTAs, Vaxrank excludes the CTA source universe (`occurs_in_non_CTA_reference`) while still screening out exact matches shared with non-CTA normal-tissue proteins, and attaches gene-level HPA IHC risk provenance.

5. **Species-agnostic MHC modeling and expression-aware genotype boundaries.**
   All allele parsing flows through [MHCgnomes](https://github.com/openvax/mhcgnomes) rather than string hacks (`HLA-`, `H2-`, `DLA-`), supporting human, canine, murine, and non-human primate runs natively. Null alleles (such as Sid's clinical `HLA-A*01:11N`) are explicitly retained in patient provenance and excluded from prediction rather than silently mapped to an expressed substitute.

6. **Lossless native persistence, predictor-free replay, and clinical auditability.**
   Every run can export a typed `EpitopeDataset` (`candidate_predictions.tsv` + metadata) capturing exact protein fragments, Varcode/Isovar provenance, raw predictor outputs, Topiary policy decisions, window selection audits, and SHA-256 input digests. Downstream tumor-board report generation (`--input-epitopes`), policy comparison (`vaxrank compare`), and construct re-assembly replay **completely offline without re-running MHC predictors**, producing reproducible WeasyPrint PDF, HTML, ASCII, Excel, and FASTA/synthesis artifacts.

---

## 2. The OpenVax Stack and Library Responsibilities

Vaxrank sits at the top of a modular, versioned OpenVax bioinformatics stack. Each library owns a narrow domain contract so improvements in variant consequence modeling, RNA assembly, MHC nomenclature, or immunopeptidomics propagate cleanly without duplicating heuristics inside Vaxrank.

![OpenVax Software Architecture and Typed Data Handoffs into Vaxrank](assets/whitepaper/fig1_openvax_stack.svg)

| Layer | Library | Tested Version | Primary Responsibility & Typed Handoff to Vaxrank |
| :--- | :--- | :--- | :--- |
| **Reference & Evidence** | [PyEnsembl](https://github.com/openvax/pyensembl) | `2.44.2` | Assembly-matched Ensembl GTF/FASTA annotations, transcripts, and full-proteome k-mer references (`GRCh38`, `GRCm38`, `CanFam3.1`). |
| **Reference & Evidence** | [OncoRef](https://github.com/openvax/oncoref) | `1.58.2` | Multi-species CTA specificity classifications, normal-tissue expression rules, and gene-level HPA IHC profiles derived from [HPA](https://www.proteinatlas.org/), [GTEx](https://gtexportal.org/), [TCGA](https://portal.gdc.cancer.gov/), [TARGET](https://www.cancer.gov/ccg/research/genome-sequencing/target), and [Beat AML](https://biodev.github.io/BeatAML2/). |
| **Reference & Evidence** | [Hitlist](https://github.com/openvax/hitlist) | `2.42.0` | Curated mass-spectrometry immunopeptidomics evidence (including [HLA Ligand Atlas](https://hla-ligand-atlas.org/), Abelin MAPTAC Class II, and cancer elution cohorts) with allele-attribution provenance. |
| **Reference & Evidence** | [ORFdata](https://github.com/openvax/orfdata) & [Osteosarc](https://github.com/iskandr/osteosarc) | `0.63.2` / `0.15.14` | Non-canonical ORF (ncORF) catalogs and checksummed public [Sid osteosarcoma (`sid-osteosarc`)](https://registry.opendata.aws/sid-osteosarc/) read cohorts. |
| **Reference & Evidence** | [PirlyGenes](https://github.com/openvax/pirlygenes) & [DataCache](https://github.com/openvax/datacache) | `6.4.3` / `1.38+` | Tumor/normal reference expression matrices, proxy expression lookups, and verified cache management. |
| **Variant & RNA** | [Varcode](https://github.com/openvax/varcode) | `13.4.4` | Somatic SNV/indel/SV effect prediction (`MutationEffect`, `EffectCandidate`, `MutantTranscript`), splice/phasing hypotheses, patient-baseline comparisons, and opt-in DNA-only fallback. |
| **Variant & RNA** | [Isovar](https://github.com/openvax/isovar) | `1.97.2` | Tumor RNA-seq read collection, local de novo assembly, phased haplotype reconstruction, `viral-rna` ORF discovery, fusion/SV junction reconstruction, and ncORF translation. |
| **Immunogenicity** | [MHCgnomes](https://github.com/openvax/mhcgnomes) | `3.103.2` | Species-agnostic MHC allele parsing, normalization, and expressed-vs-null allele validation (`HLA`, `DLA`, `H2`, `Mamu`, etc.). |
| **Immunogenicity** | [MHCtools](https://github.com/openvax/mhctools) | `4.14.0` | Unified predictor wrapper for [NetMHCpan](https://services.healthtech.dtu.dk/services/NetMHCpan-4.1/), NetMHCIIpan, [MHCflurry](https://github.com/openvax/mhcflurry), MixMHCpred, and [Pepsickle](https://github.com/pdxgx/pepsickle) cleavage inference. |
| **Immunogenicity** | [Topiary](https://github.com/openvax/topiary) | `5.122.4` | Declarative filtering and scoring DSL (`affinity`, `presentation`, `cleavage`, `foreignness`), contextual protein scan caches, named selection policies, and typed table serialization. |
| **Vaccine Design** | **Vaxrank** | `3.93.0` | Unified antigen admission, exact self-proteome & IHC safety gating, non-overlapping window selection, policy comparison, longitudinal/clonality synthesis, peptide & DnaChisel mRNA construct design, clinical reports, and lossless replay. |

---

## 3. Multi-Dataset Benchmarks Across Antigen Categories

To evaluate Vaxrank end-to-end across realistic tumor biology and safety boundaries rather than synthetic peptides alone, we benchmarked **six public cancer datasets plus an OncoRef shared-CTA admission panel**, covering **seven antigen categories and three species**. All live scoring benchmarks were executed with **NetMHCpan 4.2c** (canonical 9-mers for human and canine; 8–9-mers for murine `H2-K*b`/`H2-D*b`) via `examples/whitepaper/run_benchmarks.py`, alongside the checksummed multi-platform and policy-comparison artifacts pinned in the repository for Sid (`IPISRC044`).

### Public Data Sources and Genotype Provenance

| Benchmark | Antigen Category | Species & Assembly | Primary Data Source | MHC Alleles & Provenance |
| :--- | :--- | :--- | :--- | :--- |
| **Sid (`IPISRC044`)** | SNV, Indel, Frameshift, Phased Haplotype, Fusion/SV Audit | Human (`GRCh38`) | [AWS Open Data `sid-osteosarc` (CC0)](https://registry.opendata.aws/sid-osteosarc/) via `osteosarc` | Patient clinical Class I (5 expressed alleles; clinical null `HLA-A*01:11N` explicitly unpredicted) |
| **SiHa (`GSM4785628`)** | Viral Oncoprotein (HPV16 E7) | Human (`GRCh38`) + HPV16 | [GEO GSM4785628](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4785628) / [SRA SRR12650977](https://www.ncbi.nlm.nih.gov/sra/SRR12650977) via `isovar` | `HLA-A*24:02`, `HLA-B*40:02`, `HLA-C*03:04` ([Cellosaurus CVCL_0032](https://www.cellosaurus.org/CVCL_0032), homozygous) |
| **HCC1395/BL** | Matched-Normal Somatic SNV (ONT cDNA vs Direct RNA) | Human (`GRCh38`, Ensembl 93) | [SEQC2](https://sites.google.com/view/seqc2) truth VCF + [NCBI PRJNA934933](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA934933) (`SRR23456710`, `SRR23456709`); proteogenomics [PMC12853167](https://pmc.ncbi.nlm.nih.gov/articles/PMC12853167/) | `HLA-A*29:02`, `HLA-B*08:01`, `HLA-B*45:01`, `HLA-C*06:02`, `HLA-C*07:01` ([Cellosaurus CVCL_1249](https://www.cellosaurus.org/CVCL_1249)) |
| **COLO829/BL** | Matched-Normal Somatic SNV (Short-Read RNA) | Human (`GRCh38`, Ensembl 93) | [SMaHT](https://smaht.org/) truth VCF + [CCLE](https://sites.broadinstitute.org/ccle/) RNA `SRR8615617` (culture/platform separation preserved) | `HLA-A*01:01`, `HLA-B*08:01`, `HLA-B*40:02`, `HLA-C*03:04`, `HLA-C*07:06` ([Cellosaurus CVCL_1137](https://www.cellosaurus.org/CVCL_1137)) |
| **Canine `WLOS_0001`** | Cross-Species Somatic SNV (`TP53`) | Dog (`CanFam3.1`, Ensembl 98) | [Gardner et al. (2019), *Commun Biol*](https://doi.org/10.1038/s42003-019-0487-2), tumor RNA [SRR8691780](https://www.ncbi.nlm.nih.gov/sra/SRR8691780) | Illustrative `DLA-88*501:01`, `DLA-88*034:01` (*native DLA unpublished; TP53-only self reference*) |
| **Mouse `B16-F10`** | Murine Somatic SNV & Frameshift | Mouse (`GRCm38`, Ensembl 93) | [Castle et al. (2012), *Cancer Res*](https://doi.org/10.1158/0008-5472.CAN-11-3722) fixture (`tests/data/b16.f10`) | `H2-K*b`, `H2-D*b` (C57BL/6 H-2b haplotype) |
| **OncoRef CTA Panel** | Shared Self / Cancer-Testis Antigens (CTA) | Human (`GRCh38`, Ensembl 93) | [OncoRef](https://github.com/openvax/oncoref) ([HPA](https://www.proteinatlas.org/), [GTEx](https://gtexportal.org/), [TCGA](https://portal.gdc.cancer.gov/), [TARGET](https://www.cancer.gov/ccg/research/genome-sequencing/target), [Beat AML](https://biodev.github.io/BeatAML2/)) | Illustrative common Class I panel (`HLA-A*02:01`, `HLA-A*24:02`, `HLA-B*07:02`; threshold `5.0 TPM`) |

![Cross-Dataset Antigen Admission and Fail-Closed Evidence Gating](assets/whitepaper/fig2_cross_dataset_funnel.svg)

### 3.1 Sid (`IPISRC044`) Human Osteosarcoma: Multi-Platform ORFs, Complex Variants, and Selection Policies

The public CC0 Sid osteosarcoma dataset exercises Vaxrank's full clinical breadth across multi-platform sequencing and alternative scoring policies:

- **Cross-platform RNA ORF audit (44 loci × 164 catalogued products; 6,197 completed rows):** Illumina bulk/single-cell libraries (134 completed products) recover alternate RNA evidence for 41/44 loci and validated local protein windows for **39/44** (37 exact, 6 non-exact across products). ONT long reads (6 completed products) recover alt evidence for 36/44 and validated protein windows for **30/44** (29 exact, 1 non-exact). The single genomic-coordinate PacBio product recovers **3/44**. Denominators are never merged as replicates because library preparations, depths, and deduplication differ fundamentally across platforms.
- **Complex-variant admission vs SV holdouts:** Twelve RNA-verified complex antigens—spanning in-frame deletions (`GTF3C5`, `RNF213`), assembly-dependent frameshifts (`TECPR1`, `GLIS3`, `KTN1`), RNA-phased compound haplotypes (`MAP2`, `NTF3`), long-read phased contexts (`CD109`, `ZNF436`), and multi-transcript loci (`DYNC1H1`, `NAV2`)—pass evidence gating, while **9 structural-variant junctions** (`FOXO3::STRADA/CCDC47`, `PARD3B::CDKN2B`, `AMPH`, `DLG5`, `AFF3`, `KEAP1`, `GABBR1::SLC29A1`, `OTUD7A::FMN1`, and an unnamed chr21 junction) remain explicitly held out (`no_translation`) rather than being fabricated into vaccine sequences. Two additional fusion cases (`ATP5MG::KMT2A`, `TPST1::CRCP`) exercise Vaxrank's explicit junction-spanning targetable mask.
- **Selection policy & self-trimming comparison (7 pinned Sid cases; 6 eligible, `H1-2` excluded by RNA filters):** Across cached NetMHCpan 4.2c, MHCflurry presentation, and Pepsickle cleavage outputs, `openvax-v1` reproduces all historical scores with 100% parity. Switching to `presentation-v1` or `presentation-ba-v1` shifts window boundaries on 3 of 6 eligible cases (`DYNC1H1 CeGaT`, `EXOC4 JLF`, `EXOC4 CeGaT`). Enabling **self-trimming (`w = 0.25`)** under `presentation-ba-v1` trims the 30-aa `DYNC1H1` long window to 21 aa (`KHGKRFHATISFDTDTGLKQA`), **reducing non-CTA self-epitope score by 60.6%** (from `0.2143` to `0.0844`; and by **63.6%** under `presentation-v1`, `0.4086` → `0.1488`) while retaining **100% of the target epitope score**. Conversely, Pepsickle C-terminal cleavage coverage drops to **5.9%** on the short 9-aa `DYNC1H1 minimal` context (vs 66.3–77.4% on longer windows), demonstrating why Vaxrank treats processing scores as context-gated annotations rather than promoting them blindly to the default ranking rule.

![Sid Human Osteosarcoma Platform Coverage and Selection Policy Benchmarks](assets/whitepaper/fig3_sid_platform_and_policies.svg)

### 3.2 SiHa (`GSM4785628`) HPV16 E7: Sample-Derived Viral Provenance & Admission Gates

Replaying Isovar's bounded 23-fragment original-read slice of SiHa-1 cervical carcinoma RNA (`isovar viral-rna`) yields **13 viral coding predictions**: 1 complete local 98-aa HPV16 E7 ORF and 12 partial E6/E7/E1 fragments. Crucially, the sample-derived E7 carries a real **L28F** substitution relative to the canonical RefSeq E7 protein (`NP_041326.1`, L28)—which Vaxrank preserves verbatim rather than substituting reference sequence.

- **Admission gate enforcement:** Without an explicit `TumorSpecificityAttestation`, Vaxrank admits **0 of 13** predictions (`rna_is_not_tumor_specificity`). With an explicit viral attestation and `allow_partial=False`, Vaxrank admits **exactly 1 of 13** (the complete 98-aa E7 ORF) and holds out all 12 partial fragments.
- **Immunogenicity & self-safety (`HLA-A*24:02`, `HLA-B*40:02`, `HLA-C*03:04`):** NetMHCpan 4.2c identifies 7 predicted 9-mer epitopes with **0 exact matches** in the human GRCh38 reference proteome (1 strong binder ≤ 50 nM, 4 binders ≤ 500 nM), led by **`RAHYNIVTF`** (**IC50 = 38.55 nM**, presentation = **0.6847**, `HLA-C*03:04`)—the canonical HPV16 E7 49–57 cytotoxic T-cell epitope. On SiHa's homozygous Class I alleles, no 9-mer spanning L28F binds below 5,000 nM, confirming that preserving exact sample sequence neither invents spurious epitopes nor loses the dominant E7 target.

### 3.3 HCC1395/BL and COLO829/BL: Matched-Normal Somatic SNVs & Assay Sensitivity

Two independent matched-normal human cancer reference lines test somatic RNA reconstruction boundaries and platform sensitivity:

- **HCC1395/BL (SEQC2 + `PRJNA934933` ONT cDNA & direct RNA):**
  - On ONT cDNA (`SRR23456710`), Vaxrank reconstructs **`PRDX5 p.F157L`** (`chr11 g.64320895T>C`, 22 alt reads, 6 supporting fragments → `GKVRLLADPTGALGKETDLLLDDSL`, independently corroborated by [PMC12853167](https://pmc.ncbi.nlm.nih.gov/articles/PMC12853167/) proteogenomics) while excluding untranslated `OSTC` (2 alt reads, 0 proteins). Of 17 predicted 9-mers across the 25-mer window, **8 flanking wild-type 9-mers are screened out** by exact GRCh38 self-proteome matching and 9 mutant-overlapping 9-mers are retained; on HCC1395's Cellosaurus Class I alleles, the best 9-mer (`LLADPTGAL`, `HLA-B*08:01`) has **IC50 = 6,518.2 nM**, so Vaxrank's default `< 5,000 nM` threshold holds it out (`0 ranked`) without silently inflating weak binders.
  - On ONT direct RNA (`SRR23456709`), despite 18 alt reads at `PRDX5`, Isovar produces **0 default translations**, and Vaxrank emits **0 vaccine peptides**—demonstrating fail-closed behavior without silent DNA-only fallback.
- **COLO829/BL (SMaHT + CCLE `SRR8615617`):**
  - Seven of 8 somatic VCF loci translate in RNA (`ARHGAP5`, `NAXD`, `SEMA4C`, `EPB41L2`, `SMG5`, `TNPO1`, `SYT14`) while `SH3BP4` (3 alt reads, 0 translations) and a cross-sample 0-RNA-read control remain excluded.
  - Six of the 7 RNA-translated variants produce `< 5,000 nM` NetMHCpan 9-mers on COLO829's Class I alleles, led by **`ARHGAP5 p.T437I`** (`337 alt reads`, `229 supporting fragments`, **`EMKEKFKKI`** on `HLA-B*08:01`, **IC50 = 82.47 nM**, presentation = **0.8804**, combined score `15.26`), followed by **`NAXD p.P205S`** (`94 alt reads`, `59 fragments`, `VLTSNHVEF` on `HLA-C*03:04`, **834.67 nM**), `SEMA4C p.R407W`, `EPB41L2 p.P568S`, `SMG5 p.P549L`, and `SYT14 p.S682F`. Across the 22 predicted window epitopes, 11 flanking self 9-mers are screened out and 11 mutant-overlapping non-self 9-mers are retained.

### 3.4 Canine `WLOS_0001` (`TP53`) and Mouse `B16-F10`: Cross-Species Validation

- **Canine `WLOS_0001` (`CanFam3.1` / Ensembl 98):** Using Gardner et al.'s matched-normal somatic `TP53` call (`5:32563056 G>A`) and original tumor RNA (`SRR8691780`), Isovar/Vaxrank reconstruct `RPILTIITLEDSSGNVLGRNSFEVCVCACPGRDRRTEEENFHKKGEPCP` (`297 alt / 107 ref` RNA reads). Because the dog's native DLA genotype was unpublished and the fixture contains only a 3-transcript TP53 self-reference, scoring on illustrative `DLA-88*501:01` and `DLA-88*034:01` yields a best mutant 9-mer of `NSFEVCVCA` (**IC50 = 8,572.35 nM** on `DLA-88*501:01`; `23,390.5 nM` on `DLA-88*034:01`), which Vaxrank's default `< 5,000 nM` cutoff properly withholds (`0 ranked`). This highlights both Vaxrank's native non-human support (`mhcgnomes` DLA parsing) and the scientific need for patient DLA typing and expanded canine MHC training data.
- **Mouse `B16-F10` (`GRCm38` / Ensembl 93, `H2-K*b`, `H2-D*b`):** Across the 5-variant classic B16-F10 fixture (`b16.vcf` + `b16.combined.sorted.bam`), unexpressed loci are filtered out and NetMHCpan 4.2c (8–9-mers) ranks **`Phip p.T441N`** (`17 alt reads`, 8-mer **`VIHAVNNM`** on `H2-K*b`, **IC50 = 470.34 nM**, presentation `0.4871`, combined score `1.49`) ahead of **`Wdr13 p.S460I`** (`25 alt reads`, 9-mer `SAPVLDVIV` on `H2-D*b`, presentation `0.5371`).

### 3.5 OncoRef CTA Admission & Exact Non-CTA Self-Proteome Enforcement

Evaluating seven shared-antigen test cases against [OncoRef](https://github.com/openvax/oncoref) and a `5.0 TPM` tumor-expression policy demonstrates all four safety outcomes:

| Gene | Tumor Expression | OncoRef Classification | Vaxrank Gate Outcome | Rationale Code | Best Non-CTA Epitope (`HLA-A*02:01`) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`PRAME`** | `25.0 TPM` | `canonical_default` | **Admitted** | `cta_canonical_expression_pass` | **`NLTHVLYPV`** (`6.66 nM`; `TLAKFSPYL` pres `0.9329`) — **6 of 111** 9-mers screened out as exact non-CTA self hits |
| **`MAGEA4`** | `25.0 TPM` | `canonical_default` | **Admitted** | `cta_canonical_expression_pass` | **`KVLEHVVRV`** (`13.34 nM`, pres `0.9884`) — exact clinical MAGE-A4 HLA-A2 TCR-T target |
| **`CTAG1B`** (NY-ESO-1) | `25.0 TPM` | `canonical_default` | **Admitted** | `cta_canonical_expression_pass` | **`RLLEFYLAM`** (`19.21 nM`; `APRGPHGGA` `B*07:02` pres `0.7859`) |
| **`PRAME`** | `1.0 TPM` | `canonical_default` | **Held out** | `cta_expression_below_threshold` | Not admitted to constructs |
| **`BIRC5`** (Survivin) | `25.0 TPM` | `excluded_normal_expression` | **Held out** | `cta_noncanonical_held_out` | Held for clinical review |
| **`CTAG2`** | `25.0 TPM` | `excluded_somatic_leak` | **Held out** | `cta_noncanonical_held_out` | Held for clinical review |
| **`ALB`** (Albumin) | `25.0 TPM` | Not in CTA universe | **Rejected (`CTAAdmissionError`)** | `not_in_oncoref_cta_universe` | Fail-closed hard rejection |

Notably, even after excluding all **2,698** OncoRef CTA source genes from self-reference screening for `PRAME`, Vaxrank's exact non-CTA human proteome k-mer screen still detects and removes **6 of 111 predicted `PRAME` 9-mers** that occur verbatim in non-CTA normal human proteins—illustrating why sequence-level self screening remains indispensable even for canonically restricted CTAs.

![Cross-Category Epitope Affinity Landscape and Exact Self-Proteome Safety Filtering](assets/whitepaper/fig4_epitope_landscape.svg)

---

## 4. Limitations and Reproducibility

### Scientific Limitations
- **In silico presentation is not T-cell immunogenicity.** Predicted MHC affinity (`IC50`), eluted-ligand presentation scores, and proteasome cleavage estimates enrich for presented peptides but do not guarantee TCR repertoire recognition, T-cell priming, or clinical tumor regression.
- **RNA read support is not protein abundance or clonal uniformity.** Short-read RNA depth reflects library preparation, tumor purity, and nonsense-mediated decay rather than steady-state protein copy number; multi-region/longitudinal clonality (`--tumor-purity`, `--cn-segments`, longitudinal support tables) and MHC/APM-loss screening (`apm_variants`) should be integrated whenever available.
- **Reference and genotype completeness govern safety claims.** Self-proteome screening is only as complete as the supplied assembly-matched annotation (for example, the compact canine `WLOS_0001` fixture screens only three TP53 transcripts, and MHC-II / non-human binding models remain less comprehensively trained than human Class I models).
- **Upstream library boundaries.** Cross-species NetMHCpan 4.2 allele-catalog discrepancies (e.g., `DLA-88*508:01`, tracked in [openvax/mhctools#681](https://github.com/openvax/mhctools/issues/681)) and candidate-API/provenance consolidation in Varcode ([openvax/varcode#797](https://github.com/openvax/varcode/issues/797)–[#800](https://github.com/openvax/varcode/issues/800)) continue to be tracked directly on their owning repositories.

### Reproducing All Benchmarks and Figures

Every number in this paper and all four vector SVG figures in `docs/assets/whitepaper/` are generated deterministically by [`examples/whitepaper/run_benchmarks.py`](https://github.com/openvax/vaxrank/blob/main/examples/whitepaper/run_benchmarks.py) and persisted in [`examples/whitepaper/benchmark_results.json`](https://github.com/openvax/vaxrank/blob/main/examples/whitepaper/benchmark_results.json):

```bash
# Full run with NetMHCpan (default when netMHCpan is on PATH; also supports --predictor mhcflurry)
python examples/whitepaper/run_benchmarks.py --predictor netmhcpan

# Fast offline CI smoke verification (uses RandomBindingPredictor, writes into /tmp)
python examples/whitepaper/run_benchmarks.py --offline-smoke --output-dir /tmp/vaxrank-whitepaper-smoke
```
