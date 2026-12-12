# COLO829 / COLO829BL HLA LOH, Copy Number, APM, and RNA Expression Analysis

**Date:** 2026-12-12  
**Vaxrank context:** Companion analysis for COLO829/COLO829BL benchmark evaluation (`vaxrank 3.118.x`).

## Bottom-Line Findings

1. **No HLA LOH in COLO829.** Across five independent measurements — Hartwig LILAC v2.0.1 paired tumor/normal Illumina WGS, T1K DNA WGS, Illumina joint-pileup germline BAF, ONT WGS `mosdepth` + germline BAF, and CCLE RNA-seq T1K allele-specific expression — the MHC locus (`chr6p21.3`) is **balanced 2:2 (~4 copies)** with zero loss of any germline HLA Class I or Class II allele.
2. **All germline Class I alleles, `TAP1`, and `TAP2` are expressed in RNA (`SRR8615617`).** `HLA-B*08:01` and `HLA-B*40:02` are expressed at a balanced `1:1.09` ratio; `HLA-C*07:01` and `HLA-C*03:04` are both expressed (`~5.6:1`, consistent with normal `HLA-C*07` vs `C*03` expression differences despite 1:1 DNA balance).
3. **`HLA-C` allele resolution vs Cellosaurus `CVCL_1137`.** Both Hartwig LILAC v2.0.1 and T1K DNA (normal and tumor) resolve COLO829's second `HLA-C` allele to **`HLA-C*07:01`** (`HLA-C*07:01:01`), rather than `HLA-C*07:06` listed in older Cellosaurus annotations. `C*07:01` and `C*07:06` share identical exons 2–3 (same peptide-binding groove), so peptide binding predictions are unchanged, but full-gene WGS resolves it cleanly to `C*07:01`.
4. **`chr15q21` (`B2M`) shows complete LOH (`2:0` copy-neutral/hemizygous LOH), with wildtype `B2M` retained.** Both ONT and Illumina WGS show complete LOH across `B2M`, with zero somatic coding SNVs, indels, or SVs in `B2M`, `HLA-A/B/C`, `TAP1`, `TAP2`, `JAK1/2`, or `IFNGR1/2`.
5. **MHC Class II RNA is low/silent alongside a `HIGH`-impact structural variant in `RFXAP`.** `HLA-DRB1`, `DQA1`, `DQB1`, `DPA1`, and `DPB1` are balanced in DNA but very low or silent in `SRR8615617` RNA, and the ONT somatic SV annotation flags a `HIGH`-impact structural variant in `RFXAP` (`NM_000538.4`).

---

## Public Data Sources Analyzed

| Dataset | Platform / Build | Accessions / URLs |
|---|---|---|
| **ONT Open Data COLO829** | PromethION R10.4.1 WGS (`GRCh38`) | `s3://ont-open-data/colo829_2024.03/wf_somatic_variation/sup/` (`mosdepth` coverage, tumor & normal germline VCFs, somatic SNV/indel/SV VCFs + SnpEff gene summaries) |
| **Hartwig / ENA `PRJEB27698`** | Paired Illumina WGS (`GRCh37`, no-alt) | `ERR2752449` (`COLO829R_dedup.realigned.bam`, 71 GB, ~37× normal) & `ERR2752450` (`COLO829T_dedup.realigned.bam`, 197 GB, ~116× tumor), region-sliced via `.bai` over HTTP (`6:20-21Mb`, `6:28-34Mb` MHC, `6:45-46Mb`, `6:100-101Mb`, `15:44.95-45.05Mb`) |
| **CCLE RNA-seq** | Illumina paired-end RNA-seq (115.3M pairs) | `SRR8615617` (`https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR8615617/SRR8615617`) |

---

## Results

### 1. Allele-Specific DNA & RNA Support (Hartwig LILAC v2.0.1 + T1K v1.0.10)

| Locus | Allele | LILAC Ref Unique / Total | LILAC Tumor Unique / Total | T1K DNA Normal → Tumor | T1K RNA (`SRR8615617`) | Interpretation |
|---|---|---:|---:|---:|---:|---|
| **HLA-A** | `A*01:01` (hom) | `164 / 175` (×2) | `492 / 525` (×2) | `59.6 → 219.8` | `16,752` | Intact (germline homozygous), strongly expressed |
| **HLA-B** | `B*08:01` | `50 / 144` | `177 / 459` | `22.8 → 86.7` | `2,667` | Balanced 2:2 DNA (`0.93` unique ratio), balanced RNA (`1:1.09`) |
| **HLA-B** | `B*40:02` | `69 / 167` | `191 / 481` | `30.5 → 98.1` | `2,916` | Balanced 2:2 DNA, balanced RNA |
| **HLA-C** | `C*03:04` | `133 / 167` | `409 / 530` | `20.7 → 97.4` | `1,684` | Balanced 2:2 DNA (`1.02` unique ratio), expressed |
| **HLA-C** | `C*07:01` | `117 / 157` | `400 / 531` | `33.2 → 101.2` | `9,457` | Balanced 2:2 DNA, strongly expressed |
| **HLA-E** | `E*01:01` | — | — | `76.7 → 207.8` | `8,522` | Intact, strongly expressed |
| **HLA-DQA1** | `05:01` / `05:05` | `19/94` vs `20/95` | `41/271` vs `53/283` | `37.2+17.4 → 86.4+65.8` | `0.7` | Balanced DNA; silent in RNA |
| **HLA-DQB1** | `02:01` / `03:01` | `55/70` vs `75/90` | `196/224` vs `192/220` | `21.9+21.3 → 76.7+76.5` | `0.0` | Balanced DNA; silent in RNA |
| **HLA-DPA1** | `01:03` / `02:01` | `72/91` vs `54/73` | `230/287` vs `232/289` | `51.1+33.9 → 149.9+164.5` | `11.2` / `3.0` | Balanced DNA; very low RNA |
| **HLA-DPB1** | `01:01` / `02:01` | `87/111` vs `78/102` | `234/315` vs `244/325` | `30.7+27.6 → 91.2+94.4` | `5.2` / `4.0` | Balanced DNA; very low RNA |
| **HLA-DRB1** | `03:01` / `11:01` | — | — | `30.2+22.6 → 80.2+61.3` | `6.0` / `25.5` | Balanced DNA; very low RNA |
| **TAP1 / TAP2** | `TAP1*01:01` / `TAP2*01:01` | — | — | `79.3 → 219.0` / `48.6+35.8 → 144.9+116.9` | `910` / `1,878` | Intact and strongly expressed |

LILAC QC (`outputs/lilac_paired/COLO829T.lilac.qc.tsv`): `PASS` on `MHC_CLASS_1`, `HLA_DQA1`, `HLA_DQB1`, `HLA_DPA1`, and `HLA_DPB1` (median base quality `37`, `LowCoverageBases` `A=0;B=0;C=0`, zero somatic HLA coding variants).

### 2. Regional Copy Number & Germline Het-SNP BAF (ONT GRCh38 + Illumina GRCh37)

| Region | ONT Norm. Depth Ratio | ONT Germline Het SNPs | Illumina Depth (N → T, T/N) | Illumina Direct Minor BAF | State |
|---|---:|---|---:|---:|---|
| `chr6p` telomeric (`0–26 Mb`) | `1.27×` | `24,853` (`0.00%` hom-alt) | `37.5 → 124.0` (`3.31×`) | `0.4658` (`97.7%` balanced) | Balanced (2:2) |
| `chr6p` MHC (`28–34 Mb`) | `1.15×` | `11,981` (`0.00%` hom-alt) | `36.9 → 116.4` (`3.15×`) | `0.4610` (`92.2%` balanced) | **Balanced (2:2) — no MHC LOH** |
| `chr6p` HLA Class I (`29.8–31.5 Mb`) | `1.14×` | `3,559` (`0.00%` hom-alt) | `33.7–36.8 → 104.7–115.5` (`2.84–3.18×`) | `0.4643` (`95.4%` balanced, `0.03%` LOH) | **Balanced (2:2) — no HLA LOH** |
| `chr6p` centromeric (`45–46 Mb`) | `1.13×` | `31,594` (`0.02%` hom-alt) | `37.2 → 122.9` (`3.31×`) | `0.4673` (`96.0%` balanced) | Balanced (2:2) |
| `chr6q` (`61–171 Mb`) | `0.79×` | `89,243` (`0.03%` hom-alt) | `38.2 → 94.3` (`2.47×`) | `0.3441` (`71.2%` at 2:1) | 2:1 allelic imbalance (3 copies) |
| `chr15q21` `B2M` (`44–46 Mb`) | `0.66×` | `728` (`41.1%` absent, `98.6%` hom-alt ≥ 0.85) | `39.6 → 65.7` (`1.66×`) | `0.0000` (`8/9` at `<0.10`) | **Complete LOH (2:0 cnLOH, WT retained)** |
| Positive controls (`chr1p`, `chr9p`, `chr10`) | `0.68–0.87×` | `47–54%` absent, `91–98%` hom-alt | — | — | Confirmed LOH |

---

## Directory Layout

- `README.md` — this summary.
- `scripts/analyze_colo829_hla_loh.py` — `runplz colab` CPU driver for Stage 1 (ONT CN/BAF/somatic scan), Stage 2 (Illumina WGS slicing, joint-pileup BAF, Hartwig LILAC v2.0.1, T1K DNA), and Stage 3 (RNA).
- `scripts/rna_only_colo829.py` — `runplz colab` CPU driver for fast allele-specific T1K RNA + `kallisto` full-transcriptome TPMs on `SRR8615617`.
- `outputs/stage1_ont_summary.json` — full Stage 1 ONT `mosdepth`, BAF/LOH, and somatic HLA/APM scan JSON.
- `outputs/stage2_illumina_summary.json` — full Stage 2 Illumina depth, direct BAF, LILAC, and T1K DNA summary JSON.
- `outputs/rna_summary.json` — Stage 3 T1K RNA summary JSON.
- `outputs/lilac_paired/` — raw Hartwig LILAC v2.0.1 TSVs (`COLO829T.lilac.tsv`, `COLO829T.lilac.qc.tsv`, `COLO829T.lilac.candidates.coverage.tsv`).
- `outputs/t1k_dna/` — T1K DNA genotype, allele, and VCF outputs for `COLO829R` (normal) and `COLO829T` (tumor).
- `outputs/t1k_rna/` — T1K RNA genotype, allele, and VCF outputs for `SRR8615617`.

## Reproduction

```bash
runplz --outputs-dir out colab experiments/colo829-hla-loh/scripts/analyze_colo829_hla_loh.py
```

*(Note: raw intermediate candidate FASTQ/FASTA read dumps from T1K are intentionally omitted from git; all tool summary tables and JSON reports are preserved under `outputs/`.)*
