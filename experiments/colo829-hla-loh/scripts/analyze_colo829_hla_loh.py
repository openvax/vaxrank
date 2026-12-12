"""Remote Colab CPU analysis of COLO829/COLO829BL HLA LOH, chr6p CN/BAF,
APM mutations, and allele-specific HLA RNA expression.

Stages:
  1. ONT Open Data (GRCh38, AWS S3): genome-wide + chr6p/MHC/chr6q/B2M
     mosdepth depth ratios, tumor vs normal germline het-SNP BAF/LOH, and
     somatic SNV/indel/SV scan across HLA and APM genes.
  2. ENA PRJEB27698 Illumina WGS (GRCh37, ERR2752449 normal + ERR2752450 tumor):
     indexed HTTPS BAM slices of MHC (6:28-34 Mb), 6p/6q control windows, and
     B2M (15:44.95-45.05 Mb) -> Hartwig LILAC v2.0.1 paired tumor/normal HLA
     analysis, T1K DNA (--preset hla-wgs), and direct Illumina pileup germline
     het-SNP BAF on chr6p vs chr6q.
  3. ENA CCLE RNA-seq (SRR8615617, full 15.1 GB paired-end FASTQs):
     T1K RNA (--preset hla) allele-specific HLA Class I/II abundance +
     kallisto full-transcriptome TPM quantification for HLA/APM/housekeeping.
"""

from __future__ import annotations

import gzip
import json
import os
import shutil
import statistics
import subprocess
import time
import traceback
from collections import defaultdict
from pathlib import Path

from runplz import App, ColabConfig, Image

app = App(
    "colo829-hla-loh",
    colab_config=ColabConfig(
        high_mem=True,
        fallback_to_standard_mem=True,
        max_runtime_seconds=5400,
    ),
)
app.repo_root = Path(__file__).resolve().parent

image = (
    Image.from_registry("ubuntu:22.04")
    .apt_install(
        "samtools",
        "bcftools",
        "tabix",
        "default-jre-headless",
        "git",
        "build-essential",
        "zlib1g-dev",
        "perl",
        "curl",
        "wget",
        "unzip",
    )
    .pip_install("pysam", "numpy", "pandas")
)

ONT_BASE = "https://ont-open-data.s3.amazonaws.com/colo829_2024.03/wf_somatic_variation/sup"
ENA_NORM_BAM = "http://ftp.sra.ebi.ac.uk/vol1/run/ERR275/ERR2752449/COLO829R_dedup.realigned.bam"
ENA_TUM_BAM = "http://ftp.sra.ebi.ac.uk/vol1/run/ERR275/ERR2752450/COLO829T_dedup.realigned.bam"
ENA_RNA_R1 = "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR861/007/SRR8615617/SRR8615617_1.fastq.gz"
ENA_RNA_R2 = "http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR861/007/SRR8615617/SRR8615617_2.fastq.gz"
SRA_RNA_S3 = "https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR8615617/SRR8615617"
SRATOOLKIT_URL = "https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/current/sratoolkit.current-ubuntu64.tar.gz"
IMGTHLA_DAT_ZIP = "http://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/hla.dat.zip"

LILAC_JAR_URL = "https://github.com/hartwigmedical/hmftools/releases/download/lilac-v2.0.1/lilac_v2.0.1.jar"
HMF_RES_URL = "https://storage.googleapis.com/hmf-public/HMFtools-Resources/pipeline/oncoanalyser/3.1.0/pipeline-resources.hmftools.3_1_0-4.tar.gz"
GRCH37_FA_URL = "https://storage.googleapis.com/hmf-public/HMFtools-Resources/ref_genome/37/Homo_sapiens.GRCh37.GATK.illumina.fasta"
GRCH37_FAI_URL = GRCH37_FA_URL + ".fai"
KALLISTO_URL = "https://github.com/pachterlab/kallisto/releases/download/v0.52.0/kallisto_linux-v0.52.0.tar.gz"
ENSEMBL_CDNA_URL = "https://ftp.ensembl.org/pub/release-112/fasta/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz"

APM_GENES = {
    "HLA-A", "HLA-B", "HLA-C", "HLA-E", "HLA-F", "HLA-G",
    "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "HLA-DRA", "HLA-DRB1",
    "B2M", "TAP1", "TAP2", "TAPBP", "NLRC5", "CIITA",
    "RFX5", "RFXANK", "RFXAP", "JAK1", "JAK2", "STAT1",
    "IFNGR1", "IFNGR2", "CALR", "PDIA3", "CANX",
    "ERAP1", "ERAP2", "PSMB8", "PSMB9", "PSMB10",
}
HOUSEKEEPING_AND_MELANOMA_GENES = {
    "GAPDH", "ACTB", "RPLP0", "MITF", "MLANA", "PMEL", "TYR", "BRAF", "CDKN2A", "PTEN",
}


def _run(cmd: list[str] | str, *, cwd: Path | None = None, check: bool = True) -> subprocess.CompletedProcess:
    print(f"[cmd] {cmd}", flush=True)
    res = subprocess.run(
        cmd,
        cwd=str(cwd) if cwd else None,
        shell=isinstance(cmd, str),
        text=True,
        capture_output=False,
    )
    if check and res.returncode != 0:
        raise RuntimeError(f"Command failed (rc={res.returncode}): {cmd}")
    return res


def _download(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    res = _run(["curl", "-4", "-fL", "--retry", "4", "--retry-delay", "3", "-o", str(dest), url], check=False)
    if res.returncode != 0 and url.startswith("http://"):
        alt = "https://" + url[len("http://"):]
        _run(["curl", "-4", "-fL", "--retry", "4", "--retry-delay", "3", "-o", str(dest), alt])
    elif res.returncode != 0:
        raise RuntimeError(f"Download failed (rc={res.returncode}): {url}")
    return dest


def _ensure_t1k(work: Path, ncpu: int) -> tuple[Path, Path]:
    t1k_dir = work / "T1K"
    if not (t1k_dir / "run-t1k").exists():
        _run(["git", "clone", "--depth", "1", "--branch", "v1.0.10", "https://github.com/mourisl/T1K.git", str(t1k_dir)])
        _run(["make", f"-j{ncpu}"], cwd=t1k_dir)
    hlaidx_dir = work / "hlaidx"
    if not (hlaidx_dir / "hlaidx_dna_seq.fa").exists():
        hlaidx_dir.mkdir(parents=True, exist_ok=True)
        dat_zip = _download(IMGTHLA_DAT_ZIP, work / "hla.dat.zip")
        _run(["unzip", "-o", str(dat_zip), "-d", str(work)])
        dat_file = work / "hla.dat"
        _run(["perl", str(t1k_dir / "t1k-build.pl"), "-o", str(hlaidx_dir), "--prefix", "hlaidx", "-d", str(dat_file)], cwd=work)
    return t1k_dir, hlaidx_dir


def _stage1_ont_cn_baf_somatic(work: Path, out: Path) -> dict:
    import pysam

    s1 = work / "stage1_ont"
    s1.mkdir(parents=True, exist_ok=True)
    result: dict = {}

    # 1a. Mosdepth depth ratios (tumor vs normal)
    norm_bed = _download(f"{ONT_BASE}/COLO829/qc/coverage/COLO829_normal.regions.bed.gz", s1 / "normal.regions.bed.gz")
    tum_bed = _download(f"{ONT_BASE}/COLO829/qc/coverage/COLO829_tumor.regions.bed.gz", s1 / "tumor.regions.bed.gz")

    def _read_bed(p: Path) -> dict[tuple[str, int, int], float]:
        d = {}
        with gzip.open(p, "rt") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 4:
                    d[(parts[0], int(parts[1]), int(parts[2]))] = float(parts[3])
        return d

    nb = _read_bed(norm_bed)
    tb = _read_bed(tum_bed)
    autosomes = {f"chr{i}" for i in range(1, 23)}
    norm_auto = [v for (c, _, _), v in nb.items() if c in autosomes and v > 0]
    tum_auto = [v for (c, _, _), v in tb.items() if c in autosomes and v > 0]
    med_norm = statistics.median(norm_auto)
    med_tum = statistics.median(tum_auto)

    def _region_depth(chrom: str, start: int, end: int) -> dict:
        n_vals, t_vals, ratios = [], [], []
        for (c, s, e), nv in nb.items():
            if c == chrom and e > start and s < end and nv > 5.0:
                tv = tb.get((c, s, e))
                if tv is not None:
                    n_vals.append(nv)
                    t_vals.append(tv)
                    ratios.append((tv / med_tum) / (nv / med_norm))
        return {
            "n_bins": len(ratios),
            "median_normal_depth": round(statistics.median(n_vals), 2) if n_vals else None,
            "median_tumor_depth": round(statistics.median(t_vals), 2) if t_vals else None,
            "median_norm_ratio": round(statistics.median(ratios), 4) if ratios else None,
            "mean_norm_ratio": round(statistics.mean(ratios), 4) if ratios else None,
        }

    depth_regions = {
        "genome_autosomes_baseline": {
            "median_normal_depth": round(med_norm, 2),
            "median_tumor_depth": round(med_tum, 2),
        },
        "chr6p_all (0-59Mb)": _region_depth("chr6", 0, 59_000_000),
        "chr6p_telomeric_of_t3_6 (0-26Mb)": _region_depth("chr6", 0, 26_000_000),
        "chr6p_centromeric_of_t3_6 (26.5-59Mb)": _region_depth("chr6", 26_500_000, 59_000_000),
        "chr6_MHC (28-34Mb)": _region_depth("chr6", 28_000_000, 34_000_000),
        "chr6_HLA_ClassI (29.8-31.5Mb)": _region_depth("chr6", 29_800_000, 31_500_000),
        "chr6q_all (61-171Mb)": _region_depth("chr6", 61_000_000, 171_000_000),
        "chr15_B2M_region (44-46Mb)": _region_depth("chr15", 44_000_000, 46_000_000),
    }
    # Add per-chromosome summary for ploidy context
    chr_ratios = {}
    for i in range(1, 23):
        c = f"chr{i}"
        chr_ratios[c] = _region_depth(c, 0, 300_000_000)["median_norm_ratio"]
    depth_regions["per_autosome_median_norm_ratio"] = chr_ratios
    result["mosdepth_copy_number"] = depth_regions
    print("[stage1] mosdepth ratios:", json.dumps(depth_regions, indent=2), flush=True)

    # 1b. Germline heterozygous SNP BAF in tumor vs normal (GRCh38)
    norm_vcf = _download(f"{ONT_BASE}/COLO829/snv/vcf/COLO829_normal_germline.vcf.gz", s1 / "normal_germline.vcf.gz")
    _download(f"{ONT_BASE}/COLO829/snv/vcf/COLO829_normal_germline.vcf.gz.tbi", s1 / "normal_germline.vcf.gz.tbi")
    tum_vcf = _download(f"{ONT_BASE}/COLO829/snv/vcf/COLO829_tumor_germline.vcf.gz", s1 / "tumor_germline.vcf.gz")
    _download(f"{ONT_BASE}/COLO829/snv/vcf/COLO829_tumor_germline.vcf.gz.tbi", s1 / "tumor_germline.vcf.gz.tbi")

    def _extract_vaf(sample) -> tuple[int | None, float | None]:
        dp = sample.get("DP")
        af = sample.get("AF")
        if af is not None:
            vaf = float(af[0]) if isinstance(af, (tuple, list)) else float(af)
            return (int(dp) if dp is not None else None), vaf
        ad = sample.get("AD")
        if ad is not None and len(ad) >= 2:
            tot = int(ad[0]) + int(ad[1])
            if tot > 0:
                return tot, float(ad[1]) / tot
        return (int(dp) if dp is not None else None), None

    def _analyze_baf_region(chrom: str, start: int, end: int) -> dict:
        nv = pysam.VariantFile(str(norm_vcf))
        tv = pysam.VariantFile(str(tum_vcf))
        norm_hets: dict[tuple[int, str, str], float] = {}
        for rec in nv.fetch(chrom, start, end):
            if len(rec.ref) != 1 or not rec.alts or len(rec.alts[0]) != 1:
                continue
            if rec.filter.keys() and "PASS" not in rec.filter.keys():
                continue
            s = rec.samples[0]
            gt = s.get("GT")
            if gt not in ((0, 1), (1, 0)):
                continue
            dp, vaf = _extract_vaf(s)
            if dp is None or dp < 15 or vaf is None or not (0.30 <= vaf <= 0.70):
                continue
            norm_hets[(rec.pos, rec.ref, rec.alts[0])] = vaf

        tum_vafs: dict[tuple[int, str, str], tuple[int, float, tuple]] = {}
        for rec in tv.fetch(chrom, start, end):
            if len(rec.ref) != 1 or not rec.alts or len(rec.alts[0]) != 1:
                continue
            key = (rec.pos, rec.ref, rec.alts[0])
            if key not in norm_hets:
                continue
            s = rec.samples[0]
            dp, vaf = _extract_vaf(s)
            if dp is not None and dp >= 10 and vaf is not None:
                tum_vafs[key] = (dp, vaf, s.get("GT"))

        n_norm = len(norm_hets)
        n_matched = len(tum_vafs)
        n_missing = n_norm - n_matched
        # Treat missing normal het SNPs in well-covered regions as VAF=0.0 (lost ALT)
        present_vafs = [v for _, v, _ in tum_vafs.values()]
        present_minor = [min(v, 1.0 - v) for v in present_vafs]
        all_minor_incl_missing = present_minor + [0.0] * n_missing
        hom_alt_in_tumor = sum(1 for _, v, _ in tum_vafs.values() if v >= 0.85)
        balanced_in_tumor = sum(1 for _, v, _ in tum_vafs.values() if 0.35 <= v <= 0.65)
        imbalanced_2_1 = sum(1 for _, v, _ in tum_vafs.values() if (0.20 <= v < 0.35) or (0.65 < v <= 0.80))
        near_loh_present = sum(1 for _, v, _ in tum_vafs.values() if v <= 0.15 or v >= 0.85)

        return {
            "n_normal_het_snps": n_norm,
            "n_present_in_tumor_vcf": n_matched,
            "n_absent_from_tumor_vcf": n_missing,
            "frac_absent_from_tumor_vcf": round(n_missing / n_norm, 4) if n_norm else None,
            "frac_present_hom_alt_ge_0.85": round(hom_alt_in_tumor / n_matched, 4) if n_matched else None,
            "frac_present_near_loh_le_0.15_or_ge_0.85": round(near_loh_present / n_matched, 4) if n_matched else None,
            "frac_present_imbalanced_2_to_1": round(imbalanced_2_1 / n_matched, 4) if n_matched else None,
            "frac_present_balanced_0.35_to_0.65": round(balanced_in_tumor / n_matched, 4) if n_matched else None,
            "median_tumor_vaf_present": round(statistics.median(present_vafs), 4) if present_vafs else None,
            "median_minor_baf_present": round(statistics.median(present_minor), 4) if present_minor else None,
            "median_minor_baf_incl_absent_as_0": round(statistics.median(all_minor_incl_missing), 4) if all_minor_incl_missing else None,
        }

    baf_regions = {
        "chr6p_all (0-59Mb)": _analyze_baf_region("chr6", 1, 59_000_000),
        "chr6p_telomeric (0-26Mb)": _analyze_baf_region("chr6", 1, 26_000_000),
        "chr6p_centromeric (26.5-59Mb)": _analyze_baf_region("chr6", 26_500_000, 59_000_000),
        "chr6_MHC (28-34Mb)": _analyze_baf_region("chr6", 28_000_000, 34_000_000),
        "chr6_HLA_ClassI (29.8-31.5Mb)": _analyze_baf_region("chr6", 29_800_000, 31_500_000),
        "chr6q_all (61-171Mb)": _analyze_baf_region("chr6", 61_000_000, 170_800_000),
        "chr15_B2M (44-46Mb)": _analyze_baf_region("chr15", 44_000_000, 46_000_000),
        # Negative / positive controls on other chromosomes
        "chr1_control (10-30Mb)": _analyze_baf_region("chr1", 10_000_000, 30_000_000),
        "chr9p_CDKN2A (15-30Mb)": _analyze_baf_region("chr9", 15_000_000, 30_000_000),
        "chr10_control (10-30Mb)": _analyze_baf_region("chr10", 10_000_000, 30_000_000),
    }
    result["ont_germline_baf_loh"] = baf_regions
    print("[stage1] ONT BAF/LOH:", json.dumps(baf_regions, indent=2), flush=True)

    # 1c. Somatic SNV/indel/SV hits in HLA and APM genes
    snpeff_txt = _download(f"{ONT_BASE}/COLO829/snv/annot/COLO829.wf-somatic-snv-snpEff-genes.txt", s1 / "snpeff_genes.txt")
    sv_snpeff = _download(f"{ONT_BASE}/COLO829/sv/annot/COLO829.wf-somatic-sv-snpEff-genes.txt", s1 / "sv_snpeff_genes.txt")
    som_snv_vcf = _download(f"{ONT_BASE}/COLO829.wf-somatic-snv.vcf.gz", s1 / "somatic_snv.vcf.gz")
    _download(f"{ONT_BASE}/COLO829.wf-somatic-snv.vcf.gz.tbi", s1 / "somatic_snv.vcf.gz.tbi")
    som_sv_vcf = _download(f"{ONT_BASE}/COLO829.wf-somatic-sv.vcf.gz", s1 / "somatic_sv.vcf.gz")
    _download(f"{ONT_BASE}/COLO829.wf-somatic-sv.vcf.gz.tbi", s1 / "somatic_sv.vcf.gz.tbi")

    def _scan_snpeff_genes(path: Path) -> list[str]:
        hits = []
        with open(path) as fh:
            header = ""
            for line in fh:
                if line.startswith("#GeneName"):
                    header = line.strip()
                    continue
                if line.startswith("#"):
                    continue
                gene = line.split("\t", 1)[0]
                if gene in APM_GENES:
                    hits.append(line.strip())
        return ([header] + hits) if hits else []

    snv_mhc_hits = []
    with pysam.VariantFile(str(som_snv_vcf)) as vf:
        for label, chrom, s, e in [
            ("MHC_chr6", "chr6", 29_500_000, 33_500_000),
            ("B2M_chr15", "chr15", 44_700_000, 44_730_000),
        ]:
            for rec in vf.fetch(chrom, s, e):
                ann = str(rec.info.get("ANN", ""))
                if any(k in ann for k in ("HIGH", "MODERATE", "HLA-", "B2M", "TAP1", "TAP2", "PSMB")):
                    snv_mhc_hits.append(f"{label} {rec.chrom}:{rec.pos} {rec.ref}>{rec.alts} {ann[:220]}")

    sv_mhc_hits = []
    with pysam.VariantFile(str(som_sv_vcf)) as vf:
        for label, chrom, s, e in [
            ("chr6p_25_35Mb", "chr6", 25_000_000, 35_000_000),
            ("B2M_chr15", "chr15", 44_000_000, 45_500_000),
        ]:
            for rec in vf.fetch(chrom, s, e):
                sv_mhc_hits.append(f"{label} {rec.chrom}:{rec.pos} {rec.id} {rec.info.get('SVTYPE')} {rec.alts}")

    result["somatic_apm_hla_scan"] = {
        "snpeff_snv_apm_hits": _scan_snpeff_genes(snpeff_txt),
        "snpeff_sv_apm_hits": _scan_snpeff_genes(sv_snpeff),
        "mhc_b2m_somatic_snv_moderate_high": snv_mhc_hits[:50],
        "mhc_b2m_somatic_svs": sv_mhc_hits[:50],
    }
    print("[stage1] Somatic APM/HLA scan:", json.dumps(result["somatic_apm_hla_scan"], indent=2), flush=True)

    (out / "stage1_ont_summary.json").write_text(json.dumps(result, indent=2))
    return result


def _stage2_illumina_lilac_t1k(work: Path, out: Path, ncpu: int) -> dict:
    import pysam

    s2 = work / "stage2_illumina"
    s2.mkdir(parents=True, exist_ok=True)
    result: dict = {}

    # Download .bai indices locally first for fast HTTP range slicing
    norm_bai = _download(ENA_NORM_BAM + ".bai", s2 / "COLO829R.bam.bai")
    tum_bai = _download(ENA_TUM_BAM + ".bai", s2 / "COLO829T.bam.bai")

    def _slice_bam(bam_url: str, bai_path: Path, regions: list[str], out_bam: Path) -> Path:
        if out_bam.exists() and out_bam.stat().st_size > 1000:
            return out_bam
        cmd = ["samtools", "view", "-@", str(ncpu), "-b", "-o", str(out_bam), "-X", bam_url, str(bai_path), *regions]
        res = _run(cmd, check=False)
        if res.returncode != 0:
            # Fallback without -X
            _run(["samtools", "view", "-@", str(ncpu), "-b", "-o", str(out_bam), bam_url, *regions])
        _run(["samtools", "index", "-@", str(ncpu), str(out_bam)])
        return out_bam

    # Generous GRCh37 slices: full MHC (6:28-34Mb) + 6p/6q depth/BAF controls + B2M (15:44.95-45.05Mb)
    regions = [
        "6:20000000-21000000",
        "6:28000000-34000000",
        "6:45000000-46000000",
        "6:100000000-101000000",
        "15:44950000-45050000",
    ]
    norm_slice = _slice_bam(ENA_NORM_BAM, norm_bai, regions, s2 / "COLO829R.slice.bam")
    tum_slice = _slice_bam(ENA_TUM_BAM, tum_bai, regions, s2 / "COLO829T.slice.bam")

    # Direct Illumina read-depth ratio across sliced regions
    def _mean_cov(bam_path: Path, region: str) -> float:
        p = subprocess.run(["samtools", "depth", "-r", region, str(bam_path)], capture_output=True, text=True, check=True)
        vals = [int(line.split("\t")[2]) for line in p.stdout.splitlines() if line]
        return round(statistics.mean(vals), 2) if vals else 0.0

    cov_windows = {
        "6p_20_21Mb": "6:20000000-21000000",
        "6p_HLA_A": "6:29909000-29914000",
        "6p_HLA_C": "6:31236000-31240500",
        "6p_HLA_B": "6:31321000-31325500",
        "6p_MHC_28_34Mb": "6:28000000-34000000",
        "6p_45_46Mb": "6:45000000-46000000",
        "6q_100_101Mb": "6:100000000-101000000",
        "15q_B2M": "15:45003000-45011000",
    }
    illumina_depth = {}
    for name, reg in cov_windows.items():
        nd = _mean_cov(norm_slice, reg)
        td = _mean_cov(tum_slice, reg)
        illumina_depth[name] = {
            "normal_mean_depth": nd,
            "tumor_mean_depth": td,
            "raw_tumor_to_normal": round(td / nd, 4) if nd > 0 else None,
        }
    result["illumina_slice_depth"] = illumina_depth
    print("[stage2] Illumina depth:", json.dumps(illumina_depth, indent=2), flush=True)

    # Download GRCh37 FASTA + FAI (needed by LILAC AND bcftools mpileup)
    ref_fa = _download(GRCH37_FA_URL, s2 / "Homo_sapiens.GRCh37.GATK.illumina.fasta")
    _download(GRCH37_FAI_URL, s2 / "Homo_sapiens.GRCh37.GATK.illumina.fasta.fai")

    # Direct Illumina germline het-SNP BAF (zero VCF-absence bias via joint mpileup!)
    joint_vcf = s2 / "illumina_joint_slices.vcf.gz"
    _run(
        f"bcftools mpileup -f {ref_fa} -q 20 -Q 20 -a FORMAT/AD,FORMAT/DP -Ou "
        f"{norm_slice} {tum_slice} | bcftools call -mv -Oz -o {joint_vcf} && tabix -p vcf {joint_vcf}"
    )

    def _illumina_baf(chrom: str, start: int, end: int) -> dict:
        vf = pysam.VariantFile(str(joint_vcf))
        tum_vafs = []
        minor_bafs = []
        for rec in vf.fetch(chrom, start, end):
            if len(rec.ref) != 1 or not rec.alts or len(rec.alts[0]) != 1:
                continue
            sn, st = rec.samples[0], rec.samples[1]
            if sn.get("GT") not in ((0, 1), (1, 0)):
                continue
            nad, tad = sn.get("AD"), st.get("AD")
            if not nad or not tad or len(nad) < 2 or len(tad) < 2:
                continue
            ndp = int(nad[0]) + int(nad[1])
            tdp = int(tad[0]) + int(tad[1])
            if ndp < 15 or tdp < 20:
                continue
            nvaf = nad[1] / ndp
            if not (0.30 <= nvaf <= 0.70):
                continue
            tvaf = tad[1] / tdp
            tum_vafs.append(tvaf)
            minor_bafs.append(min(tvaf, 1.0 - tvaf))
        n = len(minor_bafs)
        return {
            "n_het_snps": n,
            "median_minor_baf": round(statistics.median(minor_bafs), 4) if n else None,
            "frac_loh_minor_lt_0.10": round(sum(1 for m in minor_bafs if m < 0.10) / n, 4) if n else None,
            "frac_imbalanced_0.20_to_0.38": round(sum(1 for m in minor_bafs if 0.20 <= m <= 0.38) / n, 4) if n else None,
            "frac_balanced_gt_0.38": round(sum(1 for m in minor_bafs if m > 0.38) / n, 4) if n else None,
            "quantiles_minor_baf": (
                [round(q, 4) for q in statistics.quantiles(minor_bafs, n=10)] if n >= 10 else None
            ),
        }

    ill_baf = {
        "6p_20_21Mb": _illumina_baf("6", 20_000_000, 21_000_000),
        "6p_MHC_28_34Mb": _illumina_baf("6", 28_000_000, 34_000_000),
        "6p_HLA_ClassI_29.8_31.5Mb": _illumina_baf("6", 29_800_000, 31_500_000),
        "6p_45_46Mb": _illumina_baf("6", 45_000_000, 46_000_000),
        "6q_100_101Mb": _illumina_baf("6", 100_000_000, 101_000_000),
        "15q_B2M": _illumina_baf("15", 44_950_000, 45_050_000),
    }
    result["illumina_direct_germline_baf"] = ill_baf
    print("[stage2] Illumina direct BAF:", json.dumps(ill_baf, indent=2), flush=True)

    # 2b. Hartwig LILAC v2.0.1
    try:
        lilac_jar = _download(LILAC_JAR_URL, s2 / "lilac_v2.0.1.jar")
        hmf_res_dir = s2 / "hmf_lilac_res"
        hmf_res_dir.mkdir(exist_ok=True)
        # Stream-extract lilac resources from GCS tarball (fast inside GCP!)
        _run(
            f"curl -fLs {HMF_RES_URL} | tar -xz --wildcards -C {hmf_res_dir} '*lilac*'"
        )
        # Flatten into one directory containing the expected CSVs
        flat_res = s2 / "lilac_resource_dir"
        flat_res.mkdir(exist_ok=True)
        extracted = sorted(hmf_res_dir.rglob("*"))
        print("[stage2] Extracted HMF lilac files:", [str(p) for p in extracted if p.is_file()], flush=True)
        csvs = [p for p in extracted if p.is_file() and p.suffix == ".csv"]
        for p in csvs:
            if "38" in p.parts and any("37" in q.parts and q.name == p.name for q in csvs):
                continue
            shutil.copy2(p, flat_res / p.name)
        print("[stage2] LILAC resources:", sorted(p.name for p in flat_res.iterdir()), flush=True)

        lilac_raw = s2 / "lilac_raw"
        lilac_raw.mkdir(parents=True, exist_ok=True)
        _run([
            "java", "-Xmx6G", "-jar", str(lilac_jar),
            "-sample", "COLO829T",
            "-ref_genome", str(ref_fa),
            "-ref_genome_version", "V37",
            "-resource_dir", str(flat_res),
            "-reference_bam", str(norm_slice),
            "-tumor_bam", str(tum_slice),
            "-output_dir", str(lilac_raw),
            "-write_types", "SUMMARY",
            "-threads", str(ncpu),
        ])
        lilac_out = out / "lilac_paired"
        lilac_out.mkdir(parents=True, exist_ok=True)
        lilac_files = {}
        for f in sorted(lilac_raw.glob("*.tsv")):
            shutil.copy2(f, lilac_out / f.name)
            if f.stat().st_size < 200_000:
                lilac_files[f.name] = f.read_text()
        result["lilac_paired"] = lilac_files
        print("[stage2] LILAC paired summary:\n", lilac_files.get("COLO829T.lilac.tsv", ""), flush=True)
        print("[stage2] LILAC paired QC:\n", lilac_files.get("COLO829T.lilac.qc.tsv", ""), flush=True)
    except Exception as exc:
        result["lilac_error"] = f"{exc}\n{traceback.format_exc()}"
        print("[stage2] LILAC failed:", result["lilac_error"], flush=True)

    # 2c. Build T1K v1.0.10 + IPD-IMGT/HLA DNA & RNA indices, run T1K on sliced Illumina DNA
    t1k_dir, hlaidx_dir = _ensure_t1k(work, ncpu)

    t1k_out = out / "t1k_dna"
    t1k_out.mkdir(parents=True, exist_ok=True)
    for label, bam_path in [("COLO829R_normal_dna", norm_slice), ("COLO829T_tumor_dna", tum_slice)]:
        r1 = s2 / f"{label}_1.fq.gz"
        r2 = s2 / f"{label}_2.fq.gz"
        # Extract MHC reads as name-sorted paired FASTQs
        mhc_nsort = s2 / f"{label}.mhc.nsort.bam"
        _run(f"samtools view -@{ncpu} -b {bam_path} 6:28000000-34000000 | samtools sort -n -@{ncpu} -o {mhc_nsort} -")
        _run(f"samtools fastq -@{ncpu} -1 {r1} -2 {r2} -0 /dev/null -s /dev/null -n {mhc_nsort}")
        _run([
            str(t1k_dir / "run-t1k"),
            "-1", str(r1),
            "-2", str(r2),
            "--preset", "hla-wgs",
            "-f", str(hlaidx_dir / "hlaidx_dna_seq.fa"),
            "-t", str(ncpu),
            "-o", label,
            "--od", str(t1k_out),
        ])
        gt_file = t1k_out / f"{label}_genotype.tsv"
        if gt_file.exists():
            result[f"t1k_{label}_genotype"] = gt_file.read_text()
            print(f"[stage2] T1K {label}:\n{gt_file.read_text()}", flush=True)

    (out / "stage2_illumina_summary.json").write_text(json.dumps(result, indent=2))
    return result


def _stage3_rna_t1k_kallisto(work: Path, out: Path, ncpu: int) -> dict:
    s3 = work / "stage3_rna"
    s3.mkdir(parents=True, exist_ok=True)
    result: dict = {}

    # Download full CCLE SRR8615617 from AWS Open Data S3 (fast!) and extract paired FASTQs
    sra_file = _download(SRA_RNA_S3, s3 / "SRR8615617.sra")
    print(f"[stage3] Downloaded SRA from AWS S3: {sra_file.stat().st_size/1e9:.2f} GB", flush=True)
    sratk_tar = _download(SRATOOLKIT_URL, s3 / "sratoolkit.tar.gz")
    _run(["tar", "-xzf", str(sratk_tar), "-C", str(s3)])
    fasterq = next(s3.rglob("bin/fasterq-dump"))
    tmp_fq = s3 / "tmp_fq"
    tmp_fq.mkdir(exist_ok=True)
    _run([
        str(fasterq),
        "--split-files",
        "-e", str(ncpu),
        "-O", str(s3),
        "-t", str(tmp_fq),
        str(sra_file),
    ])
    # Remove .sra and temp dir to free disk space
    sra_file.unlink(missing_ok=True)
    shutil.rmtree(tmp_fq, ignore_errors=True)
    r1 = s3 / "SRR8615617.sra_1.fastq"
    r2 = s3 / "SRR8615617.sra_2.fastq"
    if not r1.exists():
        r1 = s3 / "SRR8615617_1.fastq"
        r2 = s3 / "SRR8615617_2.fastq"
    print(f"[stage3] Extracted FASTQs: {r1.name} ({r1.stat().st_size/1e9:.2f} GB), {r2.name} ({r2.stat().st_size/1e9:.2f} GB)", flush=True)

    # 3a. T1K RNA allele-specific HLA expression
    t1k_dir, hlaidx_dir = _ensure_t1k(work, ncpu)
    t1k_rna_out = out / "t1k_rna"
    t1k_rna_out.mkdir(parents=True, exist_ok=True)
    _run([
        str(t1k_dir / "run-t1k"),
        "-1", str(r1),
        "-2", str(r2),
        "--preset", "hla",
        "-f", str(hlaidx_dir / "hlaidx_rna_seq.fa"),
        "-t", str(ncpu),
        "-o", "COLO829_SRR8615617_rna",
        "--od", str(t1k_rna_out),
    ])
    gt_file = t1k_rna_out / "COLO829_SRR8615617_rna_genotype.tsv"
    if gt_file.exists():
        result["t1k_rna_genotype"] = gt_file.read_text()
        print(f"[stage3] T1K RNA genotype & abundances:\n{gt_file.read_text()}", flush=True)

    # 3b. Kallisto full-transcriptome TPM for HLA / APM / housekeeping / melanoma markers
    try:
        kal_tar = _download(KALLISTO_URL, s3 / "kallisto.tar.gz")
        _run(["tar", "-xzf", str(kal_tar), "-C", str(s3)])
        kal_bin = next(p for p in s3.rglob("kallisto") if p.is_file())
        cdna_fa = _download(ENSEMBL_CDNA_URL, s3 / "Homo_sapiens.GRCh38.cdna.all.fa.gz")

        # Map Ensembl transcript ID -> gene symbol from FASTA headers
        tx_to_gene: dict[str, str] = {}
        with gzip.open(cdna_fa, "rt") as fh:
            for line in fh:
                if line.startswith(">"):
                    parts = line[1:].strip().split()
                    tx_id = parts[0]
                    gene = ""
                    for tok in parts[1:]:
                        if tok.startswith("gene_symbol:"):
                            gene = tok.split(":", 1)[1]
                            break
                    if gene:
                        tx_to_gene[tx_id] = gene

        kal_idx = s3 / "grch38_cdna.idx"
        _run([str(kal_bin), "index", "-i", str(kal_idx), str(cdna_fa)])
        kal_out = out / "kallisto_rna"
        kal_out.mkdir(parents=True, exist_ok=True)
        _run([str(kal_bin), "quant", "-i", str(kal_idx), "-o", str(kal_out), "-t", str(ncpu), str(r1), str(r2)])

        gene_tpm: dict[str, float] = defaultdict(float)
        gene_counts: dict[str, float] = defaultdict(float)
        with open(kal_out / "abundance.tsv") as fh:
            next(fh)
            for line in fh:
                tx_id, _len, _eff, est_counts, tpm = line.rstrip("\n").split("\t")
                g = tx_to_gene.get(tx_id)
                if g:
                    gene_tpm[g] += float(tpm)
                    gene_counts[g] += float(est_counts)

        target_genes = sorted(APM_GENES | HOUSEKEEPING_AND_MELANOMA_GENES)
        tpm_table = {
            g: {
                "tpm": round(gene_tpm.get(g, 0.0), 2),
                "est_counts": round(gene_counts.get(g, 0.0), 1),
            }
            for g in target_genes
        }
        result["kallisto_gene_tpm"] = tpm_table
        print("[stage3] Kallisto HLA/APM/marker TPMs:", json.dumps(tpm_table, indent=2), flush=True)
    except Exception as exc:
        result["kallisto_error"] = f"{exc}\n{traceback.format_exc()}"
        print("[stage3] Kallisto failed:", result["kallisto_error"], flush=True)

    (out / "stage3_rna_summary.json").write_text(json.dumps(result, indent=2))
    return result


@app.function(image=image, gpu=None, timeout=5400)
def run_colo829_analysis() -> dict:
    t0 = time.time()
    out = Path(os.environ.get("RUNPLZ_OUT", "/content/out"))
    out.mkdir(parents=True, exist_ok=True)
    work = Path("/content/work_colo829")
    work.mkdir(parents=True, exist_ok=True)
    ncpu = max(1, os.cpu_count() or 2)

    print(f"[env] ncpu={ncpu}, out={out}", flush=True)
    _run("df -h /content && free -h")

    summary: dict = {"ncpu": ncpu, "stages": {}}

    for name, fn in [
        ("stage1_ont", lambda: _stage1_ont_cn_baf_somatic(work, out)),
        ("stage2_illumina", lambda: _stage2_illumina_lilac_t1k(work, out, ncpu)),
        ("stage3_rna", lambda: _stage3_rna_t1k_kallisto(work, out, ncpu)),
    ]:
        ts = time.time()
        print(f"\n========== START {name} ==========", flush=True)
        try:
            summary["stages"][name] = fn()
            summary["stages"][name]["elapsed_s"] = round(time.time() - ts, 1)
        except Exception as exc:
            summary["stages"][name] = {
                "error": str(exc),
                "traceback": traceback.format_exc(),
                "elapsed_s": round(time.time() - ts, 1),
            }
            print(f"[error] {name} failed: {exc}", flush=True)
        (out / "summary.json").write_text(json.dumps(summary, indent=2))
        _run("df -h /content", check=False)

    summary["total_elapsed_s"] = round(time.time() - t0, 1)
    (out / "summary.json").write_text(json.dumps(summary, indent=2))
    print(f"\n[done] Total elapsed: {summary['total_elapsed_s']} s", flush=True)
    return summary


@app.local_entrypoint()
def main():
    res = run_colo829_analysis.remote()
    stages = list(res.get("stages", {}).keys()) if isinstance(res, dict) else []
    print("Remote COLO829 analysis finished. Stages:", stages)
