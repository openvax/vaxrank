"""Fast (~10 min) Colab CPU RNA analysis for COLO829 (CCLE SRR8615617):
  1. T1K RNA allele-specific abundance on 142,454 pre-extracted HLA RNA pairs
     restricted to COLO829's WGS-verified germline HLA alleles (~10 seconds!).
  2. Full SRR8615617 SRA from AWS S3 Open Data -> fasterq-dump -> kallisto
     full-transcriptome TPMs (HLA-A/B/C, B2M, TAP1/2, NLRC5, RFXAP, CIITA,
     JAK1/2, IFNGR1/2, melanoma & housekeeping markers) + personalized
     allele-specific kallisto quant on COLO829's exact germline HLA cDNAs.
"""

from __future__ import annotations

import gzip
import json
import os
import shutil
import subprocess
import time
import traceback
from collections import defaultdict
from pathlib import Path

from runplz import App, ColabConfig, Image

app = App(
    "colo829-rna-hla-fast",
    colab_config=ColabConfig(
        high_mem=True,
        fallback_to_standard_mem=True,
        max_runtime_seconds=2400,
    ),
)
app.repo_root = Path(__file__).resolve().parent

image = (
    Image.from_registry("ubuntu:22.04")
    .apt_install("git", "build-essential", "zlib1g-dev", "perl", "curl", "unzip")
)

SRA_RNA_S3 = "https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR8615617/SRR8615617"
SRATOOLKIT_URL = "https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/current/sratoolkit.current-ubuntu64.tar.gz"
IMGTHLA_DAT_ZIP = "http://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/hla.dat.zip"
KALLISTO_URL = "https://github.com/pachterlab/kallisto/releases/download/v0.52.0/kallisto_linux-v0.52.0.tar.gz"
ENSEMBL_CDNA_URL = "https://ftp.ensembl.org/pub/release-112/fasta/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz"

# COLO829 germline alleles verified by both Hartwig LILAC v2.0.1 and T1K DNA
COLO829_ALLELE_PREFIXES = (
    "HLA-A*01:01",
    "HLA-B*08:01",
    "HLA-B*40:02",
    "HLA-C*03:04",
    "HLA-C*07:01",
    "HLA-C*07:06",
    "HLA-E*01:01",
    "HLA-F*01:01",
    "HLA-G*01:01",
    "HLA-DRA*01:01",
    "HLA-DRA*01:02",
    "HLA-DRB1*03:01",
    "HLA-DRB1*11:01",
    "HLA-DQA1*05:01",
    "HLA-DQA1*05:05",
    "HLA-DQB1*02:01",
    "HLA-DQB1*03:01",
    "HLA-DPA1*01:03",
    "HLA-DPA1*02:01",
    "HLA-DPB1*01:01",
    "HLA-DPB1*02:01",
    "TAP1*01:01",
    "TAP2*01:01",
)

TARGET_GENES = sorted({
    "HLA-A", "HLA-B", "HLA-C", "HLA-E", "HLA-F", "HLA-G",
    "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "HLA-DRA", "HLA-DRB1",
    "B2M", "TAP1", "TAP2", "TAPBP", "NLRC5", "CIITA",
    "RFX5", "RFXANK", "RFXAP", "JAK1", "JAK2", "STAT1",
    "IFNGR1", "IFNGR2", "CALR", "PDIA3", "CANX",
    "ERAP1", "ERAP2", "PSMB8", "PSMB9", "PSMB10",
    "GAPDH", "ACTB", "RPLP0", "MITF", "MLANA", "PMEL", "TYR", "BRAF", "CDKN2A", "PTEN",
})


def _run(cmd: list[str] | str, *, cwd: Path | None = None) -> None:
    print(f"[cmd] {cmd}", flush=True)
    res = subprocess.run(cmd, cwd=str(cwd) if cwd else None, shell=isinstance(cmd, str))
    if res.returncode != 0:
        raise RuntimeError(f"Command failed (rc={res.returncode}): {cmd}")


def _download(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    _run(["curl", "-4", "-fL", "--retry", "4", "--retry-delay", "3", "-o", str(dest), url])
    return dest


def _filter_hla_fasta(src_fa: Path, dst_fa: Path) -> int:
    """Keep the canonical representative sequence for each COLO829 allele prefix."""
    kept = {}
    cur_hdr = None
    cur_seq: list[str] = []

    def _flush():
        if not cur_hdr:
            return
        name = cur_hdr[1:].split()[0]
        for pref in COLO829_ALLELE_PREFIXES:
            if name == pref or name.startswith(pref + ":"):
                # Prefer :01:01 / shortest canonical allele per prefix
                if pref not in kept or len(name) < len(kept[pref][0]):
                    kept[pref] = (name, cur_hdr, "".join(cur_seq))
                break

    with open(src_fa) as fh:
        for line in fh:
            if line.startswith(">"):
                _flush()
                cur_hdr = line.strip()
                cur_seq = []
            else:
                cur_seq.append(line.strip())
    _flush()

    with open(dst_fa, "w") as oh:
        for pref in COLO829_ALLELE_PREFIXES:
            if pref in kept:
                _, hdr, seq = kept[pref]
                oh.write(f"{hdr}\n{seq}\n")
    return len(kept)


@app.function(image=image, gpu=None, timeout=2400)
def run_rna_only() -> dict:
    t0 = time.time()
    out = Path(os.environ.get("RUNPLZ_OUT", "/content/out"))
    out.mkdir(parents=True, exist_ok=True)
    ws = Path("/content/workspace")
    work = Path("/content/work_rna")
    work.mkdir(parents=True, exist_ok=True)
    ncpu = max(1, os.cpu_count() or 2)
    result: dict = {"ncpu": ncpu}

    # 1. Fast T1K RNA allele-specific abundance on COLO829 germline alleles (<30s)
    personal_hla_fa = work / "colo829_hla_rna.fa"
    try:
        t1k_dir = work / "T1K"
        _run(["git", "clone", "--depth", "1", "--branch", "v1.0.10", "https://github.com/mourisl/T1K.git", str(t1k_dir)])
        _run(["make", f"-j{ncpu}"], cwd=t1k_dir)
        dat_zip = _download(IMGTHLA_DAT_ZIP, work / "hla.dat.zip")
        _run(["unzip", "-o", str(dat_zip), "-d", str(work)])
        hlaidx = work / "hlaidx"
        hlaidx.mkdir(exist_ok=True)
        _run(["perl", str(t1k_dir / "t1k-build.pl"), "-o", str(hlaidx), "--prefix", "hlaidx", "-d", str(work / "hla.dat")], cwd=work)
        n_kept = _filter_hla_fasta(hlaidx / "hlaidx_rna_seq.fa", personal_hla_fa)
        print(f"[stage1] Filtered personal HLA RNA FASTA: {n_kept} alleles", flush=True)

        t1k_out = out / "t1k_rna"
        t1k_out.mkdir(exist_ok=True)
        _run([
            str(t1k_dir / "run-t1k"),
            "-1", str(ws / "rna_cand_1.fq.gz"),
            "-2", str(ws / "rna_cand_2.fq.gz"),
            "--preset", "hla",
            "--noExtraction",
            "-f", str(personal_hla_fa),
            "-t", str(ncpu),
            "-o", "COLO829_SRR8615617_rna",
            "--od", str(t1k_out),
        ])
        gt = (t1k_out / "COLO829_SRR8615617_rna_genotype.tsv").read_text()
        result["t1k_rna_genotype"] = gt
        print(f"\n[T1K RNA genotype (COLO829 germline alleles)]\n{gt}", flush=True)
    except Exception as exc:
        result["t1k_rna_error"] = f"{exc}\n{traceback.format_exc()}"
        print("[error] T1K RNA:", result["t1k_rna_error"], flush=True)
    (out / "rna_summary.json").write_text(json.dumps(result, indent=2))

    # 2. Full SRR8615617 kallisto transcriptome TPM + allele-specific HLA kallisto
    try:
        kal_tar = _download(KALLISTO_URL, work / "kallisto.tar.gz")
        _run(["tar", "-xzf", str(kal_tar), "-C", str(work)])
        kal_bin = next(p for p in work.rglob("kallisto") if p.is_file())
        cdna_fa = _download(ENSEMBL_CDNA_URL, work / "Homo_sapiens.GRCh38.cdna.all.fa.gz")

        tx_to_gene: dict[str, str] = {}
        with gzip.open(cdna_fa, "rt") as fh:
            for line in fh:
                if line.startswith(">"):
                    parts = line[1:].strip().split()
                    tx_id = parts[0]
                    for tok in parts[1:]:
                        if tok.startswith("gene_symbol:"):
                            tx_to_gene[tx_id] = tok.split(":", 1)[1]
                            break

        kal_idx = work / "grch38_cdna.idx"
        _run([str(kal_bin), "index", "-i", str(kal_idx), str(cdna_fa)])

        # Also run allele-specific kallisto on the 142,454 HLA candidate pairs!
        if personal_hla_fa.exists():
            hla_idx = work / "colo829_hla.idx"
            _run([str(kal_bin), "index", "-i", str(hla_idx), str(personal_hla_fa)])
            hla_kal_out = out / "kallisto_hla_alleles"
            hla_kal_out.mkdir(exist_ok=True)
            _run([
                str(kal_bin), "quant",
                "-i", str(hla_idx),
                "-o", str(hla_kal_out),
                "-t", str(ncpu),
                str(ws / "rna_cand_1.fq.gz"),
                str(ws / "rna_cand_2.fq.gz"),
            ])
            result["kallisto_hla_allele_abundance"] = (hla_kal_out / "abundance.tsv").read_text()
            print("\n[kallisto allele-specific HLA RNA abundance]\n" + result["kallisto_hla_allele_abundance"], flush=True)

        sra_file = _download(SRA_RNA_S3, work / "SRR8615617.sra")
        sratk_tar = _download(SRATOOLKIT_URL, work / "sratoolkit.tar.gz")
        _run(["tar", "-xzf", str(sratk_tar), "-C", str(work)])
        fasterq = next(work.rglob("bin/fasterq-dump"))
        tmp_fq = work / "tmp_fq"
        tmp_fq.mkdir(exist_ok=True)
        _run([str(fasterq), "--split-files", "-e", str(ncpu), "-O", str(work), "-t", str(tmp_fq), str(sra_file)])
        sra_file.unlink(missing_ok=True)
        shutil.rmtree(tmp_fq, ignore_errors=True)

        r1 = work / "SRR8615617.sra_1.fastq"
        r2 = work / "SRR8615617.sra_2.fastq"
        if not r1.exists():
            r1 = work / "SRR8615617_1.fastq"
            r2 = work / "SRR8615617_2.fastq"

        kal_out = out / "kallisto_rna"
        kal_out.mkdir(exist_ok=True)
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

        tpm_table = {
            g: {"tpm": round(gene_tpm.get(g, 0.0), 2), "est_counts": round(gene_counts.get(g, 0.0), 1)}
            for g in TARGET_GENES
        }
        result["kallisto_gene_tpm"] = tpm_table
        print("[kallisto full-transcriptome TPMs]\n" + json.dumps(tpm_table, indent=2), flush=True)
    except Exception as exc:
        result["kallisto_error"] = f"{exc}\n{traceback.format_exc()}"
        print("[error] kallisto:", result["kallisto_error"], flush=True)

    result["elapsed_s"] = round(time.time() - t0, 1)
    (out / "rna_summary.json").write_text(json.dumps(result, indent=2))
    return result


@app.local_entrypoint()
def main():
    run_rna_only.remote()
