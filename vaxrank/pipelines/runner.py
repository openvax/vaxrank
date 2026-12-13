# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Modular CPU-only ``runplz`` and local script renderer/executor for ``vaxrank.pipelines``."""

from __future__ import annotations

from dataclasses import dataclass
import json
import logging
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
from typing import Any

from .assemble import AssembledVaxrankInputs, assemble_vaxrank_inputs
from .planner import PipelinePlan
from .registry import TOOL_RESOURCE_URLS, VALID_PIPELINE_BACKENDS

logger = logging.getLogger(__name__)


@dataclass(frozen=True)
class PipelineRunResult:
    """Result of generating (and optionally executing) a curated pipeline run."""

    plan: PipelinePlan
    output_dir: str
    script_path: str
    plan_path: str
    command: tuple[str, ...]
    executed: bool
    returncode: int | None = None
    assembled: AssembledVaxrankInputs | None = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "plan": self.plan.to_dict(),
            "output_dir": self.output_dir,
            "script_path": self.script_path,
            "plan_path": self.plan_path,
            "command": list(self.command),
            "executed": self.executed,
            "returncode": self.returncode,
            "assembled": self.assembled.to_dict() if self.assembled is not None else None,
        }


def build_pipeline_command(
    script_path: str | Path,
    *,
    output_dir: str | Path,
    backend: str = "colab",
    runplz_bin: str | None = None,
) -> tuple[str, ...]:
    """Return the argv tuple used to execute a rendered pipeline script."""
    script_str = str(Path(script_path))
    out_str = str(Path(output_dir))
    backend_norm = str(backend or "colab").strip().lower()
    if backend_norm not in VALID_PIPELINE_BACKENDS:
        raise ValueError(
            f"Unknown pipeline backend {backend!r}; choose from: {', '.join(VALID_PIPELINE_BACKENDS)}"
        )
    if backend_norm == "local":
        return (sys.executable, script_str, "--output-dir", out_str)
    exe = runplz_bin or os.environ.get("VAXRANK_RUNPLZ_BIN") or shutil.which("runplz") or "runplz"
    return (exe, "--outputs-dir", out_str, backend_norm, script_str)


def _required_image_packages(plan: PipelinePlan) -> tuple[list[str], list[str]]:
    """Return minimal ``(apt_packages, pip_packages)`` required by ``plan.stages``."""
    tools = set(plan.tool_names)
    apt: list[str] = ["curl", "unzip", "bzip2"]
    pip: list[str] = []

    if tools & {
        "bwa-mem2",
        "minimap2",
        "mutect2",
        "strelka2",
        "bcftools-germline",
        "manta",
        "delly",
        "sniffles2",
        "facets",
        "purple",
        "lilac",
        "t1k-dna",
        "mhc-baf",
        "lohhla",
        "star",
        "arriba",
        "arcashla",
    } or plan.inputs.rna_bam:
        apt.append("samtools")
    if tools & {"bcftools-germline", "mhc-baf", "delly", "strelka2", "manta", "mutect2"}:
        apt.extend(["bcftools", "tabix"])
    if "mhc-baf" in tools:
        pip.append("pysam")
    if tools & {"lilac", "purple", "mutect2"}:
        apt.append("default-jre-headless")
    if tools & {"t1k-dna", "t1k-rna"}:
        apt.extend(["git", "build-essential", "zlib1g-dev", "perl"])
    if tools & {"manta", "strelka2"}:
        apt.append("python2")
    if "sniffles2" in tools:
        pip.append("sniffles")
    if tools & {"arcashla", "lohhla"}:
        apt.extend(["git", "bedtools", "pigz"])
    if tools & {"facets", "lohhla"}:
        apt.append("r-base")
    if "star" in tools:
        apt.extend(["build-essential", "zlib1g-dev"])

    return list(dict.fromkeys(apt)), list(dict.fromkeys(pip))


def _stage_blocks_for_plan(tools: set[str]) -> str:
    """Assemble only the stage execution snippets needed for ``tools``."""
    blocks: list[str] = []

    if "bwa-mem2" in tools:
        blocks.append('''
    # --- Stage: bwa-mem2 short-read DNA alignment ---
    if "bwa-mem2" in stages:
        st_t0 = time.time()
        try:
            ref_fa = ensure_reference_fasta(genome_build, inputs.get("reference_fasta"), work_dir)
            bwa_tar = download_file(RESOURCE_URLS["bwa_mem2_tar"], work_dir / "bwa_mem2.tar.bz2")
            run_cmd(["tar", "-xjf", str(bwa_tar), "-C", str(work_dir)])
            bwa_bin = next(p for p in work_dir.rglob("bwa-mem2") if p.is_file())
            if not Path(str(ref_fa) + ".bwt.2bit.64").exists():
                run_cmd([str(bwa_bin), "index", str(ref_fa)])
            bam_dir = out_dir / "dna_bam"
            bam_dir.mkdir(exist_ok=True)
            produced_bams: list[str] = []
            for role, fq1_k, fq2_k in [
                ("normal", "normal_dna_fastq_1", "normal_dna_fastq_2"),
                ("tumor", "tumor_dna_fastq_1", "tumor_dna_fastq_2"),
            ]:
                fq1_raw = inputs.get(fq1_k)
                if not fq1_raw or (role == "normal" and norm_full_bam) or (role == "tumor" and tum_full_bam):
                    continue
                fq1 = fetch_local(fq1_raw, work_dir)
                fq2_raw = inputs.get(fq2_k)
                fq2 = fetch_local(fq2_raw, work_dir) if fq2_raw else None
                rg = f"@RG\\\\tID:{sample}_{role}\\\\tSM:{sample}_{role}\\\\tPL:ILLUMINA"
                out_bam = bam_dir / f"{sample}_{role}.sorted.markdup.bam"
                fq_args = f"{fq1} {fq2}" if fq2 else str(fq1)
                run_cmd(
                    f"{bwa_bin} mem -t {ncpu} -R '{rg}' {ref_fa} {fq_args} "
                    f"| samtools fixmate -@ {ncpu} -m - - "
                    f"| samtools sort -@ {ncpu} - "
                    f"| samtools markdup -@ {ncpu} - {out_bam} "
                    f"&& samtools index -@ {ncpu} {out_bam}"
                )
                if role == "normal":
                    norm_full_bam = out_bam
                else:
                    tum_full_bam = out_bam
                produced_bams.append(str(out_bam.relative_to(out_dir)))
            manifest["stages"]["bwa-mem2"] = {"status": "ok", "elapsed_s": round(time.time() - st_t0, 1), "outputs": produced_bams}
        except Exception as exc:
            manifest["stages"]["bwa-mem2"] = {"status": "error", "error": f"{exc}\\n{traceback.format_exc()}"}
''')

    if "minimap2" in tools:
        blocks.append('''
    # --- Stage: minimap2 long-read DNA alignment ---
    if "minimap2" in stages:
        st_t0 = time.time()
        try:
            ref_fa = ensure_reference_fasta(genome_build, inputs.get("reference_fasta"), work_dir)
            mm_tar = download_file(RESOURCE_URLS["minimap2_tar"], work_dir / "minimap2.tar.bz2")
            run_cmd(["tar", "-xjf", str(mm_tar), "-C", str(work_dir)])
            mm_bin = next(p for p in work_dir.rglob("minimap2") if p.is_file())
            bam_dir = out_dir / "dna_bam"
            bam_dir.mkdir(exist_ok=True)
            produced_bams = []
            for role, fq_k in [("normal", "normal_dna_fastq_1"), ("tumor", "tumor_dna_fastq_1")]:
                fq_raw = inputs.get(fq_k)
                if not fq_raw or (role == "normal" and norm_full_bam) or (role == "tumor" and tum_full_bam):
                    continue
                fq = fetch_local(fq_raw, work_dir)
                out_bam = bam_dir / f"{sample}_{role}.longread.sorted.bam"
                run_cmd(
                    f"{mm_bin} -ax map-ont -t {ncpu} -R '@RG\\\\tID:{sample}_{role}\\\\tSM:{sample}_{role}' {ref_fa} {fq} "
                    f"| samtools sort -@ {ncpu} -o {out_bam} - && samtools index -@ {ncpu} {out_bam}"
                )
                if role == "normal":
                    norm_full_bam = out_bam
                else:
                    tum_full_bam = out_bam
                produced_bams.append(str(out_bam.relative_to(out_dir)))
            manifest["stages"]["minimap2"] = {"status": "ok", "elapsed_s": round(time.time() - st_t0, 1), "outputs": produced_bams}
        except Exception as exc:
            manifest["stages"]["minimap2"] = {"status": "error", "error": f"{exc}\\n{traceback.format_exc()}"}
''')

    if "mutect2" in tools:
        blocks.append('''
    # --- Stage: GATK Mutect2 somatic SNV + indel calling ---
    if "mutect2" in stages and tum_full_bam is not None:
        st_t0 = time.time()
        try:
            ref_fa = ensure_reference_fasta(genome_build, inputs.get("reference_fasta"), work_dir)
            gatk_zip = download_file(RESOURCE_URLS["gatk_zip"], work_dir / "gatk.zip")
            run_cmd(["unzip", "-o", str(gatk_zip), "-d", str(work_dir)])
            gatk_bin = next(p for p in work_dir.rglob("gatk") if p.is_file())
            dict_path = ref_fa.with_suffix(".dict")
            if not dict_path.exists():
                run_cmd([str(gatk_bin), "CreateSequenceDictionary", "-R", str(ref_fa), "-O", str(dict_path)])
            m2_dir = out_dir / "mutect2"
            m2_dir.mkdir(exist_ok=True)
            raw_vcf = work_dir / f"{sample}.mutect2.unfiltered.vcf.gz"
            filt_vcf = m2_dir / f"{sample}.mutect2.somatic_snv_indel.vcf.gz"
            cmd = [str(gatk_bin), "Mutect2", "-R", str(ref_fa), "-I", str(tum_full_bam), "-O", str(raw_vcf), "--native-pair-hmm-threads", str(ncpu)]
            if norm_full_bam is not None:
                norm_sm = read_bam_sample_name(norm_full_bam)
                cmd.extend(["-I", str(norm_full_bam)])
                if norm_sm:
                    cmd.extend(["-normal", norm_sm])
            run_cmd(cmd)
            run_cmd([str(gatk_bin), "FilterMutectCalls", "-R", str(ref_fa), "-V", str(raw_vcf), "-O", str(filt_vcf)])
            manifest["stages"]["mutect2"] = {"status": "ok", "elapsed_s": round(time.time() - st_t0, 1), "outputs": [str(filt_vcf.relative_to(out_dir))]}
        except Exception as exc:
            manifest["stages"]["mutect2"] = {"status": "error", "error": f"{exc}\\n{traceback.format_exc()}"}
''')

    if "strelka2" in tools:
        blocks.append('''
    # --- Stage: Illumina Strelka2 paired somatic SNV + indel calling ---
    if "strelka2" in stages and tum_full_bam is not None and norm_full_bam is not None:
        st_t0 = time.time()
        try:
            ref_fa = ensure_reference_fasta(genome_build, inputs.get("reference_fasta"), work_dir)
            strelka_tar = download_file(RESOURCE_URLS["strelka2_tar"], work_dir / "strelka2.tar.bz2")
            run_cmd(["tar", "-xjf", str(strelka_tar), "-C", str(work_dir)])
            cfg_script = next(p for p in work_dir.rglob("configureStrelkaSomaticWorkflow.py") if p.is_file())
            strelka_run = work_dir / "strelka2_run"
            cmd = [
                "python2", str(cfg_script),
                "--normalBam", str(norm_full_bam),
                "--tumorBam", str(tum_full_bam),
                "--referenceFasta", str(ref_fa),
                "--runDir", str(strelka_run),
            ]
            manta_indels = work_dir / "manta_run" / "results" / "variants" / "candidateSmallIndels.vcf.gz"
            if manta_indels.is_file():
                cmd.extend(["--indelCandidates", str(manta_indels)])
            run_cmd(cmd)
            run_cmd(["python2", str(strelka_run / "runWorkflow.py"), "-m", "local", "-j", str(ncpu)])
            st_out = out_dir / "strelka2"
            st_out.mkdir(exist_ok=True)
            produced = []
            for vname in ("somatic.snvs.vcf.gz", "somatic.indels.vcf.gz"):
                src = strelka_run / "results" / "variants" / vname
                if src.is_file():
                    dst = st_out / f"{sample}.{vname}"
                    shutil.copy2(src, dst)
                    if Path(str(src) + ".tbi").is_file():
                        shutil.copy2(Path(str(src) + ".tbi"), Path(str(dst) + ".tbi"))
                    produced.append(str(dst.relative_to(out_dir)))
            manifest["stages"]["strelka2"] = {"status": "ok", "elapsed_s": round(time.time() - st_t0, 1), "outputs": produced}
        except Exception as exc:
            manifest["stages"]["strelka2"] = {"status": "error", "error": f"{exc}\\n{traceback.format_exc()}"}
''')

    if "bcftools-germline" in tools:
        blocks.append('''
    # --- Stage: Matched normal germline calling (for Isovar cis-phasing) ---
    if "bcftools-germline" in stages and norm_full_bam is not None:
        st_t0 = time.time()
        try:
            ref_fa = ensure_reference_fasta(genome_build, inputs.get("reference_fasta"), work_dir)
            germ_dir = out_dir / "germline"
            germ_dir.mkdir(exist_ok=True)
            germ_vcf = germ_dir / f"{sample}.germline.vcf.gz"
            run_cmd(
                f"bcftools mpileup --threads {ncpu} -f {ref_fa} -q 20 -Q 20 -a FORMAT/AD,FORMAT/DP -Ou {norm_full_bam} "
                f"| bcftools call --threads {ncpu} -mv -Oz -o {germ_vcf} && tabix -p vcf {germ_vcf}"
            )
            manifest["stages"]["bcftools-germline"] = {"status": "ok", "elapsed_s": round(time.time() - st_t0, 1), "outputs": [str(germ_vcf.relative_to(out_dir))]}
        except Exception as exc:
            manifest["stages"]["bcftools-germline"] = {"status": "error", "error": f"{exc}\\n{traceback.format_exc()}"}
''')

    if "manta" in tools:
        blocks.append('''
    # --- Stage: Illumina Manta somatic structural variants -> --sv-vcf ---
    if "manta" in stages and tum_full_bam is not None:
        st_t0 = time.time()
        try:
            ref_fa = ensure_reference_fasta(genome_build, inputs.get("reference_fasta"), work_dir)
            manta_tar = download_file(RESOURCE_URLS["manta_tar"], work_dir / "manta.tar.bz2")
            run_cmd(["tar", "-xjf", str(manta_tar), "-C", str(work_dir)])
            cfg_manta = next(p for p in work_dir.rglob("configManta.py") if p.is_file())
            manta_run = work_dir / "manta_run"
            cmd = ["python2", str(cfg_manta), "--tumorBam", str(tum_full_bam), "--referenceFasta", str(ref_fa), "--runDir", str(manta_run)]
            if norm_full_bam is not None:
                cmd.extend(["--normalBam", str(norm_full_bam)])
            run_cmd(cmd)
            run_cmd(["python2", str(manta_run / "runWorkflow.py"), "-m", "local", "-j", str(ncpu)])
            sv_out = out_dir / "manta"
            sv_out.mkdir(exist_ok=True)
            src_name = "somaticSV.vcf.gz" if norm_full_bam is not None else "tumorSV.vcf.gz"
            src_sv = manta_run / "results" / "variants" / src_name
            dst_sv = sv_out / f"{sample}.manta.somaticSV.vcf.gz"
            shutil.copy2(src_sv, dst_sv)
            if Path(str(src_sv) + ".tbi").is_file():
                shutil.copy2(Path(str(src_sv) + ".tbi"), Path(str(dst_sv) + ".tbi"))
            manifest["stages"]["manta"] = {"status": "ok", "elapsed_s": round(time.time() - st_t0, 1), "outputs": [str(dst_sv.relative_to(out_dir))]}
        except Exception as exc:
            manifest["stages"]["manta"] = {"status": "error", "error": f"{exc}\\n{traceback.format_exc()}"}
''')

    if "delly" in tools:
        blocks.append('''
    # --- Stage: DELLY paired somatic structural variants -> --sv-vcf ---
    if "delly" in stages and tum_full_bam is not None and norm_full_bam is not None:
        st_t0 = time.time()
        try:
            ref_fa = ensure_reference_fasta(genome_build, inputs.get("reference_fasta"), work_dir)
            delly_bin = download_file(RESOURCE_URLS["delly_bin"], work_dir / "delly")
            delly_bin.chmod(0o755)
            delly_dir = out_dir / "delly"
            delly_dir.mkdir(exist_ok=True)
            raw_bcf = work_dir / f"{sample}.delly.raw.bcf"
            filt_bcf = work_dir / f"{sample}.delly.somatic.bcf"
            out_vcf = delly_dir / f"{sample}.delly.somatic_sv.vcf.gz"
            samples_tsv = work_dir / "delly_samples.tsv"
            tum_sm = read_bam_sample_name(tum_full_bam) or f"{sample}_tumor"
            norm_sm = read_bam_sample_name(norm_full_bam) or f"{sample}_normal"
            samples_tsv.write_text(f"{tum_sm}\\ttumor\\n{norm_sm}\\tcontrol\\n", encoding="utf-8")
            run_cmd([str(delly_bin), "call", "-g", str(ref_fa), "-o", str(raw_bcf), str(tum_full_bam), str(norm_full_bam)])
            run_cmd([str(delly_bin), "filter", "-f", "somatic", "-s", str(samples_tsv), "-o", str(filt_bcf), str(raw_bcf)])
            run_cmd(f"bcftools view -Oz -o {out_vcf} {filt_bcf} && tabix -p vcf {out_vcf}")
            manifest["stages"]["delly"] = {"status": "ok", "elapsed_s": round(time.time() - st_t0, 1), "outputs": [str(out_vcf.relative_to(out_dir))]}
        except Exception as exc:
            manifest["stages"]["delly"] = {"status": "error", "error": f"{exc}\\n{traceback.format_exc()}"}
''')

    if "sniffles2" in tools:
        blocks.append('''
    # --- Stage: Sniffles2 long-read somatic structural variants -> --sv-vcf ---
    if "sniffles2" in stages and tum_full_bam is not None:
        st_t0 = time.time()
        try:
            ref_fa = ensure_reference_fasta(genome_build, inputs.get("reference_fasta"), work_dir)
            snf_dir = out_dir / "sniffles2"
            snf_dir.mkdir(exist_ok=True)
            out_vcf = snf_dir / f"{sample}.sniffles2.somatic_sv.vcf.gz"
            if norm_full_bam is not None:
                tum_snf = work_dir / f"{sample}_tumor.snf"
                norm_snf = work_dir / f"{sample}_normal.snf"
                run_cmd(["sniffles", "--input", str(tum_full_bam), "--reference", str(ref_fa), "--snf", str(tum_snf), "--threads", str(ncpu)])
                run_cmd(["sniffles", "--input", str(norm_full_bam), "--reference", str(ref_fa), "--snf", str(norm_snf), "--threads", str(ncpu)])
                merged_vcf = work_dir / f"{sample}.sniffles2.merged.vcf"
                run_cmd(["sniffles", "--input", str(tum_snf), str(norm_snf), "--vcf", str(merged_vcf), "--threads", str(ncpu)])
                # Keep tumor-only SVs (present in sample 0, absent/ref in sample 1)
                somatic_expr = 'GT[0]!="0/0" && GT[0]!="./." && (GT[1]=="0/0" || GT[1]=="./.")'
                run_cmd(f"bcftools view -i '{somatic_expr}' -Oz -o {out_vcf} {merged_vcf} && tabix -p vcf {out_vcf}")
            else:
                run_cmd(["sniffles", "--input", str(tum_full_bam), "--reference", str(ref_fa), "--vcf", str(out_vcf), "--threads", str(ncpu)])
            manifest["stages"]["sniffles2"] = {"status": "ok", "elapsed_s": round(time.time() - st_t0, 1), "outputs": [str(out_vcf.relative_to(out_dir))]}
        except Exception as exc:
            manifest["stages"]["sniffles2"] = {"status": "error", "error": f"{exc}\\n{traceback.format_exc()}"}
''')

    if "facets" in tools:
        blocks.append('''
    # --- Stage: FACETS allele-specific CN & purity ---
    if "facets" in stages:
        manifest["stages"]["facets"] = {
            "status": "needs_snp_pileup_panel",
            "note": "Provide common-SNP VCF to snp-pileup + facets and pass output TSV to --clonality-input or `vaxrank prep --assemble-dir`.",
        }
''')

    if "purple" in tools:
        blocks.append('''
    # --- Stage: Hartwig PURPLE (purity/ploidy/CN; feeds LILAC -gene_copy_number) ---
    if "purple" in stages:
        manifest["stages"]["purple"] = {
            "status": "needs_amber_cobalt",
            "note": "Run AMBER + COBALT + PURPLE (e.g. nf-core/oncoanalyser) and place *.purple.cnv.gene.tsv + *.purple.somatic.vcf.gz in output_dir for LILAC & --clonality-input.",
        }
''')

    if tools & {"lilac", "t1k-dna", "mhc-baf", "lohhla"}:
        blocks.append('''
    # --- Prepare MHC + APM slices (from aligned BAMs or remote indexed HTTP/GCS/S3 URIs) ---
    norm_src = str(norm_full_bam) if norm_full_bam is not None else inputs.get("normal_dna_bam")
    tum_src = str(tum_full_bam) if tum_full_bam is not None else inputs.get("tumor_dna_bam")
    if norm_src:
        norm_slice = slice_dna_bam(norm_src, f"{sample}_normal", genome_build, work_dir, ncpu)
    if tum_src:
        tum_slice = slice_dna_bam(tum_src, f"{sample}_tumor", genome_build, work_dir, ncpu)
''')

    if "lilac" in tools:
        blocks.append('''
    # --- Stage: Hartwig LILAC Class I + II HLA typing, somatic mutations & CN ---
    if "lilac" in stages and (norm_slice is not None or tum_slice is not None):
        st_t0 = time.time()
        try:
            ref_fa = ensure_reference_fasta(genome_build, inputs.get("reference_fasta"), work_dir)
            lilac_jar = download_file(RESOURCE_URLS["lilac_jar"], work_dir / "lilac_v2.0.1.jar")
            hmf_dir = work_dir / "hmf_lilac_res"
            hmf_dir.mkdir(exist_ok=True)
            run_cmd(f"curl -4 -fLs {RESOURCE_URLS['hmf_resources_tar']} | tar -xz --wildcards -C {hmf_dir} '*lilac*'")
            flat_res = work_dir / "lilac_resource_dir"
            flat_res.mkdir(exist_ok=True)
            csvs = [p for p in sorted(hmf_dir.rglob("*.csv")) if p.is_file()]
            want_ver = "37" if genome_build == "GRCh37" else "38"
            other_ver = "38" if want_ver == "37" else "37"
            for p in csvs:
                if other_ver in p.parts and any(want_ver in q.parts and q.name == p.name for q in csvs):
                    continue
                shutil.copy2(p, flat_res / p.name)
            lilac_out = out_dir / "lilac"
            lilac_out.mkdir(exist_ok=True)
            cmd = [
                "java", "-Xmx6G", "-jar", str(lilac_jar),
                "-sample", sample,
                "-ref_genome", str(ref_fa),
                "-ref_genome_version", "V37" if genome_build == "GRCh37" else "V38",
                "-resource_dir", str(flat_res),
                "-output_dir", str(lilac_out),
                "-write_types", "SUMMARY",
                "-threads", str(ncpu),
            ]
            if norm_slice is not None:
                cmd.extend(["-reference_bam", str(norm_slice)])
            if tum_slice is not None:
                cmd.extend(["-tumor_bam", str(tum_slice)])
            if norm_slice is None and tum_slice is not None:
                cmd.extend(["-reference_bam", str(tum_slice)])
            # Wire PURPLE gene copy-number table automatically if present
            purple_cn = next(iter(out_dir.rglob("*.purple.cnv.gene.tsv")), None)
            if purple_cn is not None:
                cmd.extend(["-gene_copy_number", str(purple_cn)])
            run_cmd(cmd)
            for a in parse_lilac_alleles(lilac_out / f"{sample}.lilac.tsv"):
                if a not in discovered_alleles:
                    discovered_alleles.append(a)
            manifest["stages"]["lilac"] = {
                "status": "ok",
                "elapsed_s": round(time.time() - st_t0, 1),
                "outputs": [str(p.relative_to(out_dir)) for p in sorted(lilac_out.glob("*.tsv"))],
            }
        except Exception as exc:
            manifest["stages"]["lilac"] = {"status": "error", "error": f"{exc}\\n{traceback.format_exc()}"}
''')

    if "t1k-dna" in tools:
        blocks.append('''
    # --- Stage: T1K DNA cross-species MHC genotyping ---
    if "t1k-dna" in stages and (norm_slice is not None or tum_slice is not None):
        st_t0 = time.time()
        try:
            t1k_dir, hlaidx = ensure_t1k(work_dir, ncpu)
            t1k_dna_out = out_dir / "t1k_dna"
            t1k_dna_out.mkdir(exist_ok=True)
            produced = []
            for label, bam_p in [(f"{sample}_normal_dna", norm_slice), (f"{sample}_tumor_dna", tum_slice)]:
                if bam_p is None:
                    continue
                nsort = work_dir / f"{label}.nsort.bam"
                r1 = work_dir / f"{label}_1.fq.gz"
                r2 = work_dir / f"{label}_2.fq.gz"
                run_cmd(["samtools", "sort", "-n", "-@", str(ncpu), "-o", str(nsort), str(bam_p)])
                run_cmd(["samtools", "fastq", "-@", str(ncpu), "-1", str(r1), "-2", str(r2), "-0", "/dev/null", "-s", "/dev/null", "-n", str(nsort)])
                run_cmd([str(t1k_dir / "run-t1k"), "-1", str(r1), "-2", str(r2), "--preset", "hla-wgs", "-f", str(hlaidx / "hlaidx_dna_seq.fa"), "-t", str(ncpu), "-o", label, "--od", str(t1k_dna_out)])
                gt = t1k_dna_out / f"{label}_genotype.tsv"
                if gt.exists():
                    produced.append(str(gt.relative_to(out_dir)))
            manifest["stages"]["t1k-dna"] = {"status": "ok", "elapsed_s": round(time.time() - st_t0, 1), "outputs": produced}
        except Exception as exc:
            manifest["stages"]["t1k-dna"] = {"status": "error", "error": f"{exc}\\n{traceback.format_exc()}"}
''')

    if "mhc-baf" in tools:
        blocks.append('''
    # --- Stage: Orthogonal chr6p MHC & chr15q21 B2M germline BAF audit ---
    if "mhc-baf" in stages and norm_slice is not None and tum_slice is not None:
        st_t0 = time.time()
        try:
            import pysam

            ref_fa = ensure_reference_fasta(genome_build, inputs.get("reference_fasta"), work_dir)
            joint_vcf = work_dir / "mhc_apm_joint.vcf.gz"
            run_cmd(
                f"bcftools mpileup -f {ref_fa} -q 20 -Q 20 -a FORMAT/AD,FORMAT/DP -Ou "
                f"{norm_slice} {tum_slice} | bcftools call -mv -Oz -o {joint_vcf} && tabix -p vcf {joint_vcf}"
            )
            prefix = detect_bam_chr_prefix(str(norm_slice))
            baf_windows = (
                {
                    "chr6p_MHC": (f"{prefix}6", 28_000_000, 34_000_000),
                    "chr6p_HLA_ClassI": (f"{prefix}6", 29_800_000, 31_500_000),
                    "chr6p_control": (f"{prefix}6", 45_000_000, 46_000_000),
                    "chr6q_control": (f"{prefix}6", 100_000_000, 101_000_000),
                    "chr15q_B2M": (f"{prefix}15", 44_950_000, 45_050_000),
                }
                if genome_build == "GRCh37"
                else {
                    "chr6p_MHC": (f"{prefix}6", 28_500_000, 33_600_000),
                    "chr6p_HLA_ClassI": (f"{prefix}6", 29_900_000, 31_400_000),
                    "chr6p_control": (f"{prefix}6", 45_000_000, 46_000_000),
                    "chr6q_control": (f"{prefix}6", 100_000_000, 101_000_000),
                    "chr15q_B2M": (f"{prefix}15", 44_650_000, 44_800_000),
                }
            )
            baf_summary: dict = {}
            vf = pysam.VariantFile(str(joint_vcf))
            for label, (chrom, start, end) in baf_windows.items():
                minor_bafs: list[float] = []
                for rec in vf.fetch(chrom, start, end):
                    if len(rec.ref) != 1 or not rec.alts or any(len(a) != 1 for a in rec.alts):
                        continue
                    ad_n, ad_t = rec.samples[0].get("AD"), rec.samples[1].get("AD")
                    if not ad_n or not ad_t or len(ad_n) < 2 or len(ad_t) < 2:
                        continue
                    dp_n, dp_t = ad_n[0] + ad_n[1], ad_t[0] + ad_t[1]
                    if dp_n < 15 or dp_t < 15:
                        continue
                    if 0.30 <= (ad_n[1] / dp_n) <= 0.70:
                        vaf_t = ad_t[1] / dp_t
                        minor_bafs.append(min(vaf_t, 1.0 - vaf_t))
                baf_summary[label] = {
                    "n_germline_het_snps": len(minor_bafs),
                    "median_minor_baf": round(statistics.median(minor_bafs), 4) if minor_bafs else None,
                    "frac_near_loh_le_0.10": round(sum(1 for b in minor_bafs if b <= 0.10) / len(minor_bafs), 4) if minor_bafs else None,
                }
            baf_path = out_dir / "mhc_baf_audit.json"
            baf_path.write_text(json.dumps(baf_summary, indent=2), encoding="utf-8")
            manifest["stages"]["mhc-baf"] = {"status": "ok", "elapsed_s": round(time.time() - st_t0, 1), "outputs": [str(baf_path.relative_to(out_dir))]}
        except Exception as exc:
            manifest["stages"]["mhc-baf"] = {"status": "error", "error": f"{exc}\\n{traceback.format_exc()}"}
''')

    if "lohhla" in tools:
        blocks.append('''
    # --- Stage: LOHHLA (opt-in) ---
    if "lohhla" in stages:
        manifest["stages"]["lohhla"] = {
            "status": "needs_container",
            "note": "LOHHLA requires the McGranahan lab R/jellyfish/novoalign container; place *.HLAlossPrediction_CI.tsv in output_dir for `vaxrank prep --assemble-dir`.",
        }
''')

    if "star" in tools:
        blocks.append('''
    # --- Stage: STAR 2-pass chimeric-aware RNA alignment -> --bam (Isovar + SV-RNA + Arriba) ---
    if "star" in stages and rna_r1 is not None:
        st_t0 = time.time()
        try:
            star_bin = shutil.which("STAR")
            if star_bin is None:
                star_tar = download_file(RESOURCE_URLS["star_tar"], work_dir / "star.tar.gz")
                run_cmd(["tar", "-xzf", str(star_tar), "-C", str(work_dir)])
                star_bin = str(next(p for p in work_dir.rglob("Linux_x86_64_static/STAR") if p.is_file()))
            star_idx = inputs.get("star_index")
            if not star_idx:
                ref_fa = ensure_reference_fasta(genome_build, inputs.get("reference_fasta"), work_dir)
                idx_dir = work_dir / "star_index"
                idx_dir.mkdir(exist_ok=True)
                idx_cmd = [star_bin, "--runMode", "genomeGenerate", "--runThreadN", str(ncpu), "--genomeDir", str(idx_dir), "--genomeFastaFiles", str(ref_fa)]
                if inputs.get("annotation_gtf"):
                    idx_cmd.extend(["--sjdbGTFfile", str(fetch_local(inputs["annotation_gtf"], work_dir))])
                run_cmd(idx_cmd)
                star_idx = str(idx_dir)
            star_out = out_dir / "star"
            star_out.mkdir(exist_ok=True)
            read_files = [str(rna_r1)] + ([str(rna_r2)] if rna_r2 is not None else [])
            cmd = [
                star_bin,
                "--runThreadN", str(ncpu),
                "--genomeDir", str(star_idx),
                "--readFilesIn", *read_files,
                "--outFileNamePrefix", str(star_out / f"{sample}."),
                "--outSAMtype", "BAM", "SortedByCoordinate",
                "--twopassMode", "Basic",
                "--chimSegmentMin", "12",
                "--chimJunctionOverhangMin", "12",
                "--chimOutType", "WithinBAM", "SoftClip",
                "--chimOutJunctionFormat", "1",
                "--peOverlapNbasesMin", "10",
                "--peOverlapMMp", "0.1",
            ]
            if str(rna_r1).endswith(".gz"):
                cmd.extend(["--readFilesCommand", "zcat"])
            run_cmd(cmd)
            rna_bam_path = star_out / f"{sample}.Aligned.sortedByCoord.out.bam"
            run_cmd(["samtools", "index", "-@", str(ncpu), str(rna_bam_path)])
            manifest["stages"]["star"] = {"status": "ok", "elapsed_s": round(time.time() - st_t0, 1), "outputs": [str(rna_bam_path.relative_to(out_dir))]}
        except Exception as exc:
            manifest["stages"]["star"] = {"status": "error", "error": f"{exc}\\n{traceback.format_exc()}"}
''')

    if "arriba" in tools:
        blocks.append('''
    # --- Stage: Arriba RNA gene-fusion calling on STAR chimeric BAM ---
    if "arriba" in stages and rna_bam_path is not None:
        st_t0 = time.time()
        try:
            ref_fa = ensure_reference_fasta(genome_build, inputs.get("reference_fasta"), work_dir)
            arriba_tar = download_file(RESOURCE_URLS["arriba_tar"], work_dir / "arriba.tar.gz")
            run_cmd(["tar", "-xzf", str(arriba_tar), "-C", str(work_dir)])
            arriba_bin = next(p for p in work_dir.rglob("arriba") if p.is_file() and p.parent.name.startswith("arriba"))
            arriba_out = out_dir / "arriba"
            arriba_out.mkdir(exist_ok=True)
            fusions_tsv = arriba_out / "fusions.tsv"
            discarded_tsv = arriba_out / "fusions.discarded.tsv"
            if not inputs.get("annotation_gtf"):
                raise RuntimeError("Arriba requires --annotation-gtf (Ensembl/GENCODE GTF matching reference_fasta).")
            gtf_path = fetch_local(inputs["annotation_gtf"], work_dir)
            cmd = [
                str(arriba_bin),
                "-x", str(rna_bam_path),
                "-a", str(ref_fa),
                "-g", str(gtf_path),
                "-o", str(fusions_tsv),
                "-O", str(discarded_tsv),
            ]
            run_cmd(cmd)
            manifest["stages"]["arriba"] = {"status": "ok", "elapsed_s": round(time.time() - st_t0, 1), "outputs": [str(fusions_tsv.relative_to(out_dir))]}
        except Exception as exc:
            manifest["stages"]["arriba"] = {"status": "error", "error": f"{exc}\\n{traceback.format_exc()}"}
''')

    if "star-fusion" in tools:
        blocks.append('''
    # --- Stage: STAR-Fusion (opt-in CTAT RNA fusions) ---
    if "star-fusion" in stages:
        manifest["stages"]["star-fusion"] = {
            "status": "needs_ctat_resource_lib",
            "note": "STAR-Fusion requires a pre-built CTAT genome resource library; place star-fusion.fusion_predictions.tsv in output_dir for `vaxrank prep --assemble-dir`.",
        }
''')

    if "t1k-rna" in tools:
        blocks.append('''
    # --- Stage: T1K RNA allele-specific MHC + TAP1/TAP2 expression ---
    if "t1k-rna" in stages and rna_r1 is not None:
        st_t0 = time.time()
        try:
            t1k_dir, hlaidx = ensure_t1k(work_dir, ncpu)
            ref_rna_fa = hlaidx / "hlaidx_rna_seq.fa"
            if discovered_alleles:
                personal_fa = work_dir / f"{sample}_personal_hla_rna.fa"
                if filter_hla_fasta_by_prefixes(ref_rna_fa, personal_fa, discovered_alleles) > 0:
                    ref_rna_fa = personal_fa
            t1k_rna_out = out_dir / "t1k_rna"
            t1k_rna_out.mkdir(exist_ok=True)
            cmd = [str(t1k_dir / "run-t1k"), "-1", str(rna_r1)]
            if rna_r2 is not None:
                cmd.extend(["-2", str(rna_r2)])
            cmd.extend(["--preset", "hla", "-f", str(ref_rna_fa), "-t", str(ncpu), "-o", f"{sample}_rna", "--od", str(t1k_rna_out)])
            run_cmd(cmd)
            gt = t1k_rna_out / f"{sample}_rna_genotype.tsv"
            manifest["stages"]["t1k-rna"] = {"status": "ok", "elapsed_s": round(time.time() - st_t0, 1), "outputs": [str(gt.relative_to(out_dir))] if gt.exists() else []}
        except Exception as exc:
            manifest["stages"]["t1k-rna"] = {"status": "error", "error": f"{exc}\\n{traceback.format_exc()}"}
''')

    if "arcashla" in tools:
        blocks.append('''
    # --- Stage: arcasHLA RNA HLA genotyping & quantification ---
    if "arcashla" in stages and rna_bam_path is not None:
        st_t0 = time.time()
        try:
            arcas_dir = work_dir / "arcasHLA"
            if not arcas_dir.exists():
                run_cmd(["git", "clone", "--depth", "1", "https://github.com/RabadanLab/arcasHLA.git", str(arcas_dir)])
            arcas_out = out_dir / "arcashla"
            arcas_out.mkdir(exist_ok=True)
            run_cmd([str(arcas_dir / "arcasHLA"), "extract", str(rna_bam_path), "-o", str(work_dir), "-t", str(ncpu)])
            fqs = sorted(work_dir.glob("*.extracted.*.fq.gz"))
            run_cmd([str(arcas_dir / "arcasHLA"), "genotype", *[str(f) for f in fqs], "-o", str(arcas_out), "-t", str(ncpu)])
            run_cmd([str(arcas_dir / "arcasHLA"), "quant", "--ref", str(arcas_out), *[str(f) for f in fqs], "-o", str(arcas_out), "-t", str(ncpu)])
            manifest["stages"]["arcashla"] = {"status": "ok", "elapsed_s": round(time.time() - st_t0, 1), "outputs": [str(p.relative_to(out_dir)) for p in sorted(arcas_out.glob("*.tsv"))]}
        except Exception as exc:
            manifest["stages"]["arcashla"] = {"status": "error", "error": f"{exc}\\n{traceback.format_exc()}"}
''')

    if "kallisto" in tools:
        blocks.append('''
    # --- Stage: Kallisto bulk transcriptome TPM -> gene_expression.tsv ---
    if "kallisto" in stages and rna_r1 is not None and cdna_fa is not None:
        st_t0 = time.time()
        try:
            kal_tar = download_file(RESOURCE_URLS["kallisto_tar"], work_dir / "kallisto.tar.gz")
            run_cmd(["tar", "-xzf", str(kal_tar), "-C", str(work_dir)])
            kal_bin = next(p for p in work_dir.rglob("kallisto") if p.is_file())
            kal_idx = work_dir / "transcriptome.kallisto.idx"
            run_cmd([str(kal_bin), "index", "-i", str(kal_idx), str(cdna_fa)])
            kal_out = out_dir / "kallisto"
            kal_out.mkdir(exist_ok=True)
            if rna_r2 is not None:
                run_cmd([str(kal_bin), "quant", "-i", str(kal_idx), "-o", str(kal_out), "-t", str(ncpu), str(rna_r1), str(rna_r2)])
            else:
                run_cmd([str(kal_bin), "quant", "--single", "-l", "200", "-s", "30", "-i", str(kal_idx), "-o", str(kal_out), "-t", str(ncpu), str(rna_r1)])
            abund = kal_out / "abundance.tsv"
            gene_tsv = out_dir / "gene_expression.tsv"
            if tx_to_gene and abund.is_file():
                rollup_quant_to_gene_tsv(abund, tx_to_gene, gene_tsv, id_col="target_id", tpm_col="tpm")
            manifest["stages"]["kallisto"] = {"status": "ok", "elapsed_s": round(time.time() - st_t0, 1), "outputs": [str(p.relative_to(out_dir)) for p in (abund, gene_tsv) if p.is_file()]}
        except Exception as exc:
            manifest["stages"]["kallisto"] = {"status": "error", "error": f"{exc}\\n{traceback.format_exc()}"}
''')

    if "salmon" in tools:
        blocks.append('''
    # --- Stage: Salmon bulk transcriptome TPM -> gene_expression.tsv ---
    if "salmon" in stages and rna_r1 is not None and cdna_fa is not None:
        st_t0 = time.time()
        try:
            sal_tar = download_file(RESOURCE_URLS["salmon_tar"], work_dir / "salmon.tar.gz")
            run_cmd(["tar", "-xzf", str(sal_tar), "-C", str(work_dir)])
            sal_bin = next(p for p in work_dir.rglob("bin/salmon") if p.is_file())
            sal_idx = work_dir / "transcriptome.salmon.idx"
            run_cmd([str(sal_bin), "index", "-t", str(cdna_fa), "-i", str(sal_idx), "-p", str(ncpu)])
            sal_out = out_dir / "salmon"
            sal_out.mkdir(exist_ok=True)
            if rna_r2 is not None:
                run_cmd([str(sal_bin), "quant", "-i", str(sal_idx), "-l", "A", "-1", str(rna_r1), "-2", str(rna_r2), "-p", str(ncpu), "-o", str(sal_out)])
            else:
                run_cmd([str(sal_bin), "quant", "-i", str(sal_idx), "-l", "A", "-r", str(rna_r1), "-p", str(ncpu), "-o", str(sal_out)])
            quant_sf = sal_out / "quant.sf"
            gene_tsv = out_dir / "gene_expression.tsv"
            if tx_to_gene and quant_sf.is_file() and not gene_tsv.is_file():
                rollup_quant_to_gene_tsv(quant_sf, tx_to_gene, gene_tsv, id_col="Name", tpm_col="TPM")
            manifest["stages"]["salmon"] = {"status": "ok", "elapsed_s": round(time.time() - st_t0, 1), "outputs": [str(p.relative_to(out_dir)) for p in (quant_sf, gene_tsv) if p.is_file()]}
        except Exception as exc:
            manifest["stages"]["salmon"] = {"status": "error", "error": f"{exc}\\n{traceback.format_exc()}"}
''')

    return "\n".join(blocks)


def render_runplz_script(plan: PipelinePlan) -> str:
    """Render a standalone CPU-only Python script runnable via ``runplz`` or local Python."""
    tools = set(plan.tool_names)
    apt_pkgs, pip_pkgs = _required_image_packages(plan)
    plan_json = json.dumps(plan.to_dict(), indent=2, sort_keys=True)
    urls_json = json.dumps(TOOL_RESOURCE_URLS, indent=2, sort_keys=True)
    app_slug = re.sub(r"[^a-z0-9-]+", "-", f"vaxrank-pipeline-{plan.inputs.sample.lower()}").strip("-") or "vaxrank-pipeline"
    pip_chain = f"\n        .pip_install({', '.join(repr(p) for p in pip_pkgs)})" if pip_pkgs else ""
    stage_code = _stage_blocks_for_plan(tools)

    return f'''#!/usr/bin/env python3
"""Auto-generated Vaxrank curated input pipeline (CPU-only).

Sample:  {plan.inputs.sample}
Preset:  {plan.preset}
Stages:  {", ".join(plan.tool_names)}
Backend: {plan.backend}

Run remotely via runplz (CPU-only, never requests a GPU):
    runplz --outputs-dir <out_dir> {plan.backend} prep_pipeline.py

Or execute locally without runplz:
    python3 prep_pipeline.py --output-dir <out_dir>
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import gzip
import json
import os
from pathlib import Path
import shutil
import statistics
import subprocess
import time
import traceback

try:
    from runplz import App, ColabConfig, Image
    HAS_RUNPLZ = True
except ImportError:
    HAS_RUNPLZ = False

PLAN = json.loads({plan_json!r})
RESOURCE_URLS = json.loads({urls_json!r})

if HAS_RUNPLZ:
    app = App(
        {app_slug!r},
        colab_config=ColabConfig(
            high_mem={plan.high_mem!r},
            fallback_to_standard_mem=True,
            max_runtime_seconds={plan.max_runtime_seconds!r},
        ),
    )
    app.repo_root = Path(__file__).resolve().parent
    image = (
        Image.from_registry("ubuntu:22.04")
        .apt_install({", ".join(repr(p) for p in apt_pkgs)}){pip_chain}
    )


def run_cmd(cmd: list[str] | str, *, cwd: Path | None = None, check: bool = True) -> subprocess.CompletedProcess:
    print(f"[vaxrank-pipeline] $ {{cmd}}", flush=True)
    res = subprocess.run(cmd, cwd=str(cwd) if cwd else None, shell=isinstance(cmd, str))
    if check and res.returncode != 0:
        raise RuntimeError(f"Command failed (rc={{res.returncode}}): {{cmd}}")
    return res


def is_remote_uri(value: str | None) -> bool:
    return bool(value and value.startswith(("http://", "https://", "ftp://", "s3://", "gs://")))


def download_file(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    run_cmd(["curl", "-4", "-fL", "--retry", "4", "--retry-delay", "3", "-o", str(dest), url])
    return dest


def fetch_local(src: str, work: Path) -> Path:
    return download_file(src, work / Path(src).name) if is_remote_uri(src) else Path(src)


def read_bam_sample_name(bam_path: Path) -> str:
    proc = subprocess.run(["samtools", "view", "-H", str(bam_path)], capture_output=True, text=True, check=False)
    for line in proc.stdout.splitlines():
        if line.startswith("@RG"):
            for tok in line.split("\\t"):
                if tok.startswith("SM:"):
                    return tok[3:].strip()
    return ""


def detect_bam_chr_prefix(bam_source: str) -> str:
    proc = subprocess.run(["samtools", "view", "-H", bam_source], capture_output=True, text=True, check=False)
    for line in proc.stdout.splitlines():
        if line.startswith("@SQ") and "SN:chr6" in line:
            return "chr"
    return ""


def slice_dna_bam(bam_source: str, label: str, genome_build: str, work: Path, ncpu: int) -> Path:
    out_bam = work / f"{{label}}.mhc_apm.slice.bam"
    if out_bam.exists() and out_bam.stat().st_size > 1000:
        return out_bam
    bai_local: Path | None = None
    if is_remote_uri(bam_source):
        bai_local = work / f"{{label}}.bam.bai"
        try:
            download_file(bam_source + ".bai", bai_local)
        except Exception:
            bai_local = None
    prefix = "chr" if genome_build == "GRCh38" else ""
    try:
        detected = detect_bam_chr_prefix(bam_source)
        if detected or genome_build == "GRCh37":
            prefix = detected
    except Exception:
        pass
    regions = (
        [f"{{prefix}}6:20000000-21000000", f"{{prefix}}6:28000000-34000000", f"{{prefix}}6:45000000-46000000", f"{{prefix}}6:100000000-101000000", f"{{prefix}}15:44950000-45050000"]
        if genome_build == "GRCh37"
        else [f"{{prefix}}6:20000000-21000000", f"{{prefix}}6:28500000-33600000", f"{{prefix}}6:45000000-46000000", f"{{prefix}}6:100000000-101000000", f"{{prefix}}15:44650000-44800000"]
    )
    if bai_local is not None and bai_local.exists():
        res = run_cmd(["samtools", "view", "-@", str(ncpu), "-b", "-o", str(out_bam), "-X", bam_source, str(bai_local), *regions], check=False)
        if res.returncode != 0:
            run_cmd(["samtools", "view", "-@", str(ncpu), "-b", "-o", str(out_bam), bam_source, *regions])
    else:
        run_cmd(["samtools", "view", "-@", str(ncpu), "-b", "-o", str(out_bam), bam_source, *regions])
    run_cmd(["samtools", "index", "-@", str(ncpu), str(out_bam)])
    return out_bam


def ensure_reference_fasta(genome_build: str, custom_fasta: str | None, work: Path) -> Path:
    if custom_fasta:
        fa = fetch_local(custom_fasta, work)
        if not Path(str(fa) + ".fai").exists():
            run_cmd(["samtools", "faidx", str(fa)])
        return fa
    url = RESOURCE_URLS["grch37_fasta"] if genome_build == "GRCh37" else RESOURCE_URLS["grch38_fasta"]
    fa = download_file(url, work / Path(url).name)
    try:
        download_file(url + ".fai", work / (Path(url).name + ".fai"))
    except Exception:
        run_cmd(["samtools", "faidx", str(fa)])
    return fa


def ensure_t1k(work: Path, ncpu: int) -> tuple[Path, Path]:
    t1k_dir = work / "T1K"
    if not (t1k_dir / "run-t1k").exists():
        run_cmd(["git", "clone", "--depth", "1", "--branch", RESOURCE_URLS["t1k_tag"], RESOURCE_URLS["t1k_repo"], str(t1k_dir)])
        run_cmd(["make", f"-j{{ncpu}}"], cwd=t1k_dir)
    hlaidx = work / "hlaidx"
    if not (hlaidx / "hlaidx_dna_seq.fa").exists() or not (hlaidx / "hlaidx_rna_seq.fa").exists():
        hlaidx.mkdir(parents=True, exist_ok=True)
        dat_zip = download_file(RESOURCE_URLS["imgt_hla_dat_zip"], work / "hla.dat.zip")
        run_cmd(["unzip", "-o", str(dat_zip), "-d", str(work)])
        run_cmd(["perl", str(t1k_dir / "t1k-build.pl"), "-o", str(hlaidx), "--prefix", "hlaidx", "-d", str(work / "hla.dat")], cwd=work)
    return t1k_dir, hlaidx


def materialize_rna_fastqs(inputs: dict, work: Path, ncpu: int) -> tuple[Path, Path | None]:
    if inputs.get("rna_fastq_1"):
        r1 = fetch_local(inputs["rna_fastq_1"], work)
        r2 = fetch_local(inputs["rna_fastq_2"], work) if inputs.get("rna_fastq_2") else None
        return r1, r2
    if inputs.get("rna_sra_url"):
        sra_file = fetch_local(inputs["rna_sra_url"], work)
        sratk_tar = download_file(RESOURCE_URLS["sratoolkit_tar"], work / "sratoolkit.tar.gz")
        run_cmd(["tar", "-xzf", str(sratk_tar), "-C", str(work)])
        fasterq = next(p for p in work.rglob("fasterq-dump") if p.is_file())
        tmp_fq = work / "tmp_fasterq"
        tmp_fq.mkdir(exist_ok=True)
        run_cmd([str(fasterq), "--split-files", "-e", str(ncpu), "-O", str(work), "-t", str(tmp_fq), str(sra_file)])
        shutil.rmtree(tmp_fq, ignore_errors=True)
        candidates = sorted(work.glob("*.fastq"))
        if len(candidates) >= 2:
            return candidates[0], candidates[1]
        if len(candidates) == 1:
            return candidates[0], None
        raise RuntimeError(f"fasterq-dump produced no FASTQ files from {{sra_file}}")
    if inputs.get("rna_bam"):
        bam_local = fetch_local(inputs["rna_bam"], work)
        nsort = work / "rna.nsort.bam"
        r1 = work / "rna_1.fastq.gz"
        r2 = work / "rna_2.fastq.gz"
        run_cmd(["samtools", "sort", "-n", "-@", str(ncpu), "-o", str(nsort), str(bam_local)])
        run_cmd(["samtools", "fastq", "-@", str(ncpu), "-1", str(r1), "-2", str(r2), "-0", "/dev/null", "-s", "/dev/null", "-n", str(nsort)])
        return r1, r2 if r2.exists() and r2.stat().st_size > 0 else None
    raise RuntimeError("No RNA input source available to materialize FASTQs")


def parse_lilac_alleles(lilac_tsv: Path) -> list[str]:
    alleles: list[str] = []
    if not lilac_tsv.is_file():
        return alleles
    with open(lilac_tsv, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\\t"):
            raw = (row.get("Allele") or "").strip()
            if not raw:
                continue
            pref = raw if raw.startswith("HLA-") else f"HLA-{{raw}}"
            if pref not in alleles:
                alleles.append(pref)
    return alleles


def filter_hla_fasta_by_prefixes(src_fa: Path, dst_fa: Path, prefixes: list[str]) -> int:
    all_prefixes = list(dict.fromkeys([*prefixes, "TAP1*01:01", "TAP2*01:01"]))
    kept: dict[str, tuple[str, str, str]] = {{}}
    cur_hdr: str | None = None
    cur_seq: list[str] = []

    def _flush() -> None:
        if not cur_hdr:
            return
        name = cur_hdr[1:].split()[0]
        for pref in all_prefixes:
            if name == pref or name.startswith(pref + ":"):
                if pref not in kept or len(name) < len(kept[pref][0]):
                    kept[pref] = (name, cur_hdr, "".join(cur_seq))
                break

    with open(src_fa, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                _flush()
                cur_hdr = line.strip()
                cur_seq = []
            else:
                cur_seq.append(line.strip())
    _flush()
    if not kept:
        shutil.copy2(src_fa, dst_fa)
        return 0
    with open(dst_fa, "w", encoding="utf-8") as oh:
        for pref in all_prefixes:
            if pref in kept:
                _, hdr, seq = kept[pref]
                oh.write(f"{{hdr}}\\n{{seq}}\\n")
    return len(kept)


def parse_cdna_tx_to_gene(cdna_fa: Path) -> dict[str, tuple[str, str]]:
    mapping: dict[str, tuple[str, str]] = {{}}
    opener = gzip.open if str(cdna_fa).endswith(".gz") else open
    with opener(cdna_fa, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            parts = line[1:].strip().split()
            tx_id = parts[0]
            gene_id, gene_sym = "", ""
            if "|" in tx_id:
                gparts = tx_id.split("|")
                if len(gparts) >= 2:
                    gene_id = gparts[1].split(".", 1)[0]
                if len(gparts) >= 6:
                    gene_sym = gparts[5]
            for tok in parts[1:]:
                if tok.startswith("gene:"):
                    gene_id = tok.split(":", 1)[1].split(".", 1)[0]
                elif tok.startswith("gene_symbol:"):
                    gene_sym = tok.split(":", 1)[1]
            if gene_id or gene_sym:
                mapping[tx_id] = (gene_id, gene_sym)
                mapping[tx_id.split(".", 1)[0]] = (gene_id, gene_sym)
    return mapping


def rollup_quant_to_gene_tsv(quant_path: Path, tx_to_gene: dict[str, tuple[str, str]], out_tsv: Path, *, id_col: str, tpm_col: str) -> Path:
    gene_tpm: dict[tuple[str, str], float] = defaultdict(float)
    with open(quant_path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\\t"):
            tx = (row.get(id_col) or "").strip()
            raw_v = row.get(tpm_col)
            if not tx or raw_v is None:
                continue
            try:
                tpm = float(raw_v)
            except ValueError:
                continue
            info = tx_to_gene.get(tx) or tx_to_gene.get(tx.split(".", 1)[0])
            if info:
                gene_tpm[info] += tpm
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_tsv, "w", encoding="utf-8", newline="") as oh:
        writer = csv.writer(oh, delimiter="\\t")
        writer.writerow(["gene_id", "gene_symbol", "tpm"])
        for (gid, sym), val in sorted(gene_tpm.items()):
            writer.writerow([gid, sym, f"{{val:.6f}}"])
    return out_tsv


def execute_pipeline(out_dir: Path, work_dir: Path) -> dict:
    t0 = time.time()
    out_dir.mkdir(parents=True, exist_ok=True)
    work_dir.mkdir(parents=True, exist_ok=True)
    ncpu = max(1, os.cpu_count() or 2)

    inputs = PLAN["inputs"]
    sample = inputs["sample"]
    genome_build = inputs["genome_build"]
    stages = [s["tool"] for s in PLAN["stages"]]

    manifest: dict = {{
        "schema": "vaxrank.pipeline_manifest.v1",
        "sample": sample,
        "preset": PLAN["preset"],
        "genome_build": genome_build,
        "ncpu": ncpu,
        "stages": {{}},
    }}

    # Resolve full BAMs when whole-genome/exome calling is scheduled
    need_full_dna = any(t in stages for t in ("mutect2", "strelka2", "bcftools-germline", "manta", "delly", "sniffles2", "facets", "purple"))
    norm_full_bam: Path | None = fetch_local(inputs["normal_dna_bam"], work_dir) if (need_full_dna and inputs.get("normal_dna_bam")) else None
    tum_full_bam: Path | None = fetch_local(inputs["tumor_dna_bam"], work_dir) if (need_full_dna and inputs.get("tumor_dna_bam")) else None
    rna_bam_path: Path | None = fetch_local(inputs["rna_bam"], work_dir) if inputs.get("rna_bam") else (Path(inputs["existing_rna_bam"]) if inputs.get("existing_rna_bam") else None)
    discovered_alleles: list[str] = list(inputs.get("existing_mhc_alleles") or [])

    norm_slice: Path | None = None
    tum_slice: Path | None = None

    # Materialize RNA FASTQs once if any FASTQ-consuming RNA stage is scheduled
    rna_r1: Path | None = None
    rna_r2: Path | None = None
    if any(t in stages for t in ("star", "star-fusion", "t1k-rna", "kallisto", "salmon")):
        rna_r1, rna_r2 = materialize_rna_fastqs(inputs, work_dir, ncpu)

    cdna_fa: Path | None = None
    tx_to_gene: dict[str, tuple[str, str]] = {{}}
    if any(t in stages for t in ("kallisto", "salmon")) and rna_r1 is not None:
        custom_cdna = inputs.get("transcriptome_fasta")
        cdna_fa = fetch_local(custom_cdna, work_dir) if custom_cdna else download_file(
            RESOURCE_URLS["ensembl_human_cdna_grch37"] if genome_build == "GRCh37" else RESOURCE_URLS["ensembl_human_cdna_grch38"],
            work_dir / f"human_{{genome_build}}_cdna.fa.gz",
        )
        tx_to_gene = parse_cdna_tx_to_gene(cdna_fa)
{stage_code}
    manifest["elapsed_s"] = round(time.time() - t0, 1)
    (out_dir / "prep_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return manifest


if HAS_RUNPLZ:
    @app.function(image=image, gpu=None, timeout={plan.max_runtime_seconds!r})
    def run_pipeline_remote() -> dict:
        out_dir = Path(os.environ.get("RUNPLZ_OUT", "/content/out"))
        work_dir = Path("/content/vaxrank_pipeline_work")
        return execute_pipeline(out_dir, work_dir)

    @app.local_entrypoint()
    def main() -> None:
        run_pipeline_remote.remote()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run Vaxrank curated input pipeline locally.")
    parser.add_argument("--output-dir", required=True, help="Directory for pipeline outputs.")
    parser.add_argument("--work-dir", default=None, help="Scratch working directory.")
    ns = parser.parse_args()
    out_p = Path(ns.output_dir).expanduser().resolve()
    work_p = Path(ns.work_dir).expanduser().resolve() if ns.work_dir else (out_p / "_work")
    result = execute_pipeline(out_p, work_p)
    print(json.dumps(result, indent=2))
'''


def run_pipeline(
    plan: PipelinePlan,
    *,
    output_dir: str | Path,
    execute: bool = True,
    runplz_bin: str | None = None,
    genome=None,
) -> PipelineRunResult:
    """Write ``prep_plan.json`` and ``prep_pipeline.py`` into ``output_dir`` and optionally run it."""
    out_root = Path(output_dir).expanduser().resolve()
    out_root.mkdir(parents=True, exist_ok=True)
    plan_path = out_root / "prep_plan.json"
    script_path = out_root / "prep_pipeline.py"

    plan_path.write_text(json.dumps(plan.to_dict(), indent=2), encoding="utf-8")
    script_path.write_text(render_runplz_script(plan), encoding="utf-8")
    script_path.chmod(0o755)

    cmd = build_pipeline_command(
        script_path,
        output_dir=out_root,
        backend=plan.backend,
        runplz_bin=runplz_bin,
    )

    if not execute:
        logger.info("Dry-run pipeline script written to %s. Run with: %s", script_path, shlex.join(cmd))
        return PipelineRunResult(
            plan=plan,
            output_dir=str(out_root),
            script_path=str(script_path),
            plan_path=str(plan_path),
            command=cmd,
            executed=False,
        )

    if plan.backend != "local":
        resolved_exe = shutil.which(cmd[0]) if not Path(cmd[0]).is_file() else cmd[0]
        if resolved_exe is None:
            raise FileNotFoundError(
                f"Remote pipeline backend {plan.backend!r} requires `runplz` on PATH "
                f"(or --runplz-bin / VAXRANK_RUNPLZ_BIN). Script was saved to {script_path}; "
                f"install runplz or run `{shlex.join(cmd)}` from an environment with runplz."
            )

    logger.info("Executing curated pipeline: %s", shlex.join(cmd))
    proc = subprocess.run(list(cmd), check=False)
    if proc.returncode != 0:
        raise RuntimeError(
            f"Pipeline exited with code {proc.returncode}: {shlex.join(cmd)}"
        )

    assembled = assemble_vaxrank_inputs(
        out_root,
        sample=plan.inputs.sample,
        tumor_purity=plan.inputs.tumor_purity,
        genome=genome,
    )
    return PipelineRunResult(
        plan=plan,
        output_dir=str(out_root),
        script_path=str(script_path),
        plan_path=str(plan_path),
        command=cmd,
        executed=True,
        returncode=proc.returncode,
        assembled=assembled,
    )
