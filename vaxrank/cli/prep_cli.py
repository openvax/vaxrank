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

"""CLI handler for ``vaxrank prep`` (backed by ``vaxrank.pipelines``).

Tucked cleanly away from core Vaxrank ranking flags while providing an optional
improved OpenVax pipeline (DNA alignment, Mutect2/Strelka2 SNVs/indels, matched
germline, Manta/DELLY/Sniffles2 SVs, STAR chimeric RNA, Arriba fusions,
LILAC + MHC-BAF, T1K RNA, Kallisto/Salmon linear TPM) runnable remotely on CPU
backends via ``runplz`` or locally.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import shlex
import sys

import argcomplete

from ..pipelines import (
    PIPELINE_PRESETS,
    VALID_PIPELINE_BACKENDS,
    PipelineInputs,
    assemble_vaxrank_inputs,
    build_pipeline_plan,
    list_pipeline_presets,
    list_pipeline_tools,
    run_pipeline,
)
from .help import HelpArgumentParser


def _build_parser(prog: str = "vaxrank prep") -> argparse.ArgumentParser:
    parser = HelpArgumentParser(
        prog=prog,
        description=(
            "Optional curated input-preparation pipelines (including an improved "
            "OpenVax SNV/SV/germline/RNA/MHC/TPM workflow) runnable remotely on "
            "CPU backends via runplz or locally."
        ),
    )

    mode = parser.add_argument_group("Mode")
    mode.add_argument(
        "--list-tools",
        action="store_true",
        help="List all curated optional pipeline tools and exit.",
    )
    mode.add_argument(
        "--list-presets",
        action="store_true",
        help="List all named pipeline presets (auto, mhc-rna, rna-quant, openvax, openvax-longread) and exit.",
    )
    mode.add_argument(
        "--assemble-dir",
        default=None,
        metavar="DIR",
        help=(
            "Assemble existing pipeline outputs in DIR into canonical Vaxrank inputs "
            "(mhc_allele_status.json, mhc_alleles.txt, gene_expression.tsv, vaxrank_inputs.json) "
            "without running external tools."
        ),
    )
    mode.add_argument(
        "--dry-run",
        action="store_true",
        help="Write prep_plan.json and prep_pipeline.py to --output-dir without executing.",
    )
    mode.add_argument(
        "--json",
        dest="output_json",
        action="store_true",
        help="Print machine-readable JSON output.",
    )

    sample_grp = parser.add_argument_group("Sample & species")
    sample_grp.add_argument(
        "--sample",
        default="patient",
        help="Sample identifier used in output filenames (default: %(default)s).",
    )
    sample_grp.add_argument(
        "--species",
        default="human",
        help="Host species (default: %(default)s; e.g. human, mouse, dog).",
    )
    sample_grp.add_argument(
        "--genome-build",
        default="GRCh38",
        help="Reference genome build (GRCh37 or GRCh38; default: %(default)s).",
    )
    sample_grp.add_argument(
        "--long-reads",
        action="store_true",
        help="Use long-read (ONT/PacBio) aligner and SV caller (minimap2 + sniffles2) in auto mode.",
    )
    sample_grp.add_argument(
        "--tumor-purity",
        type=float,
        default=None,
        help="Optional tumor purity in [0.0, 1.0] recorded on MHC allele status and output flags.",
    )

    raw_grp = parser.add_argument_group("Raw sequencing inputs (local paths or HTTP/HTTPS/S3/GCS URIs)")
    raw_grp.add_argument("--tumor-dna-fastq-1", default=None, metavar="FASTQ", help="Tumor DNA read 1 FASTQ/FASTQ.gz.")
    raw_grp.add_argument("--tumor-dna-fastq-2", default=None, metavar="FASTQ", help="Tumor DNA read 2 FASTQ/FASTQ.gz.")
    raw_grp.add_argument("--normal-dna-fastq-1", default=None, metavar="FASTQ", help="Matched normal DNA read 1 FASTQ/FASTQ.gz.")
    raw_grp.add_argument("--normal-dna-fastq-2", default=None, metavar="FASTQ", help="Matched normal DNA read 2 FASTQ/FASTQ.gz.")
    raw_grp.add_argument("--tumor-dna-bam", default=None, metavar="BAM_OR_URI", help="Tumor DNA WGS/WES BAM (local or indexed URI).")
    raw_grp.add_argument("--normal-dna-bam", default=None, metavar="BAM_OR_URI", help="Matched normal DNA WGS/WES BAM (local or indexed URI).")
    raw_grp.add_argument("--rna-fastq-1", default=None, metavar="FASTQ", help="Tumor bulk RNA-seq read 1 FASTQ/FASTQ.gz.")
    raw_grp.add_argument("--rna-fastq-2", default=None, metavar="FASTQ", help="Tumor bulk RNA-seq read 2 FASTQ/FASTQ.gz.")
    raw_grp.add_argument("--rna-sra-url", default=None, metavar="SRA_URI", help="Tumor RNA-seq .sra file or AWS S3 Open Data SRA URL.")
    raw_grp.add_argument("--rna-bam", default=None, metavar="BAM_OR_URI", help="Aligned tumor RNA-seq BAM.")
    raw_grp.add_argument("--reference-fasta", default=None, metavar="FASTA", help="Optional reference genome FASTA override.")
    raw_grp.add_argument("--transcriptome-fasta", default=None, metavar="FASTA", help="Optional cDNA FASTA override for Kallisto/Salmon.")
    raw_grp.add_argument("--annotation-gtf", default=None, metavar="GTF", help="Gene annotation GTF (used by STAR and Arriba).")
    raw_grp.add_argument("--star-index", default=None, metavar="DIR", help="Pre-built STAR genomeDir (skips genomeGenerate).")

    existing_grp = parser.add_argument_group("Already-available Vaxrank inputs (skipped by presets)")
    existing_grp.add_argument("--existing-vcf", default=None, metavar="VCF", help="Existing somatic SNV/indel VCF.")
    existing_grp.add_argument("--existing-sv-vcf", default=None, metavar="VCF", help="Existing somatic SV VCF.")
    existing_grp.add_argument("--existing-germline-vcf", default=None, metavar="VCF", help="Existing matched germline VCF.")
    existing_grp.add_argument("--existing-rna-bam", default=None, metavar="BAM", help="Existing aligned tumor RNA BAM.")
    existing_grp.add_argument("--existing-mhc-alleles", default=None, help="Comma-separated MHC alleles already known.")
    existing_grp.add_argument("--existing-mhc-status", default=None, metavar="PATH", help="Existing mhc_allele_status JSON/TSV.")
    existing_grp.add_argument("--existing-gene-expression", default=None, metavar="PATH", help="Existing linear TPM gene expression table.")
    existing_grp.add_argument("--existing-clonality-input", default=None, metavar="PATH", help="Existing clonality/CN input file.")

    exec_grp = parser.add_argument_group("Workflow & execution backend (CPU-only)")
    exec_grp.add_argument(
        "--preset",
        default="auto",
        choices=list(PIPELINE_PRESETS),
        help="Named workflow preset (default: %(default)s; use 'openvax' for full SNV+SV+germline+RNA+MHC+TPM).",
    )
    exec_grp.add_argument(
        "--tools",
        default=None,
        help="Explicit comma-separated tool list overriding --preset (e.g. mutect2,manta,lilac,t1k-rna,salmon).",
    )
    exec_grp.add_argument(
        "--skip-tools",
        default=None,
        help="Comma-separated tool names to exclude from --preset (e.g. star,arriba).",
    )
    exec_grp.add_argument(
        "--backend",
        default="colab",
        choices=list(VALID_PIPELINE_BACKENDS),
        help="Execution backend via runplz or local Python (CPU-only; default: %(default)s).",
    )
    exec_grp.add_argument(
        "--output-dir",
        "-o",
        default=None,
        metavar="DIR",
        help="Output directory for prep plan, generated script, tool outputs, and assembled Vaxrank inputs.",
    )
    exec_grp.add_argument("--runplz-bin", default=None, metavar="PATH", help="Optional explicit path to the runplz executable.")
    exec_grp.add_argument("--max-runtime-seconds", type=int, default=5400, help="Maximum remote runtime in seconds (default: %(default)s).")
    exec_grp.add_argument("--no-high-mem", action="store_true", help="Do not request high-RAM CPU runtime on Colab.")
    return parser


def _format_tools_table() -> str:
    lines = ["Curated optional Vaxrank pipeline tools (all CPU-only):", ""]
    for spec in list_pipeline_tools():
        auto_tag = "auto" if spec.default_in_auto else "opt-in"
        produces = ", ".join(spec.produces)
        lines.append(
            f"  {spec.name:<18s} [{auto_tag:<6s} | {spec.species_support:<13s} | ~{spec.recommended_ram_gb:>2d}G] -> {produces}"
        )
        lines.append(f"                     {spec.display_name}: {spec.summary}")
    return "\n".join(lines) + "\n"


def _format_presets_table() -> str:
    lines = ["Curated Vaxrank pipeline presets (CPU-only):", ""]
    for preset in list_pipeline_presets():
        tools_str = ", ".join(preset.tools) if preset.tools else "(inferred from raw inputs)"
        lines.append(f"  {preset.name:<18s} (~{preset.recommended_ram_gb:>2d}G)  {preset.summary}")
        lines.append(f"                     tools: {tools_str}")
    return "\n".join(lines) + "\n"


def run(argv: list[str] | None = None, prog: str = "vaxrank prep") -> int:
    parser = _build_parser(prog=prog)
    argcomplete.autocomplete(parser)
    args = parser.parse_args(argv)

    if args.list_tools:
        if args.output_json:
            print(json.dumps([spec.to_dict() for spec in list_pipeline_tools()], indent=2))
        else:
            sys.stdout.write(_format_tools_table())
        return 0

    if args.list_presets:
        if args.output_json:
            print(json.dumps([p.to_dict() for p in list_pipeline_presets()], indent=2))
        else:
            sys.stdout.write(_format_presets_table())
        return 0

    if args.assemble_dir:
        assembled = assemble_vaxrank_inputs(
            args.assemble_dir,
            sample=args.sample,
            tumor_purity=args.tumor_purity,
        )
        if args.output_json:
            print(json.dumps(assembled.to_dict(), indent=2))
        else:
            print(f"Assembled Vaxrank inputs in {assembled.output_dir}:")
            if assembled.vcf_paths:
                print(f"  Somatic VCF(s): {', '.join(assembled.vcf_paths)}")
            if assembled.sv_vcf_path:
                print(f"  Somatic SV VCF: {assembled.sv_vcf_path}")
            if assembled.germline_vcf_path:
                print(f"  Germline VCF:   {assembled.germline_vcf_path}")
            if assembled.rna_bam_path:
                print(f"  RNA BAM:        {assembled.rna_bam_path}")
            if assembled.fusions_path:
                print(f"  RNA fusions:    {assembled.fusions_path}")
            if assembled.mhc_alleles:
                print(f"  MHC alleles ({len(assembled.mhc_alleles)}): {', '.join(assembled.mhc_alleles)}")
            if assembled.mhc_allele_status_path:
                print(f"  MHC status:     {assembled.mhc_allele_status_path}")
            if assembled.gene_expression_table_path:
                print(f"  Gene TPM table: {assembled.gene_expression_table_path}")
            if assembled.recommended_vaxrank_flags:
                print(f"  Vaxrank flags:  {shlex.join(assembled.recommended_vaxrank_flags)}")
            for warn in assembled.warnings:
                print(f"  Warning: {warn}", file=sys.stderr)
        return 0

    if not args.output_dir:
        parser.error("--output-dir is required unless --list-tools, --list-presets, or --assemble-dir is passed")

    existing_alleles = tuple(tok.strip() for tok in (args.existing_mhc_alleles or "").split(",") if tok.strip())
    skip_tools = tuple(tok.strip() for tok in (args.skip_tools or "").split(",") if tok.strip())

    inputs = PipelineInputs(
        sample=args.sample,
        species=args.species,
        genome_build=args.genome_build,
        tumor_dna_fastq_1=args.tumor_dna_fastq_1,
        tumor_dna_fastq_2=args.tumor_dna_fastq_2,
        normal_dna_fastq_1=args.normal_dna_fastq_1,
        normal_dna_fastq_2=args.normal_dna_fastq_2,
        tumor_dna_bam=args.tumor_dna_bam,
        normal_dna_bam=args.normal_dna_bam,
        rna_fastq_1=args.rna_fastq_1,
        rna_fastq_2=args.rna_fastq_2,
        rna_sra_url=args.rna_sra_url,
        rna_bam=args.rna_bam,
        reference_fasta=args.reference_fasta,
        transcriptome_fasta=args.transcriptome_fasta,
        annotation_gtf=args.annotation_gtf,
        star_index=args.star_index,
        long_reads=bool(args.long_reads),
        existing_vcf=args.existing_vcf,
        existing_sv_vcf=args.existing_sv_vcf,
        existing_germline_vcf=args.existing_germline_vcf,
        existing_rna_bam=args.existing_rna_bam,
        existing_mhc_alleles=existing_alleles,
        existing_mhc_status=args.existing_mhc_status,
        existing_gene_expression=args.existing_gene_expression,
        existing_clonality_input=args.existing_clonality_input,
        tumor_purity=args.tumor_purity,
    )

    try:
        plan = build_pipeline_plan(
            inputs,
            preset=args.preset,
            tools=args.tools,
            skip_tools=skip_tools,
            backend=args.backend,
            high_mem=not args.no_high_mem,
            max_runtime_seconds=args.max_runtime_seconds,
        )
        result = run_pipeline(
            plan,
            output_dir=Path(args.output_dir),
            execute=not args.dry_run,
            runplz_bin=args.runplz_bin,
        )
    except (ValueError, FileNotFoundError, RuntimeError) as exc:
        print(f"vaxrank prep: error: {exc}", file=sys.stderr)
        raise SystemExit(2) from exc

    if args.output_json:
        print(json.dumps(result.to_dict(), indent=2))
    else:
        print(f"Vaxrank pipeline ({plan.preset}) for {plan.inputs.sample} ({plan.backend}, CPU-only, ~{plan.recommended_ram_gb}G RAM):")
        for stage in plan.stages:
            print(f"  - {stage.tool:<18s} ({stage.display_name}): {stage.reason}")
        print(f"  Plan:    {result.plan_path}")
        print(f"  Script:  {result.script_path}")
        print(f"  Command: {shlex.join(result.command)}")
        if result.assembled is not None and result.assembled.recommended_vaxrank_flags:
            print(f"  Ready Vaxrank flags: {shlex.join(result.assembled.recommended_vaxrank_flags)}")
    return 0
