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

"""CLI handler for ``vaxrank prep``.

Plans, renders, executes (via ``runplz`` on CPU backends or locally), and
assembles curated optional input-preparation tools (Hartwig LILAC, T1K,
orthogonal MHC/APM BAF, LOHHLA, arcasHLA, Kallisto, Salmon) to generate
missing Vaxrank inputs (``--mhc-alleles``, ``--mhc-allele-status``,
``--gene-expression-table``).
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import shlex
import sys

import argcomplete

from ..prep import (
    VALID_PREP_BACKENDS,
    PrepInputs,
    assemble_vaxrank_inputs,
    build_prep_plan,
    list_prep_tools,
    run_prep,
)
from .help import HelpArgumentParser


def _build_parser(prog: str = "vaxrank prep") -> argparse.ArgumentParser:
    parser = HelpArgumentParser(
        prog=prog,
        description=(
            "Curated optional input-preparation pipeline to generate missing Vaxrank "
            "inputs (--mhc-alleles, --mhc-allele-status, --gene-expression-table) "
            "using LILAC, T1K, MHC-BAF, Kallisto, Salmon, LOHHLA, or arcasHLA, "
            "remotely on CPU backends via runplz or locally."
        ),
    )

    mode = parser.add_argument_group("Mode")
    mode.add_argument(
        "--list-tools",
        action="store_true",
        help="List all curated optional input-prep tools and exit.",
    )
    mode.add_argument(
        "--assemble-dir",
        default=None,
        metavar="DIR",
        help=(
            "Assemble existing tool outputs in DIR (e.g. from an earlier runplz job) "
            "into mhc_allele_status.json, mhc_alleles.txt, gene_expression.tsv, and "
            "vaxrank_inputs.json without running external tools."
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
        help="Reference genome build for DNA slicing/LILAC (GRCh37 or GRCh38; default: %(default)s).",
    )
    sample_grp.add_argument(
        "--tumor-purity",
        type=float,
        default=None,
        help="Optional tumor purity in [0.0, 1.0] recorded on bulk RNA MHC allele status.",
    )

    raw_grp = parser.add_argument_group("Raw sequencing inputs (local paths or HTTP/HTTPS/S3/GCS URIs)")
    raw_grp.add_argument(
        "--tumor-dna-bam",
        default=None,
        metavar="BAM_OR_URI",
        help="Tumor DNA WGS/WES BAM (local path or indexed HTTP/GCS/S3 URI).",
    )
    raw_grp.add_argument(
        "--normal-dna-bam",
        default=None,
        metavar="BAM_OR_URI",
        help="Matched normal DNA WGS/WES BAM (local path or indexed HTTP/GCS/S3 URI).",
    )
    raw_grp.add_argument(
        "--rna-fastq-1",
        default=None,
        metavar="FASTQ",
        help="Tumor bulk RNA-seq read 1 FASTQ/FASTQ.gz (local path or URI).",
    )
    raw_grp.add_argument(
        "--rna-fastq-2",
        default=None,
        metavar="FASTQ",
        help="Tumor bulk RNA-seq read 2 FASTQ/FASTQ.gz (optional paired-end mate).",
    )
    raw_grp.add_argument(
        "--rna-sra-url",
        default=None,
        metavar="SRA_URI",
        help="Tumor RNA-seq .sra file or AWS S3 Open Data SRA URL.",
    )
    raw_grp.add_argument(
        "--rna-bam",
        default=None,
        metavar="BAM_OR_URI",
        help="Aligned tumor RNA-seq BAM (local path or URI).",
    )
    raw_grp.add_argument(
        "--reference-fasta",
        default=None,
        metavar="FASTA",
        help="Optional reference genome FASTA override for LILAC / mhc-baf.",
    )
    raw_grp.add_argument(
        "--transcriptome-fasta",
        default=None,
        metavar="FASTA",
        help="Optional cDNA FASTA override for Kallisto / Salmon (required for non-human).",
    )

    existing_grp = parser.add_argument_group("Already-available Vaxrank inputs (skipped by auto planner)")
    existing_grp.add_argument(
        "--existing-mhc-alleles",
        default=None,
        help="Comma-separated MHC alleles already known (also used to speed up T1K RNA).",
    )
    existing_grp.add_argument(
        "--existing-mhc-status",
        default=None,
        metavar="PATH",
        help="Existing mhc_allele_status JSON/TSV (skips MHC status generation in auto mode).",
    )
    existing_grp.add_argument(
        "--existing-gene-expression",
        default=None,
        metavar="PATH",
        help="Existing gene expression TPM table (skips Kallisto/Salmon in auto mode).",
    )

    exec_grp = parser.add_argument_group("Execution & backend (CPU-only)")
    exec_grp.add_argument(
        "--tools",
        default="auto",
        help=(
            "Curated tools to run: 'auto' (default) or comma-separated tool names "
            "(e.g. lilac,mhc-baf,t1k-rna,kallisto or t1k-rna,salmon)."
        ),
    )
    exec_grp.add_argument(
        "--backend",
        default="colab",
        choices=list(VALID_PREP_BACKENDS),
        help="Execution backend via runplz or local Python (CPU-only; default: %(default)s).",
    )
    exec_grp.add_argument(
        "--output-dir",
        "-o",
        default=None,
        metavar="DIR",
        help="Output directory for prep plan, generated script, tool outputs, and assembled Vaxrank inputs.",
    )
    exec_grp.add_argument(
        "--runplz-bin",
        default=None,
        metavar="PATH",
        help="Optional explicit path to the runplz executable.",
    )
    exec_grp.add_argument(
        "--max-runtime-seconds",
        type=int,
        default=5400,
        help="Maximum remote runtime in seconds (default: %(default)s).",
    )
    exec_grp.add_argument(
        "--no-high-mem",
        action="store_true",
        help="Do not request high-RAM CPU runtime on Colab.",
    )
    return parser


def _format_tools_table() -> str:
    lines = ["Curated optional Vaxrank input-prep tools (all CPU-only):", ""]
    for spec in list_prep_tools():
        auto_tag = "auto" if spec.default_in_auto else "opt-in"
        produces = ", ".join(spec.produces)
        lines.append(
            f"  {spec.name:<10s} [{auto_tag:<6s} | {spec.species_support:<13s}] "
            f"-> {produces}"
        )
        lines.append(f"             {spec.display_name}: {spec.summary}")
    return "\n".join(lines) + "\n"


def run(argv: list[str] | None = None, prog: str = "vaxrank prep") -> int:
    parser = _build_parser(prog=prog)
    argcomplete.autocomplete(parser)
    args = parser.parse_args(argv)

    if args.list_tools:
        if args.output_json:
            print(json.dumps([spec.to_dict() for spec in list_prep_tools()], indent=2))
        else:
            sys.stdout.write(_format_tools_table())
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
            if assembled.mhc_alleles:
                print(f"  MHC alleles ({len(assembled.mhc_alleles)}): {', '.join(assembled.mhc_alleles)}")
            if assembled.mhc_allele_status_path:
                print(f"  MHC allele status: {assembled.mhc_allele_status_path}")
            if assembled.gene_expression_table_path:
                print(f"  Gene expression table: {assembled.gene_expression_table_path}")
            if assembled.recommended_vaxrank_flags:
                print(f"  Vaxrank flags: {shlex.join(assembled.recommended_vaxrank_flags)}")
            for warn in assembled.warnings:
                print(f"  Warning: {warn}", file=sys.stderr)
        return 0

    if not args.output_dir:
        parser.error("--output-dir is required unless --list-tools or --assemble-dir is passed")

    existing_alleles = tuple(
        tok.strip()
        for tok in (args.existing_mhc_alleles or "").split(",")
        if tok.strip()
    )
    inputs = PrepInputs(
        sample=args.sample,
        species=args.species,
        genome_build=args.genome_build,
        tumor_dna_bam=args.tumor_dna_bam,
        normal_dna_bam=args.normal_dna_bam,
        rna_fastq_1=args.rna_fastq_1,
        rna_fastq_2=args.rna_fastq_2,
        rna_sra_url=args.rna_sra_url,
        rna_bam=args.rna_bam,
        reference_fasta=args.reference_fasta,
        transcriptome_fasta=args.transcriptome_fasta,
        existing_mhc_alleles=existing_alleles,
        existing_mhc_status=args.existing_mhc_status,
        existing_gene_expression=args.existing_gene_expression,
        tumor_purity=args.tumor_purity,
    )

    try:
        plan = build_prep_plan(
            inputs,
            tools=args.tools,
            backend=args.backend,
            high_mem=not args.no_high_mem,
            max_runtime_seconds=args.max_runtime_seconds,
        )
        result = run_prep(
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
        print(f"Vaxrank prep plan for {plan.inputs.sample} ({plan.backend}, CPU-only):")
        for stage in plan.stages:
            print(f"  - {stage.tool:<10s} ({stage.display_name}): {stage.reason}")
        print(f"  Plan:   {result.plan_path}")
        print(f"  Script: {result.script_path}")
        print(f"  Command: {shlex.join(result.command)}")
        if result.assembled is not None and result.assembled.recommended_vaxrank_flags:
            print(f"  Ready Vaxrank flags: {shlex.join(result.assembled.recommended_vaxrank_flags)}")
    return 0
