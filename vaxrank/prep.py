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

"""Curated optional input-preparation pipeline for Vaxrank.

Generates missing Vaxrank inputs (``--mhc-alleles``, ``--mhc-allele-status``,
and ``--gene-expression-table``) from raw DNA BAMs and/or RNA FASTQs/SRA/BAMs
using curated bioinformatics tools (Hartwig LILAC, T1K, orthogonal MHC/APM BAF,
LOHHLA, arcasHLA, Kallisto, Salmon), executed remotely on CPU backends via
``runplz`` (Colab, Brev, GCP, AWS, Modal, SSH) or locally.

All heavy external bioinformatics binaries and ``runplz`` remain strictly
optional: importing ``vaxrank.prep`` uses only the Python standard library.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
import json
import logging
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
from typing import Any, Sequence

logger = logging.getLogger(__name__)

VALID_PREP_BACKENDS = ("colab", "brev", "gcp", "aws", "modal", "ssh", "local")
VALID_GENOME_BUILDS = ("GRCh37", "GRCh38")
VALID_VAXRANK_INPUTS = ("mhc_alleles", "mhc_allele_status", "gene_expression_table")

# Curated, tested upstream release URLs (CPU-only Linux binaries / resources).
TOOL_RESOURCE_URLS: dict[str, str] = {
    "lilac_jar": (
        "https://github.com/hartwigmedical/hmftools/releases/download/"
        "lilac-v2.0.1/lilac_v2.0.1.jar"
    ),
    "hmf_resources_tar": (
        "https://storage.googleapis.com/hmf-public/HMFtools-Resources/"
        "pipeline/oncoanalyser/3.1.0/pipeline-resources.hmftools.3_1_0-4.tar.gz"
    ),
    "grch37_fasta": (
        "https://storage.googleapis.com/hmf-public/HMFtools-Resources/"
        "ref_genome/37/Homo_sapiens.GRCh37.GATK.illumina.fasta"
    ),
    "grch38_fasta": (
        "https://storage.googleapis.com/hmf-public/HMFtools-Resources/"
        "ref_genome/38/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna"
    ),
    "t1k_repo": "https://github.com/mourisl/T1K.git",
    "t1k_tag": "v1.0.10",
    # Use plain HTTP for EBI because several cloud/Colab runtimes block port 443 to ftp.ebi.ac.uk.
    "imgt_hla_dat_zip": "http://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/hla.dat.zip",
    "kallisto_tar": (
        "https://github.com/pachterlab/kallisto/releases/download/"
        "v0.52.0/kallisto_linux-v0.52.0.tar.gz"
    ),
    "salmon_tar": (
        "https://github.com/COMBINE-lab/salmon/releases/download/"
        "v1.10.0/salmon-1.10.0_linux_x86_64.tar.gz"
    ),
    "sratoolkit_tar": (
        "https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/current/"
        "sratoolkit.current-ubuntu64.tar.gz"
    ),
    "ensembl_human_cdna_grch38": (
        "https://ftp.ensembl.org/pub/release-112/fasta/homo_sapiens/cdna/"
        "Homo_sapiens.GRCh38.cdna.all.fa.gz"
    ),
    "ensembl_human_cdna_grch37": (
        "https://ftp.ensembl.org/pub/grch37/release-112/fasta/homo_sapiens/cdna/"
        "Homo_sapiens.GRCh37.cdna.all.fa.gz"
    ),
}


@dataclass(frozen=True)
class PrepToolSpec:
    """Declarative specification for one curated optional input-prep tool."""

    name: str
    display_name: str
    category: str
    produces: tuple[str, ...]
    requires_any: tuple[tuple[str, ...], ...]
    preferred_inputs: tuple[str, ...] = field(default_factory=tuple)
    species_support: str = "human"
    default_in_auto: bool = False
    runtime_profile: str = "cpu"
    execution_order: int = 50
    summary: str = ""
    upstream_url: str = ""

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


PREP_TOOLS: dict[str, PrepToolSpec] = {
    "lilac": PrepToolSpec(
        name="lilac",
        display_name="Hartwig LILAC (v2.0.1)",
        category="mhc_typing_and_loh",
        produces=("mhc_alleles", "mhc_allele_status"),
        requires_any=(("tumor_dna_bam",), ("normal_dna_bam",)),
        preferred_inputs=("normal_dna_bam", "tumor_dna_bam"),
        species_support="human",
        default_in_auto=True,
        runtime_profile="cpu",
        execution_order=10,
        summary=(
            "Class I + II HLA typing, somatic HLA mutation detection, and allele "
            "fragment/CN support from sliced MHC DNA BAMs (HTTP/GCS/S3 or local)."
        ),
        upstream_url="https://github.com/hartwigmedical/hmftools/tree/master/lilac",
    ),
    "t1k-dna": PrepToolSpec(
        name="t1k-dna",
        display_name="T1K DNA (v1.0.10)",
        category="mhc_typing_and_loh",
        produces=("mhc_alleles", "mhc_allele_status"),
        requires_any=(("tumor_dna_bam",), ("normal_dna_bam",)),
        preferred_inputs=("normal_dna_bam", "tumor_dna_bam"),
        species_support="cross_species",
        default_in_auto=True,
        runtime_profile="cpu",
        execution_order=20,
        summary=(
            "Fast cross-species MHC genotyping and allele abundance from MHC-sliced "
            "DNA BAM reads (human HLA or custom cross-species MHC FASTA)."
        ),
        upstream_url="https://github.com/mourisl/T1K",
    ),
    "mhc-baf": PrepToolSpec(
        name="mhc-baf",
        display_name="Orthogonal MHC & APM Germline BAF/Depth Audit",
        category="mhc_dna_baf",
        produces=("mhc_allele_status",),
        requires_any=(("tumor_dna_bam", "normal_dna_bam"),),
        preferred_inputs=("tumor_dna_bam", "normal_dna_bam"),
        species_support="human",
        default_in_auto=True,
        runtime_profile="cpu",
        execution_order=25,
        summary=(
            "Joint tumor/normal bcftools pileup germline het-SNP BAF and depth ratio "
            "across chr6p MHC, flanking controls, and chr15q21 B2M."
        ),
        upstream_url="https://samtools.github.io/bcftools/",
    ),
    "lohhla": PrepToolSpec(
        name="lohhla",
        display_name="LOHHLA (opt-in DNA HLA LOH)",
        category="mhc_typing_and_loh",
        produces=("mhc_allele_status",),
        requires_any=(("tumor_dna_bam", "normal_dna_bam"),),
        preferred_inputs=("tumor_dna_bam", "normal_dna_bam"),
        species_support="human",
        default_in_auto=False,
        runtime_profile="cpu",
        execution_order=28,
        summary=(
            "Classic allele-specific HLA copy-number LOH caller emitting "
            "*.HLAlossPrediction_CI.tsv (opt-in; requires paired tumor/normal DNA)."
        ),
        upstream_url="https://bitbucket.org/mcgranahanlab/lohhla/",
    ),
    "t1k-rna": PrepToolSpec(
        name="t1k-rna",
        display_name="T1K RNA (v1.0.10)",
        category="mhc_rna_expression",
        produces=("mhc_alleles", "mhc_allele_status"),
        requires_any=(("rna_fastq_1",), ("rna_sra_url",), ("rna_bam",)),
        preferred_inputs=("rna_fastq_1", "rna_fastq_2"),
        species_support="cross_species",
        default_in_auto=True,
        runtime_profile="cpu",
        execution_order=30,
        summary=(
            "Bulk RNA-seq allele-specific MHC Class I/II + TAP1/TAP2 expression; "
            "filters index to DNA-typed patient alleles when available for speed."
        ),
        upstream_url="https://github.com/mourisl/T1K",
    ),
    "arcashla": PrepToolSpec(
        name="arcashla",
        display_name="arcasHLA (opt-in RNA HLA quant)",
        category="mhc_rna_expression",
        produces=("mhc_alleles", "mhc_allele_status"),
        requires_any=(("rna_bam",),),
        preferred_inputs=("rna_bam",),
        species_support="human",
        default_in_auto=False,
        runtime_profile="cpu",
        execution_order=35,
        summary=(
            "Human RNA-seq HLA genotyping and allele quantification from aligned "
            "RNA BAMs emitting *.quant.tsv (opt-in alternative to T1K RNA)."
        ),
        upstream_url="https://github.com/RabadanLab/arcasHLA",
    ),
    "kallisto": PrepToolSpec(
        name="kallisto",
        display_name="Kallisto (v0.52.0)",
        category="bulk_gene_expression",
        produces=("gene_expression_table",),
        requires_any=(("rna_fastq_1",), ("rna_sra_url",), ("rna_bam",)),
        preferred_inputs=("rna_fastq_1", "rna_fastq_2"),
        species_support="cross_species",
        default_in_auto=True,
        runtime_profile="cpu",
        execution_order=40,
        summary=(
            "Fast CPU pseudoalignment producing transcript abundance.tsv and rolled-up "
            "gene_expression.tsv (linear TPM) for Vaxrank --gene-expression-table."
        ),
        upstream_url="https://pachterlab.github.io/kallisto/",
    ),
    "salmon": PrepToolSpec(
        name="salmon",
        display_name="Salmon (v1.10.0, opt-in)",
        category="bulk_gene_expression",
        produces=("gene_expression_table",),
        requires_any=(("rna_fastq_1",), ("rna_sra_url",), ("rna_bam",)),
        preferred_inputs=("rna_fastq_1", "rna_fastq_2"),
        species_support="cross_species",
        default_in_auto=False,
        runtime_profile="cpu",
        execution_order=45,
        summary=(
            "Selective-alignment transcript quantification producing quant.sf and "
            "rolled-up gene_expression.tsv (linear TPM) for --gene-expression-table."
        ),
        upstream_url="https://combine-lab.github.io/salmon/",
    ),
}


@dataclass(frozen=True)
class PrepInputs:
    """Raw sequencing inputs and any already-available Vaxrank inputs."""

    sample: str = "patient"
    species: str = "human"
    genome_build: str = "GRCh38"
    tumor_dna_bam: str | None = None
    normal_dna_bam: str | None = None
    rna_fastq_1: str | None = None
    rna_fastq_2: str | None = None
    rna_sra_url: str | None = None
    rna_bam: str | None = None
    reference_fasta: str | None = None
    transcriptome_fasta: str | None = None
    existing_mhc_alleles: tuple[str, ...] = field(default_factory=tuple)
    existing_mhc_status: str | None = None
    existing_gene_expression: str | None = None
    tumor_purity: float | None = None

    def __post_init__(self) -> None:
        sample_clean = re.sub(r"[^A-Za-z0-9._-]+", "_", str(self.sample or "patient").strip())
        if not sample_clean:
            raise ValueError("sample name must be non-empty")
        object.__setattr__(self, "sample", sample_clean)

        sp = str(self.species or "human").strip().lower()
        if not sp:
            raise ValueError("species must be non-empty")
        object.__setattr__(self, "species", sp)

        build_raw = str(self.genome_build or "GRCh38").strip()
        build_map = {"grch37": "GRCh37", "hg19": "GRCh37", "b37": "GRCh37", "grch38": "GRCh38", "hg38": "GRCh38"}
        if build_raw.lower() in build_map:
            object.__setattr__(self, "genome_build", build_map[build_raw.lower()])
        else:
            object.__setattr__(self, "genome_build", build_raw)

        if self.tumor_purity is not None and not (0.0 <= float(self.tumor_purity) <= 1.0):
            raise ValueError(f"tumor_purity must be in [0.0, 1.0]; got {self.tumor_purity!r}")

    def available_raw_slots(self) -> set[str]:
        slots: set[str] = set()
        for name in (
            "tumor_dna_bam",
            "normal_dna_bam",
            "rna_fastq_1",
            "rna_fastq_2",
            "rna_sra_url",
            "rna_bam",
        ):
            if getattr(self, name):
                slots.add(name)
        return slots

    def missing_vaxrank_inputs(self) -> tuple[str, ...]:
        missing: list[str] = []
        if not self.existing_mhc_alleles:
            missing.append("mhc_alleles")
        if not self.existing_mhc_status:
            missing.append("mhc_allele_status")
        if not self.existing_gene_expression:
            missing.append("gene_expression_table")
        return tuple(missing)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class PrepStage:
    """One concrete tool stage scheduled in a :class:`PrepPlan`."""

    tool: str
    display_name: str
    category: str
    produces: tuple[str, ...]
    reason: str
    inputs_used: tuple[str, ...]

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class PrepPlan:
    """Resolved multi-stage input-preparation plan ready for execution."""

    inputs: PrepInputs
    stages: tuple[PrepStage, ...]
    missing_vaxrank_inputs: tuple[str, ...]
    backend: str = "colab"
    high_mem: bool = True
    max_runtime_seconds: int = 5400
    notes: tuple[str, ...] = field(default_factory=tuple)

    @property
    def tool_names(self) -> tuple[str, ...]:
        return tuple(stage.tool for stage in self.stages)

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": "vaxrank.prep_plan.v1",
            "backend": self.backend,
            "runtime_profile": "cpu",
            "high_mem": self.high_mem,
            "max_runtime_seconds": self.max_runtime_seconds,
            "missing_vaxrank_inputs": list(self.missing_vaxrank_inputs),
            "inputs": self.inputs.to_dict(),
            "stages": [stage.to_dict() for stage in self.stages],
            "notes": list(self.notes),
        }


@dataclass(frozen=True)
class AssembledVaxrankInputs:
    """Vaxrank-ready inputs assembled from curated prep tool outputs."""

    output_dir: str
    sample: str
    mhc_alleles: tuple[str, ...]
    mhc_alleles_path: str | None = None
    mhc_allele_status_path: str | None = None
    gene_expression_table_path: str | None = None
    manifest_path: str | None = None
    discovered_outputs: dict[str, list[str]] = field(default_factory=dict)
    recommended_vaxrank_flags: tuple[str, ...] = field(default_factory=tuple)
    warnings: tuple[str, ...] = field(default_factory=tuple)

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": "vaxrank.assembled_inputs.v1",
            "output_dir": self.output_dir,
            "sample": self.sample,
            "mhc_alleles": list(self.mhc_alleles),
            "mhc_alleles_path": self.mhc_alleles_path,
            "mhc_allele_status_path": self.mhc_allele_status_path,
            "gene_expression_table_path": self.gene_expression_table_path,
            "manifest_path": self.manifest_path,
            "discovered_outputs": self.discovered_outputs,
            "recommended_vaxrank_flags": list(self.recommended_vaxrank_flags),
            "warnings": list(self.warnings),
        }


@dataclass(frozen=True)
class PrepRunResult:
    """Result of generating (and optionally executing) a prep pipeline run."""

    plan: PrepPlan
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


def list_prep_tools() -> list[PrepToolSpec]:
    """Return all curated optional input-prep tools in deterministic execution order."""
    return sorted(PREP_TOOLS.values(), key=lambda spec: (spec.execution_order, spec.name))


def get_prep_tool(name: str) -> PrepToolSpec:
    """Look up a curated optional prep tool by canonical name.

    Parameters
    ----------
    name : str
        Tool identifier (e.g. ``"lilac"``, ``"t1k-rna"``, ``"kallisto"``,
        ``"salmon"``, ``"mhc-baf"``, ``"lohhla"``, ``"arcashla"``).

    Returns
    -------
    PrepToolSpec
    """
    key = str(name or "").strip().lower()
    if key not in PREP_TOOLS:
        valid = ", ".join(spec.name for spec in list_prep_tools())
        raise ValueError(f"Unknown prep tool {name!r}; choose from: {valid}")
    return PREP_TOOLS[key]


def tool_inputs_satisfied(spec: PrepToolSpec, available_slots: set[str]) -> tuple[str, ...] | None:
    """Return the first satisfied input-slot tuple for ``spec``, or ``None``."""
    for combo in spec.requires_any:
        if all(slot in available_slots for slot in combo):
            used = list(combo)
            for pref in spec.preferred_inputs:
                if pref in available_slots and pref not in used:
                    used.append(pref)
            return tuple(used)
    return None


def build_prep_plan(
    inputs: PrepInputs,
    *,
    tools: Sequence[str] | str | None = "auto",
    backend: str = "colab",
    high_mem: bool = True,
    max_runtime_seconds: int = 5400,
) -> PrepPlan:
    """Resolve raw inputs + missing Vaxrank inputs into an ordered :class:`PrepPlan`.

    Parameters
    ----------
    inputs : PrepInputs
        Raw DNA/RNA sources and any already-available Vaxrank inputs.
    tools : str or Sequence[str], optional
        ``"auto"`` (default) selects the curated tools needed to fill missing
        Vaxrank inputs from the provided raw data. Pass an explicit sequence
        (e.g. ``["lilac", "t1k-rna", "salmon"]``) to choose specific tools.
    backend : str, optional
        Execution backend: one of ``colab``, ``brev``, ``gcp``, ``aws``,
        ``modal``, ``ssh``, or ``local``. Always runs on CPU (no GPU requested).
    high_mem : bool, optional
        Request high-memory CPU runtime on Colab (with standard-RAM fallback).
    max_runtime_seconds : int, optional
        Remote job timeout in seconds (must be >= 60).

    Returns
    -------
    PrepPlan
    """
    backend_norm = str(backend or "colab").strip().lower()
    if backend_norm not in VALID_PREP_BACKENDS:
        raise ValueError(
            f"Unknown prep backend {backend!r}; choose from: {', '.join(VALID_PREP_BACKENDS)}"
        )
    if isinstance(max_runtime_seconds, bool) or not isinstance(max_runtime_seconds, int) or max_runtime_seconds < 60:
        raise ValueError("max_runtime_seconds must be an integer >= 60")

    available = inputs.available_raw_slots()
    missing = inputs.missing_vaxrank_inputs()
    is_human = inputs.species in ("human", "homo_sapiens", "homo sapiens", "hsapiens", "9606")
    notes: list[str] = []

    if tools is None or (isinstance(tools, str) and tools.strip().lower() == "auto"):
        selected_names: list[str] = []
        need_mhc = ("mhc_alleles" in missing) or ("mhc_allele_status" in missing)
        need_expr = "gene_expression_table" in missing
        has_dna = bool(available & {"tumor_dna_bam", "normal_dna_bam"})
        has_paired_dna = {"tumor_dna_bam", "normal_dna_bam"} <= available
        has_rna = bool(available & {"rna_fastq_1", "rna_sra_url", "rna_bam"})

        if need_mhc and has_dna:
            if is_human:
                selected_names.append("lilac")
                if has_paired_dna:
                    selected_names.append("mhc-baf")
            else:
                selected_names.append("t1k-dna")

        if need_mhc and has_rna:
            selected_names.append("t1k-rna")

        if need_expr and has_rna:
            selected_names.append("kallisto")

        if not selected_names:
            if not missing:
                raise ValueError(
                    "All target Vaxrank inputs (mhc_alleles, mhc_allele_status, "
                    "gene_expression_table) are already supplied; pass explicit --tools "
                    "if you want to regenerate them."
                )
            raise ValueError(
                f"No curated prep tools can run with the provided raw inputs "
                f"(available raw slots: {sorted(available) or 'none'}; "
                f"missing Vaxrank inputs: {list(missing)}). Supply at least one of "
                f"--tumor-dna-bam, --normal-dna-bam, --rna-fastq-1, --rna-sra-url, or --rna-bam."
            )
    else:
        if isinstance(tools, str):
            raw_list = [tok.strip() for tok in tools.split(",") if tok.strip()]
        else:
            raw_list = [str(tok).strip() for tok in tools if str(tok).strip()]
        if not raw_list:
            raise ValueError("tools must be 'auto' or a non-empty list of prep tool names")
        selected_names = list(dict.fromkeys(get_prep_tool(tok).name for tok in raw_list))

    # Validate every selected tool against species and required raw inputs (fail loudly).
    stages: list[PrepStage] = []
    ordered_specs = sorted(
        (get_prep_tool(name) for name in selected_names),
        key=lambda spec: (spec.execution_order, spec.name),
    )
    for spec in ordered_specs:
        if spec.species_support == "human" and not is_human:
            raise ValueError(
                f"Prep tool {spec.name!r} only supports human (HLA), not species={inputs.species!r}. "
                f"Use cross-species tools (t1k-dna, t1k-rna, kallisto, salmon) instead."
            )
        used = tool_inputs_satisfied(spec, available)
        if used is None:
            needed = " OR ".join(" + ".join(combo) for combo in spec.requires_any)
            raise ValueError(
                f"Prep tool {spec.name!r} requires ({needed}), but only "
                f"{sorted(available) or 'no raw inputs'} were supplied."
            )
        relevant_missing = [m for m in spec.produces if m in missing]
        if relevant_missing:
            reason = f"Generate missing {', '.join(relevant_missing)}"
        else:
            reason = f"Explicitly requested ({', '.join(spec.produces)})"
        stages.append(
            PrepStage(
                tool=spec.name,
                display_name=spec.display_name,
                category=spec.category,
                produces=spec.produces,
                reason=reason,
                inputs_used=used,
            )
        )

    if not is_human and inputs.transcriptome_fasta is None and any(
        s.tool in ("kallisto", "salmon") for s in stages
    ):
        raise ValueError(
            f"Non-human species {inputs.species!r} requires --transcriptome-fasta "
            f"when running kallisto or salmon."
        )

    if any(s.tool == "lilac" for s in stages) and inputs.genome_build not in VALID_GENOME_BUILDS:
        raise ValueError(
            f"LILAC requires genome_build in {VALID_GENOME_BUILDS}; got {inputs.genome_build!r}"
        )

    if any(s.tool == "t1k-rna" for s in stages) and (
        any(s.tool in ("lilac", "t1k-dna") for s in stages) or inputs.existing_mhc_alleles
    ):
        notes.append(
            "t1k-rna will restrict its RNA HLA reference to DNA-typed/supplied patient "
            "alleles so deep RNA-seq finishes quickly on CPU."
        )
    if backend_norm != "local":
        notes.append(
            f"Remote execution via runplz backend={backend_norm!r} uses CPU-only runtime (gpu=None)."
        )

    return PrepPlan(
        inputs=inputs,
        stages=tuple(stages),
        missing_vaxrank_inputs=missing,
        backend=backend_norm,
        high_mem=bool(high_mem),
        max_runtime_seconds=int(max_runtime_seconds),
        notes=tuple(notes),
    )


def render_runplz_script(plan: PrepPlan) -> str:
    """Render a standalone Python script runnable via ``runplz`` (CPU) or local Python.

    The script embeds the resolved :class:`PrepPlan` as JSON, installs only the
    system packages required by the scheduled stages, slices remote indexed BAMs
    over HTTP/GCS/S3 instead of downloading whole-genome files, runs the curated
    optional tools in deterministic order, rolls up Kallisto/Salmon transcript
    TPMs to gene level, and writes ``prep_manifest.json`` into the output dir.
    """
    tools = set(plan.tool_names)
    apt_pkgs: list[str] = ["curl", "unzip"]
    pip_pkgs: list[str] = []
    if tools & {"lilac", "t1k-dna", "mhc-baf", "lohhla", "arcashla"} or plan.inputs.rna_bam:
        apt_pkgs.append("samtools")
    if "mhc-baf" in tools:
        apt_pkgs.extend(["bcftools", "tabix"])
        pip_pkgs.append("pysam")
    if "lilac" in tools:
        apt_pkgs.append("default-jre-headless")
    if tools & {"t1k-dna", "t1k-rna"}:
        apt_pkgs.extend(["git", "build-essential", "zlib1g-dev", "perl"])
    if "arcashla" in tools:
        apt_pkgs.extend(["git", "bedtools", "pigz"])
    if "lohhla" in tools:
        apt_pkgs.extend(["git", "bedtools", "r-base"])

    apt_unique = list(dict.fromkeys(apt_pkgs))
    pip_unique = list(dict.fromkeys(pip_pkgs))
    plan_json = json.dumps(plan.to_dict(), indent=2, sort_keys=True)
    urls_json = json.dumps(TOOL_RESOURCE_URLS, indent=2, sort_keys=True)
    app_slug = re.sub(r"[^a-z0-9-]+", "-", f"vaxrank-prep-{plan.inputs.sample.lower()}").strip("-")
    if not app_slug:
        app_slug = "vaxrank-prep"

    pip_chain = (
        f"\n        .pip_install({', '.join(repr(p) for p in pip_unique)})"
        if pip_unique
        else ""
    )

    return f'''#!/usr/bin/env python3
"""Auto-generated Vaxrank curated input-prep pipeline (CPU-only).

Sample: {plan.inputs.sample}
Tools: {", ".join(plan.tool_names)}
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
import re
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
        .apt_install({", ".join(repr(p) for p in apt_unique)}){pip_chain}
    )


def run_cmd(cmd: list[str] | str, *, cwd: Path | None = None, check: bool = True) -> subprocess.CompletedProcess:
    print(f"[vaxrank-prep] $ {{cmd}}", flush=True)
    res = subprocess.run(cmd, cwd=str(cwd) if cwd else None, shell=isinstance(cmd, str))
    if check and res.returncode != 0:
        raise RuntimeError(f"Command failed (rc={{res.returncode}}): {{cmd}}")
    return res


def is_remote_uri(value: str | None) -> bool:
    if not value:
        return False
    return value.startswith(("http://", "https://", "ftp://", "s3://", "gs://"))


def download_file(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    # Use IPv4 (-4) so EBI/NCBI/GCS transfers work cleanly from Colab/cloud VMs.
    run_cmd(["curl", "-4", "-fL", "--retry", "4", "--retry-delay", "3", "-o", str(dest), url])
    return dest


def detect_bam_chr_prefix(bam_source: str, bai_local: Path | None = None) -> str:
    cmd = ["samtools", "idxstats", bam_source] if bai_local is None else ["samtools", "view", "-H", bam_source]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    for line in proc.stdout.splitlines():
        if line.startswith("@SQ") and "SN:chr6" in line:
            return "chr"
        if line.startswith("chr6\\t"):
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
        detected = detect_bam_chr_prefix(bam_source, bai_local)
        if detected or genome_build == "GRCh37":
            prefix = detected
    except Exception:
        pass

    if genome_build == "GRCh37":
        regions = [
            f"{{prefix}}6:20000000-21000000",
            f"{{prefix}}6:28000000-34000000",
            f"{{prefix}}6:45000000-46000000",
            f"{{prefix}}6:100000000-101000000",
            f"{{prefix}}15:44950000-45050000",
        ]
    else:
        regions = [
            f"{{prefix}}6:20000000-21000000",
            f"{{prefix}}6:28500000-33600000",
            f"{{prefix}}6:45000000-46000000",
            f"{{prefix}}6:100000000-101000000",
            f"{{prefix}}15:44650000-44800000",
        ]

    if bai_local is not None and bai_local.exists():
        res = run_cmd(
            ["samtools", "view", "-@", str(ncpu), "-b", "-o", str(out_bam), "-X", bam_source, str(bai_local), *regions],
            check=False,
        )
        if res.returncode != 0:
            run_cmd(["samtools", "view", "-@", str(ncpu), "-b", "-o", str(out_bam), bam_source, *regions])
    else:
        run_cmd(["samtools", "view", "-@", str(ncpu), "-b", "-o", str(out_bam), bam_source, *regions])
    run_cmd(["samtools", "index", "-@", str(ncpu), str(out_bam)])
    return out_bam


def ensure_reference_fasta(genome_build: str, custom_fasta: str | None, work: Path) -> Path:
    if custom_fasta:
        if is_remote_uri(custom_fasta):
            fa = download_file(custom_fasta, work / Path(custom_fasta).name)
            try:
                download_file(custom_fasta + ".fai", work / (Path(custom_fasta).name + ".fai"))
            except Exception:
                run_cmd(["samtools", "faidx", str(fa)])
            return fa
        return Path(custom_fasta)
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
        run_cmd([
            "git", "clone", "--depth", "1", "--branch", RESOURCE_URLS["t1k_tag"],
            RESOURCE_URLS["t1k_repo"], str(t1k_dir),
        ])
        run_cmd(["make", f"-j{{ncpu}}"], cwd=t1k_dir)

    hlaidx = work / "hlaidx"
    if not (hlaidx / "hlaidx_dna_seq.fa").exists() or not (hlaidx / "hlaidx_rna_seq.fa").exists():
        hlaidx.mkdir(parents=True, exist_ok=True)
        dat_zip = download_file(RESOURCE_URLS["imgt_hla_dat_zip"], work / "hla.dat.zip")
        run_cmd(["unzip", "-o", str(dat_zip), "-d", str(work)])
        run_cmd(
            ["perl", str(t1k_dir / "t1k-build.pl"), "-o", str(hlaidx), "--prefix", "hlaidx", "-d", str(work / "hla.dat")],
            cwd=work,
        )
    return t1k_dir, hlaidx


def materialize_rna_fastqs(inputs: dict, work: Path, ncpu: int) -> tuple[Path, Path | None]:
    fq1 = inputs.get("rna_fastq_1")
    fq2 = inputs.get("rna_fastq_2")
    sra_url = inputs.get("rna_sra_url")
    rna_bam = inputs.get("rna_bam")

    if fq1:
        r1 = download_file(fq1, work / Path(fq1).name) if is_remote_uri(fq1) else Path(fq1)
        r2 = None
        if fq2:
            r2 = download_file(fq2, work / Path(fq2).name) if is_remote_uri(fq2) else Path(fq2)
        return r1, r2

    if sra_url:
        sra_file = download_file(sra_url, work / "rna_input.sra") if is_remote_uri(sra_url) else Path(sra_url)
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

    if rna_bam:
        bam_local = download_file(rna_bam, work / Path(rna_bam).name) if is_remote_uri(rna_bam) else Path(rna_bam)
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
    # Always include TAP1/TAP2 alongside patient MHC alleles so T1K RNA captures APM expression.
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
            header = line[1:].strip()
            parts = header.split()
            tx_id = parts[0]
            gene_id = ""
            gene_sym = ""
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


def rollup_quant_to_gene_tsv(
    quant_path: Path,
    tx_to_gene: dict[str, tuple[str, str]],
    out_tsv: Path,
    *,
    id_col: str,
    tpm_col: str,
) -> Path:
    gene_tpm: dict[tuple[str, str], float] = defaultdict(float)
    with open(quant_path, encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\\t")
        for row in reader:
            tx = (row.get(id_col) or "").strip()
            tpm_raw = row.get(tpm_col)
            if not tx or tpm_raw is None:
                continue
            try:
                tpm = float(tpm_raw)
            except ValueError:
                continue
            gene_info = tx_to_gene.get(tx) or tx_to_gene.get(tx.split(".", 1)[0])
            if gene_info:
                gene_tpm[gene_info] += tpm
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_tsv, "w", encoding="utf-8", newline="") as oh:
        writer = csv.writer(oh, delimiter="\\t")
        writer.writerow(["gene_id", "gene_symbol", "tpm"])
        for (gid, sym), val in sorted(gene_tpm.items()):
            writer.writerow([gid, sym, f"{{val:.6f}}"])
    return out_tsv


def execute_prep_pipeline(out_dir: Path, work_dir: Path) -> dict:
    t0 = time.time()
    out_dir.mkdir(parents=True, exist_ok=True)
    work_dir.mkdir(parents=True, exist_ok=True)
    ncpu = max(1, os.cpu_count() or 2)

    inputs = PLAN["inputs"]
    sample = inputs["sample"]
    genome_build = inputs["genome_build"]
    stages = [s["tool"] for s in PLAN["stages"]]

    manifest: dict = {{
        "schema": "vaxrank.prep_manifest.v1",
        "sample": sample,
        "genome_build": genome_build,
        "ncpu": ncpu,
        "stages": {{}},
    }}

    norm_slice: Path | None = None
    tum_slice: Path | None = None
    ref_fa: Path | None = None
    discovered_alleles: list[str] = list(inputs.get("existing_mhc_alleles") or [])

    if any(t in stages for t in ("lilac", "t1k-dna", "mhc-baf", "lohhla")):
        if inputs.get("normal_dna_bam"):
            norm_slice = slice_dna_bam(inputs["normal_dna_bam"], f"{{sample}}_normal", genome_build, work_dir, ncpu)
        if inputs.get("tumor_dna_bam"):
            tum_slice = slice_dna_bam(inputs["tumor_dna_bam"], f"{{sample}}_tumor", genome_build, work_dir, ncpu)

    # 1. Hartwig LILAC
    if "lilac" in stages:
        st_t0 = time.time()
        try:
            ref_fa = ensure_reference_fasta(genome_build, inputs.get("reference_fasta"), work_dir)
            lilac_jar = download_file(RESOURCE_URLS["lilac_jar"], work_dir / "lilac_v2.0.1.jar")
            hmf_dir = work_dir / "hmf_lilac_res"
            hmf_dir.mkdir(exist_ok=True)
            run_cmd(
                f"curl -4 -fLs {{RESOURCE_URLS['hmf_resources_tar']}} | tar -xz --wildcards -C {{hmf_dir}} '*lilac*'"
            )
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
                # Tumor-only mode: pass tumor as reference_bam if LILAC requires reference_bam
                cmd.extend(["-reference_bam", str(tum_slice)])
            run_cmd(cmd)
            lilac_tsv = lilac_out / f"{{sample}}.lilac.tsv"
            for a in parse_lilac_alleles(lilac_tsv):
                if a not in discovered_alleles:
                    discovered_alleles.append(a)
            manifest["stages"]["lilac"] = {{
                "status": "ok",
                "elapsed_s": round(time.time() - st_t0, 1),
                "outputs": [str(p.relative_to(out_dir)) for p in sorted(lilac_out.glob("*.tsv"))],
            }}
        except Exception as exc:
            manifest["stages"]["lilac"] = {{"status": "error", "error": f"{{exc}}\\n{{traceback.format_exc()}}"}}

    # 2. T1K DNA
    if "t1k-dna" in stages:
        st_t0 = time.time()
        try:
            t1k_dir, hlaidx = ensure_t1k(work_dir, ncpu)
            t1k_dna_out = out_dir / "t1k_dna"
            t1k_dna_out.mkdir(exist_ok=True)
            produced: list[str] = []
            for label, bam_p in [(f"{{sample}}_normal_dna", norm_slice), (f"{{sample}}_tumor_dna", tum_slice)]:
                if bam_p is None:
                    continue
                nsort = work_dir / f"{{label}}.nsort.bam"
                r1 = work_dir / f"{{label}}_1.fq.gz"
                r2 = work_dir / f"{{label}}_2.fq.gz"
                run_cmd(["samtools", "sort", "-n", "-@", str(ncpu), "-o", str(nsort), str(bam_p)])
                run_cmd(["samtools", "fastq", "-@", str(ncpu), "-1", str(r1), "-2", str(r2), "-0", "/dev/null", "-s", "/dev/null", "-n", str(nsort)])
                run_cmd([
                    str(t1k_dir / "run-t1k"),
                    "-1", str(r1), "-2", str(r2),
                    "--preset", "hla-wgs",
                    "-f", str(hlaidx / "hlaidx_dna_seq.fa"),
                    "-t", str(ncpu),
                    "-o", label,
                    "--od", str(t1k_dna_out),
                ])
                gt = t1k_dna_out / f"{{label}}_genotype.tsv"
                if gt.exists():
                    produced.append(str(gt.relative_to(out_dir)))
            manifest["stages"]["t1k-dna"] = {{
                "status": "ok",
                "elapsed_s": round(time.time() - st_t0, 1),
                "outputs": produced,
            }}
        except Exception as exc:
            manifest["stages"]["t1k-dna"] = {{"status": "error", "error": f"{{exc}}\\n{{traceback.format_exc()}}"}}

    # 3. Orthogonal MHC & B2M BAF/depth audit
    if "mhc-baf" in stages and norm_slice is not None and tum_slice is not None:
        st_t0 = time.time()
        try:
            import pysam

            if ref_fa is None:
                ref_fa = ensure_reference_fasta(genome_build, inputs.get("reference_fasta"), work_dir)
            joint_vcf = work_dir / "mhc_apm_joint.vcf.gz"
            run_cmd(
                f"bcftools mpileup -f {{ref_fa}} -q 20 -Q 20 -a FORMAT/AD,FORMAT/DP -Ou "
                f"{{norm_slice}} {{tum_slice}} | bcftools call -mv -Oz -o {{joint_vcf}} && tabix -p vcf {{joint_vcf}}"
            )
            prefix = detect_bam_chr_prefix(str(norm_slice))
            baf_windows = (
                {{
                    "chr6p_MHC": (f"{{prefix}}6", 28_000_000, 34_000_000),
                    "chr6p_HLA_ClassI": (f"{{prefix}}6", 29_800_000, 31_500_000),
                    "chr6p_control": (f"{{prefix}}6", 45_000_000, 46_000_000),
                    "chr6q_control": (f"{{prefix}}6", 100_000_000, 101_000_000),
                    "chr15q_B2M": (f"{{prefix}}15", 44_950_000, 45_050_000),
                }}
                if genome_build == "GRCh37"
                else {{
                    "chr6p_MHC": (f"{{prefix}}6", 28_500_000, 33_600_000),
                    "chr6p_HLA_ClassI": (f"{{prefix}}6", 29_900_000, 31_400_000),
                    "chr6p_control": (f"{{prefix}}6", 45_000_000, 46_000_000),
                    "chr6q_control": (f"{{prefix}}6", 100_000_000, 101_000_000),
                    "chr15q_B2M": (f"{{prefix}}15", 44_650_000, 44_800_000),
                }}
            )
            baf_summary: dict = {{}}
            vf = pysam.VariantFile(str(joint_vcf))
            for label, (chrom, start, end) in baf_windows.items():
                minor_bafs: list[float] = []
                for rec in vf.fetch(chrom, start, end):
                    if len(rec.ref) != 1 or not rec.alts or any(len(a) != 1 for a in rec.alts):
                        continue
                    s_n, s_t = rec.samples[0], rec.samples[1]
                    ad_n = s_n.get("AD")
                    ad_t = s_t.get("AD")
                    if not ad_n or not ad_t or len(ad_n) < 2 or len(ad_t) < 2:
                        continue
                    dp_n = ad_n[0] + ad_n[1]
                    dp_t = ad_t[0] + ad_t[1]
                    if dp_n < 15 or dp_t < 15:
                        continue
                    vaf_n = ad_n[1] / dp_n
                    if 0.30 <= vaf_n <= 0.70:
                        vaf_t = ad_t[1] / dp_t
                        minor_bafs.append(min(vaf_t, 1.0 - vaf_t))
                baf_summary[label] = {{
                    "n_germline_het_snps": len(minor_bafs),
                    "median_minor_baf": round(statistics.median(minor_bafs), 4) if minor_bafs else None,
                    "frac_near_loh_le_0.10": (
                        round(sum(1 for b in minor_bafs if b <= 0.10) / len(minor_bafs), 4)
                        if minor_bafs else None
                    ),
                }}
            baf_path = out_dir / "mhc_baf_audit.json"
            baf_path.write_text(json.dumps(baf_summary, indent=2), encoding="utf-8")
            manifest["stages"]["mhc-baf"] = {{
                "status": "ok",
                "elapsed_s": round(time.time() - st_t0, 1),
                "outputs": [str(baf_path.relative_to(out_dir))],
            }}
        except Exception as exc:
            manifest["stages"]["mhc-baf"] = {{"status": "error", "error": f"{{exc}}\\n{{traceback.format_exc()}}"}}

    # 4. Materialize RNA FASTQs once for RNA stages (T1K RNA, Kallisto, Salmon)
    rna_r1: Path | None = None
    rna_r2: Path | None = None
    if any(t in stages for t in ("t1k-rna", "kallisto", "salmon")):
        rna_r1, rna_r2 = materialize_rna_fastqs(inputs, work_dir, ncpu)

    # 5. T1K RNA
    if "t1k-rna" in stages and rna_r1 is not None:
        st_t0 = time.time()
        try:
            t1k_dir, hlaidx = ensure_t1k(work_dir, ncpu)
            ref_rna_fa = hlaidx / "hlaidx_rna_seq.fa"
            if discovered_alleles:
                personal_fa = work_dir / f"{{sample}}_personal_hla_rna.fa"
                n_kept = filter_hla_fasta_by_prefixes(ref_rna_fa, personal_fa, discovered_alleles)
                if n_kept > 0:
                    ref_rna_fa = personal_fa
            t1k_rna_out = out_dir / "t1k_rna"
            t1k_rna_out.mkdir(exist_ok=True)
            cmd = [str(t1k_dir / "run-t1k"), "-1", str(rna_r1)]
            if rna_r2 is not None:
                cmd.extend(["-2", str(rna_r2)])
            cmd.extend([
                "--preset", "hla",
                "-f", str(ref_rna_fa),
                "-t", str(ncpu),
                "-o", f"{{sample}}_rna",
                "--od", str(t1k_rna_out),
            ])
            run_cmd(cmd)
            gt = t1k_rna_out / f"{{sample}}_rna_genotype.tsv"
            manifest["stages"]["t1k-rna"] = {{
                "status": "ok",
                "elapsed_s": round(time.time() - st_t0, 1),
                "outputs": [str(gt.relative_to(out_dir))] if gt.exists() else [],
            }}
        except Exception as exc:
            manifest["stages"]["t1k-rna"] = {{"status": "error", "error": f"{{exc}}\\n{{traceback.format_exc()}}"}}

    # 6. Kallisto / Salmon bulk transcriptome quantification -> gene_expression.tsv
    cdna_fa: Path | None = None
    tx_to_gene: dict[str, tuple[str, str]] = {{}}
    if any(t in stages for t in ("kallisto", "salmon")) and rna_r1 is not None:
        custom_cdna = inputs.get("transcriptome_fasta")
        if custom_cdna:
            cdna_fa = download_file(custom_cdna, work_dir / Path(custom_cdna).name) if is_remote_uri(custom_cdna) else Path(custom_cdna)
        else:
            cdna_url = (
                RESOURCE_URLS["ensembl_human_cdna_grch37"]
                if genome_build == "GRCh37"
                else RESOURCE_URLS["ensembl_human_cdna_grch38"]
            )
            cdna_fa = download_file(cdna_url, work_dir / Path(cdna_url).name)
        tx_to_gene = parse_cdna_tx_to_gene(cdna_fa)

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
            manifest["stages"]["kallisto"] = {{
                "status": "ok",
                "elapsed_s": round(time.time() - st_t0, 1),
                "outputs": [
                    str(p.relative_to(out_dir))
                    for p in (abund, gene_tsv)
                    if p.is_file()
                ],
            }}
        except Exception as exc:
            manifest["stages"]["kallisto"] = {{"status": "error", "error": f"{{exc}}\\n{{traceback.format_exc()}}"}}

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
            manifest["stages"]["salmon"] = {{
                "status": "ok",
                "elapsed_s": round(time.time() - st_t0, 1),
                "outputs": [
                    str(p.relative_to(out_dir))
                    for p in (quant_sf, gene_tsv)
                    if p.is_file()
                ],
            }}
        except Exception as exc:
            manifest["stages"]["salmon"] = {{"status": "error", "error": f"{{exc}}\\n{{traceback.format_exc()}}"}}

    # 7. Opt-in arcasHLA / LOHHLA placeholders (only invoked when explicitly selected)
    if "arcashla" in stages and inputs.get("rna_bam"):
        st_t0 = time.time()
        try:
            arcas_dir = work_dir / "arcasHLA"
            if not arcas_dir.exists():
                run_cmd(["git", "clone", "--depth", "1", "https://github.com/RabadanLab/arcasHLA.git", str(arcas_dir)])
            arcas_out = out_dir / "arcashla"
            arcas_out.mkdir(exist_ok=True)
            bam_in = download_file(inputs["rna_bam"], work_dir / Path(inputs["rna_bam"]).name) if is_remote_uri(inputs["rna_bam"]) else Path(inputs["rna_bam"])
            run_cmd([str(arcas_dir / "arcasHLA"), "extract", str(bam_in), "-o", str(work_dir), "-t", str(ncpu)])
            fqs = sorted(work_dir.glob("*.extracted.*.fq.gz"))
            run_cmd([str(arcas_dir / "arcasHLA"), "genotype", *[str(f) for f in fqs], "-o", str(arcas_out), "-t", str(ncpu)])
            run_cmd([str(arcas_dir / "arcasHLA"), "quant", "--ref", str(arcas_out), *[str(f) for f in fqs], "-o", str(arcas_out), "-t", str(ncpu)])
            manifest["stages"]["arcashla"] = {{
                "status": "ok",
                "elapsed_s": round(time.time() - st_t0, 1),
                "outputs": [str(p.relative_to(out_dir)) for p in sorted(arcas_out.glob("*.tsv"))],
            }}
        except Exception as exc:
            manifest["stages"]["arcashla"] = {{"status": "error", "error": f"{{exc}}\\n{{traceback.format_exc()}}"}}

    if "lohhla" in stages and norm_slice is not None and tum_slice is not None:
        manifest["stages"]["lohhla"] = {{
            "status": "needs_container",
            "note": "LOHHLA requires the McGranahan lab R/jellyfish/novoalign environment; supply its *.HLAlossPrediction_CI.tsv to `vaxrank prep --assemble-dir`.",
        }}

    manifest["elapsed_s"] = round(time.time() - t0, 1)
    (out_dir / "prep_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return manifest


if HAS_RUNPLZ:
    @app.function(image=image, gpu=None, timeout={plan.max_runtime_seconds!r})
    def run_prep_remote() -> dict:
        out_dir = Path(os.environ.get("RUNPLZ_OUT", "/content/out"))
        work_dir = Path("/content/vaxrank_prep_work")
        return execute_prep_pipeline(out_dir, work_dir)

    @app.local_entrypoint()
    def main() -> None:
        run_prep_remote.remote()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run Vaxrank curated input-prep pipeline locally.")
    parser.add_argument("--output-dir", required=True, help="Directory for prep outputs.")
    parser.add_argument("--work-dir", default=None, help="Scratch working directory.")
    ns = parser.parse_args()
    out_p = Path(ns.output_dir).expanduser().resolve()
    work_p = Path(ns.work_dir).expanduser().resolve() if ns.work_dir else (out_p / "_work")
    result = execute_prep_pipeline(out_p, work_p)
    print(json.dumps(result, indent=2))
'''


def build_prep_command(
    script_path: str | Path,
    *,
    output_dir: str | Path,
    backend: str = "colab",
    runplz_bin: str | None = None,
) -> tuple[str, ...]:
    """Return the argv tuple used to execute a rendered prep script."""
    script_str = str(Path(script_path))
    out_str = str(Path(output_dir))
    backend_norm = str(backend or "colab").strip().lower()
    if backend_norm not in VALID_PREP_BACKENDS:
        raise ValueError(
            f"Unknown prep backend {backend!r}; choose from: {', '.join(VALID_PREP_BACKENDS)}"
        )
    if backend_norm == "local":
        return (sys.executable, script_str, "--output-dir", out_str)
    exe = runplz_bin or os.environ.get("VAXRANK_RUNPLZ_BIN") or shutil.which("runplz") or "runplz"
    return (exe, "--outputs-dir", out_str, backend_norm, script_str)


def discover_prep_tool_outputs(output_dir: str | Path) -> dict[str, list[Path]]:
    """Scan ``output_dir`` for curated prep tool outputs (LILAC, T1K, LOHHLA,
    arcasHLA, MHC-BAF, Kallisto, Salmon, and rolled-up gene expression)."""
    root = Path(output_dir).expanduser().resolve()
    if not root.exists():
        raise FileNotFoundError(f"Prep output directory not found: {root}")

    found: dict[str, list[Path]] = {
        "lilac": [],
        "t1k_dna": [],
        "t1k_rna": [],
        "lohhla": [],
        "arcashla": [],
        "mhc_baf": [],
        "gene_expression": [],
        "kallisto": [],
        "salmon": [],
    }
    for path in sorted(root.rglob("*")):
        if not path.is_file():
            continue
        name_l = path.name.lower()
        rel_l = str(path.relative_to(root)).lower()
        if name_l.endswith(".lilac.tsv"):
            found["lilac"].append(path)
        elif "hlalossprediction" in name_l and name_l.endswith((".tsv", ".txt", ".csv")):
            found["lohhla"].append(path)
        elif name_l.endswith(".quant.tsv") and "arcas" in rel_l:
            found["arcashla"].append(path)
        elif name_l.endswith("_genotype.tsv") or name_l.endswith("_expression.tsv"):
            if "rna" in rel_l:
                found["t1k_rna"].append(path)
            elif "dna" in rel_l:
                found["t1k_dna"].append(path)
            else:
                found["t1k_rna"].append(path)
        elif name_l == "mhc_baf_audit.json":
            found["mhc_baf"].append(path)
        elif name_l in ("gene_expression.tsv", "gene_expression.csv"):
            found["gene_expression"].append(path)
        elif name_l == "abundance.tsv" and "hla_allele" not in rel_l:
            found["kallisto"].append(path)
        elif name_l == "quant.sf":
            found["salmon"].append(path)
    return found


def assemble_vaxrank_inputs(
    output_dir: str | Path,
    *,
    sample: str = "patient",
    tumor_purity: float | None = None,
    genome=None,
) -> AssembledVaxrankInputs:
    """Assemble tool outputs under ``output_dir`` into canonical Vaxrank inputs.

    Merges DNA MHC callers (LILAC, LOHHLA, T1K DNA) and RNA MHC callers
    (T1K RNA, arcasHLA) into ``mhc_allele_status.json``, extracts the canonical
    ``mhcgnomes`` patient allele list into ``mhc_alleles.txt``, rolls up any
    transcript-level Kallisto/Salmon TPM table into ``gene_expression.tsv``
    when needed, and writes ``vaxrank_inputs.json`` with ready-to-run CLI flags.
    """
    from .mhc_allele_status import merge_mhc_allele_status_bundles
    from .mhc_expression import load_mhc_status_from_tool
    from .proxy_expression import rollup_transcript_tpm_to_gene

    root = Path(output_dir).expanduser().resolve()
    discovered = discover_prep_tool_outputs(root)
    warnings_list: list[str] = []

    merged_bundle = None
    # Load DNA MHC status first, then layer RNA MHC allele expression on top.
    for path in discovered["lilac"]:
        b = load_mhc_status_from_tool(path, "lilac", tumor_purity=tumor_purity)
        merged_bundle = merge_mhc_allele_status_bundles(merged_bundle, b)
    for path in discovered["lohhla"]:
        b = load_mhc_status_from_tool(path, "lohhla", tumor_purity=tumor_purity)
        merged_bundle = merge_mhc_allele_status_bundles(merged_bundle, b)
    # Only ingest T1K DNA as fallback if no LILAC/LOHHLA DNA allele records were present
    # (T1K DNA outputs abundance, which would otherwise overwrite bulk_rna_tpm).
    if merged_bundle is None and discovered["t1k_dna"]:
        # Prefer tumor DNA genotype if present, else first
        dna_paths = sorted(
            discovered["t1k_dna"],
            key=lambda p: (0 if "tumor" in p.name.lower() else 1, p.name),
        )
        t1k_dna_bundle = load_mhc_status_from_tool(dna_paths[0], "t1k")
        # Clear RNA-axis fields since this came from DNA WGS
        from dataclasses import replace as dc_replace
        from .mhc_allele_status import MHCAlleleStatusBundle

        dna_only_alleles = tuple(
            dc_replace(
                rec,
                bulk_rna_tpm=None,
                bulk_rna_allele_ratio=None,
                assay_source="T1K_DNA",
                notes="T1K DNA genotyping",
            )
            for rec in t1k_dna_bundle.alleles
        )
        merged_bundle = MHCAlleleStatusBundle(
            alleles=dna_only_alleles,
            source_path=t1k_dna_bundle.source_path,
        )

    for path in discovered["t1k_rna"]:
        b = load_mhc_status_from_tool(path, "t1k", tumor_purity=tumor_purity)
        merged_bundle = merge_mhc_allele_status_bundles(merged_bundle, b)
    for path in discovered["arcashla"]:
        b = load_mhc_status_from_tool(path, "arcashla", tumor_purity=tumor_purity)
        merged_bundle = merge_mhc_allele_status_bundles(merged_bundle, b)

    mhc_status_path: Path | None = None
    mhc_alleles_path: Path | None = None
    alleles_out: list[str] = []

    if merged_bundle is not None and not merged_bundle.is_empty():
        mhc_status_path = root / "mhc_allele_status.json"
        mhc_status_path.write_text(
            json.dumps(merged_bundle.to_dict(), indent=2),
            encoding="utf-8",
        )
        alleles_out = sorted({rec.allele for rec in merged_bundle.alleles})
        if alleles_out:
            mhc_alleles_path = root / "mhc_alleles.txt"
            mhc_alleles_path.write_text("\n".join(alleles_out) + "\n", encoding="utf-8")

    gene_expr_path: Path | None = None
    if discovered["gene_expression"]:
        gene_expr_path = discovered["gene_expression"][0]
    else:
        raw_quant = (
            discovered["kallisto"][0]
            if discovered["kallisto"]
            else (discovered["salmon"][0] if discovered["salmon"] else None)
        )
        if raw_quant is not None:
            candidate_gene_tsv = root / "gene_expression.tsv"
            try:
                gene_expr_path = rollup_transcript_tpm_to_gene(
                    raw_quant,
                    candidate_gene_tsv,
                    genome=genome,
                )
            except Exception as exc:
                warnings_list.append(
                    f"Could not roll up {raw_quant.name} to gene-level TPM automatically: {exc}"
                )

    flags: list[str] = []
    if mhc_alleles_path is not None:
        flags.extend(["--mhc-alleles-file", str(mhc_alleles_path)])
    if mhc_status_path is not None:
        flags.extend(["--mhc-allele-status", str(mhc_status_path)])
    if gene_expr_path is not None:
        flags.extend(["--gene-expression-table", str(gene_expr_path)])

    manifest_path = root / "vaxrank_inputs.json"
    result = AssembledVaxrankInputs(
        output_dir=str(root),
        sample=sample,
        mhc_alleles=tuple(alleles_out),
        mhc_alleles_path=str(mhc_alleles_path) if mhc_alleles_path else None,
        mhc_allele_status_path=str(mhc_status_path) if mhc_status_path else None,
        gene_expression_table_path=str(gene_expr_path) if gene_expr_path else None,
        manifest_path=str(manifest_path),
        discovered_outputs={
            key: [str(p.relative_to(root)) for p in paths]
            for key, paths in discovered.items()
            if paths
        },
        recommended_vaxrank_flags=tuple(flags),
        warnings=tuple(warnings_list),
    )
    manifest_path.write_text(json.dumps(result.to_dict(), indent=2), encoding="utf-8")
    return result


def run_prep(
    plan: PrepPlan,
    *,
    output_dir: str | Path,
    execute: bool = True,
    runplz_bin: str | None = None,
    genome=None,
) -> PrepRunResult:
    """Write the prep script & plan into ``output_dir`` and optionally execute it.

    Parameters
    ----------
    plan : PrepPlan
        Resolved plan produced by :func:`build_prep_plan`.
    output_dir : str or Path
        Directory where ``prep_plan.json``, ``prep_pipeline.py``, remote
        outputs, and assembled Vaxrank inputs are written.
    execute : bool, optional
        If ``False`` (dry-run), writes ``prep_plan.json`` and
        ``prep_pipeline.py`` and returns the exact ``runplz``/local command
        without launching it.
    runplz_bin : str, optional
        Explicit path to the ``runplz`` executable for remote backends.
    genome : pyensembl.Genome, optional
        Optional reference genome passed to :func:`assemble_vaxrank_inputs` if
        transcript-to-gene TPM roll-up is needed locally.

    Returns
    -------
    PrepRunResult
    """
    out_root = Path(output_dir).expanduser().resolve()
    out_root.mkdir(parents=True, exist_ok=True)
    plan_path = out_root / "prep_plan.json"
    script_path = out_root / "prep_pipeline.py"

    plan_path.write_text(json.dumps(plan.to_dict(), indent=2), encoding="utf-8")
    script_path.write_text(render_runplz_script(plan), encoding="utf-8")
    script_path.chmod(0o755)

    cmd = build_prep_command(
        script_path,
        output_dir=out_root,
        backend=plan.backend,
        runplz_bin=runplz_bin,
    )

    if not execute:
        logger.info("Dry-run prep script written to %s. Run with: %s", script_path, shlex.join(cmd))
        return PrepRunResult(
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
                f"Remote prep backend {plan.backend!r} requires `runplz` on PATH "
                f"(or --runplz-bin / VAXRANK_RUNPLZ_BIN). Script was saved to {script_path}; "
                f"install runplz or run `{shlex.join(cmd)}` from an environment with runplz."
            )

    logger.info("Executing curated prep pipeline: %s", shlex.join(cmd))
    proc = subprocess.run(list(cmd), check=False)
    assembled: AssembledVaxrankInputs | None = None
    if proc.returncode == 0:
        assembled = assemble_vaxrank_inputs(
            out_root,
            sample=plan.inputs.sample,
            tumor_purity=plan.inputs.tumor_purity,
            genome=genome,
        )
    else:
        raise RuntimeError(
            f"Prep pipeline exited with code {proc.returncode}: {shlex.join(cmd)}"
        )

    return PrepRunResult(
        plan=plan,
        output_dir=str(out_root),
        script_path=str(script_path),
        plan_path=str(plan_path),
        command=cmd,
        executed=True,
        returncode=proc.returncode,
        assembled=assembled,
    )
