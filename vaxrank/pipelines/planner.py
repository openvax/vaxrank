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

"""Dependency-aware planner for curated optional Vaxrank input pipelines."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
import re
from typing import Any, Sequence

from .registry import (
    VALID_GENOME_BUILDS,
    VALID_PIPELINE_BACKENDS,
    PipelineToolSpec,
    get_pipeline_preset,
    get_pipeline_tool,
)

HUMAN_SPECIES_TOKENS = frozenset({"human", "homo_sapiens", "homo sapiens", "hsapiens", "9606"})
REMOTE_URI_PREFIXES = ("http://", "https://", "ftp://", "s3://", "gs://")


@dataclass(frozen=True)
class PipelineInputs:
    """Raw DNA/RNA sequencing inputs and any already-available Vaxrank inputs."""

    sample: str = "patient"
    species: str = "human"
    genome_build: str = "GRCh38"
    # Raw DNA inputs (FASTQs or aligned BAMs; local paths or HTTP/GCS/S3 URIs)
    tumor_dna_fastq_1: str | None = None
    tumor_dna_fastq_2: str | None = None
    normal_dna_fastq_1: str | None = None
    normal_dna_fastq_2: str | None = None
    tumor_dna_bam: str | None = None
    normal_dna_bam: str | None = None
    # Raw RNA inputs
    rna_fastq_1: str | None = None
    rna_fastq_2: str | None = None
    rna_sra_url: str | None = None
    rna_bam: str | None = None
    # Optional reference overrides
    reference_fasta: str | None = None
    transcriptome_fasta: str | None = None
    annotation_gtf: str | None = None
    star_index: str | None = None
    long_reads: bool = False
    # Already-available Vaxrank inputs (skipped when auto-planning)
    existing_vcf: str | None = None
    existing_sv_vcf: str | None = None
    existing_germline_vcf: str | None = None
    existing_rna_bam: str | None = None
    existing_mhc_alleles: tuple[str, ...] = field(default_factory=tuple)
    existing_mhc_status: str | None = None
    existing_gene_expression: str | None = None
    existing_clonality_input: str | None = None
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
        build_map = {
            "grch37": "GRCh37",
            "hg19": "GRCh37",
            "b37": "GRCh37",
            "grch38": "GRCh38",
            "hg38": "GRCh38",
        }
        object.__setattr__(self, "genome_build", build_map.get(build_raw.lower(), build_raw))

        if self.tumor_purity is not None and not (0.0 <= float(self.tumor_purity) <= 1.0):
            raise ValueError(f"tumor_purity must be in [0.0, 1.0]; got {self.tumor_purity!r}")

    @property
    def is_human(self) -> bool:
        return self.species in HUMAN_SPECIES_TOKENS

    def available_raw_slots(self) -> set[str]:
        slots: set[str] = set()
        for name in (
            "tumor_dna_fastq_1",
            "tumor_dna_fastq_2",
            "normal_dna_fastq_1",
            "normal_dna_fastq_2",
            "tumor_dna_bam",
            "normal_dna_bam",
            "rna_fastq_1",
            "rna_fastq_2",
            "rna_sra_url",
            "rna_bam",
        ):
            if getattr(self, name):
                slots.add(name)
        if self.existing_rna_bam:
            slots.add("rna_bam")
        return slots

    def has_remote_dna_bam(self) -> bool:
        return any(
            bool(val and val.startswith(REMOTE_URI_PREFIXES))
            for val in (self.tumor_dna_bam, self.normal_dna_bam)
        )

    def missing_vaxrank_inputs(self) -> tuple[str, ...]:
        missing: list[str] = []
        if not self.existing_vcf:
            missing.append("vcf")
        if not self.existing_sv_vcf:
            missing.append("sv_vcf")
        if not self.existing_germline_vcf:
            missing.append("germline_vcf")
        if not self.existing_rna_bam and not self.rna_bam:
            missing.append("rna_bam")
        if not self.existing_mhc_alleles:
            missing.append("mhc_alleles")
        if not self.existing_mhc_status:
            missing.append("mhc_allele_status")
        if not self.existing_gene_expression:
            missing.append("gene_expression_table")
        if not self.existing_clonality_input:
            missing.append("clonality_input")
        return tuple(missing)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class PipelineStage:
    """One concrete tool stage scheduled in a :class:`PipelinePlan`."""

    tool: str
    display_name: str
    category: str
    produces: tuple[str, ...]
    reason: str
    inputs_used: tuple[str, ...]

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class PipelinePlan:
    """Resolved multi-stage input-preparation plan ready for execution."""

    inputs: PipelineInputs
    stages: tuple[PipelineStage, ...]
    missing_vaxrank_inputs: tuple[str, ...]
    preset: str = "auto"
    backend: str = "colab"
    high_mem: bool = True
    max_runtime_seconds: int = 5400
    recommended_ram_gb: int = 16
    notes: tuple[str, ...] = field(default_factory=tuple)

    @property
    def tool_names(self) -> tuple[str, ...]:
        return tuple(stage.tool for stage in self.stages)

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": "vaxrank.pipeline_plan.v1",
            "preset": self.preset,
            "backend": self.backend,
            "runtime_profile": "cpu",
            "high_mem": self.high_mem,
            "max_runtime_seconds": self.max_runtime_seconds,
            "recommended_ram_gb": self.recommended_ram_gb,
            "missing_vaxrank_inputs": list(self.missing_vaxrank_inputs),
            "inputs": self.inputs.to_dict(),
            "stages": [stage.to_dict() for stage in self.stages],
            "notes": list(self.notes),
        }


def tool_inputs_satisfied(
    spec: PipelineToolSpec,
    available_slots: set[str],
) -> tuple[str, ...] | None:
    """Return the first satisfied input-slot tuple for ``spec``, or ``None``."""
    for combo in spec.requires_any:
        if all(slot in available_slots for slot in combo):
            used = list(combo)
            for pref in spec.preferred_inputs:
                if pref in available_slots and pref not in used:
                    used.append(pref)
            return tuple(used)
    return None


def _derive_slots_from_stage(spec: PipelineToolSpec, inputs: PipelineInputs, slots: set[str]) -> set[str]:
    """Return new virtual slots produced once ``spec`` runs."""
    produced: set[str] = set()
    if spec.name in ("bwa-mem2", "minimap2"):
        if "tumor_dna_fastq_1" in slots:
            produced.add("tumor_dna_bam")
        if "normal_dna_fastq_1" in slots:
            produced.add("normal_dna_bam")
    else:
        produced.update(spec.provides_slots)
    return produced


def _select_preset_tools(
    inputs: PipelineInputs,
    preset_name: str,
    missing: tuple[str, ...],
    skip_set: set[str],
    notes: list[str],
) -> list[str]:
    """Choose candidate tool names for a named preset given available & missing inputs."""
    available = inputs.available_raw_slots()
    has_dna_fq = bool(available & {"tumor_dna_fastq_1", "normal_dna_fastq_1"})
    has_dna_bam = bool(available & {"tumor_dna_bam", "normal_dna_bam"})
    has_dna = has_dna_fq or has_dna_bam
    has_rna = bool(available & {"rna_fastq_1", "rna_sra_url", "rna_bam"})
    has_rna_reads = bool(available & {"rna_fastq_1", "rna_sra_url"})
    missing_set = set(missing)

    if preset_name == "auto":
        # Raw DNA FASTQs imply a full from-reads OpenVax workflow.
        # Remote DNA BAM URIs default to lightweight MHC/BAF + RNA prep to avoid
        # unexpectedly pulling 100-200 GB whole-genome BAMs over HTTP.
        if has_dna_fq:
            effective_preset = "openvax-longread" if inputs.long_reads else "openvax"
        else:
            effective_preset = "mhc-rna"
            if has_dna_bam and inputs.has_remote_dna_bam() and ("vcf" in missing_set or "sv_vcf" in missing_set):
                notes.append(
                    "Auto preset selected lightweight remote-sliceable MHC + RNA prep for remote DNA BAM URIs; "
                    "pass --preset openvax (or explicit --tools mutect2,manta,star,arriba) for full SNV/SV/RNA calling."
                )
    else:
        effective_preset = preset_name

    preset = get_pipeline_preset(effective_preset)
    selected: list[str] = []
    simulated_slots = set(available)

    for tool_name in preset.tools:
        if tool_name in skip_set:
            continue
        # Substitute cross-species T1K DNA when non-human species hits human-only LILAC/mhc-baf
        if not inputs.is_human:
            if tool_name == "lilac":
                tool_name = "t1k-dna"
            elif tool_name == "mhc-baf":
                continue

        spec = get_pipeline_tool(tool_name)
        # Skip alignment stages if target BAMs are already supplied
        if tool_name in ("bwa-mem2", "minimap2"):
            need_t = "tumor_dna_fastq_1" in simulated_slots and "tumor_dna_bam" not in simulated_slots
            need_n = "normal_dna_fastq_1" in simulated_slots and "normal_dna_bam" not in simulated_slots
            if not (need_t or need_n):
                continue
        elif tool_name == "star":
            if "rna_bam" in simulated_slots or not has_rna_reads:
                continue
        elif tool_name == "arriba":
            if not has_rna:
                continue
        elif tool_name in ("mutect2", "strelka2") and "vcf" not in missing_set:
            continue
        elif tool_name in ("manta", "delly", "sniffles2") and "sv_vcf" not in missing_set:
            continue
        elif tool_name == "bcftools-germline" and "germline_vcf" not in missing_set:
            continue
        elif tool_name in ("lilac", "t1k-dna", "mhc-baf", "t1k-rna") and not (
            {"mhc_alleles", "mhc_allele_status"} & missing_set
        ):
            continue
        elif tool_name in ("kallisto", "salmon") and "gene_expression_table" not in missing_set:
            continue

        if tool_inputs_satisfied(spec, simulated_slots) is None:
            continue
        if not inputs.is_human and spec.species_support == "human":
            continue
        if tool_name not in selected:
            selected.append(tool_name)
            simulated_slots |= _derive_slots_from_stage(spec, inputs, simulated_slots)

    if not selected:
        if not (has_dna or has_rna):
            raise ValueError(
                "No raw sequencing inputs were supplied. Provide at least one of "
                "--tumor-dna-bam, --normal-dna-bam, --tumor-dna-fastq-1, --normal-dna-fastq-1, "
                "--rna-fastq-1, --rna-sra-url, or --rna-bam."
            )
        raise ValueError(
            f"Preset {preset_name!r} has no runnable stages for the supplied inputs "
            f"(available raw slots: {sorted(available)}; missing Vaxrank inputs: {list(missing)}). "
            f"Pass explicit --tools to force regeneration or check required paired inputs."
        )
    return selected


def build_pipeline_plan(
    inputs: PipelineInputs,
    *,
    preset: str = "auto",
    tools: Sequence[str] | str | None = None,
    skip_tools: Sequence[str] = (),
    backend: str = "colab",
    high_mem: bool = True,
    max_runtime_seconds: int = 5400,
) -> PipelinePlan:
    """Resolve raw inputs + preset/tools into an ordered, validated :class:`PipelinePlan`.

    Parameters
    ----------
    inputs : PipelineInputs
        Raw DNA/RNA sequencing inputs and any already-available Vaxrank inputs.
    preset : str, optional
        Named workflow preset (``auto``, ``mhc-rna``, ``rna-quant``, ``openvax``,
        ``openvax-longread``). Ignored when explicit ``tools`` are given.
    tools : str or Sequence[str], optional
        Explicit tool list (or ``"auto"`` / ``None`` to use ``preset``).
    skip_tools : Sequence[str], optional
        Tool names to exclude from a preset.
    backend : str, optional
        Execution backend: ``colab``, ``brev``, ``gcp``, ``aws``, ``modal``,
        ``ssh``, or ``local``. Always runs CPU-only (``gpu=None``).
    high_mem : bool, optional
        Request high-memory CPU runtime on Colab (with standard fallback).
    max_runtime_seconds : int, optional
        Remote runtime timeout in seconds (>= 60).

    Returns
    -------
    PipelinePlan
    """
    backend_norm = str(backend or "colab").strip().lower()
    if backend_norm not in VALID_PIPELINE_BACKENDS:
        raise ValueError(
            f"Unknown pipeline backend {backend!r}; choose from: {', '.join(VALID_PIPELINE_BACKENDS)}"
        )
    if (
        isinstance(max_runtime_seconds, bool)
        or not isinstance(max_runtime_seconds, int)
        or max_runtime_seconds < 60
    ):
        raise ValueError("max_runtime_seconds must be an integer >= 60")

    preset_norm = str(preset or "auto").strip().lower()
    get_pipeline_preset(preset_norm)

    skip_set = {get_pipeline_tool(tok).name for tok in skip_tools if str(tok).strip()}
    missing = inputs.missing_vaxrank_inputs()
    notes: list[str] = []

    use_preset = tools is None or (isinstance(tools, str) and tools.strip().lower() == "auto")
    if use_preset:
        selected_names = _select_preset_tools(inputs, preset_norm, missing, skip_set, notes)
    else:
        if isinstance(tools, str):
            raw_list = [tok.strip() for tok in tools.split(",") if tok.strip()]
        else:
            raw_list = [str(tok).strip() for tok in tools if str(tok).strip()]
        if not raw_list:
            raise ValueError("tools must be 'auto' or a non-empty list of pipeline tool names")
        selected_names = [
            name
            for name in dict.fromkeys(get_pipeline_tool(tok).name for tok in raw_list)
            if name not in skip_set
        ]
        if not selected_names:
            raise ValueError("All selected tools were excluded by skip_tools")

    # Validate execution DAG in topological order, tracking derived slots cleanly.
    ordered_specs = sorted(
        (get_pipeline_tool(name) for name in selected_names),
        key=lambda spec: (spec.execution_order, spec.name),
    )
    available_slots = inputs.available_raw_slots()
    stages: list[PipelineStage] = []
    peak_ram_gb = 8

    for spec in ordered_specs:
        if spec.species_support == "human" and not inputs.is_human:
            raise ValueError(
                f"Pipeline tool {spec.name!r} only supports human (HLA), not species={inputs.species!r}. "
                f"Use cross-species tools (bwa-mem2, minimap2, mutect2, manta, sniffles2, star, "
                f"arriba, t1k-dna, t1k-rna, kallisto, salmon) instead."
            )
        used = tool_inputs_satisfied(spec, available_slots)
        if used is None:
            needed = " OR ".join(" + ".join(combo) for combo in spec.requires_any)
            raise ValueError(
                f"Pipeline tool {spec.name!r} requires ({needed}), but only "
                f"{sorted(available_slots) or 'no inputs'} are available at stage {spec.name!r}."
            )
        relevant_missing = [m for m in spec.produces if m in missing]
        if relevant_missing:
            reason = f"Generate missing {', '.join(relevant_missing)}"
        elif spec.provides_slots:
            reason = f"Produce intermediate {', '.join(spec.provides_slots)}"
        else:
            reason = f"Explicitly requested ({', '.join(spec.produces)})"

        stages.append(
            PipelineStage(
                tool=spec.name,
                display_name=spec.display_name,
                category=spec.category,
                produces=spec.produces,
                reason=reason,
                inputs_used=used,
            )
        )
        available_slots |= _derive_slots_from_stage(spec, inputs, available_slots)
        peak_ram_gb = max(peak_ram_gb, spec.recommended_ram_gb)

    stage_set = {s.tool for s in stages}
    if not inputs.is_human and inputs.transcriptome_fasta is None and (stage_set & {"kallisto", "salmon"}):
        raise ValueError(
            f"Non-human species {inputs.species!r} requires --transcriptome-fasta when running kallisto or salmon."
        )
    if not inputs.is_human and inputs.reference_fasta is None and (
        stage_set & {"bwa-mem2", "minimap2", "mutect2", "strelka2", "bcftools-germline", "manta", "delly", "sniffles2", "star"}
    ):
        raise ValueError(
            f"Non-human species {inputs.species!r} requires --reference-fasta for alignment or variant/SV calling."
        )
    if "lilac" in stage_set and inputs.genome_build not in VALID_GENOME_BUILDS:
        raise ValueError(f"LILAC requires genome_build in {VALID_GENOME_BUILDS}; got {inputs.genome_build!r}")

    if "purple" in stage_set and "lilac" in stage_set:
        notes.append("PURPLE gene copy-number output will be passed into LILAC (-gene_copy_number) for calibrated HLA CN.")
    if "t1k-rna" in stage_set and (bool(stage_set & {"lilac", "t1k-dna"}) or bool(inputs.existing_mhc_alleles)):
        notes.append("t1k-rna will restrict its RNA HLA reference to DNA-typed/supplied patient alleles for speed on CPU.")
    if "star" in stage_set and "arriba" in stage_set:
        notes.append("STAR runs in 2-pass chimeric mode (--chimSegmentMin 12 --chimOutType WithinBAM) feeding both Vaxrank SV-RNA and Arriba.")
    if backend_norm != "local":
        notes.append(f"Remote execution via runplz backend={backend_norm!r} uses CPU-only runtime (gpu=None; ~{peak_ram_gb} GB RAM recommended).")

    return PipelinePlan(
        inputs=inputs,
        stages=tuple(stages),
        missing_vaxrank_inputs=missing,
        preset=preset_norm if use_preset else "custom",
        backend=backend_norm,
        high_mem=bool(high_mem),
        max_runtime_seconds=int(max_runtime_seconds),
        recommended_ram_gb=peak_ram_gb,
        notes=tuple(notes),
    )
