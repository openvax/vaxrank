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

"""Curated optional bioinformatics tool registry and presets for ``vaxrank.pipelines``.

All tools are strictly optional, CPU-only, and never added to ``requirements.txt``.
Importing this module uses only the Python standard library.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any

VALID_PIPELINE_BACKENDS = ("colab", "brev", "gcp", "aws", "modal", "ssh", "local")
VALID_GENOME_BUILDS = ("GRCh37", "GRCh38")

# Vaxrank input targets that curated pipelines can populate.
VAXRANK_INPUT_TARGETS = (
    "vcf",
    "sv_vcf",
    "germline_vcf",
    "rna_bam",
    "fusions",
    "clonality_input",
    "mhc_alleles",
    "mhc_allele_status",
    "gene_expression_table",
)

# Curated, tested upstream release URLs (CPU-only Linux x86_64 binaries / resources).
TOOL_RESOURCE_URLS: dict[str, str] = {
    "lilac_jar": (
        "https://github.com/hartwigmedical/hmftools/releases/download/"
        "lilac-v2.0.1/lilac_v2.0.1.jar"
    ),
    "purple_jar": (
        "https://github.com/hartwigmedical/hmftools/releases/download/"
        "purple-v4.0.2/purple_v4.0.2.jar"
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
    # Plain HTTP for EBI because cloud/Colab runtimes often block port 443 to ftp.ebi.ac.uk.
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
    "manta_tar": (
        "https://github.com/Illumina/manta/releases/download/"
        "v1.6.0/manta-1.6.0.centos6_x86_64.tar.bz2"
    ),
    "strelka2_tar": (
        "https://github.com/Illumina/strelka/releases/download/"
        "v2.9.10/strelka-2.9.10.centos6_x86_64.tar.bz2"
    ),
    "delly_bin": (
        "https://github.com/dellytools/delly/releases/download/"
        "v1.2.6/delly_v1.2.6_linux_x86_64bit"
    ),
    "arriba_tar": (
        "https://github.com/suhrig/arriba/releases/download/"
        "v2.4.0/arriba_v2.4.0.tar.gz"
    ),
    "gatk_zip": (
        "https://github.com/broadinstitute/gatk/releases/download/"
        "4.5.0.0/gatk-4.5.0.0.zip"
    ),
    "bwa_mem2_tar": (
        "https://github.com/bwa-mem2/bwa-mem2/releases/download/"
        "v2.2.1/bwa-mem2-2.2.1_x64-linux.tar.bz2"
    ),
    "minimap2_tar": (
        "https://github.com/lh3/minimap2/releases/download/"
        "v2.28/minimap2-2.28_x64-linux.tar.bz2"
    ),
    "star_tar": (
        "https://github.com/alexdobin/STAR/archive/refs/tags/2.7.11b.tar.gz"
    ),
}


@dataclass(frozen=True)
class PipelineToolSpec:
    """Declarative specification for one curated optional pipeline tool."""

    name: str
    display_name: str
    category: str
    produces: tuple[str, ...]
    provides_slots: tuple[str, ...] = field(default_factory=tuple)
    requires_any: tuple[tuple[str, ...], ...] = field(default_factory=tuple)
    preferred_inputs: tuple[str, ...] = field(default_factory=tuple)
    species_support: str = "cross_species"
    default_in_auto: bool = False
    runtime_profile: str = "cpu"
    execution_order: int = 50
    recommended_ram_gb: int = 8
    summary: str = ""
    upstream_url: str = ""

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class PipelinePreset:
    """Named multi-stage workflow preset."""

    name: str
    summary: str
    tools: tuple[str, ...]
    recommended_ram_gb: int = 16

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


PIPELINE_TOOLS: dict[str, PipelineToolSpec] = {
    # --- 1. DNA Alignment ---
    "bwa-mem2": PipelineToolSpec(
        name="bwa-mem2",
        display_name="bwa-mem2 (v2.2.1)",
        category="dna_alignment",
        produces=("tumor_dna_bam", "normal_dna_bam"),
        provides_slots=("tumor_dna_bam", "normal_dna_bam"),
        requires_any=(("tumor_dna_fastq_1",), ("normal_dna_fastq_1",)),
        preferred_inputs=(
            "tumor_dna_fastq_1",
            "tumor_dna_fastq_2",
            "normal_dna_fastq_1",
            "normal_dna_fastq_2",
        ),
        species_support="cross_species",
        default_in_auto=True,
        execution_order=5,
        recommended_ram_gb=32,
        summary="Short-read paired DNA alignment + coordinate sorting + duplicate marking to indexed BAM.",
        upstream_url="https://github.com/bwa-mem2/bwa-mem2",
    ),
    "minimap2": PipelineToolSpec(
        name="minimap2",
        display_name="minimap2 (v2.28, long-read)",
        category="dna_alignment",
        produces=("tumor_dna_bam", "normal_dna_bam"),
        provides_slots=("tumor_dna_bam", "normal_dna_bam"),
        requires_any=(("tumor_dna_fastq_1",), ("normal_dna_fastq_1",)),
        preferred_inputs=("tumor_dna_fastq_1", "normal_dna_fastq_1"),
        species_support="cross_species",
        default_in_auto=False,
        execution_order=6,
        recommended_ram_gb=16,
        summary="ONT/PacBio long-read DNA alignment to coordinate-sorted indexed BAM.",
        upstream_url="https://github.com/lh3/minimap2",
    ),
    # --- 2. Somatic SNV & Indel Calling ---
    "mutect2": PipelineToolSpec(
        name="mutect2",
        display_name="GATK Mutect2 (v4.5.0.0)",
        category="somatic_snv_indel",
        produces=("vcf",),
        provides_slots=("somatic_vcf",),
        requires_any=(("tumor_dna_bam",),),
        preferred_inputs=("tumor_dna_bam", "normal_dna_bam"),
        species_support="cross_species",
        default_in_auto=True,
        execution_order=12,
        recommended_ram_gb=16,
        summary="Paired tumor/normal (or tumor-only) somatic SNV + indel calling with FilterMutectCalls -> --vcf.",
        upstream_url="https://gatk.broadinstitute.org/",
    ),
    "strelka2": PipelineToolSpec(
        name="strelka2",
        display_name="Illumina Strelka2 (v2.9.10, opt-in)",
        category="somatic_snv_indel",
        produces=("vcf",),
        provides_slots=("somatic_vcf",),
        requires_any=(("tumor_dna_bam", "normal_dna_bam"),),
        preferred_inputs=("tumor_dna_bam", "normal_dna_bam"),
        species_support="cross_species",
        default_in_auto=False,
        execution_order=14,
        recommended_ram_gb=16,
        summary="Fast paired tumor/normal somatic SNV + indel calling (ingests Manta candidate indels when present) -> --vcf.",
        upstream_url="https://github.com/Illumina/strelka",
    ),
    # --- 3. Matched Germline Calling (for Isovar cis-phasing & germline filtering) ---
    "bcftools-germline": PipelineToolSpec(
        name="bcftools-germline",
        display_name="bcftools Matched Germline Caller",
        category="matched_germline",
        produces=("germline_vcf",),
        provides_slots=("germline_vcf",),
        requires_any=(("normal_dna_bam",),),
        preferred_inputs=("normal_dna_bam",),
        species_support="cross_species",
        default_in_auto=True,
        execution_order=15,
        recommended_ram_gb=8,
        summary="Fast matched-normal germline SNV/indel calling for Isovar cis-phasing and germline filtering -> --germline-vcf.",
        upstream_url="https://samtools.github.io/bcftools/",
    ),
    # --- 4. Somatic Structural Variants (SVs) ---
    "manta": PipelineToolSpec(
        name="manta",
        display_name="Illumina Manta (v1.6.0)",
        category="somatic_sv",
        produces=("sv_vcf",),
        provides_slots=("sv_vcf",),
        requires_any=(("tumor_dna_bam", "normal_dna_bam"), ("tumor_dna_bam",)),
        preferred_inputs=("tumor_dna_bam", "normal_dna_bam"),
        species_support="cross_species",
        default_in_auto=True,
        execution_order=16,
        recommended_ram_gb=16,
        summary="Somatic structural variant + large indel calling (somaticSV.vcf.gz) feeding Vaxrank SV-RNA assembly -> --sv-vcf.",
        upstream_url="https://github.com/Illumina/manta",
    ),
    "delly": PipelineToolSpec(
        name="delly",
        display_name="DELLY (v1.2.6, opt-in)",
        category="somatic_sv",
        produces=("sv_vcf",),
        provides_slots=("sv_vcf",),
        requires_any=(("tumor_dna_bam", "normal_dna_bam"),),
        preferred_inputs=("tumor_dna_bam", "normal_dna_bam"),
        species_support="cross_species",
        default_in_auto=False,
        execution_order=17,
        recommended_ram_gb=16,
        summary="Paired short-read somatic structural variant calling (DEL/DUP/INV/BND) -> --sv-vcf.",
        upstream_url="https://github.com/dellytools/delly",
    ),
    "sniffles2": PipelineToolSpec(
        name="sniffles2",
        display_name="Sniffles2 (long-read SV)",
        category="somatic_sv",
        produces=("sv_vcf",),
        provides_slots=("sv_vcf",),
        requires_any=(("tumor_dna_bam",),),
        preferred_inputs=("tumor_dna_bam", "normal_dna_bam"),
        species_support="cross_species",
        default_in_auto=False,
        execution_order=18,
        recommended_ram_gb=16,
        summary="Long-read (ONT/PacBio) somatic structural variant calling (multi-sample tumor vs normal filtering) -> --sv-vcf.",
        upstream_url="https://github.com/fritzsedlazeck/Sniffles",
    ),
    # --- 5. Tumor Purity, Ploidy, Copy Number & Clonality ---
    "facets": PipelineToolSpec(
        name="facets",
        display_name="FACETS (opt-in CN/purity)",
        category="clonality_cn",
        produces=("clonality_input",),
        provides_slots=("clonality_input",),
        requires_any=(("tumor_dna_bam", "normal_dna_bam"),),
        preferred_inputs=("tumor_dna_bam", "normal_dna_bam"),
        species_support="human",
        default_in_auto=False,
        execution_order=19,
        recommended_ram_gb=16,
        summary="Allele-specific copy number, tumor purity, and ploidy estimation -> --clonality-input & --tumor-purity.",
        upstream_url="https://github.com/mskcc/facets",
    ),
    "purple": PipelineToolSpec(
        name="purple",
        display_name="Hartwig PURPLE (opt-in CN/purity/LILAC CN)",
        category="clonality_cn",
        produces=("clonality_input",),
        provides_slots=("clonality_input", "purple_gene_cn"),
        requires_any=(("tumor_dna_bam", "normal_dna_bam"),),
        preferred_inputs=("tumor_dna_bam", "normal_dna_bam"),
        species_support="human",
        default_in_auto=False,
        execution_order=19,
        recommended_ram_gb=32,
        summary="Hartwig purity/ploidy/copy-number caller; wires purple.cnv.gene.tsv into LILAC for calibrated HLA copy number.",
        upstream_url="https://github.com/hartwigmedical/hmftools/tree/master/purple",
    ),
    # --- 6. MHC Typing, Somatic MHC Mutations & DNA LOH ---
    "lilac": PipelineToolSpec(
        name="lilac",
        display_name="Hartwig LILAC (v2.0.1)",
        category="mhc_typing_and_loh",
        produces=("mhc_alleles", "mhc_allele_status"),
        requires_any=(("tumor_dna_bam",), ("normal_dna_bam",)),
        preferred_inputs=("normal_dna_bam", "tumor_dna_bam"),
        species_support="human",
        default_in_auto=True,
        execution_order=20,
        recommended_ram_gb=12,
        summary="Class I + II HLA typing, somatic HLA mutations, and allele CN/fragment support from sliced MHC DNA BAMs.",
        upstream_url="https://github.com/hartwigmedical/hmftools/tree/master/lilac",
    ),
    "t1k-dna": PipelineToolSpec(
        name="t1k-dna",
        display_name="T1K DNA (v1.0.10)",
        category="mhc_typing_and_loh",
        produces=("mhc_alleles", "mhc_allele_status"),
        requires_any=(("tumor_dna_bam",), ("normal_dna_bam",)),
        preferred_inputs=("normal_dna_bam", "tumor_dna_bam"),
        species_support="cross_species",
        default_in_auto=True,
        execution_order=22,
        recommended_ram_gb=8,
        summary="Fast cross-species MHC genotyping from MHC-sliced DNA BAM reads (human HLA or custom MHC FASTA).",
        upstream_url="https://github.com/mourisl/T1K",
    ),
    "mhc-baf": PipelineToolSpec(
        name="mhc-baf",
        display_name="Orthogonal MHC & APM Germline BAF/Depth Audit",
        category="mhc_dna_baf",
        produces=("mhc_allele_status",),
        requires_any=(("tumor_dna_bam", "normal_dna_bam"),),
        preferred_inputs=("tumor_dna_bam", "normal_dna_bam"),
        species_support="human",
        default_in_auto=True,
        execution_order=25,
        recommended_ram_gb=8,
        summary="Joint tumor/normal bcftools pileup germline het-SNP BAF and depth ratio across chr6p MHC and chr15q21 B2M.",
        upstream_url="https://samtools.github.io/bcftools/",
    ),
    "lohhla": PipelineToolSpec(
        name="lohhla",
        display_name="LOHHLA (opt-in DNA HLA LOH)",
        category="mhc_typing_and_loh",
        produces=("mhc_allele_status",),
        requires_any=(("tumor_dna_bam", "normal_dna_bam"),),
        preferred_inputs=("tumor_dna_bam", "normal_dna_bam"),
        species_support="human",
        default_in_auto=False,
        execution_order=28,
        recommended_ram_gb=16,
        summary="Classic allele-specific HLA copy-number LOH caller emitting *.HLAlossPrediction_CI.tsv.",
        upstream_url="https://bitbucket.org/mcgranahanlab/lohhla/",
    ),
    # --- 7. Chimeric-Aware RNA Alignment & RNA Fusions ---
    "star": PipelineToolSpec(
        name="star",
        display_name="STAR (v2.7.11b, 2-pass chimeric)",
        category="rna_alignment",
        produces=("rna_bam",),
        provides_slots=("rna_bam",),
        requires_any=(("rna_fastq_1",), ("rna_sra_url",)),
        preferred_inputs=("rna_fastq_1", "rna_fastq_2"),
        species_support="cross_species",
        default_in_auto=True,
        execution_order=30,
        recommended_ram_gb=36,
        summary="2-pass RNA alignment with --chimSegmentMin 12 --chimOutType WithinBAM -> --bam (Isovar + SV-RNA + Arriba).",
        upstream_url="https://github.com/alexdobin/STAR",
    ),
    "arriba": PipelineToolSpec(
        name="arriba",
        display_name="Arriba (v2.4.0, RNA fusions)",
        category="rna_fusions",
        produces=("fusions",),
        requires_any=(("rna_bam",),),
        preferred_inputs=("rna_bam",),
        species_support="cross_species",
        default_in_auto=True,
        execution_order=34,
        recommended_ram_gb=16,
        summary="Fast RNA gene-fusion detection directly on STAR chimeric BAM -> fusions.tsv.",
        upstream_url="https://github.com/suhrig/arriba",
    ),
    "star-fusion": PipelineToolSpec(
        name="star-fusion",
        display_name="STAR-Fusion (opt-in RNA fusions)",
        category="rna_fusions",
        produces=("fusions",),
        requires_any=(("rna_fastq_1",), ("rna_sra_url",)),
        preferred_inputs=("rna_fastq_1", "rna_fastq_2"),
        species_support="human",
        default_in_auto=False,
        execution_order=35,
        recommended_ram_gb=36,
        summary="CTAT STAR-Fusion chimeric junction calling from bulk RNA-seq FASTQs -> star-fusion.fusion_predictions.tsv.",
        upstream_url="https://github.com/STAR-Fusion/STAR-Fusion",
    ),
    # --- 8. Allele-Specific MHC RNA & APM Expression ---
    "t1k-rna": PipelineToolSpec(
        name="t1k-rna",
        display_name="T1K RNA (v1.0.10)",
        category="mhc_rna_expression",
        produces=("mhc_alleles", "mhc_allele_status"),
        requires_any=(("rna_fastq_1",), ("rna_sra_url",), ("rna_bam",)),
        preferred_inputs=("rna_fastq_1", "rna_fastq_2"),
        species_support="cross_species",
        default_in_auto=True,
        execution_order=38,
        recommended_ram_gb=8,
        summary="Bulk RNA-seq allele-specific MHC Class I/II + TAP1/TAP2 expression (auto-filtered to DNA-typed alleles).",
        upstream_url="https://github.com/mourisl/T1K",
    ),
    "arcashla": PipelineToolSpec(
        name="arcashla",
        display_name="arcasHLA (opt-in RNA HLA quant)",
        category="mhc_rna_expression",
        produces=("mhc_alleles", "mhc_allele_status"),
        requires_any=(("rna_bam",),),
        preferred_inputs=("rna_bam",),
        species_support="human",
        default_in_auto=False,
        execution_order=39,
        recommended_ram_gb=8,
        summary="Human RNA-seq HLA genotyping and allele quantification from aligned RNA BAM -> *.quant.tsv.",
        upstream_url="https://github.com/RabadanLab/arcasHLA",
    ),
    # --- 9. Bulk Linear TPM Gene Expression ---
    "kallisto": PipelineToolSpec(
        name="kallisto",
        display_name="Kallisto (v0.52.0)",
        category="bulk_gene_expression",
        produces=("gene_expression_table",),
        requires_any=(("rna_fastq_1",), ("rna_sra_url",), ("rna_bam",)),
        preferred_inputs=("rna_fastq_1", "rna_fastq_2"),
        species_support="cross_species",
        default_in_auto=True,
        execution_order=42,
        recommended_ram_gb=8,
        summary="Fast CPU pseudoalignment rolled up to linear gene_expression.tsv -> --gene-expression-table.",
        upstream_url="https://pachterlab.github.io/kallisto/",
    ),
    "salmon": PipelineToolSpec(
        name="salmon",
        display_name="Salmon (v1.10.0, opt-in)",
        category="bulk_gene_expression",
        produces=("gene_expression_table",),
        requires_any=(("rna_fastq_1",), ("rna_sra_url",), ("rna_bam",)),
        preferred_inputs=("rna_fastq_1", "rna_fastq_2"),
        species_support="cross_species",
        default_in_auto=False,
        execution_order=45,
        recommended_ram_gb=12,
        summary="Selective-alignment transcript quantification rolled up to linear gene_expression.tsv -> --gene-expression-table.",
        upstream_url="https://combine-lab.github.io/salmon/",
    ),
}


PIPELINE_PRESETS: dict[str, PipelinePreset] = {
    "auto": PipelinePreset(
        name="auto",
        summary=(
            "Smart default: fills missing MHC/LOH/RNA-TPM inputs on remote-sliceable BAMs, "
            "or runs the full OpenVax SNV/SV/germline/STAR/Arriba workflow when starting from raw DNA FASTQs."
        ),
        tools=(),
        recommended_ram_gb=16,
    ),
    "mhc-rna": PipelinePreset(
        name="mhc-rna",
        summary=(
            "Lightweight MHC typing/LOH/BAF + RNA ASE + bulk TPM (LILAC, mhc-baf, T1K RNA, Kallisto); "
            "slices remote BAMs without full-WGS downloads."
        ),
        tools=("lilac", "mhc-baf", "t1k-rna", "kallisto"),
        recommended_ram_gb=12,
    ),
    "rna-quant": PipelinePreset(
        name="rna-quant",
        summary="RNA-only prep: T1K allele-specific MHC/TAP RNA + Kallisto linear TPM (plus STAR + Arriba if RNA BAM missing).",
        tools=("star", "arriba", "t1k-rna", "kallisto"),
        recommended_ram_gb=36,
    ),
    "openvax": PipelinePreset(
        name="openvax",
        summary=(
            "Improved OpenVax end-to-end pipeline: bwa-mem2 (if FASTQ) + Mutect2 SNVs/indels + "
            "bcftools matched germline + Manta somatic SVs + STAR chimeric RNA + Arriba fusions + "
            "LILAC + mhc-baf + T1K RNA + Kallisto linear TPM."
        ),
        tools=(
            "bwa-mem2",
            "mutect2",
            "bcftools-germline",
            "manta",
            "lilac",
            "mhc-baf",
            "star",
            "arriba",
            "t1k-rna",
            "kallisto",
        ),
        recommended_ram_gb=36,
    ),
    "openvax-longread": PipelinePreset(
        name="openvax-longread",
        summary=(
            "Long-read (ONT/PacBio) somatic workflow: minimap2 (if FASTQ) + Sniffles2 somatic SVs + "
            "bcftools matched germline + LILAC/T1K + T1K RNA + Kallisto linear TPM."
        ),
        tools=(
            "minimap2",
            "bcftools-germline",
            "sniffles2",
            "lilac",
            "mhc-baf",
            "t1k-rna",
            "kallisto",
        ),
        recommended_ram_gb=24,
    ),
}


def list_pipeline_tools() -> list[PipelineToolSpec]:
    """Return all curated optional pipeline tools in deterministic execution order."""
    return sorted(PIPELINE_TOOLS.values(), key=lambda spec: (spec.execution_order, spec.name))


def get_pipeline_tool(name: str) -> PipelineToolSpec:
    """Look up a curated optional pipeline tool by canonical name."""
    key = str(name or "").strip().lower()
    if key not in PIPELINE_TOOLS:
        valid = ", ".join(spec.name for spec in list_pipeline_tools())
        raise ValueError(f"Unknown pipeline tool {name!r}; choose from: {valid}")
    return PIPELINE_TOOLS[key]


def list_pipeline_presets() -> list[PipelinePreset]:
    """Return all curated pipeline presets."""
    return list(PIPELINE_PRESETS.values())


def get_pipeline_preset(name: str) -> PipelinePreset:
    """Look up a named pipeline preset."""
    key = str(name or "").strip().lower()
    if key not in PIPELINE_PRESETS:
        valid = ", ".join(PIPELINE_PRESETS)
        raise ValueError(f"Unknown pipeline preset {name!r}; choose from: {valid}")
    return PIPELINE_PRESETS[key]
