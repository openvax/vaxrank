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

"""Tests for tucked-away optional pipelines (``vaxrank.pipelines`` & ``vaxrank prep``)."""

import ast
import json
from pathlib import Path
import shutil

import pytest

import vaxrank
from vaxrank.cli.prep_cli import run as run_prep_cli
from vaxrank.mhc_allele_status import load_mhc_allele_status, resolve_effective_status
from vaxrank.pipelines import (
    PIPELINE_PRESETS,
    PIPELINE_TOOLS,
    PipelineInputs,
    assemble_vaxrank_inputs,
    build_pipeline_command,
    build_pipeline_plan,
    get_pipeline_preset,
    get_pipeline_tool,
    list_pipeline_presets,
    list_pipeline_tools,
    render_runplz_script,
    run_pipeline,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
COLO829_OUTPUTS = REPO_ROOT / "experiments" / "colo829-hla-loh" / "outputs"


def test_pipelines_tucked_away_from_top_level_vaxrank_namespace():
    """Pipeline internals live cleanly in vaxrank.pipelines rather than cluttering vaxrank.__all__."""
    for hidden in ("PREP_TOOLS", "PIPELINE_TOOLS", "build_prep_plan", "build_pipeline_plan", "run_prep", "run_pipeline"):
        assert hidden not in vaxrank.__all__
    assert not (REPO_ROOT / "vaxrank" / "prep.py").exists()


def test_pipeline_registry_and_presets_are_cpu_only_and_ordered():
    tools = list_pipeline_tools()
    names = [spec.name for spec in tools]
    assert set(names) == set(PIPELINE_TOOLS)
    assert names.index("bwa-mem2") < names.index("mutect2") < names.index("manta") < names.index("lilac")
    assert names.index("star") < names.index("arriba") < names.index("kallisto")
    for spec in tools:
        assert spec.runtime_profile == "cpu"
        assert spec.produces
        assert spec.requires_any
        assert get_pipeline_tool(spec.name) == spec

    presets = list_pipeline_presets()
    assert {p.name for p in presets} == set(PIPELINE_PRESETS)
    assert get_pipeline_preset("openvax").name == "openvax"

    with pytest.raises(ValueError, match="Unknown pipeline tool"):
        get_pipeline_tool("not_a_real_tool")
    with pytest.raises(ValueError, match="Unknown pipeline preset"):
        get_pipeline_preset("not_a_preset")


def test_openvax_preset_chains_fastq_alignment_snv_sv_germline_star_arriba_mhc_tpm():
    """Improved OpenVax preset from raw tumor/normal DNA FASTQs + RNA FASTQs
    chains bwa-mem2 -> mutect2 + bcftools-germline + manta (SVs) + lilac + mhc-baf
    and star (chimeric RNA) -> arriba (fusions) + t1k-rna + kallisto."""
    plan = build_pipeline_plan(
        PipelineInputs(
            sample="PATIENT_01",
            genome_build="GRCh38",
            tumor_dna_fastq_1="/data/t_R1.fq.gz",
            tumor_dna_fastq_2="/data/t_R2.fq.gz",
            normal_dna_fastq_1="/data/n_R1.fq.gz",
            normal_dna_fastq_2="/data/n_R2.fq.gz",
            rna_fastq_1="/data/rna_R1.fq.gz",
            rna_fastq_2="/data/rna_R2.fq.gz",
            annotation_gtf="/refs/gencode.gtf",
        ),
        preset="auto",  # raw DNA FASTQs automatically select openvax!
        backend="brev",
    )
    assert plan.tool_names == (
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
    )
    assert any("chimSegmentMin" in n for n in plan.notes)
    assert any("gpu=None" in n for n in plan.notes)

    # Skipping STAR also drops Arriba cleanly when no pre-existing RNA BAM was given
    plan_no_star = build_pipeline_plan(
        PipelineInputs(
            sample="PATIENT_02",
            tumor_dna_bam="/data/t.bam",
            normal_dna_bam="/data/n.bam",
            rna_fastq_1="/data/rna_R1.fq.gz",
            existing_vcf="/data/somatic.vcf.gz",
        ),
        preset="openvax",
        skip_tools=("star",),
    )
    assert "mutect2" not in plan_no_star.tool_names  # skipped because existing_vcf provided
    assert "manta" in plan_no_star.tool_names  # SV calling still runs
    assert "bcftools-germline" in plan_no_star.tool_names
    assert "star" not in plan_no_star.tool_names
    assert "arriba" not in plan_no_star.tool_names


def test_longread_remote_slice_and_cross_species_planning_and_validation():
    # Long-read ONT preset uses minimap2 + sniffles2 SVs
    ont_plan = build_pipeline_plan(
        PipelineInputs(
            sample="COLO829_ONT",
            tumor_dna_fastq_1="/data/ont_tumor.fq.gz",
            normal_dna_fastq_1="/data/ont_normal.fq.gz",
            long_reads=True,
        ),
        preset="auto",
    )
    assert ont_plan.tool_names == ("minimap2", "bcftools-germline", "sniffles2", "lilac", "mhc-baf")

    # Remote DNA BAM URIs default to lightweight remote-sliceable mhc-rna (not 200GB WGS pull)
    remote_plan = build_pipeline_plan(
        PipelineInputs(
            sample="COLO829",
            genome_build="GRCh37",
            tumor_dna_bam="http://example.org/tumor.bam",
            normal_dna_bam="http://example.org/normal.bam",
            rna_sra_url="https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR8615617/SRR8615617",
        ),
        preset="auto",
        backend="colab",
    )
    assert remote_plan.tool_names == ("lilac", "mhc-baf", "t1k-rna", "kallisto")
    assert any("remote-sliceable" in n for n in remote_plan.notes)

    # Cross-species (dog) openvax substitutes t1k-dna for lilac and skips human-only mhc-baf
    dog_plan = build_pipeline_plan(
        PipelineInputs(
            sample="DOG_OS",
            species="dog",
            tumor_dna_bam="/data/dog_t.bam",
            normal_dna_bam="/data/dog_n.bam",
            rna_fastq_1="/data/dog_r1.fq.gz",
            reference_fasta="/refs/canfam.fa",
            transcriptome_fasta="/refs/canfam_cdna.fa.gz",
        ),
        preset="openvax",
    )
    assert "t1k-dna" in dog_plan.tool_names
    assert "manta" in dog_plan.tool_names
    assert "lilac" not in dog_plan.tool_names
    assert "mhc-baf" not in dog_plan.tool_names

    # Explicit PURPLE + LILAC wires calibrated copy number note
    purple_plan = build_pipeline_plan(
        PipelineInputs(sample="P_CN", tumor_dna_bam="/data/t.bam", normal_dna_bam="/data/n.bam"),
        tools=("purple", "lilac"),
    )
    assert any("-gene_copy_number" in n for n in purple_plan.notes)

    # Fail loudly on human-only tool for mouse
    with pytest.raises(ValueError, match="only supports human"):
        build_pipeline_plan(
            PipelineInputs(sample="M1", species="mouse", tumor_dna_bam="/data/m.bam", reference_fasta="/refs/mm.fa"),
            tools=("lilac",),
        )

    # Fail loudly on missing transcriptome FASTA for non-human kallisto/salmon
    with pytest.raises(ValueError, match="--transcriptome-fasta"):
        build_pipeline_plan(
            PipelineInputs(sample="M2", species="mouse", rna_fastq_1="/data/r1.fq.gz"),
            tools=("salmon",),
        )

    # Fail loudly on missing required input for an explicit tool
    with pytest.raises(ValueError, match="requires"):
        build_pipeline_plan(
            PipelineInputs(sample="P4", tumor_dna_bam="/data/t.bam"),
            tools=("mhc-baf",),
        )


def test_render_runplz_script_valid_python_for_all_stages_and_presets():
    # Render a full script exercising all short-read + long-read + RNA + MHC stages
    full_plan = build_pipeline_plan(
        PipelineInputs(
            sample="COLO829",
            genome_build="GRCh37",
            tumor_dna_fastq_1="/data/t1.fq.gz",
            tumor_dna_fastq_2="/data/t2.fq.gz",
            normal_dna_fastq_1="/data/n1.fq.gz",
            normal_dna_fastq_2="/data/n2.fq.gz",
            rna_fastq_1="/data/r1.fq.gz",
            rna_fastq_2="/data/r2.fq.gz",
            annotation_gtf="/refs/gencode.gtf",
        ),
        tools=(
            "bwa-mem2",
            "mutect2",
            "strelka2",
            "bcftools-germline",
            "manta",
            "delly",
            "sniffles2",
            "purple",
            "lilac",
            "t1k-dna",
            "mhc-baf",
            "star",
            "arriba",
            "t1k-rna",
            "arcashla",
            "kallisto",
            "salmon",
        ),
        backend="colab",
        max_runtime_seconds=7200,
    )
    script = render_runplz_script(full_plan)
    ast.parse(script)
    assert "gpu=None" in script
    assert '"curl", "-4"' in script
    assert "http://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/hla.dat.zip" in script
    assert "'*lilac*'" in script
    assert "--chimSegmentMin" in script
    assert "configManta.py" in script
    assert "-gene_copy_number" in script
    # MHC slicing must occur AFTER bwa-mem2 so FASTQ-only runs produce slices!
    assert script.index('if "bwa-mem2" in stages:') < script.index("Prepare MHC + APM slices")

    # Lightweight mhc-rna script should NOT include heavy Mutect2/Manta/STAR code
    lite_plan = build_pipeline_plan(
        PipelineInputs(
            sample="LITE",
            tumor_dna_bam="http://example.org/t.bam",
            normal_dna_bam="http://example.org/n.bam",
            rna_sra_url="https://example.org/r.sra",
        ),
        preset="mhc-rna",
    )
    lite_script = render_runplz_script(lite_plan)
    ast.parse(lite_script)
    assert "configManta.py" not in lite_script
    assert "Mutect2" not in lite_script
    assert "lilac_v2.0.1.jar" in lite_script

    cmd_colab = build_pipeline_command("/tmp/prep_pipeline.py", output_dir="/tmp/out", backend="colab", runplz_bin="/usr/local/bin/runplz")
    assert cmd_colab == ("/usr/local/bin/runplz", "--outputs-dir", "/tmp/out", "colab", "/tmp/prep_pipeline.py")
    cmd_local = build_pipeline_command("/tmp/prep_pipeline.py", output_dir="/tmp/out", backend="local")
    assert cmd_local[1:] == ("/tmp/prep_pipeline.py", "--output-dir", "/tmp/out")


def test_assemble_vaxrank_inputs_real_colo829_plus_sv_germline_rna_fusions_kallisto(tmp_path):
    """Real biological regression test: assemble Hartwig LILAC v2.0.1 + T1K RNA
    from COLO829 alongside somatic SNV VCF, Manta SV VCF, matched germline VCF,
    STAR chimeric RNA BAM, Arriba fusions, and GENCODE Kallisto abundance.tsv."""
    assert COLO829_OUTPUTS.is_dir(), f"Missing real COLO829 fixtures at {COLO829_OUTPUTS}"
    work_out = tmp_path / "colo829_openvax"
    shutil.copytree(COLO829_OUTPUTS / "lilac_paired", work_out / "lilac_paired")
    shutil.copytree(COLO829_OUTPUTS / "t1k_rna", work_out / "t1k_rna")

    # Add outputs from improved OpenVax pipeline stages
    (work_out / "mutect2").mkdir()
    (work_out / "mutect2" / "COLO829.mutect2.somatic_snv_indel.vcf.gz").write_bytes(b"vcf")
    (work_out / "manta").mkdir()
    (work_out / "manta" / "COLO829.manta.somaticSV.vcf.gz").write_bytes(b"sv")
    (work_out / "manta" / "candidateSV.vcf.gz").write_bytes(b"ignore")
    (work_out / "germline").mkdir()
    (work_out / "germline" / "COLO829.germline.vcf.gz").write_bytes(b"germ")
    (work_out / "star").mkdir()
    (work_out / "star" / "COLO829.Aligned.sortedByCoord.out.bam").write_bytes(b"bam")
    (work_out / "arriba").mkdir()
    (work_out / "arriba" / "fusions.tsv").write_text("#gene1\tgene2\nBRAF\tAKAP9\n", encoding="utf-8")
    (work_out / "kallisto").mkdir()
    (work_out / "kallisto" / "abundance.tsv").write_text(
        "target_id\tlength\teff_length\test_counts\ttpm\n"
        "ENST00000288602.11|ENSG00000157764.14|OTTHUMG|OTTHUMT|BRAF-201|BRAF|2478|protein_coding|\t2478\t2300\t120.0\t14.5\n"
        "ENST00000496384.7|ENSG00000157764.14|OTTHUMG|OTTHUMT|BRAF-202|BRAF|1800|protein_coding|\t1800\t1620\t40.0\t5.5\n"
        "ENST00000558401.6|ENSG00000166710.22|OTTHUMG|OTTHUMT|B2M-201|B2M|987|protein_coding|\t987\t810\t9500.0\t412.25\n",
        encoding="utf-8",
    )

    assembled = assemble_vaxrank_inputs(work_out, sample="COLO829", tumor_purity=0.95)
    assert len(assembled.vcf_paths) == 1
    assert assembled.sv_vcf_path and assembled.sv_vcf_path.endswith("COLO829.manta.somaticSV.vcf.gz")
    assert assembled.germline_vcf_path and assembled.germline_vcf_path.endswith("COLO829.germline.vcf.gz")
    assert assembled.rna_bam_path and assembled.rna_bam_path.endswith("COLO829.Aligned.sortedByCoord.out.bam")
    assert assembled.fusions_path and assembled.fusions_path.endswith("fusions.tsv")
    assert assembled.mhc_allele_status_path is not None
    assert assembled.gene_expression_table_path is not None

    for expected_flag in (
        "--vcf",
        "--sv-vcf",
        "--germline-vcf",
        "--bam",
        "--mhc-alleles-file",
        "--mhc-allele-status",
        "--gene-expression-table",
        "--tumor-purity",
    ):
        assert expected_flag in assembled.recommended_vaxrank_flags

    bundle = load_mhc_allele_status(assembled.mhc_allele_status_path)
    by_allele = bundle.by_allele()
    for expected in ("HLA-A*01:01", "HLA-B*08:01", "HLA-B*40:02", "HLA-C*03:04", "HLA-C*07:01"):
        rec = by_allele[expected]
        assert rec.dna_loh is None
        assert rec.bulk_rna_tpm is not None and rec.bulk_rna_tpm > 0.0
        assert resolve_effective_status(rec).effective_status == "retained"

    assert not any("TAP1" in a or "TAP2" in a for a in by_allele)
    assert bundle.apm is not None
    apm_by_gene = {g.gene: g for g in bundle.apm.genes}
    assert apm_by_gene["TAP1"].rna_ntpm == pytest.approx(909.56, rel=1e-3)
    assert apm_by_gene["TAP2"].rna_ntpm == pytest.approx(1877.6922, rel=1e-3)

    from vaxrank.proxy_expression import PatientBulkExpressionLookup

    expr_lookup = PatientBulkExpressionLookup(assembled.gene_expression_table_path)
    braf = expr_lookup.lookup(gene_id="ENSG00000157764")
    assert braf is not None and braf.tpm == pytest.approx(20.0)


def test_prep_cli_list_presets_tools_dry_run_and_assemble_dir(tmp_path, capsys):
    assert run_prep_cli(["--list-tools", "--json"]) == 0
    listed_tools = json.loads(capsys.readouterr().out)
    assert {"manta", "sniffles2", "mutect2", "star", "arriba", "lilac", "kallisto", "salmon"} <= {
        item["name"] for item in listed_tools
    }

    assert run_prep_cli(["--list-presets", "--json"]) == 0
    listed_presets = json.loads(capsys.readouterr().out)
    assert {"auto", "mhc-rna", "openvax", "openvax-longread", "rna-quant"} <= {
        item["name"] for item in listed_presets
    }

    dry_out = tmp_path / "openvax_dry_run"
    rc = run_prep_cli([
        "--sample", "PATIENT_SV",
        "--preset", "openvax",
        "--tumor-dna-bam", "/data/tumor.bam",
        "--normal-dna-bam", "/data/normal.bam",
        "--rna-fastq-1", "/data/rna_1.fq.gz",
        "--rna-fastq-2", "/data/rna_2.fq.gz",
        "--backend", "colab",
        "--output-dir", str(dry_out),
        "--dry-run",
        "--json",
    ])
    assert rc == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["executed"] is False
    stage_names = [s["tool"] for s in payload["plan"]["stages"]]
    assert "manta" in stage_names
    assert "mutect2" in stage_names
    assert "star" in stage_names
    assert "arriba" in stage_names
    ast.parse(Path(payload["script_path"]).read_text(encoding="utf-8"))

    # Missing runplz fails cleanly when execute=True
    plan = build_pipeline_plan(
        PipelineInputs(sample="P1", rna_fastq_1="/tmp/r1.fq.gz"),
        tools=("kallisto",),
        backend="colab",
    )
    with pytest.raises(FileNotFoundError, match="requires `runplz`"):
        run_pipeline(
            plan,
            output_dir=tmp_path / "missing_runplz",
            execute=True,
            runplz_bin="/nonexistent/path/to/runplz",
        )

    # --assemble-dir against real COLO829 LILAC output
    asm_dir = tmp_path / "asm_cli"
    shutil.copytree(COLO829_OUTPUTS / "lilac_paired", asm_dir / "lilac_paired")
    assert run_prep_cli(["--assemble-dir", str(asm_dir), "--sample", "COLO829", "--json"]) == 0
    asm_payload = json.loads(capsys.readouterr().out)
    assert "HLA-C*07:01" in asm_payload["mhc_alleles"]
    assert Path(asm_payload["manifest_path"]).is_file()
