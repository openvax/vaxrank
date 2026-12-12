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

"""Tests for the curated optional input-prep pipeline (vaxrank.prep & vaxrank prep)."""

import ast
import json
from pathlib import Path
import shutil

import pytest

from vaxrank.cli.prep_cli import run as run_prep_cli
from vaxrank.mhc_allele_status import load_mhc_allele_status, resolve_effective_status
from vaxrank.prep import (
    PREP_TOOLS,
    PrepInputs,
    assemble_vaxrank_inputs,
    build_prep_command,
    build_prep_plan,
    get_prep_tool,
    list_prep_tools,
    render_runplz_script,
    run_prep,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
COLO829_OUTPUTS = REPO_ROOT / "experiments" / "colo829-hla-loh" / "outputs"


def test_prep_tool_registry_is_cpu_only_and_ordered():
    tools = list_prep_tools()
    names = [spec.name for spec in tools]
    assert set(names) == set(PREP_TOOLS)
    assert names.index("lilac") < names.index("t1k-rna") < names.index("kallisto")
    for spec in tools:
        assert spec.runtime_profile == "cpu"
        assert spec.produces
        assert spec.requires_any
        assert get_prep_tool(spec.name) == spec

    with pytest.raises(ValueError, match="Unknown prep tool"):
        get_prep_tool("not_a_real_tool")


def test_build_prep_plan_auto_modes_and_validation():
    # Paired human DNA + RNA selects lilac, mhc-baf, t1k-rna, kallisto
    plan = build_prep_plan(
        PrepInputs(
            sample="COLO829",
            genome_build="GRCh37",
            tumor_dna_bam="http://example.org/tumor.bam",
            normal_dna_bam="http://example.org/normal.bam",
            rna_sra_url="https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR8615617/SRR8615617",
        ),
        backend="colab",
    )
    assert plan.tool_names == ("lilac", "mhc-baf", "t1k-rna", "kallisto")
    assert any("restrict its RNA HLA reference" in n for n in plan.notes)
    assert any("gpu=None" in n for n in plan.notes)

    # Already having gene expression skips kallisto in auto mode
    plan_no_kal = build_prep_plan(
        PrepInputs(
            sample="P2",
            rna_fastq_1="/data/r1.fq.gz",
            rna_fastq_2="/data/r2.fq.gz",
            existing_gene_expression="/data/expr.tsv",
        ),
    )
    assert plan_no_kal.tool_names == ("t1k-rna",)

    # Non-human paired DNA + RNA auto-selects cross-species tools (t1k-dna, t1k-rna, kallisto)
    dog_plan = build_prep_plan(
        PrepInputs(
            sample="DOG1",
            species="dog",
            tumor_dna_bam="/data/dog_tumor.bam",
            rna_fastq_1="/data/dog_r1.fq.gz",
            transcriptome_fasta="/data/canfam_cdna.fa.gz",
        ),
    )
    assert dog_plan.tool_names == ("t1k-dna", "t1k-rna", "kallisto")

    # Explicit opt-in tool selection (salmon instead of kallisto)
    salmon_plan = build_prep_plan(
        PrepInputs(
            sample="P3",
            rna_fastq_1="/data/r1.fq.gz",
            rna_fastq_2="/data/r2.fq.gz",
        ),
        tools=("t1k-rna", "salmon"),
        backend="brev",
    )
    assert salmon_plan.tool_names == ("t1k-rna", "salmon")
    assert salmon_plan.backend == "brev"

    # Fail loudly on human-only tool requested for non-human species
    with pytest.raises(ValueError, match="only supports human"):
        build_prep_plan(
            PrepInputs(sample="M1", species="mouse", tumor_dna_bam="/data/m.bam"),
            tools=("lilac",),
        )

    # Fail loudly when non-human kallisto/salmon lacks transcriptome FASTA
    with pytest.raises(ValueError, match="--transcriptome-fasta"):
        build_prep_plan(
            PrepInputs(sample="M2", species="mouse", rna_fastq_1="/data/r1.fq.gz"),
            tools=("kallisto",),
        )

    # Fail loudly when required raw input is missing for an explicit tool
    with pytest.raises(ValueError, match="requires"):
        build_prep_plan(
            PrepInputs(sample="P4", tumor_dna_bam="/data/t.bam"),
            tools=("mhc-baf",),
        )

    # Fail loudly when all target inputs already exist in auto mode
    with pytest.raises(ValueError, match="already supplied"):
        build_prep_plan(
            PrepInputs(
                sample="P5",
                tumor_dna_bam="/data/t.bam",
                existing_mhc_alleles=("HLA-A*02:01",),
                existing_mhc_status="/data/status.json",
                existing_gene_expression="/data/expr.tsv",
            ),
        )


def test_render_runplz_script_produces_valid_cpu_only_python():
    plan = build_prep_plan(
        PrepInputs(
            sample="COLO829",
            genome_build="GRCh37",
            tumor_dna_bam="http://example.org/tumor.bam",
            normal_dna_bam="http://example.org/normal.bam",
            rna_fastq_1="https://example.org/r1.fq.gz",
            rna_fastq_2="https://example.org/r2.fq.gz",
            rna_bam="/data/rna.bam",
        ),
        tools=("lilac", "t1k-dna", "mhc-baf", "t1k-rna", "kallisto", "salmon", "arcashla"),
        backend="colab",
        max_runtime_seconds=3600,
    )
    script = render_runplz_script(plan)
    # Must parse cleanly as valid Python
    ast.parse(script)
    assert "gpu=None" in script
    assert '"curl", "-4"' in script
    assert "http://ftp.ebi.ac.uk/pub/databases/ipd/imgt/hla/hla.dat.zip" in script
    assert "'*lilac*'" in script
    assert 'next(p for p in work_dir.rglob("kallisto") if p.is_file())' in script

    cmd_colab = build_prep_command("/tmp/prep_pipeline.py", output_dir="/tmp/out", backend="colab", runplz_bin="/usr/local/bin/runplz")
    assert cmd_colab == ("/usr/local/bin/runplz", "--outputs-dir", "/tmp/out", "colab", "/tmp/prep_pipeline.py")

    cmd_local = build_prep_command("/tmp/prep_pipeline.py", output_dir="/tmp/out", backend="local")
    assert cmd_local[1:] == ("/tmp/prep_pipeline.py", "--output-dir", "/tmp/out")


def test_assemble_vaxrank_inputs_on_real_colo829_outputs_and_kallisto(tmp_path):
    """Real biological regression test: assemble Hartwig LILAC v2.0.1 + T1K RNA
    outputs from COLO829 plus a GENCODE-headered Kallisto abundance.tsv."""
    assert COLO829_OUTPUTS.is_dir(), f"Missing real COLO829 fixtures at {COLO829_OUTPUTS}"
    work_out = tmp_path / "colo829_prep"
    shutil.copytree(COLO829_OUTPUTS / "lilac_paired", work_out / "lilac_paired")
    shutil.copytree(COLO829_OUTPUTS / "t1k_rna", work_out / "t1k_rna")

    # Add a realistic GENCODE-headered Kallisto abundance.tsv to exercise roll-up
    kal_dir = work_out / "kallisto"
    kal_dir.mkdir()
    (kal_dir / "abundance.tsv").write_text(
        "target_id\tlength\teff_length\test_counts\ttpm\n"
        "ENST00000288602.11|ENSG00000157764.14|OTTHUMG|OTTHUMT|BRAF-201|BRAF|2478|protein_coding|\t2478\t2300\t120.0\t14.5\n"
        "ENST00000496384.7|ENSG00000157764.14|OTTHUMG|OTTHUMT|BRAF-202|BRAF|1800\t1800\t1620\t40.0\t5.5\n"
        "ENST00000558401.6|ENSG00000166710.22|OTTHUMG|OTTHUMT|B2M-201|B2M|987|protein_coding|\t987\t810\t9500.0\t412.25\n",
        encoding="utf-8",
    )

    assembled = assemble_vaxrank_inputs(work_out, sample="COLO829", tumor_purity=0.95)
    assert assembled.mhc_allele_status_path is not None
    assert assembled.mhc_alleles_path is not None
    assert assembled.gene_expression_table_path is not None
    assert "--mhc-alleles-file" in assembled.recommended_vaxrank_flags
    assert "--mhc-allele-status" in assembled.recommended_vaxrank_flags
    assert "--gene-expression-table" in assembled.recommended_vaxrank_flags

    # Load assembled mhc_allele_status.json and verify merged DNA + RNA semantics
    bundle = load_mhc_allele_status(assembled.mhc_allele_status_path)
    by_allele = bundle.by_allele()
    # Canonical 2-field alleles merged cleanly across LILAC DNA and T1K RNA
    for expected in (
        "HLA-A*01:01",
        "HLA-B*08:01",
        "HLA-B*40:02",
        "HLA-C*03:04",
        "HLA-C*07:01",
    ):
        assert expected in by_allele, f"Missing {expected} in {sorted(by_allele)}"
        rec = by_allele[expected]
        # Crucial regression check: LILAC TumorCopyNumber=0.00 without PURPLE must NOT flag LOH!
        assert rec.dna_loh is None
        assert rec.bulk_rna_tpm is not None and rec.bulk_rna_tpm > 0.0
        dec = resolve_effective_status(rec)
        assert dec.effective_status == "retained"
        assert dec.masked is False

    # TAP1 / TAP2 were routed into APMStatus, NOT polluted into bundle.alleles
    assert not any("TAP1" in a or "TAP2" in a for a in by_allele)
    assert bundle.apm is not None
    apm_by_gene = {g.gene: g for g in bundle.apm.genes}
    assert apm_by_gene["TAP1"].rna_ntpm == pytest.approx(909.56, rel=1e-3)
    assert apm_by_gene["TAP2"].rna_ntpm == pytest.approx(1877.6922, rel=1e-3)
    assert not bundle.apm.disrupted_genes()

    # Rolled-up gene_expression.tsv sums both BRAF isoforms (14.5 + 5.5 = 20.0 TPM)
    from vaxrank.proxy_expression import PatientBulkExpressionLookup

    expr_lookup = PatientBulkExpressionLookup(assembled.gene_expression_table_path)
    braf = expr_lookup.lookup(gene_id="ENSG00000157764")
    assert braf is not None and braf.tpm == pytest.approx(20.0)
    b2m = expr_lookup.lookup(gene_name="B2M")
    assert b2m is not None and b2m.tpm == pytest.approx(412.25)


def test_prep_cli_list_tools_dry_run_and_assemble_dir(tmp_path, capsys):
    rc = run_prep_cli(["--list-tools", "--json"])
    assert rc == 0
    listed = json.loads(capsys.readouterr().out)
    assert any(item["name"] == "lilac" for item in listed)
    assert any(item["name"] == "kallisto" for item in listed)
    assert any(item["name"] == "salmon" for item in listed)

    dry_out = tmp_path / "dry_run_out"
    rc = run_prep_cli([
        "--sample", "COLO829",
        "--genome-build", "GRCh37",
        "--tumor-dna-bam", "http://example.org/tumor.bam",
        "--normal-dna-bam", "http://example.org/normal.bam",
        "--rna-sra-url", "https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR8615617/SRR8615617",
        "--backend", "colab",
        "--output-dir", str(dry_out),
        "--dry-run",
        "--json",
    ])
    assert rc == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["executed"] is False
    assert Path(payload["plan_path"]).is_file()
    assert Path(payload["script_path"]).is_file()
    ast.parse(Path(payload["script_path"]).read_text(encoding="utf-8"))

    # Also test run_prep raising cleanly if runplz is missing when execute=True
    plan = build_prep_plan(
        PrepInputs(sample="P1", rna_fastq_1="/tmp/r1.fq.gz"),
        tools=("kallisto",),
        backend="colab",
    )
    with pytest.raises(FileNotFoundError, match="requires `runplz`"):
        run_prep(
            plan,
            output_dir=tmp_path / "missing_runplz",
            execute=True,
            runplz_bin="/nonexistent/path/to/runplz",
        )

    # Test --assemble-dir CLI mode against real COLO829 LILAC output
    asm_dir = tmp_path / "asm_cli"
    shutil.copytree(COLO829_OUTPUTS / "lilac_paired", asm_dir / "lilac_paired")
    rc = run_prep_cli(["--assemble-dir", str(asm_dir), "--sample", "COLO829", "--json"])
    assert rc == 0
    asm_payload = json.loads(capsys.readouterr().out)
    assert "HLA-C*07:01" in asm_payload["mhc_alleles"]
    assert Path(asm_payload["manifest_path"]).is_file()
