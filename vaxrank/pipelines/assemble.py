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

"""Discover and assemble curated pipeline outputs into ready-to-run Vaxrank inputs."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field, replace
import json
from pathlib import Path
from typing import Any


@dataclass(frozen=True)
class AssembledVaxrankInputs:
    """Canonical Vaxrank-ready inputs assembled from pipeline tool outputs."""

    output_dir: str
    sample: str
    mhc_alleles: tuple[str, ...] = field(default_factory=tuple)
    vcf_paths: tuple[str, ...] = field(default_factory=tuple)
    sv_vcf_path: str | None = None
    germline_vcf_path: str | None = None
    rna_bam_path: str | None = None
    fusions_path: str | None = None
    clonality_input_path: str | None = None
    tumor_purity: float | None = None
    mhc_alleles_path: str | None = None
    mhc_allele_status_path: str | None = None
    mhc_baf_audit_path: str | None = None
    gene_expression_table_path: str | None = None
    manifest_path: str | None = None
    discovered_outputs: dict[str, list[str]] = field(default_factory=dict)
    recommended_vaxrank_flags: tuple[str, ...] = field(default_factory=tuple)
    warnings: tuple[str, ...] = field(default_factory=tuple)

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": "vaxrank.assembled_inputs.v1",
            **asdict(self),
            "mhc_alleles": list(self.mhc_alleles),
            "vcf_paths": list(self.vcf_paths),
            "recommended_vaxrank_flags": list(self.recommended_vaxrank_flags),
            "warnings": list(self.warnings),
        }


def discover_pipeline_outputs(output_dir: str | Path) -> dict[str, list[Path]]:
    """Scan ``output_dir`` for outputs from curated OpenVax pipeline tools."""
    root = Path(output_dir).expanduser().resolve()
    if not root.exists():
        raise FileNotFoundError(f"Pipeline output directory not found: {root}")

    found: dict[str, list[Path]] = {
        "somatic_vcf": [],
        "sv_vcf": [],
        "germline_vcf": [],
        "rna_bam": [],
        "fusions": [],
        "clonality": [],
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
        # Skip scratch directories if local runner ran inside output_dir/_work
        if "_work" in path.relative_to(root).parts:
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
        elif name_l.endswith((".vcf", ".vcf.gz")) and not name_l.endswith(".tbi"):
            if "t1k" in rel_l:
                continue
            if any(tok in rel_l for tok in ("somaticsv", "manta", "delly", "sniffles", "somatic_sv")):
                if "candidate" not in name_l and "diploid" not in name_l:
                    found["sv_vcf"].append(path)
            elif "germline" in rel_l:
                found["germline_vcf"].append(path)
            elif "purple" in rel_l and "somatic" in name_l:
                found["clonality"].append(path)
            elif any(tok in rel_l for tok in ("mutect2", "strelka2", "somatic_snv", "somatic.snvs", "somatic.indels")):
                found["somatic_vcf"].append(path)
        elif name_l.endswith(".bam"):
            if "star" in rel_l or "aligned.sortedbycoord.out.bam" in name_l or "tumor_rna" in name_l:
                found["rna_bam"].append(path)
        elif name_l in ("fusions.tsv", "star-fusion.fusion_predictions.tsv", "star-fusion.fusion_predictions.abridged.tsv"):
            found["fusions"].append(path)
        elif any(tok in name_l for tok in ("facets", "purple.cnv.somatic")) and name_l.endswith((".tsv", ".csv")):
            found["clonality"].append(path)
    return found


def assemble_vaxrank_inputs(
    output_dir: str | Path,
    *,
    sample: str = "patient",
    tumor_purity: float | None = None,
    genome=None,
) -> AssembledVaxrankInputs:
    """Assemble tool outputs under ``output_dir`` into canonical Vaxrank inputs.

    Collects somatic SNV/indel VCFs, somatic SV VCFs (Manta/DELLY/Sniffles2),
    matched germline VCFs, STAR chimeric RNA BAMs, Arriba/STAR-Fusion tables,
    clonality/CN files, merges DNA + RNA MHC status into ``mhc_allele_status.json``
    and ``mhc_alleles.txt``, rolls up Kallisto/Salmon TPM tables into
    ``gene_expression.tsv``, and writes ``vaxrank_inputs.json`` with ready-to-run
    Vaxrank CLI flags.
    """
    from ..mhc_allele_status import MHCAlleleStatusBundle, merge_mhc_allele_status_bundles
    from ..mhc_expression import load_mhc_status_from_tool
    from ..proxy_expression import rollup_transcript_tpm_to_gene

    root = Path(output_dir).expanduser().resolve()
    discovered = discover_pipeline_outputs(root)
    warnings_list: list[str] = []

    merged_bundle = None
    for path in discovered["lilac"]:
        b = load_mhc_status_from_tool(path, "lilac", tumor_purity=tumor_purity)
        merged_bundle = merge_mhc_allele_status_bundles(merged_bundle, b)
    for path in discovered["lohhla"]:
        b = load_mhc_status_from_tool(path, "lohhla", tumor_purity=tumor_purity)
        merged_bundle = merge_mhc_allele_status_bundles(merged_bundle, b)
    if merged_bundle is None and discovered["t1k_dna"]:
        dna_paths = sorted(
            discovered["t1k_dna"],
            key=lambda p: (0 if "tumor" in p.name.lower() else 1, p.name),
        )
        t1k_dna_bundle = load_mhc_status_from_tool(dna_paths[0], "t1k")
        dna_only_alleles = tuple(
            replace(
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

    vcf_paths = tuple(str(p) for p in discovered["somatic_vcf"])
    sv_vcf_path = str(discovered["sv_vcf"][0]) if discovered["sv_vcf"] else None
    germline_vcf_path = str(discovered["germline_vcf"][0]) if discovered["germline_vcf"] else None
    rna_bam_path = str(discovered["rna_bam"][0]) if discovered["rna_bam"] else None
    fusions_path = str(discovered["fusions"][0]) if discovered["fusions"] else None
    clonality_path = str(discovered["clonality"][0]) if discovered["clonality"] else None
    mhc_baf_path = str(discovered["mhc_baf"][0]) if discovered["mhc_baf"] else None

    flags: list[str] = []
    for vp in vcf_paths:
        flags.extend(["--vcf", vp])
    if sv_vcf_path:
        flags.extend(["--sv-vcf", sv_vcf_path])
    if germline_vcf_path:
        flags.extend(["--germline-vcf", germline_vcf_path])
    if rna_bam_path:
        flags.extend(["--bam", rna_bam_path])
    if mhc_alleles_path is not None:
        flags.extend(["--mhc-alleles-file", str(mhc_alleles_path)])
    if mhc_status_path is not None:
        flags.extend(["--mhc-allele-status", str(mhc_status_path)])
    if gene_expr_path is not None:
        flags.extend(["--gene-expression-table", str(gene_expr_path)])
    if clonality_path:
        flags.extend(["--clonality-input", clonality_path])
    if tumor_purity is not None:
        flags.extend(["--tumor-purity", str(tumor_purity)])

    manifest_path = root / "vaxrank_inputs.json"
    result = AssembledVaxrankInputs(
        output_dir=str(root),
        sample=sample,
        mhc_alleles=tuple(alleles_out),
        vcf_paths=vcf_paths,
        sv_vcf_path=sv_vcf_path,
        germline_vcf_path=germline_vcf_path,
        rna_bam_path=rna_bam_path,
        fusions_path=fusions_path,
        clonality_input_path=clonality_path,
        tumor_purity=tumor_purity,
        mhc_alleles_path=str(mhc_alleles_path) if mhc_alleles_path else None,
        mhc_allele_status_path=str(mhc_status_path) if mhc_status_path else None,
        mhc_baf_audit_path=mhc_baf_path,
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
