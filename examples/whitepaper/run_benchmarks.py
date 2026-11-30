#!/usr/bin/env python3
"""Reproducible multi-dataset benchmark & figure generator for the Vaxrank whitepaper.

Runs Vaxrank across six public cancer datasets plus OncoRef CTA admission gates,
spanning seven antigen categories and three species (human, dog, mouse):

1. Sid (IPISRC044, human osteosarcoma): pinned cross-platform ORF audit (44 loci x
   164 RNA products), 12 RNA-verified complex antigens vs 9 held-out SVs, and
   selection-policy / self-trimming comparisons (NetMHCpan 4.2c + MHCflurry + Pepsickle).
2. SiHa (GSM4785628, human cervical carcinoma): viral oncoprotein HPV16 E7 (98 aa
   complete ORF carrying sample L28F vs canonical NP_041326.1 L28; admission & partial
   boundaries) scored on SiHa Cellosaurus Class I alleles.
3. HCC1395/BL (SEQC2 + PRJNA934933 ONT cDNA & direct RNA): matched-normal breast
   carcinoma PRDX5 p.F157L cDNA vs OSTC untranslated vs direct-RNA no-translation
   control on HCC1395 Cellosaurus Class I alleles.
4. COLO829/BL (SMaHT + CCLE SRR8615617): matched-normal melanoma 7 RNA-translated
   somatic proteins (NAXD p.P205S, SMG5, ARHGAP5, SEMA4C, TNPO1, EPB41L2, SYT14)
   vs SH3BP4 untranslated & 0-RNA control on COLO829 Cellosaurus Class I alleles.
5. Canine WLOS_0001 (CanFam3.1 / Ensembl 98): cross-species somatic TP53 (5:32563056 G>A)
   scored on illustrative DLA-88*034:01 (native DLA unpublished; TP53-only self reference).
6. Mouse B16-F10 (GRCm38 / Ensembl 93): classic murine melanoma (H2-K*b, H2-D*b) with
   SNVs, Klf6 frameshift, unexpressed control, self-proteome filtering, and construct design.
7. Shared Self / CTA Admission & Self-Proteome Enforcement (oncoref + Ensembl 93):
   PRAME, CTAG1B, MAGEA4 (admitted), PRAME low-TPM & BIRC5 / CTAG2 (held out), and
   ALB (fail-closed rejection), measuring own-gene exclusion vs off-target paralog screening.

Usage
-----
Full real-predictor run (requires MHCflurry weights):
    python examples/whitepaper/run_benchmarks.py

Offline smoke test (uses RandomBindingPredictor, writes into --output-dir):
    python examples/whitepaper/run_benchmarks.py --offline-smoke --output-dir /tmp/wp-smoke
"""

from __future__ import annotations

import argparse
import gzip
import importlib.metadata
import json
import os
import shutil
import tempfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
from isovar import run_isovar
from isovar.cli.commands import run as isovar_run
from mhctools import RandomBindingPredictor
from pyensembl import EnsemblRelease, Genome
from varcode import VariantCollection, load_vcf

from vaxrank.antigen_input import AntigenDataset
from vaxrank.core_logic import run_vaxrank
from vaxrank.cta_admission import (
    CTAAdmissionError,
    CTAAdmissionPolicy,
    PatientTumorExpressionEvidence,
    assess_cta_antigen,
)
from vaxrank.epitope_config import EpitopeConfig
from vaxrank.epitope_logic import predict_epitopes
from vaxrank.isovar_antigens import antigens_from_isovar
from vaxrank.vaccine_antigen import (
    ATTESTATION_ADMITTED,
    TumorSpecificityAttestation,
    TumorSpecificityEvidence,
)
from vaxrank.vaccine_config import VaccineConfig
from vaxrank.vaccine_peptide import VaccinePeptide

REPO_ROOT = Path(__file__).resolve().parents[2]
TESTS_DATA = REPO_ROOT / "tests" / "data"
EXAMPLES_DIR = REPO_ROOT / "examples"

# Published Cellosaurus high-resolution Class I HLA genotypes
SIHA_ALLELES = ["HLA-A*24:02", "HLA-B*40:02", "HLA-C*03:04"]
HCC1395_ALLELES = ["HLA-A*29:02", "HLA-B*08:01", "HLA-B*45:01", "HLA-C*06:02", "HLA-C*07:01"]
COLO829_ALLELES = ["HLA-A*01:01", "HLA-B*08:01", "HLA-B*40:02", "HLA-C*03:04", "HLA-C*07:06"]
CANINE_ILLUSTRATIVE_ALLELES = ["DLA-88*501:01", "DLA-88*034:01"]
B16_ALLELES = ["H2-K*b", "H2-D*b"]
CTA_PANEL_ALLELES = ["HLA-A*02:01", "HLA-A*24:02", "HLA-B*07:02"]


def _pkg_version(name: str) -> str:
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return "not-installed"


def _resolve_predictor_backend(predictor_name: str, offline_smoke: bool) -> str:
    if offline_smoke or predictor_name == "random":
        return "random"
    if predictor_name == "auto":
        if shutil.which("netMHCpan"):
            return "netmhcpan"
        return "mhcflurry"
    return predictor_name


def _make_predictor(alleles: list[str], lengths: list[int], backend: str):
    if backend == "random":
        return RandomBindingPredictor(alleles=alleles, default_peptide_lengths=lengths)
    if backend == "netmhcpan":
        from mhctools import NetMHCpan

        return NetMHCpan(alleles=alleles, default_peptide_lengths=lengths)
    from mhctools import MHCflurry

    return MHCflurry(alleles=alleles, default_peptide_lengths=lengths)


def _extract_epitope_metrics(epitopes, *, is_cta: bool = False) -> dict[str, Any]:
    """Summarize real affinity (IC50 nM), presentation score, and self-filter counts.

    For CTAs, Vaxrank's safety screen uses ``occurs_in_non_CTA_reference`` (excluding
    the CTA's own source genes while still catching exact matches in non-CTA normal
    tissues). For somatic/viral targets, exact matches anywhere in the reference
    proteome (``occurs_in_reference``) are excluded.
    """
    total = len(epitopes)

    def _is_self(ep) -> bool:
        return bool(ep.occurs_in_non_CTA_reference if is_cta else ep.occurs_in_reference)

    all_self_filtered = [e for e in epitopes if _is_self(e)]
    overlaps_target = [e for e in epitopes if e.overlaps_targetable]
    self_filtered_target = [e for e in overlaps_target if _is_self(e)]
    target_non_self = [e for e in overlaps_target if not _is_self(e)]

    best_ic50 = None
    best_ic50_seq = None
    best_ic50_allele = None
    best_pres = None
    best_pres_seq = None
    best_pres_allele = None
    strong_binders_50 = set()
    binders_500 = set()

    for ep in target_non_self:
        preds = getattr(ep, "predictions", {}) or {}
        for kind, by_tool in preds.items():
            for _tool, by_ver in (by_tool or {}).items():
                for _ver, pred_tuple in (by_ver or {}).items():
                    for p in pred_tuple or ():
                        val = getattr(p, "value", None)
                        score = getattr(p, "score", None)
                        allele = str(getattr(p, "allele", ""))
                        if kind == "pMHC_affinity" and val is not None:
                            if val <= 50.0:
                                strong_binders_50.add((ep.sequence, allele))
                            if val <= 500.0:
                                binders_500.add((ep.sequence, allele))
                            if best_ic50 is None or val < best_ic50:
                                best_ic50 = float(val)
                                best_ic50_seq = ep.sequence
                                best_ic50_allele = allele
                        elif kind == "pMHC_presentation" and score is not None:
                            if best_pres is None or score > best_pres:
                                best_pres = float(score)
                                best_pres_seq = ep.sequence
                                best_pres_allele = allele

    return {
        "total_predicted_epitopes": total,
        "all_window_self_filtered": len(all_self_filtered),
        "overlaps_targetable": len(overlaps_target),
        "self_proteome_filtered": len(self_filtered_target),
        "target_non_self": len(target_non_self),
        "strong_binders_le_50nm": len(strong_binders_50),
        "binders_le_500nm": len(binders_500),
        "best_ic50_nm": round(best_ic50, 2) if best_ic50 is not None else None,
        "best_ic50_peptide": best_ic50_seq,
        "best_ic50_allele": best_ic50_allele,
        "best_presentation_score": round(best_pres, 4) if best_pres is not None else None,
        "best_presentation_peptide": best_pres_seq,
        "best_presentation_allele": best_pres_allele,
    }


def _collect_sid_benchmark() -> dict[str, Any]:
    """Load pinned, checksummed Sid osteosarcoma benchmarks already in the repo."""
    complex_dir = EXAMPLES_DIR / "osteosarc_complex_results" / "source"
    policy_dir = EXAMPLES_DIR / "osteosarc_test_data" / "policy_comparison"

    orf_audit = json.loads((complex_dir / "orf_platform_audit.json").read_text())
    assembled = json.loads((complex_dir / "assembled_antigens.json").read_text())
    sv_audits = json.loads((complex_dir / "sv_audits.json").read_text())
    policy_cmp = json.loads((policy_dir / "comparison-summary.json").read_text())

    platform_rows = []
    for row in orf_audit["full_matrix"]["platform_summary"]:
        platform_rows.append({
            "platform": row["platform"],
            "catalogued_products": row["catalogued_products"],
            "completed_products": row["products_with_completed_rows"],
            "completed_rows": row["completed_source_variant_rows"],
            "variants_assessed": row["variants_assessed"],
            "variants_with_alt_evidence": row["variants_with_alt_evidence"],
            "variants_with_validated_protein_window": row["variants_with_validated_protein_window"],
            "variants_exact": row["variants_exact_in_at_least_one_product"],
            "variants_nonexact": row["variants_nonexact_in_at_least_one_product"],
        })

    policy_records = []
    for rec in policy_cmp["records"]:
        entry: dict[str, Any] = {
            "id": rec["id"],
            "variant_id": rec["variant_id"],
            "passes_rna_filters": rec["passes_rna_filters"],
            "cterm_coverage": rec.get("cterm_coverage"),
        }
        if rec["passes_rna_filters"]:
            ov1 = rec["openvax_v1"][0]
            entry["openvax_v1"] = {
                "sequence": ov1["sequence"],
                "target_score": round(ov1["target_score"], 4),
                "self_score": round(ov1["self_score"], 4),
                "n_targets": len(ov1["targets"]),
            }
            alts = {}
            for pname, pdata in rec["alternatives"].items():
                w0 = pdata["windows"][0]
                st0 = pdata["self_trim"][0] if pdata.get("self_trim") else None
                alts[pname] = {
                    "sequence": w0["sequence"],
                    "changed_vs_ov1": w0["sequence"] != ov1["sequence"],
                    "target_score": round(w0["target_score"], 4),
                    "self_score": round(w0["self_score"], 4),
                    "self_trim_sequence": st0["sequence"] if st0 else None,
                    "self_trim_target_score": round(st0["target_score"], 4) if st0 else None,
                    "self_trim_self_score": round(st0["self_score"], 4) if st0 else None,
                }
            entry["alternatives"] = alts
        policy_records.append(entry)

    return {
        "dataset": "Sid (IPISRC044) Human Osteosarcoma",
        "antigen_categories": [
            "SNV",
            "Complex Indel",
            "Frameshift",
            "Phased Haplotype",
            "Fusion / SV Audit",
        ],
        "species": "Homo sapiens (GRCh38)",
        "source": "AWS Open Data Registry (sid-osteosarc, CC0) via osteosarc",
        "clinical_hla_note": "5 expressed patient Class I alleles; clinical null HLA-A*01:11N explicitly unpredicted",
        "platform_orf_audit": platform_rows,
        "assembled_complex_antigens": len(assembled["antigens"]),
        "sv_held_out_no_translation": len(sv_audits["records"]),
        "sv_inventory_only": len(sv_audits["inventory_only"]),
        "fusion_pinned_cases": 2,
        "policy_comparison_cases": len(policy_cmp["records"]),
        "policy_eligible_cases": sum(1 for r in policy_cmp["records"] if r["passes_rna_filters"]),
        "policy_records": policy_records,
    }


def _run_siha_benchmark(genome_human: EnsemblRelease, backend: str) -> dict[str, Any]:
    """Run SiHa HPV16 E7 viral RNA assembly, admission gating, and MHC scoring."""
    siha_dir = TESTS_DATA / "siha_hpv16"
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        ref_fa = tmp_path / "hpv16.fa"
        ref_fa.write_bytes(gzip.decompress((siha_dir / "hpv16-GDC.fa.gz").read_bytes()))
        iso_dir = tmp_path / "isovar_siha"
        isovar_run([
            "viral-rna",
            "--bam", str(siha_dir / "original-rna.bam"),
            "--genome-fasta", str(ref_fa),
            "--sample-id", "SiHa-1",
            "--alignment-reference", "custom",
            "--contig", "HPV16",
            "--max-discovery-reads", "500",
            "--max-paths", "32",
            "--reference-cache", str(tmp_path / "ref_cache"),
            "--output-dir", str(iso_dir),
        ])
        payload = json.loads((iso_dir / "viral.json").read_text(encoding="utf-8"))

    # 1) Without explicit tumor-specificity -> 0 admitted
    unattested = antigens_from_isovar(payload)
    admitted_unattested = [
        a for a in unattested.antigens.values() if a.tumor_specificity.admits_construct
    ]
    assert len(admitted_unattested) == 0

    # 2) With explicit viral attestation + allow_partial=False -> 1 complete 98-aa E7 admitted
    attestation = TumorSpecificityAttestation(
        status=ATTESTATION_ADMITTED,
        evidence_kind="viral_oncoprotein",
        evidence_source="SiHa_GSM4785628_HPV16_policy",
        patient_specific=True,
        rationale_code="foreign_viral_oncoprotein_observed_in_tumor_rna",
        evidence_records=(
            TumorSpecificityEvidence(
                evidence_kind="viral_oncoprotein",
                evidence_source="SiHa-1 GSM4785628 / SRR12650977",
                evidence_version="1",
                subject_id="HPV16_E7",
                sample_id="SiHa-1",
                patient_specific=True,
                passed=True,
            ),
        ),
    )
    adapted = antigens_from_isovar(
        payload,
        tumor_specificity=attestation,
        options={"admission": {"allow_partial": False, "min_fragments": 2}},
    )
    admitted = [a for a in adapted.antigens.values() if a.tumor_specificity.admits_construct]
    assert len(admitted) == 1
    e7_antigen = admitted[0]

    lengths = [9]
    predictor = _make_predictor(SIHA_ALLELES, lengths, backend)
    ep_cfg = EpitopeConfig(min_epitope_score=1e-100)
    epitopes = predict_epitopes(
        mhc_predictor=predictor,
        antigen=e7_antigen,
        genome=genome_human,
        epitope_config=ep_cfg,
    )
    metrics = _extract_epitope_metrics(epitopes)

    # Check whether any non-self binder spans sample-derived L28F (0-based idx 27)
    l28f_spanning = [
        e for e in epitopes
        if e.overlaps_targetable and not e.occurs_in_reference
        and e.offset <= 27 < e.offset + len(e.sequence)
    ]
    l28f_metrics = _extract_epitope_metrics(l28f_spanning)

    vp = VaccinePeptide(
        antigen=e7_antigen,
        epitopes=epitopes,
        combined_score_expr="target_epitope_score",
        ranking_rules=("target_epitope_score", "manufacturability", "self_epitope_score"),
    )
    ds = AntigenDataset(antigens={"SiHa_HPV16_E7": e7_antigen})
    assert len(ds.antigens) == 1

    return {
        "dataset": "SiHa (GSM4785628) Cervical Carcinoma",
        "antigen_category": "Viral Oncoprotein (HPV16 E7)",
        "species": "Homo sapiens (GRCh38) + HPV16",
        "source": "GEO GSM4785628 / SRA SRR12650977 via openvax/isovar",
        "alleles": SIHA_ALLELES,
        "allele_provenance": "Cellosaurus CVCL_0032 (homozygous Class I)",
        "isovar_coding_predictions": len(adapted.antigens),
        "admitted_without_attestation": len(admitted_unattested),
        "admitted_complete_orfs": len(admitted),
        "held_out_partial_orfs": len(adapted.antigens) - len(admitted),
        "complete_e7_length_aa": len(e7_antigen.amino_acids),
        "sample_l28f_residue": e7_antigen.amino_acids[27],
        "canonical_np_041326_residue": "L",
        "epitope_metrics": metrics,
        "l28f_spanning_metrics": l28f_metrics,
        "target_epitope_score": round(float(vp.target_epitope_score), 4),
    }


def _run_hcc1395_benchmark(genome_human: EnsemblRelease, backend: str) -> dict[str, Any]:
    """Run HCC1395/BL SEQC2 ONT cDNA vs ONT direct RNA benchmark."""
    data_dir = TESTS_DATA / "hcc1395_colo829_original"
    variants = load_vcf(str(data_dir / "hcc1395_selected.vcf"), genome=genome_human, only_passing=False)
    lengths = [9]
    predictor = _make_predictor(HCC1395_ALLELES, lengths, backend)
    ep_cfg = EpitopeConfig(min_epitope_score=1e-100)

    cdna_iso = run_isovar(variants=variants, alignment_file=str(data_dir / "hcc1395_srr23456710.bam"))
    cdna_default_res = run_vaxrank(
        isovar_results=cdna_iso,
        mhc_predictor=predictor,
        vaccine_peptide_length=25,
        vaccine_config=VaccineConfig(padding_around_mutation=0),
        epitope_config=ep_cfg,
    )
    diag_cfg = EpitopeConfig(
        score_expr="affinity.value.logistic_normalized(350.0, 150.0)",
        min_epitope_score=0.0,
    )
    cdna_res = run_vaxrank(
        isovar_results=cdna_iso,
        mhc_predictor=predictor,
        vaccine_peptide_length=25,
        vaccine_config=VaccineConfig(padding_around_mutation=0),
        epitope_config=diag_cfg,
    )
    drna_iso = run_isovar(variants=variants, alignment_file=str(data_dir / "hcc1395_srr23456709.bam"))
    drna_res = run_vaxrank(
        isovar_results=drna_iso,
        mhc_predictor=predictor,
        vaccine_peptide_length=25,
        vaccine_config=VaccineConfig(padding_around_mutation=0),
        epitope_config=diag_cfg,
    )

    ranked_cdna = cdna_res.ranked_vaccine_peptides
    per_variant = []
    all_eps = []
    for var, vps in ranked_cdna:
        top_vp = vps[0]
        frag = top_vp.mutant_protein_fragment
        all_eps.extend(top_vp.epitopes)
        per_variant.append({
            "gene": frag.gene_name,
            "variant": var.short_description,
            "effect": frag.annotated_effect.short_description if frag.annotated_effect else "",
            "n_alt_reads": frag.n_alt_reads,
            "n_supporting_fragments": frag.n_alt_fragments_supporting_protein_sequence,
            "vaccine_peptide": top_vp.amino_acids,
            "combined_score": round(float(top_vp.combined_score), 4),
            "epitope_metrics": _extract_epitope_metrics(top_vp.epitopes),
        })

    return {
        "dataset": "HCC1395/BL Breast Carcinoma (SEQC2 + PRJNA934933)",
        "antigen_category": "Matched-Normal Somatic SNV (ONT cDNA vs Direct RNA)",
        "species": "Homo sapiens (GRCh38)",
        "source": "SEQC2 truth VCF + PRJNA934933 ONT cDNA SRR23456710 & dRNA SRR23456709",
        "alleles": HCC1395_ALLELES,
        "allele_provenance": "Cellosaurus CVCL_1249",
        "vcf_variants": len(variants),
        "cdna_rna_translated": len(ranked_cdna),
        "cdna_ranked_under_default_5000nm_cutoff": len(cdna_default_res.ranked_vaccine_peptides),
        "cdna_untranslated_excluded": len(variants) - len(ranked_cdna),
        "direct_rna_ranked_peptides": len(drna_res.ranked_vaccine_peptides),
        "per_variant": per_variant,
        "epitope_metrics": _extract_epitope_metrics(all_eps),
    }


def _run_colo829_benchmark(genome_human: EnsemblRelease, backend: str) -> dict[str, Any]:
    """Run COLO829/BL SMaHT + CCLE RNA benchmark."""
    data_dir = TESTS_DATA / "hcc1395_colo829_original"
    variants = load_vcf(str(data_dir / "colo829_selected.vcf"), genome=genome_human)
    lengths = [9]
    predictor = _make_predictor(COLO829_ALLELES, lengths, backend)
    ep_cfg = EpitopeConfig(min_epitope_score=1e-100)

    iso_res = run_isovar(variants=variants, alignment_file=str(data_dir / "colo829_srr8615617.bam"))
    res = run_vaxrank(
        isovar_results=iso_res,
        mhc_predictor=predictor,
        vaccine_peptide_length=25,
        vaccine_config=VaccineConfig(padding_around_mutation=0),
        epitope_config=ep_cfg,
    )

    # 0-RNA-read cross-sample control
    naxd_var = next(v for v in variants if (v.contig, v.start) == ("13", 110634738))
    zero_iso = run_isovar(
        variants=VariantCollection([naxd_var]),
        alignment_file=str(data_dir / "hcc1395_srr23456710.bam"),
    )
    zero_res = run_vaxrank(
        isovar_results=zero_iso,
        mhc_predictor=predictor,
        vaccine_peptide_length=25,
        vaccine_config=VaccineConfig(padding_around_mutation=0),
        epitope_config=ep_cfg,
    )

    per_variant = []
    all_eps = []
    for var, vps in res.ranked_vaccine_peptides:
        top_vp = vps[0]
        frag = top_vp.mutant_protein_fragment
        all_eps.extend(top_vp.epitopes)
        per_variant.append({
            "gene": frag.gene_name,
            "variant": var.short_description,
            "effect": frag.annotated_effect.short_description if frag.annotated_effect else "",
            "n_alt_reads": frag.n_alt_reads,
            "n_supporting_fragments": frag.n_alt_fragments_supporting_protein_sequence,
            "vaccine_peptide": top_vp.amino_acids,
            "combined_score": round(float(top_vp.combined_score), 4),
            "epitope_metrics": _extract_epitope_metrics(top_vp.epitopes),
        })

    return {
        "dataset": "COLO829/BL Melanoma (SMaHT + CCLE)",
        "antigen_category": "Matched-Normal Somatic SNV (Short-Read RNA)",
        "species": "Homo sapiens (GRCh38)",
        "source": "SMaHT somatic truth VCF + CCLE paired RNA SRR8615617",
        "alleles": COLO829_ALLELES,
        "allele_provenance": "Cellosaurus CVCL_1137",
        "vcf_variants": len(variants),
        "rna_translated_ranked": len(res.ranked_vaccine_peptides),
        "untranslated_excluded": len(variants) - len(res.ranked_vaccine_peptides),
        "zero_rna_control_ranked": len(zero_res.ranked_vaccine_peptides),
        "per_variant": per_variant,
        "epitope_metrics": _extract_epitope_metrics(all_eps),
    }


def _run_canine_wlos0001_benchmark(backend: str) -> dict[str, Any]:
    """Run Canine WLOS_0001 TP53 cross-species benchmark."""
    from isovar import ProteinSequenceCreator

    wlos_data = EXAMPLES_DIR / "wlos0001_tp53" / "data"
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        fasta = tmp_path / "canfam3-chr5-tp53-masked.fa"
        with gzip.open(wlos_data / (fasta.name + ".gz"), "rb") as src, fasta.open("wb") as dst:
            shutil.copyfileobj(src, dst)
        genome = Genome(
            reference_name="CanFam3.1",
            annotation_name="Ensembl",
            annotation_version=98,
            gtf_path_or_url=str(wlos_data / "tp53-ensembl-98.gtf"),
            transcript_fasta_paths_or_urls=[str(wlos_data / "tp53-transcripts-ensembl-98.fa")],
            protein_fasta_paths_or_urls=[str(wlos_data / "tp53-proteins-ensembl-98.fa")],
            genome_fasta_path_or_url=str(fasta),
            cache_directory_path=str(tmp_path / "pyensembl-cache"),
        )
        genome.index()
        variants = load_vcf(str(wlos_data / "wlos0001-tp53.vcf"), genome=genome)
        iso_res = run_isovar(
            variants=variants,
            alignment_file=str(wlos_data / "wlos0001-tp53.bam"),
            protein_sequence_creator=ProteinSequenceCreator(max_protein_sequences_per_variant=0),
        )

        lengths = [9]
        predictor = _make_predictor(CANINE_ILLUSTRATIVE_ALLELES, lengths, backend)
        # Default 5000 nM cutoff check
        res_default = run_vaxrank(
            isovar_results=iso_res,
            mhc_predictor=predictor,
            vaccine_peptide_length=25,
            vaccine_config=VaccineConfig(padding_around_mutation=0),
            epitope_config=EpitopeConfig(min_epitope_score=1e-100),
        )
        # Unfiltered diagnostic run so weak/non-binding illustrative alleles still report exact IC50
        diag_cfg = EpitopeConfig(
            score_expr="affinity.value.logistic_normalized(350.0, 150.0)",
            min_epitope_score=0.0,
        )
        res = run_vaxrank(
            isovar_results=iso_res,
            mhc_predictor=predictor,
            vaccine_peptide_length=25,
            vaccine_config=VaccineConfig(padding_around_mutation=0),
            epitope_config=diag_cfg,
        )

        ranked = res.ranked_vaccine_peptides
        top_vp = ranked[0][1][0]
        frag = top_vp.mutant_protein_fragment
        return {
            "dataset": "WLOS_0001 Canine Osteosarcoma",
            "antigen_category": "Cross-Species Somatic SNV (Canine TP53)",
            "species": "Canis lupus familiaris (CanFam3.1 / Ensembl 98)",
            "source": "Gardner et al. (2019) Commun Biol, tumor RNA SRR8691780",
            "alleles": CANINE_ILLUSTRATIVE_ALLELES,
            "allele_provenance": "Illustrative DLA-88*501:01 & DLA-88*034:01 (native DLA unpublished; TP53-only self reference)",
            "vcf_variants": len(variants),
            "rna_translated_ranked": len(ranked),
            "ranked_under_default_5000nm_cutoff": len(res_default.ranked_vaccine_peptides),
            "gene": frag.gene_name,
            "n_alt_reads": frag.n_alt_reads,
            "n_ref_reads": frag.n_ref_reads,
            "vaccine_peptide": top_vp.amino_acids,
            "combined_score": round(float(top_vp.combined_score), 4),
            "epitope_metrics": _extract_epitope_metrics(top_vp.epitopes),
        }


def _run_b16_mouse_benchmark(backend: str) -> dict[str, Any]:
    """Run classic Mouse B16-F10 melanoma benchmark."""
    genome_mouse = EnsemblRelease(93, species="mouse")
    b16_dir = TESTS_DATA / "b16.f10"
    variants = load_vcf(str(b16_dir / "b16.vcf"), genome=genome_mouse)
    iso_res = run_isovar(variants=variants, alignment_file=str(b16_dir / "b16.combined.sorted.bam"))

    lengths = [8, 9]
    predictor = _make_predictor(B16_ALLELES, lengths, backend)
    ep_cfg = EpitopeConfig(min_epitope_score=1e-100)
    res = run_vaxrank(
        isovar_results=iso_res,
        mhc_predictor=predictor,
        vaccine_peptide_length=25,
        vaccine_config=VaccineConfig(padding_around_mutation=0),
        epitope_config=ep_cfg,
    )

    per_variant = []
    all_eps = []
    for var, vps in res.ranked_vaccine_peptides:
        top_vp = vps[0]
        frag = top_vp.mutant_protein_fragment
        all_eps.extend(top_vp.epitopes)
        per_variant.append({
            "gene": frag.gene_name,
            "variant": var.short_description,
            "effect": frag.annotated_effect.short_description if frag.annotated_effect else "",
            "n_alt_reads": frag.n_alt_reads,
            "vaccine_peptide": top_vp.amino_acids,
            "combined_score": round(float(top_vp.combined_score), 4),
            "epitope_metrics": _extract_epitope_metrics(top_vp.epitopes),
        })

    return {
        "dataset": "B16-F10 Murine Melanoma",
        "antigen_category": "Murine Somatic SNV & Frameshift",
        "species": "Mus musculus (GRCm38 / Ensembl 93)",
        "source": "Castle et al. (2012) B16-F10 fixture (tests/data/b16.f10)",
        "alleles": B16_ALLELES,
        "allele_provenance": "C57BL/6 H-2b haplotype",
        "vcf_variants": len(variants),
        "rna_translated_ranked": len(res.ranked_vaccine_peptides),
        "unexpressed_excluded": len(variants) - len(res.ranked_vaccine_peptides),
        "per_variant": per_variant,
        "epitope_metrics": _extract_epitope_metrics(all_eps),
    }


def _run_cta_admission_benchmark(genome_human: EnsemblRelease, backend: str) -> dict[str, Any]:
    """Run OncoRef CTA admission gating & own-gene vs off-target self-proteome screening."""
    policy = CTAAdmissionPolicy(min_tumor_expression=5.0, expression_unit="TPM")
    cases = [
        ("PRAME", 25.0, "High-expression canonical CTA"),
        ("CTAG1B", 25.0, "High-expression canonical CTA (NY-ESO-1)"),
        ("MAGEA4", 25.0, "High-expression canonical CTA (MAGE family)"),
        ("PRAME", 1.0, "Below-threshold CTA control"),
        ("BIRC5", 25.0, "Non-canonical (normal tissue expression)"),
        ("CTAG2", 25.0, "Non-canonical (somatic leak review)"),
        ("ALB", 25.0, "Normal housekeeping/liver protein (fail-closed)"),
    ]

    gate_results = []
    admitted_antigens = []
    for sym, tpm, role in cases:
        gene = genome_human.genes_by_name(sym)[0]
        tx = max((t for t in gene.transcripts if t.protein_sequence), key=lambda t: len(t.protein_sequence))
        ev = PatientTumorExpressionEvidence(
            gene_id=gene.gene_id,
            sample_id="WHITEPAPER_CTA_DEMO",
            value=tpm,
            unit="TPM",
            evidence_source="salmon",
            evidence_version="1.10.0",
            assay="bulk_rna",
        )
        try:
            assessment = assess_cta_antigen(
                amino_acids=tx.protein_sequence,
                gene_id=gene.gene_id,
                genome=genome_human,
                tumor_expression=ev,
                policy=policy,
            )
            ag = assessment.antigen
            gate_results.append({
                "gene": sym,
                "gene_id": gene.gene_id,
                "tpm": tpm,
                "role": role,
                "status": ag.tumor_specificity.status,
                "rationale_code": ag.tumor_specificity.rationale_code,
                "oncoref_status": assessment.reference_evidence.specificity_status,
                "protein_length_aa": len(tx.protein_sequence),
                "excluded_cta_genes": len(ag.self_reference_excluded_gene_ids),
            })
            if ag.tumor_specificity.status == ATTESTATION_ADMITTED:
                admitted_antigens.append((sym, ag))
        except CTAAdmissionError as exc:
            gate_results.append({
                "gene": sym,
                "gene_id": gene.gene_id,
                "tpm": tpm,
                "role": role,
                "status": "rejected_error",
                "rationale_code": "not_in_oncoref_cta_universe",
                "error": str(exc),
                "protein_length_aa": len(tx.protein_sequence),
            })

    # Score admitted CTAs on illustrative human panel alleles (length 9 for crisp speed)
    lengths = [9]
    predictor = _make_predictor(CTA_PANEL_ALLELES, lengths, backend)
    ep_cfg = EpitopeConfig(min_epitope_score=1e-100)

    scored_ctas = []
    all_eps = []
    for sym, ag in admitted_antigens:
        eps = predict_epitopes(
            mhc_predictor=predictor,
            antigen=ag,
            genome=genome_human,
            epitope_config=ep_cfg,
        )
        all_eps.extend(eps)
        scored_ctas.append({
            "gene": sym,
            "protein_length_aa": len(ag.amino_acids),
            "epitope_metrics": _extract_epitope_metrics(eps, is_cta=True),
        })

    return {
        "dataset": "OncoRef CTA Admission & Self-Proteome Gate",
        "antigen_category": "Shared Self / Cancer-Testis Antigen (CTA)",
        "species": "Homo sapiens (GRCh38 / Ensembl 93)",
        "source": "oncoref CTA catalog (HPA / GTEx / TCGA / TARGET / Beat AML) + Ensembl 93",
        "alleles": CTA_PANEL_ALLELES,
        "allele_provenance": "Illustrative common HLA-I panel (threshold 5.0 TPM)",
        "evaluated_cases": len(cases),
        "admitted_count": len(admitted_antigens),
        "held_out_count": sum(1 for r in gate_results if r["status"] == "held_out"),
        "rejected_count": sum(1 for r in gate_results if r["status"] == "rejected_error"),
        "gate_results": gate_results,
        "scored_ctas": scored_ctas,
        "epitope_metrics": _extract_epitope_metrics(all_eps, is_cta=True),
    }


# ---------------------------------------------------------------------------
# Publication-quality vector SVG figure generation
# ---------------------------------------------------------------------------

def _setup_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
        "axes.edgecolor": "#cbd5e1",
        "axes.linewidth": 0.8,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.fontsize": 8.2,
        "svg.fonttype": "none",
    })


def _draw_box(ax, x, y, w, h, title, subtitle, facecolor, edgecolor, title_color="#0f172a"):
    box = mpatches.FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle="round,pad=0.012,rounding_size=0.018",
        facecolor=facecolor,
        edgecolor=edgecolor,
        linewidth=1.5,
    )
    ax.add_patch(box)
    ax.text(
        x + w / 2,
        y + h * 0.65,
        title,
        ha="center",
        va="center",
        fontsize=9.5,
        fontweight="bold",
        color=title_color,
    )
    ax.text(
        x + w / 2,
        y + h * 0.28,
        subtitle,
        ha="center",
        va="center",
        fontsize=7.6,
        color="#334155",
    )


def _render_fig1_openvax_stack(out_path: Path, versions: dict[str, str]):
    """Figure 1: OpenVax ecosystem architecture & typed handoffs into Vaxrank."""
    _setup_style()
    fig, ax = plt.subplots(figsize=(11.5, 6.2))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    ax.text(
        0.5,
        0.965,
        "Figure 1. OpenVax Software Architecture and Typed Data Handoffs into Vaxrank",
        ha="center",
        va="center",
        fontsize=12.5,
        fontweight="bold",
        color="#0f172a",
    )
    ax.text(
        0.5,
        0.928,
        "Strict separation of genomic consequence, RNA translation, MHC presentation, tissue safety, and clinical vaccine assembly",
        ha="center",
        va="center",
        fontsize=9,
        color="#475569",
    )

    # Layer labels on left
    layers = [
        (0.79, "1. Reference &\nEvidence Layer", "#475569"),
        (0.58, "2. Variant & RNA\nReconstruction", "#1d4ed8"),
        (0.37, "3. Immunogenicity\n& Ranking DSL", "#0f766e"),
        (0.13, "4. Vaccine Design\n& Clinical Dossier", "#7c2d12"),
    ]
    for ly, lbl, col in layers:
        ax.text(0.01, ly, lbl, ha="left", va="center", fontsize=8.5, fontweight="bold", color=col)

    # Layer 1: References
    _draw_box(ax, 0.16, 0.73, 0.19, 0.13, f"PyEnsembl ({versions['pyensembl']})", "Genome annotations,\ntranscripts & proteomes", "#f1f5f9", "#64748b")
    _draw_box(ax, 0.37, 0.73, 0.19, 0.13, f"OncoRef ({versions['oncoref']})", "HPA/GTEx/TCGA/TARGET\nCTA & tissue-risk rules", "#fef3c7", "#d97706")
    _draw_box(ax, 0.58, 0.73, 0.19, 0.13, f"Hitlist ({versions['hitlist']})", "HLA Ligand Atlas & MS\nimmunopeptidomics", "#fef3c7", "#d97706")
    _draw_box(ax, 0.79, 0.73, 0.19, 0.13, "ORFdata / Osteosarc", f"ncORFs ({versions['orfdata']}) &\nSid corpus ({versions['osteosarc']})", "#f1f5f9", "#64748b")

    # Layer 2: Varcode + Isovar
    _draw_box(ax, 0.16, 0.52, 0.36, 0.13, f"Varcode ({versions['varcode']})", "Somatic SNV/indel/SV consequences, EffectCandidate,\nMutantTranscript & patient-baseline models", "#dbeafe", "#2563eb")
    _draw_box(ax, 0.56, 0.52, 0.42, 0.13, f"Isovar ({versions['isovar']})", "Tumor RNA read assembly, phasing, viral-rna ORFs,\nfusion/SV junction verification & ncORF translation", "#dbeafe", "#2563eb")

    # Layer 3: MHCgnomes + MHCtools + Topiary
    _draw_box(ax, 0.16, 0.31, 0.22, 0.13, f"MHCgnomes ({versions['mhcgnomes']})", "Species-agnostic MHC\nallele parsing (HLA/DLA/H2)", "#ccfbf1", "#0d9488")
    _draw_box(ax, 0.41, 0.31, 0.26, 0.13, f"MHCtools ({versions['mhctools']})", "MHCflurry, NetMHCpan,\nNetMHCIIpan & Pepsickle", "#ccfbf1", "#0d9488")
    _draw_box(ax, 0.70, 0.31, 0.28, 0.13, f"Topiary ({versions['topiary']})", "Scoring/filter DSL, cached scans,\nforeignness & policy evaluation", "#ccfbf1", "#0d9488")

    # Layer 4: Vaxrank core
    _draw_box(
        ax,
        0.16,
        0.04,
        0.82,
        0.18,
        f"Vaxrank ({versions['vaxrank']}) — Unified Multi-Modality Vaccine Design & Audit Engine",
        "VaccineAntigen admission (SNV / indel / fusion / viral / CTA / splice)  •  Exact self-proteome & HPA IHC gating\n"
        "Longitudinal & clonality support  •  Peptide & DnaChisel mRNA assembly  •  PDF/HTML/ASCII/Excel + lossless replay",
        "#ffedd5",
        "#c2410c",
        title_color="#7c2d12",
    )

    arrow_kw = dict(arrowstyle="-|>,head_width=0.28,head_length=0.45", lw=1.35, color="#475569")
    # Downward flows
    ax.annotate("", xy=(0.255, 0.652), xytext=(0.255, 0.728), arrowprops=arrow_kw)
    ax.annotate("", xy=(0.885, 0.652), xytext=(0.885, 0.728), arrowprops=arrow_kw)
    ax.annotate("", xy=(0.558, 0.585), xytext=(0.522, 0.585), arrowprops=arrow_kw)
    ax.annotate("", xy=(0.408, 0.375), xytext=(0.382, 0.375), arrowprops=arrow_kw)
    ax.annotate("", xy=(0.698, 0.375), xytext=(0.672, 0.375), arrowprops=arrow_kw)
    # Varcode/Isovar -> MHCtools/Topiary & Vaxrank
    ax.annotate("", xy=(0.54, 0.442), xytext=(0.68, 0.518), arrowprops=arrow_kw)
    ax.annotate("", xy=(0.82, 0.442), xytext=(0.82, 0.518), arrowprops=arrow_kw)
    # Topiary -> Vaxrank
    ax.annotate("", xy=(0.84, 0.222), xytext=(0.84, 0.308), arrowprops=arrow_kw)
    ax.annotate("", xy=(0.54, 0.222), xytext=(0.54, 0.308), arrowprops=arrow_kw)
    # OncoRef & Hitlist direct safety/MS feeds to Vaxrank (subtle dashed orange)
    dashed_kw = dict(arrowstyle="-|>,head_width=0.25,head_length=0.4", lw=1.2, ls="--", color="#b45309")
    ax.annotate("", xy=(0.40, 0.222), xytext=(0.465, 0.728), arrowprops=dict(**dashed_kw, connectionstyle="arc3,rad=0.14"))
    ax.annotate("", xy=(0.66, 0.222), xytext=(0.675, 0.728), arrowprops=dict(**dashed_kw, connectionstyle="arc3,rad=-0.08"))

    fig.tight_layout(pad=0.3)
    fig.savefig(out_path, format="svg", bbox_inches="tight")
    plt.close(fig)


def _render_fig2_cross_dataset_funnel(out_path: Path, results: dict[str, Any]):
    """Figure 2: Multi-dataset antigen-category admission & RNA verification funnel."""
    _setup_style()
    sid = results["sid"]
    siha = results["siha"]
    hcc = results["hcc1395"]
    colo = results["colo829"]
    wlos = results["wlos0001"]
    b16 = results["b16"]
    cta = results["cta"]

    labels = [
        "Sid Osteosarcoma\n(Complex + SV Audit)",
        "SiHa HPV16 E7\n(Viral Oncoprotein)",
        "COLO829/BL\n(SMaHT + CCLE RNA)",
        "OncoRef CTA Gate\n(Shared Self Antigens)",
        "Mouse B16-F10\n(SNV + Frameshift)",
        "HCC1395/BL cDNA\n(ONT SRR23456710)",
        "HCC1395/BL dRNA\n(ONT SRR23456709)",
        "Canine WLOS_0001\n(CanFam3.1 TP53)",
    ]

    admitted = [
        sid["assembled_complex_antigens"],
        siha["admitted_complete_orfs"],
        colo["rna_translated_ranked"],
        cta["admitted_count"],
        b16["rna_translated_ranked"],
        hcc["cdna_rna_translated"],
        hcc["direct_rna_ranked_peptides"],
        wlos["rna_translated_ranked"],
    ]
    held_out = [
        sid["sv_held_out_no_translation"],
        siha["held_out_partial_orfs"],
        colo["untranslated_excluded"],
        cta["held_out_count"] + cta["rejected_count"],
        b16["unexpressed_excluded"],
        hcc["cdna_untranslated_excluded"],
        hcc["vcf_variants"] - hcc["direct_rna_ranked_peptides"],
        wlos["vcf_variants"] - wlos["rna_translated_ranked"],
    ]
    notes = [
        "12 RNA-verified; 9 SVs held out (no translation)",
        "1 complete 98-aa E7 (L28F); 12 partials held out",
        "7 translated (NAXD+6); SH3BP4 untranslated",
        "3 canonical >=5 TPM; 3 held out; ALB rejected",
        "4 RNA-expressed (incl. Klf6 fs); 1 unexpressed",
        "PRDX5 p.F157L translated; OSTC untranslated",
        "18 alt reads, 0 default translations (no DNA fallback)",
        "TP53 297 alt / 107 ref RNA reads (CanFam3.1)",
    ]

    y = np.arange(len(labels))[::-1]
    fig, ax = plt.subplots(figsize=(11.2, 5.4))

    ax.barh(y, admitted, height=0.58, color="#0d9488", label="Admitted & RNA/source verified")
    ax.barh(y, held_out, left=admitted, height=0.58, color="#e2e8f0", edgecolor="#94a3b8", hatch="///", label="Held out / untranslated / fail-closed")

    for yi, a, h, note in zip(y, admitted, held_out, notes):
        ax.text(a + h + 0.45, yi, note, va="center", ha="left", fontsize=8.2, color="#1e293b")
        if a > 0:
            ax.text(a / 2, yi, str(a), va="center", ha="center", fontsize=8.5, fontweight="bold", color="white")
        if h > 0:
            ax.text(a + h / 2, yi, str(h), va="center", ha="center", fontsize=8.2, fontweight="bold", color="#475569")

    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlabel("Candidate Antigens / Loci Evaluated")
    ax.set_xlim(0, 34)
    ax.set_title("Figure 2. Cross-Dataset Antigen Admission and Fail-Closed Evidence Gating Across Public Benchmarks")
    ax.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#cbd5e1")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle=":", alpha=0.5)

    fig.tight_layout()
    fig.savefig(out_path, format="svg", bbox_inches="tight")
    plt.close(fig)


def _render_fig3_sid_platform_and_policies(out_path: Path, sid: dict[str, Any]):
    """Figure 3: Two-panel Sid osteosarcoma platform ORF audit & policy self-trimming comparison."""
    _setup_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.6), gridspec_kw={"width_ratios": [1.0, 1.25]})

    # Panel A: Cross-platform ORF audit (44 loci x 164 products)
    plats = sid["platform_orf_audit"]
    p_names = [f"{r['platform']}\n({r['completed_products']} prod.)" for r in plats]
    alt_ev = [r["variants_with_alt_evidence"] for r in plats]
    val_win = [r["variants_with_validated_protein_window"] for r in plats]
    exact = [r["variants_exact"] for r in plats]

    x = np.arange(len(p_names))
    w = 0.25
    b1 = ax1.bar(x - w, alt_ev, width=w, color="#93c5fd", label="Alt RNA evidence")
    b2 = ax1.bar(x, val_win, width=w, color="#2563eb", label="Validated protein window")
    b3 = ax1.bar(x + w, exact, width=w, color="#1e3a8a", label="Exact coding match")
    ax1.axhline(44, ls="--", lw=1.0, color="#64748b", label="44 assessed loci")

    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            ax1.text(bar.get_x() + bar.get_width() / 2, h + 0.8, str(int(h)), ha="center", va="bottom", fontsize=8)

    ax1.set_xticks(x)
    ax1.set_xticklabels(p_names)
    ax1.set_ylabel("Sid Vaccine Loci (out of 44)")
    ax1.set_ylim(0, 50)
    ax1.set_title("A. Cross-Platform RNA ORF Audit (164 Products)")
    ax1.legend(loc="upper right", fontsize=7.6, frameon=True)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(axis="y", linestyle=":", alpha=0.5)

    # Panel B: Policy self-score before vs after self-trimming (w=0.25) under presentation-ba-v1
    eligible = [r for r in sid["policy_records"] if r["passes_rna_filters"]]
    c_labels = [
        r["id"].replace("dync1h1-", "DYNC1H1\n").replace("exoc4-", "EXOC4\n").replace("mrna-", "")
        for r in eligible
    ]
    ov1_self = [r["openvax_v1"]["self_score"] for r in eligible]
    pba_self = [r["alternatives"]["presentation-ba-v1"]["self_score"] for r in eligible]
    trim_self = [r["alternatives"]["presentation-ba-v1"]["self_trim_self_score"] for r in eligible]

    x2 = np.arange(len(c_labels))
    w2 = 0.26
    ax2.bar(x2 - w2, ov1_self, width=w2, color="#94a3b8", label="openvax-v1 (frozen BA)")
    ax2.bar(x2, pba_self, width=w2, color="#f59e0b", label="presentation-ba-v1 (untrimmed)")
    ax2.bar(x2 + w2, trim_self, width=w2, color="#0d9488", label="presentation-ba-v1 + self-trim (w=0.25)")

    for i, (u, t) in enumerate(zip(pba_self, trim_self)):
        if u > 0 and t < u - 1e-4:
            pct = (1.0 - t / u) * 100.0
            ax2.annotate(
                f"-{pct:.0f}%",
                xy=(i + w2, t),
                xytext=(i + w2, u + 0.018),
                ha="center",
                fontsize=7.8,
                fontweight="bold",
                color="#0f766e",
                arrowprops=dict(arrowstyle="->", lw=0.9, color="#0f766e"),
            )

    ax2.set_xticks(x2)
    ax2.set_xticklabels(c_labels, fontsize=7.8)
    ax2.set_ylabel("Non-CTA Self-Epitope Score")
    ax2.set_ylim(0, max(pba_self + [0.25]) * 1.24)
    ax2.set_title("B. Policy Self-Content & Self-Trimming (100% Target Retention)")
    ax2.legend(loc="upper right", fontsize=7.6, frameon=True)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.grid(axis="y", linestyle=":", alpha=0.5)

    fig.suptitle(
        "Figure 3. Sid (IPISRC044) Human Osteosarcoma Platform Coverage and Selection Policy Benchmarks",
        fontsize=11.5,
        fontweight="bold",
        y=1.01,
    )
    fig.tight_layout()
    fig.savefig(out_path, format="svg", bbox_inches="tight")
    plt.close(fig)


def _render_fig4_epitope_landscape(out_path: Path, results: dict[str, Any], backend: str):
    """Figure 4: Predicted affinity & self-proteome filtering across antigen categories."""
    _setup_style()
    entries = [
        ("SiHa HPV16 E7\n(Viral ORF)", results["siha"]["epitope_metrics"], "#7c3aed"),
        ("HCC1395 PRDX5\n(ONT cDNA SNV)", results["hcc1395"]["epitope_metrics"], "#2563eb"),
        ("COLO829 7 Genes\n(CCLE RNA SNVs)", results["colo829"]["epitope_metrics"], "#0284c7"),
        ("Canine WLOS_0001\n(TP53, DLA-88*)", results["wlos0001"]["epitope_metrics"], "#d97706"),
        ("Mouse B16-F10\n(H2-Kb/Db SNV+FS)", results["b16"]["epitope_metrics"], "#dc2626"),
        ("OncoRef CTAs\n(PRAME/CTAG1B/MAGEA4)", results["cta"]["epitope_metrics"], "#0d9488"),
    ]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.7), gridspec_kw={"width_ratios": [1.15, 1.0]})

    names = [e[0] for e in entries]
    best_ic50s = [e[1]["best_ic50_nm"] or 10000.0 for e in entries]
    colors = [e[2] for e in entries]
    y = np.arange(len(names))[::-1]

    ax1.barh(y, best_ic50s, height=0.55, color=colors, alpha=0.88)
    ax1.set_xscale("log")
    ax1.axvline(50, ls="--", lw=1.1, color="#15803d", label="Strong binder (50 nM)")
    ax1.axvline(500, ls=":", lw=1.1, color="#b45309", label="Binder threshold (500 nM)")
    for yi, (_lbl, m, _c) in zip(y, entries):
        ic50 = m["best_ic50_nm"]
        pep = m["best_ic50_peptide"] or "n/a"
        al = m["best_ic50_allele"] or ""
        if ic50 is not None:
            ax1.text(ic50 * 1.18, yi, f"{ic50:.1f} nM ({pep}, {al})", va="center", ha="left", fontsize=7.6, color="#1e293b")

    ax1.set_yticks(y)
    ax1.set_yticklabels(names, fontsize=8.2)
    ax1.set_xlabel("Best Target Non-Self Predicted Affinity IC50 (nM, log scale)")
    ax1.set_xlim(1, max(best_ic50s + [5000]) * 60)
    pred_tag = {
        "netmhcpan": "NetMHCpan",
        "mhcflurry": "MHCflurry",
        "random": "Random Smoke Predictor",
    }.get(backend, backend)
    ax1.set_title(f"A. Top Non-Self Epitope Affinity ({pred_tag})")
    ax1.legend(loc="lower right", fontsize=7.6, frameon=True)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(axis="x", linestyle=":", alpha=0.45)

    # Panel B: Exact self-proteome screening across all predicted window epitopes
    non_self = [e[1]["target_non_self"] for e in entries]
    self_filt = [e[1]["all_window_self_filtered"] for e in entries]
    pct_non_self = [
        (ns / (ns + sf) * 100.0) if (ns + sf) > 0 else 0.0
        for ns, sf in zip(non_self, self_filt)
    ]
    pct_self = [100.0 - p if (ns + sf) > 0 else 0.0 for p, ns, sf in zip(pct_non_self, non_self, self_filt)]

    ax2.barh(y, pct_non_self, height=0.55, color="#0d9488", label="Retained target non-self")
    ax2.barh(y, pct_self, left=pct_non_self, height=0.55, color="#ef4444", alpha=0.78, label="Screened out (exact self-proteome)")
    for yi, ns, sf in zip(y, non_self, self_filt):
        ax2.text(101.5, yi, f"{ns} target / {sf} self", va="center", ha="left", fontsize=7.8, color="#1e293b")

    ax2.set_yticks(y)
    ax2.set_yticklabels([""] * len(names))
    ax2.set_xlabel("Share of Predicted Window Epitopes (%)")
    ax2.set_xlim(0, 148)
    ax2.set_title("B. Window Self-Proteome Screening")
    ax2.legend(loc="lower right", fontsize=7.6, frameon=True)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.grid(axis="x", linestyle=":", alpha=0.45)

    fig.suptitle(
        "Figure 4. Cross-Category Epitope Affinity Landscape and Exact Self-Proteome Safety Filtering",
        fontsize=11.5,
        fontweight="bold",
        y=1.01,
    )
    fig.tight_layout()
    fig.savefig(out_path, format="svg", bbox_inches="tight")
    plt.close(fig)


def run_all(
    output_dir: Path,
    figures_dir: Path,
    offline_smoke: bool = False,
    predictor_name: str = "auto",
) -> dict[str, Any]:
    os.environ.setdefault("MPLCONFIGDIR", tempfile.gettempdir())
    os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "2")
    os.environ.setdefault("OMP_NUM_THREADS", "2")
    output_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)

    backend = _resolve_predictor_backend(predictor_name, offline_smoke=offline_smoke)
    versions = {
        pkg: _pkg_version(pkg)
        for pkg in (
            "vaxrank",
            "varcode",
            "isovar",
            "mhctools",
            "topiary",
            "mhcgnomes",
            "oncoref",
            "hitlist",
            "orfdata",
            "osteosarc",
            "pirlygenes",
            "pyensembl",
            "mhcflurry",
        )
    }

    genome_human = EnsemblRelease(93)

    print(f"Using predictor backend: {backend}", flush=True)
    print("[1/7] Loading pinned Sid osteosarcoma benchmarks...", flush=True)
    sid_res = _collect_sid_benchmark()
    print("[2/7] Running SiHa HPV16 E7 viral benchmark...", flush=True)
    siha_res = _run_siha_benchmark(genome_human, backend=backend)
    print("[3/7] Running HCC1395/BL ONT cDNA vs direct RNA benchmark...", flush=True)
    hcc_res = _run_hcc1395_benchmark(genome_human, backend=backend)
    print("[4/7] Running COLO829/BL SMaHT + CCLE RNA benchmark...", flush=True)
    colo_res = _run_colo829_benchmark(genome_human, backend=backend)
    print("[5/7] Running Canine WLOS_0001 TP53 benchmark...", flush=True)
    wlos_res = _run_canine_wlos0001_benchmark(backend=backend)
    print("[6/7] Running Mouse B16-F10 benchmark...", flush=True)
    b16_res = _run_b16_mouse_benchmark(backend=backend)
    print("[7/7] Running OncoRef CTA admission & self-proteome benchmark...", flush=True)
    cta_res = _run_cta_admission_benchmark(genome_human, backend=backend)

    results = {
        "schema_version": "vaxrank.whitepaper.benchmarks.v1",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "predictor_backend": backend,
        "package_versions": versions,
        "sid": sid_res,
        "siha": siha_res,
        "hcc1395": hcc_res,
        "colo829": colo_res,
        "wlos0001": wlos_res,
        "b16": b16_res,
        "cta": cta_res,
    }

    results_path = output_dir / "benchmark_results.json"
    results_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")

    _render_fig1_openvax_stack(figures_dir / "fig1_openvax_stack.svg", versions)
    _render_fig2_cross_dataset_funnel(figures_dir / "fig2_cross_dataset_funnel.svg", results)
    _render_fig3_sid_platform_and_policies(figures_dir / "fig3_sid_platform_and_policies.svg", results["sid"])
    _render_fig4_epitope_landscape(
        figures_dir / "fig4_epitope_landscape.svg", results, backend=backend
    )
    return results


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--offline-smoke",
        action="store_true",
        help="Use RandomBindingPredictor for offline CI verification.",
    )
    parser.add_argument(
        "--predictor",
        choices=("auto", "netmhcpan", "mhcflurry", "random"),
        default="auto",
        help="MHC predictor backend (default: auto -> netmhcpan if installed, else mhcflurry).",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=REPO_ROOT / "examples" / "whitepaper",
        help="Directory for benchmark_results.json.",
    )
    parser.add_argument(
        "--figures-dir",
        type=Path,
        default=None,
        help="Directory for rendered SVG figures (defaults to docs/assets/whitepaper/ unless --offline-smoke).",
    )
    args = parser.parse_args(argv)
    figures_dir = args.figures_dir or (
        args.output_dir / "figures"
        if args.offline_smoke
        else REPO_ROOT / "docs" / "assets" / "whitepaper"
    )
    results = run_all(
        args.output_dir,
        figures_dir,
        offline_smoke=args.offline_smoke,
        predictor_name=args.predictor,
    )
    print(f"Wrote {args.output_dir / 'benchmark_results.json'} and 4 SVG figures to {figures_dir}")
    print(
        f"Summary ({results['predictor_backend']}): "
        f"SiHa best IC50={results['siha']['epitope_metrics']['best_ic50_nm']} nM | "
        f"HCC1395={results['hcc1395']['epitope_metrics']['best_ic50_nm']} nM | "
        f"COLO829={results['colo829']['epitope_metrics']['best_ic50_nm']} nM | "
        f"WLOS_0001={results['wlos0001']['epitope_metrics']['best_ic50_nm']} nM | "
        f"B16={results['b16']['epitope_metrics']['best_ic50_nm']} nM | "
        f"CTA={results['cta']['epitope_metrics']['best_ic50_nm']} nM"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
