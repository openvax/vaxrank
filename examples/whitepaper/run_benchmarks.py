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
   PRAME, CTAG1B, MAGEA4 (admitted), PRAME low-TPM & BIRC5 / MAGEA3 (held out), and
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
    if name == "vaxrank":
        from vaxrank.version import __version__

        return __version__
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
        "_ranked_vaccine_peptides": res.ranked_vaccine_peptides,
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
        ("MAGEA3", 25.0, "Unsafe legacy CTA (normal tissue risk)"),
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

    def _cta_25mer_ranked(sym_ag_list):
        out = []
        for _sym, ag in sym_ag_list:
            ag_eps = [e for e in all_eps if e.source_sequence == ag.amino_acids and not e.occurs_in_non_CTA_reference]
            if not ag_eps:
                continue
            best_ep = max(ag_eps, key=lambda e: e.epitope_score)
            start = max(0, min(len(ag.amino_acids) - 25, best_ep.offset - 8))
            end = min(len(ag.amino_acids), start + 25)
            win_ag = ag.sliced(start, end)
            win_eps = []
            for ep in ag_eps:
                if ep.offset >= start and ep.offset + len(ep.sequence) <= end:
                    import dataclasses

                    win_eps.append(dataclasses.replace(ep, source_sequence=win_ag.amino_acids, offset=ep.offset - start))
            if win_eps:
                out.append((win_ag, [VaccinePeptide(antigen=win_ag, epitopes=win_eps, combined_score_expr="window_epitope_score")]))
        return out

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
        "_admitted_cta_ranked": _cta_25mer_ranked(admitted_antigens),
    }


def _run_cis_and_germline_benchmark(genome_human: EnsemblRelease) -> dict[str, Any]:
    """Benchmark cis-somatic MNV collapse, germline self-proteome overlay, and unphased codon guard."""
    import varcode
    from varcode import MolecularPhaseResolver

    from vaxrank.cis_phasing import _ClusterCisSource, top_collapsed_effect_for_variant
    from vaxrank.reference_proteome import GermlineProteomeOverlay, ReferenceProteome

    cis_cases = []
    for gene, coords, expected_desc, ghost_descs in (
        ("PTBP3", [("9", 112297849, "G", "A"), ("9", 112297850, "G", "A")], "p.P43F", ["p.P43L", "p.P43S"]),
        ("KATNA1", [("6", 149603275, "G", "A"), ("6", 149603276, "G", "A")], "p.P241L", ["p.P241S"]),
    ):
        variants = [varcode.Variant(c, p, r, a, genome=genome_human) for c, p, r, a in coords]
        resolver = MolecularPhaseResolver(_ClusterCisSource(variants))
        collapsed = varcode.VariantCollection(variants).effects(
            phase_resolver=resolver,
            collapse_cis=True,
        )
        joint_effect = top_collapsed_effect_for_variant(variants[0], collapsed)
        tx = joint_effect.transcript
        naive_effects = sorted({
            eff.short_description
            for v in variants
            if (eff := v.effect_on_transcript(tx)) is not None and eff.short_description
        })
        cis_cases.append({
            "gene": gene,
            "dataset": "COLO829",
            "n_split_vcf_records": len(variants),
            "naive_independent_effects": naive_effects,
            "ghost_effects_eliminated": sorted(set(naive_effects) & set(ghost_descs)),
            "cis_collapsed_effect": joint_effect.short_description,
            "matches_expected": joint_effect.short_description == expected_desc,
            "n_collapsed_entries": len(collapsed.filter(lambda e: getattr(getattr(e, "transcript", None), "id", None) == tx.id)),
        })

    # Real COLO829 PRC1 germline polymorphism (p.Y511C, chr15:90970444 T>C)
    germ = varcode.Variant("15", 90970444, "T", "C", genome=genome_human)
    germline_self_9mer = "GTVCHSPVS"
    somatic_compound_9mer = "PIFEGTVCH"
    ref_plain = ReferenceProteome(genome_human, min_kmer_length=9, max_kmer_length=9)
    overlay = GermlineProteomeOverlay.from_variants([germ])
    ref_with_germ = ReferenceProteome(
        genome_human,
        min_kmer_length=9,
        max_kmer_length=9,
        germline_variants=overlay,
    )
    germline_audit = {
        "gene": "PRC1",
        "dataset": "COLO829",
        "germline_variant": "chr15:90970444 T>C (p.Y511C)",
        "germline_peptide": germline_self_9mer,
        "somatic_compound_peptide": somatic_compound_9mer,
        "plain_ref_catches_germline_self": bool(ref_plain.contains(germline_self_9mer)),
        "germline_overlay_catches_germline_self": bool(ref_with_germ.contains(germline_self_9mer)),
        "germline_overlay_preserves_somatic_neoepitope": not bool(ref_with_germ.contains(somatic_compound_9mer)),
    }

    # Unphased same-codon fail-closed guard (SNV+SNV and SNV+indel in DNA-only mode)
    from vaxrank.cli.entry_point import _dna_only_isovar_results

    ptbp3_variants = [
        varcode.Variant("9", 112297849, "G", "A", genome=genome_human),
        varcode.Variant("9", 112297850, "G", "A", genome=genome_human),
    ]
    unphased_dna = _dna_only_isovar_results(VariantCollection(ptbp3_variants))
    from vaxrank.cis_phasing import reconcile_cis_somatic_isovar_results

    reconciled_unphased = reconcile_cis_somatic_isovar_results(
        unphased_dna,
        allow_dna_only_fallback=True,
    )
    unphased_guard = {
        "input_unphased_same_codon_variants": len(ptbp3_variants),
        "dna_emitted_after_guard": len(reconciled_unphased.results),
        "skipped_unphased_same_codon": len(reconciled_unphased.skipped_unphased_same_codon),
    }

    return {
        "cis_mnv_cases": cis_cases,
        "germline_self_proteome": germline_audit,
        "unphased_same_codon_guard": unphased_guard,
    }


def _run_construct_design_benchmark(
    colo_ranked: list,
    cta_ranked: list,
    backend: str,
) -> dict[str, Any]:
    """Benchmark multi-pool SLP formulation, mRNA joint junction optimization, CDS QC, and scalar properties."""
    from vaxrank.manufacturability import ManufacturabilityScores
    from vaxrank.mrna import (
        RNAConstructConfig,
        assemble_mrna_constructs,
        validate_translated_construct,
    )
    from vaxrank.mrna_cds import compute_mrna_sequence_qc
    from vaxrank.peptide import PeptideConstructConfig, assemble_peptide_constructs
    from vaxrank.peptide_pools import PeptidePoolPolicy, summarize_peptide_pools

    # Combine ranked COLO829 somatic SLPs + admitted CTA windows for multi-pool formulation
    combined_ranked = list(colo_ranked) + list(cta_ranked)
    pool_sweep = []
    policy = PeptidePoolPolicy()
    for n_pools in (2, 3, 4):
        constructs = assemble_peptide_constructs(
            combined_ranked,
            options=PeptideConstructConfig(
                mode="slp",
                max_antigen_length_aa=25,
                max_constructs=20,
                num_pools=n_pools,
                pool_partition=policy,
            ),
        )
        summary = summarize_peptide_pools(
            constructs,
            num_pools_requested=n_pools,
            policy=policy,
        )
        assert summary is not None
        gravy_vals = [p["mean_max_gravy"] for p in summary["pools"] if p["mean_max_gravy"] is not None]
        charge_vals = [p["mean_net_charge"] for p in summary["pools"] if p["mean_net_charge"] is not None]
        cys_counts = [p["cys_peptides"] for p in summary["pools"]]
        if n_pools == 2:
            pool_sweep.append({
                "num_pools": 1,
                "n_constructs": len(constructs),
                "single_pool_same_allele_pairs": summary["single_pool_same_allele_pairs"],
                "partitioned_same_allele_pairs": summary["single_pool_same_allele_pairs"],
                "cys_max_per_pool": sum(cys_counts),
                "gravy_spread": 0.0,
                "charge_spread": 0.0,
            })
        pool_sweep.append({
            "num_pools": n_pools,
            "n_constructs": len(constructs),
            "single_pool_same_allele_pairs": summary["single_pool_same_allele_pairs"],
            "partitioned_same_allele_pairs": summary["partitioned_same_allele_pairs"],
            "cys_max_per_pool": max(cys_counts) if cys_counts else 0,
            "gravy_spread": round(max(gravy_vals) - min(gravy_vals), 3) if len(gravy_vals) > 1 else 0.0,
            "charge_spread": round(max(charge_vals) - min(charge_vals), 3) if len(charge_vals) > 1 else 0.0,
        })

    # Scalar topiary.peptide_properties parity against batch evaluation
    slp_seqs = [
        c.sequence
        for c in assemble_peptide_constructs(
            combined_ranked,
            options=PeptideConstructConfig(mode="slp", max_antigen_length_aa=25, max_constructs=20),
        )
    ]
    batch_scores = ManufacturabilityScores.from_amino_acids_batch(slp_seqs)
    scalar_matches = sum(
        1 for seq in slp_seqs if ManufacturabilityScores.from_amino_acids(seq) == batch_scores[seq]
    )

    # Joint mRNA antigen-order + linker junction optimization on top 5 COLO829 antigens
    top5_colo = list(colo_ranked[:5])
    junc_predictor = _make_predictor(COLO829_ALLELES, [9], backend)
    mrna_opts = RNAConstructConfig(
        signal_peptide="tPA",
        include_mitd=True,
        linker="(G4S)2",
        utr_5p="HBB",
        utr_3p="HBB_FI",
        poly_a_length=120,
        antigens_per_construct=5,
        max_constructs=1,
        max_antigen_length_aa=25,
        optimize_linkers=True,
        junction_optimization={"optimize_order": True},
        junction_kmer_lengths=(9,),
        codon_method="use_best_codon",
    )
    [mrna_construct] = assemble_mrna_constructs(
        top5_colo,
        options=mrna_opts,
        mhc_predictor=junc_predictor,
        mhc_alleles=COLO829_ALLELES,
        target_alleles=COLO829_ALLELES,
        host_taxon_id=9606,
    )
    validate_translated_construct(mrna_construct)
    jswap = mrna_construct.components.get("junction_swap") or {}
    qc = compute_mrna_sequence_qc(mrna_construct.cds_nt, species="h_sapiens")

    return {
        "peptide_pool_sweep": pool_sweep,
        "manufacturability_scalar_parity": {
            "n_constructs": len(slp_seqs),
            "scalar_equals_batch": scalar_matches,
        },
        "mrna_joint_optimization": {
            "n_antigens": len(mrna_construct.antigen_names),
            "antigen_names": list(mrna_construct.antigen_names),
            "solver": jswap.get("solver", "fixed_order"),
            "reordered": bool(jswap.get("reordered", False)),
            "chosen_linkers": list(jswap.get("chosen") or ()),
            "default_burden_strong": int(jswap.get("default_burden_strong", 0) or 0),
            "default_burden_mild": int(jswap.get("default_burden_mild", 0) or 0),
            "fixed_order_burden_strong": int(jswap.get("fixed_order_burden_strong", jswap.get("burden_strong", 0)) or 0),
            "fixed_order_burden_mild": int(jswap.get("fixed_order_burden_mild", jswap.get("burden_mild", 0)) or 0),
            "optimized_burden_strong": int(jswap.get("burden_strong", 0) or 0),
            "optimized_burden_mild": int(jswap.get("burden_mild", 0) or 0),
            "cds_aa_len": len(mrna_construct.cds_aa),
            "cds_nt_len": len(mrna_construct.cds_nt),
            "full_nt_len": len(mrna_construct.full_nt),
            "biotite_translation_verified": True,
            "cds_qc": {
                "gc_fraction": round(float(qc["gc_fraction"]), 4) if qc.get("gc_fraction") is not None else None,
                "min_window_gc": round(float(qc["min_window_gc"]), 4) if qc.get("min_window_gc") is not None else None,
                "max_window_gc": round(float(qc["max_window_gc"]), 4) if qc.get("max_window_gc") is not None else None,
                "uridine_fraction": round(float(qc["uridine_fraction"]), 4) if qc.get("uridine_fraction") is not None else None,
                "uu_dinucleotide_count": int(qc.get("uu_dinucleotide_count", 0)),
                "max_homopolymer_length": int(qc.get("max_homopolymer_length", 0)),
                "t7_terminator_count": int(qc.get("t7_terminator_count", 0)),
                "cai": round(float(qc["cai"]), 4) if qc.get("cai") is not None else None,
                "synthesis_flags": list(qc.get("synthesis_flags") or ()),
            },
        },
        "_colo_peptide_constructs": assemble_peptide_constructs(
            top5_colo,
            options=PeptideConstructConfig(mode="slp", max_antigen_length_aa=25, max_constructs=5),
        ),
    }


def _run_longitudinal_and_normal_benchmark() -> dict[str, Any]:
    """Benchmark matched-normal coverage adequacy and longitudinal persistence/loss gates."""
    from vaxrank.longitudinal_observations import (
        AssayObservation,
        all_positive_sites_reassessed,
        summarize_observations,
    )
    from vaxrank.normal_observations import (
        MatchedNormalObservation,
        adjudicate_somatic_attestation_with_normal,
        summarize_normal_assessment,
    )

    base_att = TumorSpecificityAttestation(
        status=ATTESTATION_ADMITTED,
        evidence_kind="somatic_tumor_dna_rna",
        evidence_source="benchmark",
        patient_specific=True,
    )
    normal_cases = []
    for label, obs in (
        (
            "Adequate normal DNA (0/45x)",
            (MatchedNormalObservation(assay="DNA", library_id="N_WGS", pipeline="isovar", tissue="blood", alt_count=0, depth=45),),
        ),
        (
            "Low-coverage normal DNA (0/4x)",
            (MatchedNormalObservation(assay="DNA", library_id="N_WGS_LOW", pipeline="isovar", tissue="blood", alt_count=0, depth=4),),
        ),
        (
            "Observed normal alt (4/50x)",
            (MatchedNormalObservation(assay="DNA", library_id="N_WGS_ALT", pipeline="isovar", tissue="blood", alt_count=4, depth=50),),
        ),
    ):
        summary = summarize_normal_assessment(base_att, obs)
        updated = adjudicate_somatic_attestation_with_normal(base_att, obs)
        normal_cases.append({
            "case": label,
            "normal_dna_state": summary["normal_dna_state"],
            "attestation_status": updated.status,
            "review_reasons": list(summary["review_reasons"]),
        })

    # Longitudinal persistence vs underpowered follow-up vs site-matched loss
    obs_list = [
        # Target A: persistent across T0 and T2 (site-matched)
        AssayObservation(
            target_id="ARHGAP5_SNV", patient_id="P1", timepoint="T0", timepoint_order=0,
            region_id="primary", assay="dna_wes", measurement_type="ccf",
            value=0.88, numerator=44, denominator=50, coverage_or_power=50.0,
            adequately_powered=True, threshold=0.05,
        ),
        AssayObservation(
            target_id="ARHGAP5_SNV", patient_id="P1", timepoint="T2", timepoint_order=2,
            region_id="primary", assay="dna_wes", measurement_type="ccf",
            value=0.81, numerator=39, denominator=48, coverage_or_power=48.0,
            adequately_powered=True, threshold=0.05,
        ),
        # Target B: detected at T0 (qualitative presence_only_ccf_unknown) + underpowered T1 (0/3x)
        # Must NOT collapse unknown CCF to 0.0 from the underpowered library (#1047)
        AssayObservation(
            target_id="NAXD_SNV", patient_id="P1", timepoint="T0", timepoint_order=0,
            region_id="primary", assay="dna_wes", measurement_type="ccf",
            numerator=20, denominator=40, coverage_or_power=40.0,
            adequately_powered=True, explicit_state="detected",
            presence_only_ccf_unknown=True,
        ),
        AssayObservation(
            target_id="NAXD_SNV", patient_id="P1", timepoint="T1", timepoint_order=1,
            region_id="primary", assay="dna_wes", measurement_type="ccf",
            value=0.0, numerator=0, denominator=3, coverage_or_power=3.0,
            adequately_powered=False, threshold=0.05,
        ),
        # Target C: site-matched adequately powered loss at T2
        AssayObservation(
            target_id="SMG5_SNV", patient_id="P1", timepoint="T0", timepoint_order=0,
            region_id="primary", assay="dna_wes", measurement_type="ccf",
            value=0.42, numerator=21, denominator=50, coverage_or_power=50.0,
            adequately_powered=True, threshold=0.05,
        ),
        AssayObservation(
            target_id="SMG5_SNV", patient_id="P1", timepoint="T2", timepoint_order=2,
            region_id="primary", assay="dna_wes", measurement_type="ccf",
            value=0.0, numerator=0, denominator=60, coverage_or_power=60.0,
            adequately_powered=True, threshold=0.05,
        ),
    ]
    summarized = summarize_observations(obs_list, patient_id="P1")
    targets = summarized["targets"]
    longitudinal_cases = []
    for tid in ("ARHGAP5_SNV", "NAXD_SNV", "SMG5_SNV"):
        rows = targets[tid]
        row = rows[0]
        t0_tp = row["timepoints"][0]
        latest_tp = row["timepoints"][-1]
        longitudinal_cases.append({
            "target_id": tid,
            "trajectory": row["trajectory"],
            "latest_state": latest_tp["state"],
            "t0_region_mean": t0_tp["region_mean"],
            "latest_region_mean": latest_tp["region_mean"],
            "presence_only_ccf_unknown": bool(row.get("presence_only_ccf_unknown", False)),
            "all_positive_sites_reassessed": bool(all_positive_sites_reassessed(rows)),
        })

    return {
        "matched_normal_cases": normal_cases,
        "longitudinal_cases": longitudinal_cases,
    }


def _run_construct_audit_benchmark(
    colo_ranked: list,
    genome_human: EnsemblRelease,
    backend: str,
) -> dict[str, Any]:
    """Audit final assembled COLO829 peptide constructs with vaxrank.construct_audit (#429)."""
    from vaxrank.construct_audit import audit_construct_sequence
    from vaxrank.construct_sequence import ConstructEvidence, ConstructSequence

    predictor = _make_predictor(COLO829_ALLELES, [9], backend)
    audited = []
    for idx, (_var, vps) in enumerate(colo_ranked[:3], start=1):
        vp = vps[0]
        ag = vp.antigen
        cname = f"peptide_{idx:03d}_{ag.display_gene_name}_SNV"
        seq_obj = ConstructSequence(
            name=cname,
            sequence=ag.amino_acids,
            modality="peptide",
            evidence=ConstructEvidence(
                source="colo829_benchmark",
                evidence_level="documented",
                description=f"Assembled COLO829 SLP for {ag.display_gene_name}",
            ),
            native_antigen=ag,
            native_start=0,
            native_end=len(ag.amino_acids),
        )
        audit = audit_construct_sequence(
            seq_obj,
            mhc_predictor=predictor,
            genome=genome_human,
        )
        n_ligands = len(audit.mhc_assessment.ligands) if audit.mhc_assessment else 0
        audited.append({
            "construct_id": cname,
            "length_aa": len(ag.amino_acids),
            "mhc_status": audit.mhc_status,
            "mhc_ligands_assessed": n_ligands,
            "unassessed_processing_compartments": list(audit.unassessed_processing_compartments),
        })
    return {
        "n_audited_constructs": len(audited),
        "constructs": audited,
    }


# ---------------------------------------------------------------------------
# Publication-quality vector SVG figure generation (unified editorial style)
# ---------------------------------------------------------------------------

_PALETTE = {
    "ink": "#1B2430",
    "muted": "#5A6675",
    "axis": "#3E4C59",
    "grid": "#E4E8EE",
    "bg_tint": "#F5F7FA",
    "teal": "#1F6F78",
    "teal_soft": "#E9F3F4",
    "slate": "#5B8FB9",
    "slate_light": "#B7CDE0",
    "gray_bar": "#9AA5B1",
    "coral": "#C8523B",
    "coral_soft": "#E39B88",
}


def _setup_style():
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
        "text.color": _PALETTE["ink"],
        "axes.labelcolor": _PALETTE["ink"],
        "xtick.color": _PALETTE["axis"],
        "ytick.color": _PALETTE["axis"],
        "axes.edgecolor": _PALETTE["axis"],
        "axes.linewidth": 0.8,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.titlepad": 10,
        "axes.labelsize": 9.8,
        "xtick.labelsize": 9.0,
        "ytick.labelsize": 9.0,
        "legend.fontsize": 8.6,
        "legend.frameon": False,
        "svg.fonttype": "none",
    })


def _style_axes(ax, *, grid_axis: str = "x"):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(_PALETTE["axis"])
    ax.spines["bottom"].set_color(_PALETTE["axis"])
    ax.tick_params(length=3.5, width=0.8)
    ax.grid(axis=grid_axis, linestyle="-", linewidth=0.6, color=_PALETTE["grid"], zorder=0)
    ax.set_axisbelow(True)


def _panel_letter(ax, letter: str, x: float = -0.14, y: float = 1.07):
    ax.text(
        x,
        y,
        letter,
        transform=ax.transAxes,
        fontsize=13.5,
        fontweight="bold",
        color=_PALETTE["ink"],
        va="bottom",
        ha="left",
    )


def _render_fig1_openvax_stack(out_path: Path, versions: dict[str, str]):
    """Figure 1: Clean, publication-style Vaxrank workflow across the OpenVax stack."""
    _setup_style()
    fig, ax = plt.subplots(figsize=(11.4, 4.35))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    ink = _PALETTE["ink"]
    muted = _PALETTE["muted"]
    teal = _PALETTE["teal"]
    teal_soft = _PALETTE["teal_soft"]
    bg_tint = _PALETTE["bg_tint"]
    border = "#B8C4D0"

    def card(x, y, w, h, heading, lines, *, fc="white", ec=border, lw=1.1, ls="-", accent_bar=False, heading_color=ink):
        rect = mpatches.FancyBboxPatch(
            (x, y),
            w,
            h,
            boxstyle="round,pad=0.008,rounding_size=0.016",
            facecolor=fc,
            edgecolor=ec,
            linewidth=lw,
            linestyle=ls,
        )
        ax.add_patch(rect)
        if accent_bar:
            bar = mpatches.FancyBboxPatch(
                (x + 0.002, y + 0.014),
                0.006,
                h - 0.028,
                boxstyle="round,pad=0.001,rounding_size=0.003",
                facecolor=teal,
                edgecolor="none",
            )
            ax.add_patch(bar)
        ax.text(
            x + 0.017,
            y + h - 0.036,
            heading,
            ha="left",
            va="top",
            fontsize=10.2,
            fontweight="bold",
            color=heading_color,
        )
        body_y = y + h - 0.115
        for line in lines:
            if line == "":
                body_y -= 0.030
                continue
            ax.text(
                x + 0.017,
                body_y,
                line,
                ha="left",
                va="top",
                fontsize=8.9,
                color=muted,
            )
            body_y -= 0.072

    # Column headers (muted uppercase step labels, generous whitespace)
    col_headers = [
        (0.015, "1  PATIENT INPUTS"),
        (0.268, "2  TRANSLATION & PHASING"),
        (0.520, "3  PRESENTATION & SELF"),
        (0.768, "4  VACCINE DESIGN"),
    ]
    for cx, label in col_headers:
        ax.text(cx, 0.945, label, ha="left", va="center", fontsize=8.8, fontweight="bold", color=teal)

    # Column 1: Primary Inputs + Optional Imports
    card(
        0.015,
        0.41,
        0.210,
        0.46,
        "Primary inputs",
        [
            "Somatic variants (VCF)",
            "Tumor RNA-seq (BAM)",
            "MHC alleles (HLA/DLA/H-2)",
            "Germline VCF (optional)",
        ],
        fc="white",
        ec=teal,
        lw=1.35,
        accent_bar=True,
    )
    card(
        0.015,
        0.07,
        0.210,
        0.27,
        "Optional imports",
        [
            "LENS or pVACseq tables",
            "Viral ORFs & CTA TPM",
        ],
        fc=bg_tint,
        ec=border,
        lw=1.0,
        ls="--",
    )

    # Column 2: Translation & Phasing (Varcode + Isovar)
    card(
        0.268,
        0.41,
        0.210,
        0.46,
        "Variant & RNA assembly",
        [
            "Varcode: coding effects,",
            "  cis-haplotype collapse",
            "Isovar: tumor RNA-seq",
            "  ORFs & phasing",
        ],
        fc="white",
        ec=border,
    )

    # Column 3: Presentation & Self-Proteome Screening
    card(
        0.520,
        0.41,
        0.205,
        0.46,
        "MHC & self screening",
        [
            "MHCgnomes · MHCtools",
            "Topiary ranking & filters",
            "PyEnsembl host proteome",
            "OncoRef CTAs · Hitlist MS",
        ],
        fc="white",
        ec=border,
    )

    # Column 4: Vaxrank Vaccine Design
    card(
        0.768,
        0.12,
        0.218,
        0.75,
        "Vaxrank",
        [
            "Antigen ranking &",
            "window selection",
            "",
            "Peptide vaccines:",
            "multi-pool SLPs",
            "",
            "mRNA vaccines:",
            "junction & CDS design",
            "",
            "Reports, FASTA & replay",
        ],
        fc=teal_soft,
        ec=teal,
        lw=1.45,
        heading_color=teal,
    )

    # Clean orthogonal connectors (ZERO crossings)
    arrow_kw = dict(arrowstyle="-|>,head_width=0.26,head_length=0.45", lw=1.35, color=ink)
    ax.annotate("", xy=(0.258, 0.64), xytext=(0.234, 0.64), arrowprops=arrow_kw)
    ax.annotate("", xy=(0.510, 0.64), xytext=(0.487, 0.64), arrowprops=arrow_kw)
    ax.annotate("", xy=(0.758, 0.64), xytext=(0.734, 0.64), arrowprops=arrow_kw)

    # Optional imports feeds cleanly along the bottom into Column 3 (orthogonal L-route)
    opt_kw = dict(arrowstyle="-|>,head_width=0.24,head_length=0.42", lw=1.1, ls="--", color=muted)
    ax.plot([0.234, 0.622], [0.205, 0.205], lw=1.1, ls="--", color=muted)
    ax.annotate("", xy=(0.622, 0.398), xytext=(0.622, 0.205), arrowprops=opt_kw)
    ax.text(0.428, 0.165, "precomputed epitopes / non-somatic targets", ha="center", va="top", fontsize=8.2, color=muted)

    fig.tight_layout(pad=0.25)
    fig.savefig(out_path, format="svg", bbox_inches="tight")
    plt.close(fig)


def _render_fig2_hcc1395_full_exome(out_path: Path, hcc_exome: dict[str, Any]):
    """Figure 2: Full-exome SEQC2 HCC1395 v1.2 variant funnel and ranked binder breakdown."""
    _setup_style()
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(11.4, 4.3), gridspec_kw={"width_ratios": [1.18, 1.0], "wspace": 0.34}
    )

    # Panel a: Variant-to-neoantigen funnel (monochrome steel-teal progression)
    stages = [
        "WGS truth calls\n(SNV + indel)",
        "Exonic variants",
        "Translated coding\n(12 same-codon skipped)",
        "Ranked neoantigens\n(non-self <5,000 nM)",
        "Binders\n(IC50 ≤ 500 nM)",
        "Strong binders\n(IC50 ≤ 50 nM)",
    ]
    counts = [
        hcc_exome["total_wgs_variants"],
        hcc_exome["exonic_variants"],
        hcc_exome["translated_coding_variants"],
        hcc_exome["ranked_candidates"],
        hcc_exome["binders_variants_le_500nm"],
        hcc_exome["strong_binders_variants_le_50nm"],
    ]
    colors = ["#CBD5E1", "#A9C2D9", "#7BA8C7", "#4D8FA8", "#2B7A88", _PALETTE["teal"]]
    y = np.arange(len(stages))[::-1]
    ax1.barh(y, counts, height=0.58, color=colors)
    ax1.set_xscale("log")
    for yi, c in zip(y, counts):
        ax1.text(c * 1.25, yi, f"{c:,}", va="center", ha="left", fontsize=9.0, fontweight="bold", color=_PALETTE["ink"])
    ax1.set_yticks(y)
    ax1.set_yticklabels(stages, fontsize=8.8)
    ax1.set_xlabel("Variants (log scale)")
    ax1.set_xlim(1, max(counts) * 7.5)
    ax1.set_title("SEQC2 HCC1395 v1.2 filtering funnel", loc="left")
    _style_axes(ax1, grid_axis="x")
    _panel_letter(ax1, "a", x=-0.26)

    # Panel b: Ranked neoantigens by variant class
    by_type = hcc_exome["ranked_by_effect_type"]
    t_order = [("Substitution", "Missense\nSNV"), ("FrameShift", "Frameshift"), ("Deletion", "In-frame\ndeletion"), ("StopLoss", "Stop-loss")]
    t_labels = [lbl for _, lbl in t_order]
    t_counts = [int(by_type.get(k, 0)) for k, _ in t_order]
    x2 = np.arange(len(t_labels))
    bars = ax2.bar(x2, t_counts, width=0.54, color=_PALETTE["teal"])
    for bar, val in zip(bars, t_counts):
        ax2.text(bar.get_x() + bar.get_width() / 2, val + 3.0, str(val), ha="center", va="bottom", fontsize=9.2, fontweight="bold", color=_PALETTE["ink"])
    ax2.set_xticks(x2)
    ax2.set_xticklabels(t_labels, fontsize=9.0)
    ax2.set_ylabel("Ranked neoantigen candidates")
    ax2.set_ylim(0, max(t_counts + [20]) * 1.20)
    ax2.set_title("Ranked candidates by variant class", loc="left")
    _style_axes(ax2, grid_axis="y")
    _panel_letter(ax2, "b", x=-0.16)

    self_n = hcc_exome["window_epitopes_self_filtered"]
    tot_n = hcc_exome["window_epitopes_total"]
    pct_self = (self_n / tot_n * 100.0) if tot_n else 0.0
    note = (
        f"GRCh38 self removed: {self_n}/{tot_n} ({pct_self:.1f}%)\n"
        f"Unphased same-codon skipped: {hcc_exome['skipped_unphased_same_codon']} (6 genes)"
    )
    ax2.text(
        0.97,
        0.80,
        note,
        transform=ax2.transAxes,
        ha="right",
        va="top",
        fontsize=8.6,
        color=_PALETTE["muted"],
    )

    fig.savefig(out_path, format="svg", bbox_inches="tight")
    plt.close(fig)


def _render_fig2_cross_dataset_funnel(out_path: Path, results: dict[str, Any]):
    """Offline-smoke fallback figure."""
    _setup_style()
    sid = results["sid"]
    siha = results["siha"]
    hcc = results["hcc1395"]
    colo = results["colo829"]
    wlos = results["wlos0001"]
    b16 = results["b16"]
    cta = results["cta"]

    labels = [
        "Sid osteosarcoma",
        "SiHa HPV16 E7",
        "COLO829/BL",
        "OncoRef CTA panel",
        "Mouse B16-F10",
        "HCC1395 ONT cDNA",
        "HCC1395 ONT dRNA",
        "Canine WLOS_0001",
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

    y = np.arange(len(labels))[::-1]
    fig, ax = plt.subplots(figsize=(9.5, 4.6))
    ax.barh(y, admitted, height=0.56, color=_PALETTE["teal"], label="Admitted")
    ax.barh(y, held_out, left=admitted, height=0.56, color=_PALETTE["slate_light"], label="Held out / excluded")
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlabel("Candidate antigens evaluated")
    ax.set_title("Cross-cohort antigen admission", loc="left")
    ax.legend(loc="lower right")
    _style_axes(ax, grid_axis="x")
    fig.savefig(out_path, format="svg", bbox_inches="tight")
    plt.close(fig)


def _render_fig3_sid_platform_and_policies(out_path: Path, sid: dict[str, Any]):
    """Figure 3: Sid osteosarcoma cross-platform ORF audit and self-trimming comparison."""
    _setup_style()
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(11.4, 4.3), gridspec_kw={"width_ratios": [1.0, 1.25], "wspace": 0.30}
    )

    # Panel a: Cross-platform ORF audit (44 loci x 164 products)
    plats = sid["platform_orf_audit"]
    p_names = [
        f"{r['platform']}\n({r['completed_products']} product{'s' if r['completed_products'] != 1 else ''})"
        for r in plats
    ]
    alt_ev = [r["variants_with_alt_evidence"] for r in plats]
    val_win = [r["variants_with_validated_protein_window"] for r in plats]
    exact = [r["variants_exact"] for r in plats]

    x = np.arange(len(p_names))
    w = 0.25
    b1 = ax1.bar(x - w, alt_ev, width=w, color=_PALETTE["slate_light"], label="Alt RNA evidence")
    b2 = ax1.bar(x, val_win, width=w, color=_PALETTE["slate"], label="Validated protein window")
    b3 = ax1.bar(x + w, exact, width=w, color=_PALETTE["teal"], label="Exact coding match")
    ax1.axhline(44, ls="--", lw=1.0, color=_PALETTE["muted"], label="44 assessed loci")

    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            ax1.text(bar.get_x() + bar.get_width() / 2, h + 0.9, str(int(h)), ha="center", va="bottom", fontsize=8.6, color=_PALETTE["ink"])

    ax1.set_xticks(x)
    ax1.set_xticklabels(p_names, fontsize=8.8)
    ax1.set_ylabel("Sid vaccine loci (n = 44)")
    ax1.set_ylim(0, 62)
    ax1.set_yticks([0, 10, 20, 30, 40, 50])
    ax1.set_title("Cross-platform RNA ORF recovery", loc="left")
    ax1.legend(loc="upper right", fontsize=8.1, frameon=True, facecolor="white", edgecolor="none", framealpha=0.95)
    _style_axes(ax1, grid_axis="y")
    _panel_letter(ax1, "a", x=-0.16)

    # Panel b: Policy self-score before vs after self-trimming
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
    ax2.bar(x2 - w2, ov1_self, width=w2, color=_PALETTE["gray_bar"], label="openvax-v1")
    ax2.bar(x2, pba_self, width=w2, color=_PALETTE["slate"], label="presentation-ba-v1")
    ax2.bar(x2 + w2, trim_self, width=w2, color=_PALETTE["teal"], label="presentation-ba-v1 + self-trim")

    for i, (u, t) in enumerate(zip(pba_self, trim_self)):
        if u > 0 and t < u - 1e-4:
            pct = (1.0 - t / u) * 100.0
            ax2.annotate(
                f"−{pct:.0f}%",
                xy=(i + w2, t + 0.004),
                xytext=(i + w2, u + 0.022),
                ha="center",
                fontsize=8.6,
                fontweight="bold",
                color=_PALETTE["teal"],
                arrowprops=dict(arrowstyle="->", lw=1.0, color=_PALETTE["teal"]),
            )

    ax2.set_xticks(x2)
    ax2.set_xticklabels(c_labels, fontsize=8.4)
    ax2.set_ylabel("Non-CTA self-epitope score")
    ax2.set_ylim(0, max(pba_self + [0.25]) * 1.26)
    ax2.set_title("Self-epitope reduction (100% target retained)", loc="left")
    ax2.legend(loc="upper right", fontsize=8.2)
    _style_axes(ax2, grid_axis="y")
    _panel_letter(ax2, "b", x=-0.14)

    fig.savefig(out_path, format="svg", bbox_inches="tight")
    plt.close(fig)


def _render_fig4_epitope_landscape(out_path: Path, results: dict[str, Any], backend: str):
    """Figure 4: Predicted affinity and exact self-proteome filtering across cohorts."""
    _setup_style()
    entries = [
        ("SiHa HPV16 E7\n(viral ORF)", results["siha"]["epitope_metrics"]),
        ("HCC1395 PRDX5\n(ONT cDNA SNV)", results["hcc1395"]["epitope_metrics"]),
        ("COLO829\n(CCLE RNA SNVs)", results["colo829"]["epitope_metrics"]),
        ("Canine WLOS_0001\n(TP53, DLA-88)", results["wlos0001"]["epitope_metrics"]),
        ("Mouse B16-F10\n(H2-Kb/Db)", results["b16"]["epitope_metrics"]),
        ("OncoRef CTAs\n(PRAME/CTAG1B/MAGEA4)", results["cta"]["epitope_metrics"]),
    ]

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(11.6, 4.4), gridspec_kw={"width_ratios": [1.28, 1.0], "wspace": 0.22}
    )

    names = [e[0] for e in entries]
    best_ic50s = [e[1]["best_ic50_nm"] or 10000.0 for e in entries]
    y = np.arange(len(names))[::-1]

    ax1.barh(y, best_ic50s, height=0.54, color=_PALETTE["teal"])
    ax1.set_xscale("log")
    ax1.axvline(50, ls="--", lw=1.0, color=_PALETTE["axis"], label="50 nM")
    ax1.axvline(500, ls=":", lw=1.0, color=_PALETTE["muted"], label="500 nM")
    for yi, (_lbl, m) in zip(y, entries):
        ic50 = m["best_ic50_nm"]
        pep = m["best_ic50_peptide"] or "n/a"
        al = m["best_ic50_allele"] or ""
        if ic50 is not None:
            ax1.text(ic50 * 1.22, yi, f"{ic50:.1f} nM  {pep} ({al})", va="center", ha="left", fontsize=8.1, color=_PALETTE["ink"])

    ax1.set_yticks(y)
    ax1.set_yticklabels(names, fontsize=8.8)
    ax1.set_xlabel("Best non-self IC50 (nM, log scale)")
    ax1.set_xlim(1, max(best_ic50s + [5000]) * 420)
    ax1.set_xticks([1, 10, 100, 1000, 10000, 100000])
    pred_tag = {"netmhcpan": "NetMHCpan 4.2c", "mhcflurry": "MHCflurry", "random": "Random"}.get(backend, backend)
    ax1.set_title(f"Top non-self affinity ({pred_tag})", loc="left")
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, -0.20), ncol=2, fontsize=8.4)
    _style_axes(ax1, grid_axis="x")
    _panel_letter(ax1, "a", x=-0.34)

    # Panel b: Exact self-proteome screening across window epitopes
    non_self = [e[1]["target_non_self"] for e in entries]
    self_filt = [e[1]["all_window_self_filtered"] for e in entries]
    pct_non_self = [(ns / (ns + sf) * 100.0) if (ns + sf) > 0 else 0.0 for ns, sf in zip(non_self, self_filt)]
    pct_self = [100.0 - p if (ns + sf) > 0 else 0.0 for p, ns, sf in zip(pct_non_self, non_self, self_filt)]

    ax2.barh(y, pct_non_self, height=0.54, color=_PALETTE["teal"], label="Retained non-self")
    ax2.barh(y, pct_self, left=pct_non_self, height=0.54, color=_PALETTE["coral"], label="Screened out (self)")
    for yi, ns, sf in zip(y, non_self, self_filt):
        ax2.text(102.5, yi, f"{ns} / {sf}", va="center", ha="left", fontsize=8.4, color=_PALETTE["ink"])

    ax2.set_yticks(y)
    ax2.set_yticklabels([""] * len(names))
    ax2.set_xlabel("Predicted window 9-mers (%)")
    ax2.set_xlim(0, 132)
    ax2.set_xticks([0, 20, 40, 60, 80, 100])
    ax2.set_title("Exact self-proteome filtering (target / self)", loc="left")
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.20), ncol=2, fontsize=8.4)
    _style_axes(ax2, grid_axis="x")
    _panel_letter(ax2, "b", x=-0.06)

    fig.savefig(out_path, format="svg", bbox_inches="tight")
    plt.close(fig)


def _render_fig5_construct_design_and_pooling(
    out_path: Path,
    construct_design: dict[str, Any],
    hcc_exome: dict[str, Any] | None = None,
):
    """Figure 6: 20-peptide SLP multi-pool formulation and 10-antigen mRNA CDS QC."""
    _setup_style()
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(11.4, 4.3), gridspec_kw={"width_ratios": [1.0, 1.15], "wspace": 0.34}
    )

    # Panel a: 20-peptide HCC1395 multi-pool SLP formulation sweep
    if hcc_exome and hcc_exome.get("slp_20_pool_sweep"):
        sweep = hcc_exome["slp_20_pool_sweep"]
        pools = [r["num_pools"] for r in sweep]
        same_allele = [r["same_allele_pairs"] for r in sweep]
        cys_max = [r["cys_max_per_pool"] for r in sweep]
        panel_a_title = "20-peptide SLP pooling (HCC1395)"
    else:
        sweep = construct_design["peptide_pool_sweep"]
        pools = [r["num_pools"] for r in sweep]
        same_allele = [r["partitioned_same_allele_pairs"] for r in sweep]
        cys_max = [r["cys_max_per_pool"] for r in sweep]
        panel_a_title = "Multi-pool SLP formulation"

    x = np.arange(len(pools))
    ax1_r = ax1.twinx()
    w = 0.36
    b1 = ax1.bar(x - w / 2, same_allele, width=w, color=_PALETTE["teal"], label="Same-allele pairs")
    b2 = ax1_r.bar(x + w / 2, cys_max, width=w, color=_PALETTE["slate_light"], edgecolor=_PALETTE["slate"], linewidth=0.9, label="Max Cys / pool")
    for bar in b1:
        h = bar.get_height()
        ax1.text(bar.get_x() + bar.get_width() / 2, h + max(same_allele + [10]) * 0.02, str(int(h)), ha="center", va="bottom", fontsize=8.8, fontweight="bold", color=_PALETTE["teal"])
    for bar in b2:
        h = bar.get_height()
        ax1_r.text(bar.get_x() + bar.get_width() / 2, h + 0.12, str(int(h)), ha="center", va="bottom", fontsize=8.8, fontweight="bold", color=_PALETTE["axis"])
    ax1.set_xticks(x)
    ax1.set_xticklabels([f"{k} pool{'s' if k > 1 else ''}" for k in pools], fontsize=9.0)
    ax1.set_ylabel("Same-allele binder pairs", color=_PALETTE["teal"])
    ax1_r.set_ylabel("Max Cys peptides per pool", color=_PALETTE["axis"])
    ax1.set_ylim(0, max(same_allele + [10]) * 1.24)
    ax1_r.set_ylim(0, max(cys_max + [4]) * 1.38)
    ax1.set_title(panel_a_title, loc="left")
    h1, l1 = ax1.get_legend_handles_labels()
    h2, l2 = ax1_r.get_legend_handles_labels()
    ax1.legend(h1 + h2, l1 + l2, loc="upper right", fontsize=8.3)
    _style_axes(ax1, grid_axis="y")
    ax1_r.spines["top"].set_visible(False)
    ax1_r.spines["right"].set_color(_PALETTE["axis"])
    ax1_r.spines["right"].set_linewidth(0.8)
    _panel_letter(ax1, "a", x=-0.16)

    # Panel b: 10-antigen HCC1395 FixVac mRNA CDS QC (Naive vs Synthesis-safe)
    if hcc_exome and hcc_exome.get("mrna_10_cds_naive") and hcc_exome.get("mrna_10_cds_synthesis_safe"):
        naive = hcc_exome["mrna_10_cds_naive"]
        safe = hcc_exome["mrna_10_cds_synthesis_safe"]
        metrics_lbl = ["Overall GC\n(%)", "Max 50-nt\nGC (%)", "Homopolymer\n(nt × 10)", "Synthesis\nflags (× 10)"]
        naive_vals = [
            naive["gc_fraction"] * 100.0,
            naive["max_window_gc"] * 100.0,
            naive["max_homopolymer_length"] * 10.0,
            len(naive["synthesis_flags"]) * 10.0,
        ]
        safe_vals = [
            safe["gc_fraction"] * 100.0,
            safe["max_window_gc"] * 100.0,
            safe["max_homopolymer_length"] * 10.0,
            len(safe["synthesis_flags"]) * 10.0,
        ]
        naive_txt = [f"{naive['gc_fraction']*100 + 1e-6:.1f}%", f"{naive['max_window_gc']*100:.0f}%", f"{naive['max_homopolymer_length']} nt", str(len(naive["synthesis_flags"]))]
        safe_txt = [f"{safe['gc_fraction']*100 + 1e-6:.1f}%", f"{safe['max_window_gc']*100:.0f}%", f"{safe['max_homopolymer_length']} nt", str(len(safe["synthesis_flags"]))]
        x2 = np.arange(len(metrics_lbl))
        b3 = ax2.bar(x2 - w / 2, naive_vals, width=w, color=_PALETTE["coral"], label="Best-codon baseline (CAI 1.00)")
        b4 = ax2.bar(x2 + w / 2, safe_vals, width=w, color=_PALETTE["teal"], label=f"DNA Chisel synthesis-safe (CAI {safe['cai']:.2f})")
        ax2.hlines(68.0, xmin=0.55, xmax=1.45, linestyles="--", lw=1.1, colors=_PALETTE["ink"], label="50-nt GC cap (68%)")
        for bar, txt in zip(b3, naive_txt):
            ax2.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 1.8, txt, ha="center", va="bottom", fontsize=8.4, fontweight="bold", color=_PALETTE["coral"])
        for bar, txt in zip(b4, safe_txt):
            ax2.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 1.8, txt, ha="center", va="bottom", fontsize=8.4, fontweight="bold", color=_PALETTE["teal"])
        ax2.set_xticks(x2)
        ax2.set_xticklabels(metrics_lbl, fontsize=8.8)
        ax2.set_ylabel("GC % or scaled count")
        ax2.set_ylim(0, 114)
        ax2.set_title("10-antigen mRNA coding-sequence QC", loc="left")
        ax2.legend(loc="upper right", fontsize=8.2)
    else:
        mrna = construct_design["mrna_joint_optimization"]
        stages = ["Fixed (G4S)2", "Fixed-order", "Held-Karp DP"]
        strong_vals = [mrna["default_burden_strong"], mrna["fixed_order_burden_strong"], mrna["optimized_burden_strong"]]
        mild_vals = [mrna["default_burden_mild"], mrna["fixed_order_burden_mild"], mrna["optimized_burden_mild"]]
        x2 = np.arange(len(stages))
        ax2.bar(x2 - w / 2, strong_vals, width=w, color=_PALETTE["coral"], label="Strong (≤0.5%)")
        ax2.bar(x2 + w / 2, mild_vals, width=w, color=_PALETTE["teal"], label="Mild+strong (≤2.0%)")
        ax2.set_xticks(x2)
        ax2.set_xticklabels(stages)
        ax2.set_title("mRNA junction optimization", loc="left")
        ax2.legend(loc="upper right", fontsize=8.3)

    _style_axes(ax2, grid_axis="y")
    _panel_letter(ax2, "b", x=-0.16)

    fig.savefig(out_path, format="svg", bbox_inches="tight")
    plt.close(fig)


def _render_fig6_cta_genome_wide_self(out_path: Path, cta_gw: dict[str, Any]):
    """Figure 5: Genome-wide OncoRef canonical CTA exact non-CTA 9-mer collision audit."""
    _setup_style()
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(11.4, 4.35), gridspec_kw={"width_ratios": [0.95, 1.30], "wspace": 0.30}
    )

    # Panel a: Distribution across all 621 primary-assembly canonical CTAs
    bins = cta_gw["collision_rate_bins"]
    b_keys = ["0%", ">0–5%", "5–25%", "25–75%", ">75%"]
    raw_keys = ["0%", ">0-5%", "5-25%", "25-75%", ">75%"]
    b_vals = [int(bins.get(k, 0)) for k in raw_keys]
    b_cols = [_PALETTE["teal"], _PALETTE["slate"], _PALETTE["slate_light"], _PALETTE["coral_soft"], _PALETTE["coral"]]
    x1 = np.arange(len(b_keys))
    bars = ax1.bar(x1, b_vals, width=0.56, color=b_cols)
    for bar, v in zip(bars, b_vals):
        ax1.text(bar.get_x() + bar.get_width() / 2, v + 6, str(v), ha="center", va="bottom", fontsize=9.0, fontweight="bold", color=_PALETTE["ink"])
    ax1.set_xticks(x1)
    ax1.set_xticklabels(b_keys, fontsize=9.0)
    ax1.set_xlabel("CTA 9-mers matching non-CTA proteins")
    ax1.set_ylabel("Canonical human CTAs (n = 621)")
    ax1.set_ylim(0, max(b_vals + [50]) * 1.18)
    ax1.set_title("Non-CTA 9-mer sharing across CTAs", loc="left")
    _style_axes(ax1, grid_axis="y")
    _panel_letter(ax1, "a", x=-0.18)

    summary_txt = (
        f"{cta_gw['ctas_with_exact_non_cta_collision']}/{cta_gw['evaluated_protein_coding_ctas']} "
        f"({cta_gw['pct_ctas_colliding']:.1f}%) share ≥1 exact 9-mer\n"
        f"{cta_gw['total_colliding_9mers']:,}/{cta_gw['total_unique_cta_9mers']:,} "
        f"({cta_gw['pct_9mers_colliding']:.2f}%) unique 9-mers"
    )
    ax1.text(
        0.97,
        0.88,
        summary_txt,
        transform=ax1.transAxes,
        ha="right",
        va="top",
        fontsize=8.5,
        color=_PALETTE["muted"],
    )

    # Panel b: Clinical CTAs vs high-collision paralog CTAs
    notable = {r["gene_name"]: r for r in cta_gw["clinical_and_notable_ctas"]}
    ordered_genes = ["POTEF", "GK3P", "RGPD4", "PAPOLB", "PRAME", "MAGEA1", "MAGEA3", "MAGEA4", "SSX2", "CTAG1B"]
    shown = [notable[g] for g in ordered_genes if g in notable]
    y2 = np.arange(len(shown))[::-1]
    pcts = [
        (100.0 * r["colliding_9mers"] / r["total_9mers"]) if r["total_9mers"] else 0.0
        for r in shown
    ]
    cols2 = [
        _PALETTE["coral"] if p > 50 else (_PALETTE["coral_soft"] if p > 10 else (_PALETTE["slate"] if p > 0 else _PALETTE["teal"]))
        for p in pcts
    ]
    ax2.barh(y2, pcts, height=0.56, color=cols2)
    for yi, p, r in zip(y2, pcts, shown):
        partners = ", ".join(r["top_non_cta_partners"][:3]) if r["top_non_cta_partners"] else "none"
        lbl = f"{p:.1f}% ({r['colliding_9mers']}/{r['total_9mers']})  {partners}"
        ax2.text(p + 1.8, yi, lbl, va="center", ha="left", fontsize=8.2, color=_PALETTE["ink"])
    ax2.set_yticks(y2)
    ax2.set_yticklabels([r["gene_name"] for r in shown], fontsize=8.8, fontweight="bold")
    ax2.set_xlabel("Exact non-CTA 9-mer collision rate (%)")
    ax2.set_xlim(0, 182)
    ax2.set_xticks([0, 20, 40, 60, 80, 100])
    ax2.set_title("Clinical vs. high-collision paralog CTAs", loc="left")
    _style_axes(ax2, grid_axis="x")
    _panel_letter(ax2, "b", x=-0.14)

    fig.savefig(out_path, format="svg", bbox_inches="tight")
    plt.close(fig)


def _render_fig6_phasing_germline_and_longitudinal(
    out_path: Path,
    cis_germ: dict[str, Any],
    long_norm: dict[str, Any],
):
    """Figure 6: Cis-phasing, germline self-screening, and normal/longitudinal evidence separation."""
    _setup_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.6), gridspec_kw={"width_ratios": [1.05, 1.15]})

    # Panel A: Cis-phasing & germline safety audit outcomes
    cis_rows = cis_germ["cis_mnv_cases"]
    germ = cis_germ["germline_self_proteome"]
    guard = cis_germ["unphased_same_codon_guard"]

    a_labels = [
        f"COLO829 {cis_rows[0]['gene']}\nCis-MNV Collapse",
        f"COLO829 {cis_rows[1]['gene']}\nCis-MNV Collapse",
        "Unphased Same-Codon\nDNA-Only Guard",
        f"COLO829 {germ['gene']}\nGermline Self-Screen",
    ]
    naive_err = [
        len(cis_rows[0]["ghost_effects_eliminated"]),
        len(cis_rows[1]["ghost_effects_eliminated"]),
        guard["input_unphased_same_codon_variants"],
        0 if germ["plain_ref_catches_germline_self"] else 1,
    ]
    resolved_ok = [
        1 if cis_rows[0]["matches_expected"] else 0,
        1 if cis_rows[1]["matches_expected"] else 0,
        guard["skipped_unphased_same_codon"],
        1 if germ["germline_overlay_catches_germline_self"] else 0,
    ]
    a_notes = [
        f"Ghost {', '.join(cis_rows[0]['ghost_effects_eliminated'])} -> {cis_rows[0]['cis_collapsed_effect']}",
        f"Ghost {', '.join(cis_rows[1]['ghost_effects_eliminated'])} -> {cis_rows[1]['cis_collapsed_effect']}",
        f"{guard['skipped_unphased_same_codon']}/{guard['input_unphased_same_codon_variants']} held out fail-closed",
        f"Overlay catches {germ['germline_peptide']}; keeps {germ['somatic_compound_peptide']}",
    ]
    y1 = np.arange(len(a_labels))[::-1]
    h = 0.34
    ax1.barh(y1 + h / 2, naive_err, height=h, color="#dc2626", alpha=0.82, label="Naive error / unphased risk")
    ax1.barh(y1 - h / 2, resolved_ok, height=h, color="#0d9488", label="Vaxrank 3.109 resolved / guarded")
    for yi, n_e, r_o, note in zip(y1, naive_err, resolved_ok, a_notes):
        ax1.text(max(n_e, r_o) + 0.12, yi, note, va="center", ha="left", fontsize=7.6, color="#1e293b")
    ax1.set_yticks(y1)
    ax1.set_yticklabels(a_labels, fontsize=8.2)
    ax1.set_xlabel("Events / Epitopes")
    ax1.set_xlim(0, 6.2)
    ax1.set_title("A. Cis-Phasing & Patient Germline Self-Screening")
    ax1.legend(loc="lower right", fontsize=7.5, frameon=True)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(axis="x", linestyle=":", alpha=0.45)

    # Panel B: Explicit clinical evidence states (matched-normal + longitudinal)
    ax2.axis("off")
    ax2.set_title("B. Assay-Honest Normal & Longitudinal Evidence States", pad=8)
    rows_text = []
    for nc in long_norm["matched_normal_cases"]:
        color = "#0d9488" if nc["normal_dna_state"] == "zero_alt_adequate_coverage" else (
            "#d97706" if "low_coverage" in nc["normal_dna_state"] else "#dc2626"
        )
        detail = f"{nc['attestation_status']}" + (f" ({nc['review_reasons'][0]})" if nc["review_reasons"] else "")
        rows_text.append((nc["case"], nc["normal_dna_state"], detail, color))
    for lc in long_norm["longitudinal_cases"]:
        val_txt = (
            "CCF unknown (not 0)"
            if lc["presence_only_ccf_unknown"] and lc["t0_region_mean"] is None
            else f"T0={lc['t0_region_mean']}, latest={lc['latest_region_mean']}"
        )
        color = "#0d9488" if lc["trajectory"] == "persistent" else (
            "#d97706" if lc["trajectory"] == "latest_unassessed" else "#64748b"
        )
        rows_text.append((f"Longitudinal {lc['target_id']}", lc["trajectory"], val_txt, color))

    y_pos = 0.93
    for title_txt, state_txt, detail_txt, col in rows_text:
        box = mpatches.FancyBboxPatch(
            (0.02, y_pos - 0.110),
            0.96,
            0.125,
            boxstyle="round,pad=0.008,rounding_size=0.018",
            facecolor="#f8fafc",
            edgecolor=col,
            linewidth=1.35,
            transform=ax2.transAxes,
        )
        ax2.add_patch(box)
        ax2.text(0.045, y_pos - 0.022, title_txt, transform=ax2.transAxes, va="center", ha="left", fontsize=8.0, fontweight="bold", color="#0f172a")
        ax2.text(0.955, y_pos - 0.022, state_txt, transform=ax2.transAxes, va="center", ha="right", fontsize=7.6, fontweight="bold", color=col)
        ax2.text(0.045, y_pos - 0.078, detail_txt, transform=ax2.transAxes, va="center", ha="left", fontsize=7.3, color="#475569")
        y_pos -= 0.156

    fig.suptitle(
        "Figure 6. Genomic Phasing, Germline Proteome Overlay, and Assay-Honest Clinical Evidence Gating",
        fontsize=11.3,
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
    print("[1/11] Loading pinned Sid osteosarcoma benchmarks...", flush=True)
    sid_res = _collect_sid_benchmark()
    print("[2/11] Running SiHa HPV16 E7 viral benchmark...", flush=True)
    siha_res = _run_siha_benchmark(genome_human, backend=backend)
    print("[3/11] Running HCC1395/BL ONT cDNA vs direct RNA benchmark...", flush=True)
    hcc_res = _run_hcc1395_benchmark(genome_human, backend=backend)
    print("[4/11] Running COLO829/BL SMaHT + CCLE RNA benchmark...", flush=True)
    colo_res = _run_colo829_benchmark(genome_human, backend=backend)
    colo_ranked = colo_res.pop("_ranked_vaccine_peptides")
    print("[5/11] Running Canine WLOS_0001 TP53 benchmark...", flush=True)
    wlos_res = _run_canine_wlos0001_benchmark(backend=backend)
    print("[6/11] Running Mouse B16-F10 benchmark...", flush=True)
    b16_res = _run_b16_mouse_benchmark(backend=backend)
    print("[7/11] Running OncoRef CTA admission & self-proteome benchmark...", flush=True)
    cta_res = _run_cta_admission_benchmark(genome_human, backend=backend)
    cta_ranked = cta_res.pop("_admitted_cta_ranked")
    print("[8/11] Running cis-phasing & germline self-proteome benchmark...", flush=True)
    cis_germ_res = _run_cis_and_germline_benchmark(genome_human)
    print("[9/11] Running multi-pool SLP & mRNA junction/CDS benchmark...", flush=True)
    construct_res = _run_construct_design_benchmark(colo_ranked, cta_ranked, backend=backend)
    construct_res.pop("_colo_peptide_constructs", None)
    print("[10/11] Running matched-normal & longitudinal evidence benchmark...", flush=True)
    long_norm_res = _run_longitudinal_and_normal_benchmark()
    print("[11/11] Running whole-construct safety/cleavage audit benchmark...", flush=True)
    audit_res = _run_construct_audit_benchmark(colo_ranked, genome_human, backend=backend)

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
        "cis_and_germline": cis_germ_res,
        "construct_design": construct_res,
        "longitudinal_and_normal": long_norm_res,
        "construct_audit": audit_res,
    }

    results_path = output_dir / "benchmark_results.json"
    results_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")

    _render_fig1_openvax_stack(figures_dir / "fig1_openvax_stack.svg", versions)
    if results.get("hcc1395_full_exome"):
        _render_fig2_hcc1395_full_exome(figures_dir / "fig2_hcc1395_full_exome.svg", results["hcc1395_full_exome"])
    _render_fig2_cross_dataset_funnel(figures_dir / "fig2_cross_dataset_funnel.svg", results)
    _render_fig3_sid_platform_and_policies(figures_dir / "fig3_sid_platform_and_policies.svg", results["sid"])
    _render_fig4_epitope_landscape(
        figures_dir / "fig4_epitope_landscape.svg", results, backend=backend
    )
    if results.get("cta_genome_wide"):
        _render_fig6_cta_genome_wide_self(figures_dir / "fig5_cta_genome_wide_self.svg", results["cta_genome_wide"])
        _render_fig5_construct_design_and_pooling(
            figures_dir / "fig6_construct_design_and_pooling.svg",
            results["construct_design"],
            hcc_exome=results.get("hcc1395_full_exome"),
        )
    else:
        _render_fig5_construct_design_and_pooling(
            figures_dir / "fig5_construct_design_and_pooling.svg",
            results["construct_design"],
            hcc_exome=results.get("hcc1395_full_exome"),
        )
        _render_fig6_phasing_germline_and_longitudinal(
            figures_dir / "fig6_phasing_germline_and_longitudinal.svg",
            results["cis_and_germline"],
            results["longitudinal_and_normal"],
        )
    if not offline_smoke and figures_dir == REPO_ROOT / "docs" / "assets" / "technical-report" / "figures":
        legacy_dir = REPO_ROOT / "docs" / "assets" / "whitepaper"
        legacy_dir.mkdir(parents=True, exist_ok=True)
        for svg in figures_dir.glob("*.svg"):
            shutil.copy2(svg, legacy_dir / svg.name)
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
        else REPO_ROOT / "docs" / "assets" / "technical-report" / "figures"
    )
    results = run_all(
        args.output_dir,
        figures_dir,
        offline_smoke=args.offline_smoke,
        predictor_name=args.predictor,
    )
    print(f"Wrote {args.output_dir / 'benchmark_results.json'} and 6 SVG figures to {figures_dir}")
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
