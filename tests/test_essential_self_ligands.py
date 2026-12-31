"""Tests for conservative essential-tissue validated self-ligand avoidance (#311)."""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

from mhctools.pred import Prediction
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

import vaxrank
from vaxrank.candidate_epitope import CandidateEpitope
from vaxrank.cli.arg_parser import parse_vaxrank_args
from vaxrank.cli.discoverability import topic_help
from vaxrank.cli.vaccine_config_args import safety_policy_config_from_args
from vaxrank.config import load_vaxrank_config
from vaxrank.construct_sequence import ConstructEvidence, ConstructSequence
from vaxrank.essential_self_ligands import (
    HITLIST_SOURCE_V1_BUNDLE,
    HITLIST_SOURCE_V2_RELEASE,
    HITLIST_STATUS_CAPTURED,
    HITLIST_STATUS_NON_HUMAN,
    HITLIST_STATUS_NOT_INSTALLED,
    EssentialTissueGene,
    EssentialTissueGeneSet,
    EssentialTissueSet,
    ValidatedEssentialSelfIndex,
    ValidatedEssentialSelfLigand,
    discover_local_hitlist_source,
    extract_candidate_kmers,
    query_validated_essential_self_ligands,
    resolve_essential_tissues_from_oncoref,
    resolve_highly_expressed_essential_genes,
)
from vaxrank.safety_enforcement import (
    SafetyPolicyConfig,
    apply_safety_policy_to_ranked_variants,
    avoid_validated_essential_self_in_window,
    construct_boundaries_for_blocks,
    scan_constructs_for_validated_essential_self_ligands,
    write_safety_exclusion_reports,
)
from vaxrank.tissue_risk import PRAME_GENE_ID
from vaxrank.vaccine_antigen import (
    ANTIGEN_KIND_CTA,
    ANTIGEN_KIND_MUTATION,
    ATTESTATION_ADMITTED,
    AminoAcidInterval,
    TargetableMask,
    TumorSpecificityAttestation,
    TumorSpecificityEvidence,
    VaccineAntigen,
)
from vaxrank.vaccine_peptide import VaccinePeptide


def _mutation_antigen(
    seq: str,
    target_start: int,
    target_end: int,
    *,
    gene_name: str,
    source_identifier: str,
) -> VaccineAntigen:
    return VaccineAntigen(
        kind=ANTIGEN_KIND_MUTATION,
        amino_acids=seq,
        targetable_mask=TargetableMask((AminoAcidInterval(target_start, target_end),)),
        tumor_specificity=TumorSpecificityAttestation(
            status=ATTESTATION_ADMITTED,
            evidence_kind="somatic_variant",
            evidence_source="test",
            patient_specific=True,
            rationale_code="test_admission",
        ),
        gene_name=gene_name,
        source_identifier=source_identifier,
    )


def _target_epitope(
    seq: str,
    source_seq: str,
    offset: int,
    *,
    allele: str = "HLA-A*02:01",
    score: float = 0.9,
) -> CandidateEpitope:
    return CandidateEpitope(
        sequence=seq,
        source_sequence=source_seq,
        offset=offset,
        overlaps_mutation=True,
        overlaps_targetable=True,
        predictions=(
            Prediction(
                peptide=seq,
                allele=allele,
                score=score,
                value=25.0,
                percentile_rank=0.4,
                kind="pMHC_affinity",
                predictor_name="fixture_mhc",
                predictor_version="1.0.0",
            ),
        ),
        per_allele_scores={allele: score},
    )


def _write_synthetic_hitlist_v2_release(release_dir: Path) -> Path:
    release_dir.mkdir(parents=True, exist_ok=True)
    pq.write_table(
        pa.table({
            "protein_id": pa.array([1, 2, 3], type=pa.int32()),
            "species": ["Homo sapiens", "Homo sapiens", "Mus musculus"],
            "gene_id": ["ENSG00000213995.4", "ENSG00000198856.2", "ENSMUSG00000000001"],
            "gene_name": ["NAXD", "OSTC", "Gnai3"],
        }),
        release_dir / "proteins.parquet",
    )
    pq.write_table(
        pa.table({
            "peptide": ["AQQPALIHGY", "QQPALIHGY", "NLKLKKPP", "AQQPALIHGY"],
            "protein_id": pa.array([1, 1, 2, 3], type=pa.int32()),
        }),
        release_dir / "peptide_mappings.parquet",
    )
    pq.write_table(
        pa.table({
            "mhc_id": pa.array([10, 20, 30, 40], type=pa.int32()),
            "canonical_allele": ["HLA-A*02:01", "HLA-B*08:01", "H2-Kb", "HLA-A*02:01"],
            "is_mutant": [False, False, False, True],
        }),
        release_dir / "mhc.parquet",
    )
    pq.write_table(
        pa.table({
            "sample_id": pa.array([100, 101, 102, 103, 104], type=pa.int32()),
            "species_mhc": ["Homo sapiens", "Homo sapiens", "Homo sapiens", "Mus musculus", "Homo sapiens"],
            "mhc_class": ["I", "I", "I", "I", "I"],
            "is_monoallelic": [True, False, True, True, True],
            "disease_category": ["cancer", "healthy", "cancer", "healthy", "cancer"],
            "mhc_ids": [[10], [10], [20], [30], [40]],
        }),
        release_dir / "samples.parquet",
    )
    pq.write_table(
        pa.table({
            "peptide": [
                "AQQPALIHGY",  # detected monoallelic A*02:01
                "AQQPALIHGY",  # detected healthy tissue A*02:01
                "QQPALIHGY",   # empty row mhc_ids=[] -> must fall back to sample A*02:01
                "NLKLKKPP",    # detected monoallelic B*08:01
                "NLKLKKPP",    # contaminant on A*02:01 -> must be ignored
                "NLKLKKPP",    # not detected on A*02:01 -> must be ignored
                "AQQPALIHGY",  # mouse sample -> must be ignored for human
                "NLKLKKPP",    # non-admitted background_control on A*02:01 -> must be ignored
                "NLKLKKPP",    # predicted restriction on A*02:01 -> must be ignored
                "NLKLKKPP",    # mutant MHC construct -> must be ignored
            ],
            "sample_id": pa.array([100, 101, 101, 102, 100, 100, 103, 100, 100, 104], type=pa.int32()),
            "mhc_ids": pa.array(
                [None, None, [], None, [10], [10], None, [10], [10], None],
                type=pa.list_(pa.int32()),
            ),
            "detected": [True, True, True, True, True, False, True, True, True, True],
            "is_potential_contaminant": [False, False, False, False, True, False, False, False, False, False],
            "eligibility_status": [
                "admitted",
                "admitted",
                "admitted",
                "admitted",
                "admitted",
                "admitted",
                "admitted",
                "background_control",
                "admitted",
                "admitted",
            ],
            "is_predicted_restriction": [False, False, False, False, False, False, False, False, True, False],
        }),
        release_dir / "mhc_ms_peptides.parquet",
    )
    (release_dir / "manifest.json").write_text(
        json.dumps({
            "format": "hitlist-release-v2",
            "schema_version": 12,
            "built_at": "2026-12-30T00:00:00Z",
            "versions": {"hitlist": "2.248.0"},
        }),
        encoding="utf-8",
    )
    return release_dir


def _write_synthetic_hitlist_v1_bundle(bundle_dir: Path) -> Path:
    bundle_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([
        {"peptide": "AQQPALIHGY", "gene_id": "ENSG00000213995", "proteome": "Homo sapiens"},
        {"peptide": "NLKLKKPP", "gene_id": "ENSG00000198856", "proteome": "Homo sapiens"},
    ]).to_parquet(bundle_dir / "peptide_mappings.parquet", index=False)
    pd.DataFrame([
        {
            "peptide": "AQQPALIHGY",
            "mhc_species": "Homo sapiens",
            "mhc_restriction": "HLA-A*02:01",
            "mhc_allele_set": "HLA-A*02:01",
            "is_monoallelic": True,
            "restriction_evidence": "monoallelic",
            "is_potential_contaminant": False,
            "is_non_peptide_ligand": False,
            "ms_outcome_status": "positive",
            "src_healthy_tissue": True,
        },
        {
            "peptide": "NLKLKKPP",
            "mhc_species": "Homo sapiens",
            "mhc_restriction": "HLA-B*08:01",
            "mhc_allele_set": "HLA-B*08:01",
            "is_monoallelic": True,
            "restriction_evidence": "monoallelic",
            "is_potential_contaminant": False,
            "is_non_peptide_ligand": False,
            "ms_outcome_status": "positive",
            "src_healthy_tissue": False,
        },
    ]).to_parquet(bundle_dir / "mhc_ligand_ms_observations.parquet", index=False)
    (bundle_dir / "observations_meta.json").write_text(
        json.dumps({"hitlist_version": "2.226.0"}),
        encoding="utf-8",
    )
    return bundle_dir


def test_resolve_essential_tissues_and_highly_expressed_genes_from_real_oncoref():
    vital = resolve_essential_tissues_from_oncoref()
    assert vital.tissue_tiers == ("vital",)
    for expected in ("heart muscle", "liver", "lung", "pancreas", "kidney", "cerebral cortex", "bone marrow"):
        assert expected in vital.tissues
    assert "testis" not in vital.tissues

    heart_only = resolve_essential_tissues_from_oncoref(tissue_groups=("heart",))
    assert heart_only.tissues == ("heart muscle",)

    # Real OncoRef HPA consensus expression with biological positive and negative controls.
    from oncoref import reference_data
    from vaxrank.file_digest import file_sha256

    genes_50 = resolve_highly_expressed_essential_genes(min_ntpm=50.0)
    expected_hpa_ver = str(reference_data.resolve_version("hpa_rna_consensus", None))
    expected_hpa_path = Path(reference_data.ensure("hpa_rna_consensus", expected_hpa_ver))
    assert genes_50.hpa_version == expected_hpa_ver
    assert genes_50.hpa_source_path == str(expected_hpa_path)
    assert genes_50.hpa_source_sha256 == file_sha256(expected_hpa_path)
    by_symbol = {g.gene_name: g for g in genes_50.genes if g.gene_name}
    by_id = genes_50.gene_map()

    # Canonical highly expressed vital-organ proteins + real HCC1395/COLO829 genes must qualify.
    for symbol in ("TTN", "MYH6", "MBP", "ALB", "INS", "SFTPB", "PRDX5", "OSTC", "NAXD"):
        assert symbol in by_symbol, f"Expected {symbol} to be highly expressed in vital tissues"
        assert by_symbol[symbol].max_ntpm >= 50.0

    # Canonical CTAs and low-expression normal genes are absent purely by expression (<50 nTPM).
    assert PRAME_GENE_ID not in by_id
    for symbol in ("PRAME", "MAGEA3", "CTAG1B", "TP53", "KRAS"):
        assert symbol not in by_symbol, f"Did not expect {symbol} in >=50 nTPM vital-tissue gene set"

    # No CTA exemption is applied: if a CTA gene IS expressed >= min_ntpm in a safety-list
    # tissue, it MUST be included on the safety list so its peptides are treated as unsafe.
    cta_in_vital_frame = pd.DataFrame([
        [PRAME_GENE_ID, "PRAME", "heart muscle", 120.0],
        [PRAME_GENE_ID, "PRAME", "testis", 450.0],
        ["ENSG00000197616", "MYH6", "heart muscle", 4840.4],
    ], columns=["Gene", "Gene name", "Tissue", "nTPM"])
    cta_in_vital = resolve_highly_expressed_essential_genes(
        min_ntpm=50.0,
        hpa_rna_frame=cta_in_vital_frame,
    )
    assert PRAME_GENE_ID in cta_in_vital.gene_map()
    assert cta_in_vital.gene_map()[PRAME_GENE_ID].max_tissue == "heart muscle"
    assert cta_in_vital.gene_map()[PRAME_GENE_ID].max_ntpm == 120.0

    # Raising min_ntpm to 100 excludes NAXD (87.7 nTPM) while retaining OSTC (181.1 nTPM).
    genes_100 = resolve_highly_expressed_essential_genes(min_ntpm=100.0)
    symbols_100 = {g.gene_name for g in genes_100.genes}
    assert "OSTC" in symbols_100
    assert "NAXD" not in symbols_100


def test_hitlist_v2_release_v1_bundle_and_graceful_missing_noop(tmp_path, isolate_hitlist_data):
    essential_tissues = EssentialTissueSet(
        tissues=("liver",),
        tissue_group_by_tissue={"liver": "liver"},
    )
    essential_genes = EssentialTissueGeneSet(
        tissues=essential_tissues,
        min_ntpm=50.0,
        genes=(
            EssentialTissueGene("ENSG00000213995", "NAXD", 87.7, "liver", (("liver", 87.7),), ("liver",)),
            EssentialTissueGene("ENSG00000198856", "OSTC", 181.1, "liver", (("liver", 181.1),), ("liver",)),
        ),
    )

    # 1. Empty isolated HITLIST_DATA_DIR cleanly reports not_installed without creating files.
    assert discover_local_hitlist_source() == ("", None)
    empty_idx = query_validated_essential_self_ligands(
        ["AQQPALIHGY", "NLKLKKPP"],
        essential_genes,
        patient_alleles=("HLA-A*02:01",),
        species="Homo sapiens",
    )
    assert empty_idx.status == HITLIST_STATUS_NOT_INSTALLED
    assert empty_idx.ligands == ()
    assert not isolate_hitlist_data.exists()

    # 2. Non-human species cleanly returns unavailable_non_human_species.
    mouse_idx = query_validated_essential_self_ligands(
        ["AQQPALIHGY"],
        essential_genes,
        patient_alleles=("H2-Kb",),
        species="Mus musculus",
    )
    assert mouse_idx.status == HITLIST_STATUS_NON_HUMAN
    assert mouse_idx.ligands == ()

    # 3. Synthetic Hitlist v2 release placed under isolated HITLIST_DATA_DIR/releases/v20.
    rel_dir = _write_synthetic_hitlist_v2_release(isolate_hitlist_data / "releases" / "v20")
    assert discover_local_hitlist_source() == (HITLIST_SOURCE_V2_RELEASE, rel_dir)

    # Patient with HLA-A*02:01 matches AQQPALIHGY & QQPALIHGY, NOT B*08:01-only NLKLKKPP.
    a02_idx = query_validated_essential_self_ligands(
        ["AQQPALIHGY", "QQPALIHGY", "NLKLKKPP", "UNSEENPEP"],
        essential_genes,
        patient_alleles=("HLA-A*02:01",),
        species="Homo sapiens",
    )
    assert a02_idx.status == HITLIST_STATUS_CAPTURED
    assert a02_idx.hitlist_source == HITLIST_SOURCE_V2_RELEASE
    assert {lig.peptide for lig in a02_idx.ligands} == {"AQQPALIHGY", "QQPALIHGY"}
    aqq = a02_idx.ligands_by_peptide()["AQQPALIHGY"]
    assert aqq.n_ms_observations == 2
    assert aqq.n_monoallelic_observations == 1
    assert aqq.n_healthy_tissue_observations == 1
    assert aqq.matched_patient_alleles == ("HLA-A*02:01",)
    assert aqq.gene_names == ("NAXD",)

    # Patient with HLA-B*08:01 matches NLKLKKPP (contaminant & detected=False ignored).
    b08_idx = query_validated_essential_self_ligands(
        ["AQQPALIHGY", "NLKLKKPP"],
        essential_genes,
        patient_alleles=("HLA-B*08:01",),
        species="Homo sapiens",
    )
    assert {lig.peptide for lig in b08_idx.ligands} == {"NLKLKKPP"}
    assert b08_idx.ligands[0].n_ms_observations == 1

    # match_patient_alleles=False returns all validated essential ligands regardless of allele.
    any_allele_idx = query_validated_essential_self_ligands(
        ["AQQPALIHGY", "NLKLKKPP"],
        essential_genes,
        patient_alleles=("HLA-A*02:01",),
        match_patient_alleles=False,
        species="Homo sapiens",
    )
    assert {lig.peptide for lig in any_allele_idx.ligands} == {"AQQPALIHGY", "NLKLKKPP"}

    # 4. Hitlist v1 bundle via explicit hitlist_path works identically.
    v1_dir = _write_synthetic_hitlist_v1_bundle(tmp_path / "v1_bundle")
    assert discover_local_hitlist_source(v1_dir) == (HITLIST_SOURCE_V1_BUNDLE, v1_dir.resolve())
    v1_idx = query_validated_essential_self_ligands(
        ["AQQPALIHGY", "NLKLKKPP"],
        essential_genes,
        patient_alleles=("HLA-A*02:01",),
        hitlist_path=v1_dir,
        species="Homo sapiens",
    )
    assert v1_idx.status == HITLIST_STATUS_CAPTURED
    assert v1_idx.hitlist_source == HITLIST_SOURCE_V1_BUNDLE
    assert {lig.peptide for lig in v1_idx.ligands} == {"AQQPALIHGY"}

    # Invalid explicit Hitlist path fails loudly.
    with pytest.raises(ValueError, match="neither a valid Hitlist v2 release"):
        discover_local_hitlist_source(tmp_path / "not_a_hitlist_dir")


def test_avoid_mode_shifts_colo829_naxd_trims_hcc1395_ostc_and_retains_unavoidable():
    # 1. Real COLO829 NAXD 33-aa mutant fragment (mutation S at [20, 21)):
    #    Wild-type left flank contains Hitlist-validated self ligands AQQPALIHGY [4:14) & QQPALIHGY [5:14).
    #    Baseline window [0, 25) encodes both; shifting to [8, 33) (still 25 aa!) avoids both!
    naxd_seq = "LWLVAQQPALIHGYRKAVLTSNHVEFSRLYDAV"
    assert naxd_seq[4:14] == "AQQPALIHGY"
    assert naxd_seq[5:14] == "QQPALIHGY"
    naxd_ant = _mutation_antigen(naxd_seq, 20, 21, gene_name="NAXD", source_identifier="COLO829_NAXD")
    naxd_target = _target_epitope(naxd_seq[15:24], naxd_seq, 15, allele="HLA-A*02:01", score=0.95)
    naxd_index = ValidatedEssentialSelfIndex(
        status=HITLIST_STATUS_CAPTURED,
        ligands=(
            ValidatedEssentialSelfLigand(
                peptide="AQQPALIHGY",
                gene_ids=("ENSG00000213995",),
                gene_names=("NAXD",),
                max_essential_ntpm=87.7,
                essential_tissues=("liver",),
                essential_tissue_groups=("liver",),
                n_ms_observations=12,
                n_monoallelic_observations=2,
                n_healthy_tissue_observations=1,
                observed_alleles=("HLA-A*02:01",),
                matched_patient_alleles=("HLA-A*02:01",),
            ),
            ValidatedEssentialSelfLigand(
                peptide="QQPALIHGY",
                gene_ids=("ENSG00000213995",),
                gene_names=("NAXD",),
                max_essential_ntpm=87.7,
                essential_tissues=("liver",),
                essential_tissue_groups=("liver",),
                n_ms_observations=2,
                observed_alleles=("HLA-A*02:01",),
                matched_patient_alleles=("HLA-A*02:01",),
            ),
        ),
        patient_alleles=("HLA-A*02:01",),
        hitlist_source=HITLIST_SOURCE_V2_RELEASE,
        hitlist_version="2.248.0",
    )
    policy = SafetyPolicyConfig(mode="avoid", min_repaired_length_aa=15)
    naxd_outcome = avoid_validated_essential_self_in_window(
        naxd_ant,
        baseline_start=0,
        baseline_end=25,
        self_index=naxd_index,
        policy=policy,
        epitopes=[naxd_target],
    )
    assert naxd_outcome.action == "shifted"
    assert naxd_outcome.final_sequence is not None
    assert len(naxd_outcome.final_sequence) == 25
    assert "AQQPALIHGY" not in naxd_outcome.final_sequence
    assert "QQPALIHGY" not in naxd_outcome.final_sequence
    assert naxd_target.sequence in naxd_outcome.final_sequence
    assert set(naxd_outcome.removed_unsafe_ligands) == {"AQQPALIHGY", "QQPALIHGY"}
    assert naxd_outcome.final_decision is not None and naxd_outcome.final_decision.safe

    # 2. Real HCC1395 OSTC 25-aa fragment (mutation L at [8, 9)):
    #    Right flank contains Hitlist-validated monoallelic HLA-B*08:01 ligand NLKLKKPP [15:23).
    #    Cannot shift within 25 aa -> trims to 22 aa [0:22) avoiding NLKLKKPP while keeping target!
    ostc_seq = "METLYRVPLLVLECPNLKLKKPPWL"
    assert ostc_seq[15:23] == "NLKLKKPP"
    ostc_ant = _mutation_antigen(ostc_seq, 8, 9, gene_name="OSTC", source_identifier="HCC1395_OSTC")
    ostc_target = _target_epitope(ostc_seq[3:12], ostc_seq, 3, allele="HLA-B*08:01", score=0.92)
    ostc_index = ValidatedEssentialSelfIndex(
        status=HITLIST_STATUS_CAPTURED,
        ligands=(
            ValidatedEssentialSelfLigand(
                peptide="NLKLKKPP",
                gene_ids=("ENSG00000198856",),
                gene_names=("OSTC",),
                max_essential_ntpm=181.1,
                essential_tissues=("liver",),
                essential_tissue_groups=("liver",),
                n_ms_observations=2,
                n_monoallelic_observations=2,
                observed_alleles=("HLA-B*08:01",),
                matched_patient_alleles=("HLA-B*08:01",),
            ),
        ),
        patient_alleles=("HLA-B*08:01",),
        hitlist_source=HITLIST_SOURCE_V2_RELEASE,
    )
    ostc_outcome = avoid_validated_essential_self_in_window(
        ostc_ant,
        baseline_start=0,
        baseline_end=25,
        self_index=ostc_index,
        policy=policy,
        epitopes=[ostc_target],
    )
    assert ostc_outcome.action == "trimmed"
    assert ostc_outcome.final_sequence == ostc_seq[:22]
    assert "NLKLKKPP" not in ostc_outcome.final_sequence
    assert ostc_target.sequence in ostc_outcome.final_sequence
    assert ostc_outcome.final_decision is not None and ostc_outcome.final_decision.safe

    # 3. Unavoidable validated self ligand overlapping the required target window:
    #    Milquetoast mode NEVER drops the candidate; keeps window with action="retained_with_warning".
    unavoidable_seq = "AAAAAVALIDSELFAAAAATARGAA"
    unavoidable_ant = _mutation_antigen(
        unavoidable_seq, 5, 25, gene_name="MYH6", source_identifier="unavoidable_case"
    )
    unavoidable_target = _target_epitope(
        "VALIDSELFAAAAAT", unavoidable_seq, 5, allele="HLA-A*02:01", score=0.9
    )
    unavoidable_idx = ValidatedEssentialSelfIndex(
        status=HITLIST_STATUS_CAPTURED,
        ligands=(
            ValidatedEssentialSelfLigand(
                peptide="VALIDSELF",
                gene_ids=("ENSG00000197616",),
                gene_names=("MYH6",),
                max_essential_ntpm=4840.4,
                essential_tissues=("heart muscle",),
                essential_tissue_groups=("heart",),
                n_ms_observations=5,
                observed_alleles=("HLA-A*02:01",),
                matched_patient_alleles=("HLA-A*02:01",),
            ),
        ),
        patient_alleles=("HLA-A*02:01",),
    )
    unavoidable_outcome = avoid_validated_essential_self_in_window(
        unavoidable_ant,
        baseline_start=0,
        baseline_end=25,
        self_index=unavoidable_idx,
        policy=policy,
        epitopes=[unavoidable_target],
    )
    assert unavoidable_outcome.action == "retained_with_warning"
    assert unavoidable_outcome.final_sequence == unavoidable_seq
    assert "unavoidable_validated_essential_self" in unavoidable_outcome.reason_codes

    # 4. apply_safety_policy_to_ranked_variants recovers full 33-aa parent from dataset
    #    so a sliced 25-mer NAXD VaccinePeptide gets SHIFTED (keeping 25 aa) instead of trimmed!
    sliced_naxd_ant = naxd_ant.sliced(0, 25)
    sliced_ep = naxd_target.sliced(0, 25)
    assert sliced_ep is not None
    vp_naxd = VaccinePeptide(
        antigen=sliced_naxd_ant,
        epitopes=[sliced_ep],
        window_selection_audit={"parent_window": {"sequence": naxd_seq, "start": 0, "end": 25}},
    )
    stub_dataset = SimpleNamespace(
        antigens={"k_naxd": naxd_ant},
        mutation_fragments={},
        epitopes=(naxd_target,),
    )
    updated_ranked, avoid_res, risk_idx = apply_safety_policy_to_ranked_variants(
        [("var_naxd", [vp_naxd])],
        policy=policy,
        mhc_predictor=None,  # avoid mode needs NO MHC predictor!
        validated_self_index=naxd_index,
        dataset=stub_dataset,
    )
    assert risk_idx is None
    assert len(updated_ranked) == 1
    repaired_vp = updated_ranked[0][1][0]
    assert len(repaired_vp.amino_acids) == 25
    assert "AQQPALIHGY" not in repaired_vp.amino_acids
    assert "QQPALIHGY" not in repaired_vp.amino_acids
    assert naxd_target.sequence in repaired_vp.amino_acids
    assert avoid_res.summary_by_action == {"shifted": 1}

    # 5. Multi-window variant/antigen [vp_safe, vp_unsafe] screens & repairs vps[1:] AND keeps
    #    window_selection_audit["source_window"] synchronized with parent_window coordinates!
    safe_seq = "CCCCCCCCCCCMTARGETAACCCCCCCCCCCCC"
    safe_ant = _mutation_antigen(safe_seq, 11, 20, gene_name="SAFEG", source_identifier="multi_win")
    safe_ep = _target_epitope("MTARGETAA", safe_seq, 11, allele="HLA-A*02:01", score=0.9)
    vp_w1 = VaccinePeptide(
        antigen=safe_ant.sliced(0, 25),
        epitopes=[safe_ep.sliced(0, 25)],
        window_selection_audit={
            "parent_window": {"sequence": safe_seq, "start": 0, "end": 25},
            "source_window": {"index": 1, "start": 0, "end": 25, "required_targets": [["MTARGETAA", "HLA-A*02:01", 11]]},
        },
    )
    vp_w2 = VaccinePeptide(
        antigen=sliced_naxd_ant,
        epitopes=[sliced_ep],
        window_selection_audit={
            "parent_window": {"sequence": naxd_seq, "start": 0, "end": 25},
            "source_window": {
                "index": 2,
                "start": 0,
                "end": 25,
                "required_targets": [
                    ["AQQPALIHGY", "HLA-A*02:01", 4],
                    [naxd_target.sequence, "HLA-A*02:01", 15],
                ],
            },
        },
    )
    multi_ds = SimpleNamespace(
        antigens={"k_safe": safe_ant, "k_naxd": naxd_ant},
        mutation_fragments={},
        epitopes=(safe_ep, naxd_target),
    )
    multi_ranked, multi_res, _ = apply_safety_policy_to_ranked_variants(
        [("var_multi", [vp_w1, vp_w2])],
        policy=policy,
        validated_self_index=naxd_index,
        dataset=multi_ds,
    )
    assert multi_res.summary_by_action == {"kept": 1, "shifted": 1}
    assert len(multi_ranked) == 1 and len(multi_ranked[0][1]) == 2
    repaired_w2 = multi_ranked[0][1][1]
    assert len(repaired_w2.amino_acids) == 25
    assert "AQQPALIHGY" not in repaired_w2.amino_acids
    assert naxd_target.sequence in repaired_w2.amino_acids
    pw_audit = repaired_w2.window_selection_audit["parent_window"]
    sw_audit = repaired_w2.window_selection_audit["source_window"]
    assert (sw_audit["start"], sw_audit["end"]) == (pw_audit["start"], pw_audit["end"])
    assert sw_audit["start"] > 0
    assert sw_audit["required_targets"] == [[naxd_target.sequence, "HLA-A*02:01", 15]]


def test_cta_peptide_in_safety_list_tissue_is_unsafe_and_avoided():
    """Even when a peptide is inside a CTA, that peptide is unsafe if encoded in a safety-list tissue."""
    unsafe_pep = "ALVSHLVAL"  # [2:11)
    safe_pep = "SLLQHLIGL"    # [14:23)
    cta_seq = f"KK{unsafe_pep}GGG{safe_pep}GGGGGGGGGGGG"
    assert len(cta_seq) == 35
    assert cta_seq[2:11] == unsafe_pep
    assert cta_seq[14:23] == safe_pep

    cta_antigen = VaccineAntigen(
        kind=ANTIGEN_KIND_CTA,
        amino_acids=cta_seq,
        targetable_mask=TargetableMask((AminoAcidInterval(0, len(cta_seq)),)),
        tumor_specificity=TumorSpecificityAttestation(
            status=ATTESTATION_ADMITTED,
            evidence_kind="cta_expression",
            evidence_source="test",
            patient_specific=True,
            rationale_code="cta_admitted",
            evidence_records=(
                TumorSpecificityEvidence(
                    evidence_kind="cta_expression",
                    evidence_source="test",
                    subject_id="PRAME_1",
                    patient_specific=True,
                ),
                TumorSpecificityEvidence(
                    evidence_kind="self_reference_exclusion",
                    evidence_source="test",
                    subject_id=PRAME_GENE_ID,
                    patient_specific=True,
                ),
            ),
        ),
        self_reference_excluded_gene_ids=(PRAME_GENE_ID,),
        gene_name="PRAME",
        gene_id=PRAME_GENE_ID,
        source_identifier="PRAME_1",
    )
    ep_unsafe = _target_epitope(unsafe_pep, cta_seq, 2, allele="HLA-A*02:01", score=0.95)
    ep_safe = _target_epitope(safe_pep, cta_seq, 14, allele="HLA-A*02:01", score=0.85)
    self_idx = ValidatedEssentialSelfIndex(
        status=HITLIST_STATUS_CAPTURED,
        ligands=(
            ValidatedEssentialSelfLigand(
                peptide=unsafe_pep,
                gene_ids=("ENSG00000197616",),
                gene_names=("MYH6",),
                max_essential_ntpm=4840.4,
                essential_tissues=("heart muscle",),
                essential_tissue_groups=("heart",),
                n_ms_observations=4,
                observed_alleles=("HLA-A*02:01",),
                matched_patient_alleles=("HLA-A*02:01",),
            ),
        ),
        patient_alleles=("HLA-A*02:01",),
        hitlist_source=HITLIST_SOURCE_V2_RELEASE,
    )

    policy = SafetyPolicyConfig(mode="avoid", min_repaired_length_aa=15)
    outcome = avoid_validated_essential_self_in_window(
        cta_antigen,
        baseline_start=0,
        baseline_end=25,
        self_index=self_idx,
        policy=policy,
        epitopes=[ep_unsafe, ep_safe],
    )
    # Unsafe CTA peptide is flagged and excluded from safe target score, so shifting
    # off ALVSHLVAL while retaining SLLQHLIGL preserves 100% of safe target score.
    assert outcome.baseline_decision.safe is False
    assert [f.peptide for f in outcome.baseline_decision.unsafe_target_findings] == [unsafe_pep]
    assert outcome.baseline_decision.safe_target_peptides == (safe_pep,)
    assert outcome.baseline_target_score == pytest.approx(0.85)
    assert outcome.action == "shifted"
    assert outcome.final_sequence is not None
    assert len(outcome.final_sequence) == 25
    assert unsafe_pep not in outcome.final_sequence
    assert safe_pep in outcome.final_sequence
    assert outcome.removed_unsafe_ligands == (unsafe_pep,)
    assert outcome.final_decision is not None and outcome.final_decision.safe

    # When the unsafe safety-list peptide is the CTA window's ONLY epitope, it is still
    # explicitly flagged as unsafe and retained with a warning (never silently marked safe).
    only_unsafe_outcome = avoid_validated_essential_self_in_window(
        cta_antigen,
        baseline_start=0,
        baseline_end=20,
        self_index=self_idx,
        policy=policy,
        epitopes=[ep_unsafe],
    )
    assert only_unsafe_outcome.baseline_decision.safe is False
    assert [f.peptide for f in only_unsafe_outcome.baseline_decision.unsafe_target_findings] == [unsafe_pep]
    assert only_unsafe_outcome.action == "retained_with_warning"
    assert "unavoidable_validated_essential_self" in only_unsafe_outcome.reason_codes


def test_avoid_mode_construct_scan_reports_and_config_symmetry(tmp_path):
    # 1. Final-construct advisory scan flags a validated essential-tissue self ligand
    #    formed across an mRNA antigen-linker junction without raising.
    blocks = [
        ("antigen_1", "CCCCCCCAQQP"),
        ("linker_1", "AL"),
        ("antigen_2", "IHGYCCCCCCC"),
    ]
    mrna_seq = "".join(seq for _, seq in blocks)
    boundaries = construct_boundaries_for_blocks(blocks)
    evidence = ConstructEvidence("test", "documented", "unit test")
    construct = ConstructSequence(
        name="mrna:orf_1",
        sequence=mrna_seq,
        modality="mrna",
        evidence=evidence,
        mapping_status="unresolved",
        mapping_reason="multi_antigen_mrna_orf",
    )
    idx = ValidatedEssentialSelfIndex(
        status=HITLIST_STATUS_CAPTURED,
        ligands=(
            ValidatedEssentialSelfLigand(
                peptide="AQQPALIHGY",
                gene_ids=("ENSG00000213995",),
                gene_names=("NAXD",),
                max_essential_ntpm=87.7,
                essential_tissues=("liver",),
                essential_tissue_groups=("liver",),
                n_ms_observations=12,
                observed_alleles=("HLA-A*02:01",),
                matched_patient_alleles=("HLA-A*02:01",),
            ),
        ),
        patient_alleles=("HLA-A*02:01",),
    )
    scans = scan_constructs_for_validated_essential_self_ligands(
        [construct], idx, boundaries_by_name={"mrna:orf_1": boundaries}
    )
    assert len(scans) == 1
    assert scans[0].safe is False
    assert scans[0].boundary_findings
    assert scans[0].boundary_findings[0].peptide == "AQQPALIHGY"

    # rescan_final_constructs and enforce_safety_on_antigen_candidates also dispatch
    # cleanly in avoid mode without requiring an MHC predictor or raising.
    from vaxrank.safety_enforcement import (
        enforce_safety_on_antigen_candidates,
        rescan_final_constructs,
    )

    rescan_avoid = rescan_final_constructs(
        [construct],
        validated_self_index=idx,
        policy=SafetyPolicyConfig(mode="avoid"),
        boundaries_by_name={"mrna:orf_1": boundaries},
    )
    assert len(rescan_avoid) == 1
    assert rescan_avoid[0].safe is False
    assert rescan_avoid[0].boundary_findings[0].peptide == "AQQPALIHGY"

    shift_ant = _mutation_antigen(
        "LWLVAQQPALIHGYRKAVLTSNHVEFSRLYDAV", 20, 21, gene_name="NAXD", source_identifier="cand_avoid"
    )
    shift_ep = _target_epitope("RKAVLTSNH", shift_ant.amino_acids, 14)
    avoid_cands, avoid_res = enforce_safety_on_antigen_candidates(
        [(shift_ant, 0, 25)],
        validated_self_index=idx,
        epitopes_by_index={0: [shift_ep]},
        policy=SafetyPolicyConfig(mode="avoid"),
    )
    assert len(avoid_cands) == 1
    assert avoid_res.summary_by_action == {"shifted": 1}
    assert "AQQPALIHGY" not in shift_ant.amino_acids[avoid_cands[0][1]:avoid_cands[0][2]]

    # 2. Default config & CLI defaults use milquetoast "avoid" mode cleanly.
    from importlib.resources import files

    default_yaml_copy = tmp_path / "default.yaml"
    default_yaml_copy.write_text(
        files("vaxrank.config").joinpath("default.yaml").read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    default_cfg = load_vaxrank_config(config_path=str(default_yaml_copy))
    assert default_cfg["vaccine_peptides"]["safety"]["mode"] == "avoid"
    assert default_cfg["vaccine_peptides"]["safety"]["min_essential_ntpm"] == 50.0
    assert default_cfg["vaccine_peptides"]["safety"]["essential_tissue_tiers"] == ["vital"]

    base_cli = ["--mhc-predictor", "random", "--mhc-alleles", "HLA-A*02:01"]
    default_policy = safety_policy_config_from_args(parse_vaxrank_args(base_cli))
    assert default_policy.mode == "avoid"
    assert default_policy.uses_predicted_near_self is False
    assert default_policy.min_essential_ntpm == 50.0
    assert default_policy.essential_tissue_tiers == ("vital",)
    assert default_policy.match_patient_alleles is True

    cli_override = safety_policy_config_from_args(parse_vaxrank_args([
        *base_cli,
        "--safety-mode", "avoid",
        "--safety-essential-tissue-tier", "vital",
        "--safety-essential-tissue-tier", "protected",
        "--safety-min-essential-ntpm", "100.0",
        "--safety-min-ms-observations", "2",
        "--no-safety-match-patient-alleles",
        "--safety-min-target-score-fraction", "0.9",
        "--safety-hitlist-release", str(tmp_path / "rel"),
    ]))
    assert cli_override.essential_tissue_tiers == ("vital", "protected")
    assert cli_override.min_essential_ntpm == 100.0
    assert cli_override.min_ms_observations == 2
    assert cli_override.match_patient_alleles is False
    assert cli_override.min_target_score_fraction == 0.9
    assert cli_override.hitlist_release_path == str(tmp_path / "rel")

    # 3. Topic help & public exports include the milquetoast API cleanly.
    help_text = topic_help("safety")
    assert "--safety-min-essential-ntpm" in help_text
    assert "--safety-hitlist-release" in help_text
    for sym in (
        "resolve_essential_tissues_from_oncoref",
        "resolve_highly_expressed_essential_genes",
        "discover_local_hitlist_source",
        "query_validated_essential_self_ligands",
        "avoid_validated_essential_self_in_window",
        "scan_constructs_for_validated_essential_self_ligands",
        "ValidatedEssentialSelfIndex",
        "ValidatedEssentialSelfLigand",
    ):
        assert hasattr(vaxrank, sym)

    # 4. HTML report renders avoid mode + retained_with_warning badge cleanly.
    ant = _mutation_antigen("LWLVAQQPALIHGYRKAVLTSNHVEFSRLYDAV", 20, 21, gene_name="NAXD", source_identifier="cand_1")
    ep = _target_epitope("RKAVLTSNH", ant.amino_acids, 14)
    _, res, _ = apply_safety_policy_to_ranked_variants(
        [("v1", [VaccinePeptide(antigen=ant, epitopes=[ep])])],
        policy=SafetyPolicyConfig(mode="avoid"),
        validated_self_index=idx,
    )
    html_out = tmp_path / "avoid-report.html"
    write_safety_exclusion_reports(res, html_path=html_out)
    html_text = html_out.read_text(encoding="utf-8")
    assert "OncoRef essential tissues" in html_text
    assert "AQQPALIHGY" in html_text

    # 5. extract_candidate_kmers filters non-standard characters cleanly.
    assert "AQQPALIHGY" in extract_candidate_kmers(["LWLVAQQPALIHGY*"], peptide_lengths=(10,))


def test_cli_default_avoid_mode_without_hitlist_is_clean_noop(tmp_path):
    """Default mode='avoid' cleanly no-ops when local Hitlist is absent and writes no surprise files."""
    from vaxrank.cli.entry_point import run_cli

    data_dir = Path(__file__).parent / "data" / "b16.f10"
    out_dir = tmp_path / "b16_default"
    run_cli([
        "--vcf", str(data_dir / "b16.vcf"),
        "--bam", str(data_dir / "b16.combined.bam"),
        "--vaccine-peptide-length", "15",
        "--mhc-predictor", "random",
        "--mhc-alleles", "H2-Kb,H2-Db",
        "--mhc-peptide-lengths", "8",
        "--padding-around-mutation", "0",
        "--min-epitope-score", "1e-100",
        "--vaccine-type", "peptide",
        "--output-dir", str(out_dir),
    ])
    assert (out_dir / "vaccine.fasta").is_file()
    assert not (out_dir / "safety-exclusions.html").exists()
    assert not (out_dir / "safety-audit.json").exists()


def test_cli_default_avoid_mode_with_hitlist_avoids_validated_self_on_human_antigens(
    tmp_path,
    monkeypatch,
):
    """End-to-end CLI test: default mode='avoid' trims HCC1395 OSTC off NLKLKKPP when Hitlist is present."""
    from dataclasses import replace

    from tests.common import with_source_evidence
    from vaxrank import AntigenDataset
    from vaxrank.cli.entry_point import run_cli
    from vaxrank.input_scope import InputScope
    from vaxrank.vaccine_antigen import TumorSpecificityEvidence

    ostc_seq = "METLYRVPLLVLECPNLKLKKPPWL"
    ostc_ant = with_source_evidence(
        VaccineAntigen(
            kind=ANTIGEN_KIND_MUTATION,
            amino_acids=ostc_seq,
            source_identifier="HCC1395_OSTC",
            gene_id="ENSG00000198856",
            gene_name="OSTC",
            transcript_ids=("ENST00000296511",),
            protein_ids=("ENSP00000296511",),
            species="Homo sapiens",
            targetable_mask=TargetableMask((AminoAcidInterval(8, 9),)),
            tumor_specificity=TumorSpecificityAttestation(
                status=ATTESTATION_ADMITTED,
                evidence_kind="somatic_variant",
                evidence_source="seqc2_hcc1395",
                patient_specific=True,
                evidence_records=(
                    TumorSpecificityEvidence(
                        evidence_kind="somatic_variant",
                        evidence_source="seqc2_hcc1395",
                        patient_specific=True,
                        sample_id="hcc1395",
                        passed=True,
                    ),
                ),
            ),
        )
    )
    ant_ds = AntigenDataset(
        {"ostc": ostc_ant},
        InputScope(
            patient_id="hcc1395",
            sample_id="hcc1395",
            reference_assembly="GRCh38",
            annotation="ensembl:114",
            mhc_alleles=("HLA-B*08:01",),
        ),
    )
    antigens_path = tmp_path / "antigens.json"
    ant_ds.save(antigens_path)

    rel_dir = _write_synthetic_hitlist_v2_release(tmp_path / "hitlist_v20")

    stub_genome = SimpleNamespace(
        reference_name="GRCh38",
        release=114,
        species=SimpleNamespace(latin_name="Homo sapiens"),
    )
    monkeypatch.setattr(
        "vaxrank.cli.entry_point.resolve_ensembl_release",
        lambda args: setattr(args, "genome", stub_genome),
    )
    monkeypatch.setattr(
        "vaxrank.antigen_input.self_reference_matches",
        lambda peptides, antigen, genome: {
            p: replace(antigen.self_reference_match(p, False), source_provenance_complete=True)
            for p in peptides
        },
    )

    common_cli = [
        "--input-antigens", str(antigens_path),
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-B*08:01",
        "--mhc-peptide-lengths", "9",
        "--config-text", "epitopes.score_expr=1.0",
        "--config-value", "epitopes.affinity_cutoff=100000.0",
        "--vaccine-type", "peptide",
        "--safety-hitlist-release", str(rel_dir),
    ]

    # Default mode="avoid" (no --safety-mode flag passed) trims OSTC off NLKLKKPP!
    avoid_dir = tmp_path / "avoid_out"
    run_cli([
        *common_cli,
        "--output-dir", str(avoid_dir),
    ])
    fasta_avoid = (avoid_dir / "vaccine.fasta").read_text(encoding="utf-8")
    assert "METLYRVPLLVLECPNLKLKKP" in fasta_avoid
    assert "NLKLKKPP" not in fasta_avoid
    assert (avoid_dir / "safety-exclusions.html").is_file()
    assert (avoid_dir / "safety-exclusions.csv").is_file()
    audit_payload = json.loads((avoid_dir / "safety-audit.json").read_text(encoding="utf-8"))
    assert audit_payload["mode"] == "avoid"
    assert audit_payload["summary_by_action"] == {"trimmed": 1}

    # --safety-mode off leaves the full 25-mer untouched and writes no safety reports.
    off_dir = tmp_path / "off_out"
    run_cli([
        *common_cli,
        "--safety-mode", "off",
        "--output-dir", str(off_dir),
    ])
    fasta_off = (off_dir / "vaccine.fasta").read_text(encoding="utf-8")
    assert ostc_seq in fasta_off
    assert not (off_dir / "safety-audit.json").exists()


def test_hpa_rna_consensus_provenance_tracks_resolved_version_and_report_names_file(
    tmp_path,
    monkeypatch,
):
    """Regression for #1412: measurements, version, SHA-256, and report match the resolved RNA file."""
    import hashlib
    from oncoref import hpa as oncoref_hpa
    from oncoref import reference_data
    from vaxrank.essential_self_ligands import _cached_essential_genes_from_oncoref

    v23_file = tmp_path / "hpa_rna_consensus" / "v23" / "rna_tissue_consensus.tsv"
    v23_file.parent.mkdir(parents=True, exist_ok=True)
    v23_file.write_text(
        "Gene\tGene name\tTissue\tnTPM\n"
        "ENSG00000155657\tTTN\tskeletal muscle\t887.9\n"
        "ENSG00000213995\tNAXD\tliver\t99.0\n",
        encoding="utf-8",
    )
    v25_file = tmp_path / "hpa_rna_consensus" / "v25.1" / "rna_tissue_consensus.tsv"
    v25_file.parent.mkdir(parents=True, exist_ok=True)
    v25_file.write_text(
        "Gene\tGene name\tTissue\tnTPM\n"
        "ENSG00000155657\tTTN\tskeletal muscle\t861.9\n"
        "ENSG00000213995\tNAXD\tliver\t87.7\n",
        encoding="utf-8",
    )
    v23_sha = hashlib.sha256(v23_file.read_bytes()).hexdigest()
    v25_sha = hashlib.sha256(v25_file.read_bytes()).hexdigest()
    assert v23_sha != v25_sha

    ensure_calls: list[tuple[str, str]] = []
    rna_calls: list[str | None] = []

    def fake_resolve_version(name, version=None):
        if version is not None:
            return str(version)
        if name == "hpa_rna_consensus":
            return "v25.1"
        return "v23"

    def fake_ensure(name, version=None):
        concrete = fake_resolve_version(name, version)
        ensure_calls.append((name, concrete))
        assert concrete != "v23", "Must not request or download v23 when RNA resolves to v25.1"
        return v25_file

    def fake_hpa_rna_consensus(version=None, **_kwargs):
        rna_calls.append(version)
        assert version == "v25.1"
        return pd.read_csv(v25_file, sep="\t")

    monkeypatch.setattr(reference_data, "DEFAULT_HPA_VERSION", "v23")
    monkeypatch.setattr(reference_data, "resolve_version", fake_resolve_version)
    monkeypatch.setattr(reference_data, "ensure", fake_ensure)
    monkeypatch.setattr(oncoref_hpa, "hpa_rna_consensus", fake_hpa_rna_consensus)

    _cached_essential_genes_from_oncoref.cache_clear()
    try:
        genes = resolve_highly_expressed_essential_genes(min_ntpm=50.0)
        assert ensure_calls == [("hpa_rna_consensus", "v25.1")]
        assert rna_calls == ["v25.1"]
        assert genes.hpa_version == "v25.1"
        assert genes.hpa_source_path == str(v25_file)
        assert genes.hpa_source_sha256 == v25_sha
        assert genes.hpa_source_sha256 != v23_sha
        assert genes.gene_map()["ENSG00000155657"].max_ntpm == pytest.approx(861.9)
        assert genes.gene_map()["ENSG00000213995"].max_ntpm == pytest.approx(87.7)

        # End-to-end safety audit JSON and HTML report both name the measured v25.1 file and digest.
        rel_dir = _write_synthetic_hitlist_v2_release(tmp_path / "hitlist_v20")
        naxd_seq = "LWLVAQQPALIHGYRKAVLTSNHVEFSRLYDAV"
        naxd_ant = _mutation_antigen(naxd_seq, 20, 21, gene_name="NAXD", source_identifier="NAXD_1")
        naxd_ep = _target_epitope(naxd_seq[15:24], naxd_seq, 15, allele="HLA-A*02:01", score=0.95)
        vp = VaccinePeptide(antigen=naxd_ant, epitopes=[naxd_ep])
        policy = SafetyPolicyConfig(mode="avoid", hitlist_release_path=str(rel_dir))
        _updated, result, _risk = apply_safety_policy_to_ranked_variants(
            [("v1", [vp])],
            policy=policy,
            mhc_alleles=("HLA-A*02:01",),
            genome=SimpleNamespace(species=SimpleNamespace(latin_name="Homo sapiens")),
        )
        assert result.provenance["hpa_source_name"] == "hpa_rna_consensus"
        assert result.provenance["hpa_version"] == "v25.1"
        assert result.provenance["hpa_rna_source_path"] == str(v25_file)
        assert result.provenance["hpa_rna_source_sha256"] == v25_sha

        html_out = tmp_path / "safety-exclusions.html"
        json_out = tmp_path / "safety-audit.json"
        write_safety_exclusion_reports(result, html_path=html_out, json_path=json_out)

        audit_json = json.loads(json_out.read_text(encoding="utf-8"))
        assert audit_json["provenance"]["hpa_version"] == "v25.1"
        assert audit_json["provenance"]["hpa_rna_source_path"] == str(v25_file)
        assert audit_json["provenance"]["hpa_rna_source_sha256"] == v25_sha

        html_text = html_out.read_text(encoding="utf-8")
        assert "v25.1" in html_text
        assert str(v25_file) in html_text
        assert v25_sha in html_text
        assert "v23" not in html_text
    finally:
        _cached_essential_genes_from_oncoref.cache_clear()


def test_run_safety_policy_and_rescan_reuse_validated_self_index_with_arrow_query(
    tmp_path,
    monkeypatch,
):
    """Regression for #1418: avoid-mode rescan reuses validated_self_index and queries only novel k-mers."""
    from vaxrank import essential_self_ligands as esl
    from vaxrank.safety_enforcement import (
        SafetyRunState,
        rescan_final_constructs,
        run_safety_policy,
    )

    rel_dir = _write_synthetic_hitlist_v2_release(tmp_path / "hitlist_v20")
    essential_tissues = EssentialTissueSet(
        tissues=("liver",),
        tissue_group_by_tissue={"liver": "liver"},
    )
    essential_genes = EssentialTissueGeneSet(
        tissues=essential_tissues,
        min_ntpm=50.0,
        genes=(
            EssentialTissueGene("ENSG00000213995", "NAXD", 87.7, "liver", (("liver", 87.7),), ("liver",)),
            EssentialTissueGene("ENSG00000198856", "OSTC", 181.1, "liver", (("liver", 181.1),), ("liver",)),
        ),
    )

    # Verify pure-Arrow pre-join sample filtering for require_monoallelic and require_healthy_tissue.
    mono_idx = query_validated_essential_self_ligands(
        ["AQQPALIHGY", "QQPALIHGY"],
        essential_genes,
        patient_alleles=("HLA-A*02:01",),
        hitlist_path=rel_dir,
        require_monoallelic=True,
        species="Homo sapiens",
    )
    assert {lig.peptide for lig in mono_idx.ligands} == {"AQQPALIHGY"}
    assert mono_idx.ligands[0].n_ms_observations == 1

    healthy_idx = query_validated_essential_self_ligands(
        ["AQQPALIHGY", "QQPALIHGY", "NLKLKKPP"],
        essential_genes,
        patient_alleles=("HLA-A*02:01", "HLA-B*08:01"),
        hitlist_path=rel_dir,
        require_healthy_tissue=True,
        species="Homo sapiens",
    )
    assert {lig.peptide for lig in healthy_idx.ligands} == {"AQQPALIHGY", "QQPALIHGY"}

    # Spy on _query_hitlist_v2_release to verify zero redundant Hitlist scan on SLP rescan,
    # and delta-only query when an mRNA junction forms a novel k-mer (NLKLKKPP).
    monkeypatch.setattr(esl, "resolve_highly_expressed_essential_genes", lambda **_kw: essential_genes)
    calls: list[tuple[str, ...]] = []
    real_query = esl._query_hitlist_v2_release

    def spying_query(release_dir, candidate_peptides, *args, **kwargs):
        calls.append(tuple(candidate_peptides))
        return real_query(release_dir, candidate_peptides, *args, **kwargs)

    monkeypatch.setattr(esl, "_query_hitlist_v2_release", spying_query)

    naxd_seq = "LWLVAQQPALIHGYRKAVLTSNHVEFSRLYDAV"
    naxd_ant = _mutation_antigen(naxd_seq, 20, 21, gene_name="NAXD", source_identifier="NAXD_1")
    naxd_ep = _target_epitope(naxd_seq[15:24], naxd_seq, 15, allele="HLA-A*02:01", score=0.95)
    vp = VaccinePeptide(
        antigen=naxd_ant.sliced(0, 25),
        epitopes=[naxd_ep.sliced(0, 25)],
        window_selection_audit={"parent_window": {"sequence": naxd_seq, "start": 0, "end": 25}},
    )
    policy = SafetyPolicyConfig(mode="avoid", hitlist_release_path=str(rel_dir))
    safety_run = run_safety_policy(
        [("v1", [vp])],
        policy=policy,
        mhc_alleles=("HLA-A*02:01", "HLA-B*08:01"),
        genome=SimpleNamespace(species=SimpleNamespace(latin_name="Homo sapiens")),
    )
    assert isinstance(safety_run, SafetyRunState)
    assert safety_run.validated_self_index is not None
    assert len(calls) == 1
    first_queried = set(calls[0])
    assert "AQQPALIHGY" in first_queried
    assert "NLKLKKPP" not in first_queried

    # 1. Rescanning the repaired peptide SLP (all k-mers already queried) does ZERO Hitlist scans!
    repaired_seq = safety_run.ranked[0][1][0].amino_acids
    evidence = ConstructEvidence("test", "documented", "unit test")
    slp_construct = ConstructSequence(
        name="slp:NAXD_1",
        sequence=repaired_seq,
        modality="peptide",
        evidence=evidence,
        mapping_status="unresolved",
        mapping_reason="unit_test_slp",
    )
    slp_scans = rescan_final_constructs(
        [slp_construct],
        validated_self_index=safety_run.validated_self_index,
        mhc_alleles=("HLA-A*02:01", "HLA-B*08:01"),
        genome=SimpleNamespace(species=SimpleNamespace(latin_name="Homo sapiens")),
        policy=policy,
    )
    assert len(slp_scans) == 1
    assert slp_scans[0].safe is True
    assert len(calls) == 1  # No 2nd Hitlist v2 Parquet scan!

    # 2. Rescanning an mRNA construct with a novel junction forming NLKLKKPP queries ONLY unseen k-mers!
    blocks = [
        ("antigen_1", repaired_seq[:12] + "NLKL"),
        ("linker_1", "KK"),
        ("antigen_2", "PP" + repaired_seq[12:]),
    ]
    mrna_seq = "".join(seq for _, seq in blocks)
    boundaries = construct_boundaries_for_blocks(blocks)
    mrna_construct = ConstructSequence(
        name="mrna:orf_1",
        sequence=mrna_seq,
        modality="mrna",
        evidence=evidence,
        mapping_status="unresolved",
        mapping_reason="multi_antigen_mrna_orf",
    )
    mrna_scans = rescan_final_constructs(
        [mrna_construct],
        validated_self_index=safety_run.validated_self_index,
        mhc_alleles=("HLA-A*02:01", "HLA-B*08:01"),
        genome=SimpleNamespace(species=SimpleNamespace(latin_name="Homo sapiens")),
        policy=policy,
        boundaries_by_name={"mrna:orf_1": boundaries},
    )
    assert len(calls) == 2
    second_queried = set(calls[1])
    assert second_queried.isdisjoint(first_queried)  # Never re-queries already-checked k-mers!
    assert "NLKLKKPP" in second_queried
    assert len(mrna_scans) == 1
    assert mrna_scans[0].safe is False
    assert [f.peptide for f in mrna_scans[0].boundary_findings] == ["NLKLKKPP"]
