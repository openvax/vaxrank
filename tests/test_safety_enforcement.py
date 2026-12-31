"""Tests for policy-driven vaccine safety enforcement (#311)."""

import csv
import json
from types import SimpleNamespace

import pandas as pd
import pytest
from topiary import TopiaryPredictor

import vaxrank
from tests.common import STUB_ONCOREF_VERSION
from vaxrank.cli.arg_parser import parse_vaxrank_args
from vaxrank.cli.discoverability import topic_help
from vaxrank.cli.vaccine_config_args import safety_policy_config_from_args
from vaxrank.config import load_vaxrank_config
from vaxrank.construct_sequence import (
    ConstructEvidence,
    ConstructSequence,
    ConstructSequenceEdit,
)
from vaxrank.risk_ligand import (
    PROTEIN_RESOLUTION_ALL_ISOFORMS,
    RiskLigandSelectionPolicy,
    RiskPercentileThreshold,
    build_patient_hla_risk_ligand_index,
    build_targeted_risk_ligand_index,
    resolve_tissue_risk_protein_sequences,
)
from vaxrank.safety_assessment import (
    MHCRequest,
    assess_vaccine_antigen_window,
    safety_assessment_from_prediction_frame,
)
from vaxrank.safety_enforcement import (
    DOCUMENTED_SAFETY_ASSUMPTIONS,
    SafetyEnforcementError,
    SafetyPolicyConfig,
    apply_safety_policy_to_ranked_variants,
    construct_boundaries_for_blocks,
    construct_sequences_from_emitted_products,
    enforce_safety_on_antigen_candidates,
    evaluate_window_safety,
    is_conservative_substitution,
    repair_antigen_window,
    rescan_final_constructs,
    resolve_safety_tissue_risk,
    write_safety_exclusion_reports,
)
from vaxrank.tissue_risk import (
    PRAME_GENE_ID,
    HPAEvidenceCoverage,
    HPAReferenceProvenance,
    SafetyTissueGroup,
    TissueRiskAssessment,
    TissueRiskEvidence,
    TissueRiskPolicy,
    TissueRiskProtein,
)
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
from vaxrank.candidate_epitope import CandidateEpitope
from mhctools.pred import Prediction


def _hpa_provenance() -> HPAReferenceProvenance:
    return HPAReferenceProvenance(
        oncoref_version=STUB_ONCOREF_VERSION,
        oncoref_data_version="5.23.17",
        oncoref_source_matrix_version="5.22.10",
        source_name="hpa_normal_tissue",
        hpa_version="v23",
        source_path="/data/normal_tissue.tsv",
        source_bytes=100,
        source_sha256="a" * 64,
        verification_status="verified",
    )


def _evidence(group: str, tissue: str, cell: str = "parenchymal") -> TissueRiskEvidence:
    return TissueRiskEvidence(
        tissue_group=group,
        hpa_tissue=tissue,
        cell_type=cell,
        level="High",
        reliability="Enhanced",
    )


class _StubTranscript:
    def __init__(
        self,
        transcript_id: str,
        sequence: str,
        protein_id: str = "",
        gene_id: str = "",
        gene_name: str = "",
    ):
        self.transcript_id = transcript_id
        self.id = transcript_id
        self.protein_sequence = sequence
        self.protein_id = protein_id or f"P_{transcript_id}"
        self.gene_id = gene_id
        self.gene_name = gene_name or gene_id
        self.is_protein_coding = True
        self.biotype = "protein_coding"
        self.complete = True


class _StubGenome:
    release = 114
    species = SimpleNamespace(latin_name="Homo sapiens")

    def __init__(self, gene_sequences: dict[str, list[tuple[str, str]]]):
        self.genes = {
            gid: SimpleNamespace(
                transcripts=tuple(
                    _StubTranscript(tid, seq, gene_id=gid) for tid, seq in tx_list
                )
            )
            for gid, tx_list in gene_sequences.items()
        }

    def gene_by_id(self, gene_id: str):
        return self.genes[gene_id]

    def transcripts(self):
        return [tx for gene in self.genes.values() for tx in gene.transcripts]


class _RefProteome:
    def __init__(self, peptides=(), excluded_gene_ids=()):
        self.peptides = set(peptides)
        self.excluded_gene_ids = frozenset(excluded_gene_ids)

    def contains(self, peptide: str) -> bool:
        return peptide in self.peptides


class _DeterministicPredictor(TopiaryPredictor):
    """Deterministic MHC predictor supporting per-peptide ranks and flank sensitivity."""

    def __init__(
        self,
        *,
        rank_by_peptide: dict[str, float] | None = None,
        default_rank: float = 50.0,
        alleles: tuple[str, ...] = ("HLA-A*02:01",),
        lengths: tuple[int, ...] = (9,),
        kinds: tuple[str, ...] = ("pMHC_affinity", "pMHC_presentation"),
        flank_sensitive: bool = False,
        drop_peptides: set[str] | None = None,
    ):
        self.rank_by_peptide = dict(rank_by_peptide or {})
        self.default_rank = default_rank
        self.alleles = alleles
        self.lengths = lengths
        self.kinds = kinds
        self.flank_sensitive = flank_sensitive
        self.drop_peptides = set(drop_peptides or ())
        self.calls: list[dict[str, str]] = []

    def predict_from_named_sequences(self, sequences):
        self.calls.append(dict(sequences))
        rows = []
        for source_name, seq in sequences.items():
            for length in self.lengths:
                for offset in range(0, len(seq) - length + 1):
                    pep = seq[offset:offset + length]
                    if pep in self.drop_peptides:
                        continue
                    rank = self.rank_by_peptide.get(pep, self.default_rank)
                    if self.flank_sensitive:
                        n_flank = seq[max(0, offset - 5):offset]
                        c_flank = seq[offset + length:offset + length + 5]
                        # Deterministic flank adjustment so native context matters.
                        flank_delta = (
                            0.01 * sum(ord(ch) % 7 for ch in n_flank)
                            + 0.005 * sum(ord(ch) % 5 for ch in c_flank)
                        )
                        rank = round(rank + flank_delta, 6)
                    for allele in self.alleles:
                        for kind in self.kinds:
                            rows.append({
                                "source_sequence_name": source_name,
                                "peptide": pep,
                                "peptide_length": length,
                                "peptide_offset": offset,
                                "kind": kind,
                                "allele": allele,
                                "percentile_rank": rank,
                                "score": max(0.0, 1.0 - rank / 100.0),
                                "affinity": 20.0 + rank * 10.0 if kind == "pMHC_affinity" else float("nan"),
                                "value": 20.0 + rank * 10.0 if kind == "pMHC_affinity" else float("nan"),
                                "prediction_method_name": "fixture_mhc",
                                "predictor_version": "1.0.0",
                            })
        return pd.DataFrame(rows)


def _mutation_antigen(
    seq: str,
    target_start: int,
    target_end: int,
    *,
    gene_name: str = "TP53",
    source_identifier: str = "cand_1",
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


def _make_risk_protein_set(
    entries: list[tuple[str, str, str, TissueRiskEvidence]],
):
    """Build a RiskProteinSequenceSet from ``(gene_id, gene_name, sequence, evidence)``."""
    groups: dict[str, set[str]] = {}
    proteins = []
    gene_seqs: dict[str, list[tuple[str, str]]] = {}
    for idx, (gid, gname, seq, ev) in enumerate(entries):
        groups.setdefault(ev.tissue_group, set()).add(ev.hpa_tissue)
        proteins.append(TissueRiskProtein(gid, gname, (ev,)))
        gene_seqs.setdefault(gid, []).append((f"T_{idx}", seq))
    assessment = TissueRiskAssessment(
        policy=TissueRiskPolicy(
            tissue_groups=tuple(
                SafetyTissueGroup(name, tuple(sorted(tissues)))
                for name, tissues in sorted(groups.items())
            ),
        ),
        proteins=tuple(proteins),
        coverage=HPAEvidenceCoverage(
            total_rows=len(entries),
            selected_tissue_rows=len(entries),
            missing_gene_id_rows=0,
            missing_level_rows=0,
            missing_reliability_rows=0,
            nonqualifying_level_rows=0,
            nonqualifying_reliability_rows=0,
            qualifying_rows=len(entries),
            cta_source_rows_excluded=0,
        ),
        hpa_provenance=_hpa_provenance(),
        cta_source_gene_count=1,
        cta_source_gene_ids_sha256="b" * 64,
    )
    return resolve_tissue_risk_protein_sequences(
        assessment,
        _StubGenome(gene_seqs),
        resolution_policy=PROTEIN_RESOLUTION_ALL_ISOFORMS,
    )


def test_targeted_risk_ligand_index_matches_exhaustive_brute_force_with_flanks():
    # Three vital-organ proteins with long filler regions plus embedded hits at
    # Hamming distances 0, 1, 2 (conservative L/I), and 3 from query "QLMNPQRST".
    filler_a = "WWWWWWWWWWWWWWWWWWWWWWWWWWWWWW"
    filler_b = "YYYYYYYYYYYYYYYYYYYYYYYYYYYYYY"
    heart_seq = f"{filler_a}ACDEFQLMNPQRSTGHIKL{filler_b}VWYACQLMNPQRSIGHIKL{filler_a}"
    brain_seq = f"{filler_b}MNPQRQIMNPQRSIGSTVW{filler_a}ACDEFQIMNPQRSSGHIKL{filler_b}"
    lung_seq = f"{filler_a}CCCCCCCCCCCCCCCCCCCCCCCCCCCCCC{filler_b}"

    protein_set = _make_risk_protein_set([
        ("ENSG_HEART", "TTN", heart_seq, _evidence("heart", "heart muscle", "cardiomyocytes")),
        ("ENSG_BRAIN", "MBP", brain_seq, _evidence("brain", "cerebral cortex", "neurons")),
        ("ENSG_LUNG", "SFTPB", lung_seq, _evidence("lung", "lung", "pneumocytes")),
    ])

    strong_ranks = {
        "QLMNPQRST": 0.4,  # d=0
        "QLMNPQRSI": 0.7,  # d=1
        "QIMNPQRSI": 1.1,  # d=2 (L->I + T->I)
        "QIMNPQRSS": 0.9,  # d=2 (L->I + T->S)
        "WWWWWWWWW": 0.2,  # distant binder (>2 mismatches from query)
    }
    policy = RiskLigandSelectionPolicy(
        thresholds=(RiskPercentileThreshold("pMHC_affinity", 2.0),),
    )

    brute_pred = _DeterministicPredictor(
        rank_by_peptide=strong_ranks,
        flank_sensitive=True,
        alleles=("HLA-A*02:01",),
        lengths=(9,),
        kinds=("pMHC_affinity",),
    )
    targeted_pred = _DeterministicPredictor(
        rank_by_peptide=strong_ranks,
        flank_sensitive=True,
        alleles=("HLA-A*02:01",),
        lengths=(9,),
        kinds=("pMHC_affinity",),
    )

    brute_index = build_patient_hla_risk_ligand_index(
        brute_pred,
        protein_set,
        alleles=("HLA-A*02:01",),
        peptide_lengths=(9,),
        selection_policy=policy,
    )
    targeted_index = build_targeted_risk_ligand_index(
        targeted_pred,
        protein_set,
        query_peptides=["QLMNPQRST"],
        alleles=("HLA-A*02:01",),
        peptide_lengths=(9,),
        max_mismatches=2,
        selection_policy=policy,
        flank_length=15,
    )

    assert targeted_index.coverage.missing_combinations == ()

    # Every brute-force ligand within Hamming <= 2 of QLMNPQRST must match identically,
    # including exact flank-sensitive percentile ranks and source offsets.
    expected_near = {
        (lig.peptide, lig.allele): lig
        for lig in brute_index.ligands
        if sum(a != b for a, b in zip(lig.peptide, "QLMNPQRST")) <= 2
    }
    observed_near = {
        (lig.peptide, lig.allele): lig
        for lig in targeted_index.ligands
    }
    assert set(observed_near) == set(expected_near)
    for key, expected_lig in expected_near.items():
        obs_lig = observed_near[key]
        assert obs_lig.predictions == expected_lig.predictions
        assert obs_lig.sources == expected_lig.sources

    # Targeted Stage 2 scored far less sequence than brute force.
    brute_total_aa = sum(len(s) for s in brute_pred.calls[0].values())
    targeted_total_aa = sum(len(s) for s in targeted_pred.calls[0].values())
    assert targeted_total_aa < brute_total_aa

    # Empty query set yields empty gap-free index without invoking the predictor.
    noop_pred = _DeterministicPredictor(rank_by_peptide=strong_ranks)
    empty_index = build_targeted_risk_ligand_index(
        noop_pred,
        protein_set,
        query_peptides=[],
        alleles=("HLA-A*02:01",),
        peptide_lengths=(9,),
        selection_policy=policy,
    )
    assert empty_index.ligands == ()
    assert empty_index.coverage.missing_combinations == ()
    assert noop_pred.calls == []

    # Missing predictor output for a matched occurrence is surfaced as a coverage gap.
    gapped_pred = _DeterministicPredictor(
        rank_by_peptide=strong_ranks,
        drop_peptides={"QLMNPQRST"},
        kinds=("pMHC_affinity",),
    )
    gapped_index = build_targeted_risk_ligand_index(
        gapped_pred,
        protein_set,
        query_peptides=["QLMNPQRST"],
        alleles=("HLA-A*02:01",),
        peptide_lengths=(9,),
        max_mismatches=2,
        selection_policy=policy,
    )
    assert bool(gapped_index.coverage.missing_combinations)


def test_conservative_substitution_and_blosum62_near_self_gate_matrix():
    # Canonical conservative pairs (BLOSUM62 >= 2) vs non-conservative pairs.
    assert is_conservative_substitution("L", "I") is True
    assert is_conservative_substitution("I", "L") is True
    assert is_conservative_substitution("K", "R") is True
    assert is_conservative_substitution("D", "E") is True
    assert is_conservative_substitution("A", "W") is False
    assert is_conservative_substitution("G", "W") is False
    assert is_conservative_substitution(
        "A", "W", additional_pairs=(("A", "W"),)
    ) is True

    # Risk ligand: "GLVMNPQRT" in heart muscle.
    risk_pep = "GLVMNPQRT"
    protein_set = _make_risk_protein_set([
        ("ENSG_HEART", "MYH6", f"CCC{risk_pep}CCC", _evidence("heart", "heart muscle")),
    ])
    policy = SafetyPolicyConfig(mode="enforce", binding_percentile_max=2.0)

    cases = [
        # (query_peptide, expected_safe, description)
        ("GLVMNPQRT", False, "distance 0 exact risk-ligand hit"),
        ("GWVMNPQRT", False, "distance 1 non-conservative hit still fails"),
        ("GIVMNPQRW", False, "distance 2 with conservative L->I (BLOSUM62 +2) fails"),
        ("GWVMNPQRW", True, "distance 2 with two non-conservative substitutions (L->W, T->W) passes"),
        ("GIVMNPQKW", True, "distance 3 even with conservative L->I and R->K passes"),
    ]
    all_queries = [q for q, _, _ in cases] + [risk_pep]
    pred = _DeterministicPredictor(
        rank_by_peptide={p: 0.5 for p in all_queries},
        alleles=("HLA-A*02:01",),
        lengths=(9,),
    )
    risk_index = build_targeted_risk_ligand_index(
        pred,
        protein_set,
        query_peptides=all_queries,
        alleles=("HLA-A*02:01",),
        peptide_lengths=(9,),
        max_mismatches=2,
        selection_policy=policy.selection_policy(),
    )

    for query, expected_safe, _desc in cases:
        antigen = _mutation_antigen(f"AAA{query}AAA", 3, 12)
        assessment = assess_vaccine_antigen_window(
            pred, antigen, reference_proteome=_RefProteome()
        )
        decision = evaluate_window_safety(assessment, risk_index=risk_index, policy=policy)
        assert decision.safe is expected_safe, _desc
        if not expected_safe:
            assert decision.unsafe_target_findings
            finding = decision.unsafe_target_findings[0]
            assert finding.nearest_risk_peptide == risk_pep
            assert finding.risk_gene_names == ("MYH6",)
            assert finding.risk_tissue_groups == ("heart",)
            if query == "GIVMNPQRW":
                assert finding.nearest_risk_distance == 2
                assert finding.violation_code == "near_self_conservative_distance_2"
                assert len(finding.substitutions) == 2
                assert any(s.conservative for s in finding.substitutions)

    # Custom additional_conservative_pairs turns a distance-2 non-conservative pair into a failure.
    custom_policy = SafetyPolicyConfig(
        mode="enforce",
        binding_percentile_max=2.0,
        additional_conservative_pairs=(("T", "W"),),
    )
    antigen = _mutation_antigen("AAAGWVMNPQRWAAA", 3, 12)
    assessment = assess_vaccine_antigen_window(
        pred, antigen, reference_proteome=_RefProteome()
    )
    custom_decision = evaluate_window_safety(
        assessment, risk_index=risk_index, policy=custom_policy
    )
    assert custom_decision.safe is False
    assert custom_decision.unsafe_target_findings[0].nearest_risk_distance == 2


def test_clinical_controls_mage_a3_titin_and_prame_shared_peptide_retention(monkeypatch):
    # 1. MAGE-A3 (EVDPIGHLY) vs cardiac Titin-like 1-aa and 2-aa conservative homologs.
    mage_a3 = "EVDPIGHLY"
    titin_d1 = "EVDPIGHVY"   # 1-aa mismatch (L->V)
    titin_d2_cons = "DVDPIGHIY"  # 2-aa conservative mismatch (E->D +2, L->I +2)
    protein_set = _make_risk_protein_set([
        (
            "ENSG00000155657",
            "TTN",
            f"AAA{titin_d1}CCC{titin_d2_cons}AAA",
            _evidence("heart", "heart muscle", "cardiomyocytes"),
        ),
    ])
    pred = _DeterministicPredictor(
        rank_by_peptide={mage_a3: 0.3, titin_d1: 0.5, titin_d2_cons: 0.6},
        alleles=("HLA-A*01:01",),
        lengths=(9,),
    )
    policy = SafetyPolicyConfig(mode="enforce", binding_percentile_max=2.0)
    risk_index = build_targeted_risk_ligand_index(
        pred,
        protein_set,
        query_peptides=[mage_a3],
        alleles=("HLA-A*01:01",),
        peptide_lengths=(9,),
        max_mismatches=2,
        selection_policy=policy.selection_policy(),
    )
    mage_antigen = _mutation_antigen(f"GGG{mage_a3}GGG", 3, 12, gene_name="MAGEA3")
    mage_assess = assess_vaccine_antigen_window(
        pred, mage_antigen, reference_proteome=_RefProteome()
    )
    mage_decision = evaluate_window_safety(mage_assess, risk_index=risk_index, policy=policy)
    assert mage_decision.safe is False
    assert "near_self_distance_1" in mage_decision.reason_codes
    assert mage_decision.unsafe_target_findings[0].risk_gene_names == ("TTN",)
    assert mage_decision.unsafe_target_findings[0].risk_tissue_groups == ("heart",)

    # 2. PRAME CTA exclusion vs shared non-CTA risk-gene retention & tissue overrides.
    monkeypatch.setattr(
        "vaxrank.reference_proteome.oncoref_cta_source_gene_ids",
        lambda: frozenset({PRAME_GENE_ID}),
    )
    hpa_df = pd.DataFrame([
        [PRAME_GENE_ID, "PRAME", "lung", "pneumocytes", "High", "Enhanced"],
        ["ENSG_HEART_SHARED", "HEART_SHARED", "heart muscle", "cardiomyocytes", "High", "Enhanced"],
        ["ENSG_FORCE_NEG", "FORCE_NEG", "heart muscle", "cardiomyocytes", "High", "Enhanced"],
        ["ENSG_EXTRA_TISSUE", "EXTRA_TISSUE", "thyroid gland", "glandular cells", "High", "Enhanced"],
    ], columns=["Gene", "Gene name", "Tissue", "Cell type", "Level", "Reliability"])

    base_risk = resolve_safety_tissue_risk(
        SafetyPolicyConfig(mode="enforce", tissue_groups=("heart", "lung")),
        hpa_frame=hpa_df,
        provenance=_hpa_provenance(),
    )
    base_ids = {p.gene_id for p in base_risk.proteins}
    assert PRAME_GENE_ID not in base_ids
    assert "ENSG_HEART_SHARED" in base_ids
    assert "ENSG_FORCE_NEG" in base_ids
    assert "ENSG_EXTRA_TISSUE" not in base_ids

    # Shared PRAME + non-CTA heart peptide is still blocked via ENSG_HEART_SHARED,
    # while a PRAME-only peptide passes.
    prame_only = "SLLQHLIGL"
    shared_pep = "ALVSHLVAL"
    shared_genome = _StubGenome({
        "ENSG_HEART_SHARED": [("T_HS", f"AAA{shared_pep}AAA")],
        "ENSG_FORCE_NEG": [("T_FN", "MMMMMMMMMMMMMMMM")],
    })
    shared_protein_set = resolve_tissue_risk_protein_sequences(base_risk, shared_genome)
    cta_pred = _DeterministicPredictor(
        rank_by_peptide={prame_only: 0.4, shared_pep: 0.4},
        alleles=("HLA-A*02:01",),
        lengths=(9,),
    )
    cta_risk_index = build_targeted_risk_ligand_index(
        cta_pred,
        shared_protein_set,
        query_peptides=[prame_only, shared_pep],
        alleles=("HLA-A*02:01",),
        peptide_lengths=(9,),
        max_mismatches=2,
        selection_policy=policy.selection_policy(),
    )
    prame_only_antigen = VaccineAntigen(
        kind=ANTIGEN_KIND_CTA,
        amino_acids=f"KKK{prame_only}KKK",
        targetable_mask=TargetableMask((AminoAcidInterval(0, 15),)),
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
    prame_ok = evaluate_window_safety(
        assess_vaccine_antigen_window(
            cta_pred,
            prame_only_antigen,
            reference_proteome=_RefProteome(excluded_gene_ids=(PRAME_GENE_ID,)),
        ),
        risk_index=cta_risk_index,
        policy=policy,
    )
    assert prame_ok.safe is True

    shared_antigen = _mutation_antigen(f"KKK{shared_pep}KKK", 3, 12, gene_name="PRAME")
    shared_blocked = evaluate_window_safety(
        assess_vaccine_antigen_window(
            cta_pred, shared_antigen, reference_proteome=_RefProteome()
        ),
        risk_index=cta_risk_index,
        policy=policy,
    )
    assert shared_blocked.safe is False
    assert shared_blocked.unsafe_target_findings[0].risk_gene_ids == ("ENSG_HEART_SHARED",)

    # Verify tissue & gene overrides (additional_tissues, excluded_tissues, force_negative_gene_ids).
    override_risk = resolve_safety_tissue_risk(
        SafetyPolicyConfig(
            mode="enforce",
            tissue_groups=("heart", "lung"),
            additional_tissues=("thyroid gland",),
            excluded_tissues=("heart muscle",),
            force_negative_gene_ids=("ENSG_FORCE_NEG",),
        ),
        hpa_frame=hpa_df,
        provenance=_hpa_provenance(),
    )
    override_ids = {p.gene_id for p in override_risk.proteins}
    assert "ENSG_EXTRA_TISSUE" in override_ids
    assert "ENSG_HEART_SHARED" not in override_ids
    assert "ENSG_FORCE_NEG" not in override_ids


def test_window_repair_prefers_shift_over_trim_and_rescans_cut_boundaries():
    # Build a 35-aa antigen with a safe target epitope at [14, 23) ("MTARGETAA")
    # and an unsafe exact-self flank binder at [5, 14) ("FADFLANKA").
    # Baseline window [5, 30) (length 25) includes both; shifting right to [6, 31)
    # removes "FADFLANKA" while keeping length 25 and preserving "MTARGETAA".
    seq = "CCCCC" + "FADFLANKA" + "MTARGETAA" + "DDDDDDDDDDDD"
    assert len(seq) == 35
    antigen = _mutation_antigen(seq, 14, 23, source_identifier="shift_case")
    pred = _DeterministicPredictor(
        rank_by_peptide={"FADFLANKA": 0.4, "MTARGETAA": 0.5},
        alleles=("HLA-A*02:01",),
        lengths=(9,),
    )
    ref = _RefProteome(peptides={"FADFLANKA"})
    policy = SafetyPolicyConfig(mode="enforce", min_repaired_length_aa=15)

    shift_outcome = repair_antigen_window(
        antigen,
        baseline_start=5,
        baseline_end=30,
        mhc_predictor=pred,
        reference_proteome=ref,
        policy=policy,
    )
    assert shift_outcome.action == "shifted"
    assert shift_outcome.final_sequence is not None
    assert len(shift_outcome.final_sequence) == 25
    assert "MTARGETAA" in shift_outcome.preserved_safe_targets
    assert "FADFLANKA" in shift_outcome.removed_unsafe_ligands
    assert shift_outcome.final_decision is not None and shift_outcome.final_decision.safe

    # Case B: Exact-length 25-aa antigen (cannot shift) with two overlapping unsafe
    # left-edge flank binders ("QRDFLANKI" at [0, 9) and "RDFLANKIM" at [1, 10)).
    # Trimming 1 aa to [1, 25) MUST be rejected on boundary rescan because
    # "RDFLANKIM" is still unsafe; trimming 2 aa to [2, 25) (23 aa) succeeds!
    trim_seq = "QR" + "DFLANKI" + "MTARGETAA" + "DDDDDDD"
    assert len(trim_seq) == 25
    bad_0 = trim_seq[0:9]
    bad_1 = trim_seq[1:10]
    trim_antigen = _mutation_antigen(trim_seq, 9, 18, source_identifier="trim_case")
    trim_pred = _DeterministicPredictor(
        rank_by_peptide={bad_0: 0.4, bad_1: 0.6, "MTARGETAA": 0.5},
        alleles=("HLA-A*02:01",),
        lengths=(9,),
    )
    trim_ref = _RefProteome(peptides={bad_0, bad_1})
    trim_outcome = repair_antigen_window(
        trim_antigen,
        baseline_start=0,
        baseline_end=25,
        mhc_predictor=trim_pred,
        reference_proteome=trim_ref,
        policy=policy,
    )
    assert trim_outcome.action == "trimmed"
    assert trim_outcome.final_start == 2
    assert trim_outcome.final_end == 25
    assert "MTARGETAA" in trim_outcome.preserved_safe_targets
    rejected_trim_1 = [
        alt for alt in trim_outcome.alternatives_evaluated
        if alt.window_start == 1 and alt.window_end == 25
    ]
    assert rejected_trim_1 and rejected_trim_1[0].safe is False

    # Case C: Unrepairable candidate (target epitope itself is exact-self) -> excluded.
    unrep_ref = _RefProteome(peptides={bad_0, bad_1, "MTARGETAA"})
    excl_outcome = repair_antigen_window(
        trim_antigen,
        baseline_start=0,
        baseline_end=25,
        mhc_predictor=trim_pred,
        reference_proteome=unrep_ref,
        policy=policy,
    )
    assert excl_outcome.action == "excluded"
    assert excl_outcome.final_sequence is None
    assert "no_safe_repair_window" in excl_outcome.reason_codes


def test_final_construct_rescan_catches_peptide_solubility_edit_and_mrna_linker_junction():
    evidence = ConstructEvidence("test_design", "documented", "unit test")
    rationale = ConstructEvidence("test_design", "documented", "solubility tail")
    # 1. Peptide SLP where C-terminal KKK solubility tail creates an unsafe boundary binder.
    native_seq = "CCCCCCCCCMTARGETAACCCCCCC"
    edited_seq = native_seq + "KKK"
    bad_tail = edited_seq[-9:]
    native = _mutation_antigen(native_seq, 9, 18, source_identifier="pep_1")
    pep_construct = ConstructSequence(
        name="peptide:pep_1",
        sequence=edited_seq,
        modality="peptide",
        evidence=evidence,
        native_antigen=native,
        native_start=0,
        native_end=len(native_seq),
        sequence_edits=(
            ConstructSequenceEdit(len(native_seq), len(native_seq), "KKK", evidence, rationale),
        ),
    )
    pep_pred = _DeterministicPredictor(
        rank_by_peptide={"MTARGETAA": 0.4, bad_tail: 0.5},
        alleles=("HLA-A*02:01",),
        lengths=(9,),
    )
    pep_ref = _RefProteome(peptides={bad_tail})

    audit_scans = rescan_final_constructs(
        [pep_construct],
        mhc_predictor=pep_pred,
        reference_proteome=pep_ref,
        policy=SafetyPolicyConfig(mode="audit"),
    )
    assert len(audit_scans) == 1
    assert audit_scans[0].safe is False
    assert audit_scans[0].boundary_findings
    assert audit_scans[0].boundary_findings[0].peptide == bad_tail

    with pytest.raises(SafetyEnforcementError, match="peptide:pep_1"):
        rescan_final_constructs(
            [pep_construct],
            mhc_predictor=pep_pred,
            reference_proteome=pep_ref,
            policy=SafetyPolicyConfig(mode="enforce"),
        )

    # 2. Translated mRNA polyepitope ORF where antigen1 + linker + antigen2 junction
    # creates a vital-organ risk-ligand hit.
    blocks = [
        ("signal", "MGGGGGG"),
        ("antigen_1", "CCCCCCEVDPIG"),
        ("linker_1", "AAY"),
        ("antigen_2", "HLYCCCCCC"),
    ]
    mrna_seq = "".join(seq for _, seq in blocks)
    boundaries = construct_boundaries_for_blocks(blocks)
    # Junction 9-mer spanning antigen_1 -> linker_1 -> antigen_2:
    junction_start = len("MGGGGGG") + len("CCCCCC") + 3  # "PIGAAYHLY"
    junction_9mer = mrna_seq[junction_start:junction_start + 9]
    mrna_construct = ConstructSequence(
        name="mrna:orf_1",
        sequence=mrna_seq,
        modality="mrna",
        evidence=evidence,
        mapping_status="unresolved",
        mapping_reason="multi_antigen_mrna_orf",
    )
    mrna_pred = _DeterministicPredictor(
        rank_by_peptide={junction_9mer: 0.3},
        alleles=("HLA-A*01:01",),
        lengths=(9,),
    )
    mrna_scans = rescan_final_constructs(
        [mrna_construct],
        mhc_predictor=mrna_pred,
        reference_proteome=_RefProteome(peptides={junction_9mer}),
        policy=SafetyPolicyConfig(mode="audit"),
        boundaries_by_name={"mrna:orf_1": boundaries},
    )
    assert len(mrna_scans) == 1
    assert mrna_scans[0].safe is False
    assert mrna_scans[0].boundary_findings
    assert mrna_scans[0].boundary_findings[0].peptide == junction_9mer

    with pytest.raises(SafetyEnforcementError, match="mrna:orf_1"):
        rescan_final_constructs(
            [mrna_construct],
            mhc_predictor=mrna_pred,
            reference_proteome=_RefProteome(peptides={junction_9mer}),
            policy=SafetyPolicyConfig(mode="enforce"),
            boundaries_by_name={"mrna:orf_1": boundaries},
        )

    # Verify helper converts emitted product objects cleanly.
    fake_products = {
        "peptide": [SimpleNamespace(name="p1", amino_acids=edited_seq, components={})],
        "mrna": [SimpleNamespace(name="m1", protein_sequence=mrna_seq, components={})],
    }
    converted = construct_sequences_from_emitted_products(fake_products)
    assert [c.name for c in converted] == ["peptide:p1", "mrna:m1"]
    assert [c.modality for c in converted] == ["peptide", "mrna"]


def test_off_audit_enforce_parity_fail_closed_and_counterfactual_reports(tmp_path):
    # Candidate 1: completely safe ("unchanged")
    safe_ant = _mutation_antigen("CCCCCMTARGETAACCCCCCCCCCC", 5, 14, source_identifier="cand_safe")
    # Candidate 2: unsafe left flank, repairable by shift ("shifted")
    shift_seq = "CCCCC" + "FADFLANKA" + "MTARGETAA" + "DDDDDDDDDDDD"
    shift_ant = _mutation_antigen(shift_seq, 14, 23, source_identifier="cand_shift")
    # Candidate 3: target itself is exact-self ("excluded")
    excl_ant = _mutation_antigen("CCCCCFADFLANKACCCCCCCCCCC", 5, 14, source_identifier="cand_excl")

    candidates = [
        (safe_ant, 0, 25),
        (shift_ant, 5, 30),
        (excl_ant, 0, 25),
    ]
    pred = _DeterministicPredictor(
        rank_by_peptide={"MTARGETAA": 0.4, "FADFLANKA": 0.3},
        alleles=("HLA-A*02:01",),
        lengths=(9,),
    )
    ref = _RefProteome(peptides={"FADFLANKA"})

    off_cands, off_res = enforce_safety_on_antigen_candidates(
        candidates, mhc_predictor=pred, reference_proteome=ref, policy=SafetyPolicyConfig(mode="off")
    )
    audit_cands, audit_res = enforce_safety_on_antigen_candidates(
        candidates, mhc_predictor=pred, reference_proteome=ref, policy=SafetyPolicyConfig(mode="audit")
    )
    enforce_cands, enforce_res = enforce_safety_on_antigen_candidates(
        candidates, mhc_predictor=pred, reference_proteome=ref, policy=SafetyPolicyConfig(mode="enforce")
    )

    # Audit preserves byte-identical selection with off, while recording exact counterfactuals.
    assert off_cands == candidates
    assert audit_cands == off_cands
    assert off_res.outcomes == ()
    assert audit_res.summary_by_action == {"excluded": 1, "kept": 1, "shifted": 1}
    assert audit_res.excluded_candidate_ids == ("cand_excl",)

    # Enforce applies repairs and drops unrepairable candidates.
    assert len(enforce_cands) == 2
    assert enforce_cands[0] == (safe_ant, 0, 25)
    assert enforce_cands[1][0] is shift_ant
    assert enforce_cands[1][1] != 5  # shifted away from unsafe flank
    assert enforce_res.excluded_candidate_ids == ("cand_excl",)

    # Fail closed in enforce mode when risk_index has prediction coverage gaps.
    protein_set = _make_risk_protein_set([
        ("ENSG_H", "HEARTG", "CCCMTARGETAACCC", _evidence("heart", "heart muscle")),
    ])
    gapped_index = build_targeted_risk_ligand_index(
        _DeterministicPredictor(rank_by_peptide={"MTARGETAA": 0.4}, drop_peptides={"MTARGETAA"}),
        protein_set,
        query_peptides=["MTARGETAA"],
        alleles=("HLA-A*02:01",),
        peptide_lengths=(9,),
        selection_policy=SafetyPolicyConfig(mode="enforce").selection_policy(),
    )
    assert bool(gapped_index.coverage.missing_combinations)
    gapped_cands, gapped_res = enforce_safety_on_antigen_candidates(
        [(safe_ant, 0, 25)],
        mhc_predictor=pred,
        reference_proteome=ref,
        risk_index=gapped_index,
        policy=SafetyPolicyConfig(mode="enforce"),
    )
    assert gapped_cands == []
    assert gapped_res.outcomes[0].action == "excluded"
    assert "incomplete_safety_coverage" in gapped_res.outcomes[0].reason_codes
    assert any(
        "risk_prediction_coverage_gap" in gap
        for gap in gapped_res.outcomes[0].baseline_decision.hard_coverage_gaps
    )

    # Counterfactual HTML, CSV, and JSON exclusion reports.
    html_p = tmp_path / "safety-exclusions.html"
    csv_p = tmp_path / "safety-exclusions.csv"
    json_p = tmp_path / "safety-audit.json"
    written = write_safety_exclusion_reports(
        audit_res, html_path=html_p, csv_path=csv_p, json_path=json_p
    )
    assert set(written) == {"html", "csv", "json"}

    html_text = html_p.read_text(encoding="utf-8")
    assert "Vaxrank Safety Exclusion" in html_text
    assert "cand_shift" in html_text
    assert "cand_excl" in html_text
    assert DOCUMENTED_SAFETY_ASSUMPTIONS[0][:40] in html_text

    with csv_p.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 3
    assert {r["candidate_id"]: r["action"] for r in rows} == {
        "cand_safe": "kept",
        "cand_shift": "shifted",
        "cand_excl": "excluded",
    }

    payload = json.loads(json_p.read_text(encoding="utf-8"))
    assert payload["mode"] == "audit"
    assert payload["summary_by_action"] == {"excluded": 1, "kept": 1, "shifted": 1}
    assert payload["excluded_candidate_ids"] == ["cand_excl"]
    assert payload["assumptions"] == list(DOCUMENTED_SAFETY_ASSUMPTIONS)

    # Ranked (variant, [VaccinePeptide]) wrapper slices antigen + epitopes cleanly on trim.
    trim_seq = "QR" + "DFLANKI" + "MTARGETAA" + "DDDDDDD"
    trim_ant = _mutation_antigen(trim_seq, 9, 18, source_identifier="vp_trim")
    ep = CandidateEpitope(
        sequence="MTARGETAA",
        source_sequence=trim_seq,
        offset=9,
        overlaps_mutation=True,
        overlaps_targetable=True,
        predictions=(
            Prediction(
                peptide="MTARGETAA",
                allele="HLA-A*02:01",
                score=0.95,
                value=25.0,
                percentile_rank=0.5,
                kind="pMHC_affinity",
                predictor_name="fixture_mhc",
                predictor_version="1.0.0",
            ),
        ),
        per_allele_scores={"HLA-A*02:01": 0.95},
    )
    vp = VaccinePeptide(antigen=trim_ant, epitopes=[ep])
    trim_pred = _DeterministicPredictor(
        rank_by_peptide={trim_seq[0:9]: 0.4, trim_seq[1:10]: 0.5, "MTARGETAA": 0.5},
        alleles=("HLA-A*02:01",),
        lengths=(9,),
    )
    trim_ref = _RefProteome(peptides={trim_seq[0:9], trim_seq[1:10]})
    enforced_ranked, ranked_res, _ = apply_safety_policy_to_ranked_variants(
        [("var_1", [vp])],
        policy=SafetyPolicyConfig(mode="enforce"),
        mhc_predictor=trim_pred,
        reference_proteome=trim_ref,
    )
    assert len(enforced_ranked) == 1
    repaired_vp = enforced_ranked[0][1][0]
    assert repaired_vp.amino_acids == trim_seq[2:25]
    assert repaired_vp.antigen.amino_acids == trim_seq[2:25]
    assert repaired_vp.epitopes[0].offset == 7
    assert ranked_res.summary_by_action == {"trimmed": 1}

    # Multi-window variant in enforce mode screens vps[1:] too (keeps safe window, trims/drops unsafe).
    safe_seq = "CCCCCCCCCCMTARGETAACCCCCC"
    safe_ant = _mutation_antigen(safe_seq, 10, 19, source_identifier="vp_multi")
    safe_ep = CandidateEpitope(
        sequence="MTARGETAA",
        source_sequence=safe_seq,
        offset=10,
        overlaps_mutation=True,
        overlaps_targetable=True,
        predictions=ep.predictions,
        per_allele_scores={"HLA-A*02:01": 0.95},
    )
    vp_safe = VaccinePeptide(antigen=safe_ant, epitopes=[safe_ep])
    enforced_multi, multi_res, _ = apply_safety_policy_to_ranked_variants(
        [("var_multi", [vp_safe, vp])],
        policy=SafetyPolicyConfig(mode="enforce"),
        mhc_predictor=trim_pred,
        reference_proteome=trim_ref,
    )
    assert multi_res.summary_by_action == {"kept": 1, "trimmed": 1}
    assert [o.candidate_id for o in multi_res.outcomes] == ["vp_multi#w1", "vp_trim#w2"]
    assert enforced_multi[0][1][0].amino_acids == safe_seq
    assert enforced_multi[0][1][1].amino_acids == trim_seq[2:25]

    # Space-separated "Homo sapiens" genome species resolves via mhcgnomes (not skipped as non-human).
    from unittest.mock import patch

    stub_human_genome = _StubGenome({"ENSG_RISK": [("T1", "CCCCCCCCCCMTARGETAACCCCCC")]})
    stub_risk = TissueRiskAssessment(
        policy=TissueRiskPolicy((SafetyTissueGroup("heart", ("heart muscle",)),)),
        proteins=(TissueRiskProtein("ENSG_RISK", "RISK", (_evidence("heart", "heart muscle"),)),),
        coverage=HPAEvidenceCoverage(1, 1, 0, 0, 0, 0, 0, 1, 0),
        hpa_provenance=_hpa_provenance(),
        cta_source_gene_count=1,
        cta_source_gene_ids_sha256="b" * 64,
    )
    with patch("vaxrank.safety_enforcement.resolve_safety_tissue_risk", return_value=stub_risk):
        _, human_audit_res, built_idx = apply_safety_policy_to_ranked_variants(
            [("var_h", [vp_safe])],
            policy=SafetyPolicyConfig(mode="audit"),
            mhc_predictor=trim_pred,
            genome=stub_human_genome,
            mhc_alleles=("HLA-A*02:01",),
            peptide_lengths=(9,),
        )
    assert built_idx is not None
    assert human_audit_res.provenance.get("vital_organ_tissue_risk") == "oncoref_hpa_targeted_hamming"


def test_safety_config_yaml_cli_python_symmetry_and_public_exports(tmp_path):
    # 1. Shipped default.yaml has safety.mode == "avoid" and empty args default to "avoid".
    from importlib.resources import files

    default_yaml_copy = tmp_path / "default.yaml"
    default_yaml_copy.write_text(
        files("vaxrank.config").joinpath("default.yaml").read_text(encoding="utf-8"),
        encoding="utf-8",
    )
    default_cfg = load_vaxrank_config(config_path=str(default_yaml_copy))
    assert default_cfg["vaccine_peptides"]["safety"]["mode"] == "avoid"
    base_cli = ["--mhc-predictor", "random", "--mhc-alleles", "HLA-A*02:01"]
    assert safety_policy_config_from_args(parse_vaxrank_args(base_cli)).mode == "avoid"

    # 2. Custom YAML configures every safety knob cleanly.
    cfg_file = tmp_path / "safety.yaml"
    cfg_file.write_text(
        """
vaccine_peptides:
  safety:
    mode: enforce
    binding_percentile_max: 1.5
    presentation_percentile_max: 1.0
    min_distance: 2
    conservative_min_distance: 3
    conservative_blosum62_min_score: 2
    allow_trim: false
    min_repaired_length_aa: 18
    tissue_groups:
      - heart
      - brain
    cta_set: screened
    rescan_final_construct: true
""",
        encoding="utf-8",
    )
    args_yaml = parse_vaxrank_args([*base_cli, "--config", str(cfg_file)])
    policy_from_yaml = safety_policy_config_from_args(args_yaml)
    assert policy_from_yaml.mode == "enforce"
    assert policy_from_yaml.binding_percentile_max == 1.5
    assert policy_from_yaml.presentation_percentile_max == 1.0
    assert policy_from_yaml.min_distance == 2
    assert policy_from_yaml.conservative_min_distance == 3
    assert policy_from_yaml.conservative_blosum62_min_score == 2
    assert policy_from_yaml.allow_trim is False
    assert policy_from_yaml.min_repaired_length_aa == 18
    assert policy_from_yaml.tissue_groups == ("brain", "heart")

    # Bare unquoted YAML 1.1 `mode: off` (parsed as False by PyYAML) also normalizes cleanly.
    bare_off = tmp_path / "bare_off.yaml"
    bare_off.write_text("vaccine_peptides:\n  safety:\n    mode: off\n", encoding="utf-8")
    assert safety_policy_config_from_args(
        parse_vaxrank_args([*base_cli, "--config", str(bare_off)])
    ).mode == "off"

    # 3. CLI flags override YAML cleanly.
    args_cli = parse_vaxrank_args([
        *base_cli,
        "--config", str(cfg_file),
        "--safety-mode", "audit",
        "--safety-binding-percentile-max", "0.8",
        "--safety-allow-trim",
        "--safety-min-repaired-length-aa", "16",
        "--safety-tissue-group", "heart",
        "--safety-tissue-group", "lung",
        "--safety-conservative-min-distance", "4",
        "--output-safety-exclusions-html", str(tmp_path / "ex.html"),
    ])
    policy_from_cli = safety_policy_config_from_args(args_cli)
    assert policy_from_cli.mode == "audit"
    assert policy_from_cli.binding_percentile_max == 0.8
    assert policy_from_cli.allow_trim is True
    assert policy_from_cli.min_repaired_length_aa == 16
    assert policy_from_cli.tissue_groups == ("heart", "lung")
    assert policy_from_cli.conservative_min_distance == 4
    assert args_cli.output_safety_exclusions_html == str(tmp_path / "ex.html")

    # 4. Topic help renders the safety section cleanly.
    help_text = topic_help("safety")
    assert "--safety-mode" in help_text
    assert "--output-safety-exclusions-html" in help_text

    # 5. Public lazy exports resolve from top-level vaxrank namespace.
    for symbol in (
        "SafetyPolicyConfig",
        "SafetyEnforcementError",
        "SafetyEnforcementResult",
        "build_targeted_risk_ligand_index",
        "evaluate_window_safety",
        "repair_antigen_window",
        "enforce_safety_on_antigen_candidates",
        "rescan_final_constructs",
        "write_safety_exclusion_reports",
        "DOCUMENTED_SAFETY_ASSUMPTIONS",
    ):
        assert hasattr(vaxrank, symbol)

    # 6. Prediction coverage gap check on WindowSafetyAssessment with MHCRequest.
    req = MHCRequest(
        kind="pMHC_affinity",
        predictor_name="fixture_mhc",
        predictor_version="1.0.0",
        allele="HLA-A*02:01",
        peptide_length=9,
    )
    ant = _mutation_antigen("CCCCCMTARGETAACCCCCCCCCCC", 5, 14)
    incomplete_df = pd.DataFrame([{
        "source_sequence_name": "TP53",
        "peptide": "MTARGETAA",
        "peptide_length": 9,
        "peptide_offset": 5,
        "kind": "pMHC_affinity",
        "allele": "HLA-A*02:01",
        "percentile_rank": 0.5,
        "score": 0.995,
        "affinity": 20.0,
        "value": 20.0,
        "prediction_method_name": "fixture_mhc",
        "predictor_version": "1.0.0",
    }])
    incomplete_assess = safety_assessment_from_prediction_frame(
        incomplete_df,
        antigen=ant,
        reference_proteome=_RefProteome(),
        prediction_requests=(req,),
    )
    dec = evaluate_window_safety(incomplete_assess, policy=SafetyPolicyConfig(mode="enforce"))
    assert dec.safe is False
    assert dec.hard_coverage_gaps


def test_cli_end_to_end_safety_audit_writes_counterfactual_reports(tmp_path):
    from pathlib import Path
    from vaxrank.cli.entry_point import run_cli

    data_dir = Path(__file__).parent / "data" / "b16.f10"
    out_dir = tmp_path / "b16_audit"
    run_cli([
        "--vcf", str(data_dir / "b16.vcf"),
        "--bam", str(data_dir / "b16.combined.bam"),
        "--vaccine-peptide-length", "15",
        "--mhc-predictor", "random",
        "--mhc-alleles", "H2-Kb,H2-Db",
        "--mhc-peptide-lengths", "8",
        "--padding-around-mutation", "0",
        "--min-epitope-score", "1e-100",
        "--vaccine-type", "peptide", "mrna",
        "--safety-mode", "audit",
        "--output-dir", str(out_dir),
    ])

    html_p = out_dir / "safety-exclusions.html"
    csv_p = out_dir / "safety-exclusions.csv"
    json_p = out_dir / "safety-audit.json"
    assert html_p.is_file()
    assert csv_p.is_file()
    assert json_p.is_file()

    payload = json.loads(json_p.read_text(encoding="utf-8"))
    assert payload["mode"] == "audit"
    assert payload["outcomes"]
    modalities_scanned = {scan["modality"] for scan in payload["final_construct_scans"]}
    assert modalities_scanned == {"peptide", "mrna"}
    assert "unavailable_non_human_species" in payload["provenance"].get(
        "vital_organ_tissue_risk", ""
    )
    assert "Vaxrank Safety Exclusion" in html_p.read_text(encoding="utf-8")

