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

"""Regression tests for PR 5: HPA v23 brain tissues, risk-ligand source/flank/MHCflurry
handling, attached peptide cleavage profiles, chemically modified construct audits,
off-target construct-edit classification, negative offset guards, and half-life ranking.

Issues covered: #1304, #1305, #1306, #1307, #1313, #1315, #1316, #1320, #1321.
"""

from __future__ import annotations

from dataclasses import replace
from types import SimpleNamespace

from mhctools import PeptideInput
from mhctools.cleavage import CleavageModel, CleavageResult, CleavageSite
import pandas as pd
import pytest

from vaxrank.cleavage_inference import audit_pepsickle_inputs, pepsickle_audit_model
from vaxrank.cleavage_profile import CleavageProfile, profile_from_cleavage_result
from vaxrank.construct_audit import (
    ConstructAudit,
    _classify_construct_ligands,
    audit_construct_sequence,
)
from vaxrank.construct_half_life import (
    ConstructHalfLifeAssessment,
    WholePeptideHalfLifeObservation,
    rank_construct_audits_with_half_life,
)
from vaxrank.construct_sequence import (
    ConstructChemicalModification,
    ConstructEvidence,
    ConstructSequence,
    ConstructSequenceEdit,
)
from vaxrank.oncovirus import (
    OncovirusCatalog,
    OncovirusProtein,
    TARGET_CLASS_ON_TARGET_MUTANT,
)
from vaxrank.processing import processing_component_probabilities, resolve_peptide_offset
from vaxrank.risk_ligand import (
    ProteinResolutionCoverage,
    ResolvedRiskProtein,
    RiskLigandError,
    RiskProteinSequenceSet,
    risk_ligand_index_from_prediction_frame,
)
from vaxrank.safety_assessment import (
    ConstructBoundary,
    safety_assessment_from_prediction_frame,
)
from vaxrank.tissue_risk import (
    TissueRiskEvidence,
    safety_tissue_groups_from_oncoref,
)
from vaxrank.vaccine_antigen import (
    ATTESTATION_ADMITTED,
    AminoAcidInterval,
    SelfReferenceMatch,
    TargetableMask,
    TumorSpecificityAttestation,
    VaccineAntigen,
)


# ---------------------------------------------------------------------------
# #1304: HPA v23 brain IHC source_tissue mapping
# ---------------------------------------------------------------------------


def test_safety_tissue_groups_include_all_nine_hpa_v23_brain_source_tissues():
    brain = safety_tissue_groups_from_oncoref()["brain"]
    for tissue in (
        "caudate",
        "cerebellum",
        "cerebral cortex",
        "choroid plexus",
        "dorsal raphe",
        "hippocampus",
        "hypothalamus",
        "retina",
        "substantia nigra",
    ):
        assert tissue in brain, f"Missing HPA v23 brain tissue {tissue!r}"


# ---------------------------------------------------------------------------
# #1305, #1306, #1307: risk_ligand source provenance, flank-aware presentation,
# and allele-free MHCflurry antigen_processing filtering
# ---------------------------------------------------------------------------


def _two_protein_risk_set() -> RiskProteinSequenceSet:
    sha = "0" * 64
    ev = (TissueRiskEvidence("heart", "heart muscle", "cardiomyocytes", "High", "Enhanced"),)
    p1 = ResolvedRiskProtein("ENSG00000000001", "G1", "AAAAASIYQEFVNKAAAAA", ("ENST1",), ("ENSP1",), ev)
    p2 = ResolvedRiskProtein("ENSG00000000002", "G2", "RRRRRSIYQEFVNKRRRRR", ("ENST2",), ("ENSP2",), ev)
    return RiskProteinSequenceSet(
        "all_protein_coding_isoforms",
        "110",
        "homo_sapiens",
        sha,
        sha,
        sha,
        (p1, p2),
        ProteinResolutionCoverage(2, 2, (), 2, 0, 2),
    )


def test_risk_ligand_preserves_source_sequence_name_handles_flanks_and_skips_processing():
    pset = _two_protein_risk_set()
    df = pd.DataFrame([
        # Valid MHCflurry allele-free antigen_processing row (#1307)
        dict(
            source_sequence_name="risk_000000_ENSG00000000001",
            peptide="SIYQEFVNK",
            peptide_length=9,
            peptide_offset=5,
            allele="",
            kind="antigen_processing",
            prediction_method_name="mhcflurry",
            predictor_version="2.3.0",
            score=0.75,
            value=0.75,
            affinity=None,
            percentile_rank=None,
        ),
        # Flank-aware pMHC_presentation rows for the SAME peptide in two distinct proteins (#1306)
        dict(
            source_sequence_name="risk_000000_ENSG00000000001",
            peptide="SIYQEFVNK",
            peptide_length=9,
            peptide_offset=5,
            allele="HLA-A*02:01",
            kind="pMHC_presentation",
            prediction_method_name="mhcflurry",
            predictor_version="2.3.0",
            score=0.92,
            value=0.92,
            affinity=None,
            percentile_rank=0.3,
        ),
        dict(
            source_sequence_name="risk_000001_ENSG00000000002",
            peptide="SIYQEFVNK",
            peptide_length=9,
            peptide_offset=5,
            allele="HLA-A*02:01",
            kind="pMHC_presentation",
            prediction_method_name="mhcflurry",
            predictor_version="2.3.0",
            score=0.71,
            value=0.71,
            affinity=None,
            percentile_rank=0.9,
        ),
        # Distinct peptide on protein 2 so loop variable cannot accidentally match protein 1 (#1305)
        dict(
            source_sequence_name="risk_000001_ENSG00000000002",
            peptide="RRRRRSIYQ",
            peptide_length=9,
            peptide_offset=0,
            allele="HLA-A*02:01",
            kind="pMHC_presentation",
            prediction_method_name="mhcflurry",
            predictor_version="2.3.0",
            score=0.1,
            value=0.1,
            affinity=None,
            percentile_rank=50.0,
        ),
    ])
    idx = risk_ligand_index_from_prediction_frame(
        df,
        protein_sequences=pset,
        alleles=("HLA-A*02:01",),
        peptide_lengths=(9,),
    )
    assert len(idx.ligands) == 1
    lig = idx.ligands[0]
    assert lig.peptide == "SIYQEFVNK"
    # Worst-case (strongest) flank prediction retained (#1306)
    assert lig.predictions[0].percentile_rank == pytest.approx(0.3)
    assert lig.predictions[0].score == pytest.approx(0.92)
    # Each RiskLigandSource carries its OWN source_sequence_name (#1305)
    by_gene = {src.gene_id: src.source_sequence_name for src in lig.sources}
    assert by_gene == {
        "ENSG00000000001": "risk_000000_ENSG00000000001",
        "ENSG00000000002": "risk_000001_ENSG00000000002",
    }

    # Conflicting rows for the SAME (source_sequence_name, offset) still fail closed
    conflict_df = pd.DataFrame([
        dict(
            source_sequence_name="risk_000000_ENSG00000000001",
            peptide="SIYQEFVNK",
            peptide_length=9,
            peptide_offset=5,
            allele="HLA-A*02:01",
            kind="pMHC_presentation",
            prediction_method_name="mhcflurry",
            predictor_version="2.3.0",
            score=0.92,
            value=0.92,
            affinity=None,
            percentile_rank=0.3,
        ),
        dict(
            source_sequence_name="risk_000000_ENSG00000000001",
            peptide="SIYQEFVNK",
            peptide_length=9,
            peptide_offset=5,
            allele="HLA-A*02:01",
            kind="pMHC_presentation",
            prediction_method_name="mhcflurry",
            predictor_version="2.3.0",
            score=0.50,
            value=0.50,
            affinity=None,
            percentile_rank=5.0,
        ),
    ])
    with pytest.raises(RiskLigandError, match="Conflicting risk predictions"):
        risk_ligand_index_from_prediction_frame(
            conflict_df,
            protein_sequences=pset,
            alleles=("HLA-A*02:01",),
            peptide_lengths=(9,),
        )


def test_safety_assessment_skips_mhcflurry_antigen_processing_rows():
    antigen = VaccineAntigen(
        kind="mutation",
        amino_acids="AAAAASIYQEFVNKAAAAA",
        targetable_mask=TargetableMask((AminoAcidInterval(5, 14),)),
        tumor_specificity=TumorSpecificityAttestation(
            status=ATTESTATION_ADMITTED,
            evidence_kind="test",
            evidence_source="offline fixture",
        ),
    )
    df = pd.DataFrame([
        dict(
            source_sequence_name="mut_1",
            peptide="SIYQEFVNK",
            peptide_length=9,
            peptide_offset=5,
            allele="HLA-A*02:01",
            kind="pMHC_affinity",
            prediction_method_name="mhcflurry",
            predictor_version="2.3.0",
            score=0.9,
            value=15.0,
            percentile_rank=0.2,
        ),
        dict(
            source_sequence_name="mut_1",
            peptide="SIYQEFVNK",
            peptide_length=9,
            peptide_offset=5,
            allele="",
            kind="antigen_processing",
            prediction_method_name="mhcflurry",
            predictor_version="2.3.0",
            score=0.8,
            value=0.8,
            percentile_rank=None,
        ),
    ])
    self_matches = {
        "SIYQEFVNK": SelfReferenceMatch(
            peptide="SIYQEFVNK",
            occurs=False,
            antigen_kind="mutation",
            source_provenance_complete=True,
        )
    }
    assessment = safety_assessment_from_prediction_frame(
        df,
        antigen=antigen,
        self_reference_results=self_matches,
        expected_source_name="mut_1",
    )
    assert len(assessment.ligands) == 1
    assert assessment.ligands[0].peptide == "SIYQEFVNK"


# ---------------------------------------------------------------------------
# #1313: CleavageProfile and audit_pepsickle_inputs with attached PeptideInputs
# ---------------------------------------------------------------------------


def test_cleavage_profile_and_pepsickle_handle_attached_peptides():
    pep = PeptideInput("SIINFEKL", attachments=(("N_term", "PEG4"),))
    model = CleavageModel(
        name="test_peptidase",
        version="1",
        enzyme="trypsin",
        uniprot="",
        species="human",
        compartments=("extracellular_serum",),
        evidence="motif_rule",
        references=("https://example.org",),
        assay="test",
        limitations="test",
    )
    res = CleavageResult(pep, model, sites=(), unsupported_reason="attachments_unsupported")
    profile = profile_from_cleavage_result(res)
    assert profile.status == "unassessed"
    assert profile.reason_codes == ("attachments_unsupported",)

    failed = CleavageProfile(
        pep,
        model,
        "failed",
        reason_codes=("peptidase_prediction_failed",),
        error_message="boom",
    )
    assert failed.status == "failed"

    pepsickle_profiles = audit_pepsickle_inputs([pep])
    assert len(pepsickle_profiles) == 1
    assert pepsickle_profiles[0].status == "unassessed"
    assert pepsickle_profiles[0].reason_codes == ("unsupported_attachments",)


# ---------------------------------------------------------------------------
# #1315 & #1316: ConstructAudit chemistry matching & off-target edit classification
# ---------------------------------------------------------------------------


def test_construct_audit_rejects_unmodified_cleavage_for_modified_construct_and_classifies_off_target_edits():
    ev = ConstructEvidence("fixture", "documented", "test fixture")
    native = VaccineAntigen(
        kind="mutation",
        amino_acids="AAAAASIYQEFVNK",
        targetable_mask=TargetableMask((AminoAcidInterval(5, 14),)),
        tumor_specificity=TumorSpecificityAttestation(
            status=ATTESTATION_ADMITTED,
            evidence_kind="test",
            evidence_source="offline fixture",
        ),
    )

    # #1315: N-acetylated construct must reject unmodified PeptideInput CleavageProfile
    modified_construct = ConstructSequence(
        name="mod_pep",
        sequence="AAAAASIYQEFVNK",
        modality="peptide",
        evidence=ev,
        native_antigen=native,
        native_start=0,
        native_end=len(native.amino_acids),
        chemical_modifications=(ConstructChemicalModification(0, 0, "N-acetyl", ev),),
    )
    proteasome_model = pepsickle_audit_model(False, "1.0")
    unmodified_profile = CleavageProfile(
        PeptideInput(modified_construct.sequence),
        proteasome_model,
        "observations_returned",
        sites=(CleavageSite(5, "scored", "residue_indexed_model_output", 0.9),),
    )
    with pytest.raises(ValueError, match="chemical modifications"):
        audit_construct_sequence(
            modified_construct,
            cleavage_profiles=(unmodified_profile,),
        )

    # #1316: N-terminal KKK solubility tail creates non-targetable peptide KKKAAAAA -> NOT on_target_mutant
    edited_construct = ConstructSequence(
        name="kkk_pep",
        sequence="KKKAAAAASIYQEFVNK",
        modality="peptide",
        evidence=ev,
        native_antigen=native,
        native_start=0,
        native_end=len(native.amino_acids),
        sequence_edits=(ConstructSequenceEdit(0, 0, "KKK", ev),),
    )
    assess_antigen = edited_construct.assessment_antigen()
    df = pd.DataFrame([
        dict(
            source_sequence_name="kkk_pep",
            peptide="KKKAAAAA",
            peptide_length=8,
            peptide_offset=0,
            allele="HLA-A*02:01",
            kind="pMHC_affinity",
            prediction_method_name="mhcflurry",
            predictor_version="2.3.0",
            score=0.7,
            value=50.0,
            percentile_rank=0.8,
        ),
        dict(
            source_sequence_name="kkk_pep",
            peptide="SIYQEFVNK",
            peptide_length=9,
            peptide_offset=8,
            allele="HLA-A*02:01",
            kind="pMHC_affinity",
            prediction_method_name="mhcflurry",
            predictor_version="2.3.0",
            score=0.9,
            value=10.0,
            percentile_rank=0.2,
        ),
    ])
    self_matches = {
        "KKKAAAAA": SelfReferenceMatch("KKKAAAAA", False, "mutation", source_provenance_complete=True),
        "SIYQEFVNK": SelfReferenceMatch("SIYQEFVNK", False, "mutation", source_provenance_complete=True),
    }
    assessment = safety_assessment_from_prediction_frame(
        df,
        antigen=assess_antigen,
        self_reference_results=self_matches,
        construct_boundaries=(ConstructBoundary(3, "construct_edit", "construct_edit"),),
        expected_source_name="kkk_pep",
    )
    catalog = OncovirusCatalog(
        [
            OncovirusProtein(
                record_id="HPV16_E7",
                virus="HPV16",
                protein="E7",
                sequence="MHGDTPTLHEYMLDLQPETTDLYCYEQLNDSSEEEDEIDGPAGQAEPDRAHYNIVTFCCKCDSTLRLCVQSTHVDIRTLEDLLMGTLGIVCPICSQKP",
            )
        ],
        source="hpv16_fixture",
        fasta_sha256="0" * 64,
    )
    _, _, classifications = _classify_construct_ligands(
        edited_construct, catalog, assessment=assessment
    )
    by_pep = {c.peptide: c for c in classifications}
    assert by_pep["SIYQEFVNK"].target_class == TARGET_CLASS_ON_TARGET_MUTANT
    assert by_pep["KKKAAAAA"].target_class != TARGET_CLASS_ON_TARGET_MUTANT
    assert by_pep["KKKAAAAA"].is_on_target is False


# ---------------------------------------------------------------------------
# #1320: Negative declared offset in resolve_peptide_offset
# ---------------------------------------------------------------------------


def test_resolve_peptide_offset_rejects_negative_declared_offset():
    off = resolve_peptide_offset("AAAASIINFEKLA", "SIINFEKL", SimpleNamespace(offset=-9))
    assert off == 4
    c_term, max_internal = processing_component_probabilities([0.5] * 13, off, 8)
    assert c_term == pytest.approx(0.5)
    assert max_internal == pytest.approx(0.5)


# ---------------------------------------------------------------------------
# #1321: rank_construct_audits_with_half_life missing value & base_scores validation
# ---------------------------------------------------------------------------


def test_rank_construct_audits_with_half_life_missing_value_and_base_scores():
    ev = ConstructEvidence("fixture", "documented", "test fixture")
    construct = ConstructSequence(
        name="c1",
        sequence="SIINFEKLAA",
        modality="peptide",
        evidence=ev,
        mapping_status="unresolved",
        mapping_reason="fixture",
    )
    obs = WholePeptideHalfLifeObservation(
        peptide=construct.sequence,
        kind="peptide_half_life",
        predictor_name="plifepred2",
        predictor_version="1.0",
        score=0.6,
        value=None,
        value_is_verified_hours=False,
    )
    hl = ConstructHalfLifeAssessment(
        construct_name=construct.name,
        construct_identity=construct.cache_identity,
        sequence=construct.sequence,
        status="observations_returned",
        observations=(obs,),
    )
    audit = ConstructAudit(
        construct=construct,
        mhc_status="unassessed",
        reason_codes=("mhc_predictor_not_requested",),
        half_life_assessment=hl,
    )

    # Missing base_score raises ValueError (never KeyError), even when half_life_weight > 0
    with pytest.raises(ValueError, match="Missing base_score"):
        rank_construct_audits_with_half_life(
            [audit],
            base_scores={},
            half_life_weight=0.5,
            half_life_kind="peptide_half_life",
            half_life_field="value",
        )

    # Score-only observation (value=None) reports 'missing', NOT 'unverified_hours_excluded'
    ranked = rank_construct_audits_with_half_life(
        [audit],
        base_scores={"c1": 1.0},
        half_life_weight=0.5,
        half_life_kind="peptide_half_life",
        half_life_field="value",
        require_verified_hours=False,
    )
    assert ranked[0].half_life_status == "missing"

    # Unverified non-None hours with require_verified_hours=True reports 'unverified_hours_excluded'
    obs_unverified = replace(obs, value=3.5, value_is_verified_hours=False)
    audit_unver = replace(
        audit,
        half_life_assessment=replace(hl, observations=(obs_unverified,)),
    )
    ranked_unver = rank_construct_audits_with_half_life(
        [audit_unver],
        base_scores={"c1": 1.0},
        half_life_weight=0.5,
        half_life_kind="peptide_half_life",
        half_life_field="value",
        require_verified_hours=True,
    )
    assert ranked_unver[0].half_life_status == "unverified_hours_excluded"
