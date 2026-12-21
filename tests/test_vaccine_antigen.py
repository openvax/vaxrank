# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0

from dataclasses import replace
from types import SimpleNamespace
from unittest.mock import MagicMock, patch

import pytest
from mhctools import RandomBindingPredictor

from vaxrank.candidate_epitope import (
    CandidateEpitope,
    SOURCE_CLASS_MUTATION,
    SOURCE_CLASS_SELF,
)
from vaxrank.epitope_config import EpitopeConfig
from vaxrank.epitope_logic import predict_epitopes
from vaxrank.core_logic import vaccine_peptides_for_antigen
from vaxrank.vaccine_antigen import (
    ANTIGEN_KIND_CTA,
    ANTIGEN_KIND_FUSION,
    ANTIGEN_KIND_MUTATION,
    ATTESTATION_ADMITTED,
    ATTESTATION_HELD_OUT,
    ATTESTATION_OVERRIDDEN,
    AminoAcidInterval,
    SelfReferenceMatch,
    SelfReferenceSource,
    TargetableMask,
    TumorSpecificityAttestation,
    VaccineAntigen,
)
from vaxrank.vaccine_peptide import VaccinePeptide
from .common import with_source_evidence


def admitted_attestation():
    return TumorSpecificityAttestation(
        status=ATTESTATION_ADMITTED,
        evidence_kind="patient_tumor_expression",
        evidence_source="test fixture",
        patient_specific=True,
        rationale_code="test_admission",
    )


def cta_antigen(sequence="ACDEFGHIKL"):
    return VaccineAntigen(
        kind=ANTIGEN_KIND_CTA,
        amino_acids=sequence,
        targetable_mask=TargetableMask((AminoAcidInterval(0, len(sequence)),)),
        tumor_specificity=admitted_attestation(),
        self_reference_excluded_gene_ids=("ENSG00000185686.4",),
        gene_name="PRAME",
        gene_id="ENSG00000185686.4",
    )


def test_targetable_interval_validation_and_deletion_parity():
    with pytest.raises(ValueError, match="non-negative"):
        AminoAcidInterval(-1, 1)
    with pytest.raises(ValueError, match="must not precede"):
        AminoAcidInterval(2, 1)

    deletion = AminoAcidInterval(4, 4)
    assert deletion.overlaps(0, 8)
    assert not deletion.overlaps(4, 8)


@pytest.mark.parametrize("kind", ["ERV", "splice"])
@pytest.mark.parametrize("changes,reason", [
    ({"subject_id": "different-event"}, "missing_tumor_specific_expression"),
    ({"passed": None, "numeric_value": 1000, "unit": "reads"}, "missing_tumor_specific_expression"),
    ({"passed": False}, "failed_tumor_specific_expression"),
    ({"patient_specific": False}, "missing_tumor_specific_expression"),
    ({"evidence_version": ""}, "missing_tumor_specific_expression"),
    ({"evidence_source": "NA"}, "missing_tumor_specific_expression"),
])
def test_source_decisions_require_a_positive_call_for_this_event(kind, changes, reason):
    antigen = with_source_evidence(replace(cta_antigen(), kind=kind, source_identifier="event",
                                         self_reference_excluded_gene_ids=()))
    decision = antigen.tumor_specificity
    call, *rest = decision.evidence_records
    records = (replace(call, **changes), *rest)
    antigen = replace(antigen, tumor_specificity=replace(
        decision, status="overridden", override_reason="source opt-in",
        patient_specific=any(r.patient_specific for r in records), evidence_records=records))
    assert antigen.tumor_specificity.status == "held_out"
    assert antigen.tumor_specificity.requires_review
    assert antigen.tumor_specificity.rationale_code == reason
    assert antigen.tumor_specificity.evidence_records == records
    with pytest.raises(ValueError, match="held-out antigen"):
        VaccinePeptide(antigen=antigen)


def test_erv_requires_a_locus_and_region_and_respects_a_negative_call():
    antigen = with_source_evidence(replace(cta_antigen(), kind="ERV", source_identifier="locus",
                                         self_reference_excluded_gene_ids=()))
    assert not replace(antigen, source_identifier="").tumor_specificity.admits_construct
    assert not replace(antigen, targetable_mask=TargetableMask(())).tumor_specificity.admits_construct
    decision = antigen.tumor_specificity
    call, = decision.evidence_records
    conflicted = replace(antigen, tumor_specificity=replace(
        decision, evidence_records=(call, replace(call, passed=False))))
    assert conflicted.tumor_specificity.rationale_code == "failed_tumor_specific_expression"


def test_splice_cause_expression_and_target_must_describe_the_same_junction():
    antigen = with_source_evidence(replace(cta_antigen(), kind="splice", source_identifier="event",
                                         self_reference_excluded_gene_ids=()))
    decision = antigen.tumor_specificity
    expression, cause = decision.evidence_records
    for records, reason in [
        ((expression,), "missing_splice_cause"),
        ((expression, replace(cause, subject_id="other")), "missing_splice_cause"),
        ((expression, replace(cause, sample_id="other")), "conflicting_evidence_samples"),
        ((expression, replace(cause, passed=False)), "failed_splice_cause"),
    ]:
        held = replace(antigen, tumor_specificity=replace(decision, evidence_records=records))
        assert not held.tumor_specificity.admits_construct
        assert held.tumor_specificity.rationale_code == reason
    assert not replace(antigen, origin=None).tumor_specificity.admits_construct
    window = antigen.sliced(2, 8)
    assert window.tumor_specificity.admits_construct
    assert window.targetable_mask.intervals == (AminoAcidInterval(2, 3),)
    assert not replace(window, source_protein_offset=0).tumor_specificity.admits_construct
    junction, = antigen.origin.junctions
    for start, end, eligible in [(4, 4, True), (0, 0, False), (1, 9, False)]:
        origin = replace(antigen.origin, junctions=(replace(junction, protein_intervals=((start, end),)),))
        candidate = replace(antigen, origin=origin,
                            targetable_mask=TargetableMask((AminoAcidInterval(start, end),)))
        assert candidate.tumor_specificity.admits_construct == eligible
        if eligible:
            assert candidate.interval_is_targetable(3, 6)
            assert not candidate.interval_is_targetable(4, 6)


def test_targetable_mask_rejects_ambiguous_or_out_of_bounds_intervals():
    with pytest.raises(ValueError, match="sorted"):
        TargetableMask((AminoAcidInterval(5, 6), AminoAcidInterval(1, 2)))
    with pytest.raises(ValueError, match="must not overlap"):
        TargetableMask((AminoAcidInterval(1, 4), AminoAcidInterval(3, 5)))
    with pytest.raises(ValueError, match="extends beyond"):
        VaccineAntigen(
            kind=ANTIGEN_KIND_CTA,
            amino_acids="ACDEF",
            targetable_mask=TargetableMask((AminoAcidInterval(0, 6),)),
            tumor_specificity=admitted_attestation(),
        )
    with pytest.raises(ValueError, match="non-canonical amino acids: J"):
        VaccineAntigen(
            kind=ANTIGEN_KIND_CTA,
            amino_acids="ACDEFGHIJL",
            targetable_mask=TargetableMask((AminoAcidInterval(0, 10),)),
            tumor_specificity=admitted_attestation(),
        )
    with pytest.raises(ValueError, match="requires targetable content"):
        VaccineAntigen(
            kind=ANTIGEN_KIND_CTA,
            amino_acids="ACDEF",
            targetable_mask=TargetableMask(),
            tumor_specificity=admitted_attestation(),
        )


def test_attestation_requires_known_status_evidence_and_override_reason():
    with pytest.raises(ValueError, match="Unknown tumor-specificity status"):
        TumorSpecificityAttestation("unknown", "expression", "fixture")
    with pytest.raises(ValueError, match="kind and source are required"):
        TumorSpecificityAttestation(ATTESTATION_ADMITTED, "", "fixture")
    with pytest.raises(ValueError, match="requires an override reason"):
        TumorSpecificityAttestation(
            ATTESTATION_OVERRIDDEN, "clinical_review", "fixture"
        )


def test_mutation_adapter_preserves_target_span_and_source_ids():
    transcript = SimpleNamespace(
        gene_id="ENSG00000123456.9",
        transcript_id="ENST000001",
        protein_id="ENSP000001",
    )
    fragment = SimpleNamespace(
        amino_acids="ACDEFGHIKL",
        mutant_amino_acid_start_offset=3,
        mutant_amino_acid_end_offset=4,
        supporting_reference_transcripts=[transcript],
        gene_name="GENE1",
        variant="1:100 A>G",
    )

    antigen = VaccineAntigen.from_mutant_protein_fragment(fragment)

    assert antigen.kind == ANTIGEN_KIND_MUTATION
    assert antigen.interval_is_targetable(0, 4)
    assert not antigen.interval_is_targetable(4, 8)
    assert antigen.gene_id == "ENSG00000123456"
    assert antigen.transcript_ids == ("ENST000001",)
    assert antigen.protein_ids == ("ENSP000001",)
    assert antigen.self_reference_excluded_gene_ids == ()
    assert antigen.tumor_specificity.admits_construct


def test_self_reference_match_rejects_excluded_or_inconsistent_sources():
    prame_source = SelfReferenceSource(gene_id="ENSG00000185686")
    with pytest.raises(ValueError, match="cannot include excluded genes"):
        SelfReferenceMatch(
            peptide="SIINFEKL",
            occurs=True,
            antigen_kind=ANTIGEN_KIND_CTA,
            excluded_gene_ids=("ENSG00000185686",),
            sources=(prame_source,),
            source_provenance_complete=True,
        )
    with pytest.raises(ValueError, match="must agree with its source list"):
        SelfReferenceMatch(
            peptide="SIINFEKL",
            occurs=True,
            antigen_kind=ANTIGEN_KIND_CTA,
            source_provenance_complete=True,
        )
    with pytest.raises(ValueError, match="non-canonical amino acids: X"):
        SelfReferenceMatch(
            peptide="SIINFEKX",
            occurs=False,
            antigen_kind=ANTIGEN_KIND_CTA,
        )


def test_vaccine_peptide_uses_targetable_mask_and_antigen_self_result():
    antigen = cta_antigen()
    target = CandidateEpitope(
        sequence="ACDEFGHI",
        source_sequence=antigen.amino_acids,
        overlaps_targetable=True,
        occurs_in_reference=True,
        self_reference_match=antigen.self_reference_match("ACDEFGHI", False),
        per_allele_scores={"HLA-A*02:01": 2.0},
    )
    non_target = CandidateEpitope(
        sequence="CDEFGHIK",
        source_sequence=antigen.amino_acids,
        offset=1,
        overlaps_targetable=False,
        occurs_in_reference=False,
        self_reference_match=antigen.self_reference_match("CDEFGHIK", False),
    )
    exact_self = CandidateEpitope(
        sequence="DEFGHIKL",
        source_sequence=antigen.amino_acids,
        offset=2,
        overlaps_targetable=True,
        occurs_in_reference=False,
        self_reference_match=antigen.self_reference_match("DEFGHIKL", True),
    )

    vaccine_peptide = VaccinePeptide(
        antigen=antigen,
        epitopes=[target, non_target, exact_self],
    )

    assert vaccine_peptide.mutant_protein_fragment is None
    assert vaccine_peptide.amino_acids == antigen.amino_acids
    assert vaccine_peptide.target_epitopes == [target]
    assert vaccine_peptide.non_target_epitopes == [non_target]
    assert vaccine_peptide.self_epitopes == [exact_self]
    assert vaccine_peptide.combined_score == 2.0
    restored = VaccinePeptide.from_json(vaccine_peptide.to_json())
    assert restored.antigen == antigen
    assert restored.mutant_protein_fragment is None
    assert restored.amino_acids == antigen.amino_acids
    assert restored.combined_score == vaccine_peptide.combined_score
    assert restored.ranking_rules == vaccine_peptide.ranking_rules
    assert restored.lexicographic_sort_key() == vaccine_peptide.lexicographic_sort_key()


def test_vaccine_peptide_fails_closed_for_held_out_or_mismatched_policy():
    held_out = VaccineAntigen(
        kind=ANTIGEN_KIND_CTA,
        amino_acids="ACDEFGHIKL",
        targetable_mask=TargetableMask((AminoAcidInterval(0, 10),)),
        tumor_specificity=TumorSpecificityAttestation(
            status=ATTESTATION_HELD_OUT,
            evidence_kind="missing_patient_expression",
            evidence_source="test fixture",
        ),
    )
    with pytest.raises(ValueError, match="held-out antigen"):
        VaccinePeptide(antigen=held_out)

    antigen = cta_antigen()
    wrong_policy = SelfReferenceMatch(
        peptide="ACDEFGHI",
        occurs=False,
        antigen_kind=ANTIGEN_KIND_MUTATION,
    )
    epitope = CandidateEpitope(
        sequence="ACDEFGHI",
        overlaps_targetable=True,
        self_reference_match=wrong_policy,
    )
    with pytest.raises(ValueError, match="does not match antigen kind"):
        VaccinePeptide(
            antigen=antigen,
            epitopes=[epitope],
        )


def test_antigen_backed_vaccine_peptide_rejects_mutation_only_scoring():
    antigen = cta_antigen()

    assert VaccinePeptide(antigen=antigen).combined_score == 0.0
    with pytest.raises(ValueError, match="combined_score_expr uses"):
        VaccinePeptide(antigen=antigen, combined_score_expr="sqrt(n_rna_alt) * target_epitope_score")
    with pytest.raises(ValueError, match="combined_score_expr uses"):
        VaccinePeptide(
            antigen=antigen,
            combined_score_expr="n_alt_reads + target_epitope_score",
            ranking_rules=("target_epitope_score",),
        )
    with pytest.raises(ValueError, match="ranking_rules use"):
        VaccinePeptide(
            antigen=antigen,
            combined_score_expr="target_epitope_score",
            ranking_rules=("target_epitope_score", "n_alt_reads"),
        )
    with pytest.raises(ValueError, match="must not carry a mutation fragment"):
        VaccinePeptide(
            mutant_protein_fragment=SimpleNamespace(
                amino_acids=antigen.amino_acids
            ),
            antigen=antigen,
        )


def test_prediction_accepts_cta_antigen_without_fake_mutation_fragment():
    antigen = cta_antigen()

    epitopes = predict_epitopes(
        mhc_predictor=RandomBindingPredictor(["HLA-A*02:01"]),
        epitope_config=EpitopeConfig(min_epitope_score=0),
        antigen=antigen,
    )

    assert epitopes
    assert all(epitope.source_sequence == antigen.amino_acids
               for epitope in epitopes)
    assert all(epitope.source_class == SOURCE_CLASS_SELF
               for epitope in epitopes)
    assert all(epitope.overlaps_targetable for epitope in epitopes)
    assert all(not epitope.overlaps_mutation for epitope in epitopes)
    assert all("wt" not in epitope.comparators for epitope in epitopes)
    assert all(
        epitope.self_reference_match.antigen_kind == ANTIGEN_KIND_CTA
        and epitope.self_reference_match.excluded_gene_ids == (
            "ENSG00000185686",
        )
        for epitope in epitopes
    )


def test_prediction_accepts_fusion_antigen_without_fake_wild_type():
    antigen = VaccineAntigen.from_fusion_sequence(
        amino_acids="ACDEFGHIKLMNPQRSTVWYACDEFGHIKL",
        junction_offset=15,
        tumor_specificity=admitted_attestation(),
        gene_name="LEFT::RIGHT",
        transcript_ids=("ENSTLEFT", "ENSTRIGHT"),
        source_identifier="LEFT--RIGHT",
        source_metadata=(("sequence_source", "assembled fusion transcript"),),
    )

    epitopes = predict_epitopes(
        mhc_predictor=RandomBindingPredictor(["HLA-A*02:01"]),
        epitope_config=EpitopeConfig(min_epitope_score=0),
        antigen=antigen,
    )

    assert epitopes
    assert any(epitope.overlaps_targetable for epitope in epitopes)
    assert any(not epitope.overlaps_targetable for epitope in epitopes)
    assert all(
        epitope.overlaps_targetable
        == (epitope.offset < 15 < epitope.offset + len(epitope.sequence))
        for epitope in epitopes
    )
    assert all(epitope.source_class == SOURCE_CLASS_MUTATION
               for epitope in epitopes)
    assert all(not epitope.overlaps_mutation for epitope in epitopes)
    assert all("wt" not in epitope.comparators for epitope in epitopes)
    assert all(
        epitope.self_reference_match.antigen_kind == ANTIGEN_KIND_FUSION
        for epitope in epitopes
    )
    assert VaccineAntigen.from_json(antigen.to_json()) == antigen


@pytest.mark.parametrize("junction_offset", [-1, 0, 20, 21])
def test_fusion_antigen_requires_sequence_on_both_sides(junction_offset):
    with pytest.raises(ValueError, match="amino acids on both sides"):
        VaccineAntigen.from_fusion_sequence(
            amino_acids="ACDEFGHIKLMNPQRSTVWY",
            junction_offset=junction_offset,
            tumor_specificity=admitted_attestation(),
        )


def test_cta_prediction_uses_antigen_specific_self_reference():
    antigen = cta_antigen()
    raw_reference = MagicMock()
    raw_reference.contains.return_value = True
    non_cta_reference = MagicMock()
    non_cta_reference.contains.return_value = False

    with patch(
            "vaxrank.epitope_logic.ReferenceProteome") as reference_cls:
        reference_cls.return_value = raw_reference
        reference_cls.from_genome.return_value = non_cta_reference
        epitopes = predict_epitopes(
            mhc_predictor=RandomBindingPredictor(["HLA-A*02:01"]),
            epitope_config=EpitopeConfig(min_epitope_score=0),
            antigen=antigen,
        )

    assert epitopes
    assert all(epitope.occurs_in_reference for epitope in epitopes)
    assert all(not epitope.occurs_in_self_reference for epitope in epitopes)
    # Source species alone does not establish a human host reference.
    reference_cls.from_genome.assert_not_called()


def test_assembled_mutation_prediction_and_ranking_need_no_fake_wild_type():
    antigen = VaccineAntigen.from_assembled_mutation_sequence(
        amino_acids="ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQR",
        targetable_intervals=(
            AminoAcidInterval(4, 5),
            AminoAcidInterval(29, 30),
        ),
        tumor_specificity=admitted_attestation(),
        gene_name="COMPOUND",
        transcript_ids=("ENSTCOMPOUND",),
        source_identifier="two-phased-sites",
        source_metadata=(("phasing", "three exact long reads"),),
    )

    predictor = RandomBindingPredictor(["HLA-A*02:01"])
    epitopes = predict_epitopes(
        mhc_predictor=predictor,
        epitope_config=EpitopeConfig(min_epitope_score=0),
        antigen=antigen,
    )
    peptides = vaccine_peptides_for_antigen(
        antigen=antigen,
        mhc_predictor=predictor,
        vaccine_peptide_length=25,
        max_vaccine_peptides=2,
        epitope_config=EpitopeConfig(min_epitope_score=0),
    )

    assert epitopes
    assert all(epitope.overlaps_mutation == epitope.overlaps_targetable
               for epitope in epitopes)
    assert all("wt" not in epitope.comparators for epitope in epitopes)
    assert peptides
    assert all(peptide.mutant_protein_fragment is None for peptide in peptides)
    assert all(peptide.antigen.source_metadata == antigen.source_metadata
               for peptide in peptides)
    assert all(peptide.antigen.targetable_mask.intervals for peptide in peptides)


def test_targetable_mask_slice_preserves_phased_and_junction_targets():
    mask = TargetableMask((
        AminoAcidInterval(3, 4),
        AminoAcidInterval(8, 8),
        AminoAcidInterval(12, 14),
    ))

    assert mask.sliced(2, 10) == TargetableMask((
        AminoAcidInterval(1, 2),
        AminoAcidInterval(6, 6),
    ))


def test_vaccine_antigen_json_roundtrip_preserves_policy():
    antigen = cta_antigen()

    restored = VaccineAntigen.from_json(antigen.to_json())

    assert restored == antigen
    assert restored.self_reference_excluded_gene_ids == ("ENSG00000185686",)


@pytest.mark.parametrize("kind", ["mutation", "fusion", "CTA", "ERV", "splice", "viral", "SV", "isoform"])
def test_antigen_defaults_follow_available_evidence_not_source_kind(kind):
    from vaxrank.ranking import SOURCE_AGNOSTIC_RANKING_RULES
    antigen = with_source_evidence(replace(
        cta_antigen(), kind=kind, source_identifier="fixture", self_reference_excluded_gene_ids=()))
    peptide = VaccinePeptide(antigen=antigen)
    assert peptide.combined_score_expr == "target_epitope_score"
    assert peptide.ranking_rules == SOURCE_AGNOSTIC_RANKING_RULES
    assert peptide.combined_score == 0.0
    peptide.lexicographic_sort_key()  # Does not attempt mutation-only RNA/position access.
    restored = VaccinePeptide.from_json(peptide.to_json())
    assert restored.antigen == antigen and restored.ranking_rules == peptide.ranking_rules


@pytest.mark.parametrize("expression,rules", [("2.0", None), (None, ()), ("2.0", ("self_epitope_score",))])
def test_antigen_defaults_do_not_replace_explicit_options(expression, rules):
    from vaxrank.ranking import SOURCE_AGNOSTIC_RANKING_RULES
    peptide = VaccinePeptide(antigen=cta_antigen(), combined_score_expr=expression, ranking_rules=rules)
    assert peptide.combined_score_expr == (expression or "target_epitope_score")
    assert peptide.ranking_rules == (SOURCE_AGNOSTIC_RANKING_RULES if rules is None else rules)
    assert peptide.combined_score == (2.0 if expression else 0.0)
    restored = VaccinePeptide.from_json(peptide.to_json())
    assert restored.combined_score_expr == peptide.combined_score_expr
    assert restored.ranking_rules == peptide.ranking_rules
