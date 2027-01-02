"""Parity and edge-case regression tests for lazy interval window selection (#1442)."""

from dataclasses import replace
import hashlib
import json
import random

import pandas as pd
import pytest
from mhctools import Prediction
from pyensembl import cached_release
from topiary import TopiaryResult
import varcode

from vaxrank.candidate_epitope import CandidateEpitope
from vaxrank.core_logic import vaccine_peptides_from_epitopes
from vaxrank.epitope_dataset import EpitopeDataset, dataset_ranking_result
from vaxrank.external_input import ExternalConstructOptions
from vaxrank.external_report import ExternalReport
from vaxrank.input_scope import InputProvenance, InputScope
from vaxrank.manufacturability_config import ManufacturabilityConfig
from vaxrank.mutant_protein_fragment import MutantProteinFragment
from vaxrank.peptide import PeptideConstructConfig, assemble_peptide_constructs
from vaxrank.vaccine_antigen import (
    ANTIGEN_KIND_CTA,
    ATTESTATION_ADMITTED,
    AminoAcidInterval,
    TargetableMask,
    TumorSpecificityAttestation,
    VaccineAntigen,
)
from vaxrank.vaccine_config import VaccineConfig
from vaxrank.vaccine_peptide import VaccinePeptide
from vaxrank.window_selection import (
    IndexedParentEpitopes,
    WindowRankingContext,
    optimize_antigen_windows,
    select_source_windows,
    select_windows,
    target_content,
)


def _fragment_and_epitopes(
    aa: str,
    mut_start: int,
    mut_end: int,
    specs: list[tuple[int, int, dict[str, float], bool, bool, dict | None]],
):
    """Build a MutantProteinFragment and CandidateEpitope list from explicit specs.

    Each spec is ``(start, end, allele_scores, is_self, is_non_cta_self, ms_scoring)``.
    """
    genome = cached_release(93)
    variant = varcode.Variant("1", 69511, "A", "G", genome=genome)
    frag = MutantProteinFragment(
        variant=variant,
        gene_name="PARITY1",
        amino_acids=aa,
        mutant_amino_acid_start_offset=mut_start,
        mutant_amino_acid_end_offset=mut_end,
        supporting_reference_transcripts=(),
        n_overlapping_reads=50,
        n_alt_reads=25,
        n_ref_reads=25,
        n_alt_reads_supporting_protein_sequence=25,
    )
    epitopes = []
    for idx, (start, end, allele_scores, is_self, is_non_cta, ms_scoring) in enumerate(specs):
        seq = aa[start:end]
        preds = [
            Prediction(
                source_sequence_name="PARITY1",
                offset=start,
                peptide=seq,
                allele=allele,
                kind="pMHC_affinity",
                score=score,
                value=10.0 + ((idx * 17 + a_idx * 31) % 400),
                percentile_rank=0.2 + 0.1 * a_idx,
                predictor_name="netmhcpan",
                predictor_version="4.2c",
            )
            for a_idx, (allele, score) in enumerate(allele_scores.items())
        ]
        epitopes.append(
            CandidateEpitope(
                sequence=seq,
                offset=start,
                source_sequence=aa,
                predictions={"pMHC_affinity": {"netmhcpan": {"4.2c": preds}}},
                per_allele_scores=dict(allele_scores),
                overlaps_targetable=not is_self,
                occurs_in_reference=is_self,
                occurs_in_non_CTA_reference=is_non_cta,
                ms_scoring=ms_scoring or {},
            )
        )
    return variant, frag, epitopes


def _selection_digest(selected: list[VaccinePeptide], *, include_all_ordering_keys: bool = False) -> str:
    payload = []
    for vp in selected:
        audit = vp.window_selection_audit
        alts = [
            (row if include_all_ordering_keys else {k: v for k, v in row.items() if k != "ordering_key"})
            for row in audit.get("alternatives", ())
        ]
        payload.append(
            {
                "amino_acids": vp.amino_acids,
                "combined_score": vp.combined_score,
                "target_epitope_score": vp.target_epitope_score,
                "self_epitope_score": vp.self_epitope_score,
                "source_protein_offset": vp.antigen.source_protein_offset,
                "parent_window": audit.get("parent_window"),
                "source_window": audit.get("source_window"),
                "decision": audit.get("decision"),
                "manufacturing_alternatives": audit.get("manufacturing_alternatives"),
                "target_details": audit.get("target_details"),
                "non_cta_self_details": audit.get("non_cta_self_details"),
                "alternatives": alts,
            }
        )
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()


def _run_materialized_reference(variant, frag, epitopes, *, vaccine_config, mfg_config=None, antigen=None):
    """Run vaccine_peptides_from_epitopes through the materialized fallback path."""
    import logging
    import vaxrank.core_logic as cl

    prev = cl.logger.level
    cl.logger.setLevel(logging.DEBUG)
    try:
        return vaccine_peptides_from_epitopes(
            variant=variant,
            long_protein_fragment=frag,
            epitopes=epitopes,
            vaccine_config=vaccine_config,
            manufacturability_config=mfg_config,
            antigen=antigen,
        )
    finally:
        cl.logger.setLevel(prev)


@pytest.mark.parametrize(
    "config_kwargs",
    [
        dict(window_selection={}, min_peptide_length=15, max_peptide_length=25, preferred_peptide_length=20, max_windows_per_antigen_source=3),
        dict(window_selection={"self_weight": 0.5}, min_peptide_length=15, max_peptide_length=25, preferred_peptide_length=20, max_windows_per_antigen_source=3),
        dict(window_selection=None, min_peptide_length=15, max_peptide_length=25, preferred_peptide_length=20, max_windows_per_antigen_source=2),
        dict(window_selection={"self_weight": 0.5}, min_peptide_length=15, max_peptide_length=25, preferred_peptide_length=20, max_windows_per_antigen_source=None, max_vaccine_peptides_per_variant=2),
        dict(window_selection=None, min_peptide_length=15, max_peptide_length=25, preferred_peptide_length=20, max_windows_per_antigen_source=None, max_vaccine_peptides_per_variant=2),
        dict(window_selection={}, min_peptide_length=15, max_peptide_length=25, preferred_peptide_length=20, max_windows_per_antigen_source=2, num_target_epitopes_to_keep=2),
        dict(window_selection={}, min_peptide_length=15, max_peptide_length=25, preferred_peptide_length=20, max_windows_per_antigen_source=2, combined_score_expr="sqrt(n_rna_alt) * target_epitope_score + 0.1 * n_mutant_amino_acids - 0.05 * self_epitope_score"),
    ],
)
@pytest.mark.parametrize("mfg_rules", [None, "openvax-v1"])
def test_interval_selection_matches_materialized_path_across_modes(config_kwargs, mfg_rules):
    rng = random.Random(19)
    # Include a repeated 9-mer block to exercise duplicate target sequences and
    # non-CTA self-epitope trimming + MS increments simultaneously.
    repeat_block = "SIINFEKLQ"
    aa = (
        "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=12))
        + repeat_block
        + "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=22))
        + repeat_block
        + "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=20))
    )
    specs = [
        (12, 21, {"HLA-A*02:01": 0.9, "HLA-B*08:01": 0.4}, False, False, {"HLA-A*02:01": {"baseline": 0.9, "adjusted": 1.3}}),
        (14, 22, {"HLA-A*02:01": 0.5, "HLA-C*07:01": 0.25}, False, False, None),
        (16, 26, {"HLA-B*08:01": 0.7}, True, True, None),
        (28, 37, {"HLA-A*02:01": 0.65, "HLA-B*08:01": 0.35}, False, False, None),
        (43, 52, {"HLA-A*02:01": 0.9, "HLA-B*08:01": 0.4}, False, False, {"HLA-A*02:01": {"baseline": 0.9, "adjusted": 1.3}}),
        (54, 63, {"HLA-A*02:01": 0.4, "HLA-C*07:01": 0.2}, False, False, None),
    ]
    variant, frag, epitopes = _fragment_and_epitopes(aa, 12, len(aa) - 5, specs)
    vc = VaccineConfig(**config_kwargs)
    mfg = ManufacturabilityConfig(rules=mfg_rules)

    fast = vaccine_peptides_from_epitopes(variant, frag, epitopes, vaccine_config=vc, manufacturability_config=mfg)
    ref = _run_materialized_reference(variant, frag, epitopes, vaccine_config=vc, mfg_config=mfg)

    assert len(fast) == len(ref) > 0
    include_all_keys = vc.max_windows_per_antigen_source is None
    assert _selection_digest(fast, include_all_ordering_keys=include_all_keys) == _selection_digest(
        ref, include_all_ordering_keys=include_all_keys
    )
    assert all(
        alt["ordering_key"] is not None
        for alt in fast[0].window_selection_audit["alternatives"]
        if alt["selected"]
    )


def test_interval_selection_preserves_explicit_antigen_offset_and_equal_ties():
    aa = "A" * 5 + "SIINFEKLQ" + "C" * 10 + "GILGFVFTL" + "D" * 10 + "NLVPMVATV" + "E" * 5
    specs = [
        (5, 14, {"HLA-A*02:01": 0.8}, False, False, None),
        (24, 33, {"HLA-A*02:01": 0.8}, False, False, None),
        (43, 52, {"HLA-A*02:01": 0.8}, False, False, None),
    ]
    variant, frag, epitopes = _fragment_and_epitopes(aa, 5, len(aa) - 5, specs)
    explicit_antigen = replace(
        VaccineAntigen.from_mutant_protein_fragment(frag),
        source_protein_offset=100,
    )
    vc = VaccineConfig(
        window_selection={},
        min_peptide_length=15,
        max_peptide_length=20,
        preferred_peptide_length=18,
        max_windows_per_antigen_source=3,
    )
    fast = vaccine_peptides_from_epitopes(variant, frag, epitopes, vaccine_config=vc, antigen=explicit_antigen)
    ref = _run_materialized_reference(variant, frag, epitopes, vaccine_config=vc, antigen=explicit_antigen)
    assert len(fast) == 3
    assert [p.antigen.source_protein_offset for p in fast] == [p.antigen.source_protein_offset for p in ref]
    assert all(p.antigen.source_protein_offset >= 100 for p in fast)
    assert _selection_digest(fast) == _selection_digest(ref)


def test_interval_selection_handles_empty_sources_repeated_ids_and_invalid_scores():
    genome = cached_release(93)
    aa = "ACDEFGHIKLMNPQRSTVWYACDEFGHIKLMNPQRSTVWY"
    variant, frag, _ = _fragment_and_epitopes(aa, 10, 20, [])
    vc = VaccineConfig(window_selection={}, min_peptide_length=15, max_peptide_length=25, preferred_peptide_length=20)
    assert vaccine_peptides_from_epitopes(variant, frag, [], vaccine_config=vc) == []

    # Invalid negative epitope score must fail identically under window_selection policy.
    _, frag_bad, bad_eps = _fragment_and_epitopes(
        aa, 10, 20, [(10, 19, {"HLA-A*02:01": -0.5}, False, False, None)]
    )
    with pytest.raises(ValueError, match="finite, nonnegative"):
        vaccine_peptides_from_epitopes(variant, frag_bad, bad_eps, vaccine_config=vc)

    # Missing proxy_expression_tpm binding must raise the same diagnostic ValueError.
    _, frag_ok, ok_eps = _fragment_and_epitopes(
        aa, 10, 20, [(10, 19, {"HLA-A*02:01": 0.5}, False, False, None)]
    )
    vc_proxy = VaccineConfig(
        window_selection={},
        min_peptide_length=15,
        max_peptide_length=25,
        preferred_peptide_length=20,
        combined_score_expr="proxy_expression_tpm * target_epitope_score",
    )
    with pytest.raises(ValueError, match="proxy_expression_tpm"):
        vaccine_peptides_from_epitopes(variant, frag_ok, ok_eps, vaccine_config=vc_proxy)

    # Repeated source IDs across distinct antigen contexts stay deterministic in dataset_ranking_result.
    ag1 = VaccineAntigen(
        kind=ANTIGEN_KIND_CTA,
        amino_acids=aa,
        targetable_mask=TargetableMask((AminoAcidInterval(0, len(aa)),)),
        tumor_specificity=TumorSpecificityAttestation(
            status=ATTESTATION_ADMITTED,
            evidence_kind="cta",
            evidence_source="test",
            patient_specific=False,
            rationale_code="test",
        ),
        gene_name="DUPCTA",
        source_identifier="SHARED_ID",
    )
    ag2 = replace(ag1, amino_acids=aa[::-1])
    e1 = replace(ok_eps[0], prediction_id="dup:1")
    e2 = CandidateEpitope(
        sequence=ag2.amino_acids[10:19],
        offset=10,
        source_sequence=ag2.amino_acids,
        predictions={"pMHC_affinity": {"netmhcpan": {"4.2c": [
            Prediction(source_sequence_name="DUPCTA", offset=10, peptide=ag2.amino_acids[10:19],
                       allele="HLA-A*02:01", kind="pMHC_affinity", score=0.6, value=50.0,
                       percentile_rank=0.3, predictor_name="netmhcpan", predictor_version="4.2c")
        ]}}},
        per_allele_scores={"HLA-A*02:01": 0.6},
        overlaps_targetable=True,
        occurs_in_reference=False,
        prediction_id="dup:2",
    )
    prov = InputProvenance("dup", "epitopes", "mem", "0" * 64, InputScope(patient_id="P1"))
    empty_df = pd.DataFrame(columns=["prediction_id", "peptide", "peptide_offset", "allele", "kind"])
    ds = EpitopeDataset(
        result=TopiaryResult(empty_df, form="long"),
        epitopes=(e1, e2),
        provenance=(prov,),
        antigens={"dup:1": ag1, "dup:2": ag2},
        policy_evaluations=[],
    )
    report = ExternalReport("epitopes", "mem", epitopes=ds.epitopes, dataset=ds)
    res = dataset_ranking_result(
        report,
        ds.epitopes,
        genome=genome,
        options=ExternalConstructOptions(vaccine_config=vc, vaccine_peptide_length=20),
    )
    assert len(res.ranked) == 2
    assert res.ranked[0][1][0].target_epitope_score == pytest.approx(0.6)
    assert res.ranked[1][1][0].target_epitope_score == pytest.approx(0.5)


def test_optimize_antigen_and_slp_refinement_preserve_parent_offset():
    aa = "A" * 15 + "SIINFEKLQ" + "G" * 25 + "GILGFVFTL" + "H" * 15
    ag = VaccineAntigen(
        kind=ANTIGEN_KIND_CTA,
        amino_acids=aa,
        targetable_mask=TargetableMask((AminoAcidInterval(0, len(aa)),)),
        tumor_specificity=TumorSpecificityAttestation(
            status=ATTESTATION_ADMITTED,
            evidence_kind="cta",
            evidence_source="test",
            patient_specific=False,
            rationale_code="test",
        ),
        gene_name="CTA_TEST",
        source_identifier="CTA_TEST",
    )
    eps = [
        CandidateEpitope(
            sequence="SIINFEKLQ",
            offset=15,
            source_sequence=aa,
            per_allele_scores={"HLA-A*02:01": 1.0},
            overlaps_targetable=True,
            occurs_in_reference=False,
            predictions=(Prediction(kind="pMHC_affinity", peptide="SIINFEKLQ", allele="HLA-A*02:01", value=25.0, score=1.0),),
        ),
        CandidateEpitope(
            sequence="GILGFVFTL",
            offset=49,
            source_sequence=aa,
            per_allele_scores={"HLA-A*02:01": 0.9},
            overlaps_targetable=True,
            occurs_in_reference=False,
            predictions=(Prediction(kind="pMHC_affinity", peptide="GILGFVFTL", allele="HLA-A*02:01", value=35.0, score=0.9),),
        ),
    ]
    parent_vp = VaccinePeptide(antigen=ag, epitopes=eps, combined_score_expr="target_epitope_score")
    vc = VaccineConfig(
        window_selection={},
        min_peptide_length=15,
        max_peptide_length=25,
        preferred_peptide_length=20,
        max_windows_per_antigen_source=3,
    )
    selected = optimize_antigen_windows([(ag, [parent_vp])], vc)[0][1]
    assert len(selected) == 2
    assert all(vp.window_selection_audit["parent_window"]["start"] > 0 for vp in selected)
    products = assemble_peptide_constructs(
        [(ag, selected)],
        PeptideConstructConfig(min_antigen_length_aa=12, max_antigen_length_aa=20, window_selection={"self_weight": 0.5}),
    )
    assert len(products) == 2
    for product, orig in zip(products, selected):
        orig_targets = {tuple(x) for x in orig.window_selection_audit["source_window"]["required_targets"]}
        pw = product.components["window_selection"]["parent_window"]
        assert aa[pw["start"] : pw["end"]] == product.sequence
        assert orig_targets == {tuple(x) for x in product.components["window_selection"]["source_window"]["required_targets"]}


def test_assessment_only_manufacturability_skips_legacy_scores(monkeypatch):
    from vaxrank.manufacturability import ManufacturabilityScores

    aa = "ACDEFGHIKLMNPQRSTVWYACDEF"
    variant, frag, epitopes = _fragment_and_epitopes(
        aa, 8, 12, [(5, 14, {"HLA-A*02:01": 0.9}, False, False, None)]
    )
    vp = VaccinePeptide(mutant_protein_fragment=frag, epitopes=epitopes)

    def fail_scores(_seq):
        raise AssertionError("ManufacturabilityScores must not be computed for assessment-only default rules")

    monkeypatch.setattr(ManufacturabilityScores, "from_amino_acids", staticmethod(fail_scores))
    key = vp.lexicographic_sort_key()
    assert isinstance(key, tuple) and len(key) > 3


def test_indexed_parent_epitopes_and_window_ranking_context_direct_api():
    aa = "A" * 10 + "SIINFEKLQ" + "C" * 15
    variant, frag, epitopes = _fragment_and_epitopes(
        aa, 10, 19, [(10, 19, {"HLA-A*02:01": 0.75}, False, False, None)]
    )
    ag = VaccineAntigen.from_mutant_protein_fragment(frag)
    indexed = IndexedParentEpitopes.from_epitopes(aa, epitopes)
    ctx = WindowRankingContext.build(
        parent_sequence=aa,
        fragment=frag,
        base_antigen=ag,
        combined_score_expr=None,
        ranking_rules=None,
        manufacturability_thresholds=None,
        manufacturability_rules=None,
        manufacturability_process_profile=None,
    )
    assert ctx is not None
    items = indexed.window_target_items(5, 25)
    assert len(items) == 1
    assert indexed.score_target_items(items, compute_metric_target=True) == (0.75, 0.75)
    assert indexed.window_target_content(5, 25, positioned=True, parent_start=3) == {("SIINFEKLQ", "HLA-A*02:01", 13)}
    # Keep direct imports exercised so select_source_windows / select_windows remain compatible.
    vp = VaccinePeptide(mutant_protein_fragment=frag, epitopes=epitopes,
                        window_selection_audit={"parent_window": {"sequence": aa, "start": 0, "end": len(aa)}})
    assert len(select_source_windows([vp], limit=1)) == 1
    assert len(select_windows([vp], {}, preferred_length=25, limit=1)) == 1
    assert target_content(vp, positioned=True) == {("SIINFEKLQ", "HLA-A*02:01", 10)}
