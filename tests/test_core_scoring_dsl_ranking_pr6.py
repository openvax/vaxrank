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

"""Regression tests for PR 6: Core epitope scoring, DSL alias canonicalization,
allele-free immunogenicity attribution, multi-version attribution/scoring,
NaN/None normalization, retained RNA support slicing, NaN-safe construct ranking,
short-fragment window enumeration, batch host-taxon validation, and deterministic
shared-sequence RNA union hashing.

Issues covered: #1217, #1220, #1222, #1223, #1224, #1225, #1226, #1227,
#1228, #1229, #1230, #1231.
"""

from __future__ import annotations

from dataclasses import replace
from types import SimpleNamespace

from isovar import RNAFeature, RNASamplingGeometry, RNASamplingProfile, measure_rna_feature
from isovar.rna_path_linkage import OriginalPathMatch
from mhctools import Prediction
import numpy as np
import pandas as pd
import pytest

from vaxrank.allele_evidence import (
    AllelePolicy,
    apply_attribution,
    attribute_frame,
)
from vaxrank.allele_validation import validate_prediction_frame
from vaxrank.candidate_epitope import CandidateEpitope
from vaxrank.combined_score_dsl import (
    evaluate_combined_score,
    parse_combined_score_expr,
)
from vaxrank.core_logic import (
    select_vaccine_peptides_across_fragments,
    vaccine_peptides_from_epitopes,
)
from vaxrank.epitope_config import EpitopeConfig
from vaxrank.epitope_dsl import (
    canonicalize_default_methods,
    resolve_default_methods,
    validate_default_methods,
)
from vaxrank.epitope_logic import (
    EpitopePredictionRequest,
    IncompatibleCandidateModelError,
    filter_surviving_predictions,
    assemble_candidate_epitopes,
    index_wt_predictions,
    predict_epitopes_batch,
    score_prediction_frame,
)
from vaxrank.mutant_protein_fragment import MutantProteinFragment
from vaxrank.ranking import is_near_best_score, rank_constructs
from vaxrank.rna_support import RNAFeatureEvidence
from vaxrank.shared_sequence_rna import compute_shared_sequence_rna_unions
from vaxrank.vaccine_antigen import (
    ATTESTATION_ADMITTED,
    AminoAcidInterval,
    SelfReferenceMatch,
    TargetableMask,
    TumorSpecificityAttestation,
    VaccineAntigen,
)
from vaxrank.vaccine_config import VaccineConfig
from vaxrank.vaccine_peptide import VaccinePeptide
from vaxrank.window_selection import select_source_windows


def _admitted_antigen(
    seq: str = "AAAASIINFEKLAAA",
    *,
    source_identifier: str = "src1",
    gene_name: str = "GENE1",
    gene_id: str = "ENSG00000141510",
    target_start: int = 4,
    target_end: int = 12,
    rna_support=(),
) -> VaccineAntigen:
    return VaccineAntigen(
        kind="mutation",
        amino_acids=seq,
        targetable_mask=TargetableMask((AminoAcidInterval(target_start, target_end),)),
        tumor_specificity=TumorSpecificityAttestation(
            status=ATTESTATION_ADMITTED,
            evidence_kind="test",
            evidence_source="offline fixture",
        ),
        source_identifier=source_identifier,
        gene_name=gene_name,
        gene_id=gene_id,
        rna_support=rna_support,
    )


def _dummy_predictor(alleles=("HLA-A*02:01", "HLA-B*07:02"), kind_support=None):
    return SimpleNamespace(
        models=(SimpleNamespace(alleles=list(alleles)),),
        kind_support=kind_support,
    )


def _dummy_fragment(
    seq: str = "AAAASIINFEKLAAA",
    mut_start: int = 4,
    mut_end: int = 5,
    n_alt: int = 10,
) -> MutantProteinFragment:
    return MutantProteinFragment(
        variant=SimpleNamespace(short_description="chr1 g.1A>T", genome=None),
        gene_name="GENE1",
        amino_acids=seq,
        mutant_amino_acid_start_offset=mut_start,
        mutant_amino_acid_end_offset=mut_end,
        n_overlapping_reads=n_alt,
        n_alt_reads=n_alt,
        n_ref_reads=0,
        n_alt_reads_supporting_protein_sequence=n_alt,
        supporting_reference_transcripts=[],
    )


def _make_epitope(
    seq: str = "SIINFEKL",
    source: str = "AAAASIINFEKLAAA",
    offset: int = 4,
    score: float = 0.8,
    allele: str = "HLA-A*02:01",
) -> CandidateEpitope:
    pred = Prediction(
        kind="pMHC_affinity",
        predictor_name="mhcflurry",
        predictor_version="2.1.1",
        allele=allele,
        peptide=seq,
        value=25.0,
        score=score,
        percentile_rank=0.5,
    )
    return CandidateEpitope(
        sequence=seq,
        source_sequence=source,
        offset=offset,
        predictions=(pred,),
        overlaps_mutation=True,
        overlaps_targetable=True,
        occurs_in_reference=False,
        occurs_in_non_CTA_reference=False,
        self_reference_match=SelfReferenceMatch(
            seq, False, "mutation", source_provenance_complete=True
        ),
        per_allele_scores={allele: score},
        patient_alleles=(allele,),
    )


def _rna_measurement(feature_id: str, read_indices: tuple[int, ...]) -> dict:
    profile = RNASamplingProfile(
        "original-library",
        (RNASamplingGeometry(((0, 45), (55, 100)), 120),),
        2_000_000,
        1_000_000,
        "whole_library",
    )
    feature = RNAFeature(
        feature_id,
        "path-" + feature_id,
        ((100, 130),),
        "coding_interval",
        fragment_mode="union",
    )
    matches = [
        OriginalPathMatch(("RG", f"q{i}", 0), f"p-{feature_id}-{i}", 80, 160)
        for i in read_indices
    ]
    return measure_rna_feature(
        feature,
        matches,
        evidence_scope=("S1", "rna1"),
        profile=profile,
    )


# ---------------------------------------------------------------------------
# #1217: default_versions forwarded into EvalContext for multi-version frames
# ---------------------------------------------------------------------------


def test_score_prediction_frame_and_batch_disambiguate_multi_version_frames():
    antigen = _admitted_antigen()
    df = pd.DataFrame([
        dict(
            source_sequence_name="src1",
            peptide="SIINFEKL",
            peptide_offset=4,
            peptide_length=8,
            allele="HLA-A*02:01",
            kind="pMHC_affinity",
            prediction_method_name="mhcflurry",
            predictor_version="2.0.0",
            value=400.0,
            affinity=400.0,
            score=0.2,
            percentile_rank=3.0,
        ),
        dict(
            source_sequence_name="src1",
            peptide="SIINFEKL",
            peptide_offset=4,
            peptide_length=8,
            allele="HLA-A*02:01",
            kind="pMHC_affinity",
            prediction_method_name="mhcflurry",
            predictor_version="2.1.1",
            value=20.0,
            affinity=20.0,
            score=0.9,
            percentile_rank=0.2,
        ),
    ])
    cfg = EpitopeConfig(
        score_expr="affinity['mhcflurry'].score",
        min_epitope_score=0.0,
    )
    scored = score_prediction_frame(
        df,
        topiary_predictor=_dummy_predictor(("HLA-A*02:01",)),
        antigen=antigen,
        source_name="src1",
        epitope_config=cfg,
        genome=None,
    )
    assert scored is not None
    # Newest version (2.1.1) score 0.9 wins unqualified reference without Ambiguous crash
    assert scored.score_series.loc[("src1", "SIINFEKL", 4, "HLA-A*02:01")] == pytest.approx(0.9)

    # Also exercise predict_epitopes_batch vectorized scoring path with 2 requests
    class _StubBatchPredictor:
        models = (SimpleNamespace(alleles=["HLA-A*02:01"]),)
        kind_support = None

        def predict_from_named_sequences(self, name_to_seq):
            rows = []
            for name in name_to_seq:
                for ver, val, sc in (("2.0.0", 400.0, 0.2), ("2.1.1", 20.0, 0.9)):
                    rows.append(dict(
                        source_sequence_name=name,
                        peptide="SIINFEKL",
                        peptide_offset=4,
                        peptide_length=8,
                        allele="HLA-A*02:01",
                        kind="pMHC_affinity",
                        prediction_method_name="mhcflurry",
                        predictor_version=ver,
                        value=val,
                        affinity=val,
                        score=sc,
                        percentile_rank=0.5,
                    ))
            return pd.DataFrame(rows)

    reqs = [
        EpitopePredictionRequest(antigen=_admitted_antigen("AAAASIINFEKLAAA", source_identifier="s1")),
        EpitopePredictionRequest(antigen=_admitted_antigen("CCCASIINFEKLCCC", source_identifier="s2")),
    ]
    from topiary import TopiaryPredictor

    class _BatchTopiary(TopiaryPredictor):
        def __init__(self):
            self.models = (SimpleNamespace(alleles=["HLA-A*02:01"]),)
            self._kind_support_val = None

        @property
        def kind_support(self):
            return None

        def predict_from_named_sequences(self, name_to_seq):
            return _StubBatchPredictor().predict_from_named_sequences(name_to_seq)

    batch_out = predict_epitopes_batch(_BatchTopiary(), reqs, epitope_config=cfg)
    assert len(batch_out) == 2
    assert batch_out[0][0].per_allele_scores["HLA-A*02:01"] == pytest.approx(0.9)
    assert batch_out[1][0].per_allele_scores["HLA-A*02:01"] == pytest.approx(0.9)


# ---------------------------------------------------------------------------
# #1220 & #1224: Allele-free immunogenicity attribution & default_versions ranking
# ---------------------------------------------------------------------------


def test_allele_free_immunogenicity_obeys_policy_and_respects_default_versions():
    # #1220: Calis (immunogenicity, mhc_dependence="none", allele="") must be attributed
    # under top:1 policy instead of being ignored because KIND_MHC_DEPENDENCE["immunogenicity"]
    # is "single_allele".
    # #1224: Stale mhcflurry 1.0.0 scoring HLA-B*07:02 better must NOT beat newer 2.1.1
    # scoring HLA-A*02:01 better.
    df = pd.DataFrame([
        dict(
            source_sequence_name="src1",
            peptide="SIINFEKL",
            peptide_offset=4,
            peptide_length=8,
            allele="HLA-B*07:02",
            kind="pMHC_affinity",
            prediction_method_name="mhcflurry",
            predictor_version="1.0.0",
            value=5.0,
            score=0.98,
        ),
        dict(
            source_sequence_name="src1",
            peptide="SIINFEKL",
            peptide_offset=4,
            peptide_length=8,
            allele="HLA-A*02:01",
            kind="pMHC_affinity",
            prediction_method_name="mhcflurry",
            predictor_version="2.1.1",
            value=15.0,
            score=0.90,
        ),
        dict(
            source_sequence_name="src1",
            peptide="SIINFEKL",
            peptide_offset=4,
            peptide_length=8,
            allele="HLA-B*07:02",
            kind="pMHC_affinity",
            prediction_method_name="mhcflurry",
            predictor_version="2.1.1",
            value=250.0,
            score=0.40,
        ),
        dict(
            source_sequence_name="src1",
            peptide="SIINFEKL",
            peptide_offset=4,
            peptide_length=8,
            allele="",
            kind="immunogenicity",
            prediction_method_name="calis",
            predictor_version="1.0",
            value=0.75,
            score=0.75,
        ),
    ])
    policy = AllelePolicy.parse("top:1")
    group_cols = ["source_sequence_name", "peptide", "peptide_offset", "allele"]
    attributions = attribute_frame(
        df,
        policy,
        genotype=("HLA-A*02:01", "HLA-B*07:02"),
        group_columns=group_cols,
    )
    key = ("src1", "SIINFEKL", 4)
    assert key in attributions
    assert [a.allele for a in attributions[key]] == ["HLA-A*02:01"]

    rewritten = apply_attribution(df, attributions, policy, group_columns=group_cols)
    calis_rows = rewritten[rewritten["prediction_method_name"] == "calis"]
    assert calis_rows["allele"].tolist() == ["HLA-A*02:01"]


# ---------------------------------------------------------------------------
# #1222: resolve_default_methods canonicalizes Topiary kind aliases
# ---------------------------------------------------------------------------


def test_resolve_default_methods_canonicalizes_aliases_and_rejects_conflicts():
    df = pd.DataFrame([
        dict(
            source_sequence_name="src1",
            peptide="SIINFEKL",
            peptide_offset=4,
            peptide_length=8,
            allele="HLA-A*02:01",
            kind="pMHC_affinity",
            prediction_method_name="mhcflurry",
            predictor_version="2.1.1",
            value=50.0,
            score=0.8,
        ),
        dict(
            source_sequence_name="src1",
            peptide="SIINFEKL",
            peptide_offset=4,
            peptide_length=8,
            allele="HLA-A*02:01",
            kind="pMHC_affinity",
            prediction_method_name="netmhcpan",
            predictor_version="4.1",
            value=60.0,
            score=0.75,
        ),
    ])
    cfg = EpitopeConfig(default_methods={"affinity": "netmhcpan"})
    validate_default_methods(cfg, df)
    resolved = resolve_default_methods(cfg, df)
    assert resolved == {"pMHC_affinity": "netmhcpan"}

    conflict_cfg = EpitopeConfig(
        default_methods={"affinity": "netmhcpan", "pMHC_affinity": "mhcflurry"}
    )
    with pytest.raises(ValueError, match="Conflicting default_methods"):
        canonicalize_default_methods(conflict_cfg.default_methods)
    with pytest.raises(ValueError, match="Conflicting default_methods"):
        validate_default_methods(conflict_cfg, df)


# ---------------------------------------------------------------------------
# #1223: Near-best score filter handles negative scores and zero best cleanly
# ---------------------------------------------------------------------------


def test_near_best_score_handles_negative_and_zero_best_scores():
    # Negative best score: -101 is far worse than -1 and must be rejected
    assert is_near_best_score(-1.0, -1.0, 0.99) is True
    assert is_near_best_score(-1.005, -1.0, 0.99) is True
    assert is_near_best_score(-101.0, -1.0, 0.99) is False

    # Zero best score: -100 is far worse than 0.0 and must be rejected
    assert is_near_best_score(0.0, 0.0, 0.99) is True
    assert is_near_best_score(-100.0, 0.0, 0.99) is False

    # Verify select_vaccine_peptides_across_fragments & select_source_windows enforce it
    frag = _dummy_fragment("AAAASIINFEKLAAA", 4, 5, n_alt=10)
    ep = _make_epitope(score=1.0)
    vp_zero = VaccinePeptide(
        mutant_protein_fragment=frag,
        epitopes=[ep],
        combined_score_expr="target_epitope_score - 1.0",
        window_selection_audit={"parent_window": {"sequence": "AAAASIINFEKLAAA", "start": 0, "end": 15}},
    )
    vp_neg = VaccinePeptide(
        mutant_protein_fragment=frag,
        epitopes=[ep],
        combined_score_expr="target_epitope_score - 101.0",
        window_selection_audit={"parent_window": {"sequence": "AAAASIINFEKLAAA", "start": 0, "end": 15}},
    )
    assert vp_zero.combined_score == pytest.approx(0.0)
    assert vp_neg.combined_score == pytest.approx(-100.0)

    chosen = select_vaccine_peptides_across_fragments(
        [[vp_neg], [vp_zero]],
        max_vaccine_peptides_per_variant=2,
    )
    assert [vp.combined_score for vp in chosen] == [pytest.approx(0.0)]

    chosen_win = select_source_windows([vp_neg, vp_zero], limit=1, score_fraction=0.99)
    assert [vp.combined_score for vp in chosen_win] == [pytest.approx(0.0)]


# ---------------------------------------------------------------------------
# #1225: NaN/None in allele & predictor_version preserve companions & WT lookups
# ---------------------------------------------------------------------------


def test_nan_allele_preserves_companion_and_nan_version_matches_wt_comparator():
    antigen = _admitted_antigen("AAAASIINFEKLAAA")
    df = pd.DataFrame([
        dict(
            source_sequence_name="src1",
            peptide="SIINFEKL",
            peptide_offset=4,
            peptide_length=8,
            allele="HLA-A*02:01",
            kind="pMHC_affinity",
            prediction_method_name="mhcflurry",
            predictor_version=np.nan,
            value=20.0,
            affinity=20.0,
            score=0.9,
            percentile_rank=0.2,
        ),
        dict(
            source_sequence_name="src1",
            peptide="SIINFEKL",
            peptide_offset=4,
            peptide_length=8,
            allele=np.nan,
            kind="antigen_processing",
            prediction_method_name="mhcflurry",
            predictor_version=np.nan,
            value=0.7,
            affinity=np.nan,
            score=0.7,
            percentile_rank=np.nan,
        ),
    ])
    score_series = pd.Series(
        {("src1", "SIINFEKL", 4, "HLA-A*02:01"): 0.9},
        dtype=float,
    )
    kept, total, dropped = filter_surviving_predictions(df, score_series, min_score=0.5)
    assert total == 2
    assert dropped == 0
    assert len(kept) == 2

    wt_df = pd.DataFrame([
        dict(
            source_sequence_name="SIINFEKL",
            peptide="SIINFEKA",
            allele="HLA-A*02:01",
            kind="pMHC_affinity",
            prediction_method_name="mhcflurry",
            predictor_version=np.nan,
            value=500.0,
            affinity=500.0,
            score=0.1,
            percentile_rank=5.0,
        )
    ])
    wt_indexed = index_wt_predictions(wt_df)
    assert ("SIINFEKL", "HLA-A*02:01", "pMHC_affinity", "mhcflurry", "") in wt_indexed

    scored = SimpleNamespace(
        antigen=antigen,
        source_name="src1",
        source_class="mutation",
        protein_fragment=_dummy_fragment("AAAASIINFEKLAAA"),
        predictions_df=kept,
        allele_attributions={},
        score_series=score_series,
        reference_proteome=None,
        non_cta_reference_proteome=None,
        antigen_self_matches={
            "SIINFEKL": SelfReferenceMatch(
                "SIINFEKL", False, "mutation", source_provenance_complete=True
            )
        },
        min_peptide_length=8,
        wt_peptides={"SIINFEKL": "SIINFEKA"},
        valid_wt_peptides={"SIINFEKL": "SIINFEKA"},
        occurs_in_reference_map={"SIINFEKL": False},
        occurs_in_non_cta_reference_map={"SIINFEKL": False},
        total_prediction_rows=2,
        prefiltered_low_scoring_rows=0,
    )
    epitopes = assemble_candidate_epitopes(
        scored,
        wt_indexed,
        topiary_predictor=_dummy_predictor(("HLA-A*02:01",)),
        epitope_config=EpitopeConfig(min_epitope_score=0.5),
    )
    assert len(epitopes) == 1
    kinds = {p.kind for p in epitopes[0].predictions_flat()}
    assert kinds == {"pMHC_affinity", "antigen_processing"}
    assert epitopes[0].wt is not None
    assert epitopes[0].wt.sequence == "SIINFEKA"


# ---------------------------------------------------------------------------
# #1226: NaN source_prediction_mhc_dependence & non-primitive cache tokens
# ---------------------------------------------------------------------------


def test_validate_prediction_frame_ignores_nan_src_dep_and_does_not_collapse_non_primitives():
    # Concatenated frame: row 0 has source_prediction_mhc_dependence="none",
    # row 1 has NaN source_prediction_mhc_dependence + mhc_dependence="none" (valid allele="")
    df_ok = pd.DataFrame([
        dict(
            kind="immunogenicity",
            allele="",
            prediction_method_name="custom_imm",
            source_prediction_mhc_dependence="none",
            mhc_dependence=np.nan,
            peptide="SIINFEKL",
        ),
        dict(
            kind="immunogenicity",
            allele="",
            prediction_method_name="custom_imm_2",
            source_prediction_mhc_dependence=np.nan,
            mhc_dependence="none",
            peptide="SIINFEKL",
        ),
    ])
    validate_prediction_frame(df_ok, "concat_test")

    # Non-primitive hashable tokens (pd.Timestamp) must NOT collide with None in cache
    df_bad = pd.DataFrame([
        dict(
            kind="antigen_processing",
            allele=None,
            prediction_method_name="mhcflurry",
            peptide="SIINFEKL",
        ),
        dict(
            kind="antigen_processing",
            allele=pd.Timestamp("2025-01-01"),
            prediction_method_name="mhcflurry",
            peptide="SIINFEKL",
        ),
    ])
    with pytest.raises(ValueError, match="invalid allele"):
        validate_prediction_frame(df_bad, "timestamp_test")


# ---------------------------------------------------------------------------
# #1227 & #1229: Retained antigen.rna_support & short-fragment enumerate_lengths
# ---------------------------------------------------------------------------


def test_vaccine_peptides_from_epitopes_preserves_rna_support_and_dedups_short_lengths():
    measurement = _rna_measurement("feat1", (1, 2))
    ev = RNAFeatureEvidence(measurement=measurement, scope="event")
    frag = _dummy_fragment("AAAASIINFEKLAAA", mut_start=4, mut_end=5, n_alt=10)
    retained_antigen = replace(
        VaccineAntigen.from_mutant_protein_fragment(frag),
        rna_support=(ev,),
    )
    ep = _make_epitope(seq="SIINFEKL", source=frag.amino_acids, offset=4, score=0.9)

    # #1227: retained antigen.rna_support must survive window creation
    # #1229: 15-aa fragment with min=15, max=25 and enumerate_lengths=True yields 1 window, not 11
    cfg = VaccineConfig(
        preferred_peptide_length=25,
        min_peptide_length=15,
        max_peptide_length=25,
        window_selection={"enumerate_lengths": True},
        max_windows_per_antigen_source=None,
    )
    vps = vaccine_peptides_from_epitopes(
        variant=frag.variant,
        long_protein_fragment=frag,
        epitopes=[ep],
        vaccine_config=cfg,
        antigen=retained_antigen,
    )
    assert len(vps) == 1
    assert vps[0].antigen.rna_support == (ev,)
    # window_selection_audit['alternatives'] reflects only 1 candidate window (no 11x duplicate!)
    assert len(vps[0].window_selection_audit["alternatives"]) == 1


# ---------------------------------------------------------------------------
# #1228: NaN combined_score rejected in DSL & handled safely in rank_constructs
# ---------------------------------------------------------------------------


def test_nan_combined_score_rejected_and_does_not_corrupt_rank_constructs():
    frag = _dummy_fragment("AAAASIINFEKLAAA", mut_start=4, mut_end=5, n_alt=10)
    vp = VaccinePeptide(mutant_protein_fragment=frag, epitopes=[_make_epitope(score=1.0)])
    # DSL expression producing non-finite inf must raise ValueError
    tree = parse_combined_score_expr("exp(1000)")
    with pytest.raises(ValueError, match="non-finite|range error|overflow"):
        evaluate_combined_score(tree, vp)

    # Direct mock constructs with NaN combined_score must never invert finite ordering
    def _mock_vp(score, target_score=0.5):
        return SimpleNamespace(
            combined_score=score,
            target_epitope_score=target_score,
            mutant_protein_fragment=None,
        )

    entries = [
        ("low", [_mock_vp(1.0)]),
        ("nan_entry", [_mock_vp(float("nan"))]),
        ("high", [_mock_vp(100.0)]),
        ("empty", []),
    ]
    ranked = rank_constructs(entries)
    assert [name for name, _ in ranked] == ["high", "low", "nan_entry", "empty"]


# ---------------------------------------------------------------------------
# #1230: predict_epitopes_batch validates every distinct host_taxon_id
# ---------------------------------------------------------------------------


def test_predict_epitopes_batch_validates_all_distinct_host_taxa():
    from pyensembl import EnsemblRelease

    human_genome = EnsemblRelease(102, species="human")
    mouse_genome = EnsemblRelease(102, species="mouse")

    # Stub human-only model (host_taxon_id = 9606)
    human_only_model = SimpleNamespace(
        alleles=["HLA-A*02:01"],
        _model=SimpleNamespace(host_taxon_id=9606),
        supported_kinds=("foreignness",),
    )

    reqs = [
        EpitopePredictionRequest(
            antigen=_admitted_antigen("AAAASIINFEKLAAA", source_identifier="h1"),
            genome=human_genome,
        ),
        EpitopePredictionRequest(
            antigen=_admitted_antigen("CCCASIINFEKLCCC", source_identifier="m1"),
            genome=mouse_genome,
        ),
    ]
    with pytest.raises(IncompatibleCandidateModelError, match="host taxon 10090"):
        predict_epitopes_batch(human_only_model, reqs)


# ---------------------------------------------------------------------------
# #1231: compute_shared_sequence_rna_unions produces order-invariant union_id
# ---------------------------------------------------------------------------


def test_shared_sequence_rna_union_id_is_invariant_to_input_order():
    m1 = _rna_measurement("f1", (1, 2))
    m2 = _rna_measurement("f2", (2, 3))
    ag_a = _admitted_antigen(
        "AAAASIINFEKLAAA",
        source_identifier="gene_a",
        gene_name="GA",
        gene_id="ENSG00000000001",
        rna_support=(RNAFeatureEvidence(measurement=m1, scope="event"),),
    )
    ag_b = _admitted_antigen(
        "AAAASIINFEKLAAA",
        source_identifier="gene_b",
        gene_name="GB",
        gene_id="ENSG00000000002",
        rna_support=(RNAFeatureEvidence(measurement=m2, scope="event"),),
    )
    u_ab = compute_shared_sequence_rna_unions([ag_a, ag_b])
    u_ba = compute_shared_sequence_rna_unions([ag_b, ag_a])
    assert len(u_ab) == 1
    assert u_ab[0]["union_id"] == u_ba[0]["union_id"]
    assert u_ab == u_ba


def test_select_near_best_ignores_leading_nan_and_handles_negative_best():
    from vaxrank.ranking import select_near_best

    items = [("nan_first", float("nan")), ("high", 10.0), ("near", 9.95), ("low", 1.0)]
    kept = select_near_best(items, lambda item: item[1], 0.99)
    assert [name for name, _ in kept] == ["high", "near"]

    neg_items = [("nan_first", float("nan")), ("best_neg", -10.0), ("worse_neg", -50.0)]
    kept_neg = select_near_best(neg_items, lambda item: item[1], 0.99)
    assert [name for name, _ in kept_neg] == ["best_neg"]

    all_nan = [("a", float("nan")), ("b", float("nan"))]
    assert select_near_best(all_nan, lambda item: item[1], 0.99) == all_nan
