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

"""Regression tests for openvax/vaxrank#1350 and #1376:
standardized 4-quantity abundance vocabulary with explicit ln_/log2_/linear_
translation efficiency scales, protein_synthesis_rate naming, and uncompressed
inv_rank/odds synthesis scoring across Vaxrank.
"""

from dataclasses import dataclass
import math

import msgspec
import numpy as np
import pandas as pd
import pytest
from mhctools.base_predictor import BasePredictor
from mhctools.pred import PeptideResult, Prediction
from topiary import TopiaryResult
from varcode import Variant

import vaxrank
from vaxrank.candidate_epitope import CandidateEpitope
from vaxrank.cli.entry_point import run_cli
from vaxrank.combined_score_dsl import evaluate_combined_score, parse_combined_score_expr
from vaxrank.config.loader import extract_epitope_config_kwargs, load_vaxrank_config
from vaxrank.config.policies import list_policies, show_policy
from vaxrank.core_logic import ranked_vaccine_peptides
from vaxrank.epitope_config import EpitopeConfig
from vaxrank.epitope_dsl import (
    attach_per_allele_scores,
    score_predictions,
    validate_dsl_against_predictions,
)
from vaxrank.epitope_io import _expression_report_fields
from vaxrank.epitope_logic import EpitopePredictionRequest, predict_epitopes, predict_epitopes_batch
from vaxrank.external_input import _lens_source_metadata
from vaxrank.mutant_protein_fragment import MutantProteinFragment
from vaxrank.protein_synthesis import (
    ABUNDANCE_VOCABULARY_COLUMNS,
    ALT_PROTEIN_SYNTHESIS_RATE_COLUMN,
    ALT_TPM_COLUMN,
    CANONICAL_PEPTIDE_ABUNDANCE_COLUMNS,
    DEFAULT_TRANSLATION_EFFICIENCY_ALPHA,
    LINEAR_MEAN_RIBOSOME_LOAD_UNITS,
    LINEAR_TRANSLATION_RATE_UNITS,
    LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS,
    LN_TRANSLATION_EFFICIENCY_COLUMN,
    LN_TRANSLATION_EFFICIENCY_RESIDUAL_COLUMN,
    LN_TRANSLATION_EFFICIENCY_UNITS,
    LOG2_TRANSLATION_EFFICIENCY_COLUMN,
    LOG2_TRANSLATION_EFFICIENCY_UNITS,
    PEPTIDE_TPM_COLUMN,
    PROTEIN_ABUNDANCE_COLUMN,
    PROTEIN_SYNTHESIS_RATE_COLUMN,
    RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN,
    RELATIVE_TRANSLATION_WEIGHT_COLUMN,
    TRANSLATION_RATE_COLUMN,
    ProteinSynthesisAnnotator,
    attach_protein_synthesis_rate,
    chain_annotators,
    load_orfdata_translation_table,
    load_peptide_abundance_table,
    predict_protein_synthesis_rate,
    protein_synthesis_epitope_config,
    protein_synthesis_vaccine_config,
    resolve_antigen_peptide_transcripts,
)
from vaxrank.vaccine_antigen import (
    ANTIGEN_KIND_CTA,
    AminoAcidInterval,
    TargetableMask,
    TumorSpecificityAttestation,
    VaccineAntigen,
)
from vaxrank.vaccine_peptide import VaccinePeptide


@dataclass(frozen=True)
class _FakeTranscript:
    id: str
    biotype: str = "protein_coding"
    gene_id: str = "ENSG00000157764"
    gene_name: str = "BRAF"
    name: str = "BRAF-201"
    contig: str = "1"
    start: int = 1
    end: int = 1000
    strand: str = "+"
    on_backward_strand: bool = False
    exons: tuple = ()
    protein_sequence: str | None = None
    coding_sequence: str | None = None
    sequence: str = ""
    support_level: int | None = 1
    complete: bool = False

    @property
    def is_protein_coding(self) -> bool:
        return self.biotype == "protein_coding"


class _StubPresentationPredictor(BasePredictor):
    """Minimal real mhctools BasePredictor returning deterministic pMHC_presentation rows."""

    supported_kinds = ("pMHC_presentation",)
    predictor_version = "2.5.45"

    def __init__(self, rows_by_peptide: dict[str, list[dict]]):
        self.rows_by_peptide = rows_by_peptide
        alleles = sorted({
            r["allele"]
            for rows in rows_by_peptide.values()
            for r in rows
            if r.get("allele")
        })
        lengths = sorted({len(pep) for pep in rows_by_peptide})
        super().__init__(alleles=alleles, default_peptide_lengths=lengths)

    def kind_support(self):
        return {
            "pMHC_presentation": {"mhc_dependence": "single_allele", "mhc_class": "I"},
        }

    def predict(self, peptides, n_flanks=None, c_flanks=None):
        results = []
        for pep in peptides:
            entries = self.rows_by_peptide.get(pep, ())
            preds = tuple(
                Prediction(
                    kind=entry.get("kind", "pMHC_presentation"),
                    predictor_name=entry.get("method", "mhcflurry"),
                    predictor_version=entry.get("version", "2.5.45"),
                    allele=entry["allele"],
                    peptide=pep,
                    score=entry["score"],
                    percentile_rank=entry["rank"],
                )
                for entry in entries
            )
            results.append(PeptideResult(preds))
        return results


def _fragment(
    amino_acids: str = "AAASIINFEKLGGG",
    *,
    gene_name: str = "BRAF",
    mut_start: int = 3,
    mut_end: int = 11,
    transcripts=(),
    n_alt_reads: int = 10,
    n_overlapping_reads: int = 20,
    variant_pos: int = 100,
):
    return MutantProteinFragment(
        variant=Variant(contig="1", start=variant_pos, ref="A", alt="G"),
        gene_name=gene_name,
        amino_acids=amino_acids,
        mutant_amino_acid_start_offset=mut_start,
        mutant_amino_acid_end_offset=mut_end,
        supporting_reference_transcripts=list(transcripts),
        n_overlapping_reads=n_overlapping_reads,
        n_alt_reads=n_alt_reads,
        n_ref_reads=max(0, n_overlapping_reads - n_alt_reads),
        n_alt_reads_supporting_protein_sequence=n_alt_reads,
    )


def _candidate_epitope(
    peptide: str,
    *,
    source_sequence: str,
    offset: int,
    prediction_id: str,
    predictions: list[Prediction],
) -> CandidateEpitope:
    alleles = tuple(sorted({p.allele for p in predictions if p.allele}))
    return CandidateEpitope(
        sequence=peptide,
        source_sequence=source_sequence,
        offset=offset,
        source_name=prediction_id,
        prediction_id=prediction_id,
        predictions=tuple(predictions),
        patient_alleles=alleles,
        overlaps_mutation=True,
        overlaps_targetable=True,
        occurs_in_reference=False,
        occurs_in_non_CTA_reference=False,
    )


def test_public_exports_and_four_quantity_vocabulary():
    from vaxrank import protein_synthesis as ps

    assert ps.PEPTIDE_TPM_COLUMN == PEPTIDE_TPM_COLUMN == "peptide_tpm"
    assert ps.ALT_TPM_COLUMN == ALT_TPM_COLUMN == "alt_tpm"
    assert ps.TRANSLATION_RATE_COLUMN == TRANSLATION_RATE_COLUMN == "translation_rate"
    assert (
        ps.LOG2_TRANSLATION_EFFICIENCY_COLUMN
        == LOG2_TRANSLATION_EFFICIENCY_COLUMN
        == "log2_translation_efficiency"
    )
    assert (
        ps.LN_TRANSLATION_EFFICIENCY_COLUMN
        == LN_TRANSLATION_EFFICIENCY_COLUMN
        == "ln_translation_efficiency"
    )
    assert (
        ps.LN_TRANSLATION_EFFICIENCY_RESIDUAL_COLUMN
        == LN_TRANSLATION_EFFICIENCY_RESIDUAL_COLUMN
        == "ln_translation_efficiency_residual"
    )
    assert (
        ps.RELATIVE_TRANSLATION_WEIGHT_COLUMN
        == RELATIVE_TRANSLATION_WEIGHT_COLUMN
        == "relative_translation_weight"
    )
    assert (
        ps.PROTEIN_SYNTHESIS_RATE_COLUMN
        == PROTEIN_SYNTHESIS_RATE_COLUMN
        == "protein_synthesis_rate"
    )
    assert (
        ps.ALT_PROTEIN_SYNTHESIS_RATE_COLUMN
        == ALT_PROTEIN_SYNTHESIS_RATE_COLUMN
        == "alt_protein_synthesis_rate"
    )
    assert (
        ps.RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN
        == RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN
        == "relative_protein_synthesis_rate"
    )
    assert ps.PROTEIN_ABUNDANCE_COLUMN == PROTEIN_ABUNDANCE_COLUMN == "protein_abundance"
    assert (
        ps.LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS
        == LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS
        == "ln_compositional_regression_residual"
    )
    assert (
        ps.LN_TRANSLATION_EFFICIENCY_UNITS
        == LN_TRANSLATION_EFFICIENCY_UNITS
        == "ln_translation_efficiency"
    )
    assert (
        ps.LOG2_TRANSLATION_EFFICIENCY_UNITS
        == LOG2_TRANSLATION_EFFICIENCY_UNITS
        == "log2_translation_efficiency"
    )
    assert (
        ps.LINEAR_TRANSLATION_RATE_UNITS
        == LINEAR_TRANSLATION_RATE_UNITS
        == "linear_translation_rate"
    )
    assert (
        ps.LINEAR_MEAN_RIBOSOME_LOAD_UNITS
        == LINEAR_MEAN_RIBOSOME_LOAD_UNITS
        == "linear_mean_ribosome_load"
    )
    assert ps.DEFAULT_TRANSLATION_EFFICIENCY_ALPHA == DEFAULT_TRANSLATION_EFFICIENCY_ALPHA == 1.0
    assert ps.predict_protein_synthesis_rate is predict_protein_synthesis_rate
    assert ps.attach_protein_synthesis_rate is attach_protein_synthesis_rate
    assert ps.load_orfdata_translation_table is load_orfdata_translation_table
    assert "PEPTIDE_TPM_COLUMN" not in vaxrank.__all__
    for col in CANONICAL_PEPTIDE_ABUNDANCE_COLUMNS:
        assert col in ABUNDANCE_VOCABULARY_COLUMNS

    # Clean replacement without legacy abbreviated TE or un-suffixed synthesis shims.
    for removed in (
        "PREDICTED_TE_COLUMN",
        "TE_RESIDUAL_COLUMN",
        "LOG2_TE_UNITS",
        "LINEAR_RATE_UNITS",
        "COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS",
        "DEFAULT_TE_ALPHA",
        "PROTEIN_SYNTHESIS_COLUMN",
        "ALT_PROTEIN_SYNTHESIS_COLUMN",
        "RELATIVE_PROTEIN_SYNTHESIS_COLUMN",
        "compute_protein_synthesis",
        "attach_protein_synthesis",
        "load_orfdata_translation_rate",
    ):
        assert not hasattr(vaxrank, removed)


def test_rna_plus_translation_rate_paralog_sum_and_noncoding_exclusion():
    """Paralog-shared coding transcripts sum TPM * 2^(alpha * log2_te) while excluding NMD/retained_intron."""
    pt = pd.DataFrame([
        {"peptide": "YEFLWGPRAL", "transcript_id": "ENST00000370275.4", "transcript_biotype": "protein_coding"},
        {"peptide": "YEFLWGPRAL", "transcript_id": "ENST00000370276.2", "transcript_biotype": "protein_coding"},
        {"peptide": "YEFLWGPRAL", "transcript_id": "ENST00000999999.1", "transcript_biotype": "retained_intron"},
        {"peptide": "YEFLWGPRAL", "transcript_id": "ENST00000888888.1", "transcript_biotype": "nonsense_mediated_decay"},
    ])
    tx_tpm = {
        "ENST00000370275.4": 20.0,
        "ENST00000370276.2": 10.0,
        "ENST00000999999.1": 500.0,
        "ENST00000888888.1": 300.0,
    }
    tx_log2_te = {
        "ENST00000370275.4": 1.0,   # 2^1 = 2.0x
        "ENST00000370276.2": -1.0,  # 2^-1 = 0.5x
    }
    # Bare {transcript_id: float} dicts require explicit translation_units.
    with pytest.raises(ValueError, match="translation_units"):
        predict_protein_synthesis_rate(pt, transcript_tpm=tx_tpm, transcript_translation=tx_log2_te)

    out = predict_protein_synthesis_rate(
        pt,
        transcript_tpm=tx_tpm,
        transcript_translation=tx_log2_te,
        translation_units=LOG2_TRANSLATION_EFFICIENCY_UNITS,
    )
    row = out.iloc[0]
    assert row[PEPTIDE_TPM_COLUMN] == pytest.approx(30.0)
    assert row[PROTEIN_SYNTHESIS_RATE_COLUMN] == pytest.approx(20.0 * 2.0 + 10.0 * 0.5)
    assert row[TRANSLATION_RATE_COLUMN] == pytest.approx(45.0 / 30.0)
    assert row["n_encoding_coding_transcripts"] == 2
    assert row["n_translation_matched_transcripts"] == 2
    assert row["n_translation_missing_transcripts"] == 0
    assert out.attrs["topiary_translation_efficiency_alpha"] == 1.0


def test_ln_translation_efficiency_and_linear_mean_ribosome_load_rejection():
    """ln_translation_efficiency uses exp(alpha * score); linear_mean_ribosome_load is rejected loudly."""
    pt = pd.DataFrame([
        {"peptide": "SIINFEKL", "transcript_id": "ENST00000100001.1", "transcript_biotype": "protein_coding"},
    ])
    tx_tpm = {"ENST00000100001.1": 10.0}
    ln_df = pd.DataFrame([
        {
            "transcript_id": "ENST00000100001.1",
            LN_TRANSLATION_EFFICIENCY_COLUMN: math.log(4.0),
        }
    ])
    # Untagged DataFrame with one canonical column infers ln_translation_efficiency automatically.
    out = predict_protein_synthesis_rate(
        pt,
        transcript_tpm=tx_tpm,
        transcript_translation=ln_df,
        alpha=0.5,
    )
    # exp(0.5 * ln(4.0)) = 2.0 -> 10.0 * 2.0 = 20.0.
    assert LN_TRANSLATION_EFFICIENCY_COLUMN in out.columns
    assert out.iloc[0][TRANSLATION_RATE_COLUMN] == pytest.approx(2.0)
    assert out.iloc[0][PROTEIN_SYNTHESIS_RATE_COLUMN] == pytest.approx(20.0)
    assert out.attrs["topiary_translation_efficiency_alpha"] == pytest.approx(0.5)
    assert out.attrs["units"] == LN_TRANSLATION_EFFICIENCY_UNITS

    # linear_mean_ribosome_load (and legacy mean_ribosome_load) must never be exponentiated.
    for mrl_units in (LINEAR_MEAN_RIBOSOME_LOAD_UNITS, "mean_ribosome_load"):
        with pytest.raises(ValueError, match="Mean Ribosome Load"):
            predict_protein_synthesis_rate(
                pt,
                transcript_tpm=tx_tpm,
                transcript_translation={"ENST00000100001.1": 3.2},
                translation_units=mrl_units,
            )


def test_orfdata_compositional_residual_uses_exp_and_stays_distinct_from_calibrated_rate():
    """orfdata ln_compositional_regression_residual tables use exp(score) -> relative_protein_synthesis_rate."""
    pt = pd.DataFrame([
        {"peptide": "SIINFEKL", "transcript_id": "ENST00000100001.1", "transcript_biotype": "protein_coding"},
        {"peptide": "SIINFEKL", "transcript_id": "ENST00000100002.1", "transcript_biotype": "protein_coding"},
    ])
    tx_tpm = {"ENST00000100001.1": 10.0, "ENST00000100002.1": 5.0}
    residuals = pd.DataFrame([
        {
            "transcript_id": "ENST00000100001.1",
            LN_TRANSLATION_EFFICIENCY_RESIDUAL_COLUMN: math.log(2.0),
            "units": LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS,
        },
        {
            "transcript_id": "ENST00000100002.1",
            LN_TRANSLATION_EFFICIENCY_RESIDUAL_COLUMN: 0.0,
            "units": LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS,
        },
    ])
    residuals.attrs["units"] = LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS

    # Reject overriding self-describing compositional residuals as log2 or linear translation rate.
    with pytest.raises(ValueError, match="ln_compositional_regression_residual"):
        predict_protein_synthesis_rate(
            pt,
            transcript_tpm=tx_tpm,
            transcript_translation=residuals,
            translation_units=LOG2_TRANSLATION_EFFICIENCY_UNITS,
        )
    with pytest.raises(ValueError, match="ln_compositional_regression_residual"):
        predict_protein_synthesis_rate(
            pt,
            transcript_tpm=tx_tpm,
            transcript_translation=residuals,
            translation_units=LINEAR_TRANSLATION_RATE_UNITS,
        )

    # Self-describing table dispatches automatically without specifying translation_units -> 10*2 + 5*1 = 25.0.
    out = predict_protein_synthesis_rate(pt, transcript_tpm=tx_tpm, transcript_translation=residuals)
    assert RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN in out.columns
    assert PROTEIN_SYNTHESIS_RATE_COLUMN not in out.columns
    assert out.iloc[0][PEPTIDE_TPM_COLUMN] == pytest.approx(15.0)
    assert out.iloc[0][RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN] == pytest.approx(25.0)
    assert out.attrs["units"] == LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS

    # Also accepts orfdata 0.85.x units="compositional_regression_residual" on read.
    orfdata_085_residuals = residuals.assign(units="compositional_regression_residual")
    orfdata_085_residuals.attrs = {"units": "compositional_regression_residual"}
    compat_out = predict_protein_synthesis_rate(
        pt, transcript_tpm=tx_tpm, transcript_translation=orfdata_085_residuals
    )
    assert compat_out.iloc[0][RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN] == pytest.approx(25.0)
    assert compat_out.attrs["units"] == LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS


def test_missing_canine_5utr_translation_rate_stays_neutral_in_rna_and_dna_only_modes():
    """Unannotated canine 5' UTR (NaN log2_translation_efficiency) stays neutral 1.0x in RNA and DNA-only modes."""
    dog_pt = pd.DataFrame([
        {"peptide": "KLLPTVAGV", "transcript_id": "ENSCAFT00845000001.1", "transcript_biotype": "protein_coding"},
        {"peptide": "RLQEDVNNL", "transcript_id": "ENSCAFT00845000002.1", "transcript_biotype": "protein_coding"},
    ])
    dog_tpm = {"ENSCAFT00845000001.1": 15.0, "ENSCAFT00845000002.1": 15.0}
    dog_log2_te = pd.DataFrame([
        {
            "transcript_id": "ENSCAFT00845000001.1",
            LOG2_TRANSLATION_EFFICIENCY_COLUMN: float("nan"),
            "unavailable_reason": "missing_5utr",
        },
        {
            "transcript_id": "ENSCAFT00845000002.1",
            LOG2_TRANSLATION_EFFICIENCY_COLUMN: 1.0,
            "unavailable_reason": pd.NA,
        },
    ])

    # RNA mode: missing log2_translation_efficiency stays NaN in translation_rate, contributes 1.0x to synthesis rate.
    rna_out = predict_protein_synthesis_rate(
        dog_pt, transcript_tpm=dog_tpm, transcript_translation=dog_log2_te
    )
    missing_row = rna_out.loc[rna_out["peptide"] == "KLLPTVAGV"].iloc[0]
    scored_row = rna_out.loc[rna_out["peptide"] == "RLQEDVNNL"].iloc[0]
    assert math.isnan(missing_row[TRANSLATION_RATE_COLUMN])
    assert missing_row["unavailable_reasons"] == "missing_5utr"
    assert missing_row[PROTEIN_SYNTHESIS_RATE_COLUMN] == pytest.approx(15.0)
    assert scored_row[PROTEIN_SYNTHESIS_RATE_COLUMN] == pytest.approx(30.0)
    assert missing_row["n_translation_missing_transcripts"] == 1
    assert scored_row["n_translation_matched_transcripts"] == 1

    # DNA-only mode: peptide_tpm and protein_synthesis_rate stay NaN; scoring uses fillna(1.0).
    dna_annotator = ProteinSynthesisAnnotator(
        peptide_transcripts=dog_pt,
        transcript_translation=dog_log2_te,
        compute_alt_synthesis=False,
    )
    stub = _StubPresentationPredictor({
        "KLLPTVAGV": [{"allele": "DLA-88*508:01", "score": 0.90, "rank": 0.2, "method": "mhcflurry"}],
        "RLQEDVNNL": [{"allele": "DLA-88*508:01", "score": 0.90, "rank": 0.2, "method": "mhcflurry"}],
    })
    frag = _fragment(amino_acids="AAAKLLPTVAGVMMRLQEDVNNLGG", mut_start=3, mut_end=23)
    dna_cfg = protein_synthesis_epitope_config(
        scoring="odds",
        presentation_methods="mhcflurry",
        dna_only=True,
    )
    epitopes = predict_epitopes(
        stub,
        protein_fragment=frag,
        epitope_config=dna_cfg,
        genome=None,
        annotate=dna_annotator,
    )
    by_pep = {e.sequence: e.per_allele_scores["DLA-88*508:01"] for e in epitopes}
    expected_odds = 0.90 / (1.0 - 0.90)
    # Canine DLA-88 is NOT HLA-C -> locus weight = 1.0; missing translation -> neutral 1.0; log2=1.0 -> 2.0x.
    assert by_pep["KLLPTVAGV"] == pytest.approx(expected_odds * 1.0)
    assert by_pep["RLQEDVNNL"] == pytest.approx(expected_odds * 2.0)

    # Even when translation_rate column is completely absent, FillMissing validation passes!
    no_te_frame = pd.DataFrame([{
        "prediction_id": "dog-1",
        "source_sequence_name": "dog-1",
        "peptide": "KLLPTVAGV",
        "peptide_offset": 0,
        "peptide_length": 9,
        "allele": "DLA-88*508:01",
        "prediction_method_name": "mhcflurry",
        "predictor_version": "2.5.45",
        "kind": "pMHC_presentation",
        "value": 0.90,
        "affinity": np.nan,
        "percentile_rank": 0.2,
        "score": 0.90,
    }])
    validate_dsl_against_predictions(dna_cfg, [], topiary_df=no_te_frame)
    dna_scores = score_predictions([], dna_cfg, topiary_df=no_te_frame)
    assert dna_scores.iloc[0] == pytest.approx(expected_odds * 1.0)


def test_uncompressed_odds_avoids_sigmoid_saturation_and_applies_hlac_weight():
    """Elite binder (p=0.995, synth=4) beats abundant mediocre binder (p=0.65, synth=500); HLA-C gets 0.35x."""
    frame = pd.DataFrame([
        {
            "prediction_id": "elite-a",
            "source_sequence_name": "elite-a",
            "peptide": "SIINFEKL",
            "peptide_offset": 0,
            "peptide_length": 8,
            "allele": "HLA-A*02:01",
            "prediction_method_name": "mhcflurry",
            "predictor_version": "2.5.45",
            "kind": "pMHC_presentation",
            "value": 0.995,
            "affinity": np.nan,
            "percentile_rank": 0.05,
            "score": 0.995,
            PROTEIN_SYNTHESIS_RATE_COLUMN: 4.0,
        },
        {
            "prediction_id": "elite-c",
            "source_sequence_name": "elite-c",
            "peptide": "SIINFEKL",
            "peptide_offset": 0,
            "peptide_length": 8,
            "allele": "HLA-C*03:04",
            "prediction_method_name": "mhcflurry",
            "predictor_version": "2.5.45",
            "kind": "pMHC_presentation",
            "value": 0.995,
            "affinity": np.nan,
            "percentile_rank": 0.05,
            "score": 0.995,
            PROTEIN_SYNTHESIS_RATE_COLUMN: 4.0,
        },
        {
            "prediction_id": "mediocre-a",
            "source_sequence_name": "mediocre-a",
            "peptide": "GILGFVFTL",
            "peptide_offset": 0,
            "peptide_length": 9,
            "allele": "HLA-A*02:01",
            "prediction_method_name": "mhcflurry",
            "predictor_version": "2.5.45",
            "kind": "pMHC_presentation",
            "value": 0.65,
            "affinity": np.nan,
            "percentile_rank": 2.0,
            "score": 0.65,
            PROTEIN_SYNTHESIS_RATE_COLUMN: 500.0,
        },
    ])

    # Naive sigmoid product fails: abundant mediocre binder beats elite binder.
    naive_elite = 0.995 * math.sqrt(4.0)
    naive_mediocre = 0.65 * math.sqrt(500.0)
    assert naive_mediocre > naive_elite

    # Uncompressed odds * log2(1 + protein_synthesis_rate) with HLA-C = 0.35x fixes it cleanly.
    odds_cfg = protein_synthesis_epitope_config(
        scoring="odds",
        presentation_methods="mhcflurry",
    )
    scores = score_predictions([], odds_cfg, topiary_df=frame)
    elite_a = scores.loc[("elite-a", "SIINFEKL", 0, "HLA-A*02:01")]
    elite_c = scores.loc[("elite-c", "SIINFEKL", 0, "HLA-C*03:04")]
    mediocre_a = scores.loc[("mediocre-a", "GILGFVFTL", 0, "HLA-A*02:01")]

    assert elite_a == pytest.approx((0.995 / 0.005) * math.log2(5.0))
    assert elite_c == pytest.approx(0.35 * elite_a)
    assert mediocre_a == pytest.approx((0.65 / 0.35) * math.log2(501.0))
    assert elite_a > elite_c > mediocre_a


def test_multimodel_inv_rank_geomean_mutation_summation_and_nan_renormalization():
    """0.35_HLAC * inv_rank_geomean(mf_pr, prime_pr) * log2(1 + alt_protein_synthesis_rate) sums cleanly per mutation."""
    # Mutation 1 has two target peptides:
    # - 9-mer scored by BOTH mhcflurry (rank 0.1) and mhcprime (rank 0.4) on HLA-A*02:01 & HLA-C*07:01
    # - 15-mer scored ONLY by mhcflurry (rank 0.2; mhcprime missing -> NaN weight renormalization!)
    # Mutation 2 has one weaker target peptide (mhcflurry rank 1.0, mhcprime rank 2.0, higher alt_protein_synthesis_rate).
    seq1 = "AAAYLMDTSVKLMMQWERSTVWYYKKKGG"
    seq2 = "AAAKLMDTSVKGGG"
    pep1a = "YLMDTSVKL"       # offset 3, len 9
    pep1b = "MMQWERSTVWYYKKK" # offset 12, len 15 (mhcprime missing)
    pep2 = "KLMDTSVKG"        # offset 3, len 9

    ep1a = _candidate_epitope(
        pep1a,
        source_sequence=seq1,
        offset=3,
        prediction_id="mut1-a",
        predictions=[
            Prediction(kind="pMHC_presentation", predictor_name="mhcflurry", allele="HLA-A*02:01", peptide=pep1a, score=0.95, percentile_rank=0.10),
            Prediction(kind="pMHC_presentation", predictor_name="mhcprime", allele="HLA-A*02:01", peptide=pep1a, score=0.90, percentile_rank=0.40),
            Prediction(kind="pMHC_presentation", predictor_name="mhcflurry", allele="HLA-C*07:01", peptide=pep1a, score=0.95, percentile_rank=0.10),
            Prediction(kind="pMHC_presentation", predictor_name="mhcprime", allele="HLA-C*07:01", peptide=pep1a, score=0.90, percentile_rank=0.40),
        ],
    )
    ep1b = _candidate_epitope(
        pep1b,
        source_sequence=seq1,
        offset=12,
        prediction_id="mut1-b",
        predictions=[
            Prediction(kind="pMHC_presentation", predictor_name="mhcflurry", allele="HLA-A*02:01", peptide=pep1b, score=0.88, percentile_rank=0.20),
        ],
    )
    ep2 = _candidate_epitope(
        pep2,
        source_sequence=seq2,
        offset=3,
        prediction_id="mut2-a",
        predictions=[
            Prediction(kind="pMHC_presentation", predictor_name="mhcflurry", allele="HLA-A*02:01", peptide=pep2, score=0.60, percentile_rank=1.0),
            Prediction(kind="pMHC_presentation", predictor_name="mhcprime", allele="HLA-A*02:01", peptide=pep2, score=0.50, percentile_rank=2.0),
        ],
    )

    from vaxrank.epitope_dsl import epitopes_to_topiary_df

    df = epitopes_to_topiary_df([ep1a, ep1b, ep2])
    alt_synth_by_pep = {pep1a: 15.0, pep1b: 15.0, pep2: 63.0}
    df[ALT_PROTEIN_SYNTHESIS_RATE_COLUMN] = df["peptide"].map(alt_synth_by_pep)

    ep_cfg = protein_synthesis_epitope_config(
        scoring="inv_rank_geomean",
        presentation_methods=("mhcflurry", "mhcprime"),
        abundance_column=ALT_PROTEIN_SYNTHESIS_RATE_COLUMN,
        weights=[0.6, 0.4],
    )
    vac_cfg = protein_synthesis_vaccine_config()
    assert vac_cfg.combined_score_expr == "target_epitope_score"

    scored = attach_per_allele_scores([ep1a, ep1b, ep2], ep_cfg, topiary_df=df)
    s_ep1a, s_ep1b, s_ep2 = scored

    # Exact weighted geometric mean of 1 / (r + 0.01) with NaN-skipping renormalization:
    inv_1a = ((1.0 / 0.11) ** 0.6) * ((1.0 / 0.41) ** 0.4)
    expected_1a_a = 1.0 * inv_1a * math.log2(1.0 + 15.0)
    expected_1a_c = 0.35 * inv_1a * math.log2(1.0 + 15.0)
    # 15-mer has only mhcflurry -> weight renormalizes from 0.6 to 1.0!
    expected_1b_a = 1.0 * (1.0 / 0.21) * math.log2(1.0 + 15.0)
    inv_2 = ((1.0 / 1.01) ** 0.6) * ((1.0 / 2.01) ** 0.4)
    expected_2_a = 1.0 * inv_2 * math.log2(1.0 + 63.0)

    assert s_ep1a.per_allele_scores["HLA-A*02:01"] == pytest.approx(expected_1a_a)
    assert s_ep1a.per_allele_scores["HLA-C*07:01"] == pytest.approx(expected_1a_c)
    assert s_ep1b.per_allele_scores["HLA-A*02:01"] == pytest.approx(expected_1b_a)
    assert s_ep2.per_allele_scores["HLA-A*02:01"] == pytest.approx(expected_2_a)

    # Mutation-level VaccinePeptide summation stays strictly non-negative and exact.
    frag1 = _fragment(amino_acids=seq1, mut_start=3, mut_end=26, variant_pos=100)
    frag2 = _fragment(amino_acids=seq2, mut_start=3, mut_end=12, variant_pos=200)
    vp1 = VaccinePeptide(
        mutant_protein_fragment=frag1,
        epitopes=[s_ep1a, s_ep1b],
        combined_score_expr=vac_cfg.combined_score_expr,
    )
    vp2 = VaccinePeptide(
        mutant_protein_fragment=frag2,
        epitopes=[s_ep2],
        combined_score_expr=vac_cfg.combined_score_expr,
    )
    assert vp1.target_epitope_score == pytest.approx(expected_1a_a + expected_1a_c + expected_1b_a)
    assert vp1.combined_score == pytest.approx(vp1.target_epitope_score)
    assert vp2.combined_score == pytest.approx(expected_2_a)
    assert vp1.combined_score > vp2.combined_score > 0.0

    ranked = ranked_vaccine_peptides({frag1.variant: [vp1], frag2.variant: [vp2]})
    assert [v for v, _ in ranked] == [frag1.variant, frag2.variant]


def test_protein_synthesis_annotator_transcript_and_alt_vaf_end_to_end():
    """ProteinSynthesisAnnotator wires transcript TPM + log2/ln translation efficiency + measured RNA VAF."""
    tx_coding = _FakeTranscript(id="ENST00000300001.5", biotype="protein_coding")
    tx_nmd = _FakeTranscript(id="ENST00000300002.1", biotype="nonsense_mediated_decay")
    frag_rna = _fragment(
        amino_acids="AAASIINFEKLGGG",
        mut_start=3,
        mut_end=11,
        transcripts=[tx_coding, tx_nmd],
        n_alt_reads=10,
        n_overlapping_reads=40,  # RNA VAF = 0.25
        variant_pos=100,
    )
    frag_dna_only = _fragment(
        amino_acids="AAAGILGFVFTLGGG",
        mut_start=3,
        mut_end=12,
        transcripts=[tx_coding],
        n_alt_reads=0,
        n_overlapping_reads=0,  # unmeasured RNA VAF -> alt_tpm / alt_protein_synthesis_rate stay NaN
        variant_pos=200,
    )
    stub = _StubPresentationPredictor({
        "SIINFEKL": [{"allele": "HLA-A*02:01", "score": 0.90, "rank": 0.2, "method": "mhcflurry"}],
        "GILGFVFTL": [{"allele": "HLA-A*02:01", "score": 0.90, "rank": 0.2, "method": "mhcflurry"}],
    })
    annotator = ProteinSynthesisAnnotator(
        transcript_tpm={"ENST00000300001.5": 40.0, "ENST00000300002.1": 900.0},
        transcript_translation={"ENST00000300001.5": 1.0},
        translation_units=LOG2_TRANSLATION_EFFICIENCY_UNITS,  # 2.0x -> rate=80.0, alt=20.0
    )
    captured: list[pd.DataFrame] = []

    def capture_hook(df):
        captured.append(df.copy())

    composed = chain_annotators(annotator, capture_hook)
    ep_cfg = protein_synthesis_epitope_config(
        scoring="inv_rank",
        presentation_methods="mhcflurry",
        abundance_column=PROTEIN_SYNTHESIS_RATE_COLUMN,
    )
    batch_out = predict_epitopes_batch(
        stub,
        [
            EpitopePredictionRequest(protein_fragment=frag_rna),
            EpitopePredictionRequest(protein_fragment=frag_dna_only),
        ],
        epitope_config=ep_cfg,
        annotate=composed,
    )
    assert len(batch_out) == 2
    assert len(captured) == 2
    rna_df, dna_df = captured
    assert rna_df[PEPTIDE_TPM_COLUMN].iloc[0] == pytest.approx(40.0)
    assert rna_df[PROTEIN_SYNTHESIS_RATE_COLUMN].iloc[0] == pytest.approx(80.0)
    assert rna_df[ALT_TPM_COLUMN].iloc[0] == pytest.approx(10.0)
    assert rna_df[ALT_PROTEIN_SYNTHESIS_RATE_COLUMN].iloc[0] == pytest.approx(20.0)
    assert rna_df.attrs["topiary_translation_efficiency_alpha"] == pytest.approx(1.0)
    assert math.isnan(dna_df[ALT_TPM_COLUMN].iloc[0])
    assert math.isnan(dna_df[ALT_PROTEIN_SYNTHESIS_RATE_COLUMN].iloc[0])

    # Verify scored epitopes received exact inv_rank(0.2) * log2(1 + 80.0).
    expected = (1.0 / (0.2 + 0.01)) * math.log2(81.0)
    assert batch_out[0][0].per_allele_scores["HLA-A*02:01"] == pytest.approx(expected)

    # Also verify ln_translation_efficiency attaches ln_translation_efficiency & protein_synthesis_rate.
    ln_annotator = ProteinSynthesisAnnotator(
        transcript_tpm={"ENST00000300001.5": 40.0},
        transcript_translation={"ENST00000300001.5": math.log(3.0)},
        translation_units=LN_TRANSLATION_EFFICIENCY_UNITS,
    )
    ln_captured: list[pd.DataFrame] = []
    predict_epitopes(
        stub,
        protein_fragment=frag_rna,
        epitope_config=ep_cfg,
        genome=None,
        annotate=chain_annotators(ln_annotator, lambda df: ln_captured.append(df.copy())),
    )
    assert LN_TRANSLATION_EFFICIENCY_COLUMN in ln_captured[0].columns
    assert ln_captured[0][PROTEIN_SYNTHESIS_RATE_COLUMN].iloc[0] == pytest.approx(120.0)
    assert ln_captured[0][ALT_PROTEIN_SYNTHESIS_RATE_COLUMN].iloc[0] == pytest.approx(30.0)

    # translation_units without transcript_translation fails early and loudly.
    with pytest.raises(ValueError, match="transcript_translation"):
        ProteinSynthesisAnnotator(
            transcript_tpm={"ENST00000300001.5": 40.0},
            translation_units=LOG2_TRANSLATION_EFFICIENCY_UNITS,
        )


def test_precomputed_peptide_abundance_table_validation_and_proteomics_separation(tmp_path):
    """Precomputed tsamerge-style TSV attaches cleanly, allows signed log efficiencies, rejects conflicts & negative rates."""
    tsv = tmp_path / "tsamerge_peptides.tsv"
    pd.DataFrame([
        {
            "peptide": "SIINFEKL",
            PEPTIDE_TPM_COLUMN: 25.0,
            TRANSLATION_RATE_COLUMN: 1.5,
            LOG2_TRANSLATION_EFFICIENCY_COLUMN: -0.5,
            LN_TRANSLATION_EFFICIENCY_COLUMN: -0.35,
            LN_TRANSLATION_EFFICIENCY_RESIDUAL_COLUMN: -0.25,
            PROTEIN_SYNTHESIS_RATE_COLUMN: 37.5,
            PROTEIN_ABUNDANCE_COLUMN: np.nan,  # MS not detected -> must stay NaN, NOT 0.0!
        },
        {
            "peptide": "GILGFVFTL",
            PEPTIDE_TPM_COLUMN: 10.0,
            TRANSLATION_RATE_COLUMN: np.nan,
            LOG2_TRANSLATION_EFFICIENCY_COLUMN: np.nan,
            LN_TRANSLATION_EFFICIENCY_COLUMN: np.nan,
            LN_TRANSLATION_EFFICIENCY_RESIDUAL_COLUMN: np.nan,
            PROTEIN_SYNTHESIS_RATE_COLUMN: 10.0,
            PROTEIN_ABUNDANCE_COLUMN: 1200.0,
        },
    ]).to_csv(tsv, sep="\t", index=False)

    loaded = load_peptide_abundance_table(tsv)
    assert math.isnan(loaded.loc[loaded["peptide"] == "SIINFEKL", PROTEIN_ABUNDANCE_COLUMN].iloc[0])
    assert loaded.loc[loaded["peptide"] == "SIINFEKL", LN_TRANSLATION_EFFICIENCY_COLUMN].iloc[0] == pytest.approx(-0.35)
    assert loaded.loc[loaded["peptide"] == "GILGFVFTL", PROTEIN_ABUNDANCE_COLUMN].iloc[0] == pytest.approx(1200.0)

    # Negative linear synthesis rate must still fail loudly.
    neg_df = pd.DataFrame([{"peptide": "SIINFEKL", PROTEIN_SYNTHESIS_RATE_COLUMN: -1.0}])
    with pytest.raises(ValueError, match="non-negative"):
        load_peptide_abundance_table(neg_df)

    # Conflicting duplicate peptide values fail loudly.
    bad_df = pd.DataFrame([
        {"peptide": "SIINFEKL", PROTEIN_SYNTHESIS_RATE_COLUMN: 10.0},
        {"peptide": "SIINFEKL", PROTEIN_SYNTHESIS_RATE_COLUMN: 20.0},
    ])
    with pytest.raises(ValueError, match="Conflicting duplicate"):
        load_peptide_abundance_table(bad_df)

    # Attaching to a prediction frame never overwrites existing prediction columns.
    pred_df = pd.DataFrame([
        {"peptide": "SIINFEKL", "score": 0.91, "allele": "HLA-A*02:01"},
        {"peptide": "GILGFVFTL", "score": 0.72, "allele": "HLA-A*02:01"},
    ])
    ProteinSynthesisAnnotator(peptide_abundance=tsv)(pred_df)
    assert pred_df["score"].tolist() == [0.91, 0.72]
    assert pred_df[PROTEIN_SYNTHESIS_RATE_COLUMN].tolist() == pytest.approx([37.5, 10.0])
    assert math.isnan(pred_df[PROTEIN_ABUNDANCE_COLUMN].iloc[0])
    assert pred_df[PROTEIN_ABUNDANCE_COLUMN].iloc[1] == pytest.approx(1200.0)


def test_combined_score_dsl_supports_log2_and_canonical_abundance_bindings():
    """combined_score_expr supports log2() and canonical abundance bindings on both mutation and CTA antigens."""
    cta_antigen = VaccineAntigen(
        kind=ANTIGEN_KIND_CTA,
        amino_acids="YEFLWGPRALAAAAA",
        targetable_mask=TargetableMask((AminoAcidInterval(0, 15),)),
        tumor_specificity=TumorSpecificityAttestation(
            status="admitted",
            evidence_kind="patient_cta_expression",
            evidence_source="test",
            patient_specific=True,
        ),
        source_identifier="MAGEA3",
        source_metadata=(
            (PEPTIDE_TPM_COLUMN, "31.0"),
            (PROTEIN_SYNTHESIS_RATE_COLUMN, "63.0"),
            (RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN, "15.0"),
        ),
    )
    vp = VaccinePeptide(
        antigen=cta_antigen,
        epitopes=[],
        combined_score_expr="log2(1 + protein_synthesis_rate) * target_epitope_score",
    )
    vp.target_epitope_score = 4.0
    assert vp.combined_score == pytest.approx(math.log2(64.0) * 4.0)

    # Also verify log2() works with relative_protein_synthesis_rate and fails loudly on missing protein_abundance.
    rel_tree = parse_combined_score_expr(
        "log2(1 + relative_protein_synthesis_rate) * target_epitope_score"
    )
    assert evaluate_combined_score(rel_tree, vp) == pytest.approx(math.log2(16.0) * 4.0)

    ms_tree = parse_combined_score_expr("log2(1 + protein_abundance) * target_epitope_score")
    with pytest.raises(ValueError, match="protein_abundance"):
        evaluate_combined_score(ms_tree, vp)


def test_bundled_synthesis_policies_compose_and_replay_via_cli(tmp_path, monkeypatch):
    """protein-synthesis-odds-v1 and protein-synthesis-inv-rank-v1 compose over openvax-v1 and replay cleanly."""
    policy_names = {entry["name"] for entry in list_policies()}
    assert "protein-synthesis-odds-v1" in policy_names
    assert "protein-synthesis-inv-rank-v1" in policy_names

    for name in ("protein-synthesis-odds-v1", "protein-synthesis-inv-rank-v1"):
        merged = load_vaxrank_config(config_path=["builtin:openvax-v1", f"builtin:{name}"])
        cfg = msgspec.convert(extract_epitope_config_kwargs(merged), EpitopeConfig)
        assert cfg.selection_policy is not None
        assert show_policy(name)["vaccine_peptides"]["combined_score_expr"] == "target_epitope_score"

    # End-to-end CLI scoring & replay on a Topiary table carrying canonical protein_synthesis_rate.
    table = pd.DataFrame([
        {
            "source_sequence_name": "var1",
            "source_sequence": "AAASIINFEKLGGG",
            "peptide": "SIINFEKL",
            "peptide_offset": 3,
            "peptide_length": 8,
            "allele": "HLA-A*02:01",
            "kind": "pMHC_presentation",
            "prediction_method_name": "mhcflurry",
            "predictor_version": "2.5.45",
            "value": np.nan,
            "score": 0.99,
            "percentile_rank": 0.05,
            PEPTIDE_TPM_COLUMN: 20.0,
            TRANSLATION_RATE_COLUMN: 2.0,
            PROTEIN_SYNTHESIS_RATE_COLUMN: 40.0,
            "sample_name": "patient-1",
        },
        {
            "source_sequence_name": "var2",
            "source_sequence": "AAAGILGFVFTLGGG",
            "peptide": "GILGFVFTL",
            "peptide_offset": 3,
            "peptide_length": 9,
            "allele": "HLA-C*03:04",
            "kind": "pMHC_presentation",
            "prediction_method_name": "mhcflurry",
            "predictor_version": "2.5.45",
            "value": np.nan,
            "score": 0.99,
            "percentile_rank": 0.05,
            PEPTIDE_TPM_COLUMN: 20.0,
            TRANSLATION_RATE_COLUMN: 2.0,
            PROTEIN_SYNTHESIS_RATE_COLUMN: 40.0,
            "sample_name": "patient-1",
        },
    ])
    src = tmp_path / "topiary_input.tsv"
    TopiaryResult(table, form="long").to_tsv(src)

    def forbidden(*args, **kwargs):
        raise AssertionError("Historical policy evaluation must not invoke live predictors")

    monkeypatch.setattr("mhctools.cli.predictors_from_args", forbidden)
    monkeypatch.setattr("vaxrank.cli.entry_point.annotate_predictions_with_processing", forbidden)

    native = tmp_path / "native.tsv"
    first_csv = tmp_path / "first.csv"
    replay_csv = tmp_path / "replay.csv"
    run_cli([
        "--external-input", str(src),
        "--no-processing-aware-annotation",
        "--config", "builtin:protein-synthesis-odds-v1",
        "--output-epitopes", str(native),
        "--output-neoepitope-report", str(first_csv),
    ])
    run_cli([
        "--external-input", str(native),
        "--output-neoepitope-report", str(replay_csv),
    ])
    first = pd.read_csv(first_csv)
    replayed = pd.read_csv(replay_csv)
    pd.testing.assert_frame_equal(
        first[["rank", "Mutant peptide sequence", "Allele", "vaxrank_score"]],
        replayed[["rank", "Mutant peptide sequence", "Allele", "vaxrank_score"]],
    )
    assert first["Mutant peptide sequence"].tolist() == ["SIINFEKL", "GILGFVFTL"]
    expected_a = (0.99 / 0.01) * math.log2(41.0)
    assert first["vaxrank_score"].iloc[0] == pytest.approx(expected_a, rel=1e-5)
    assert first["vaxrank_score"].iloc[1] == pytest.approx(0.35 * expected_a, rel=1e-5)


def test_report_fields_and_lens_metadata_keep_synthesis_and_proteomics_distinct():
    """Report columns and LENS metadata preserve canonical abundance names and separate MS proteomics."""
    row = {
        PEPTIDE_TPM_COLUMN: 12.5,
        ALT_TPM_COLUMN: 6.25,
        TRANSLATION_RATE_COLUMN: 1.8,
        LN_TRANSLATION_EFFICIENCY_COLUMN: 0.59,
        PROTEIN_SYNTHESIS_RATE_COLUMN: 22.5,
        ALT_PROTEIN_SYNTHESIS_RATE_COLUMN: 11.25,
        RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN: 19.0,
        PROTEIN_ABUNDANCE_COLUMN: 420.0,
    }
    projected = _expression_report_fields(row)
    assert projected["Peptide TPM"] == pytest.approx(12.5)
    assert projected["Alt TPM"] == pytest.approx(6.25)
    assert projected["Translation rate"] == pytest.approx(1.8)
    assert projected["Translation efficiency (ln)"] == pytest.approx(0.59)
    assert projected["Protein synthesis rate"] == pytest.approx(22.5)
    assert projected["Alt protein synthesis rate"] == pytest.approx(11.25)
    assert projected["Relative protein synthesis rate"] == pytest.approx(19.0)
    assert projected["Protein abundance (MS)"] == pytest.approx(420.0)
    # Missing columns remain absent.
    assert "Translation efficiency (log2)" not in projected

    meta = dict(_lens_source_metadata(row, "CTA/SELF"))
    assert meta[PROTEIN_SYNTHESIS_RATE_COLUMN] == "22.5"
    assert meta[LN_TRANSLATION_EFFICIENCY_COLUMN] == "0.59"
    assert meta[PROTEIN_ABUNDANCE_COLUMN] == "420.0"
    assert meta[PEPTIDE_TPM_COLUMN] == "12.5"


def test_resolve_antigen_peptide_transcripts_collects_supporting_transcripts_with_biotypes():
    tx1 = _FakeTranscript(id="ENST00000111111.3", biotype="protein_coding")
    tx2 = _FakeTranscript(id="ENST00000222222.1", biotype="retained_intron")
    frag = _fragment(transcripts=[tx1, tx2])
    df = resolve_antigen_peptide_transcripts(["SIINFEKL"], protein_fragment=frag)
    assert df["transcript_id"].tolist() == ["ENST00000111111.3", "ENST00000222222.1"]
    assert df["transcript_biotype"].tolist() == ["protein_coding", "retained_intron"]


def test_fresh_rescoring_preserves_canonical_abundance_columns_without_input_prefix(tmp_path):
    """prepare_reports(mode='fresh') keeps canonical 4-quantity columns directly DSL-addressable."""
    from vaxrank.external_rescoring import prepare_reports

    lens_path = tmp_path / "mini.lens.tsv"
    pd.DataFrame([
        {
            "peptide": "SIINFEKL",
            "allele": "HLA-A*02:01",
            "antigen_source": "SNV",
            "gene": "BRAF",
            "variant": "chr7:140753336:A>T",
            "pep_context": "AAASIINFEKLGGG",
            "mhcflurry_2.1.1.aff": 25.0,
            "mhcflurry_2.1.1.aff_percentile": 0.1,
            "mhcflurry_2.1.1.presentation_score": 0.95,
            "mhcflurry_2.1.1.presentation_percentile": 0.1,
            PEPTIDE_TPM_COLUMN: 15.0,
            TRANSLATION_RATE_COLUMN: 2.0,
            LN_TRANSLATION_EFFICIENCY_COLUMN: math.log(2.0),
            PROTEIN_SYNTHESIS_RATE_COLUMN: 30.0,
            PROTEIN_ABUNDANCE_COLUMN: 500.0,
        }
    ]).to_csv(lens_path, sep="\t", index=False)

    # Fresh model returning deterministic presentation score.
    class _MiniModel(BasePredictor):
        supported_kinds = ("pMHC_presentation",)
        predictor_version = "2.5.45"

        def __init__(self):
            super().__init__(alleles=["HLA-A*02:01"], default_peptide_lengths=[8, 9])

        def kind_support(self):
            return {
                "pMHC_presentation": {"mhc_dependence": "single_allele", "mhc_class": "I"},
            }

        def predict(self, peptides, n_flanks=None, c_flanks=None):
            return [
                PeptideResult((
                    Prediction(
                        kind="pMHC_presentation",
                        predictor_name="mhcflurry",
                        predictor_version="2.5.45",
                        allele="HLA-A*02:01",
                        peptide=p,
                        score=0.98,
                        percentile_rank=0.05,
                    ),
                ))
                for p in peptides
            ]

    cfg = protein_synthesis_epitope_config(
        scoring="odds",
        presentation_methods="mhcflurry",
        abundance_column=PROTEIN_SYNTHESIS_RATE_COLUMN,
    )
    reports, frame, _ = prepare_reports(
        [("lens", lens_path)],
        cfg,
        mode="fresh",
        models=[_MiniModel()],
        alleles=["HLA-A*02:01"],
    )
    scoring_df = frame.attrs["topiary_df"]
    assert PROTEIN_SYNTHESIS_RATE_COLUMN in scoring_df.columns
    assert PEPTIDE_TPM_COLUMN in scoring_df.columns
    assert TRANSLATION_RATE_COLUMN in scoring_df.columns
    assert LN_TRANSLATION_EFFICIENCY_COLUMN in scoring_df.columns
    assert PROTEIN_ABUNDANCE_COLUMN in scoring_df.columns
    scored_ep = reports[0].epitopes[0]
    assert scored_ep.per_allele_scores["HLA-A*02:01"] == pytest.approx(
        (0.98 / 0.02) * math.log2(31.0)
    )


def test_protein_synthesis_selection_policy_soft_or_and_relative_weight_annotator():
    """use_selection_policy=True, inv_rank_mean (Soft-OR), and relative_protein_synthesis_rate work end to end."""
    # Soft-OR inv_rank_mean with weights and use_selection_policy=True.
    policy_cfg = protein_synthesis_epitope_config(
        scoring="inv_rank_mean",
        presentation_methods=("mhcflurry", "mhcprime"),
        abundance_column=RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN,
        weights=[0.7, 0.3],
        use_selection_policy=True,
    )
    assert policy_cfg.selection_policy is not None
    assert policy_cfg.selection_policy["name"] == "protein-synthesis-inv-rank-mean"

    tx = _FakeTranscript(id="ENST00000400001.2", biotype="protein_coding")
    frag = _fragment(
        amino_acids="AAASIINFEKLGGG",
        mut_start=3,
        mut_end=11,
        transcripts=[tx],
        n_alt_reads=10,
        n_overlapping_reads=20,
    )
    residuals = pd.DataFrame([
        {
            "transcript_id": "ENST00000400001.2",
            LN_TRANSLATION_EFFICIENCY_RESIDUAL_COLUMN: math.log(3.0),
            "units": LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS,
        }
    ])
    residuals.attrs["units"] = LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS

    annotator = ProteinSynthesisAnnotator(
        transcript_tpm={"ENST00000400001.2": 10.0},
        transcript_translation=residuals,
    )
    captured = []
    stub = _StubPresentationPredictor({
        "SIINFEKL": [
            {"allele": "HLA-A*02:01", "score": 0.95, "rank": 0.1, "method": "mhcflurry"},
            {"allele": "HLA-A*02:01", "score": 0.50, "rank": 2.0, "method": "mhcprime"},
        ],
    })
    epitopes = predict_epitopes(
        stub,
        protein_fragment=frag,
        epitope_config=policy_cfg,
        genome=None,
        annotate=chain_annotators(annotator, lambda df: captured.append(df.copy())),
    )
    assert len(captured) == 1
    assert RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN in captured[0].columns
    assert PROTEIN_SYNTHESIS_RATE_COLUMN not in captured[0].columns
    assert ALT_PROTEIN_SYNTHESIS_RATE_COLUMN not in captured[0].columns
    assert captured[0][RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN].iloc[0] == pytest.approx(30.0)
    expected_soft_or = (0.7 * (1.0 / 0.11) + 0.3 * (1.0 / 2.01)) * math.log2(31.0)
    assert epitopes[0].per_allele_scores["HLA-A*02:01"] == pytest.approx(expected_soft_or)

    with pytest.raises(ValueError, match="Unsupported scoring mode"):
        protein_synthesis_epitope_config(scoring="invalid_mode")
    with pytest.raises(ValueError, match="single presentation_methods"):
        protein_synthesis_epitope_config(scoring="odds", presentation_methods=("mhcflurry", "mhcprime"))
