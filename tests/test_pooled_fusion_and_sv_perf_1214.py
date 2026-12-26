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

"""Regression tests for #1214 (pooled fusion expression default) and #1215 (SV perf/logging)."""

import logging
from types import SimpleNamespace

import pytest

from mhctools.pred import Prediction

from vaxrank.candidate_epitope import CandidateEpitope
from vaxrank.epitope_logic import (
    index_epitopes_by_offset,
    slice_epitopes,
    slice_indexed_epitopes,
)
from vaxrank.external_input import (
    ExternalConstructOptions,
    source_agnostic_construct_options,
)
from vaxrank.mutant_protein_fragment import MutantProteinFragment
from vaxrank.vaccine_antigen import (
    ANTIGEN_KIND_FUSION,
    ATTESTATION_ADMITTED,
    AminoAcidInterval,
    TargetableMask,
    TumorSpecificityAttestation,
    VaccineAntigen,
)
from vaxrank.vaccine_config import (
    DEFAULT_COMBINED_SCORE_EXPR,
    MIXED_EXPRESSION_COMBINED_SCORE_EXPR,
    PROXY_EXPRESSION_COMBINED_SCORE_EXPR,
    SOURCE_AGNOSTIC_COMBINED_SCORE_EXPR,
    VaccineConfig,
)
from vaxrank.vaccine_peptide import VaccinePeptide


def _sample_candidate_epitope(source_seq, start, length, allele="HLA-A*01:01", score=0.8):
    seq = source_seq[start : start + length]
    pred = Prediction(
        kind="pMHC_affinity",
        predictor_name="mhcflurry",
        predictor_version="2.5.45",
        allele=allele,
        peptide=seq,
        value=40.0,
        score=score,
        percentile_rank=0.4,
    )
    return CandidateEpitope(
        sequence=seq,
        n_flank="",
        c_flank="",
        source_sequence=source_seq,
        source_name="fusion_1",
        offset=start,
        predictions={"pMHC_affinity": {"mhcflurry": {"2.5.45": (pred,)}}},
        overlaps_mutation=True,
        overlaps_targetable=True,
        per_allele_scores={allele: score},
    )


def test_source_agnostic_construct_options_translates_expression_cli_defaults():
    # Regression for #1214: pooled --vcf + --bam + --gene-expression + --input-manifest
    # auto-selects MIXED_EXPRESSION_COMBINED_SCORE_EXPR (or PROXY_EXPRESSION_COMBINED_SCORE_EXPR).
    for expr in (
        DEFAULT_COMBINED_SCORE_EXPR,
        MIXED_EXPRESSION_COMBINED_SCORE_EXPR,
        PROXY_EXPRESSION_COMBINED_SCORE_EXPR,
    ):
        vc = VaccineConfig(combined_score_expr=expr)
        opts = source_agnostic_construct_options(ExternalConstructOptions.from_configs(vc))
        assert opts.combined_score_expr == SOURCE_AGNOSTIC_COMBINED_SCORE_EXPR

        seq = "MLKAAAKRPELSGKNTISNNSDMAEVKSMF"
        antigen = VaccineAntigen(
            kind=ANTIGEN_KIND_FUSION,
            amino_acids=seq,
            targetable_mask=TargetableMask((AminoAcidInterval(10, 20),)),
            tumor_specificity=TumorSpecificityAttestation(
                status=ATTESTATION_ADMITTED,
                evidence_kind="fusion_junction",
                evidence_source="pbfusion",
            ),
            source_identifier="BBIP1-SEC61B",
            gene_name="BBIP1-SEC61B",
        )
        ep = _sample_candidate_epitope(seq, 11, 9)
        vp = VaccinePeptide(
            mutant_protein_fragment=None,
            antigen=antigen,
            epitopes=[ep],
            combined_score_expr=opts.combined_score_expr,
            ranking_rules=opts.ranking_rules,
        )
        assert vp.combined_score == pytest.approx(0.8)

    # Explicit custom expressions naming mutation-only bindings must still fail loudly.
    custom_vc = VaccineConfig(combined_score_expr="sqrt(effective_expression) + 1.0")
    custom_opts = source_agnostic_construct_options(ExternalConstructOptions.from_configs(custom_vc))
    assert custom_opts.combined_score_expr == "sqrt(effective_expression) + 1.0"
    seq = "MLKAAAKRPELSGKNTISNNSDMAEVKSMF"
    antigen = VaccineAntigen(
        kind=ANTIGEN_KIND_FUSION,
        amino_acids=seq,
        targetable_mask=TargetableMask((AminoAcidInterval(10, 20),)),
        tumor_specificity=TumorSpecificityAttestation(
            status=ATTESTATION_ADMITTED,
            evidence_kind="fusion_junction",
            evidence_source="pbfusion",
        ),
        source_identifier="BBIP1-SEC61B",
    )
    ep = _sample_candidate_epitope(seq, 11, 9)
    with pytest.raises(ValueError, match="effective_expression"):
        VaccinePeptide(
            mutant_protein_fragment=None,
            antigen=antigen,
            epitopes=[ep],
            combined_score_expr=custom_opts.combined_score_expr,
            ranking_rules=custom_opts.ranking_rules,
        )


def test_mutant_protein_fragment_caches_effect_and_global_start_pos(caplog):
    # Regression for #1215: wildtype_peptide_at() on a StructuralVariant lacking
    # aa_mutation_start_offset previously called effect_on_transcript() and emitted
    # ERROR logs hundreds of thousands of times on long SV proteins.
    call_count = 0

    class FakeStructuralVariant:
        sv_type = "DUP"

        def effect_on_transcript(self, transcript):
            nonlocal call_count
            call_count += 1
            return SimpleNamespace(
                aa_mutation_start_offset=None,
                original_protein_sequence="M" * 200,
                priority=1,
            )

    transcript = SimpleNamespace(id="ENST00000000001")
    frag = MutantProteinFragment(
        variant=FakeStructuralVariant(),
        gene_name="FAKE",
        amino_acids="M" * 60,
        mutant_amino_acid_start_offset=10,
        mutant_amino_acid_end_offset=50,
        supporting_reference_transcripts=[transcript],
        n_overlapping_reads=10,
        n_alt_reads=5,
        n_ref_reads=5,
        n_alt_reads_supporting_protein_sequence=5,
    )

    with caplog.at_level(logging.DEBUG, logger="vaxrank.mutant_protein_fragment"):
        for offset in range(40):
            assert frag.wildtype_peptide_at(offset, 9) is None
        for _, sub in frag.generate_subsequences(25):
            assert sub.global_start_pos() == -1
            assert sub.wildtype_peptide_at(0, 9) is None

    assert call_count == 1
    assert not [rec for rec in caplog.records if rec.levelno >= logging.ERROR]
    debug_msgs = [rec for rec in caplog.records if "No single amino acid mutation start offset" in rec.message]
    assert len(debug_msgs) == 1
    # Cache fields must stay excluded from serialization and equality.
    assert "_predicted_effect_cache" not in frag.to_dict()
    assert "_global_start_pos_cache" not in frag.to_dict()


def test_slice_indexed_epitopes_matches_slice_epitopes_exactly():
    # Regression for #1215: offset-indexed slicing matches linear slice_epitopes
    # bit-for-bit including input order across sliding windows.
    source_seq = ("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQ" * 4)[:200]
    epitopes = [
        _sample_candidate_epitope(source_seq, start, length, score=0.5 + (start % 5) * 0.1)
        for length in (11, 9, 8, 10)  # intentionally unsorted order
        for start in range(0, 180, 3)
    ]
    indexed = index_epitopes_by_offset(epitopes)

    for start in range(0, 175, 7):
        for width in (15, 21, 25):
            end = start + width
            expected = slice_epitopes(epitopes, start, end)
            actual = slice_indexed_epitopes(indexed, start, end)
            assert [(e.sequence, e.offset, e.source_sequence) for e in actual] == [
                (e.sequence, e.offset, e.source_sequence) for e in expected
            ]
