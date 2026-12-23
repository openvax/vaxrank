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

"""Tests for the DNA-only fallback (--allow-dna-only-fallback)."""

import pytest
import varcode

from vaxrank.mutant_protein_fragment import (
    MutantProteinFragment,
    find_mutation_region,
)


@pytest.fixture
def genome(human_genome_grch37):
    """Alias of the session-scoped GRCh37 handle for this module's tests."""
    return human_genome_grch37


# ---------------------------------------------------------------------------
# find_mutation_region unit tests
# ---------------------------------------------------------------------------

def test_find_mutation_region_substitution():
    ref = "ABCDEFGH"
    mut = "ABCXEFGH"
    start, end = find_mutation_region(ref, mut)
    assert start == 3
    assert end == 4


def test_find_mutation_region_insertion():
    ref = "ABCDEFGH"
    mut = "ABCXXDEFGH"
    start, end = find_mutation_region(ref, mut)
    assert start == 3
    assert end == 5  # two inserted AAs


def test_find_mutation_region_deletion():
    ref = "ABCDEFGH"
    mut = "ABCFGH"
    start, end = find_mutation_region(ref, mut)
    assert start == 3
    assert end == 3  # zero-length in mutant


def test_find_mutation_region_frameshift():
    ref = "ABCDEFGH"
    mut = "ABCXYZ"
    start, end = find_mutation_region(ref, mut)
    assert start == 3
    assert end == 6  # everything from pos 3 onward differs


def test_find_mutation_region_frameshift_no_right_align():
    """Frameshifts must not lose terminal residues that coincidentally match WT."""
    ref = "ABCDEFGH"
    assert find_mutation_region(ref, "ABCXYH", align_right=False) == (3, 6)
    # A 1-aa frameshift truncation matching the WT last residue must not collapse to a deletion.
    assert find_mutation_region(ref, "ABCH", align_right=False) == (3, 4)
    # Pure terminal truncation (no altered residues) still yields start == len(mut).
    assert find_mutation_region(ref, "ABC", align_right=False) == (3, 3)


def test_find_mutation_region_identical():
    ref = "ABCDEFGH"
    start, end = find_mutation_region(ref, ref)
    # start == len(ref), end == len(ref) — no mutation found
    assert start == len(ref)


def test_find_mutation_region_extension():
    ref = "ABCDEFGH"
    mut = "ABCDEFGHIJK"
    start, end = find_mutation_region(ref, mut)
    assert start == 8
    assert end == 11


# ---------------------------------------------------------------------------
# from_variant_dna tests
# ---------------------------------------------------------------------------

def test_from_variant_dna_substitution(genome):
    """BRAF V600E: a clean substitution should produce a valid fragment."""
    v = varcode.Variant(contig='7', start=140453136, ref='A', alt='T', genome=genome)
    frag = MutantProteinFragment.from_variant_dna(v, protein_sequence_length=35)
    assert frag is not None
    assert len(frag.amino_acids) == 35
    # The mutation region should be within the fragment
    assert frag.mutant_amino_acid_start_offset < frag.mutant_amino_acid_end_offset
    assert frag.mutant_amino_acid_end_offset <= len(frag.amino_acids)
    # DNA-only: zero reads
    assert frag.n_alt_reads == 0
    assert frag.n_alt_reads_supporting_protein_sequence == 0
    assert frag.gene_name == "BRAF"
    assert len(frag.supporting_reference_transcripts) == 1


def test_from_variant_dna_frameshift(genome):
    """TP53 frameshift should preserve the full frameshift tail plus N-terminal flank."""
    v = varcode.Variant(contig='17', start=7577121, ref='G', alt='', genome=genome)
    frag = MutantProteinFragment.from_variant_dna(v, protein_sequence_length=35)
    assert frag is not None
    effect = frag.predicted_effect()
    mut_protein = effect.mutant_protein_sequence
    mut_start = frag.dna_effect_selection["mutation_start"]
    mut_end = frag.dna_effect_selection["mutation_end"]
    assert mut_end == len(mut_protein)
    # Full frameshift tail is retained (not truncated to 35 aa) with upstream flank.
    assert frag.amino_acids[
        frag.mutant_amino_acid_start_offset:frag.mutant_amino_acid_end_offset
    ] == mut_protein[mut_start:mut_end]
    assert frag.mutant_amino_acid_start_offset == min(mut_start, 17)
    assert frag.mutant_amino_acid_end_offset == len(frag.amino_acids)
    assert frag.n_alt_reads == 0
    assert frag.gene_name == "TP53"


def test_from_variant_dna_noncoding_returns_none(genome):
    """An intronic variant should return None (no protein-modifying effect)."""
    # Use a known intronic variant
    v = varcode.Variant(contig='7', start=140500000, ref='A', alt='T', genome=genome)
    effects = v.effects()
    # Make sure it's actually non-coding
    coding = [e for e in effects if hasattr(e, 'transcript') and e.modifies_protein_sequence]
    if not coding:
        frag = MutantProteinFragment.from_variant_dna(v, protein_sequence_length=35)
        assert frag is None
    else:
        pytest.skip("Variant is unexpectedly coding")


def test_from_variant_dna_short_protein(genome):
    """When the protein is shorter than protein_sequence_length, the window
    should be clamped to the actual protein length."""
    v = varcode.Variant(contig='7', start=140453136, ref='A', alt='T', genome=genome)
    # Request a very long fragment
    frag = MutantProteinFragment.from_variant_dna(v, protein_sequence_length=5000)
    assert frag is not None
    # Fragment should be the full protein (766 AAs for BRAF)
    assert len(frag.amino_acids) < 5000
    assert len(frag.amino_acids) > 0


# ---------------------------------------------------------------------------
# DNA fallback integration with core_logic
# ---------------------------------------------------------------------------

def test_dna_fallback_disabled_returns_empty(genome):
    """With allow_dna_only_fallback=False, a variant without RNA should
    produce no vaccine peptides."""
    from types import SimpleNamespace
    from vaxrank.core_logic import vaccine_peptides_for_variant

    v = varcode.Variant(contig='7', start=140453136, ref='A', alt='T', genome=genome)
    isovar_result = SimpleNamespace(
        variant=v,
        passes_all_filters=False,
        predicted_effect=v.effects().top_priority_effect(),
    )
    result = vaccine_peptides_for_variant(
        isovar_result=isovar_result,
        mhc_predictor=None,  # won't be reached
        allow_dna_only_fallback=False,
    )
    assert result == []


def test_dna_fallback_enabled_attempts_construction(genome):
    """With allow_dna_only_fallback=True, a variant without RNA should
    attempt DNA-based protein fragment construction."""
    from types import SimpleNamespace
    from unittest.mock import patch, MagicMock
    from vaxrank.core_logic import vaccine_peptides_for_variant

    v = varcode.Variant(contig='7', start=140453136, ref='A', alt='T', genome=genome)
    isovar_result = SimpleNamespace(
        variant=v,
        passes_all_filters=False,
        predicted_effect=v.effects().top_priority_effect(),
    )

    # Mock predict_epitopes to avoid needing a real MHC predictor
    with patch('vaxrank.core_logic.predict_epitopes') as mock_predict:
        mock_predict.return_value = {}
        vaccine_peptides_for_variant(
            isovar_result=isovar_result,
            mhc_predictor=MagicMock(),
            allow_dna_only_fallback=True,
        )
    # With no epitope predictions, result is empty — but predict_epitopes
    # was called, proving the fallback path was taken
    mock_predict.assert_called_once()
    call_kwargs = mock_predict.call_args[1]
    frag = call_kwargs['protein_fragment']
    assert frag is not None
    assert frag.n_alt_reads == 0
    assert frag.gene_name == "BRAF"


def _set_extra_candidates(effect, candidates):
    """Replace extra candidates on ``effect`` across Varcode 13.0 and 13.1+."""
    incoming = tuple(candidates)
    if hasattr(effect, "add_candidates"):
        effect.__dict__.pop("candidates", None)
        effect.__dict__.pop("extra_candidates", None)
        if incoming:
            effect.add_candidates(incoming)
    else:
        effect._extra_candidates = incoming


def _set_primary_effects(effect, effects):
    """Replace primary effects on a StructuralVariantEffect across Varcode 13.0 and 13.1+."""
    incoming = tuple(effects)
    if "primary_effects" in effect.__dict__:
        effect.primary_effects = incoming
    else:
        effect._primary_effects = incoming


def _mapped_fusion_model(
    five,
    three,
    *,
    left_aa,
    right_aa,
    protein,
    insert_nt="",
    frame_shift=0,
    reference_transcript=None,
    evidence=None,
):
    """Build a mapped two-partner MutantTranscript with cDNA segment boundaries."""
    from varcode import MutantTranscript, ReferenceSegment

    five_cds0 = min(five.start_codon_spliced_offsets)
    three_cds0 = min(three.start_codon_spliced_offsets)
    left_end = five_cds0 + 3 * left_aa
    right_start = three_cds0 + 3 * right_aa + frame_shift
    segments = [ReferenceSegment(source=five, start=0, end=left_end, strand="+", label="5prime")]
    if insert_nt:
        segments.append(
            ReferenceSegment(
                source="novel_insertion",
                start=0,
                end=len(insert_nt),
                strand="+",
                label="junction_insertion",
            )
        )
    segments.append(
        ReferenceSegment(
            source=three,
            start=right_start,
            end=len(three.sequence),
            strand="+",
            label="3prime",
        )
    )
    cdna = five.sequence[:left_end] + insert_nt + three.sequence[right_start:]
    return MutantTranscript(
        reference_transcript=reference_transcript or five,
        reference_segments=tuple(segments),
        cdna_sequence=cdna,
        mutant_protein_sequence=protein,
        annotator_name="synthetic-selection-fixture",
        evidence={"protein_completeness": "start_to_stop"} if evidence is None else evidence,
    )


@pytest.fixture
def fusion_candidates(genome, monkeypatch):
    """Real Varcode objects with mapped fusion boundaries, not patient observations."""
    from varcode import StructuralVariant
    from varcode.effects import GeneFusion
    from varcode.effect_candidates import EffectCandidate

    transcript = genome.transcript_by_id("ENST00000003084")  # CFTR
    partner = genome.transcript_by_id("ENST00000269305")  # TP53
    variant = StructuralVariant(
        "7", 117171168, "BND", mate_contig="17", mate_start=7577121,
        genome=genome)
    reference = transcript.protein_sequence
    changed = reference[:40] + "WQWQWQWQWQ" + partner.protein_sequence[50:]

    def build(
        primary_protein,
        alternative_protein=changed,
        alternative_partner=partner,
        *,
        left_aa=40,
        right_aa=50,
        insert_nt="TGGCAG" * 5,
        frame_shift=0,
    ):
        def outcome(protein, partner_tx):
            if protein is None:
                model = None
            elif "X" in protein:
                # Ambiguous residue cannot establish a definite protein change.
                from varcode import MutantTranscript
                model = MutantTranscript(
                    reference_transcript=transcript,
                    mutant_protein_sequence=protein,
                    annotator_name="synthetic-selection-fixture",
                    evidence={"protein_completeness": "start_to_stop"},
                )
            else:
                model = _mapped_fusion_model(
                    transcript,
                    partner_tx,
                    left_aa=left_aa,
                    right_aa=right_aa,
                    protein=protein,
                    insert_nt=insert_nt,
                    frame_shift=frame_shift,
                )
            return GeneFusion(variant, transcript, partner_tx, mutant_transcript=model)

        primary = outcome(primary_protein, partner)
        alternative = outcome(alternative_protein, alternative_partner)
        _set_extra_candidates(primary, (EffectCandidate(
            alternative, source="selection-fixture",
            evidence={"junction": "synthetic", "rna_support": None}),))
        monkeypatch.setattr(StructuralVariant, "effects", lambda self: [primary])
        return variant, primary, alternative

    return build, reference, changed, transcript, partner


@pytest.mark.parametrize("primary_kind", ["unchanged", "unresolved", "empty", "truncated", "ambiguous"])
def test_dna_fusion_selects_usable_alternative(fusion_candidates, primary_kind):
    from vaxrank.varcode_effects import select_varcode_effect_outcome

    build, reference, changed, transcript, partner = fusion_candidates
    primary_protein = {"unchanged": reference, "unresolved": None,
                       "empty": "", "truncated": reference[:40],
                       "ambiguous": reference[:40] + "X" + reference[41:]}[primary_kind]
    variant, primary, alternative = build(primary_protein)
    # The generic priority selector intentionally retains Varcode's semantics.
    assert select_varcode_effect_outcome(primary) is primary
    fragment = MutantProteinFragment.from_variant_dna(variant, 35)
    assert fragment is not None
    assert fragment.amino_acids == changed[23:67]
    assert fragment.mutant_amino_acid_start_offset == 17
    assert fragment.mutant_amino_acid_end_offset == 27
    assert fragment.predicted_effect() is alternative
    assert fragment.predicted_effect("multi_outcome") is primary
    assert fragment.predicted_effect("most_likely") is primary
    assert fragment.global_start_pos() == 23
    assert fragment.supporting_reference_transcripts == [transcript, partner]
    selection = fragment.dna_effect_selection
    assert selection["transcript_id"] == transcript.id
    assert selection["partner_transcript_id"] == partner.id
    assert selection["five_prime_transcript_id"] == transcript.id
    assert selection["three_prime_transcript_id"] == partner.id
    assert [
        (item["source"], item["evidence"]) for item in selection["candidate_path"]
    ] == [
        ("selection-fixture", {"junction": "synthetic", "rna_support": None}),
        ("varcode", {"sv_type": "BND"}),
    ]
    assert selection["candidate_path"][0]["outcomes"][0]["baseline"]["protein_sequence"] == reference
    assert selection["candidate_path"][0]["outcomes"][0]["mutant"]["protein_sequence"] == changed
    assert fragment.sequence_source == "varcode_translation"
    assert fragment.rna_evidence_method == fragment.rna_evidence_subject == ""
    assert fragment.n_alt_reads == fragment.n_alt_reads_supporting_protein_sequence == 0
    assert fragment.n_alt_fragments is None


@pytest.mark.parametrize("alternative_kind", ["unchanged", "unresolved", "empty", "truncated"])
def test_dna_fusion_without_usable_protein_returns_none(fusion_candidates, alternative_kind):
    build, reference, _changed, _transcript, _partner = fusion_candidates
    protein = {"unchanged": reference, "unresolved": None,
               "empty": "", "truncated": reference[:40]}[alternative_kind]
    variant, _, _ = build(None, protein)
    assert MutantProteinFragment.from_variant_dna(variant, 35) is None


def test_supplied_patient_baseline_survives_fallback_and_json(genome, monkeypatch):
    """A phased CFTR comparison must not revert to the canonical protein."""
    from types import SimpleNamespace
    from isovar import IsovarResult
    from varcode import GermlineContext
    from vaxrank.core_logic import vaccine_peptides_for_variant
    from vaxrank.native_serialization import from_native_json, to_native_json

    transcript = genome.transcript_by_id("ENST00000003084")
    variant = varcode.Variant("7", 117171154, "T", "A", genome)
    germline = varcode.Variant("7", 117171155, "T", "C", genome)
    effect = variant.effect_on_transcript(
        transcript, germline=GermlineContext.from_variants([germline]),
        phase_resolver=SimpleNamespace(in_cis=lambda *args: True))
    assert effect.short_description == "p.S159T"
    assert effect.original_protein_sequence[158] == "S"
    assert transcript.protein_sequence[158] == "L"
    result = IsovarResult(variant, None, effect, filter_values={"rna_support": False})
    monkeypatch.setattr("vaxrank.core_logic.predict_epitopes", lambda **kwargs: [])
    retained = []
    vaccine_peptides_for_variant(
        result, mhc_predictor=None, allow_dna_only_fallback=True,
        retained_protein_fragments=retained)
    assert len(retained) == 1
    fragment = retained[0]
    for value in (fragment, MutantProteinFragment.from_json(fragment.to_json()),
                  from_native_json(to_native_json(fragment), MutantProteinFragment)):
        selected = value.predicted_effect()
        assert selected.short_description == "p.S159T"
        assert selected.original_protein_sequence[158] == "S"
        assert selected.mutant_protein_sequence[158] == "T"
        assert value.dna_effect_selection == fragment.dna_effect_selection

    # Effect graph node classes must go through the same finite registry as
    # ordinary native fields; nested metadata must not reopen arbitrary imports.
    import json
    payload = json.loads(to_native_json(fragment))
    payload["annotated_effect"]["nodes"]["__value__"][0]["__value__"][0] = {
        "__module__": "os", "__name__": "system"}
    with pytest.raises(ValueError, match="not permitted"):
        from_native_json(json.dumps(payload), MutantProteinFragment)


def test_supplied_empty_or_unresolved_effects_do_not_reannotate(genome):
    from varcode.effects import Unresolved

    variant = varcode.Variant("7", 117171154, "T", "A", genome)
    transcript = genome.transcript_by_id("ENST00000003084")
    unresolved = Unresolved(variant, transcript, mechanism="supplied_rna",
                            reason="The supplied RNA lacks a mapped baseline")
    assert MutantProteinFragment.from_variant_dna(variant, 35) is not None
    for effects in ([], [unresolved]):
        assert MutantProteinFragment.from_variant_dna(variant, 35, effects=effects) is None


def test_dna_fusion_selection_survives_json_and_subsequences(fusion_candidates):
    build, reference, _changed, _transcript, _partner = fusion_candidates
    variant, primary, alternative = build(reference)
    fragment = MutantProteinFragment.from_variant_dna(variant, 35)
    restored = MutantProteinFragment.from_json(fragment.to_json())
    assert restored.dna_effect_selection == fragment.dna_effect_selection
    assert restored.predicted_effect() is alternative
    assert restored.supporting_reference_transcripts == fragment.supporting_reference_transcripts
    for offset, part in restored.generate_subsequences(25):
        assert part.dna_effect_selection == restored.dna_effect_selection
        assert part.predicted_effect() is alternative
        assert part.global_start_pos() == restored.global_start_pos() + offset
    # A changed annotation must not attach a different effect to saved residues.
    _set_extra_candidates(primary, ())
    assert restored.predicted_effect() is None


def test_dna_fusion_ties_use_partner_identity_not_producer_order(fusion_candidates, genome):
    build, _reference, changed, _transcript, partner = fusion_candidates
    other = genome.transcript_by_id("ENST00000357654")  # BRCA1
    variant, primary, alternative = build(changed, changed, other)
    assert partner.id < other.id
    assert MutantProteinFragment.from_variant_dna(variant, 35).predicted_effect() is primary
    from varcode.effect_candidates import EffectCandidate
    _set_primary_effects(primary, (alternative,))
    _set_extra_candidates(primary, (EffectCandidate(primary),))
    assert MutantProteinFragment.from_variant_dna(variant, 35).predicted_effect() is primary


def test_dna_fusion_prefers_longest_usable_protein(fusion_candidates):
    build, _reference, changed, _transcript, _partner = fusion_candidates
    variant, _primary, alternative = build(changed, changed + "WQWQ")
    assert MutantProteinFragment.from_variant_dna(variant, 35).predicted_effect() is alternative


def test_dna_unresolved_high_priority_does_not_hide_usable_lower_priority(fusion_candidates):
    from varcode.effects import Substitution
    from varcode.effect_candidates import EffectCandidate
    build, reference, _changed, transcript, _partner = fusion_candidates
    variant, primary, _alternative = build(None, None)
    substitution = Substitution(variant, transcript, 40, reference[40], "W")
    _set_extra_candidates(primary, (EffectCandidate(substitution),))
    fragment = MutantProteinFragment.from_variant_dna(variant, 35)
    assert fragment is not None
    assert fragment.predicted_effect() is substitution


def test_partial_fusion_observation_is_not_compared_as_a_whole_protein(fusion_candidates):
    from dataclasses import replace
    build, _reference, changed, _transcript, _partner = fusion_candidates
    variant, _primary, alternative = build(None, changed[30:65])
    alternative.mutant_transcript = replace(
        alternative.mutant_transcript, evidence={"protein_completeness": "partial_both"})
    assert MutantProteinFragment.from_variant_dna(variant, 35) is None


@pytest.mark.parametrize(
    "legacy_evidence",
    [{}, None, {"protein_completeness": "unknown"}, {"protein_completeness": "unrecognized_state"}],
)
def test_legacy_model_without_declared_completeness_is_unknown_and_rejected(
    fusion_candidates, genome, legacy_evidence
):
    """Missing or unrecognized completeness on a supplied MutantTranscript is UNKNOWN (#1006).

    Effects with no MutantTranscript model (where the DNA effect itself
    establishes the sequence) keep their existing behavior.
    """
    from dataclasses import replace
    from varcode import ProteinCompleteness
    from varcode.effects import Substitution

    build, reference, changed, transcript, _partner = fusion_candidates
    variant, _primary, alternative = build(None, changed)
    legacy_model = replace(alternative.mutant_transcript, evidence=legacy_evidence)
    assert legacy_model.protein_completeness == ProteinCompleteness.UNKNOWN
    alternative.mutant_transcript = legacy_model
    assert MutantProteinFragment.from_variant_dna(variant, 35) is None

    # A DNA effect with no transcript model still works as before.
    point_variant = varcode.Variant("7", 117171154, "T", "A", genome)
    bare_effect = Substitution(point_variant, transcript, 158, reference[158], "W")
    assert getattr(bare_effect, "mutant_transcript", None) is None
    bare_fragment = MutantProteinFragment.from_variant_dna(point_variant, 35, effects=[bare_effect])
    assert bare_fragment is not None
    assert bare_fragment.dna_effect_selection["mutation_start"] == 158
    assert bare_fragment.dna_effect_selection["mutation_end"] == 159


def test_dna_wide_change_preserves_actual_window_coordinates(fusion_candidates):
    build, reference, _changed, _transcript, partner = fusion_candidates
    changed = reference[:40] + "WQ" * 80 + partner.protein_sequence[50:]
    variant, _, alternative = build(None, changed, insert_nt="TGGCAG" * 80)
    fragment = MutantProteinFragment.from_variant_dna(variant, 35)
    start = fragment.global_start_pos()
    assert start == 23
    assert fragment.amino_acids == changed[23:217]
    assert fragment.mutant_amino_acid_start_offset == 17
    assert fragment.mutant_amino_acid_end_offset == 177
    for offset, part in fragment.generate_subsequences(25):
        assert part.global_start_pos() == start + offset
        assert part.amino_acids == changed[start + offset:start + offset + 25]
        assert part.predicted_effect() is alternative


def test_dna_long_frameshift_preserves_full_tail_and_coincidental_c_terminus(genome):
    """Long frameshifts keep the entire tail + upstream flank, even if the last AA matches WT."""
    from varcode.effects import FrameShift

    transcript = genome.transcript_by_id("ENST00000003084")  # CFTR
    reference = transcript.protein_sequence
    # 79 novel residues + 1 residue deliberately matching reference[-1]
    tail = ("AHSGRDRPWSGKESTGAIPKEVPGPSWSLLDLKTGSCTSRWESAWSGLSPRTGRCGSEEASTLTIPAAPVGLRWLVRWQ"
            + reference[-1])
    assert len(tail) == 80
    mut_protein = reference[:250] + tail
    variant = varcode.Variant("7", 117171154, "T", "", genome)
    effect = FrameShift(variant, transcript, 250, tail)
    fragment = MutantProteinFragment.from_variant_dna(variant, 35, effects=[effect])
    assert fragment is not None
    # Full 80-aa tail (including coincidental reference[-1]) + 17-aa upstream WT flank = 97 aa
    assert fragment.dna_effect_selection["mutation_start"] == 250
    assert fragment.dna_effect_selection["mutation_end"] == 330
    assert fragment.global_start_pos() == 233
    assert fragment.amino_acids == mut_protein[233:330]
    assert fragment.mutant_amino_acid_start_offset == 17
    assert fragment.mutant_amino_acid_end_offset == 97


def test_dna_in_frame_fusion_centers_on_junction(fusion_candidates):
    """In-frame A::B fusions preserve the zero-width junction offset via Varcode (#1006)."""
    build, reference, _changed, _transcript, partner = fusion_candidates
    partner_seq = partner.protein_sequence
    fusion_protein = reference[:200] + partner_seq[100:]
    variant, _, alternative = build(
        None,
        fusion_protein,
        left_aa=200,
        right_aa=100,
        insert_nt="",
    )
    assert alternative.altered_protein_interval == (200, 200)
    fragment = MutantProteinFragment.from_variant_dna(variant, 35)
    assert fragment is not None
    assert fragment.dna_effect_selection["mutation_start"] == 200
    assert fragment.dna_effect_selection["mutation_end"] == 200
    assert len(fragment.amino_acids) == 35
    assert fragment.global_start_pos() == 183
    assert fragment.amino_acids == fusion_protein[183:218]
    assert fragment.mutant_amino_acid_start_offset == 17
    assert fragment.mutant_amino_acid_end_offset == 17
    # Only peptides spanning the junction overlap the mutation.
    assert fragment.interval_overlaps_mutation(12, 21)
    assert not fragment.interval_overlaps_mutation(17, 26)
    assert not fragment.interval_overlaps_mutation(8, 17)


def test_dna_unmapped_fusion_interval_is_distinguished_from_known_junction(genome):
    """A fusion without mapped partner coordinates has altered_protein_interval=None and is skipped (#1006)."""
    from varcode import MutantTranscript, StructuralVariant
    from varcode.effects import GeneFusion

    five = genome.transcript_by_id("ENST00000003084")  # CFTR
    three = genome.transcript_by_id("ENST00000269305")  # TP53
    variant = StructuralVariant(
        "7", 117171168, "BND", mate_contig="17", mate_start=7577121, genome=genome
    )
    fusion_protein = five.protein_sequence[:200] + three.protein_sequence[100:]
    unmapped_model = MutantTranscript(
        reference_transcript=five,
        mutant_protein_sequence=fusion_protein,
        annotator_name="unmapped-fusion",
        evidence={"protein_completeness": "start_to_stop"},
    )
    unmapped_effect = GeneFusion(variant, five, three, mutant_transcript=unmapped_model)
    assert unmapped_effect.local_modifies_protein_sequence is True
    assert unmapped_effect.altered_protein_interval is None
    assert MutantProteinFragment.from_variant_dna(variant, 35, effects=[unmapped_effect]) is None


def test_dna_out_of_frame_fusion_preserves_full_novel_tail(fusion_candidates):
    """Out-of-frame fusions keep the full novel C-terminal tail plus 5' flank."""
    build, reference, _changed, _transcript, _partner = fusion_candidates
    # Include a coincidental reference[-1] at the C-terminus to ensure it is not trimmed.
    novel_tail = "WQ" * 29 + "W" + reference[-1]  # 60 novel residues
    fusion_protein = reference[:200] + novel_tail
    variant, _, alternative = build(
        None,
        fusion_protein,
        left_aa=200,
        right_aa=100,
        insert_nt="",
        frame_shift=1,
    )
    assert alternative.altered_protein_interval == (200, 260)
    fragment = MutantProteinFragment.from_variant_dna(variant, 35)
    assert fragment is not None
    assert fragment.dna_effect_selection["mutation_start"] == 200
    assert fragment.dna_effect_selection["mutation_end"] == 260
    assert fragment.global_start_pos() == 183
    assert fragment.amino_acids == fusion_protein[183:260]
    assert fragment.mutant_amino_acid_start_offset == 17
    assert fragment.mutant_amino_acid_end_offset == 77


def test_dna_stop_loss_preserves_full_extension(genome):
    """Stop-loss extensions preserve the entire C-terminal extension plus upstream flank."""
    from varcode.effects import StopLoss

    transcript = genome.transcript_by_id("ENST00000003084")
    reference = transcript.protein_sequence
    extension = "WQ" * 25  # 50-aa C-terminal extension
    mut_protein = reference + extension
    variant = varcode.Variant("7", 117171154, "T", "A", genome)
    effect = StopLoss(variant, transcript, "", extension)
    fragment = MutantProteinFragment.from_variant_dna(variant, 35, effects=[effect])
    assert fragment is not None
    assert fragment.dna_effect_selection["mutation_start"] == len(reference)
    assert fragment.dna_effect_selection["mutation_end"] == len(mut_protein)
    assert fragment.global_start_pos() == len(reference) - 17
    assert fragment.amino_acids == mut_protein[len(reference) - 17:]
    assert fragment.mutant_amino_acid_start_offset == 17
    assert fragment.mutant_amino_acid_end_offset == 67


def _write_prc1_germline_vcf(path, gt):
    path.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\n"
        f"chr15\t90970444\t.\tT\tC\t.\tPASS\t.\tGT\t{gt}\n",
        encoding="utf-8",
    )


def test_dna_fallback_applies_germline_context_colo829_prc1(tmp_path):
    """COLO829 PRC1 p.G507E + cis-germline p.Y511C (#1009, openvax/isovar#758).

    - Without germline context, DNA fallback emits unphased reference Y511.
    - With homozygous germline Y511C, DNA fallback emits C511 in both the mutant
      fragment and its WT comparator and preserves the germline effect on replay.
    - With unphased heterozygous germline Y511C, both trans and cis phase
      hypotheses remain attached on annotated_effect.
    """
    from pyensembl import EnsemblRelease

    grch38 = EnsemblRelease(93)
    somatic = varcode.Variant("15", 90970456, "C", "T", genome=grch38)

    # Without germline context -> reference Y511
    frag_ref = MutantProteinFragment.from_variant_dna(somatic, 25)
    assert frag_ref is not None
    assert "FEGTVYHSP" in frag_ref.amino_acids
    assert "FEGTVCHSP" not in frag_ref.amino_acids

    # Homozygous germline Y511C -> guaranteed cis C511 in mutant and WT comparator
    hom_vcf = tmp_path / "prc1_hom.vcf"
    _write_prc1_germline_vcf(hom_vcf, "1/1")
    hom_germline = varcode.load_vcf(str(hom_vcf), genome=grch38)

    frag_hom = MutantProteinFragment.from_variant_dna(somatic, 25, germline=hom_germline)
    assert frag_hom is not None
    assert "FEGTVCHSP" in frag_hom.amino_acids
    assert "FEGTVYHSP" not in frag_hom.amino_acids
    assert frag_hom.annotated_effect is not None
    wt = frag_hom.wildtype_peptide_at(frag_hom.mutant_amino_acid_start_offset - 2, 9)
    assert wt == "IFGGTVCHS"
    # Predicted effect lookup and JSON round-trip retain the germline-phased effect
    assert frag_hom.predicted_effect() is not None
    assert "FEGTVCHSP" in frag_hom.predicted_effect().mutant_protein_sequence
    reloaded = MutantProteinFragment.from_json(frag_hom.to_json())
    assert reloaded.amino_acids == frag_hom.amino_acids
    assert reloaded.predicted_effect() is not None
    assert "FEGTVCHSP" in reloaded.predicted_effect().mutant_protein_sequence

    # Heterozygous unphased germline Y511C -> retains both trans and cis candidates
    het_vcf = tmp_path / "prc1_het.vcf"
    _write_prc1_germline_vcf(het_vcf, "0/1")
    het_germline = varcode.load_vcf(str(het_vcf), genome=grch38)

    frag_het = MutantProteinFragment.from_variant_dna(somatic, 25, germline=het_germline)
    assert frag_het is not None
    candidates = getattr(frag_het.annotated_effect, "candidates", ()) or ()
    phases = {phase_rel for c in candidates for _, phase_rel in (getattr(c, "phase", None) or ())}
    assert phases == {"cis", "trans"}


def test_dna_only_cli_and_rna_fallback_honor_germline_vcf_colo829_prc1(tmp_path):
    """Both DNA-only CLI (no --bam) and run_vaxrank fallback honor --germline-vcf (#1009)."""
    from isovar import IsovarResult, ReadEvidence
    from mhctools import RandomBindingPredictor
    from pyensembl import EnsemblRelease
    from vaxrank.cli.entry_point import run_cli
    from vaxrank.core_logic import run_vaxrank
    from vaxrank.epitope_config import EpitopeConfig
    from vaxrank.vaccine_config import VaccineConfig

    grch38 = EnsemblRelease(93)
    somatic_vcf = tmp_path / "prc1_somatic.vcf"
    somatic_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr15\t90970456\t.\tC\tT\t.\tPASS\t.\n",
        encoding="utf-8",
    )
    hom_vcf = tmp_path / "prc1_hom.vcf"
    _write_prc1_germline_vcf(hom_vcf, "1/1")

    # 1) DNA-only CLI (no --bam) with --germline-vcf emits germline-phased C511
    txt_report = tmp_path / "dna_only_germline.txt"
    run_cli([
        "--vcf", str(somatic_vcf),
        "--germline-vcf", str(hom_vcf),
        "--reference-fallback", "always",
        "--genome", "GRCh38",
        "--ensembl-release", "93",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*01:01,HLA-B*08:01",
        "--mhc-peptide-lengths", "9",
        "--vaccine-peptide-length", "25",
        "--padding-around-mutation", "0",
        "--min-epitope-score", "1e-100",
        "--no-processing-aware-annotation",
        "--output-dir", str(tmp_path / "out_dna_only"),
        "--output-ascii-report", str(txt_report),
    ])
    report_text = txt_report.read_text(encoding="utf-8")
    assert "FEGTVCHSP" in report_text
    assert "FEGTVYHSP" not in report_text

    # 2) RNA-fallback path when IsovarResult carries an unphased predicted_effect
    #    (simulating pre-isovar#758 run_isovar with 0 RNA reads at the locus)
    somatic = varcode.Variant("15", 90970456, "C", "T", genome=grch38)
    hom_germline = varcode.load_vcf(str(hom_vcf), genome=grch38)
    unphased_effect = somatic.effects().top_priority_effect()
    assert "FEGTVYHSP" in unphased_effect.mutant_protein_sequence
    empty_isovar = IsovarResult(
        variant=somatic,
        read_evidence=ReadEvidence(
            trimmed_base1_start=somatic.start, trimmed_ref="C", trimmed_alt="T",
            ref_reads=[], alt_reads=[], other_reads=[],
        ),
        predicted_effect=unphased_effect,
        sorted_protein_sequences=[],
        filter_values={"rna_support": False},
    )
    res = run_vaxrank(
        isovar_results=[empty_isovar],
        mhc_predictor=RandomBindingPredictor(
            alleles=["HLA-A*01:01", "HLA-B*08:01"], default_peptide_lengths=[9]
        ),
        vaccine_peptide_length=25,
        vaccine_config=VaccineConfig(padding_around_mutation=0),
        epitope_config=EpitopeConfig(min_epitope_score=1e-100),
        allow_dna_only_fallback=True,
        germline_variants=hom_germline,
    )
    assert res.ranked_vaccine_peptides
    top_vp = res.ranked_vaccine_peptides[0][1][0]
    assert "FEGTVCHSP" in top_vp.amino_acids
    assert "FEGTVYHSP" not in top_vp.amino_acids


def test_resolve_reference_fallback_rejects_contradictions_and_handles_omission():
    """Explicit reference_fallback is never silently reversed by allow_dna_only_fallback (#1176)."""
    from vaxrank.core_logic import resolve_reference_fallback

    # Omission and legacy boolean-only translation
    assert resolve_reference_fallback() == "never"
    assert resolve_reference_fallback(None, None) == "never"
    assert resolve_reference_fallback(None, False) == "never"
    assert resolve_reference_fallback(None, True) == "always"

    # Explicit mode without legacy boolean
    assert resolve_reference_fallback("never") == "never"
    assert resolve_reference_fallback("rna_alt") == "rna_alt"
    assert resolve_reference_fallback("always") == "always"

    # Explicit mode with consistent boolean
    assert resolve_reference_fallback("never", False) == "never"
    assert resolve_reference_fallback("always", True) == "always"
    assert resolve_reference_fallback("rna_alt", True) == "rna_alt"

    # Contradictory explicit combinations raise ValueError loudly
    with pytest.raises(ValueError, match="Contradictory fallback settings"):
        resolve_reference_fallback("never", allow_dna_only_fallback=True)
    with pytest.raises(ValueError, match="Contradictory fallback settings"):
        resolve_reference_fallback("always", allow_dna_only_fallback=False)
    with pytest.raises(ValueError, match="Contradictory fallback settings"):
        resolve_reference_fallback("rna_alt", allow_dna_only_fallback=False)
    with pytest.raises(ValueError, match="reference_fallback must be one of"):
        resolve_reference_fallback("bogus")
    with pytest.raises(ValueError, match="allow_dna_only_fallback must be a bool or None"):
        resolve_reference_fallback(None, allow_dna_only_fallback="yes")  # type: ignore[arg-type]
