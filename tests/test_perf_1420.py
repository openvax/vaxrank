"""Regression and parity tests for Wave 3 CPU optimizations (#1420)."""

import random

import pytest
from mhctools import Prediction
from pyensembl import cached_release
import varcode

from vaxrank import CandidateEpitope
from vaxrank.combined_score_dsl import (
    combined_score_binding_names,
    combined_score_bindings,
    evaluate_combined_score,
    parse_combined_score_expr,
)
from vaxrank.core_logic import vaccine_peptides_from_epitopes
from vaxrank.manufacturability_config import ManufacturabilityConfig
from vaxrank.mutant_protein_fragment import MutantProteinFragment
from vaxrank.report_selection import window_view
from vaxrank.vaccine_antigen import VaccineAntigen
from vaxrank.vaccine_config import VaccineConfig
from vaxrank.window_selection import WindowSelection


def _make_fragment_and_epitopes(length: int, epitope_positions: list[int], *, seed: int = 7):
    genome = cached_release(93)
    variant = varcode.Variant("1", 69511, "A", "G", genome=genome)
    rng = random.Random(seed)
    aa = "".join(rng.choices("ACDEFGHIKLMNPQRSTVWY", k=length))
    frag = MutantProteinFragment(
        variant=variant,
        gene_name="LARGE1",
        amino_acids=aa,
        mutant_amino_acid_start_offset=20,
        mutant_amino_acid_end_offset=length,
        supporting_reference_transcripts=(),
        n_overlapping_reads=50,
        n_alt_reads=25,
        n_ref_reads=25,
        n_alt_reads_supporting_protein_sequence=25,
    )
    epitopes = []
    for pos in epitope_positions:
        seq = aa[pos : pos + 9]
        pred = Prediction(
            source_sequence_name="LARGE1",
            offset=pos,
            peptide=seq,
            allele="HLA-A*02:01",
            kind="pMHC_affinity",
            score=0.8,
            value=40.0 + (pos % 100),
            percentile_rank=0.4,
            predictor_name="mhcflurry",
            predictor_version="2.2.0",
        )
        epitopes.append(
            CandidateEpitope(
                sequence=seq,
                offset=pos,
                source_sequence=aa,
                predictions={"pMHC_affinity": {"mhcflurry": {"2.2.0": [pred]}}},
                per_allele_scores={"HLA-A*02:01": 0.8},
                overlaps_targetable=True,
                occurs_in_reference=False,
            )
        )
    return variant, frag, epitopes


def test_candidate_window_coordinates_prunes_empty_spans_and_matches_sort_order():
    from vaxrank import candidate_window_coordinates

    variant, frag, epitopes = _make_fragment_and_epitopes(200, [80, 95, 160])
    target_spans = sorted((e.offset, e.offset + len(e.sequence)) for e in epitopes)
    base_antigen = VaccineAntigen.from_mutant_protein_fragment(frag)

    coords = candidate_window_coordinates(
        frag,
        lengths=range(15, 26),
        required_spans=reversed(target_spans),
        targetable_mask=base_antigen.targetable_mask,
    )
    # Build reference coordinates via sorted_subsequences + brute-force span check.
    expected = []
    for length in range(15, 26):
        for off, sub in frag.sorted_subsequences(subsequence_length=length):
            end = off + len(sub)
            if not base_antigen.interval_is_targetable(off, end):
                continue
            if any(off <= ts and te <= end for ts, te in target_spans):
                expected.append((off, end))
    assert coords == expected
    # Zero-epitope regions (e.g. offsets 0..55) are skipped before object allocation.
    assert len(coords) < 500
    assert all(not (end <= 80) for _, end in coords)


def test_window_coordinates_require_complete_spans_and_preserve_short_sources():
    from vaxrank import candidate_window_coordinates

    _, fragment, _ = _make_fragment_and_epitopes(30, [])
    antigen = VaccineAntigen.from_mutant_protein_fragment(fragment)
    assert candidate_window_coordinates(antigen, lengths=[40], required_spans=[]) == []
    assert candidate_window_coordinates(antigen, lengths=[40], required_spans=[(20, 30)]) == [(0, 30)]
    # A later, shorter epitope fits even when an earlier epitope extends past the window.
    spans = [(0, 20), (4, 9)]
    assert candidate_window_coordinates(antigen, lengths=[9], required_spans=spans) == [
        (i, i + 9) for i in range(5)
    ]
    with pytest.raises(ValueError, match="outside"):
        candidate_window_coordinates(antigen, lengths=[10], required_spans=[(25, 31)])


def test_selected_combined_score_bindings_matches_full_bindings_and_skips_unparse(monkeypatch):
    import ast
    from vaxrank import selected_combined_score_bindings

    variant, frag, epitopes = _make_fragment_and_epitopes(60, [25, 32])
    selected = vaccine_peptides_from_epitopes(
        variant=variant,
        long_protein_fragment=frag,
        epitopes=epitopes,
        vaccine_config=VaccineConfig(preferred_peptide_length=25, min_peptide_length=15, max_peptide_length=25),
        manufacturability_config=ManufacturabilityConfig(),
    )
    assert len(selected) == 1
    vp = selected[0]

    for expr in (
        "sqrt(n_rna_alt) * target_epitope_score",
        "target_epitope_score + self_epitope_score",
        "log1p(n_alt_reads) * target_epitope_score + n_mutant_amino_acids",
        "effective_expression * target_epitope_score",
    ):
        tree = parse_combined_score_expr(expr)
        needed = combined_score_binding_names(tree)
        full = combined_score_bindings(vp)
        subset = selected_combined_score_bindings(vp, needed)
        assert subset == {name: full[name] for name in needed}

    # Hot-path evaluation of a pre-parsed AST must never call ast.unparse on success.
    def fail_unparse(_tree):
        raise AssertionError("ast.unparse must only run on evaluation failure")

    monkeypatch.setattr(ast, "unparse", fail_unparse)
    tree = parse_combined_score_expr("sqrt(n_rna_alt) * target_epitope_score")
    score = evaluate_combined_score(tree, vp)
    assert score == pytest.approx(5.0 * vp.target_epitope_score)


def test_retained_windows_isolate_epitopes_and_skip_unused_sort_keys():
    variant, frag, epitopes = _make_fragment_and_epitopes(
        180, [30, 35, 90, 95, 145, 150]
    )
    cfg = VaccineConfig(
        window_selection={},
        min_peptide_length=15,
        max_peptide_length=25,
        preferred_peptide_length=25,
        max_windows_per_antigen_source=3,
    )
    selected = vaccine_peptides_from_epitopes(
        variant=variant,
        long_protein_fragment=frag,
        epitopes=epitopes,
        vaccine_config=cfg,
        manufacturability_config=ManufacturabilityConfig(),
    )
    assert len(selected) == 3

    # Retained epitopes must have isolated mutable prediction mappings from parent epitopes.
    retained_ep = selected[0].epitopes[0]
    parent = next(e for e in epitopes if e.sequence == retained_ep.sequence)
    retained_ep.predictions["pMHC_affinity"]["extra_test"] = {}
    assert "extra_test" not in parent.predictions["pMHC_affinity"]
    audit_detail = selected[0].window_selection_audit["target_details"][0]
    audit_detail["allele_scores"].clear()
    assert all(e.per_allele_scores for e in epitopes)

    # Non-competing alternatives omit ordering_key while selected winners retain it.
    alts = selected[0].window_selection_audit["alternatives"]
    selected_alts = [a for a in alts if a["selected"]]
    non_selected_alts = [a for a in alts if not a["selected"]]
    assert len(selected_alts) == 3
    assert all(a["ordering_key"] is not None for a in selected_alts)
    assert any(a["ordering_key"] is None for a in non_selected_alts)


def test_select_source_windows_batches_serum_cleavage_models(monkeypatch):
    from vaxrank import window_selection
    from vaxrank.peptide import PeptideConstructConfig

    variant, frag, epitopes = _make_fragment_and_epitopes(80, [25, 30, 50, 55])
    # First obtain the base full-length peptide without serum exposure (which
    # belongs on peptide.window_selection rather than shared vaccine_peptides).
    base_vp = vaccine_peptides_from_epitopes(
        variant=variant,
        long_protein_fragment=frag,
        epitopes=epitopes,
        vaccine_config=VaccineConfig(
            min_peptide_length=len(frag),
            max_peptide_length=len(frag),
            preferred_peptide_length=len(frag),
            max_windows_per_antigen_source=None,
        ),
        manufacturability_config=ManufacturabilityConfig(),
    )
    assert len(base_vp) == 1

    options = PeptideConstructConfig(
        min_antigen_length_aa=15,
        max_antigen_length_aa=20,
        window_selection=WindowSelection(serum_models=("fap-endo-gp",), serum_weight=0.25),
    )
    batch_sizes: list[int] = []
    orig_audit = window_selection.audit_peptidase_inputs

    def spy_audit(substrates, model):
        batch_sizes.append(len(substrates))
        return orig_audit(substrates, model)

    monkeypatch.setattr(window_selection, "audit_peptidase_inputs", spy_audit)
    refined = window_selection.optimize_peptide_windows(
        [(variant, base_vp)],
        options,
        source_limit=2,
    )
    assert len(refined) == 1
    assert len(refined[0][1]) >= 1
    # First call batches all unique candidate sequences at once instead of 1-by-1.
    assert len(batch_sizes) == 1 and batch_sizes[0] > 10


def test_window_view_linear_preview_matches_sorted_order():
    alternatives = [
        {"sequence": f"SEQ{i:03d}", "input_order": i, "eligible": i % 4 != 0,
         "selection_rank": (i if i in (1, 2, 3, 4) else None),
         "selected": i == 1, "decision_reason": "selected_source_window" if i == 1 else "window_limit"}
        for i in range(100)
    ]
    audit = {
        "algorithm": "non_overlapping_source_windows",
        "decision": alternatives[1],
        "alternatives": alternatives,
        "parent_window": {"sequence": "A" * 20, "start": 0, "end": 10},
    }
    view = window_view(audit, "SEQ001")
    assert view is not None
    assert view["alternative_count"] == 100
    assert [a["sequence"] for a in view["alternatives"]] == [
        "SEQ002", "SEQ003", "SEQ004"
    ]
    # Only append a fourth alternative when the first rejection is absent.
    alternatives[4]["eligible"] = True
    assert [a["sequence"] for a in window_view(audit, "SEQ001")["alternatives"]] == [
        "SEQ002", "SEQ003", "SEQ004", "SEQ000"
    ]


def test_window_priority_breaks_ties_before_synthesis_scoring(monkeypatch):
    from vaxrank.vaccine_peptide import VaccinePeptide

    variant, fragment, epitopes = _make_fragment_and_epitopes(60, [30])
    compared_lengths = set()
    original = VaccinePeptide.lexicographic_sort_key

    def record_key(peptide):
        compared_lengths.add(len(peptide.amino_acids))
        return original(peptide)

    monkeypatch.setattr(VaccinePeptide, "lexicographic_sort_key", record_key)
    selected = vaccine_peptides_from_epitopes(
        variant, fragment, epitopes,
        vaccine_config=VaccineConfig(
            window_selection={}, min_peptide_length=15, max_peptide_length=25,
            preferred_peptide_length=20, max_windows_per_antigen_source=1,
        ),
    )
    assert len(selected[0].amino_acids) == 20
    assert compared_lengths == {20}
    source_window = selected[0].window_selection_audit["source_window"]
    assert source_window["start"] > 0
    assert source_window["required_targets"] == [[epitopes[0].sequence, "HLA-A*02:01", 30]]
