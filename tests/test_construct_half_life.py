"""Composed final-construct whole-peptide half-life, cache IO, report, and CLI audit tests (#429)."""

from __future__ import annotations

from dataclasses import replace

import pandas as pd
import pytest
from mhctools import PeptideInput
from mhctools.peptidases import get_cleavage_model
from topiary import CachedPredictor, TopiaryPredictor

from vaxrank.cleavage_inference import audit_peptidase_inputs
from vaxrank.cli.entry_point import run_cli
from vaxrank.construct_audit import (
    audit_construct_sequence,
    save_construct_sequences,
    write_construct_audits,
)
from vaxrank.construct_half_life import (
    PLIFEPRED2_UNVERIFIED_HOURS_NOTE,
    ConstructHalfLifeAssessment,
    WholePeptideHalfLifeObservation,
    assess_construct_half_life,
    assess_constructs_half_life,
    rank_construct_audits_with_half_life,
)
from vaxrank.construct_sequence import (
    ConstructChemicalModification,
    ConstructSequenceEdit,
)
from vaxrank.native_serialization import from_native_json, to_native_json
from vaxrank.peptide import peptide_construct_from_sequence, write_peptide_outputs
from vaxrank.window_selection import SERUM_PANEL

from .test_construct_audit import RecordingPredictor, jlf_construct
from .test_construct_sequence import DOCUMENTED, JLF, NATIVE, RATIONALE, construct
from .test_reference_proteome import create_mock_genome


class RecordingWholePeptidePredictor(TopiaryPredictor):
    """Test double that enforces predict_from_named_peptides (never fragment scanning)."""

    def __init__(self, row_factory):
        self.calls = []
        self._row_factory = row_factory

    def predict_from_named_sequences(self, sequences):
        raise AssertionError("Whole-peptide half-life must not call predict_from_named_sequences")

    def predict_from_fragments(self, fragments):
        raise AssertionError("Whole-peptide half-life must not call predict_from_fragments")

    def predict_from_named_peptides(self, name_to_peptide_dict):
        self.calls.append(dict(name_to_peptide_dict))
        rows = []
        for name, peptide in name_to_peptide_dict.items():
            rows.extend(self._row_factory(name, peptide))
        return pd.DataFrame(rows)


def _row(
    name: str,
    peptide: str,
    *,
    kind: str = "serum_half_life",
    score: float | None = 1.5,
    value: float | None = 4.0,
    allele: str = "",
    method: str = "software_half_life",
    version: str = "1.0",
    offset: int = 0,
    length: int | None = None,
):
    return {
        "source_sequence_name": name,
        "peptide": peptide,
        "peptide_offset": offset,
        "peptide_length": len(peptide) if length is None else length,
        "allele": allele,
        "kind": kind,
        "score": score,
        "value": value,
        "affinity": None,
        "percentile_rank": None,
        "prediction_method_name": method,
        "predictor_version": version,
        "n_flank": "",
        "c_flank": "",
    }


def test_final_construct_uses_predict_from_named_peptides_not_fragments_or_inner_ligands():
    native_record = construct(NATIVE)
    edited_record = jlf_construct()
    assert edited_record.sequence == JLF
    assert edited_record.sequence != native_record.sequence

    predictor = RecordingWholePeptidePredictor(
        lambda name, seq: [
            _row(name, seq, kind="serum_half_life", score=2.0 if seq.endswith("KK") else 0.5, value=6.0 if seq.endswith("KK") else 1.5)
        ]
    )
    native_assessment = assess_construct_half_life(native_record, predictor)
    edited_assessment = assess_construct_half_life(edited_record, predictor)

    assert predictor.calls == [
        {native_record.cache_identity: NATIVE},
        {edited_record.cache_identity: JLF},
    ]
    assert native_assessment.status == "observations_returned"
    assert edited_assessment.status == "observations_returned"
    assert native_assessment.observations[0].score == 0.5
    assert edited_assessment.observations[0].score == 2.0

    # Inner MHC ligand rows (shorter than complete final construct) must fail validation.
    inner_ligand_predictor = RecordingWholePeptidePredictor(
        lambda name, seq: [_row(name, seq[:9], kind="serum_half_life", offset=0, length=9)]
    )
    failed = assess_construct_half_life(edited_record, inner_ligand_predictor)
    assert failed.status == "failed"
    assert "complete final construct" in failed.error_message


def test_serum_blood_and_pmhc_stability_stay_distinct():
    record = jlf_construct()
    predictor = RecordingWholePeptidePredictor(
        lambda name, seq: [
            _row(name, seq, kind="serum_half_life", score=1.2, value=3.5, method="serum_model"),
            _row(name, seq, kind="blood_half_life", score=2.8, value=9.0, method="blood_model"),
        ]
    )
    assessment = assess_construct_half_life(record, predictor)
    assert assessment.status == "observations_returned"
    serum_obs = assessment.observations_for_kind("serum_half_life")
    blood_obs = assessment.observations_for_kind("blood_half_life")
    assert len(serum_obs) == 1 and serum_obs[0].value == 3.5
    assert len(blood_obs) == 1 and blood_obs[0].value == 9.0
    assert all(obs.allele == "" for obs in assessment.observations)

    with pytest.raises(ValueError, match="pMHC_stability"):
        assessment.observations_for_kind("pMHC_stability")
    with pytest.raises(ValueError, match="pMHC_stability"):
        WholePeptideHalfLifeObservation(
            peptide=JLF,
            kind="pMHC_stability",
            predictor_name="netmhcstabpan",
            predictor_version="1.0",
            score=0.5,
        )

    # A predictor returning pMHC_stability must never be folded into whole-peptide half-life.
    stab_predictor = RecordingWholePeptidePredictor(
        lambda name, seq: [_row(name, seq, kind="pMHC_stability", score=0.9, value=5.0)]
    )
    stab_failed = assess_construct_half_life(record, stab_predictor)
    assert stab_failed.status == "failed"
    assert "pMHC_stability" in stab_failed.error_message

    # Allele-scoped rows are rejected so observations remain single and allele-free.
    allele_predictor = RecordingWholePeptidePredictor(
        lambda name, seq: [_row(name, seq, kind="serum_half_life", allele="HLA-A*02:01")]
    )
    allele_failed = assess_construct_half_life(record, allele_predictor)
    assert allele_failed.status == "failed"
    assert "allele-free" in allele_failed.error_message


def test_plifepred2_native_score_not_verified_hours_by_default():
    record = jlf_construct()
    plife_native = RecordingWholePeptidePredictor(
        lambda name, seq: [
            _row(
                name,
                seq,
                kind="peptide_half_life",
                score=3.368678,
                value=None,
                method="plifepred2",
                version="1.1.0",
            )
        ]
    )
    assessment = assess_construct_half_life(record, plife_native)
    assert assessment.status == "observations_returned"
    obs, = assessment.observations
    assert obs.score == pytest.approx(3.368678)
    assert obs.value is None
    assert obs.value_units == ""
    assert obs.value_is_verified_hours is False
    assert obs.notes == PLIFEPRED2_UNVERIFIED_HOURS_NOTE

    # Even if a PlifePred2 row supplies a converted value, verified hours requires explicit opt-in.
    plife_with_value = RecordingWholePeptidePredictor(
        lambda name, seq: [
            _row(
                name,
                seq,
                kind="peptide_half_life",
                score=3.368678,
                value=0.65,
                method="plifepred2",
                version="1.1.0",
            )
        ]
    )
    default_assess = assess_construct_half_life(record, plife_with_value)
    assert default_assess.observations[0].value == pytest.approx(0.65)
    assert default_assess.observations[0].value_is_verified_hours is False

    opted_in = assess_construct_half_life(
        record, plife_with_value, plifepred2_value_verified_hours=True
    )
    assert opted_in.observations[0].value_is_verified_hours is True
    assert opted_in.observations[0].notes == ""

    # Ranking on verified hours excludes unverified PlifePred2 rows by default.
    audit = audit_construct_sequence(record, half_life_predictor=plife_with_value)
    ranked_default = rank_construct_audits_with_half_life(
        [audit],
        base_scores={record.name: 1.0},
        half_life_kind="peptide_half_life",
        half_life_weight=1.0,
        half_life_field="value",
        alleles=("HLA-A*02:01",),
    )
    assert ranked_default[0].half_life_status == "unverified_hours_excluded"
    assert ranked_default[0].total_score == pytest.approx(1.0)


def test_composed_construct_to_prediction_to_cache_io_to_report_and_selection_changes_with_config(tmp_path):
    construct_a = replace(construct(NATIVE), name="construct-native")
    construct_b = replace(
        construct(JLF, edits=(ConstructSequenceEdit(22, 22, "KK", DOCUMENTED, RATIONALE),)),
        name="construct-kk-tail",
    )

    # Construct A has higher serum_half_life; Construct B has higher blood_half_life.
    def rows_for(name, seq):
        if seq == NATIVE:
            return [
                _row(name, seq, kind="serum_half_life", score=0.9, value=8.0, method="serum_m"),
                _row(name, seq, kind="blood_half_life", score=0.2, value=1.0, method="blood_m"),
            ]
        return [
            _row(name, seq, kind="serum_half_life", score=0.1, value=0.5, method="serum_m"),
            _row(name, seq, kind="blood_half_life", score=0.95, value=12.0, method="blood_m"),
        ]

    # 1. Final constructs -> predict_from_named_peptides
    assessments = assess_constructs_half_life(
        [construct_a, construct_b], RecordingWholePeptidePredictor(rows_for)
    )
    assert len(assessments) == 2

    # 2. Save canonical allele-free single-model Topiary TSV caches and reload via CachedPredictor
    cache_df = pd.concat([a.to_topiary_dataframe() for a in assessments], ignore_index=True)
    assert len(cache_df) == 4  # 2 constructs x 2 kinds, single allele-free row each
    assert (cache_df["allele"] == "").all()
    serum_tsv = tmp_path / "serum_half_life_cache.tsv"
    blood_tsv = tmp_path / "blood_half_life_cache.tsv"
    cache_df[cache_df["kind"] == "serum_half_life"].to_csv(serum_tsv, sep="\t", index=False)
    cache_df[cache_df["kind"] == "blood_half_life"].to_csv(blood_tsv, sep="\t", index=False)

    cached_serum = CachedPredictor.from_topiary_output(str(serum_tsv))
    cached_blood = CachedPredictor.from_topiary_output(str(blood_tsv))
    assert cached_serum.fallback is None and cached_blood.fallback is None
    cached_topiary = TopiaryPredictor(models=[cached_serum, cached_blood])

    # 3. Audit both constructs using the reloaded cache + MHC predictor
    genome = create_mock_genome([])
    audits = [
        audit_construct_sequence(
            rec,
            RecordingPredictor(),
            genome=genome,
            half_life_predictor=cached_topiary,
        )
        for rec in (construct_a, construct_b)
    ]
    for audit in audits:
        assert audit.half_life_assessment is not None
        assert audit.half_life_assessment.status == "observations_returned"
        # Whole-peptide half-life must NOT mark extracellular_serum cleavage as assessed.
        assert "extracellular_serum" in audit.unassessed_processing_compartments

    # 4. Native JSON + HTML report IO round-trip
    json_path = tmp_path / "audits.json"
    html_path = tmp_path / "audits.html"
    write_construct_audits(audits, json_path=json_path, html_path=html_path)
    restored = from_native_json(json_path.read_text(encoding="utf8"), list)
    assert restored == audits
    html = html_path.read_text(encoding="utf8")
    for expected in (
        "Whole-construct peptide half-life",
        "serum_half_life",
        "blood_half_life",
        "pMHC_stability",
        "allele-free",
    ):
        assert expected in html

    # 5. Opt-in ranking with explicit peptide_view projection; config changes must change results
    base_scores = {construct_a.name: 0.50, construct_b.name: 0.60}

    # Default weight = 0.0 -> base score order (B before A), no biological weighting applied
    default_rank = rank_construct_audits_with_half_life(
        restored, base_scores=base_scores, alleles=("HLA-A*02:01", "HLA-B*07:02")
    )
    assert [e.construct_name for e in default_rank] == [construct_b.name, construct_a.name]
    assert all(e.half_life_contribution == 0.0 for e in default_rank)

    # Enabling serum_half_life flips the winner to construct A
    serum_rank = rank_construct_audits_with_half_life(
        restored,
        base_scores=base_scores,
        half_life_kind="serum_half_life",
        half_life_weight=1.0,
        half_life_field="score",
        alleles=("HLA-A*02:01", "HLA-B*07:02"),
    )
    assert [e.construct_name for e in serum_rank] == [construct_a.name, construct_b.name]
    assert serum_rank[0].projected_half_life == pytest.approx(0.9)
    assert serum_rank[0].projected_alleles == ("HLA-A*02:01", "HLA-B*07:02")
    assert serum_rank[0].total_score == pytest.approx(1.4)

    # Switching config to blood_half_life flips the winner back to construct B with different scores
    blood_rank = rank_construct_audits_with_half_life(
        restored,
        base_scores=base_scores,
        half_life_kind="blood_half_life",
        half_life_weight=1.0,
        half_life_field="score",
        alleles=("HLA-A*02:01", "HLA-B*07:02"),
    )
    assert [e.construct_name for e in blood_rank] == [construct_b.name, construct_a.name]
    assert blood_rank[0].projected_half_life == pytest.approx(0.95)
    assert blood_rank[0].total_score == pytest.approx(1.55)
    assert blood_rank[0].total_score != serum_rank[0].total_score


def test_chemically_modified_construct_stays_unassessed_for_half_life():
    record = replace(
        jlf_construct(),
        chemical_modifications=(
            ConstructChemicalModification(24, 24, "C-terminal amidation", DOCUMENTED),
        ),
    )
    predictor = RecordingWholePeptidePredictor(lambda name, seq: [_row(name, seq)])
    assessment = assess_construct_half_life(record, predictor)
    assert assessment.status == "unassessed"
    assert assessment.reason_codes == ("unsupported_chemical_modifications",)
    assert predictor.calls == []
    assert from_native_json(to_native_json(assessment), ConstructHalfLifeAssessment) == assessment


def test_cleavage_profiles_update_only_observed_processing_compartments(tmp_path):
    record = jlf_construct()
    substrate = PeptideInput(record.sequence)
    profiles = tuple(
        audit_peptidase_inputs([substrate], get_cleavage_model(name))[0]
        for name in SERUM_PANEL
    )
    audit = audit_construct_sequence(record, cleavage_profiles=profiles)
    assert "extracellular_serum" not in audit.unassessed_processing_compartments
    assert set(audit.unassessed_processing_compartments) == {"proteasomal", "endolysosomal"}
    json_path, html_path = tmp_path / "cleavage_audit.json", tmp_path / "cleavage_audit.html"
    write_construct_audits([audit], json_path=json_path, html_path=html_path)
    restored, = from_native_json(json_path.read_text(encoding="utf8"), list)
    assert restored == audit
    html = html_path.read_text(encoding="utf8")
    assert "Site-resolved cleavage profiles" in html
    assert "dpp4-qpisa" in html


def test_cli_vaxrank_audit_end_to_end_with_half_life_cache_and_serum_peptidases(tmp_path):
    record = jlf_construct()

    # Build two single-model Topiary whole-peptide half-life caches
    serum_cache_tsv = tmp_path / "serum_half_life.tsv"
    plife_cache_tsv = tmp_path / "plifepred2_half_life.tsv"
    pd.DataFrame([
        _row(record.cache_identity, record.sequence, kind="serum_half_life", score=2.2, value=5.5),
    ]).to_csv(serum_cache_tsv, sep="\t", index=False)
    pd.DataFrame([
        _row(
            record.cache_identity,
            record.sequence,
            kind="peptide_half_life",
            score=3.3686,
            value=None,
            method="plifepred2",
            version="1.1.0",
        ),
    ]).to_csv(plife_cache_tsv, sep="\t", index=False)

    # 1. Explicit ConstructSequence JSON input
    constructs_json = tmp_path / "constructs.json"
    save_construct_sequences([record], constructs_json)
    out_json = tmp_path / "audit.json"
    out_html = tmp_path / "audit.html"

    run_cli([
        "audit",
        str(constructs_json),
        "--output-json", str(out_json),
        "--output-html", str(out_html),
        "--half-life-cache", str(serum_cache_tsv),
        "--half-life-cache", str(plife_cache_tsv),
        "--serum-peptidases",
    ])

    audits = from_native_json(out_json.read_text(encoding="utf8"), list)
    assert len(audits) == 1
    audit = audits[0]
    assert audit.construct == record
    assert audit.half_life_assessment is not None
    assert audit.half_life_assessment.status == "observations_returned"
    assert len(audit.half_life_assessment.observations) == 2
    assert len(audit.cleavage_profiles) == len(SERUM_PANEL)
    assert "extracellular_serum" not in audit.unassessed_processing_compartments
    assert set(audit.unassessed_processing_compartments) == {"proteasomal", "endolysosomal"}
    html = out_html.read_text(encoding="utf8")
    assert "serum_half_life" in html
    assert "plifepred2" in html
    assert "Site-resolved cleavage profiles" in html

    # 2. Emitted peptide manifest.json input (via construct_provenance)
    product = peptide_construct_from_sequence(record)
    manifest_path = tmp_path / "manifest.json"
    write_peptide_outputs([product], tmp_path / "vaccine.fa", manifest_path, tmp_path / "order.csv")
    manifest_out = tmp_path / "manifest_audit.json"
    run_cli([
        "audit",
        str(manifest_path),
        "--output-json", str(manifest_out),
        "--half-life-cache", str(serum_cache_tsv),
    ])
    manifest_audits = from_native_json(manifest_out.read_text(encoding="utf8"), list)
    assert len(manifest_audits) == 1
    assert manifest_audits[0].construct == record
    assert manifest_audits[0].half_life_assessment.status == "observations_returned"
