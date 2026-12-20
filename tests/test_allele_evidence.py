# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Tests for frame-level allele attribution."""

import pandas as pd
import pytest

from vaxrank.allele_evidence import (
    ALLELE_SOURCE_BROADCAST,
    ALLELE_SOURCE_FROM_INPUT,
    ALLELE_SOURCE_SELECTED,
    AllelePolicy,
    AllelePolicyError,
    attribute_frame,
    is_peptide_level_kind,
)
from vaxrank.epitope_dsl import (
    PIPELINE_GROUP_COLUMNS,
    PREDICTION_GROUP_COLUMNS,
)

A = "HLA-A*02:01"
B = "HLA-B*07:02"


def _frame(identity_column, *, processing=True):
    """One peptide: strong affinity for A, weak for B, plus a processing row."""
    rows = [
        {identity_column: "s", "peptide": "SIINFEKL", "peptide_offset": 0,
         "allele": allele, "kind": "pMHC_affinity",
         "prediction_method_name": "mhcflurry", "predictor_version": "2.1.1",
         "value": affinity, "score": None, "percentile_rank": None}
        for allele, affinity in ((A, 50.0), (B, 900.0))]
    if processing:
        rows.append(
            {identity_column: "s", "peptide": "SIINFEKL", "peptide_offset": 0,
             "allele": "", "kind": "antigen_processing",
             "prediction_method_name": "mhcflurry",
             "predictor_version": "2.1.1", "value": None, "score": 0.8,
             "percentile_rank": None})
    return pd.DataFrame(rows)


FRAME_SHAPES = [
    pytest.param("prediction_id", list(PREDICTION_GROUP_COLUMNS), id="external"),
    pytest.param(
        "source_sequence_name", list(PIPELINE_GROUP_COLUMNS), id="native"),
]


@pytest.mark.parametrize("identity_column,group_columns", FRAME_SHAPES)
def test_top_three_never_pads_a_partial_ranking(identity_column, group_columns):
    frame = _frame(identity_column)
    frame.loc[frame.allele == B, "value"] = float("inf")
    typing = (A, B, "HLA-C*07:02")
    policy = AllelePolicy.parse("top:3")
    [credits] = attribute_frame(
        frame, policy, genotype_for=lambda key: typing, group_columns=group_columns).values()
    assert [(c.allele, c.rank_position, c.source) for c in credits] == [(A, 1, ALLELE_SOURCE_SELECTED)]

    frame.loc[frame.allele == A, "value"] = None
    [credits] = attribute_frame(
        frame, policy, genotype_for=lambda key: typing, group_columns=group_columns).values()
    assert [c.allele for c in credits] == list(typing)
    assert credits[-1].source == ALLELE_SOURCE_BROADCAST
    assert all(c.rank_position is None for c in credits)


def test_unpaired_occurrence_uses_report_inference_before_frame_fallback():
    frame = _frame("prediction_id")
    frame.loc[frame.allele == "", "prediction_id"] = "unpaired"
    options = dict(group_columns=PREDICTION_GROUP_COLUMNS)
    [credits] = attribute_frame(
        frame, AllelePolicy.parse("all"), inferred=(B,), **options).values()
    assert [(a.allele, a.source) for a in credits] == [(B, ALLELE_SOURCE_BROADCAST)]
    [credits] = attribute_frame(frame, AllelePolicy.parse("all"), **options).values()
    assert [a.allele for a in credits] == [A, B]
    assert not attribute_frame(frame, AllelePolicy.parse("from_input"), inferred=(B,), **options)
    frame["sample_name"] = ["first", "first", "second"]
    assert not attribute_frame(frame, AllelePolicy.parse("all"), **options)


def test_from_input_does_not_project_unpaired_scores_onto_known_typing():
    from mhctools import Prediction
    from vaxrank.candidate_epitope import CandidateEpitope
    from vaxrank.epitope_config import EpitopeConfig
    from vaxrank.epitope_dsl import attach_per_allele_scores

    measurement = Prediction(kind="antigen_processing", peptide="SIINFEKL", allele="",
                             predictor_name="mhcflurry", predictor_version="2.1.1", score=0.8)
    ep = CandidateEpitope(sequence="SIINFEKL", patient_alleles=(A, B), predictions=(measurement,))
    cfg = EpitopeConfig(allele_free_evidence="from_input",
                        score_expr="peptide_view(processing[mhcflurry].score)")
    [scored] = attach_per_allele_scores([ep], cfg)
    assert not scored.allele_attributions
    assert not scored.per_allele_scores
    assert scored.predictions_flat() == (measurement,)


def test_from_input_retains_a_processing_only_pair_from_lens(tmp_path):
    from vaxrank.epitope_config import EpitopeConfig
    from vaxrank.epitope_io import read_lens_report
    from vaxrank.external_rescoring import prepare_reports

    path = tmp_path / "processing.tsv"
    path.write_text(
        "peptide\tallele\tpep_context\tmhcflurry_2.1.1.aff\tmhcflurry_2.1.1.proc_score\n"
        "SIINFEKL\tHLA-A02:01\tXXSIINFEKLXX\t\t0.8\n")
    cfg = EpitopeConfig(allele_free_evidence="from_input",
                        score_expr="peptide_view(processing[mhcflurry].score)")
    [direct] = read_lens_report(path, epitope_config=cfg).epitopes
    _, _, [prepared] = prepare_reports([("lens", str(path))], cfg, alleles=(A, B))
    for ep in (direct, prepared):
        assert ep.per_allele_scores == {A: 0.8}
        assert [(a.allele, a.source) for a in ep.allele_attributions] == [(A, ALLELE_SOURCE_FROM_INPUT)]


def test_native_partial_panel_scores_preserve_a_single_processing_measurement():
    from unittest.mock import patch
    from mhctools import RandomBindingPredictor
    from topiary import TopiaryPredictor
    from vaxrank.epitope_config import EpitopeConfig
    from vaxrank.epitope_logic import score_prediction_frame, assemble_candidate_epitopes
    from vaxrank.vaccine_antigen import (
        VaccineAntigen, TargetableMask, AminoAcidInterval, TumorSpecificityAttestation)

    frame = _frame("source_sequence_name")
    frame = frame[frame.allele != B].copy()
    frame["peptide_length"] = 8
    frame.loc[frame.allele == A, "score"] = 0.7
    antigen = VaccineAntigen(
        kind="mutation", amino_acids="SIINFEKL",
        targetable_mask=TargetableMask(intervals=(AminoAcidInterval(start=0, end=8),)),
        tumor_specificity=TumorSpecificityAttestation(
            status="admitted", evidence_kind="somatic", evidence_source="test", rationale_code="test"))
    predictor = TopiaryPredictor(models=[RandomBindingPredictor(alleles=[A, B])])
    cfg = EpitopeConfig(score_expr="peptide_view(processing[mhcflurry].score)")
    with patch("vaxrank.epitope_logic.ReferenceProteome"):
        scored = score_prediction_frame(frame, topiary_predictor=predictor,
                                        antigen=antigen, source_name="s", epitope_config=cfg)
        [ep] = assemble_candidate_epitopes(scored, {}, topiary_predictor=predictor, epitope_config=cfg)
    assert ep.per_allele_scores == {A: 0.8, B: 0.8}
    assert ep.allele_attributions[1].source == ALLELE_SOURCE_BROADCAST
    assert sorted((p.kind, p.allele) for p in ep.predictions_flat()) == [
        ("antigen_processing", ""), ("pMHC_affinity", A)]


@pytest.mark.parametrize("policy,expected", [
    ("all", [A, B]), ("selected", [A]), ("top:3", [A]), ("from_input", [A]),
])
def test_declared_typing_credits_only_eligible_peptide_evidence(tmp_path, policy, expected):
    from vaxrank.epitope_config import EpitopeConfig
    from vaxrank.external_rescoring import prepare_reports

    path = tmp_path / "one.tsv"
    path.write_text(
        "peptide\tallele\tpep_context\tmhcflurry_2.1.1.aff\tmhcflurry_2.1.1.proc_score\n"
        "SIINFEKL\tHLA-A02:01\tXXSIINFEKLXX\t50\t0.8\n")
    cfg = EpitopeConfig(allele_free_evidence=policy,
                        score_expr="peptide_view(processing[mhcflurry].score)")
    [report], _, [ep] = prepare_reports(
        [("lens", str(path))], cfg, scopes=[{"mhc_alleles": [A, B]}])
    assert report.input_provenance.observed_mhc_alleles == (A,)
    assert [a.allele for a in ep.allele_attributions] == expected
    assert {a: s for a, s in ep.per_allele_scores.items() if s} == {a: 0.8 for a in expected}
    assert {p.allele for p in ep.predictions_flat() if p.allele} == {A}
    if policy == "all":
        assert ep.allele_attributions[1].source == ALLELE_SOURCE_BROADCAST


@pytest.mark.parametrize("identity_column,group_columns", FRAME_SHAPES)
@pytest.mark.parametrize("policy_text,expected", [
    ("all", [A, B]),
    ("selected", [A]),
    ("top:2", [A, B]),
    ("top:1", [A]),
    ("from_input", [A, B]),
])
def test_both_input_paths_attribute_identically(
        identity_column, group_columns, policy_text, expected):
    """The same policy must produce the same answer on either frame shape.

    This is the point of attributing at the frame layer. The previous
    implementation ran on CandidateEpitope objects, which only the external
    report path builds before scoring, so the setting applied to LENS runs
    and silently did nothing on the native pipeline — the path most runs
    take (openvax/vaxrank#349).
    """
    policy = AllelePolicy.parse(policy_text)
    attributions = attribute_frame(
        _frame(identity_column), policy, group_columns=group_columns)

    [attributed] = attributions.values()
    assert [a.allele for a in attributed] == expected


@pytest.mark.parametrize("identity_column,group_columns", FRAME_SHAPES)
def test_a_selection_records_how_it_was_made(identity_column, group_columns):
    """A selected allele carries the evidence that selected it.

    Without this the attribution is an assertion the reader cannot check.
    """
    attributions = attribute_frame(
        _frame(identity_column), AllelePolicy.parse("selected"),
        group_columns=group_columns)

    [[attributed]] = attributions.values()
    assert attributed.allele == A
    assert attributed.source == ALLELE_SOURCE_SELECTED
    assert attributed.rank_kind == "pMHC_affinity"
    assert attributed.rank_predictor == "mhcflurry"
    assert attributed.rank_value == 50.0
    assert attributed.rank_position == 1
    # Plain builtins, not numpy scalars: these are serialized, and a
    # numpy.int64 fails with "Cannot convert 1 : numpy.int64".
    assert type(attributed.rank_value) is float
    assert type(attributed.rank_position) is int


@pytest.mark.parametrize("identity_column,group_columns", FRAME_SHAPES)
def test_a_peptide_with_nothing_to_rank_keeps_its_whole_genotype(
        identity_column, group_columns):
    """No allele-scoped evidence means no winner, not an invented one.

    "We do not know which allele presents this" is not the same claim as
    "this allele does", so the fallback is the genotype rather than a pick.
    """
    frame = pd.DataFrame([
        {identity_column: "s", "peptide": "SIINFEKL", "peptide_offset": 0,
         "allele": "", "kind": "antigen_processing",
         "prediction_method_name": "mhcflurry", "predictor_version": "2.1.1",
         "value": None, "score": 0.8, "percentile_rank": None}])

    attributions = attribute_frame(
        frame, AllelePolicy.parse("selected"),
        genotype_for=lambda key: (A, B), group_columns=group_columns)

    [attributed] = attributions.values()
    assert [a.allele for a in attributed] == [A, B]
    assert {a.source for a in attributed} == {ALLELE_SOURCE_BROADCAST}


@pytest.mark.parametrize("identity_column,group_columns", FRAME_SHAPES)
def test_a_peptide_with_no_allele_free_evidence_is_not_attributed(
        identity_column, group_columns):
    """Attribution says where allele-free evidence counts.

    A peptide that has none has nothing to attribute, and inventing an entry
    would put a claim in the audit record that no evidence supports.
    """
    attributions = attribute_frame(
        _frame(identity_column, processing=False),
        AllelePolicy.parse("selected"), group_columns=group_columns)

    assert attributions == {}


@pytest.mark.parametrize("identity_column,group_columns", FRAME_SHAPES)
def test_an_explicit_genotype_can_narrow_as_well_as_widen(
        identity_column, group_columns):
    """The patient's typing wins over what the input file happened to pair.

    Unioning the input's alleles in would mean an explicit genotype could
    only ever add alleles, so it could not correct an input produced with
    the wrong or a wider panel.
    """
    attributions = attribute_frame(
        _frame(identity_column), AllelePolicy.parse("all"),
        genotype_for=lambda key: (A,), group_columns=group_columns)

    [attributed] = attributions.values()
    assert [a.allele for a in attributed] == [A]
    assert attributed[0].source == ALLELE_SOURCE_FROM_INPUT


def test_the_peptide_level_partition_comes_from_topiary():
    """No local copy of the MHC-dependence table (openvax/vaxrank#357)."""
    import topiary

    for kind, dependence in topiary.KIND_MHC_DEPENDENCE.items():
        assert is_peptide_level_kind(kind) is (dependence == "none")
    # An unclassified kind is never peptide-level, so a topiary release
    # adding one cannot make vaxrank credit an allele with it.
    assert is_peptide_level_kind("a_kind_topiary_has_not_defined") is False


@pytest.mark.parametrize("bad", ["nonsense", "top:0", "top:x", "top:-1"])
def test_an_unusable_policy_fails_at_config_time(bad):
    """A typo must fail when the config is read, not mid-run."""
    from vaxrank.epitope_config import EpitopeConfig

    with pytest.raises(AllelePolicyError):
        EpitopeConfig(allele_free_evidence=bad)


def test_the_policy_is_reachable_from_yaml_and_the_cli():
    """A knob nobody can set is not a knob.

    Review of the first attempt found the field settable only by
    constructing EpitopeConfig in Python — neither the YAML schema nor the
    CLI exposed it.
    """
    import argparse

    from vaxrank.cli.epitope_config_args import (
        add_epitope_prediction_args, epitope_config_from_args)
    from vaxrank.config.loader import _EPITOPE_CONFIG_MAPPING

    parser = argparse.ArgumentParser()
    add_epitope_prediction_args(parser)
    args = parser.parse_args(["--allele-free-evidence", "top:2"])
    assert epitope_config_from_args(args).allele_policy.limit == 2

    assert ("epitopes.allele_free_evidence",
            "allele_free_evidence") in _EPITOPE_CONFIG_MAPPING


def test_attributions_are_recorded_on_the_candidate(tmp_path):
    """The computed attribution has to land somewhere or it is waste.

    Review of the first cut found it computed on every scoring pass and
    used only to decide whether to warn — a full pass over the frame whose
    result was discarded. It is recorded on the candidate now, which is
    both what makes it observable and what the report layer reads.
    """
    from vaxrank.epitope_config import EpitopeConfig
    from vaxrank.epitope_io import read_lens_report

    path = tmp_path / "processing.tsv"
    path.write_text(
        "peptide\tallele\tpep_context\tmhcflurry_2.1.1.aff\t"
        "mhcflurry_2.1.1.proc_score\n"
        "SIINFEKL\tHLA-A02:01\tXXSIINFEKLXX\t50\t0.8\n"
        "SIINFEKL\tHLA-B07:02\tXXSIINFEKLXX\t900\t0.8\n")

    [selected] = read_lens_report(
        path,
        epitope_config=EpitopeConfig(allele_free_evidence="selected")).epitopes
    [every] = read_lens_report(
        path,
        epitope_config=EpitopeConfig(allele_free_evidence="all")).epitopes

    assert [a.allele for a in selected.allele_attributions] == [A]
    assert selected.allele_attributions[0].source == ALLELE_SOURCE_SELECTED
    assert [a.allele for a in every.allele_attributions] == [A, B]

    # The default score expression reads pMHC_affinity and nothing else, so
    # it cannot see this policy at all — both alleles keep their affinity
    # score either way. Asserting the two agree here would pass forever
    # while saying nothing; what the policy changes is pinned in
    # test_a_narrowing_policy_changes_the_scores.
    assert set(selected.per_allele_scores) == {A, B}


def test_a_frame_with_no_allele_free_evidence_is_not_walked():
    """The common frame must not pay for a feature it cannot use.

    Turning a large frame into dicts to discover there is nothing to
    attribute cost real time on every scoring pass — 0.4s on a 200k-row
    frame, for an empty result.
    """
    frame = _frame("prediction_id", processing=False)
    calls = []

    class CountingFrame(type(frame)):
        def to_dict(self, *args, **kwargs):
            calls.append(1)
            return super().to_dict(*args, **kwargs)

    counting = CountingFrame(frame)
    assert attribute_frame(
        counting, AllelePolicy.parse("selected"),
        group_columns=list(PREDICTION_GROUP_COLUMNS)) == {}
    assert calls == []


@pytest.mark.parametrize("policy_text", ["all", "selected", "top:2", "from_input"])
def test_attributions_survive_a_native_round_trip(tmp_path, policy_text):
    """A saved run must reload with the attribution it actually made.

    The attribution depends on the policy in force when the candidate was
    scored, and ``load_predictions`` takes no config — so recomputing on
    load would silently answer a different question and present it as what
    the run produced. Recording it is what makes a finished ranking
    explainable later.
    """
    from vaxrank.epitope_config import EpitopeConfig
    from vaxrank.epitope_io import (
        load_predictions, read_lens_report, save_predictions)

    source = tmp_path / "processing.tsv"
    source.write_text(
        "peptide\tallele\tpep_context\tmhcflurry_2.1.1.aff\t"
        "mhcflurry_2.1.1.proc_score\n"
        "SIINFEKL\tHLA-A02:01\tXXSIINFEKLXX\t50\t0.8\n"
        "SIINFEKL\tHLA-B07:02\tXXSIINFEKLXX\t900\t0.8\n")

    [scored] = read_lens_report(
        source,
        epitope_config=EpitopeConfig(
            allele_free_evidence=policy_text)).epitopes
    assert scored.allele_attributions  # the test would pass vacuously otherwise

    path = tmp_path / "native.csv"
    save_predictions([scored], str(path))
    [reloaded] = load_predictions(str(path))

    assert reloaded.allele_attributions == scored.allele_attributions


def test_a_reload_does_not_re_derive_under_the_default_policy(tmp_path):
    """The recorded answer wins over what the loader would compute.

    A run scored under 'selected' credits one allele. Reloading it must not
    quietly produce the two-allele answer the default policy would give,
    which is what recomputation on load would do.
    """
    from vaxrank.epitope_config import EpitopeConfig
    from vaxrank.epitope_io import (
        load_predictions, read_lens_report, save_predictions)

    source = tmp_path / "processing.tsv"
    source.write_text(
        "peptide\tallele\tpep_context\tmhcflurry_2.1.1.aff\t"
        "mhcflurry_2.1.1.proc_score\n"
        "SIINFEKL\tHLA-A02:01\tXXSIINFEKLXX\t50\t0.8\n"
        "SIINFEKL\tHLA-B07:02\tXXSIINFEKLXX\t900\t0.8\n")

    [scored] = read_lens_report(
        source,
        epitope_config=EpitopeConfig(allele_free_evidence="selected")).epitopes
    path = tmp_path / "native.csv"
    save_predictions([scored], str(path))

    [reloaded] = load_predictions(str(path))

    assert [a.allele for a in reloaded.allele_attributions] == [A]
    assert reloaded.allele_attributions[0].source == ALLELE_SOURCE_SELECTED
    # And the ranking provenance is intact, not just the allele name.
    assert reloaded.allele_attributions[0].rank_predictor == "mhcflurry"
    assert reloaded.allele_attributions[0].rank_value == 50.0


def _processing_report(tmp_path, policy_text):
    from vaxrank.epitope_config import EpitopeConfig
    from vaxrank.epitope_io import read_lens_report

    source = tmp_path / "processing.tsv"
    source.write_text(
        "peptide\tallele\tpep_context\tmhcflurry_2.1.1.aff\t"
        "mhcflurry_2.1.1.proc_score\n"
        "SIINFEKL\tHLA-A02:01\tXXSIINFEKLXX\t50\t0.8\n"
        "SIINFEKL\tHLA-B07:02\tXXSIINFEKLXX\t900\t0.8\n")
    return read_lens_report(
        source,
        epitope_config=EpitopeConfig(allele_free_evidence=policy_text))


def test_the_report_says_which_allele_the_processing_score_counts_for(tmp_path):
    """The number alone cannot tell a credited allele from a shown one.

    A peptide's processing score is printed on every allele row, because
    that is what an allele-free value is. Under a narrowing policy only one
    of those alleles is credited with it, and without a column saying so the
    two rows look identical.
    """
    from vaxrank.epitope_io import ALLELE_CREDIT_COLUMN

    report = _processing_report(tmp_path, "selected").report_df
    by_allele = {
        row["Allele"]: row[ALLELE_CREDIT_COLUMN]
        for _, row in report.iterrows()}

    # Both rows still print the same processing score ...
    assert list(report["mhcflurry processing score"]) == [
        pytest.approx(0.8), pytest.approx(0.8)]
    # ... and the report now distinguishes them.
    assert by_allele[A].startswith("selected: ranked #1 on pMHC_affinity")
    assert by_allele[B] == "no"


def test_the_credit_column_reports_the_reason_not_just_the_verdict(tmp_path):
    """An attribution the reader cannot check is an assertion.

    The axis, predictor and value that produced the selection travel into
    the report, so a ranking can be argued with rather than trusted.
    """
    from vaxrank.epitope_io import ALLELE_CREDIT_COLUMN

    report = _processing_report(tmp_path, "selected").report_df
    credited = next(
        row[ALLELE_CREDIT_COLUMN] for _, row in report.iterrows()
        if row["Allele"] == A)

    assert "pMHC_affinity" in credited
    assert "mhcflurry" in credited
    assert "50.0" in credited


def test_no_credit_column_when_there_is_nothing_to_attribute(tmp_path):
    """Do not add a column of "n/a" to every report that has no such evidence.

    Matches how the per-predictor value columns already behave: present when
    the input carries that signal, absent otherwise.
    """
    from vaxrank.epitope_config import EpitopeConfig
    from vaxrank.epitope_io import ALLELE_CREDIT_COLUMN, read_lens_report

    source = tmp_path / "affinity-only.tsv"
    source.write_text(
        "peptide\tallele\tpep_context\tmhcflurry_2.1.1.aff\n"
        "SIINFEKL\tHLA-A02:01\tXXSIINFEKLXX\t50\n")

    report = read_lens_report(
        source, epitope_config=EpitopeConfig()).report_df

    assert ALLELE_CREDIT_COLUMN not in report.columns


def test_annotating_the_report_keeps_the_frame_stored_on_it(tmp_path):
    """``report_df.attrs['topiary_df']`` must survive the annotation.

    pVACseq stores its own topiary frame there, and the scorer reads it
    back; losing it would silently rebuild from CandidateEpitopes and drop
    the passthrough annotation columns that only exist on the stored frame.
    """
    from vaxrank.epitope_io import annotate_credited_alleles

    loaded = _processing_report(tmp_path, "selected")
    report = loaded.report_df
    report.attrs["topiary_df"] = "sentinel"

    annotated = annotate_credited_alleles(report, list(loaded.epitopes))

    assert annotated.attrs.get("topiary_df") == "sentinel"


@pytest.mark.parametrize("policy_text,expected_b", [
    ("all", 0.8),          # broadcast to the whole genotype
    ("top:2", 0.8),        # both alleles ranked and credited
    ("from_input", 0.8),   # the file paired the peptide with both
    ("selected", 0.0),     # only the best-ranked allele is credited
])
def test_a_narrowing_policy_changes_the_scores(tmp_path, policy_text,
                                               expected_b):
    """The policy has to reach the scores, or it is a note on a result.

    This shipped unable to do that: topiary projected a peptide-level value
    across every allele group keyed on the *kind*, so writing the row onto
    the credited allele was discarded and every policy produced identical
    per-allele scores (openvax/topiary#232, fixed in 5.39.0).

    The score expression reads only the peptide-level evidence, because
    that is the evidence the policy governs. The default expression reads
    pMHC_affinity alone and is unaffected by any of these settings — which
    is why a test written against the default would pass under every policy
    and pin nothing.
    """
    from vaxrank.epitope_config import EpitopeConfig
    from vaxrank.epitope_io import read_lens_report

    source = tmp_path / "processing.tsv"
    source.write_text(
        "peptide\tallele\tpep_context\tmhcflurry_2.1.1.aff\t"
        "mhcflurry_2.1.1.proc_score\n"
        "SIINFEKL\tHLA-A02:01\tXXSIINFEKLXX\t50\t0.8\n"
        "SIINFEKL\tHLA-B07:02\tXXSIINFEKLXX\t900\t0.8\n")

    from vaxrank.epitope_io import write_neoepitope_report

    cfg = EpitopeConfig(allele_free_evidence=policy_text,
                        score_expr="peptide_view(processing[mhcflurry].score)")
    report = read_lens_report(source, epitope_config=cfg)
    [scored] = report.epitopes

    # A*02:01 is the better binder, so it is the one 'selected' credits.
    assert scored.per_allele_scores[A] == pytest.approx(0.8)
    assert scored.per_allele_scores[B] == pytest.approx(expected_b)
    output = tmp_path / "scores.csv"
    write_neoepitope_report(report.report_df, [scored], epitope_config=cfg, csv_report_path=output)
    assert pd.read_csv(output).set_index("Allele").vaxrank_score.to_dict() == scored.per_allele_scores
