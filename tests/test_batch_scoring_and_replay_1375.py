"""Regression tests for #1375: unified batch selection-policy scoring, multi-window
slicing, lazy policy evaluation replay, cached allele validation, and lazy dnachisel imports.
"""

from pathlib import Path
import subprocess
import sys

import pandas as pd
import yaml
from mhctools.base_predictor import BasePredictor
from mhctools.pred import PeptideResult, Prediction
from topiary import TopiaryPredictor, TopiaryResult

import vaxrank.epitope_logic as epitope_logic
import vaxrank.selection_policy as selection_policy
from vaxrank.allele_validation import validate_peptide_alleles
from vaxrank.candidate_epitope import CandidateEpitope
from vaxrank.cli.entry_point import run_cli
from vaxrank.epitope_config import EpitopeConfig
from vaxrank.epitope_dataset import EpitopeDataset
from vaxrank.epitope_logic import (
    EpitopePredictionRequest,
    predict_epitopes,
    predict_epitopes_batch,
    prediction_windows_for_antigen,
)
from vaxrank.vaccine_antigen import (
    AminoAcidInterval,
    TargetableMask,
    TumorSpecificityAttestation,
    VaccineAntigen,
)


class _TargetedAffinityPredictor(BasePredictor):
    supported_kinds = ("pMHC_affinity",)

    def __init__(self, alleles, strong_peptides, default_peptide_lengths=(9,)):
        super().__init__(
            alleles=alleles,
            default_peptide_lengths=default_peptide_lengths,
            min_peptide_length=min(default_peptide_lengths),
            max_peptide_length=max(default_peptide_lengths),
        )
        self.strong_peptides = set(strong_peptides)
        self.predicted_sequences: list[str] = []

    def kind_support(self):
        return {
            "pMHC_affinity": {
                "predictor_name": "stub_ba",
                "predictor_version": "1.0",
                "mhc_dependence": "single_allele",
            }
        }

    def predict(self, peptides, alleles=None):
        target_alleles = list(alleles) if alleles is not None else list(self.alleles)
        out = []
        for pep in peptides:
            self.predicted_sequences.append(pep)
            is_strong = pep in self.strong_peptides
            ic50 = 25.0 if is_strong else 25000.0
            rank = 0.2 if is_strong else 50.0
            preds = tuple(
                Prediction(
                    peptide=pep,
                    allele=allele,
                    kind="pMHC_affinity",
                    value=ic50,
                    score=0.9 if is_strong else 0.01,
                    percentile_rank=rank,
                    predictor_name="stub_ba",
                    predictor_version="1.0",
                )
                for allele in target_alleles
            )
            out.append(PeptideResult(preds=preds))
        return out


def _make_antigen(seq: str, intervals: tuple[tuple[int, int], ...], source_id: str) -> VaccineAntigen:
    return VaccineAntigen(
        kind="mutation",
        amino_acids=seq,
        targetable_mask=TargetableMask(tuple(AminoAcidInterval(s, e) for s, e in intervals)),
        tumor_specificity=TumorSpecificityAttestation(
            status="admitted",
            evidence_kind="synthetic_fixture",
            evidence_source="test",
            patient_specific=True,
        ),
        gene_name="TESTGENE",
        gene_id="ENSG00000000001",
        transcript_ids=("ENST00000000001",),
        protein_ids=("ENSP00000000001",),
        species="homo_sapiens",
        source_identifier=source_id,
    )


def _openvax_v1_config() -> EpitopeConfig:
    cfg_path = Path(__file__).resolve().parents[1] / "vaxrank" / "config" / "openvax-v1.yaml"
    raw = yaml.safe_load(cfg_path.read_text())
    return EpitopeConfig(selection_policy=raw["epitopes"]["selection_policy"])


def test_batched_selection_policy_runs_once_filters_before_self_lookup_and_matches_single(monkeypatch):
    """openvax-v1 batch scoring runs one PolicyEvaluation and skips self lookups on rejected rows."""
    strong_a = "SIINFEKLA"
    strong_b = "GILGFVFTL"
    seq_a = "M" * 40 + strong_a + "G" * 40
    seq_b = "K" * 40 + strong_b + "P" * 40
    seq_c = "R" * 40 + "YYYYYYYYY" + "V" * 40  # zero binders

    antigens = [
        _make_antigen(seq_a, ((40, 49),), "var-a"),
        _make_antigen(seq_b, ((40, 49),), "var-b"),
        _make_antigen(seq_c, ((40, 49),), "var-c"),
    ]
    cfg = _openvax_v1_config()
    predictor = TopiaryPredictor(
        models=_TargetedAffinityPredictor(
            alleles=["HLA-A*02:01", "HLA-B*07:02"],
            strong_peptides={strong_a, strong_b},
            default_peptide_lengths=(9,),
        )
    )

    seen_self_peptides: list[tuple[str, ...]] = []
    real_self_matches = epitope_logic.self_reference_matches

    def spy_self_matches(peptides, antigen, genome, **kwargs):
        seen_self_peptides.append(tuple(peptides))
        return real_self_matches(peptides, antigen, genome, **kwargs)

    monkeypatch.setattr(epitope_logic, "self_reference_matches", spy_self_matches)

    evals = []
    batched = predict_epitopes_batch(
        mhc_predictor=predictor,
        requests=[EpitopePredictionRequest(antigen=ag, genome=None) for ag in antigens],
        epitope_config=cfg,
        policy_evaluations=evals,
    )

    assert len(evals) == 1, "Expected one batched PolicyEvaluation across all 3 antigens"
    assert len(seen_self_peptides) == 1, "Expected one batched self_reference_matches call"
    assert set(seen_self_peptides[0]) == {strong_a, strong_b}
    assert [[e.sequence for e in eps] for eps in batched] == [[strong_a], [strong_b], []]

    # Exact parity with single-antigen predict_epitopes
    for ag, batched_eps in zip(antigens, batched):
        single_eps = predict_epitopes(
            mhc_predictor=predictor,
            antigen=ag,
            epitope_config=cfg,
            genome=None,
        )
        assert [e.sequence for e in batched_eps] == [e.sequence for e in single_eps]
        assert [e.per_allele_scores for e in batched_eps] == [
            e.per_allele_scores for e in single_eps
        ]


def test_prediction_windows_for_antigen_splits_distant_intervals_and_rebases_offsets():
    """Widely separated targetable intervals skip the WT interior and rebase offsets exactly."""
    pep_left = "SIINFEKLA"
    pep_right = "GILGFVFTL"
    # 600-aa sequence with targetable regions near residues 10 and 550 and
    # a distinct marker peptide in the middle of the skipped (99, 470) WT gap.
    interior_marker = "WWWWWWWWW"
    seq = (
        "A" * 10
        + pep_left
        + "C" * 260
        + interior_marker
        + "C" * 262
        + pep_right
        + "D" * 41
    )
    assert len(seq) == 600
    antigen = _make_antigen(seq, ((10, 19), (550, 559)), "sv-two-ends")
    windows = prediction_windows_for_antigen(antigen)
    assert windows == ((0, 64), (505, 600))

    model = _TargetedAffinityPredictor(
        alleles=["HLA-A*02:01"],
        strong_peptides={pep_left, pep_right},
        default_peptide_lengths=(9,),
    )
    predictor = TopiaryPredictor(models=model)
    cfg = _openvax_v1_config()

    single = predict_epitopes(mhc_predictor=predictor, antigen=antigen, epitope_config=cfg, genome=None)
    assert [(e.sequence, e.offset) for e in single] == [(pep_left, 10), (pep_right, 550)]
    # Marker inside the skipped WT interior (99..470) was never sent to MHC prediction
    assert interior_marker not in set(model.predicted_sequences)

    batched = predict_epitopes_batch(
        mhc_predictor=predictor,
        requests=[
            EpitopePredictionRequest(antigen=antigen, genome=None),
            EpitopePredictionRequest(
                antigen=_make_antigen("M" * 20 + pep_left + "G" * 20, ((20, 29),), "short"),
                genome=None,
            ),
        ],
        epitope_config=cfg,
    )
    assert [(e.sequence, e.offset) for e in batched[0]] == [(pep_left, 10), (pep_right, 550)]
    assert [(e.sequence, e.offset) for e in batched[1]] == [(pep_left, 20)]


def test_lazy_policy_replay_and_fast_loh_replay_skip_redundant_re_evaluation(tmp_path, monkeypatch):
    """Saved native datasets keep policy_evaluations lazy and reuse representatives on LOH replay."""
    cfg = _openvax_v1_config()
    alleles = ("HLA-A*02:01", "HLA-B*08:01")
    ep1 = CandidateEpitope(
        sequence="SIINFEKLA",
        source_sequence="AAASIINFEKLAGGG",
        offset=3,
        overlaps_targetable=True,
        overlaps_mutation=True,
        occurs_in_reference=False,
        predictions={
            "pMHC_affinity": {
                "mhcflurry": {
                    "HLA-A*02:01": (
                        Prediction(
                            peptide="SIINFEKLA",
                            allele="HLA-A*02:01",
                            kind="pMHC_affinity",
                            value=25.0,
                            score=0.89,
                            percentile_rank=0.2,
                            predictor_name="mhcflurry",
                            predictor_version="2.1.1",
                        ),
                    ),
                    "HLA-B*08:01": (
                        Prediction(
                            peptide="SIINFEKLA",
                            allele="HLA-B*08:01",
                            kind="pMHC_affinity",
                            value=30.0,
                            score=0.88,
                            percentile_rank=0.3,
                            predictor_name="mhcflurry",
                            predictor_version="2.1.1",
                        ),
                    ),
                }
            }
        },
        per_allele_scores={"HLA-A*02:01": 0.89, "HLA-B*08:01": 0.88},
        patient_alleles=alleles,
        prediction_id="obs-1",
    )
    rows = [
        {
            "source_sequence_name": "obs-1",
            "source_observation_id": "obs-1",
            "candidate_id": f"cand-{al}",
            "candidate_allele": al,
            "candidate_mhc_class": "I",
            "source_label": "run1",
            "prediction_id": "obs-1",
            "peptide": "SIINFEKLA",
            "peptide_offset": 3,
            "peptide_length": 9,
            "allele": al,
            "kind": "pMHC_affinity",
            "value": val,
            "percentile_rank": rank,
            "prediction_method_name": "mhcflurry",
            "predictor_version": "2.1.1",
        }
        for al, val, rank in (("HLA-A*02:01", 25.0, 0.2), ("HLA-B*08:01", 30.0, 0.3))
    ]
    df = pd.DataFrame(rows)
    antigen = _make_antigen("AAASIINFEKLAGGG", ((3, 12),), "obs-1")
    score_series = selection_policy.evaluate_frame(
        df, cfg, group_keys=("prediction_id", "peptide", "peptide_offset", "allele")
    )
    ev = score_series.attrs["policy_evaluation"]
    ds = EpitopeDataset(
        result=TopiaryResult(df, form="long"),
        epitopes=(ep1,),
        provenance=(),
        config=cfg,
        antigens={"obs-1": antigen},
        policy_evaluations=[ev],
        selection={
            "run_configuration": {
                "evaluations": [{"name": ev.policy.name, "sha256": ev.policy.sha256}],
            }
        },
    )
    ds.select_representatives("best")
    saved_path = tmp_path / "epitopes.tsv.gz"
    ds.save(saved_path)

    # Loading, reusing representatives, summarizing, re-saving, and LOH CLI replay
    # must NOT eagerly decode or re-run policy evaluations.
    def forbidden(*_args, **_kwargs):
        raise AssertionError("Should not decode or re-evaluate policy_evaluations on unchanged replay")

    with monkeypatch.context() as mp:
        mp.setattr(selection_policy, "decode_evaluations", forbidden)
        mp.setattr(selection_policy, "combine_evaluations", forbidden)
        mp.setattr(selection_policy, "evaluate_frame", forbidden)

        loaded = EpitopeDataset.load(saved_path)
        assert loaded.has_policy_evaluations()
        assert loaded.policy_evaluation_summaries() == [
            {"name": ev.policy.name, "sha256": ev.policy.sha256}
        ]
        selected = loaded.select_representatives("best")
        assert selected == {("obs-1", "HLA-A*02:01"), ("obs-1", "HLA-B*08:01")}

        resaved = tmp_path / "resaved.tsv.gz"
        loaded.save(resaved)

        out_csv = tmp_path / "loh_ranked.csv"
        run_cli([
            "--external-input", str(saved_path),
            "--external-policy", "keep",
            "--mhc-loh-alleles", "HLA-B*08:01",
            "--duplicate-candidates", "best",
            "--output-csv", str(out_csv),
            "--no-output-epitopes",
            "--no-processing-aware-annotation",
        ])
        assert out_csv.exists()
        ranked_df = pd.read_csv(out_csv)
        assert len(ranked_df) == 1

    # Accessing policy_evaluations directly still lazily decodes exact occurrences.
    loaded_direct = EpitopeDataset.load(resaved)
    decoded = loaded_direct.policy_evaluations
    assert len(decoded) == 1
    pd.testing.assert_frame_equal(decoded[0].occurrences, ds.policy_evaluations[0].occurrences)


def test_validate_peptide_alleles_reuses_cache_across_epitopes(monkeypatch):
    """validate_peptide_alleles validates each unique (kind, allele, predictor) only once."""
    import vaxrank.allele_validation as av

    calls = []
    real_validate = av.validate_prediction_allele

    def spy_validate(kind, allele, location, **kwargs):
        calls.append((kind, allele))
        return real_validate(kind, allele, location, **kwargs)

    monkeypatch.setattr(av, "validate_prediction_allele", spy_validate)
    pred = Prediction(
        peptide="SIINFEKLA",
        allele="HLA-A*02:01",
        kind="pMHC_affinity",
        value=50.0,
        score=0.8,
        percentile_rank=0.5,
        predictor_name="mhcflurry",
        predictor_version="2.1.1",
    )
    epitopes = [
        CandidateEpitope(
            sequence="SIINFEKLA",
            source_sequence="AAASIINFEKLAGGG",
            offset=3,
            predictions={"pMHC_affinity": {"mhcflurry": {"HLA-A*02:01": (pred,)}}},
            patient_alleles=("HLA-A*02:01",),
            prediction_id=f"obs-{i}",
        )
        for i in range(50)
    ]
    cache: set[tuple] = set()
    for ep in epitopes:
        validate_peptide_alleles(ep, "test", validated_keys=cache)
    assert len(calls) == 1


def test_epitope_dataset_save_and_load_do_not_import_dnachisel_or_matplotlib(tmp_path):
    """Saving/loading EpitopeDataset must not pull in dnachisel or matplotlib font scanning."""
    out_path = tmp_path / "clean.tsv.gz"
    script = f"""
import sys
import pandas as pd
from topiary import TopiaryResult
from vaxrank.epitope_dataset import EpitopeDataset

df = pd.DataFrame([{{
    "source_sequence_name": "s1",
    "peptide": "SIINFEKLA",
    "peptide_offset": 0,
    "peptide_length": 9,
    "allele": "HLA-A*02:01",
    "kind": "pMHC_affinity",
    "value": 50.0,
    "percentile_rank": 0.5,
    "prediction_method_name": "mhcflurry",
    "predictor_version": "2.1.1",
}}])
ds = EpitopeDataset(result=TopiaryResult(df, form="long"))
ds.save({str(out_path)!r})
EpitopeDataset.load({str(out_path)!r})
assert "dnachisel" not in sys.modules, "dnachisel imported during EpitopeDataset save/load"
assert "matplotlib" not in sys.modules, "matplotlib imported during EpitopeDataset save/load"
print("OK")
"""
    proc = subprocess.run(
        [sys.executable, "-c", script],
        check=True,
        capture_output=True,
        text=True,
    )
    assert proc.stdout.strip() == "OK"


def test_failed_lazy_policy_decode_preserves_encoded_payload_on_retry_and_resave(tmp_path):
    """A failed lazy policy decode must keep raising on retry and preserve raw payload on save (#1380)."""
    import pytest

    path = tmp_path / "bad_policy.tsv"
    ds = EpitopeDataset(
        result=TopiaryResult(pd.DataFrame({"id": [1, 2]})),
        _encoded_policy_evaluations=["invalid"],
    )
    ds.save(path)

    loaded = EpitopeDataset.load(path)
    for _ in range(2):
        assert loaded.has_policy_evaluations() is True
        assert loaded.encoded_policy_evaluations() == ["invalid"]
        with pytest.raises(ValueError, match="policy_evaluation"):
            _ = loaded.policy_evaluations

    resaved = tmp_path / "bad_policy_resaved.tsv"
    loaded.save(resaved)
    reloaded = EpitopeDataset.load(resaved)
    assert reloaded.has_policy_evaluations() is True
    assert reloaded.encoded_policy_evaluations() == ["invalid"]
    with pytest.raises(ValueError, match="policy_evaluation"):
        _ = reloaded.policy_evaluations


def test_constant_metadata_only_tables_preserve_row_count_on_tsv_and_csv(tmp_path):
    """Metadata-only constant tables retain at least one physical column so rows survive save/load (#1381)."""
    cases = [
        ({"input_sample_id": ["S", "S"]}, 2),
        ({"input_sample_id": ["S", "S"], "input_patient_id": ["P", "P"]}, 2),
        ({"input_sample_id": ["S", "S"], "id": [1, 2]}, 2),
        ({"input_sample_id": pd.Series([], dtype="str"), "input_patient_id": pd.Series([], dtype="str")}, 0),
    ]
    for ext in (".tsv", ".csv"):
        for idx, (cols, expected_rows) in enumerate(cases):
            path = tmp_path / f"case_{idx}{ext}"
            orig_df = pd.DataFrame(cols)
            ds = EpitopeDataset(result=TopiaryResult(orig_df))
            ds.save(path)
            reloaded = EpitopeDataset.load(path).result.df
            assert len(reloaded) == expected_rows
            assert [c for c in reloaded.columns if c in orig_df.columns] == list(orig_df.columns)
            for col in orig_df.columns:
                assert list(reloaded[col]) == list(orig_df[col])


def test_replace_policy_evaluations_overrides_lazy_payload_before_and_after_read(tmp_path, monkeypatch):
    """dataclasses.replace(ds, policy_evaluations=...) overrides lazy payloads regardless of read order (#1382)."""
    from dataclasses import replace

    cfg = _openvax_v1_config()

    def _build_eval(peptide: str):
        df = pd.DataFrame([{
            "source_sequence_name": f"obs-{peptide}",
            "source_observation_id": f"obs-{peptide}",
            "candidate_id": f"cand-{peptide}",
            "candidate_allele": "HLA-A*02:01",
            "candidate_mhc_class": "I",
            "source_label": "run1",
            "prediction_id": f"obs-{peptide}",
            "peptide": peptide,
            "peptide_offset": 0,
            "peptide_length": len(peptide),
            "allele": "HLA-A*02:01",
            "kind": "pMHC_affinity",
            "value": 25.0,
            "percentile_rank": 0.2,
            "prediction_method_name": "mhcflurry",
            "predictor_version": "2.1.1",
        }])
        scored = selection_policy.evaluate_frame(
            df, cfg, group_keys=("prediction_id", "peptide", "peptide_offset", "allele")
        )
        return df, scored.attrs["policy_evaluation"]

    df1, ev1 = _build_eval("SIINFEKLA")
    _df2, ev2 = _build_eval("GILGFVFTL")
    saved_path = tmp_path / "policy.tsv.gz"
    EpitopeDataset(
        result=TopiaryResult(df1, form="long"),
        config=cfg,
        policy_evaluations=[ev1],
    ).save(saved_path)

    for force_read in (False, True):
        loaded = EpitopeDataset.load(saved_path)
        if force_read:
            assert len(loaded.policy_evaluations) == 1

        cleared = replace(loaded, policy_evaluations=[])
        assert cleared.has_policy_evaluations() is False
        assert cleared.encoded_policy_evaluations() == []
        assert cleared.policy_evaluations == []

        cleared_none = replace(loaded, policy_evaluations=None)
        assert cleared_none.has_policy_evaluations() is False
        assert cleared_none.encoded_policy_evaluations() == []
        assert cleared_none.policy_evaluations == []

        swapped = replace(loaded, policy_evaluations=[ev2])
        assert swapped.has_policy_evaluations() is True
        assert len(swapped.policy_evaluations) == 1
        assert list(swapped.policy_evaluations[0].occurrences["peptide"]) == ["GILGFVFTL"]
        assert swapped.encoded_policy_evaluations() != loaded.encoded_policy_evaluations()

    # Unchanged lazy reuse via copy_with still avoids decoding.
    def _forbid_decode(*_args, **_kwargs):
        raise AssertionError("Lazy copy_with must not decode policy_evaluations")

    monkeypatch.setattr(selection_policy, "decode_evaluations", _forbid_decode)
    lazy = EpitopeDataset.load(saved_path)
    cloned = lazy.copy_with(selection={"tag": "kept"})
    assert cloned.has_policy_evaluations() is True
    assert len(cloned.encoded_policy_evaluations()) == 1


def test_constant_source_column_survives_save_load_and_resave_tsv_and_csv(tmp_path):
    """Constant source labels are not replaced with the output filename on Parquet/TSV/CSV round-trips (#1385)."""
    from topiary import read_csv, read_parquet, read_tsv
    from vaxrank.legacy_epitope_tsv import (
        CONSTANT_COLUMN_ORDER_FIELD,
        CONSTANT_COLUMNS_FIELD,
        restore_legacy_v1_table_columns,
    )
    from vaxrank.text_io import DATASET_METADATA

    for ext, raw_reader in ((".parquet", read_parquet), (".tsv", read_tsv), (".csv", read_csv)):
        path = tmp_path / f"combined{ext}"
        resaved = tmp_path / f"renamed{ext}"
        for labels in (
            ["origin.tsv"],
            ["origin.tsv", "origin.tsv"],
            ["a", "b"],
            ["", ""],
        ):
            df = pd.DataFrame({"row": range(len(labels)), "source": labels})
            EpitopeDataset(result=TopiaryResult(df)).save(path)

            loaded = EpitopeDataset.load(path)
            assert loaded.result.df["source"].tolist() == labels
            assert list(loaded.result.df.columns) == ["row", "source"]
            # Direct Topiary reader also preserves the physical source column.
            assert raw_reader(path).df["source"].tolist() == labels

            loaded.save(resaved)
            reloaded = EpitopeDataset.load(resaved)
            assert reloaded.result.df["source"].tolist() == labels
            assert list(reloaded.result.df.columns) == ["row", "source"]

    # Backwards compatibility: previously saved v1 archives that lifted ``source``
    # into ``constant_table_columns`` still override Topiary's auto-injected filename.
    legacy_path = tmp_path / "legacy_combined.tsv"
    legacy_result = TopiaryResult(pd.DataFrame({"row": [0, 1]}))
    legacy_result.extra[DATASET_METADATA] = {
        "schema": "vaxrank.epitope_dataset.v1",
        "epitopes": [],
        CONSTANT_COLUMNS_FIELD: {"source": "origin.tsv"},
        CONSTANT_COLUMN_ORDER_FIELD: ["source", "row"],
    }
    legacy_result.to_tsv(legacy_path)
    # Confirm Topiary injects the filename when reading without restoration.
    raw = read_tsv(legacy_path)
    assert raw.df["source"].tolist() == ["legacy_combined.tsv", "legacy_combined.tsv"]
    restore_legacy_v1_table_columns(raw)
    assert raw.df["source"].tolist() == ["origin.tsv", "origin.tsv"]
    assert list(raw.df.columns) == ["source", "row"]

    loaded_legacy = EpitopeDataset.load(legacy_path)
    assert loaded_legacy.result.df["source"].tolist() == ["origin.tsv", "origin.tsv"]
    assert list(loaded_legacy.result.df.columns) == ["source", "row"]


def test_shared_column_codes_reject_fractional_negative_and_invalid_values(tmp_path):
    """Legacy v1 shared-column dictionary decoding requires exact integer indices (#1386)."""
    import pytest
    from vaxrank.legacy_epitope_tsv import (
        SHARED_TABLE_COLUMNS_FIELD,
        restore_legacy_v1_table_columns,
    )
    from vaxrank.text_io import DATASET_METADATA

    ids = ["sample-with-long-identifier-A", "sample-with-long-identifier-B"]
    for ext, sep, writer in (
        (".tsv", "\t", lambda res, p: res.to_tsv(p)),
        (".csv", ",", lambda res, p: res.to_csv(p)),
    ):
        intact_path = tmp_path / f"intact_v1{ext}"
        res = TopiaryResult(pd.DataFrame({"input_sample_id": [0, 1], "row": [1, 2]}))
        res.extra[DATASET_METADATA] = {
            "schema": "vaxrank.epitope_dataset.v1",
            "epitopes": [],
            SHARED_TABLE_COLUMNS_FIELD: {"input_sample_id": ids},
        }
        writer(res, intact_path)
        text = intact_path.read_text(encoding="utf-8")
        needle = f"\n0{sep}1\n"
        assert needle in text

        # Intact legacy v1 archive loads cleanly.
        assert EpitopeDataset.load(intact_path).result.df["input_sample_id"].tolist() == ids

        # Corrupted fractional, negative-fractional, negative, out-of-range,
        # non-finite, boolean, and non-integer codes must fail loudly.
        for code_idx, bad_code in enumerate((
            "0.9",
            "-0.9",
            "-0.1",
            "1.5",
            "-0.0",
            "-1",
            "2",
            "99",
            "nan",
            "inf",
            "-inf",
            "True",
            "False",
            "1_0",
            "abc",
            "",
        )):
            bad_path = tmp_path / f"bad_{code_idx}{ext}"
            bad_path.write_text(
                text.replace(needle, f"\n{bad_code}{sep}1\n", 1),
                encoding="utf-8",
            )
            with pytest.raises(ValueError, match="shared column index"):
                EpitopeDataset.load(bad_path)

    # Also verify direct in-memory boolean / float / string edge cases.
    for bad_values in (
        [True, False],
        [0.9, 1.0],
        [-0.9, 1.0],
        [float("nan"), 1.0],
        [float("inf"), 1.0],
        ["0.9", "1"],
        ["-0.1", "1"],
        ["1_0", "1"],
        ["+0", "1"],
        ["²", "1"],
        [None, 1],
        [-1, 1],
        [2, 1],
    ):
        res = TopiaryResult(pd.DataFrame({"input_sample_id": bad_values, "row": [1, 2]}))
        res.extra = {
            DATASET_METADATA: {
                SHARED_TABLE_COLUMNS_FIELD: {"input_sample_id": ids},
            }
        }
        with pytest.raises(ValueError, match="shared column index"):
            restore_legacy_v1_table_columns(res)


def test_clean_gene_name_strips_blank_semicolon_entries():
    """Unnamed transcripts joined with named genes never emit leading/trailing semicolons (#1391)."""
    from vaxrank.identifiers import clean_gene_name
    from vaxrank.mutant_protein_fragment import MutantProteinFragment
    from vaxrank.vaccine_antigen import VaccineAntigen

    assert clean_gene_name(";NUSAP1") == "NUSAP1"
    assert clean_gene_name("OC90;") == "OC90"
    assert clean_gene_name(";NUSAP1;;OC90; NUSAP1 ;") == "NUSAP1;OC90"
    assert clean_gene_name(["", "  ", "NUSAP1", None, "OC90;"]) == "NUSAP1;OC90"
    assert clean_gene_name(";") == ""

    frag = MutantProteinFragment(
        variant=None,
        gene_name=";NUSAP1",
        amino_acids="ACDEFGHIKLMNPQRSTVWY",
        mutant_amino_acid_start_offset=5,
        mutant_amino_acid_end_offset=6,
        supporting_reference_transcripts=(),
        n_overlapping_reads=10,
        n_alt_reads=5,
        n_ref_reads=5,
        n_alt_reads_supporting_protein_sequence=5,
    )
    assert frag.gene_name == "NUSAP1"
    ag = VaccineAntigen.from_mutant_protein_fragment(frag)
    assert ag.gene_name == "NUSAP1"
    ag2 = _make_antigen("ACDEFGHIKLMNPQRSTVWY", ((5, 6),), "test-oc90")
    from dataclasses import replace as dc_replace
    ag2 = dc_replace(ag2, gene_name="OC90;")
    assert ag2.gene_name == "OC90"


def test_novel_prediction_windows_skips_100pct_reference_sv_and_narrows_sparse_sv(monkeypatch):
    """Long SV antigens skip 100%-reference-self proteins and narrow around sparse novel k-mers (#1389)."""
    from vaxrank.compact_kmer_index import CompactKmerIndex
    from vaxrank.epitope_logic import novel_prediction_windows_for_antigen
    from vaxrank import reference_proteome as ref_mod

    # 300-aa wild-type reference protein (all 8-11mers present in reference).
    wt_seq = "".join("ACDEFGHIKLMNPQRSTVWY"[((i * 7 + (i // 13) * 3) % 20)] for i in range(300))
    index = CompactKmerIndex(wt_seq.encode("utf-8"), min_len=1, max_len=1 << 30)
    fake_snapshot = ((wt_seq, ()),)
    fake_genome = object()
    monkeypatch.setattr(ref_mod, "_protein_source_snapshot", lambda g: fake_snapshot)
    monkeypatch.setattr(ref_mod, "_protein_source_index", lambda g, s: index)

    # 100% reference-self 300-aa SV (e.g. interior tandem duplication): returns () -> skip prediction!
    ref_only_ag = _make_antigen(wt_seq, ((0, 300),), "sv-dup-all-ref")
    assert novel_prediction_windows_for_antigen(
        ref_only_ag, fake_genome, peptide_lengths=(8, 9, 10, 11)
    ) == ()

    # Sparse single-breakpoint 300-aa SV (one novel substitution at residue 150):
    # narrows prediction window strictly around residue 150 + flank_aa.
    mut_aa = "W" if wt_seq[150] != "W" else "M"
    sparse_seq = wt_seq[:150] + mut_aa + wt_seq[151:]
    sparse_ag = _make_antigen(sparse_seq, ((0, 300),), "sv-sparse-breakpoint")
    windows = novel_prediction_windows_for_antigen(
        sparse_ag, fake_genome, peptide_lengths=(8, 9, 10, 11), flank_aa=30
    )
    assert windows is not None and len(windows) == 1
    w_start, w_end = windows[0]
    assert w_start > 50 and w_end < 250
    assert w_start <= 150 < w_end


def test_self_reference_match_sources_interned_across_distinct_peptides(tmp_path):
    """Distinct WT peptides sharing identical isoform sources store those sources once (#1390)."""
    from mhctools.pred import Kind, Prediction
    from topiary import read_tsv
    from vaxrank.candidate_epitope import CandidateEpitope
    from vaxrank.vaccine_antigen import SelfReferenceMatch, SelfReferenceSource

    shared_sources = tuple(
        SelfReferenceSource(
            gene_id=f"ENSG0000013780{j}",
            transcript_id=f"ENST0000038901{j}",
            protein_id=f"ENSP0000037366{j}",
            gene_name="NUSAP1",
            species="homo_sapiens",
            transcript_biotype="protein_coding",
            reference_entry="ensembl",
        )
        for j in range(6)
    )
    peps = ("SIINFEKLA", "GILGFVFTL", "ELAGIGILT", "NLVPMVATV")
    epitopes = [
        CandidateEpitope(
            sequence=pep,
            source_sequence="A" * 50,
            offset=i,
            predictions=(
                Prediction(
                    source_sequence_name="sv1",
                    offset=i,
                    peptide=pep,
                    allele="HLA-A*02:01",
                    kind=Kind.pMHC_affinity,
                    score=0.8,
                    percentile_rank=0.5,
                    predictor_name="mhcflurry",
                    predictor_version="2.5.45",
                ),
            ),
            patient_alleles=("HLA-A*02:01",),
            prediction_id=f"obs:{i}:{pep}",
            source_name="sv1",
            occurs_in_reference=True,
            occurs_in_non_CTA_reference=True,
            self_reference_match=SelfReferenceMatch(
                peptide=pep,
                occurs=True,
                sources=shared_sources,
                antigen_kind="mutation",
                genome_release="110",
                source_provenance_complete=True,
            ),
        )
        for i, pep in enumerate(peps)
    ]
    from topiary import read_parquet
    from vaxrank.dataset_codec import dataset_v2_summary_payload
    from vaxrank.text_io import DATASET_METADATA_V2

    for ext, raw_reader in ((".parquet", read_parquet), (".tsv.gz", read_tsv)):
        path = tmp_path / f"interned_sources{ext}"
        EpitopeDataset.from_predictions(epitopes).save(path)

        payload = dataset_v2_summary_payload(raw_reader(path).extra[DATASET_METADATA_V2])
        # The 6-isoform sources tuple is stored ONCE in the v2 reference-sources table.
        assert len(payload["epitopes_v2"]["rs"]) == 1

        loaded = EpitopeDataset.load(path)
        assert list(loaded.epitopes) == epitopes
        # Decoded sources tuples share object identity across all 4 epitopes.
        assert (
            loaded.epitopes[0].self_reference_match.sources
            is loaded.epitopes[-1].self_reference_match.sources
        )


def test_default_parquet_output_fast_loh_replay_and_compare_discovery(tmp_path):
    """--output-dir emits candidate_predictions.parquet, replays LOH cleanly without building report_df, and compare discovers it (#1387, #1390)."""
    from pathlib import Path
    import yaml
    from vaxrank.cli.entry_point import run_cli
    from vaxrank.compare import compare_runs, load_run_bundle
    from vaxrank.external_rescoring import detect_external_input_format

    fixture = Path(__file__).parent / "data/epitope_fixtures/lens_example.tsv"
    base_dir = tmp_path / "base"
    loh_dir = tmp_path / "loh"

    run_cli([
        "--external-input", str(fixture),
        "--output-dir", str(base_dir),
        "--vaccine-type", "peptide",
        "--no-processing-aware-annotation",
    ])
    parquet_path = base_dir / "candidate_predictions.parquet"
    assert parquet_path.is_file()
    assert not (base_dir / "candidate_predictions.tsv").exists()
    assert detect_external_input_format(parquet_path) == "epitopes"

    tb_yaml = loh_dir / "tumor_board_report.yaml"
    run_cli([
        "--external-input", str(parquet_path),
        "--mhc-loh-alleles", "HLA-A*02:01",
        "--no-output-epitopes",
        "--output-dir", str(loh_dir),
        "--output-tumor-board-report", str(tb_yaml),
        "--vaccine-type", "peptide",
        "--no-processing-aware-annotation",
    ])
    assert not (loh_dir / "candidate_predictions.parquet").exists()
    assert (loh_dir / "ranked_candidates.csv").is_file()
    assert tb_yaml.is_file()
    tb = yaml.safe_load(tb_yaml.read_text(encoding="utf-8"))
    assert "HLA-A*02:01" in tb["mhc_allele_status"]["masked_alleles"]

    # compare_runs discovers candidate_predictions.parquet automatically.
    bundle = load_run_bundle(base_dir)
    assert bundle["files_loaded"]["predictions_tsv"].endswith("candidate_predictions.parquet")
    diff = compare_runs(base_dir, loh_dir)
    assert diff["run_a"]["ranked_count"] >= 1
    assert diff["rank_preservation"]["total_unique_targets"] >= 1
