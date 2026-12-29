# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0

"""Regression tests for #289.

Two layered guarantees:

1. Prediction-input normalization coerces NaN / Inf to ``None`` and rejects
   unitless generic values. ``pMHC_presentation`` carries its dimensionless
   probability in ``score``, not in the units-bearing ``value`` field; older
   caches duplicated it into both columns.

2. ``cli.entry_point.serialize_json_nan_tolerant`` renders NaN / Inf as
   JSON ``null`` rather than crashing the writer. Defense in depth:
   even if a future producer leaks a NaN, the whole report doesn't
   get lost on the last step.
"""
import json
import math
import sys
from unittest.mock import patch

import numpy as np
import pandas as pd
import pytest


# ---- finite_prediction_value -------------------------------------------


def test_finite_prediction_value_passes_through_finite():
    from vaxrank.prediction_input import finite_prediction_value

    assert finite_prediction_value(0.0) == 0.0
    assert finite_prediction_value(123.456) == 123.456
    assert finite_prediction_value(-1e9) == -1e9


def test_finite_prediction_value_coerces_nan_and_inf():
    from vaxrank.prediction_input import finite_prediction_value

    assert finite_prediction_value(float('nan')) is None
    assert finite_prediction_value(float('inf')) is None
    assert finite_prediction_value(float('-inf')) is None


def test_finite_prediction_value_passes_none():
    from vaxrank.prediction_input import finite_prediction_value

    assert finite_prediction_value(None) is None


def test_finite_prediction_value_accepts_ints_and_numeric_strings():
    from vaxrank.prediction_input import finite_prediction_value

    assert finite_prediction_value(0) == 0.0
    assert finite_prediction_value(42) == 42.0
    assert finite_prediction_value("42.5") == 42.5


def test_finite_prediction_value_rejects_non_numeric_input():
    from vaxrank.prediction_input import finite_prediction_value

    with pytest.raises(ValueError, match="not numeric"):
        finite_prediction_value("strong")


def test_prediction_integer_accepts_pandas_style_integral_float_only():
    from vaxrank.prediction_input import prediction_integer

    assert prediction_integer(9.0, "Peptide length") == 9
    with pytest.raises(ValueError, match="Peptide length must be an integer"):
        prediction_integer(9.5, "Peptide length")
    with pytest.raises(ValueError, match="Peptide length must be an integer"):
        prediction_integer(True, "Peptide length")


# ---- predict_epitopes: presentation rows don't leak NaN ----------------


def _stub_topiary_predictions_df():
    """Build a minimal topiary-shaped frame with both affinity (real
    IC50 in ``value``) and presentation (``value=NaN``) rows for the
    same peptide × allele. Mirrors what mhctools.MHCflurry emits via
    TopiaryPredictor on real input."""
    rows = []
    # Affinity row — has IC50 in 'value' and 'affinity'
    rows.append({
        'peptide': 'KLQGHSAPV', 'peptide_length': 9,
        'peptide_offset': 0, 'allele': 'HLA-A*02:01',
        'kind': 'pMHC_affinity',
        'value': 50.0, 'affinity': 50.0,
        'score': 0.5, 'percentile_rank': 0.5,
        'prediction_method_name': 'mhcflurry',
        'predictor_version': '2.1.1',
        'source_sequence_name': 'gene',
    })
    # Legacy caches duplicated the dimensionless presentation score into
    # ``value``. It is finite, but it is not a physical quantity.
    rows.append({
        'peptide': 'KLQGHSAPV', 'peptide_length': 9,
        'peptide_offset': 0, 'allele': 'HLA-A*02:01',
        'kind': 'pMHC_presentation',
        'value': 0.42, 'affinity': float('nan'),
        'score': 0.42, 'percentile_rank': 1.7,
        'prediction_method_name': 'mhcflurry',
        'predictor_version': '2.1.1',
        'source_sequence_name': 'gene',
    })
    return pd.DataFrame(rows)


def test_predict_epitopes_does_not_emit_nan_value_for_presentation():
    """Dimensionless presentation output stays in ``score``, not ``value``."""
    from topiary import TopiaryPredictor
    from varcode import Variant

    from vaxrank.epitope_config import EpitopeConfig
    from vaxrank.epitope_logic import predict_epitopes
    from vaxrank.mutant_protein_fragment import MutantProteinFragment

    fake_df = _stub_topiary_predictions_df()

    class _StubTopiary(TopiaryPredictor):
        def __init__(self):
            pass

        def predict_from_named_sequences(self, _named_sequences):
            return fake_df

    fragment = MutantProteinFragment(
        variant=Variant('X', '1000', 'C', 'A', genome=None),
        gene_name='gene',
        amino_acids='KLQGHSAPVLDVIVNCDESLLASSD',
        mutant_amino_acid_start_offset=12,
        mutant_amino_acid_end_offset=13,
        n_overlapping_reads=10, n_alt_reads=5, n_ref_reads=5,
        n_alt_reads_supporting_protein_sequence=5,
        supporting_reference_transcripts=[])

    cfg = EpitopeConfig(
        min_epitope_score=0,
        default_methods={'pMHC_affinity': 'mhcflurry'})
    with patch('vaxrank.epitope_logic.ReferenceProteome'):
        epitopes = predict_epitopes(
            mhc_predictor=_StubTopiary(),
            protein_fragment=fragment,
            epitope_config=cfg,
            genome=None)

    # Every leaf Prediction must have a finite or None ``value`` —
    # never NaN.
    nan_records = []
    for e in epitopes:
        for p in e.predictions_flat():
            if isinstance(p.value, float) and math.isnan(p.value):
                nan_records.append(p)
    assert nan_records == [], (
        f'Expected no NaN in Prediction.value; found {len(nan_records)}: '
        f'{nan_records[:3]}')

    # The presentation prediction comes through as None: its finite legacy
    # value is a score duplicate without a physical unit.
    presentation_preds = [
        p for e in epitopes for p in e.predictions_flat()
        if p.kind == 'pMHC_presentation']
    assert presentation_preds, "expected pMHC_presentation leaf in output"
    assert all(p.value is None for p in presentation_preds), (
        "pMHC_presentation rows should have value=None, not NaN")
    assert all(p.score == pytest.approx(0.42) for p in presentation_preds), (
        "pMHC_presentation rows should preserve Topiary's score")


def test_physical_prediction_value_requires_known_units():
    from vaxrank.prediction_input import physical_prediction_value

    assert physical_prediction_value("pMHC_affinity", 50.0) == 50.0
    assert physical_prediction_value("pMHC_presentation", 0.42) is None
    assert physical_prediction_value(
        "pMHC_presentation", 0.42,
        {"unit": "arbitrary assay units"}) == 0.42


# ---- serialize_json_nan_tolerant ---------------------------------------


def test_json_writer_renders_nan_as_null():
    """Defense-in-depth: if a NaN slips past the producer guards, the
    JSON writer renders it as ``null`` rather than crashing."""
    from vaxrank.cli.entry_point import serialize_json_nan_tolerant

    payload = {'finite': 1.5, 'nan': float('nan'),
               'inf': float('inf'), 'neg_inf': float('-inf'),
               'nested': {'also_nan': float('nan')}}
    out = serialize_json_nan_tolerant(payload)
    parsed = json.loads(out)
    assert parsed['finite'] == 1.5
    assert parsed['nan'] is None
    assert parsed['inf'] is None
    assert parsed['neg_inf'] is None
    assert parsed['nested']['also_nan'] is None


def test_json_writer_handles_list_of_floats():
    """Lists of floats with embedded NaN also serialize cleanly."""
    from vaxrank.cli.entry_point import serialize_json_nan_tolerant

    payload = {'values': [1.0, float('nan'), 2.0, float('inf')]}
    parsed = json.loads(serialize_json_nan_tolerant(payload))
    assert parsed['values'] == [1.0, None, 2.0, None]


def test_json_writer_round_trips_real_payload():
    """A finite payload that doesn't trigger the NaN path should
    survive the writer with the same content."""
    from vaxrank.cli.entry_point import serialize_json_nan_tolerant

    payload = {'a': 1, 'b': 'string', 'c': [1, 2, 3], 'd': {'e': 4.5}}
    parsed = json.loads(serialize_json_nan_tolerant(payload))
    assert parsed == payload


@pytest.mark.parametrize("value", [np.float64('nan'), np.float64('inf'),
                                   np.float64('-inf')])
def test_json_writer_handles_nested_numpy_floats_without_mutating_input(value):
    from vaxrank.cli.entry_point import serialize_json_nan_tolerant

    payload = {'nested': [{'value': value}]}
    assert json.loads(serialize_json_nan_tolerant(payload)) == {
        'nested': [{'value': None}]}
    assert payload['nested'][0]['value'] is value


class Payload:
    # Module level: ``serializable`` on Python 3.14 refuses classes it cannot
    # look up by name in a module, so a function-local class fails there.
    def __init__(self, value):
        self.value = value


def test_json_writer_normalizes_serializable_containers_and_objects():
    from vaxrank.cli.entry_point import serialize_json_nan_tolerant

    payload = {'tuple': (float('nan'),), 'set': {float('inf')},
               'object': Payload(float('-inf'))}
    parsed = json.loads(serialize_json_nan_tolerant(payload))
    assert parsed['tuple']['__value__'] == [None]
    assert parsed['set']['__value__'] == [None]
    assert parsed['object']['value'] is None
    assert parsed['object']['__class__']['__name__'] == 'Payload'


def test_json_writer_preserves_report_encoding():
    from vaxrank.cli.entry_point import serialize_json_nan_tolerant

    payload = {'values': [float('nan'), float('inf'), float('-inf')],
               'negative_zero': -0.0, 'tiny': 5e-324, 'large': 2 ** 64,
               'text': 'café'}
    assert serialize_json_nan_tolerant(payload) == (
        '{"values": [null, null, null], "negative_zero": -0.0, '
        '"tiny": 5e-324, "large": 18446744073709551616, "text": "caf\\u00e9"}')


def test_json_writer_works_when_simplejson_cannot_be_imported(monkeypatch):
    from vaxrank.cli.entry_point import serialize_json_nan_tolerant

    monkeypatch.setitem(sys.modules, 'simplejson', None)
    assert json.loads(serialize_json_nan_tolerant({'value': float('nan')})) == {
        'value': None}
