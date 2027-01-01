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

"""
Serialization, deserialization, and import of epitope predictions.

Supports:
  - vaxrank native (CSV/TSV roundtrip of one row per leaf prediction)
  - pVACseq aggregated TSV (all_epitopes.aggregated.tsv)
  - LENS report TSV

All loader functions emit ``list[vaxrank.candidate_epitope.CandidateEpitope]``.
Native CSV/TSV files carry one canonical serialized dataclass payload per
candidate alongside their flat prediction columns; older files retain their
field-by-field compatibility loader. External loaders feed normalized rows to
:func:`~vaxrank.candidate_epitope.candidate_epitopes_from_rows`, which groups
them by complete ``ExternalPredictionKey`` identity.
"""

import json
import logging
import math
import os
from typing import Any, Optional

import pandas as pd
from mhctools.pred import Prediction

from . import cells
from .allele_validation import (
    parse_prediction_allele, validate_peptide_alleles,
    validate_prediction_allele, validate_prediction_frame,
)
from .epitope_dsl import prediction_kind_for_method
from .external_prediction import (
    _PVACSEQ_DNA_VAF_COLUMNS,
    _PVACSEQ_RNA_VAF_COLUMNS,
    ExternalPredictionKey,
)
from .external_report import (
    GENOMIC_VARIANT_COLUMN, ExternalRecord, ExternalReport,
)
from .native_serialization import from_native_json, to_native_json
from .prediction_input import physical_prediction_value
from .text_io import (
    is_parquet_file,
    is_parquet_path,
    is_tsv_path,
    native_table_separator,
    open_text_auto,
    pandas_compression,
)
from .candidate_epitope import (
    SOURCE_CLASS_MUTATION, CandidateEpitope, candidate_epitopes_from_rows,
)

logger = logging.getLogger(__name__)


# ── Vaxrank native format ────────────────────────────────────────────────────

NATIVE_EPITOPE_COLUMN = "candidate_epitope_json"


VAXRANK_COLUMNS = [
    "allele",
    "peptide_sequence",
    "wt_peptide_sequence",
    "ic50",
    "wt_ic50",
    "percentile_rank",
    "prediction_method_name",
    "source_class",
    "overlaps_mutation",
    # Targetability and the antigen-aware exact-self result are *decisions*,
    # not raw inputs: a reload that dropped them silently re-admitted
    # held-out epitopes as vaccine targets, because both fields fall back to
    # the permissive legacy behavior when absent.
    "overlaps_targetable",
    "self_reference_match",
    "host_reference_match",
    "source_sequence",
    "source_name",
    # Flanking residues drive processing/cleavage predictors, so a reload
    # without them cannot reproduce the scores of the file it read.
    "n_flank",
    "c_flank",
    "prediction_id",
    "offset",
    "occurs_in_reference",
    "occurs_in_non_CTA_reference",
    "predictor_version",
    # Generic prediction fields. The legacy ``ic50`` column remains above
    # for compatibility, but cannot represent presentation, processing, or
    # any future non-affinity kind.
    "prediction_kind",
    "prediction_peptide",
    "prediction_value",
    "prediction_score",
    "prediction_tcr",
    "prediction_n_flank",
    "prediction_c_flank",
    "prediction_source_sequence_name",
    "prediction_offset",
    # Explicit input-allele membership is necessary for canonical
    # allele-independent processing predictions.
    "patient_alleles",
    # Why each allele was credited with this candidate's allele-free
    # evidence. Recorded rather than recomputed: the attribution depends on
    # the policy in force when the candidate was scored, so a reload under a
    # different config would otherwise silently re-derive a different answer
    # and present it as what the run produced.
    "allele_attributions",
    # Preserve the exact configured DSL result so a native reload does not
    # silently revert to an unrelated default scoring formula.
    "per_allele_scores",
    "ms_scoring",
    # Generic WT fields parallel the mutant prediction fields. The legacy
    # ``wt_ic50`` column remains populated for affinity consumers.
    "wt_prediction_kind",
    "wt_prediction_peptide",
    "wt_prediction_value",
    "wt_prediction_score",
    "wt_percentile_rank",
    "wt_prediction_tcr",
    "wt_prediction_n_flank",
    "wt_prediction_c_flank",
    "wt_prediction_source_sequence_name",
    "wt_prediction_offset",
    # The canonical record. Append it so existing positional readers retain
    # the historical column order. It appears once, on the first flat
    # prediction row for each candidate; the preceding columns are a stable
    # compatibility and inspection view. Future dataclass fields round-trip
    # through this payload without another hand-maintained load branch.
    NATIVE_EPITOPE_COLUMN,
]


def epitope_prediction_rows(epitope):
    """Project one serialized candidate onto flat prediction rows.

    The serialized dataclass payload on the first row is authoritative. Every
    mutant prediction kind is also emitted in the historical flat shape for
    compatibility and inspection; affinity values remain duplicated into the
    legacy ``ic50`` column. A candidate with no mutant predictions gets one
    payload-only row rather than disappearing from the file.
    """
    wt = epitope.wt
    wt_peptide_sequence = wt.sequence if wt is not None else ""
    wt_by_key = {}
    if wt is not None:
        for p in wt.predictions_flat():
            key = (
                p.kind, p.predictor_name, p.predictor_version, p.allele)
            wt_by_key.setdefault(key, []).append(p)
    rows = []
    for p in epitope.predictions_flat():
        key = (p.kind, p.predictor_name, p.predictor_version, p.allele)
        matching_wt = wt_by_key.get(key, [])
        wt_prediction = matching_wt.pop(0) if matching_wt else None
        rows.append({
            "allele": p.allele,
            "peptide_sequence": epitope.sequence,
            "wt_peptide_sequence": wt_peptide_sequence,
            "ic50": p.value if p.kind == "pMHC_affinity" else None,
            "wt_ic50": (
                wt_prediction.value
                if (
                    wt_prediction is not None
                    and wt_prediction.kind == "pMHC_affinity"
                )
                else None),
            "percentile_rank": p.percentile_rank,
            "prediction_method_name": p.predictor_name,
            "source_class": epitope.source_class,
            "overlaps_mutation": epitope.overlaps_mutation,
            "overlaps_targetable": epitope.overlaps_targetable,
            "self_reference_match": (
                epitope.self_reference_match.to_json()
                if epitope.self_reference_match is not None else ""),
            "host_reference_match": (
                epitope.host_reference_match.to_json()
                if epitope.host_reference_match is not None else ""),
            "source_sequence": epitope.source_sequence,
            "source_name": epitope.source_name,
            "n_flank": epitope.n_flank,
            "c_flank": epitope.c_flank,
            "prediction_id": epitope.prediction_id,
            "offset": epitope.offset,
            "occurs_in_reference": epitope.occurs_in_reference,
            "occurs_in_non_CTA_reference": epitope.occurs_in_non_CTA_reference,
            "predictor_version": p.predictor_version,
            "prediction_kind": p.kind,
            "prediction_peptide": p.peptide,
            "prediction_value": p.value,
            "prediction_score": p.score,
            "prediction_tcr": p.tcr,
            "prediction_n_flank": p.n_flank,
            "prediction_c_flank": p.c_flank,
            "prediction_source_sequence_name": p.source_sequence_name,
            "prediction_offset": p.offset,
            "patient_alleles": json.dumps(
                list(epitope.patient_alleles), separators=(",", ":")),
            "allele_attributions": json.dumps(
                [a.to_dict() for a in epitope.allele_attributions],
                sort_keys=True, separators=(",", ":")),
            "ms_scoring": json.dumps(epitope.ms_scoring, sort_keys=True, separators=(",", ":")),
            "per_allele_scores": json.dumps(
                epitope.per_allele_scores,
                sort_keys=True,
                separators=(",", ":"),
            ),
            "wt_prediction_kind": (
                wt_prediction.kind if wt_prediction is not None else ""),
            "wt_prediction_peptide": (
                wt_prediction.peptide if wt_prediction is not None else ""),
            "wt_prediction_value": (
                wt_prediction.value if wt_prediction is not None else None),
            "wt_prediction_score": (
                wt_prediction.score if wt_prediction is not None else None),
            "wt_percentile_rank": (
                wt_prediction.percentile_rank
                if wt_prediction is not None else None),
            "wt_prediction_tcr": (
                wt_prediction.tcr if wt_prediction is not None else ""),
            "wt_prediction_n_flank": (
                wt_prediction.n_flank if wt_prediction is not None else ""),
            "wt_prediction_c_flank": (
                wt_prediction.c_flank if wt_prediction is not None else ""),
            "wt_prediction_source_sequence_name": (
                wt_prediction.source_sequence_name
                if wt_prediction is not None else None),
            "wt_prediction_offset": (
                wt_prediction.offset if wt_prediction is not None else None),
        })
    if not rows:
        rows.append({})
    rows[0][NATIVE_EPITOPE_COLUMN] = to_native_json(epitope)
    return rows


def predictions_to_dataframe(epitopes):
    """Convert a collection of ``CandidateEpitope`` objects to a flat DataFrame
    matching :data:`VAXRANK_COLUMNS` — normally one row per mutant prediction
    leaf, regardless of prediction kind. Candidates without predictions retain
    one payload-only row.

    Parameters
    ----------
    epitopes : iterable of CandidateEpitope
    """
    rows = []
    for e in epitopes:
        rows.extend(epitope_prediction_rows(e))
    return pd.DataFrame(rows, columns=VAXRANK_COLUMNS)


def save_predictions(epitopes, path, *, dataset=None):
    """Save ``CandidateEpitope`` objects to a native CSV/TSV file.

    The canonical dataclass payload round-trips the complete object. Flat
    prediction columns remain alongside it for existing readers and audits.

    Format is inferred from the file extension (.tsv -> tab, else comma).
    """
    if dataset is not None:
        from dataclasses import replace
        replace(dataset, epitopes=tuple(epitopes)).save(path)
        return
    if is_parquet_path(path):
        from .epitope_dataset import EpitopeDataset
        EpitopeDataset.from_predictions(epitopes).save(path)
        return
    df = predictions_to_dataframe(epitopes)
    sep = "\t" if is_tsv_path(path) else ","
    ensure_parent_dir(path)
    df.to_csv(path, sep=sep, index=False)
    logger.info("Saved %d native epitope row(s) to %s", len(df), path)


def load_predictions(path):
    """Load a vaxrank-native Parquet/CSV/TSV file.

    Current files reconstruct each complete ``CandidateEpitope`` from its
    canonical dataclass payload. Files written before that payload was added
    remain supported through the flat compatibility columns; generic legacy
    rows must carry an explicit prediction kind and score, while the oldest
    affinity-only rows retain their historical defaults.
    """
    if is_parquet_file(path):
        from .epitope_dataset import EpitopeDataset
        return list(EpitopeDataset.load(path).epitopes)
    with open_text_auto(path) as stream:
        header = stream.readline()
        if header.startswith("#"):
            from .epitope_dataset import EpitopeDataset
            return list(EpitopeDataset.load(path).epitopes)
    sep = native_table_separator(path, header)
    df = pd.read_csv(
        path,
        sep=sep,
        compression=pandas_compression(path),
        dtype=str,
        keep_default_na=False,
    )

    if NATIVE_EPITOPE_COLUMN in df.columns:
        epitopes = []
        for row_index, payload in enumerate(df[NATIVE_EPITOPE_COLUMN]):
            if cells.missing(payload):
                continue
            try:
                epitope = from_native_json(str(payload), CandidateEpitope)
                validate_peptide_alleles(epitope, f"{path}, native row {row_index + 2}")
                epitopes.append(epitope)
            except (ImportError, KeyError, TypeError, ValueError) as error:
                raise ValueError(
                    "Invalid serialized CandidateEpitope in %s at native row %d: %s"
                    % (path, row_index + 2, error)
                ) from error
        if len(df) and not epitopes:
            raise ValueError(
                "Native epitope file has no serialized CandidateEpitope payload"
            )
        return epitopes

    def string_or_empty(val):
        if val is None or (isinstance(val, float) and pd.isna(val)):
            return ""
        return str(val)

    def optional_float(val):
        if cells.missing(val):
            return None
        return float(val)

    has_generic_predictions = "prediction_kind" in df.columns

    rows = []
    for row_number, row in enumerate(df.to_dict(orient="records"), start=2):
        wt_ic50 = optional_float(row.get("wt_ic50"))
        percentile_rank = optional_float(row.get("percentile_rank"))
        peptide = row["peptide_sequence"]
        wt_peptide = string_or_empty(row.get("wt_peptide_sequence", ""))
        method = string_or_empty(row.get("prediction_method_name", ""))
        version = string_or_empty(row.get("predictor_version", ""))
        allele = string_or_empty(row.get("allele", ""))
        if has_generic_predictions:
            kind = string_or_empty(row.get("prediction_kind"))
            if not kind:
                raise ValueError(
                    "Native epitope row is missing prediction_kind")
            score = optional_float(row.get("prediction_score"))
            if score is None:
                raise ValueError(
                    "Native epitope row is missing prediction_score")
            value = physical_prediction_value(
                kind, optional_float(row.get("prediction_value")))
            prediction_peptide = string_or_empty(
                row.get("prediction_peptide")) or peptide
        else:
            # Legacy files only represented affinity IC50 and did not retain
            # normalized scores. Keep that historical 0.0 compatibility
            # behavior only when the generic schema is entirely absent.
            kind = prediction_kind_for_method(method)
            score = 0.0
            value = float(row["ic50"])
            prediction_peptide = peptide
        validate_prediction_allele(kind, allele, f"{path}, native row {row_number}")
        mutant = Prediction(
            kind=kind, predictor_name=method, predictor_version=version,
            allele=allele, peptide=prediction_peptide, value=value,
            score=score,
            percentile_rank=(
                float(percentile_rank) if percentile_rank is not None
                else None),
            tcr=string_or_empty(row.get("prediction_tcr", "")),
            n_flank=string_or_empty(row.get("prediction_n_flank", "")),
            c_flank=string_or_empty(row.get("prediction_c_flank", "")),
            source_sequence_name=(
                string_or_empty(row.get("prediction_source_sequence_name"))
                or None),
            offset=int(optional_float(row.get("prediction_offset")) or 0),
        )
        wt = None
        wt_kind = string_or_empty(row.get("wt_prediction_kind", ""))
        if wt_kind:
            validate_prediction_allele(wt_kind, allele, f"{path}, native row {row_number}, WT comparator")
            wt_score = optional_float(row.get("wt_prediction_score"))
            if wt_score is None:
                raise ValueError(
                    "Native epitope row is missing wt_prediction_score")
            wt = Prediction(
                kind=wt_kind, predictor_name=method,
                predictor_version=version, allele=allele,
                peptide=(
                    string_or_empty(row.get("wt_prediction_peptide"))
                    or wt_peptide),
                value=physical_prediction_value(
                    wt_kind, optional_float(row.get("wt_prediction_value"))),
                score=wt_score,
                percentile_rank=optional_float(row.get("wt_percentile_rank")),
                tcr=string_or_empty(row.get("wt_prediction_tcr", "")),
                n_flank=string_or_empty(
                    row.get("wt_prediction_n_flank", "")),
                c_flank=string_or_empty(
                    row.get("wt_prediction_c_flank", "")),
                source_sequence_name=(
                    string_or_empty(
                        row.get("wt_prediction_source_sequence_name"))
                    or None),
                offset=int(optional_float(
                    row.get("wt_prediction_offset")) or 0),
            )
        elif wt_ic50 is not None:
            wt = Prediction(
                kind=kind, predictor_name=method,
                predictor_version=version, allele=allele,
                peptide=wt_peptide,
                value=physical_prediction_value(kind, wt_ic50), score=0.0,
                percentile_rank=None,
            )
        attributions_raw = string_or_empty(
            row.get("allele_attributions", ""))
        allele_attributions = ()
        if attributions_raw:
            from .allele_evidence import AlleleAttribution

            allele_attributions = tuple(
                AlleleAttribution.from_dict(entry)
                for entry in json.loads(attributions_raw))
        patient_alleles_raw = string_or_empty(row.get("patient_alleles", ""))
        patient_alleles = (
            tuple(json.loads(patient_alleles_raw))
            if patient_alleles_raw else ())
        per_allele_scores_raw = string_or_empty(
            row.get("per_allele_scores", ""))
        per_allele_scores = (
            json.loads(per_allele_scores_raw)
            if per_allele_scores_raw else {})
        occurs_in_ref = cells.boolean(row.get("occurs_in_reference"), default=False)
        # ``overlaps_targetable`` is tri-state: True / False / "producer did
        # not decide". A blank cell must reload as None, not as False.
        targetable_raw = row.get("overlaps_targetable")
        overlaps_targetable = (
            None if cells.missing(targetable_raw)
            else cells.boolean(targetable_raw))
        from .vaccine_antigen import SelfReferenceMatch
        reference_matches = {}
        for name in ('self_reference_match', 'host_reference_match'):
            raw = string_or_empty(row.get(name, ''))
            reference_matches[name] = from_native_json(raw, SelfReferenceMatch) if raw else None
        rows.append({
            'peptide': peptide,
            'source': string_or_empty(row.get("source_sequence", "")),
            'source_name': string_or_empty(row.get("source_name", "")),
            'n_flank': string_or_empty(row.get("n_flank", "")),
            'c_flank': string_or_empty(row.get("c_flank", "")),
            'prediction_id': string_or_empty(row.get("prediction_id", "")),
            'offset': int(optional_float(row.get("offset")) or 0),
            'overlaps_targetable': overlaps_targetable,
            **reference_matches,
            'mutant': mutant,
            'wt': wt,
            'source_class': string_or_empty(
                row.get("source_class", "")) or None,
            'overlaps_mutation': cells.boolean(
                row.get("overlaps_mutation"), default=True),
            'occurs_in_reference': occurs_in_ref,
            # Fall back to raw occurs_in_reference when the CSV is
            # from a pre-3.0 producer that didn't emit this column.
            'occurs_in_non_CTA_reference': cells.boolean(
                row.get("occurs_in_non_CTA_reference"), default=occurs_in_ref),
            'patient_alleles': patient_alleles,
            'per_allele_scores': per_allele_scores,
            'ms_scoring': json.loads(string_or_empty(row.get('ms_scoring', '')) or '{}'),
            'allele_attributions': allele_attributions,
        })
    return candidate_epitopes_from_rows(rows)


# ── pVACseq import ───────────────────────────────────────────────────────────

def _format_nm(value):
    # Missing affinity → blank, consistent with every other missing
    # value in the neoepitope CSVs (see _build_lens_report_row). A
    # blank cell in a "Predicted … affinity" column reads as "not
    # predicted" without mixing a string sentinel into numeric data.
    value = cells.number(value)
    return '%.2f nM' % value if value is not None else ''


# Canonical core of the per-(peptide, allele) neoepitope table. All
# three input paths (VCF pipeline, LENS, pVACseq) build their report
# rows on top of this so the shared columns — and the missing-value
# convention — are produced by one piece of code and can't drift
# (this is where the old "No prediction" vs blank inconsistency came
# from: three hand-rolled row dicts). Affinity args are raw nM floats
# (or None → blank). Callers append their source-specific columns.
def neoepitope_core_row(allele, mutant_peptide, mutant_affinity,
                        wt_peptide, wt_affinity, gene_name, variant,
                        score=None):
    """Build the shared core columns of one neoepitope-report row.

    ``score`` is included only when provided (the pipeline path
    surfaces it inline; the import paths add ``vaxrank_score`` in
    :func:`write_neoepitope_report`). Affinities are raw nM floats or
    None; formatting + the missing-value rule live in ``_format_nm``.
    """
    row = {
        'Allele': allele or '',
        'Mutant peptide sequence': mutant_peptide or '',
    }
    if score is not None:
        row['Score'] = score
    row['Predicted mutant pMHC affinity'] = _format_nm(mutant_affinity)
    row['Wildtype sequence'] = wt_peptide or ''
    row['Predicted wildtype pMHC affinity'] = _format_nm(wt_affinity)
    row['Gene name'] = gene_name or ''
    row['Genomic variant'] = variant or ''
    return row


def neoepitope_comparison_row(epitope, allele, predictor=None, version=None):
    """Display patient comparisons separately from the historical WT columns.

    Affinity is shown only for the requested allele, predictor and version.
    Missing or conflicting measurements stay unreported rather than selecting
    an arbitrary leaf. This view does not change scoring evidence.
    """
    from .report_display import reference_affinity_values

    evidence = epitope.comparison_evidence
    if evidence is None:
        return {}
    comparator = epitope.reference_comparator
    values = reference_affinity_values(epitope, allele, predictor, version)
    return {
        'Comparison reference': 'Patient background (' + evidence['baseline_policy'] + ')',
        'Comparison sequence': comparator.sequence if comparator is not None else '',
        'Predicted comparison pMHC affinity': _format_nm(next(iter(values)) if len(values) == 1 else None),
        'Comparison affinity state': ('model_not_selected' if predictor is None else
                                      'conflicting' if len(values) > 1 else 'recorded' if values else 'unmeasured'),
        'Comparison state': evidence['comparison'],
        'Comparison prediction state': evidence.get('prediction_state', ''),
        'Comparison prediction context': evidence.get('prediction_context', ''),
        'Comparison source evidence': evidence.get('evidence_id', ''),
    }


def _topiary_group_source(row):
    """Source key matching topiary.ranking.EvalContext grouping."""
    return (
        cells.text(row.get("variant"))
        or cells.text(row.get("source_sequence_name"))
        or cells.text(row.get("peptide"))
    )


def _topiary_pvacseq_to_epitope_rows(rows):
    """Convert topiary.read_pvacseq long-form rows to CandidateEpitope rows."""
    epitope_rows = []
    n_rows = 0
    for row in rows:
        peptide = cells.text(row.get("peptide"))
        allele = cells.text(row.get("allele"))
        value = cells.number(row.get("value"))
        method = cells.text(row.get("prediction_method_name")) or "pvacseq"
        version = cells.text(row.get("predictor_version"))
        kind = (
            cells.text(row.get("kind"))
            or prediction_kind_for_method(method))
        percentile_rank = cells.number(row.get("percentile_rank"))
        score = cells.number(row.get("score"))
        if not peptide or not allele:
            continue
        value = physical_prediction_value(kind, value)
        # A peptide/allele observation remains a candidate even without a
        # quantitative leaf. Its partial/absent measurements are retained in
        # the original Topiary frame for policy ranking and native replay.
        mutant = (Prediction(
            kind=kind, predictor_name=method, predictor_version=version,
            allele=allele, peptide=peptide, value=value,
            score=score if score is not None else 0.0,
            percentile_rank=percentile_rank,
        ) if value is not None or score is not None else None)

        wt = None
        wt_value = cells.number(row.get("wt_value"))
        wt_score = cells.number(row.get("wt_score"))
        wt_percentile_rank = cells.number(row.get("wt_percentile_rank"))
        if wt_value is not None or wt_score is not None:
            wt_method = cells.text(row.get("wt_prediction_method_name")) or method
            wt_version = cells.text(row.get("wt_predictor_version")) or version
            wt_value = physical_prediction_value(kind, wt_value)
            wt = Prediction(
                kind=kind, predictor_name=wt_method,
                predictor_version=wt_version, allele=allele,
                peptide=cells.text(row.get("wt_peptide")),
                value=wt_value,
                score=wt_score if wt_score is not None else 0.0,
                percentile_rank=wt_percentile_rank,
            )

        epitope_rows.append({
            'peptide': peptide,
            # pVACseq ships no source-protein context, so the peptide *is*
            # its own source window — the same thing the prediction identity
            # records. The variant string is provenance and belongs in
            # ``source_name``; storing it in ``source_sequence`` made a
            # non-sequence look like a sequence, and any consumer that
            # sliced that window (construct assembly does) got a fragment of
            # the variant's *name* back.
            'source': peptide,
            'source_name': _topiary_group_source(row),
            'prediction_id': cells.text(row.get("prediction_id")),
            # 0, not the frame's peptide_offset, and for the same reason
            # ExternalPredictionKey.from_pvacseq_row pins it: the peptide is
            # its own source window, so it sits at offset 0 of that window.
            # Reading a source-protein offset here would let the epitope and
            # the identity that names it disagree about the same position.
            'offset': 0,
            'mutant': mutant,
            'wt': wt,
            'patient_alleles': (allele,),
            'source_class': SOURCE_CLASS_MUTATION,
            'overlaps_mutation': cells.boolean(
                row.get("contains_mutant_residues"), default=True),
            'occurs_in_reference': cells.boolean(row.get("pvacseq_ref_match")),
            'occurs_in_non_CTA_reference': cells.boolean(
                row.get("pvacseq_ref_match")),
        })
        n_rows += 1
    return epitope_rows, n_rows


_EXPRESSION_REPORT_COLUMNS = (
    ("gene_expression", "Gene expression", cells.number),
    ("transcript_expression", "Transcript expression", cells.number),
    ("rna_alt_expression", "RNA alternate-allele expression", cells.number),
    (
        "rna_alt_expression_method",
        "RNA alternate-allele expression method",
        cells.text,
    ),
    ("peptide_tpm", "Peptide TPM", cells.number),
    ("alt_tpm", "Alt TPM", cells.number),
    ("translation_rate", "Translation rate", cells.number),
    ("log2_translation_efficiency", "Translation efficiency (log2)", cells.number),
    ("ln_translation_efficiency", "Translation efficiency (ln)", cells.number),
    (
        "ln_translation_efficiency_residual",
        "Translation efficiency residual (ln)",
        cells.number,
    ),
    ("relative_translation_weight", "Relative translation weight", cells.number),
    ("protein_synthesis_rate", "Protein synthesis rate", cells.number),
    ("alt_protein_synthesis_rate", "Alt protein synthesis rate", cells.number),
    ("relative_protein_synthesis_rate", "Relative protein synthesis rate", cells.number),
    ("protein_abundance", "Protein abundance (MS)", cells.number),
)


def _expression_report_fields(row):
    """Project Topiary's level-explicit expression evidence into a report.

    A missing source column stays absent. In particular, gene- and
    transcript-level abundance are never substituted for one another, and an
    alternate-allele estimate remains paired with the method that produced it.
    """
    return {
        report_column: converter(row.get(source_column))
        for source_column, report_column, converter in _EXPRESSION_REPORT_COLUMNS
        if source_column in row
    }


def _build_pvacseq_report_row(row):
    """Build one user-facing report row from a topiary pVACseq row."""
    rna_vaf = cells.first_number(row, *_PVACSEQ_RNA_VAF_COLUMNS)
    dna_vaf = cells.first_number(row, *_PVACSEQ_DNA_VAF_COLUMNS)
    out = neoepitope_core_row(
        allele=cells.text(row.get("allele")),
        mutant_peptide=cells.text(row.get("peptide")),
        mutant_affinity=row.get("value"),
        wt_peptide=cells.text(row.get("wt_peptide")),
        wt_affinity=row.get("wt_value"),
        gene_name=cells.text(row.get("gene")),
        variant=cells.text(row.get("variant")))
    out.update({
        'Tier': cells.text(row.get("pvacseq_tier")),
        'Ref Match': cells.boolean(row.get("pvacseq_ref_match")),
        'RNA VAF': rna_vaf,
        'DNA VAF': dna_vaf,
        '%ile MT': cells.number(row.get("percentile_rank")),
        'Prediction identity': cells.text(row.get("prediction_id")),
        'Source sequence name': _topiary_group_source(row),
        'Peptide offset': int(cells.number(row.get("peptide_offset")) or 0),
        'MHC class': cells.text(row.get("mhc_class")),
        'Contains mutant residues': cells.boolean(
            row.get("contains_mutant_residues"), default=True),
    })
    out.update(_expression_report_fields(row))
    for col, value in row.items():
        if col.startswith("pvacseq_") and col not in {
                "pvacseq_ref_match", "pvacseq_tier"}:
            out[col] = cells.number(value)
    return out


# pVACseq's all_epitopes flavor carries both a row key (``Index``) and genomic
# coordinates. ``topiary.read_pvacseq`` prefers ``Index`` for its ``variant``
# column and does not carry the coordinate columns through — so the identity
# survives the normalization and the genome position does not. Construct
# ranking needs the position, so we recover it here, at load, keyed by the
# same identity topiary produced. This is the only place the raw TSV is
# consulted, and what it recovers is stated rather than assumed.
_PVACSEQ_COORDINATE_COLUMNS = ("Chromosome", "Start", "Reference", "Variant")


def parse_positive_coord(raw) -> int | None:
    """Parse a positive 1-based genomic coordinate from a TSV/pandas cell.

    Accepts integer strings and float-formatted whole numbers (e.g. ``"12345.0"``
    produced when pandas promotes a coordinate column containing a blank row),
    returning ``None`` for missing, non-positive, fractional, or non-finite values.
    """
    text = cells.text(raw)
    if not text:
        return None
    if text.isdigit():
        val = int(text)
        return val if val > 0 else None
    try:
        parsed = float(text)
    except (TypeError, ValueError):
        return None
    if parsed > 0 and parsed.is_integer():
        return int(parsed)
    return None


def pvacseq_genomic_coordinates(path):
    """Map each pVACseq row identity to its ``chrom-start-ref-alt`` string.

    Reads coordinate columns as strings so a blank ``Start`` on one row cannot
    promote the column to float and drop valid rows, and preserves ``"-"``
    indel placeholders for downstream parsing.

    Returns an empty map for flavors that ship no coordinate columns (the
    aggregated flavor encodes the position in its ``ID`` instead).
    """
    from .external_prediction import pvacseq_variant_id
    from .text_io import pandas_compression

    compression = pandas_compression(path)
    try:
        header = pd.read_csv(path, sep="\t", nrows=0, compression=compression)
    except (ValueError, OSError):
        return {}
    if not set(_PVACSEQ_COORDINATE_COLUMNS) <= set(header.columns):
        return {}
    id_columns = [
        column for column in ("Index", "ID")
        if column in header.columns]
    frame = pd.read_csv(
        path,
        sep="\t",
        low_memory=False,
        compression=compression,
        usecols=list(_PVACSEQ_COORDINATE_COLUMNS) + id_columns,
        dtype=str,
        keep_default_na=False,
    )
    coordinates = {}
    for row in frame.to_dict(orient="records"):
        variant_id = pvacseq_variant_id(row)
        if not variant_id:
            continue
        chrom = cells.text(row.get("Chromosome"))
        start = parse_positive_coord(row.get("Start"))
        ref = cells.text(row.get("Reference"))
        alt = cells.text(row.get("Variant"))
        if chrom and start is not None and ref and alt:
            coordinates.setdefault(variant_id, f"{chrom}-{start}-{ref}-{alt}")
    return coordinates


def read_pvacseq_report(path, epitope_config=None, *, score_epitopes=True):
    """
    Import a pVACseq TSV and return a neoepitope report DataFrame ready
    for output.

    Both pVACseq output flavors are accepted:
    ``*all_epitopes.aggregated.tsv`` and ``*all_epitopes.tsv``.

    Parameters
    ----------
    path : str or Path
    epitope_config : EpitopeConfig, optional
        Effective DSL configuration to evaluate before returning candidates.

    Returns
    -------
    pandas.DataFrame
        Columns: Allele, Mutant peptide sequence, Predicted mutant pMHC
        affinity, Wildtype sequence, Predicted wildtype pMHC affinity,
        Gene name, Genomic variant, Tier, Ref Match, level-explicit expression
        evidence, DNA VAF, vaxrank_score
    list of CandidateEpitope
        One ``vaxrank.candidate_epitope.CandidateEpitope`` per unique
        external prediction identity.
    """
    from topiary import load_external_source

    source = load_external_source(path, format="pvacseq")
    result = source.predictions
    if result is None:
        raise ValueError(f"pVACseq file {path} returned no prediction table")
    topiary_df = result.df.copy()
    validate_prediction_frame(topiary_df, str(path))

    # Topiary has already normalized both pVACseq flavors onto one column
    # vocabulary (``variant``, ``gene``, ``transcript``, ``rna_depth`` /
    # ``tumor_rna_depth``, …). Every later stage reads these rows, never the
    # raw TSV — so an identity built here and an identity used for construct
    # ranking are the same object rather than two derivations that have to be
    # kept in agreement.
    rows = topiary_df.to_dict(orient="records")
    coordinates = pvacseq_genomic_coordinates(path)
    records = []
    prediction_ids = []
    for row in rows:
        genomic = coordinates.get(cells.text(row.get("variant")))
        if genomic:
            row[GENOMIC_VARIANT_COLUMN] = genomic
        key = ExternalPredictionKey.from_pvacseq_row(row)
        prediction_ids.append(key.identifier if key is not None else "")
        if key is not None:
            records.append(ExternalRecord(key=key, row=row))
    topiary_df["prediction_id"] = prediction_ids
    for row, prediction_id in zip(rows, prediction_ids):
        row["prediction_id"] = prediction_id

    epitope_rows, n_rows = _topiary_pvacseq_to_epitope_rows(rows)
    # A normalized pVACseq result can carry several evidence kinds for one
    # source row. Keep all of those prediction rows above, but retain one
    # user-facing report row per source identity and allele.
    report_source_rows = {}
    for row in rows:
        allele = cells.text(row.get("allele"))
        if not cells.text(row.get("peptide")) or not allele:
            continue
        key = (cells.text(row.get("prediction_id")), allele)
        # Prefer the affinity row for the legacy affinity columns regardless
        # of the normalized multi-kind row order.
        if (key not in report_source_rows
                or cells.text(row.get("kind")) == "pMHC_affinity"):
            report_source_rows[key] = row
    report_rows = [
        _build_pvacseq_report_row(row)
        for row in report_source_rows.values()
    ]

    report_df = pd.DataFrame(report_rows) if report_rows else pd.DataFrame()
    report_df.attrs["topiary_df"] = topiary_df
    epitopes = candidate_epitopes_from_rows(epitope_rows)
    from .epitope_dsl import attach_per_allele_scores
    if score_epitopes:
        epitopes = attach_per_allele_scores(
            epitopes, epitope_config, topiary_df=topiary_df)
    report_df = annotate_credited_alleles(report_df, epitopes)
    logger.info(
        "Loaded %d epitope(s) (%d row(s), %s flavor) from pVACseq file %s",
        len(epitopes), n_rows, result.extra.get("pvacseq_format"), path)
    return ExternalReport(
        source_format="pvacseq",
        path=str(path),
        report_df=report_df,
        epitopes=tuple(epitopes),
        records=tuple(records),
        rows=tuple(rows),
        external_source=source,
        fragments=tuple(source.fragments),
    )


# ── LENS import ──────────────────────────────────────────────────────────────
#
# ``topiary.load_external_source(path, format="lens")`` handles all LENS
# versions, normalizes predictions directly to long form (matching pVACseq),
# and extracts aligned ``ProteinFragment`` records alongside carried scores.

# Two printings of one processing score are "the same value" below this.
# Wide enough to absorb a file that writes 0.8 on one row and 0.8000 on the
# next, tight enough that a genuinely different score still gets reported.
PROCESSING_SCORE_TOLERANCE = 1e-9

_LONG_FORM_MEASUREMENT_COLUMNS = frozenset({
    "kind",
    "prediction_method_name",
    "predictor_version",
    "value",
    "score",
    "percentile_rank",
    "affinity",
    "wt_value",
    "wt_score",
    "wt_percentile_rank",
    "wt_affinity",
    "wt_prediction_method_name",
    "wt_predictor_version",
})


def _pick_canonical_affinity_tool(affinity_tools):
    """Pick the canonical pMHC_affinity predictor name for headline display columns.

    Uses topiary's ``CANONICAL_METHOD_PREFERENCE`` so the report's headline
    affinity names the same model the DSL resolves an unqualified reference
    to.
    """
    if not affinity_tools:
        return None
    from topiary.ranking import CANONICAL_METHOD_PREFERENCE

    def rank(tool):
        try:
            return (CANONICAL_METHOD_PREFERENCE.index(tool), tool)
        except ValueError:
            return (len(CANONICAL_METHOD_PREFERENCE), tool)

    return sorted(set(affinity_tools), key=rank)[0]


def normalize_mhc_allele(allele):
    """Cross-species MHC allele normalization via mhcgnomes (e.g. 'HLA-A01:01'
    -> 'HLA-A*01:01', 'H2-Kb' -> 'H2-K*b', 'DLA-88*034:01' -> 'DLA-88*034:01')."""
    if not allele:
        return allele
    return parse_prediction_allele(allele)


def normalize_hla_allele(allele):
    """Backward-compatible alias for :func:`normalize_mhc_allele`."""
    return normalize_mhc_allele(allele)


def lens_epitope_position(peptide, peptide_context):
    """Return the position identity shared by LENS import and ranking.

    The identity is ``(peptide, source context, offset)``. Missing context is
    represented by an empty source and offset zero; a peptide that does not
    occur in a non-empty context has no valid position and returns ``None``.
    """
    peptide = cells.text(peptide)
    peptide_context = cells.text(peptide_context)
    if not peptide:
        return None
    if peptide_context:
        offset = peptide_context.find(peptide)
        if offset < 0:
            return None
    else:
        offset = 0
    return peptide, peptide_context, offset


def read_lens_report(path, epitope_config=None, *, score_epitopes=True):
    """
    Import a LENS report TSV and return a neoepitope report DataFrame
    plus a list of ``vaxrank.candidate_epitope.CandidateEpitope`` objects.

    LENS column schemas vary across versions (v1.4, v1.5, v1.9+); we sniff
    which predictors a given file actually emits rather than requiring a
    fixed schema. Internally we build one flat per-(peptide, allele,
    detected predictor, prediction kind) record per row, then group them
    into ``CandidateEpitope`` objects keyed by complete variant, gene,
    transcript, and peptide-position provenance so Topiary
    DSL expressions can combine multi-predictor predictions via
    ``affinity['mhcflurry']`` / ``affinity['netmhcpan']`` or use an
    unqualified ``affinity`` fallback via the epitope config's
    ``default_methods`` setting.

    Parameters
    ----------
    path : str or Path
    epitope_config : EpitopeConfig, optional
        Effective DSL configuration to evaluate before returning candidates.
        Supplying it here ensures vaccine ranking and template reports consume
        the same scores as the neoepitope CSV/XLSX report.

    Returns
    -------
    pandas.DataFrame
        Report-ready DataFrame (one row per peptide × allele).
    list of CandidateEpitope
        One ``CandidateEpitope`` per external prediction identity, each
        carrying its per-(allele, predictor, kind)
        ``mhctools.Prediction`` records inside ``epitope``. MHCflurry
        inputs may carry distinct ``pMHC_affinity``, ``pMHC_presentation``,
        and allele-independent ``antigen_processing`` leaves.
    """
    from topiary import load_external_source
    from topiary.ranking import kind_short_name

    # Topiary owns LENS parsing and normalization: load_external_source
    # detects the LENS version, melts all predictor columns onto long form
    # (matching pVACseq), and extracts aligned ProteinFragment records.
    source = load_external_source(path, format="lens")
    result = source.predictions
    if result is None:
        raise ValueError(f"LENS file {path} returned no prediction table")
    df = result.df

    required = {"peptide", "allele"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(
            f"LENS file {path} missing required columns: {missing}")

    has_models = bool(getattr(result.metadata, "models", None)) or bool(
        (result.extra or {}).get("topiary_model_keys")
    )
    has_kind_rows = (
        not df.empty
        and "kind" in df.columns
        and "prediction_method_name" in df.columns
        and bool((df["kind"].notna() & df["prediction_method_name"].notna()).any())
    )
    if not has_models and not has_kind_rows:
        raise ValueError(
            f"LENS file {path} has no recognized predictor columns. "
            f"topiary normalizes LENS binding columns to long-form "
            f"(kind, prediction_method_name) rows; none were present after reading.")

    long_rows = df.to_dict(orient="records")
    detected_pairs: list[tuple[str, str]] = []
    seen_pairs: set[tuple[str, str]] = set()
    affinity_tools: list[str] = []
    chosen_tools_set: set[str] = set()
    for row in long_rows:
        tool = cells.text(row.get("prediction_method_name"))
        kind = cells.text(row.get("kind"))
        if not tool or not kind:
            continue
        chosen_tools_set.add(tool)
        if kind == "pMHC_affinity":
            affinity_tools.append(tool)
        pair = (tool, kind)
        if pair not in seen_pairs:
            seen_pairs.add(pair)
            detected_pairs.append(pair)
    chosen_tools = sorted(chosen_tools_set)
    display_tool = _pick_canonical_affinity_tool(affinity_tools)

    logger.info(
        "LENS file %s (version %s): detected %s",
        path, (result.extra or {}).get("lens_version", "unknown"),
        sorted(detected_pairs))

    model_key_for: dict[tuple[str, str], str] = {}
    for model_key, pair in ((result.extra or {}).get("topiary_model_keys") or {}).items():
        if isinstance(pair, (list, tuple)) and len(pair) == 2:
            model_key_for[(str(pair[0]), str(pair[1]))] = str(model_key)

    # Group melted long-form rows back by source candidate occurrence + raw
    # allele so each original LENS row yields one ExternalRecord and one
    # user-facing report row, while every (tool, version, kind) row emits a
    # Prediction leaf.
    grouped_entries: dict[tuple[str, str, str, str], dict[str, Any]] = {}
    records = []
    rows = []
    epitope_rows = []
    processing_rows_by_position: dict[tuple, dict] = {}
    n_dropped_peptide_context_mismatch = 0
    mismatch_examples: list[tuple[str, str]] = []
    dropped_mismatch_keys: set[tuple[str, str, str]] = set()
    processing_conflicts = []

    for row_number, row in enumerate(long_rows, start=2):
        peptide = cells.text(row.get("peptide"))
        if not peptide:
            continue

        tool = cells.text(row.get("prediction_method_name"))
        kind = cells.text(row.get("kind"))
        version = cells.text(row.get("predictor_version"))
        value = cells.number(row.get("value"))
        score = cells.number(row.get("score"))
        rank = cells.number(row.get("percentile_rank"))
        if not tool or not kind or (value is None and score is None and rank is None):
            continue

        allele_raw = row.get("allele", "")
        validate_prediction_allele(
            kind, allele_raw, f"{path}, LENS row {row_number}", predictor_name=tool)
        allele = normalize_hla_allele(cells.text(allele_raw))

        pep_context = cells.text(row.get("pep_context"))
        position = lens_epitope_position(peptide, pep_context)
        if position is None:
            mismatch_key = (peptide, pep_context, allele)
            if mismatch_key not in dropped_mismatch_keys:
                dropped_mismatch_keys.add(mismatch_key)
                n_dropped_peptide_context_mismatch += 1
                if len(mismatch_examples) < 1:
                    mismatch_examples.append((peptide, pep_context))
            continue
        peptide, pep_context, offset = position
        prediction_key = ExternalPredictionKey.from_lens_row(row)
        if prediction_key is None:
            continue
        prediction_id = prediction_key.identifier

        group_key = (prediction_id, allele, str(peptide), str(offset))
        entry: Optional[dict[str, Any]] = grouped_entries.get(group_key)
        if entry is None:
            meta_row = {
                k: v for k, v in row.items()
                if k not in _LONG_FORM_MEASUREMENT_COLUMNS
            }
            meta_row["prediction_id"] = prediction_id
            records.append(ExternalRecord(key=prediction_key, row=meta_row))
            rows.append(meta_row)
            preds_map: dict[tuple[str, str], dict[str, Any]] = {}
            entry = {
                "meta_row": meta_row,
                "allele": allele,
                "peptide": str(peptide),
                "prediction_id": prediction_id,
                "source_sequence_name": pep_context or str(peptide),
                "peptide_offset": offset,
                "preds_by_tool_kind": preds_map,
            }
            grouped_entries[group_key] = entry
        else:
            preds_map = entry["preds_by_tool_kind"]

        preds_map.setdefault(
            (tool, kind),
            {"value": value, "score": score, "rank": rank},
        )
        short_kind = kind_short_name(kind)
        model_key = model_key_for.get((tool, version), tool)
        metric_prefix = f"{model_key}_{short_kind}"
        if value is not None:
            entry["meta_row"][f"{metric_prefix}_value"] = value
        if score is not None:
            entry["meta_row"][f"{metric_prefix}_score"] = score
        if rank is not None:
            entry["meta_row"][f"{metric_prefix}_rank"] = rank

        shared_epitope_fields = {
            'peptide': str(peptide),
            'source': pep_context,
            'prediction_id': prediction_id,
            'offset': offset,
            'source_class': SOURCE_CLASS_MUTATION,
            # LENS pre-curates rows as neoepitopes and pre-filters
            # against the patient reference proteome — both flags
            # are structurally true for any surviving row.
            'overlaps_mutation': True,
            'occurs_in_reference': False,
            'occurs_in_non_CTA_reference': False,
        }

        if kind == "antigen_processing":
            if score is None:
                continue
            # Processing depends on peptide + flanks, not MHC. LENS
            # repeats it on every allele row, while mhctools emits one
            # allele-less prediction per peptide position; preserve that
            # canonical shape.
            processing_key = (prediction_id, tool, version)
            existing = processing_rows_by_position.get(processing_key)
            if existing is not None:
                kept = existing['mutant'].score
                if abs(kept - score) > PROCESSING_SCORE_TOLERANCE:
                    processing_conflicts.append((peptide, tool, kept, score))
                if allele:
                    existing['patient_alleles'].add(allele)
            else:
                processing_row = {
                    **shared_epitope_fields,
                    'mutant': Prediction(
                        kind=kind, predictor_name=tool,
                        predictor_version=version, allele="",
                        peptide=str(peptide), value=None, score=score,
                        percentile_rank=None,
                    ),
                    'wt': None,
                    'patient_alleles': {allele} if allele else set(),
                }
                processing_rows_by_position[processing_key] = processing_row
                epitope_rows.append(processing_row)
            continue

        # Allele-scoped kinds. ``Prediction.score`` is required, so a
        # signal that only carries a percentile keeps a neutral 0.0
        # rather than discarding the percentile evidence.
        phys_value = physical_prediction_value(kind, value)
        mutant = Prediction(
            kind=kind, predictor_name=tool,
            predictor_version=version, allele=allele,
            peptide=str(peptide), value=phys_value,
            score=score if score is not None else 0.0,
            percentile_rank=rank,
        )

        # Agretopicity is MT/WT on this tool's own value scale, so it
        # recovers a WT comparator only for that tool's affinity — LENS
        # emits no WT column of its own.
        wt = None
        agretopicity = cells.number(row.get(f"{tool}_agretopicity"))
        if (kind == "pMHC_affinity" and phys_value is not None
                and agretopicity is not None and agretopicity > 0):
            wt = Prediction(
                kind=kind, predictor_name=tool,
                predictor_version=version, allele=allele,
                peptide="", value=phys_value / agretopicity, score=0.0,
                percentile_rank=None,
            )

        epitope_rows.append({
            **shared_epitope_fields, 'mutant': mutant, 'wt': wt})

    report_rows = [
        _build_lens_report_row(
            row=entry["meta_row"],
            allele=entry["allele"],
            peptide=entry["peptide"],
            prediction_id=entry["prediction_id"],
            source_sequence_name=entry["source_sequence_name"],
            peptide_offset=entry["peptide_offset"],
            preds_by_tool_kind=entry["preds_by_tool_kind"],
            display_tool=display_tool,
            chosen_tools=chosen_tools,
            detected_pairs=detected_pairs,
        )
        for entry in grouped_entries.values()
    ]

    if processing_conflicts:
        ex_peptide, ex_tool, ex_kept, ex_other = processing_conflicts[0]
        logger.warning(
            "%d peptide/predictor pair(s) reported different %s processing "
            "scores across their allele rows. That score depends on peptide "
            "and flanks, not on MHC, so the repeats should agree; most often "
            "the file printed one value at two precisions. Kept the "
            "first-seen value. Example: peptide %s, %s scored %r on one row "
            "and %r on another.",
            len(processing_conflicts), ex_tool, ex_peptide, ex_tool,
            ex_kept, ex_other)

    if n_dropped_peptide_context_mismatch:
        ex_peptide, ex_context = mismatch_examples[0]
        logger.warning(
            "Dropped %d LENS row(s) whose peptide isn't a substring of "
            "its (non-empty) pep_context — peptide and pep_context were "
            "built from different isoforms / annotation snapshots "
            "upstream. These are excluded from the report and "
            "constructs. Example: peptide=%r not in pep_context=%r.",
            n_dropped_peptide_context_mismatch, ex_peptide, ex_context)

    report_df = pd.DataFrame(report_rows) if report_rows else pd.DataFrame()
    epitopes = candidate_epitopes_from_rows(epitope_rows)
    # See read_pvacseq_report for the parallel rationale: the 3.1 refactor moved
    # per-(peptide, allele) scoring to the DSL and stored the result on
    # CandidateEpitope.per_allele_scores. Loaders must populate it or
    # downstream ranking sees zero-scored epitopes and drops everything.
    from .epitope_dsl import attach_per_allele_scores, epitopes_to_topiary_df
    # Build the evaluation frame here rather than letting the scorer rebuild
    # it, so the source file's own columns can be carried onto it before
    # anything reads it. Stored on report_df.attrs the way pVACseq already
    # does, so the validator, the scorer and the report writer all see one
    # frame.
    scoring_df = attach_source_annotations(
        epitopes_to_topiary_df(epitopes), records)
    report_df.attrs["topiary_df"] = scoring_df
    if score_epitopes:
        epitopes = attach_per_allele_scores(
            epitopes, epitope_config, topiary_df=scoring_df,
            reported_pairs={e.prediction_group_key: e.patient_alleles for e in epitopes})
    report_df = annotate_credited_alleles(report_df, epitopes)
    logger.info(
        "Loaded %d epitope(s) (%d row(s) × %d predictor(s)) from %s",
        len(epitopes), len(report_df), len(detected_pairs), path)
    from .mhc_expression import extract_lens_mhc_allele_status

    lens_mhc_status = extract_lens_mhc_allele_status(rows, source_path=str(path))
    return ExternalReport(
        source_format="lens",
        path=str(path),
        report_df=report_df,
        epitopes=tuple(epitopes),
        records=tuple(records),
        rows=tuple(rows),
        mhc_allele_status=lens_mhc_status,
        external_source=source,
        fragments=tuple(source.fragments),
    )


def _build_lens_report_row(row, allele, peptide, prediction_id,
                           source_sequence_name, peptide_offset,
                           preds_by_tool_kind, display_tool, chosen_tools,
                           detected_pairs):
    """Assemble one row of the LENS neoepitope report DataFrame.

    ``display_tool`` (if not None) drives the legacy Affinity / %ile
    columns; every detected ``(tool, kind)`` pair's raw value is also exposed
    as '<tool> value (nM/hours)' so downstream DSL / scripts can see all signals.
    """
    antigen_source = cells.text(row.get("antigen_source"))
    gene = cells.text(row.get("gene"))
    variant_pos = cells.text(row.get("variant"))
    if not variant_pos:
        variant_pos = cells.text(row.get("mut_aa_pos"))
    if not variant_pos:
        variant_pos = cells.text(row.get("origin_descriptor"))

    display_metrics = (
        preds_by_tool_kind.get((display_tool, "pMHC_affinity"))
        if display_tool else None
    )
    display_value = display_metrics["value"] if display_metrics else None
    display_percentile = display_metrics["rank"] if display_metrics else None
    display_agretopicity = (
        cells.number(row.get(f"{display_tool}_agretopicity"))
        if display_tool else None
    )

    # Shared core columns (WT affinity isn't predicted on the import
    # path → None → blank); then LENS-specific extras.
    out = neoepitope_core_row(
        allele=allele, mutant_peptide=str(peptide),
        mutant_affinity=display_value, wt_peptide='', wt_affinity=None,
        gene_name=gene, variant=variant_pos)
    out.update({
        'Prediction identity': prediction_id,
        'Antigen source': antigen_source,
        'Predictors used': ','.join(chosen_tools),
        '%ile rank': display_percentile,
        'Agretopicity': display_agretopicity,
        'Source sequence name': source_sequence_name,
        'Peptide offset': peptide_offset,
    })
    out.update(_expression_report_fields(row))
    # Every detected predictor gets a raw-value column so users can see
    # per-tool signals side-by-side in the report, even if not chosen
    # for DSL scoring.
    unit_by_kind = {"pMHC_affinity": "nM", "pMHC_stability": "hours"}
    for tool, kind in sorted(detected_pairs):
        metrics = preds_by_tool_kind.get((tool, kind), {})
        unit = unit_by_kind.get(kind, "")
        if kind in ("pMHC_affinity", "pMHC_stability") or metrics.get("value") is not None:
            label = f"{tool} value ({unit})" if unit else f"{tool} value"
            out[label] = metrics.get("value")
        if kind == "pMHC_affinity" and metrics.get("rank") is not None:
            out[f"{tool} affinity percentile rank"] = metrics.get("rank")
        if kind == "pMHC_presentation":
            if metrics.get("score") is not None:
                out[f"{tool} presentation score"] = metrics.get("score")
            if metrics.get("rank") is not None:
                out[f"{tool} presentation percentile rank"] = metrics.get("rank")
        if kind == "antigen_processing" and metrics.get("score") is not None:
            out[f"{tool} processing score"] = metrics.get("score")
    return out


# ── Shared report writer ─────────────────────────────────────────────────────

ALLELE_CREDIT_COLUMN = "Peptide-level evidence credited"


def attach_source_annotations(df, records):
    """Carry a source file's own columns onto the DSL frame.

    vaxrank builds its evaluation frame from ``CandidateEpitope`` objects,
    which know about predictions and nothing else — so every annotation the
    reader had in hand was dropped before any expression could name it, and
    ``gene_tpm > 1`` failed against a file that carries ``gene_tpm``
    (openvax/vaxrank#353).

    Joined on ``prediction_id``, which is the identity the frame already
    groups on, so a column lands on exactly the rows it described.

    Columns already on the frame are skipped rather than overwritten. A
    prediction column and an annotation column can share a name, and
    letting the source win would replace a value the DSL depends on with a
    lookalike — the collision openvax/topiary#217 was about, arriving from
    the other side.
    """
    if df is None or len(df) == 0 or not records:
        return df
    existing = set(df.columns)
    by_id = {}
    for record in records:
        prediction_id = cells.text(record.row.get("prediction_id"))
        if prediction_id and prediction_id not in by_id:
            by_id[prediction_id] = record.row
    if not by_id:
        return df

    names = []
    for row in by_id.values():
        for name in row:
            if name not in existing and name not in names:
                names.append(name)
    if not names:
        return df

    from .epitope_dsl import PREDICTION_ID_COLUMN

    # One concat rather than a column at a time: a LENS file can carry
    # dozens of annotation columns, and inserting them individually
    # fragments the frame badly enough that pandas warns about it.
    ids = list(df[PREDICTION_ID_COLUMN])
    added = pd.DataFrame(
        {name: [by_id.get(i, {}).get(name) for i in ids] for name in names},
        index=df.index)
    return pd.concat([df, added], axis=1)


def annotate_credited_alleles(report_df, epitopes):
    """Add a column saying whether this row's allele was credited, and why.

    The report already prints a peptide's allele-free evidence — the
    processing score — on *every* allele row, because that is what an
    allele-free value is. Which of those alleles vaxrank actually credits is
    a decision (``allele_free_evidence``), and until it appears next to the
    number the reader cannot tell a credited allele from one that is merely
    being shown the same value.

    Blank where there is no allele-free evidence to attribute, which is the
    common case and not worth a column of "n/a".
    """
    if report_df is None or len(report_df) == 0:
        return report_df
    by_position = {
        e.prediction_group_key: {a.allele: a for a in e.allele_attributions}
        for e in epitopes or ()
        if e.allele_attributions}
    if not by_position:
        return report_df

    n_rows = len(report_df)
    pred_ids = (
        report_df["Prediction identity"].tolist()
        if "Prediction identity" in report_df.columns
        else [None] * n_rows
    )
    peptides = (
        report_df["Mutant peptide sequence"].tolist()
        if "Mutant peptide sequence" in report_df.columns
        else [None] * n_rows
    )
    offsets = (
        report_df["Peptide offset"].tolist()
        if "Peptide offset" in report_df.columns
        else [None] * n_rows
    )
    alleles = (
        report_df["Allele"].tolist()
        if "Allele" in report_df.columns
        else [None] * n_rows
    )
    credits = []
    for pred_id, peptide, offset, allele in zip(pred_ids, peptides, offsets, alleles):
        attributed = by_position.get((
            cells.text(pred_id),
            cells.text(peptide),
            int(cells.number(offset) or 0),
        ))
        if not attributed:
            credits.append("")
            continue
        entry = attributed.get(cells.text(allele))
        if entry is None:
            # Attributed, but not to this allele. Saying so is the point:
            # the processing score printed on this row is not credited here.
            credits.append("no")
        else:
            credits.append(entry.reason())

    report_df = report_df.copy()
    report_df[ALLELE_CREDIT_COLUMN] = credits
    return report_df


def ensure_parent_dir(path):
    """Create the parent directory of an output file if it's missing.

    pandas' ``to_csv`` / ``to_excel`` and plain ``open(path, 'w')``
    refuse to write into a non-existent directory; mirror the vaccine
    writers, which already ``os.makedirs`` their target dir, so
    ``--output-csv foo/bar.csv`` (and every path auto-populated inside
    a not-yet-created ``--output-dir``) works without the user
    pre-creating the directory.

    Missing intermediate components are created too, so a mistyped path
    lands in a new tree rather than failing. That's the same trade the
    construct writers already make, and it's why creation is logged: a
    typo is then visible in the run log and the run summary instead of
    being silent.
    """
    parent = os.path.dirname(path)
    if parent and not os.path.isdir(parent):
        os.makedirs(parent, exist_ok=True)
        logger.info("Created output directory %s", parent)


def _parse_nm_cell(value):
    """Parse a formatted ``'123.45 nM'`` affinity string or numeric value into a float."""
    if value is None or value == '':
        return None
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return None if pd.isna(value) else float(value)
    text = str(value).strip()
    if not text:
        return None
    if text.endswith(' nM'):
        text = text[:-3].strip()
    return cells.number(text)


def _neoepitope_column_number_format(column_name):
    """Return an explicit openpyxl number format for numeric neoepitope columns (#459)."""
    name = str(column_name or '')
    if 'pMHC affinity' in name or name.endswith('value (nM)'):
        return '0.00" nM"'
    if name in ('Score', 'vaxrank_score') or name.endswith(' score'):
        return '0.0000'
    if name == 'RNA VAF':
        return '0.000'
    if name == 'Variant allele RNA read count' or name.endswith(' rank'):
        return '0'
    if '%ile' in name or 'percentile' in name.lower():
        return '0.00'
    return None


def _csv_cell_to_string(value):
    if value is None:
        return None
    if isinstance(value, (dict, list, tuple, set)):
        return str(value)
    if isinstance(value, float):
        return None if math.isnan(value) else str(value)
    try:
        if bool(pd.isna(value)):
            return None
    except (TypeError, ValueError):
        pass
    return str(value)


def dataframe_to_arrow_csv_table(frame):
    """Convert ``frame`` to a PyArrow Table formatted for C++ CSV/TSV export.

    Formats boolean columns as ``"True"`` / ``"False"`` to match Pandas CSV
    spelling for both Pandas and :mod:`csv` readers, and stringifies nested
    (dict/list/struct) or mixed-type ``object`` columns that Arrow's CSV writer
    cannot emit directly.
    """
    import numpy as np
    import pyarrow as pa

    arrays = []
    names = [str(col) for col in frame.columns]
    for col in frame.columns:
        series = frame[col]
        if pd.api.types.is_bool_dtype(series.dtype):
            if series.isna().any():
                vals = [
                    None if pd.isna(v) else ("True" if bool(v) else "False")
                    for v in series.tolist()
                ]
                arrays.append(pa.array(vals, type=pa.string()))
            else:
                arrays.append(
                    pa.array(
                        np.where(series.to_numpy(dtype=bool), "True", "False"),
                        type=pa.string(),
                    )
                )
        else:
            try:
                arr = pa.Array.from_pandas(series)
                if pa.types.is_null(arr.type):
                    arr = pa.nulls(len(series), type=pa.string())
                elif pa.types.is_nested(arr.type):
                    arr = pa.array(
                        [_csv_cell_to_string(v) for v in series.tolist()],
                        type=pa.string(),
                    )
                arrays.append(arr)
            except (pa.ArrowTypeError, pa.ArrowInvalid):
                arrays.append(
                    pa.array(
                        [_csv_cell_to_string(v) for v in series.tolist()],
                        type=pa.string(),
                    )
                )
    return pa.Table.from_arrays(arrays, names=names)


def write_neoepitope_table(frame, path):
    """Write a prediction table, including its empty schema, by file extension."""
    ensure_parent_dir(path)
    lower_path = str(path).lower()
    if lower_path.endswith(('.csv', '.csv.gz', '.tsv', '.tsv.gz')):
        import pyarrow as pa
        import pyarrow.csv as pa_csv

        sep = "\t" if is_tsv_path(path) else ","
        table = dataframe_to_arrow_csv_table(frame)
        needs_quoted_header = any(
            sep in name or '"' in name or "\n" in name or "\r" in name
            for name in table.column_names
        )
        write_options = pa_csv.WriteOptions(
            delimiter=sep,
            quoting_style="needed",
            quoting_header="needed" if needs_quoted_header else "none",
            batch_size=16384,
        )
        if lower_path.endswith(".gz"):
            with pa.CompressedOutputStream(str(path), "gzip") as stream:
                pa_csv.write_csv(table, stream, write_options=write_options)
        else:
            with pa.OSFile(str(path), "wb") as stream:
                pa_csv.write_csv(table, stream, write_options=write_options)
    else:
        excel_frame = frame.copy()
        for col in excel_frame.columns:
            if 'pMHC affinity' in str(col):
                excel_frame[col] = excel_frame[col].map(_parse_nm_cell)
        with pd.ExcelWriter(path, engine='openpyxl') as writer:
            excel_frame.to_excel(writer, sheet_name='Neoepitopes', index=False)
            worksheet = writer.sheets['Neoepitopes']
            worksheet.freeze_panes = 'A2'
            worksheet.auto_filter.ref = worksheet.dimensions
            for col_idx, cell in enumerate(worksheet[1], 1):
                worksheet.column_dimensions[cell.column_letter].width = 24
                number_format = _neoepitope_column_number_format(cell.value)
                if number_format:
                    for row_idx in range(2, worksheet.max_row + 1):
                        data_cell = worksheet.cell(row=row_idx, column=col_idx)
                        if (isinstance(data_cell.value, (int, float))
                                and not isinstance(data_cell.value, bool)):
                            data_cell.number_format = number_format
    logger.info('Wrote neoepitope table to %s (%d rows)', path, len(frame))


def write_neoepitope_report(report_df, epitopes, excel_report_path=None,
                            csv_report_path=None, epitope_config=None,
                            topiary_df=None, max_rank=None):
    """
    Score epitopes and write a neoepitope report from imported data.

    Scoring runs through the Topiary DSL (``filter_expr`` / ``score_expr``
    on the :class:`EpitopeConfig`), so external inputs (LENS, pVACseq)
    pick up the same formulas as the main VCF/BAM pipeline. When both
    expressions are unset the default node exactly reproduces the legacy
    per-prediction logistic score byte-for-byte.

    When multiple Predictions share a (peptide, allele) — as emitted by
    LENS files exposing both MHCflurry and netMHCpan — the DSL receives
    all of them and collapses to one score per group; that single score
    lands on the corresponding row of ``report_df``.

    Parameters
    ----------
    report_df : pandas.DataFrame
        Report-ready DataFrame from an external report reader
        (one row per (peptide, allele) pair).
    epitopes : list of CandidateEpitope
        Output of ``read_lens_report`` / ``read_pvacseq_report`` — one per
        complete external prediction identity.
    excel_report_path : str, optional
    csv_report_path : str, optional
    epitope_config : EpitopeConfig, optional
    max_rank : int, optional
        Limit the report to the first N ranked rows and return their occurrence keys.
    topiary_df : pandas.DataFrame, optional
        Pre-built topiary long-form rows to use for DSL validation and
        scoring. ``read_pvacseq_report`` stores this on ``report_df.attrs`` so
        pVACseq annotation columns remain available to custom DSL
        expressions.
    """
    paths = [path for path in (csv_report_path, excel_report_path) if path]
    if max_rank is not None and max_rank < 1:
        raise ValueError("max_rank must be positive")
    if not paths and max_rank is None:
        return
    if report_df.empty:
        columns = list(report_df.columns) or list(neoepitope_core_row('', '', None, '', None, '', ''))
        frame = pd.DataFrame(columns=list(dict.fromkeys([
            'rank', *columns, 'vaxrank_score', 'vaxrank_filter_passed',
            'vaxrank_rank_eligible', 'vaxrank_exclusion_reason'])))
        for path in paths:
            write_neoepitope_table(frame, path)
        return set() if max_rank is not None else None
    from .epitope_config import EpitopeConfig
    from .epitope_dsl import (
        epitopes_to_topiary_df,
        score_predictions,
        validate_dsl_against_predictions,
    )

    if epitope_config is None:
        epitope_config = EpitopeConfig()

    report_attrs = report_df.attrs
    report_df = pd.DataFrame(report_df)
    peptide_col = 'Mutant peptide sequence'
    allele_col = 'Allele'

    # Duplicate peptide/allele pairs are expected across variants and
    # transcripts; the identity join keeps their scores distinct.
    if len(report_df) > 0 and logger.isEnabledFor(logging.DEBUG):
        dup_count = int(report_df.duplicated(
            subset=[peptide_col, allele_col]).sum())
        if dup_count:
            logger.debug(
                "report_df has %d duplicate (peptide, allele) row(s) "
                "from multi-source input; explicit prediction identities "
                "keep their scores source-specific.", dup_count)

    # Build the topiary DataFrame once and share it between validator and
    # scorer. pVACseq import keeps the loader-produced frame in
    # ``report_df.attrs`` so passthrough columns such as
    # ``pvacseq_mhcflurry_ic50_mt`` remain DSL-addressable; LENS and
    # vaxrank-native callers fall back to rebuilding from CandidateEpitope.
    if topiary_df is None:
        topiary_df = report_attrs.get("topiary_df")
    if topiary_df is None:
        topiary_df = epitopes_to_topiary_df(epitopes)

    # Historical sources retain their own model/version selection. Applying a
    # global canonical method could remove every row from another source whose
    # table never ran that method. Fresh rescoring uses one combined frame.
    source_frames = report_attrs.get("input_score_frames")
    if source_frames is None:
        source_frames = [topiary_df]
    scores = []
    for source_frame in source_frames:
        validate_dsl_against_predictions(
            epitope_config, epitopes, topiary_df=source_frame)
        source_scores = score_predictions(
            epitopes, epitope_config, topiary_df=source_frame)
        # Evaluation objects contain frames; pandas must not compare/deep-copy
        # those audits while concatenating scores or materializing report rows.
        source_scores.attrs = {}
        scores.append(source_scores)
    score_series = pd.concat(scores) if scores else pd.Series(dtype=float)

    # score_series is indexed by the stable prediction identity, peptide,
    # offset, and allele. If an exact row is absent, the DSL filtered it out.
    # There is no (peptide, allele) fallback: it broadcast one source's score
    # onto every row sharing a sequence, which is the merge the identity
    # exists to prevent. A frame without the identity columns is refused
    # below rather than silently broadcast.
    scores_by_key = {}
    for idx_tuple, score in score_series.items():
        assert isinstance(idx_tuple, tuple)
        prediction_id, peptide, offset, allele = idx_tuple
        scores_by_key[(prediction_id, peptide, int(offset), allele)] = score

    report_df = pd.DataFrame(report_df).copy()
    identity_col = 'Prediction identity'
    offset_col = 'Peptide offset'
    missing = [
        column for column in (identity_col, offset_col)
        if column not in report_df.columns]
    if missing:
        raise ValueError(
            "Neoepitope report frame is missing %s. Scores join on the exact "
            "prediction identity; a (peptide, allele) fallback would "
            "broadcast one source's score onto another source that happens "
            "to share a sequence." % " and ".join(missing))
    scores = []
    filter_passed = []
    rank_eligible = []
    exclusion_reasons = []
    has_policy_or_ms = (
        epitope_config.selection_policy is not None
        or epitope_config.ms_evidence is not None
    )
    min_score = epitope_config.min_epitope_score
    fail_reason = "selection_policy" if epitope_config.selection_policy is not None else "dsl_filter"
    id_col_vals = report_df[identity_col].tolist()
    pep_col_vals = report_df[peptide_col].tolist()
    off_col_vals = report_df[offset_col].tolist()
    allele_col_vals = report_df[allele_col].tolist()
    for pid, pep, raw_off, allele in zip(
        id_col_vals, pep_col_vals, off_col_vals, allele_col_vals
    ):
        if type(raw_off) is int:
            score_key = (pid, pep, raw_off, allele)
        else:
            offset = cells.number(raw_off)
            score_key = (pid, pep, int(offset), allele) if offset is not None else None
        score = scores_by_key.get(score_key) if score_key is not None else None
        passed = score_key in scores_by_key if score_key is not None else False
        eligible = (
            passed
            and score is not None
            and (has_policy_or_ms or float(score) >= min_score)
        )
        scores.append(float(score) if passed and score is not None else None)
        filter_passed.append(passed)
        rank_eligible.append(eligible)
        exclusion_reasons.append(
            "" if eligible else (fail_reason if not passed else "min_epitope_score")
        )
    report_df.insert(2, 'vaxrank_score', scores)
    report_df.insert(3, 'vaxrank_filter_passed', filter_passed)
    report_df.insert(4, 'vaxrank_rank_eligible', rank_eligible)
    report_df.insert(5, 'vaxrank_exclusion_reason', exclusion_reasons)

    report_df = report_df.sort_values(
        'vaxrank_score', ascending=False, na_position='last', kind='stable')
    # Rank full-precision policy scores before rounding their display values.
    report_df['vaxrank_score'] = report_df['vaxrank_score'].astype(float).round(6)
    report_df.insert(0, 'rank', range(1, len(report_df) + 1))
    if 'Input source' in report_df.columns:
        report_df.insert(1, 'source_rank',
                         report_df.groupby('Input source', sort=False).cumcount() + 1)

    if max_rank is not None:
        report_df = report_df.head(max_rank)
    for path in paths:
        write_neoepitope_table(report_df, path)
    if max_rank is not None:
        return set(report_df[[identity_col, peptide_col, offset_col]].itertuples(index=False, name=None))
