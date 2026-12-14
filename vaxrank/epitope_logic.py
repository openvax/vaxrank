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


import traceback
import logging
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from typing import Any, Optional

from mhctools.pred import Prediction
import pandas as pd
from pyensembl import Genome
from topiary import TopiaryPredictor
from topiary.ranking import EvalContext, apply_filter

from .epitope_config import EpitopeConfig
from .allele_evidence import apply_attribution, attribute_frame
from .epitope_dsl import (
    build_filter_node, build_score_node, prediction_group_columns,
)
from .mutant_protein_fragment import MutantProteinFragment
from .prediction_input import (
    finite_prediction_value, physical_prediction_value,
)
from .candidate_epitope import (
    CandidateEpitope,
    candidate_epitopes_from_rows,
)
from .reference_proteome import ReferenceProteome, self_reference_matches
from .vaccine_antigen import (
    VaccineAntigen,
)

logger = logging.getLogger(__name__)

# Whole-construct pharmacokinetic / cell-penetration kinds must be scored on
# complete final constructs (e.g. ``vaxrank audit`` / ``predict_from_named_peptides``),
# never as sliding MHC epitope windows.
WHOLE_CONSTRUCT_PREDICTION_KINDS = frozenset({
    "peptide_half_life",
    "serum_half_life",
    "plasma_half_life",
    "blood_half_life",
    "systemic_elimination_half_life",
    "systemic_clearance",
    "distribution_volume",
    "systemic_exposure",
    "cpp_classification",
    "cellular_uptake",
    "tissue_concentration",
})

_DEFAULT_EPITOPE_WINDOW_LENGTHS = (8, 9, 10, 11)
_OCCURRENCE_COLUMNS = (
    "source_sequence_name",
    "peptide",
    "peptide_offset",
    "peptide_length",
    "n_flank",
    "c_flank",
)


class IncompatibleCandidateModelError(ValueError):
    """Raised when a configured candidate predictor cannot be applied to this run."""


def _model_supported_kinds(model) -> set[str]:
    if callable(getattr(model, "kind_support", None)):
        try:
            return {str(k) for k in model.kind_support()}
        except Exception:
            pass
    supported = getattr(model, "supported_kinds", None)
    if supported:
        return {str(k) for k in supported}
    return set()


def _model_length_bounds(model) -> tuple[Optional[int], Optional[int]]:
    min_len = getattr(model, "min_peptide_length", None)
    max_len = getattr(model, "max_peptide_length", None)
    return (
        int(min_len) if isinstance(min_len, int) else None,
        int(max_len) if isinstance(max_len, int) else None,
    )


def _peptide_fits_model(peptide: str, model) -> bool:
    min_len, max_len = _model_length_bounds(model)
    n = len(peptide)
    if min_len is not None and n < min_len:
        return False
    if max_len is not None and n > max_len:
        return False
    return True


def _resolve_host_taxon_id(genome) -> Optional[int]:
    if genome is None:
        return None
    from .input_scope import InputScope, resolve_host_scope

    try:
        return resolve_host_scope(InputScope(), genome).host_taxon_id
    except Exception:
        return None


def validate_candidate_models(
    mhc_predictor,
    *,
    host_taxon_id: Optional[int] = None,
) -> None:
    """Fail early when a candidate predictor is incompatible with epitope scanning or host.

    Rejects whole-construct PK/half-life/CPP models passed to epitope window
    scanning and prevents host-specific foreignness models (e.g. human-only
    WEIRDO ``human-self-complement-v1``) from scoring non-human hosts.
    """
    topiary_predictor = resolve_topiary_predictor(mhc_predictor)
    for model in getattr(topiary_predictor, "models", ()) or ():
        kinds = _model_supported_kinds(model)
        if kinds and kinds <= WHOLE_CONSTRUCT_PREDICTION_KINDS:
            raise IncompatibleCandidateModelError(
                f"{type(model).__name__} predicts whole-construct properties "
                f"({', '.join(sorted(kinds))}), not MHC epitope windows. "
                f"Score complete vaccine constructs with `vaxrank audit` or "
                f"`TopiaryPredictor.predict_from_named_peptides()` instead."
            )
        inner = getattr(model, "_model", None)
        model_host = getattr(inner, "host_taxon_id", None)
        if (
            model_host is not None
            and host_taxon_id is not None
            and int(model_host) != int(host_taxon_id)
        ):
            raise IncompatibleCandidateModelError(
                f"{type(model).__name__} uses reference host taxon {model_host} "
                f"and cannot be applied to host taxon {host_taxon_id}."
            )


def _extract_sliding_occurrences(
    name_to_sequence: Mapping[str, str],
    models: Sequence[Any],
    *,
    allow_x: bool = False,
) -> pd.DataFrame:
    lengths: set[int] = set()
    for model in models:
        default_lengths = getattr(model, "default_peptide_lengths", None)
        if default_lengths:
            lengths.update(int(length) for length in default_lengths)
    if not lengths:
        lengths = set(_DEFAULT_EPITOPE_WINDOW_LENGTHS)
        bounds = [_model_length_bounds(m) for m in models]
        mins = [lo for lo, _ in bounds if lo is not None]
        maxs = [hi for _, hi in bounds if hi is not None]
        if mins or maxs:
            lo = min(mins) if mins else min(lengths)
            hi = max(maxs) if maxs else max(lengths)
            bounded = {length for length in lengths if lo <= length <= hi}
            if bounded:
                lengths = bounded

    rows = []
    for source_name, seq in name_to_sequence.items():
        seq_str = str(seq or "")
        seq_len = len(seq_str)
        for length in sorted(lengths):
            if length < 1 or length > seq_len:
                continue
            for offset in range(seq_len - length + 1):
                pep = seq_str[offset : offset + length]
                if not allow_x and "X" in pep.upper():
                    continue
                n_flank = seq_str[max(0, offset - 15) : offset]
                c_flank = seq_str[offset + length : min(seq_len, offset + length + 15)]
                rows.append({
                    "source_sequence_name": source_name,
                    "peptide": pep,
                    "peptide_offset": offset,
                    "peptide_length": length,
                    "n_flank": n_flank,
                    "c_flank": c_flank,
                })
    if not rows:
        return pd.DataFrame(columns=list(_OCCURRENCE_COLUMNS))
    return pd.DataFrame(rows)


def predict_candidate_sequences(
    topiary_predictor: TopiaryPredictor,
    name_to_sequence: Mapping[str, str],
    *,
    host_taxon_id: Optional[int] = None,
) -> pd.DataFrame:
    """Predict candidate epitopes across both protein-window and whole-peptide models.

    Protein-window predictors (e.g. ``MHCflurry``, ``NetMHCpan``, ``PRIME``,
    ``NetMHCstabpan``) scan ``name_to_sequence`` via
    ``predict_from_named_sequences()``. Whole-peptide epitope models (e.g.
    ``Calis``, ``WEIRDO``, ``BigMHC_IM``, ``BigMHC_EL``, ``CapHLA``,
    ``DeepImmuno``, ``TLimmuno2``, ``DeepTAP``, ``ERAMER`` — see
    ``openvax/topiary#699``) then score the unique candidate peptides within
    each model's supported length bounds and join back onto the exact
    ``(source_sequence_name, peptide, peptide_offset)`` occurrences.
    """
    from topiary import concat_frames, from_predictions

    validate_candidate_models(topiary_predictor, host_taxon_id=host_taxon_id)
    models = tuple(getattr(topiary_predictor, "models", ()) or ())
    if not models:
        return topiary_predictor.predict_from_named_sequences(name_to_sequence)
    protein_models = [
        m
        for m in models
        if callable(getattr(m, "predict_proteins_dataframe", None))
    ]
    peptide_models = [
        m
        for m in models
        if not callable(getattr(m, "predict_proteins_dataframe", None))
    ]
    if not peptide_models:
        return topiary_predictor.predict_from_named_sequences(name_to_sequence)

    frames: list[pd.DataFrame] = []
    if protein_models:
        protein_predictor = TopiaryPredictor(
            models=protein_models,
            protein_x_policy=getattr(topiary_predictor, "protein_x_policy", "skip"),
        )
        protein_df = protein_predictor.predict_from_named_sequences(name_to_sequence)
        if not protein_df.empty:
            frames.append(protein_df)
            occ_cols = [c for c in _OCCURRENCE_COLUMNS if c in protein_df.columns]
            occurrences_df = protein_df[occ_cols].drop_duplicates().reset_index(drop=True)
            for col in ("n_flank", "c_flank"):
                if col not in occurrences_df.columns:
                    occurrences_df[col] = ""
        else:
            occurrences_df = pd.DataFrame(columns=list(_OCCURRENCE_COLUMNS))
    else:
        occurrences_df = _extract_sliding_occurrences(
            name_to_sequence,
            peptide_models,
            allow_x=getattr(topiary_predictor, "protein_x_policy", "skip") != "skip",
        )

    if occurrences_df.empty:
        return frames[0] if frames else from_predictions([])

    unique_peptides = list(dict.fromkeys(occurrences_df["peptide"].astype(str).tolist()))
    for model in peptide_models:
        eligible = [p for p in unique_peptides if _peptide_fits_model(p, model)]
        if not eligible:
            continue
        sub_predictor = TopiaryPredictor(models=[model])
        model_df = sub_predictor.predict_from_named_peptides(
            {pep: pep for pep in eligible}
        )
        if model_df.empty:
            continue
        drop_cols = [c for c in _OCCURRENCE_COLUMNS if c != "peptide" and c in model_df.columns]
        joined = occurrences_df.merge(
            model_df.drop(columns=drop_cols),
            on="peptide",
            how="inner",
        )
        if not joined.empty:
            frames.append(joined)

    if not frames:
        return from_predictions([])
    if len(frames) == 1:
        return frames[0]
    return concat_frames(frames)


def predict_named_peptides_by_length(
    topiary_predictor: TopiaryPredictor,
    named_peptides: Mapping[str, str],
) -> pd.DataFrame:
    """Predict named peptides while honoring each model's peptide-length bounds."""
    from topiary import concat_frames, from_predictions

    if not named_peptides:
        return from_predictions([])
    models = tuple(getattr(topiary_predictor, "models", ()) or ())
    if not models:
        return topiary_predictor.predict_from_named_peptides(dict(named_peptides))
    all_fit = all(
        _peptide_fits_model(str(pep), model)
        for model in models
        for pep in named_peptides.values()
    )
    if all_fit:
        return topiary_predictor.predict_from_named_peptides(dict(named_peptides))

    frames: list[pd.DataFrame] = []
    for model in models:
        subset = {
            name: pep
            for name, pep in named_peptides.items()
            if _peptide_fits_model(str(pep), model)
        }
        if not subset:
            continue
        sub_df = TopiaryPredictor(models=[model]).predict_from_named_peptides(subset)
        if not sub_df.empty:
            frames.append(sub_df)
    if not frames:
        return from_predictions([])
    if len(frames) == 1:
        return frames[0]
    return concat_frames(frames)


def _measurement_context(row):
    """Return a real mhctools context from a prediction frame, if present."""
    context = row.get("measurement_context")
    if isinstance(context, Mapping) or hasattr(context, "unit"):
        return context
    return None


def _physical_value(row, kind):
    """Recover the units-bearing value represented by a topiary row."""
    context = _measurement_context(row)
    raw_value = row.get("value")
    if kind == "pMHC_affinity":
        affinity = finite_prediction_value(row.get("affinity"))
        if affinity is not None:
            raw_value = affinity
    return physical_prediction_value(kind, raw_value, context)


def _prediction_from_row(row, *, peptide, score, percentile_rank):
    """Rebuild one mhctools prediction without dropping value semantics."""
    kind = row.get("kind") or "pMHC_affinity"
    return Prediction(
        kind=kind,
        predictor_name=row.get("prediction_method_name", "") or "",
        predictor_version=row.get("predictor_version", "") or "",
        allele=row["allele"],
        peptide=peptide,
        value=_physical_value(row, kind),
        score=score,
        percentile_rank=percentile_rank,
        measurement_context=_measurement_context(row),
    )


def slice_epitopes(epitopes, start_offset, end_offset):
    """Return subset of ``CandidateEpitope`` objects whose mutant peptide lies
    fully within ``[start_offset, end_offset)``, with each one's source
    window narrowed to that range and offset rebased.

    Drop-in replacement for the legacy ``slice_epitope_predictions``
    that operated on pre-3.0 flat per-(peptide, allele) records.
    """
    sliced = (e.sliced(start_offset, end_offset) for e in epitopes)
    return [e for e in sliced if e is not None]

@dataclass(frozen=True)
class EpitopePredictionRequest:
    """Single antigen/fragment input for :func:`predict_epitopes_batch`."""

    protein_fragment: Optional[MutantProteinFragment] = None
    antigen: Optional[VaccineAntigen] = None
    genome: Optional[Genome] = None
    patient_background: Any = None
    germline_variants: Any = None


@dataclass(frozen=True)
class ScoredPredictionFrame:
    """Filtered, attributed, and scored mutant predictions awaiting WT assembly."""

    antigen: VaccineAntigen
    source_name: str
    source_class: str
    protein_fragment: Optional[MutantProteinFragment]
    predictions_df: Any
    allele_attributions: Mapping[Any, Any]
    score_series: Any
    reference_proteome: ReferenceProteome
    non_cta_reference_proteome: ReferenceProteome
    antigen_self_matches: Mapping[str, Any]
    min_peptide_length: int
    wt_peptides: dict[str, str]
    valid_wt_peptides: dict[str, str]


def resolve_topiary_predictor(mhc_predictor) -> TopiaryPredictor:
    """Wrap a bare mhctools ``BasePredictor`` in ``TopiaryPredictor`` if needed."""
    if not isinstance(mhc_predictor, TopiaryPredictor):
        return TopiaryPredictor(models=[mhc_predictor])
    return mhc_predictor


def resolve_antigen_and_source_name(
    protein_fragment: Optional[MutantProteinFragment] = None,
    antigen: Optional[VaccineAntigen] = None,
) -> tuple[VaccineAntigen, str]:
    """Validate/adapt ``(protein_fragment, antigen)`` and return ``(antigen, source_name)``."""
    if antigen is None:
        if protein_fragment is None:
            raise ValueError(
                "predict_epitopes requires a VaccineAntigen or mutation fragment"
            )
        antigen = VaccineAntigen.from_mutant_protein_fragment(protein_fragment)
    elif (
        protein_fragment is not None
        and antigen.amino_acids != protein_fragment.amino_acids
    ):
        raise ValueError("Antigen and protein fragment amino-acid sequences differ")

    source_name = (
        antigen.source_identifier
        or antigen.gene_name
        or antigen.gene_id
        or antigen.kind
    )
    return antigen, source_name


def score_prediction_frame(
    predictions_df,
    *,
    topiary_predictor: TopiaryPredictor,
    antigen: VaccineAntigen,
    source_name: str,
    epitope_config: EpitopeConfig,
    protein_fragment: Optional[MutantProteinFragment] = None,
    genome: Optional[Genome] = None,
    policy_evaluations=None,
    annotate=None,
    germline_variants=None,
) -> Optional[ScoredPredictionFrame]:
    """Validate, attribute, filter, score, and collect WT comparators for one source frame."""
    from .antigen_origin import has_variant, source_class as antigen_source_class

    source_class = antigen_source_class(antigen)

    if epitope_config.ms_evidence is not None:
        from .ms_lookup import complete_candidate_frame, MSLookup

        predictions_df = complete_candidate_frame(
            predictions_df,
            {source_name: antigen.amino_acids},
            topiary_predictor,
        )
        if annotate is None:
            annotate = MSLookup(epitope_config.ms_evidence)
    if predictions_df.empty:
        return None

    from .allele_validation import validate_prediction_frame

    validate_prediction_frame(
        predictions_df,
        f"MHC output for {source_name!r}",
        kind_support=getattr(topiary_predictor, "kind_support", None),
    )

    if annotate is not None:
        annotate(predictions_df)

    # ``default_methods`` / ``default_versions`` (per-kind canonical defaults
    # for unqualified DSL refs) are required when multi-predictor or
    # multi-version data is in play — without them, ``affinity.value`` is
    # ambiguous and topiary raises.
    from .epitope_dsl import (
        resolve_default_methods,
        resolve_default_versions,
        validate_default_methods,
    )

    validate_default_methods(epitope_config, predictions_df)
    default_methods = resolve_default_methods(epitope_config, predictions_df) or None
    default_versions = resolve_default_versions(epitope_config, predictions_df) or None

    # Apply the configured filter (default: affinity or percentile-rank cutoff)
    # so that rows dropped by the filter are never scored or WT-predicted.
    # ``kind_support`` is per-(model, kind) MHC context — which kinds are
    # allele-dependent, and for which class. topiary's DSL uses it to guard
    # mhc_dependence, and without it those guards resolve by scanning rows,
    # which is a guess. We are holding the predictor that knows the answer,
    # so forward it rather than making topiary infer it (openvax/topiary#178).
    kind_support = getattr(topiary_predictor, "kind_support", None)

    # Attribute peptide-level evidence to alleles before filtering, so the
    # policy ranks on the evidence the predictor produced rather than on
    # whatever survived a cutoff. This is the same call the external report
    # path makes: the two share a topiary frame, which is why attribution
    # lives at the frame layer rather than on CandidateEpitope, where it
    # applied to LENS runs and silently did nothing here (#349).
    #
    # No genotype is passed. This pipeline predicts every peptide against
    # the patient's full typing, so the alleles the frame already names for
    # a peptide *are* the genotype; deriving it from the rows avoids
    # threading a second, possibly disagreeing, copy through.
    policy = epitope_config.allele_policy
    allele_attributions = attribute_frame(
        predictions_df,
        policy,
        default_methods=default_methods,
        group_columns=prediction_group_columns(predictions_df),
    )
    predictions_df = apply_attribution(
        predictions_df,
        allele_attributions,
        policy,
        group_columns=prediction_group_columns(predictions_df),
    )

    filter_node = (
        build_filter_node(epitope_config)
        if epitope_config.selection_policy is None and epitope_config.ms_evidence is None
        else None
    )
    if filter_node is not None:
        predictions_df = apply_filter(
            predictions_df,
            filter_node,
            group_keys=prediction_group_columns(predictions_df),
            default_methods=default_methods,
            default_versions=default_versions,
            kind_support=kind_support,
        )
        if predictions_df.empty:
            return None

    # Index only peptide lengths that survived prediction and filtering.
    # The legacy constructor default spans 8-15 aa; loading that full range
    # for an ordinary 9-mer MHC-I run can consume more than 10 GB even though
    # no other lengths are queried.
    peptide_lengths = tuple(
        sorted({len(str(peptide)) for peptide in predictions_df["peptide"]})
    )
    min_peptide_length = peptide_lengths[0]
    max_peptide_length = peptide_lengths[-1]
    germline_kwargs = (
        {"germline_variants": germline_variants}
        if germline_variants is not None
        else {}
    )
    reference_proteome = ReferenceProteome(
        genome,
        min_kmer_length=min_peptide_length,
        max_kmer_length=max_peptide_length,
        **germline_kwargs,
    )
    from .input_scope import InputScope, resolve_host_scope

    if resolve_host_scope(InputScope(), genome).host_taxon_id == 9606:
        non_cta_reference_proteome = ReferenceProteome.from_genome(
            genome,
            exclude_cta_genes=True,
            min_kmer_length=min_peptide_length,
            max_kmer_length=max_peptide_length,
            **germline_kwargs,
        )
    else:
        logger.info(
            "Human CTA exclusions do not apply to this host; "
            "retaining the full reference for the non-CTA comparison."
        )
        non_cta_reference_proteome = reference_proteome

    antigen_self_matches = self_reference_matches(
        predictions_df["peptide"],
        antigen,
        genome,
        **germline_kwargs,
    )

    # Evaluate the score expression once; indexed by
    # (source_sequence_name, peptide, peptide_offset, allele) group tuple.
    if epitope_config.ms_evidence is not None:
        from .ms_evidence import score_frame

        score_series = score_frame(
            predictions_df,
            epitope_config,
            group_keys=prediction_group_columns(predictions_df),
            kind_support=kind_support,
            default_methods=resolve_default_methods(epitope_config, predictions_df),
            default_versions=resolve_default_versions(epitope_config, predictions_df),
        )
        if policy_evaluations is not None and "policy_evaluation" in score_series.attrs:
            policy_evaluations.append(score_series.attrs["policy_evaluation"])
    elif epitope_config.selection_policy is not None:
        from .selection_policy import evaluate_frame

        score_series = evaluate_frame(
            predictions_df,
            epitope_config,
            group_keys=prediction_group_columns(predictions_df),
            kind_support=kind_support,
            default_methods=resolve_default_methods(epitope_config, predictions_df),
            default_versions=resolve_default_versions(epitope_config, predictions_df),
        )
        if policy_evaluations is not None:
            policy_evaluations.append(score_series.attrs["policy_evaluation"])
    else:
        score_node = build_score_node(epitope_config)
        score_ctx = EvalContext(
            predictions_df,
            group_keys=prediction_group_columns(predictions_df),
            default_methods=default_methods,
            kind_support=kind_support,
        )
        score_series = score_node.eval(score_ctx).reindex(score_ctx.group_index).fillna(0.0)

    # Compute WT epitopes for peptides that overlap the mutation
    wt_peptides: dict[str, str] = {}
    for _, row in predictions_df.iterrows():
        peptide = row["peptide"]
        peptide_start_offset = row["peptide_offset"]
        peptide_length = row["peptide_length"]
        peptide_end_offset = peptide_start_offset + peptide_length

        overlaps_targetable = antigen.interval_is_targetable(
            peptide_start_offset, peptide_end_offset
        )
        overlaps_mutation = has_variant(antigen) and overlaps_targetable

        if (
            overlaps_mutation
            and epitope_config.comparison_reference == "annotation_reference"
            and protein_fragment is not None
            and peptide not in wt_peptides
        ):
            # Only records a comparator the reference actually supports at
            # these positions. An indel shifts downstream reference
            # coordinates, so slicing at the mutant's own offsets used to
            # yield an unrelated reference peptide and label it wild type.
            # None means no length-matched comparator exists; the mutant
            # peptide then simply carries no WT entry.
            wt_peptide = protein_fragment.wildtype_peptide_at(
                peptide_start_offset, peptide_length
            )
            if wt_peptide is not None:
                wt_peptides[peptide] = wt_peptide

    valid_wt_peptides = {
        mutant_pep: wt_pep
        for mutant_pep, wt_pep in wt_peptides.items()
        if len(wt_pep) >= min_peptide_length
    }
    return ScoredPredictionFrame(
        antigen=antigen,
        source_name=source_name,
        source_class=source_class,
        protein_fragment=protein_fragment,
        predictions_df=predictions_df,
        allele_attributions=allele_attributions,
        score_series=score_series,
        reference_proteome=reference_proteome,
        non_cta_reference_proteome=non_cta_reference_proteome,
        antigen_self_matches=antigen_self_matches,
        min_peptide_length=min_peptide_length,
        wt_peptides=wt_peptides,
        valid_wt_peptides=valid_wt_peptides,
    )


def index_wt_predictions(wt_df) -> dict[tuple[str, str, str, str, str], Any]:
    """Index WT prediction rows by ``(source_sequence_name, allele, kind, method, version)``."""
    grouped: dict[tuple[str, str, str, str, str], Any] = {}
    for _, row in wt_df.iterrows():
        key = (
            row["source_sequence_name"],
            row["allele"],
            row.get("kind") or "pMHC_affinity",
            row.get("prediction_method_name", "") or "",
            row.get("predictor_version", "") or "",
        )
        grouped[key] = row
    return grouped


def predict_wt_comparators(
    topiary_predictor: TopiaryPredictor,
    valid_wt_peptides: Mapping[str, str],
    source_name: str,
) -> dict[tuple[str, str, str, str, str], Any]:
    """Predict WT comparator peptides for one source and return the indexed lookup."""
    if not valid_wt_peptides:
        return {}
    from .allele_validation import validate_prediction_frame

    try:
        wt_df = predict_named_peptides_by_length(topiary_predictor, valid_wt_peptides)
    except Exception:
        logger.error(
            "MHC prediction for WT peptides errored, with traceback: %s",
            traceback.format_exc(),
        )
        return {}
    validate_prediction_frame(
        wt_df,
        f"WT MHC output for {source_name!r}",
        kind_support=getattr(topiary_predictor, "kind_support", None),
    )
    return index_wt_predictions(wt_df)


def assemble_candidate_epitopes(
    scored: ScoredPredictionFrame,
    wt_predictions_grouped: Mapping[tuple[str, str, str, str, str], Any],
    *,
    topiary_predictor: TopiaryPredictor,
    epitope_config: EpitopeConfig,
    patient_background=None,
) -> list[CandidateEpitope]:
    """Build ``CandidateEpitope`` objects from a scored frame and its WT lookup."""
    from .antigen_origin import has_variant

    antigen = scored.antigen
    protein_fragment = scored.protein_fragment
    source_name = scored.source_name
    score_series = scored.score_series

    # Walk topiary frame rows; build per-(allele, predictor) leaf
    # ``Prediction`` records into a flat list of row dicts.
    # ``candidate_epitopes_from_rows`` groups them by
    # (peptide, source, offset) into one CandidateEpitope per
    # peptide position at the end.
    # Identify peptide occurrences that survive min_epitope_score so companion
    # allele-free evidence (e.g. Calis immunogenicity, WEIRDO foreignness,
    # integrated antigen processing) stays attached to surviving CandidateEpitope
    # records even when the active score_expr is allele-scoped (giving allele=''
    # rows a 0.0 group score).
    enforce_min_score = (
        epitope_config.selection_policy is None
        and epitope_config.ms_evidence is None
    )
    surviving_occurrences: set[tuple[Any, Any, Any]] = set()
    if enforce_min_score:
        for _, row in scored.predictions_df.iterrows():
            gkey = (
                row["source_sequence_name"],
                row["peptide"],
                row["peptide_offset"],
                row["allele"],
            )
            if gkey in score_series and float(score_series[gkey]) >= epitope_config.min_epitope_score:
                surviving_occurrences.add(
                    (row["source_sequence_name"], row["peptide"], row["peptide_offset"])
                )

    rows = []
    num_total = 0
    num_occurs_in_reference = 0
    num_low_scoring = 0
    for _, row in scored.predictions_df.iterrows():
        num_total += 1
        peptide = row["peptide"]
        peptide_length = row["peptide_length"]
        peptide_start_offset = row["peptide_offset"]
        peptide_end_offset = peptide_start_offset + peptide_length

        overlaps_targetable = antigen.interval_is_targetable(
            peptide_start_offset, peptide_end_offset
        )
        overlaps_mutation = has_variant(antigen) and overlaps_targetable

        occurs_in_reference = scored.reference_proteome.contains(peptide)
        occurs_in_non_cta_reference = scored.non_cta_reference_proteome.contains(peptide)
        if occurs_in_reference:
            logger.debug("Peptide %s occurs in reference", peptide)
            num_occurs_in_reference += 1

        # reindex + fillna above guarantee every group tuple is in the series.
        group_key = (
            row["source_sequence_name"],
            peptide,
            peptide_start_offset,
            row["allele"],
        )
        if group_key not in score_series:
            num_low_scoring += 1
            continue
        epitope_score = float(score_series[group_key])
        is_allele_free_companion = (
            not row["allele"]
            and (row["source_sequence_name"], peptide, peptide_start_offset)
            in surviving_occurrences
        )
        if (
            enforce_min_score
            and epitope_score < epitope_config.min_epitope_score
            and not is_allele_free_companion
        ):
            num_low_scoring += 1
            continue

        if "ms_scoring" in score_series.attrs:
            epitope_score = score_series.attrs["ms_scoring"][group_key[:-1]][
                group_key[-1]
            ]["baseline"]

        percentile_rank = finite_prediction_value(row.get("percentile_rank"))

        # Resolve WT comparator only when the peptide overlaps the
        # mutation — non-overlapping peptides aren't neoepitopes and
        # don't get a meaningful WT pair.
        wt_pred = None
        if overlaps_mutation:
            wt_key = (
                peptide,
                row["allele"],
                row.get("kind") or "pMHC_affinity",
                row.get("prediction_method_name", "") or "",
                row.get("predictor_version", "") or "",
            )
            wt_row = wt_predictions_grouped.get(wt_key)
            if wt_row is None:
                # Absent, not merely unpredicted: an indel or frameshift
                # leaves some windows with no length-matched reference
                # counterpart at all, so there was never a comparator to
                # predict. Distinct from a comparator that exists but is
                # too short to score.
                wt_peptide = scored.wt_peptides.get(peptide)
                if wt_peptide is None:
                    if protein_fragment is None:
                        logger.info(
                            "No inferred WT comparator for explicit assembled "
                            "mutation antigen peptide %s",
                            peptide,
                        )
                    else:
                        logger.info(
                            "No position-aligned WT comparator for %s: the variant "
                            "shifts reference coordinates across this window",
                            peptide,
                        )
                elif len(wt_peptide) < scored.min_peptide_length:
                    logger.info(
                        "No prediction for too-short WT epitope %s: possible stop-loss variant",
                        wt_peptide,
                    )
            else:
                wt_score = finite_prediction_value(wt_row.get("score"))
                if wt_score is None:
                    raise ValueError(
                        "Topiary WT prediction row is missing a finite score"
                    )
                wt_percentile_rank = finite_prediction_value(
                    wt_row.get("percentile_rank")
                )
                wt_pred = _prediction_from_row(
                    wt_row,
                    peptide=wt_row["peptide"],
                    score=wt_score,
                    percentile_rank=wt_percentile_rank,
                )

        prediction_value = finite_prediction_value(row.get("value"))
        prediction_score = finite_prediction_value(row.get("score"))
        if prediction_score is None and prediction_value is not None:
            raise ValueError("Topiary prediction row is missing a finite score")
        mutant_pred = (
            _prediction_from_row(
                row,
                peptide=peptide,
                score=prediction_score,
                percentile_rank=percentile_rank,
            )
            if prediction_value is not None or prediction_score is not None
            else None
        )
        rows.append(
            {
                "peptide": peptide,
                "source": antigen.amino_acids,
                "offset": peptide_start_offset,
                # Keyed by the same identity attribute_frame grouped on, so the
                # native path records the credited alleles exactly as the
                # external report path does.
                "allele_attributions": scored.allele_attributions.get(
                    (row["source_sequence_name"], peptide, peptide_start_offset),
                    (),
                ),
                "mutant": mutant_pred,
                "wt": wt_pred,
                "source_class": scored.source_class,
                "overlaps_mutation": overlaps_mutation,
                "overlaps_targetable": overlaps_targetable,
                "occurs_in_reference": occurs_in_reference,
                # Exact self after removing source genes in oncoref's full CTA
                # candidate universe. This may diverge from the raw reference flag
                # for CTA-family peptides; shared sequences in any non-CTA gene
                # remain present because the filtered index retains those genes.
                "occurs_in_non_CTA_reference": occurs_in_non_cta_reference,
                "self_reference_match": scored.antigen_self_matches[peptide],
                # Per-(peptide, allele) DSL score; threaded onto the
                # CandidateEpitope as ``per_allele_scores[allele]`` by
                # ``candidate_epitopes_from_rows``. Single source of
                # truth — VaccinePeptide reads it directly and never
                # recomputes from ic50 / percentile_rank.
                "allele_score": epitope_score,
                "per_allele_scores": {row["allele"]: epitope_score}
                if row["allele"]
                else {},
                "patient_alleles": (row["allele"],) if row["allele"] else (),
            }
        )

    logger.info(
        "%d total peptides: %d occur in reference, %d failed score threshold",
        num_total,
        num_occurs_in_reference,
        num_low_scoring,
    )
    candidates = candidate_epitopes_from_rows(rows)
    if "ms_scoring" in score_series.attrs:
        candidates = [
            replace(
                e,
                ms_scoring=score_series.attrs["ms_scoring"].get(
                    (source_name, e.sequence, e.offset), {}
                ),
            )
            for e in candidates
        ]
    if epitope_config.comparison_reference == "patient_background":
        from .patient_background import attach_patient_background

        candidates = attach_patient_background(
            candidates,
            topiary_predictor,
            patient_background,
            baseline=epitope_config.patient_background_baseline,
        )
    return candidates


def predict_epitopes(
    mhc_predictor,
    protein_fragment: Optional[MutantProteinFragment] = None,
    epitope_config: Optional[EpitopeConfig] = None,
    genome: Optional[Genome] = None,
    antigen: Optional[VaccineAntigen] = None,
    policy_evaluations=None,
    patient_background=None,
    annotate=None,
    germline_variants=None,
) -> list[CandidateEpitope]:
    """
    Parameters
    ----------
    mhc_predictor
        Either a topiary.TopiaryPredictor (which can wrap multiple
        models) or a mhctools BasePredictor. A bare BasePredictor is
        wrapped in a single-model TopiaryPredictor; pass a multi-model
        TopiaryPredictor (or use ``--mhc-predictor`` with multiple
        names on the CLI) to get all alleles' / predictors' results
        rolled into each CandidateEpitope's mutant context.

    protein_fragment
        Legacy mutation fragment. When present for a mutation antigen, its
        coordinates are used to reconstruct WT comparators. Explicit assembled
        mutation antigens may omit it and consequently carry no inferred WT.

    epitope_config
        Configuration object with parameters for scoring epitopes, if
        missing then default values are used

    genome
        Genome whose proteome to use for reference peptide filtering

    antigen
        Source sequence, targetability, and exact-self semantics. When omitted,
        ``protein_fragment`` is adapted to a mutation ``VaccineAntigen``.

    annotate
        Optional callback enriching prediction rows in place before filtering
        and scoring, for example ``LocalHitlistLookup``.

    Returns
    -------
    list[CandidateEpitope]
        One ``CandidateEpitope`` per (peptide, peptide_offset) — each carrying
        all per-(allele, predictor) ``mhctools.Prediction`` records
        in its mutant ``Peptide``, plus the WT comparator
        context when the peptide overlaps the mutation.

    Uses the input genome to evaluate whether the epitope occurs in reference.
    """
    if epitope_config is None:
        epitope_config = EpitopeConfig()
    antigen, source_name = resolve_antigen_and_source_name(
        protein_fragment=protein_fragment,
        antigen=antigen,
    )
    topiary_predictor = resolve_topiary_predictor(mhc_predictor)

    # Run predictions via Topiary
    logger.info(
        "Predicting MHC epitopes for %s (%d aa); this is the slow step of a run",
        source_name,
        len(antigen.amino_acids),
    )
    host_taxon_id = _resolve_host_taxon_id(genome)
    validate_candidate_models(topiary_predictor, host_taxon_id=host_taxon_id)
    try:
        predictions_df = predict_candidate_sequences(
            topiary_predictor,
            {source_name: antigen.amino_acids},
            host_taxon_id=host_taxon_id,
        )
    except IncompatibleCandidateModelError:
        raise
    except Exception:
        if epitope_config.ms_evidence is not None:
            raise
        logger.error(
            "MHC prediction errored for antigen %s, with traceback: %s",
            antigen,
            traceback.format_exc(),
        )
        return []

    scored = score_prediction_frame(
        predictions_df,
        topiary_predictor=topiary_predictor,
        antigen=antigen,
        source_name=source_name,
        epitope_config=epitope_config,
        protein_fragment=protein_fragment,
        genome=genome,
        policy_evaluations=policy_evaluations,
        annotate=annotate,
        germline_variants=germline_variants,
    )
    if scored is None:
        return []

    wt_predictions_grouped = predict_wt_comparators(
        topiary_predictor,
        scored.valid_wt_peptides,
        source_name,
    )
    return assemble_candidate_epitopes(
        scored,
        wt_predictions_grouped,
        topiary_predictor=topiary_predictor,
        epitope_config=epitope_config,
        patient_background=patient_background,
    )


def predict_epitopes_batch(
    mhc_predictor,
    requests: Sequence[EpitopePredictionRequest],
    epitope_config: Optional[EpitopeConfig] = None,
    policy_evaluations=None,
    annotate=None,
) -> list[list[CandidateEpitope]]:
    """Predict and score candidate epitopes for multiple antigens in batched MHC calls.

    Instead of invoking the underlying MHC predictor twice per variant (mutant
    and wild-type comparators), this executes one deduplicated
    ``predict_from_named_sequences`` call for all mutant sequences followed by
    one deduplicated ``predict_from_named_peptides`` call for all surviving
    wild-type comparators across the batch.

    Parameters
    ----------
    mhc_predictor
        ``topiary.TopiaryPredictor`` or ``mhctools.BasePredictor``.
    requests
        Ordered sequence of :class:`EpitopePredictionRequest` items.
    epitope_config
        Shared :class:`EpitopeConfig`, using defaults if omitted.
    policy_evaluations
        Optional list collecting per-request policy evaluations in order.
    annotate
        Optional callback enriching each per-request prediction frame in place.

    Returns
    -------
    list[list[CandidateEpitope]]
        Candidate epitopes aligned 1-to-1 with ``requests``.
    """
    if not requests:
        return []
    if epitope_config is None:
        epitope_config = EpitopeConfig()
    if len(requests) == 1:
        req = requests[0]
        return [
            predict_epitopes(
                mhc_predictor=mhc_predictor,
                protein_fragment=req.protein_fragment,
                epitope_config=epitope_config,
                genome=req.genome,
                antigen=req.antigen,
                policy_evaluations=policy_evaluations,
                patient_background=req.patient_background,
                annotate=annotate,
                germline_variants=req.germline_variants,
            )
        ]

    resolved_items: list[tuple[EpitopePredictionRequest, VaccineAntigen, str]] = []
    seq_to_batch_key: dict[str, str] = {}
    batch_key_to_seq: dict[str, str] = {}
    request_batch_keys: list[str] = []
    for req in requests:
        antigen, source_name = resolve_antigen_and_source_name(
            protein_fragment=req.protein_fragment,
            antigen=req.antigen,
        )
        resolved_items.append((req, antigen, source_name))
        seq = antigen.amino_acids
        batch_key = seq_to_batch_key.get(seq)
        if batch_key is None:
            batch_key = f"__vaxrank_batch_{len(seq_to_batch_key)}__"
            seq_to_batch_key[seq] = batch_key
            batch_key_to_seq[batch_key] = seq
        request_batch_keys.append(batch_key)

    topiary_predictor = resolve_topiary_predictor(mhc_predictor)
    logger.info(
        "Predicting MHC epitopes in batch for %d antigens (%d unique sequences); "
        "this is the slow step of a run",
        len(resolved_items),
        len(batch_key_to_seq),
    )
    host_taxon_id = next(
        (
            taxon
            for req, _antigen, _src in resolved_items
            if (taxon := _resolve_host_taxon_id(req.genome)) is not None
        ),
        None,
    )
    validate_candidate_models(topiary_predictor, host_taxon_id=host_taxon_id)
    try:
        batch_df = predict_candidate_sequences(
            topiary_predictor,
            batch_key_to_seq,
            host_taxon_id=host_taxon_id,
        )
    except IncompatibleCandidateModelError:
        raise
    except Exception:
        if epitope_config.ms_evidence is not None:
            raise
        logger.warning(
            "Batched MHC prediction errored for %d antigens; falling back to "
            "per-antigen isolation. Traceback: %s",
            len(resolved_items),
            traceback.format_exc(),
        )
        return [
            predict_epitopes(
                mhc_predictor=topiary_predictor,
                protein_fragment=req.protein_fragment,
                epitope_config=epitope_config,
                genome=req.genome,
                antigen=antigen,
                policy_evaluations=policy_evaluations,
                patient_background=req.patient_background,
                annotate=annotate,
                germline_variants=req.germline_variants,
            )
            for req, antigen, _source_name in resolved_items
        ]

    grouped_frames: dict[str, Any] = {}
    if not batch_df.empty:
        for batch_key, grp in batch_df.groupby("source_sequence_name", sort=False):
            grouped_frames[str(batch_key)] = grp

    shared_annotate = annotate
    if epitope_config.ms_evidence is not None and shared_annotate is None:
        from .ms_lookup import MSLookup

        shared_annotate = MSLookup(epitope_config.ms_evidence)

    scored_items: list[Optional[ScoredPredictionFrame]] = []
    unique_wt_peptides: dict[str, str] = {}
    for (req, antigen, source_name), batch_key in zip(resolved_items, request_batch_keys):
        grp = grouped_frames.get(batch_key)
        if grp is None:
            if epitope_config.ms_evidence is None:
                scored_items.append(None)
                continue
            item_df = batch_df.iloc[0:0].copy()
        else:
            item_df = grp.copy()
            item_df["source_sequence_name"] = source_name

        scored = score_prediction_frame(
            item_df,
            topiary_predictor=topiary_predictor,
            antigen=antigen,
            source_name=source_name,
            epitope_config=epitope_config,
            protein_fragment=req.protein_fragment,
            genome=req.genome,
            policy_evaluations=policy_evaluations,
            annotate=shared_annotate,
            germline_variants=req.germline_variants,
        )
        scored_items.append(scored)
        if scored is not None:
            for wt_pep in scored.valid_wt_peptides.values():
                unique_wt_peptides[wt_pep] = wt_pep

    wt_rows_by_wt_seq: Optional[dict[str, list[tuple[tuple[str, str, str, str], Any]]]] = None
    if unique_wt_peptides:
        from .allele_validation import validate_prediction_frame

        try:
            wt_batch_df = predict_named_peptides_by_length(
                topiary_predictor, unique_wt_peptides
            )
        except Exception:
            logger.warning(
                "Batched WT MHC prediction errored for %d peptides; falling back to "
                "per-antigen WT prediction. Traceback: %s",
                len(unique_wt_peptides),
                traceback.format_exc(),
            )
            wt_rows_by_wt_seq = None
        else:
            validate_prediction_frame(
                wt_batch_df,
                "WT MHC batch output",
                kind_support=getattr(topiary_predictor, "kind_support", None),
            )
            wt_rows_by_wt_seq = {}
            for row in wt_batch_df.to_dict(orient="records"):
                wt_seq = str(row["source_sequence_name"])
                suffix = (
                    row["allele"],
                    row.get("kind") or "pMHC_affinity",
                    row.get("prediction_method_name", "") or "",
                    row.get("predictor_version", "") or "",
                )
                wt_rows_by_wt_seq.setdefault(wt_seq, []).append((suffix, row))

    results: list[list[CandidateEpitope]] = []
    for (req, _antigen, source_name), scored in zip(resolved_items, scored_items):
        if scored is None:
            results.append([])
            continue
        if not scored.valid_wt_peptides:
            wt_grouped: dict[tuple[str, str, str, str, str], Any] = {}
        elif wt_rows_by_wt_seq is not None:
            wt_grouped = {}
            for mutant_pep, wt_pep in scored.valid_wt_peptides.items():
                for suffix, wt_row in wt_rows_by_wt_seq.get(wt_pep, ()):
                    wt_grouped[(mutant_pep, *suffix)] = wt_row
        else:
            wt_grouped = predict_wt_comparators(
                topiary_predictor,
                scored.valid_wt_peptides,
                source_name,
            )
        results.append(
            assemble_candidate_epitopes(
                scored,
                wt_grouped,
                topiary_predictor=topiary_predictor,
                epitope_config=epitope_config,
                patient_background=req.patient_background,
            )
        )
    return results
