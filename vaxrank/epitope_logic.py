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


import time
import traceback
import logging
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from typing import Any, Optional

from mhctools.pred import Prediction
import pandas as pd
from pyensembl import Genome
from topiary import TopiaryPredictor, coerce_peptide_input
from topiary.ranking import EvalContext, apply_filter

from .epitope_config import EpitopeConfig
from .allele_evidence import (
    apply_attribution,
    attribute_frame,
    mhc_dependence_text,
    resolved_mhc_dependence,
)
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
    stated_or_blank,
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


def iter_candidate_models(mhc_predictor) -> tuple[Any, ...]:
    """Flatten ``TopiaryPredictor``, ``mhctools.Panel``, and ``CachedPredictor`` wrappers."""
    import mhctools

    topiary_predictor = resolve_topiary_predictor(mhc_predictor)
    panel_cls = getattr(mhctools, "Panel", None)
    queue = list(getattr(topiary_predictor, "models", ()) or ())
    leaves: list[Any] = []
    seen: set[int] = set()
    while queue:
        model = queue.pop(0)
        if model is None or id(model) in seen:
            continue
        seen.add(id(model))
        if isinstance(panel_cls, type) and isinstance(model, panel_cls):
            for _, step in getattr(model, "steps", ()) or ():
                queue.append(step)
            continue
        fallback = getattr(model, "fallback", None)
        if fallback is not None:
            queue.append(fallback)
        leaves.append(model)
    return tuple(leaves)


def validate_candidate_models(
    mhc_predictor,
    *,
    host_taxon_id: Optional[int] = None,
) -> None:
    """Fail early when a candidate predictor is incompatible with epitope scanning or host.

    Rejects whole-construct PK/half-life/CPP models passed to epitope window
    scanning, enforces host-species compatibility for human-only foreignness
    (WEIRDO) predictors, and delegates composite, processing, and TAPSMM species
    checks to :func:`topiary.class1_processing.check_predictor_species`.
    """
    from orfdata.reference import species_name_for_taxon
    from topiary.class1_processing import check_predictor_species

    try:
        topiary_predictor = resolve_topiary_predictor(mhc_predictor)
    except ValueError as error:
        raise IncompatibleCandidateModelError(str(error)) from error
    models = tuple(getattr(topiary_predictor, "models", ()) or ())
    leaf_models = iter_candidate_models(topiary_predictor)

    collected_alleles: list[str] = []
    for model in leaf_models:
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
        model_alleles = getattr(model, "alleles", None)
        if model_alleles:
            collected_alleles.extend(str(a) for a in model_alleles if a)

    host_species_name = (
        species_name_for_taxon(int(host_taxon_id))
        if host_taxon_id is not None
        else None
    )
    if models:
        try:
            check_predictor_species(
                models,
                alleles=collected_alleles,
                species=host_species_name,
            )
        except ValueError as error:
            raise IncompatibleCandidateModelError(str(error)) from error


def predict_candidate_sequences(
    topiary_predictor: TopiaryPredictor,
    name_to_sequence: Mapping[str, str],
    *,
    host_taxon_id: Optional[int] = None,
) -> pd.DataFrame:
    """Predict candidate epitopes across both protein-window and whole-peptide models.

    Delegates two-stage candidate staging (protein-window models + whole-peptide
    epitope models such as ``Calis``, ``WEIRDO``, ``BigMHC_IM``, ``BigMHC_EL``,
    ``CapHLA``, ``DeepImmuno``, ``TLimmuno2``, ``DeepTAP``, ``ERAMER``,
    ``NeoAgGBM``, and ``Repitope``) to ``topiary>=6.3.1``'s
    :meth:`TopiaryPredictor.predict_from_named_sequences` after validating
    whole-construct exclusion and host-species compatibility.
    """
    validate_candidate_models(topiary_predictor, host_taxon_id=host_taxon_id)
    return topiary_predictor.predict_from_named_sequences(name_to_sequence)


def predictor_uses_fragment_path(predictor: Any) -> bool:
    """Return True when *predictor* should run through ``predict_from_fragments``.

    Real :class:`topiary.TopiaryPredictor` instances (and subclasses that do not
    override ``predict_from_named_sequences`` exclusively) route through
    ``predict_from_fragments`` so direct and saved inputs share one Topiary
    prediction path (#1193). Custom stubs overriding only
    ``predict_from_named_sequences`` keep working on the sequence path.
    """
    if not callable(getattr(predictor, "predict_from_fragments", None)):
        return False
    if isinstance(predictor, TopiaryPredictor):
        cls = type(predictor)
        custom_named = (
            "predict_from_named_sequences" in getattr(predictor, "__dict__", {})
            or cls.predict_from_named_sequences is not TopiaryPredictor.predict_from_named_sequences
        )
        custom_fragments = (
            "predict_from_fragments" in getattr(predictor, "__dict__", {})
            or cls.predict_from_fragments is not TopiaryPredictor.predict_from_fragments
        )
        if custom_named and not custom_fragments:
            return False
    return True


DEFAULT_PREDICTION_WINDOW_FLANK_AA = 45
DEFAULT_MIN_ANTIGEN_LENGTH_FOR_WINDOWING = 160


def predictor_peptide_lengths(topiary_predictor) -> Optional[tuple[int, ...]]:
    """Return the sorted union of explicit peptide lengths across *topiary_predictor* models.

    Returns ``None`` when any model does not declare ``default_peptide_lengths``,
    signaling callers not to assume a fixed k-mer length set.
    """
    models = getattr(topiary_predictor, "models", None) or ()
    if not models:
        return None
    lengths: set[int] = set()
    for model in models:
        raw_lengths = getattr(model, "default_peptide_lengths", None)
        if not raw_lengths:
            return None
        for k in raw_lengths:
            if isinstance(k, bool) or not isinstance(k, int) or k <= 0:
                return None
            lengths.add(k)
    return tuple(sorted(lengths)) if lengths else None


def novel_prediction_windows_for_antigen(
    antigen: VaccineAntigen,
    genome,
    *,
    peptide_lengths: Sequence[int],
    flank_aa: int = DEFAULT_PREDICTION_WINDOW_FLANK_AA,
    min_length: int = DEFAULT_MIN_ANTIGEN_LENGTH_FOR_WINDOWING,
) -> Optional[tuple[tuple[int, int], ...]]:
    """Narrow wide somatic/SV/fusion targetable regions to windows around novel k-mers (#1389).

    On long structural variants such as tandem duplications, ``targetable_mask``
    can span thousands of amino acids whose interior k-mers are 100% identical to
    the wild-type reference proteome. When a fast exact-self index is available
    for ``genome``, scan only the targetable k-mers of ``peptide_lengths`` and
    expand just the novel (non-reference) k-mers by ``flank_aa``.

    Returns:
    - ``None`` when the fast pre-filter does not apply (short antigens, CTA
      antigens, custom gene exclusions, missing genome, or full-sequence span).
    - ``()`` when every targetable k-mer occurs verbatim in the reference proteome
      (so no novel target epitope can exist anywhere on the antigen).
    - A non-empty tuple of merged ``(start, end)`` slices covering all novel
      k-mers plus ``flank_aa`` flanking residues.
    """
    from . import reference_proteome as _ref_mod
    from .vaccine_antigen import ANTIGEN_KIND_CTA

    seq = antigen.amino_acids
    seq_len = len(seq)
    if (
        genome is None
        or seq_len <= min_length
        or antigen.kind == ANTIGEN_KIND_CTA
        or antigen.self_reference_excluded_gene_ids
        or not antigen.targetable_mask.intervals
        or not peptide_lengths
        or ReferenceProteome is not _DEFAULT_REFERENCE_PROTEOME
        or _ref_mod.load_kmer_set_index is not _ref_mod._DEFAULT_LOAD_KMER_SET_INDEX
        or _ref_mod.extract_kmers is not _ref_mod._DEFAULT_EXTRACT_KMERS
    ):
        return None

    targetable_width = sum(
        max(1, iv.end - iv.start) for iv in antigen.targetable_mask.intervals
    )
    if targetable_width <= min_length:
        return None

    snapshot = _ref_mod._protein_source_snapshot(genome)
    if not snapshot:
        return None
    source_index = _ref_mod._protein_source_index(genome, snapshot)

    novel_spans: list[tuple[int, int]] = []
    for iv in antigen.targetable_mask.intervals:
        iv_start = iv.start
        iv_end = iv.end
        is_junction = iv_start == iv_end
        for k in peptide_lengths:
            if k > seq_len:
                continue
            if is_junction:
                off_lo = max(0, iv_start - k + 1)
                off_hi = min(seq_len - k, iv_start - 1)
            else:
                off_lo = max(0, iv_start - k + 1)
                off_hi = min(seq_len - k, iv_end - 1)
            for off in range(off_lo, off_hi + 1):
                if seq[off : off + k] not in source_index:
                    novel_spans.append((off, off + k))

    if not novel_spans:
        return ()

    expanded = sorted(
        (max(0, s - flank_aa), min(seq_len, e + flank_aa))
        for s, e in novel_spans
    )
    merged: list[tuple[int, int]] = []
    for start, end in expanded:
        if merged and start <= merged[-1][1]:
            prev_start, prev_end = merged[-1]
            merged[-1] = (prev_start, max(prev_end, end))
        else:
            merged.append((start, end))
    if len(merged) == 1 and merged[0] == (0, seq_len):
        return None
    valid = tuple(
        (start, end)
        for start, end in merged
        if antigen.targetable_mask.sliced(start, end).intervals
    )
    return valid or ()


def resolve_prediction_windows(
    antigen: VaccineAntigen,
    *,
    genome,
    topiary_predictor,
    epitope_config: EpitopeConfig,
) -> Optional[tuple[tuple[int, int], ...]]:
    """Compute prediction slices for *antigen*, applying novel-k-mer pruning when safe (#1389)."""
    if epitope_config.ms_evidence is not None:
        return None
    lengths = predictor_peptide_lengths(topiary_predictor)
    if lengths is not None:
        novel_windows = novel_prediction_windows_for_antigen(
            antigen,
            genome,
            peptide_lengths=lengths,
        )
        if novel_windows is not None:
            return novel_windows
    return prediction_windows_for_antigen(antigen)


def prediction_windows_for_antigen(
    antigen: VaccineAntigen,
    *,
    flank_aa: int = DEFAULT_PREDICTION_WINDOW_FLANK_AA,
    min_length: int = DEFAULT_MIN_ANTIGEN_LENGTH_FOR_WINDOWING,
) -> Optional[tuple[tuple[int, int], ...]]:
    """Return disjoint ``(start, end)`` prediction slices around ``antigen.targetable_mask``.

    Expands each targetable interval by ``flank_aa`` amino acids and merges
    overlapping or adjacent windows so widely separated alterations on long SV
    or fusion proteins do not slide MHC prediction across thousands of
    wild-type interior residues (#1331, #1375). Returns ``None`` when the
    antigen is already short or when the padded windows cover the full sequence.
    """
    seq_len = len(antigen.amino_acids)
    if seq_len <= min_length or not antigen.targetable_mask.intervals:
        return None
    expanded = sorted(
        (max(0, iv.start - flank_aa), min(seq_len, iv.end + flank_aa))
        for iv in antigen.targetable_mask.intervals
    )
    merged: list[tuple[int, int]] = []
    for start, end in expanded:
        if merged and start <= merged[-1][1]:
            prev_start, prev_end = merged[-1]
            merged[-1] = (prev_start, max(prev_end, end))
        else:
            merged.append((start, end))
    if len(merged) == 1 and merged[0] == (0, seq_len):
        return None
    valid = tuple(
        (start, end)
        for start, end in merged
        if antigen.targetable_mask.sliced(start, end).intervals
    )
    return valid or None


def prediction_window_for_antigen(
    antigen: VaccineAntigen,
    *,
    flank_aa: int = DEFAULT_PREDICTION_WINDOW_FLANK_AA,
    min_length: int = DEFAULT_MIN_ANTIGEN_LENGTH_FOR_WINDOWING,
) -> Optional[tuple[int, int]]:
    """Return a single ``(slice_start, slice_end)`` hull around ``antigen.targetable_mask``.

    Preserved for single-slice callers; batch prediction uses
    :func:`prediction_windows_for_antigen` to keep disjoint distant windows
    separate.
    """
    windows = prediction_windows_for_antigen(
        antigen, flank_aa=flank_aa, min_length=min_length
    )
    if windows is None:
        return None
    start, end = windows[0][0], windows[-1][1]
    if start == 0 and end == len(antigen.amino_acids):
        return None
    return (start, end)


def rebase_windowed_prediction_frame(
    frame: pd.DataFrame,
    offset_by_source: Mapping[str, int],
    full_intervals_by_source: Optional[Mapping[str, str]] = None,
    parent_by_source: Optional[Mapping[str, str]] = None,
) -> pd.DataFrame:
    """Rebase ``peptide_offset``, ``target_intervals_json``, and slice IDs after windowed prediction."""
    if frame.empty or (not offset_by_source and not parent_by_source):
        return frame
    non_zero = {k: int(v) for k, v in offset_by_source.items() if v}
    has_intervals = bool(full_intervals_by_source) and "target_intervals_json" in frame.columns
    has_parents = bool(parent_by_source) and "source_sequence_name" in frame.columns
    if not non_zero and not has_intervals and not has_parents:
        return frame
    rebased = frame.copy()
    if non_zero and "peptide_offset" in rebased.columns and "source_sequence_name" in rebased.columns:
        offsets = rebased["source_sequence_name"].map(non_zero).fillna(0).astype(int)
        rebased["peptide_offset"] = rebased["peptide_offset"] + offsets
    if has_intervals and full_intervals_by_source is not None and "source_sequence_name" in rebased.columns:
        mapped = rebased["source_sequence_name"].map(full_intervals_by_source)
        mask = mapped.notna()
        if mask.any():
            rebased.loc[mask, "target_intervals_json"] = mapped[mask]
    if has_parents and parent_by_source is not None:
        mapped_parent = rebased["source_sequence_name"].map(parent_by_source)
        parent_mask = mapped_parent.notna()
        if parent_mask.any():
            rebased.loc[parent_mask, "source_sequence_name"] = mapped_parent[parent_mask]
    return rebased


def build_prediction_fragment(
    antigen: VaccineAntigen,
    *,
    protein_fragment: Optional[MutantProteinFragment] = None,
    fragment_id: Optional[str] = None,
    sample_name: Optional[str] = None,
    window_scope: Optional[str] = None,
    context_source: Optional[str] = None,
) -> Any:
    """Project a Vaxrank antigen/fragment onto a Topiary :class:`~topiary.ProteinFragment`."""
    return antigen.to_protein_fragment(
        fragment_id=fragment_id,
        sample_name=sample_name,
        protein_fragment=protein_fragment,
        window_scope=window_scope,
        context_source=context_source,
    )


def build_pre_ranking_topiary_result(
    frames: Sequence[pd.DataFrame],
    *,
    consumer_mode: Optional[str] = None,
    sample_name: Optional[str] = None,
    context_source: Optional[str] = None,
    window_scope: Optional[str] = None,
) -> Any:
    """Combine pre-ranking Topiary prediction frames into a native :class:`topiary.TopiaryResult`."""
    from topiary import Metadata, TopiaryResult, concat_frames, from_predictions
    from .version import __version__ as vaxrank_version

    non_empty = [f for f in frames if f is not None and not f.empty]
    if not non_empty:
        df = from_predictions([])
    elif len(non_empty) == 1:
        df = non_empty[0].reset_index(drop=True)
    else:
        df = concat_frames(non_empty).reset_index(drop=True)

    extra: dict[str, Any] = {
        "producer": "vaxrank",
        "vaxrank_version": vaxrank_version,
        "prediction_stage": "pre_ranking_topiary",
    }
    if consumer_mode:
        extra["execution_mode"] = str(consumer_mode)
    if sample_name:
        extra["sample_name"] = str(sample_name)
    if context_source:
        extra["vaxrank_context_source"] = str(context_source)
    if window_scope:
        extra["vaxrank_window_scope"] = str(window_scope)
    return TopiaryResult(df, metadata=Metadata(extra=extra))


def write_topiary_result(result: Any, path: Any) -> Any:
    """Write a pre-ranking :class:`topiary.TopiaryResult` to TSV/CSV via Topiary's writer."""
    from pathlib import Path
    from topiary import to_csv, to_tsv
    from .epitope_io import ensure_parent_dir

    out_path = Path(path).expanduser()
    ensure_parent_dir(str(out_path))
    suffixes = [s.lower() for s in out_path.suffixes]
    if suffixes and suffixes[-1] == ".gz":
        suffixes = suffixes[:-1]
    if suffixes and suffixes[-1] == ".csv":
        to_csv(result, out_path)
    else:
        to_tsv(result, out_path)
    return out_path


def predict_candidate_fragments(
    topiary_predictor: TopiaryPredictor,
    fragments: Sequence[Any],
    *,
    host_taxon_id: Optional[int] = None,
) -> pd.DataFrame:
    """Predict candidate epitopes from Topiary :class:`~topiary.ProteinFragment` records."""
    validate_candidate_models(topiary_predictor, host_taxon_id=host_taxon_id)
    return topiary_predictor.predict_from_fragments(list(fragments))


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
    kind = stated_or_blank(row.get("kind")) or "pMHC_affinity"
    return Prediction(
        kind=kind,
        predictor_name=stated_or_blank(row.get("prediction_method_name")),
        predictor_version=stated_or_blank(row.get("predictor_version")),
        allele=stated_or_blank(row.get("allele")),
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


def index_epitopes_by_offset(epitopes):
    """Group ``CandidateEpitope`` objects by start offset while preserving input order.

    Enables O(window_length) sliding-window slicing via
    :func:`slice_indexed_epitopes` instead of scanning every epitope on every
    window of a long SV or fusion protein (#1215).
    """
    by_offset: dict[int, list[tuple[int, int, CandidateEpitope]]] = {}
    for idx, epitope in enumerate(epitopes):
        by_offset.setdefault(epitope.offset, []).append(
            (idx, epitope.offset + len(epitope.sequence), epitope)
        )
    return by_offset


def slice_indexed_epitopes(
    indexed_epitopes, start_offset, end_offset, *, isolate_mutable: bool = True
):
    """Slice pre-indexed epitopes within ``[start_offset, end_offset)`` in input order.

    When ``isolate_mutable=False`` (used during transient window enumeration
    before discarding unselected candidates), avoids deep-copying immutable
    prediction/evidence mappings; callers must isolate retained windows before
    returning them.
    """
    matched: list[tuple[int, CandidateEpitope]] = []
    last_idx = -1
    needs_sort = False
    cached_src = None
    cached_window = ""
    for pos in range(start_offset, end_offset):
        bucket = indexed_epitopes.get(pos)
        if not bucket:
            continue
        for entry in bucket:
            if len(entry) == 3:
                idx, ep_end, epitope = entry
                if ep_end > end_offset:
                    continue
            else:
                idx, epitope = entry
            if not isolate_mutable and type(epitope) is CandidateEpitope:
                src = epitope.source_sequence
                if len(entry) != 3 and not epitope._slice_fits(start_offset, end_offset):
                    continue
                if end_offset > len(src) or start_offset < 0:
                    continue
                if src is not cached_src:
                    cached_src = src
                    cached_window = src[start_offset:end_offset]
                sliced = object.__new__(CandidateEpitope)
                sliced_dict = sliced.__dict__
                sliced_dict.update(epitope.__dict__)
                sliced_dict["source_sequence"] = cached_window
                sliced_dict["offset"] = pos - start_offset
                if idx < last_idx:
                    needs_sort = True
                last_idx = idx
                matched.append((idx, sliced))
            else:
                sliced = epitope.sliced(start_offset, end_offset)
                if sliced is not None:
                    if idx < last_idx:
                        needs_sort = True
                    last_idx = idx
                    matched.append((idx, sliced))
    if needs_sort:
        matched.sort(key=lambda pair: pair[0])
    return [epitope for _, epitope in matched]

@dataclass(frozen=True)
class EpitopePredictionRequest:
    """Single antigen/fragment input for :func:`predict_epitopes_batch`."""

    protein_fragment: Optional[MutantProteinFragment] = None
    antigen: Optional[VaccineAntigen] = None
    genome: Optional[Genome] = None
    patient_background: Any = None
    germline_variants: Any = None
    sample_name: Optional[str] = None
    window_scope: Optional[str] = None
    context_source: Optional[str] = None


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
    reference_proteome: Optional[ReferenceProteome]
    non_cta_reference_proteome: Optional[ReferenceProteome]
    antigen_self_matches: Mapping[str, Any]
    min_peptide_length: int
    wt_peptides: dict[str, str]
    valid_wt_peptides: dict[str, str]
    occurs_in_reference_map: Optional[Mapping[str, bool]] = None
    occurs_in_non_cta_reference_map: Optional[Mapping[str, bool]] = None
    total_prediction_rows: Optional[int] = None
    prefiltered_low_scoring_rows: int = 0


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


def _lookup_group_score(score_map, src, pep, off, raw_allele, norm_allele):
    """Look up a DSL group score whether indexed by raw allele (e.g. ``NaN``/``None``) or normalized ``""``."""
    raw_score = score_map.get((src, pep, off, raw_allele))
    if raw_score is None and raw_allele != norm_allele:
        raw_score = score_map.get((src, pep, off, norm_allele))
    return raw_score


def filter_surviving_predictions(
    predictions_df,
    score_series,
    *,
    min_score: Optional[float],
) -> tuple[Any, int, int]:
    """Filter rows rejected by scoring before self-proteome and WT lookups.

    When ``min_score`` is given (default DSL scoring), keeps rows with finite
    group score ``>= min_score`` plus allele-free companion rows for surviving
    ``(source, peptide, offset)`` occurrences. When ``min_score`` is ``None``
    (``selection_policy`` or ``ms_evidence``), keeps rows retained in
    ``score_series`` so policy-rejected rows never incur self-proteome or WT
    comparator work (#1375).
    """
    total_rows = len(predictions_df)
    if total_rows == 0:
        return predictions_df, 0, 0
    score_map = score_series.to_dict()
    if not score_map:
        return predictions_df.iloc[0:0], total_rows, total_rows
    src_col = predictions_df["source_sequence_name"].tolist()
    pep_col = predictions_df["peptide"].tolist()
    off_col = predictions_df["peptide_offset"].tolist()
    allele_col = predictions_df["allele"].tolist()
    norm_alleles = [stated_or_blank(a) for a in allele_col]
    surviving_occurrences: set[tuple[Any, Any, Any]] = set()
    if min_score is not None:
        for src, pep, off, allele, norm_allele in zip(
            src_col, pep_col, off_col, allele_col, norm_alleles
        ):
            raw_score = _lookup_group_score(score_map, src, pep, off, allele, norm_allele)
            if raw_score is not None and float(raw_score) >= min_score:
                surviving_occurrences.add((src, pep, off))
    keep_mask: list[bool] = []
    for src, pep, off, allele, norm_allele in zip(
        src_col, pep_col, off_col, allele_col, norm_alleles
    ):
        raw_score = _lookup_group_score(score_map, src, pep, off, allele, norm_allele)
        if raw_score is not None and (min_score is None or float(raw_score) >= min_score):
            keep_mask.append(True)
        elif min_score is not None and not norm_allele and (src, pep, off) in surviving_occurrences:
            keep_mask.append(True)
        else:
            keep_mask.append(False)
    n_kept = sum(keep_mask)
    dropped = total_rows - n_kept
    if n_kept == 0:
        return predictions_df.iloc[0:0], total_rows, dropped
    if n_kept < total_rows:
        return predictions_df.loc[keep_mask], total_rows, dropped
    return predictions_df, total_rows, 0


def partition_unique_source_requests(
    resolved_items: Sequence[tuple[EpitopePredictionRequest, VaccineAntigen, str]],
    request_batch_keys: Sequence[str],
) -> list[list[tuple[int, str, str]]]:
    """Group batch requests into minimal layers with distinct ``source_name`` values."""
    layers: list[list[tuple[int, str, str]]] = []
    for idx, ((_req, _antigen, source_name), batch_key) in enumerate(
        zip(resolved_items, request_batch_keys)
    ):
        placed = False
        for layer in layers:
            if all(existing_src != source_name for _, existing_src, _ in layer):
                layer.append((idx, source_name, batch_key))
                placed = True
                break
        if not placed:
            layers.append([(idx, source_name, batch_key)])
    return layers


def _resolve_reference_membership(
    surviving_unique_peptides: tuple[str, ...],
    antigen: VaccineAntigen,
    genome: Optional[Genome],
    *,
    min_peptide_length: int,
    max_peptide_length: int,
    germline_kwargs: dict[str, Any],
    precomputed_self_matches: Optional[Mapping[str, Any]] = None,
) -> tuple[
    Mapping[str, Any],
    Optional[ReferenceProteome],
    Optional[ReferenceProteome],
    Optional[dict[str, bool]],
    Optional[dict[str, bool]],
]:
    """Resolve exact-self provenance and full/non-CTA membership flags in one proteome pass."""
    if precomputed_self_matches is not None:
        antigen_self_matches = {
            pep: precomputed_self_matches[pep]
            for pep in surviving_unique_peptides
        }
    else:
        antigen_self_matches = self_reference_matches(
            surviving_unique_peptides,
            antigen,
            genome,
            **germline_kwargs,
        )

    from . import reference_proteome as _ref_mod

    can_derive_ref_flags = (
        genome is not None
        and not antigen.self_reference_excluded_gene_ids
        and ReferenceProteome is _DEFAULT_REFERENCE_PROTEOME
        and _ref_mod.load_kmer_set_index is _ref_mod._DEFAULT_LOAD_KMER_SET_INDEX
        and _ref_mod.extract_kmers is _ref_mod._DEFAULT_EXTRACT_KMERS
        and all(
            m.source_provenance_complete for m in antigen_self_matches.values()
        )
    )
    if can_derive_ref_flags:
        occurs_in_reference_map = {
            pep: antigen_self_matches[pep].occurs
            for pep in surviving_unique_peptides
        }
        if not any(occurs_in_reference_map.values()):
            return (
                antigen_self_matches,
                None,
                None,
                occurs_in_reference_map,
                dict(occurs_in_reference_map),
            )
        from .identifiers import normalize_ensembl_gene_id
        from .input_scope import InputScope, resolve_host_scope

        if resolve_host_scope(InputScope(), genome).host_taxon_id == 9606:
            cta_gene_ids = _ref_mod.cta_source_gene_ids_for_genome(genome)
            occurs_in_non_cta_reference_map = {
                pep: any(
                    normalize_ensembl_gene_id(src.gene_id) not in cta_gene_ids
                    for src in antigen_self_matches[pep].sources
                )
                if occurs_in_reference_map[pep]
                else False
                for pep in surviving_unique_peptides
            }
        else:
            occurs_in_non_cta_reference_map = dict(occurs_in_reference_map)
        return (
            antigen_self_matches,
            None,
            None,
            occurs_in_reference_map,
            occurs_in_non_cta_reference_map,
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
    return (
        antigen_self_matches,
        reference_proteome,
        non_cta_reference_proteome,
        None,
        None,
    )


def _collect_wt_comparators(
    predictions_df,
    *,
    antigen: VaccineAntigen,
    protein_fragment: Optional[MutantProteinFragment],
    comparison_reference: str,
    min_peptide_length: int,
) -> tuple[dict[str, str], dict[str, str]]:
    """Collect position-aligned WT comparators for surviving target-overlapping peptides."""
    from .antigen_origin import has_variant

    wt_peptides: dict[str, str] = {}
    if (
        comparison_reference == "annotation_reference"
        and protein_fragment is not None
        and has_variant(antigen)
    ):
        for peptide, peptide_start_offset, peptide_length in zip(
            predictions_df["peptide"].tolist(),
            predictions_df["peptide_offset"].tolist(),
            predictions_df["peptide_length"].tolist(),
        ):
            if peptide in wt_peptides:
                continue
            peptide_end_offset = peptide_start_offset + peptide_length
            if antigen.interval_is_targetable(peptide_start_offset, peptide_end_offset):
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
    return wt_peptides, valid_wt_peptides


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
    from .antigen_origin import source_class as antigen_source_class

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

    from .allele_validation import parse_prediction_allele, validate_prediction_frame

    validate_prediction_frame(
        predictions_df,
        f"MHC output for {source_name!r}",
        kind_support=getattr(topiary_predictor, "kind_support", None),
    )

    if annotate is not None:
        annotate_frame_hook = getattr(annotate, "annotate_frame", None)
        if callable(annotate_frame_hook):
            annotate_frame_hook(
                predictions_df,
                antigen=antigen,
                protein_fragment=protein_fragment,
                genome=genome,
            )
        else:
            annotate(predictions_df)

    from .epitope_dsl import (
        effective_kind_support,
        resolve_default_methods,
        resolve_default_versions,
        validate_default_methods,
    )

    validate_default_methods(epitope_config, predictions_df)
    default_methods = resolve_default_methods(epitope_config, predictions_df) or None
    default_versions = resolve_default_versions(epitope_config, predictions_df) or None
    kind_support = effective_kind_support(
        predictions_df, getattr(topiary_predictor, "kind_support", None)
    )

    genotype = tuple(sorted({
        parse_prediction_allele(allele)
        for model in getattr(topiary_predictor, "models", ()) or ()
        for allele in getattr(model, "alleles", ()) or () if allele
    }))
    policy = epitope_config.allele_policy
    group_cols = prediction_group_columns(predictions_df)
    allele_attributions = attribute_frame(
        predictions_df,
        policy,
        genotype=genotype,
        default_methods=default_methods,
        default_versions=default_versions,
        kind_support=kind_support,
        group_columns=group_cols,
    )
    predictions_df = apply_attribution(
        predictions_df,
        allele_attributions,
        policy,
        group_columns=group_cols,
        kind_support=kind_support,
    )
    if predictions_df.empty:
        return None

    filter_node = (
        build_filter_node(epitope_config)
        if epitope_config.selection_policy is None and epitope_config.ms_evidence is None
        else None
    )
    if filter_node is not None:
        predictions_df = apply_filter(
            predictions_df,
            filter_node,
            group_keys=group_cols,
            default_methods=default_methods,
            default_versions=default_versions,
            kind_support=kind_support,
        )
        if predictions_df.empty:
            return None

    # Preserve pre-threshold peptide length floor so WT comparator length
    # checks match the full predictor panel even after score pre-filtering.
    peptide_lengths = tuple(
        sorted({len(str(peptide)) for peptide in predictions_df["peptide"].tolist()})
    )
    min_peptide_length = peptide_lengths[0]
    max_peptide_length = peptide_lengths[-1]

    # Evaluate the score expression BEFORE self-proteome and WT comparator
    # lookups so non-binders below min_epitope_score never incur proteome
    # queries or WT MHC predictions.
    if epitope_config.ms_evidence is not None:
        from .ms_evidence import score_frame

        score_series = score_frame(
            predictions_df,
            epitope_config,
            group_keys=group_cols,
            kind_support=kind_support,
            default_methods=default_methods or {},
            default_versions=default_versions or {},
        )
        if policy_evaluations is not None and "policy_evaluation" in score_series.attrs:
            policy_evaluations.append(score_series.attrs["policy_evaluation"])
    elif epitope_config.selection_policy is not None:
        from .selection_policy import evaluate_frame

        score_series = evaluate_frame(
            predictions_df,
            epitope_config,
            group_keys=group_cols,
            kind_support=kind_support,
            default_methods=default_methods or {},
            default_versions=default_versions or {},
        )
        if policy_evaluations is not None:
            policy_evaluations.append(score_series.attrs["policy_evaluation"])
    else:
        score_node = build_score_node(epitope_config)
        score_ctx = EvalContext(
            predictions_df,
            group_keys=group_cols,
            default_methods=default_methods,
            default_versions=default_versions,
            kind_support=kind_support,
        )
        score_series = score_node.eval(score_ctx).reindex(score_ctx.group_index).fillna(0.0)

    total_prediction_rows = len(predictions_df)
    prefiltered_low_scoring_rows = 0
    enforce_min_score = (
        epitope_config.selection_policy is None
        and epitope_config.ms_evidence is None
    )
    if total_prediction_rows > 0:
        predictions_df, total_prediction_rows, prefiltered_low_scoring_rows = (
            filter_surviving_predictions(
                predictions_df,
                score_series,
                min_score=epitope_config.min_epitope_score if enforce_min_score else None,
            )
        )
        if predictions_df.empty:
            logger.info(
                "%d total peptides: 0 occur in reference, %d failed score threshold",
                total_prediction_rows,
                prefiltered_low_scoring_rows,
            )
            return None

    germline_kwargs = (
        {"germline_variants": germline_variants}
        if germline_variants is not None
        else {}
    )
    surviving_unique_peptides = tuple(dict.fromkeys(predictions_df["peptide"].tolist()))
    (
        antigen_self_matches,
        reference_proteome,
        non_cta_reference_proteome,
        occurs_in_reference_map,
        occurs_in_non_cta_reference_map,
    ) = _resolve_reference_membership(
        surviving_unique_peptides,
        antigen,
        genome,
        min_peptide_length=min_peptide_length,
        max_peptide_length=max_peptide_length,
        germline_kwargs=germline_kwargs,
    )
    wt_peptides, valid_wt_peptides = _collect_wt_comparators(
        predictions_df,
        antigen=antigen,
        protein_fragment=protein_fragment,
        comparison_reference=epitope_config.comparison_reference,
        min_peptide_length=min_peptide_length,
    )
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
        occurs_in_reference_map=occurs_in_reference_map,
        occurs_in_non_cta_reference_map=occurs_in_non_cta_reference_map,
        total_prediction_rows=total_prediction_rows,
        prefiltered_low_scoring_rows=prefiltered_low_scoring_rows,
    )


def index_wt_predictions(wt_df) -> dict[tuple[str, str, str, str, str], Any]:
    """Index WT prediction rows by ``(source_sequence_name, allele, kind, method, version)``."""
    grouped: dict[tuple[str, str, str, str, str], Any] = {}
    if wt_df.empty:
        return grouped
    n = len(wt_df)
    kinds = wt_df["kind"].tolist() if "kind" in wt_df.columns else [None] * n
    methods = (
        wt_df["prediction_method_name"].tolist()
        if "prediction_method_name" in wt_df.columns
        else [""] * n
    )
    versions = (
        wt_df["predictor_version"].tolist()
        if "predictor_version" in wt_df.columns
        else [""] * n
    )
    records = wt_df.to_dict("records")
    for source_name, allele, kind, method, version, record in zip(
        wt_df["source_sequence_name"].tolist(),
        wt_df["allele"].tolist(),
        kinds,
        methods,
        versions,
        records,
    ):
        key = (
            source_name,
            stated_or_blank(allele),
            stated_or_blank(kind) or "pMHC_affinity",
            stated_or_blank(method),
            stated_or_blank(version),
        )
        grouped[key] = record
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
    df = scored.predictions_df
    n_rows = len(df)
    if n_rows == 0:
        logger.info("0 total peptides: 0 occur in reference, 0 failed score threshold")
        return []

    score_map = score_series.to_dict()
    ms_scoring_attr = score_series.attrs.get("ms_scoring")

    src_col = df["source_sequence_name"].tolist()
    pep_col = df["peptide"].tolist()
    off_col = df["peptide_offset"].tolist()
    len_col = df["peptide_length"].tolist()
    allele_col = df["allele"].tolist()
    kind_col = df["kind"].tolist() if "kind" in df.columns else [None] * n_rows
    method_col = (
        df["prediction_method_name"].tolist()
        if "prediction_method_name" in df.columns
        else [""] * n_rows
    )
    version_col = (
        df["predictor_version"].tolist()
        if "predictor_version" in df.columns
        else [""] * n_rows
    )
    pct_col = df["percentile_rank"].tolist() if "percentile_rank" in df.columns else [None] * n_rows
    val_col = df["value"].tolist() if "value" in df.columns else [None] * n_rows
    aff_col = df["affinity"].tolist() if "affinity" in df.columns else [None] * n_rows
    score_col = df["score"].tolist() if "score" in df.columns else [None] * n_rows
    ctx_col = (
        df["measurement_context"].tolist()
        if "measurement_context" in df.columns
        else [None] * n_rows
    )
    inputs = df["peptide_input"].tolist() if "peptide_input" in df else [None] * n_rows
    cache_keys = df["cache_key"].tolist() if "cache_key" in df else [None] * n_rows

    from .epitope_dsl import effective_kind_support

    effective_ks = effective_kind_support(
        df, getattr(topiary_predictor, "kind_support", None)
    )
    src_dep_col = (
        df["source_prediction_mhc_dependence"].tolist()
        if "source_prediction_mhc_dependence" in df.columns
        else [None] * n_rows
    )
    mhc_dep_col = (
        df["mhc_dependence"].tolist()
        if "mhc_dependence" in df.columns
        else [None] * n_rows
    )
    norm_allele_col = [stated_or_blank(a) for a in allele_col]

    surviving_occurrences: set[tuple[Any, Any, Any]] = set()
    min_score = epitope_config.min_epitope_score
    if enforce_min_score:
        for src, pep, off, allele, norm_allele in zip(
            src_col, pep_col, off_col, allele_col, norm_allele_col
        ):
            raw_score = _lookup_group_score(score_map, src, pep, off, allele, norm_allele)
            if raw_score is not None and float(raw_score) >= min_score:
                surviving_occurrences.add((src, pep, off))

    # Deduplicate proteome membership lookups per unique peptide instead of per (allele, predictor) row.
    unique_peptides = dict.fromkeys(pep_col)
    if scored.occurs_in_reference_map is not None:
        occurs_in_ref_map = scored.occurs_in_reference_map
    else:
        assert scored.reference_proteome is not None
        occurs_in_ref_map = {
            pep: scored.reference_proteome.contains(pep) for pep in unique_peptides
        }
    if scored.occurs_in_non_cta_reference_map is not None:
        occurs_in_non_cta_map = scored.occurs_in_non_cta_reference_map
    else:
        assert scored.non_cta_reference_proteome is not None
        occurs_in_non_cta_map = {
            pep: scored.non_cta_reference_proteome.contains(pep) for pep in unique_peptides
        }
    has_var = has_variant(antigen)
    logged_missing_wt: set[str] = set()

    rows = []
    peptide_evidence: dict[tuple[Any, ...], Any] = {}
    num_total = (
        scored.total_prediction_rows
        if scored.total_prediction_rows is not None
        else n_rows
    )
    num_occurs_in_reference = 0
    num_low_scoring = scored.prefiltered_low_scoring_rows
    for (
        src,
        peptide,
        peptide_start_offset,
        peptide_length,
        raw_allele,
        allele,
        raw_kind,
        raw_method,
        raw_version,
        raw_pct,
        raw_val,
        raw_aff,
        raw_score_val,
        raw_ctx,
        peptide_input,
        cache_key,
        raw_src_dep,
        raw_mhc_dep,
    ) in zip(
        src_col,
        pep_col,
        off_col,
        len_col,
        allele_col,
        norm_allele_col,
        kind_col,
        method_col,
        version_col,
        pct_col,
        val_col,
        aff_col,
        score_col,
        ctx_col,
        inputs,
        cache_keys,
        src_dep_col,
        mhc_dep_col,
    ):
        peptide_end_offset = peptide_start_offset + peptide_length

        overlaps_targetable = antigen.interval_is_targetable(
            peptide_start_offset, peptide_end_offset
        )
        overlaps_mutation = has_var and overlaps_targetable

        occurs_in_reference = occurs_in_ref_map[peptide]
        occurs_in_non_cta_reference = occurs_in_non_cta_map[peptide]
        if occurs_in_reference:
            logger.debug("Peptide %s occurs in reference", peptide)
            num_occurs_in_reference += 1

        raw_group_score = _lookup_group_score(
            score_map, src, peptide, peptide_start_offset, raw_allele, allele
        )
        is_allele_free_companion = (
            not allele and (src, peptide, peptide_start_offset) in surviving_occurrences
        )
        if raw_group_score is None:
            if not is_allele_free_companion:
                num_low_scoring += 1
                continue
            epitope_score = 0.0
        else:
            epitope_score = float(raw_group_score)
        if (
            enforce_min_score
            and epitope_score < min_score
            and not is_allele_free_companion
        ):
            num_low_scoring += 1
            continue

        if ms_scoring_attr is not None:
            epitope_score = ms_scoring_attr[(src, peptide, peptide_start_offset)][allele]["baseline"]

        kind = stated_or_blank(raw_kind) or "pMHC_affinity"
        method_name = stated_or_blank(raw_method)
        predictor_version = stated_or_blank(raw_version)

        # Projected groups carry distinct scores but share one original
        # peptide measurement. Preserve that measurement (and WT lookup)
        # with a blank allele, even if filtering removed the first group.
        score_allele = allele
        obs_allele = allele
        keep_observation = True
        if (
            score_allele
            and (src, peptide, peptide_start_offset) in scored.allele_attributions
            and resolved_mhc_dependence(
                kind,
                predictor_name=method_name,
                kind_support=effective_ks,
                mhc_dependence=(
                    mhc_dependence_text(raw_src_dep)
                    or mhc_dependence_text(raw_mhc_dep)
                ),
            )
            == "none"
        ):
            origin = (
                src,
                peptide,
                peptide_start_offset,
                kind,
                method_name,
                predictor_version,
            )
            keep_observation = (
                peptide_evidence.setdefault(origin, score_allele) == score_allele
            )
            obs_allele = ""

        percentile_rank = finite_prediction_value(raw_pct)

        # Resolve WT comparator only when the peptide overlaps the
        # mutation — non-overlapping peptides aren't neoepitopes and
        # don't get a meaningful WT pair.
        wt_pred = None
        if overlaps_mutation and keep_observation:
            wt_key = (peptide, obs_allele, kind, method_name, predictor_version)
            wt_row = wt_predictions_grouped.get(wt_key)
            if wt_row is None:
                if peptide not in logged_missing_wt:
                    logged_missing_wt.add(peptide)
                    wt_peptide = scored.wt_peptides.get(peptide)
                    if wt_peptide is None:
                        if protein_fragment is None:
                            logger.debug(
                                "No inferred WT comparator for explicit assembled "
                                "mutation antigen peptide %s",
                                peptide,
                            )
                        else:
                            logger.debug(
                                "No position-aligned WT comparator for %s: the variant "
                                "shifts reference coordinates across this window",
                                peptide,
                            )
                    elif len(wt_peptide) < scored.min_peptide_length:
                        logger.debug(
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

        prediction_value = finite_prediction_value(raw_val)
        prediction_score = finite_prediction_value(raw_score_val)
        if prediction_score is None and prediction_value is not None:
            raise ValueError("Topiary prediction row is missing a finite score")
        if keep_observation and (
            prediction_value is not None or prediction_score is not None
        ):
            context = (
                raw_ctx
                if isinstance(raw_ctx, Mapping) or hasattr(raw_ctx, "unit")
                else None
            )
            phys_raw = raw_val
            if kind == "pMHC_affinity":
                aff_val = finite_prediction_value(raw_aff)
                if aff_val is not None:
                    phys_raw = aff_val
            mutant_pred = Prediction(
                kind=kind,
                predictor_name=method_name,
                predictor_version=predictor_version,
                allele=obs_allele,
                peptide=peptide,
                value=physical_prediction_value(kind, phys_raw, context),
                score=prediction_score,
                percentile_rank=percentile_rank,
                measurement_context=context,
                peptide_input=coerce_peptide_input(peptide_input) if peptide_input is not None else None,
                cache_key=stated_or_blank(cache_key) or None,
            )
        else:
            mutant_pred = None
        rows.append(
            {
                "peptide": peptide,
                "source": antigen.amino_acids,
                "offset": peptide_start_offset,
                "allele_attributions": scored.allele_attributions.get(
                    (src, peptide, peptide_start_offset),
                    (),
                ),
                "mutant": mutant_pred,
                "wt": wt_pred,
                "source_class": scored.source_class,
                "overlaps_mutation": overlaps_mutation,
                "overlaps_targetable": overlaps_targetable,
                "occurs_in_reference": occurs_in_reference,
                "occurs_in_non_CTA_reference": occurs_in_non_cta_reference,
                "self_reference_match": scored.antigen_self_matches[peptide],
                "allele_score": epitope_score,
                "per_allele_scores": {score_allele: epitope_score}
                if score_allele
                else {},
                "patient_alleles": (score_allele,) if score_allele else (),
            }
        )

    if logged_missing_wt:
        logger.info(
            "%d peptide(s) lacked a position-aligned WT comparator",
            len(logged_missing_wt),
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
    *,
    sample_name: Optional[str] = None,
    window_scope: Optional[str] = None,
    context_source: Optional[str] = None,
    raw_predictions_out: Optional[list[pd.DataFrame]] = None,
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

    raw_predictions_out
        Optional list collecting the native pre-ranking Topiary DataFrame
        produced before Vaxrank filtering, scoring, self-checks, or ranking.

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

    # Run predictions via Topiary's fragment path (common with saved inputs, #1193).
    logger.info(
        "Predicting MHC epitopes for %s (%d aa); this is the slow step of a run",
        source_name,
        len(antigen.amino_acids),
    )
    host_taxon_id = _resolve_host_taxon_id(genome)
    validate_candidate_models(topiary_predictor, host_taxon_id=host_taxon_id)
    use_fragments = predictor_uses_fragment_path(topiary_predictor)
    pred_windows = resolve_prediction_windows(
        antigen,
        genome=genome,
        topiary_predictor=topiary_predictor,
        epitope_config=epitope_config,
    )
    if pred_windows == ():
        logger.info(
            "Skipping MHC prediction for %s (%d aa): all targetable k-mers occur in reference proteome",
            source_name,
            len(antigen.amino_acids),
        )
        return []
    windows_to_run: tuple[tuple[int, int], ...] = (
        pred_windows if pred_windows is not None else ((0, len(antigen.amino_acids)),)
    )
    slice_offset_by_key: dict[str, int] = {}
    full_intervals_by_key: dict[str, str] = {}
    parent_by_key: dict[str, str] = {}
    if pred_windows is not None:
        import json as _json

        full_intervals_json = _json.dumps(
            [(i.start, i.end) for i in antigen.targetable_mask.intervals]
        )
    else:
        full_intervals_json = ""
    try:
        if use_fragments:
            fragments_to_predict = []
            for w_start, w_end in windows_to_run:
                pred_antigen = (
                    antigen.sliced(w_start, w_end)
                    if pred_windows is not None
                    else antigen
                )
                frag_id = (
                    f"{source_name}@+{w_start}"
                    if pred_windows is not None and len(windows_to_run) > 1
                    else None
                )
                fragment = build_prediction_fragment(
                    pred_antigen,
                    protein_fragment=protein_fragment,
                    fragment_id=frag_id,
                    sample_name=sample_name,
                    window_scope=window_scope,
                    context_source=context_source,
                )
                fragments_to_predict.append(fragment)
                if pred_windows is not None:
                    slice_offset_by_key[fragment.fragment_id] = w_start
                    full_intervals_by_key[fragment.fragment_id] = full_intervals_json
                    parent_by_key[fragment.fragment_id] = source_name
            predictions_df = predict_candidate_fragments(
                topiary_predictor,
                fragments_to_predict,
                host_taxon_id=host_taxon_id,
            )
        else:
            named_slices: dict[str, str] = {}
            for w_start, w_end in windows_to_run:
                pred_antigen = (
                    antigen.sliced(w_start, w_end)
                    if pred_windows is not None
                    else antigen
                )
                slice_key = (
                    f"{source_name}@+{w_start}"
                    if pred_windows is not None and len(windows_to_run) > 1
                    else source_name
                )
                named_slices[slice_key] = pred_antigen.amino_acids
                if pred_windows is not None:
                    slice_offset_by_key[slice_key] = w_start
                    full_intervals_by_key[slice_key] = full_intervals_json
                    parent_by_key[slice_key] = source_name
            predictions_df = predict_candidate_sequences(
                topiary_predictor,
                named_slices,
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

    if pred_windows is not None and not predictions_df.empty:
        predictions_df = rebase_windowed_prediction_frame(
            predictions_df,
            slice_offset_by_key,
            full_intervals_by_key,
            parent_by_key,
        )

    if raw_predictions_out is not None and not predictions_df.empty:
        raw_predictions_out.append(predictions_df.copy())

    if use_fragments and not predictions_df.empty:
        predictions_df = predictions_df.copy()
        predictions_df["source_sequence_name"] = source_name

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
    *,
    raw_predictions_out: Optional[list[pd.DataFrame]] = None,
) -> list[list[CandidateEpitope]]:
    """Predict and score candidate epitopes for multiple antigens in batched MHC calls.

    Routes through Topiary's :meth:`~topiary.TopiaryPredictor.predict_from_fragments`
    path (shared with saved inputs) so sample, transcript, ORF, target-interval,
    and RNA-support identity stay intact across distinct fragments while MHCTools
    deduplicates unique peptide/flank inference in a single batch call (#1193),
    followed by one deduplicated ``predict_from_named_peptides`` call for all
    surviving wild-type comparators across the batch.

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
    raw_predictions_out
        Optional list collecting the native pre-ranking Topiary DataFrame
        produced before Vaxrank filtering, scoring, self-checks, or ranking.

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
                sample_name=req.sample_name,
                window_scope=req.window_scope,
                context_source=req.context_source,
                raw_predictions_out=raw_predictions_out,
            )
        ]

    topiary_predictor = resolve_topiary_predictor(mhc_predictor)
    use_fragments = predictor_uses_fragment_path(topiary_predictor)

    resolved_items: list[tuple[EpitopePredictionRequest, VaccineAntigen, str]] = []
    request_batch_keys: list[Optional[str]] = []
    unique_fragments: list[Any] = []
    seen_fragment_keys: set[tuple[Any, str]] = set()
    seq_to_batch_key: dict[tuple[str, tuple[tuple[int, int], ...]], str] = {}
    batch_key_to_seq: dict[str, str] = {}
    slice_offset_by_key: dict[str, int] = {}
    full_intervals_by_key: dict[str, str] = {}
    parent_by_slice_key: dict[str, str] = {}

    import json as _json

    skipped_reference_only = 0
    for req in requests:
        antigen, source_name = resolve_antigen_and_source_name(
            protein_fragment=req.protein_fragment,
            antigen=req.antigen,
        )
        resolved_items.append((req, antigen, source_name))
        pred_windows = resolve_prediction_windows(
            antigen,
            genome=req.genome,
            topiary_predictor=topiary_predictor,
            epitope_config=epitope_config,
        )
        if pred_windows == ():
            skipped_reference_only += 1
            request_batch_keys.append(None)
            logger.info(
                "Skipping MHC prediction for %s (%d aa): all targetable k-mers occur in reference proteome",
                source_name,
                len(antigen.amino_acids),
            )
            continue
        windows_to_run: tuple[tuple[int, int], ...] = (
            pred_windows if pred_windows is not None else ((0, len(antigen.amino_acids)),)
        )
        full_intervals_json = (
            _json.dumps([(i.start, i.end) for i in antigen.targetable_mask.intervals])
            if pred_windows is not None
            else ""
        )
        if use_fragments:
            # Parent key for all slices of this antigen
            base_fragment = build_prediction_fragment(
                antigen if pred_windows is None else antigen.sliced(*windows_to_run[0]),
                protein_fragment=req.protein_fragment,
                sample_name=req.sample_name,
                window_scope=req.window_scope,
                context_source=req.context_source,
            )
            parent_key = base_fragment.fragment_id
            if len(windows_to_run) == 1:
                w_start = windows_to_run[0][0]
                fragment = base_fragment
                fid = parent_key
                if fid in slice_offset_by_key and slice_offset_by_key[fid] != w_start:
                    fragment = build_prediction_fragment(
                        antigen.sliced(*windows_to_run[0]),
                        protein_fragment=req.protein_fragment,
                        fragment_id=f"{fid}@+{w_start}",
                        sample_name=req.sample_name,
                        window_scope=req.window_scope,
                        context_source=req.context_source,
                    )
                    fid = fragment.fragment_id
                dedup_key = (fragment.sample_name, fid)
                if dedup_key not in seen_fragment_keys:
                    seen_fragment_keys.add(dedup_key)
                    unique_fragments.append(fragment)
                batch_key = fid
                if pred_windows is not None:
                    slice_offset_by_key[fid] = w_start
                    full_intervals_by_key[fid] = full_intervals_json
            else:
                batch_key = parent_key
                for w_start, w_end in windows_to_run:
                    slice_fid = f"{parent_key}@+{w_start}"
                    slice_frag = build_prediction_fragment(
                        antigen.sliced(w_start, w_end),
                        protein_fragment=req.protein_fragment,
                        fragment_id=slice_fid,
                        sample_name=req.sample_name,
                        window_scope=req.window_scope,
                        context_source=req.context_source,
                    )
                    dedup_key = (slice_frag.sample_name, slice_fid)
                    if dedup_key not in seen_fragment_keys:
                        seen_fragment_keys.add(dedup_key)
                        unique_fragments.append(slice_frag)
                    slice_offset_by_key[slice_fid] = w_start
                    full_intervals_by_key[slice_fid] = full_intervals_json
                    parent_by_slice_key[slice_fid] = parent_key
            request_batch_keys.append(batch_key)
        else:
            seq_key = (antigen.amino_acids, windows_to_run)
            batch_key = seq_to_batch_key.get(seq_key)
            if batch_key is None:
                batch_key = f"__vaxrank_batch_{len(seq_to_batch_key)}__"
                seq_to_batch_key[seq_key] = batch_key
                if len(windows_to_run) == 1:
                    w_start, w_end = windows_to_run[0]
                    batch_key_to_seq[batch_key] = (
                        antigen.amino_acids[w_start:w_end]
                        if pred_windows is not None
                        else antigen.amino_acids
                    )
                    if pred_windows is not None:
                        slice_offset_by_key[batch_key] = w_start
                        full_intervals_by_key[batch_key] = full_intervals_json
                else:
                    for w_start, w_end in windows_to_run:
                        slice_key = f"{batch_key}@+{w_start}"
                        batch_key_to_seq[slice_key] = antigen.amino_acids[w_start:w_end]
                        slice_offset_by_key[slice_key] = w_start
                        full_intervals_by_key[slice_key] = full_intervals_json
                        parent_by_slice_key[slice_key] = batch_key
            request_batch_keys.append(batch_key)

    if skipped_reference_only == len(resolved_items):
        return [[] for _ in resolved_items]

    unique_seq_count = len({
        antigen.amino_acids
        for (_req, antigen, _src), bk in zip(resolved_items, request_batch_keys)
        if bk is not None
    })
    logger.info(
        "Predicting MHC epitopes in batch for %d antigens (%d unique sequences); "
        "this is the slow step of a run",
        len(resolved_items),
        unique_seq_count,
    )
    distinct_host_taxa = tuple(
        dict.fromkeys(
            taxon
            for req, _antigen, _src in resolved_items
            if (taxon := _resolve_host_taxon_id(req.genome)) is not None
        )
    )
    if not distinct_host_taxa:
        validate_candidate_models(topiary_predictor, host_taxon_id=None)
    else:
        for taxon in distinct_host_taxa:
            validate_candidate_models(topiary_predictor, host_taxon_id=taxon)
    host_taxon_id = distinct_host_taxa[0] if len(distinct_host_taxa) == 1 else None
    t_batch_start = time.monotonic()
    try:
        if use_fragments:
            batch_df = predict_candidate_fragments(
                topiary_predictor,
                unique_fragments,
                host_taxon_id=host_taxon_id,
            )
        else:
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
                sample_name=req.sample_name,
                window_scope=req.window_scope,
                context_source=req.context_source,
                raw_predictions_out=raw_predictions_out,
            )
            for req, antigen, _source_name in resolved_items
        ]
    t_after_predict = time.monotonic()

    if (slice_offset_by_key or parent_by_slice_key) and not batch_df.empty:
        batch_df = rebase_windowed_prediction_frame(
            batch_df,
            slice_offset_by_key,
            full_intervals_by_key,
            parent_by_slice_key,
        )

    if raw_predictions_out is not None and not batch_df.empty:
        raw_predictions_out.append(batch_df.copy())

    shared_annotate = annotate
    if epitope_config.ms_evidence is not None and shared_annotate is None:
        from .ms_lookup import MSLookup

        shared_annotate = MSLookup(epitope_config.ms_evidence)

    scored_items: list[Optional[ScoredPredictionFrame]] = []
    unique_wt_peptides: dict[str, str] = {}

    use_unified_batch_scoring = (
        not batch_df.empty
        and epitope_config.ms_evidence is None
        and shared_annotate is None
        and score_prediction_frame is _DEFAULT_SCORE_PREDICTION_FRAME
    )
    if use_unified_batch_scoring:
        import pandas as pd
        from .allele_validation import parse_prediction_allele, validate_prediction_frame
        from .antigen_origin import source_class as antigen_source_class
        from .epitope_dsl import (
            effective_kind_support,
            resolve_default_methods,
            resolve_default_versions,
            validate_default_methods,
        )

        validate_prediction_frame(
            batch_df,
            "MHC batch output",
            kind_support=getattr(topiary_predictor, "kind_support", None),
        )
        validate_default_methods(epitope_config, batch_df)
        default_methods = resolve_default_methods(epitope_config, batch_df) or None
        default_versions = resolve_default_versions(epitope_config, batch_df) or None
        kind_support = effective_kind_support(
            batch_df, getattr(topiary_predictor, "kind_support", None)
        )
        genotype = tuple(sorted({
            parse_prediction_allele(allele)
            for model in getattr(topiary_predictor, "models", ()) or ()
            for allele in getattr(model, "alleles", ()) or () if allele
        }))
        policy = epitope_config.allele_policy
        group_cols = prediction_group_columns(batch_df)
        batch_attributions = attribute_frame(
            batch_df,
            policy,
            genotype=genotype,
            default_methods=default_methods,
            default_versions=default_versions,
            kind_support=kind_support,
            group_columns=group_cols,
        )
        batch_df = apply_attribution(
            batch_df,
            batch_attributions,
            policy,
            group_columns=group_cols,
            kind_support=kind_support,
        )
        has_selection_policy = epitope_config.selection_policy is not None
        if not has_selection_policy:
            filter_node = build_filter_node(epitope_config)
            if filter_node is not None and not batch_df.empty:
                batch_df = apply_filter(
                    batch_df,
                    filter_node,
                    group_keys=group_cols,
                    default_methods=default_methods,
                    default_versions=default_versions,
                    kind_support=kind_support,
                )

        if batch_df.empty:
            scored_items = [None] * len(resolved_items)
        else:
            # Record per-batch-key pre-threshold counts and length bounds before dropping rejected rows.
            key_total_rows: dict[str, int] = {}
            key_min_len: dict[str, int] = {}
            key_max_len: dict[str, int] = {}
            for bk, pep in zip(
                batch_df["source_sequence_name"].tolist(),
                batch_df["peptide"].tolist(),
            ):
                bk_str = str(bk)
                plen = len(str(pep))
                key_total_rows[bk_str] = key_total_rows.get(bk_str, 0) + 1
                prev_min = key_min_len.get(bk_str)
                if prev_min is None or plen < prev_min:
                    key_min_len[bk_str] = plen
                prev_max = key_max_len.get(bk_str)
                if prev_max is None or plen > prev_max:
                    key_max_len[bk_str] = plen

            # Score once per batch (DSL or selection_policy) and immediately filter to surviving rows
            # before running self-proteome and WT comparator lookups (#1375).
            surviving_by_request: dict[int, tuple[Any, dict[tuple[Any, ...], Any]]] = {}
            if has_selection_policy:
                from .selection_policy import evaluate_frame

                active_items = [
                    (idx, item, bk)
                    for idx, (item, bk) in enumerate(zip(resolved_items, request_batch_keys))
                    if bk is not None
                ]
                layers = partition_unique_source_requests(
                    [item for _, item, _ in active_items],
                    [bk for _, _, bk in active_items],
                )
                # Remap layer indices back to original request indices.
                layers = [
                    [(active_items[local_idx][0], src_name, bk) for local_idx, src_name, bk in layer]
                    for layer in layers
                ]
                grouped_raw: Optional[dict[str, Any]] = None
                for layer in layers:
                    layer_bkeys = [bk for _, _, bk in layer]
                    all_identity = (
                        len(layers) == 1
                        and len(set(layer_bkeys)) == len(layer)
                        and all(src == bk for _, src, bk in layer)
                    )
                    if all_identity:
                        eval_df = batch_df
                    else:
                        if grouped_raw is None:
                            grouped_raw = {
                                str(bk): grp
                                for bk, grp in batch_df.groupby(
                                    "source_sequence_name", sort=False
                                )
                            }
                        parts = []
                        for _idx, src_name, bk in layer:
                            grp = grouped_raw.get(bk)
                            if grp is None or grp.empty:
                                continue
                            part = grp.copy()
                            part["source_sequence_name"] = src_name
                            parts.append(part)
                        if not parts:
                            continue
                        eval_df = (
                            parts[0]
                            if len(parts) == 1
                            else pd.concat(parts, ignore_index=True)
                        )
                    layer_scores = evaluate_frame(
                        eval_df,
                        epitope_config,
                        group_keys=group_cols,
                        kind_support=kind_support,
                        default_methods=default_methods or {},
                        default_versions=default_versions or {},
                    )
                    if policy_evaluations is not None:
                        policy_evaluations.append(layer_scores.attrs["policy_evaluation"])
                    layer_surviving, _tot, _drop = filter_surviving_predictions(
                        eval_df, layer_scores, min_score=None
                    )
                    if layer_surviving.empty:
                        continue
                    layer_score_map = layer_scores.to_dict()
                    surv_groups = {
                        str(sn): grp
                        for sn, grp in layer_surviving.groupby(
                            "source_sequence_name", sort=False
                        )
                    }
                    for req_idx, src_name, _bk in layer:
                        grp = surv_groups.get(src_name)
                        if grp is not None and not grp.empty:
                            surviving_by_request[req_idx] = (grp, layer_score_map)
            else:
                score_node = build_score_node(epitope_config)
                score_ctx = EvalContext(
                    batch_df,
                    group_keys=group_cols,
                    default_methods=default_methods,
                    default_versions=default_versions,
                    kind_support=kind_support,
                )
                batch_score_series = (
                    score_node.eval(score_ctx).reindex(score_ctx.group_index).fillna(0.0)
                )
                surviving_df, _tot, _drop = filter_surviving_predictions(
                    batch_df,
                    batch_score_series,
                    min_score=epitope_config.min_epitope_score,
                )
                grouped_surviving: dict[str, Any] = {}
                if not surviving_df.empty:
                    for bk, grp in surviving_df.groupby("source_sequence_name", sort=False):
                        grouped_surviving[str(bk)] = grp
                batch_score_map = batch_score_series.to_dict()
                for req_idx, bk in enumerate(request_batch_keys):
                    if bk is None:
                        continue
                    grp = grouped_surviving.get(bk)
                    if grp is not None and not grp.empty:
                        surviving_by_request[req_idx] = (grp, batch_score_map)

            # Group surviving unique peptides by (genome_id, germline_id, kind, excluded_genes)
            # so self_reference_matches runs once per distinct self-reference context.
            self_match_groups: dict[tuple[Any, ...], tuple[Any, Any, VaccineAntigen, dict[str, None]]] = {}
            for req_idx, (req, antigen, _source_name) in enumerate(resolved_items):
                surv_entry = surviving_by_request.get(req_idx)
                if surv_entry is None:
                    continue
                grp = surv_entry[0]
                gkey = (
                    id(req.genome),
                    id(req.germline_variants),
                    antigen.kind,
                    antigen.self_reference_excluded_gene_ids,
                )
                entry = self_match_groups.get(gkey)
                if entry is None:
                    entry = (req.genome, req.germline_variants, antigen, {})
                    self_match_groups[gkey] = entry
                for pep in grp["peptide"].tolist():
                    entry[3][pep] = None

            self_match_answers: dict[tuple[Any, ...], Mapping[str, Any]] = {}
            for gkey, (g_obj, germ_obj, rep_antigen, pep_dict) in self_match_groups.items():
                gk = {"germline_variants": germ_obj} if germ_obj is not None else {}
                self_match_answers[gkey] = self_reference_matches(
                    tuple(pep_dict.keys()),
                    rep_antigen,
                    g_obj,
                    **gk,
                )

            attrs_by_key: dict[str, dict[tuple[Any, ...], Any]] = {}
            for attr_key, attr_val in batch_attributions.items():
                bk_str = str(attr_key[0])
                attrs_by_key.setdefault(bk_str, {})[attr_key[1:]] = attr_val

            for req_idx, ((req, antigen, source_name), batch_key) in enumerate(
                zip(resolved_items, request_batch_keys)
            ):
                if batch_key is None:
                    scored_items.append(None)
                    continue
                surv_entry = surviving_by_request.get(req_idx)
                total_rows_for_key = key_total_rows.get(batch_key, 0)
                if surv_entry is None:
                    if total_rows_for_key > 0:
                        logger.info(
                            "%d total peptides: 0 occur in reference, %d failed score threshold",
                            total_rows_for_key,
                            total_rows_for_key,
                        )
                    scored_items.append(None)
                    continue

                grp, active_score_map = surv_entry
                score_lookup_key = source_name if has_selection_policy else batch_key
                item_df = grp.copy()
                item_df["source_sequence_name"] = source_name
                n_kept = len(item_df)
                prefiltered_dropped = max(0, total_rows_for_key - n_kept)

                # Re-key score_series & allele_attributions to source_name
                item_score_dict = {}
                for pep, off, al in zip(
                    item_df["peptide"].tolist(),
                    item_df["peptide_offset"].tolist(),
                    item_df["allele"].tolist(),
                ):
                    norm_al = stated_or_blank(al)
                    raw_s = _lookup_group_score(
                        active_score_map, score_lookup_key, pep, off, al, norm_al
                    )
                    if raw_s is not None:
                        item_score_dict[(source_name, pep, off, norm_al)] = raw_s
                item_score_series = pd.Series(item_score_dict, dtype=float)
                raw_attrs = attrs_by_key.get(batch_key)
                item_attributions = (
                    {(source_name, *rest): val for rest, val in raw_attrs.items()}
                    if raw_attrs
                    else {}
                )

                min_peptide_length = key_min_len[batch_key]
                max_peptide_length = key_max_len[batch_key]
                germline_kwargs = (
                    {"germline_variants": req.germline_variants}
                    if req.germline_variants is not None
                    else {}
                )
                surviving_unique_peptides = tuple(
                    dict.fromkeys(item_df["peptide"].tolist())
                )
                gkey = (
                    id(req.genome),
                    id(req.germline_variants),
                    antigen.kind,
                    antigen.self_reference_excluded_gene_ids,
                )
                (
                    antigen_self_matches,
                    reference_proteome,
                    non_cta_reference_proteome,
                    occurs_in_reference_map,
                    occurs_in_non_cta_reference_map,
                ) = _resolve_reference_membership(
                    surviving_unique_peptides,
                    antigen,
                    req.genome,
                    min_peptide_length=min_peptide_length,
                    max_peptide_length=max_peptide_length,
                    germline_kwargs=germline_kwargs,
                    precomputed_self_matches=self_match_answers[gkey],
                )
                wt_peptides, valid_wt_peptides = _collect_wt_comparators(
                    item_df,
                    antigen=antigen,
                    protein_fragment=req.protein_fragment,
                    comparison_reference=epitope_config.comparison_reference,
                    min_peptide_length=min_peptide_length,
                )
                scored = ScoredPredictionFrame(
                    antigen=antigen,
                    source_name=source_name,
                    source_class=antigen_source_class(antigen),
                    protein_fragment=req.protein_fragment,
                    predictions_df=item_df,
                    allele_attributions=item_attributions,
                    score_series=item_score_series,
                    reference_proteome=reference_proteome,
                    non_cta_reference_proteome=non_cta_reference_proteome,
                    antigen_self_matches=antigen_self_matches,
                    min_peptide_length=min_peptide_length,
                    wt_peptides=wt_peptides,
                    valid_wt_peptides=valid_wt_peptides,
                    occurs_in_reference_map=occurs_in_reference_map,
                    occurs_in_non_cta_reference_map=occurs_in_non_cta_reference_map,
                    total_prediction_rows=total_rows_for_key,
                    prefiltered_low_scoring_rows=prefiltered_dropped,
                )
                scored_items.append(scored)
                for wt_pep in valid_wt_peptides.values():
                    unique_wt_peptides[wt_pep] = wt_pep
    else:
        grouped_frames: dict[str, Any] = {}
        if not batch_df.empty:
            for batch_key, grp in batch_df.groupby("source_sequence_name", sort=False):
                grouped_frames[str(batch_key)] = grp

        for (req, antigen, source_name), batch_key in zip(resolved_items, request_batch_keys):
            if batch_key is None:
                scored_items.append(None)
                continue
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

    t_after_score = time.monotonic()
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
                    stated_or_blank(row.get("allele")),
                    stated_or_blank(row.get("kind")) or "pMHC_affinity",
                    stated_or_blank(row.get("prediction_method_name")),
                    stated_or_blank(row.get("predictor_version")),
                )
                wt_rows_by_wt_seq.setdefault(wt_seq, []).append((suffix, row))

    t_after_wt = time.monotonic()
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
    t_after_assemble = time.monotonic()
    logger.info(
        "Batched MHC prediction phases (%d antigens, %d rows, %d WT peptides): "
        "predict=%.1fs, score+self+wt_collect=%.1fs, wt_predict=%.1fs, assemble=%.1fs",
        len(resolved_items),
        len(batch_df),
        len(unique_wt_peptides),
        t_after_predict - t_batch_start,
        t_after_score - t_after_predict,
        t_after_wt - t_after_score,
        t_after_assemble - t_after_wt,
    )
    return results


_DEFAULT_REFERENCE_PROTEOME = ReferenceProteome
_DEFAULT_SCORE_PREDICTION_FRAME = score_prediction_frame
