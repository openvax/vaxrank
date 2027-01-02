"""Evidence-preserving inputs for the existing epitope scoring pipeline.

Topiary owns the table and its encoding. Native Vaxrank objects supplement it;
they never replace source rows or reconstruct missing biological evidence.
"""

from collections import OrderedDict
from contextlib import contextmanager
from copy import deepcopy
from dataclasses import dataclass, field, replace
import json
import logging
from pathlib import Path
from typing import Any

import pandas as pd
from mhctools.pred import Prediction
from topiary import TopiaryResult, combine_sources, is_stated, read_csv, read_parquet, read_tsv

from .file_digest import file_sha256
from .progress import timed_step
from .rna_support import RNA_BINDINGS, rna_support_bindings
from .allele_validation import validate_peptide_alleles
from .candidate_epitope import CandidateEpitope, Peptide, stated_or_blank
from .dataset_codec import (
    DATASET_SCHEMA_V2,
    dataset_v2_target_fields,
    decode_dataset_v2,
    encode_dataset_v2,
    is_dataset_v2_extra,
    prepare_df_for_parquet,
)
from .epitope_config import EpitopeConfig
from .epitope_dsl import epitopes_to_topiary_df
from .input_scope import InputProvenance
from .legacy_epitope_tsv import (
    DATASET_SCHEMA_V1,
    legacy_v1_target_fields,
    load_legacy_v1_dataset,
    restore_legacy_v1_table_columns,
)
from .native_serialization import from_native_json, to_native_json
from .text_io import (
    DATASET_METADATA,
    DATASET_METADATA_V2,
    is_parquet_file,
    is_parquet_path,
    is_tsv_path,
    native_table_separator,
)
from .vaccine_antigen import VaccineAntigen


DATASET_SCHEMA = DATASET_SCHEMA_V1
ANTIGEN_COLUMN = "vaxrank_antigen_json"
logger = logging.getLogger(__name__)


def read_table(path):
    """Read a normalized prediction table via Topiary's Parquet, TSV, or CSV codec."""
    from .input_scope import normalize_scope_columns

    if is_parquet_file(path):
        result = read_parquet(path)
    else:
        result = (read_tsv if native_table_separator(path) == "\t" else read_csv)(path)
        restore_legacy_v1_table_columns(result)
    normalize_scope_columns(result.df, str(path))
    return result


def _value(row, name, default=None):
    value = row.get(name)
    return value if is_stated(value) else default


def native_target_fields(payload, path):
    """Read source identity from a v2 or legacy v1 payload without indexing a genome."""
    if isinstance(payload, dict) and (
        payload.get("schema") == DATASET_SCHEMA_V2 or "antigen_pool" in payload
    ):
        return dataset_v2_target_fields(payload, path)
    return legacy_v1_target_fields(payload, path)


@dataclass
class EpitopeDataset:
    """Historical evidence plus the native objects that consume it.

    Candidate IDs refer to ``prediction_id`` in the scoring view. Antigens
    are optional, explicitly supplied construction evidence keyed by that ID.
    A missing antigen leaves the candidate available for table-only ranking.
    """

    result: TopiaryResult
    epitopes: tuple[CandidateEpitope, ...] = ()
    provenance: tuple[InputProvenance, ...] = ()
    config: EpitopeConfig | None = None
    antigens: dict[str, VaccineAntigen] = field(default_factory=dict)
    selection: dict = field(default_factory=dict)
    mutation_fragments: dict = field(default_factory=dict)
    construction_reports: list = field(default_factory=list)
    direct_sources: list = field(default_factory=list)
    policy_evaluations: list
    native_references: Any = field(default=None, repr=False, compare=False)
    host_reference: Any = field(default=None, repr=False, compare=False)
    assembly_references: Any = field(default=None, repr=False, compare=False)
    _encoded_policy_evaluations: list[str] | None = field(
        default=None, repr=False, compare=False
    )
    _policy_evaluations: list[Any] = field(
        init=False, repr=False, compare=False
    )
    _mutation_buffer: list[CandidateEpitope] | None = field(
        init=False, repr=False, compare=False, default=None
    )

    def __post_init__(self):
        if not hasattr(self, "_policy_evaluations"):
            # ``policy_evaluations`` was omitted at construction; keep any lazy
            # ``_encoded_policy_evaluations`` payload untouched until read.
            self._policy_evaluations = []
            if self._encoded_policy_evaluations is not None:
                self._encoded_policy_evaluations = list(self._encoded_policy_evaluations)
        else:
            # Explicit ``policy_evaluations`` (including ``dataclasses.replace``)
            # takes precedence over any inherited lazy payload (#1382).
            self._encoded_policy_evaluations = None

    @property
    def policy_evaluations(self) -> list:
        if self._encoded_policy_evaluations is not None:
            from .selection_policy import decode_evaluations

            decoded = decode_evaluations(self._encoded_policy_evaluations)
            self._policy_evaluations = decoded
            self._encoded_policy_evaluations = None
        return self._policy_evaluations

    @policy_evaluations.setter
    def policy_evaluations(self, value) -> None:
        if isinstance(value, property):
            # Default sentinel passed by dataclass __init__ when omitted; leave
            # ``_policy_evaluations`` unset so ``__post_init__`` distinguishes
            # omitted defaults from explicit ``policy_evaluations=[]`` (#1382).
            return
        self._encoded_policy_evaluations = None
        self._policy_evaluations = list(value) if value is not None else []

    def has_policy_evaluations(self) -> bool:
        """Return whether policy evaluations exist without forcing lazy decode."""
        return bool(self._encoded_policy_evaluations or self._policy_evaluations)

    def encoded_policy_evaluations(self) -> list[str]:
        """Return serialized policy evaluations, preserving raw payloads when untouched."""
        if self._encoded_policy_evaluations is not None:
            return list(self._encoded_policy_evaluations)
        if not self._policy_evaluations:
            return []
        from .selection_policy import encode_evaluations

        return encode_evaluations(self._policy_evaluations)

    def policy_evaluation_summaries(self) -> list[dict[str, str]]:
        """Return ``[{name, sha256}, ...]`` summaries without forcing lazy decode when recorded."""
        if self._encoded_policy_evaluations is not None:
            saved = (
                self.selection.get("run_configuration", {}).get("evaluations")
                if isinstance(self.selection, dict)
                else None
            )
            if (
                isinstance(saved, list)
                and len(saved) == len(self._encoded_policy_evaluations)
                and all(
                    isinstance(item, dict)
                    and isinstance(item.get("name"), str)
                    and isinstance(item.get("sha256"), str)
                    for item in saved
                )
            ):
                return [{"name": item["name"], "sha256": item["sha256"]} for item in saved]
        return [
            {"name": evaluation.policy.name, "sha256": evaluation.policy.sha256}
            for evaluation in self.policy_evaluations
        ]

    def copy_with(self, **changes) -> "EpitopeDataset":
        """Shallow-copy this dataset with updated attributes while preserving lazy policy payloads."""
        import copy

        clone = copy.copy(self)
        if clone._encoded_policy_evaluations is not None:
            clone._encoded_policy_evaluations = list(clone._encoded_policy_evaluations)
        for key, value in changes.items():
            setattr(clone, key, value)
        return clone

    @contextmanager
    def batch_mutations(self):
        """Buffer repeated ``add_mutation`` calls to avoid O(N^2) tuple copies."""
        if self._mutation_buffer is not None:
            yield self
            return
        buffer: list[CandidateEpitope] = []
        self._mutation_buffer = buffer
        try:
            yield self
        finally:
            self._mutation_buffer = None
            if buffer:
                self.epitopes = (*self.epitopes, *buffer)

    def add_mutation(self, fragment, epitopes):
        """Capture direct predictions before vaccine windows discard context."""
        if not epitopes:
            return []
        import hashlib
        provenance = self.provenance[0]
        context_id = hashlib.sha256((provenance.input_id + to_native_json(fragment)).encode()).hexdigest()
        antigen = VaccineAntigen.from_mutant_protein_fragment(fragment)
        candidates = []
        for epitope in epitopes:
            identity = 'direct:' + context_id + ':' + str(epitope.offset) + ':' + epitope.sequence
            candidates.append(replace(epitope, prediction_id=identity,
                                      input_provenance=provenance))
            self.mutation_fragments[identity] = fragment
            self.antigens[identity] = antigen
        if self._mutation_buffer is not None:
            self._mutation_buffer.extend(candidates)
        else:
            self.epitopes = (*self.epitopes, *candidates)
        return candidates

    def add_mutations(self, fragment_epitopes):
        """Add many ``(fragment, epitopes)`` pairs with a single tuple append."""
        with self.batch_mutations():
            return [
                self.add_mutation(fragment, epitopes)
                for fragment, epitopes in fragment_epitopes
            ]

    @classmethod
    def from_predictions(cls, epitopes, *, result=None, **kwargs):
        epitopes = tuple(epitopes)
        if result is None:
            frame = epitopes_to_topiary_df(epitopes)
            if frame.empty:
                # Native payloads can exist without prediction leaves. Keep
                # an empty, readable evidence table without inventing rows.
                frame = frame.reindex(columns=[
                    "prediction_id", "peptide", "peptide_offset", "allele", "kind"])
            result = TopiaryResult(frame, form="long")
        provenance = {}
        for epitope in epitopes:
            if epitope.input_provenance is not None:
                p = epitope.input_provenance
                provenance[p.input_id] = p
        return cls(result, epitopes, tuple(provenance.values()), **kwargs)

    @classmethod
    def from_topiary(cls, result, *, label="input", sample_name=None, source_antigens=None):
        """Adapt reported observations; no inferred intervals or admission."""
        if isinstance(result, pd.DataFrame):
            result = TopiaryResult(result)
        if "source_observation_id" not in result.df:
            from .epitope_dsl import result_with_kind_support
            result = combine_sources({label: result_with_kind_support(result)}, sample_name=sample_name)
        from topiary import reconcile_evidence
        result = reconcile_evidence(result)
        # Pandas may represent missing strings as NaN (notably with its
        # string dtype). Native objects use None, while '' stays distinct.
        # Normalize only this consumer view; retain the original table.
        # Strip DataFrame.attrs and group in plain Python so pandas does not
        # deepcopy frame.attrs on every group/column slice.
        frame = result.long_df.astype(object)
        frame.attrs = {}
        frame = frame.where(frame.notna(), None)
        columns = list(frame.columns)
        grouped_records: dict[Any, list[Any]] = {}
        if columns:
            col_lists = [frame[col].tolist() for col in columns]
            obs_idx = columns.index("source_observation_id")
            for row_values in zip(*col_lists):
                identity = row_values[obs_idx]
                if identity is None:
                    continue
                grouped_records.setdefault(identity, []).append(dict(zip(columns, row_values)))
        epitopes, antigens = [], {}
        validated_allele_keys: set[tuple] = set()
        for identity, group_records in grouped_records.items():
            row: Any = group_records[0]
            peptide = _value(row, "peptide")
            if peptide is None:
                continue  # ORF/RNA-only observations remain in the evidence.
            offset = _value(row, "peptide_offset", 0)
            if int(offset) != offset or offset < 0:
                raise ValueError("peptide_offset must be a nonnegative integer")
            source = _value(row, "source_sequence", "")
            if source and source[int(offset):int(offset) + len(peptide)] != peptide:
                raise ValueError("Peptide does not match its stated source_sequence")
            predictions, wt_predictions = [], []
            for record in group_records:
                kind = _value(record, "kind")
                if kind is None:
                    continue
                method = stated_or_blank(record.get("prediction_method_name"))
                version = stated_or_blank(record.get("predictor_version"))
                # The typed table is the lossless authority for partial
                # measurements. A percentile-only quantitative prediction
                # cannot be represented by mhctools.Prediction (#566). Keep
                # its occurrence, allele and rank in result; do not fabricate
                # a quantitative value or score for a native leaf.
                if any(_value(record, name) is not None for name in ('value', 'score')):
                    predictions.append(Prediction(
                        kind=kind, peptide=peptide,
                        allele=stated_or_blank(record.get("candidate_allele")),
                        predictor_name=method, predictor_version=version,
                        value=_value(record, "value"), score=_value(record, "score"),
                        percentile_rank=_value(record, "percentile_rank"),
                        measurement_context=_value(record, "measurement_context"),
                        n_flank=record.get("n_flank"), c_flank=record.get("c_flank")))
                if any(_value(record, 'wt_' + name) is not None
                       for name in ('value', 'score')):
                    wt_predictions.append(Prediction(
                        kind=kind, peptide=_value(record, 'wt_peptide', ''),
                        allele=stated_or_blank(record.get('candidate_allele')),
                        predictor_name=_value(record, 'wt_prediction_method_name',
                                              method),
                        predictor_version=_value(record, 'wt_predictor_version',
                                                 version),
                        value=_value(record, 'wt_value'), score=_value(record, 'wt_score'),
                        percentile_rank=_value(record, 'wt_percentile_rank'),
                        measurement_context=_value(record, 'wt_measurement_context'),
                        n_flank=record.get('wt_n_flank'), c_flank=record.get('wt_c_flank')))
            wt_sequence = _value(row, 'wt_peptide', '')
            comparators = ({'wt': Peptide(sequence=wt_sequence, predictions=tuple(wt_predictions),
                                         n_flank=row.get('wt_n_flank'), c_flank=row.get('wt_c_flank'))}
                           if (wt_sequence or wt_predictions) and wt_sequence != peptide else {})
            candidate = CandidateEpitope(
                sequence=peptide, source_sequence=source, offset=int(offset),
                source_name=_value(row, "source_sequence_name", ""),
                n_flank=row.get("n_flank"), c_flank=row.get("c_flank"),
                prediction_id=identity, predictions=tuple(predictions), comparators=comparators,
                patient_alleles=tuple(sorted({
                    stated_or_blank(rec.get("candidate_allele"))
                    for rec in group_records
                    if stated_or_blank(rec.get("candidate_allele"))
                })),
                source_class=_value(row, "source_class"),
                overlaps_targetable=False)
            validate_peptide_alleles(
                candidate,
                f"Topiary observation {identity}",
                validated_keys=validated_allele_keys,
            )
            payload = _value(row, ANTIGEN_COLUMN)
            antigen = None
            if payload is not None:
                antigen = from_native_json(payload, VaccineAntigen)
            elif source_antigens is not None:
                antigen = source_antigens.get(_value(row, "source_sequence_name"))
            if antigen is not None:
                if antigen.amino_acids[int(offset):int(offset) + len(peptide)] != peptide:
                    raise ValueError("Peptide does not match its supplied VaccineAntigen")
                antigens[identity] = antigen
                from .antigen_origin import has_variant, source_class
                candidate = replace(
                    candidate, source_sequence=antigen.amino_acids,
                    source_class=source_class(antigen),
                    overlaps_mutation=has_variant(antigen) and antigen.interval_is_targetable(
                        int(offset), int(offset) + len(peptide)),
                    overlaps_targetable=antigen.targetable_mask.overlaps(
                        int(offset), int(offset) + len(peptide)))
            epitopes.append(candidate)
        return cls(result, tuple(epitopes), antigens=antigens)

    def consumer_observation_ids(self) -> dict:
        """Map ``source_observation_id`` to consumer ``prediction_id`` without rebuilding ``scoring_frame``."""
        frame = self.result.long_df
        if "source_observation_id" not in frame:
            return {}
        obs = frame["source_observation_id"]
        pred = obs
        if "prediction_id" in frame:
            pred = obs.where(obs.notna(), frame["prediction_id"])
        if "vaxrank_prediction_id" in frame:
            vax_pred = frame["vaxrank_prediction_id"]
            pred = vax_pred.where(vax_pred.notna(), pred)
        return dict(zip(obs.tolist(), pred.tolist()))

    def scoring_frame(self):
        """Make a consumer view without changing original IDs or annotations."""
        frame = self.result.long_df.copy()
        if "source_observation_id" in frame:
            original = frame.get("prediction_id", pd.Series(None, index=frame.index, dtype=object))
            frame["prediction_id"] = frame["source_observation_id"].where(
                frame["source_observation_id"].notna(), original)
        if 'vaxrank_prediction_id' in frame:
            frame['prediction_id'] = frame.vaxrank_prediction_id.where(
                frame.vaxrank_prediction_id.notna(), frame.prediction_id)
        if "peptide_offset" not in frame:
            frame["peptide_offset"] = 0
        else:
            frame["peptide_offset"] = frame["peptide_offset"].fillna(0)
        # The candidate representation uses canonical blank allele identities.
        if "allele" in frame:
            frame["allele"] = frame["allele"].map(stated_or_blank)
            if "candidate_allele" in frame:
                frame["allele"] = frame["candidate_allele"].where(
                    frame["source_observation_id"].notna(), frame["allele"])
        # Consumer-owned fields come from typed construction evidence, never
        # a producer label or peptide sequence match. Original columns remain
        # untouched in result; missing construction evidence stays unknown.
        # Compute per-antigen derived properties once per unique VaccineAntigen
        # object rather than once per epitope key.
        from .antigen_origin import variant_labels
        sorted_rna_names = sorted(RNA_BINDINGS)
        props_by_id: dict[int, tuple[Any, str, Any, tuple[Any, ...]]] = {}
        for antigen in self.antigens.values():
            antigen_id = id(antigen)
            if antigen_id not in props_by_id:
                rna = rna_support_bindings(antigen)
                props_by_id[antigen_id] = (
                    antigen.kind,
                    ';'.join(variant_labels(antigen.origin)),
                    antigen.tumor_specificity.status,
                    tuple(rna[name] for name in sorted_rna_names),
                )
        props_by_key = {key: props_by_id[id(antigen)] for key, antigen in self.antigens.items()}
        pred_ids = frame['prediction_id'].tolist()
        n_rows = len(pred_ids)
        kind_col: list[Any] = [None] * n_rows
        vtypes_col: list[Any] = [None] * n_rows
        status_col: list[Any] = [None] * n_rows
        rna_cols: list[list[Any]] = [[None] * n_rows for _ in sorted_rna_names]
        for row_idx, pid in enumerate(pred_ids):
            entry = props_by_key.get(pid)
            if entry is not None:
                kind_col[row_idx] = entry[0]
                vtypes_col[row_idx] = entry[1]
                status_col[row_idx] = entry[2]
                rna_vals = entry[3]
                for c_idx, val in enumerate(rna_vals):
                    rna_cols[c_idx][row_idx] = val
        frame['vaxrank_antigen_kind'] = kind_col
        frame['vaxrank_variant_types'] = vtypes_col
        frame['vaxrank_admission_status'] = status_col
        for name, col_vals in zip(sorted_rna_names, rna_cols):
            frame[name] = col_vals
        return frame

    def scoring_frames(self):
        """Retain source-local model defaults when several inputs are saved."""
        frame = self.scoring_frame()
        groups = self.selection.get("score_groups")
        if not groups:
            return [frame]
        return [frame.loc[frame.prediction_id.isin(group)].copy() for group in groups]

    def select_representatives(self, duplicates=None):
        """Ask Topiary to select observations from the already scored evidence."""
        from topiary import rank_candidates
        if 'candidate_id' not in self.result.df:
            return None
        saved_reps = self.selection.get('representatives')
        saved_dup = self.selection.get('duplicates')
        if self.config is not None and self.config.selection_policy is not None:
            effective_dup = (
                duplicates
                if duplicates is not None
                else self.config.selection_policy.get('duplicates', 'error')
            )
            if isinstance(saved_reps, list) and saved_dup == effective_dup:
                return {
                    (row['prediction_id'], row['candidate_allele'])
                    for row in saved_reps
                }
            from topiary import select_policy_representatives
            from .selection_policy import combine_evaluations
            consumer_ids = self.consumer_observation_ids()
            evaluation = combine_evaluations(self.policy_evaluations, self.config.selection_policy,
                                             duplicates=duplicates)
            if evaluation is None:
                raise ValueError('Score named policies before selecting representative observations')
            ranked = select_policy_representatives(evaluation)
            self.policy_evaluations = [evaluation]
            self.selection['duplicates'] = evaluation.policy.duplicates
            self.selection['representatives'] = [dict(
                source_observation_id=row.source_observation_id,
                prediction_id=consumer_ids.get(row.source_observation_id, row.source_observation_id),
                candidate_id=row.candidate_id, candidate_allele=row.allele,
                candidate_observations=row.alternative_occurrences,
                representative_reason=row.representative_reason)
                for row in ranked.itertuples()]
            return {(consumer_ids.get(row.source_observation_id, row.source_observation_id), row.allele)
                    for row in ranked.itertuples()}
        policy = duplicates or self.selection.get('duplicates', 'error')
        if policy not in {'error', 'best', 'worst'}:
            raise ValueError("duplicates must be 'error', 'best', or 'worst'")
        if isinstance(saved_reps, list) and saved_dup == policy:
            return {
                (row['prediction_id'], row['candidate_allele'])
                for row in saved_reps
            }
        consumer_ids = self.consumer_observation_ids()
        frame = self.result.long_df
        frame = frame.loc[frame.source_observation_id.notna()].copy()
        scores = {(e.prediction_group_source, allele): score
                  for e in self.epitopes for allele, score in e.per_allele_scores.items()}
        frame['vaxrank_selection_score'] = [
            scores.get((consumer_ids.get(identity, identity), allele))
            for identity, allele in zip(
                frame['source_observation_id'].tolist(),
                frame['candidate_allele'].tolist(),
            )
        ]
        required_fast_columns = {
            'source_label',
            'source_observation_id',
            'candidate_id',
            'candidate_allele',
            'candidate_mhc_class',
            'peptide',
            'allele',
        }
        def _run_rank_candidates(target_frame):
            try:
                return rank_candidates(
                    TopiaryResult(target_frame, metadata=self.result.metadata),
                    'vaxrank_selection_score', duplicates=policy)
            except ValueError as exc:
                if policy != 'error' or 'conflicting scores' not in str(exc).lower():
                    raise
                details = []
                if {'candidate_id', 'candidate_allele', 'source_observation_id', 'vaxrank_selection_score'} <= set(target_frame.columns):
                    for (cand_id, allele), grp in target_frame.groupby(['candidate_id', 'candidate_allele'], dropna=False):
                        vals = pd.to_numeric(grp['vaxrank_selection_score'], errors='coerce')
                        distinct = vals.dropna().unique().tolist()
                        if len(distinct) > 1 or (len(distinct) == 1 and vals.isna().any()):
                            obs_ids = grp['source_observation_id'].astype(str).tolist()
                            score_vals = [None if pd.isna(v) else float(v) for v in vals.tolist()]
                            details.append(
                                f"candidate_id={cand_id!r}, allele={allele!r}, "
                                f"source_observation_ids={obs_ids}, scores={score_vals}"
                            )
                            if len(details) >= 5:
                                break
                suffix = f" Offending observations: {'; '.join(details)}." if details else ""
                raise ValueError(
                    f"Candidate observations have conflicting scores; pass "
                    f"--duplicate-candidates best or --duplicate-candidates worst "
                    f"(or duplicates='best'|'worst' in Python).{suffix}"
                ) from exc

        if required_fast_columns <= set(frame.columns):
            # Vectorize unique-(stratum, candidate_id) rows while delegating
            # duplicated candidates to Topiary's rank_candidates so duplicate
            # conflict/tie handling remains upstream (openvax/topiary#732).
            valid = frame.loc[
                frame['peptide'].map(is_stated).astype(bool)
                & frame['candidate_id'].notna()
            ]
            observation_keys = list(dict.fromkeys([
                'source_observation_id', 'candidate_id', 'allele',
                *(['allele_set'] if 'allele_set' in valid.columns else []),
                'candidate_mhc_class',
            ]))
            deduped = valid.drop_duplicates(observation_keys)
            dup_mask = deduped.duplicated(['candidate_mhc_class', 'candidate_id'], keep=False)
            parts = []
            if dup_mask.any():
                dup_ranked = _run_rank_candidates(deduped.loc[dup_mask].copy())
                parts.append(dup_ranked[[
                    'source_observation_id', 'candidate_id', 'candidate_allele',
                    'candidate_observations', 'candidate_score',
                ]])
            unique = deduped.loc[~dup_mask]
            if not unique.empty:
                unique_out = unique[[
                    'source_observation_id', 'candidate_id', 'candidate_allele',
                ]].copy()
                unique_out['candidate_observations'] = [
                    json.dumps([obs]) for obs in unique['source_observation_id'].tolist()
                ]
                unique_out['candidate_score'] = pd.to_numeric(
                    unique['vaxrank_selection_score'], errors='coerce',
                ).to_numpy()
                parts.append(unique_out)
            if parts:
                ranked = pd.concat(parts, ignore_index=True)
                ranked = ranked.sort_values(
                    'candidate_score', ascending=False, na_position='last', kind='stable',
                ).reset_index(drop=True)
            else:
                ranked = pd.DataFrame(columns=[
                    'source_observation_id', 'candidate_id', 'candidate_allele',
                    'candidate_observations', 'candidate_score',
                ])
        else:
            ranked = _run_rank_candidates(frame)
        self.selection['duplicates'] = policy
        representatives = []
        selected = set()
        for obs_id, cand_id, allele, obs_json in zip(
            ranked['source_observation_id'].tolist(),
            ranked['candidate_id'].tolist(),
            ranked['candidate_allele'].tolist(),
            ranked['candidate_observations'].tolist(),
        ):
            pred_id = consumer_ids.get(obs_id, obs_id)
            representatives.append({
                'source_observation_id': obs_id,
                'candidate_id': cand_id,
                'candidate_allele': allele,
                'candidate_observations': obs_json,
                'prediction_id': pred_id,
            })
            selected.add((pred_id, allele))
        self.selection['representatives'] = representatives
        return selected

    def evidence_views(self):
        """Inspect every retained observation through Topiary's relational views.

        Historical report/direct rows are combined in a separate analysis
        view when they lack Topiary observation identities. Unknown samples
        remain source-local. The saved evidence and scoring policy are untouched.
        """
        from topiary import evidence_views
        frame = self.result.long_df
        identities = frame.get('source_observation_id', pd.Series(None, index=frame.index, dtype=object))
        missing = identities.isna()
        if not missing.any():
            return evidence_views(self.result)
        frames = [frame.loc[~missing].copy()] if (~missing).any() else []
        uncombined = frame.loc[missing].copy()
        uncombined.attrs = {}
        labels = uncombined.get('input_source', pd.Series('native-evidence', index=uncombined.index))
        scopes = {p.input_id: p.scope for p in self.provenance}
        for label, rows in uncombined.groupby(labels, dropna=False, sort=False):
            label = str(label) if is_stated(label) else 'native-evidence'
            scope = scopes.get(label)
            sample = (scope.sample_id or scope.patient_id or label) if scope is not None else label
            # Concatenation adds null combined-identity columns to historical
            # rows. Let Topiary derive them from the actual source, not nulls.
            rows = rows.dropna(axis=1, how='all')
            # The table reader adds a transport filename as `source`. Recorded
            # input scope/labels provide identity; moving a native file cannot.
            rows = rows.drop(columns='source', errors='ignore')
            from .epitope_dsl import result_with_kind_support
            combined = combine_sources({label: result_with_kind_support(rows)}, sample_name=sample)
            frames.append(combined.long_df)
        return evidence_views(TopiaryResult(pd.concat(frames, ignore_index=True),
                                            metadata=self.result.metadata))

    def prediction_subset(self, keys):
        """Keep complete measurements for selected occurrences, without design state.

        Parameters
        ----------
        keys : set of tuple
            Exact (prediction identity, peptide, offset) keys from the ranked report.

        Returns
        -------
        EpitopeDataset
            A prediction-only dataset. Whole-run decisions and assembled products
            would refer to excluded occurrences, so they stay with the original.
        """
        candidates = tuple(e for e in self.epitopes if e.prediction_group_key in keys)
        if {e.prediction_group_key for e in candidates} != keys:
            raise ValueError("Ranked prediction identities disagree with native epitope evidence")
        frame = self.scoring_frame()
        columns = ['prediction_id', 'peptide', 'peptide_offset']
        mask = [key in keys for key in frame[columns].itertuples(index=False, name=None)]
        rows = self.result.long_df.loc[mask].copy()
        selection = {'prediction_subset': True}
        for name in ('source_evidence', 'cancer_context'):
            if name in self.selection:
                selection[name] = self.selection[name]
        if 'score_groups' in self.selection:
            ids = {e.prediction_group_source for e in candidates}
            selection['score_groups'] = [
                kept for group in self.selection['score_groups']
                if (kept := [identity for identity in group if identity in ids])]
        return EpitopeDataset(
            result=TopiaryResult(rows, metadata=deepcopy(self.result.metadata), form='long'),
            epitopes=candidates, provenance=self.provenance, config=self.config,
            selection=selection, native_references=self.native_references,
            host_reference=self.host_reference)

    def save(self, path):
        """Persist evidence via Topiary (Parquet, TSV, or CSV) with Zstd-msgpack v2 metadata."""
        wire_blob = encode_dataset_v2(self, path)
        extra = OrderedDict(self.result.extra)
        extra.pop(DATASET_METADATA, None)
        extra[DATASET_METADATA_V2] = wire_blob
        df_to_write = (
            prepare_df_for_parquet(self.result.df)
            if is_parquet_path(path)
            else self.result.df.copy()
        )
        result = TopiaryResult(df_to_write, metadata=self.result.metadata)
        result.extra = extra
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        if is_parquet_path(path):
            result.to_parquet(path)
        else:
            (result.to_tsv if is_tsv_path(path) else result.to_csv)(path)

    @classmethod
    def load(cls, path):
        result = read_table(path)
        if is_dataset_v2_extra(result.extra):
            wire_blob = result.extra.pop(DATASET_METADATA_V2)
            dataset = decode_dataset_v2(result, wire_blob, path, cls)
        else:
            payload = result.extra.pop(DATASET_METADATA, None)
            if not isinstance(payload, dict) or payload.get("schema") != DATASET_SCHEMA:
                raise ValueError("Expected a native Vaxrank epitope dataset")
            dataset = load_legacy_v1_dataset(result, payload, path, cls)
        if dataset.host_reference is not None:
            for source in dataset.provenance:
                if source.scope.host_reference_sha256 != dataset.host_reference.identity:
                    raise ValueError('Native provenance disagrees with its host reference')
                dataset.host_reference.validate(source.scope)
            for candidate in dataset.epitopes:
                host_match = candidate.host_reference_match or candidate.self_reference_match
                if (candidate.input_provenance is None
                        or candidate.input_provenance.scope.host_reference_sha256 != dataset.host_reference.identity
                        or host_match is None
                        or host_match.reference_sha256 != dataset.host_reference.identity):
                    raise ValueError('Native candidate disagrees with its host reference')
        elif any(p.scope.host_reference_sha256 is not None for p in dataset.provenance):
            raise ValueError('Native evidence is missing its declared host reference')
        from .patient_background import validate_native_comparisons
        validate_native_comparisons(dataset)
        return dataset

    def prediction_provenance(self) -> dict[str, dict[str, Any]]:
        """Return deduplicated ``{prediction_id: payload}`` provenance for saved external records."""
        from .external_prediction import external_prediction_provenance
        from .external_report import ExternalRecord

        keys = [
            from_native_json(r, ExternalRecord).key
            for saved in self.construction_reports
            for r in saved['records']
        ]
        return external_prediction_provenance(keys)

    def index_native_references(self):
        """Prepare bundled local annotation indexes without acquiring data."""
        if self.native_references is not None:
            self.native_references.index()

    def report_frame(self):
        """Report each occurrence/allele once; retain full evidence for scoring."""
        scoring = self.scoring_frame()
        if scoring.empty:
            return scoring
        alleles = {e.prediction_group_source: e.patient_alleles or ('',)
                   for e in self.epitopes}
        frame = scoring.loc[scoring.prediction_id.isin(alleles)].copy()
        # Shared allele-free processing rows are evidence for these candidates,
        # not extra peptide/allele report observations. The full scoring frame
        # and native result keep every measurement kind and predictor row.
        distinct_allele_sets = set(alleles.values())
        if len(distinct_allele_sets) == 1:
            (common_alleles,) = distinct_allele_sets
            frame = frame.loc[frame['allele'].isin(common_alleles)]
        else:
            allele_sets = {key: frozenset(vals) for key, vals in alleles.items()}
            frame = frame.loc[[
                allele in allele_sets[pid]
                for pid, allele in zip(
                    frame['prediction_id'].tolist(),
                    frame['allele'].tolist(),
                )
            ]]
        frame = frame.drop_duplicates(['prediction_id', 'peptide', 'peptide_offset', 'allele'])
        frame["Prediction identity"] = frame.prediction_id
        frame["Peptide offset"] = frame.peptide_offset
        frame["Mutant peptide sequence"] = frame.peptide
        frame["Allele"] = frame.allele
        if any(e.comparison_evidence is not None for e in self.epitopes):
            from .epitope_io import neoepitope_comparison_row
            candidates = {e.prediction_group_key: e for e in self.epitopes}
            comparison_rows = [
                neoepitope_comparison_row(
                    candidates[(pid, pep, off)], allele, method, version
                )
                for pid, pep, off, allele, method, version in zip(
                    frame['prediction_id'].tolist(),
                    frame['peptide'].tolist(),
                    frame['peptide_offset'].tolist(),
                    frame['allele'].tolist(),
                    frame['prediction_method_name'].tolist(),
                    frame['predictor_version'].tolist(),
                )
            ]
            comparisons = pd.DataFrame(comparison_rows, index=frame.index)
            for name in comparisons:
                frame[name] = comparisons[name]
        from .external_report import ExternalRecord
        adapter_ids = set()
        for saved in self.construction_reports:
            for r in saved['records']:
                key = from_native_json(r, ExternalRecord).key
                adapter_ids.add(key.identifier)
                adapter_ids.add(key.legacy_identifier)
        limitation_by_antigen_id: dict[int, str] = {}
        limitation_map: dict[str, str] = {}
        for key, antigen in self.antigens.items():
            if key in adapter_ids:
                limitation_map[key] = "source adapter evaluates construction evidence"
                continue
            aid = id(antigen)
            status = limitation_by_antigen_id.get(aid)
            if status is None:
                decision = antigen.tumor_specificity
                status = ""
                if not decision.admits_construct:
                    status = "antigen held out by tumor-specificity evidence"
                    if decision.rationale_code:
                        status += f" ({decision.rationale_code})"
                limitation_by_antigen_id[aid] = status
            limitation_map[key] = status
        for key in adapter_ids:
            limitation_map[key] = "source adapter evaluates construction evidence"
        frame["Construction limitation"] = [
            limitation_map.get(pid, "missing antigen construction evidence")
            for pid in frame.prediction_id.tolist()
        ]
        frame.attrs = {"topiary_df": scoring}
        return frame


def read_epitope_report(
    path, *, source_format, scope_declarations=None, include_report_frame=True, **_
):
    """Format adapters produce the same report consumed by existing inputs."""
    from .epitope_io import load_predictions
    from .external_report import ExternalReport

    if source_format == "epitopes":
        from .text_io import open_text_auto

        if is_parquet_file(path):
            enriched = True
        else:
            with open_text_auto(path) as stream:
                enriched = stream.readline().startswith("#")
        dataset = (EpitopeDataset.load(path) if enriched else
                   EpitopeDataset.from_predictions(load_predictions(path)))
        if not enriched and not dataset.epitopes:
            raise ValueError("External inputs contain no candidate peptides to score; "
                             "empty replay requires a native epitope dataset")
        if not enriched and any(e.per_allele_scores for e in dataset.epitopes):
            # Older native files retained results but not the expression or
            # annotations that produced them. Expose those results to the
            # same DSL; an explicit new config can still score predictions.
            scores = {(e.prediction_group_source, e.sequence, e.offset, allele): score
                      for e in dataset.epitopes for allele, score in e.per_allele_scores.items()}
            frame = dataset.result.df
            frame['vaxrank_saved_score'] = [scores.get(key) for key in frame[[
                'prediction_id', 'peptide', 'peptide_offset', 'allele'
            ]].itertuples(index=False, name=None)]
            dataset.config = EpitopeConfig(
                score_expr='vaxrank_saved_score',
                filter_expr='vaxrank_saved_score == vaxrank_saved_score')
    else:
        import hashlib
        from .input_scope import combine_scopes, report_declarations, scope_from_mapping, scope_dict
        identity = "topiary:" + file_sha256(path)
        result = read_table(path)
        producer_scope, _ = report_declarations(path, source_format, frame=result.df)
        scope = combine_scopes(producer_scope, scope_from_mapping(
            scope_declarations or {}, str(path)), str(path))
        label = identity + ':' + hashlib.sha256(
            json.dumps(scope_dict(scope), sort_keys=True).encode()).hexdigest()
        dataset = EpitopeDataset.from_topiary(
            result, label=label, sample_name=scope.patient_id or label)
        for antigen in dataset.antigens.values():
            antigen.validate_evidence_sample(scope.sample_id)
    report_df = dataset.report_frame() if include_report_frame else pd.DataFrame()
    return ExternalReport(source_format, str(path),
                          report_df=report_df,
                          epitopes=dataset.epitopes, dataset=dataset)


def filter_epitopes_to_representatives(epitopes, selected, generalized_ids):
    """Restrict generalized epitopes to selected ``(source, allele)`` pairs.

    An epitope belonging to ``generalized_ids`` (deduplicated across merged
    sources) keeps only the alleles chosen in ``selected``. If every allele for
    that epitope was deselected, the epitope is dropped so downstream ranking
    never scores an empty ``per_allele_scores`` dict.
    """
    if selected is None:
        return list(epitopes)
    filtered = []
    for epitope in epitopes:
        source_id = epitope.prediction_group_source
        if source_id in generalized_ids:
            kept_scores = {
                allele: score
                for allele, score in epitope.per_allele_scores.items()
                if (source_id, allele) in selected
            }
            if not kept_scores:
                continue
            epitope = replace(epitope, per_allele_scores=kept_scores)
        filtered.append(epitope)
    return filtered


def dataset_ranking_result(report, epitopes, genome=None, options=None):
    """Use explicit antigen evidence with the existing construct consumer."""
    from .external_input import (
        ExternalConstructOptions, ExternalVariantEntry,
        source_agnostic_construct_options, summarize_external_entries,
    )
    from .vaccine_peptide import VaccinePeptide

    dataset = report.dataset
    from .core_logic import (
        select_vaccine_peptides_by_reading_frame,
        vaccine_peptides_from_epitopes,
    )
    from .external_report import ExternalReport, ExternalRecord
    from .external_input import lens_ranking_result, pvacseq_ranking_result

    if options is None:
        options = ExternalConstructOptions()
    source_options = source_agnostic_construct_options(options)
    entries: list[ExternalVariantEntry] = []
    excluded_sources: list[dict[str, Any]] = []
    representatives = dataset.selection.get('representatives')
    selected = (set((r.get('prediction_id', r['source_observation_id']), r['candidate_allele'])
                    for r in representatives)
                if representatives is not None else dataset.select_representatives())
    if 'source_observation_id' in dataset.result.df:
        consumer_ids = dataset.consumer_observation_ids()
        generalized_ids = {
            consumer_ids[obs_id]
            for obs_id in dataset.result.long_df['source_observation_id'].dropna().tolist()
            if pd.notna(consumer_ids.get(obs_id))
        }
    else:
        generalized_ids = set()
    # Saved source records re-enter their existing occurrence-selection
    # adapters, retaining the original IDs and evidence without a file reread.
    source_ids = set()
    for saved in dataset.construction_reports:
        records = tuple(from_native_json(r, ExternalRecord) for r in saved['records'])
        ids = set()
        for r in records:
            ids.add(r.key.identifier)
            ids.add(r.key.legacy_identifier)
        source_ids.update(ids)
        report_source = ExternalReport(
            saved['source_format'], saved['path'], records=records,
            rows=tuple(from_native_json(saved['rows'], list)))
        ranker = {'lens': lens_ranking_result, 'pvacseq': pvacseq_ranking_result}[saved['source_format']]
        source_genome = genome
        if source_genome is None and saved.get('genome') is not None:
            from pyensembl import Genome, EnsemblRelease
            from varcode.genome import Genome as VarcodeGenome
            source_genome = from_native_json(saved['genome'], (Genome, EnsemblRelease, VarcodeGenome))
        saved_epitopes = filter_epitopes_to_representatives(
            [e for e in epitopes if e.prediction_group_source in ids],
            selected,
            generalized_ids,
        )
        outcome = ranker(report_source, saved_epitopes,
                         genome=source_genome, options=options)
        entries.extend(outcome.entries)
        excluded_sources.extend(outcome.excluded_sources)
    from varcode import Variant, StructuralVariant
    for source in dataset.direct_sources:
        properties = source['properties']
        entries.append(ExternalVariantEntry(
            variant=from_native_json(source['variant'], (Variant, StructuralVariant)),
            resolved_protein_context=properties['is_coding_nonsynonymous'],
            has_rna_support=properties['rna_support'], dna_vaf=properties['dna_vaf']))
    mutation_groups = {}
    groups = {}
    group_id_by_obj_id: dict[int, int] = {}
    bucket_entries: dict[Any, list[tuple[Any, int]]] = {}
    next_group_id = 0

    def _object_group_id(obj) -> int:
        nonlocal next_group_id
        if obj is None:
            return -1
        oid = id(obj)
        gid = group_id_by_obj_id.get(oid)
        if gid is not None:
            return gid
        bkey = (
            type(obj),
            getattr(obj, "amino_acids", None),
            getattr(obj, "gene_name", None),
            getattr(obj, "source_identifier", None),
        )
        for prev_obj, prev_gid in bucket_entries.get(bkey, ()):
            if prev_obj == obj:
                group_id_by_obj_id[oid] = prev_gid
                return prev_gid
        gid = next_group_id
        next_group_id += 1
        bucket_entries.setdefault(bkey, []).append((obj, gid))
        group_id_by_obj_id[oid] = gid
        return gid

    for epitope in epitopes:
        key = epitope.prediction_group_source
        if key in source_ids:
            continue
        if selected is not None and key in generalized_ids:
            scores = {a: s for a, s in epitope.per_allele_scores.items() if (key, a) in selected}
            if not scores:
                continue
            epitope = replace(epitope, per_allele_scores=scores)
        fragment = dataset.mutation_fragments.get(key)
        antigen = dataset.antigens.get(key)
        if antigen is not None and not antigen.tumor_specificity.admits_construct:
            continue
        if fragment is not None:
            identity = (
                epitope.input_provenance.input_id if epitope.input_provenance else '',
                _object_group_id(fragment),
                _object_group_id(antigen),
            )
            mutation_groups.setdefault(identity, (fragment, antigen, []))[2].append(epitope)
            continue
        if antigen is None:
            continue
        identity = _object_group_id(antigen)
        groups.setdefault(identity, (antigen, []))[1].append(epitope)
    shared_policy = (
        options.vaccine_config.shared_sequence_rna_policy
        if options.vaccine_config is not None
        else 'source'
    )
    pending_entries = []
    mutation_entries_by_key: dict[tuple[str, Any], dict[str, Any]] = {}
    if mutation_groups:
        with timed_step(
            logger,
            "Selecting vaccine windows across %d mutation source(s)",
            "Selected vaccine windows across %d mutation source(s) in %.0fs",
            len(mutation_groups),
        ):
            for (input_id, _frag_json, _antigen_json), (fragment, antigen, candidates) in mutation_groups.items():
                vaccines = vaccine_peptides_from_epitopes(
                    fragment.variant, fragment, candidates, epitope_config=dataset.config, antigen=antigen,
                    vaccine_config=options.vaccine_config,
                    vaccine_peptide_length=options.vaccine_peptide_length,
                    num_target_epitopes_to_keep=(options.num_target_epitopes_to_keep
                                                if options.num_target_epitopes_to_keep is not None else 1000),
                    manufacturability_config=options.manufacturability_config)
                group_key = (input_id, fragment.variant)
                bucket = mutation_entries_by_key.get(group_key)
                if bucket is None:
                    mutation_entries_by_key[group_key] = {
                        "variant": fragment.variant,
                        "peptide_lists": [vaccines],
                        "has_rna": bool(fragment.n_rna_alt),
                        "dna_vaf": fragment.dna_vaf,
                    }
                else:
                    bucket["peptide_lists"].append(vaccines)
                    bucket["has_rna"] = bool(bucket["has_rna"] or fragment.n_rna_alt)
                    if bucket["dna_vaf"] is None and fragment.dna_vaf is not None:
                        bucket["dna_vaf"] = fragment.dna_vaf
    for bucket in mutation_entries_by_key.values():
        frame_lists = select_vaccine_peptides_by_reading_frame(
            bucket["peptide_lists"],
            vaccine_config=options.vaccine_config,
            max_vaccine_peptides_per_variant=(
                options.vaccine_config.max_vaccine_peptides_per_variant
                if options.vaccine_config is not None
                else 1
            ),
            require_target_epitopes=options.require_target_epitopes_in_variant,
        )
        if not frame_lists:
            pending_entries.append(ExternalVariantEntry(
                variant=bucket["variant"], vaccine_peptide=None,
                vaccine_peptides=(),
                resolved_protein_context=True, has_rna_support=bool(bucket["has_rna"]),
                dna_vaf=bucket["dna_vaf"]))
            continue
        for merged in frame_lists:
            pending_entries.append(ExternalVariantEntry(
                variant=bucket["variant"], vaccine_peptide=merged[0] if merged else None,
                vaccine_peptides=tuple(merged),
                resolved_protein_context=True, has_rna_support=bool(bucket["has_rna"]),
                dna_vaf=bucket["dna_vaf"]))
    options = source_options
    raw_antigen_groups = [
        (
            antigen,
            [
                VaccinePeptide(
                    antigen=antigen, epitopes=candidates,
                    num_target_epitopes_to_keep=options.num_target_epitopes_to_keep,
                    combined_score_expr=options.combined_score_expr,
                    ranking_rules=options.ranking_rules,
                    manufacturability_thresholds=options.manufacturability_thresholds,
                    manufacturability_rules=options.manufacturability_rules,
                    manufacturability_process_profile=options.manufacturability_process_profile,
                )
            ],
        )
        for antigen, candidates in groups.values()
    ]
    if (
        options.vaccine_config is not None
        and options.vaccine_config.max_windows_per_antigen_source is not None
        and raw_antigen_groups
    ):
        # Window-scoped RNA is intentionally unavailable for the unsliced
        # parent. Select concrete windows across all antigen sources together
        # before ranking source contexts so within-library shared-sequence RNA
        # unions observe all matching candidate windows.
        from .window_selection import optimize_antigen_windows
        with timed_step(
            logger,
            "Selecting vaccine windows across %d non-mutation antigen source(s)",
            "Selected vaccine windows across %d non-mutation antigen source(s) in %.0fs",
            len(raw_antigen_groups),
        ):
            selected_by_id = {
                id(src): vps
                for src, vps in optimize_antigen_windows(raw_antigen_groups, options.vaccine_config)
            }
        antigen_groups = [(antigen, selected_by_id.get(id(antigen), [])) for antigen, _ in raw_antigen_groups]
    else:
        antigen_groups = raw_antigen_groups
    for antigen, vaccines in antigen_groups:
        pending_entries.append(ExternalVariantEntry(
            source=antigen, vaccine_peptides=tuple(vaccines),
            vaccine_peptide=vaccines[0] if vaccines else None, resolved_protein_context=True))
    if shared_policy != 'source' and pending_entries:
        from .shared_sequence_rna import attach_shared_sequence_rna_to_groups
        updated_groups = attach_shared_sequence_rna_to_groups(
            [(idx, list(entry.vaccine_peptides)) for idx, entry in enumerate(pending_entries)],
            policy=shared_policy,
        )
        pending_entries = [
            replace(
                entry,
                vaccine_peptides=tuple(vps),
                vaccine_peptide=vps[0] if vps else None,
            )
            for entry, (_, vps) in zip(pending_entries, updated_groups)
        ]
    entries.extend(pending_entries)
    return summarize_external_entries(
        entries,
        source_name=report.source_format,
        require_target_epitopes=options.require_target_epitopes_in_variant,
        excluded_sources=excluded_sources,
    )
