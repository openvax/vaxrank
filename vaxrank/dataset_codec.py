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

"""Compact Zstd + ``msgspec.msgpack`` codec for ``vaxrank.epitope_dataset.v2``.

Replaces six bespoke TSV-comment JSON codecs (constant-column lifting,
dictionary-encoded table columns, ``EpitopeFieldArchive``, ``WindowAuditArchive``,
``RNASupportArchive``, and ``shared_selection_graphs``) with one uniform binary
envelope stored in Arrow Parquet schema metadata (or a single ``#`` metadata
header when explicitly writing ``.tsv`` / ``.csv``).
"""

from __future__ import annotations

import base64
from dataclasses import replace
import json
from typing import Any

import msgspec
import numpy as np
import pyarrow as pa
from mhctools import PeptideInput
from mhctools.pred import Prediction
from topiary import TopiaryResult, normalize_python_types

from .allele_validation import validate_prediction_allele
from .candidate_epitope import CandidateEpitope, Peptide
from .epitope_config import EpitopeConfig
from .input_scope import InputProvenance
from .native_serialization import _json_loads, from_native_json, from_native_repr, to_native_json, to_native_repr
from .text_io import DATASET_METADATA_V2
from .vaccine_antigen import SelfReferenceMatch, VaccineAntigen

DATASET_SCHEMA_V2 = "vaxrank.epitope_dataset.v2"
_WIRE_PREFIX = "zstd-msgpack:"


def zstd_compress_msgpack(obj: Any) -> str:
    """Serialize *obj* to ``msgspec.msgpack``, Zstd-compress via PyArrow, and base64-encode."""
    raw = msgspec.msgpack.encode(obj)
    sink = pa.BufferOutputStream()
    with pa.CompressedOutputStream(sink, "zstd") as comp:
        comp.write(raw)
    compressed = sink.getvalue().to_pybytes()
    return _WIRE_PREFIX + base64.b64encode(compressed).decode("ascii")


def zstd_decompress_msgpack(blob: str) -> Any:
    """Decode a ``zstd-msgpack:<base64>`` envelope back to Python primitives."""
    if not isinstance(blob, str) or not blob.startswith(_WIRE_PREFIX):
        raise ValueError("Malformed vaxrank.epitope_dataset.v2 payload")
    compressed = base64.b64decode(blob[len(_WIRE_PREFIX):].encode("ascii"))
    with pa.CompressedInputStream(pa.BufferReader(compressed), "zstd") as comp:
        raw = comp.read()
    return msgspec.msgpack.decode(raw)


def is_dataset_v2_extra(extra: dict[str, Any]) -> bool:
    """Return True when *extra* carries a ``vaxrank.epitope_dataset.v2`` payload."""
    val = extra.get(DATASET_METADATA_V2)
    return isinstance(val, str) and val.startswith(_WIRE_PREFIX)


def prepare_df_for_parquet(df):
    """Normalize Python tuple/set/mixed sequence object columns to strings before Parquet export.

    PyArrow cannot mix list/tuple and scalar strings in one ``object`` column
    (common in pooled direct + external runs) and returns unhashable ``ndarray``
    cells for tuple columns on readback. Stringifying tuple/set/mixed sequence
    columns matches ``TopiaryResult.to_tsv()`` and keeps cells hashable.
    """
    import pandas as pd

    if df.empty:
        return df
    out = None
    for col in df.columns:
        if df[col].dtype != object:
            continue
        values = df[col].tolist()
        has_tuple_or_set = False
        has_list_or_arr = False
        has_scalar = False
        for v in values:
            if v is None:
                continue
            if isinstance(v, (tuple, set, frozenset)):
                has_tuple_or_set = True
            elif isinstance(v, (list, np.ndarray)):
                has_list_or_arr = True
            elif not (isinstance(v, float) and np.isnan(v)):
                has_scalar = True
        if has_tuple_or_set or (has_list_or_arr and has_scalar):
            if out is None:
                out = df.copy()
            out[col] = pd.Series(
                [
                    None
                    if v is None or (isinstance(v, float) and np.isnan(v))
                    else (
                        str(v)
                        if isinstance(v, (tuple, list, set, frozenset, np.ndarray))
                        else v
                    )
                    for v in values
                ],
                index=df.index,
                dtype=object,
            )
    return out if out is not None else df


def _to_scalar(val: Any) -> Any:
    if val is None or isinstance(val, (bool, int, float, str)):
        return val
    if isinstance(val, np.bool_):
        return bool(val)
    if isinstance(val, np.integer):
        return int(val)
    if isinstance(val, np.floating):
        return float(val)
    return normalize_python_types(val)


def _validate_record_rna_support(obj: Any) -> None:
    """Re-verify embedded RNA feature measurements before saving."""
    rna_support = getattr(obj, "rna_support", None)
    if not rna_support:
        return
    from .rna_support import validate_rna_feature_support

    for ev in rna_support:
        measurement = getattr(ev, "measurement", None)
        if measurement is not None:
            validate_rna_feature_support(measurement)


def _deduplicate_record_map(records: dict[str, Any]) -> tuple[list[str], dict[str, int]]:
    """Encode unique native objects once by identity and canonical JSON."""
    pool: list[str] = []
    by_id: dict[int, int] = {}
    by_json: dict[str, int] = {}
    by_bucket: dict[Any, list[tuple[Any, int]]] = {}
    mapping: dict[str, int] = {}
    for key, obj in records.items():
        oid = id(obj)
        idx = by_id.get(oid)
        if idx is None:
            _validate_record_rna_support(obj)
            bkey = (
                type(obj),
                getattr(obj, "amino_acids", None),
                getattr(obj, "gene_name", None),
                getattr(obj, "source_identifier", None),
            )
            for prev_obj, prev_idx in by_bucket.get(bkey, ()):
                if prev_obj == obj:
                    idx = prev_idx
                    break
            if idx is None:
                raw = to_native_json(obj)
                idx = by_json.get(raw)
                if idx is None:
                    idx = len(pool)
                    pool.append(raw)
                    by_json[raw] = idx
                by_bucket.setdefault(bkey, []).append((obj, idx))
            by_id[oid] = idx
        mapping[key] = idx
    return pool, mapping


def _encode_epitopes(epitopes: tuple[CandidateEpitope, ...]) -> dict[str, Any]:
    """Encode ``CandidateEpitope`` records with local string, model-sig, and reference-source tables."""
    strings: list[str] = []
    str_idx: dict[str, int] = {}

    def intern_str(val: str | None) -> int:
        if val is None:
            return -1
        idx = str_idx.get(val)
        if idx is None:
            idx = len(strings)
            strings.append(val)
            str_idx[val] = idx
        return idx

    model_sigs: list[list[Any]] = []
    sig_idx: dict[tuple[Any, ...], int] = {}

    def intern_model_sig(p: Prediction) -> int:
        mc = p.measurement_context
        mc_key = (
            json.dumps(mc, sort_keys=True, separators=(",", ":"))
            if isinstance(mc, (dict, list))
            else mc
        )
        key = (
            p.kind,
            p.predictor_name,
            p.predictor_version,
            p.software_version,
            p.model_name,
            p.weights_version,
            p.weights_sha256,
            mc_key,
        )
        idx = sig_idx.get(key)
        if idx is None:
            idx = len(model_sigs)
            model_sigs.append([
                intern_str(p.kind),
                intern_str(p.predictor_name),
                intern_str(p.predictor_version),
                intern_str(p.software_version),
                intern_str(p.model_name),
                intern_str(p.weights_version),
                intern_str(p.weights_sha256),
                normalize_python_types(mc) if mc is not None else None,
            ])
            sig_idx[key] = idx
        return idx

    def encode_pred_list(preds_nested: dict, parent_seq: str) -> list[list[Any]]:
        out: list[list[Any]] = []
        for by_pred in preds_nested.values():
            for by_ver in by_pred.values():
                for leaf in by_ver.values():
                    for p in leaf:
                        extras: dict[str, Any] | None = None
                        if p.tcr or p.peptide_input is not None or p.cache_key is not None:
                            extras = {}
                            if p.tcr:
                                extras["tcr"] = p.tcr
                            if p.peptide_input is not None:
                                extras["pi"] = to_native_repr(p.peptide_input)
                            if p.cache_key is not None:
                                extras["ck"] = normalize_python_types(p.cache_key)
                        out.append([
                            intern_model_sig(p),
                            intern_str(p.allele),
                            None if p.peptide == parent_seq else p.peptide,
                            _to_scalar(p.score),
                            _to_scalar(p.value),
                            _to_scalar(p.percentile_rank),
                            intern_str(p.n_flank),
                            intern_str(p.c_flank),
                            intern_str(p.source_sequence_name),
                            int(p.offset),
                            extras,
                        ])
        return out

    allele_tuples: list[list[int]] = []
    allele_tuple_idx: dict[tuple[str, ...], int] = {}

    def intern_alleles(alleles: tuple[str, ...]) -> int:
        idx = allele_tuple_idx.get(alleles)
        if idx is None:
            idx = len(allele_tuples)
            allele_tuples.append([intern_str(a) for a in alleles])
            allele_tuple_idx[alleles] = idx
        return idx

    prov_pool: list[str] = []
    prov_by_id: dict[int, int] = {}
    prov_by_json: dict[str, int] = {}

    def intern_prov(prov: InputProvenance | None) -> int:
        if prov is None:
            return -1
        oid = id(prov)
        idx = prov_by_id.get(oid)
        if idx is not None:
            return idx
        raw = to_native_json(prov)
        idx = prov_by_json.get(raw)
        if idx is None:
            idx = len(prov_pool)
            prov_pool.append(raw)
            prov_by_json[raw] = idx
        prov_by_id[oid] = idx
        return idx

    sources_pool: list[Any] = []
    sources_by_id: dict[int, int] = {}
    sources_by_tuple: dict[tuple, int] = {}

    def intern_sources(sources: tuple) -> int:
        if not sources:
            return -1
        oid = id(sources)
        idx = sources_by_id.get(oid)
        if idx is not None:
            return idx
        idx = sources_by_tuple.get(sources)
        if idx is None:
            idx = len(sources_pool)
            sources_pool.append(to_native_repr(sources))
            sources_by_tuple[sources] = idx
        sources_by_id[oid] = idx
        return idx

    attr_pool: list[Any] = []
    attr_by_id: dict[int, int] = {}
    attr_by_json: dict[str, int] = {}

    def intern_attrs(attrs: tuple) -> int:
        if not attrs:
            return -1
        oid = id(attrs)
        idx = attr_by_id.get(oid)
        if idx is not None:
            return idx
        raw_repr = to_native_repr(attrs)
        key = json.dumps(raw_repr, sort_keys=True, separators=(",", ":"))
        idx = attr_by_json.get(key)
        if idx is None:
            idx = len(attr_pool)
            attr_pool.append(raw_repr)
            attr_by_json[key] = idx
        attr_by_id[oid] = idx
        return idx

    ref_match_pool: list[list[Any]] = []
    ref_match_idx: dict[tuple[Any, ...], int] = {}

    def intern_ref_match(match: SelfReferenceMatch | None, ep_seq: str) -> Any:
        if match is None:
            return -1
        s_idx = intern_sources(match.sources)
        key = (
            bool(match.occurs),
            match.antigen_kind,
            match.excluded_gene_ids,
            s_idx,
            bool(match.source_provenance_complete),
            match.genome_release,
            match.reference_sha256,
        )
        idx = ref_match_idx.get(key)
        if idx is None:
            idx = len(ref_match_pool)
            ref_match_pool.append([
                bool(match.occurs),
                intern_str(match.antigen_kind),
                list(match.excluded_gene_ids),
                s_idx,
                bool(match.source_provenance_complete),
                intern_str(match.genome_release),
                intern_str(match.reference_sha256),
            ])
            ref_match_idx[key] = idx
        if match.peptide == ep_seq:
            return idx
        return [idx, match.peptide]

    records: list[list[Any]] = []
    for ep in epitopes:
        # Pack booleans + tri-state overlaps_targetable (0=None, 1=False, 2=True)
        ot_code = 0 if ep.overlaps_targetable is None else (2 if ep.overlaps_targetable else 1)
        flags = (
            (1 if ep.overlaps_mutation else 0)
            | (ot_code << 1)
            | ((1 if ep.occurs_in_reference else 0) << 3)
            | ((1 if ep.occurs_in_non_CTA_reference else 0) << 4)
        )
        comparators_enc: dict[str, list[Any]] | None = None
        if ep.comparators:
            comparators_enc = {}
            for role, comp in ep.comparators.items():
                comparators_enc[role] = [
                    comp.sequence,
                    intern_str(comp.source_sequence),
                    int(comp.offset),
                    intern_str(comp.source_name),
                    intern_str(comp.n_flank),
                    intern_str(comp.c_flank),
                    encode_pred_list(comp.predictions, comp.sequence),
                ]
        extras: dict[str, Any] | None = None
        if ep.input_evidence or ep.ms_scoring or ep.allele_attributions:
            extras = {}
            if ep.input_evidence:
                extras["ie"] = normalize_python_types(list(ep.input_evidence))
            if ep.ms_scoring:
                extras["ms"] = normalize_python_types(ep.ms_scoring)
            if ep.allele_attributions:
                extras["aa"] = intern_attrs(ep.allele_attributions)
        scores_enc = (
            {a: _to_scalar(s) for a, s in ep.per_allele_scores.items()}
            if ep.per_allele_scores
            else None
        )
        records.append([
            ep.sequence,
            intern_str(ep.source_sequence),
            int(ep.offset),
            intern_str(ep.source_name),
            intern_str(ep.n_flank),
            intern_str(ep.c_flank),
            ep.prediction_id,
            intern_str(ep.source_class),
            flags,
            intern_alleles(ep.patient_alleles),
            intern_prov(ep.input_provenance),
            intern_ref_match(ep.self_reference_match, ep.sequence),
            intern_ref_match(ep.host_reference_match, ep.sequence),
            scores_enc,
            encode_pred_list(ep.predictions, ep.sequence),
            comparators_enc,
            extras,
        ])
    return {
        "s": strings,
        "m": model_sigs,
        "a": allele_tuples,
        "p": prov_pool,
        "rs": sources_pool,
        "rm": ref_match_pool,
        "aa": attr_pool,
        "r": records,
    }


def _decode_epitopes(block: dict[str, Any], location: str | None = None) -> tuple[CandidateEpitope, ...]:
    """Decode compact ``v2`` epitope block directly into ``CandidateEpitope`` instances."""
    strings: list[str] = block["s"]
    raw_sigs: list[list[Any]] = block["m"]
    allele_tuples_raw: list[list[int]] = block["a"]
    prov_pool_raw: list[str] = block["p"]
    sources_pool_raw: list[Any] = block["rs"]
    ref_match_pool_raw: list[list[Any]] = block["rm"]
    attr_pool_raw: list[Any] = block.get("aa", [])
    records: list[list[Any]] = block["r"]

    def get_str(idx: int) -> Any:
        return None if idx < 0 else strings[idx]

    model_sigs = [
        (
            strings[sig[0]],
            strings[sig[1]],
            strings[sig[2]],
            strings[sig[3]],
            strings[sig[4]],
            strings[sig[5]],
            strings[sig[6]],
            sig[7],
        )
        for sig in raw_sigs
    ]
    allele_tuples = [tuple(strings[i] for i in row) for row in allele_tuples_raw]
    prov_pool = [from_native_json(raw, InputProvenance) for raw in prov_pool_raw]
    sources_pool = [from_native_repr(raw, tuple) for raw in sources_pool_raw]
    attr_pool = [from_native_repr(raw, tuple) for raw in attr_pool_raw]
    ref_match_templates = [
        (
            bool(row[0]),
            get_str(row[1]),
            tuple(row[2]),
            () if row[3] < 0 else sources_pool[row[3]],
            bool(row[4]),
            get_str(row[5]),
            get_str(row[6]),
        )
        for row in ref_match_pool_raw
    ]
    validated_sig_alleles: set[tuple[int, int]] = set()

    def decode_preds(
        pred_rows: list[list[Any]],
        parent_seq: str,
        pred_location: str | None = None,
    ) -> dict[str, Any]:
        if not pred_rows:
            return {}
        nested: dict[str, dict[str, dict[str, list[Prediction]]]] = {}
        for row in pred_rows:
            sig_idx = row[0]
            allele_idx = row[1]
            kind, pred_name, pred_ver, sw_ver, m_name, w_ver, w_sha, mc = model_sigs[sig_idx]
            allele = "" if allele_idx < 0 else strings[allele_idx]
            pep = parent_seq if row[2] is None else row[2]
            if pred_location is not None:
                pair = (sig_idx, allele_idx)
                if pair not in validated_sig_alleles:
                    validate_prediction_allele(
                        kind,
                        allele,
                        f"{pred_location}, peptide {pep!r}, predictor {pred_name!r}",
                        predictor_name=pred_name,
                    )
                    validated_sig_alleles.add(pair)
            extras = row[10]
            if extras is None:
                pred = Prediction(
                    kind=kind,
                    score=row[3],
                    peptide=pep,
                    allele=allele,
                    n_flank=get_str(row[6]),
                    c_flank=get_str(row[7]),
                    value=row[4],
                    percentile_rank=row[5],
                    source_sequence_name=get_str(row[8]),
                    offset=row[9],
                    predictor_name=pred_name,
                    predictor_version=pred_ver,
                    software_version=sw_ver,
                    model_name=m_name,
                    weights_version=w_ver,
                    weights_sha256=w_sha,
                    measurement_context=mc,
                )
            else:
                pred = Prediction(
                    kind=kind,
                    score=row[3],
                    peptide=pep,
                    allele=allele,
                    tcr=extras.get("tcr", ""),
                    n_flank=get_str(row[6]),
                    c_flank=get_str(row[7]),
                    value=row[4],
                    percentile_rank=row[5],
                    source_sequence_name=get_str(row[8]),
                    offset=row[9],
                    predictor_name=pred_name,
                    predictor_version=pred_ver,
                    software_version=sw_ver,
                    model_name=m_name,
                    weights_version=w_ver,
                    weights_sha256=w_sha,
                    measurement_context=mc,
                    peptide_input=(
                        from_native_repr(extras["pi"], PeptideInput) if "pi" in extras else None
                    ),
                    cache_key=extras.get("ck"),
                )
            by_pred = nested.setdefault(kind, {})
            by_ver = by_pred.setdefault(pred_name, {})
            by_ver.setdefault(pred_ver, []).append(pred)
        return {
            k: {pn: {pv: tuple(leaf) for pv, leaf in bv.items()} for pn, bv in bp.items()}
            for k, bp in nested.items()
        }

    def decode_ref_match(ref_slot: Any, ep_seq: str) -> SelfReferenceMatch | None:
        if ref_slot == -1:
            return None
        if isinstance(ref_slot, int):
            idx, pep = ref_slot, ep_seq
        else:
            idx, pep = ref_slot[0], ref_slot[1]
        occurs, akind, excl, srcs, complete, grel, rsha = ref_match_templates[idx]
        return SelfReferenceMatch(
            peptide=pep,
            occurs=occurs,
            antigen_kind=akind,
            excluded_gene_ids=excl,
            sources=srcs,
            source_provenance_complete=complete,
            genome_release=grel,
            reference_sha256=rsha,
        )

    out: list[CandidateEpitope] = []
    for rec in records:
        seq = rec[0]
        flags = rec[8]
        ot_code = (flags >> 1) & 3
        overlaps_targetable = None if ot_code == 0 else (ot_code == 2)
        comparators_raw = rec[15]
        comparators: dict[str, Peptide] = {}
        if comparators_raw:
            for role, crow in comparators_raw.items():
                comp_loc = f"{location}, comparator {role!r}" if location is not None else None
                comp = object.__new__(Peptide)
                comp.__dict__.update(
                    sequence=crow[0],
                    source_sequence=get_str(crow[1]),
                    offset=crow[2],
                    source_name=get_str(crow[3]),
                    n_flank=get_str(crow[4]),
                    c_flank=get_str(crow[5]),
                    predictions=decode_preds(crow[6], crow[0], comp_loc),
                )
                comparators[role] = comp
        extras = rec[16]
        ep = object.__new__(CandidateEpitope)
        aa_raw = extras["aa"] if extras and "aa" in extras else None
        ep.__dict__.update(
            sequence=seq,
            source_sequence=get_str(rec[1]),
            offset=rec[2],
            source_name=get_str(rec[3]),
            n_flank=get_str(rec[4]),
            c_flank=get_str(rec[5]),
            prediction_id=rec[6],
            source_class=get_str(rec[7]),
            overlaps_mutation=bool(flags & 1),
            overlaps_targetable=overlaps_targetable,
            occurs_in_reference=bool(flags & 8),
            occurs_in_non_CTA_reference=bool(flags & 16),
            patient_alleles=allele_tuples[rec[9]],
            input_provenance=None if rec[10] < 0 else prov_pool[rec[10]],
            self_reference_match=decode_ref_match(rec[11], seq),
            host_reference_match=decode_ref_match(rec[12], seq),
            per_allele_scores=dict(rec[13]) if rec[13] is not None else {},
            predictions=decode_preds(rec[14], seq, location),
            comparators=comparators,
            input_evidence=tuple(extras["ie"]) if extras and "ie" in extras else (),
            ms_scoring=dict(extras["ms"]) if extras and "ms" in extras else {},
            allele_attributions=(
                ()
                if aa_raw is None
                else (attr_pool[aa_raw] if isinstance(aa_raw, int) else from_native_repr(aa_raw, tuple))
            ),
        )
        out.append(ep)
    return tuple(out)


def encode_dataset_v2(dataset: Any, path) -> str:
    """Encode *dataset* into a single Zstd-compressed ``msgspec.msgpack`` wire string."""
    from .native_references import NativeReferences

    antigen_pool, antigen_map = _deduplicate_record_map(dataset.antigens)
    fragment_pool, fragment_map = _deduplicate_record_map(dataset.mutation_fragments)
    ref_container: dict[str, Any] = {
        "epitopes": [],
        "provenance": [to_native_json(p) for p in dataset.provenance],
        "antigens": {str(i): raw for i, raw in enumerate(antigen_pool)},
        "mutation_fragments": {str(i): raw for i, raw in enumerate(fragment_pool)},
        "selection": dataset.selection,
        "construction_reports": dataset.construction_reports,
        "direct_sources": dataset.direct_sources,
    }
    if dataset.host_reference is not None:
        ref_container["host_reference"] = dataset.host_reference
    transformed = NativeReferences(path, dataset.native_references).transform(ref_container)
    antigen_pool_out = [transformed["antigens"][str(i)] for i in range(len(antigen_pool))]
    fragment_pool_out = [
        transformed["mutation_fragments"][str(i)] for i in range(len(fragment_pool))
    ]
    payload: dict[str, Any] = {
        "schema": DATASET_SCHEMA_V2,
        "epitopes_v2": _encode_epitopes(dataset.epitopes),
        "provenance": transformed["provenance"],
        "config": (
            normalize_python_types(msgspec.to_builtins(dataset.config))
            if dataset.config is not None
            else None
        ),
        "antigen_pool": antigen_pool_out,
        "antigen_map": antigen_map,
        "fragment_pool": fragment_pool_out,
        "fragment_map": fragment_map,
        "selection": normalize_python_types(transformed["selection"]),
        "construction_reports": normalize_python_types(transformed["construction_reports"]),
        "direct_sources": normalize_python_types(transformed["direct_sources"]),
        "policy_evidence": dataset.encoded_policy_evaluations(),
    }
    if "host_reference" in transformed:
        payload["host_reference"] = normalize_python_types(transformed["host_reference"])
    return zstd_compress_msgpack(payload)


def decode_dataset_v2(result: TopiaryResult, wire_blob: str, path, dataset_cls):
    """Decode a ``vaxrank.epitope_dataset.v2`` wire string into an ``EpitopeDataset``."""
    from .mutant_protein_fragment import MutantProteinFragment
    from .native_references import NativeReferences

    payload = zstd_decompress_msgpack(wire_blob)
    if not isinstance(payload, dict) or payload.get("schema") != DATASET_SCHEMA_V2:
        raise ValueError("Expected a native Vaxrank v2 epitope dataset")
    antigen_pool_raw: list[str] = payload.get("antigen_pool", [])
    fragment_pool_raw: list[str] = payload.get("fragment_pool", [])
    ref_container: dict[str, Any] = {
        "epitopes": [],
        "provenance": payload.get("provenance", []),
        "antigens": {str(i): raw for i, raw in enumerate(antigen_pool_raw)},
        "mutation_fragments": {str(i): raw for i, raw in enumerate(fragment_pool_raw)},
        "selection": payload.get("selection", {}),
        "construction_reports": payload.get("construction_reports", []),
        "direct_sources": payload.get("direct_sources", []),
    }
    if "host_reference" in payload:
        ref_container["host_reference"] = payload["host_reference"]
    references = NativeReferences(path)
    restored = references.transform(ref_container, decode=True)

    epitopes = _decode_epitopes(payload["epitopes_v2"], location=str(path))

    decoded_antigens = [
        from_native_json(restored["antigens"][str(i)], VaccineAntigen)
        for i in range(len(antigen_pool_raw))
    ]
    decoded_fragments = [
        from_native_json(restored["mutation_fragments"][str(i)], MutantProteinFragment)
        for i in range(len(fragment_pool_raw))
    ]
    antigens = {
        key: decoded_antigens[idx] for key, idx in payload.get("antigen_map", {}).items()
    }
    fragments = {
        key: replace(decoded_fragments[idx])
        for key, idx in payload.get("fragment_map", {}).items()
    }
    for key, fragment in fragments.items():
        antigen = antigens.get(key)
        transcript_ids = tuple(
            sorted({t.id for t in fragment.supporting_reference_transcripts})
        )
        if (
            fragment.supporting_reference_protein_ids is None
            and antigen is not None
            and antigen.transcript_ids == transcript_ids
        ):
            fragments[key] = replace(
                fragment, supporting_reference_protein_ids=antigen.protein_ids
            )
    encoded_policy_evidence = payload.get("policy_evidence", [])
    return dataset_cls(
        result=result,
        epitopes=epitopes,
        provenance=tuple(
            from_native_json(p, InputProvenance) for p in restored["provenance"]
        ),
        config=(
            msgspec.convert(payload["config"], EpitopeConfig)
            if payload.get("config")
            else None
        ),
        antigens=antigens,
        selection=restored["selection"],
        mutation_fragments=fragments,
        construction_reports=restored["construction_reports"],
        direct_sources=restored["direct_sources"],
        _encoded_policy_evaluations=(
            list(encoded_policy_evidence) if encoded_policy_evidence else None
        ),
        native_references=references,
        host_reference=restored.get("host_reference"),
    )


def dataset_v2_summary_payload(wire_blob: str) -> dict[str, Any]:
    """Decode only the metadata envelope of a ``v2`` payload for compare/inspection tools."""
    payload = zstd_decompress_msgpack(wire_blob)
    if not isinstance(payload, dict) or payload.get("schema") != DATASET_SCHEMA_V2:
        raise ValueError("Expected a native Vaxrank v2 epitope dataset")
    return payload


def dataset_v2_target_fields(payload: dict[str, Any], path) -> dict[str, dict[str, Any]]:
    """Read source identity from a ``v2`` payload without indexing a genome."""
    from varcode import StructuralVariant, Variant
    from .native_references import NativeReferences

    references = NativeReferences(path)

    def fragment_fields(fragment):
        variant = from_native_json(
            json.dumps(references.restore_value(fragment["variant"])),
            (Variant, StructuralVariant),
        )
        return {
            "chr": variant.contig,
            "pos": variant.original_start,
            "ref": variant.original_ref,
            "alt": variant.original_alt,
            "source_identifier": variant.short_description,
        }

    def antigen_fields(antigen):
        identifier = antigen.get("source_identifier")
        for name in ("protein_ids", "transcript_ids"):
            if identifier:
                break
            values = antigen.get(name, ())
            if isinstance(values, dict):
                values = values["__value__"]
            identifier = next((value for value in values if value), "")
        return {
            "source_identifier": identifier or antigen.get("gene_id") or antigen.get("kind"),
            "gene_name": antigen.get("gene_name"),
            "source_kind": antigen.get("kind"),
        }

    fields: dict[str, dict[str, Any]] = {}
    ag_pool = [antigen_fields(_json_loads(raw)) for raw in payload.get("antigen_pool", [])]
    for occ, idx in payload.get("antigen_map", {}).items():
        target = fields.setdefault(occ, {})
        for k, v in ag_pool[idx].items():
            if v is not None:
                target[k] = v
    frag_pool = [fragment_fields(_json_loads(raw)) for raw in payload.get("fragment_pool", [])]
    for occ, idx in payload.get("fragment_map", {}).items():
        target = fields.setdefault(occ, {})
        for k, v in frag_pool[idx].items():
            if v is None:
                continue
            if k == "source_identifier" and target.get(k):
                continue
            target[k] = v
    return fields
