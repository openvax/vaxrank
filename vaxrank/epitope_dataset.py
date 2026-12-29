"""Evidence-preserving inputs for the existing epitope scoring pipeline.

Topiary owns the table and its encoding. Native Vaxrank objects supplement it;
they never replace source rows or reconstruct missing biological evidence.
"""

from collections import OrderedDict
from contextlib import contextmanager
from copy import deepcopy
from dataclasses import dataclass, field, replace
import json
import math
from pathlib import Path
from typing import Any

import msgspec
import numpy as np
import pandas as pd
from mhctools.pred import Prediction
from topiary import TopiaryResult, combine_sources, is_stated, read_csv, read_tsv

from .file_digest import file_sha256, is_sha256_digest
from .rna_support import (
    RNA_BINDINGS, RNASupportArchive, _canonical_json, _sha256,
    rna_support_bindings,
)
from .allele_validation import validate_peptide_alleles
from .candidate_epitope import CandidateEpitope, Peptide, stated_or_blank
from .epitope_config import EpitopeConfig
from .epitope_dsl import epitopes_to_topiary_df
from .input_scope import InputProvenance
from .native_references import SHARED_RECORD_FIELD, is_shared_record_ref
from .native_serialization import (
    EpitopeFieldArchive,
    WindowAuditArchive,
    _json_loads,
    from_native_json,
    to_native_json,
)
from .text_io import DATASET_METADATA, is_tsv_path, native_table_separator
from .vaccine_antigen import VaccineAntigen


DATASET_SCHEMA = "vaxrank.epitope_dataset.v1"
ANTIGEN_COLUMN = "vaxrank_antigen_json"
CONSTANT_COLUMNS_FIELD = "constant_table_columns"
CONSTANT_COLUMN_ORDER_FIELD = "constant_table_column_order"
SHARED_TABLE_COLUMNS_FIELD = "shared_table_column_values"
SHARED_SELECTION_GRAPHS_FIELD = "shared_selection_graphs"

# Heavy per-row provenance/context columns that are constant or very low
# cardinality across a saved dataset (for example 2.0 KB ``input_provenance_json``
# with 1-2 unique values across 475k rows = ~1 GB). Constant columns are lifted
# completely into metadata; low-cardinality heavy columns (<=64 unique values)
# are dictionary-encoded with compact integer codes and transparently restored
# by ``read_table`` / ``EpitopeDataset.load`` (#1346).
#
# Keep ``"source"`` physical in the table (#1385): Topiary automatically
# populates ``df["source"] = Path(path).name`` whenever a file lacks a physical
# ``source`` column, so lifting ``"source"`` into metadata would make direct
# ``topiary.read_tsv`` / ``read_csv`` readers replace it with the filename.
_CONSTANT_TABLE_CANDIDATE_COLUMNS = frozenset({
    "input_provenance_json",
    "input_path",
    "input_mhc_alleles",
    "input_observed_mhc_alleles",
    "input_source",
    "source_label",
    "measurement_context",
    "proxy_expression_source",
    "source_predictor_version",
    "predictor_version",
    "sequence_source",
    "input_reference_assembly",
    "input_annotation",
    "input_patient_id",
    "input_sample_id",
    "input_host_taxon_id",
    "input_mhc_species",
    "input_host_reference_sha256",
    "input_rna_evidence_extent",
})
_MAX_DICT_CARDINALITY = 64
_MIN_DICT_AVG_CHARS = 16


def _extract_constant_table_columns(
    df: pd.DataFrame,
) -> tuple[pd.DataFrame, dict[str, Any], dict[str, list[Any]], list[str]]:
    """Lift constant and low-cardinality heavy provenance/context columns into metadata (#1346)."""
    if len(df) < 2:
        return df, {}, {}, []
    constant_cols: dict[str, Any] = {}
    shared_cols: dict[str, list[Any]] = {}
    encoded_series: dict[str, list[int]] = {}
    for col in df.columns:
        if col not in _CONSTANT_TABLE_CANDIDATE_COLUMNS:
            continue
        series = df[col]
        first = series.iloc[0]
        # Fast vectorized check for constant string/scalar/null columns first.
        # Keep boolean and numeric dtypes separate so mixed [True, 1] object
        # columns never collapse through Python's True == 1 equality.
        if isinstance(first, str) and (series == first).fillna(False).all():
            constant_cols[col] = first
            continue
        if pd.api.types.is_scalar(first) and pd.isna(first) and series.isna().all():
            constant_cols[col] = None
            continue
        is_bool_dtype = pd.api.types.is_bool_dtype(series.dtype)
        if (
            isinstance(first, (bool, np.bool_))
            and is_bool_dtype
            and (series == first).fillna(False).all()
        ):
            constant_cols[col] = bool(first)
            continue
        if (
            isinstance(first, (int, float, np.integer, np.floating))
            and not isinstance(first, (bool, np.bool_))
            and pd.api.types.is_numeric_dtype(series.dtype)
            and not is_bool_dtype
            and not pd.isna(first)
            and (series == first).fillna(False).all()
        ):
            constant_cols[col] = first.item() if hasattr(first, "item") else first
            continue

        # Bounded low-cardinality scan (stops immediately once > _MAX_DICT_CARDINALITY unique values).
        palette: list[Any] = []
        key_to_idx: dict[Any, int] = {}
        id_to_idx: dict[int, tuple[Any, int]] = {}
        codes: list[int] = []
        too_many = False
        has_unserializable = False
        for val in series:
            if isinstance(val, (dict, list)):
                cached = id_to_idx.get(id(val))
                if cached is not None and cached[0] is val:
                    codes.append(cached[1])
                    continue
                try:
                    k: Any = ("json", json.dumps(val, sort_keys=True, separators=(",", ":")))
                except (TypeError, ValueError):
                    has_unserializable = True
                    break
                idx = key_to_idx.get(k)
                if idx is None:
                    if len(palette) >= _MAX_DICT_CARDINALITY:
                        too_many = True
                        break
                    idx = len(palette)
                    key_to_idx[k] = idx
                    palette.append(deepcopy(val))
                id_to_idx[id(val)] = (val, idx)
                codes.append(idx)
            else:
                if val is None or (pd.api.types.is_scalar(val) and pd.isna(val)):
                    norm_val: Any = None
                    k = ("null", None)
                elif isinstance(val, str):
                    norm_val = val
                    k = ("str", val)
                elif isinstance(val, (bool, int, float, np.bool_, np.integer, np.floating)):
                    norm_val = val.item() if hasattr(val, "item") else val
                    k = (type(norm_val).__name__, norm_val)
                else:
                    has_unserializable = True
                    break
                idx = key_to_idx.get(k)
                if idx is None:
                    if len(palette) >= _MAX_DICT_CARDINALITY:
                        too_many = True
                        break
                    idx = len(palette)
                    key_to_idx[k] = idx
                    palette.append(norm_val)
                codes.append(idx)
        if too_many or has_unserializable or not palette:
            continue
        if len(palette) == 1:
            constant_cols[col] = palette[0]
            continue
        # Only dictionary-encode multi-value columns when doing so actually saves bytes.
        non_null = [v for v in palette if v is not None]
        if not non_null:
            continue
        avg_chars = sum(
            len(json.dumps(v, separators=(",", ":"))) if isinstance(v, (dict, list)) else len(str(v))
            for v in non_null
        ) / len(non_null)
        if avg_chars >= _MIN_DICT_AVG_CHARS:
            shared_cols[col] = palette
            encoded_series[col] = codes

    if constant_cols and len(constant_cols) == len(df.columns):
        # Retain at least one physical column in the serialized table so row
        # count survives CSV/TSV round-trips (#1381). Prefer the shortest
        # non-empty scalar column to avoid empty-line skipping.
        keep_col = min(
            constant_cols,
            key=lambda col: (
                0
                if isinstance(constant_cols[col], str) and constant_cols[col]
                else 1
                if constant_cols[col] is not None
                and not isinstance(constant_cols[col], (dict, list))
                else 2,
                len(str(constant_cols[col])),
            ),
        )
        del constant_cols[keep_col]
    if not constant_cols and not shared_cols:
        return df, {}, {}, []
    original_order = list(df.columns)
    trimmed = df.drop(columns=list(constant_cols)) if constant_cols else df.copy()
    if encoded_series:
        if trimmed is df:
            trimmed = df.copy()
        for col, codes in encoded_series.items():
            trimmed[col] = pd.Series(codes, index=trimmed.index, dtype="int64")
    return trimmed, constant_cols, shared_cols, original_order


def _copy_if_mutable(val: Any) -> Any:
    if isinstance(val, dict):
        if all(v is None or isinstance(v, (bool, int, float, str)) for v in val.values()):
            return dict(val)
        return deepcopy(val)
    if isinstance(val, list):
        return deepcopy(val)
    return val


def _restore_constant_table_columns(result: TopiaryResult) -> None:
    """Restore any metadata-lifted or dictionary-encoded table columns back onto ``result.df``."""
    payload = result.extra.get(DATASET_METADATA)
    if not isinstance(payload, dict):
        return
    has_const = CONSTANT_COLUMNS_FIELD in payload
    has_shared = SHARED_TABLE_COLUMNS_FIELD in payload
    if not has_const and not has_shared:
        return
    df = result.df
    n_rows = len(df)
    if has_const:
        constant_cols = payload.get(CONSTANT_COLUMNS_FIELD)
        if not isinstance(constant_cols, dict):
            raise ValueError("Invalid constant_table_columns metadata in native epitope dataset")
        restored_const: dict[str, Any] = {}
        replaced_cols: list[str] = []
        for col, val in constant_cols.items():
            if col in df.columns:
                # Older archives lifted ``source`` into constant_table_columns,
                # causing Topiary's reader to auto-populate ``df["source"]``
                # with the filename. Give the saved provenance precedence (#1385).
                if col != "source":
                    continue
                replaced_cols.append(col)
            if isinstance(val, dict) and all(
                v is None or isinstance(v, (bool, int, float, str)) for v in val.values()
            ):
                restored_const[col] = pd.Series(
                    [dict(val) for _ in range(n_rows)], index=df.index, dtype=object
                )
            elif isinstance(val, (dict, list)):
                restored_const[col] = pd.Series(
                    [deepcopy(val) for _ in range(n_rows)], index=df.index, dtype=object
                )
            elif isinstance(val, str):
                restored_const[col] = pd.Series([val] * n_rows, index=df.index, dtype="str")
            elif val is None:
                restored_const[col] = pd.Series([None] * n_rows, index=df.index, dtype=object)
            else:
                restored_const[col] = val
        if restored_const:
            base_df = df.drop(columns=replaced_cols) if replaced_cols else df
            df = pd.concat([base_df, pd.DataFrame(restored_const, index=df.index)], axis=1)
            result.df = df
    if has_shared:
        shared_cols = payload.get(SHARED_TABLE_COLUMNS_FIELD)
        if not isinstance(shared_cols, dict):
            raise ValueError("Invalid shared_table_column_values metadata in native epitope dataset")
        restored_shared: dict[str, pd.Series] = {}
        for col, palette in shared_cols.items():
            if col not in df.columns:
                continue
            if not isinstance(palette, list) or not palette:
                raise ValueError(f"Invalid shared column palette for {col!r}")
            has_mutable = any(isinstance(v, (dict, list)) for v in palette)
            all_str_or_none = all(v is None or isinstance(v, str) for v in palette)
            pal_len = len(palette)
            col_series = df[col]
            col_dtype = col_series.dtype
            if (
                not has_mutable
                and pd.api.types.is_integer_dtype(col_dtype)
                and not pd.api.types.is_bool_dtype(col_dtype)
                and not col_series.isna().any()
            ):
                codes_arr = col_series.to_numpy(dtype=np.int64, copy=False)
                if codes_arr.size > 0:
                    min_code = int(codes_arr.min())
                    max_code = int(codes_arr.max())
                    if min_code < 0 or max_code >= pal_len:
                        bad_idx = min_code if min_code < 0 else max_code
                        raise ValueError(f"Out-of-range shared column index {bad_idx} in {col!r}")
                pal_arr = np.asarray(palette, dtype=object)
                decoded_arr = pal_arr[codes_arr]
                if all_str_or_none and all(isinstance(v, str) for v in palette):
                    restored_shared[col] = pd.Series(decoded_arr, index=df.index, dtype="str")
                else:
                    restored_shared[col] = pd.Series(decoded_arr, index=df.index, dtype=object)
                continue
            codes = col_series.tolist()
            restored: list[Any] = []
            for raw_code in codes:
                if isinstance(raw_code, (bool, np.bool_)):
                    raise ValueError(f"Invalid shared column index {raw_code!r} in {col!r}")
                if isinstance(raw_code, (int, np.integer)):
                    idx = int(raw_code)
                elif isinstance(raw_code, (float, np.floating)):
                    fval = float(raw_code)
                    if (
                        not math.isfinite(fval)
                        or not fval.is_integer()
                        or math.copysign(1.0, fval) < 0
                    ):
                        raise ValueError(f"Invalid shared column index {raw_code!r} in {col!r}")
                    idx = int(fval)
                elif isinstance(raw_code, str):
                    stripped = raw_code.strip()
                    if not stripped or not stripped.isascii():
                        raise ValueError(f"Invalid shared column index {raw_code!r} in {col!r}")
                    if stripped.isdigit():
                        idx = int(stripped)
                    elif stripped.startswith("-") and len(stripped) > 1 and stripped[1:].isdigit():
                        idx = int(stripped)
                    else:
                        raise ValueError(f"Invalid shared column index {raw_code!r} in {col!r}")
                else:
                    raise ValueError(f"Invalid shared column index {raw_code!r} in {col!r}")
                if not 0 <= idx < pal_len:
                    raise ValueError(f"Out-of-range shared column index {idx} in {col!r}")
                val = palette[idx]
                restored.append(_copy_if_mutable(val) if has_mutable else val)
            if has_mutable:
                restored_shared[col] = pd.Series(restored, index=df.index, dtype=object)
            elif all_str_or_none and all(isinstance(v, str) for v in palette):
                restored_shared[col] = pd.Series(restored, index=df.index, dtype="str")
            else:
                restored_shared[col] = pd.Series(restored, index=df.index, dtype=object)
        if restored_shared:
            original_cols = list(df.columns)
            keep_cols = [c for c in original_cols if c not in restored_shared]
            df = pd.concat(
                [df[keep_cols], pd.DataFrame(restored_shared, index=df.index)],
                axis=1,
            )[original_cols]
            result.df = df
    col_order = payload.get(CONSTANT_COLUMN_ORDER_FIELD)
    if isinstance(col_order, list) and col_order:
        ordered = [c for c in col_order if c in df.columns]
        extra_cols = [c for c in df.columns if c not in ordered]
        result.df = df[ordered + extra_cols]


def _deduplicate_selection_graphs(selection: dict[str, Any]) -> tuple[dict[str, Any], dict[str, str]]:
    """Share identical ``source_graph`` strings and repeated ``source_graph["inputs"]`` across modalities (#1346)."""
    if not isinstance(selection, dict):
        return selection, {}
    graph_slots: list[tuple[str, str, str]] = []
    counts: dict[str, int] = {}
    for group_key in ("construct_assembly", "cta_assembly"):
        group = selection.get(group_key)
        if not isinstance(group, dict):
            continue
        for mod, saved in group.items():
            if isinstance(saved, dict):
                sg = saved.get("source_graph")
                if isinstance(sg, str) and len(sg) >= 1024 and not is_shared_record_ref(sg):
                    counts[sg] = counts.get(sg, 0) + 1
                    graph_slots.append((group_key, mod, sg))

    shared_graphs: dict[str, str] = {}
    pointer_by_raw: dict[str, str] = {}
    for sg, cnt in counts.items():
        if cnt >= 2:
            digest = _sha256(sg)
            shared_graphs[digest] = sg
            pointer_by_raw[sg] = _canonical_json({SHARED_RECORD_FIELD: digest})

    # When multiple modalities have distinct source_graphs (e.g. peptide vs mrna differing only
    # in assembly_decisions/products while sharing 100+ MB of identical `inputs` antigen graphs),
    # deduplicate repeated heavy entries inside `source_graph["inputs"]`.
    distinct_slots = [(gk, mod, sg) for gk, mod, sg in graph_slots if sg not in pointer_by_raw]
    rewritten_graphs: dict[tuple[str, str], str] = {}
    if len(distinct_slots) >= 2:
        parsed_by_slot: list[tuple[str, str, dict[str, Any], list[tuple[int, str]]]] = []
        input_counts: dict[str, int] = {}
        for gk, mod, sg in distinct_slots:
            if '"inputs"' not in sg:
                continue
            try:
                node = _json_loads(sg)
            except ValueError:
                continue
            if not isinstance(node, dict) or not isinstance(node.get("inputs"), list):
                continue
            item_jsons: list[tuple[int, str]] = []
            for idx, item in enumerate(node["inputs"]):
                if isinstance(item, dict) and SHARED_RECORD_FIELD not in item:
                    raw_item = _canonical_json(item)
                    if len(raw_item) >= 1024:
                        input_counts[raw_item] = input_counts.get(raw_item, 0) + 1
                        item_jsons.append((idx, raw_item))
            parsed_by_slot.append((gk, mod, node, item_jsons))
        repeated_inputs: dict[str, str] = {}
        for raw_item, cnt in input_counts.items():
            if cnt >= 2:
                digest = _sha256(raw_item)
                shared_graphs[digest] = raw_item
                repeated_inputs[raw_item] = digest
        if repeated_inputs:
            for gk, mod, node, item_jsons in parsed_by_slot:
                changed = False
                inputs_list = list(node["inputs"])
                for idx, raw_item in item_jsons:
                    digest = repeated_inputs.get(raw_item)
                    if digest is not None:
                        inputs_list[idx] = {SHARED_RECORD_FIELD: digest}
                        changed = True
                if changed:
                    node["inputs"] = inputs_list
                    rewritten_graphs[(gk, mod)] = json.dumps(node, allow_nan=False)

    if not shared_graphs:
        return selection, {}
    updated = dict(selection)
    for group_key in ("construct_assembly", "cta_assembly"):
        group = updated.get(group_key)
        if not isinstance(group, dict):
            continue
        new_group = {}
        for mod, saved in group.items():
            if isinstance(saved, dict):
                sg = saved.get("source_graph")
                if sg in pointer_by_raw:
                    new_group[mod] = {**saved, "source_graph": pointer_by_raw[sg]}
                elif (group_key, mod) in rewritten_graphs:
                    new_group[mod] = {**saved, "source_graph": rewritten_graphs[(group_key, mod)]}
                else:
                    new_group[mod] = saved
            else:
                new_group[mod] = saved
        updated[group_key] = new_group
    return updated, shared_graphs


def _restore_selection_graphs(selection: dict[str, Any], shared_graphs: dict[str, str]) -> dict[str, Any]:
    """Expand shared ``source_graph`` and shared ``inputs`` references back into ``selection``."""
    if not shared_graphs or not isinstance(selection, dict):
        return selection
    decoded_cache: dict[str, Any] = {}
    updated = dict(selection)
    for group_key in ("construct_assembly", "cta_assembly"):
        group = updated.get(group_key)
        if not isinstance(group, dict):
            continue
        new_group = {}
        for mod, saved in group.items():
            if isinstance(saved, dict):
                sg = saved.get("source_graph")
                digest = _shared_ref_digest(sg)
                if digest is not None:
                    if digest not in shared_graphs:
                        raise ValueError("Unknown native shared selection graph reference")
                    new_group[mod] = {**saved, "source_graph": shared_graphs[digest]}
                elif isinstance(sg, str) and SHARED_RECORD_FIELD in sg:
                    node = _json_loads(sg)
                    if isinstance(node, dict) and isinstance(node.get("inputs"), list):
                        restored_inputs = []
                        changed = False
                        for item in node["inputs"]:
                            if isinstance(item, dict) and set(item) == {SHARED_RECORD_FIELD}:
                                item_digest = item[SHARED_RECORD_FIELD]
                                if not isinstance(item_digest, str) or item_digest not in shared_graphs:
                                    raise ValueError("Unknown native shared selection input reference")
                                decoded = decoded_cache.get(item_digest)
                                if decoded is None:
                                    decoded = _json_loads(shared_graphs[item_digest])
                                    decoded_cache[item_digest] = decoded
                                restored_inputs.append(decoded)
                                changed = True
                            else:
                                restored_inputs.append(item)
                        if changed:
                            node["inputs"] = restored_inputs
                            new_group[mod] = {**saved, "source_graph": json.dumps(node, allow_nan=False)}
                        else:
                            new_group[mod] = saved
                    else:
                        new_group[mod] = saved
                else:
                    new_group[mod] = saved
            else:
                new_group[mod] = saved
        updated[group_key] = new_group
    return updated


def read_table(path):
    """Read a normalized table using Topiary's typed CSV/TSV codec."""
    from .input_scope import normalize_scope_columns

    result = (read_tsv if native_table_separator(path) == "\t" else read_csv)(path)
    _restore_constant_table_columns(result)
    normalize_scope_columns(result.df, str(path))
    return result


def _value(row, name, default=None):
    value = row.get(name)
    return value if is_stated(value) else default


def _stage_record_map(records, archive):
    by_id = {}
    by_bucket: dict[Any, list[tuple[Any, str]]] = {}
    by_json: dict[str, list[Any]] = {}
    for key, obj in records.items():
        obj_id = id(obj)
        raw = by_id.get(obj_id)
        if raw is None:
            bkey = (
                type(obj),
                getattr(obj, "amino_acids", None),
                getattr(obj, "gene_name", None),
                getattr(obj, "source_identifier", None),
            )
            for prev_obj, prev_raw in by_bucket.get(bkey, ()):
                if prev_obj == obj:
                    raw = prev_raw
                    break
            if raw is None:
                raw = to_native_json(obj)
                by_bucket.setdefault(bkey, []).append((obj, raw))
            by_id[obj_id] = raw
        by_json.setdefault(raw, []).append(key)
    inline, shared, shared_keys = {}, {}, {}
    for index, (raw, keys) in enumerate(by_json.items()):
        encoded = archive.encode_json(raw)
        if len(keys) == 1:
            inline[keys[0]] = encoded
        else:
            slot = f"group_{index}"
            shared[slot] = encoded
            shared_keys[slot] = keys
    return inline, shared, shared_keys


def transform_selection(selection, transform_json, transform_tree=None):
    """Transform the native assembly and audit records without modifying the live dataset."""
    # Shallow-copy only the sections transformed here so large immutable lists
    # such as ``selection["representatives"]`` are not deep-copied on save/load.
    result = dict(selection)
    if transform_tree is not None and "antigen_inputs" in result:
        result["antigen_inputs"] = transform_tree(deepcopy(result["antigen_inputs"]))
    for key in ("construct_assembly", "cta_assembly"):
        if key in result and isinstance(result[key], dict):
            updated_group = {}
            for mod, saved in result[key].items():
                if isinstance(saved, dict):
                    saved_copy = dict(saved)
                    for field_name in ("products", "source_graph"):
                        if saved_copy.get(field_name) is not None:
                            saved_copy[field_name] = transform_json(saved_copy[field_name])
                    updated_group[mod] = saved_copy
                else:
                    updated_group[mod] = saved
            result[key] = updated_group
    audit = result.get("cta_product_audit")
    if isinstance(audit, dict) and audit.get("payload") is not None:
        audit_copy = dict(audit)
        audit_copy["payload"] = transform_json(audit_copy["payload"])
        result["cta_product_audit"] = audit_copy
    return result


def _shared_ref_digest(serialized):
    if not isinstance(serialized, str) or SHARED_RECORD_FIELD not in serialized:
        return None
    parsed = _json_loads(serialized)
    if not isinstance(parsed, dict) or SHARED_RECORD_FIELD not in parsed:
        return None
    if set(parsed) != {SHARED_RECORD_FIELD} or not is_sha256_digest(parsed[SHARED_RECORD_FIELD]):
        raise ValueError("Malformed native shared record reference")
    return parsed[SHARED_RECORD_FIELD]


def _verify_shared_tables(payload):
    for shared_field in ("shared_antigens", "shared_fragments", SHARED_SELECTION_GRAPHS_FIELD):
        if shared_field not in payload:
            continue
        table = payload[shared_field]
        if not isinstance(table, dict):
            raise ValueError(f"Native {shared_field} must be an object")
        for digest, raw_json in table.items():
            if (not is_sha256_digest(digest) or not isinstance(raw_json, str)
                    or is_shared_record_ref(raw_json) or _sha256(raw_json) != digest):
                raise ValueError(f"Native {shared_field} checksum mismatch")


def native_target_fields(payload, path):
    """Read source identity without replaying annotations or indexing a genome."""
    from varcode import Variant, StructuralVariant
    from .native_references import NativeReferences

    references = NativeReferences(path)

    def fragment_fields(fragment):
        variant = from_native_json(json.dumps(references.restore_value(fragment["variant"])),
                                   (Variant, StructuralVariant))
        return {"chr": variant.contig, "pos": variant.original_start,
                "ref": variant.original_ref, "alt": variant.original_alt,
                "source_identifier": variant.short_description}

    def antigen_fields(antigen):
        identifier = antigen.get("source_identifier")
        # Native tuples store their elements under __value__. Follow the
        # ranked CSV writer's VaccineAntigen.display_identifier precedence.
        for name in ("protein_ids", "transcript_ids"):
            if identifier:
                break
            values = antigen.get(name, ())
            if isinstance(values, dict):
                values = values["__value__"]
            identifier = next((value for value in values if value), "")
        return {"source_identifier": identifier or antigen.get("gene_id") or antigen.get("kind"),
                "gene_name": antigen.get("gene_name"), "source_kind": antigen.get("kind")}

    _verify_shared_tables(payload)
    fields = {}
    for name, shared_name, project in (
        ("antigens", "shared_antigens", antigen_fields),
        ("mutation_fragments", "shared_fragments", fragment_fields),
    ):
        shared = {digest: project(_json_loads(raw))
                  for digest, raw in payload.get(shared_name, {}).items()}
        for occurrence, raw in payload.get(name, {}).items():
            digest = _shared_ref_digest(raw)
            record = shared[digest] if digest is not None else project(_json_loads(raw))
            target = fields.setdefault(occurrence, {})
            for k, v in record.items():
                if v is None:
                    continue
                if name == "mutation_fragments" and k == "source_identifier" and target.get(k):
                    continue
                target[k] = v
    return fields


def _resolve_record_map(raw_map, shared_decoded, expected_cls, *, clone=False):
    if not isinstance(raw_map, dict):
        raise ValueError("Native record mapping must be an object")
    resolved = {}
    for key, serialized in raw_map.items():
        digest = _shared_ref_digest(serialized)
        if digest is not None:
            if digest not in shared_decoded:
                raise ValueError("Unknown native shared record reference")
            item = shared_decoded[digest]
            resolved[key] = replace(item) if clone else item
        else:
            resolved[key] = from_native_json(serialized, expected_cls)
    return resolved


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
        kind_by_id: dict[int, Any] = {}
        vtypes_by_id: dict[int, str] = {}
        status_by_id: dict[int, Any] = {}
        rna_by_id: dict[int, dict[str, Any]] = {}
        for antigen in self.antigens.values():
            antigen_id = id(antigen)
            if antigen_id not in kind_by_id:
                kind_by_id[antigen_id] = antigen.kind
                vtypes_by_id[antigen_id] = ';'.join(variant_labels(antigen.origin))
                status_by_id[antigen_id] = antigen.tumor_specificity.status
                rna_by_id[antigen_id] = rna_support_bindings(antigen)
        antigen_ids_by_key = {key: id(antigen) for key, antigen in self.antigens.items()}
        frame['vaxrank_antigen_kind'] = frame.prediction_id.map(
            {key: kind_by_id[aid] for key, aid in antigen_ids_by_key.items()})
        frame['vaxrank_variant_types'] = frame.prediction_id.map(
            {key: vtypes_by_id[aid] for key, aid in antigen_ids_by_key.items()})
        frame['vaxrank_admission_status'] = frame.prediction_id.map(
            {key: status_by_id[aid] for key, aid in antigen_ids_by_key.items()})
        for name in sorted_rna_names:
            frame[name] = frame.prediction_id.map(
                {key: rna_by_id[aid][name] for key, aid in antigen_ids_by_key.items()})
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
        """Persist evidence with Topiary and objects with the native codec."""
        archive = RNASupportArchive()
        inline_antigens, shared_antigens, antigen_keys = _stage_record_map(self.antigens, archive)
        inline_fragments, shared_fragments, fragment_keys = _stage_record_map(
            self.mutation_fragments, archive)
        reports = [
            {
                **report,
                "rows": archive.encode_json(report["rows"]),
                "records": [archive.encode_json(value) for value in report["records"]],
            }
            for report in deepcopy(self.construction_reports)
        ]
        epitope_fields = EpitopeFieldArchive()
        encoded_epitopes = [
            archive.encode_tree(epitope_fields.encode_epitope(e))
            if e.input_evidence
            else epitope_fields.encode_epitope(e)
            for e in self.epitopes
        ]
        metadata = {
            "schema": DATASET_SCHEMA,
            "epitopes": encoded_epitopes,
            "provenance": [to_native_json(p) for p in self.provenance],
            "config": msgspec.to_builtins(self.config) if self.config is not None else None,
            "antigens": inline_antigens,
            "selection": transform_selection(
                self.selection, archive.encode_json, archive.encode_tree),
            "mutation_fragments": inline_fragments,
            "construction_reports": reports,
            "direct_sources": self.direct_sources,
            "policy_evidence": self.encoded_policy_evaluations(),
        }
        epitope_fields.write_to_payload(metadata)
        if shared_antigens:
            metadata["shared_antigens"] = shared_antigens
        if shared_fragments:
            metadata["shared_fragments"] = shared_fragments
        archive.write_to_payload(metadata)
        if self.host_reference is not None:
            metadata['host_reference'] = self.host_reference
        from .native_references import NativeReferences
        metadata = NativeReferences(path, self.native_references).transform(metadata)
        windows = WindowAuditArchive()
        metadata["selection"] = transform_selection(metadata["selection"], windows.transform_json)
        metadata["selection"], shared_selection_graphs = _deduplicate_selection_graphs(
            metadata["selection"]
        )
        if shared_selection_graphs:
            metadata[SHARED_SELECTION_GRAPHS_FIELD] = shared_selection_graphs
        if windows.records:
            metadata[windows.table] = windows.records
        for map_field, shared_field, keys_by_slot in (
            ("antigens", "shared_antigens", antigen_keys),
            ("mutation_fragments", "shared_fragments", fragment_keys),
        ):
            if shared_field not in metadata:
                continue
            by_digest = {}
            for slot, transformed in metadata.pop(shared_field).items():
                digest = _sha256(transformed)
                by_digest[digest] = transformed
                pointer = _canonical_json({SHARED_RECORD_FIELD: digest})
                for key in keys_by_slot[slot]:
                    metadata[map_field][key] = pointer
            metadata[shared_field] = by_digest
        df_to_write, constant_cols, shared_cols, col_order = _extract_constant_table_columns(
            self.result.df
        )
        if constant_cols:
            metadata[CONSTANT_COLUMNS_FIELD] = constant_cols
        if shared_cols:
            metadata[SHARED_TABLE_COLUMNS_FIELD] = shared_cols
        if constant_cols or shared_cols:
            metadata[CONSTANT_COLUMN_ORDER_FIELD] = col_order
        extra = OrderedDict(self.result.extra)
        extra[DATASET_METADATA] = metadata
        result = TopiaryResult(df_to_write.copy(), metadata=self.result.metadata)
        result.extra = extra
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        (result.to_tsv if is_tsv_path(path) else result.to_csv)(path)

    @classmethod
    def load(cls, path):
        from .mutant_protein_fragment import MutantProteinFragment
        result = read_table(path)
        payload = result.extra.pop(DATASET_METADATA, None)
        if not isinstance(payload, dict) or payload.get("schema") != DATASET_SCHEMA:
            raise ValueError("Expected a native Vaxrank epitope dataset")
        payload.pop(CONSTANT_COLUMNS_FIELD, None)
        payload.pop(CONSTANT_COLUMN_ORDER_FIELD, None)
        payload.pop(SHARED_TABLE_COLUMNS_FIELD, None)
        _verify_shared_tables(payload)
        shared_selection_graphs = payload.pop(SHARED_SELECTION_GRAPHS_FIELD, {})
        if shared_selection_graphs:
            payload["selection"] = _restore_selection_graphs(
                payload["selection"], shared_selection_graphs
            )
        windows = WindowAuditArchive(payload=payload)
        epitope_fields = EpitopeFieldArchive(payload=payload)
        payload["selection"] = transform_selection(payload["selection"], windows.transform_json)
        from .native_references import NativeReferences
        references = NativeReferences(path)
        payload = references.transform(payload, decode=True)
        archive = RNASupportArchive.from_payload(payload)
        has_rna_archive = bool(archive.measurements or archive.unions or archive.profiles)
        epitopes = tuple(
            from_native_json(archive.decode_json(e), CandidateEpitope)
            if isinstance(e, str)
            else epitope_fields.decode_epitope(
                archive.decode_tree(e) if has_rna_archive else e,
                CandidateEpitope,
            )
            for e in payload["epitopes"]
        )
        validated_allele_keys: set[tuple] = set()
        for epitope in epitopes:
            validate_peptide_alleles(
                epitope, str(path), validated_keys=validated_allele_keys
            )
        shared_antigens = {
            digest: from_native_json(archive.decode_json(value), VaccineAntigen)
            for digest, value in payload.pop("shared_antigens", {}).items()
        }
        shared_fragments = {
            digest: from_native_json(archive.decode_json(value), MutantProteinFragment)
            for digest, value in payload.pop("shared_fragments", {}).items()
        }
        raw_antigens = {
            key: value if is_shared_record_ref(value) else archive.decode_json(value)
            for key, value in payload["antigens"].items()
        }
        raw_fragments = {
            key: value if is_shared_record_ref(value) else archive.decode_json(value)
            for key, value in payload.get("mutation_fragments", {}).items()
        }
        antigens = _resolve_record_map(raw_antigens, shared_antigens, VaccineAntigen)
        fragments = _resolve_record_map(
            raw_fragments, shared_fragments, MutantProteinFragment, clone=True)
        reports = [
            {
                **report,
                "rows": archive.decode_json(report["rows"]),
                "records": [archive.decode_json(value) for value in report["records"]],
            }
            for report in payload.get("construction_reports", [])
        ]
        selection = transform_selection(
            payload["selection"], archive.decode_json, archive.decode_tree)
        # Older datasets already persisted these IDs on the construction
        # antigen. Reuse that recorded provenance only for the same transcripts;
        # do not query an absent annotation to recreate it during replay.
        for key, fragment in fragments.items():
            antigen = antigens.get(key)
            transcript_ids = tuple(sorted({t.id for t in fragment.supporting_reference_transcripts}))
            if (fragment.supporting_reference_protein_ids is None and antigen is not None
                    and antigen.transcript_ids == transcript_ids):
                fragments[key] = replace(fragment, supporting_reference_protein_ids=antigen.protein_ids)
        encoded_policy_evidence = payload.get("policy_evidence", [])
        dataset = cls(
            result=result, epitopes=epitopes,
            provenance=tuple(from_native_json(p, InputProvenance) for p in payload["provenance"]),
            config=msgspec.convert(payload["config"], EpitopeConfig) if payload["config"] else None,
            antigens=antigens,
            selection=selection,
            mutation_fragments=fragments,
            construction_reports=reports,
            direct_sources=payload.get("direct_sources", []),
            _encoded_policy_evaluations=list(encoded_policy_evidence) if encoded_policy_evidence else None,
            native_references=references, host_reference=payload.get('host_reference'))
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


def read_epitope_report(path, *, source_format, scope_declarations=None, **_):
    """Format adapters produce the same report consumed by existing inputs."""
    from .epitope_io import load_predictions
    from .external_report import ExternalReport

    if source_format == "epitopes":
        from .text_io import open_text_auto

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
        import json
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
    return ExternalReport(source_format, str(path),
                          report_df=dataset.report_frame(),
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
        ExternalConstructOptions, ExternalRankingAccumulator, ExternalVariantEntry,
        source_agnostic_construct_options,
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
    accumulator = ExternalRankingAccumulator(
        require_target_epitopes=options.require_target_epitopes_in_variant)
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
        for entry in outcome.entries:
            accumulator.add(entry)
        accumulator.excluded_sources.extend(outcome.excluded_sources)
    from varcode import Variant, StructuralVariant
    for source in dataset.direct_sources:
        properties = source['properties']
        accumulator.add(ExternalVariantEntry(
            variant=from_native_json(source['variant'], (Variant, StructuralVariant)),
            resolved_protein_context=properties['is_coding_nonsynonymous'],
            has_rna_support=properties['rna_support'], dna_vaf=properties['dna_vaf']))
    mutation_groups = {}
    groups = {}
    json_by_id = {}

    def _object_json(obj):
        obj_id = id(obj)
        if obj_id not in json_by_id:
            json_by_id[obj_id] = to_native_json(obj)
        return json_by_id[obj_id]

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
            identity = (epitope.input_provenance.input_id if epitope.input_provenance else '',
                        _object_json(fragment), _object_json(antigen) if antigen is not None else '')
            mutation_groups.setdefault(identity, (fragment, antigen, []))[2].append(epitope)
            continue
        if antigen is None:
            continue
        identity = _object_json(antigen)
        groups.setdefault(identity, (antigen, []))[1].append(epitope)
    shared_policy = (
        options.vaccine_config.shared_sequence_rna_policy
        if options.vaccine_config is not None
        else 'source'
    )
    pending_entries = []
    mutation_entries_by_key: dict[tuple[str, Any], dict[str, Any]] = {}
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
    for entry in pending_entries:
        accumulator.add(entry)
    return accumulator.result(report.source_format)
