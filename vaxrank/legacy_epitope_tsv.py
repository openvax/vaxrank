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

"""Frozen read-only loader for legacy ``vaxrank.epitope_dataset.v1`` TSV/CSV files.

Vaxrank 4.0+ persists native datasets in ``vaxrank.epitope_dataset.v2``
(Parquet by default, with Zstd-compressed ``msgspec.msgpack`` metadata) and no
longer writes bespoke TSV-comment column-lifting codecs. This module exists
solely so historical ``3.x`` ``candidate_predictions.tsv`` archives remain
readable on ``--external-input`` and ``EpitopeDataset.load()``.
"""

from __future__ import annotations

from copy import deepcopy
from dataclasses import replace
import json
import math
from typing import Any

import msgspec
import numpy as np
import pandas as pd
from topiary import TopiaryResult

from .allele_validation import validate_peptide_alleles
from .candidate_epitope import CandidateEpitope
from .epitope_config import EpitopeConfig
from .file_digest import is_sha256_digest
from .input_scope import InputProvenance
from .native_references import SHARED_RECORD_FIELD, is_shared_record_ref
from .native_serialization import (
    EpitopeFieldArchive,
    WindowAuditArchive,
    _json_loads,
    from_native_json,
)
from .rna_support import RNASupportArchive, _sha256
from .text_io import DATASET_METADATA
from .vaccine_antigen import VaccineAntigen

DATASET_SCHEMA_V1 = "vaxrank.epitope_dataset.v1"
CONSTANT_COLUMNS_FIELD = "constant_table_columns"
CONSTANT_COLUMN_ORDER_FIELD = "constant_table_column_order"
SHARED_TABLE_COLUMNS_FIELD = "shared_table_column_values"
SHARED_SELECTION_GRAPHS_FIELD = "shared_selection_graphs"


def _copy_if_mutable(val: Any) -> Any:
    if isinstance(val, dict):
        if all(v is None or isinstance(v, (bool, int, float, str)) for v in val.values()):
            return dict(val)
        return deepcopy(val)
    if isinstance(val, list):
        return deepcopy(val)
    return val


def restore_legacy_v1_table_columns(result: TopiaryResult) -> None:
    """Restore metadata-lifted or dictionary-encoded columns on legacy v1 TSV/CSV tables."""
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


def shared_ref_digest(serialized: Any) -> str | None:
    if not isinstance(serialized, str) or SHARED_RECORD_FIELD not in serialized:
        return None
    parsed = _json_loads(serialized)
    if not isinstance(parsed, dict) or SHARED_RECORD_FIELD not in parsed:
        return None
    if set(parsed) != {SHARED_RECORD_FIELD} or not is_sha256_digest(parsed[SHARED_RECORD_FIELD]):
        raise ValueError("Malformed native shared record reference")
    return parsed[SHARED_RECORD_FIELD]


def verify_legacy_shared_tables(payload: dict[str, Any]) -> None:
    for shared_field in ("shared_antigens", "shared_fragments", SHARED_SELECTION_GRAPHS_FIELD):
        if shared_field not in payload:
            continue
        table = payload[shared_field]
        if not isinstance(table, dict):
            raise ValueError(f"Native {shared_field} must be an object")
        for digest, raw_json in table.items():
            if (
                not is_sha256_digest(digest)
                or not isinstance(raw_json, str)
                or is_shared_record_ref(raw_json)
                or _sha256(raw_json) != digest
            ):
                raise ValueError(f"Native {shared_field} checksum mismatch")


def restore_legacy_selection_graphs(
    selection: dict[str, Any], shared_graphs: dict[str, str]
) -> dict[str, Any]:
    """Expand shared ``source_graph`` references in legacy v1 selection metadata."""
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
                digest = shared_ref_digest(sg)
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
                            new_group[mod] = {
                                **saved,
                                "source_graph": json.dumps(node, allow_nan=False),
                            }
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


def _transform_selection(selection, transform_json, transform_tree=None):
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


def _resolve_record_map(raw_map, shared_decoded, expected_cls, *, clone=False):
    if not isinstance(raw_map, dict):
        raise ValueError("Native record mapping must be an object")
    resolved = {}
    for key, serialized in raw_map.items():
        digest = shared_ref_digest(serialized)
        if digest is not None:
            if digest not in shared_decoded:
                raise ValueError("Unknown native shared record reference")
            item = shared_decoded[digest]
            resolved[key] = replace(item) if clone else item
        else:
            resolved[key] = from_native_json(serialized, expected_cls)
    return resolved


def legacy_v1_target_fields(payload: dict[str, Any], path) -> dict[str, dict[str, Any]]:
    """Read source identity from a legacy v1 payload without indexing a genome."""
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

    payload.setdefault("provenance", [])
    payload.setdefault("antigens", {})
    payload.setdefault("mutation_fragments", {})
    payload.setdefault("selection", {})
    payload.setdefault("construction_reports", [])
    payload.setdefault("direct_sources", [])
    verify_legacy_shared_tables(payload)
    fields: dict[str, dict[str, Any]] = {}
    for name, shared_name, project in (
        ("antigens", "shared_antigens", antigen_fields),
        ("mutation_fragments", "shared_fragments", fragment_fields),
    ):
        shared = {
            digest: project(_json_loads(raw))
            for digest, raw in payload.get(shared_name, {}).items()
        }
        for occurrence, raw in payload.get(name, {}).items():
            digest = shared_ref_digest(raw)
            record = shared[digest] if digest is not None else project(_json_loads(raw))
            target = fields.setdefault(occurrence, {})
            for k, v in record.items():
                if v is None:
                    continue
                if name == "mutation_fragments" and k == "source_identifier" and target.get(k):
                    continue
                target[k] = v
    return fields


def load_legacy_v1_dataset(result: TopiaryResult, payload: dict[str, Any], path, dataset_cls):
    """Decode a legacy ``vaxrank.epitope_dataset.v1`` payload into an ``EpitopeDataset``."""
    from .mutant_protein_fragment import MutantProteinFragment
    from .native_references import NativeReferences

    if payload.get("schema") != DATASET_SCHEMA_V1:
        raise ValueError("Expected a native Vaxrank epitope dataset")
    payload.pop(CONSTANT_COLUMNS_FIELD, None)
    payload.pop(CONSTANT_COLUMN_ORDER_FIELD, None)
    payload.pop(SHARED_TABLE_COLUMNS_FIELD, None)
    payload.setdefault("provenance", [])
    payload.setdefault("antigens", {})
    payload.setdefault("mutation_fragments", {})
    payload.setdefault("selection", {})
    payload.setdefault("construction_reports", [])
    payload.setdefault("direct_sources", [])
    verify_legacy_shared_tables(payload)
    shared_selection_graphs = payload.pop(SHARED_SELECTION_GRAPHS_FIELD, {})
    if shared_selection_graphs:
        payload["selection"] = restore_legacy_selection_graphs(
            payload["selection"], shared_selection_graphs
        )
    windows = WindowAuditArchive(payload=payload)
    epitope_fields = EpitopeFieldArchive(payload=payload)
    payload["selection"] = _transform_selection(payload["selection"], windows.transform_json)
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
        raw_fragments, shared_fragments, MutantProteinFragment, clone=True
    )
    reports = [
        {
            **report,
            "rows": archive.decode_json(report["rows"]),
            "records": [archive.decode_json(value) for value in report["records"]],
        }
        for report in payload.get("construction_reports", [])
    ]
    selection = _transform_selection(
        payload["selection"], archive.decode_json, archive.decode_tree
    )
    for key, fragment in fragments.items():
        antigen = antigens.get(key)
        transcript_ids = tuple(sorted({t.id for t in fragment.supporting_reference_transcripts}))
        if (
            fragment.supporting_reference_protein_ids is None
            and antigen is not None
            and antigen.transcript_ids == transcript_ids
        ):
            fragments[key] = replace(fragment, supporting_reference_protein_ids=antigen.protein_ids)
    encoded_policy_evidence = payload.get("policy_evidence", [])
    return dataset_cls(
        result=result,
        epitopes=epitopes,
        provenance=tuple(from_native_json(p, InputProvenance) for p in payload["provenance"]),
        config=msgspec.convert(payload["config"], EpitopeConfig) if payload.get("config") else None,
        antigens=antigens,
        selection=selection,
        mutation_fragments=fragments,
        construction_reports=reports,
        direct_sources=payload.get("direct_sources", []),
        _encoded_policy_evaluations=(
            list(encoded_policy_evidence) if encoded_policy_evidence else None
        ),
        native_references=references,
        host_reference=payload.get("host_reference"),
    )
