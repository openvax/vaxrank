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

"""Structured run-to-run, policy-to-policy, and RNA-vs-DNA comparison reports
(``vaxrank compare``; openvax/vaxrank#920)."""

from __future__ import annotations

import csv
import json
import logging
import math
from dataclasses import dataclass
from numbers import Real
from pathlib import Path
from typing import Any

from .modalities import known_modalities
from .text_io import DATASET_METADATA

logger = logging.getLogger(__name__)


SOURCE_ORDER = "Recorded source ranking"
MIXED_ORDER = "Mixed prediction metrics"
UNSCORED = "No ranking scores"


@dataclass(frozen=True)
class ComparePolicy:
    """Explicit per-trial policy governing ``vaxrank compare`` thresholds.

    Configurable under ``compare:`` in a per-trial YAML policy or via CLI flags.
    """
    top_k_values: tuple[int, ...] = (5, 10, 20)
    primary_top_k: int = 10
    score_relative_change_threshold: float = 0.25
    expression_fold_change_threshold: float = 1.5
    rank_shift_highlight_threshold: int = 3
    include_pdf: bool = False

    def __post_init__(self):
        if isinstance(self.top_k_values, (str, bytes)):
            raise ValueError("compare.top_k_values must be a sequence of integers >= 1")
        raw_ks = tuple(self.top_k_values)
        if not raw_ks or any(
            isinstance(k, bool) or not isinstance(k, int) or k < 1 for k in raw_ks
        ):
            raise ValueError("compare.top_k_values must be a non-empty sequence of integers >= 1")
        object.__setattr__(self, "top_k_values", tuple(sorted(set(raw_ks))))
        if (isinstance(self.primary_top_k, bool)
                or not isinstance(self.primary_top_k, int)
                or self.primary_top_k < 1):
            raise ValueError("compare.primary_top_k must be an integer >= 1")
        if self.primary_top_k not in self.top_k_values:
            object.__setattr__(
                self,
                "top_k_values",
                tuple(sorted(set(self.top_k_values) | {self.primary_top_k})),
            )
        for name in ("score_relative_change_threshold",):
            val = getattr(self, name)
            if (isinstance(val, bool)
                    or not isinstance(val, Real)
                    or not math.isfinite(val)
                    or float(val) < 0.0):
                raise ValueError(f"compare.{name} must be a finite number >= 0")
        if (isinstance(self.expression_fold_change_threshold, bool)
                or not isinstance(self.expression_fold_change_threshold, Real)
                or not math.isfinite(self.expression_fold_change_threshold)
                or float(self.expression_fold_change_threshold) <= 1.0):
            raise ValueError("compare.expression_fold_change_threshold must be > 1.0")
        if (isinstance(self.rank_shift_highlight_threshold, bool)
                or not isinstance(self.rank_shift_highlight_threshold, int)
                or self.rank_shift_highlight_threshold < 1):
            raise ValueError("compare.rank_shift_highlight_threshold must be an integer >= 1")
        if not isinstance(self.include_pdf, bool):
            raise ValueError("compare.include_pdf must be a boolean")

    @classmethod
    def resolve(cls, value=None) -> ComparePolicy:
        if value is None:
            return cls()
        if isinstance(value, cls):
            return value
        if not isinstance(value, dict):
            raise TypeError(
                f"compare policy must be a mapping or ComparePolicy; got {type(value).__name__}"
            )
        defaults = cls().to_dict()
        unknown = set(value) - set(defaults)
        if unknown:
            raise ValueError("Unknown compare policy fields: %s" % ", ".join(sorted(unknown)))
        merged = {k: (defaults[k] if value.get(k) is None else value[k]) for k in defaults}
        if isinstance(merged["top_k_values"], list):
            merged["top_k_values"] = tuple(merged["top_k_values"])
        return cls(**merged)

    def to_dict(self) -> dict[str, Any]:
        return {
            "top_k_values": list(self.top_k_values),
            "primary_top_k": self.primary_top_k,
            "score_relative_change_threshold": float(self.score_relative_change_threshold),
            "expression_fold_change_threshold": float(self.expression_fold_change_threshold),
            "rank_shift_highlight_threshold": self.rank_shift_highlight_threshold,
            "include_pdf": self.include_pdf,
        }


def _parse_float(value: Any) -> float | None:
    if value is None:
        return None
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        f = float(value)
        return f if math.isfinite(f) else None
    text = str(value).strip()
    if not text or text.lower() in ("nan", "none", "null", "na", "n/a", ""):
        return None
    try:
        f = float(text)
    except ValueError:
        return None
    return f if math.isfinite(f) else None


def _parse_int(value: Any) -> int | None:
    f = _parse_float(value)
    if f is None:
        return None
    return int(round(f))


def _target_key_from_row(row: dict[str, Any]) -> str:
    chrom = str(row.get("chr") or "").strip()
    pos = _parse_int(row.get("pos"))
    ref = str(row.get("ref") or "").strip().upper()
    alt = str(row.get("alt") or "").strip().upper()
    if chrom and pos is not None and (ref or alt):
        norm_chr = chrom[3:] if chrom.lower().startswith("chr") else chrom
        return f"{norm_chr}:{pos}:{ref}>{alt}"
    source_id = str(row.get("source_identifier") or row.get("variant")
                    or row.get("source_sequence_name") or "").strip()
    if source_id:
        return source_id
    gene = str(row.get("gene_name") or "").strip()
    aa = str(row.get("amino_acids") or row.get("peptide") or "").strip()
    return f"{gene}:{aa}" if gene else aa


def _logical_table_suffix(path: Path) -> str:
    """Return the underlying file extension after stripping an optional ``.gz`` suffix."""
    name = path.name.lower()
    if name.endswith(".gz"):
        name = name[:-3]
    return Path(name).suffix


def _is_native_prediction_table(path: Path) -> bool:
    """Return True when *path* carries Topiary/Vaxrank native prediction metadata."""
    from .text_io import DATASET_METADATA_V2, is_parquet_file, open_text_auto

    if is_parquet_file(path):
        try:
            import pyarrow.parquet as pq

            schema_meta = pq.read_schema(path).metadata or {}
            return bool(
                b"topiary_metadata" in schema_meta
                or b"topiary_metadata_zstd" in schema_meta
            )
        except Exception:
            return False
    try:
        with open_text_auto(path) as handle:
            first = handle.readline()
            if first.startswith("#topiary_version="):
                return True
            if first.startswith("#"):
                for line in (first, handle.readline(), handle.readline()):
                    if not line.startswith("#"):
                        break
                    comment = line.lstrip("#").strip()
                    key, _, value = comment.partition("=")
                    if key == DATASET_METADATA_V2:
                        return True
                    if key in (DATASET_METADATA, "vaxrank_dataset") and value.startswith("json:"):
                        return True
    except OSError:
        return False
    return False


def _load_predictions_tsv(tsv_path: Path) -> tuple[list[dict[str, Any]], dict[str, Any] | None, str]:
    """Load target rankings and optional embedded policy metadata from a native
    prediction table (``.parquet``, ``.tsv``, ``.csv``, ``.tsv.gz``, or ``.csv.gz``)."""
    from .dataset_codec import dataset_v2_summary_payload, is_dataset_v2_extra
    from .text_io import DATASET_METADATA_V2, is_parquet_file, open_text_auto

    if is_parquet_file(tsv_path):
        from .epitope_dataset import read_table

        result = read_table(tsv_path)
        if is_dataset_v2_extra(result.extra):
            payload = dataset_v2_summary_payload(result.extra[DATASET_METADATA_V2])
        else:
            payload = result.extra.get(DATASET_METADATA, result.extra.get("vaxrank_dataset", {}))
        frame = result.df if result.form == "unknown" else result.long_df
        reader = frame.astype("string").fillna("").to_dict("records")
    else:
        with open_text_auto(tsv_path) as handle:
            first_line = handle.readline()
            if first_line.startswith("#topiary_version="):
                # The producer owns cell escaping, observation IDs, and wide/long
                # conversion. Read its table without replaying effect annotations.
                from .epitope_dataset import read_table

                result = read_table(tsv_path)
                if is_dataset_v2_extra(result.extra):
                    payload = dataset_v2_summary_payload(result.extra[DATASET_METADATA_V2])
                else:
                    payload = result.extra.get(DATASET_METADATA, result.extra.get("vaxrank_dataset", {}))
                frame = result.df if result.form == "unknown" else result.long_df
                reader = frame.astype("string").fillna("").to_dict("records")
            else:
                # Historical and standalone prediction tables have plain delimited cells.
                payload = {}
                lines = []
                for line in (first_line, *handle):
                    if not line.startswith("#"):
                        if line.strip():
                            lines.append(line)
                        continue
                    comment = line.lstrip("#").strip()
                    key, _, value = comment.partition("=")
                    if key in (DATASET_METADATA, "vaxrank_dataset") and value.startswith("json:"):
                        comment = value.removeprefix("json:")
                    elif not (comment.startswith("{") and
                              ("selection_policy" in comment or "run_configuration" in comment)):
                        continue
                    try:
                        meta = json.loads(comment)
                    except json.JSONDecodeError:
                        continue
                    if isinstance(meta, dict):
                        payload = meta
                delimiter = "," if _logical_table_suffix(tsv_path) == ".csv" else "\t"
                reader = csv.DictReader(lines, delimiter=delimiter)

    policy_meta = (payload.get("selection") or {}).get("run_configuration")
    if policy_meta is None:
        policy_meta = payload.get("run_configuration", payload) or None
    selection = payload.get("selection") or {}
    if "source_ranking" in selection:
        return _source_records(selection["source_ranking"]), policy_meta, SOURCE_ORDER

    native_fields = {}
    if any(k in payload for k in ("antigens", "mutation_fragments", "antigen_pool", "fragment_pool")):
        from .epitope_dataset import native_target_fields
        native_fields = native_target_fields(payload, tsv_path)
    by_key: dict[str, dict[str, Any]] = {}
    bases = set()
    ascending = False
    for row in reader:
        # Native scoring and provenance use the consumer ID when provided,
        # then the observation ID, then the historical prediction ID.
        occurrence = row.get("vaxrank_prediction_id") or row.get("source_observation_id") or row.get("prediction_id")
        row.update(native_fields.get(occurrence, {}))
        key = _target_key_from_row(row)
        if not key:
            continue
        score = None
        lower_is_better = False
        for field in ("combined_score", "score", "target_epitope_score"):
            score = _parse_float(row.get(field))
            if score is not None:
                bases.add(f"Maximum prediction row {field}")
                break
        else:
            score = _parse_float(row.get("value"))
            kind = str(row.get("kind") or "").strip().lower()
            if score is not None:
                lower_is_better = not kind or "affinity" in kind or "ic50" in kind
                metric = " ".join(filter(None, (kind, str(row.get("unit") or "").strip())))
                bases.add(f"{'Minimum' if lower_is_better else 'Maximum'} prediction value ({metric or 'unspecified'})")
                ascending = lower_is_better
        expr = _parse_float(
            row.get("expression_score") or row.get("Variant allele RNA read count")
        )
        gene = str(row.get("gene_name") or row.get("gene") or "").strip()
        aa = str(row.get("amino_acids") or row.get("peptide") or "").strip()
        existing = by_key.get(key)
        better = False
        if existing is None:
            better = True
        elif score is not None:
            prev = existing["prediction_score"]
            if prev is None:
                better = True
            elif lower_is_better:
                better = score < prev
            else:
                better = score > prev
        if better:
            by_key[key] = {
                "target_key": key,
                "source_rank": 0,
                "source_identifier": row.get("source_identifier") or key,
                "gene_name": gene,
                "source_kind": str(row.get("source_kind") or "prediction_tsv").strip(),
                "variant_types": str(row.get("variant_types") or "").strip(),
                "rna_product": str(row.get("rna_product") or "").strip(),
                "amino_acids": aa,
                "sequence_kind": "window" if row.get("amino_acids") else "epitope",
                "prediction_score": score,
                "combined_score": None,
                "expression_score": expr,
                "target_epitope_score": _parse_float(row.get("target_epitope_score") or row.get("score")),
                "biological_evidence": "",
                "cta_targeting": "",
            }

    if len(bases) > 1:
        basis = MIXED_ORDER
    else:
        basis = next(iter(bases), UNSCORED)
    records = sorted(
        by_key.values(),
        key=lambda r: (
            (r["prediction_score"] if r["prediction_score"] is not None else float("inf"))
            if ascending
            else -(r["prediction_score"] if r["prediction_score"] is not None else float("-inf")),
            r["target_key"],
        ),
    )
    for rank_idx, rec in enumerate(records, start=1):
        # A mixture of units cannot order targets. Keep their identities for overlap.
        rank = rank_idx if basis != MIXED_ORDER and rec["prediction_score"] is not None else None
        rec["source_rank"] = rec["rank"] = rank
        if basis == MIXED_ORDER:
            rec["prediction_score"] = None
    return records, policy_meta, basis


def _load_ranked_csv(csv_path: Path) -> list[dict[str, Any]]:
    from .text_io import open_text_auto

    with open_text_auto(csv_path) as handle:
        reader = csv.DictReader(handle)
        columns = set(reader.fieldnames or ())
        if not (columns & {"source_identifier", "variant", "gene_name", "amino_acids", "peptide"}
                or {"chr", "pos", "ref", "alt"} <= columns):
            raise ValueError(f"Unrecognized ranked CSV header in {csv_path}")
        return _source_records(reader)


def _source_records(rows):
    records_by_key: dict[str, dict[str, Any]] = {}
    for row in rows:
        window_rank = _parse_int(row.get("window_rank"))
        if window_rank is not None and window_rank > 1:
            # Primary per-source record is window_rank == 1
            continue
        key = _target_key_from_row(row)
        if not key or key in records_by_key:
            continue
        source_rank = _parse_int(row.get("source_rank"))
        if source_rank is None:
            source_rank = len(records_by_key) + 1
        rec = {
            "target_key": key,
            "source_rank": source_rank,
            "source_identifier": str(row.get("source_identifier") or key).strip(),
            "gene_name": str(row.get("gene_name") or "").strip(),
            "source_kind": str(row.get("source_kind") or "").strip(),
            "variant_types": str(row.get("variant_types") or "").strip(),
            "rna_product": str(row.get("rna_product") or "").strip(),
            "amino_acids": str(row.get("amino_acids") or "").strip(),
            "combined_score": _parse_float(row.get("combined_score")),
            "expression_score": _parse_float(row.get("expression_score")),
            "target_epitope_score": _parse_float(row.get("target_epitope_score")),
            "biological_evidence": str(row.get("biological_evidence") or "").strip(),
            "cta_targeting": str(row.get("cta_targeting") or "").strip(),
        }
        records_by_key[key] = rec
    records = list(records_by_key.values())
    records.sort(key=lambda r: (r["source_rank"], r["target_key"]))
    for rank_idx, rec in enumerate(records, start=1):
        rec["rank"] = rank_idx
    return records


def _load_manifest(manifest_path: Path) -> list[dict[str, Any]]:
    from .text_io import open_text_auto

    with open_text_auto(manifest_path) as handle:
        data = json.load(handle)
    if isinstance(data, list):
        return [item for item in data if isinstance(item, dict)]
    if isinstance(data, dict) and isinstance(data.get("constructs"), list):
        return [item for item in data["constructs"] if isinstance(item, dict)]
    return []


def _find_ranked_csv(root: Path) -> Path | None:
    from .text_io import open_text_auto

    for name in (
        "ranked_candidates.csv",
        "ranked_candidates.csv.gz",
        "vaccine-peptides.csv",
        "vaccine_peptides.csv",
        "ranked-candidates.csv",
    ):
        cand = root / name
        if cand.is_file() and not _is_native_prediction_table(cand):
            return cand
    # Fallback: scan top-level CSV files for a vaxrank ranked schema
    for cand in sorted([*root.glob("*.csv"), *root.glob("*.csv.gz")]):
        if _is_native_prediction_table(cand):
            continue
        try:
            with open_text_auto(cand) as handle:
                header = next(csv.reader(handle), [])
        except OSError:
            continue
        if "amino_acids" in header and ("source_rank" in header or "combined_score" in header):
            return cand
    return None


def _find_predictions_table(root: Path) -> Path | None:
    """Find a native prediction dataset table (Parquet, TSV, or CSV) inside *root*."""
    for name in (
        "candidate_predictions.parquet",
        "candidate_predictions.tsv",
        "candidate_predictions.tsv.gz",
        "candidate_predictions.csv",
        "candidate_predictions.csv.gz",
    ):
        cand = root / name
        if cand.is_file():
            return cand
    for pattern in ("*.parquet", "*.tsv", "*.tsv.gz", "*.csv", "*.csv.gz"):
        for cand in sorted(root.glob(pattern)):
            if _is_native_prediction_table(cand):
                return cand
    return None


def _find_selection_policy_sidecars(root: Path) -> list[tuple[Path, dict[str, Any]]]:
    found: list[tuple[Path, dict[str, Any]]] = []
    for rel in ("selection_policy.json", "policy/selection_policy.json"):
        cand = root / rel
        if cand.is_file():
            try:
                with open(cand, encoding="utf-8") as handle:
                    data = json.load(handle)
                if isinstance(data, dict):
                    found.append((cand, data))
            except (OSError, json.JSONDecodeError):
                continue
    return found


def _policy_records_match(embedded: dict[str, Any], sidecar: dict[str, Any]) -> bool:
    emb_sha = embedded.get("effective_sha256")
    side_sha = sidecar.get("effective_sha256")
    if emb_sha and side_sha:
        return emb_sha == side_sha
    return _policy_summary(embedded) == _policy_summary(sidecar)


def load_run_bundle(path: str | Path, label: str | None = None) -> dict[str, Any]:
    """Load ranked candidates, emitted constructs, and policy metadata from a
    vaxrank output directory or a single ranked CSV / manifest JSON file.
    """
    p = Path(path).expanduser().resolve()
    if not p.exists():
        raise FileNotFoundError(f"Comparison input path does not exist: {p}")

    basis = SOURCE_ORDER
    resolved_label = label or p.name
    ranked: list[dict[str, Any]] = []
    peptide_manifest: list[dict[str, Any]] = []
    mrna_manifest: list[dict[str, Any]] = []
    policy_meta: dict[str, Any] | None = None
    policy_source: str | None = None
    policy_warnings: list[str] = []
    files_loaded: dict[str, str] = {}

    if p.is_file():
        suffix = _logical_table_suffix(p)
        if suffix in (".tsv", ".csv"):
            if _is_native_prediction_table(p) or suffix == ".tsv":
                ranked, policy_meta, basis = _load_predictions_tsv(p)
                files_loaded["predictions_tsv"] = str(p)
                if policy_meta is not None:
                    policy_source = "embedded_predictions_tsv"
            else:
                ranked = _load_ranked_csv(p)
                files_loaded["ranked_csv"] = str(p)
        elif suffix == ".json":
            entries = _load_manifest(p)
            for item in entries:
                mod = item.get("modality")
                if mod == "mrna":
                    mrna_manifest.append(item)
                else:
                    peptide_manifest.append(item)
            files_loaded["manifest_json"] = str(p)
        else:
            raise ValueError(
                f"Unsupported single-file comparison input {p}; pass a vaxrank output "
                f"directory, ranked_candidates.csv, native prediction table "
                f"(.tsv, .csv, .tsv.gz, .csv.gz), or manifest.json."
            )
    else:
        csv_path = _find_ranked_csv(p)
        if csv_path is not None:
            ranked = _load_ranked_csv(csv_path)
            files_loaded["ranked_csv"] = str(csv_path)

        tsv_path = _find_predictions_table(p)
        if tsv_path is not None and tsv_path.is_file():
            tsv_ranked, tsv_policy, tsv_basis = _load_predictions_tsv(tsv_path)
            files_loaded["predictions_tsv"] = str(tsv_path)
            if csv_path is None:
                ranked = tsv_ranked
                basis = tsv_basis
            if policy_meta is None and tsv_policy is not None:
                policy_meta = tsv_policy
                policy_source = "embedded_predictions_tsv"

        pep_path = p / "peptide" / "manifest.json"
        if pep_path.is_file():
            peptide_manifest = _load_manifest(pep_path)
            files_loaded["peptide_manifest"] = str(pep_path)

        mrna_path = p / "mrna" / "manifest.json"
        if mrna_path.is_file():
            mrna_manifest = _load_manifest(mrna_path)
            files_loaded["mrna_manifest"] = str(mrna_path)

        top_manifest = p / "manifest.json"
        if top_manifest.is_file() and not (peptide_manifest or mrna_manifest):
            entries = _load_manifest(top_manifest)
            for item in entries:
                if item.get("modality") == "mrna":
                    mrna_manifest.append(item)
                else:
                    peptide_manifest.append(item)
            files_loaded["manifest_json"] = str(top_manifest)

        sidecars = _find_selection_policy_sidecars(p)
        if policy_meta is not None:
            # Prefer embedded run metadata over optional loose sidecar files (#1166).
            for side_path, side_data in sidecars:
                if _policy_records_match(policy_meta, side_data):
                    files_loaded.setdefault("selection_policy_sidecar", str(side_path))
                else:
                    warning = (
                        f"Ignoring conflicting sidecar policy file {side_path} for run "
                        f"{resolved_label!r}; embedded policy metadata from "
                        f"{files_loaded.get('predictions_tsv', 'candidate_predictions.parquet')} "
                        f"takes precedence."
                    )
                    policy_warnings.append(warning)
                    logger.warning("%s", warning)
        elif sidecars:
            # Legacy directory fallback when no embedded run policy exists.
            side_path, side_data = sidecars[0]
            policy_meta = side_data
            policy_source = "sidecar_selection_policy"
            files_loaded["selection_policy"] = str(side_path)
            for extra_path, extra_data in sidecars[1:]:
                if not _policy_records_match(side_data, extra_data):
                    warning = (
                        f"Ignoring conflicting secondary sidecar policy file {extra_path} "
                        f"for run {resolved_label!r}; using {side_path}."
                    )
                    policy_warnings.append(warning)
                    logger.warning("%s", warning)

    if not ({"ranked_csv", "predictions_tsv"} & files_loaded.keys()):
        basis = UNSCORED
    if not (ranked or peptide_manifest or mrna_manifest or basis == SOURCE_ORDER):
        raise ValueError(
            f"No ranked candidates CSV or construct manifest.json found under {p}"
        )

    return {
        "label": resolved_label,
        "ranking_basis": basis,
        "path": str(p),
        "ranked": ranked,
        "peptide_manifest": peptide_manifest,
        "mrna_manifest": mrna_manifest,
        "policy": policy_meta,
        "policy_source": policy_source,
        "policy_warnings": policy_warnings,
        "files_loaded": files_loaded,
    }


def _average_ranks(values: list[float]) -> list[float]:
    n = len(values)
    indexed = sorted(range(n), key=lambda i: values[i])
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and values[indexed[j + 1]] == values[indexed[i]]:
            j += 1
        avg_rank = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[indexed[k]] = avg_rank
        i = j + 1
    return ranks


def _spearman_rho(xs: list[float], ys: list[float]) -> float | None:
    n = len(xs)
    if n < 2:
        return None
    rx = _average_ranks(xs)
    ry = _average_ranks(ys)
    mx = sum(rx) / n
    my = sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = math.sqrt(sum((a - mx) ** 2 for a in rx))
    dy = math.sqrt(sum((b - my) ** 2 for b in ry))
    if dx == 0.0 or dy == 0.0:
        return None
    return max(-1.0, min(1.0, num / (dx * dy)))


def _kendall_tau_b(xs: list[float], ys: list[float]) -> float | None:
    n = len(xs)
    if n < 2:
        return None
    concordant = 0
    discordant = 0
    ties_x = 0
    ties_y = 0
    for i in range(n - 1):
        for j in range(i + 1, n):
            dx = xs[i] - xs[j]
            dy = ys[i] - ys[j]
            if dx == 0 and dy == 0:
                continue
            if dx == 0:
                ties_x += 1
            elif dy == 0:
                ties_y += 1
            elif (dx > 0 and dy > 0) or (dx < 0 and dy < 0):
                concordant += 1
            else:
                discordant += 1
    denom = math.sqrt(
        (concordant + discordant + ties_x) * (concordant + discordant + ties_y)
    )
    if denom == 0.0:
        return None
    return max(-1.0, min(1.0, (concordant - discordant) / denom))


def _is_proxy_expression(rec: dict[str, Any] | None) -> bool:
    if not rec:
        return False
    ev = (rec.get("biological_evidence") or "").lower()
    return "proxy" in ev or "dna-only" in ev or "dna_only" in ev


def _has_safety_flag(rec: dict[str, Any] | None) -> bool:
    if not rec:
        return False
    text = f"{rec.get('biological_evidence', '')} {rec.get('cta_targeting', '')}".lower()
    return "unsafe" in text or "self_overlap" in text or "excluded" in text


def _sequence_match(a, b):
    if not a or not b or not a["amino_acids"] or not b["amino_acids"]:
        return "n/a"
    if a.get("sequence_kind", "window") != b.get("sequence_kind", "window"):
        return "n/a"
    return "exact" if a["amino_acids"] == b["amino_acids"] else "shifted"


def _attribute_target_change(
    rec_a: dict[str, Any] | None,
    rec_b: dict[str, Any] | None,
    *,
    policy: ComparePolicy,
    policies_differ: bool,
) -> list[str]:
    reasons: list[str] = []

    if rec_a is None and rec_b is not None:
        if _is_proxy_expression(rec_b):
            reasons.append("gained_via_dna_proxy_expression")
        elif rec_b.get("rna_product") or (rec_b.get("expression_score") or 0) > 0:
            reasons.append("gained_with_rna_or_filter_inclusion")
        else:
            reasons.append("only_in_run_b")
        return reasons

    if rec_b is None and rec_a is not None:
        if _has_safety_flag(rec_a):
            reasons.append("dropped_safety_or_cta_exclusion")
        elif _is_proxy_expression(rec_a):
            reasons.append("dropped_without_rna_support")
        else:
            reasons.append("only_in_run_a")
        return reasons

    assert rec_a is not None and rec_b is not None
    if _sequence_match(rec_a, rec_b) == "shifted":
        reasons.append("peptide_window_shift")

    proxy_a = _is_proxy_expression(rec_a)
    proxy_b = _is_proxy_expression(rec_b)
    if proxy_a != proxy_b:
        reasons.append("expression_source_change_rna_vs_proxy")

    expr_a = rec_a.get("expression_score")
    expr_b = rec_b.get("expression_score")
    if expr_a is not None and expr_b is not None:
        if (expr_a == 0) != (expr_b == 0):
            reasons.append("expression_support_shift")
        elif expr_a > 0 and expr_b > 0:
            fold = max(expr_a / expr_b, expr_b / expr_a)
            if fold >= policy.expression_fold_change_threshold:
                reasons.append("expression_tpm_or_read_shift")
    elif (expr_a is None) != (expr_b is None):
        reasons.append("expression_availability_change")

    epi_a = rec_a.get("target_epitope_score")
    epi_b = rec_b.get("target_epitope_score")
    if epi_a is not None and epi_b is not None:
        denom = max(abs(epi_a), abs(epi_b), 1e-9)
        if abs(epi_a - epi_b) / denom >= policy.score_relative_change_threshold:
            reasons.append("epitope_score_shift")

    score_a = rec_a.get("combined_score")
    score_b = rec_b.get("combined_score")
    if score_a is not None and score_b is not None:
        denom = max(abs(score_a), abs(score_b), 1e-9)
        if abs(score_a - score_b) / denom >= policy.score_relative_change_threshold:
            if "epitope_score_shift" not in reasons:
                reasons.append("policy_or_combined_score_shift")

    if policies_differ and not reasons and rec_a["rank"] != rec_b["rank"]:
        reasons.append("policy_change")

    if not reasons:
        if rec_a["rank"] != rec_b["rank"]:
            reasons.append("rank_displacement")
        else:
            reasons.append("unchanged")
    return reasons


def _extract_peptide_slots(manifest: list[dict[str, Any]]) -> list[dict[str, Any]]:
    slots = []
    for entry in manifest:
        cname = str(entry.get("name") or "")
        pool = entry.get("pool")
        antigens = entry.get("antigens") or []
        if antigens:
            for ag in antigens:
                slots.append({
                    "construct_name": cname,
                    "antigen_label": str(ag.get("name") or ""),
                    "sequence": str(ag.get("aa") or entry.get("sequence") or "").strip(),
                    "pool": pool,
                })
        else:
            seq = str(entry.get("sequence") or "").strip()
            names = list(entry.get("antigen_names") or [])
            label = names[0] if names else cname
            slots.append({
                "construct_name": cname,
                "antigen_label": label,
                "sequence": seq,
                "pool": pool,
            })
    return slots


def _extract_mrna_slots(manifest: list[dict[str, Any]]) -> list[dict[str, Any]]:
    slots = []
    for entry in manifest:
        cname = str(entry.get("name") or "")
        antigens = entry.get("antigens") or []
        if antigens:
            for ag in antigens:
                slots.append({
                    "construct_name": cname,
                    "antigen_label": str(ag.get("name") or ""),
                    "sequence": str(ag.get("aa") or ""),
                    "genes": list(ag.get("gene_names") or []),
                })
        else:
            for name in entry.get("antigen_names") or []:
                slots.append({
                    "construct_name": cname,
                    "antigen_label": str(name),
                    "sequence": "",
                    "genes": [],
                })
    return slots


def _sequences_overlap(seq_a: str, seq_b: str, min_overlap: int = 8) -> bool:
    if not seq_a or not seq_b:
        return False
    if seq_a in seq_b or seq_b in seq_a:
        return True
    k = min(min_overlap, len(seq_a), len(seq_b))
    if k < 4:
        return False
    kmers_a = {seq_a[i:i + k] for i in range(len(seq_a) - k + 1)}
    return any(seq_b[i:i + k] in kmers_a for i in range(len(seq_b) - k + 1))


def _diff_modality_slots(
    slots_a: list[dict[str, Any]],
    slots_b: list[dict[str, Any]],
    *,
    construct_count_a: int,
    construct_count_b: int,
) -> dict[str, Any]:
    if not slots_a and not slots_b:
        return {"available": False}

    # 1-to-1 exact sequence matching preserves exact slot accounting when
    # duplicate sequences appear across constructs.
    exact_matches = []
    matched_a_exact: set[int] = set()
    matched_b_exact: set[int] = set()
    for idx_a, sa in enumerate(slots_a):
        seq = sa["sequence"]
        if not seq:
            continue
        for idx_b, sb in enumerate(slots_b):
            if idx_b in matched_b_exact:
                continue
            if sb["sequence"] == seq:
                matched_a_exact.add(idx_a)
                matched_b_exact.add(idx_b)
                exact_matches.append({
                    "sequence": seq,
                    "antigen_a": sa["antigen_label"],
                    "antigen_b": sb["antigen_label"],
                    "construct_a": sa["construct_name"],
                    "construct_b": sb["construct_name"],
                    **({"pool_a": sa.get("pool"), "pool_b": sb.get("pool")}
                       if (sa.get("pool") is not None or sb.get("pool") is not None)
                       else {}),
                })
                break

    rem_a = [sa for idx_a, sa in enumerate(slots_a) if idx_a not in matched_a_exact]
    rem_b = [sb for idx_b, sb in enumerate(slots_b) if idx_b not in matched_b_exact]

    shifted_windows = []
    matched_b_indices: set[int] = set()
    dropped = []
    for sa in rem_a:
        match_idx = None
        for idx_b, sb in enumerate(rem_b):
            if idx_b in matched_b_indices:
                continue
            same_label = bool(sa["antigen_label"] and sa["antigen_label"] == sb["antigen_label"])
            overlap = _sequences_overlap(sa["sequence"], sb["sequence"])
            if same_label or overlap:
                match_idx = idx_b
                break
        if match_idx is not None:
            matched_b_indices.add(match_idx)
            sb = rem_b[match_idx]
            shifted_windows.append({
                "antigen_a": sa["antigen_label"],
                "antigen_b": sb["antigen_label"],
                "sequence_a": sa["sequence"],
                "sequence_b": sb["sequence"],
                "construct_a": sa["construct_name"],
                "construct_b": sb["construct_name"],
            })
        else:
            dropped.append(sa)

    added = [sb for idx_b, sb in enumerate(rem_b) if idx_b not in matched_b_indices]

    return {
        "available": True,
        "construct_count_a": construct_count_a,
        "construct_count_b": construct_count_b,
        "slot_count_a": len(slots_a),
        "slot_count_b": len(slots_b),
        "exact_match_count": len(exact_matches),
        "shifted_window_count": len(shifted_windows),
        "dropped_count": len(dropped),
        "added_count": len(added),
        "exact_matches": exact_matches,
        "shifted_windows": shifted_windows,
        "dropped_from_a": dropped,
        "added_in_b": added,
    }


def _emitted_policy_windows(entries):
    """Index exact antigen sequences and contributing candidate windows from a manifest."""
    windows = {}
    for product in entries:
        antigens = product.get("antigens")
        if not antigens:
            # A legacy multi-antigen sequence can include linkers.
            if product.get("modality") != "peptide" or len(product.get("antigen_names", ())) != 1:
                return None
            antigens = [dict(aa=product.get("sequence"))]
        for antigen in antigens:
            if not antigen.get("aa"):
                return None
            sources = windows.setdefault(antigen["aa"], set())
            sources.update((s.get("source_identifier"), s.get("candidate_sequence")) for s in antigen.get("sources", ()))
    return windows


def _compare_longitudinal_selection(a, b):
    configs = [run.get("policy") or {} for run in (a, b)]
    audits = [cfg.get("longitudinal_selection") for cfg in configs]
    left, right = audits
    if not left or not right:
        return None
    same_inputs = all(left.get(k) and left[k] == right.get(k) for k in ("candidates_sha256", "observations_sha256"))
    comparable = (a.get("ranking_basis") == b.get("ranking_basis") == SOURCE_ORDER and same_inputs
                  and all(configs[0].get(k) == configs[1].get(k) for k in
                          ("effective_vaccine_peptides", "effective_epitopes", "effective_design", "effective_constructs")))
    indices = []
    for audit in (left, right):
        index = {}
        for decision in audit["decisions"]:
            for window in decision["windows"]:
                key = window["source_identifier"], window["sequence"]
                rank = decision["selected_rank"] if window["eligible"] else None
                results = ", ".join(f"{r['assay']} {r['status']}" for r in window["assessments"])
                label = f"{decision['source_identifier']}: {window['reason']}"
                if rank:
                    label += f" (source rank {rank})"
                index.setdefault(key, set()).add(f"{label} [{results}]" if results else label)
        indices.append(index)
    modalities: dict[str, Any] = {}
    result: dict[str, Any] = dict(
        policy_a=left["policy"]["name"], policy_b=right["policy"]["name"],
        matched_inputs_and_design=bool(comparable), modalities=modalities)
    for modality in known_modalities():
        key = modality + "_manifest"
        # Modern --output-dir runs emit a single combined manifest_json rather
        # than separate {modality}_manifest files; allow either layout when comparing.
        has_explicit = [key in run.get("files_loaded", {}) for run in (a, b)]
        has_combined = ["manifest_json" in run.get("files_loaded", {}) for run in (a, b)]
        if not all(e or c for e, c in zip(has_explicit, has_combined)):
            continue
        if not all(has_explicit):
            declared = all(
                modality in ((cfg.get("effective_design") or {}).get("vaccine_types") or ())
                for cfg in configs
            )
            if not any(run.get(key) for run in (a, b)) and not declared:
                continue
        emitted_a, emitted_b = (_emitted_policy_windows(run[key]) for run in (a, b))
        if emitted_a is None or emitted_b is None:
            continue
        changes = []
        for seq in sorted(emitted_a.keys() | emitted_b.keys()):
            change = "shared" if seq in emitted_a and seq in emitted_b else "lost" if seq in emitted_a else "gained"
            sources = emitted_a.get(seq, set()) | emitted_b.get(seq, set())
            entry: dict[str, Any] = dict(sequence=seq, change=change)
            if comparable and sources:
                for label, index in zip(("decisions_a", "decisions_b"), indices):
                    entry[label] = sorted({r for source in sources for r in index.get(source, ())})
            changes.append(entry)
        modalities[modality] = changes
    return result


def _policy_summary(policy_meta: dict[str, Any] | None) -> dict[str, Any]:
    if not policy_meta:
        return {}
    out: dict[str, Any] = {}
    for key in (
        "name", "policy_name", "digest", "sha256", "policy_sha256", "effective_sha256",
    ):
        if key in policy_meta and policy_meta[key] is not None:
            out[key] = policy_meta[key]
    vp = policy_meta.get("vaccine_peptides") or policy_meta.get("effective_vaccine_peptides") or {}
    if isinstance(vp, dict) and vp.get("combined_score_expr"):
        out["combined_score_expr"] = vp["combined_score_expr"]
    if isinstance(policy_meta.get("effective_design"), dict):
        eff_design = policy_meta["effective_design"]
        if eff_design.get("vaccine_types"):
            out["vaccine_types"] = eff_design["vaccine_types"]
        if eff_design.get("max_ranked_sources") is not None:
            out["max_ranked_sources"] = eff_design["max_ranked_sources"]
    return out


def compare_runs(
    run_a: str | Path | dict[str, Any],
    run_b: str | Path | dict[str, Any],
    *,
    policy: ComparePolicy | dict[str, Any] | None = None,
    label_a: str | None = None,
    label_b: str | None = None,
) -> dict[str, Any]:
    """Compare two vaxrank runs and return a structured comparison summary."""
    resolved_policy = ComparePolicy.resolve(policy)
    bundle_a: dict[str, Any] = (
        run_a if isinstance(run_a, dict)
        else load_run_bundle(run_a, label=label_a)
    )
    bundle_b: dict[str, Any] = (
        run_b if isinstance(run_b, dict)
        else load_run_bundle(run_b, label=label_b)
    )
    if label_a:
        bundle_a = {**bundle_a, "label": label_a}
    if label_b:
        bundle_b = {**bundle_b, "label": label_b}

    ranked_a = bundle_a["ranked"]
    ranked_b = bundle_b["ranked"]
    basis_a = bundle_a.get("ranking_basis", SOURCE_ORDER)
    basis_b = bundle_b.get("ranking_basis", SOURCE_ORDER)
    longitudinal_diff = _compare_longitudinal_selection(bundle_a, bundle_b)
    comparable = basis_a == basis_b and basis_a not in (MIXED_ORDER, UNSCORED)
    if longitudinal_diff:
        exprs = [_policy_summary(run.get("policy")).get("combined_score_expr") for run in (bundle_a, bundle_b)]
        if all(exprs) and exprs[0] != exprs[1]:
            comparable = False
    by_key_a = {r["target_key"]: r for r in ranked_a}
    by_key_b = {r["target_key"]: r for r in ranked_b}

    keys_a = [r["target_key"] for r in ranked_a]
    keys_b = [r["target_key"] for r in ranked_b]
    set_a = set(keys_a)
    set_b = set(keys_b)
    shared_keys = [k for k in keys_a if k in set_b]
    only_a_keys = [k for k in keys_a if k not in set_b]
    only_b_keys = [k for k in keys_b if k not in set_a]

    shared_ranked = [k for k in shared_keys if by_key_a[k]["rank"] is not None and by_key_b[k]["rank"] is not None]
    shared_ranks_a = [by_key_a[k]["rank"] for k in shared_ranked]
    shared_ranks_b = [by_key_b[k]["rank"] for k in shared_ranked]
    spearman = _spearman_rho(shared_ranks_a, shared_ranks_b) if comparable else None
    kendall = _kendall_tau_b(shared_ranks_a, shared_ranks_b) if comparable else None

    pol_a = _policy_summary(bundle_a.get("policy"))
    pol_b = _policy_summary(bundle_b.get("policy"))
    policies_differ = bool(pol_a and pol_b and pol_a != pol_b)

    # Top-K overlap statistics
    ordered_a = [k for k in keys_a if by_key_a[k]["rank"] is not None]
    ordered_b = [k for k in keys_b if by_key_b[k]["rank"] is not None]
    top_k_stats = {}
    for k in resolved_policy.top_k_values:
        tk_a = set(ordered_a[:k])
        tk_b = set(ordered_b[:k])
        overlap = tk_a & tk_b
        union = tk_a | tk_b
        matches = [_sequence_match(by_key_a[key], by_key_b[key]) for key in overlap]
        top_k_stats[str(k)] = {
            "k": k,
            "count_a": len(tk_a),
            "count_b": len(tk_b),
            "overlap_count": len(overlap),
            "jaccard": round(len(overlap) / len(union), 6) if union else None,
            "gained_in_b_count": len(tk_b - tk_a),
            "lost_from_a_count": len(tk_a - tk_b),
            "exact_sequence_matches": matches.count("exact"),
            "shifted_window_matches": matches.count("shifted"),
        }

    # Build unified per-target comparison table
    pk = resolved_policy.primary_top_k
    pk_a = set(ordered_a[:pk])
    pk_b = set(ordered_b[:pk])
    all_keys = list(dict.fromkeys([*keys_a, *keys_b]))

    target_rows = []
    gained_top_k = []
    lost_top_k = []
    notable_movers = []
    shifted_window_targets = []
    attribution_counts: dict[str, int] = {}

    for key in all_keys:
        ra = by_key_a.get(key)
        rb = by_key_b.get(key)
        rank_a = ra["rank"] if ra else None
        rank_b = rb["rank"] if rb else None
        rank_delta = (rank_a - rank_b) if (rank_a is not None and rank_b is not None) else None
        in_pk_a = key in pk_a
        in_pk_b = key in pk_b
        if in_pk_a and in_pk_b:
            top_k_status = f"retained_top_{pk}"
        elif in_pk_b and not in_pk_a:
            top_k_status = f"gained_in_top_{pk}"
        elif in_pk_a and not in_pk_b:
            top_k_status = f"lost_from_top_{pk}"
        else:
            top_k_status = "outside_top_k"

        status = (
            "shared" if (ra and rb)
            else ("only_in_a" if ra else "only_in_b")
        )
        seq_a = ra["amino_acids"] if ra else ""
        seq_b = rb["amino_acids"] if rb else ""
        seq_match = _sequence_match(ra, rb)

        if not comparable:
            reasons = ["incomparable_rankings"]
        elif longitudinal_diff and not longitudinal_diff["matched_inputs_and_design"]:
            reasons = [status if status != "shared" else "source_rank_changed" if rank_delta else "same_source_rank"]
        elif basis_a == basis_b == SOURCE_ORDER:
            reasons = _attribute_target_change(
                ra, rb, policy=resolved_policy, policies_differ=policies_differ)
        elif status == "shared" and rank_delta is None:
            reasons = ["missing_prediction_score"]
        elif status == "shared":
            reasons = ["prediction_rank_shift" if rank_delta else "unchanged_prediction_rank"]
        else:
            reasons = [status]
        if in_pk_a or in_pk_b:
            for reason in reasons:
                attribution_counts[reason] = attribution_counts.get(reason, 0) + 1

        ref_row = rb if rb is not None else ra
        assert ref_row is not None
        row: dict[str, Any] = {
            "target_key": key,
            "source_identifier": ref_row["source_identifier"],
            "gene_name": ref_row["gene_name"],
            "source_kind": ref_row["source_kind"],
            "status": status,
            "top_k_status": top_k_status,
            "rank_a": rank_a,
            "rank_b": rank_b,
            "rank_delta": rank_delta,
            "score_a": ra.get("prediction_score", ra["combined_score"]) if ra else None,
            "ranking_basis_a": basis_a,
            "score_b": rb.get("prediction_score", rb["combined_score"]) if rb else None,
            "ranking_basis_b": basis_b,
            "expression_a": ra["expression_score"] if ra else None,
            "expression_b": rb["expression_score"] if rb else None,
            "epitope_score_a": ra["target_epitope_score"] if ra else None,
            "epitope_score_b": rb["target_epitope_score"] if rb else None,
            "amino_acids_a": seq_a,
            "amino_acids_b": seq_b,
            "sequence_match": seq_match,
            "attribution": reasons,
        }
        target_rows.append(row)
        if seq_match == "shifted":
            shifted_window_targets.append(row)
        if in_pk_b and not in_pk_a:
            gained_top_k.append(row)
        elif in_pk_a and not in_pk_b:
            lost_top_k.append(row)
        elif (comparable and rank_delta is not None
              and abs(rank_delta) >= resolved_policy.rank_shift_highlight_threshold):
            notable_movers.append(row)

    gained_top_k.sort(key=lambda r: (r["rank_b"] or 10**9, r["target_key"]))
    lost_top_k.sort(key=lambda r: (r["rank_a"] or 10**9, r["target_key"]))
    notable_movers.sort(key=lambda r: (-abs(int(r["rank_delta"] or 0)), r["target_key"]))
    shifted_window_targets.sort(key=lambda r: (r["rank_b"] or 10**9, r["target_key"]))

    # Construct diffs
    peptide_diff = _diff_modality_slots(
        _extract_peptide_slots(bundle_a["peptide_manifest"]),
        _extract_peptide_slots(bundle_b["peptide_manifest"]),
        construct_count_a=len(bundle_a["peptide_manifest"]),
        construct_count_b=len(bundle_b["peptide_manifest"]),
    )
    mrna_diff = _diff_modality_slots(
        _extract_mrna_slots(bundle_a["mrna_manifest"]),
        _extract_mrna_slots(bundle_b["mrna_manifest"]),
        construct_count_a=len(bundle_a["mrna_manifest"]),
        construct_count_b=len(bundle_b["mrna_manifest"]),
    )

    return {
        "schema": "vaxrank.comparison.v1",
        "policy": resolved_policy.to_dict(),
        "run_a": {
            "label": bundle_a["label"],
            "ranking_basis": basis_a,
            "path": bundle_a["path"],
            "ranked_count": len(ordered_a),
            "files_loaded": bundle_a["files_loaded"],
            "policy": pol_a,
            "policy_source": bundle_a.get("policy_source"),
            "policy_warnings": list(bundle_a.get("policy_warnings") or ()),
        },
        "run_b": {
            "label": bundle_b["label"],
            "ranking_basis": basis_b,
            "path": bundle_b["path"],
            "ranked_count": len(ordered_b),
            "files_loaded": bundle_b["files_loaded"],
            "policy": pol_b,
            "policy_source": bundle_b.get("policy_source"),
            "policy_warnings": list(bundle_b.get("policy_warnings") or ()),
        },
        "policy_warnings": [
            *(bundle_a.get("policy_warnings") or ()),
            *(bundle_b.get("policy_warnings") or ()),
        ],
        "policies_differ": policies_differ,
        "rank_preservation": {
            "comparable": comparable,
            "total_unique_targets": len(all_keys),
            "shared_target_count": len(shared_keys),
            "only_in_a_count": len(only_a_keys),
            "only_in_b_count": len(only_b_keys),
            "spearman_rho": round(spearman, 6) if spearman is not None else None,
            "kendall_tau_b": round(kendall, 6) if kendall is not None else None,
            "top_k": top_k_stats,
        },
        "primary_top_k": pk,
        "attribution_summary": attribution_counts,
        "gained_in_top_k": gained_top_k,
        "lost_from_top_k": lost_top_k,
        "notable_rank_movers": notable_movers,
        "shifted_window_targets": shifted_window_targets,
        "longitudinal_selection": longitudinal_diff,
        "construct_diffs": {
            "peptide": peptide_diff,
            "mrna": mrna_diff,
        },
        "targets": target_rows,
    }


def _fmt_num(value: float | None, digits: int = 3) -> str:
    if value is None:
        return "n/a"
    return f"{value:.{digits}f}"


def render_comparison_ascii(comparison: dict[str, Any]) -> str:
    """Render a concise ASCII diff report for two vaxrank runs."""
    ra = comparison["run_a"]
    rb = comparison["run_b"]
    rp = comparison["rank_preservation"]
    pk = comparison["primary_top_k"]

    lines = [
        "=== Vaxrank Run Comparison ===",
        f"Run A: {ra['label']} ({ra['ranked_count']} ranked targets, {ra.get('ranking_basis', 'Ranking basis unavailable')}) — {ra['path']}",
        f"Run B: {rb['label']} ({rb['ranked_count']} ranked targets, {rb.get('ranking_basis', 'Ranking basis unavailable')}) — {rb['path']}",
    ]
    for warning in comparison.get("policy_warnings") or ():
        lines.append(f"Warning: {warning}")
    lines += [
        "",
        "--- Rank Preservation ---",
        f"Shared targets: {rp['shared_target_count']} / {rp['total_unique_targets']} "
        f"(only in A: {rp['only_in_a_count']}, only in B: {rp['only_in_b_count']})",
        f"Spearman rho: {_fmt_num(rp['spearman_rho'])} | "
        f"Kendall tau-b: {_fmt_num(rp['kendall_tau_b'])}",
    ]
    if rp.get("comparable") is False:
        lines.append("Ranking bases do not support a rank correlation or cause of change.")
    for k_str, stats in rp["top_k"].items():
        lines.append(
            f"  Top-{k_str}: overlap {stats['overlap_count']} "
            f"(Jaccard {_fmt_num(stats['jaccard'])}; +{stats['gained_in_b_count']} gained, "
            f"-{stats['lost_from_a_count']} lost; "
            f"exact seq {stats['exact_sequence_matches']}, "
            f"shifted window {stats['shifted_window_matches']})"
        )

    lines.append("")
    lines.append(f"--- Gained in Top-{pk} ({rb['label']}) [{len(comparison['gained_in_top_k'])}] ---")
    if comparison["gained_in_top_k"]:
        for row in comparison["gained_in_top_k"]:
            lines.append(
                f"  #{row['rank_b']} (was {row['rank_a'] or 'absent'}) "
                f"{row['gene_name'] or row['source_identifier']} ({row['target_key']}): "
                f"score {_fmt_num(row['score_a'])} -> {_fmt_num(row['score_b'])} "
                f"[{', '.join(row['attribution'])}]"
            )
    else:
        lines.append("  (none)")

    lines.append("")
    lines.append(f"--- Lost from Top-{pk} ({ra['label']}) [{len(comparison['lost_from_top_k'])}] ---")
    if comparison["lost_from_top_k"]:
        for row in comparison["lost_from_top_k"]:
            lines.append(
                f"  was #{row['rank_a']} (now {row['rank_b'] or 'absent'}) "
                f"{row['gene_name'] or row['source_identifier']} ({row['target_key']}): "
                f"score {_fmt_num(row['score_a'])} -> {_fmt_num(row['score_b'])} "
                f"[{', '.join(row['attribution'])}]"
            )
    else:
        lines.append("  (none)")

    if comparison.get("shifted_window_targets"):
        lines.append("")
        lines.append(
            f"--- Shifted Peptide Windows [{len(comparison['shifted_window_targets'])}] ---"
        )
        for row in comparison["shifted_window_targets"]:
            lines.append(
                f"  #{row['rank_a']} -> #{row['rank_b']} "
                f"{row['gene_name'] or row['source_identifier']}: "
                f"{row['amino_acids_a']} -> {row['amino_acids_b']} "
                f"[{', '.join(row['attribution'])}]"
            )

    for mod in known_modalities():
        diff = comparison["construct_diffs"][mod]
        if not diff.get("available"):
            continue
        lines.append("")
        lines.append(f"--- Emitted {mod.upper()} Construct Diff ---")
        lines.append(
            f"Constructs: {diff['construct_count_a']} -> {diff['construct_count_b']} | "
            f"Antigen slots: {diff['slot_count_a']} -> {diff['slot_count_b']}"
        )
        lines.append(
            f"Exact sequence matches: {diff['exact_match_count']} | "
            f"Shifted windows: {diff['shifted_window_count']} | "
            f"Added: {diff['added_count']} | Dropped: {diff['dropped_count']}"
        )
        for item in diff.get("shifted_windows", ()):
            lines.append(
                f"  [shifted] {item['antigen_a']}: {item['sequence_a']} -> {item['sequence_b']}"
            )
        for item in diff.get("added_in_b", ()):
            lines.append(
                f"  [added]   {item['antigen_label']} ({item['construct_name']}): {item['sequence']}"
            )
        for item in diff.get("dropped_from_a", ()):
            lines.append(
                f"  [dropped] {item['antigen_label']} ({item['construct_name']}): {item['sequence']}"
            )
    longitudinal = comparison.get("longitudinal_selection")
    if longitudinal:
        lines.append(f"Longitudinal selection: {longitudinal['policy_a']} -> {longitudinal['policy_b']}")
        if not longitudinal['matched_inputs_and_design']:
            lines.append("Candidate evidence, rankings or design settings differ or lack provenance.")
        for modality, changes in longitudinal['modalities'].items():
            for change in changes:
                lines.append(f"{modality} {change['change']}: {change['sequence']}")
                for label in ('a', 'b'):
                    for decision in change.get('decisions_' + label, ()):
                        lines.append(f"  {label.upper()}: {decision}")
    return "\n".join(lines) + "\n"


def render_comparison_html(comparison: dict[str, Any]) -> str:
    """Render a self-contained HTML comparison report via Jinja2 template."""
    from jinja2 import Environment, PackageLoader, select_autoescape

    env = Environment(
        loader=PackageLoader("vaxrank", "templates"),
        autoescape=select_autoescape(("html", "xml")),
    )
    template = env.get_template("compare_report.html")
    return template.render(
        comparison=comparison,
        run_a=comparison["run_a"],
        run_b=comparison["run_b"],
        rp=comparison["rank_preservation"],
        primary_top_k=comparison["primary_top_k"],
        policies_differ=comparison.get("policies_differ", False),
        fmt_num=_fmt_num,
    )


def write_comparison_outputs(
    comparison: dict[str, Any],
    output_dir: str | Path,
    *,
    policy: ComparePolicy | dict[str, Any] | None = None,
) -> dict[str, str]:
    """Write structured JSON, CSV, ASCII, HTML, and optional PDF comparison outputs."""
    resolved_policy = ComparePolicy.resolve(
        policy if policy is not None else comparison.get("policy")
    )
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    written: dict[str, str] = {}

    json_path = out / "comparison_summary.json"
    with open(json_path, "w", encoding="utf-8") as handle:
        json.dump(comparison, handle, indent=2, allow_nan=False)
    written["json"] = str(json_path)

    csv_path = out / "comparable_targets.csv"
    fieldnames = [
        "target_key", "source_identifier", "gene_name", "source_kind",
        "status", "top_k_status", "rank_a", "rank_b", "rank_delta",
        "score_a", "score_b", "ranking_basis_a", "ranking_basis_b", "expression_a", "expression_b",
        "epitope_score_a", "epitope_score_b",
        "amino_acids_a", "amino_acids_b", "sequence_match", "attribution",
    ]
    with open(csv_path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in comparison["targets"]:
            flat = dict(row)
            flat["attribution"] = ";".join(row["attribution"])
            writer.writerow(flat)
    written["csv"] = str(csv_path)

    txt_path = out / "comparison_report.txt"
    txt_path.write_text(render_comparison_ascii(comparison), encoding="utf-8")
    written["ascii"] = str(txt_path)

    html_content = render_comparison_html(comparison)
    html_path = out / "comparison_report.html"
    html_path.write_text(html_content, encoding="utf-8")
    written["html"] = str(html_path)

    if resolved_policy.include_pdf:
        pdf_path = out / "comparison_report.pdf"
        import weasyprint
        weasyprint.HTML(string=html_content).write_pdf(str(pdf_path))
        written["pdf"] = str(pdf_path)

    return written
