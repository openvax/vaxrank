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

"""Whole-gene cohort proxy expression from OncoRef for DNA-only ranking.

Cohort reference expression (e.g. TCGA/Treehouse median clean TPM for ``SKCM``)
is a prior over whether a gene is expressed in a given human cancer type when
patient tumor RNA-seq is unavailable. It is *never* treated as observed patient
RNA-seq reads: provenance stays explicitly labeled as cohort proxy expression
and ``n_alt_reads`` remains 0.
"""

from dataclasses import dataclass
import math
from pathlib import Path
import re
from typing import Optional

HUMAN_TAXON_ID = 9606
PATIENT_BULK_RNA_CODE = "patient_bulk_rna"


def _optional_float(value) -> Optional[float]:
    if value is None:
        return None
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        return None
    return parsed if math.isfinite(parsed) else None


def _optional_int(value) -> Optional[int]:
    parsed = _optional_float(value)
    return int(round(parsed)) if parsed is not None else None


_ENSEMBL_NUMERIC_VERSION_RE = re.compile(r"^(ENS[A-Z0-9]*?)\.\d+(?=$|_)", re.IGNORECASE)


def _normalize_gene_id(gene_id: Optional[str]) -> str:
    if not gene_id or not isinstance(gene_id, str):
        return ""
    cleaned = gene_id.strip().upper()
    if cleaned.startswith("ENS"):
        # Strip only the numeric Ensembl/GENCODE version (.N), preserving locus
        # suffixes such as GENCODE _PAR_Y (#1077).
        cleaned = _ENSEMBL_NUMERIC_VERSION_RE.sub(r"\1", cleaned)
    return cleaned


def _normalize_symbol(symbol: Optional[str]) -> str:
    if not symbol or not isinstance(symbol, str):
        return ""
    return symbol.strip().upper()


def _clean_cell_text(value) -> str:
    if value is None:
        return ""
    if isinstance(value, float) and math.isnan(value):
        return ""
    text = str(value).strip()
    if not text or text.lower() in ("nan", "none"):
        return ""
    return text


@dataclass(frozen=True)
class ProxyGeneExpression:
    """Whole-gene cohort expression summary for one gene from OncoRef."""

    tpm: float
    cancer_code: str
    q1_tpm: Optional[float] = None
    q3_tpm: Optional[float] = None
    n_samples: Optional[int] = None
    source_cohort: str = ""
    normalization: str = "tpm_clean"
    data_version: str = ""
    matched_by: str = ""


class OncoRefProxyExpressionLookup:
    """Fast whole-gene median TPM lookup for a single OncoRef human cancer type.

    Parameters
    ----------
    cancer_type : str
        Canonical OncoRef cancer code (e.g. ``SKCM``, ``BRCA``, ``SARC_OS``)
        or common-name alias (e.g. ``melanoma``, ``breast``, ``osteosarcoma``).
    """

    def __init__(self, cancer_type: str):
        if not isinstance(cancer_type, str) or not cancer_type.strip():
            raise ValueError("--proxy-expression-cancer-type must be a non-empty cancer code or name")
        try:
            import oncoref
        except ImportError as error:
            raise ValueError(
                "--proxy-expression-cancer-type requires the `oncoref` package to be installed"
            ) from error

        self.requested_cancer_type = cancer_type.strip()
        self.cancer_code = oncoref.resolve_cancer_type(self.requested_cancer_type)
        df = oncoref.cancer_reference_expression(self.cancer_code)
        if df is None or df.empty:
            raise ValueError(
                f"OncoRef has no whole-gene reference expression cohort for cancer type "
                f"{self.cancer_code!r} (requested as {self.requested_cancer_type!r})."
            )

        meta = {}
        if hasattr(oncoref, "cancer_reference_expression_source_metadata"):
            try:
                meta = oncoref.cancer_reference_expression_source_metadata(self.cancer_code) or {}
            except Exception:
                meta = {}
        self.source_cohort = str(
            meta.get("source_cohort")
            or (df["source_cohort"].dropna().iloc[0] if "source_cohort" in df and not df["source_cohort"].dropna().empty else "")
        )
        self.source_project = str(
            meta.get("source_project")
            or (df["source_project"].dropna().iloc[0] if "source_project" in df and not df["source_project"].dropna().empty else "")
        )
        self.n_reference_samples = _optional_int(
            meta.get("n_reference_samples")
            if meta.get("n_reference_samples") is not None
            else (df["n_samples"].dropna().iloc[0] if "n_samples" in df and not df["n_samples"].dropna().empty else None)
        )
        self.data_version = str(
            df["data_version"].dropna().iloc[0]
            if "data_version" in df and not df["data_version"].dropna().empty
            else ""
        )
        self.oncoref_version = str(getattr(oncoref, "__version__", "") or "")
        self.source_label = self._build_source_label()

        self._by_gene_id: dict[str, ProxyGeneExpression] = {}
        self._by_symbol: dict[str, ProxyGeneExpression] = {}

        has_gene_id = "Ensembl_Gene_ID" in df.columns
        has_symbol = "Symbol" in df.columns
        has_q1 = "q1" in df.columns
        has_q3 = "q3" in df.columns
        has_n = "n_samples" in df.columns
        has_norm = "normalization" in df.columns
        has_cohort = "source_cohort" in df.columns
        has_ver = "data_version" in df.columns

        for row in df.itertuples(index=False):
            tpm = _optional_float(getattr(row, "expression", None))
            if tpm is None:
                continue
            tpm = max(0.0, tpm)
            q1 = _optional_float(getattr(row, "q1", None)) if has_q1 else None
            q3 = _optional_float(getattr(row, "q3", None)) if has_q3 else None
            n_samples = _optional_int(getattr(row, "n_samples", None)) if has_n else self.n_reference_samples
            norm = str(getattr(row, "normalization", "") or "tpm_clean") if has_norm else "tpm_clean"
            cohort = str(getattr(row, "source_cohort", "") or self.source_cohort) if has_cohort else self.source_cohort
            ver = str(getattr(row, "data_version", "") or self.data_version) if has_ver else self.data_version

            gene_id = _normalize_gene_id(getattr(row, "Ensembl_Gene_ID", None)) if has_gene_id else ""
            symbol = _normalize_symbol(getattr(row, "Symbol", None)) if has_symbol else ""

            if gene_id:
                existing = self._by_gene_id.get(gene_id)
                if existing is None or tpm > existing.tpm:
                    self._by_gene_id[gene_id] = ProxyGeneExpression(
                        tpm=tpm,
                        cancer_code=self.cancer_code,
                        q1_tpm=q1,
                        q3_tpm=q3,
                        n_samples=n_samples,
                        source_cohort=cohort,
                        normalization=norm,
                        data_version=ver,
                        matched_by="ensembl_gene_id",
                    )
            if symbol:
                existing = self._by_symbol.get(symbol)
                if existing is None or tpm > existing.tpm:
                    self._by_symbol[symbol] = ProxyGeneExpression(
                        tpm=tpm,
                        cancer_code=self.cancer_code,
                        q1_tpm=q1,
                        q3_tpm=q3,
                        n_samples=n_samples,
                        source_cohort=cohort,
                        normalization=norm,
                        data_version=ver,
                        matched_by="symbol",
                    )

    def _build_source_label(self) -> str:
        parts = ["OncoRef"]
        if self.source_project:
            parts.append(self.source_project)
        elif self.source_cohort:
            parts.append(self.source_cohort)
        if self.n_reference_samples:
            parts.append(f"n={self.n_reference_samples}")
        return " · ".join(parts)

    def lookup(
        self,
        *,
        gene_id: Optional[str] = None,
        gene_name: Optional[str] = None,
    ) -> Optional[ProxyGeneExpression]:
        """Look up whole-gene cohort median clean TPM by Ensembl gene ID, then symbol."""
        norm_id = _normalize_gene_id(gene_id)
        if norm_id and norm_id in self._by_gene_id:
            return self._by_gene_id[norm_id]
        norm_sym = _normalize_symbol(gene_name)
        if norm_sym and norm_sym in self._by_symbol:
            return self._by_symbol[norm_sym]
        return None


_DEFAULT_BULK_ID_COLUMNS = (
    "ensembl_gene_id",
    "gene_id",
    "ensembl_id",
    "gene_symbol",
    "symbol",
    "gene_name",
    "gene",
    "transcript_id",
    "target_id",
    "transcript",
    "name",
)
_DEFAULT_TRANSCRIPT_ID_COLUMNS = (
    "transcript_id",
    "target_id",
    "transcript",
    "name",
)
_DEFAULT_GENE_ID_COLUMNS = (
    "ensembl_gene_id",
    "gene_id",
    "ensembl_id",
)
_DEFAULT_GENE_SYMBOL_COLUMNS = (
    "gene_symbol",
    "symbol",
    "gene_name",
    "gene",
)
_DEFAULT_BULK_TPM_COLUMNS = (
    "tpm",
    "ntpm",
    "tpm_clean",
    "tpm_unstranded",
    "gene_tpm",
    "bulk_tpm",
)

_CAMEL_BOUNDARY_RE = re.compile(r"(?<=[a-z0-9])(?=[A-Z])|(?<=[A-Z])(?=[A-Z][a-z])")
_TOKEN_SPLIT_RE = re.compile(r"[^A-Za-z0-9]+")
_ENSEMBL_TRANSCRIPT_ID_RE = re.compile(r"^ENS[A-Z]*T\d+(?:\.\d+)?(?:_PAR_Y)?$", re.IGNORECASE)
_ENSEMBL_GENE_ID_RE = re.compile(r"^ENS[A-Z]*G\d+(?:\.\d+)?(?:_PAR_Y)?$", re.IGNORECASE)


def resolve_expression_column(
    columns: list[str],
    *,
    requested: Optional[str],
    default_candidates: tuple[str, ...],
    label: str,
    table_path: Path,
    allow_multiple_distinct_defaults: bool = True,
) -> Optional[str]:
    """Resolve a column header with exact-first matching and case-ambiguity checks (#1078)."""
    raw_cols = [str(c) for c in columns]
    by_lower: dict[str, list[str]] = {}
    for col in raw_cols:
        by_lower.setdefault(col.strip().lower(), []).append(col)

    if requested is not None:
        exact = [c for c in raw_cols if c == requested]
        if not exact:
            exact = [c for c in raw_cols if c.strip() == requested.strip()]
        if len(exact) == 1:
            return exact[0]
        if len(exact) > 1:
            raise ValueError(
                f"Ambiguous duplicate {label} {requested!r} in {table_path}: {exact}."
            )
        ci = by_lower.get(requested.strip().lower(), [])
        if len(ci) == 1:
            return ci[0]
        if len(ci) > 1:
            raise ValueError(
                f"Ambiguous {label} {requested!r} in {table_path}: matches multiple "
                f"columns differing only in case ({ci}). Pass an exact column name."
            )
        raise ValueError(
            f"{label} {requested!r} not found in {table_path}; available columns: {raw_cols}"
        )

    if not allow_multiple_distinct_defaults:
        matched: list[str] = []
        for cand in default_candidates:
            for col in by_lower.get(cand, ()):
                if col not in matched:
                    matched.append(col)
        if len(matched) > 1:
            raise ValueError(
                f"Ambiguous {label} in {table_path}: multiple candidate columns found "
                f"({matched}). Pass --gene-expression-value-column with an exact column name."
            )
        return matched[0] if matched else None

    for cand in default_candidates:
        hits = by_lower.get(cand, [])
        if len(hits) > 1:
            raise ValueError(
                f"Ambiguous {label} in {table_path}: multiple columns differ only in "
                f"case ({hits}). Pass --gene-expression-id-column with an exact column name."
            )
        if len(hits) == 1:
            return hits[0]
    return None


def parse_gencode_transcript_header(identifier: str) -> tuple[str, str, str] | None:
    """Parse a pipe-delimited GENCODE FASTA target ID into ``(tx_id, gene_id, symbol)``.

    GENCODE transcript FASTAs (commonly indexed by Kallisto and Salmon) emit IDs
    like ``ENST00000456328.2|ENSG00000223972.5|...|...|DDX11L1-202|DDX11L1|1657|...``.
    Returns ``None`` when ``identifier`` is not a pipe-delimited GENCODE header.
    """
    text = str(identifier or "").strip()
    if "|" not in text:
        return None
    parts = [p.strip() for p in text.split("|")]
    if len(parts) < 2:
        return None
    if not _ENSEMBL_TRANSCRIPT_ID_RE.match(parts[0]):
        return None
    gene_id = parts[1] if _ENSEMBL_GENE_ID_RE.match(parts[1]) else ""
    symbol = parts[5] if len(parts) > 5 and parts[5] and parts[5] != "-" else ""
    if not gene_id and not symbol:
        return None
    return parts[0], gene_id, symbol


def is_ensembl_transcript_id(identifier: str) -> bool:
    """Return True if ``identifier`` is a plain or GENCODE-formatted Ensembl transcript ID."""
    text = str(identifier or "").strip()
    if not text:
        return False
    if _ENSEMBL_TRANSCRIPT_ID_RE.match(text):
        return True
    return parse_gencode_transcript_header(text) is not None


def build_transcript_to_gene_map(
    transcript_ids: list[str],
    genome,
) -> dict[str, tuple[str, str]]:
    """Map normalized Ensembl transcript IDs to ``(gene_id, gene_name)`` via ``genome``.

    Uses a single bulk SQLite query when ``genome`` is a full ``pyensembl.Genome``
    and many transcripts are present, falling back to ``genome.transcript_by_id``
    for small tables or lightweight genome adapters.
    """
    unique_ids = {_normalize_gene_id(tid) for tid in transcript_ids if tid}
    if not unique_ids or genome is None:
        return {}

    mapping: dict[str, tuple[str, str]] = {}
    db = getattr(genome, "db", None)
    if len(unique_ids) > 500 and db is not None and hasattr(db, "query"):
        try:
            rows = db.query(
                select_column_names=["transcript_id", "gene_id", "gene_name"],
                filter_column="feature",
                filter_value="transcript",
                feature="transcript",
            )
            for tx_id, gene_id, gene_name in rows:
                norm_tx = _normalize_gene_id(tx_id)
                if norm_tx in unique_ids:
                    mapping[norm_tx] = (
                        str(gene_id or "").strip(),
                        str(gene_name or "").strip(),
                    )
            if mapping:
                return mapping
        except Exception:
            pass

    if hasattr(genome, "transcript_by_id"):
        for norm_tx in unique_ids:
            try:
                tx = genome.transcript_by_id(norm_tx)
            except Exception:
                continue
            gene_id, gene_name = _transcript_gene_identity(tx)
            if gene_id or gene_name:
                mapping[norm_tx] = (gene_id or "", gene_name or "")
    return mapping


def rollup_transcript_tpm_to_gene(
    input_path: str | Path,
    output_path: str | Path,
    *,
    genome=None,
    id_column: Optional[str] = None,
    value_column: Optional[str] = None,
    allow_unmapped: bool = False,
) -> Path:
    """Roll up a transcript-level TPM table (Kallisto ``abundance.tsv``, Salmon
    ``quant.sf``, or transcript-with-gene tables) to a gene-level
    ``gene_id\\tgene_symbol\\ttpm`` TSV.

    Linear TPMs are summed across all isoforms of each gene (``tximport``-style).
    Supports explicit companion ``gene_id``/``gene_symbol`` columns, pipe-delimited
    GENCODE target IDs (preserving ``_PAR_Y``), and plain Ensembl transcript IDs
    mapped via ``genome``. Fails loudly if targets are unsupported or unmapped
    (unless ``allow_unmapped=True``) rather than fabricating gene IDs.

    Parameters
    ----------
    input_path : str or Path
        Input transcript-level TPM TSV/CSV.
    output_path : str or Path
        Destination TSV path with columns ``gene_id``, ``gene_symbol``, ``tpm``.
    genome : pyensembl.Genome, optional
        Reference genome used to map plain Ensembl transcript IDs (``ENST*``,
        ``ENSMUST*``, ``ENSCAFT*``) to gene IDs and symbols.
    id_column : str, optional
        Override transcript identifier column name.
    value_column : str, optional
        Override linear TPM column name.
    allow_unmapped : bool, optional
        If ``False`` (default), raise ``ValueError`` with dropped TPM mass when
        any transcript targets cannot be mapped to a gene.

    Returns
    -------
    Path
        Path to the written gene-level TPM TSV.
    """
    import csv

    lookup = PatientBulkExpressionLookup(
        input_path,
        id_column=id_column,
        value_column=value_column,
        genome=genome,
        require_transcript_rollup=True,
        allow_unmapped=allow_unmapped,
    )
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["gene_id", "gene_symbol", "tpm"])
        for gene_id, symbol, tpm in lookup.iter_gene_rows():
            writer.writerow([gene_id, symbol, f"{tpm:.6f}"])
    return out


def classify_non_tpm_expression_unit(column_name: str) -> Optional[str]:
    """Return a human-readable unit label if ``column_name`` denotes a non-TPM unit.

    Returns ``None`` for linear TPM columns or custom column names without a
    recognized non-TPM unit marker.
    """
    raw = str(column_name or "").strip()
    if not raw:
        return None
    camel_split = _CAMEL_BOUNDARY_RE.sub("_", raw)
    tokens = [tok.lower() for tok in _TOKEN_SPLIT_RE.split(camel_split) if tok]
    if not tokens:
        return None
    token_set = set(tokens)
    compact = "".join(tokens)

    if token_set & {"log", "log2", "log10", "ln", "logfc", "lfc", "log2tpm", "log10tpm", "logtpm"}:
        return "log-transformed expression"
    if compact.startswith(("log2", "log10", "logtpm")):
        return "log-transformed expression"
    if token_set & {"fpkm", "fpkmuq"} or compact.startswith("fpkm"):
        return "FPKM"
    if "rpkm" in token_set or compact.startswith("rpkm"):
        return "RPKM"
    if token_set & {"cpm", "lcpm"}:
        return "CPM"
    if token_set & {
        "count",
        "counts",
        "reads",
        "numreads",
        "readcount",
        "readcounts",
        "estcounts",
        "expectedcount",
        "rawcount",
        "rawcounts",
    }:
        return "counts"
    if "zscore" in token_set or "zscores" in token_set:
        return "z-score"
    for left, right in zip(tokens, tokens[1:]):
        if left == "z" and right in ("score", "scores"):
            return "z-score"
    return None


class PatientBulkExpressionLookup:
    """Whole-gene patient bulk-RNA TPM lookup for 0-read DNA-only loci.

    Loads a TSV or CSV gene-level **linear TPM** table (e.g., Salmon, Kallisto,
    STAR, or RSEM TPM columns) across any species and exposes the same
    ``.lookup(gene_id=..., gene_name=...)`` interface as
    :class:`OncoRefProxyExpressionLookup`. Rejects count-only, FPKM/RPKM/CPM,
    and log-transformed columns rather than mislabeling them as TPM. Never
    fabricates variant-covering alt RNA read counts (``n_alt_reads`` remains 0);
    provenance stays explicitly labeled as patient bulk-RNA gene expression.
    """

    def __init__(
        self,
        path: str | Path,
        *,
        id_column: Optional[str] = None,
        value_column: Optional[str] = None,
        genome=None,
        require_transcript_rollup: bool = False,
        allow_unmapped: bool = False,
    ):
        import pandas as pd
        from .text_io import native_table_separator, open_text_auto

        table_path = Path(path)
        if not table_path.is_file():
            raise FileNotFoundError(
                f"--gene-expression-table file not found: {table_path}"
            )
        with open_text_auto(str(table_path)) as handle:
            first_line = handle.readline()
        sep = native_table_separator(str(table_path), first_line)
        # Preserve raw identifier text (leading zeros, integer-like IDs alongside blanks)
        # and coerce only measurement columns numerically (#1069).
        df = pd.read_csv(str(table_path), sep=sep, dtype=str, keep_default_na=False)
        if df.empty:
            raise ValueError(
                f"Patient bulk-RNA gene expression table {table_path} contains no rows."
            )

        columns = [str(c) for c in df.columns]
        id_candidates = (
            _DEFAULT_TRANSCRIPT_ID_COLUMNS + _DEFAULT_BULK_ID_COLUMNS
            if require_transcript_rollup
            else _DEFAULT_BULK_ID_COLUMNS
        )
        resolved_id_col = resolve_expression_column(
            columns,
            requested=id_column,
            default_candidates=id_candidates,
            label="--gene-expression-id-column" if id_column is not None else "gene identifier column",
            table_path=table_path,
            allow_multiple_distinct_defaults=True,
        )
        if resolved_id_col is None:
            raise ValueError(
                f"Could not detect gene identifier column in {table_path}; "
                f"pass --gene-expression-id-column (available: {columns})."
            )

        resolved_val_col = resolve_expression_column(
            columns,
            requested=value_column,
            default_candidates=_DEFAULT_BULK_TPM_COLUMNS,
            label="--gene-expression-value-column" if value_column is not None else "linear TPM column",
            table_path=table_path,
            allow_multiple_distinct_defaults=False,
        )
        if value_column is not None:
            assert resolved_val_col is not None
            non_tpm_unit = classify_non_tpm_expression_unit(resolved_val_col)
            if non_tpm_unit is not None:
                raise ValueError(
                    f"--gene-expression-value-column {resolved_val_col!r} appears to contain "
                    f"{non_tpm_unit}, not linear TPM. --gene-expression-table requires linear "
                    f"TPM values for proxy_expression_tpm scoring and reporting."
                )
        elif resolved_val_col is None:
            non_tpm_found = [
                f"{col!r} ({unit})"
                for col in columns
                if (unit := classify_non_tpm_expression_unit(col)) is not None
            ]
            non_tpm_note = (
                f" Found non-TPM column(s) {', '.join(non_tpm_found)}, which cannot be "
                f"interpreted as TPM."
                if non_tpm_found
                else ""
            )
            raise ValueError(
                f"Could not detect a linear TPM column in {table_path} "
                f"(expected one of {list(_DEFAULT_BULK_TPM_COLUMNS)}; "
                f"available: {columns}).{non_tpm_note} "
                f"Supply a TPM column or pass --gene-expression-value-column for a "
                f"custom-named linear TPM column."
            )

        # Detect companion gene ID, gene symbol, and transcript ID columns (with case-ambiguity checks).
        explicit_gene_id_col = resolve_expression_column(
            columns,
            requested=None,
            default_candidates=_DEFAULT_GENE_ID_COLUMNS,
            label="gene_id column",
            table_path=table_path,
            allow_multiple_distinct_defaults=True,
        )
        explicit_symbol_col = resolve_expression_column(
            columns,
            requested=None,
            default_candidates=_DEFAULT_GENE_SYMBOL_COLUMNS,
            label="gene symbol column",
            table_path=table_path,
            allow_multiple_distinct_defaults=True,
        )
        detected_tx_col = resolve_expression_column(
            columns,
            requested=None,
            default_candidates=_DEFAULT_TRANSCRIPT_ID_COLUMNS,
            label="transcript identifier column",
            table_path=table_path,
            allow_multiple_distinct_defaults=True,
        )
        extra_gene_id_col = explicit_gene_id_col if explicit_gene_id_col != resolved_id_col else None
        extra_symbol_col = explicit_symbol_col if explicit_symbol_col != resolved_id_col else None

        self.path = str(table_path)
        self.id_column = resolved_id_col
        self.value_column = resolved_val_col
        self.normalization = "nTPM" if resolved_val_col.strip().lower() == "ntpm" else "TPM"
        self.cancer_code = PATIENT_BULK_RNA_CODE
        self.source_cohort = table_path.name
        self.n_reference_samples = 1
        self.rolled_up_from_transcripts = False
        self.unmapped_transcript_count = 0
        self.unmapped_tpm_mass = 0.0
        self._by_gene_id: dict[str, ProxyGeneExpression] = {}
        self._by_symbol: dict[str, ProxyGeneExpression] = {}
        self._gene_rows: list[tuple[str, str, float]] = []

        records = df.to_dict(orient="records")

        def _non_empty_values(col_name: Optional[str]) -> list[str]:
            if col_name is None:
                return []
            out_vals: list[str] = []
            for r in records:
                text = _clean_cell_text(r.get(col_name))
                if text:
                    out_vals.append(text)
            return out_vals

        primary_vals = _non_empty_values(resolved_id_col)
        tx_col: Optional[str] = None
        if require_transcript_rollup:
            tx_col = resolved_id_col
        elif primary_vals and (
            sum(1 for v in primary_vals if is_ensembl_transcript_id(v)) / len(primary_vals)
        ) >= 0.5:
            tx_col = resolved_id_col
        elif detected_tx_col is not None and detected_tx_col != resolved_id_col:
            # Table carries both a transcript column (e.g. target_id) and a gene_id/symbol column (#1074).
            tx_vals = _non_empty_values(detected_tx_col)
            if tx_vals and (
                sum(1 for v in tx_vals if is_ensembl_transcript_id(v)) / len(tx_vals)
            ) >= 0.5:
                tx_col = detected_tx_col

        if tx_col is not None:
            self.rolled_up_from_transcripts = True
            self.source_label = f"Patient bulk RNA ({table_path.name}; transcript->gene TPM)"

            # Companion gene columns (excluding the transcript column itself)
            rollup_gene_id_col = explicit_gene_id_col if explicit_gene_id_col != tx_col else None
            rollup_symbol_col = explicit_symbol_col if explicit_symbol_col != tx_col else None
            has_explicit_gene_mapping = (rollup_gene_id_col is not None) or (rollup_symbol_col is not None)

            tx_values = _non_empty_values(tx_col)
            plain_tx_ids = [
                pid for pid in tx_values if _ENSEMBL_TRANSCRIPT_ID_RE.match(pid)
            ]
            if plain_tx_ids and not has_explicit_gene_mapping and genome is None:
                raise ValueError(
                    f"Patient bulk-RNA table {table_path} contains transcript-level IDs "
                    f"(e.g. {plain_tx_ids[0]!r}) without a gene_id or gene_symbol column. "
                    f"Pass a pyensembl genome (or roll up Kallisto/Salmon transcript TPMs "
                    f"to gene level) before loading."
                )
            tx_to_gene = (
                build_transcript_to_gene_map(plain_tx_ids, genome)
                if (plain_tx_ids and genome is not None)
                else {}
            )

            gene_tpm_sum: dict[str, float] = {}
            gene_symbol_for_id: dict[str, str] = {}
            symbol_only_tpm_sum: dict[str, float] = {}
            unmapped_targets: list[tuple[str, float]] = []
            loaded_rows = 0

            for row in records:
                tpm = _optional_float(row.get(resolved_val_col))
                if tpm is None or tpm < 0.0:
                    continue
                loaded_rows += 1
                raw_tx = _clean_cell_text(row.get(tx_col))
                raw_gid = (
                    _clean_cell_text(row.get(rollup_gene_id_col))
                    if rollup_gene_id_col is not None
                    else ""
                )
                raw_sym = (
                    _clean_cell_text(row.get(rollup_symbol_col))
                    if rollup_symbol_col is not None
                    else ""
                )
                if not raw_tx and not raw_gid and not raw_sym:
                    continue

                if not raw_gid and not raw_sym:
                    gencode = parse_gencode_transcript_header(raw_tx)
                    if gencode is not None:
                        _, raw_gid, raw_sym = gencode
                    elif _ENSEMBL_TRANSCRIPT_ID_RE.match(raw_tx):
                        raw_gid, raw_sym = tx_to_gene.get(_normalize_gene_id(raw_tx), ("", ""))

                norm_gid = _normalize_gene_id(raw_gid)
                norm_sym = _normalize_symbol(raw_sym)
                if norm_gid:
                    gene_tpm_sum[norm_gid] = gene_tpm_sum.get(norm_gid, 0.0) + tpm
                    if norm_sym and norm_gid not in gene_symbol_for_id:
                        gene_symbol_for_id[norm_gid] = norm_sym
                elif norm_sym:
                    symbol_only_tpm_sum[norm_sym] = symbol_only_tpm_sum.get(norm_sym, 0.0) + tpm
                else:
                    unmapped_targets.append((raw_tx, tpm))

            self.unmapped_transcript_count = len(unmapped_targets)
            self.unmapped_tpm_mass = sum(val for _, val in unmapped_targets)
            if unmapped_targets and not allow_unmapped:
                examples = ", ".join(repr(tid) for tid, _ in unmapped_targets[:5])
                raise ValueError(
                    f"Transcript-to-gene roll-up for {table_path} failed to map "
                    f"{len(unmapped_targets)} target(s) accounting for "
                    f"{self.unmapped_tpm_mass:.6g} TPM (examples: {examples}). "
                    f"Provide an explicit gene_id/gene_symbol column, GENCODE pipe headers, "
                    f"or a matching pyensembl genome (or pass allow_unmapped=True to drop unmapped rows)."
                )

            for norm_gid, total_tpm in sorted(gene_tpm_sum.items()):
                norm_sym = gene_symbol_for_id.get(norm_gid, "")
                self._gene_rows.append((norm_gid, norm_sym, total_tpm))
                self._by_gene_id[norm_gid] = ProxyGeneExpression(
                    tpm=total_tpm,
                    cancer_code=self.cancer_code,
                    n_samples=1,
                    source_cohort=self.source_cohort,
                    normalization=self.normalization,
                    matched_by="gene_id",
                )
                if norm_sym:
                    existing_sym = self._by_symbol.get(norm_sym)
                    if existing_sym is None or total_tpm > existing_sym.tpm:
                        self._by_symbol[norm_sym] = ProxyGeneExpression(
                            tpm=total_tpm,
                            cancer_code=self.cancer_code,
                            n_samples=1,
                            source_cohort=self.source_cohort,
                            normalization=self.normalization,
                            matched_by="symbol",
                        )
            for norm_sym, total_tpm in sorted(symbol_only_tpm_sum.items()):
                self._gene_rows.append(("", norm_sym, total_tpm))
                existing_sym = self._by_symbol.get(norm_sym)
                if existing_sym is None or total_tpm > existing_sym.tpm:
                    self._by_symbol[norm_sym] = ProxyGeneExpression(
                        tpm=total_tpm,
                        cancer_code=self.cancer_code,
                        n_samples=1,
                        source_cohort=self.source_cohort,
                        normalization=self.normalization,
                        matched_by="symbol",
                    )

            if loaded_rows == 0 or (not self._by_gene_id and not self._by_symbol):
                raise ValueError(
                    f"Transcript-level bulk-RNA table {table_path} produced no mapped genes "
                    f"in column {resolved_val_col!r} (check that transcript IDs match the "
                    f"supplied Ensembl genome release)."
                )
            return

        self.source_label = f"Patient bulk RNA ({table_path.name})"
        loaded_rows = 0
        gene_row_by_key: dict[tuple[str, str], float] = {}
        for row in records:
            tpm = _optional_float(row.get(resolved_val_col))
            if tpm is None or tpm < 0.0:
                continue
            loaded_rows += 1
            # Collect primary and companion identifiers independently, skipping a
            # row only when no usable identifier is present (#1068).
            primary_str = _clean_cell_text(row.get(resolved_id_col))
            extra_gid_str = (
                _clean_cell_text(row.get(extra_gene_id_col))
                if extra_gene_id_col is not None
                else ""
            )
            extra_sym_str = (
                _clean_cell_text(row.get(extra_symbol_col))
                if extra_symbol_col is not None
                else ""
            )

            gene_id_candidates: list[str] = []
            symbol_candidates: list[str] = []
            if primary_str:
                if primary_str.upper().startswith("ENS"):
                    gene_id_candidates.append(primary_str)
                elif resolved_id_col == explicit_gene_id_col and extra_symbol_col is not None:
                    gene_id_candidates.append(primary_str)
                elif resolved_id_col == explicit_symbol_col and extra_gene_id_col is not None:
                    symbol_candidates.append(primary_str)
                else:
                    symbol_candidates.append(primary_str)
                    # Also allow exact lookup by raw ID for non-Ensembl gene IDs
                    gene_id_candidates.append(primary_str)

            if extra_gid_str:
                gene_id_candidates.append(extra_gid_str)
            if extra_sym_str:
                symbol_candidates.append(extra_sym_str)

            if not gene_id_candidates and not symbol_candidates:
                continue

            first_gid = _normalize_gene_id(gene_id_candidates[0]) if gene_id_candidates else ""
            first_sym = _normalize_symbol(symbol_candidates[0]) if symbol_candidates else ""
            row_key = (first_gid, first_sym)
            if row_key not in gene_row_by_key or tpm > gene_row_by_key[row_key]:
                gene_row_by_key[row_key] = tpm

            for raw_gid in gene_id_candidates:
                norm_gid = _normalize_gene_id(raw_gid)
                if not norm_gid:
                    continue
                existing = self._by_gene_id.get(norm_gid)
                if existing is None or tpm > existing.tpm:
                    self._by_gene_id[norm_gid] = ProxyGeneExpression(
                        tpm=tpm,
                        cancer_code=self.cancer_code,
                        n_samples=1,
                        source_cohort=self.source_cohort,
                        normalization=self.normalization,
                        matched_by="gene_id",
                    )
            for raw_sym in symbol_candidates:
                norm_sym = _normalize_symbol(raw_sym)
                if not norm_sym:
                    continue
                existing = self._by_symbol.get(norm_sym)
                if existing is None or tpm > existing.tpm:
                    self._by_symbol[norm_sym] = ProxyGeneExpression(
                        tpm=tpm,
                        cancer_code=self.cancer_code,
                        n_samples=1,
                        source_cohort=self.source_cohort,
                        normalization=self.normalization,
                        matched_by="symbol",
                    )

        self._gene_rows = [
            (gid, sym, val) for (gid, sym), val in sorted(gene_row_by_key.items())
        ]
        if loaded_rows == 0 or (not self._by_gene_id and not self._by_symbol):
            raise ValueError(
                f"Patient bulk-RNA gene expression table {table_path} contained no "
                f"finite non-negative expression values in column {resolved_val_col!r}."
            )

    def iter_gene_rows(self) -> list[tuple[str, str, float]]:
        """Return sorted ``(gene_id, gene_symbol, tpm)`` tuples indexed by this lookup."""
        return list(self._gene_rows)

    def lookup(
        self,
        *,
        gene_id: Optional[str] = None,
        gene_name: Optional[str] = None,
    ) -> Optional[ProxyGeneExpression]:
        """Look up patient bulk-RNA whole-gene expression by gene ID, then symbol."""
        norm_id = _normalize_gene_id(gene_id)
        if norm_id and norm_id in self._by_gene_id:
            return self._by_gene_id[norm_id]
        norm_sym = _normalize_symbol(gene_name)
        if norm_sym and norm_sym in self._by_symbol:
            return self._by_symbol[norm_sym]
        return None


def validate_human_host_for_proxy_expression(host_taxon_id: Optional[int], cancer_type: str) -> None:
    """Reject non-human hosts when human OncoRef cohort expression is requested."""
    if host_taxon_id is not None and int(host_taxon_id) != HUMAN_TAXON_ID:
        raise ValueError(
            f"--proxy-expression-cancer-type {cancer_type!r} uses human OncoRef cancer cohorts "
            f"(NCBI taxon {HUMAN_TAXON_ID}), which cannot be applied to host taxon {host_taxon_id}."
        )


def _transcript_gene_identity(transcript) -> tuple[Optional[str], Optional[str]]:
    if transcript is None:
        return None, None
    gene_id = getattr(transcript, "gene_id", None) or getattr(getattr(transcript, "gene", None), "id", None)
    gene_name = getattr(transcript, "gene_name", None) or getattr(getattr(transcript, "gene", None), "name", None)
    return (str(gene_id) if gene_id else None), (str(gene_name) if gene_name else None)


def _resolve_transcript_by_id(transcript_id: Optional[str], transcripts_by_id: dict, genome) -> object:
    if not transcript_id:
        return None
    if transcript_id in transcripts_by_id:
        return transcripts_by_id[transcript_id]
    if genome is not None and hasattr(genome, "transcript_by_id"):
        try:
            return genome.transcript_by_id(transcript_id)
        except Exception:
            return None
    return None


def resolve_proxy_expression_gene(fragment) -> tuple[Optional[str], Optional[str], bool]:
    """Resolve ``(gene_id, gene_name, is_upstream_complex)`` for cohort proxy lookup.

    For structural / complex variants (e.g. gene fusions, translocations,
    multi-segment rearrangements), transcription of the chimeric product is
    driven by the 5' gene *upstream of the breakpoint* rather than the 3'
    downstream partner. Resolution priority:

    1. Explicit 5' (upstream-of-breakpoint) transcript from
       ``dna_effect_selection['five_prime_transcript_id']`` or
       ``effect.five_prime_transcript``.
    2. First (5'-most, upstream-of-breakpoint) transcript segment in
       ``effect.mutant_transcript.reference_segments`` for multi-segment
       rearrangements.
    3. If ``dna_effect_selection['three_prime_transcript_id']`` matches the
       primary transcript on a two-transcript fusion without an explicit 5' ID,
       select the partner transcript as the 5' upstream gene.
    4. Primary transcript (``supporting_reference_transcripts[0]`` /
       ``effect.transcript``) and ``fragment.gene_name``.
    """
    transcripts = tuple(getattr(fragment, "supporting_reference_transcripts", ()) or ())
    transcripts_by_id = {
        str(getattr(t, "id", None) or getattr(t, "transcript_id", "")): t
        for t in transcripts
        if getattr(t, "id", None) or getattr(t, "transcript_id", None)
    }
    variant = getattr(fragment, "variant", None)
    genome = getattr(variant, "genome", None)
    selection = getattr(fragment, "dna_effect_selection", None) or {}

    # 1. Explicit 5' (upstream-of-breakpoint) transcript from selection provenance
    five_prime_id = selection.get("five_prime_transcript_id")
    if five_prime_id:
        tx = _resolve_transcript_by_id(str(five_prime_id), transcripts_by_id, genome)
        gene_id, gene_name = _transcript_gene_identity(tx)
        if gene_id or gene_name:
            return gene_id, gene_name, True

    # Inspect predicted effect for complex / structural variants when available.
    effect = None
    try:
        effect = fragment.predicted_effect() if hasattr(fragment, "predicted_effect") else None
    except Exception:
        effect = None

    five_prime_tx = getattr(effect, "five_prime_transcript", None)
    if five_prime_tx is not None:
        gene_id, gene_name = _transcript_gene_identity(five_prime_tx)
        if gene_id or gene_name:
            return gene_id, gene_name, True

    # 2. First (5'-most / upstream-of-breakpoint) segment in multi-segment MutantTranscript
    model = getattr(effect, "mutant_transcript", None)
    segments = getattr(model, "reference_segments", None) or ()
    if segments:
        first_source = getattr(segments[0], "source", None)
        if isinstance(first_source, str):
            first_tx = _resolve_transcript_by_id(first_source, transcripts_by_id, genome)
        else:
            first_tx = first_source
        gene_id, gene_name = _transcript_gene_identity(first_tx)
        if gene_id or gene_name:
            is_complex = len(segments) > 1 or bool(selection.get("partner_transcript_id"))
            return gene_id, gene_name, is_complex

    # 3. If primary transcript is explicitly the 3' partner, pick the other transcript
    three_prime_id = selection.get("three_prime_transcript_id")
    primary_id = selection.get("transcript_id")
    partner_id = selection.get("partner_transcript_id")
    if three_prime_id and primary_id and three_prime_id == primary_id and partner_id:
        tx = _resolve_transcript_by_id(str(partner_id), transcripts_by_id, genome)
        gene_id, gene_name = _transcript_gene_identity(tx)
        if gene_id or gene_name:
            return gene_id, gene_name, True

    # 4. Default: primary transcript / fragment gene
    primary_tx = transcripts[0] if transcripts else getattr(effect, "transcript", None)
    gene_id, gene_name = _transcript_gene_identity(primary_tx)
    gene_name = gene_name or (getattr(fragment, "gene_name", None) or None)
    return gene_id, gene_name, False
