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

from contextlib import ExitStack
from dataclasses import dataclass
import math
from pathlib import Path
import shutil
import tempfile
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


_MISSING_TEXT_TOKENS = frozenset({"", "na", "n/a", "nan", "none", "null"})


def _clean_text_cell(value) -> str:
    if value is None:
        return ""
    if isinstance(value, float) and math.isnan(value):
        return ""
    cleaned = str(value).strip()
    if cleaned.lower() in _MISSING_TEXT_TOKENS:
        return ""
    return cleaned


def _normalize_gene_id(gene_id: Optional[str]) -> str:
    if not gene_id or not isinstance(gene_id, str):
        return ""
    cleaned = gene_id.strip().upper()
    if cleaned.startswith("ENS"):
        from pyensembl import normalize_ensembl_id

        return normalize_ensembl_id(cleaned, preserve_par_y=True).upper()
    return cleaned


def _normalize_symbol(symbol: Optional[str]) -> str:
    if not symbol or not isinstance(symbol, str):
        return ""
    return symbol.strip().upper()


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


_DEFAULT_TRANSCRIPT_ID_COLUMNS = (
    "transcript_id",
    "target_id",
    "tname",
    "transcript",
    "reference_id",
    "name",
)
_DEFAULT_BULK_ID_COLUMNS = (
    "transcript_id",
    "target_id",
    "tname",
    "transcript",
    "reference_id",
    "ensembl_gene_id",
    "gene_id",
    "ensembl_id",
    "gene_symbol",
    "symbol",
    "gene_name",
    "hgnc_symbol",
    "gene",
    "name",
    "tracking_id",
)
_DEFAULT_BULK_TPM_COLUMNS = (
    "tpm",
    "ntpm",
    "n_tpm",
    "normalized_tpm",
    "tpm_clean",
    "tpm_unstranded",
    "gene_tpm",
    "transcript_tpm",
    "tx_tpm",
    "expression_tpm",
    "tpm_expression",
    "tpm_value",
    "mean_tpm",
    "median_tpm",
    "bulk_tpm",
)

_NON_TPM_UNIT_LABELS = {
    "counts": "counts",
    "fpkm": "FPKM",
    "rpkm": "RPKM",
    "cpm": "CPM",
    "log_expression": "log-transformed expression",
    "zscore": "z-score",
}
_COMPRESSED_SUFFIXES = frozenset({".gz", ".bz2", ".xz"})


def classify_non_tpm_expression_unit(column_name: str) -> Optional[str]:
    """Return a human-readable unit label if ``column_name`` denotes a non-TPM unit.

    Delegates unit classification to :func:`topiary.rna.classify_expression_unit`.
    Returns ``None`` for linear TPM / nTPM columns or custom column names without
    a recognized non-TPM unit marker.
    """
    from topiary.rna import classify_expression_unit

    unit = classify_expression_unit(str(column_name or ""))
    if unit is None:
        return None
    return _NON_TPM_UNIT_LABELS.get(unit)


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
    ``quant.sf``, piscem, oarfish, RSEM isoforms, StringTie GTF, or
    transcript-with-gene tables) to a gene-level ``gene_id\\tgene_symbol\\ttpm`` TSV.

    Delegates loading and additive (``tximport``-style) linear TPM roll-up to
    :func:`topiary.rna.load_gene_expression`. Fails loudly if targets are
    unsupported or unmapped (unless ``allow_unmapped=True``) rather than
    fabricating gene IDs.

    Parameters
    ----------
    input_path : str or Path
        Input transcript-level TPM TSV/CSV/GTF.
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


class PatientBulkExpressionLookup:
    """Whole-gene patient bulk-RNA TPM lookup for 0-read DNA-only loci.

    Delegates expression table parsing, unit validation, and additive
    transcript-to-gene roll-up to :func:`topiary.rna.load_gene_expression`
    (supporting Salmon, Kallisto, piscem, oarfish, RSEM, StringTie GTF, and
    generic TSV/CSV tables across any species). Exposes the same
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
        from topiary.rna import load_gene_expression, resolve_column
        from .text_io import native_table_separator, open_text_auto

        table_path = Path(path)
        if not table_path.is_file():
            raise FileNotFoundError(
                f"--gene-expression-table file not found: {table_path}"
            )

        with ExitStack() as stack:
            load_path = table_path
            # Work around openvax/topiary#697 until load_gene_expression reads
            # compressed headers transparently.
            if table_path.suffix.lower() in _COMPRESSED_SUFFIXES:
                tmp_dir = Path(stack.enter_context(tempfile.TemporaryDirectory()))
                load_path = tmp_dir / table_path.stem
                with open_text_auto(str(table_path)) as src, open(
                    load_path, "w", encoding="utf-8", newline=""
                ) as dst:
                    shutil.copyfileobj(src, dst)

            is_gtf = load_path.name.lower().endswith(".gtf")
            if is_gtf:
                table = load_gene_expression(
                    load_path,
                    require_unit="tpm",
                    id_column=id_column,
                    value_column=value_column,
                    genome=genome,
                    allow_unmapped=allow_unmapped,
                )
                resolved_id_col = id_column or "reference_id"
                resolved_val_col = value_column or "TPM"
            else:
                with open(load_path, "r", encoding="utf-8") as handle:
                    first_line = ""
                    for line in handle:
                        if line.startswith("#") or not line.strip():
                            continue
                        first_line = line
                        break
                if not first_line:
                    raise ValueError(
                        f"Patient bulk-RNA gene expression table {table_path} contains no rows."
                    )
                sep = native_table_separator(str(load_path), first_line)
                try:
                    header_df = pd.read_csv(
                        load_path, sep=sep, comment="#", nrows=0, dtype=str
                    )
                except pd.errors.EmptyDataError as error:
                    raise ValueError(
                        f"Patient bulk-RNA gene expression table {table_path} contains no rows."
                    ) from error
                columns = [str(c) for c in header_df.columns]

                id_candidates = (
                    _DEFAULT_TRANSCRIPT_ID_COLUMNS + _DEFAULT_BULK_ID_COLUMNS
                    if require_transcript_rollup
                    else _DEFAULT_BULK_ID_COLUMNS
                )
                resolved_id_col = resolve_column(
                    columns,
                    id_column,
                    candidates=id_candidates,
                    role="--gene-expression-id-column" if id_column is not None else "gene identifier column",
                    path=table_path,
                )
                if resolved_id_col is None:
                    raise ValueError(
                        f"Could not detect gene identifier column in {table_path}; "
                        f"pass --gene-expression-id-column (available: {columns})."
                    )

                if value_column is not None:
                    resolved_val_col = resolve_column(
                        columns,
                        value_column,
                        role="--gene-expression-value-column",
                        path=table_path,
                    )
                    assert resolved_val_col is not None
                    non_tpm_unit = classify_non_tpm_expression_unit(resolved_val_col)
                    if non_tpm_unit is not None:
                        raise ValueError(
                            f"--gene-expression-value-column {resolved_val_col!r} appears to contain "
                            f"{non_tpm_unit}, not linear TPM. --gene-expression-table requires linear "
                            f"TPM values for proxy_expression_tpm scoring and reporting."
                        )
                else:
                    # Reject case-colliding TPM columns first via resolve_column, then reject
                    # multiple distinct TPM candidates rather than silently picking one.
                    resolved_val_col = resolve_column(
                        columns,
                        None,
                        candidates=_DEFAULT_BULK_TPM_COLUMNS,
                        role="linear TPM column",
                        path=table_path,
                    )
                    if resolved_val_col is not None:
                        distinct_tpm = [
                            col
                            for col in columns
                            if col.strip().lower() in _DEFAULT_BULK_TPM_COLUMNS
                        ]
                        if len(distinct_tpm) > 1:
                            raise ValueError(
                                f"Ambiguous linear TPM column in {table_path}: multiple candidate "
                                f"columns found ({distinct_tpm}). Pass --gene-expression-value-column "
                                f"with an exact column name."
                            )
                    else:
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

                # Unit enforcement (including custom linear TPM overrides and nTPM) is
                # validated above until openvax/topiary#697 lands upstream.
                table = load_gene_expression(
                    load_path,
                    require_unit=None,
                    id_column=id_column,
                    value_column=resolved_val_col,
                    genome=genome,
                    allow_unmapped=allow_unmapped,
                )

        if require_transcript_rollup and not table.rolled_up_from_transcripts:
            raise ValueError(
                f"Transcript-to-gene roll-up for {table_path} requires a transcript-level "
                f"expression table (detected format {table.source_format!r} was loaded at gene level)."
            )
        if table.df.empty:
            raise ValueError(
                f"Patient bulk-RNA gene expression table {table_path} contains no rows."
            )

        self.path = str(table_path)
        self.id_column = resolved_id_col
        self.value_column = resolved_val_col
        self.source_format = table.source_format
        self.normalization = (
            "nTPM"
            if table.unit == "ntpm" or resolved_val_col.strip().lower() in ("ntpm", "n_tpm", "normalized_tpm")
            else "TPM"
        )
        self.cancer_code = PATIENT_BULK_RNA_CODE
        self.source_cohort = table_path.name
        self.n_reference_samples = 1
        self.rolled_up_from_transcripts = table.rolled_up_from_transcripts
        self.unmapped_transcript_count = table.unmapped_transcript_count
        self.unmapped_tpm_mass = table.unmapped_tpm_mass
        self.source_label = (
            f"Patient bulk RNA ({table_path.name}; transcript->gene TPM)"
            if table.rolled_up_from_transcripts
            else f"Patient bulk RNA ({table_path.name})"
        )
        self._by_gene_id: dict[str, ProxyGeneExpression] = {}
        self._by_symbol: dict[str, ProxyGeneExpression] = {}

        gene_row_by_key: dict[tuple[str, str], float] = {}
        for row in table.df.itertuples(index=False):
            tpm = _optional_float(getattr(row, "value", None))
            if tpm is None or tpm < 0.0:
                continue
            norm_gid = _normalize_gene_id(_clean_text_cell(getattr(row, "gene_id", "")))
            norm_sym = _normalize_symbol(_clean_text_cell(getattr(row, "gene_symbol", "")))
            if not norm_gid and not norm_sym:
                continue

            row_key = (norm_gid, norm_sym)
            if row_key not in gene_row_by_key or tpm > gene_row_by_key[row_key]:
                gene_row_by_key[row_key] = tpm

            if norm_gid:
                existing_id = self._by_gene_id.get(norm_gid)
                if existing_id is None or tpm > existing_id.tpm:
                    self._by_gene_id[norm_gid] = ProxyGeneExpression(
                        tpm=tpm,
                        cancer_code=self.cancer_code,
                        n_samples=1,
                        source_cohort=self.source_cohort,
                        normalization=self.normalization,
                        matched_by="gene_id",
                    )
            symbol_key = norm_sym or (
                norm_gid if norm_gid and not norm_gid.startswith("ENS") else ""
            )
            if symbol_key:
                existing_sym = self._by_symbol.get(symbol_key)
                if existing_sym is None or tpm > existing_sym.tpm:
                    self._by_symbol[symbol_key] = ProxyGeneExpression(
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
        if not self._by_gene_id and not self._by_symbol:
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
