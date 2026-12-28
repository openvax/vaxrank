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

"""Standardized 4-quantity abundance vocabulary and uncompressed synthesis scoring (#1350, #1376).

Thin Vaxrank domain adapter over :mod:`topiary.protein_synthesis` keeping the
four OpenVax / PIRL-UNC abundance quantities cleanly separated with explicit
``ln_`` / ``log2_`` / ``linear_`` scale prefixes:

1. ``tpm`` / ``gene_tpm`` / ``transcript_tpm`` / ``peptide_tpm`` / ``alt_tpm``:
   mRNA abundance in linear TPM (``peptide_tpm = sum_{t: p in ORF(t)} TPM(t)``
   across encoding coding transcripts, excluding non-coding / retained-intron /
   NMD biotypes).
2. Per-mRNA translation efficiency and linear rate (turnover-free):
   - ``ln_translation_efficiency_residual`` (``units="ln_compositional_regression_residual"``,
     also accepting ``orfdata 0.85.x`` ``"compositional_regression_residual"``)
     transforms via ``exp(score)`` into dimensionless ``relative_translation_weight``.
   - ``ln_translation_efficiency`` (``units="ln_translation_efficiency"``,
     natural-log ``ln(RPF / mRNA)`` from UTR-LM translation efficiency heads,
     Cao-RF, and MTtrans) transforms via ``exp(alpha * score)`` into
     ``translation_rate``.
   - ``log2_translation_efficiency`` (``units="log2_translation_efficiency"``,
     base-2 ``log2(RPF / mRNA)`` from paired Ribo-seq) transforms via
     ``2^(alpha * score)`` into ``translation_rate``.
   - ``translation_rate`` (``units="linear_translation_rate"``) carries
     calibrated linear proteins translated per mRNA directly.
   - ``linear_mean_ribosome_load`` (polysome profiling ribosomes/mRNA) is
     rejected from log exponentiation.
   Missing values remain ``NaN`` in tables and act neutrally as ``1.0`` inside
   RNA synthesis sums or via ``Column(...).fillna(1.0)`` in DNA-only expressions.
3. ``protein_synthesis_rate`` / ``alt_protein_synthesis_rate`` (turnover-free
   nascent protein production flux) and ``relative_protein_synthesis_rate``
   (``sum_{t: p in ORF(t)} TPM(t) * exp(ln_translation_efficiency_residual(t))``,
   weighted TPM never labeled as calibrated absolute copies per cell per hour).
4. ``protein_abundance``: reserved strictly for steady-state MS proteomics
   measurements (which incorporate protein half-life/turnover); missing
   detections remain ``NaN`` and are never conflated with ``0.0``.

Also exposes uncompressed ``odds`` / ``inv_rank`` / ``inv_rank_geomean`` /
``inv_rank_mean`` × ``HLA-C 0.35x`` × ``log2(1 + protein_synthesis_rate)``
configurations alongside legacy Vaxrank scoring so strictly non-negative
per-epitope scores sum cleanly to the mutation/vaccine-peptide level without
sigmoid probability compression.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from topiary.protein_synthesis import (
    ABUNDANCE_VOCABULARY_COLUMNS,
    ALT_PROTEIN_SYNTHESIS_RATE_COLUMN,
    DEFAULT_HLA_C_WEIGHT,
    DEFAULT_INV_RANK_FLOOR,
    DEFAULT_ODDS_MAX_P,
    DEFAULT_TRANSLATION_EFFICIENCY_ALPHA,
    LINEAR_MEAN_RIBOSOME_LOAD_UNITS,
    LINEAR_TRANSLATION_RATE_UNITS,
    LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS,
    LN_TRANSLATION_EFFICIENCY_COLUMN,
    LN_TRANSLATION_EFFICIENCY_RESIDUAL_COLUMN,
    LN_TRANSLATION_EFFICIENCY_UNITS,
    LOG2_TRANSLATION_EFFICIENCY_COLUMN,
    LOG2_TRANSLATION_EFFICIENCY_UNITS,
    NONCODING_TRANSCRIPT_BIOTYPES,
    PEPTIDE_TPM_COLUMN,
    PROTEIN_ABUNDANCE_COLUMN,
    PROTEIN_SYNTHESIS_RATE_COLUMN,
    RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN,
    RELATIVE_TRANSLATION_WEIGHT_COLUMN,
    RELATIVE_TRANSLATION_WEIGHT_UNITS,
    SUPPORTED_ORFDATA_TRANSLATION_UNITS,
    SUPPORTED_TRANSLATION_UNITS,
    TRANSLATION_RATE_COLUMN,
    attach_protein_synthesis_rate,
    hla_c_locus_weight,
    inv_rank_synthesis_expression,
    load_orfdata_translation_table,
    normalize_transcript_id,
    odds_synthesis_expression,
    predict_orfdata_translation_weights,
    predict_protein_synthesis_rate,
)

from .config.defaults import DEFAULT_MIN_EPITOPE_SCORE
from .epitope_config import EpitopeConfig
from .vaccine_config import SOURCE_AGNOSTIC_COMBINED_SCORE_EXPR, VaccineConfig

ALT_TPM_COLUMN = "alt_tpm"

SYNTHESIS_SCORING_MODES: frozenset[str] = frozenset({
    "odds",
    "inv_rank",
    "inv_rank_geomean",
    "inv_rank_mean",
})

CANONICAL_PEPTIDE_ABUNDANCE_COLUMNS: tuple[str, ...] = (
    PEPTIDE_TPM_COLUMN,
    ALT_TPM_COLUMN,
    TRANSLATION_RATE_COLUMN,
    LOG2_TRANSLATION_EFFICIENCY_COLUMN,
    LN_TRANSLATION_EFFICIENCY_COLUMN,
    LN_TRANSLATION_EFFICIENCY_RESIDUAL_COLUMN,
    RELATIVE_TRANSLATION_WEIGHT_COLUMN,
    PROTEIN_SYNTHESIS_RATE_COLUMN,
    ALT_PROTEIN_SYNTHESIS_RATE_COLUMN,
    RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN,
    PROTEIN_ABUNDANCE_COLUMN,
)

_SIGNED_ABUNDANCE_COLUMNS: frozenset[str] = frozenset({
    LOG2_TRANSLATION_EFFICIENCY_COLUMN,
    LN_TRANSLATION_EFFICIENCY_COLUMN,
    LN_TRANSLATION_EFFICIENCY_RESIDUAL_COLUMN,
})

__all__ = [
    "ABUNDANCE_VOCABULARY_COLUMNS",
    "ALT_PROTEIN_SYNTHESIS_RATE_COLUMN",
    "ALT_TPM_COLUMN",
    "CANONICAL_PEPTIDE_ABUNDANCE_COLUMNS",
    "DEFAULT_HLA_C_WEIGHT",
    "DEFAULT_INV_RANK_FLOOR",
    "DEFAULT_ODDS_MAX_P",
    "DEFAULT_TRANSLATION_EFFICIENCY_ALPHA",
    "LINEAR_MEAN_RIBOSOME_LOAD_UNITS",
    "LINEAR_TRANSLATION_RATE_UNITS",
    "LN_COMPOSITIONAL_REGRESSION_RESIDUAL_UNITS",
    "LN_TRANSLATION_EFFICIENCY_COLUMN",
    "LN_TRANSLATION_EFFICIENCY_RESIDUAL_COLUMN",
    "LN_TRANSLATION_EFFICIENCY_UNITS",
    "LOG2_TRANSLATION_EFFICIENCY_COLUMN",
    "LOG2_TRANSLATION_EFFICIENCY_UNITS",
    "NONCODING_TRANSCRIPT_BIOTYPES",
    "PEPTIDE_TPM_COLUMN",
    "PROTEIN_ABUNDANCE_COLUMN",
    "PROTEIN_SYNTHESIS_RATE_COLUMN",
    "RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN",
    "RELATIVE_TRANSLATION_WEIGHT_COLUMN",
    "RELATIVE_TRANSLATION_WEIGHT_UNITS",
    "SUPPORTED_ORFDATA_TRANSLATION_UNITS",
    "SUPPORTED_TRANSLATION_UNITS",
    "SYNTHESIS_SCORING_MODES",
    "TRANSLATION_RATE_COLUMN",
    "ChainedAnnotator",
    "ProteinSynthesisAnnotator",
    "attach_protein_synthesis_rate",
    "chain_annotators",
    "hla_c_locus_weight",
    "inv_rank_synthesis_expression",
    "load_orfdata_translation_table",
    "load_peptide_abundance_table",
    "normalize_transcript_id",
    "odds_synthesis_expression",
    "predict_orfdata_translation_weights",
    "predict_protein_synthesis_rate",
    "protein_synthesis_epitope_config",
    "protein_synthesis_vaccine_config",
    "resolve_antigen_peptide_transcripts",
]


def load_peptide_abundance_table(
    source: pd.DataFrame | str | Path,
    *,
    peptide_column: str = "peptide",
) -> pd.DataFrame:
    """Load and validate a precomputed peptide-level canonical abundance table.

    Accepts a :class:`pandas.DataFrame` or path to a TSV, CSV, or Parquet table
    (for example from ``tsamerge`` or :func:`predict_protein_synthesis_rate`).
    Retains only *peptide_column*, canonical columns from
    :data:`ABUNDANCE_VOCABULARY_COLUMNS`, and optional ``unavailable_reasons``.
    Rejects conflicting numeric values for duplicate peptides and preserves
    explicit ``NaN`` (never coercing missing values such as unmeasured
    ``protein_abundance`` or missing 5' UTR ``translation_rate`` to ``0.0``).

    Parameters
    ----------
    source : pandas.DataFrame or str or Path
        Input table containing *peptide_column* and one or more canonical
        abundance columns.
    peptide_column : str, default "peptide"
        Name of the peptide sequence column.

    Returns
    -------
    pandas.DataFrame
        Deduplicated table keyed by *peptide_column* carrying validated
        canonical abundance columns.
    """
    if isinstance(source, (str, Path)):
        path = Path(source).expanduser()
        suffixes = [s.lower() for s in path.suffixes]
        if suffixes and suffixes[-1] == ".parquet":
            raw = pd.read_parquet(path)
        else:
            sep = "," if any(s == ".csv" for s in suffixes) else "\t"
            raw = pd.read_csv(path, sep=sep, comment="#")
    elif isinstance(source, pd.DataFrame):
        raw = source.copy()
    else:
        raise TypeError(
            "peptide_abundance must be a pandas DataFrame or file path; "
            f"got {type(source).__name__}."
        )

    if peptide_column not in raw.columns:
        raise ValueError(
            f"peptide_abundance table missing required {peptide_column!r} column; "
            f"available: {sorted(map(str, raw.columns))}"
        )

    numeric_cols = [col for col in ABUNDANCE_VOCABULARY_COLUMNS if col in raw.columns]
    extra_cols = [col for col in ("unavailable_reasons",) if col in raw.columns]
    if not numeric_cols:
        raise ValueError(
            "peptide_abundance table contains none of the canonical abundance columns "
            f"{list(ABUNDANCE_VOCABULARY_COLUMNS)}; available: {sorted(map(str, raw.columns))}"
        )

    peptides: list[str] = []
    seen: dict[str, dict[str, Any]] = {}
    for row in raw[[peptide_column, *numeric_cols, *extra_cols]].to_dict(orient="records"):
        raw_pep = row[peptide_column]
        if not isinstance(raw_pep, str) or not raw_pep.strip():
            continue
        pep = raw_pep.strip()
        existing = seen.get(pep)
        if existing is None:
            record: dict[str, Any] = {peptide_column: pep}
            for col in numeric_cols:
                val = _parse_optional_abundance_float(row[col], column=col, peptide=pep)
                record[col] = val
            for col in extra_cols:
                raw_reason = row[col]
                record[col] = (
                    str(raw_reason).strip()
                    if isinstance(raw_reason, str) and raw_reason.strip()
                    else pd.NA
                )
            seen[pep] = record
            peptides.append(pep)
            continue

        for col in numeric_cols:
            new_val = _parse_optional_abundance_float(row[col], column=col, peptide=pep)
            prev_val = existing[col]
            if not math.isnan(prev_val) and not math.isnan(new_val):
                if not math.isclose(prev_val, new_val, rel_tol=1e-9, abs_tol=1e-12):
                    raise ValueError(
                        f"Conflicting duplicate {col!r} values for peptide {pep!r}: "
                        f"{prev_val} vs {new_val}."
                    )
            elif math.isnan(prev_val) and not math.isnan(new_val):
                existing[col] = new_val
        for col in extra_cols:
            raw_reason = row[col]
            if isinstance(raw_reason, str) and raw_reason.strip():
                prev_reason = existing[col]
                if pd.isna(prev_reason):
                    existing[col] = raw_reason.strip()
                elif raw_reason.strip() not in str(prev_reason).split(";"):
                    existing[col] = f"{prev_reason};{raw_reason.strip()}"

    rows = [seen[pep] for pep in peptides]
    out = pd.DataFrame(rows, columns=[peptide_column, *numeric_cols, *extra_cols])
    out.attrs = dict(raw.attrs)
    return out


def _parse_optional_abundance_float(value: Any, *, column: str, peptide: str) -> float:
    if value is None or (isinstance(value, float) and math.isnan(value)) or pd.isna(value):
        return float("nan")
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(
            f"Canonical abundance column {column!r} for peptide {peptide!r} "
            f"must be numeric or NaN, got boolean {value!r}."
        )
    try:
        num = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"Canonical abundance column {column!r} for peptide {peptide!r} "
            f"must be numeric or NaN, got {value!r}."
        ) from exc
    if not math.isfinite(num):
        raise ValueError(
            f"Canonical abundance column {column!r} for peptide {peptide!r} "
            f"must be finite or NaN, got {value!r}."
        )
    if column not in _SIGNED_ABUNDANCE_COLUMNS and num < 0.0:
        raise ValueError(
            f"Canonical abundance column {column!r} for peptide {peptide!r} "
            f"must be non-negative, got {value!r}."
        )
    return num


def _lookup_transcript_biotype(transcript_id: str, genome: Any) -> str:
    if genome is None or not transcript_id:
        return ""
    lookup = getattr(genome, "transcript_by_id", None)
    if not callable(lookup):
        return ""
    stable = normalize_transcript_id(transcript_id)
    for candidate_id in (transcript_id, stable):
        if not candidate_id:
            continue
        try:
            tx = lookup(candidate_id)
        except Exception:
            tx = None
        if tx is not None:
            bt = getattr(tx, "biotype", None)
            if isinstance(bt, str) and bt.strip():
                return bt.strip()
    return ""


def _parse_delimited_ids(raw: Any) -> list[str]:
    if raw is None or (isinstance(raw, float) and math.isnan(raw)):
        return []
    if isinstance(raw, str):
        text = raw.strip()
        if not text:
            return []
        parts = [p.strip() for chunk in text.split(";") for p in chunk.split(",")]
        return [p for p in parts if p]
    if isinstance(raw, Iterable) and not isinstance(raw, (bytes, bytearray)):
        out: list[str] = []
        for item in raw:
            if item is not None and str(item).strip():
                out.append(str(item).strip())
        return out
    return []


def resolve_antigen_peptide_transcripts(
    peptides: Iterable[str],
    *,
    antigen: Any = None,
    protein_fragment: Any = None,
    genome: Any = None,
    predictions_df: pd.DataFrame | None = None,
    include_reference_paralogs: bool | None = None,
) -> pd.DataFrame:
    """Resolve encoding ``(peptide, transcript_id, transcript_biotype)`` rows for Vaxrank antigens.

    Collects transcript IDs and biotypes from ``protein_fragment.supporting_reference_transcripts``,
    ``antigen.transcript_ids`` / ``antigen.origin.coding_references``, and
    (when *include_reference_paralogs* is enabled, or by default for CTA
    antigens with a *genome*) all reference proteome sources encoding each
    peptide so multi-paralog shared peptides sum across all encoding coding
    isoforms and paralogs while preserving biotype annotations for non-coding /
    retained-intron / NMD exclusion.

    Parameters
    ----------
    peptides : iterable of str
        Candidate peptide sequences.
    antigen : VaccineAntigen, optional
        Source antigen carrying ``transcript_ids``, ``origin``, and ``kind``.
    protein_fragment : MutantProteinFragment, optional
        Mutation fragment carrying ``supporting_reference_transcripts``.
    genome : pyensembl.Genome, optional
        Reference genome used to resolve missing transcript biotypes and
        reference paralogs when enabled.
    predictions_df : pandas.DataFrame, optional
        Optional prediction frame carrying ``transcript_id`` or
        ``transcript_ids`` fallback columns.
    include_reference_paralogs : bool, optional
        When ``True``, include all reference proteome transcripts encoding each
        peptide from *genome*. Defaults to ``True`` for CTA antigens when
        *genome* is supplied, and ``False`` otherwise.

    Returns
    -------
    pandas.DataFrame
        DataFrame with columns ``["peptide", "transcript_id", "transcript_biotype"]``.
    """
    unique_peptides = tuple(
        dict.fromkeys(
            p.strip() for p in peptides if isinstance(p, str) and p.strip()
        )
    )
    if not unique_peptides:
        return pd.DataFrame(columns=["peptide", "transcript_id", "transcript_biotype"])

    shared_tx_biotypes: dict[str, str] = {}
    if protein_fragment is not None:
        for tx in getattr(protein_fragment, "supporting_reference_transcripts", ()) or ():
            tid = str(getattr(tx, "id", None) or getattr(tx, "transcript_id", "") or "").strip()
            if not tid:
                continue
            bt = str(getattr(tx, "biotype", "") or "").strip()
            if tid not in shared_tx_biotypes or (not shared_tx_biotypes[tid] and bt):
                shared_tx_biotypes[tid] = bt

    if antigen is not None:
        for raw_tid in getattr(antigen, "transcript_ids", ()) or ():
            tid = str(raw_tid).strip()
            if tid and tid not in shared_tx_biotypes:
                shared_tx_biotypes[tid] = _lookup_transcript_biotype(tid, genome)
        origin = getattr(antigen, "origin", None)
        if origin is not None:
            for ref in getattr(origin, "coding_references", ()) or ():
                tid = str(getattr(ref, "transcript_id", "") or "").strip()
                if tid and tid not in shared_tx_biotypes:
                    shared_tx_biotypes[tid] = _lookup_transcript_biotype(tid, genome)

    per_peptide_tx: dict[str, dict[str, str]] = {
        pep: dict(shared_tx_biotypes) for pep in unique_peptides
    }

    if predictions_df is not None and not predictions_df.empty and "peptide" in predictions_df.columns:
        tid_cols = [c for c in ("transcript_id", "transcript_ids") if c in predictions_df.columns]
        bt_col = "transcript_biotype" if "transcript_biotype" in predictions_df.columns else None
        if tid_cols:
            for row in predictions_df[["peptide", *tid_cols, *([bt_col] if bt_col else [])]].to_dict(orient="records"):
                pep = str(row.get("peptide") or "").strip()
                if pep not in per_peptide_tx:
                    continue
                row_bt = str(row.get(bt_col) or "").strip() if bt_col else ""
                for col in tid_cols:
                    for tid in _parse_delimited_ids(row.get(col)):
                        if tid not in per_peptide_tx[pep]:
                            per_peptide_tx[pep][tid] = row_bt or _lookup_transcript_biotype(tid, genome)
                        elif not per_peptide_tx[pep][tid] and row_bt:
                            per_peptide_tx[pep][tid] = row_bt

    resolve_paralogs = (
        include_reference_paralogs
        if include_reference_paralogs is not None
        else (
            genome is not None
            and antigen is not None
            and getattr(antigen, "kind", None) == "CTA"
        )
    )
    if resolve_paralogs and genome is not None:
        from .reference_proteome import self_reference_matches
        from .vaccine_antigen import (
            ANTIGEN_KIND_CTA,
            AminoAcidInterval,
            TargetableMask,
            TumorSpecificityAttestation,
            VaccineAntigen,
        )

        ref_antigen = antigen
        if ref_antigen is None:
            ref_antigen = VaccineAntigen(
                kind=ANTIGEN_KIND_CTA,
                amino_acids=unique_peptides[0],
                targetable_mask=TargetableMask(
                    (AminoAcidInterval(0, len(unique_peptides[0])),)
                ),
                tumor_specificity=TumorSpecificityAttestation(
                    status="admitted",
                    evidence_kind="reference_paralog_lookup",
                    evidence_source="resolve_antigen_peptide_transcripts",
                ),
            )
        matches = self_reference_matches(unique_peptides, ref_antigen, genome)
        for pep in unique_peptides:
            match = matches.get(pep)
            if match is None:
                continue
            for src in getattr(match, "sources", ()) or ():
                tid = str(getattr(src, "transcript_id", "") or "").strip()
                if not tid:
                    continue
                bt = str(getattr(src, "transcript_biotype", "") or "").strip()
                if not bt:
                    bt = _lookup_transcript_biotype(tid, genome)
                if tid not in per_peptide_tx[pep] or (not per_peptide_tx[pep][tid] and bt):
                    per_peptide_tx[pep][tid] = bt

    rows: list[dict[str, str]] = []
    for pep in unique_peptides:
        for tid, bt in per_peptide_tx[pep].items():
            rows.append({
                "peptide": pep,
                "transcript_id": tid,
                "transcript_biotype": bt,
            })
    result = pd.DataFrame(rows, columns=["peptide", "transcript_id", "transcript_biotype"])
    if genome is not None:
        release = getattr(genome, "release", None)
        if isinstance(release, int) and release > 0:
            result.attrs["ensembl_release"] = release
    return result


class ProteinSynthesisAnnotator:
    """Attach canonical 4-quantity abundance & nascent synthesis rate columns to prediction frames.

    Compatible with ``predict_epitopes(..., annotate=...)``,
    ``predict_epitopes_batch(..., annotate=...)``, and
    ``run_vaxrank(..., annotate=...)``. Supports two mutually exclusive sources:

    1. **Precomputed peptide-level abundance table** (``peptide_abundance``, e.g.
       from ``tsamerge`` or :func:`predict_protein_synthesis_rate`).
    2. **Transcript-level TPM and optional translation table/mapping**
       (``transcript_tpm`` plus optional ``transcript_translation`` with
       explicit or self-describing ``translation_units``), delegating
       coding-transcript summing, non-coding/NMD exclusion, scope/version
       validation, DNA-only ``NaN`` preservation, and missing-translation
       neutrality (``NaN -> 1.0`` inside RNA synthesis sums) to
       :func:`topiary.predict_protein_synthesis_rate`.

    Parameters
    ----------
    peptide_abundance : pandas.DataFrame or str or Path, optional
        Precomputed peptide-level abundance table carrying canonical columns
        from :data:`ABUNDANCE_VOCABULARY_COLUMNS`. Mutually exclusive with
        transcript-level arguments.
    transcript_tpm : mapping or pandas.DataFrame, optional
        Transcript-level linear TPM. Leave ``None`` for DNA-only mode (keeps
        ``peptide_tpm`` and ``protein_synthesis_rate`` /
        ``relative_protein_synthesis_rate`` explicitly ``NaN``).
    transcript_translation : mapping, pandas.DataFrame, or orfdata TranslationTable, optional
        Transcript-level translation table or mapping. Self-describing
        ``orfdata`` tables (carrying ``units`` metadata, e.g. from
        :func:`load_orfdata_translation_table` or
        :func:`predict_orfdata_translation_weights`) dispatch automatically;
        untagged DataFrames with one canonical translation column auto-infer
        *translation_units*; bare ``{transcript_id: float}`` dicts require
        explicit *translation_units*.
    translation_units : str, optional
        Explicit scale units for *transcript_translation*
        (``"ln_compositional_regression_residual"``,
        ``"relative_translation_weight"``, ``"ln_translation_efficiency"``,
        ``"log2_translation_efficiency"``, or ``"linear_translation_rate"``;
        ``"linear_mean_ribosome_load"`` is rejected loudly).
    translation_column : str, optional
        Optional explicit value column name in a DataFrame
        *transcript_translation* input.
    peptide_transcripts : pandas.DataFrame or mapping, optional
        Optional explicit mapping ``{peptide: [transcript_ids]}`` or DataFrame
        overriding automatic resolution from ``antigen`` / ``protein_fragment``.
    alpha : float, optional
        Scaling exponent for ``"ln_translation_efficiency"``
        (``exp(alpha * score)``) or ``"log2_translation_efficiency"``
        (``2^(alpha * score)``) inputs only.
    ensembl_release : int, optional
        Expected Ensembl release verified across transcript inputs.
    species : str, optional
        Expected species verified across transcript inputs.
    assembly : str, optional
        Expected genome assembly verified across transcript inputs.
    require_release_match : bool, default True
        Validate species, assembly, Ensembl release, transcript versions, and
        non-zero transcript ID overlap.
    exclude_noncoding : bool, default True
        Exclude retained-intron, NMD, and non-coding transcripts.
    include_reference_paralogs : bool, optional
        Passed to :func:`resolve_antigen_peptide_transcripts` when
        *peptide_transcripts* is omitted.
    compute_alt_synthesis : bool, default True
        When ``True`` and a mutation ``protein_fragment`` carries measured RNA
        support (``n_rna_overlapping > 0``) in RNA mode, attach allele-specific
        ``alt_tpm`` and (in calibrated/log-ratio mode)
        ``alt_protein_synthesis_rate`` for target-overlapping mutant peptides
        using ``rna_vaf = n_rna_alt / n_rna_overlapping``. Leaves ``alt_tpm``
        and ``alt_protein_synthesis_rate`` explicitly ``NaN`` when
        allele-specific RNA depth is absent or in DNA-only mode.
    """

    def __init__(
        self,
        *,
        peptide_abundance: pd.DataFrame | str | Path | None = None,
        transcript_tpm: Mapping[str, Any] | pd.DataFrame | None = None,
        transcript_translation: Mapping[str, Any] | pd.DataFrame | Any | None = None,
        translation_units: str | None = None,
        translation_column: str | None = None,
        peptide_transcripts: pd.DataFrame | Mapping[str, Iterable[str]] | None = None,
        alpha: float | None = None,
        ensembl_release: int | None = None,
        species: str | None = None,
        assembly: str | None = None,
        require_release_match: bool = True,
        exclude_noncoding: bool = True,
        include_reference_paralogs: bool | None = None,
        compute_alt_synthesis: bool = True,
    ):
        has_transcript_inputs = any(
            x is not None
            for x in (
                transcript_tpm,
                transcript_translation,
                peptide_transcripts,
            )
        )
        has_translation_options = (
            translation_units is not None
            or translation_column is not None
            or alpha is not None
        )
        if peptide_abundance is not None and (has_transcript_inputs or has_translation_options):
            raise ValueError(
                "Supply either peptide_abundance or transcript-level inputs "
                "(transcript_tpm / transcript_translation / peptide_transcripts), not both."
            )
        if peptide_abundance is None and not has_transcript_inputs:
            raise ValueError(
                "ProteinSynthesisAnnotator requires peptide_abundance or at least one "
                "transcript-level input (transcript_tpm, transcript_translation, or "
                "peptide_transcripts)."
            )
        if transcript_translation is None and (
            translation_units is not None or translation_column is not None
        ):
            raise ValueError(
                "translation_units and translation_column require transcript_translation."
            )
        self.peptide_abundance_df = (
            load_peptide_abundance_table(peptide_abundance)
            if peptide_abundance is not None
            else None
        )
        self.transcript_tpm = transcript_tpm
        self.transcript_translation = transcript_translation
        self.translation_units = translation_units
        self.translation_column = translation_column
        self.peptide_transcripts = peptide_transcripts
        self.alpha = alpha
        self.ensembl_release = ensembl_release
        self.species = species
        self.assembly = assembly
        self.require_release_match = require_release_match
        self.exclude_noncoding = exclude_noncoding
        self.include_reference_paralogs = include_reference_paralogs
        self.compute_alt_synthesis = compute_alt_synthesis

    def __call__(self, predictions_df: pd.DataFrame) -> pd.DataFrame:
        return self.annotate_frame(predictions_df)

    def annotate_frame(
        self,
        predictions_df: pd.DataFrame,
        *,
        antigen: Any = None,
        protein_fragment: Any = None,
        genome: Any = None,
    ) -> pd.DataFrame:
        """Annotate ``predictions_df`` in place with canonical abundance columns."""
        if predictions_df is None or predictions_df.empty:
            return predictions_df
        if "peptide" not in predictions_df.columns:
            raise ValueError("predictions_df must contain a 'peptide' column.")

        if self.peptide_abundance_df is not None:
            indexed = self.peptide_abundance_df.set_index("peptide")
            pep_series = predictions_df["peptide"].astype(str).str.strip()
            for col in indexed.columns:
                if col in predictions_df.columns:
                    continue
                predictions_df[col] = pep_series.map(indexed[col])
            return predictions_df

        peptides = tuple(
            dict.fromkeys(
                str(p).strip()
                for p in predictions_df["peptide"].tolist()
                if isinstance(p, str) and p.strip()
            )
        )
        if self.peptide_transcripts is not None:
            pt_input = self.peptide_transcripts
        else:
            pt_input = resolve_antigen_peptide_transcripts(
                peptides,
                antigen=antigen,
                protein_fragment=protein_fragment,
                genome=genome,
                predictions_df=predictions_df,
                include_reference_paralogs=self.include_reference_paralogs,
            )

        synth_df = predict_protein_synthesis_rate(
            pt_input,
            transcript_tpm=self.transcript_tpm,
            transcript_translation=self.transcript_translation,
            translation_units=self.translation_units,
            translation_column=self.translation_column,
            alpha=self.alpha,
            ensembl_release=self.ensembl_release,
            species=self.species,
            assembly=self.assembly,
            require_release_match=self.require_release_match,
            exclude_noncoding=self.exclude_noncoding,
        )
        attach_cols = [
            col
            for col in synth_df.columns
            if col != "peptide" and not col.startswith("n_")
        ]
        relative_mode = RELATIVE_PROTEIN_SYNTHESIS_RATE_COLUMN in synth_df.columns

        indexed_synth = synth_df.set_index("peptide")
        pep_series = predictions_df["peptide"].astype(str).str.strip()
        for col in attach_cols:
            predictions_df[col] = pep_series.map(indexed_synth[col])

        if self.compute_alt_synthesis and protein_fragment is not None:
            self._attach_alt_synthesis_columns(
                predictions_df,
                antigen=antigen,
                protein_fragment=protein_fragment,
                relative_mode=relative_mode,
            )

        for attr_key in (
            "topiary_translation_efficiency_alpha",
            "ensembl_release",
            "species",
            "assembly",
            "translation_score_units",
            "units",
            "model",
            "model_version",
            "training_revision",
            "panel",
            "transfer",
        ):
            if attr_key in synth_df.attrs:
                predictions_df.attrs[attr_key] = synth_df.attrs[attr_key]
        return predictions_df

    def _attach_alt_synthesis_columns(
        self,
        predictions_df: pd.DataFrame,
        *,
        antigen: Any,
        protein_fragment: Any,
        relative_mode: bool,
    ) -> None:
        n_alt = getattr(protein_fragment, "n_rna_alt", None)
        n_overlap = getattr(protein_fragment, "n_rna_overlapping", None)
        rna_vaf: float | None = None
        if (
            self.transcript_tpm is not None
            and isinstance(n_alt, (int, float))
            and not isinstance(n_alt, bool)
            and isinstance(n_overlap, (int, float))
            and not isinstance(n_overlap, bool)
            and n_overlap > 0
            and n_alt >= 0
        ):
            rna_vaf = min(1.0, float(n_alt) / float(n_overlap))

        alt_tpm_vals: list[float] = []
        alt_synth_vals: list[float] = []
        offsets = (
            predictions_df["peptide_offset"].tolist()
            if "peptide_offset" in predictions_df.columns
            else [None] * len(predictions_df)
        )
        peps = predictions_df["peptide"].tolist()
        pep_tpms = predictions_df[PEPTIDE_TPM_COLUMN].tolist()
        synths = (
            predictions_df[PROTEIN_SYNTHESIS_RATE_COLUMN].tolist()
            if not relative_mode and PROTEIN_SYNTHESIS_RATE_COLUMN in predictions_df.columns
            else [float("nan")] * len(predictions_df)
        )
        for pep, offset, pep_tpm, synth in zip(peps, offsets, pep_tpms, synths, strict=True):
            is_mutant = True
            if antigen is not None and isinstance(offset, (int, np.integer)):
                is_mutant = bool(
                    antigen.interval_is_targetable(int(offset), int(offset) + len(str(pep)))
                )
            if rna_vaf is None or not is_mutant or pd.isna(pep_tpm):
                alt_tpm_vals.append(float("nan"))
                alt_synth_vals.append(float("nan"))
            else:
                alt_tpm_vals.append(float(pep_tpm) * rna_vaf)
                alt_synth_vals.append(
                    float(synth) * rna_vaf if not pd.isna(synth) else float("nan")
                )

        predictions_df[ALT_TPM_COLUMN] = alt_tpm_vals
        if not relative_mode:
            predictions_df[ALT_PROTEIN_SYNTHESIS_RATE_COLUMN] = alt_synth_vals


class ChainedAnnotator:
    """Compose multiple prediction-frame annotators in declared order.

    Parameters
    ----------
    annotators : sequence of callable
        Prediction-frame annotators executed sequentially on each frame.
    """

    def __init__(self, annotators: Sequence[Any]):
        self.annotators = tuple(annotators)

    def __call__(self, predictions_df: pd.DataFrame) -> pd.DataFrame:
        return self.annotate_frame(predictions_df)

    def annotate_frame(
        self,
        predictions_df: pd.DataFrame,
        *,
        antigen: Any = None,
        protein_fragment: Any = None,
        genome: Any = None,
    ) -> pd.DataFrame:
        for annotator in self.annotators:
            hook = getattr(annotator, "annotate_frame", None)
            if callable(hook):
                hook(
                    predictions_df,
                    antigen=antigen,
                    protein_fragment=protein_fragment,
                    genome=genome,
                )
            else:
                annotator(predictions_df)
        return predictions_df


def chain_annotators(*annotators: Any) -> Any:
    """Compose non-None prediction-frame annotators (e.g. synthesis + MS lookup).

    Parameters
    ----------
    *annotators : callable or None
        Annotators accepting ``(predictions_df)`` or exposing
        ``.annotate_frame(predictions_df, antigen=..., protein_fragment=..., genome=...)``.

    Returns
    -------
    callable or None
        Single composed :class:`ChainedAnnotator`, the sole non-None annotator,
        or ``None``.
    """
    active = tuple(a for a in annotators if a is not None)
    if not active:
        return None
    if len(active) == 1:
        return active[0]
    return ChainedAnnotator(active)


def protein_synthesis_epitope_config(
    *,
    scoring: str = "inv_rank",
    presentation_methods: str | Sequence[str] | None = None,
    abundance_column: str | None = None,
    rate_column: str | None = None,
    dna_only: bool = False,
    locus_c_weight: float = DEFAULT_HLA_C_WEIGHT,
    floor: float = DEFAULT_INV_RANK_FLOOR,
    max_p: float = DEFAULT_ODDS_MAX_P,
    weights: Sequence[float] | None = None,
    filter_expr: str | None = None,
    min_epitope_score: float = DEFAULT_MIN_EPITOPE_SCORE,
    default_methods: dict[str, str] | None = None,
    use_selection_policy: bool = False,
    policy_name: str | None = None,
) -> EpitopeConfig:
    """Build an :class:`~vaxrank.epitope_config.EpitopeConfig` for uncompressed synthesis scoring.

    Avoids raw sigmoid probability compression (``pres * sqrt(A)``) by
    multiplying uncompressed ``odds`` or ``inv_rank`` / ``inv_rank_geomean`` /
    ``inv_rank_mean`` with the ``mhcgnomes``-backed HLA-C locus weight
    (``where(mhc_gene.eq("C"), locus_c_weight, 1.0)``) and
    ``log2(1 + <abundance_column>)`` (or ``Column(<rate_column>).fillna(1.0)``
    in DNA-only mode). Scores stay strictly non-negative so plain mutation-level
    summation via :func:`protein_synthesis_vaccine_config` works directly.

    Parameters
    ----------
    scoring : {'odds', 'inv_rank', 'inv_rank_geomean', 'inv_rank_mean'}, default 'inv_rank'
        Uncompressed presentation transform:
        - ``'odds'``: ``Presentation[method].score.odds(max_p)``
        - ``'inv_rank'``: ``Presentation[method].rank.inv_rank(floor)`` (or
          ``inv_rank_geomean`` when multiple *presentation_methods* are supplied)
        - ``'inv_rank_geomean'``: Soft-AND multi-model ``inv_rank_geomean``
        - ``'inv_rank_mean'``: Soft-OR multi-model ``inv_rank_mean``
    presentation_methods : str, sequence of str, or None, optional
        Single method name (e.g. ``"mhcflurry"``), multiple methods for
        consensus (e.g. ``("mhcflurry", "mhcprime")``), or ``None`` for
        unqualified ``Presentation``.
    abundance_column : str, optional
        Abundance column scaled via ``log2(1 + col)`` in RNA mode. Defaults to
        ``"protein_synthesis_rate"``; may also be
        ``"alt_protein_synthesis_rate"``, ``"relative_protein_synthesis_rate"``,
        ``"peptide_tpm"``, ``"alt_tpm"``, or ``"protein_abundance"``. Cannot be
        set with ``dna_only=True``.
    rate_column : str, optional
        Rate/weight column used via ``.fillna(1.0)`` when ``dna_only=True``.
        Defaults to ``"translation_rate"``; pass
        ``"relative_translation_weight"`` for ``orfdata`` ``exp(score)`` weights.
    dna_only : bool, default False
        When ``True``, score without RNA using
        ``Column(rate_column).fillna(1.0)``.
    locus_c_weight : float, default 0.35
        Multiplicative weight applied to ``mhc_gene == "C"`` (HLA-C) rows.
    floor : float, default 0.01
        Stabilizing rank floor in ``1 / (max(rank, 0) + floor)``.
    max_p : float, default 0.9999
        Upper clip in ``p / (1 - p)`` for ``scoring='odds'``.
    weights : sequence of float, optional
        Optional per-method consensus weights (NaN-skipping renormalization).
    filter_expr : str, optional
        Optional Topiary DSL filter expression.
    min_epitope_score : float, default 1e-5
        Minimum score threshold.
    default_methods : dict[str, str], optional
        Optional per-kind default predictor mapping.
    use_selection_policy : bool, default False
        When ``True``, return an :class:`EpitopeConfig` backed by a portable
        Topiary ``selection_policy`` dict rather than bare ``score_expr``.
    policy_name : str, optional
        Optional policy name when ``use_selection_policy=True``.

    Returns
    -------
    EpitopeConfig
        Configured epitope scoring specification.
    """
    if scoring not in SYNTHESIS_SCORING_MODES:
        raise ValueError(
            f"Unsupported scoring mode {scoring!r}; expected one of "
            f"{sorted(SYNTHESIS_SCORING_MODES)}."
        )

    if scoring == "odds":
        if weights is not None:
            raise ValueError("weights applies only to multi-model inv_rank consensus scoring.")
        if isinstance(presentation_methods, Sequence) and not isinstance(presentation_methods, str):
            methods_list = list(presentation_methods)
            if len(methods_list) != 1:
                raise ValueError(
                    "scoring='odds' takes a single presentation_methods name (or None); "
                    "use scoring='inv_rank_geomean' or 'inv_rank_mean' for multiple models."
                )
            method_arg: str | None = methods_list[0]
        else:
            method_arg = presentation_methods
        expr = odds_synthesis_expression(
            presentation_method=method_arg,
            locus_c_weight=locus_c_weight,
            max_p=max_p,
            abundance_column=abundance_column,
            rate_column=rate_column,
            dna_only=dna_only,
        )
    else:
        consensus = "mean" if scoring == "inv_rank_mean" else "geomean"
        expr = inv_rank_synthesis_expression(
            presentation_methods=presentation_methods,
            locus_c_weight=locus_c_weight,
            floor=floor,
            weights=weights,
            consensus=consensus,
            abundance_column=abundance_column,
            rate_column=rate_column,
            dna_only=dna_only,
        )

    expr_str = repr(expr)
    if use_selection_policy:
        resolved_name = policy_name or f"protein-synthesis-{scoring.replace('_', '-')}"
        policy_dict: dict[str, Any] = {
            "schema_version": 2,
            "name": resolved_name,
            "score_by": expr_str,
            "filter_by": filter_expr,
            "ascending": False,
            "duplicates": "error",
            "strata": ["candidate_mhc_class"],
            "default_methods": dict(default_methods) if default_methods else None,
            "default_versions": None,
            "score_fill": None,
            "min_score": min_epitope_score,
            "criteria": [],
            "ranking_by": [],
            "unknown": "exclude",
        }
        return EpitopeConfig(
            selection_policy=policy_dict,
            default_methods=dict(default_methods) if default_methods else None,
            min_epitope_score=min_epitope_score,
        )

    return EpitopeConfig(
        filter_expr=filter_expr,
        score_expr=expr_str,
        min_epitope_score=min_epitope_score,
        default_methods=dict(default_methods) if default_methods else None,
    )


def protein_synthesis_vaccine_config(
    *,
    combined_score_expr: str = SOURCE_AGNOSTIC_COMBINED_SCORE_EXPR,
    **kwargs: Any,
) -> VaccineConfig:
    """Build a :class:`~vaxrank.vaccine_config.VaccineConfig` paired with synthesis scoring.

    Defaults ``combined_score_expr`` to ``"target_epitope_score"`` so that
    strictly non-negative per-epitope ``odds`` / ``inv_rank`` ×
    ``log2(1 + protein_synthesis_rate)`` scores sum cleanly across all target
    epitopes of a mutation without double-counting RNA abundance.

    Parameters
    ----------
    combined_score_expr : str, default "target_epitope_score"
        Combined-score DSL expression (also accepts
        ``log2(1 + protein_synthesis_rate) * target_epitope_score`` when
        scoring abundance at the vaccine-peptide level instead of the epitope
        level).
    **kwargs : Any
        Additional fields forwarded to :class:`~vaxrank.vaccine_config.VaccineConfig`.

    Returns
    -------
    VaccineConfig
        Validated vaccine configuration.
    """
    return VaccineConfig(combined_score_expr=combined_score_expr, **kwargs)
