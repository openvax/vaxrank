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

"""Cross-species bulk RNA-seq allele-specific MHC expression and upstream
MHC LOH/mutation tool ingestion (#936).

Supports BOTH:
1. **Upstream companion tool ingestors** (normalized cross-species via
   ``mhcgnomes`` across human HLA, canine DLA, murine H-2, swine SLA, etc.,
   strictly keeping DNA LOH/mutations separate from RNA expression):
   - Bulk RNA ASE: ``T1K``, ``arcasHLA``, ``HLApers``
   - DNA copy-number LOH & somatic MHC mutations: ``LOHHLA``, ``DASH``,
     ``LILAC``, ``POLYSOLVER``
2. **Direct computational bulk RNA-seq allele-specific MHC estimators** (no
   external HLA-only binaries required; works for human, dog, mouse, swine):
   - Personalized patient MHC allele FASTA discriminating k-mer read quantifier
     over bulk RNA-seq FASTQ/FASTA reads (with tumor-purity caveat tracking)
   - Optional ``isovar``-assisted local RNA assembly around polymorphic MHC
     exon variants distinguishing heterozygous alleles at an MHC locus
"""

from __future__ import annotations

import csv
from dataclasses import asdict, dataclass
import json
import logging
import math
from collections.abc import Mapping
from numbers import Real
from pathlib import Path
import re
from typing import Any, Iterable

import mhcgnomes

from .mhc_allele_status import (
    APMGeneStatus,
    APMStatus,
    MHCAlleleStatus,
    MHCAlleleStatusBundle,
    classify_apm_status,
    effective_format_suffix,
    normalize_mhc_allele_name,
    open_maybe_compressed_text,
)

logger = logging.getLogger(__name__)

_DNA_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_MISSING_SENTINELS = frozenset({"", "na", "n/a", "nan", "none", "null", "."})


def _revcomp(seq: str) -> str:
    return seq.translate(_DNA_COMPLEMENT)[::-1]


def _open_text(path: Path):
    return open_maybe_compressed_text(path)


def first_present_value(row: Mapping[str, Any], *keys: str) -> Any:
    """Return the first non-missing value among ``keys`` in ``row`` (#1258).

    Skips ``None``, ``NaN``, empty strings, and standard missing-value sentinels
    (``NA``, ``N/A``, ``nan``, ``None``, ``null``, ``.``) so fallback columns
    (e.g. LOHHLA ``PVal_unique`` -> ``PVal_total``) are never short-circuited
    by truthy ``"NA"`` strings.
    """
    for key in keys:
        if key not in row:
            continue
        val = row[key]
        if val is None:
            continue
        if isinstance(val, float) and math.isnan(val):
            continue
        if isinstance(val, str):
            stripped = val.strip()
            if stripped.lower() in _MISSING_SENTINELS:
                continue
            return stripped
        return val
    return None


def _safe_float(val: Any) -> float | None:
    if val is None or isinstance(val, bool):
        return None
    if isinstance(val, Real):
        f = float(val)
        return f if math.isfinite(f) else None
    text = str(val).strip()
    if not text or text.lower() in ("na", "nan", "none", "null", ".", "-"):
        return None
    try:
        f = float(text)
    except ValueError:
        return None
    return f if math.isfinite(f) else None


def _allele_locus_key(allele: str) -> str:
    """Group canonical MHC alleles by ``(species_prefix, gene_name)`` via
    ``mhcgnomes`` so within-locus ASE ratios compare homologous alleles
    (e.g. HLA-A vs HLA-A, DLA-88 vs DLA-88, H2-K vs H2-K, SLA-1 vs SLA-1)."""
    canon = normalize_mhc_allele_name(allele)
    try:
        parsed = mhcgnomes.parse(canon, raise_on_error=False)
    except Exception:
        parsed = None
    if parsed is not None:
        sp = getattr(parsed, "species_prefix", None) or ""
        gene = getattr(parsed, "gene_name", None) or ""
        if sp and gene:
            return f"{sp}-{gene}"
    # Fallback prefix before '*'
    return canon.split("*", 1)[0]


@dataclass(frozen=True)
class MHCExpressionPolicy:
    """Explicit per-trial YAML policy for bulk MHC ASE & companion tool ingestion."""
    kmer_size: int = 21
    min_discriminating_kmers: int = 5
    min_locus_supporting_reads: int = 10
    default_tumor_purity: float | None = None
    lohhla_pvalue_threshold: float = 0.01
    dash_deletion_threshold: float = 0.5
    lilac_min_copy_number: float = 0.5

    def __post_init__(self):
        for name, lo in (
            ("kmer_size", 9),
            ("min_discriminating_kmers", 1),
            ("min_locus_supporting_reads", 1),
        ):
            val = getattr(self, name)
            if isinstance(val, bool) or not isinstance(val, int) or val < lo:
                raise ValueError(f"mhc_expression.{name} must be an integer >= {lo}")
        if self.default_tumor_purity is not None:
            p = _safe_float(self.default_tumor_purity)
            if p is None or not 0.0 <= p <= 1.0:
                raise ValueError("mhc_expression.default_tumor_purity must be in [0.0, 1.0]")
            object.__setattr__(self, "default_tumor_purity", p)
        for name in ("lohhla_pvalue_threshold", "dash_deletion_threshold"):
            v = _safe_float(getattr(self, name))
            if v is None or not 0.0 <= v <= 1.0:
                raise ValueError(f"mhc_expression.{name} must be in [0.0, 1.0]")
            object.__setattr__(self, name, v)
        cn = _safe_float(self.lilac_min_copy_number)
        if cn is None or cn < 0.0:
            raise ValueError("mhc_expression.lilac_min_copy_number must be >= 0.0")
        object.__setattr__(self, "lilac_min_copy_number", cn)

    @classmethod
    def resolve(cls, value: MHCExpressionPolicy | dict[str, Any] | None = None) -> MHCExpressionPolicy:
        if value is None:
            return cls()
        if isinstance(value, cls):
            return value
        if not isinstance(value, dict):
            raise ValueError(f"mhc_expression must be a dict or MHCExpressionPolicy, got {type(value).__name__}")
        defaults = cls().to_dict()
        unknown = set(value) - set(defaults)
        if unknown:
            raise ValueError(
                f"Unknown mhc_expression keys: {', '.join(sorted(unknown))}. "
                f"Valid keys: {', '.join(sorted(defaults))}"
            )
        merged = {k: (defaults[k] if value.get(k) is None else value[k]) for k in defaults}
        return cls(**merged)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def _bundle_from_allele_abundances(
    abundances: dict[str, float],
    *,
    assay_source: str,
    source_path: str,
    tumor_purity: float | None = None,
    notes_by_allele: dict[str, str] | None = None,
) -> MHCAlleleStatusBundle:
    """Convert canonical ``{allele: tpm_or_abundance}`` into an
    ``MHCAlleleStatusBundle`` with within-locus ``bulk_rna_allele_ratio``."""
    notes_by_allele = notes_by_allele or {}
    by_locus: dict[str, list[tuple[str, float]]] = {}
    for raw_allele, abund in abundances.items():
        canon = normalize_mhc_allele_name(raw_allele)
        locus = _allele_locus_key(canon)
        by_locus.setdefault(locus, []).append((canon, max(0.0, float(abund))))

    records: list[MHCAlleleStatus] = []
    for locus, entries in sorted(by_locus.items()):
        locus_total = sum(v for _, v in entries)
        for canon, abund in entries:
            ratio = (abund / locus_total) if locus_total > 0 else None
            records.append(
                MHCAlleleStatus(
                    allele=canon,
                    status="unknown",
                    bulk_rna_tpm=round(abund, 4),
                    bulk_rna_allele_ratio=(round(ratio, 6) if ratio is not None else None),
                    tumor_purity=tumor_purity,
                    assay_source=assay_source,
                    notes=notes_by_allele.get(canon, f"locus={locus}; bulk_rna_ase"),
                )
            )
    return MHCAlleleStatusBundle(alleles=tuple(records), source_path=source_path)


# ---------------------------------------------------------------------------
# 1. Upstream companion tool ingestors (cross-species via mhcgnomes)
# ---------------------------------------------------------------------------


_PRESENTING_MHC_CLASSES = frozenset({"I", "Ia", "Ib", "II", "IIa", "IIb"})
_NON_PRESENTING_MHC_LIKE_GENES = frozenset({"HFE", "MICA", "MICB", "MR1", "CD1A", "CD1B", "CD1C", "CD1D", "CD1E"})
_APM_GENE_NAMES = frozenset({"B2M", "TAP1", "TAP2", "NLRC5", "JAK1", "JAK2"})


def _canonical_protein_level_mhc_allele(parsed: Any) -> str:
    """Collapse synonymous 3rd/4th MHC allele fields (e.g. ``HLA-A*01:01:02`` ->
    ``HLA-A*01:01``) while preserving 1- and 2-field alleles (including murine
    ``H2-Kb``) unchanged."""
    allele_fields = getattr(parsed, "allele_fields", None)
    if (
        allele_fields is not None
        and len(allele_fields) > 2
        and hasattr(parsed, "restrict_allele_fields")
    ):
        restricted = parsed.restrict_allele_fields(2)
        if restricted is not None:
            return restricted.to_string()
    return parsed.to_string()


def _classify_t1k_entry(raw_name: str) -> tuple[str, str]:
    """Classify a T1K allele/gene token using ``mhcgnomes``.

    Returns ``(kind, canonical_name)`` where ``kind`` is one of:
    - ``"allele"``: antigen-presenting MHC allele normalized to 2-field protein
      resolution so T1K RNA calls merge cleanly with DNA callers (LILAC/LOHHLA).
    - ``"apm"``: antigen-presentation machinery gene (``TAP1``, ``TAP2``, ``B2M``,
      etc.) routed into ``APMStatus``.
    - ``"skip"``: non-presenting MHC-region gene (e.g. ``MICA``, ``MICB``,
      ``HFE``) excluded from ``MHCAlleleStatusBundle.alleles``.
    """
    token = raw_name.strip()
    if not token or token == ".":
        return "skip", ""

    parsed = mhcgnomes.parse(token, raise_on_error=False)
    if parsed is None:
        return "allele", normalize_mhc_allele_name(token)

    gene_name = str(getattr(parsed, "gene_name", "") or "").strip().upper()
    mhc_class = str(getattr(parsed, "mhc_class", "") or "").strip()

    if gene_name in _APM_GENE_NAMES:
        return "apm", gene_name
    if gene_name in _NON_PRESENTING_MHC_LIKE_GENES:
        return "skip", gene_name
    if mhc_class and mhc_class not in _PRESENTING_MHC_CLASSES:
        return "skip", gene_name or token
    return "allele", _canonical_protein_level_mhc_allele(parsed)


def load_t1k_mhc_expression(
    path: str | Path,
    *,
    tumor_purity: float | None = None,
    policy: MHCExpressionPolicy | dict[str, Any] | None = None,
) -> MHCAlleleStatusBundle:
    """Parse T1K ``*_genotype.tsv`` (8-column headerless or headered) or
    ``*_expression.tsv`` into an ``MHCAlleleStatusBundle`` (RNA axis only).

    Uses ``mhcgnomes`` to classify entries across species (human HLA, canine
    DLA, murine H-2, swine SLA, etc.):
    - Antigen-presenting MHC alleles (Class I / II) are normalized to 2-field
      protein resolution (e.g. ``HLA-B*08:01:02`` -> ``HLA-B*08:01``) so T1K
      RNA abundance merges cleanly with DNA callers (LILAC, LOHHLA, DASH).
    - ``TAP1`` / ``TAP2`` (and any other APM genes) emitted by T1K are routed
      into ``bundle.apm`` (``APMStatus``) instead of polluting ``bundle.alleles``.
    - Non-presenting MHC-region loci (e.g. ``MICA``, ``MICB``, ``HFE``) are
      skipped.
    """
    pol = MHCExpressionPolicy.resolve(policy)
    purity = tumor_purity if tumor_purity is not None else pol.default_tumor_purity
    p = Path(path).expanduser().resolve()
    if not p.is_file():
        raise FileNotFoundError(f"T1K file not found: {p}")

    abundances: dict[str, float] = {}
    apm_abundances: dict[str, float] = {}

    def record(raw_name: str, ab: float | None, quality: str | None = None) -> None:
        if not raw_name or raw_name == "." or ab is None:
            return
        if quality is not None:
            score = _safe_float(quality)
            if score is None or score <= 0:
                logger.warning("Skipping T1K call %s with quality %r", raw_name, quality)
                return
        choices = {_classify_t1k_entry(name) for name in raw_name.split(",") if name.strip() not in ("", ".")}
        if len(choices) != 1:
            logger.warning("Unresolved T1K alternatives %s", raw_name)
            return
        kind, canon = choices.pop()
        if not canon or kind == "skip":
            return
        if kind == "apm":
            apm_abundances[canon] = apm_abundances.get(canon, 0.0) + max(0.0, float(ab))
        else:
            abundances[canon] = abundances.get(canon, 0.0) + max(0.0, float(ab))

    with _open_text(p) as handle:
        lines = [ln.strip() for ln in handle if ln.strip() and not ln.startswith("#")]

    if not lines:
        return MHCAlleleStatusBundle(source_path=str(p))

    fields = [c.strip().lower().replace("_", "") for c in lines[0].split("\t")]
    if "allele1" in fields:
        for row in csv.DictReader(lines[1:], fieldnames=fields, delimiter="\t"):
            for index in ("1", "2"):
                record(
                    row.get("allele" + index) or "",
                    _safe_float(row.get("abund" + index) or row.get("abundance" + index)),
                    row.get("qual" + index) or row.get("quality" + index) or "",
                )
    elif "allele" in fields or "targetid" in fields:
        for row in csv.DictReader(lines[1:], fieldnames=fields, delimiter="\t"):
            record(
                row.get("allele") or row.get("targetid") or "",
                _safe_float(row.get("tpm") or row.get("abundance") or row.get("count")),
            )
    else:
        for line in lines:
            cols = line.split("\t")
            if len(cols) == 2 and not p.name.endswith(("_genotype.tsv", "_genotype.tsv.gz")):
                record(cols[0].strip(), _safe_float(cols[1]))
            elif len(cols) >= 5:
                for start in (2, 5):
                    if start + 2 < len(cols):
                        record(cols[start].strip(), _safe_float(cols[start + 1]), cols[start + 2])
                    elif start < len(cols) and cols[start] != ".":
                        logger.warning("Skipping incomplete T1K call %s", cols[start])
            else:
                raise ValueError(f"Malformed T1K row with {len(cols)} columns in {p}")

    bundle = _bundle_from_allele_abundances(
        abundances,
        assay_source="T1K",
        source_path=str(p),
        tumor_purity=purity,
    )
    if not apm_abundances:
        return bundle

    apm_gene_records: list[APMGeneStatus] = []
    legacy_apm: dict[str, str] = {}
    for gene_name, abund in sorted(apm_abundances.items()):
        rna_status = "expressed" if abund > 0.0 else "silenced"
        apm_gene_records.append(
            APMGeneStatus(
                gene=gene_name,
                dna_status="unknown",
                rna_status=rna_status,
                rna_ntpm=round(abund, 4),
                assay_source="T1K",
                notes="T1K RNA abundance",
            )
        )
        legacy_attr = f"{gene_name.lower()}_status"
        if legacy_attr in (
            "b2m_status",
            "tap1_status",
            "tap2_status",
            "nlrc5_status",
            "jak1_status",
            "jak2_status",
        ):
            legacy_apm[legacy_attr] = f"{rna_status} (T1K RNA={abund:.1f})"

    apm = APMStatus(
        b2m_status=legacy_apm.get("b2m_status", ""),
        tap1_status=legacy_apm.get("tap1_status", ""),
        tap2_status=legacy_apm.get("tap2_status", ""),
        nlrc5_status=legacy_apm.get("nlrc5_status", ""),
        jak1_status=legacy_apm.get("jak1_status", ""),
        jak2_status=legacy_apm.get("jak2_status", ""),
        notes="T1K RNA APM gene abundances",
        genes=tuple(apm_gene_records),
    )
    return MHCAlleleStatusBundle(
        alleles=bundle.alleles,
        apm=apm,
        source_path=bundle.source_path,
    )


def load_arcashla_mhc_expression(
    path: str | Path,
    *,
    tumor_purity: float | None = None,
    policy: MHCExpressionPolicy | dict[str, Any] | None = None,
) -> MHCAlleleStatusBundle:
    """Parse arcasHLA ``*.quant.tsv`` (or CSV/JSON allele quantification) into
    an ``MHCAlleleStatusBundle`` (RNA axis only)."""
    pol = MHCExpressionPolicy.resolve(policy)
    purity = tumor_purity if tumor_purity is not None else pol.default_tumor_purity
    p = Path(path).expanduser().resolve()
    if not p.is_file():
        raise FileNotFoundError(f"arcasHLA file not found: {p}")

    abundances: dict[str, float] = {}
    fmt_suffix = effective_format_suffix(p)
    if fmt_suffix == ".json":
        with _open_text(p) as handle:
            data = json.load(handle)
        if isinstance(data, dict):
            for k, v in data.items():
                ab = _safe_float(v)
                if ab is not None:
                    canon = normalize_mhc_allele_name(k)
                    abundances[canon] = abundances.get(canon, 0.0) + ab
    else:
        delimiter = "\t" if fmt_suffix in (".tsv", ".txt") else ","
        with _open_text(p) as handle:
            reader = csv.DictReader(handle, delimiter=delimiter)
            for row in reader:
                row_l = {str(k).strip().lower(): str(v or "").strip() for k, v in row.items() if k is not None}
                a_name = first_present_value(row_l, "allele", "transcript", "target_id") or ""
                ab = _safe_float(
                    first_present_value(row_l, "tpm", "abundance", "est_counts", "count")
                )
                if a_name and ab is not None:
                    canon = normalize_mhc_allele_name(a_name)
                    abundances[canon] = abundances.get(canon, 0.0) + ab

    return _bundle_from_allele_abundances(
        abundances,
        assay_source="arcasHLA",
        source_path=str(p),
        tumor_purity=purity,
    )


def load_hlapers_mhc_expression(
    path: str | Path,
    *,
    tumor_purity: float | None = None,
    policy: MHCExpressionPolicy | dict[str, Any] | None = None,
) -> MHCAlleleStatusBundle:
    """Parse HLApers allele quantification TSV/CSV into an
    ``MHCAlleleStatusBundle`` (RNA axis only)."""
    pol = MHCExpressionPolicy.resolve(policy)
    purity = tumor_purity if tumor_purity is not None else pol.default_tumor_purity
    p = Path(path).expanduser().resolve()
    if not p.is_file():
        raise FileNotFoundError(f"HLApers file not found: {p}")

    delimiter = "\t" if effective_format_suffix(p) in (".tsv", ".txt") else ","
    abundances: dict[str, float] = {}
    with _open_text(p) as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        for row in reader:
            row_l = {str(k).strip().lower(): str(v or "").strip() for k, v in row.items() if k is not None}
            a_name = first_present_value(row_l, "allele", "target_id", "name") or ""
            ab = _safe_float(
                first_present_value(row_l, "tpm", "est_counts", "numreads", "count")
            )
            if a_name and ab is not None:
                canon = normalize_mhc_allele_name(a_name)
                abundances[canon] = abundances.get(canon, 0.0) + ab

    return _bundle_from_allele_abundances(
        abundances,
        assay_source="HLApers",
        source_path=str(p),
        tumor_purity=purity,
    )


def _normalize_lohhla_allele_token(token: str) -> str:
    """Convert LOHHLA ``hla_a_02_01_01_01`` or ``HLA-A*02:01`` into canonical
    ``mhcgnomes`` form."""
    text = str(token or "").strip()
    if not text:
        return ""
    m = re.match(r"^(hla|dla|sla|h2)_([a-z0-9]+)_(\d+)_(\d+)", text, re.I)
    if m:
        sp, gene, f1, f2 = m.group(1).upper(), m.group(2).upper(), m.group(3), m.group(4)
        text = f"{sp}-{gene}*{f1}:{f2}"
    return normalize_mhc_allele_name(text)


def load_lohhla_dna_loh(
    path: str | Path,
    *,
    policy: MHCExpressionPolicy | dict[str, Any] | None = None,
) -> MHCAlleleStatusBundle:
    """Parse LOHHLA ``*.HLAlossPrediction*`` TSV into an ``MHCAlleleStatusBundle``
    (strictly DNA copy-number LOH axis)."""
    pol = MHCExpressionPolicy.resolve(policy)
    p = Path(path).expanduser().resolve()
    if not p.is_file():
        raise FileNotFoundError(f"LOHHLA file not found: {p}")

    delimiter = "\t" if effective_format_suffix(p) in (".tsv", ".txt", ".xls") else ","
    records_by_allele: dict[str, MHCAlleleStatus] = {}
    with _open_text(p) as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        for row in reader:
            row_l = {str(k).strip().lower(): str(v or "").strip() for k, v in row.items() if k is not None}
            a1 = first_present_value(row_l, "hla_a_type1", "allele1", "hla_type1") or ""
            a2 = first_present_value(row_l, "hla_a_type2", "allele2", "hla_type2") or ""
            cn1 = _safe_float(
                first_present_value(
                    row_l, "hla_type1copynum_withbafbin", "hla_type1copynum_withbaf", "cn1"
                )
            )
            cn2 = _safe_float(
                first_present_value(
                    row_l, "hla_type2copynum_withbafbin", "hla_type2copynum_withbaf", "cn2"
                )
            )
            pval = _safe_float(
                first_present_value(row_l, "pval_unique", "pval_total", "pvalue")
            )
            for raw_a, cn in ((a1, cn1), (a2, cn2)):
                if not raw_a:
                    continue
                canon = _normalize_lohhla_allele_token(raw_a)
                clamped_cn = max(0.0, cn) if cn is not None else None
                is_loh = None
                if clamped_cn is not None:
                    sig = True if pval is None else (pval <= pol.lohhla_pvalue_threshold)
                    is_loh = bool(clamped_cn < 0.5 and sig)
                records_by_allele[canon] = MHCAlleleStatus(
                    allele=canon,
                    status="unknown",
                    dna_copy_number=clamped_cn,
                    dna_loh=is_loh,
                    dna_loh_pvalue=pval,
                    assay_source="LOHHLA",
                )
    return MHCAlleleStatusBundle(alleles=tuple(records_by_allele.values()), source_path=str(p))


def load_dash_dna_loh(
    path: str | Path,
    *,
    policy: MHCExpressionPolicy | dict[str, Any] | None = None,
) -> MHCAlleleStatusBundle:
    """Parse DASH allele-specific MHC deletion output TSV/CSV into an
    ``MHCAlleleStatusBundle`` (DNA axis)."""
    pol = MHCExpressionPolicy.resolve(policy)
    p = Path(path).expanduser().resolve()
    if not p.is_file():
        raise FileNotFoundError(f"DASH file not found: {p}")

    delimiter = "\t" if effective_format_suffix(p) in (".tsv", ".txt") else ","
    records: list[MHCAlleleStatus] = []
    with _open_text(p) as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        for row in reader:
            row_l = {str(k).strip().lower(): str(v or "").strip() for k, v in row.items() if k is not None}
            raw_a = first_present_value(row_l, "allele", "hla_allele") or ""
            if not raw_a:
                continue
            canon = _normalize_lohhla_allele_token(raw_a)
            pred_del = first_present_value(row_l, "predicted_deletion", "dash_deletion") or ""
            del_prob = _safe_float(
                first_present_value(row_l, "deletion_probability", "dash_probability")
            )
            cn = _safe_float(first_present_value(row_l, "copy_number", "tumor_copy_number"))
            dna_loh = None
            if pred_del.lower() in ("true", "1", "yes", "deleted", "loh"):
                dna_loh = True
            elif pred_del.lower() in ("false", "0", "no", "intact", "retained"):
                dna_loh = False
            elif del_prob is not None:
                dna_loh = del_prob >= pol.dash_deletion_threshold
            records.append(
                MHCAlleleStatus(
                    allele=canon,
                    status="unknown",
                    dna_copy_number=(max(0.0, cn) if cn is not None else None),
                    dna_loh=dna_loh,
                    assay_source="DASH",
                    notes=(f"deletion_prob={del_prob:.3f}" if del_prob is not None else ""),
                )
            )
    return MHCAlleleStatusBundle(alleles=tuple(records), source_path=str(p))


def load_lilac_mhc_status(
    path: str | Path,
    *,
    policy: MHCExpressionPolicy | dict[str, Any] | None = None,
) -> MHCAlleleStatusBundle:
    """Parse Hartwig LILAC ``*.lilac.tsv`` into an ``MHCAlleleStatusBundle``
    capturing DNA copy-number LOH (when PURPLE copy-number estimates are
    present), somatic MHC LoF/missense mutations, and fragment support.

    Handles two real-world LILAC v2+ behaviors:
    - When LILAC runs without PURPLE ``-gene_copy_number``, it writes
      ``TumorCopyNumber = 0.00`` on every row despite positive ``TumorTotal``
      read counts. Those placeholder zeroes are treated as unmeasured
      (``dna_copy_number=None``, ``dna_loh=None``) rather than false 100% LOH.
    - Homozygous loci appear as two duplicate rows in ``*.lilac.tsv``; they are
      collapsed into a single ``MHCAlleleStatus`` record annotated as
      ``homozygous`` (summing measured per-copy ``TumorCopyNumber``).
    """
    pol = MHCExpressionPolicy.resolve(policy)
    p = Path(path).expanduser().resolve()
    if not p.is_file():
        raise FileNotFoundError(f"LILAC file not found: {p}")

    delimiter = "\t" if effective_format_suffix(p) in (".tsv", ".txt") else ","
    raw_rows: list[dict[str, str]] = []
    with _open_text(p) as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        for row in reader:
            row_l = {str(k).strip().lower(): str(v or "").strip() for k, v in row.items() if k is not None}
            if row_l.get("allele"):
                raw_rows.append(row_l)

    if not raw_rows:
        return MHCAlleleStatusBundle(source_path=str(p))

    # Detect unmeasured TumorCopyNumber=0.00 placeholder emitted by LILAC
    # when run without PURPLE -gene_copy_number despite abundant TumorTotal reads.
    tumor_totals = [
        t for r in raw_rows
        if (t := _safe_float(r.get("tumortotal") or r.get("tumor_total"))) is not None
    ]
    cn_values = [
        c for r in raw_rows
        if (c := _safe_float(r.get("tumorcopynumber") or r.get("tumor_copy_number"))) is not None
    ]
    cn_unmeasured = (
        bool(tumor_totals)
        and any(t > 0.0 for t in tumor_totals)
        and bool(cn_values)
        and all(c == 0.0 for c in cn_values)
    )

    grouped_rows: dict[str, list[dict[str, str]]] = {}
    for row_l in raw_rows:
        canon = normalize_mhc_allele_name(row_l["allele"])
        grouped_rows.setdefault(canon, []).append(row_l)

    records: list[MHCAlleleStatus] = []
    for canon, allele_rows in grouped_rows.items():
        measured_cns: list[float] = []
        somatic_vars: list[dict[str, Any]] = []
        seen_somatic: set[tuple[str, float]] = set()
        for row_l in allele_rows:
            if not cn_unmeasured:
                cn = _safe_float(row_l.get("tumorcopynumber") or row_l.get("tumor_copy_number"))
                if cn is not None:
                    measured_cns.append(max(0.0, cn))
            for col_name, consequence, is_lof in (
                ("somaticnonsenseorframeshift", "truncating_lof", True),
                ("somaticsplice", "splice_donor", True),
                ("somaticmissense", "missense", False),
                ("somaticinframeindel", "inframe_indel", False),
            ):
                count = _safe_float(row_l.get(col_name)) or 0.0
                if count > 0.0:
                    key = (consequence, float(count))
                    if key not in seen_somatic:
                        seen_somatic.add(key)
                        somatic_vars.append(
                            {
                                "consequence": consequence,
                                "is_lof": is_lof,
                                "source": "LILAC",
                                "count": count,
                            }
                        )

        dna_copy_number: float | None = None
        dna_loh: bool | None = None
        if measured_cns:
            dna_copy_number = round(sum(measured_cns), 6)
            dna_loh = dna_copy_number <= pol.lilac_min_copy_number

        note_parts: list[str] = []
        if len(allele_rows) >= 2:
            note_parts.append("homozygous")
        if cn_unmeasured:
            note_parts.append("cn_unmeasured_without_purple")
        first = allele_rows[0]
        ref_u = _safe_float(first.get("refunique") or first.get("ref_unique"))
        ref_t = _safe_float(first.get("reftotal") or first.get("ref_total"))
        tum_u = _safe_float(first.get("tumorunique") or first.get("tumor_unique"))
        tum_t = _safe_float(first.get("tumortotal") or first.get("tumor_total"))
        if ref_t is not None:
            note_parts.append(
                f"ref_frags={int(round(ref_u))}/{int(round(ref_t))}"
                if ref_u is not None
                else f"ref_frags={int(round(ref_t))}"
            )
        if tum_t is not None:
            note_parts.append(
                f"tumor_frags={int(round(tum_u))}/{int(round(tum_t))}"
                if tum_u is not None
                else f"tumor_frags={int(round(tum_t))}"
            )

        records.append(
            MHCAlleleStatus(
                allele=canon,
                status="unknown",
                dna_copy_number=dna_copy_number,
                dna_loh=dna_loh,
                dna_somatic_variants=tuple(somatic_vars),
                assay_source="LILAC",
                notes="; ".join(note_parts),
            )
        )
    return MHCAlleleStatusBundle(alleles=tuple(records), source_path=str(p))


def load_polysolver_mutations(path: str | Path) -> MHCAlleleStatusBundle:
    """Parse POLYSOLVER somatic MHC mutation output TSV/CSV into an
    ``MHCAlleleStatusBundle`` (DNA somatic variant axis)."""
    p = Path(path).expanduser().resolve()
    if not p.is_file():
        raise FileNotFoundError(f"POLYSOLVER file not found: {p}")

    delimiter = "\t" if effective_format_suffix(p) in (".tsv", ".txt") else ","
    vars_by_allele: dict[str, list[dict[str, Any]]] = {}
    with _open_text(p) as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        for row in reader:
            row_l = {str(k).strip().lower(): str(v or "").strip() for k, v in row.items() if k is not None}
            raw_a = row_l.get("allele") or row_l.get("hla_allele") or row_l.get("chr") or ""
            if not raw_a:
                continue
            canon = _normalize_lohhla_allele_token(raw_a)
            consequence = (
                row_l.get("consequence")
                or row_l.get("effect")
                or row_l.get("variant_classification")
                or row_l.get("type")
                or "missense"
            )
            hgvs_p = row_l.get("hgvs_p") or row_l.get("protein_change") or row_l.get("mutation") or ""
            vars_by_allele.setdefault(canon, []).append({
                "consequence": consequence,
                "hgvs_p": hgvs_p,
                "source": "POLYSOLVER",
            })
    records = tuple(
        MHCAlleleStatus(
            allele=canon,
            status="unknown",
            dna_somatic_variants=tuple(vlist),
            assay_source="POLYSOLVER",
        )
        for canon, vlist in sorted(vars_by_allele.items())
    )
    return MHCAlleleStatusBundle(alleles=records, source_path=str(p))


def extract_lens_mhc_allele_status(
    rows: Iterable[Mapping[Any, Any]],
    *,
    source_path: str = "",
    policy: MHCExpressionPolicy | dict[str, Any] | None = None,
) -> MHCAlleleStatusBundle | None:
    """Extract inline HLA LOH, HLA RNA expression, and APM gene status from LENS rows.

    Recognizes LENS report columns (case-insensitive):
    - Per-allele HLA LOH / RNA support: ``lohhla_allele_loss_pval`` (or
      ``lohhla_pval`` / ``hla_loh_pval``),
      ``hla_allele_proportion_hla_rna_tumor_reads``,
      ``hla_allele_proportion_rna_tumor_reads``,
      ``hla_allele_raw_read_aligned_count``, ``hla_allele_support``.
    - Patient-level APM integrity: ``b2m_mutations`` / ``b2m_tpm``,
      ``tap1_mutations`` / ``tap1_tpm``, ``tap2_mutations`` / ``tap2_tpm``
      (plus ``nlrc5_*``, ``jak1_*``, ``jak2_*`` when present).

    Parameters
    ----------
    rows : Iterable[dict[str, Any]]
        Normalized or raw LENS report row mappings.
    source_path : str, optional
        Source report path recorded on the returned bundle.
    policy : MHCExpressionPolicy or dict, optional
        Controls ``lohhla_pvalue_threshold`` (default ``0.01``).

    Returns
    -------
    MHCAlleleStatusBundle or None
        Structured cross-species MHC allele status bundle, or ``None`` if no
        LENS LOH/HLA-expression/APM columns carry stated values.
    """
    pol = MHCExpressionPolicy.resolve(policy)

    allele_pvals: dict[str, list[float]] = {}
    allele_hla_prop: dict[str, list[float]] = {}
    allele_notes: dict[str, list[str]] = {}
    observed_alleles_with_evidence: set[str] = set()

    apm_gene_specs = (
        ("B2M", "b2m_status", "b2m_mutations", "b2m_tpm"),
        ("TAP1", "tap1_status", "tap1_mutations", "tap1_tpm"),
        ("TAP2", "tap2_status", "tap2_mutations", "tap2_tpm"),
        ("NLRC5", "nlrc5_status", "nlrc5_mutations", "nlrc5_tpm"),
        ("JAK1", "jak1_status", "jak1_mutations", "jak1_tpm"),
        ("JAK2", "jak2_status", "jak2_mutations", "jak2_tpm"),
    )
    apm_mut_values: dict[str, list[Any]] = {g[0]: [] for g in apm_gene_specs}
    apm_tpm_values: dict[str, list[float]] = {g[0]: [] for g in apm_gene_specs}

    def _clean_cell(val: Any) -> Any:
        if val is None:
            return None
        if isinstance(val, float) and math.isnan(val):
            return None
        if isinstance(val, str):
            stripped = val.strip()
            if not stripped or stripped.lower() in ("na", "n/a", "nan", "none", "null", "."):
                return None
            return stripped
        return val

    for row in rows:
        if not isinstance(row, Mapping):
            continue
        row_l = {str(k).strip().lower(): v for k, v in row.items() if k is not None}

        # 1. Per-allele HLA LOH & expression
        raw_allele = _clean_cell(
            row_l.get("allele") or row_l.get("hla_allele") or row_l.get("mhc_allele")
        )
        if raw_allele is not None:
            pval = _safe_float(
                row_l.get("lohhla_allele_loss_pval")
                if row_l.get("lohhla_allele_loss_pval") is not None
                else (
                    row_l.get("lohhla_pval")
                    if row_l.get("lohhla_pval") is not None
                    else row_l.get("hla_loh_pval")
                )
            )
            prop_hla = _safe_float(row_l.get("hla_allele_proportion_hla_rna_tumor_reads"))
            prop_rna = _safe_float(row_l.get("hla_allele_proportion_rna_tumor_reads"))
            raw_count = _safe_float(row_l.get("hla_allele_raw_read_aligned_count"))
            support = _clean_cell(row_l.get("hla_allele_support"))

            if any(x is not None for x in (pval, prop_hla, prop_rna, raw_count, support)):
                canon = normalize_mhc_allele_name(str(raw_allele))
                observed_alleles_with_evidence.add(canon)
                if pval is not None and 0.0 <= pval <= 1.0:
                    allele_pvals.setdefault(canon, []).append(pval)
                if prop_hla is not None and 0.0 <= prop_hla <= 1.0:
                    allele_hla_prop.setdefault(canon, []).append(prop_hla)
                notes_list = allele_notes.setdefault(canon, [])
                if prop_rna is not None:
                    note = f"hla_rna_tumor_prop={prop_rna:.6g}"
                    if note not in notes_list:
                        notes_list.append(note)
                if raw_count is not None:
                    note = f"hla_raw_reads={int(round(raw_count))}"
                    if note not in notes_list:
                        notes_list.append(note)
                if support is not None:
                    note = f"hla_support={support}"
                    if note not in notes_list:
                        notes_list.append(note)

        # 2. Patient-level APM integrity columns
        for gene_name, status_col, mut_col, tpm_col in apm_gene_specs:
            mut_val = _clean_cell(row_l.get(mut_col))
            if mut_val is None:
                mut_val = _clean_cell(row_l.get(status_col))
            if mut_val is not None:
                apm_mut_values[gene_name].append(mut_val)
            tpm_val = _safe_float(row_l.get(tpm_col))
            if tpm_val is not None and tpm_val >= 0.0:
                apm_tpm_values[gene_name].append(tpm_val)

    allele_records: list[MHCAlleleStatus] = []
    for canon in sorted(observed_alleles_with_evidence):
        pvals = allele_pvals.get(canon, [])
        props = allele_hla_prop.get(canon, [])
        notes = "; ".join(allele_notes.get(canon, []))
        best_pval = min(pvals) if pvals else None
        mean_prop = (sum(props) / len(props)) if props else None
        if best_pval is not None:
            is_lost = best_pval <= pol.lohhla_pvalue_threshold
            dna_loh: bool | None = is_lost
            # Leave status='unknown' when DNA LOH is not significant so RNA
            # silencing or DNA LoF variants still resolve normally (#1249).
            status = "lost" if is_lost else "unknown"
        else:
            dna_loh = None
            status = "unknown"
        allele_records.append(
            MHCAlleleStatus(
                allele=canon,
                status=status,
                dna_loh=dna_loh,
                dna_loh_pvalue=best_pval,
                bulk_rna_allele_ratio=mean_prop,
                assay_source="LENS_inline",
                notes=notes,
            )
        )

    from .apm_variants import classify_variant_effect_impact

    apm_genes: list[APMGeneStatus] = []
    legacy_fields: dict[str, str] = {}
    for gene_name, legacy_attr, mut_col, tpm_col in apm_gene_specs:
        muts = apm_mut_values[gene_name]
        tpms = apm_tpm_values[gene_name]
        if not muts and not tpms:
            continue
        dna_status = "unknown"
        dna_variants: list[dict[str, Any]] = []
        note_parts: list[str] = []
        if muts:
            has_disrupted = False
            has_missense = False
            has_intact = False
            has_unknown = False
            mut_descriptions: list[str] = []
            missense_descriptions: list[str] = []
            for mval in muts:
                if isinstance(mval, bool):
                    if mval:
                        has_disrupted = True
                        mut_descriptions.append("true")
                    else:
                        has_intact = True
                    continue
                num = _safe_float(mval)
                if num is not None:
                    if num > 0:
                        has_disrupted = True
                        fnum = float(num)
                        mut_descriptions.append(str(int(fnum) if fnum.is_integer() else fnum))
                    else:
                        has_intact = True
                    continue
                text = str(mval).strip()
                classified = classify_apm_status(text)
                if classified == "disrupted":
                    has_disrupted = True
                    mut_descriptions.append(text)
                elif classified == "intact":
                    has_intact = True
                else:
                    impact_class, _, _ = classify_variant_effect_impact({"consequence": text})
                    if impact_class == "truncating_lof":
                        has_disrupted = True
                        mut_descriptions.append(text)
                    elif impact_class == "missense_or_inframe":
                        has_missense = True
                        missense_descriptions.append(text)
                    else:
                        has_unknown = True
            if has_disrupted:
                dna_status = "mutated"
                unique_desc = list(dict.fromkeys(mut_descriptions))
                dna_variants.append({
                    "consequence": "mutated",
                    "description": ", ".join(unique_desc),
                    "source": f"LENS:{mut_col}",
                })
                note_parts.append(f"{mut_col}={','.join(unique_desc)}")
                legacy_fields[legacy_attr] = f"mutated ({', '.join(unique_desc)})"
            elif has_missense:
                dna_status = "missense_or_inframe"
                unique_desc = list(dict.fromkeys(missense_descriptions))
                dna_variants.append({
                    "consequence": "missense_or_inframe",
                    "description": ", ".join(unique_desc),
                    "source": f"LENS:{mut_col}",
                })
                note_parts.append(f"{mut_col}={','.join(unique_desc)}")
                legacy_fields[legacy_attr] = f"missense ({', '.join(unique_desc)})"
            elif has_intact and not has_unknown:
                dna_status = "intact"
                legacy_fields[legacy_attr] = "intact"
            else:
                dna_status = "unknown"

        rna_status = "unknown"
        rna_tpm: float | None = None
        if tpms:
            rna_tpm = sum(tpms) / len(tpms)
            rna_status = "expressed" if rna_tpm > 0.0 else "undetected"
            note_parts.append(f"{tpm_col}={rna_tpm:.4g}")
            if legacy_attr not in legacy_fields:
                legacy_fields[legacy_attr] = f"{rna_status} ({rna_tpm:.4g} TPM)"

        apm_genes.append(
            APMGeneStatus(
                gene=gene_name,
                dna_status=dna_status,
                rna_status=rna_status,
                dna_variants=tuple(dna_variants),
                rna_ntpm=rna_tpm,
                assay_source="LENS_inline",
                notes="; ".join(note_parts),
            )
        )

    apm_obj = APMStatus(genes=tuple(apm_genes), **legacy_fields) if apm_genes else None
    if not allele_records and apm_obj is None:
        return None
    return MHCAlleleStatusBundle(
        alleles=tuple(allele_records),
        apm=apm_obj,
        source_path=str(source_path or "lens_inline"),
    )


def load_mhc_status_from_tool(
    path: str | Path,
    tool: str,
    *,
    tumor_purity: float | None = None,
    policy: MHCExpressionPolicy | dict[str, Any] | None = None,
) -> MHCAlleleStatusBundle:
    """Unified dispatcher for companion DNA LOH / somatic MHC & bulk RNA ASE tools."""
    key = str(tool or "").strip().lower().replace("-", "_")
    if key == "t1k":
        return load_t1k_mhc_expression(path, tumor_purity=tumor_purity, policy=policy)
    if key in ("arcashla", "arcas_hla"):
        return load_arcashla_mhc_expression(path, tumor_purity=tumor_purity, policy=policy)
    if key == "hlapers":
        return load_hlapers_mhc_expression(path, tumor_purity=tumor_purity, policy=policy)
    if key == "lohhla":
        return load_lohhla_dna_loh(path, policy=policy)
    if key == "dash":
        return load_dash_dna_loh(path, policy=policy)
    if key == "lilac":
        return load_lilac_mhc_status(path, policy=policy)
    if key == "polysolver":
        return load_polysolver_mutations(path)
    raise ValueError(
        f"Unknown MHC status companion tool {tool!r}; expected one of: "
        "t1k, arcashla, hlapers, lohhla, dash, lilac, polysolver."
    )


# ---------------------------------------------------------------------------
# 2. Direct computational cross-species bulk RNA-seq MHC ASE estimator
#    (discriminating k-mer quantification on personalized patient MHC FASTA)
# ---------------------------------------------------------------------------


def _read_fasta_sequences(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    current = None
    with _open_text(path) as handle:
        for line in handle:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                header = s[1:].strip().split()[0]
                current = normalize_mhc_allele_name(header)
                seqs[current] = []
            elif current is not None:
                seqs[current].append(s.upper().replace("U", "T"))
    return {k: "".join(v) for k, v in seqs.items() if v}


def _iter_read_sequences(path: Path) -> Iterable[str]:
    """Stream nucleotide read sequences from FASTQ/FASTQ.gz or FASTA/FASTA.gz."""
    with _open_text(path) as handle:
        first = ""
        for ln in handle:
            if ln.strip():
                first = ln.strip()
                break
        if not first:
            return
        if first.startswith("@"):
            # FASTQ format: 4 lines per read
            seq_line = next(handle, "").strip()
            if seq_line:
                yield seq_line.upper().replace("U", "T")
            next(handle, None)
            next(handle, None)
            while True:
                hdr = next(handle, None)
                if hdr is None:
                    break
                seq_line = next(handle, "").strip()
                next(handle, None)
                next(handle, None)
                if seq_line:
                    yield seq_line.upper().replace("U", "T")
        elif first.startswith(">"):
            buf: list[str] = []
            for ln in handle:
                s = ln.strip()
                if not s:
                    continue
                if s.startswith(">"):
                    if buf:
                        yield "".join(buf)
                        buf = []
                else:
                    buf.append(s.upper().replace("U", "T"))
            if buf:
                yield "".join(buf)
        else:
            # Plain one-sequence-per-line fallback
            yield first.upper().replace("U", "T")
            for ln in handle:
                s = ln.strip()
                if s:
                    yield s.upper().replace("U", "T")


def estimate_bulk_mhc_ase_from_reads(
    allele_fasta_path: str | Path,
    reads_paths: str | Path | Iterable[str | Path],
    *,
    tumor_purity: float | None = None,
    policy: MHCExpressionPolicy | dict[str, Any] | None = None,
) -> MHCAlleleStatusBundle:
    """Directly estimate cross-species bulk RNA-seq allele-specific MHC
    expression by counting unambiguous allele-discriminating k-mers across
    patient MHC allele reference sequences (IPD-IMGT/HLA or IPD-MHC FASTA).

    Works identically for human HLA, canine DLA, murine H-2, swine SLA, etc.
    Always preserves tumor-purity confounding guards (never claims tumor
    silencing on low-purity bulk RNA without caveats).
    """
    pol = MHCExpressionPolicy.resolve(policy)
    purity = tumor_purity if tumor_purity is not None else pol.default_tumor_purity
    fasta_p = Path(allele_fasta_path).expanduser().resolve()
    if not fasta_p.is_file():
        raise FileNotFoundError(f"Patient MHC allele FASTA not found: {fasta_p}")

    allele_seqs = _read_fasta_sequences(fasta_p)
    if not allele_seqs:
        raise ValueError(f"No allele sequences found in {fasta_p}")

    k = pol.kmer_size
    # Build canonical k-mer -> set of alleles containing that k-mer (fwd or rc)
    kmer_to_alleles: dict[str, set[str]] = {}
    for allele, seq in allele_seqs.items():
        if len(seq) < k:
            continue
        for i in range(len(seq) - k + 1):
            km = seq[i:i + k]
            if "N" in km:
                continue
            rc = _revcomp(km)
            canon_km = km if km <= rc else rc
            kmer_to_alleles.setdefault(canon_km, set()).add(allele)

    # Retain only allele-discriminating k-mers (unique to a single patient allele)
    unique_kmer_owner: dict[str, str] = {}
    disc_kmer_counts: dict[str, int] = {a: 0 for a in allele_seqs}
    for km, owners in kmer_to_alleles.items():
        if len(owners) == 1:
            owner = next(iter(owners))
            unique_kmer_owner[km] = owner
            disc_kmer_counts[owner] += 1

    if isinstance(reads_paths, (str, Path)):
        read_files = [Path(reads_paths).expanduser().resolve()]
    else:
        read_files = [Path(rp).expanduser().resolve() for rp in reads_paths]
    for rf in read_files:
        if not rf.is_file():
            raise FileNotFoundError(f"Bulk RNA reads file not found: {rf}")

    allele_read_counts: dict[str, int] = {a: 0 for a in allele_seqs}
    total_reads = 0
    for rf in read_files:
        for seq in _iter_read_sequences(rf):
            total_reads += 1
            if len(seq) < k:
                continue
            matched_owners: set[str] = set()
            for i in range(len(seq) - k + 1):
                km = seq[i:i + k]
                rc = _revcomp(km)
                canon_km = km if km <= rc else rc
                owner = unique_kmer_owner.get(canon_km)
                if owner is not None:
                    matched_owners.add(owner)
                    if len(matched_owners) > 1:
                        break
            if len(matched_owners) == 1:
                only = next(iter(matched_owners))
                allele_read_counts[only] += 1

    # Group by MHC gene locus and compute normalized within-locus ASE ratios
    by_locus: dict[str, list[str]] = {}
    for allele in allele_seqs:
        by_locus.setdefault(_allele_locus_key(allele), []).append(allele)

    records: list[MHCAlleleStatus] = []
    for locus, alleles_in_locus in sorted(by_locus.items()):
        locus_reads = sum(allele_read_counts[a] for a in alleles_in_locus)
        norm_expr = {
            a: (
                allele_read_counts[a] / max(1, disc_kmer_counts[a])
                if disc_kmer_counts[a] >= pol.min_discriminating_kmers
                else 0.0
            )
            for a in alleles_in_locus
        }
        locus_norm_total = sum(norm_expr.values())

        for a in alleles_in_locus:
            n_disc = disc_kmer_counts[a]
            n_reads = allele_read_counts[a]
            # RPM-like proxy scaled by discriminating k-mer length in kb
            tpm_proxy = (
                round((n_reads / max(1, total_reads)) * 1e6 / max(0.05, n_disc / 1000.0), 3)
                if total_reads > 0 and n_disc >= pol.min_discriminating_kmers
                else 0.0
            )
            if n_disc < pol.min_discriminating_kmers:
                records.append(
                    MHCAlleleStatus(
                        allele=a,
                        status="unresolvable",
                        bulk_rna_tpm=None,
                        bulk_rna_allele_ratio=None,
                        tumor_purity=purity,
                        assay_source="vaxrank_kmer_bulk_ase",
                        notes=(
                            f"locus={locus}; insufficient_discriminating_kmers "
                            f"({n_disc} < {pol.min_discriminating_kmers})"
                        ),
                    )
                )
            elif locus_reads < pol.min_locus_supporting_reads:
                records.append(
                    MHCAlleleStatus(
                        allele=a,
                        status="unresolvable",
                        bulk_rna_tpm=tpm_proxy,
                        bulk_rna_allele_ratio=None,
                        tumor_purity=purity,
                        assay_source="vaxrank_kmer_bulk_ase",
                        notes=(
                            f"locus={locus}; insufficient_locus_reads "
                            f"({locus_reads} < {pol.min_locus_supporting_reads}); "
                            f"reads={n_reads}, disc_kmers={n_disc}"
                        ),
                    )
                )
            else:
                ratio = norm_expr[a] / locus_norm_total if locus_norm_total > 0 else 0.0
                records.append(
                    MHCAlleleStatus(
                        allele=a,
                        status="unknown",
                        bulk_rna_tpm=tpm_proxy,
                        bulk_rna_allele_ratio=round(ratio, 6),
                        tumor_purity=purity,
                        assay_source="vaxrank_kmer_bulk_ase",
                        notes=f"locus={locus}; reads={n_reads}; disc_kmers={n_disc}",
                    )
                )

    return MHCAlleleStatusBundle(
        alleles=tuple(records),
        source_path=f"kmer_ase:{fasta_p.name}",
    )


# ---------------------------------------------------------------------------
# 3. Isovar-assisted local RNA assembly around polymorphic MHC exon variants
# ---------------------------------------------------------------------------


def estimate_bulk_mhc_ase_from_isovar(
    allele_variant_map: dict[str, dict[str, str]],
    isovar_results: Iterable[Any],
    *,
    tumor_purity: float | None = None,
    policy: MHCExpressionPolicy | dict[str, Any] | None = None,
) -> MHCAlleleStatusBundle:
    """Aggregate ``isovar`` local RNA assembly read counts across polymorphic
    MHC exon variants distinguishing a patient's heterozygous MHC alleles.

    Parameters
    ----------
    allele_variant_map : dict[str, dict[str, str]]
        Maps ``variant.short_description`` -> ``{"ref_allele": ..., "alt_allele": ...}``
        identifying which patient MHC allele carries the reference vs alternate
        nucleotide at each polymorphic MHC exon site (cross-species).
    isovar_results : iterable of IsovarResult
        Results from ``isovar.run_isovar(...)`` on the tumor RNA BAM.
    """
    pol = MHCExpressionPolicy.resolve(policy)
    purity = tumor_purity if tumor_purity is not None else pol.default_tumor_purity

    allele_reads: dict[str, int] = {}
    marker_counts: dict[str, int] = {}
    for res in isovar_results or ():
        v = getattr(res, "variant", None)
        desc = str(getattr(v, "short_description", None) or v or "")
        mapping = allele_variant_map.get(desc)
        if not mapping:
            continue
        ref_a = normalize_mhc_allele_name(mapping["ref_allele"])
        alt_a = normalize_mhc_allele_name(mapping["alt_allele"])
        n_ref = getattr(res, "num_ref_supporting_reads", None)
        if n_ref is None:
            n_ref = getattr(res, "n_ref_reads", 0)
        n_alt = getattr(res, "num_alt_supporting_reads", None)
        if n_alt is None:
            n_alt = getattr(res, "n_alt_reads", 0)
        allele_reads[ref_a] = allele_reads.get(ref_a, 0) + int(n_ref or 0)
        allele_reads[alt_a] = allele_reads.get(alt_a, 0) + int(n_alt or 0)
        marker_counts[ref_a] = marker_counts.get(ref_a, 0) + 1
        marker_counts[alt_a] = marker_counts.get(alt_a, 0) + 1

    by_locus: dict[str, list[str]] = {}
    for a in allele_reads:
        by_locus.setdefault(_allele_locus_key(a), []).append(a)

    records: list[MHCAlleleStatus] = []
    for locus, alleles_in_locus in sorted(by_locus.items()):
        locus_total = sum(allele_reads[a] for a in alleles_in_locus)
        for a in alleles_in_locus:
            cnt = allele_reads[a]
            if locus_total < pol.min_locus_supporting_reads:
                records.append(
                    MHCAlleleStatus(
                        allele=a,
                        status="unresolvable",
                        tumor_purity=purity,
                        assay_source="isovar_mhc_local_assembly",
                        notes=(
                            f"locus={locus}; insufficient_locus_reads "
                            f"({locus_total} < {pol.min_locus_supporting_reads}); "
                            f"reads={cnt}; markers={marker_counts.get(a, 0)}"
                        ),
                    )
                )
            else:
                records.append(
                    MHCAlleleStatus(
                        allele=a,
                        status="unknown",
                        bulk_rna_allele_ratio=round(cnt / locus_total, 6),
                        tumor_purity=purity,
                        assay_source="isovar_mhc_local_assembly",
                        notes=f"locus={locus}; reads={cnt}; markers={marker_counts.get(a, 0)}",
                    )
                )
    return MHCAlleleStatusBundle(
        alleles=tuple(records),
        source_path="isovar:mhc_local_assembly",
    )


def run_isovar_mhc_ase(
    allele_variant_map: dict[str, dict[str, str]],
    variants: Any,
    alignment_file: Any,
    *,
    tumor_purity: float | None = None,
    policy: MHCExpressionPolicy | dict[str, Any] | None = None,
    **isovar_kwargs,
) -> MHCAlleleStatusBundle:
    """Invoke ``isovar.run_isovar`` on polymorphic MHC exon variants and a
    tumor RNA BAM, then quantify allele-specific MHC expression."""
    from isovar import run_isovar

    results = run_isovar(
        variants=variants,
        alignment_file=alignment_file,
        **isovar_kwargs,
    )
    return estimate_bulk_mhc_ase_from_isovar(
        allele_variant_map,
        results,
        tumor_purity=tumor_purity,
        policy=policy,
    )
