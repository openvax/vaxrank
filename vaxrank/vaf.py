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

"""DNA VAF extraction from VCF FORMAT/sample data.

varcode's ``load_vcf`` keeps per-variant INFO and per-sample FORMAT fields
on ``VariantCollection.source_to_metadata_dict``. This module reads that
metadata and returns a ``{Variant: float}`` mapping of DNA VAF values.
"""

from dataclasses import dataclass
import logging
import math

logger = logging.getLogger(__name__)

_DNA_DEPTH_STATUS_PRIORITY = {
    "measured": 4,
    "missing_alt_reads": 3,
    "missing_depth": 2,
    "ambiguous_sample": 1,
    "unmatched_sample": 0,
}


@dataclass(frozen=True)
class DNAAlleleDepth:
    """Matched tumor DNA allele-depth measurement extracted from VCF FORMAT fields."""

    alt_reads: int | None = None
    ref_reads: int | None = None
    total_depth: int | None = None
    vaf: float | None = None
    sample_id: str = ""
    source_path: str = ""
    depth_source: str = ""
    status: str = "measured"  # measured | missing_depth | missing_alt_reads | ambiguous_sample | unmatched_sample
    available_samples: tuple[str, ...] = ()

    def to_dict(self):
        return {
            "alt_reads": self.alt_reads,
            "ref_reads": self.ref_reads,
            "total_depth": self.total_depth,
            "vaf": self.vaf,
            "sample_id": self.sample_id or None,
            "source_path": self.source_path or None,
            "depth_source": self.depth_source or None,
            "status": self.status,
            "available_samples": list(self.available_samples),
        }


def _parse_int_field(value, index=None):
    """Parse an integer FORMAT value (scalar or per-allele sequence)."""
    if value is None or isinstance(value, bool):
        return None
    if isinstance(value, (list, tuple)):
        if index is None:
            if len(value) != 1:
                return None
            value = value[0]
        else:
            if index < 0 or index >= len(value):
                return None
            value = value[index]
    if value is None:
        return None
    try:
        ival = int(value)
    except (TypeError, ValueError):
        return None
    return ival if ival >= 0 else None


def _depths_from_sample(sample, alt_allele_index):
    """Extract ``(alt_reads, ref_reads, total_depth, vaf, depth_source)`` from a VCF sample dict."""
    dp = _parse_int_field(sample.get("DP"))
    ad = sample.get("AD")
    if isinstance(ad, (list, tuple)) and not any(x is None for x in ad):
        try:
            depths = [int(x) for x in ad]
        except (TypeError, ValueError):
            depths = None
        if depths and all(d >= 0 for d in depths):
            alt_idx = alt_allele_index + 1
            if alt_idx < len(depths):
                ref_reads = depths[0]
                alt_reads = depths[alt_idx]
                ad_sum = sum(depths)
                total_depth = max(ad_sum, dp) if dp is not None else ad_sum
                vaf = (alt_reads / total_depth) if total_depth > 0 else None
                return alt_reads, ref_reads, total_depth, vaf, "FORMAT:AD"

    ao = _parse_int_field(sample.get("AO"), index=alt_allele_index)
    ro = _parse_int_field(sample.get("RO"))
    if ao is not None:
        if ro is not None:
            total_depth = max(ao + ro, dp) if dp is not None else (ao + ro)
            vaf = (ao / total_depth) if total_depth > 0 else None
            return ao, ro, total_depth, vaf, "FORMAT:AO/RO"
        if dp is not None:
            ref_reads = max(0, dp - ao) if dp >= ao else None
            total_depth = max(dp, ao)
            vaf = (ao / total_depth) if total_depth > 0 else None
            return ao, ref_reads, total_depth, vaf, "FORMAT:AO/DP"
        return ao, None, None, None, "FORMAT:AO"

    # SV callers (Severus, Sniffles2, Delly, Savana) emit FORMAT/DV (variant
    # supporting reads) and FORMAT/DR (reference supporting reads), often
    # paired with FORMAT/VAF (#1391).
    dv = _parse_int_field(sample.get("DV"), index=alt_allele_index)
    dr = _parse_int_field(sample.get("DR"))
    sample_vaf = _parse_af(sample.get("AF"), alt_allele_index)
    vaf_source = "FORMAT:AF_only"
    if sample_vaf is None:
        sample_vaf = _parse_af(sample.get("VAF"), alt_allele_index)
        if sample_vaf is not None:
            vaf_source = "FORMAT:VAF_only"
    if dv is not None:
        if dr is not None:
            total_depth = max(dv + dr, dp) if dp is not None else (dv + dr)
            vaf = sample_vaf if sample_vaf is not None else (
                (dv / total_depth) if total_depth > 0 else None
            )
            return dv, dr, total_depth, vaf, "FORMAT:DV/DR"
        if dp is not None:
            ref_reads = max(0, dp - dv) if dp >= dv else None
            total_depth = max(dp, dv)
            vaf = sample_vaf if sample_vaf is not None else (
                (dv / total_depth) if total_depth > 0 else None
            )
            return dv, ref_reads, total_depth, vaf, "FORMAT:DV/DP"
        return dv, None, None, sample_vaf, "FORMAT:DV"

    if dp is not None:
        return None, None, dp, sample_vaf, "FORMAT:DP_only"
    if sample_vaf is not None:
        return None, None, None, sample_vaf, vaf_source
    return None, None, None, None, ""


def _parse_af(value, alt_allele_index=0):
    """Parse a FORMAT 'AF' value, which may be a float, list, or string.

    For multiallelic records, AF is conventionally one value per ALT
    allele; ``alt_allele_index`` (0-based into the alt-only list) selects
    the right entry. Scalar values are returned as-is regardless of
    ``alt_allele_index``. Rejects booleans, non-finite values, and values
    outside ``[0.0, 1.0]`` so callers fall back to ``AD`` cleanly.
    """
    if value is None or isinstance(value, bool):
        return None
    if isinstance(value, (list, tuple)):
        if alt_allele_index < 0 or alt_allele_index >= len(value):
            return None
        value = value[alt_allele_index]
        if value is None or isinstance(value, bool):
            return None
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(parsed) or parsed < 0.0 or parsed > 1.0:
        return None
    return parsed


def _vaf_from_ad(value, alt_allele_index):
    """
    Compute VAF from a FORMAT 'AD' (allelic depth) array.

    AD is conventionally [ref_depth, alt1_depth, alt2_depth, ...].
    ``alt_allele_index`` is the 0-based index into the alt-only list (so
    AD index = alt_allele_index + 1). VAF is reported as
    ``alt_K / sum(AD)`` (matches GATK's convention for FORMAT/AF —
    fraction of total reads supporting this specific alt).

    Returns None if AD is absent, contains a None/boolean/negative entry
    (filtering those out would shift indices and silently change the meaning
    of ``alt_allele_index``), or sums to zero.
    """
    if not isinstance(value, (list, tuple)) or alt_allele_index < 0:
        return None
    if any(x is None or isinstance(x, bool) for x in value):
        return None
    try:
        depths = [int(x) for x in value]
    except (TypeError, ValueError):
        return None
    if not depths or any(d < 0 for d in depths) or sum(depths) == 0:
        return None
    alt_idx = alt_allele_index + 1
    if alt_idx >= len(depths):
        return None
    return depths[alt_idx] / sum(depths)


# Sentinel returned when a tumor_sample_name was supplied but doesn't appear in
# the VCF's FORMAT samples — distinct from "no usable sample" so the caller can
# warn about typos rather than silently dropping every variant.
_SAMPLE_NAME_NOT_FOUND = object()


def _pick_tumor_sample(sample_info, tumor_sample_name):
    """Pick the sample dict to read AF/AD from.

    Returns ``None`` when no usable sample is found (no FORMAT data, or
    a multi-sample VCF without ``--tumor-sample-name``). Returns
    ``_SAMPLE_NAME_NOT_FOUND`` when a name was supplied but doesn't
    appear in the FORMAT dict.
    """
    if not sample_info:
        return None
    if tumor_sample_name:
        if tumor_sample_name not in sample_info:
            return _SAMPLE_NAME_NOT_FOUND
        return sample_info[tumor_sample_name]
    if len(sample_info) == 1:
        return next(iter(sample_info.values()))
    return None


def _vaf_from_dv_dr(sample, alt_allele_index):
    """Compute VAF from SV caller FORMAT ``DV`` (alt) and ``DR`` (ref) counts (#1391)."""
    dv = _parse_int_field(sample.get("DV"), index=alt_allele_index)
    dr = _parse_int_field(sample.get("DR"))
    if dv is None or dr is None or (dv + dr) == 0:
        return None
    return dv / (dv + dr)


def _vaf_from_info(info_dict, alt_allele_index):
    """Fall back to VCF INFO ``AF`` or ``VAF`` when sample FORMAT fields lack VAF (#1391)."""
    if not isinstance(info_dict, dict) or not info_dict:
        return None
    vaf = _parse_af(info_dict.get("AF"), alt_allele_index)
    if vaf is None:
        vaf = _parse_af(info_dict.get("VAF"), alt_allele_index)
    return vaf


def extract_dna_vaf_by_variant(variant_collection, tumor_sample_name=None):
    """
    Build a ``{Variant: dna_vaf}`` mapping by reading per-sample FORMAT
    data attached to ``variant_collection.source_to_metadata_dict``.

    Prefers FORMAT ``AF`` / ``VAF``; falls back to ``AD``, SV ``DV``/``DR``,
    ``AO``/``RO``, and VCF ``INFO/AF`` / ``INFO/VAF`` when absent (#1391).
    Variants without usable depth/frequency data are omitted.

    Parameters
    ----------
    variant_collection : varcode.VariantCollection
    tumor_sample_name : str, optional
        Name of the FORMAT-column sample to read. Required for multi-sample
        VCFs; auto-picked when only one sample is present.

    Returns
    -------
    dict[varcode.Variant, float]
    """
    metadata = getattr(variant_collection, 'source_to_metadata_dict', None) or {}
    if not metadata:
        return {}

    dna_vaf = {}
    skipped_missing = 0
    skipped_ambiguous = 0
    skipped_unmatched_name = 0
    available_sample_names = set()
    for _source, per_variant in metadata.items():
        for variant, info in per_variant.items():
            sample_info = info.get('sample_info') or {}
            available_sample_names.update(sample_info)
            sample = _pick_tumor_sample(sample_info, tumor_sample_name)
            if sample is _SAMPLE_NAME_NOT_FOUND:
                skipped_unmatched_name += 1
                continue
            alt_idx = info.get('alt_allele_index', 0)
            if sample is None:
                if sample_info and len(sample_info) > 1:
                    skipped_ambiguous += 1
                    continue
                vaf = _vaf_from_info(info.get('info'), alt_idx)
                if vaf is None:
                    continue
                dna_vaf[variant] = vaf
                continue
            vaf = _parse_af(sample.get('AF'), alt_idx)
            if vaf is None:
                vaf = _parse_af(sample.get('VAF'), alt_idx)
            if vaf is None:
                vaf = _vaf_from_ad(sample.get('AD'), alt_idx)
            if vaf is None:
                vaf = _vaf_from_dv_dr(sample, alt_idx)
            if vaf is None:
                ao = _parse_int_field(sample.get('AO'), index=alt_idx)
                ro = _parse_int_field(sample.get('RO'))
                if ao is not None and ro is not None and (ao + ro) > 0:
                    vaf = ao / (ao + ro)
            if vaf is None:
                vaf = _vaf_from_info(info.get('info'), alt_idx)
            if vaf is None:
                skipped_missing += 1
                continue
            dna_vaf[variant] = vaf

    if skipped_unmatched_name:
        logger.warning(
            "DNA VAF: --tumor-sample-name '%s' did not match any FORMAT "
            "sample in the VCF; %d variant(s) skipped. Available samples: %s.",
            tumor_sample_name,
            skipped_unmatched_name,
            ", ".join(sorted(available_sample_names)) or "(none)",
        )
    if skipped_ambiguous:
        logger.warning(
            "DNA VAF: %d variant(s) skipped because the VCF has multiple "
            "samples but --tumor-sample-name was not provided.",
            skipped_ambiguous,
        )
    if skipped_missing:
        logger.info(
            "DNA VAF: %d variant(s) lacked a usable AF/VAF/AD/DV+DR field.",
            skipped_missing,
        )
    return dna_vaf


def extract_dna_allele_depths_by_variant(variant_collection, tumor_sample_name=None):
    """Build a ``{Variant: DNAAlleleDepth}`` mapping from VCF FORMAT sample metadata.

    Preserves missing-depth, missing-alt-read, ambiguous multi-sample, and
    unmatched-sample states explicitly so downstream direct DNA CCF estimation
    surfaces match failures and retains alt-read provenance (#991, #992).
    """
    metadata = getattr(variant_collection, "source_to_metadata_dict", None) or {}
    if not metadata:
        return {}

    def _record_depth(variant, candidate: DNAAlleleDepth) -> None:
        existing = depths_by_variant.get(variant)
        if existing is None:
            depths_by_variant[variant] = candidate
            return
        if (
            _DNA_DEPTH_STATUS_PRIORITY.get(candidate.status, 0)
            > _DNA_DEPTH_STATUS_PRIORITY.get(existing.status, 0)
        ):
            depths_by_variant[variant] = candidate

    depths_by_variant: dict = {}
    for source_path, per_variant in metadata.items():
        source_text = str(source_path or "")
        for variant, info in per_variant.items():
            sample_info = info.get("sample_info") or {}
            sample_names = tuple(sorted(str(k) for k in sample_info))
            sample = _pick_tumor_sample(sample_info, tumor_sample_name)
            if sample is _SAMPLE_NAME_NOT_FOUND:
                _record_depth(
                    variant,
                    DNAAlleleDepth(
                        source_path=source_text,
                        status="unmatched_sample",
                        available_samples=sample_names,
                    ),
                )
                continue
            if sample is None:
                status = "ambiguous_sample" if len(sample_info) > 1 else "missing_depth"
                _record_depth(
                    variant,
                    DNAAlleleDepth(
                        source_path=source_text,
                        status=status,
                        available_samples=sample_names,
                    ),
                )
                continue
            chosen_name = (
                str(tumor_sample_name)
                if tumor_sample_name
                else (next(iter(sample_info)) if sample_info else "")
            )
            alt_idx = info.get("alt_allele_index", 0)
            alt_reads, ref_reads, total_depth, vaf, depth_source = _depths_from_sample(
                sample, alt_idx
            )
            if alt_reads is not None and total_depth is not None and total_depth > 0:
                status = "measured"
            elif alt_reads is not None and (total_depth is None or total_depth == 0):
                status = "missing_depth"
            elif total_depth is not None and alt_reads is None:
                status = "missing_alt_reads"
            else:
                status = "missing_depth"
            _record_depth(
                variant,
                DNAAlleleDepth(
                    alt_reads=alt_reads,
                    ref_reads=ref_reads,
                    total_depth=total_depth,
                    vaf=vaf,
                    sample_id=chosen_name,
                    source_path=source_text,
                    depth_source=depth_source,
                    status=status,
                    available_samples=sample_names,
                ),
            )
    return depths_by_variant
