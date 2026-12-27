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

"""Auto-detected RNA fusion inputs routed through Topiary's ``fragments_from_fusions``."""

from collections.abc import Iterable, Mapping, Sequence
import csv
from dataclasses import dataclass, replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from typing import Any

import pandas as pd

from .antigen_input import AntigenDataset
from .antigen_origin import (
    AntigenOrigin,
    GenomicEndpoint,
    JunctionOrigin,
    VariantOrigin,
    junction_origins,
)
from .file_digest import file_sha256
from .input_scope import InputScope, combine_scopes, resolved_reference_assembly
from .vaccine_antigen import (
    ANTIGEN_KIND_FUSION,
    ANTIGEN_KIND_MUTATION,
    ATTESTATION_ADMITTED,
    ATTESTATION_HELD_OUT,
    SOURCE_PROTEIN_COMPLETE,
    SOURCE_PROTEIN_PARTIAL,
    SOURCE_PROTEIN_UNASSESSED,
    AminoAcidInterval,
    TargetableMask,
    TumorSpecificityAttestation,
    TumorSpecificityEvidence,
    VaccineAntigen,
)

_NULL_TOKENS = frozenset({"", ".", "na", "nan", "none", "null", "-"})
_GENERIC_SEQUENCE_COLUMNS = (
    "peptide_sequence",
    "protein_sequence",
    "fusion_protein",
    "fusion_transl",
    "fusion_peptide",
    "sequence",
)


@dataclass(frozen=True)
class FusionAdmissionPolicy:
    """Evidence policy separating protein target overlap from fusion admission (#1194).

    Parameters
    ----------
    min_supporting_reads : int, optional
        Minimum measured RNA supporting read count required to admit.
    min_supporting_fragments : int, optional
        Minimum measured RNA supporting fragment count required to admit.
    require_localized_junction : bool, default True
        Require an explicit fusion boundary or localized junction target.
    require_sample_id : bool, default False
        Require a non-empty sample identifier on qualifying evidence records.
    require_dna_origin : bool, default False
        Require a causal DNA rearrangement in ``AntigenOrigin.variants``.
        Defaults to ``False`` so RNA-supported fusions without an identified
        genomic breakpoint (including cis-spliced chimeras) remain admissible.
    allow_partial : bool, default True
        Whether partial protein translations may be admitted.
    """

    min_supporting_reads: int | None = None
    min_supporting_fragments: int | None = None
    require_localized_junction: bool = True
    require_sample_id: bool = False
    require_dna_origin: bool = False
    allow_partial: bool = True

    def __post_init__(self) -> None:
        for name in ("min_supporting_reads", "min_supporting_fragments"):
            val = getattr(self, name)
            if val is not None and (type(val) is not int or val < 0):
                raise ValueError(f"{name} must be a non-negative integer; got {val!r}")


def _json(value: Any) -> str:
    return json.dumps(value, sort_keys=True, allow_nan=False)


def _clean_text(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, float) and pd.isna(value):
        return ""
    text = str(value).strip()
    return "" if text.lower() in _NULL_TOKENS else text


def _clean_text_sequence(values: Any) -> list[str]:
    if not values or isinstance(values, (str, bytes)):
        return []
    result: list[str] = []
    for item in values:
        cleaned = _clean_text(item)
        if cleaned:
            result.append(cleaned)
    return result


def _default_sample_id_from_path(path: str | Path) -> str:
    """Derive a fallback sample ID from *path*, stripping ``.gz`` before stem."""
    name = Path(path).name
    if name.lower().endswith(".gz"):
        name = name[:-3]
    stem = Path(name).stem
    return stem or Path(path).stem


def _open_text(path: Path):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    with path.open("rb") as raw:
        magic = raw.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return path.open("r", encoding="utf-8", newline="")


def _read_tabular_rows(path: Path) -> list[dict[str, Any]]:
    with _open_text(path) as handle:
        first_line = handle.readline()
        if not first_line:
            return []
        delimiter = "\t" if "\t" in first_line else ","
        raw_headers = next(csv.reader([first_line], delimiter=delimiter))
        headers = [h.lstrip("#").strip() for h in raw_headers]
        reader = csv.DictReader(handle, fieldnames=headers, delimiter=delimiter)
        return [dict(row) for row in reader]


def _is_isovar_source(source: Any, detected_format: str | None) -> bool:
    if detected_format == "isovar":
        return True
    if type(source).__module__.startswith("isovar"):
        return True
    return isinstance(source, Mapping)


def _is_isovar_fragment(fragment: Any) -> bool:
    annotations = getattr(fragment, "annotations", None) or {}
    return bool(
        annotations.get("isovar_kind")
        or annotations.get("sequence_source") == "isovar_assembly"
        or getattr(fragment, "source_type", "") == "sv:fusion_rna_assembled"
    )


def _extract_embedded_isovar_sample_id(
    source: Any,
    detected_format: str | None,
) -> str | None:
    """Read an embedded Isovar ``sample_id`` without fabricating a filename fallback."""
    if not _is_isovar_source(source, detected_format):
        return None
    if isinstance(source, Mapping):
        raw = source.get("sample_id") or (source.get("provenance") or {}).get("sample_id")
        return _clean_text(raw) or None
    if type(source).__module__.startswith("isovar"):
        raw = getattr(source, "sample_id", None)
        return _clean_text(raw) or None
    if isinstance(source, (str, Path)) and Path(source).is_file():
        try:
            with _open_text(Path(source)) as handle:
                payload = json.load(handle)
        except (OSError, UnicodeDecodeError, json.JSONDecodeError):
            return None
        if isinstance(payload, Mapping):
            raw = payload.get("sample_id") or (payload.get("provenance") or {}).get(
                "sample_id"
            )
            return _clean_text(raw) or None
    return None


def _fusion_gene_names(fragment: Any) -> tuple[str, ...]:
    annotations = getattr(fragment, "annotations", None) or {}
    origin = annotations.get("isovar_origin")
    raw: list[str] = [
        _clean_text(annotations.get("fusion_gene1")),
        _clean_text(annotations.get("fusion_gene2")),
        *_clean_text_sequence(annotations.get("gene_names")),
    ]
    if not any(raw):
        label = _clean_text(annotations.get("fusion_name"))
        if not label and isinstance(origin, Mapping):
            label = _clean_text(origin.get("fusion_id")) or _clean_text(
                origin.get("event_id")
            )
        if "--" in label:
            raw.extend(_clean_text(part) for part in label.split("--"))
        elif label:
            raw.append(label)
        else:
            raw.append(_clean_text(getattr(fragment, "gene", None)))
    return tuple(dict.fromkeys(v for v in raw if v))


def _fusion_gene_ids(fragment: Any) -> tuple[str, ...]:
    annotations = getattr(fragment, "annotations", None) or {}
    raw: list[str] = [
        _clean_text(annotations.get("fusion_gene_id1")),
        _clean_text(annotations.get("fusion_gene_id2")),
        *_clean_text_sequence(annotations.get("gene_ids")),
        _clean_text(getattr(fragment, "gene_id", None)),
    ]
    return tuple(dict.fromkeys(v for v in raw if v))


def _fusion_transcript_ids(fragment: Any) -> tuple[str, ...]:
    annotations = getattr(fragment, "annotations", None) or {}
    raw: list[str] = [
        _clean_text(annotations.get("fusion_transcript_id1")),
        _clean_text(annotations.get("fusion_transcript_id2")),
        *_clean_text_sequence(annotations.get("supporting_reference_transcripts")),
        *_clean_text_sequence(annotations.get("transcript_ids")),
        _clean_text(getattr(fragment, "transcript_id", None)),
    ]
    return tuple(dict.fromkeys(v for v in raw if v))


def _fusion_gene_name(fragment: Any) -> str:
    annotations = getattr(fragment, "annotations", None) or {}
    explicit = _clean_text(annotations.get("fusion_name"))
    if explicit:
        return explicit
    origin = annotations.get("isovar_origin")
    gene_names = _fusion_gene_names(fragment)
    if len(gene_names) >= 2:
        return "--".join(gene_names)
    if isinstance(origin, Mapping):
        origin_label = _clean_text(origin.get("fusion_id")) or _clean_text(
            origin.get("event_id")
        )
        if origin_label:
            return origin_label
    if gene_names:
        return gene_names[0]
    return _clean_text(getattr(fragment, "gene", None))


def _parse_bool_flag(value: Any) -> bool | None:
    if isinstance(value, bool):
        return value
    text = _clean_text(value).lower()
    if text in ("true", "1", "yes"):
        return True
    if text in ("false", "0", "no"):
        return False
    return None


def _tabular_row_hints(
    source: Any,
    *,
    resolved_format: str,
) -> dict[tuple[str, str], dict[str, Any]]:
    """Inspect raw tabular fusion rows for provenance Topiary does not carry.

    Captures Arriba unknown-flank ``?`` markers and explicit row completeness
    flags keyed by ``(fusion_name, cleaned_sequence)``.
    """
    rows: Sequence[Mapping[Any, Any]]
    if isinstance(source, (str, Path)):
        rows = _read_tabular_rows(Path(source))
    elif isinstance(source, pd.DataFrame):
        rows = source.to_dict("records")
    elif isinstance(source, list):
        rows = [r for r in source if isinstance(r, Mapping)]
    else:
        return {}

    hints: dict[tuple[str, str], dict[str, Any]] = {}
    for row in rows:
        lower = {str(k).lstrip("#").strip().lower(): v for k, v in row.items()}
        if resolved_format == "arriba":
            raw_seq = _clean_text(lower.get("peptide_sequence"))
            g1 = _clean_text(lower.get("gene1"))
            g2 = _clean_text(lower.get("gene2"))
        elif resolved_format == "star_fusion":
            raw_seq = _clean_text(lower.get("fusion_transl"))
            fn = _clean_text(lower.get("fusionname"))
            lg = _clean_text(lower.get("leftgene")).split("^", 1)[0]
            rg = _clean_text(lower.get("rightgene")).split("^", 1)[0]
            if (not lg or not rg) and "--" in fn:
                p1, p2 = fn.split("--", 1)
                lg = lg or _clean_text(p1)
                rg = rg or _clean_text(p2)
            g1, g2 = lg, rg
        else:
            raw_seq = ""
            for col in _GENERIC_SEQUENCE_COLUMNS:
                raw_seq = _clean_text(lower.get(col))
                if raw_seq:
                    break
            fn = _clean_text(
                lower.get("fusion_name")
                or lower.get("fusionname")
                or lower.get("fusion")
            )
            g1 = _clean_text(
                lower.get("gene1") or lower.get("5p_gene") or lower.get("left_gene")
            )
            g2 = _clean_text(
                lower.get("gene2") or lower.get("3p_gene") or lower.get("right_gene")
            )
            if (not g1 or not g2) and "--" in fn:
                p1, p2 = fn.split("--", 1)
                g1 = g1 or _clean_text(p1)
                g2 = g2 or _clean_text(p2)

        if not raw_seq:
            continue
        norm_seq = raw_seq.replace("^", "|") if resolved_format == "star_fusion" else raw_seq
        translated, stop, _ = norm_seq.partition("*")
        if not translated or (stop and "|" in norm_seq and "|" not in translated):
            continue
        cleaned_seq = translated.replace("?", "X").replace("|", "").upper()
        if not cleaned_seq:
            continue
        fusion_name = f"{g1}--{g2}" if g1 and g2 else (g1 or g2 or "fusion")
        explicit_comp = _clean_text(
            lower.get("source_protein_completeness") or lower.get("completeness")
        ).lower()
        partial_flag = _parse_bool_flag(lower.get("partial"))
        has_unknown_flank = "?" in raw_seq
        if has_unknown_flank or partial_flag is True or explicit_comp == "partial":
            completeness = SOURCE_PROTEIN_PARTIAL
        elif explicit_comp == "complete" and partial_flag is not True:
            completeness = SOURCE_PROTEIN_COMPLETE
        else:
            completeness = SOURCE_PROTEIN_UNASSESSED
        hints.setdefault(
            (fusion_name, cleaned_seq),
            {"completeness": completeness},
        )
    return hints


def _resolve_protein_completeness(
    fragment: Any,
    *,
    full_sequence: str,
    window_offset: int,
    is_cropped: bool,
    row_completeness: str | None = None,
) -> tuple[str, str, int | None]:
    """Return ``(completeness, sha256, length)`` without inventing full proteins."""
    annotations = getattr(fragment, "annotations", None) or {}
    if _is_isovar_fragment(fragment) or (
        "isovar_partial" in annotations or "isovar_completeness" in annotations
    ):
        isovar_partial = annotations.get("isovar_partial")
        isovar_comp = _clean_text(annotations.get("isovar_completeness")).lower()
        starts_at_ref = annotations.get("isovar_starts_at_reference_start")
        ends_with_stop = annotations.get("isovar_ends_with_stop_codon")
        if isovar_comp == "partial" or starts_at_ref is False or ends_with_stop is False:
            base = SOURCE_PROTEIN_PARTIAL
        elif isovar_comp == "unknown":
            base = SOURCE_PROTEIN_UNASSESSED
        elif isovar_partial is True:
            base = SOURCE_PROTEIN_PARTIAL
        elif (
            isovar_comp == "complete"
            and isovar_partial is False
            and starts_at_ref is not False
            and ends_with_stop is not False
        ):
            base = SOURCE_PROTEIN_COMPLETE
        else:
            base = SOURCE_PROTEIN_UNASSESSED
    else:
        base = row_completeness or SOURCE_PROTEIN_UNASSESSED

    if base == SOURCE_PROTEIN_COMPLETE:
        digest = sha256(full_sequence.encode("ascii")).hexdigest()
        return SOURCE_PROTEIN_COMPLETE, digest, len(full_sequence)
    if base == SOURCE_PROTEIN_PARTIAL or is_cropped:
        return SOURCE_PROTEIN_PARTIAL, "", None
    return SOURCE_PROTEIN_UNASSESSED, "", None


def _build_fusion_origin(
    fragment: Any,
    *,
    uncropped_intervals: tuple[AminoAcidInterval, ...],
    junction_pos_full: int | None,
) -> AntigenOrigin:
    """Build typed :class:`AntigenOrigin` carrying breakpoints and optional variants."""
    annotations = getattr(fragment, "annotations", None) or {}
    origin_dict = annotations.get("isovar_origin")
    variants: list[VariantOrigin] = []
    junctions: list[JunctionOrigin] = []

    if isinstance(origin_dict, Mapping):
        raw_variant = origin_dict.get("variant")
        if isinstance(raw_variant, Mapping):
            variants.append(VariantOrigin.from_alleles(raw_variant))
        for item in origin_dict.get("variants") or ():
            if isinstance(item, Mapping):
                variants.append(VariantOrigin.from_alleles(item))
        junctions.extend(
            junction_origins(
                origin_dict.get("junctions"), origin_dict.get("coding_start")
            )
        )
        if not junctions and (origin_dict.get("donor") or origin_dict.get("acceptor")):
            j_intervals = tuple(
                (iv.start, iv.end)
                for iv in uncropped_intervals
                if junction_pos_full is None or iv.start == junction_pos_full
            )
            junctions.append(
                JunctionOrigin(
                    GenomicEndpoint.from_record(origin_dict.get("donor")),
                    GenomicEndpoint.from_record(origin_dict.get("acceptor")),
                    protein_intervals=j_intervals,
                )
            )

    if not junctions:
        bp1 = _clean_text(annotations.get("fusion_breakpoint1"))
        bp2 = _clean_text(annotations.get("fusion_breakpoint2"))
        reading_frame = _clean_text(annotations.get("fusion_reading_frame"))
        if junction_pos_full is not None:
            j_intervals = tuple(
                (iv.start, iv.end)
                for iv in uncropped_intervals
                if iv.start == junction_pos_full
            )
            if not j_intervals:
                j_intervals = ((int(junction_pos_full), int(junction_pos_full)),)
            junctions.append(
                JunctionOrigin(
                    GenomicEndpoint.from_record(bp1) if bp1 else GenomicEndpoint(),
                    GenomicEndpoint.from_record(bp2) if bp2 else GenomicEndpoint(),
                    protein_intervals=j_intervals,
                    description=reading_frame,
                )
            )
        elif bp1 or bp2:
            junctions.append(
                JunctionOrigin(
                    GenomicEndpoint.from_record(bp1) if bp1 else GenomicEndpoint(),
                    GenomicEndpoint.from_record(bp2) if bp2 else GenomicEndpoint(),
                    description=reading_frame,
                )
            )

    return AntigenOrigin(
        variants=tuple(variants),
        rna_product="fusion",
        junctions=tuple(junctions),
    )


def _has_localized_fusion_junction(
    fragment: Any,
    *,
    uncropped_length: int,
    uncropped_intervals: tuple[AminoAcidInterval, ...],
) -> bool:
    """Return True only when the fusion input carries junction localization."""
    annotations = getattr(fragment, "annotations", None) or {}
    if annotations.get("fusion_junction_position") is not None:
        return True
    if _is_isovar_fragment(fragment):
        origin = annotations.get("isovar_origin")
        if isinstance(origin, Mapping) and any(
            origin.get(key)
            for key in (
                "junctions",
                "junction_position",
                "junction_index",
                "donor",
                "acceptor",
                "breakpoint",
            )
        ):
            return True
        if any(
            iv.start > 0 or iv.end < uncropped_length for iv in uncropped_intervals
        ):
            return True
    return False


def _junction_intervals_in_full_coords(
    antigen: VaccineAntigen,
) -> set[tuple[int, int]]:
    """Return full-protein intervals explicitly localized to a recorded junction."""
    covered: set[tuple[int, int]] = set()
    if antigen.origin is not None:
        for junction in antigen.origin.junctions:
            for start, end in junction.protein_intervals:
                covered.add((int(start), int(end)))
    meta = dict(antigen.source_metadata)
    if not covered and "fusion_junction_position" in meta:
        try:
            j_full = antigen.source_protein_offset + int(meta["fusion_junction_position"])
        except ValueError:
            j_full = None
        if j_full is not None:
            for iv in antigen.targetable_mask.intervals:
                full_start = antigen.source_protein_offset + iv.start
                full_end = antigen.source_protein_offset + iv.end
                if full_start == j_full:
                    covered.add((full_start, full_end))
    return covered


def evaluate_antigen_admission(
    antigen: VaccineAntigen,
    *,
    policy: FusionAdmissionPolicy | None = None,
    declared_sample_id: str | None = None,
    target_attestations: Mapping[tuple[int, int], TumorSpecificityAttestation] | None = None,
) -> VaccineAntigen:
    """Evaluate fusion admission under *policy* without altering target overlap (#1194).

    Holds ``antigen.amino_acids`` and ``antigen.targetable_mask`` fixed while
    re-evaluating ``antigen.tumor_specificity`` against *policy*, sample scope,
    and per-target evidence.

    Parameters
    ----------
    antigen : VaccineAntigen
        Candidate antigen carrying a fixed sequence, ``TargetableMask``,
        ``AntigenOrigin``, and raw evidence records.
    policy : FusionAdmissionPolicy, optional
        Admission policy specifying required sample attribution, junction
        localization, read/fragment thresholds, DNA origin, or completeness.
    declared_sample_id : str, optional
        Sample identifier declared for this evaluation scope. Evidence records
        from a different sample trigger ``conflicting_evidence_samples``.
    target_attestations : Mapping of (start, end) to TumorSpecificityAttestation, optional
        Explicit per-target attestations (keyed by full-protein coordinates)
        used when a protein carries disjoint non-junction targets alongside a
        fusion junction (e.g. ``[(10, 10), (35, 36)]``).

    Returns
    -------
    VaccineAntigen
        Copy of *antigen* with identical sequence and ``targetable_mask`` and
        updated ``tumor_specificity``.
    """
    effective_policy = policy or FusionAdmissionPolicy()
    attestation = antigen.tumor_specificity
    records = attestation.evidence_records
    declared = _clean_text(declared_sample_id)

    evidence_samples = {
        _clean_text(r.sample_id) for r in records if _clean_text(r.sample_id)
    }
    sample_conflict = (
        len(evidence_samples) > 1
        or (bool(declared) and any(s != declared for s in evidence_samples))
    )

    reads_values = [
        r.numeric_value
        for r in records
        if r.unit == "supporting_reads" and r.numeric_value is not None
    ]
    frags_values = [
        r.numeric_value
        for r in records
        if r.unit == "supporting_fragments" and r.numeric_value is not None
    ]
    reads_val = max(reads_values) if reads_values else None
    frags_val = max(frags_values) if frags_values else None
    has_support_measurement = reads_val is not None or frags_val is not None
    has_positive_support = (reads_val is not None and reads_val > 0) or (
        frags_val is not None and frags_val > 0
    )

    junction_coords = _junction_intervals_in_full_coords(antigen)
    full_intervals = tuple(
        (antigen.source_protein_offset + iv.start, antigen.source_protein_offset + iv.end)
        for iv in antigen.targetable_mask.intervals
    )
    has_localized_junction = bool(junction_coords) or (
        attestation.evidence_kind == "rna_fusion_junction"
        and "missing_fusion_junction_localization" not in attestation.rationale_code
    )

    reasons: list[str] = []
    if sample_conflict:
        reasons.append("conflicting_evidence_samples")
    if effective_policy.require_localized_junction and not has_localized_junction:
        reasons.append("missing_fusion_junction_localization")
    if not has_support_measurement:
        if not any(r.passed is True for r in records):
            reasons.append("missing_rna_fusion_support")
    elif not has_positive_support:
        reasons.append("zero_rna_fusion_support")
    if (
        effective_policy.min_supporting_reads is not None
        and (reads_val is None or reads_val < effective_policy.min_supporting_reads)
    ):
        reasons.append("insufficient_rna_fusion_reads")
    if (
        effective_policy.min_supporting_fragments is not None
        and (frags_val is None or frags_val < effective_policy.min_supporting_fragments)
    ):
        reasons.append("insufficient_rna_fusion_fragments")
    if effective_policy.require_sample_id and not sample_conflict:
        matching_samples = {
            _clean_text(r.sample_id)
            for r in records
            if _clean_text(r.sample_id) and (not declared or _clean_text(r.sample_id) == declared)
        }
        if not matching_samples:
            reasons.append("missing_sample_id")
    if effective_policy.require_dna_origin and not (
        antigen.origin and antigen.origin.variants
    ):
        reasons.append("missing_dna_origin")
    if (
        not effective_policy.allow_partial
        and antigen.source_protein_completeness == SOURCE_PROTEIN_PARTIAL
    ):
        reasons.append("partial_source_protein")

    # Separate disjoint non-junction targets (e.g. (35, 36) alongside (10, 10)):
    # fusion junction evidence alone must not silently attest an unrelated target.
    if junction_coords and len(full_intervals) > 1:
        extra_targets = [iv for iv in full_intervals if iv not in junction_coords]
        per_target = dict(target_attestations or {})
        for extra in extra_targets:
            extra_att = per_target.get(extra)
            if extra_att is None or not extra_att.admits_construct:
                reasons.append("unattested_non_junction_target")
                break

    if reasons:
        patient_specific = (
            any(r.patient_specific for r in records)
            if records
            else False
        )
        if sample_conflict or "missing_fusion_junction_localization" in reasons:
            records = tuple(
                replace(r, passed=False, patient_specific=False) for r in records
            )
            patient_specific = False
        updated_att = TumorSpecificityAttestation(
            status=ATTESTATION_HELD_OUT,
            evidence_kind=(
                "unlocalized_fusion_sequence"
                if "missing_fusion_junction_localization" in reasons
                else attestation.evidence_kind
            ),
            evidence_source=attestation.evidence_source,
            evidence_version=attestation.evidence_version,
            patient_specific=patient_specific,
            rationale_code=",".join(dict.fromkeys(reasons)),
            requires_review=True,
            evidence_records=records,
        )
        return replace(antigen, tumor_specificity=updated_att)

    admitted_records = tuple(
        replace(
            r,
            evidence_kind="rna_fusion_junction",
            patient_specific=True,
            passed=(
                r.numeric_value > 0
                if r.numeric_value is not None
                else True
            ),
        )
        for r in records
    )
    updated_att = TumorSpecificityAttestation(
        status=ATTESTATION_ADMITTED,
        evidence_kind="rna_fusion_junction",
        evidence_source=attestation.evidence_source,
        evidence_version=attestation.evidence_version,
        patient_specific=True,
        rationale_code="somatic_rna_fusion_junction",
        requires_review=False,
        evidence_records=admitted_records,
    )
    return replace(antigen, tumor_specificity=updated_att)


def separate_target_antigens(
    antigen: VaccineAntigen,
    *,
    target_attestations: Mapping[tuple[int, int], TumorSpecificityAttestation] | None = None,
    policy: FusionAdmissionPolicy | None = None,
) -> dict[tuple[int, int], VaccineAntigen]:
    """Split a multi-target antigen into separate per-target records (#1194).

    When one protein sequence carries disjoint alterations (for example, a
    fusion junction at ``(10, 10)`` and a phased somatic substitution at
    ``(35, 36)``), keeps each target's ``TargetableMask``, ``AntigenOrigin``,
    and ``TumorSpecificityAttestation`` separate so evidence for one alteration
    cannot silently attest the other.

    Parameters
    ----------
    antigen : VaccineAntigen
        Source antigen containing one or more disjoint target intervals.
    target_attestations : Mapping of (start, end) to TumorSpecificityAttestation, optional
        Explicit attestations keyed by full-protein coordinates ``(start, end)``.
    policy : FusionAdmissionPolicy, optional
        Evidence policy used when re-evaluating a junction target that was held
        out alongside unattested non-junction targets. When omitted, any
        junction-level hold reasons already recorded on ``antigen`` are
        preserved rather than re-evaluated under permissive defaults.

    Returns
    -------
    dict of (int, int) to VaccineAntigen
        One antigen record per target interval (keyed by full-protein
        coordinates), all sharing the exact underlying protein sequence and
        source-protein completeness/offset metadata.
    """
    per_target = dict(target_attestations or {})
    junction_coords = _junction_intervals_in_full_coords(antigen)
    separated: dict[tuple[int, int], VaccineAntigen] = {}

    for iv in antigen.targetable_mask.intervals:
        full_key = (
            antigen.source_protein_offset + iv.start,
            antigen.source_protein_offset + iv.end,
        )
        is_junction = full_key in junction_coords
        explicit_att = per_target.get(full_key)
        if explicit_att is not None:
            att = explicit_att
        elif is_junction:
            # Fusion junction evidence applies strictly to junction targets.
            att = antigen.tumor_specificity
            if "unattested_non_junction_target" in att.rationale_code:
                if policy is not None:
                    att = evaluate_antigen_admission(
                        replace(
                            antigen,
                            targetable_mask=TargetableMask((iv,)),
                        ),
                        policy=policy,
                    ).tumor_specificity
                else:
                    # Without an explicit policy, preserve any stricter junction
                    # hold reasons rather than re-evaluating under permissive defaults.
                    remaining_reasons = [
                        reason
                        for reason in att.rationale_code.split(",")
                        if reason and reason != "unattested_non_junction_target"
                    ]
                    if remaining_reasons:
                        att = replace(
                            att,
                            rationale_code=",".join(remaining_reasons),
                        )
                    else:
                        att = evaluate_antigen_admission(
                            replace(
                                antigen,
                                targetable_mask=TargetableMask((iv,)),
                            )
                        ).tumor_specificity
        else:
            att = TumorSpecificityAttestation(
                status=ATTESTATION_HELD_OUT,
                evidence_kind="missing_tumor_specificity",
                evidence_source="Vaxrank target separation",
                patient_specific=False,
                rationale_code="missing_target_evidence",
                requires_review=True,
            )

        if antigen.origin is not None:
            if is_junction:
                matching_j = tuple(
                    j
                    for j in antigen.origin.junctions
                    if full_key in j.protein_intervals
                ) or antigen.origin.junctions
                target_origin = AntigenOrigin(
                    coding_references=antigen.origin.coding_references,
                    rna_product="fusion",
                    junctions=matching_j,
                )
            else:
                target_origin = AntigenOrigin(
                    variants=antigen.origin.variants,
                    coding_references=antigen.origin.coding_references,
                )
        else:
            target_origin = None

        separated[full_key] = replace(
            antigen,
            kind=ANTIGEN_KIND_FUSION if is_junction else ANTIGEN_KIND_MUTATION,
            targetable_mask=TargetableMask((iv,)),
            origin=target_origin,
            tumor_specificity=att,
            source_identifier=f"{antigen.source_identifier}:target_{full_key[0]}_{full_key[1]}",
        )
    return separated


def _build_fusion_attestation(
    *,
    key: str,
    caller: str,
    sample_id: str,
    has_localized_junction: bool,
    reads: int | None,
    frags: int | None,
) -> TumorSpecificityAttestation:
    """Build a tumor-specificity attestation preserving exact support units."""
    evidence_source = f"topiary.fragments_from_fusions:{caller}"
    has_support_measurement = reads is not None or frags is not None
    has_positive_support = (reads is not None and reads > 0) or (
        frags is not None and frags > 0
    )

    if has_localized_junction and has_positive_support:
        records: list[TumorSpecificityEvidence] = []
        if reads is not None:
            records.append(
                TumorSpecificityEvidence(
                    evidence_kind="rna_fusion_junction",
                    evidence_source=evidence_source,
                    subject_id=key,
                    sample_id=sample_id,
                    patient_specific=True,
                    passed=reads > 0,
                    numeric_value=float(reads),
                    unit="supporting_reads",
                )
            )
        if frags is not None:
            records.append(
                TumorSpecificityEvidence(
                    evidence_kind="rna_fusion_junction",
                    evidence_source=evidence_source,
                    subject_id=key,
                    sample_id=sample_id,
                    patient_specific=True,
                    passed=frags > 0,
                    numeric_value=float(frags),
                    unit="supporting_fragments",
                )
            )
        return TumorSpecificityAttestation(
            status=ATTESTATION_ADMITTED,
            evidence_kind="rna_fusion_junction",
            evidence_source=evidence_source,
            patient_specific=True,
            rationale_code="somatic_rna_fusion_junction",
            evidence_records=tuple(records),
        )

    reasons: list[str] = []
    if not has_localized_junction:
        reasons.append("missing_fusion_junction_localization")
    if not has_support_measurement:
        reasons.append("missing_rna_fusion_support")
    elif not has_positive_support:
        reasons.append("zero_rna_fusion_support")

    if not has_localized_junction:
        evidence_kind = "unlocalized_fusion_sequence"
        patient_specific = False
    elif has_support_measurement:
        evidence_kind = "rna_fusion_junction"
        patient_specific = bool(sample_id)
    else:
        evidence_kind = "missing_fusion_junction_evidence"
        patient_specific = False

    held_records: list[TumorSpecificityEvidence] = []
    if reads is not None:
        held_records.append(
            TumorSpecificityEvidence(
                evidence_kind=evidence_kind,
                evidence_source=evidence_source,
                subject_id=key,
                sample_id=sample_id,
                patient_specific=patient_specific,
                passed=False,
                numeric_value=float(reads),
                unit="supporting_reads",
            )
        )
    if frags is not None:
        held_records.append(
            TumorSpecificityEvidence(
                evidence_kind=evidence_kind,
                evidence_source=evidence_source,
                subject_id=key,
                sample_id=sample_id,
                patient_specific=patient_specific,
                passed=False,
                numeric_value=float(frags),
                unit="supporting_fragments",
            )
        )

    return TumorSpecificityAttestation(
        status=ATTESTATION_HELD_OUT,
        evidence_kind=evidence_kind,
        evidence_source=evidence_source,
        patient_specific=patient_specific,
        rationale_code=",".join(reasons),
        requires_review=True,
        evidence_records=tuple(held_records),
    )


def _fusion_metadata(
    fragment: Any,
    *,
    fusion_format: str,
    evidence_id: str,
    gene_names: tuple[str, ...],
    gene_ids: tuple[str, ...],
    transcript_ids: tuple[str, ...],
    reads: int | None,
    frags: int | None,
    junction_position: int | None,
) -> tuple[tuple[str, str], ...]:
    annotations = getattr(fragment, "annotations", None) or {}
    caller = _clean_text(annotations.get("fusion_caller")) or fusion_format
    items: list[tuple[str, str]] = [
        ("topiary_fragment_id", str(fragment.fragment_id)),
        ("topiary_source_type", str(fragment.source_type)),
        ("fusion_format", str(fusion_format)),
        ("fusion_caller", caller),
        ("fusion_evidence_id", evidence_id),
    ]
    for key in (
        "fusion_name",
        "fusion_gene1",
        "fusion_gene2",
        "fusion_gene_id1",
        "fusion_gene_id2",
        "fusion_transcript_id1",
        "fusion_transcript_id2",
        "fusion_breakpoint1",
        "fusion_breakpoint2",
        "fusion_reading_frame",
        "fusion_confidence",
    ):
        value = _clean_text(annotations.get(key))
        if value:
            items.append((key, value))
    existing_keys = {k for k, _ in items}
    if len(gene_names) >= 1 and "fusion_gene1" not in existing_keys:
        items.append(("fusion_gene1", gene_names[0]))
    if len(gene_names) >= 2 and "fusion_gene2" not in existing_keys:
        items.append(("fusion_gene2", gene_names[1]))
    if len(gene_ids) >= 1 and "fusion_gene_id1" not in existing_keys:
        items.append(("fusion_gene_id1", gene_ids[0]))
    if len(gene_ids) >= 2 and "fusion_gene_id2" not in existing_keys:
        items.append(("fusion_gene_id2", gene_ids[1]))
    if len(transcript_ids) >= 1 and "fusion_transcript_id1" not in existing_keys:
        items.append(("fusion_transcript_id1", transcript_ids[0]))
    if len(transcript_ids) >= 2 and "fusion_transcript_id2" not in existing_keys:
        items.append(("fusion_transcript_id2", transcript_ids[1]))
    if gene_names:
        items.append(("fusion_gene_names", _json(list(gene_names))))
    if gene_ids:
        items.append(("gene_ids", _json(list(gene_ids))))
        items.append(("fusion_gene_ids", _json(list(gene_ids))))
    if transcript_ids:
        items.append(("fusion_transcript_ids", _json(list(transcript_ids))))
    if junction_position is not None:
        items.append(("fusion_junction_position", str(int(junction_position))))
    if reads is not None:
        items.append(("n_rna_alt_reads", str(int(reads))))
    if frags is not None:
        items.append(("n_rna_alt_fragments", str(int(frags))))
    gene_expr = getattr(fragment, "gene_expression", None)
    if gene_expr is not None:
        items.append(("gene_expression_tpm", f"{float(gene_expr):.6g}"))
    return tuple(items)


def _antigens_from_fusions_impl(
    source: Any,
    *,
    format: str | None = None,
    scope: InputScope | None = None,
    species: str = "",
    sample_name: str | None = None,
    fallback_sample_id: str | None = None,
    min_supporting_reads: int | None = None,
    padding_around_junction: int | None = None,
    min_confidence: str | None = None,
    include_frameshifts: bool = True,
    gene_expression: Any = None,
    admission_policy: FusionAdmissionPolicy | None = None,
    target_attestations: Mapping[tuple[int, int], TumorSpecificityAttestation] | None = None,
) -> AntigenDataset:
    from topiary import detect_fusion_format, fragments_from_fusions

    if (
        sample_name
        and scope is not None
        and scope.sample_id
        and str(sample_name) != str(scope.sample_id)
    ):
        raise ValueError(
            f"Declared sample_name ({sample_name!r}) disagrees with scope.sample_id ({scope.sample_id!r})"
        )
    explicit_sample = sample_name or (
        scope.sample_id if scope is not None and scope.sample_id else None
    )

    detected_format = format
    if detected_format is None and isinstance(source, (str, Path)):
        detected_format = detect_fusion_format(source)

    is_isovar = _is_isovar_source(source, detected_format)
    source_for_topiary = source
    if (
        not is_isovar
        and not isinstance(source, (str, Path, pd.DataFrame, Mapping, list))
        and isinstance(source, Iterable)
    ):
        source_for_topiary = list(source)

    fragments = fragments_from_fusions(
        source_for_topiary,
        format=detected_format,
        sample_name=explicit_sample,
        min_supporting_reads=min_supporting_reads,
        padding_around_junction=padding_around_junction,
        min_confidence=min_confidence,
        include_frameshifts=include_frameshifts,
        gene_expression=gene_expression,
    )
    resolved_format = detected_format or ("isovar" if is_isovar else "fusion")

    # Resolve embedded sample identity (e.g. Isovar RNACandidateSet) before any
    # filename fallback so embedded sample metadata is never overridden.
    source_label = str(source) if isinstance(source, (str, Path)) else "fusion input"
    embedded_samples: list[str] = []
    embedded_isovar_sample = _extract_embedded_isovar_sample_id(source, detected_format)
    if embedded_isovar_sample:
        embedded_samples.append(embedded_isovar_sample)
    for fragment in fragments:
        frag_sample = _clean_text(getattr(fragment, "sample_name", None))
        if frag_sample:
            embedded_samples.append(frag_sample)
    unique_samples = tuple(dict.fromkeys(embedded_samples))
    if len(unique_samples) > 1:
        raise ValueError(
            f"{source_label}: fusion input contains conflicting embedded sample IDs: "
            f"{', '.join(unique_samples)}"
        )

    resolved_scope = scope or InputScope()
    if explicit_sample and resolved_scope.sample_id is None:
        resolved_scope = combine_scopes(
            resolved_scope,
            InputScope(sample_id=str(explicit_sample)),
            source_label,
        )
    if unique_samples:
        resolved_scope = combine_scopes(
            resolved_scope,
            InputScope(sample_id=unique_samples[0]),
            source_label,
        )
    elif resolved_scope.sample_id is None and fallback_sample_id:
        resolved_scope = combine_scopes(
            resolved_scope,
            InputScope(sample_id=fallback_sample_id),
            source_label,
        )

    embedded_refs = tuple(
        dict.fromkeys(
            ref
            for fragment in fragments
            if (ref := _clean_text((getattr(fragment, "annotations", None) or {}).get("reference_name")))
        )
    )
    if len(embedded_refs) > 1:
        raise ValueError(
            f"{source_label}: fusion input contains conflicting reference assemblies: "
            f"{', '.join(embedded_refs)}"
        )
    if embedded_refs:
        resolved_scope = combine_scopes(
            resolved_scope,
            InputScope(reference_assembly=embedded_refs[0]),
            source_label,
        )

    # Inspect tabular row metadata (Arriba '?' unknown-flank markers, explicit
    # completeness columns) and, when Topiary cropped fragments via
    # window_around_targets, recover uncropped sequences by source_fragment_id
    # so complete cropped source proteins preserve their true full-protein
    # identity and window offsets.
    row_hints: dict[tuple[str, str], dict[str, Any]] = {}
    if not is_isovar:
        effective_tabular_format = resolved_format
        if effective_tabular_format == "fusion":
            if isinstance(source_for_topiary, pd.DataFrame):
                headers = {
                    str(c).lstrip("#").strip().lower()
                    for c in source_for_topiary.columns
                }
                if {"gene1", "gene2", "peptide_sequence"} <= headers and (
                    "breakpoint1" in headers or "split_reads1" in headers
                ):
                    effective_tabular_format = "arriba"
                elif {"fusionname", "fusion_transl"} <= headers:
                    effective_tabular_format = "star_fusion"
                else:
                    effective_tabular_format = "generic"
            else:
                effective_tabular_format = "generic"
        row_hints = _tabular_row_hints(
            source_for_topiary,
            resolved_format=effective_tabular_format,
        )

    uncropped_by_id: dict[str, Any] = {}
    has_cropped_fragments = any(
        "source_fragment_id" in (getattr(f, "annotations", None) or {})
        for f in fragments
    )
    if padding_around_junction is not None and has_cropped_fragments:
        uncropped_fragments = fragments_from_fusions(
            source_for_topiary,
            format=detected_format,
            sample_name=explicit_sample,
            min_supporting_reads=min_supporting_reads,
            padding_around_junction=None,
            min_confidence=min_confidence,
            include_frameshifts=include_frameshifts,
            gene_expression=gene_expression,
        )
        uncropped_by_id = {
            str(ufrag.fragment_id): ufrag for ufrag in uncropped_fragments
        }

    if isinstance(source, (str, Path)) and Path(source).is_file():
        evidence_id = f"fusions:{resolved_format}:{file_sha256(source)}"
    else:
        evidence_id = "fusions:" + sha256(
            _json([f.to_dict() for f in fragments]).encode()
        ).hexdigest()

    antigens: dict[str, VaccineAntigen] = {}
    records_summary: list[dict[str, Any]] = []
    for fragment in fragments:
        key = str(fragment.fragment_id)
        if not key or key in antigens:
            raise ValueError("Fusion candidate identifiers must be nonempty and unique")
        raw_intervals = tuple(
            AminoAcidInterval(int(start), int(end))
            for start, end in (fragment.target_intervals or ())
        )
        if not raw_intervals:
            continue

        annotations = getattr(fragment, "annotations", None) or {}
        frag_is_isovar = _is_isovar_fragment(fragment)
        caller = _clean_text(annotations.get("fusion_caller")) or (
            "isovar" if frag_is_isovar else resolved_format
        )
        amino_acids = str(fragment.sequence)
        intervals = raw_intervals
        junction_pos = annotations.get("fusion_junction_position")

        source_frag_id = _clean_text(annotations.get("source_fragment_id"))
        raw_offset = annotations.get("source_sequence_offset")
        window_offset = int(raw_offset) if raw_offset is not None else 0
        raw_source_len = annotations.get("source_sequence_length")
        is_cropped = bool(
            source_frag_id
            or window_offset > 0
            or (
                raw_source_len is not None
                and int(raw_source_len) > len(amino_acids)
            )
        )
        ufrag = uncropped_by_id.get(source_frag_id) if source_frag_id else None
        if ufrag is not None:
            full_sequence = str(ufrag.sequence)
            uncropped_intervals = tuple(
                AminoAcidInterval(int(start), int(end))
                for start, end in (ufrag.target_intervals or ())
            ) or tuple(
                AminoAcidInterval(iv.start + window_offset, iv.end + window_offset)
                for iv in raw_intervals
            )
        else:
            full_sequence = amino_acids
            uncropped_intervals = tuple(
                AminoAcidInterval(iv.start + window_offset, iv.end + window_offset)
                for iv in raw_intervals
            )

        # Trim terminal unknown-flank 'X' residues (e.g. Arriba leading/trailing '?'
        # mapped to 'X' by Topiary) while clamping target intervals to the trimmed
        # canonical prefix and marking completeness as partial. Internal 'X' or
        # other non-canonical residues continue to fail loudly.
        lead_x = len(amino_acids) - len(amino_acids.lstrip("X"))
        trail_x = len(amino_acids) - len(amino_acids.rstrip("X"))
        if lead_x or trail_x:
            trim_end = len(amino_acids) - trail_x
            if trim_end > lead_x:
                clamped_intervals: list[AminoAcidInterval] = []
                for iv in intervals:
                    new_start = max(iv.start, lead_x) - lead_x
                    new_end = min(iv.end, trim_end) - lead_x
                    if new_start < new_end or (
                        iv.start == iv.end and lead_x <= iv.start <= trim_end
                    ):
                        clamped_intervals.append(
                            AminoAcidInterval(new_start, new_end)
                        )
                if clamped_intervals:
                    amino_acids = amino_acids[lead_x:trim_end]
                    intervals = tuple(clamped_intervals)
                    window_offset += lead_x
                    if junction_pos is not None:
                        shifted_junc = int(junction_pos) - lead_x
                        junction_pos = (
                            shifted_junc if 0 <= shifted_junc <= len(amino_acids) else None
                        )
                    is_cropped = True

        hint = row_hints.get((fragment.gene or "", full_sequence))
        row_completeness = hint["completeness"] if hint is not None else None
        completeness, source_sha256, source_length = _resolve_protein_completeness(
            fragment,
            full_sequence=full_sequence,
            window_offset=window_offset,
            is_cropped=is_cropped,
            row_completeness=row_completeness,
        )

        raw_reads = getattr(
            fragment, "n_rna_alt_reads_supporting_protein_sequence", None
        )
        raw_frags = getattr(
            fragment, "n_rna_alt_fragments_supporting_protein_sequence", None
        )
        reads = int(raw_reads) if raw_reads is not None else None
        frags = int(raw_frags) if raw_frags is not None else None

        has_localized_junction = _has_localized_fusion_junction(
            fragment,
            uncropped_length=len(full_sequence),
            uncropped_intervals=uncropped_intervals,
        )
        evidence_sample_id = (
            _clean_text(getattr(fragment, "sample_name", None))
            or (resolved_scope.sample_id or "")
        )
        attestation = _build_fusion_attestation(
            key=key,
            caller=caller,
            sample_id=evidence_sample_id,
            has_localized_junction=has_localized_junction,
            reads=reads,
            frags=frags,
        )

        gene_names = _fusion_gene_names(fragment)
        gene_ids = _fusion_gene_ids(fragment)
        transcript_ids = _fusion_transcript_ids(fragment)
        gene_name = _fusion_gene_name(fragment)
        junction_pos_full = (
            int(junction_pos) + window_offset
            if junction_pos is not None
            else None
        )
        origin = _build_fusion_origin(
            fragment,
            uncropped_intervals=uncropped_intervals,
            junction_pos_full=junction_pos_full,
        )
        frag_species = _clean_text(annotations.get("species")) or species

        antigen = VaccineAntigen(
            kind="fusion",
            amino_acids=amino_acids,
            origin=origin,
            targetable_mask=TargetableMask(intervals),
            tumor_specificity=attestation,
            gene_name=gene_name,
            gene_id=gene_ids[0] if len(gene_ids) == 1 else "",
            transcript_ids=transcript_ids,
            species=frag_species,
            source_identifier=key,
            source_protein_offset=window_offset,
            source_protein_completeness=completeness,
            source_protein_sha256=source_sha256,
            source_protein_length=source_length,
            source_metadata=_fusion_metadata(
                fragment,
                fusion_format=resolved_format,
                evidence_id=evidence_id,
                gene_names=gene_names,
                gene_ids=gene_ids,
                transcript_ids=transcript_ids,
                reads=reads,
                frags=frags,
                junction_position=junction_pos,
            ),
        )
        if admission_policy is not None or target_attestations is not None:
            antigen = evaluate_antigen_admission(
                antigen,
                policy=admission_policy,
                declared_sample_id=explicit_sample,
                target_attestations=target_attestations,
            )
        antigens[key] = antigen
        records_summary.append(
            {
                "candidate_id": key,
                "fusion_name": gene_name,
                "fusion_caller": caller,
                "gene_names": list(gene_names),
                "gene_ids": list(gene_ids),
                "transcript_ids": list(transcript_ids),
                "n_rna_alt_reads": reads,
                "n_rna_alt_fragments": frags,
                "sequence_length": len(amino_acids),
                "source_protein_completeness": completeness,
                "source_protein_offset": window_offset,
                "has_localized_junction": has_localized_junction,
                "attestation_status": antigen.tumor_specificity.status,
                "rationale_code": antigen.tumor_specificity.rationale_code,
            }
        )

    source_evidence = {
        evidence_id: {
            "schema": "vaxrank.fusion_input.v1",
            "fusion_format": resolved_format,
            "min_supporting_reads": min_supporting_reads,
            "padding_around_junction": padding_around_junction,
            "min_confidence": min_confidence,
            "candidate_count": len(antigens),
            "candidates": records_summary,
        }
    }
    return AntigenDataset(
        antigens,
        scope=resolved_scope,
        source_evidence=source_evidence,
    )


def antigens_from_fusions(
    source: Any,
    *,
    format: str | None = None,
    scope: InputScope | None = None,
    species: str = "",
    sample_name: str | None = None,
    min_supporting_reads: int | None = None,
    padding_around_junction: int | None = None,
    min_confidence: str | None = None,
    include_frameshifts: bool = True,
    gene_expression: Any = None,
    admission_policy: FusionAdmissionPolicy | None = None,
    target_attestations: Mapping[tuple[int, int], TumorSpecificityAttestation] | None = None,
) -> AntigenDataset:
    """Adapt RNA fusion calls into a native :class:`AntigenDataset` via Topiary.

    Format is auto-detected by :func:`topiary.detect_fusion_format` across
    Arriba, STAR-Fusion coding-effect, generic / pVACfuse / INTEGRATE TSVs,
    and Isovar fusion JSON / ``RNACandidateSet`` inputs.

    Parameters
    ----------
    source : str, pathlib.Path, pandas.DataFrame, Mapping, or iterable
        Fusion caller output file (plain or ``.gz``) or in-memory structure
        accepted by :func:`topiary.fragments_from_fusions`.
    format : {"arriba", "star_fusion", "generic", "isovar"}, optional
        Optional explicit format override; auto-detected when omitted.
    scope : InputScope, optional
        Patient / sample / reference scope for the resulting dataset.
    species : str, optional
        Host species name attached to each antigen when known.
    sample_name : str, optional
        Optional sample label attached to returned fragments.
    min_supporting_reads : int, optional
        Minimum supporting junction/spanning read count to retain a fusion.
    padding_around_junction : int, optional
        Optional amino-acid flank length retained on each side of the junction.
    min_confidence : {"low", "medium", "high"}, optional
        Optional minimum caller confidence tier.
    include_frameshifts : bool, default True
        Whether to retain out-of-frame / frameshift fusions.
    gene_expression : BulkGeneExpressionLookup, CohortProxyExpressionLookup, or dict, optional
        Optional whole-gene expression lookup forwarded to Topiary.
    admission_policy : FusionAdmissionPolicy, optional
        Optional explicit evidence policy separating overlap from admission.
    target_attestations : Mapping of (start, end) to TumorSpecificityAttestation, optional
        Optional per-target attestations for proteins carrying disjoint
        non-junction alterations alongside a fusion boundary.

    Returns
    -------
    AntigenDataset
    """
    return _antigens_from_fusions_impl(
        source,
        format=format,
        scope=scope,
        species=species,
        sample_name=sample_name,
        min_supporting_reads=min_supporting_reads,
        padding_around_junction=padding_around_junction,
        min_confidence=min_confidence,
        include_frameshifts=include_frameshifts,
        gene_expression=gene_expression,
        admission_policy=admission_policy,
        target_attestations=target_attestations,
    )


def load_fusion_input(
    path: str | Path,
    *,
    scope: InputScope | None = None,
    genome: Any = None,
    options: Mapping[str, Any] | None = None,
    gene_expression: Any = None,
) -> AntigenDataset:
    """Load an auto-detected fusion file for the shared Vaxrank CLI/manifest pipeline.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to an Arriba, STAR-Fusion, generic/pVACfuse/INTEGRATE TSV, or
        Isovar fusion JSON file.
    scope : InputScope, optional
        Declared patient/sample/reference scope.
    genome : pyensembl.Genome, optional
        Resolved host genome used to populate reference assembly and species
        when not already declared in *scope*.
    options : Mapping, optional
        Optional fusion filtering options (``min_supporting_reads``,
        ``padding_around_junction``, ``min_confidence``, ``include_frameshifts``).
    gene_expression : BulkGeneExpressionLookup, CohortProxyExpressionLookup, or dict, optional
        Optional whole-gene expression lookup attached to fusion fragments.

    Returns
    -------
    AntigenDataset
    """
    opts = dict(options or {})
    allowed = {
        "min_supporting_reads",
        "padding_around_junction",
        "min_confidence",
        "include_frameshifts",
    }
    unknown = set(opts) - allowed
    if unknown:
        raise ValueError(
            f"{path}: unknown fusion options: {', '.join(sorted(unknown))}"
        )

    from . import cells

    resolved_scope = scope or InputScope()
    if genome is not None and resolved_scope.reference_assembly is None:
        assembly = resolved_reference_assembly(genome)
        if assembly:
            resolved_scope = combine_scopes(
                resolved_scope,
                InputScope(reference_assembly=str(assembly)),
                str(path),
            )
    species = ""
    if genome is not None and getattr(genome, "species", None) is not None:
        species = str(getattr(genome.species, "latin_name", "") or "")

    include_frameshifts = cells.strict_boolean(
        opts.get("include_frameshifts", True),
        name="include_frameshifts",
    )

    return _antigens_from_fusions_impl(
        path,
        scope=resolved_scope,
        species=species,
        fallback_sample_id=_default_sample_id_from_path(path),
        min_supporting_reads=opts.get("min_supporting_reads"),
        padding_around_junction=opts.get("padding_around_junction"),
        min_confidence=opts.get("min_confidence"),
        include_frameshifts=include_frameshifts,
        gene_expression=gene_expression,
    )
