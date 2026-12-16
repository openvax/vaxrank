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

from collections.abc import Mapping
from hashlib import sha256
import json
from pathlib import Path
from typing import Any

from .antigen_input import AntigenDataset
from .antigen_origin import AntigenOrigin
from .file_digest import file_sha256
from .input_scope import InputScope, combine_scopes, resolved_reference_assembly
from .vaccine_antigen import (
    AminoAcidInterval,
    TargetableMask,
    TumorSpecificityAttestation,
    TumorSpecificityEvidence,
    VaccineAntigen,
)


def _json(value: Any) -> str:
    return json.dumps(value, sort_keys=True, allow_nan=False)


def _clean_text(value: Any) -> str:
    if value is None:
        return ""
    text = str(value).strip()
    return "" if text.lower() in ("nan", "none", ".") else text


def _fusion_gene_ids(fragment: Any) -> tuple[str, ...]:
    annotations = getattr(fragment, "annotations", None) or {}
    raw = [
        _clean_text(annotations.get("fusion_gene_id1")),
        _clean_text(annotations.get("fusion_gene_id2")),
        _clean_text(getattr(fragment, "gene_id", None)),
    ]
    return tuple(dict.fromkeys(v for v in raw if v))


def _fusion_transcript_ids(fragment: Any) -> tuple[str, ...]:
    annotations = getattr(fragment, "annotations", None) or {}
    raw = [
        _clean_text(annotations.get("fusion_transcript_id1")),
        _clean_text(annotations.get("fusion_transcript_id2")),
        _clean_text(getattr(fragment, "transcript_id", None)),
    ]
    return tuple(dict.fromkeys(v for v in raw if v))


def _fusion_gene_name(fragment: Any) -> str:
    annotations = getattr(fragment, "annotations", None) or {}
    fusion_name = _clean_text(annotations.get("fusion_name")) or _clean_text(
        getattr(fragment, "gene", None)
    )
    if fusion_name:
        return fusion_name
    g1 = _clean_text(annotations.get("fusion_gene1"))
    g2 = _clean_text(annotations.get("fusion_gene2"))
    if g1 and g2:
        return f"{g1}--{g2}"
    return g1 or g2


def _fusion_metadata(fragment: Any, *, fusion_format: str, evidence_id: str) -> tuple[tuple[str, str], ...]:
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
        "fusion_breakpoint1",
        "fusion_breakpoint2",
        "fusion_reading_frame",
        "fusion_confidence",
    ):
        value = _clean_text(annotations.get(key))
        if value:
            items.append((key, value))
    junction_pos = annotations.get("fusion_junction_position")
    if junction_pos is not None:
        items.append(("fusion_junction_position", str(int(junction_pos))))
    reads = getattr(fragment, "n_rna_alt_reads_supporting_protein_sequence", None)
    frags = getattr(fragment, "n_rna_alt_fragments_supporting_protein_sequence", None)
    if reads is not None:
        items.append(("n_rna_alt_reads", str(int(reads))))
    if frags is not None:
        items.append(("n_rna_alt_fragments", str(int(frags))))
    gene_expr = getattr(fragment, "gene_expression", None)
    if gene_expr is not None:
        items.append(("gene_expression_tpm", f"{float(gene_expr):.6g}"))
    return tuple(items)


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

    Returns
    -------
    AntigenDataset
    """
    from topiary import detect_fusion_format, fragments_from_fusions

    detected_format = format
    if detected_format is None and isinstance(source, (str, Path)):
        detected_format = detect_fusion_format(source)
    fragments = fragments_from_fusions(
        source,
        format=detected_format,
        sample_name=sample_name or (scope.sample_id if scope and scope.sample_id else None),
        min_supporting_reads=min_supporting_reads,
        padding_around_junction=padding_around_junction,
        min_confidence=min_confidence,
        include_frameshifts=include_frameshifts,
        gene_expression=gene_expression,
    )
    resolved_format = detected_format or "fusion"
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
        intervals = tuple(
            AminoAcidInterval(int(start), int(end))
            for start, end in (fragment.target_intervals or ())
        )
        if not intervals:
            continue
        annotations = getattr(fragment, "annotations", None) or {}
        caller = _clean_text(annotations.get("fusion_caller")) or resolved_format
        reads = getattr(fragment, "n_rna_alt_reads_supporting_protein_sequence", None)
        frags = getattr(fragment, "n_rna_alt_fragments_supporting_protein_sequence", None)
        support_count = frags if frags is not None else reads
        evidence_records = (
            TumorSpecificityEvidence(
                evidence_kind="rna_fusion_junction",
                evidence_source=f"topiary.fragments_from_fusions:{caller}",
                sample_id=str(getattr(fragment, "sample_name", None) or (scope.sample_id if scope and scope.sample_id else "")),
                patient_specific=True,
                passed=True,
                numeric_value=float(support_count) if support_count is not None else None,
                unit="supporting_reads" if support_count is not None else "",
            ),
        )
        attestation = TumorSpecificityAttestation(
            status="admitted",
            evidence_kind="rna_fusion_junction",
            evidence_source=f"topiary.fragments_from_fusions:{caller}",
            patient_specific=True,
            rationale_code="somatic_rna_fusion_junction",
            evidence_records=evidence_records,
        )
        gene_ids = _fusion_gene_ids(fragment)
        transcript_ids = _fusion_transcript_ids(fragment)
        antigens[key] = VaccineAntigen(
            kind="fusion",
            amino_acids=str(fragment.sequence),
            origin=AntigenOrigin(rna_product="fusion"),
            targetable_mask=TargetableMask(intervals),
            tumor_specificity=attestation,
            gene_name=_fusion_gene_name(fragment),
            gene_id=gene_ids[0] if len(gene_ids) == 1 else "",
            transcript_ids=transcript_ids,
            species=species,
            source_identifier=key,
            source_protein_completeness="complete",
            source_metadata=_fusion_metadata(
                fragment, fusion_format=resolved_format, evidence_id=evidence_id
            ),
        )
        records_summary.append(
            {
                "candidate_id": key,
                "fusion_name": _fusion_gene_name(fragment),
                "fusion_caller": caller,
                "n_rna_alt_reads": int(reads) if reads is not None else None,
                "n_rna_alt_fragments": int(frags) if frags is not None else None,
                "sequence_length": len(fragment.sequence),
            }
        )

    resolved_scope = scope or InputScope()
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

    resolved_scope = scope or InputScope()
    if resolved_scope.sample_id is None:
        resolved_scope = combine_scopes(
            resolved_scope,
            InputScope(sample_id=Path(path).stem),
            str(path),
        )
    if genome is not None and resolved_scope.reference_assembly is None:
        resolved_scope = combine_scopes(
            resolved_scope,
            InputScope(reference_assembly=str(resolved_reference_assembly(genome))),
            str(path),
        )
    species = ""
    if genome is not None and getattr(genome, "species", None) is not None:
        species = str(getattr(genome.species, "latin_name", "") or "")

    return antigens_from_fusions(
        path,
        scope=resolved_scope,
        species=species,
        min_supporting_reads=opts.get("min_supporting_reads"),
        padding_around_junction=opts.get("padding_around_junction"),
        min_confidence=opts.get("min_confidence"),
        include_frameshifts=bool(opts.get("include_frameshifts", True)),
        gene_expression=gene_expression,
    )
