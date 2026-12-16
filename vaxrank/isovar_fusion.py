"""Adapt trusted Isovar fusion reconstructions via Topiary ProteinFragment."""

from dataclasses import dataclass, replace
import json

from serializable import DataclassSerializable

from .antigen_origin import origin_from_isovar
from .vaccine_antigen import (
    ANTIGEN_KIND_FUSION,
    ATTESTATION_HELD_OUT,
    AminoAcidInterval,
    TargetableMask,
    TumorSpecificityAttestation,
    VaccineAntigen,
)

_FUSION_STATUSES = frozenset({"translated", "ambiguous", "unresolved", "insufficient_support"})


@dataclass(frozen=True)
class IsovarFusionAntigens(DataclassSerializable):
    """All coding hypotheses plus the original, possibly unresolved result."""

    reconstruction: dict
    antigens: tuple[VaccineAntigen, ...]

    @property
    def admitted_antigens(self) -> tuple[VaccineAntigen, ...]:
        return tuple(a for a in self.antigens if a.tumor_specificity.admits_construct)


def _validate_fusion_invariants(result: dict) -> tuple[str, dict]:
    """Validate fusion status and CDS-start/junction consistency before admission."""
    status = result.get("status")
    if status not in _FUSION_STATUSES:
        raise ValueError("Unknown Isovar fusion reconstruction status")
    (path,) = result["paths"]
    (junction,) = path["junctions"]
    translations = path["translations"]
    if status == "translated" and (len(translations) != 1 or result.get("reasons")):
        raise ValueError("Translated Isovar result must have one unambiguous coding hypothesis")
    seq_len = len(path["sequence"])
    for protein in translations:
        start = protein["translation_start"]
        complete = protein["complete_5prime"]
        if (
            type(start) is not int
            or not 0 <= start < seq_len
            or type(complete) is not bool
            or protein["cds_start"] != (start if complete else None)
        ):
            raise ValueError("Inconsistent Isovar fusion CDS start")
        boundaries = protein["junction_in_translated_cds"]
        if (
            len(boundaries) != 2
            or boundaries != [b - start for b in junction["query_interval"]]
            or not 0 < boundaries[0] <= boundaries[1] < 3 * len(protein["amino_acids"])
        ):
            raise ValueError("Inconsistent Isovar fusion junction coordinates")
    return status, path


def fusion_antigens_from_isovar(result, *, tumor_specificity=None, gene_name="", species=""):
    """Adapt an Isovar fusion reconstruction through Topiary's ``ProteinFragment`` bridge.

    Delegates schema validation, sequence checksums, DNA translation, and
    split-codon junction interval calculation to ``isovar.candidates_from_result``
    and ``topiary.fragments_from_isovar``.

    Parameters
    ----------
    result : dict
        Trusted Isovar fusion output. The complete result is JSON-normalized
        into the return value and each antigen's source metadata so provenance
        survives downstream serialization.
    tumor_specificity : TumorSpecificityAttestation, optional
        Independent evidence for tumor specificity. RNA reconstruction alone
        does not establish this. Ambiguous or partial-5' hypotheses remain
        held out regardless of this attestation.
    gene_name, species : str
        Optional source labels; no identity is inferred from an event name.

    Returns
    -------
    IsovarFusionAntigens
        Every coding hypothesis, without ranking, and the original outcome.
        Unresolved results have no antigens, but keep their reasons/evidence.
    """
    from isovar import candidates_from_result
    from topiary import fragments_from_isovar

    payload = json.dumps(result, sort_keys=True)
    result = json.loads(payload)
    candidate_set = candidates_from_result(result)
    status, path = _validate_fusion_invariants(result)
    fragments = fragments_from_isovar(
        candidate_set,
        kinds=("fusion",),
        allow_partial=True,
        allow_ambiguous=True,
    )
    if tumor_specificity is None:
        tumor_specificity = TumorSpecificityAttestation(
            status=ATTESTATION_HELD_OUT,
            evidence_kind="missing_tumor_specificity",
            evidence_source="Isovar RNA reconstruction",
            rationale_code="rna_is_not_tumor_specificity",
            requires_review=True,
        )

    antigens = []
    for index, fragment in enumerate(fragments):
        annotations = fragment.annotations or {}
        origin_meta = annotations.get("isovar_origin") or {}
        complete_5prime = annotations.get("isovar_starts_at_reference_start") is True
        attestation = tumor_specificity
        if status != "translated" or not complete_5prime:
            attestation = replace(
                attestation,
                status=ATTESTATION_HELD_OUT,
                rationale_code="isovar_" + (status if status != "translated" else "partial_cds"),
                requires_review=True,
                override_reason="",
            )
        origin = origin_from_isovar(
            result,
            "fusion",
            {
                "junctions": origin_meta.get("junctions", path["junctions"]),
                "coding_start": origin_meta.get("coding_start"),
            },
        )
        transcript_ids = tuple(
            sorted(
                set(annotations.get("supporting_reference_transcripts") or ())
                | set(path.get("compatible_transcripts", {}).get("acceptor", ()))
            )
        )
        intervals = tuple(
            AminoAcidInterval(int(start), int(end))
            for start, end in (fragment.target_intervals or ())
        )
        antigens.append(
            VaccineAntigen(
                kind=ANTIGEN_KIND_FUSION,
                amino_acids=fragment.sequence,
                origin=origin,
                targetable_mask=TargetableMask(intervals),
                tumor_specificity=attestation,
                gene_name=gene_name,
                species=species,
                transcript_ids=transcript_ids,
                source_identifier=f"{result['event_id']}:hypothesis:{index + 1}",
                source_metadata=(
                    ("topiary_fragment_id", str(fragment.fragment_id)),
                    ("topiary_source_type", str(fragment.source_type)),
                    ("isovar_fusion_result", payload),
                    ("isovar_translation_index", str(index)),
                    ("requested_tumor_specificity", tumor_specificity.to_json()),
                ),
            )
        )
    return IsovarFusionAntigens(reconstruction=result, antigens=tuple(antigens))
