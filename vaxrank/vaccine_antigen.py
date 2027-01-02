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

"""Source-agnostic antigen targetability and exact-self result types."""

import hashlib
import math
from dataclasses import dataclass, field, replace
from typing import Any, Optional

from serializable import DataclassSerializable

from .amino_acids import validate_amino_acid_sequence
from .antigen_origin import AntigenOrigin, CodingReference, VariantOrigin
from .file_digest import is_sha256_digest
from .identifiers import clean_gene_name, normalize_ensembl_gene_id
from .normal_observations import MatchedNormalObservation, validate_normal_observations
from .rna_support import RNAFeatureEvidence, validate_rna_support, slice_rna_support


from .config.defaults import (
    ANTIGEN_KIND_CTA as ANTIGEN_KIND_CTA,
    ANTIGEN_KIND_ERV as ANTIGEN_KIND_ERV,
    ANTIGEN_KIND_FUSION as ANTIGEN_KIND_FUSION,
    ANTIGEN_KIND_ISOFORM as ANTIGEN_KIND_ISOFORM,
    ANTIGEN_KIND_MUTATION as ANTIGEN_KIND_MUTATION,
    ANTIGEN_KIND_SPLICE as ANTIGEN_KIND_SPLICE,
    ANTIGEN_KIND_SV as ANTIGEN_KIND_SV,
    ANTIGEN_KIND_VIRAL as ANTIGEN_KIND_VIRAL,
    ANTIGEN_KINDS as ANTIGEN_KINDS,
)

ATTESTATION_ADMITTED = "admitted"
ATTESTATION_HELD_OUT = "held_out"
ATTESTATION_OVERRIDDEN = "overridden"
# These source categories need an affirmative decision about the specific
# locus or junction. A source label or a count alone cannot supply one.
REQUIRED_SOURCE_EVIDENCE = {
    ANTIGEN_KIND_ERV: ("tumor_specific_expression",),
    ANTIGEN_KIND_SPLICE: ("tumor_specific_expression", "splice_cause"),
}
ATTESTATION_STATUSES = frozenset({
    ATTESTATION_ADMITTED,
    ATTESTATION_HELD_OUT,
    ATTESTATION_OVERRIDDEN,
})

SOURCE_PROTEIN_COMPLETE = "complete"
SOURCE_PROTEIN_PARTIAL = "partial"
SOURCE_PROTEIN_UNASSESSED = "unassessed"
SOURCE_PROTEIN_COMPLETENESS_VALUES = frozenset({
    SOURCE_PROTEIN_COMPLETE,
    SOURCE_PROTEIN_PARTIAL,
    SOURCE_PROTEIN_UNASSESSED,
})
@dataclass(frozen=True)
class AminoAcidInterval(DataclassSerializable):
    """Zero-based, half-open targetable interval.

    ``start == end`` is allowed for deletion junctions and retains the
    historical ``MutantProteinFragment.interval_overlaps_mutation`` behavior.
    """

    start: int
    end: int

    def __post_init__(self):
        if self.start < 0:
            raise ValueError("Amino-acid interval start must be non-negative")
        if self.end < self.start:
            raise ValueError("Amino-acid interval end must not precede start")

    def overlaps(self, start: int, end: int) -> bool:
        if start < 0 or end < start:
            raise ValueError("Query interval must be a valid half-open interval")
        return start < self.end and end > self.start


@dataclass(frozen=True)
class TargetableMask(DataclassSerializable):
    """Explicit amino-acid regions carrying tumor-targetable content."""

    intervals: tuple[AminoAcidInterval, ...] = field(default_factory=tuple)

    def __post_init__(self):
        intervals = tuple(self.intervals)
        if intervals != self.intervals:
            object.__setattr__(self, "intervals", intervals)
        sorted_intervals = tuple(sorted(
            intervals,
            key=lambda interval: (interval.start, interval.end),
        ))
        if sorted_intervals != intervals:
            raise ValueError("Targetable intervals must be sorted")
        for previous, current in zip(intervals, intervals[1:]):
            if current.start < previous.end:
                raise ValueError("Targetable intervals must not overlap")

    def overlaps(self, start: int, end: int) -> bool:
        return any(interval.overlaps(start, end) for interval in self.intervals)

    def validate_for_sequence(self, amino_acids: str) -> None:
        sequence_length = len(amino_acids)
        for interval in self.intervals:
            if interval.end > sequence_length:
                raise ValueError(
                    "Targetable interval extends beyond antigen amino-acid sequence"
                )

    def sliced(self, start: int, end: int) -> "TargetableMask":
        """Clip targetable intervals to a sequence slice and rebase them."""
        if start < 0 or end < start:
            raise ValueError("Sequence slice must be a valid half-open interval")
        intervals = []
        for interval in self.intervals:
            if not interval.overlaps(start, end):
                continue
            clipped_start = max(interval.start, start) - start
            clipped_end = min(interval.end, end) - start
            intervals.append(AminoAcidInterval(clipped_start, clipped_end))
        return TargetableMask(tuple(intervals))


def is_boolean_scalar(value) -> bool:
    """Return True for Python ``bool`` and array/table scalar boolean types."""
    if isinstance(value, bool):
        return True
    value_type = type(value)
    return (
        value_type.__name__ in {"bool", "bool_", "BooleanScalar"}
        and value_type.__module__.split(".", 1)[0] in {"numpy", "pyarrow"}
    )


@dataclass(frozen=True)
class TumorSpecificityEvidence(DataclassSerializable):
    """One machine-readable input to a tumor-specificity attestation."""

    evidence_kind: str
    evidence_source: str
    evidence_version: str = ""
    subject_id: str = ""
    sample_id: str = ""
    patient_specific: bool = False
    passed: Optional[bool] = None
    numeric_value: Optional[float] = None
    unit: str = ""
    threshold: Optional[float] = None
    details: tuple[tuple[str, str], ...] = field(default_factory=tuple)

    def __post_init__(self):
        if not self.evidence_kind or not self.evidence_source:
            raise ValueError("Tumor-specificity evidence kind and source are required")
        for label in ("numeric_value", "threshold"):
            value = getattr(self, label)
            if value is not None:
                if is_boolean_scalar(value):
                    raise ValueError(f"Tumor-specificity {label} must be numeric, not boolean")
                if not math.isfinite(value):
                    raise ValueError(f"Tumor-specificity {label} must be finite")
        if (self.numeric_value is not None or self.threshold is not None) and not self.unit:
            raise ValueError("Quantitative tumor-specificity evidence requires units")
        details = tuple(sorted({
            (str(name), str(value)) for name, value in self.details
            if str(name)
        }))
        object.__setattr__(self, "details", details)


@dataclass(frozen=True)
class TumorSpecificityAttestation(DataclassSerializable):
    """Evidence-bearing decision about construct admission."""

    status: str
    evidence_kind: str
    evidence_source: str
    evidence_version: str = ""
    patient_specific: bool = False
    rationale_code: str = ""
    requires_review: bool = False
    override_reason: str = ""
    evidence_records: tuple[TumorSpecificityEvidence, ...] = field(
        default_factory=tuple
    )

    def __post_init__(self):
        if self.status not in ATTESTATION_STATUSES:
            raise ValueError(
                f"Unknown tumor-specificity status {self.status!r}; "
                f"expected one of {sorted(ATTESTATION_STATUSES)}"
            )
        if not self.evidence_kind or not self.evidence_source:
            raise ValueError("Tumor-specificity evidence kind and source are required")
        if self.status == ATTESTATION_OVERRIDDEN and not self.override_reason:
            raise ValueError("An overridden attestation requires an override reason")
        records = tuple(self.evidence_records)
        if records and self.patient_specific != any(
            record.patient_specific for record in records
        ):
            raise ValueError(
                "Attestation patient-specific flag disagrees with evidence records"
            )
        object.__setattr__(self, "evidence_records", records)

    @property
    def admits_construct(self) -> bool:
        return self.status in {ATTESTATION_ADMITTED, ATTESTATION_OVERRIDDEN}

    def evidence_gap(self, required: dict[str, str], sample_id: str | None = None) -> str:
        """Return the first reason the source lacks a required decision.

        Parameters
        ----------
        required : dict of str to str
            Map each required decision to the exact subject under review.
        sample_id : str, optional
            Declared sample for the input, when known.

        Returns
        -------
        str
            Empty on success. Missing and negative evidence remain distinct.
        """
        from .cells import missing

        samples = set() if missing(sample_id) else {sample_id}
        for kind, subject_id in required.items():
            if missing(subject_id):
                return "missing_source_identifier"
            records = [r for r in self.evidence_records
                       if r.evidence_kind == kind and r.subject_id == subject_id]
            if any(r.passed is False for r in records):
                return "failed_" + kind
            support = [r for r in records if r.passed is True and r.patient_specific is True
                       and not missing(r.evidence_source) and not missing(r.evidence_version)]
            if not support:
                return "missing_" + kind
            samples.update(r.sample_id for r in support if not missing(r.sample_id))
        return "conflicting_evidence_samples" if len(samples) > 1 else ""


@dataclass(frozen=True)
class SelfReferenceSource(DataclassSerializable):
    """One annotated sequence source, not proof of expression/presentation.

    Biotype preserves distinctions such as predicted NMD and reference LoF.
    An empty value denotes missing annotation, including older saved sources.
    """

    gene_id: str
    transcript_id: str = ""
    protein_id: str = ""
    gene_name: str = ""
    species: str = ""
    transcript_biotype: str = ""
    orf_id: str = ""
    reference_entry: str = ""
    reference_occurrence: int | None = None

    def __post_init__(self):
        if not self.gene_id:
            raise ValueError("Self-reference source requires a gene ID")
        if self.reference_occurrence is not None and (
                type(self.reference_occurrence) is not int or self.reference_occurrence < 0
                or not self.reference_entry):
            raise ValueError('Self-reference occurrence requires an entry and nonnegative index')
        object.__setattr__(
            self, "gene_id", normalize_ensembl_gene_id(self.gene_id)
        )


@dataclass(frozen=True)
class SelfReferenceMatch(DataclassSerializable):
    """Antigen-aware exact-self classification for one peptide.

    ``source_provenance_complete`` explicitly distinguishes the transitional
    set-membership index from the later provenance-complete index. Missing
    provenance is never represented as evidence that no source exists.
    """

    peptide: str
    occurs: bool
    antigen_kind: str
    excluded_gene_ids: tuple[str, ...] = field(default_factory=tuple)
    sources: tuple[SelfReferenceSource, ...] = field(default_factory=tuple)
    source_provenance_complete: bool = False
    genome_release: str = ""
    reference_sha256: str = ""

    def __post_init__(self):
        if self.antigen_kind not in ANTIGEN_KINDS:
            raise ValueError(f"Unknown antigen kind {self.antigen_kind!r}")
        validate_amino_acid_sequence(self.peptide, "Self-reference peptide")
        excluded_gene_ids = tuple(sorted({
            normalize_ensembl_gene_id(gene_id)
            for gene_id in self.excluded_gene_ids
        }))
        sources = tuple(self.sources)
        object.__setattr__(self, "excluded_gene_ids", excluded_gene_ids)
        object.__setattr__(self, "sources", sources)
        if sources and not self.occurs:
            raise ValueError("A non-occurring self match cannot have match sources")
        if self.source_provenance_complete and self.occurs != bool(sources):
            raise ValueError(
                "A provenance-complete match must agree with its source list"
            )
        excluded = set(excluded_gene_ids)
        if any(source.gene_id in excluded and not (self.reference_sha256 and source.orf_id)
               for source in sources):
            raise ValueError("Self-match sources cannot include excluded genes")


@dataclass(frozen=True)
class VaccineAntigen(DataclassSerializable):
    """Source-agnostic antigen content, targetability, and admission evidence."""

    kind: str
    amino_acids: str
    targetable_mask: TargetableMask
    tumor_specificity: TumorSpecificityAttestation
    self_reference_excluded_gene_ids: tuple[str, ...] = field(default_factory=tuple)
    gene_name: str = ""
    gene_id: str = ""
    transcript_ids: tuple[str, ...] = field(default_factory=tuple)
    protein_ids: tuple[str, ...] = field(default_factory=tuple)
    species: str = ""
    source_identifier: str = ""
    source_metadata: tuple[tuple[str, str], ...] = field(default_factory=tuple)
    rna_support: tuple[RNAFeatureEvidence, ...] = field(default_factory=tuple)
    source_protein_offset: int = 0
    origin: AntigenOrigin | None = None
    source_protein_completeness: str = SOURCE_PROTEIN_UNASSESSED
    source_protein_sha256: str = ""
    source_protein_length: Optional[int] = None
    normal_observations: tuple[MatchedNormalObservation, ...] = field(default_factory=tuple)

    def __post_init__(self):
        normalized = next((kind for kind in ANTIGEN_KINDS if kind.lower() == self.kind.lower()), self.kind)
        object.__setattr__(self, 'kind', normalized)
        if isinstance(self.gene_name, str) and (
            ";" in self.gene_name or self.gene_name != self.gene_name.strip()
        ):
            object.__setattr__(self, "gene_name", clean_gene_name(self.gene_name))
        object.__setattr__(
            self, "normal_observations", validate_normal_observations(self.normal_observations)
        )
        if self.origin is not None and not isinstance(self.origin, AntigenOrigin):
            raise TypeError('Antigen origin must be an AntigenOrigin record')
        if type(self.source_protein_offset) is not int or self.source_protein_offset < 0:
            raise ValueError('Source protein offset must be a nonnegative integer')
        if self.source_protein_completeness not in SOURCE_PROTEIN_COMPLETENESS_VALUES:
            raise ValueError(
                f"Unknown source_protein_completeness {self.source_protein_completeness!r}; "
                f"expected one of {sorted(SOURCE_PROTEIN_COMPLETENESS_VALUES)}"
            )
        object.__setattr__(self, "rna_support", validate_rna_support(self.rna_support, len(self.amino_acids)))
        if self.kind not in ANTIGEN_KINDS:
            raise ValueError(
                f"Unknown antigen kind {self.kind!r}; expected one of "
                f"{sorted(ANTIGEN_KINDS)}"
            )
        validate_amino_acid_sequence(self.amino_acids, "Vaccine antigen")
        if self.source_protein_completeness == SOURCE_PROTEIN_COMPLETE:
            if not self.source_protein_sha256 and self.source_protein_length is None:
                if self.source_protein_offset != 0:
                    raise ValueError(
                        "Complete source protein at nonzero offset requires explicit "
                        "source_protein_sha256 and source_protein_length"
                    )
                digest = hashlib.sha256(self.amino_acids.encode("ascii")).hexdigest()
                object.__setattr__(self, "source_protein_sha256", digest)
                object.__setattr__(self, "source_protein_length", len(self.amino_acids))
            else:
                if not is_sha256_digest(self.source_protein_sha256):
                    raise ValueError("Complete source protein requires a SHA-256 digest")
                if (
                    type(self.source_protein_length) is not int
                    or self.source_protein_length < self.source_protein_offset + len(self.amino_acids)
                ):
                    raise ValueError(
                        "Complete source protein length must be an integer covering the window"
                    )
        elif self.source_protein_sha256 or self.source_protein_length is not None:
            raise ValueError(
                "Only complete source proteins carry source_protein_sha256 and source_protein_length"
            )
        self.targetable_mask.validate_for_sequence(self.amino_acids)
        excluded_gene_ids = tuple(sorted({
            normalize_ensembl_gene_id(gene_id)
            for gene_id in self.self_reference_excluded_gene_ids
        }))
        object.__setattr__(
            self, "self_reference_excluded_gene_ids", excluded_gene_ids
        )
        if self.gene_id:
            object.__setattr__(
                self, "gene_id", normalize_ensembl_gene_id(self.gene_id)
            )
        object.__setattr__(self, "transcript_ids", tuple(self.transcript_ids))
        object.__setattr__(self, "protein_ids", tuple(self.protein_ids))
        source_metadata = tuple(sorted({
            (str(name), str(value))
            for name, value in self.source_metadata
            if str(name) and str(value)
        }))
        object.__setattr__(self, "source_metadata", source_metadata)
        decision = self.tumor_specificity
        required = dict.fromkeys(REQUIRED_SOURCE_EVIDENCE.get(self.kind, ()), self.source_identifier)
        if required and decision.admits_construct:
            reason = decision.evidence_gap(required)
            if not reason and self.kind == ANTIGEN_KIND_ERV and (
                not self.targetable_mask.intervals or
                any(i.start == i.end for i in self.targetable_mask.intervals)
            ):
                reason = "missing_targetable_region"
            if not reason and self.kind == ANTIGEN_KIND_SPLICE and not self.targets_junction():
                reason = "unsupported_splice_target"
            if reason:
                decision = replace(decision, status=ATTESTATION_HELD_OUT,
                                   requires_review=True, rationale_code=reason)
                object.__setattr__(self, "tumor_specificity", decision)
        if decision.admits_construct and not self.targetable_mask.intervals:
            raise ValueError("An admitted antigen requires targetable content")
        if required and excluded_gene_ids:
            # Expression of a locus does not authorize removing an entire
            # overlapping host gene. Require explicit evidence for that gene.
            if not decision.admits_construct:
                object.__setattr__(self, "self_reference_excluded_gene_ids", ())
            elif (excluded_gene_ids != (self.gene_id,) or decision.evidence_gap(
                    {**required, "self_reference_exclusion": self.gene_id})):
                raise ValueError("Self-reference exclusion requires evidence for the source gene")

    def validate_evidence_sample(self, sample_id: str | None) -> None:
        """Check admission evidence against an explicitly declared sample.

        Parameters
        ----------
        sample_id : str, optional
            Sample declared by the input file or manifest.

        Raises
        ------
        ValueError
            If the admitted source relies on another sample's evidence.
        """
        if not sample_id or not self.tumor_specificity.admits_construct:
            return
        kinds = REQUIRED_SOURCE_EVIDENCE.get(self.kind)
        if not kinds:
            return
        required = dict.fromkeys(kinds, self.source_identifier)
        if self.self_reference_excluded_gene_ids:
            required["self_reference_exclusion"] = self.gene_id
        if self.tumor_specificity.evidence_gap(required, sample_id):
            raise ValueError(f"{self.kind} {self.source_identifier!r} evidence conflicts with the declared sample_id")

    def targets_junction(self) -> bool:
        """Check that one recorded junction supports the whole target mask.

        Returns
        -------
        bool
            True when every target maps to a recorded junction interval
            in full protein coordinates, including zero-width boundaries.
        """
        if not self.origin or self.origin.rna_product not in ("", "splice"):
            return False
        offset = self.source_protein_offset
        targets = set()
        for interval in self.targetable_mask.intervals:
            if interval.end - interval.start > 1 or not interval.overlaps(0, len(self.amino_acids)):
                return False
            targets.add((offset + interval.start, offset + interval.end))
        return bool(targets) and any(targets.issubset(j.protein_intervals) for j in self.origin.junctions)

    def interval_is_targetable(self, start: int, end: int) -> bool:
        return self.targetable_mask.overlaps(start, end)

    def targetable_span(self) -> AminoAcidInterval:
        """Smallest contiguous interval containing all targetable residues."""
        intervals = self.targetable_mask.intervals
        if not intervals:
            raise ValueError("Vaccine antigen has no targetable content")
        return AminoAcidInterval(intervals[0].start, intervals[-1].end)

    def sliced(self, start: int, end: int) -> "VaccineAntigen":
        """Return a peptide-window antigen with target coordinates rebased."""
        if start < 0 or end > len(self.amino_acids) or end <= start:
            raise ValueError("Antigen slice must be non-empty and in bounds")
        targetable_mask = self.targetable_mask.sliced(start, end)
        if self.tumor_specificity.admits_construct and not targetable_mask.intervals:
            raise ValueError("Antigen slice does not overlap targetable content")
        return VaccineAntigen(
            kind=self.kind,
            amino_acids=self.amino_acids[start:end],
            targetable_mask=targetable_mask,
            tumor_specificity=self.tumor_specificity,
            self_reference_excluded_gene_ids=self.self_reference_excluded_gene_ids,
            gene_name=self.gene_name,
            gene_id=self.gene_id,
            transcript_ids=self.transcript_ids,
            protein_ids=self.protein_ids,
            species=self.species,
            source_identifier=self.source_identifier,
            source_metadata=self.source_metadata,
            rna_support=slice_rna_support(self.rna_support, start, end),
            source_protein_offset=self.source_protein_offset + start,
            origin=self.origin,
            source_protein_completeness=self.source_protein_completeness,
            source_protein_sha256=self.source_protein_sha256,
            source_protein_length=self.source_protein_length,
            normal_observations=self.normal_observations,
        )

    @classmethod
    def from_assembled_mutation_sequence(
            cls,
            amino_acids: str,
            targetable_intervals: tuple[AminoAcidInterval, ...],
            tumor_specificity: TumorSpecificityAttestation,
            gene_name: str = "",
            gene_id: str = "",
            transcript_ids: tuple[str, ...] = (),
            protein_ids: tuple[str, ...] = (),
            species: str = "",
            source_identifier: str = "",
            source_metadata: tuple[tuple[str, str], ...] = (),
            source_protein_completeness: str = SOURCE_PROTEIN_UNASSESSED,
    ) -> "VaccineAntigen":
        """Represent a sample-specific RNA translation of mutation(s).

        This constructor is for compound, phased, or otherwise assembled
        mutation products whose protein coordinates cannot be represented by
        one Varcode effect. It intentionally carries no inferred wild-type
        comparator; callers must provide the translated sequence and every
        targetable amino-acid interval explicitly.
        """
        return cls(
            kind=ANTIGEN_KIND_MUTATION,
            amino_acids=amino_acids,
            targetable_mask=TargetableMask(tuple(targetable_intervals)),
            tumor_specificity=tumor_specificity,
            gene_name=gene_name,
            gene_id=gene_id,
            transcript_ids=transcript_ids,
            protein_ids=protein_ids,
            species=species,
            source_identifier=source_identifier,
            source_metadata=source_metadata,
            source_protein_completeness=source_protein_completeness,
        )

    @property
    def display_identifier(self) -> str:
        """Best stable source identifier for reports and construct labels."""
        identifiers = (
            (self.source_identifier,)
            + self.protein_ids
            + self.transcript_ids
            + ((self.gene_id,) if self.gene_id else ())
        )
        return next((value for value in identifiers if value), self.kind)

    @property
    def display_gene_name(self) -> str:
        """Best available gene label for reports and construct labels."""
        return self.gene_name or self.gene_id or "unknown"

    @classmethod
    def from_fusion_sequence(
            cls,
            amino_acids: str,
            junction_offset: int,
            tumor_specificity: TumorSpecificityAttestation,
            gene_name: str = "",
            transcript_ids: tuple[str, ...] = (),
            species: str = "",
            source_identifier: str = "",
            source_metadata: tuple[tuple[str, str], ...] = (),
            source_protein_completeness: str = SOURCE_PROTEIN_UNASSESSED,
    ) -> "VaccineAntigen":
        """Represent an assembled fusion translation and its exact junction.

        ``junction_offset`` is the zero-based boundary between the last amino
        acid from the left partner and the first amino acid from the right
        partner. A zero-width target interval makes an epitope targetable only
        when it contains residues from both sides of that boundary.
        """
        if not isinstance(junction_offset, int):
            raise TypeError("Fusion junction offset must be an integer")
        if junction_offset <= 0 or junction_offset >= len(amino_acids):
            raise ValueError(
                "Fusion junction offset must have amino acids on both sides"
            )
        metadata = tuple(source_metadata) + (
            ("junction_offset_aa", str(junction_offset)),
        )
        return cls(
            kind=ANTIGEN_KIND_FUSION,
            origin=AntigenOrigin(rna_product="fusion"),
            amino_acids=amino_acids,
            targetable_mask=TargetableMask((AminoAcidInterval(
                junction_offset, junction_offset,
            ),)),
            tumor_specificity=tumor_specificity,
            gene_name=gene_name,
            transcript_ids=transcript_ids,
            species=species,
            source_identifier=source_identifier,
            source_metadata=metadata,
            source_protein_completeness=source_protein_completeness,
        )

    @classmethod
    def from_mutant_protein_fragment(cls, fragment: Any) -> "VaccineAntigen":
        """Represent a legacy mutation fragment without changing its policy."""
        from varcode import StructuralVariant, Variant
        transcripts = tuple(
            getattr(fragment, "supporting_reference_transcripts", ()) or ()
        )
        gene_ids = tuple(sorted({
            normalize_ensembl_gene_id(getattr(transcript, "gene_id", ""))
            for transcript in transcripts
            if getattr(transcript, "gene_id", "")
        }))
        transcript_ids = tuple(sorted({
            str(getattr(transcript, "transcript_id", ""))
            for transcript in transcripts
            if getattr(transcript, "transcript_id", "")
        }))
        protein_ids = getattr(fragment, "supporting_reference_protein_ids", None)
        if protein_ids is None:
            protein_ids = tuple(sorted({
                str(getattr(transcript, "protein_id", ""))
                for transcript in transcripts
                if getattr(transcript, "protein_id", "")
            }))
        variant = getattr(fragment, "variant", None)
        source_identifier = str(
            getattr(variant, "short_description", "") or variant or ""
        )
        proxy_meta = ()
        proxy_code = getattr(fragment, "proxy_expression_cancer_code", "") or ""
        proxy_tpm = getattr(fragment, "proxy_expression_tpm", None)
        if proxy_code or proxy_tpm is not None:
            entries = []
            if proxy_code:
                entries.append(("proxy_expression_cancer_code", str(proxy_code)))
            if proxy_tpm is not None:
                entries.append(("proxy_expression_tpm", f"{float(proxy_tpm):.4f}"))
            proxy_source = getattr(fragment, "proxy_expression_source", "") or ""
            if proxy_source:
                entries.append(("proxy_expression_source", str(proxy_source)))
            proxy_meta = tuple(entries)
        return cls(
            kind=ANTIGEN_KIND_SV if isinstance(variant, StructuralVariant) else ANTIGEN_KIND_MUTATION,
            origin=AntigenOrigin(variants=(VariantOrigin.from_variant(variant),) if isinstance(variant, Variant) else (),
                coding_references=tuple(CodingReference(kind="annotated", source_transcript_id=t)
                                        for t in transcript_ids)),
            amino_acids=fragment.amino_acids,
            targetable_mask=TargetableMask((AminoAcidInterval(
                fragment.mutant_amino_acid_start_offset,
                fragment.mutant_amino_acid_end_offset,
            ),)),
            tumor_specificity=TumorSpecificityAttestation(
                status=ATTESTATION_ADMITTED,
                evidence_kind="somatic_variant",
                evidence_source="vaxrank mutation input",
                patient_specific=True,
                rationale_code="legacy_mutation_admission",
            ),
            gene_name=str(getattr(fragment, "gene_name", "") or ""),
            gene_id=gene_ids[0] if len(gene_ids) == 1 else "",
            transcript_ids=transcript_ids,
            protein_ids=protein_ids,
            source_identifier=source_identifier,
            source_metadata=proxy_meta,
            rna_support=getattr(fragment, "rna_support", ()),
        )

    def self_reference_match(
        self,
        peptide: str,
        occurs: bool,
        *,
        genome_release: str = "",
    ) -> SelfReferenceMatch:
        """Build an explicit membership-only result for current indexes."""
        return SelfReferenceMatch(
            peptide=peptide,
            occurs=occurs,
            antigen_kind=self.kind,
            excluded_gene_ids=self.self_reference_excluded_gene_ids,
            source_provenance_complete=False,
            genome_release=genome_release,
        )

    def to_protein_fragment(
        self,
        fragment_id: str | None = None,
        *,
        sample_name: str | None = None,
        protein_fragment: Any = None,
        window_scope: str | None = None,
        context_source: str | None = None,
    ) -> Any:
        """Project this antigen onto a Topiary :class:`~topiary.ProteinFragment`.

        Preserves sample, variant, effect, transcript, ORF, target-interval,
        RNA-support, and window-scope identity across direct and saved inputs (#1193).
        """
        import json
        from topiary import ProteinFragment, make_fragment_id

        metadata = dict(self.source_metadata)
        isovar_candidate: dict[str, Any] = {}
        raw_isovar_candidate = metadata.get("isovar_candidate")
        if isinstance(raw_isovar_candidate, str) and raw_isovar_candidate:
            try:
                parsed_meta = json.loads(raw_isovar_candidate)
                if isinstance(parsed_meta, dict):
                    isovar_candidate = parsed_meta
            except ValueError:
                pass

        seq_source = str(getattr(protein_fragment, "sequence_source", "") or "")
        source_type = metadata.get("topiary_source_type")
        if not source_type:
            if seq_source == "predicted_effect_rna_alt_confirmed":
                source_type = "variant:rna_alt_confirmed"
            elif seq_source == "varcode_translation":
                source_type = "variant:varcode_translation"
            else:
                source_type = {
                    ANTIGEN_KIND_MUTATION: "variant:rna_assembled",
                    ANTIGEN_KIND_SV: "variant:sv_rna_assembled",
                    ANTIGEN_KIND_FUSION: "sv:fusion_rna_assembled",
                    ANTIGEN_KIND_VIRAL: "viral:rna_assembled",
                    ANTIGEN_KIND_ISOFORM: "cta:isoform_rna_assembled",
                    ANTIGEN_KIND_CTA: "cta:reference",
                    ANTIGEN_KIND_SPLICE: "splice:rna_assembled",
                    ANTIGEN_KIND_ERV: "erv:reference",
                }.get(self.kind, f"custom:{self.kind}")

        variant_str: str | None = metadata.get("fusion_variant")
        if protein_fragment is not None and getattr(protein_fragment, "variant", None) is not None:
            variant_obj = protein_fragment.variant
            variant_str = str(getattr(variant_obj, "short_description", "") or variant_obj or "") or None
        elif self.origin is not None and self.origin.variants:
            first_var = self.origin.variants[0]
            if first_var.contig and first_var.start is not None and first_var.ref and first_var.alt:
                contig = (
                    str(first_var.contig)
                    if str(first_var.contig).startswith("chr")
                    else f"chr{first_var.contig}"
                )
                variant_str = f"{contig}:g.{first_var.start}{first_var.ref}>{first_var.alt}"
            elif first_var.event_id:
                variant_str = first_var.event_id
        elif isinstance(isovar_candidate.get("variant"), dict):
            raw_v = isovar_candidate["variant"]
            if all(raw_v.get(k) is not None for k in ("contig", "start", "ref", "alt")):
                raw_contig = str(raw_v["contig"])
                contig = raw_contig if raw_contig.startswith("chr") else f"chr{raw_contig}"
                variant_str = f"{contig}:g.{raw_v['start']}{raw_v['ref']}>{raw_v['alt']}"

        effect_str: str | None = metadata.get("fusion_effect")
        effect_type_str: str | None = metadata.get("fusion_effect_type")
        if protein_fragment is not None:
            annotated_eff = getattr(protein_fragment, "annotated_effect", None)
            if annotated_eff is not None:
                effect_str = str(getattr(annotated_eff, "short_description", "") or "") or None
                effect_type_str = type(annotated_eff).__name__
            elif isinstance(getattr(protein_fragment, "dna_effect_selection", None), dict):
                sel = protein_fragment.dna_effect_selection
                effect_type_str = str(sel.get("effect_type") or "") or None

        coding_ref = (
            self.origin.coding_references[0]
            if self.origin is not None and self.origin.coding_references
            else None
        )
        orf_id = (
            (coding_ref.orf_id if coding_ref is not None and coding_ref.orf_id else None)
            or (
                str(isovar_candidate["coding_reference"].get("orf_id") or "") or None
                if isinstance(isovar_candidate.get("coding_reference"), dict)
                else None
            )
            or (str(isovar_candidate.get("orf_id") or "") or None)
        )
        source_transcript_id = (
            (
                coding_ref.source_transcript_id
                if coding_ref is not None and coding_ref.source_transcript_id
                else None
            )
            or (
                str(isovar_candidate["coding_reference"].get("source_transcript_id") or "") or None
                if isinstance(isovar_candidate.get("coding_reference"), dict)
                else None
            )
        )
        orf_type = (
            coding_ref.orf_type
            if coding_ref is not None and coding_ref.orf_type
            else None
        )

        ref_transcripts = (
            tuple(getattr(protein_fragment, "supporting_reference_transcripts", ()) or ())
            if protein_fragment is not None
            else ()
        )
        transcript_id = (
            (self.transcript_ids[0] if self.transcript_ids else None)
            or source_transcript_id
            or (
                str(getattr(ref_transcripts[0], "id", "") or getattr(ref_transcripts[0], "transcript_id", "") or "")
                or None
                if ref_transcripts
                else None
            )
        )
        transcript_name = (
            str(getattr(ref_transcripts[0], "name", "") or getattr(ref_transcripts[0], "transcript_name", "") or "")
            or None
            if ref_transcripts
            else None
        )

        target_intervals = [
            (interval.start, interval.end)
            for interval in self.targetable_mask.intervals
        ]
        target_intervals_json = json.dumps(target_intervals)

        rna_kwargs: dict[str, Any] = {}
        if protein_fragment is not None:
            rna_method = str(getattr(protein_fragment, "rna_evidence_method", "") or "")
            has_rna_counts = bool(
                rna_method
                or getattr(protein_fragment, "n_alt_fragments", None) is not None
                or seq_source in (
                    "isovar_assembly",
                    "isovar_assembly_with_reference_flank",
                    "predicted_effect_rna_alt_confirmed",
                )
            )
            if has_rna_counts:
                for src_attr, dst_attr in (
                    ("n_overlapping_reads", "n_rna_overlapping_reads"),
                    ("n_alt_reads", "n_rna_alt_reads"),
                    ("n_ref_reads", "n_rna_ref_reads"),
                    (
                        "n_alt_reads_supporting_protein_sequence",
                        "n_rna_alt_reads_supporting_protein_sequence",
                    ),
                    ("n_overlapping_fragments", "n_rna_overlapping_fragments"),
                    ("n_alt_fragments", "n_rna_alt_fragments"),
                    ("n_ref_fragments", "n_rna_ref_fragments"),
                    (
                        "n_alt_fragments_supporting_protein_sequence",
                        "n_rna_alt_fragments_supporting_protein_sequence",
                    ),
                ):
                    val = getattr(protein_fragment, src_attr, None)
                    if isinstance(val, int) and not isinstance(val, bool):
                        rna_kwargs[dst_attr] = val
        elif isinstance(isovar_candidate.get("rna_support"), dict):
            sup = isovar_candidate["rna_support"]
            if isinstance(sup.get("reads"), int) and not isinstance(sup.get("reads"), bool):
                rna_kwargs["n_rna_alt_reads_supporting_protein_sequence"] = sup["reads"]
            if isinstance(sup.get("fragments"), int) and not isinstance(sup.get("fragments"), bool):
                rna_kwargs["n_rna_alt_fragments_supporting_protein_sequence"] = sup["fragments"]

        annotations: dict[str, Any] = {
            "antigen_kind": self.kind,
            "target_intervals_json": target_intervals_json,
        }
        if self.source_identifier:
            annotations["source_identifier"] = self.source_identifier
        if orf_id:
            annotations["orf_id"] = orf_id
        if source_transcript_id:
            annotations["source_transcript_id"] = source_transcript_id
        if orf_type:
            annotations["orf_type"] = orf_type
        if self.transcript_ids:
            annotations["transcript_ids"] = ",".join(self.transcript_ids)
        if self.protein_ids:
            annotations["protein_ids"] = ",".join(self.protein_ids)
        if seq_source:
            annotations["sequence_source"] = seq_source
        if protein_fragment is not None:
            rna_method = str(getattr(protein_fragment, "rna_evidence_method", "") or "")
            rna_subject = str(getattr(protein_fragment, "rna_evidence_subject", "") or "")
            if rna_method:
                annotations["rna_evidence_method"] = rna_method
            if rna_subject:
                annotations["rna_evidence_subject"] = rna_subject
        if metadata.get("topiary_fragment_id"):
            annotations["isovar_fragment_id"] = str(metadata["topiary_fragment_id"])
        if metadata.get("isovar_family"):
            annotations["isovar_family"] = str(metadata["isovar_family"])
        if window_scope:
            annotations["vaxrank_window_scope"] = str(window_scope)
        if context_source:
            annotations["vaxrank_context_source"] = str(context_source)
        if seq_source == "isovar_assembly_with_reference_flank":
            annotations["vaxrank_flank_extended"] = True
        elif window_scope is not None:
            annotations["vaxrank_flank_extended"] = False

        if fragment_id is not None:
            resolved_id = str(fragment_id)
        else:
            prefix = self.source_identifier or variant_str or self.gene_name or self.kind
            qualifiers = (
                sample_name or None,
                source_type,
                self.gene_id or self.gene_name or None,
                transcript_id,
                orf_id,
                target_intervals_json,
                seq_source or None,
                ",".join(self.transcript_ids) if len(self.transcript_ids) > 1 else None,
            )
            resolved_id = make_fragment_id(
                prefix,
                self.amino_acids,
                variant=variant_str,
                qualifiers=qualifiers,
            )

        return ProteinFragment(
            fragment_id=resolved_id,
            source_type=source_type,
            sequence=self.amino_acids,
            target_intervals=target_intervals,
            variant=variant_str,
            effect=effect_str,
            effect_type=effect_type_str,
            gene=self.gene_name or None,
            gene_id=self.gene_id or None,
            transcript_id=transcript_id,
            transcript_name=transcript_name,
            sample_name=sample_name or None,
            annotations=annotations,
            **rna_kwargs,
        )
