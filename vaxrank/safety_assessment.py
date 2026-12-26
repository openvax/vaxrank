# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.

"""Source-agnostic safety observations for complete antigen windows.

This module deliberately does not rank, filter, repair, or exclude vaccine
content.  It records every prediction row emitted for a concrete amino-acid
window so later safety policy can act on complete evidence rather than the
subset that passed an immunogenicity filter.
"""

from __future__ import annotations

import json
import math
from dataclasses import asdict, dataclass, field
from numbers import Integral
from typing import Any, Optional

from serializable import DataclassSerializable
from topiary import TopiaryPredictor

from .identifiers import normalize_mhc_allele
from .allele_validation import parse_prediction_allele, validate_prediction_allele
from .near_self import (
    DEFAULT_NEAR_SELF_COMPARATOR,
    NearSelfAssessment,
    NearSelfQuery,
    assess_near_self_queries,
)
from .reference_proteome import ReferenceProteome, self_reference_matches
from .prediction_input import (
    prediction_integer, prediction_row_fields,
)
from .risk_ligand import PatientHLARiskLigandIndex, RiskLigandIndexProvenance
from .vaccine_antigen import SelfReferenceMatch, VaccineAntigen


SAFETY_REASON_NO_PREDICTIONS = "no_predictions_emitted"
SAFETY_REASON_MISSING_PREDICTION_SCOPE = "missing_candidate_prediction_scope"
SAFETY_REASON_INCOMPLETE_PREDICTIONS = "incomplete_candidate_prediction_coverage"


class SafetyAssessmentError(RuntimeError):
    """Raised when a safety inventory cannot be produced unambiguously."""


@dataclass(frozen=True)
class ConstructBoundary(DataclassSerializable):
    """A junction within the scanned window, using a half-open offset."""

    offset: int
    left_source: str = ""
    right_source: str = ""

    def __post_init__(self):
        if (
            isinstance(self.offset, bool)
            or not isinstance(self.offset, Integral)
            or self.offset <= 0
        ):
            raise ValueError("Construct boundary offset must be a positive integer")
        object.__setattr__(self, "offset", int(self.offset))


@dataclass(frozen=True)
class SafetyPrediction(DataclassSerializable):
    """One model/allele prediction retained exactly as safety evidence."""

    kind: str
    predictor_name: str
    predictor_version: str
    allele: str
    score: Optional[float] = None
    value: Optional[float] = None
    percentile_rank: Optional[float] = None

    def __post_init__(self):
        if not all((
            self.kind,
            self.predictor_name,
            self.predictor_version,
            self.allele,
        )):
            raise ValueError(
                "Safety prediction kind, predictor, version, and allele are required"
            )
        try:
            allele = normalize_mhc_allele(self.allele)
        except ValueError as error:
            raise ValueError(
                f"Invalid safety prediction MHC allele {self.allele!r}"
            ) from error
        object.__setattr__(self, "allele", allele)
        for label in ("score", "value", "percentile_rank"):
            value = getattr(self, label)
            if value is not None and not math.isfinite(value):
                raise ValueError(f"Safety prediction {label} must be finite or None")
        if (
            self.percentile_rank is not None
            and not 0.0 <= self.percentile_rank <= 100.0
        ):
            raise ValueError("Safety prediction percentile rank must be 0..100")

    @classmethod
    def from_prediction_row(cls, row: Any) -> "SafetyPrediction":
        """Build complete safety evidence from one topiary prediction row."""
        return cls(**prediction_row_fields(row, default_kind="pMHC_affinity"))

    @property
    def identity(self) -> tuple[str, str, str, str]:
        return (
            self.kind,
            self.predictor_name,
            self.predictor_version,
            self.allele,
        )


@dataclass(frozen=True)
class MHCRequest(DataclassSerializable):
    """One explicitly requested model/kind/allele/length, not observed coverage.

    Declare requests before prediction, independently of returned rows. Lengths
    are per allele, so mixed classes do not imply an allele/length cross product.
    """

    kind: str
    predictor_name: str
    predictor_version: str
    allele: str
    peptide_length: int

    def __post_init__(self):
        if any(not isinstance(v, str) or not v for v in (
                self.kind, self.predictor_name, self.predictor_version, self.allele)):
            raise ValueError("MHC request needs complete model/kind/allele identity")
        if type(self.peptide_length) is not int or self.peptide_length < 1:
            raise ValueError("MHC request peptide length must be a positive integer")
        validate_prediction_allele(self.kind, self.allele, "MHC request")
        object.__setattr__(self, "allele", parse_prediction_allele(self.allele))

    @property
    def identity(self) -> tuple[str, str, str, str]:
        return self.kind, self.predictor_name, self.predictor_version, self.allele


def _normalize_prediction_requests(requests):
    requests = tuple(requests)
    if any(not isinstance(request, MHCRequest) for request in requests):
        raise ValueError("Prediction scope requires MHCRequest records")
    if len(set(requests)) != len(requests):
        raise ValueError("Duplicate MHC prediction request")
    return tuple(sorted(requests, key=lambda request: (request.identity, request.peptide_length)))


@dataclass(frozen=True)
class SafetyPredictionCoverage(DataclassSerializable):
    """Observed output coverage for one concrete predictor/version/kind."""

    kind: str
    predictor_name: str
    predictor_version: str
    alleles: tuple[str, ...]
    peptide_lengths: tuple[int, ...]
    prediction_count: int

    def __post_init__(self):
        if not all((self.kind, self.predictor_name, self.predictor_version)):
            raise ValueError(
                "Prediction coverage kind, predictor, and version are required"
            )
        try:
            alleles = tuple(sorted({
                normalize_mhc_allele(allele) for allele in self.alleles
            }))
        except ValueError as error:
            raise ValueError("Prediction coverage contains an invalid MHC allele") from error
        if not alleles:
            raise ValueError("Prediction coverage requires at least one MHC allele")
        object.__setattr__(self, "alleles", alleles)
        object.__setattr__(
            self, "peptide_lengths", tuple(sorted(set(self.peptide_lengths)))
        )
        if not self.peptide_lengths or any(
            isinstance(length, bool) or length <= 0
            for length in self.peptide_lengths
        ):
            raise ValueError("Prediction coverage peptide lengths must be positive")
        if self.prediction_count <= 0:
            raise ValueError("Prediction coverage requires at least one record")


@dataclass(frozen=True)
class EmittedSafetyLigand(DataclassSerializable):
    """All safety facts for one peptide position emitted by a predictor."""

    peptide: str
    window_start_offset: int
    window_end_offset: int
    antigen_start_offset: int
    antigen_end_offset: int
    overlaps_targetable: bool
    self_reference_match: SelfReferenceMatch
    predictions: tuple[SafetyPrediction, ...]
    crosses_antigen_boundary: bool = False
    crosses_window_boundary: bool = False
    crossed_construct_boundaries: tuple[ConstructBoundary, ...] = field(
        default_factory=tuple
    )

    def __post_init__(self):
        if not self.peptide:
            raise ValueError("Safety ligand peptide is required")
        if self.window_start_offset < 0:
            raise ValueError("Safety ligand window offset cannot be negative")
        if self.window_end_offset - self.window_start_offset != len(self.peptide):
            raise ValueError("Safety ligand window coordinates do not match peptide")
        if self.antigen_end_offset - self.antigen_start_offset != len(self.peptide):
            raise ValueError("Safety ligand antigen coordinates do not match peptide")
        if self.self_reference_match.peptide != self.peptide:
            raise ValueError("Safety ligand and self-reference peptide differ")
        if not self.predictions:
            raise ValueError("Safety ligand requires prediction evidence")
        predictions = tuple(sorted(self.predictions, key=lambda prediction: (
            prediction.identity,
            prediction.score is None,
            prediction.score or 0.0,
            prediction.value is None,
            prediction.value or 0.0,
            prediction.percentile_rank is None,
            prediction.percentile_rank or 0.0,
        )))
        identities = [prediction.identity for prediction in predictions]
        if len(identities) != len(set(identities)):
            raise ValueError(
                "Safety ligand has duplicate predictor/kind/allele evidence"
            )
        object.__setattr__(self, "predictions", predictions)
        object.__setattr__(
            self,
            "crossed_construct_boundaries",
            tuple(sorted(
                self.crossed_construct_boundaries,
                key=lambda boundary: (
                    boundary.offset,
                    boundary.left_source,
                    boundary.right_source,
                ),
            )),
        )

    @property
    def occurs_in_self_reference(self) -> bool:
        return self.self_reference_match.occurs

    @property
    def is_non_target(self) -> bool:
        return not self.overlaps_targetable

    @property
    def crosses_construct_boundary(self) -> bool:
        return bool(self.crossed_construct_boundaries)


@dataclass(frozen=True)
class WindowSafetyAssessment(DataclassSerializable):
    """Immutable prediction inventory and declared scope for one antigen window.

    Historical inventories without a request remain readable, but cannot
    establish complete candidate prediction coverage.
    """

    antigen: VaccineAntigen
    window_start_offset: int
    window_end_offset: int
    ligands: tuple[EmittedSafetyLigand, ...]
    coverage: tuple[SafetyPredictionCoverage, ...]
    genome_release: str = ""
    reason_codes: tuple[str, ...] = field(default_factory=tuple)
    prediction_requests: tuple[MHCRequest, ...] = field(default_factory=tuple)

    def __post_init__(self):
        requests = _normalize_prediction_requests(self.prediction_requests)
        object.__setattr__(self, "prediction_requests", requests)
        requested = {(request.identity, request.peptide_length) for request in requests}
        if self.window_start_offset < 0:
            raise ValueError("Window start cannot be negative")
        if not self.window_start_offset < self.window_end_offset:
            raise ValueError("Window must have positive length")
        if self.window_end_offset > len(self.antigen.amino_acids):
            raise ValueError("Window extends beyond vaccine antigen")
        ligands = tuple(sorted(
            self.ligands,
            key=lambda ligand: (
                ligand.window_start_offset,
                ligand.window_end_offset,
                ligand.peptide,
            ),
        ))
        positions = [
            (ligand.peptide, ligand.window_start_offset)
            for ligand in ligands
        ]
        if len(positions) != len(set(positions)):
            raise ValueError("Safety assessment contains duplicate ligand positions")
        window_sequence = self.antigen.amino_acids[
            self.window_start_offset:self.window_end_offset
        ]
        for ligand in ligands:
            expected_antigen_start = (
                self.window_start_offset + ligand.window_start_offset
            )
            if ligand.antigen_start_offset != expected_antigen_start:
                raise ValueError(
                    "Safety ligand window and antigen coordinates disagree"
                )
            observed = window_sequence[
                ligand.window_start_offset:ligand.window_end_offset
            ]
            if observed != ligand.peptide:
                raise ValueError(
                    "Safety ligand does not match the scanned antigen window"
                )
            if requests and any(
                (prediction.identity, len(ligand.peptide)) not in requested
                for prediction in ligand.predictions
            ):
                raise SafetyAssessmentError("Prediction evidence is outside the declared request")
        object.__setattr__(self, "ligands", ligands)
        coverage = tuple(sorted(
            self.coverage,
            key=lambda item: (
                item.kind,
                item.predictor_name,
                item.predictor_version,
            ),
        ))
        coverage_keys = [
            (item.kind, item.predictor_name, item.predictor_version)
            for item in coverage
        ]
        if len(coverage_keys) != len(set(coverage_keys)):
            raise ValueError("Safety assessment has duplicate coverage records")
        expected_coverage: dict[tuple[str, str, str], dict[str, Any]] = {}
        for ligand in ligands:
            for prediction in ligand.predictions:
                key = (
                    prediction.kind,
                    prediction.predictor_name,
                    prediction.predictor_version,
                )
                expected = expected_coverage.setdefault(
                    key,
                    {"alleles": set(), "lengths": set(), "count": 0},
                )
                expected["alleles"].add(prediction.allele)
                expected["lengths"].add(len(ligand.peptide))
                expected["count"] += 1
        for item in coverage:
            expected = expected_coverage.pop(
                (item.kind, item.predictor_name, item.predictor_version),
                None,
            )
            if expected is None or (
                set(item.alleles) != expected["alleles"]
                or set(item.peptide_lengths) != expected["lengths"]
                or item.prediction_count != expected["count"]
            ):
                raise ValueError(
                    "Safety prediction coverage disagrees with ligand evidence"
                )
        if expected_coverage:
            raise ValueError("Safety prediction coverage omits ligand evidence")
        object.__setattr__(self, "coverage", coverage)
        object.__setattr__(self, "reason_codes", tuple(sorted(set(self.reason_codes))))
        if self.ligands and SAFETY_REASON_NO_PREDICTIONS in self.reason_codes:
            raise ValueError("Non-empty assessment cannot claim no predictions")
        if not self.ligands and SAFETY_REASON_NO_PREDICTIONS not in self.reason_codes:
            raise ValueError("Empty assessment must explicitly record no predictions")

    @property
    def window_sequence(self) -> str:
        return self.antigen.amino_acids[
            self.window_start_offset:self.window_end_offset
        ]

    def to_report_dict(self) -> dict:
        """Plain JSON-compatible tree without serializer type metadata."""
        return json.loads(json.dumps({
            **asdict(self),
            "prediction_coverage_gaps": self.prediction_coverage_gaps,
            "prediction_coverage_reason_codes": self.prediction_coverage_reason_codes,
        }))

    @property
    def prediction_coverage_gaps(self) -> tuple[dict, ...]:
        """Missing and nonfinite percentiles, grouped by request and length.

        Offsets are relative to the scanned window. A length exceeding that
        window has no expected occurrences. Gaps are recomputed from retained
        evidence on replay, rather than trusting a serialized success flag.
        """
        observed = {}
        for ligand in self.ligands:
            for prediction in ligand.predictions:
                observed.setdefault((prediction.identity, len(ligand.peptide)), {})[
                    ligand.window_start_offset
                ] = prediction.percentile_rank is not None
        gaps = []
        for request in self.prediction_requests:
            values = observed.get((request.identity, request.peptide_length), {})
            offsets = range(max(0, len(self.window_sequence) - request.peptide_length + 1))
            missing = tuple(offset for offset in offsets if offset not in values)
            nonfinite = tuple(offset for offset in offsets if values.get(offset) is False)
            if missing or nonfinite:
                gaps.append({
                    "request": asdict(request),
                    "missing_window_offsets": missing,
                    "nonfinite_window_offsets": nonfinite,
                })
        return tuple(gaps)

    @property
    def prediction_coverage_reason_codes(self) -> tuple[str, ...]:
        if not self.prediction_requests:
            return (SAFETY_REASON_MISSING_PREDICTION_SCOPE,)
        if not self.ligands or self.prediction_coverage_gaps:
            return (SAFETY_REASON_INCOMPLETE_PREDICTIONS,)
        return ()

    @property
    def has_complete_prediction_coverage(self) -> bool:
        return not self.prediction_coverage_reason_codes

    def prediction_rows(self) -> list[dict]:
        """Flat, primitive-valued rows for CSV/DataFrame report inputs."""
        rows = []
        for ligand in self.ligands:
            base = {
                "antigen_kind": self.antigen.kind,
                "antigen_source_identifier": self.antigen.source_identifier,
                "genome_release": self.genome_release,
                "window_start_offset": self.window_start_offset,
                "window_end_offset": self.window_end_offset,
                "peptide": ligand.peptide,
                "peptide_window_start_offset": ligand.window_start_offset,
                "peptide_window_end_offset": ligand.window_end_offset,
                "peptide_antigen_start_offset": ligand.antigen_start_offset,
                "peptide_antigen_end_offset": ligand.antigen_end_offset,
                "overlaps_targetable": ligand.overlaps_targetable,
                "occurs_in_self_reference": ligand.occurs_in_self_reference,
                "self_reference_excluded_gene_ids": ";".join(
                    ligand.self_reference_match.excluded_gene_ids
                ),
                "crosses_antigen_boundary": ligand.crosses_antigen_boundary,
                "crosses_window_boundary": ligand.crosses_window_boundary,
                "crosses_construct_boundary": ligand.crosses_construct_boundary,
                "crossed_construct_boundary_offsets": ";".join(
                    str(boundary.offset)
                    for boundary in ligand.crossed_construct_boundaries
                ),
            }
            for prediction in ligand.predictions:
                rows.append(base | {
                    "prediction_kind": prediction.kind,
                    "predictor_name": prediction.predictor_name,
                    "predictor_version": prediction.predictor_version,
                    "allele": prediction.allele,
                    "score": prediction.score,
                    "value": prediction.value,
                    "percentile_rank": prediction.percentile_rank,
                })
        return rows

    @property
    def target_ligands(self) -> tuple[EmittedSafetyLigand, ...]:
        """Targetable ligands that are absent from the applicable self reference."""
        return tuple(
            ligand
            for ligand in self.ligands
            if ligand.overlaps_targetable and not ligand.occurs_in_self_reference
        )


def near_self_queries_for_window(
    window_assessment: WindowSafetyAssessment,
) -> tuple[NearSelfQuery, ...]:
    """Create one traceable near-self query per target ligand and patient allele."""
    source_name = window_assessment.antigen.display_identifier
    queries = []
    for ligand in window_assessment.target_ligands:
        target_id = "%s:%d-%d:%s" % (
            source_name,
            ligand.antigen_start_offset,
            ligand.antigen_end_offset,
            ligand.peptide,
        )
        for allele in sorted({
            prediction.allele for prediction in ligand.predictions
        }):
            queries.append(NearSelfQuery(
                peptide=ligand.peptide,
                allele=allele,
                target_id=target_id,
                source_name=source_name,
                source_offset=ligand.antigen_start_offset,
            ))
    return tuple(queries)


@dataclass(frozen=True)
class AntigenSafetyAssessment(DataclassSerializable):
    """Complete-window and tissue-risk near-self facts for one antigen window."""

    window_assessment: WindowSafetyAssessment
    risk_index_provenance: RiskLigandIndexProvenance
    near_self_assessments: tuple[NearSelfAssessment, ...]

    def __post_init__(self):
        assessments = tuple(sorted(
            self.near_self_assessments,
            key=lambda assessment: (
                assessment.query.source_offset,
                assessment.query.peptide,
                assessment.normalized_allele,
                assessment.query.target_id,
            ),
        ))
        expected_queries = near_self_queries_for_window(self.window_assessment)
        expected_identities = {
            (
                query.target_id,
                query.peptide,
                query.allele,
                query.source_name,
                query.source_offset,
            )
            for query in expected_queries
        }
        observed_identities = [
            (
                assessment.query.target_id,
                assessment.query.peptide,
                assessment.query.allele,
                assessment.query.source_name,
                assessment.query.source_offset,
            )
            for assessment in assessments
        ]
        if len(observed_identities) != len(set(observed_identities)):
            raise ValueError("Antigen safety assessment has duplicate near-self queries")
        if set(observed_identities) != expected_identities:
            raise ValueError(
                "Antigen safety assessment does not cover every target ligand/allele"
            )
        if any(
            assessment.risk_index_cache_identity_sha256
            != self.risk_index_provenance.cache_identity_sha256
            for assessment in assessments
        ):
            raise ValueError(
                "Antigen safety assessment and near-self risk-index provenance differ"
            )
        object.__setattr__(self, "near_self_assessments", assessments)

    @property
    def has_complete_near_self_coverage(self) -> bool:
        """Whether every target query has complete risk-index coverage."""
        return all(
            assessment.has_complete_coverage
            for assessment in self.near_self_assessments
        )

    def to_report_dict(self) -> dict:
        """JSON-compatible evidence tree for safety audit reports."""
        return {
            "window_assessment": self.window_assessment.to_report_dict(),
            "risk_index_provenance": json.loads(json.dumps(
                asdict(self.risk_index_provenance)
            )),
            "near_self_assessments": [
                assessment.to_report_dict()
                for assessment in self.near_self_assessments
            ],
        }

    def near_self_rows(self) -> list[dict]:
        """Flat primitive-valued near-self rows for CSV/DataFrame reports."""
        rows = []
        for assessment in self.near_self_assessments:
            base = {
                "antigen_kind": self.window_assessment.antigen.kind,
                "antigen_source_identifier": (
                    self.window_assessment.antigen.source_identifier
                ),
                "window_start_offset": self.window_assessment.window_start_offset,
                "window_end_offset": self.window_assessment.window_end_offset,
                "target_id": assessment.query.target_id,
                "target_peptide": assessment.query.peptide,
                "target_antigen_offset": assessment.query.source_offset,
                "allele": assessment.normalized_allele,
                "nearest_distance": assessment.nearest_distance,
                "reason_codes": ";".join(assessment.reason_codes),
                "has_complete_coverage": assessment.has_complete_coverage,
                "comparator_metric": assessment.comparator.metric,
                "substitution_matrix": assessment.comparator.matrix_name,
                "substitution_matrix_version": assessment.comparator.matrix_version,
                "substitution_matrix_sha256": assessment.comparator.matrix_sha256,
                "risk_index_cache_identity_sha256": (
                    assessment.risk_index_cache_identity_sha256
                ),
                "risk_index_genome_release": (
                    self.risk_index_provenance.genome_release
                ),
                "risk_index_protein_resolution_policy": (
                    self.risk_index_provenance.protein_resolution_policy
                ),
                "risk_index_predictor_identities": ";".join(
                    self.risk_index_provenance.predictor_identities
                ),
                "risk_index_hpa_source_sha256": (
                    self.risk_index_provenance.hpa_source_sha256
                ),
                "risk_index_cta_gene_set_sha256": (
                    self.risk_index_provenance.cta_source_gene_ids_sha256
                ),
            }
            if not assessment.nearest_hits:
                rows.append(base | {
                    "risk_peptide": "",
                    "risk_inclusion_kinds": "",
                    "substitutions": "",
                    "risk_gene_id": "",
                    "risk_gene_name": "",
                    "risk_transcript_ids": "",
                    "risk_protein_ids": "",
                    "risk_protein_offsets": "",
                    "tissue_group": "",
                    "hpa_tissue": "",
                    "cell_type": "",
                    "hpa_level": "",
                    "hpa_reliability": "",
                })
                continue
            for hit in assessment.nearest_hits:
                substitutions = ";".join(
                    "%d:%s>%s:%d" % (
                        substitution.position,
                        substitution.target_residue,
                        substitution.risk_residue,
                        substitution.matrix_score,
                    )
                    for substitution in hit.substitutions
                )
                for source in hit.risk_ligand.sources:
                    tissue_evidence = source.tissue_evidence or (None,)
                    for evidence in tissue_evidence:
                        rows.append(base | {
                            "risk_peptide": hit.risk_ligand.peptide,
                            "risk_inclusion_kinds": ";".join(
                                hit.risk_ligand.inclusion_kinds
                            ),
                            "substitutions": substitutions,
                            "risk_gene_id": source.gene_id,
                            "risk_gene_name": source.gene_name,
                            "risk_transcript_ids": ";".join(source.transcript_ids),
                            "risk_protein_ids": ";".join(source.protein_ids),
                            "risk_protein_offsets": ";".join(
                                str(offset) for offset in source.protein_offsets
                            ),
                            "tissue_group": (
                                evidence.tissue_group if evidence else ""
                            ),
                            "hpa_tissue": evidence.hpa_tissue if evidence else "",
                            "cell_type": evidence.cell_type if evidence else "",
                            "hpa_level": evidence.level if evidence else "",
                            "hpa_reliability": (
                                evidence.reliability if evidence else ""
                            ),
                        })
        return rows


def assess_antigen_safety(
    window_assessment: WindowSafetyAssessment,
    risk_index: PatientHLARiskLigandIndex,
    *,
    comparator=DEFAULT_NEAR_SELF_COMPARATOR,
) -> AntigenSafetyAssessment:
    """Combine complete-window safety facts with policy-neutral near-self facts."""
    queries = near_self_queries_for_window(window_assessment)
    return AntigenSafetyAssessment(
        window_assessment=window_assessment,
        risk_index_provenance=risk_index.provenance,
        near_self_assessments=assess_near_self_queries(
            queries,
            risk_index,
            comparator=comparator,
        ),
    )


_NON_MHC_SAFETY_KINDS = frozenset({
    "antigen_processing",
    "proteasome_cleavage",
    "processing",
    "cleavage",
    "half_life",
    "peptide_half_life",
    "foreignness",
})


def _is_non_mhc_prediction_row(row: Any) -> bool:
    """Return True for allele-free/non-MHC predictor rows such as MHCflurry
    ``antigen_processing`` or allele-free ``immunogenicity`` (#1307)."""
    raw_kind = str(row.get("kind") or "").strip()
    if raw_kind in _NON_MHC_SAFETY_KINDS:
        return True
    raw_allele = row.get("allele")
    allele_missing = (
        raw_allele is None
        or (isinstance(raw_allele, float) and math.isnan(raw_allele))
        or not str(raw_allele).strip()
    )
    if not allele_missing:
        return False
    mhc_dep = str(row.get("mhc_dependence") or "").strip().lower()
    if mhc_dep == "none":
        return True
    if raw_kind and not raw_kind.lower().startswith(("pmhc", "mhc")):
        return True
    return False


def prediction_occurrences_from_frame(predictions_df, sequence, *, expected_source_name=None):
    """Validate unfiltered Topiary rows without assuming one antigen or gene.

    Shared by complete-window self assessments and multi-antigen construct
    audits. Repeated peptides retain every offset; conflicting rows fail closed.
    """
    if predictions_df is None:
        raise SafetyAssessmentError("Prediction frame is missing")
    if not predictions_df.columns.is_unique:
        raise SafetyAssessmentError("Prediction frame has duplicate column names")
    groups, coverage_records = {}, {}
    for _, row in predictions_df.iterrows():
        if _is_non_mhc_prediction_row(row):
            continue
        if (expected_source_name is not None
                and row.get("source_sequence_name") != expected_source_name):
            raise SafetyAssessmentError("Prediction source does not match the scanned window")
        peptide = str(row.get("peptide") or "")
        try:
            offset = prediction_integer(row.get("peptide_offset"), "Peptide offset")
            length = prediction_integer(row.get("peptide_length"), "Peptide length")
            prediction = SafetyPrediction.from_prediction_row(row)
        except ValueError as error:
            raise SafetyAssessmentError(str(error)) from error
        if not peptide or length != len(peptide):
            raise SafetyAssessmentError("Prediction peptide length does not match its sequence")
        if offset < 0 or offset + length > len(sequence):
            raise SafetyAssessmentError("Prediction coordinates lie outside the scanned window")
        if sequence[offset:offset + length] != peptide:
            raise SafetyAssessmentError("Prediction peptide does not match the scanned window")
        group = groups.setdefault((peptide, offset), {"predictions": [], "identities": set()})
        if prediction.identity in group["identities"]:
            raise SafetyAssessmentError("Duplicate predictor/kind/allele evidence for one ligand")
        group["identities"].add(prediction.identity)
        group["predictions"].append(prediction)
        key = (prediction.kind, prediction.predictor_name, prediction.predictor_version)
        coverage = coverage_records.setdefault(
            key, {"alleles": set(), "peptide_lengths": set(), "count": 0})
        coverage["alleles"].add(prediction.allele)
        coverage["peptide_lengths"].add(length)
        coverage["count"] += 1
    return groups, coverage_records


def safety_assessment_from_prediction_frame(
    predictions_df,
    *,
    antigen: VaccineAntigen,
    reference_proteome: Optional[ReferenceProteome] = None,
    self_reference_results: Optional[dict[str, SelfReferenceMatch]] = None,
    window_start: int = 0,
    window_end: Optional[int] = None,
    construct_boundaries: tuple[ConstructBoundary, ...] = (),
    genome_release: str = "",
    expected_source_name: Optional[str] = None,
    prediction_requests: tuple[MHCRequest, ...] = (),
) -> WindowSafetyAssessment:
    """Convert unfiltered output using a scope declared independently of rows."""
    prediction_requests = _normalize_prediction_requests(prediction_requests)
    if reference_proteome is None and self_reference_results is None:
        raise ValueError("Safety inventory requires explicit self-reference evidence")
    if reference_proteome is not None and self_reference_results is not None:
        raise ValueError("Pass membership reference or attributed self results, not both")
    if window_end is None:
        window_end = len(antigen.amino_acids)
    if window_start < 0 or window_end > len(antigen.amino_acids):
        raise ValueError("Safety window lies outside the vaccine antigen")
    if window_start >= window_end:
        raise ValueError("Safety window must have positive length")
    window_sequence = antigen.amino_acids[window_start:window_end]
    boundaries = tuple(construct_boundaries)
    for boundary in boundaries:
        if boundary.offset >= len(window_sequence):
            raise ValueError("Construct boundary lies outside the safety window")

    if predictions_df is None or predictions_df.empty:
        return WindowSafetyAssessment(
            antigen=antigen,
            window_start_offset=window_start,
            window_end_offset=window_end,
            ligands=(),
            coverage=(),
            genome_release=genome_release,
            reason_codes=(SAFETY_REASON_NO_PREDICTIONS,),
            prediction_requests=prediction_requests,
        )

    groups, coverage_records = prediction_occurrences_from_frame(
        predictions_df, window_sequence, expected_source_name=expected_source_name)

    ligands = []
    for (peptide, offset), group in groups.items():
        end = offset + len(peptide)
        antigen_start = window_start + offset
        antigen_end = window_start + end
        crossed_boundaries = tuple(
            boundary
            for boundary in boundaries
            if offset < boundary.offset < end
        )
        if self_reference_results is not None:
            match = self_reference_results.get(peptide)
            if not isinstance(match, SelfReferenceMatch) or (
                match.peptide != peptide
                or match.antigen_kind != antigen.kind
                or match.excluded_gene_ids != antigen.self_reference_excluded_gene_ids
                or (genome_release and match.genome_release != genome_release)
            ):
                raise SafetyAssessmentError(
                    "Self-reference evidence is missing or disagrees with antigen policy")
        else:
            assert reference_proteome is not None
            match = antigen.self_reference_match(
                peptide, reference_proteome.contains(peptide),
                genome_release=genome_release)
        ligands.append(EmittedSafetyLigand(
            peptide=peptide,
            window_start_offset=offset,
            window_end_offset=end,
            antigen_start_offset=antigen_start,
            antigen_end_offset=antigen_end,
            overlaps_targetable=antigen.interval_is_targetable(
                antigen_start, antigen_end
            ),
            self_reference_match=match,
            predictions=tuple(group["predictions"]),
            crossed_construct_boundaries=crossed_boundaries,
        ))

    coverage = tuple(
        SafetyPredictionCoverage(
            kind=key[0],
            predictor_name=key[1],
            predictor_version=key[2],
            alleles=tuple(record["alleles"]),
            peptide_lengths=tuple(record["peptide_lengths"]),
            prediction_count=record["count"],
        )
        for key, record in coverage_records.items()
    )
    return WindowSafetyAssessment(
        antigen=antigen,
        window_start_offset=window_start,
        window_end_offset=window_end,
        ligands=tuple(ligands),
        coverage=coverage,
        genome_release=genome_release,
        prediction_requests=prediction_requests,
    )


def assess_vaccine_antigen_window(
    mhc_predictor,
    antigen: VaccineAntigen,
    *,
    genome=None,
    host_reference=None,
    mhc_species=None,
    reference_proteome: Optional[ReferenceProteome] = None,
    window_start: int = 0,
    window_end: Optional[int] = None,
    construct_boundaries: tuple[ConstructBoundary, ...] = (),
    prediction_requests: tuple[MHCRequest, ...] = (),
) -> WindowSafetyAssessment:
    """Predict and inventory every ligand emitted for an antigen window.

    Unlike :func:`vaxrank.predict_epitopes`, this API applies no ranking or
    immunogenicity filter. Predictor failures raise ``SafetyAssessmentError``;
    they are never converted into a reassuring empty result.

    ``prediction_requests`` declares required model/version/kind, allele and
    length combinations before inference. Omitting it records unassessed
    coverage; it never derives an expected scope from returned predictions.
    """
    prediction_requests = _normalize_prediction_requests(prediction_requests)
    from .input_scope import InputScope, validate_host_taxon
    host_scope = InputScope(mhc_species=mhc_species)
    if host_reference is not None:
        from .host_reference import HostReference
        host_reference = HostReference.load(host_reference)
        host_scope = host_reference.validate(host_scope, genome=genome)
        if reference_proteome is not None:
            raise ValueError('Pass host_reference or reference_proteome, not both')
    if genome is not None and reference_proteome is not None:
        raise ValueError("Pass genome or reference_proteome, not both")
    if reference_proteome is None and genome is None and host_reference is None:
        raise ValueError(
            "Safety assessment requires a genome or reference proteome"
        )
    if reference_proteome is not None:
        expected_exclusions = frozenset(antigen.self_reference_excluded_gene_ids)
        actual_exclusions = frozenset(
            getattr(reference_proteome, "excluded_gene_ids", ())
        )
        if actual_exclusions != expected_exclusions:
            raise ValueError(
                "Reference proteome exclusions do not match antigen policy"
            )

    if window_end is None:
        window_end = len(antigen.amino_acids)
    if window_start < 0 or window_end > len(antigen.amino_acids):
        raise ValueError("Safety window lies outside the vaccine antigen")
    if window_start >= window_end:
        raise ValueError("Safety window must have positive length")
    sequence = antigen.amino_acids[window_start:window_end]
    source_name = antigen.source_identifier or antigen.gene_name or "antigen"
    predictor = (
        mhc_predictor
        if isinstance(mhc_predictor, TopiaryPredictor)
        else TopiaryPredictor(models=[mhc_predictor])
    )
    try:
        predictions_df = predictor.predict_from_named_sequences({
            source_name: sequence,
        })
    except Exception as error:
        raise SafetyAssessmentError(
            f"MHC safety prediction failed for {source_name!r}: {type(error).__name__}: {error}"
        ) from error

    if (host_reference is not None or genome is not None or mhc_species is not None) and not predictions_df.empty:
        reference = host_reference.proteome.reference if host_reference is not None else genome
        validate_host_taxon(host_scope, reference, 'Final product prediction',
                            tuple(a for a in predictions_df.allele if a))

    matches = None
    if genome is not None or host_reference is not None:
        # Use the existing provenance-complete batch matcher, not a membership
        # index followed by a second full proteome traversal for source names.
        peptides = () if predictions_df.empty else tuple(dict.fromkeys(predictions_df["peptide"]))
        matches = (host_reference.matches(peptides, antigen) if host_reference is not None
                   else self_reference_matches(peptides, antigen, genome))

    genome_release = (str(host_reference.proteome.reference.annotation_version or '')
                      if host_reference is not None else str(getattr(genome, "release", "") or ""))
    return safety_assessment_from_prediction_frame(
        predictions_df,
        antigen=antigen,
        reference_proteome=reference_proteome,
        self_reference_results=matches,
        window_start=window_start,
        window_end=window_end,
        construct_boundaries=construct_boundaries,
        genome_release=genome_release,
        expected_source_name=source_name,
        prediction_requests=prediction_requests,
    )
