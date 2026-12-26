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

"""Whole-construct peptide half-life scoring via Topiary's predict_from_named_peptides.

Scores complete final vaccine constructs (not sliding windows or inner MHC
ligands) and preserves a single allele-free observation per
``(construct, kind, predictor, version)``.  ``serum_half_life``,
``blood_half_life``, ``plasma_half_life``, ``peptide_half_life``, and
``systemic_elimination_half_life`` stay distinct from one another and from
allele-specific ``pMHC_stability``.

PlifePred2 native outputs are retained in ``score`` and never interpreted as
verified physical hours by default.  No default biological weighting is applied
to ranking; opt-in ranking explicitly projects the allele-free observation with
``topiary.peptide_view(...)`` only at ranking time.

Issue: openvax/vaxrank#429.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
import math
from numbers import Real
from typing import Any, Optional

import pandas as pd
from serializable import DataclassSerializable
from topiary import KindAccessor, TopiaryPredictor, peptide_view
from topiary.ranking import EvalContext

from .amino_acids import validate_amino_acid_sequence
from .construct_sequence import ConstructSequence


WHOLE_PEPTIDE_HALF_LIFE_KINDS = frozenset({
    "serum_half_life",
    "blood_half_life",
    "plasma_half_life",
    "peptide_half_life",
    "systemic_elimination_half_life",
})

MHC_STABILITY_KIND = "pMHC_stability"

PLIFEPRED2_UNVERIFIED_HOURS_NOTE = (
    "PlifePred2 native scores are model outputs, not verified physical hours, "
    "unless assume_log10_seconds is explicitly opted in."
)


class HalfLifeAssessmentError(RuntimeError):
    """Raised when whole-construct half-life observations violate the contract."""


def _is_missing_scalar(value: Any) -> bool:
    if value is None:
        return True
    if isinstance(value, float) and math.isnan(value):
        return True
    try:
        return bool(pd.isna(value))
    except (TypeError, ValueError):
        return False


def _clean_text(value: Any) -> str:
    if _is_missing_scalar(value):
        return ""
    return str(value).strip()


def _clean_optional_float(value: Any, label: str) -> Optional[float]:
    if _is_missing_scalar(value):
        return None
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(f"Half-life {label} must be a finite number or None, got {value!r}")
    numeric = float(value)
    if not math.isfinite(numeric):
        raise ValueError(f"Half-life {label} must be finite, got {value!r}")
    return numeric


def _normalize_half_life_kind(kind: str) -> str:
    text = _clean_text(kind)
    if not text:
        raise ValueError("Whole-peptide half-life kind is required")
    if text == MHC_STABILITY_KIND or text.lower() in {"pmhc_stability", "stability"}:
        raise ValueError(
            "pMHC_stability is allele-specific peptide-MHC complex stability, "
            "not whole-peptide half-life; keep them distinct"
        )
    if text not in WHOLE_PEPTIDE_HALF_LIFE_KINDS:
        raise ValueError(
            f"Unsupported whole-peptide half-life kind {text!r}; expected one of "
            f"{sorted(WHOLE_PEPTIDE_HALF_LIFE_KINDS)}"
        )
    return text


def _is_plifepred2_name(predictor_name: str) -> bool:
    return "plifepred2" in predictor_name.lower()


@dataclass(frozen=True)
class WholePeptideHalfLifeObservation(DataclassSerializable):
    """Single allele-free whole-construct half-life observation.

    Preserves native ``score`` and physical ``value`` separately so models like
    PlifePred2 never have raw scores silently reinterpreted as verified hours.
    """

    peptide: str
    kind: str
    predictor_name: str
    predictor_version: str
    allele: str = ""
    score: Optional[float] = None
    value: Optional[float] = None
    percentile_rank: Optional[float] = None
    value_units: str = ""
    value_is_verified_hours: bool = False
    source_sequence_name: str = ""
    notes: str = ""

    def __post_init__(self):
        validate_amino_acid_sequence(self.peptide, "Whole-peptide half-life sequence")
        normalized_kind = _normalize_half_life_kind(self.kind)
        object.__setattr__(self, "kind", normalized_kind)
        predictor_name = _clean_text(self.predictor_name)
        predictor_version = _clean_text(self.predictor_version)
        if not predictor_name or not predictor_version:
            raise ValueError("Half-life observation requires predictor_name and predictor_version")
        object.__setattr__(self, "predictor_name", predictor_name)
        object.__setattr__(self, "predictor_version", predictor_version)
        allele = _clean_text(self.allele)
        if allele:
            raise ValueError(
                f"Whole-peptide half-life observation must be allele-free, got allele={allele!r}"
            )
        object.__setattr__(self, "allele", "")
        score = _clean_optional_float(self.score, "score")
        value = _clean_optional_float(self.value, "value")
        percentile_rank = _clean_optional_float(self.percentile_rank, "percentile_rank")
        if percentile_rank is not None and not 0.0 <= percentile_rank <= 100.0:
            raise ValueError("Half-life percentile_rank must be in [0, 100]")
        object.__setattr__(self, "score", score)
        object.__setattr__(self, "value", value)
        object.__setattr__(self, "percentile_rank", percentile_rank)
        if score is None and value is None:
            raise ValueError("Half-life observation requires at least a score or value")
        if type(self.value_is_verified_hours) is not bool:
            raise ValueError("value_is_verified_hours must be a boolean")
        value_units = _clean_text(self.value_units)
        if value is None:
            if self.value_is_verified_hours:
                raise ValueError("Cannot mark missing value as verified hours")
            if value_units:
                raise ValueError("Cannot set value_units when value is None")
        object.__setattr__(self, "value_units", value_units)
        object.__setattr__(self, "source_sequence_name", _clean_text(self.source_sequence_name))
        object.__setattr__(self, "notes", _clean_text(self.notes))

    @property
    def identity(self) -> tuple[str, str, str]:
        return (self.kind, self.predictor_name, self.predictor_version)

    @property
    def is_plifepred2(self) -> bool:
        return _is_plifepred2_name(self.predictor_name)

    def to_topiary_row(self, source_sequence_name: Optional[str] = None) -> dict[str, Any]:
        """Convert to one canonical allele-free Topiary output row."""
        return {
            "source_sequence_name": (
                self.source_sequence_name if source_sequence_name is None else source_sequence_name
            ),
            "peptide": self.peptide,
            "peptide_offset": 0,
            "peptide_length": len(self.peptide),
            "allele": "",
            "kind": self.kind,
            "score": self.score,
            "value": self.value,
            "affinity": None,
            "percentile_rank": self.percentile_rank,
            "prediction_method_name": self.predictor_name,
            "predictor_version": self.predictor_version,
            "n_flank": "",
            "c_flank": "",
        }


@dataclass(frozen=True)
class ConstructHalfLifeAssessment(DataclassSerializable):
    """Immutable whole-construct half-life evidence inventory."""

    construct_name: str
    construct_identity: str
    sequence: str
    status: str
    observations: tuple[WholePeptideHalfLifeObservation, ...] = field(default_factory=tuple)
    reason_codes: tuple[str, ...] = field(default_factory=tuple)
    error_message: str = ""

    def __post_init__(self):
        validate_amino_acid_sequence(self.sequence, "Construct half-life sequence")
        if not _clean_text(self.construct_name) or not _clean_text(self.construct_identity):
            raise ValueError("Construct half-life assessment requires construct name and identity")
        if self.status not in {"observations_returned", "no_observations", "unassessed", "failed"}:
            raise ValueError(f"Unknown construct half-life status {self.status!r}")
        observations = tuple(sorted(
            self.observations,
            key=lambda obs: obs.identity,
        ))
        seen: set[tuple[str, str, str]] = set()
        for obs in observations:
            if not isinstance(obs, WholePeptideHalfLifeObservation):
                raise ValueError("Half-life observations must be WholePeptideHalfLifeObservation")
            if obs.peptide != self.sequence:
                raise ValueError(
                    "Half-life observation peptide does not match the complete final construct"
                )
            if obs.identity in seen:
                raise ValueError(f"Duplicate half-life observation for {obs.identity!r}")
            seen.add(obs.identity)
        object.__setattr__(self, "observations", observations)
        reasons = tuple(sorted(set(self.reason_codes)))
        if any(not isinstance(code, str) or not code for code in reasons):
            raise ValueError("Half-life reason_codes must be nonempty strings")
        object.__setattr__(self, "reason_codes", reasons)
        object.__setattr__(self, "error_message", _clean_text(self.error_message))
        if bool(observations) != (self.status == "observations_returned"):
            raise ValueError("Half-life status disagrees with returned observations")
        if self.status != "observations_returned" and not reasons:
            raise ValueError("Missing half-life observations require a reason_code")
        if self.status == "failed" and not self.error_message:
            raise ValueError("Failed half-life assessment requires an error_message")

    def observations_for_kind(self, kind: str) -> tuple[WholePeptideHalfLifeObservation, ...]:
        """Return observations matching one specific whole-peptide half-life kind."""
        normalized = _normalize_half_life_kind(kind)
        return tuple(obs for obs in self.observations if obs.kind == normalized)

    def to_topiary_dataframe(self) -> pd.DataFrame:
        """Return a canonical allele-free Topiary DataFrame for cache IO and ranking."""
        columns = [
            "source_sequence_name",
            "peptide",
            "peptide_offset",
            "peptide_length",
            "allele",
            "kind",
            "score",
            "value",
            "affinity",
            "percentile_rank",
            "prediction_method_name",
            "predictor_version",
            "n_flank",
            "c_flank",
        ]
        if not self.observations:
            return pd.DataFrame(columns=columns)
        rows = [
            obs.to_topiary_row(source_sequence_name=self.construct_identity)
            for obs in self.observations
        ]
        return pd.DataFrame(rows, columns=columns)


def _wrap_topiary_predictor(predictor: Any) -> TopiaryPredictor:
    if isinstance(predictor, TopiaryPredictor):
        return predictor
    return TopiaryPredictor(models=[predictor])


def _observations_from_frame(
    frame: pd.DataFrame,
    construct: ConstructSequence,
    *,
    allowed_kinds: frozenset[str],
    plifepred2_value_verified_hours: bool,
) -> tuple[WholePeptideHalfLifeObservation, ...]:
    if frame is None or len(frame) == 0:
        return ()
    required_cols = {"peptide", "kind", "prediction_method_name", "predictor_version"}
    missing_cols = required_cols - set(frame.columns)
    if missing_cols:
        raise HalfLifeAssessmentError(
            f"Half-life prediction frame missing required columns: {sorted(missing_cols)}"
        )
    observations: list[WholePeptideHalfLifeObservation] = []
    seen: set[tuple[str, str, str]] = set()
    for row in frame.to_dict(orient="records"):
        source_name = _clean_text(row.get("source_sequence_name")) if "source_sequence_name" in frame.columns else ""
        if source_name and source_name != construct.cache_identity:
            continue
        peptide = _clean_text(row["peptide"])
        if peptide != construct.sequence:
            raise HalfLifeAssessmentError(
                f"Whole-construct half-life prediction returned inner or mismatched peptide "
                f"{peptide!r} instead of complete final construct {construct.sequence!r}"
            )
        if "peptide_offset" in frame.columns and not _is_missing_scalar(row["peptide_offset"]):
            if int(row["peptide_offset"]) != 0:
                raise HalfLifeAssessmentError(
                    f"Whole-construct half-life row must have peptide_offset=0, got {row['peptide_offset']!r}"
                )
        if "peptide_length" in frame.columns and not _is_missing_scalar(row["peptide_length"]):
            if int(row["peptide_length"]) != len(construct.sequence):
                raise HalfLifeAssessmentError(
                    f"Whole-construct half-life row peptide_length {row['peptide_length']!r} "
                    f"does not match final construct length {len(construct.sequence)}"
                )
        allele = _clean_text(row["allele"]) if "allele" in frame.columns else ""
        if allele:
            raise HalfLifeAssessmentError(
                f"Whole-construct half-life observation must be allele-free, got allele={allele!r}"
            )
        raw_kind = _clean_text(row["kind"])
        try:
            kind = _normalize_half_life_kind(raw_kind)
        except ValueError as error:
            raise HalfLifeAssessmentError(str(error)) from error
        if kind not in allowed_kinds:
            raise HalfLifeAssessmentError(
                f"Half-life kind {kind!r} not in allowed kinds {sorted(allowed_kinds)}"
            )
        predictor_name = _clean_text(row["prediction_method_name"])
        predictor_version = _clean_text(row["predictor_version"])
        score = _clean_optional_float(row["score"], "score") if "score" in frame.columns else None
        value = _clean_optional_float(row["value"], "value") if "value" in frame.columns else None
        percentile_rank = (
            _clean_optional_float(row["percentile_rank"], "percentile_rank")
            if "percentile_rank" in frame.columns
            else None
        )
        is_plife = _is_plifepred2_name(predictor_name)
        if value is not None:
            value_units = "hours"
            verified = bool(plifepred2_value_verified_hours) if is_plife else True
        else:
            value_units = ""
            verified = False
        notes = PLIFEPRED2_UNVERIFIED_HOURS_NOTE if (is_plife and not verified) else ""
        obs = WholePeptideHalfLifeObservation(
            peptide=peptide,
            kind=kind,
            predictor_name=predictor_name,
            predictor_version=predictor_version,
            allele="",
            score=score,
            value=value,
            percentile_rank=percentile_rank,
            value_units=value_units,
            value_is_verified_hours=verified,
            source_sequence_name=source_name or construct.cache_identity,
            notes=notes,
        )
        if obs.identity in seen:
            raise HalfLifeAssessmentError(
                f"Duplicate allele-free half-life observation for {obs.identity!r} on {construct.name!r}"
            )
        seen.add(obs.identity)
        observations.append(obs)
    return tuple(observations)


def assess_construct_half_life(
    construct: ConstructSequence,
    half_life_predictor: Any = None,
    *,
    allowed_kinds: frozenset[str] = WHOLE_PEPTIDE_HALF_LIFE_KINDS,
    plifepred2_value_verified_hours: bool = False,
) -> ConstructHalfLifeAssessment:
    """Assess whole-peptide half-life for one complete final construct.

    Always calls ``TopiaryPredictor.predict_from_named_peptides`` on the exact
    complete final construct sequence — never ``predict_from_fragments`` or
    sliding-window protein scanning.
    """
    if not isinstance(construct, ConstructSequence):
        raise ValueError("Whole-construct half-life assessment requires a ConstructSequence")
    normalized_allowed = frozenset(_normalize_half_life_kind(k) for k in allowed_kinds)
    reason = construct.sequence_prediction_unassessed_reason
    if reason is None and half_life_predictor is None:
        reason = "half_life_predictor_not_requested"
    if reason:
        return ConstructHalfLifeAssessment(
            construct_name=construct.name,
            construct_identity=construct.cache_identity,
            sequence=construct.sequence,
            status="unassessed",
            reason_codes=(reason,),
        )
    predictor = _wrap_topiary_predictor(half_life_predictor)
    try:
        frame = predictor.predict_from_named_peptides(
            {construct.cache_identity: construct.sequence}
        )
        observations = _observations_from_frame(
            frame,
            construct,
            allowed_kinds=normalized_allowed,
            plifepred2_value_verified_hours=plifepred2_value_verified_hours,
        )
    except Exception as error:
        return ConstructHalfLifeAssessment(
            construct_name=construct.name,
            construct_identity=construct.cache_identity,
            sequence=construct.sequence,
            status="failed",
            reason_codes=("half_life_prediction_failed",),
            error_message=str(error) or type(error).__name__,
        )
    if not observations:
        return ConstructHalfLifeAssessment(
            construct_name=construct.name,
            construct_identity=construct.cache_identity,
            sequence=construct.sequence,
            status="no_observations",
            reason_codes=("no_half_life_observations_emitted",),
        )
    return ConstructHalfLifeAssessment(
        construct_name=construct.name,
        construct_identity=construct.cache_identity,
        sequence=construct.sequence,
        status="observations_returned",
        observations=observations,
    )


def assess_constructs_half_life(
    constructs: Sequence[ConstructSequence],
    half_life_predictor: Any = None,
    *,
    allowed_kinds: frozenset[str] = WHOLE_PEPTIDE_HALF_LIFE_KINDS,
    plifepred2_value_verified_hours: bool = False,
) -> tuple[ConstructHalfLifeAssessment, ...]:
    """Batch whole-construct half-life assessment using one predict_from_named_peptides call."""
    records = tuple(constructs)
    if any(not isinstance(record, ConstructSequence) for record in records):
        raise ValueError("Whole-construct half-life assessment requires ConstructSequence records")
    normalized_allowed = frozenset(_normalize_half_life_kind(k) for k in allowed_kinds)
    if half_life_predictor is None or not records:
        return tuple(
            assess_construct_half_life(
                record,
                None,
                allowed_kinds=normalized_allowed,
                plifepred2_value_verified_hours=plifepred2_value_verified_hours,
            )
            for record in records
        )
    eligible = {
        record.cache_identity: record.sequence
        for record in records
        if record.sequence_prediction_unassessed_reason is None
    }
    frame = None
    batch_error: Optional[str] = None
    if eligible:
        predictor = _wrap_topiary_predictor(half_life_predictor)
        try:
            frame = predictor.predict_from_named_peptides(eligible)
        except Exception as error:
            batch_error = str(error) or type(error).__name__
    assessments: list[ConstructHalfLifeAssessment] = []
    for record in records:
        reason = record.sequence_prediction_unassessed_reason
        if reason:
            assessments.append(ConstructHalfLifeAssessment(
                construct_name=record.name,
                construct_identity=record.cache_identity,
                sequence=record.sequence,
                status="unassessed",
                reason_codes=(reason,),
            ))
            continue
        if batch_error is not None:
            assessments.append(ConstructHalfLifeAssessment(
                construct_name=record.name,
                construct_identity=record.cache_identity,
                sequence=record.sequence,
                status="failed",
                reason_codes=("half_life_prediction_failed",),
                error_message=batch_error,
            ))
            continue
        try:
            observations = _observations_from_frame(
                frame if frame is not None else pd.DataFrame(),
                record,
                allowed_kinds=normalized_allowed,
                plifepred2_value_verified_hours=plifepred2_value_verified_hours,
            )
        except Exception as error:
            assessments.append(ConstructHalfLifeAssessment(
                construct_name=record.name,
                construct_identity=record.cache_identity,
                sequence=record.sequence,
                status="failed",
                reason_codes=("half_life_prediction_failed",),
                error_message=str(error) or type(error).__name__,
            ))
            continue
        if not observations:
            assessments.append(ConstructHalfLifeAssessment(
                construct_name=record.name,
                construct_identity=record.cache_identity,
                sequence=record.sequence,
                status="no_observations",
                reason_codes=("no_half_life_observations_emitted",),
            ))
        else:
            assessments.append(ConstructHalfLifeAssessment(
                construct_name=record.name,
                construct_identity=record.cache_identity,
                sequence=record.sequence,
                status="observations_returned",
                observations=observations,
            ))
    return tuple(assessments)


@dataclass(frozen=True)
class ConstructHalfLifeRankEntry:
    """Explicit ranking breakdown for one final construct."""

    construct_name: str
    construct_identity: str
    sequence: str
    base_score: float
    total_score: float
    half_life_kind: Optional[str] = None
    half_life_field: Optional[str] = None
    half_life_weight: float = 0.0
    projected_half_life: Optional[float] = None
    half_life_contribution: float = 0.0
    half_life_status: str = "unweighted"
    projected_alleles: tuple[str, ...] = ()


def rank_construct_audits_with_half_life(
    audits: Sequence[Any],
    *,
    base_scores: Mapping[str, float],
    half_life_kind: Optional[str] = None,
    half_life_weight: float = 0.0,
    half_life_field: str = "score",
    predictor_name: Optional[str] = None,
    require_verified_hours: bool = True,
    alleles: Sequence[str] = (),
) -> list[ConstructHalfLifeRankEntry]:
    """Opt-in ranking of final constructs projecting allele-free half-life via peptide_view.

    Default ``half_life_weight`` is ``0.0`` (no default biological weighting
    without independent validation).  When ``half_life_weight > 0``, the single
    allele-free half-life observation for each construct is projected onto the
    construct's allele groups exclusively via ``topiary.peptide_view(...)``
    during ranking, leaving the underlying stored observations allele-free.
    """
    if isinstance(half_life_weight, bool) or not isinstance(half_life_weight, Real) or not math.isfinite(half_life_weight):
        raise ValueError(f"half_life_weight must be a finite number, got {half_life_weight!r}")
    weight = float(half_life_weight)
    if weight < 0.0:
        raise ValueError("half_life_weight must be nonnegative")
    if half_life_field not in {"score", "value"}:
        raise ValueError(f"half_life_field must be 'score' or 'value', got {half_life_field!r}")
    normalized_kind = _normalize_half_life_kind(half_life_kind) if half_life_kind is not None else None
    if weight > 0.0 and normalized_kind is None:
        raise ValueError("Nonzero half_life_weight requires an explicit half_life_kind")

    audit_list = list(audits)
    if not audit_list:
        return []

    for audit in audit_list:
        construct = audit.construct
        if construct.name not in base_scores:
            raise ValueError(f"Missing base_score for construct {construct.name!r}")
        base_val = float(base_scores[construct.name])
        if not math.isfinite(base_val):
            raise ValueError(f"Base score for construct {construct.name!r} must be finite")

    projected_by_identity: dict[str, tuple[Optional[float], tuple[str, ...], str]] = {}
    if weight > 0.0 and normalized_kind is not None:
        rows: list[dict[str, Any]] = []
        alleles_by_identity: dict[str, tuple[str, ...]] = {}
        unverified_identities: set[str] = set()
        for audit in audit_list:
            construct = audit.construct
            cid = construct.cache_identity
            construct_alleles = list(dict.fromkeys(alleles))
            if not construct_alleles and getattr(audit, "mhc_assessment", None) is not None:
                found: list[str] = []
                for cov in audit.mhc_assessment.coverage:
                    found.extend(cov.alleles)
                construct_alleles = list(dict.fromkeys(found))
            if not construct_alleles:
                construct_alleles = [""]
            alleles_by_identity[cid] = tuple(a for a in construct_alleles if a)
            for allele in construct_alleles:
                rows.append({
                    "source_sequence_name": cid,
                    "peptide": construct.sequence,
                    "peptide_offset": 0,
                    "peptide_length": len(construct.sequence),
                    "allele": allele,
                    "kind": "pMHC_affinity",
                    "score": float(base_scores[construct.name]),
                    "value": None,
                    "affinity": None,
                    "percentile_rank": None,
                    "prediction_method_name": "vaxrank_base_score",
                    "predictor_version": "1",
                    "n_flank": "",
                    "c_flank": "",
                })
            assessment = getattr(audit, "half_life_assessment", None)
            if assessment is None or assessment.status != "observations_returned":
                continue
            for obs in assessment.observations_for_kind(normalized_kind):
                if predictor_name and obs.predictor_name.lower() != predictor_name.lower():
                    continue
                if half_life_field == "value":
                    if obs.value is None:
                        continue
                    if require_verified_hours and not obs.value_is_verified_hours:
                        unverified_identities.add(cid)
                        continue
                rows.append(obs.to_topiary_row(source_sequence_name=cid))

        df = pd.DataFrame(rows)
        ctx = EvalContext(df, group_keys=["source_sequence_name", "peptide", "allele"])
        accessor = KindAccessor(normalized_kind, method=predictor_name)
        field_node = accessor.score if half_life_field == "score" else accessor.value
        projected = peptide_view(field_node).eval(ctx)

        for audit in audit_list:
            construct = audit.construct
            cid = construct.cache_identity
            key_alleles = alleles_by_identity[cid] or ("",)
            vals = [
                projected.get((cid, construct.sequence, allele))
                for allele in key_alleles
            ]
            finite_vals = [float(v) for v in vals if not _is_missing_scalar(v) and math.isfinite(float(v))]
            if finite_vals:
                projected_by_identity[cid] = (finite_vals[0], alleles_by_identity[cid], "projected")
            elif cid in unverified_identities:
                projected_by_identity[cid] = (None, alleles_by_identity[cid], "unverified_hours_excluded")
            else:
                projected_by_identity[cid] = (None, alleles_by_identity[cid], "missing")

    entries: list[tuple[int, ConstructHalfLifeRankEntry]] = []
    for idx, audit in enumerate(audit_list):
        construct = audit.construct
        if construct.name not in base_scores:
            raise ValueError(f"Missing base_score for construct {construct.name!r}")
        base_val = float(base_scores[construct.name])
        if not math.isfinite(base_val):
            raise ValueError(f"Base score for construct {construct.name!r} must be finite")
        if weight == 0.0:
            entry = ConstructHalfLifeRankEntry(
                construct_name=construct.name,
                construct_identity=construct.cache_identity,
                sequence=construct.sequence,
                base_score=base_val,
                total_score=base_val,
                half_life_kind=normalized_kind,
                half_life_field=half_life_field if normalized_kind else None,
                half_life_weight=0.0,
                projected_half_life=None,
                half_life_contribution=0.0,
                half_life_status="unweighted",
            )
        else:
            proj_val, proj_alleles, hl_status = projected_by_identity.get(
                construct.cache_identity, (None, (), "missing")
            )
            contrib = weight * proj_val if proj_val is not None else 0.0
            entry = ConstructHalfLifeRankEntry(
                construct_name=construct.name,
                construct_identity=construct.cache_identity,
                sequence=construct.sequence,
                base_score=base_val,
                total_score=base_val + contrib,
                half_life_kind=normalized_kind,
                half_life_field=half_life_field,
                half_life_weight=weight,
                projected_half_life=proj_val,
                half_life_contribution=contrib,
                half_life_status=hl_status,
                projected_alleles=proj_alleles,
            )
        entries.append((idx, entry))

    entries.sort(key=lambda pair: (-pair[1].total_score, pair[0]))
    return [entry for _, entry in entries]
