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

"""AI-ready ``tumor_board_dossier.json``, deterministic safety-gate checks,
and audited ``--selection-overrides`` replay for human Immunogenomics Tumor
Boards and automated AI reviewers (openvax/vaxrank#922)."""

from __future__ import annotations

import hashlib
import json
import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from numbers import Integral, Real
from pathlib import Path
from typing import Any

import yaml

from .mhc_allele_status import normalize_mhc_allele_name
from .version import __version__


DOSSIER_SCHEMA = "vaxrank.tumor_board_dossier.v1"
OVERRIDES_SCHEMA = "vaxrank.tumor_board_overrides.v1"
VALID_DECISIONS = ("Accept", "Review", "Reject")
VALID_REVIEWER_KINDS = ("human", "ai")


class TumorBoardValidationError(ValueError):
    """Raised when ``tumor_board_overrides.json`` violates integrity,
    citation, or deterministic safety-gate rules."""


@dataclass(frozen=True)
class TumorBoardPolicy:
    """Explicit per-trial policy for deterministic hard safety gates, soft
    review flags, and override validation.

    Configurable under ``tumor_board:`` in a per-trial YAML policy.
    """
    forbid_override_exact_unsafe_self: bool = True
    forbid_override_all_mhc_lost: bool = True
    max_normal_alt_vaf: float = 0.02
    min_retained_mhc_score: float = 0.0
    require_dossier_sha256_match: bool = True
    require_citation_keys: bool = True
    require_rationale: bool = True
    max_gravy_review_threshold: float = 2.0
    min_rna_alt_reads_review_threshold: int = 3
    flag_dna_only_proxy_for_review: bool = True

    def __post_init__(self):
        for flag in (
            "forbid_override_exact_unsafe_self",
            "forbid_override_all_mhc_lost",
            "require_dossier_sha256_match",
            "require_citation_keys",
            "require_rationale",
            "flag_dna_only_proxy_for_review",
        ):
            if not isinstance(getattr(self, flag), bool):
                raise ValueError(f"tumor_board.{flag} must be a boolean")
        for name, lo, hi in (
            ("max_normal_alt_vaf", 0.0, 1.0),
            ("min_retained_mhc_score", 0.0, None),
            ("max_gravy_review_threshold", -5.0, 5.0),
        ):
            val = getattr(self, name)
            if isinstance(val, bool) or not isinstance(val, Real) or not math.isfinite(val):
                raise ValueError(f"tumor_board.{name} must be a finite number")
            if float(val) < lo or (hi is not None and float(val) > hi):
                raise ValueError(f"tumor_board.{name} out of bounds [{lo}, {hi}]")
        if (isinstance(self.min_rna_alt_reads_review_threshold, bool)
                or not isinstance(self.min_rna_alt_reads_review_threshold, int)
                or self.min_rna_alt_reads_review_threshold < 0):
            raise ValueError("tumor_board.min_rna_alt_reads_review_threshold must be an integer >= 0")

    @classmethod
    def resolve(cls, value=None) -> TumorBoardPolicy:
        if value is None:
            return cls()
        if isinstance(value, cls):
            return value
        if not isinstance(value, dict):
            raise TypeError(
                f"tumor_board policy must be a mapping or TumorBoardPolicy; got {type(value).__name__}"
            )
        defaults = cls().to_dict()
        unknown = set(value) - set(defaults)
        if unknown:
            raise ValueError("Unknown tumor_board policy fields: %s" % ", ".join(sorted(unknown)))
        merged = {k: (defaults[k] if value.get(k) is None else value[k]) for k in defaults}
        return cls(**merged)

    def to_dict(self) -> dict[str, Any]:
        return {
            "forbid_override_exact_unsafe_self": self.forbid_override_exact_unsafe_self,
            "forbid_override_all_mhc_lost": self.forbid_override_all_mhc_lost,
            "max_normal_alt_vaf": float(self.max_normal_alt_vaf),
            "min_retained_mhc_score": float(self.min_retained_mhc_score),
            "require_dossier_sha256_match": self.require_dossier_sha256_match,
            "require_citation_keys": self.require_citation_keys,
            "require_rationale": self.require_rationale,
            "max_gravy_review_threshold": float(self.max_gravy_review_threshold),
            "min_rna_alt_reads_review_threshold": self.min_rna_alt_reads_review_threshold,
            "flag_dna_only_proxy_for_review": self.flag_dna_only_proxy_for_review,
        }


@dataclass(frozen=True)
class TumorBoardDecision:
    """One audited human or AI decision for a candidate in the dossier."""
    candidate_id: str
    decision: str
    rationale: str = ""
    confidence: float | None = None
    cited_evidence_keys: tuple[str, ...] = field(default_factory=tuple)

    def __post_init__(self):
        cid = str(self.candidate_id or "").strip()
        if not cid:
            raise TumorBoardValidationError("Override decision requires a non-empty candidate_id")
        object.__setattr__(self, "candidate_id", cid)
        if self.decision not in VALID_DECISIONS:
            raise TumorBoardValidationError(
                f"Decision for {cid!r} must be one of {VALID_DECISIONS}; got {self.decision!r}"
            )
        if self.confidence is not None:
            if (isinstance(self.confidence, bool)
                    or not isinstance(self.confidence, Real)
                    or not math.isfinite(self.confidence)
                    or not 0.0 <= float(self.confidence) <= 1.0):
                raise TumorBoardValidationError(
                    f"Confidence for {cid!r} must be in [0.0, 1.0]; got {self.confidence!r}"
                )
            object.__setattr__(self, "confidence", float(self.confidence))
        keys = tuple(str(k).strip() for k in (self.cited_evidence_keys or ()) if str(k).strip())
        object.__setattr__(self, "cited_evidence_keys", keys)
        object.__setattr__(self, "rationale", str(self.rationale or "").strip())

    def to_dict(self) -> dict[str, Any]:
        return {
            "candidate_id": self.candidate_id,
            "decision": self.decision,
            "confidence": self.confidence,
            "cited_evidence_keys": list(self.cited_evidence_keys),
            "rationale": self.rationale,
        }


@dataclass(frozen=True)
class TumorBoardOverrides:
    """Shared override bundle produced by either the interactive HTML review UI
    or an automated AI reviewer."""
    dossier_sha256: str
    reviewer_id: str
    reviewer_kind: str = "human"
    decisions: tuple[TumorBoardDecision, ...] = field(default_factory=tuple)
    policy_sha256: str = ""
    notes: str = ""
    schema: str = OVERRIDES_SCHEMA

    def __post_init__(self):
        if self.schema != OVERRIDES_SCHEMA:
            raise TumorBoardValidationError(
                f"Unsupported overrides schema {self.schema!r}; expected {OVERRIDES_SCHEMA!r}"
            )
        rid = str(self.reviewer_id or "").strip()
        if not rid:
            raise TumorBoardValidationError("Overrides bundle requires a non-empty reviewer_id")
        object.__setattr__(self, "reviewer_id", rid)
        rk = str(self.reviewer_kind or "human").strip().lower()
        if rk not in VALID_REVIEWER_KINDS:
            raise TumorBoardValidationError(
                f"reviewer_kind must be one of {VALID_REVIEWER_KINDS}; got {rk!r}"
            )
        object.__setattr__(self, "reviewer_kind", rk)
        object.__setattr__(self, "dossier_sha256", str(self.dossier_sha256 or "").strip())
        object.__setattr__(self, "decisions", tuple(self.decisions))

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": self.schema,
            "dossier_sha256": self.dossier_sha256,
            "reviewer_id": self.reviewer_id,
            "reviewer_kind": self.reviewer_kind,
            "policy_sha256": self.policy_sha256,
            "notes": self.notes,
            "decisions": [d.to_dict() for d in self.decisions],
        }


def normalize_report_payload(value: Any) -> Any:
    """Recursively normalize a tumor board report payload into YAML/JSON-safe primitives.

    Converts ``Mapping`` subclasses (such as ``OrderedDict`` from deserialized
    replay metadata) into plain ``dict`` objects preserving key order,
    ``tuple``/``set``/``frozenset`` into ``list``, 0-d NumPy scalars into
    Python primitives, string/integer enums into plain ``str``/``int``, and
    non-finite floats into ``None``.
    """
    if value is None:
        return None
    if isinstance(value, bool):
        return bool(value)
    if isinstance(value, str):
        return value if type(value) is str else str(value)
    if hasattr(value, "item") and getattr(value, "ndim", None) == 0:
        return normalize_report_payload(value.item())
    if isinstance(value, Integral):
        return int(value)
    if isinstance(value, Real):
        f = float(value)
        return f if math.isfinite(f) else None
    if isinstance(value, Mapping):
        return {
            normalize_report_payload(k): normalize_report_payload(v)
            for k, v in value.items()
        }
    if isinstance(value, (list, tuple)):
        return [normalize_report_payload(item) for item in value]
    if isinstance(value, (set, frozenset)):
        return [
            normalize_report_payload(item)
            for item in sorted(value, key=lambda x: (type(x).__name__, repr(x)))
        ]
    return value


def _canonical_sha256(obj: Any) -> str:
    payload = json.dumps(
        normalize_report_payload(obj),
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    )
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def _finite_or_none(val: Any) -> float | None:
    if val is None or isinstance(val, bool):
        return None
    if isinstance(val, Real):
        f = float(val)
        return round(f, 6) if math.isfinite(f) else None
    return None


def _flatten_evidence_keys(layers: dict[str, Any]) -> list[str]:
    keys: list[str] = []
    for layer_name, body in layers.items():
        if isinstance(body, dict):
            keys.append(layer_name)
            for k in body:
                keys.append(f"{layer_name}.{k}")
    return sorted(keys)


def _candidate_identifier(source: Any, vp: Any, rank: int) -> str:
    antigen = getattr(vp, "antigen", None)
    desc = getattr(source, "short_description", None)
    if desc:
        source_id = getattr(antigen, "source_identifier", None) if antigen is not None else None
        if isinstance(source_id, str) and source_id.startswith(f"{desc}:"):
            return source_id
        return str(desc)
    if antigen is not None and getattr(antigen, "display_identifier", None):
        return str(antigen.display_identifier)
    gene = getattr(antigen, "gene_name", None) if antigen is not None else None
    return f"C{rank:03d}:{gene or 'candidate'}"


@dataclass(frozen=True)
class AssignedTumorBoardCandidate:
    """One ranked candidate paired with its unique deterministic dossier ID."""

    rank: int
    source: Any
    vaccine_peptides: tuple[Any, ...]
    base_id: str
    candidate_id: str


def assign_candidate_ids(
    ranked_variants_with_vaccine_peptides,
) -> list[AssignedTumorBoardCandidate]:
    """Assign unique, deterministic ``candidate_id`` values to ranked entries.

    Natural labels (including labels that already contain a ``#N`` suffix)
    always keep their unmodified text on first occurrence. Duplicate base
    labels receive the lowest ``{base_id}#{k}`` suffix (starting at ``k = 2``)
    that does not collide with any natural label or previously assigned ID.
    """
    non_empty: list[tuple[int, Any, tuple[Any, ...], str]] = []
    for rank_idx, (source, vaccine_peptides) in enumerate(
        ranked_variants_with_vaccine_peptides, start=1
    ):
        if not vaccine_peptides:
            continue
        vp = vaccine_peptides[0]
        base_id = _candidate_identifier(source, vp, rank_idx)
        non_empty.append((rank_idx, source, tuple(vaccine_peptides), base_id))

    natural_ids = {base_id for _, _, _, base_id in non_empty}
    assigned: set[str] = set()
    next_suffix: dict[str, int] = {}
    entries: list[AssignedTumorBoardCandidate] = []

    for rank_idx, source, peptides, base_id in non_empty:
        if base_id not in assigned:
            cid = base_id
            next_suffix[base_id] = 2
        else:
            suffix = next_suffix.get(base_id, 2)
            while True:
                candidate = f"{base_id}#{suffix}"
                suffix += 1
                if candidate not in assigned and candidate not in natural_ids:
                    cid = candidate
                    break
            next_suffix[base_id] = suffix
        assigned.add(cid)
        entries.append(
            AssignedTumorBoardCandidate(
                rank=rank_idx,
                source=source,
                vaccine_peptides=peptides,
                base_id=base_id,
                candidate_id=cid,
            )
        )
    return entries


def _status_by_allele_from_audit(mhc_allele_status: Any) -> dict[str, dict[str, Any]]:
    status_by_allele: dict[str, dict[str, Any]] = {}
    if isinstance(mhc_allele_status, dict):
        for row in mhc_allele_status.get("alleles") or ():
            if isinstance(row, dict) and row.get("allele"):
                status_by_allele[normalize_mhc_allele_name(row["allele"])] = row
    return status_by_allele


def _is_class2_allele(allele: str) -> bool:
    try:
        import mhcgnomes

        parsed = mhcgnomes.parse(
            allele,
            infer_class2_pairing=False,
            raise_on_error=False,
        )
        return bool(getattr(parsed, "is_class2", False))
    except Exception:
        return False


def prediction_is_restricting_binder(pred: Any) -> bool:
    """Return True when a per-allele MHC prediction represents a restricting binder.

    Supports rank-based binders (Class I <= 2%, Class II <= 10%, or <= 5% when
    neither score nor affinity is present), scored weak binders (``score > 0.1``),
    and IC50-only affinity predictions (``0 <= ic50 <= 5000`` nM), while still
    excluding clear non-binders (e.g., 40,000 nM / 65%ile / score 0.002).
    """
    allele = getattr(pred, "allele", None)
    if not allele:
        return False
    kind = str(getattr(pred, "kind", "") or "")
    if kind not in ("pMHC_affinity", "pMHC_presentation", "pMHC_stability", ""):
        return False
    pr = _finite_or_none(getattr(pred, "percentile_rank", None))
    score = _finite_or_none(getattr(pred, "score", None))
    ic50: float | None = None
    if kind == "pMHC_affinity":
        ic50 = _finite_or_none(getattr(pred, "value", None))
        if ic50 is None:
            ic50 = _finite_or_none(getattr(pred, "affinity", None))
    if pr is not None:
        if _is_class2_allele(str(allele)):
            if pr <= 10.0:
                return True
        elif pr <= 2.0:
            return True
        elif score is None and ic50 is None and pr <= 5.0:
            return True
    if score is not None and score > 0.1:
        return True
    if ic50 is not None and 0.0 <= ic50 <= 5000.0:
        return True
    return False


def window_mhc_allele_binding_summary(
    vp: Any,
    status_by_allele: dict[str, dict[str, Any]],
) -> tuple[set[str], bool]:
    """Summarize restricting alleles and whether all restricting alleles are lost/silenced."""
    binding_alleles_set: set[str] = set()
    raw_positive_alleles: set[str] = set()
    retained_positive_alleles: set[str] = set()
    for ep in vp.target_epitopes:
        for allele, sc in (ep.per_allele_scores or {}).items():
            norm_a = normalize_mhc_allele_name(allele)
            binding_alleles_set.add(norm_a)
            sc_val = _finite_or_none(sc)
            if sc_val is not None and sc_val > 0.0:
                if status_by_allele.get(norm_a, {}).get("masked", False):
                    raw_positive_alleles.add(norm_a)
                else:
                    retained_positive_alleles.add(norm_a)
        for pred in ep.predictions_flat():
            if pred.allele:
                norm_a = normalize_mhc_allele_name(pred.allele)
                binding_alleles_set.add(norm_a)
                if prediction_is_restricting_binder(pred):
                    raw_positive_alleles.add(norm_a)

    if retained_positive_alleles:
        all_lost = False
    elif raw_positive_alleles:
        all_lost = all(
            status_by_allele.get(a, {}).get("masked", False)
            for a in raw_positive_alleles
        )
    elif binding_alleles_set:
        all_lost = all(
            status_by_allele.get(a, {}).get("masked", False)
            for a in binding_alleles_set
        )
    else:
        all_lost = False
    return binding_alleles_set, all_lost


def _hard_gates_from_signals(
    *,
    only_exact_self: bool,
    normal_alt_vaf: float | None,
    all_mhc_lost_or_silenced: bool,
    retained_score: float | None,
    policy: TumorBoardPolicy,
) -> list[dict[str, str]]:
    hard_gates: list[dict[str, str]] = []
    if policy.forbid_override_exact_unsafe_self and only_exact_self:
        hard_gates.append({
            "gate": "exact_unsafe_self_only",
            "detail": "Candidate has exact self-proteome epitopes and zero targetable epitopes.",
            "evidence_key": "safety_and_autoimmunity.only_exact_self_epitopes",
        })
    if normal_alt_vaf is not None and normal_alt_vaf > policy.max_normal_alt_vaf:
        hard_gates.append({
            "gate": "normal_alt_leakage",
            "detail": (
                f"Normal alt VAF {normal_alt_vaf:.4f} exceeds policy maximum "
                f"{policy.max_normal_alt_vaf:.4f}."
            ),
            "evidence_key": "genomic_telemetry.normal_alt_vaf",
        })
    if policy.forbid_override_all_mhc_lost and all_mhc_lost_or_silenced:
        hard_gates.append({
            "gate": "all_restricting_mhc_lost_or_silenced",
            "detail": "All binding MHC alleles for this candidate are confirmed lost or silenced.",
            "evidence_key": "tumor_evolution_and_mhc.all_restricting_mhc_lost_or_silenced",
        })
    if policy.min_retained_mhc_score > 0.0 and (
        retained_score is None or retained_score < policy.min_retained_mhc_score
    ):
        score_desc = (
            "non-finite/missing"
            if retained_score is None
            else f"{retained_score:.3f}"
        )
        hard_gates.append({
            "gate": "below_min_retained_mhc_score",
            "detail": (
                f"Retained MHC epitope score ({score_desc}) < "
                f"policy minimum {policy.min_retained_mhc_score:.3f}."
            ),
            "evidence_key": "immunogenicity_and_geometry.target_epitope_count",
        })
    return hard_gates


def evaluate_window_hard_gates(
    vp: Any,
    *,
    status_by_allele: dict[str, dict[str, Any]],
    policy: TumorBoardPolicy,
    normal_alt_vaf: float | None = None,
) -> list[dict[str, str]]:
    """Evaluate all deterministic hard safety gates on a single ``VaccinePeptide`` window."""
    only_exact_self = bool(len(vp.self_epitopes) > 0 and len(vp.target_epitopes) == 0)
    _, all_mhc_lost = window_mhc_allele_binding_summary(vp, status_by_allele)
    retained_score = _finite_or_none(vp.target_epitope_score)
    return _hard_gates_from_signals(
        only_exact_self=only_exact_self,
        normal_alt_vaf=normal_alt_vaf,
        all_mhc_lost_or_silenced=all_mhc_lost,
        retained_score=retained_score,
        policy=policy,
    )


def evaluate_candidate_hard_gates(
    cand: dict[str, Any],
    policy: TumorBoardPolicy,
) -> list[dict[str, str]]:
    """Re-evaluate deterministic hard safety gates from a dossier candidate under ``policy``."""
    safety = cand.get("safety_and_autoimmunity") or {}
    genomic = cand.get("genomic_telemetry") or {}
    mhc = cand.get("tumor_evolution_and_mhc") or {}
    return _hard_gates_from_signals(
        only_exact_self=bool(safety.get("only_exact_self_epitopes", False)),
        normal_alt_vaf=_finite_or_none(genomic.get("normal_alt_vaf")),
        all_mhc_lost_or_silenced=bool(mhc.get("all_restricting_mhc_lost_or_silenced", False)),
        retained_score=_finite_or_none(cand.get("target_epitope_score")),
        policy=policy,
    )


def _merge_hard_gates(*gate_lists: Sequence[dict[str, str]]) -> list[dict[str, str]]:
    merged: list[dict[str, str]] = []
    seen: set[str] = set()
    for gates in gate_lists:
        for gate in gates or ():
            name = str(gate.get("gate", ""))
            if name and name not in seen:
                seen.add(name)
                merged.append(gate)
    return merged


def build_tumor_board_dossier(
    ranked_variants_with_vaccine_peptides,
    *,
    patient_id: str = "",
    cancer_type: str | None = None,
    cancer_lineage: str | None = None,
    mhc_alleles: list[str] | tuple[str, ...] | None = None,
    mhc_allele_status: dict[str, Any] | None = None,
    dna_vaf_by_variant: dict | None = None,
    products: dict[str, list] | None = None,
    clonality_bundle: Any = None,
    longitudinal_observations: dict[str, Any] | None = None,
    oncovirus_classification: dict[str, Any] | None = None,
    policy: TumorBoardPolicy | dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Assemble the machine-readable, 6-layer ``tumor_board_dossier.json``
    bundle with deterministic hard safety gates and soft review flags.
    """
    pol = TumorBoardPolicy.resolve(policy)
    dna_vaf_by_variant = dna_vaf_by_variant or {}
    products = products or {}

    status_by_allele = _status_by_allele_from_audit(mhc_allele_status)
    apm_disrupted = (
        list((mhc_allele_status or {}).get("apm", {}).get("disrupted_genes", ()))
        if isinstance((mhc_allele_status or {}).get("apm"), dict)
        else []
    )

    # Map emitted product names & peptide pools by amino-acid sequence
    products_by_aa: dict[str, list[str]] = {}
    pool_by_aa: dict[str, int] = {}
    for modality, constructs in products.items():
        for construct in constructs or ():
            if modality == "peptide":
                seq = getattr(construct, "sequence", "")
                if seq:
                    products_by_aa.setdefault(seq, []).append(construct.name)
                    pool = (getattr(construct, "components", None) or {}).get("pool")
                    if pool is not None:
                        pool_by_aa[seq] = pool
            elif modality == "mrna":
                for ag in getattr(construct, "antigens", ()) or ():
                    seq = ag.get("aa") if isinstance(ag, dict) else ""
                    if seq:
                        products_by_aa.setdefault(seq, []).append(construct.name)

    normalized_alleles = [
        normalize_mhc_allele_name(a) for a in (mhc_alleles or ()) if str(a or "").strip()
    ]

    oncovirus_by_peptide = (
        oncovirus_classification.get("ligands", {})
        if isinstance(oncovirus_classification, dict)
        else {}
    )

    candidates = []
    hard_failed_count = 0
    review_flagged_count = 0

    for entry in assign_candidate_ids(ranked_variants_with_vaccine_peptides):
        rank_idx = entry.rank
        source = entry.source
        vaccine_peptides = entry.vaccine_peptides
        vp = vaccine_peptides[0]
        base_id = entry.base_id
        candidate_id = entry.candidate_id

        fragment = getattr(vp, "mutant_protein_fragment", None)
        antigen = getattr(vp, "antigen", None)
        gene_name = (
            getattr(antigen, "gene_name", None)
            or getattr(fragment, "gene_name", None)
            or (getattr(source, "gene_names", None) or [""])[0]
            or ""
        )
        source_kind = getattr(antigen, "kind", None) or ("variant" if fragment is not None else "antigen")
        aa = vp.amino_acids

        # Layer 1: Genomic / read-artifact telemetry
        vaf_info = None
        try:
            vaf_info = dna_vaf_by_variant.get(source)
        except TypeError:
            vaf_info = None
        if vaf_info is None:
            vaf_info = (
                dna_vaf_by_variant.get(base_id)
                or dna_vaf_by_variant.get(getattr(source, "short_description", None))
                or {}
            )
        if not isinstance(vaf_info, dict):
            vaf_info = {"tumor_vaf": _finite_or_none(vaf_info)}
        raw_normal_vaf = vaf_info.get("normal_alt_vaf")
        if raw_normal_vaf is None:
            raw_normal_vaf = vaf_info.get("normal_vaf")
        normal_alt_vaf = _finite_or_none(raw_normal_vaf)
        raw_tumor_vaf = vaf_info.get("tumor_vaf")
        if raw_tumor_vaf is None:
            raw_tumor_vaf = vaf_info.get("vaf")
        genomic_telemetry = {
            "chr": getattr(source, "contig", None),
            "pos": getattr(source, "original_start", None),
            "ref": getattr(source, "original_ref", None),
            "alt": getattr(source, "original_alt", None),
            "tumor_vaf": _finite_or_none(raw_tumor_vaf),
            "tumor_depth": vaf_info.get("tumor_depth"),
            "normal_alt_vaf": normal_alt_vaf,
            "normal_depth": vaf_info.get("normal_depth"),
            "strand_bias_pvalue": _finite_or_none(vaf_info.get("strand_bias_pvalue")),
            "read_end_bias": _finite_or_none(vaf_info.get("read_end_bias")),
            "soft_clip_fraction": _finite_or_none(vaf_info.get("soft_clip_fraction")),
            "homopolymer_context": vaf_info.get("homopolymer_context"),
        }

        # Layer 2: Transcriptomic / isoform integrity
        n_rna_alt = getattr(fragment, "n_alt_reads", None) if fragment is not None else None
        n_rna_ref = getattr(fragment, "n_ref_reads", None) if fragment is not None else None
        n_rna_sup = (
            getattr(fragment, "n_alt_reads_supporting_protein_sequence", None)
            if fragment is not None else None
        )
        proxy_tpm = getattr(fragment, "proxy_expression_tpm", None) if fragment is not None else None
        proxy_cancer = getattr(fragment, "proxy_expression_cancer_code", "") if fragment is not None else ""
        is_dna_proxy = bool(proxy_tpm is not None or (fragment is not None and (n_rna_alt or 0) == 0 and proxy_cancer))
        transcriptomic_integrity = {
            "n_rna_alt_reads": n_rna_alt,
            "n_rna_ref_reads": n_rna_ref,
            "n_rna_alt_supporting_sequence": n_rna_sup,
            "transcript_ids": list(getattr(antigen, "transcript_ids", ()) or ()),
            "is_dna_only_proxy": is_dna_proxy,
            "proxy_expression_tpm": _finite_or_none(proxy_tpm),
            "proxy_expression_cancer_code": proxy_cancer or None,
        }
        if source_kind == "fusion":
            metadata = dict(getattr(antigen, "source_metadata", ()))
            for key in ("dna_reconciliation_status", "dna_sv_id", "dna_sv_type"):
                genomic_telemetry[key] = metadata.get(key)
            distance = metadata.get("dna_distance_bp")
            genomic_telemetry["dna_distance_bp"] = int(distance) if distance is not None else None
            for key in ("fusion_caller", "fusion_evidence_id", "fusion_breakpoint1",
                        "fusion_breakpoint2", "specimen_id", "sequence_provenance"):
                transcriptomic_integrity[key] = metadata.get(key)
            for key in ("junction_reads", "spanning_fragments"):
                value = metadata.get(key)
                transcriptomic_integrity[key] = int(value) if value is not None else None

        # Layer 3: Tumor evolution & MHC presentation competence
        binding_alleles_set, all_mhc_lost_or_silenced = window_mhc_allele_binding_summary(
            vp, status_by_allele
        )

        allele_statuses_here = {
            a: {
                "effective_status": status_by_allele[a]["effective_status"],
                "dna_status": status_by_allele[a].get("dna_status", "unknown"),
                "rna_status": status_by_allele[a].get("rna_status", "unknown"),
                "loss_mechanism": status_by_allele[a].get("loss_mechanism", "unknown"),
                "badge": status_by_allele[a]["badge"],
                "masked": status_by_allele[a]["masked"],
                "caveats": status_by_allele[a]["caveats"],
            }
            for a in sorted(binding_alleles_set)
            if a in status_by_allele
        }
        active_mhc_alleles = sorted(
            a for a in binding_alleles_set
            if not status_by_allele.get(a, {}).get("masked", False)
        )
        masked_mhc_alleles = sorted(
            a for a in binding_alleles_set
            if status_by_allele.get(a, {}).get("masked", False)
        )
        tumor_evolution_and_mhc = {
            "source_species": getattr(antigen, "species", None),
            "mhc_alleles_binding": sorted(binding_alleles_set),
            "active_mhc_alleles": active_mhc_alleles,
            "masked_mhc_alleles": masked_mhc_alleles,
            "mhc_allele_status": allele_statuses_here,
            "all_restricting_mhc_lost_or_silenced": all_mhc_lost_or_silenced,
            "apm_disrupted_genes": apm_disrupted,
        }
        clonality_rec = None
        if clonality_bundle is not None:
            clonality_rec = clonality_bundle.lookup(
                antigen_id=base_id, variant=source, gene_name=gene_name,
            )
            if clonality_rec is not None:
                tumor_evolution_and_mhc["clonality"] = clonality_rec.to_dict()
        if longitudinal_observations:
            from .longitudinal_observations import candidate_assessments

            assessments = candidate_assessments(longitudinal_observations, antigen, source)
            if assessments:
                tumor_evolution_and_mhc["longitudinal_observations"] = assessments

        # Layer 4: Immunogenicity & epitope geometry (scan all target epitopes;
        # prefer unmasked/retained alleles for best_rank/best_allele)
        top_epitopes = []
        best_rank_retained = None
        best_allele_retained = None
        best_rank_any = None
        best_allele_any = None
        ms_supported = False
        for idx_ep, ep in enumerate(vp.target_epitopes):
            if getattr(ep, "ms_increment", 0.0) or getattr(ep, "ms_scoring", None):
                ms_supported = True
            ep_best_rank_retained = None
            ep_best_allele_retained = None
            ep_best_rank_any = None
            ep_best_allele_any = None
            ep_active_alleles: set[str] = set()
            ep_masked_alleles: set[str] = set()
            for pred in ep.predictions_flat():
                pr = _finite_or_none(pred.percentile_rank)
                if pr is None:
                    continue
                if ep_best_rank_any is None or pr < ep_best_rank_any:
                    ep_best_rank_any = pr
                    ep_best_allele_any = pred.allele
                norm_pred_a = normalize_mhc_allele_name(pred.allele) if pred.allele else ""
                is_masked = status_by_allele.get(norm_pred_a, {}).get("masked", False)
                if norm_pred_a:
                    if is_masked:
                        ep_masked_alleles.add(norm_pred_a)
                    else:
                        ep_active_alleles.add(norm_pred_a)
                if not is_masked and (ep_best_rank_retained is None or pr < ep_best_rank_retained):
                    ep_best_rank_retained = pr
                    ep_best_allele_retained = pred.allele
            if ep_best_rank_any is not None and (best_rank_any is None or ep_best_rank_any < best_rank_any):
                best_rank_any = ep_best_rank_any
                best_allele_any = ep_best_allele_any
            if ep_best_rank_retained is not None and (
                best_rank_retained is None or ep_best_rank_retained < best_rank_retained
            ):
                best_rank_retained = ep_best_rank_retained
                best_allele_retained = ep_best_allele_retained
            if idx_ep < 5:
                ep_best_rank = ep_best_rank_retained if ep_best_rank_retained is not None else ep_best_rank_any
                ep_best_allele = ep_best_allele_retained if ep_best_rank_retained is not None else ep_best_allele_any
                ep_is_masked = bool(ep_masked_alleles and not ep_active_alleles)
                ep_mask_reason: str | None = None
                if ep_is_masked:
                    norm_best = normalize_mhc_allele_name(ep_best_allele) if ep_best_allele else ""
                    st_entry = status_by_allele.get(norm_best) or next(
                        (status_by_allele[a] for a in sorted(ep_masked_alleles) if a in status_by_allele),
                        {},
                    )
                    mech = st_entry.get("loss_mechanism")
                    eff = st_entry.get("effective_status")
                    ep_mask_reason = (
                        str(mech)
                        if mech and mech != "unknown"
                        else (str(eff) if eff and eff != "unknown" else "mhc_allele_masked")
                    )
                ep_entry: dict[str, Any] = {
                    "sequence": ep.sequence,
                    "offset": ep.offset,
                    "overlaps_mutation": bool(ep.overlaps_mutation),
                    "best_percentile_rank": ep_best_rank,
                    "best_allele": ep_best_allele,
                    "active_alleles": sorted(ep_active_alleles),
                    "masked_alleles": sorted(ep_masked_alleles),
                    "masked": ep_is_masked,
                    "mask_reason": ep_mask_reason,
                    "score": _finite_or_none(sum((ep.per_allele_scores or {}).values())),
                }
                wt_comp = getattr(ep, "reference_comparator", None)
                wt_by_key = {
                    (p.kind, p.predictor_name or "", p.predictor_version or "", p.allele or ""): p
                    for p in (wt_comp.predictions_flat() if wt_comp is not None else ())
                }
                for kind_key, field_name in (
                    ("immunogenicity", "immunogenicity"),
                    ("foreignness", "foreignness"),
                    ("pMHC_stability", "stability"),
                ):
                    kind_records = []
                    for pred in ep.predictions_flat():
                        if pred.kind != kind_key:
                            continue
                        rec: dict[str, Any] = {
                            "predictor_name": pred.predictor_name or "",
                            "predictor_version": pred.predictor_version or "",
                            "allele": pred.allele or "",
                            "score": _finite_or_none(pred.score),
                            "value": _finite_or_none(pred.value),
                            "percentile_rank": _finite_or_none(pred.percentile_rank),
                        }
                        ctx = getattr(pred, "measurement_context", None)
                        semantics = getattr(ctx, "score_semantics", None) if ctx is not None else None
                        if semantics:
                            rec["score_semantics"] = semantics
                        wt_match = wt_by_key.get(
                            (kind_key, pred.predictor_name or "", pred.predictor_version or "", pred.allele or "")
                        )
                        if wt_match is not None:
                            rec["wt_score"] = _finite_or_none(wt_match.score)
                        kind_records.append(rec)
                    if kind_records:
                        ep_entry[field_name] = kind_records
                if oncovirus_classification is not None:
                    vir_info = oncovirus_by_peptide.get(ep.sequence)
                    if vir_info is not None:
                        ep_entry["ligand_source"] = vir_info["source"]
                        if vir_info.get("virus"):
                            ep_entry["viral_source"] = (
                                f"{vir_info['virus']}:{vir_info.get('protein', '')}".rstrip(":")
                            )
                top_epitopes.append(ep_entry)
        best_rank = best_rank_retained if best_rank_retained is not None else best_rank_any
        best_allele = best_allele_retained if best_rank_retained is not None else best_allele_any
        immunogenicity_and_geometry = {
            "target_epitope_count": len(vp.target_epitopes),
            "best_percentile_rank": best_rank,
            "best_allele": best_allele,
            "ms_supported": ms_supported,
            "top_epitopes": top_epitopes,
        }
        if oncovirus_classification is not None:
            immunogenicity_and_geometry["viral_epitope_count"] = sum(
                1
                for ep in vp.target_epitopes
                if oncovirus_by_peptide.get(ep.sequence, {}).get("source") == "viral"
            )

        # Layer 5: Safety & autoimmunity
        exact_self_count = len(vp.self_epitopes)
        targetable_aa = (
            sum(iv.end - iv.start for iv in antigen.targetable_mask.intervals)
            if antigen is not None and getattr(antigen, "targetable_mask", None) is not None
            else len(aa)
        )
        normal_obs = getattr(antigen, "normal_observations", ()) if antigen is not None else ()
        safety_and_autoimmunity = {
            "exact_self_overlap_count": exact_self_count,
            "targetable_aa_count": targetable_aa,
            "self_epitope_score": _finite_or_none(vp.self_epitope_score),
            "normal_observations_count": len(normal_obs or ()),
            "only_exact_self_epitopes": bool(exact_self_count > 0 and len(vp.target_epitopes) == 0),
        }

        # Layer 6: Construct & manufacturability
        mfg = vp.manufacturability_scores
        max_gravy = _finite_or_none(getattr(mfg, "max_7mer_gravy_score", None))
        construct_and_manufacturability = {
            "length_aa": len(aa),
            "max_7mer_gravy": max_gravy,
            "cterm_7mer_gravy": _finite_or_none(getattr(mfg, "cterm_7mer_gravy_score", None)),
            "cysteine_count": getattr(mfg, "cysteine_count", None),
            "difficult_n_terminal": bool(getattr(mfg, "difficult_n_terminal_residue", False)),
            "aspartate_proline_bonds": getattr(mfg, "aspartate_proline_bond_count", None),
            "emitted_products": products_by_aa.get(aa, []),
            "peptide_pool": pool_by_aa.get(aa),
        }

        layers = {
            "genomic_telemetry": genomic_telemetry,
            "transcriptomic_integrity": transcriptomic_integrity,
            "tumor_evolution_and_mhc": tumor_evolution_and_mhc,
            "immunogenicity_and_geometry": immunogenicity_and_geometry,
            "safety_and_autoimmunity": safety_and_autoimmunity,
            "construct_and_manufacturability": construct_and_manufacturability,
        }

        # Deterministic hard safety/technical gates
        retained_score = _finite_or_none(vp.target_epitope_score)
        hard_gates = _hard_gates_from_signals(
            only_exact_self=bool(safety_and_autoimmunity["only_exact_self_epitopes"]),
            normal_alt_vaf=normal_alt_vaf,
            all_mhc_lost_or_silenced=all_mhc_lost_or_silenced,
            retained_score=retained_score,
            policy=pol,
        )
        secondary_window_hard_gates = []
        for win_idx, sec_vp in enumerate(vaccine_peptides[1:], start=1):
            sec_gates = evaluate_window_hard_gates(
                sec_vp,
                status_by_allele=status_by_allele,
                policy=pol,
                normal_alt_vaf=normal_alt_vaf,
            )
            if sec_gates:
                secondary_window_hard_gates.append({
                    "window_index": win_idx,
                    "amino_acids": sec_vp.amino_acids,
                    "hard_gate_failures": sec_gates,
                })

        # Nuanced soft review flags (trade-offs for human ITB or AI review)
        review_flags: list[dict[str, str]] = []
        if genomic_telemetry.get("dna_reconciliation_status") == "RNA_ONLY":
            review_flags.append({
                "flag": "rna_only_fusion",
                "detail": "The fusion caller reported RNA support without a corroborating DNA call. "
                          "Review the junction evidence and specimen provenance.",
                "evidence_key": "genomic_telemetry.dna_reconciliation_status",
            })
        if pol.flag_dna_only_proxy_for_review and is_dna_proxy:
            detail = (
                "Expression relies on patient bulk-RNA gene TPM "
                "(no variant-covering alt RNA reads)."
                if proxy_cancer == "patient_bulk_rna"
                else "Expression relies on cohort proxy (no direct tumor RNA reads)."
            )
            review_flags.append({
                "flag": "dna_only_proxy_expression",
                "detail": detail,
                "evidence_key": "transcriptomic_integrity.is_dna_only_proxy",
            })
        if (not is_dna_proxy
                and n_rna_alt is not None
                and n_rna_alt < pol.min_rna_alt_reads_review_threshold):
            review_flags.append({
                "flag": "low_rna_alt_reads",
                "detail": (
                    f"Tumor RNA alt reads ({n_rna_alt}) below review threshold "
                    f"({pol.min_rna_alt_reads_review_threshold})."
                ),
                "evidence_key": "transcriptomic_integrity.n_rna_alt_reads",
            })
        if max_gravy is not None and max_gravy > pol.max_gravy_review_threshold:
            review_flags.append({
                "flag": "high_hydrophobicity",
                "detail": (
                    f"Max 7-mer GRAVY ({max_gravy:.2f}) exceeds review threshold "
                    f"({pol.max_gravy_review_threshold:.2f})."
                ),
                "evidence_key": "construct_and_manufacturability.max_7mer_gravy",
            })
        if apm_disrupted:
            review_flags.append({
                "flag": "apm_pathway_disruption",
                "detail": f"APM disruption reported in {', '.join(apm_disrupted)}.",
                "evidence_key": "tumor_evolution_and_mhc.apm_disrupted_genes",
            })
        if any(
            st.get("effective_status") == "unresolvable"
            for st in allele_statuses_here.values()
        ):
            review_flags.append({
                "flag": "mhc_allele_unresolvable",
                "detail": "One or more restricting MHC alleles have unresolvable expression status.",
                "evidence_key": "tumor_evolution_and_mhc.mhc_allele_status",
            })
        if clonality_rec is not None:
            if clonality_rec.clonality_status == "lost":
                review_flags.append({
                    "flag": "lost_in_latest_timepoint",
                    "detail": "Antigen was present in earlier timepoint(s) but absent in latest tumor sample.",
                    "evidence_key": "tumor_evolution_and_mhc.clonality",
                })
            elif clonality_rec.clonality_status == "subclonal":
                review_flags.append({
                    "flag": "subclonal_antigen",
                    "detail": (
                        f"Effective clonality ({clonality_rec.effective_clonality}) indicates "
                        "subclonal tumor representation."
                    ),
                    "evidence_key": "tumor_evolution_and_mhc.clonality",
                })
            if "transcriptional_silencing_or_nmd_suspected" in clonality_rec.divergences:
                review_flags.append({
                    "flag": "transcriptional_silencing_or_nmd_suspected",
                    "detail": "Genomic DNA clonality exceeds scRNA expressional clonality.",
                    "evidence_key": "tumor_evolution_and_mhc.clonality",
                })
            if "caller_discordance" in clonality_rec.divergences:
                review_flags.append({
                    "flag": "clonality_caller_discordance",
                    "detail": "Multiple DNA clonality callers disagreed beyond policy threshold.",
                    "evidence_key": "tumor_evolution_and_mhc.clonality",
                })

        if hard_gates:
            hard_failed_count += 1
            default_rec = "Reject"
        elif review_flags:
            review_flagged_count += 1
            default_rec = "Review"
        else:
            default_rec = "Accept"

        cand_record: dict[str, Any] = {
            "candidate_id": candidate_id,
            "rank": rank_idx,
            "gene_name": gene_name,
            "source_kind": source_kind,
            "source_identifier": base_id,
            "amino_acids": aa,
            "combined_score": _finite_or_none(vp.combined_score),
            "target_epitope_score": _finite_or_none(vp.target_epitope_score),
            "expression_score": (
                _finite_or_none(vp.expression_score)
                if getattr(vp, "mutant_protein_fragment", None) is not None
                else None
            ),
            "default_recommendation": default_rec,
            "hard_gate_failures": hard_gates,
            "review_flags": review_flags,
            "evidence_keys": _flatten_evidence_keys(layers),
            **layers,
        }
        if secondary_window_hard_gates:
            cand_record["secondary_window_hard_gate_failures"] = secondary_window_hard_gates
        candidates.append(cand_record)

    # Compute dossier_sha256 over the candidate evidence preimage excluding
    # post-assembly product/pool annotations so pre-assembly validation and
    # post-assembly interactive HTML export always produce the same hash.
    hash_candidates = []
    for cand in candidates:
        mfg_layer = cand["construct_and_manufacturability"]
        assert isinstance(mfg_layer, dict)
        mfg_copy = {
            k: v
            for k, v in mfg_layer.items()
            if k not in ("emitted_products", "peptide_pool")
        }
        hash_candidates.append({**cand, "construct_and_manufacturability": mfg_copy})

    body = {
        "schema": DOSSIER_SCHEMA,
        "vaxrank_version": __version__,
        "patient_id": str(patient_id or ""),
        "mhc_alleles": normalized_alleles,
        "mhc_allele_status": mhc_allele_status,
        "policy": pol.to_dict(),
        "candidate_count": len(candidates),
        "hard_gate_failed_count": hard_failed_count,
        "review_flagged_count": review_flagged_count,
        "candidates": candidates,
    }
    if cancer_type:
        body["cancer_type"] = cancer_type
        body["cancer_lineage"] = cancer_lineage
    if oncovirus_classification is not None:
        body["oncovirus_catalog"] = {
            "source": oncovirus_classification.get("catalog_source", ""),
            "fasta_sha256": oncovirus_classification.get("catalog_fasta_sha256", ""),
            "protein_count": oncovirus_classification.get("catalog_protein_count", 0),
            "viral_ligand_count": oncovirus_classification.get("viral_ligand_count", 0),
        }
    body = normalize_report_payload(body)
    hash_body = {**body, "candidates": normalize_report_payload(hash_candidates)}
    dossier_sha256 = _canonical_sha256(hash_body)
    return {"dossier_sha256": dossier_sha256, **body}


def write_tumor_board_report(report: dict[str, Any], path: str | Path) -> str:
    """Write a structured tumor board report as YAML (``.yaml``/``.yml``) or JSON."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    suffix = p.suffix.lower()
    normalized = normalize_report_payload(report)
    with open(p, "w", encoding="utf-8") as handle:
        if suffix in (".yaml", ".yml"):
            yaml.safe_dump(normalized, handle, sort_keys=False, allow_unicode=True)
        else:
            json.dump(normalized, handle, indent=2, allow_nan=False)
    return str(p)


build_tumor_board_report = build_tumor_board_dossier
write_tumor_board_dossier = write_tumor_board_report


def _require_optional_str(value: Any, field_name: str, source_label: str) -> str:
    if value is None:
        return ""
    if not isinstance(value, str):
        raise TumorBoardValidationError(
            f"Expected string for {field_name!r} in {source_label}; got {type(value).__name__}"
        )
    return value


def overrides_from_dict(
    data: dict[str, Any],
    *,
    source_label: str = "overrides",
) -> TumorBoardOverrides:
    """Reconstruct a ``TumorBoardOverrides`` bundle from a parsed JSON dict."""
    if not isinstance(data, dict):
        raise TumorBoardValidationError(f"Expected JSON object in {source_label}")
    raw_decisions = data.get("decisions")
    if not isinstance(raw_decisions, list):
        raise TumorBoardValidationError(f"'decisions' must be a list in {source_label}")
    parsed_decisions: list[TumorBoardDecision] = []
    for idx, item in enumerate(raw_decisions, start=1):
        if not isinstance(item, dict):
            raise TumorBoardValidationError(
                f"Decision #{idx} in {source_label} must be a JSON object; got {type(item).__name__}"
            )
        raw_keys = item.get("cited_evidence_keys")
        if raw_keys is None:
            cited_keys: tuple[str, ...] = ()
        elif isinstance(raw_keys, (list, tuple)):
            bad_items = [k for k in raw_keys if not isinstance(k, str)]
            if bad_items:
                raise TumorBoardValidationError(
                    f"Decision #{idx} 'cited_evidence_keys' in {source_label} must contain only strings"
                )
            cited_keys = tuple(raw_keys)
        else:
            raise TumorBoardValidationError(
                f"Decision #{idx} 'cited_evidence_keys' in {source_label} must be a list of strings; "
                f"got {type(raw_keys).__name__}"
            )
        parsed_decisions.append(
            TumorBoardDecision(
                candidate_id=_require_optional_str(
                    item.get("candidate_id"), "candidate_id", source_label
                ),
                decision=_require_optional_str(
                    item.get("decision"), "decision", source_label
                ),
                rationale=_require_optional_str(
                    item.get("rationale"), "rationale", source_label
                ),
                confidence=item.get("confidence"),
                cited_evidence_keys=cited_keys,
            )
        )
    schema = data.get("schema", OVERRIDES_SCHEMA)
    if not isinstance(schema, str):
        raise TumorBoardValidationError(
            f"Expected string for 'schema' in {source_label}; got {type(schema).__name__}"
        )
    reviewer_kind = data.get("reviewer_kind", "human")
    if reviewer_kind is None:
        reviewer_kind = "human"
    elif not isinstance(reviewer_kind, str):
        raise TumorBoardValidationError(
            f"Expected string for 'reviewer_kind' in {source_label}; got {type(reviewer_kind).__name__}"
        )
    return TumorBoardOverrides(
        schema=schema,
        dossier_sha256=_require_optional_str(
            data.get("dossier_sha256"), "dossier_sha256", source_label
        ),
        reviewer_id=_require_optional_str(
            data.get("reviewer_id"), "reviewer_id", source_label
        ),
        reviewer_kind=reviewer_kind,
        policy_sha256=_require_optional_str(
            data.get("policy_sha256"), "policy_sha256", source_label
        ),
        notes=_require_optional_str(data.get("notes"), "notes", source_label),
        decisions=tuple(parsed_decisions),
    )


def load_tumor_board_overrides(path: str | Path) -> TumorBoardOverrides:
    """Load and parse a tumor board overrides bundle (YAML or JSON)."""
    p = Path(path).expanduser().resolve()
    if not p.is_file():
        raise FileNotFoundError(f"Selection overrides file not found: {p}")
    with open(p, encoding="utf-8") as handle:
        if p.suffix.lower() in (".yaml", ".yml"):
            data = yaml.safe_load(handle)
        else:
            data = json.load(handle)
    return overrides_from_dict(data, source_label=str(p))


def validate_and_apply_overrides(
    ranked_variants_with_vaccine_peptides,
    dossier: dict[str, Any],
    overrides: TumorBoardOverrides,
    *,
    policy: TumorBoardPolicy | dict[str, Any] | None = None,
) -> tuple[list, dict[str, Any]]:
    """Deterministically validate ``overrides`` against ``dossier`` and
    ``policy``, blocking hard safety-gate bypasses, then apply decisions to
    ``ranked_variants_with_vaccine_peptides``.

    Returns ``(filtered_ranked, override_audit)``.
    """
    pol = TumorBoardPolicy.resolve(policy if policy is not None else dossier.get("policy"))

    expected_sha = dossier.get("dossier_sha256", "")
    if pol.require_dossier_sha256_match:
        if not overrides.dossier_sha256 or overrides.dossier_sha256 != expected_sha:
            raise TumorBoardValidationError(
                f"Override dossier_sha256 mismatch: got {overrides.dossier_sha256!r}, "
                f"expected {expected_sha!r}. Re-export overrides from the current dossier."
            )

    raw_dossier_candidates = dossier.get("candidates")
    if not isinstance(raw_dossier_candidates, list):
        raise TumorBoardValidationError("Dossier 'candidates' must be a list.")

    by_id: dict[str, dict[str, Any]] = {}
    dossier_ids: list[str] = []
    for idx, cand in enumerate(raw_dossier_candidates, start=1):
        if not isinstance(cand, dict) or not cand.get("candidate_id"):
            raise TumorBoardValidationError(
                f"Dossier candidate at position {idx} is missing a valid 'candidate_id'."
            )
        cid = str(cand["candidate_id"])
        if cid in by_id:
            raise TumorBoardValidationError(
                f"Duplicate candidate_id {cid!r} in tumor board dossier; "
                f"each dossier candidate must have a unique candidate_id."
            )
        by_id[cid] = cand
        dossier_ids.append(cid)

    assigned_entries = assign_candidate_ids(ranked_variants_with_vaccine_peptides)
    ranked_ids = [entry.candidate_id for entry in assigned_entries]
    missing_from_dossier = [cid for cid in ranked_ids if cid not in by_id]
    missing_from_ranked = [cid for cid in dossier_ids if cid not in set(ranked_ids)]
    if missing_from_dossier or missing_from_ranked:
        parts = []
        if missing_from_dossier:
            parts.append(f"ranked entries missing from dossier: {missing_from_dossier}")
        if missing_from_ranked:
            parts.append(f"dossier entries missing from ranked list: {missing_from_ranked}")
        raise TumorBoardValidationError(
            "Ranked candidates do not match tumor board dossier ("
            + "; ".join(parts)
            + "). Rebuild the dossier from the current ranked list before applying overrides."
        )
    if ranked_ids != dossier_ids:
        raise TumorBoardValidationError(
            "Ranked candidate order does not match tumor board dossier "
            f"(ranked={ranked_ids}, dossier={dossier_ids}). "
            "Rebuild the dossier from the current ranked list before applying overrides."
        )
    for entry in assigned_entries:
        cand = by_id[entry.candidate_id]
        vp = entry.vaccine_peptides[0]
        if "amino_acids" in cand and cand["amino_acids"] != vp.amino_acids:
            raise TumorBoardValidationError(
                f"Candidate {entry.candidate_id!r} sequence changed between dossier "
                f"({cand['amino_acids']!r}) and ranked list ({vp.amino_acids!r})."
            )
        if "source_identifier" in cand and cand["source_identifier"] != entry.base_id:
            raise TumorBoardValidationError(
                f"Candidate {entry.candidate_id!r} source_identifier changed between dossier "
                f"({cand['source_identifier']!r}) and ranked list ({entry.base_id!r})."
            )
        if "rank" in cand and cand["rank"] != entry.rank:
            raise TumorBoardValidationError(
                f"Candidate {entry.candidate_id!r} rank changed between dossier "
                f"({cand['rank']!r}) and ranked list ({entry.rank!r})."
            )

    status_by_allele = _status_by_allele_from_audit(dossier.get("mhc_allele_status"))
    effective_hard_gates_by_id: dict[str, list[dict[str, str]]] = {}
    for entry in assigned_entries:
        cand = by_id[entry.candidate_id]
        cand_vaf = _finite_or_none((cand.get("genomic_telemetry") or {}).get("normal_alt_vaf"))
        policy_gates = evaluate_candidate_hard_gates(cand, pol)
        live_primary_gates = evaluate_window_hard_gates(
            entry.vaccine_peptides[0],
            status_by_allele=status_by_allele,
            policy=pol,
            normal_alt_vaf=cand_vaf,
        )
        recorded_gates = (
            list(cand.get("hard_gate_failures") or ())
            if policy is None
            else []
        )
        effective_hard_gates_by_id[entry.candidate_id] = _merge_hard_gates(
            policy_gates,
            live_primary_gates,
            recorded_gates,
        )

    decisions_by_id: dict[str, TumorBoardDecision] = {}

    for dec in overrides.decisions:
        if dec.candidate_id in decisions_by_id:
            raise TumorBoardValidationError(
                f"Duplicate override decision for candidate_id {dec.candidate_id!r}"
            )
        cand = by_id.get(dec.candidate_id)
        if cand is None:
            raise TumorBoardValidationError(
                f"Unknown candidate_id {dec.candidate_id!r} in overrides; "
                f"must match a candidate in the dossier."
            )

        # Hard safety gates cannot be bypassed by Accept OR Review
        hard_gates = effective_hard_gates_by_id.get(dec.candidate_id) or []
        if hard_gates and dec.decision != "Reject":
            gate_names = ", ".join(g["gate"] for g in hard_gates)
            raise TumorBoardValidationError(
                f"Cannot override candidate {dec.candidate_id!r} to {dec.decision!r}: "
                f"failed deterministic hard gate(s): {gate_names}. Only 'Reject' is permitted."
            )

        # Validate cited evidence keys
        valid_keys = set(cand.get("evidence_keys") or ())
        invalid_keys = [k for k in dec.cited_evidence_keys if k not in valid_keys]
        if invalid_keys:
            raise TumorBoardValidationError(
                f"Candidate {dec.candidate_id!r} cites unknown evidence key(s): "
                f"{', '.join(invalid_keys)}"
            )
        if pol.require_citation_keys and not dec.cited_evidence_keys:
            raise TumorBoardValidationError(
                f"Candidate {dec.candidate_id!r} decision {dec.decision!r} must cite "
                f"at least one valid dossier evidence key."
            )
        if pol.require_rationale and (
            dec.decision == "Reject" or dec.decision != cand.get("default_recommendation")
        ) and not dec.rationale:
            raise TumorBoardValidationError(
                f"Candidate {dec.candidate_id!r} decision {dec.decision!r} requires a non-empty rationale."
            )
        decisions_by_id[dec.candidate_id] = dec

    filtered_ranked = []
    rejected_ids: list[str] = []
    auto_rejected_hard_gate_ids: list[str] = []
    accepted_ids: list[str] = []
    review_ids: list[str] = []
    filtered_secondary_windows: list[dict[str, Any]] = []

    for entry in assigned_entries:
        cid = entry.candidate_id
        dec = decisions_by_id.get(cid)
        cand_entry = by_id[cid]
        cand_hard_gates = effective_hard_gates_by_id.get(cid) or []
        if dec is not None and dec.decision == "Reject":
            rejected_ids.append(cid)
            continue
        if cand_hard_gates:
            # Deterministic hard gates cannot be bypassed by omitting the candidate
            rejected_ids.append(cid)
            auto_rejected_hard_gate_ids.append(cid)
            continue
        if dec is not None and dec.decision == "Accept":
            accepted_ids.append(cid)
        elif dec is not None and dec.decision == "Review":
            review_ids.append(cid)
        cand_vaf = _finite_or_none((cand_entry.get("genomic_telemetry") or {}).get("normal_alt_vaf"))
        surviving_windows = [entry.vaccine_peptides[0]]
        for win_idx, sec_vp in enumerate(entry.vaccine_peptides[1:], start=1):
            sec_gates = evaluate_window_hard_gates(
                sec_vp,
                status_by_allele=status_by_allele,
                policy=pol,
                normal_alt_vaf=cand_vaf,
            )
            if sec_gates:
                filtered_secondary_windows.append({
                    "candidate_id": cid,
                    "window_index": win_idx,
                    "amino_acids": sec_vp.amino_acids,
                    "hard_gate_failures": sec_gates,
                })
            else:
                surviving_windows.append(sec_vp)
        filtered_ranked.append((entry.source, surviving_windows))

    audit = {
        "schema": "vaxrank.tumor_board_override_audit.v1",
        "dossier_sha256": expected_sha,
        "reviewer_id": overrides.reviewer_id,
        "reviewer_kind": overrides.reviewer_kind,
        "notes": overrides.notes,
        "policy": pol.to_dict(),
        "total_decisions": len(decisions_by_id),
        "accepted_ids": accepted_ids,
        "review_ids": review_ids,
        "rejected_ids": rejected_ids,
        "auto_rejected_hard_gate_ids": auto_rejected_hard_gate_ids,
        "filtered_secondary_windows": filtered_secondary_windows,
        "decisions": [d.to_dict() for d in overrides.decisions],
    }
    return filtered_ranked, audit
