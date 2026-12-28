# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0

"""Peptide and CandidateEpitope types used by ``VaccinePeptide``.

  ``Peptide`` — one amino-acid sequence + flanks + multi-axis
  binding predictions. Base shape used for reference comparator
  peptides (WT pair, nearest_self, nearest_vital_self, nearest_nonCTA,
  nearest_oncovirus, …) and as the parent of ``CandidateEpitope``.

  ``CandidateEpitope(Peptide)`` — the vaccine-candidate peptide
  itself plus a ``comparators`` dict of reference peptides + a few
  source-context flags. Inherits Peptide's fields, so accessors
  like ``ce.sequence`` / ``ce.predictions_for(...)`` work directly
  on the candidate (no ``.mutant`` indirection). Source-agnostic:
  works for mutation-derived neoepitopes, oncoviral peptides,
  CTAs, etc. Future safety / homology features (#254 / #257 /
  #258) populate the comparators dict with their respective
  peptides; today only ``'wt'`` is canonical.

## Storage shape

``predictions`` is a *natively nested* dict:
``{kind: {predictor_name: {predictor_version: tuple[Prediction, ...]}}}``.

The leaf tuple holds whatever ``mhctools.Prediction`` records exist
for that ``(kind, predictor, version)`` triple. Allele is a *record
property*, not a structural key — that way:

- ``proteasome_cleavage`` / ``antigen_processing`` (no allele) live
  cleanly as one-element leaves.
- ``pMHC_affinity`` / ``pMHC_stability`` (one record per allele)
  live as N-element leaves.
- ``pMHC_presentation`` lives as N-element leaves under mhctools'
  current per-allele emission (mhcflurry-pres deconvolutes across
  alleles internally; mhctools calls it per-allele to capture each
  allele's score — see ``mhctools/mhcflurry.py`` line 246).

The constructor accepts either nested form *or* a flat
``list``/``tuple`` of ``Prediction`` records for producer
ergonomics — flat input is auto-grouped on construction.
``predictions_flat()`` flattens back out for serialization or
iteration.

## Disambiguation contract

mhctools' ``Prediction.score`` is normalized so higher = better
*within one predictor*. Cross-predictor ``max(score)`` is
meaningless — mhcflurry's score scale and netmhcpan's score scale
are independent transforms. So ``best(kind)`` and
``predictions_for(kind)`` raise when multiple predictors emitted
``kind`` and the caller hasn't passed ``predictor=``.

Versions, however, *do* auto-resolve: when one predictor has
multiple ``predictor_version`` strings on file (e.g. mhcflurry
2.1.0 and 2.1.1 both ran), the leaf accessor defaults to the most
recent version (PEP 440 ordering). Pass ``version=`` to pin.

## Parametric scoring

``best`` uses ``Prediction.score`` (mhctools' normalized
higher-is-better axis). For a different ranking axis, use
``predictions_for(...)`` to get the leaf tuple and rank yourself —
the records expose ``value`` (e.g. IC50) and ``percentile_rank``
alongside ``score``.

Higher-level *peptide* ranking across the report is driven by the
topiary DSL (``EpitopeConfig.score_expr`` / row-frame
``apply_filter``); ``best`` is the per-record primitive and stays
deliberately simple.

## Kind aliases

Defers to ``topiary.ranking.KIND_ALIASES`` for canonical resolution
(``ba`` / ``el`` / ``aff`` / ``ic50`` / ``presentation`` / etc. →
canonical ``pMHC_*``). vaxrank does not maintain its own alias
table. Requires topiary >= 5.12.0 (public name).

Issue: openvax/vaxrank#282 (replaces).
"""

from __future__ import annotations

import copy
import math
from dataclasses import dataclass, field, replace as _dc_replace
from typing import TYPE_CHECKING, Any, Optional

from packaging.version import InvalidVersion, Version
from serializable import DataclassSerializable
from topiary.ranking import KIND_ALIASES as _KIND_ALIASES

from .native_serialization import from_native_json, to_native_json

if TYPE_CHECKING:
    from mhctools.pred import Prediction
    from .vaccine_antigen import SelfReferenceMatch
    from .input_scope import InputProvenance


def _resolve_kind(kind: str) -> str:
    """Map an alias / case-variant onto the canonical
    ``mhctools.Prediction.kind`` string. Defers to topiary's
    kind-alias table so vaxrank doesn't fork the canonical list.
    Unknown inputs pass through unchanged."""
    return _KIND_ALIASES.get(kind.lower(), kind)


def _nan_safe(x) -> tuple[bool, float]:
    """Wrap a float so it sorts deterministically even when NaN or
    None. Python's ``sorted`` is undefined on NaN keys (NaN
    comparisons return False both ways), and ``None`` doesn't
    compare with floats at all. Returns ``(is_missing, x_or_zero)``
    — NaN / None entries sort *after* finite ones; within the
    missing bucket they all tie at ``(True, 0.0)`` and stable sort
    preserves their relative order from the preceding key
    components, which is the best we can do."""
    if x is None:
        return (True, 0.0)
    is_nan = math.isnan(x)
    return (is_nan, 0.0 if is_nan else x)


def sort_versions(versions) -> list:
    """Canonical ordering for ``predictor_version`` strings.

    Public because two layers now depend on it agreeing: the leaf accessors
    below, and :func:`vaxrank.epitope_dsl.resolve_default_versions`, which
    resolves an unqualified DSL reference. If those two ordered versions
    differently the object API and the DSL would disagree about the same
    candidate — which is openvax/vaxrank#362, and is what resolving through
    one function prevents.

    Sorts ``predictor_version`` strings: legacy / unparseable
    strings come first (lex-sorted), valid PEP 440 versions follow
    oldest → newest. The last element is therefore the *most recent*
    valid version when any are valid, else the last legacy string
    lex-sorted — that's what the leaf accessors default to."""
    parsed, fallback = [], []
    for v in versions:
        try:
            parsed.append((Version(v), v))
        except (InvalidVersion, TypeError):
            fallback.append(v)
    return sorted(fallback) + [v for _, v in sorted(parsed)]


_IS_STATED = None
_STATED_STR_CACHE: dict[str, str] = {}


def stated_or_blank(value):
    """Collapse every spelling of "the source stated nothing" onto ``""``.

    A missing identity field arrives as ``None`` from mhctools, as ``NaN``
    from a frame, as ``""`` from vaxrank's own builders, and as the literal
    string ``"nan"`` from anything through ``astype(str)``. They mean one
    thing and have to behave as one thing, because vaxrank both *keys* on
    these fields (the nested prediction store, the DSL frame's group
    columns) and *orders* on them (:meth:`predictions_flat`). Four spellings
    meant one predictor's evidence split across buckets that unqualified
    access could not reach, and ``sorted`` raising ``TypeError`` as soon as
    two of the spellings had different types.

    ``topiary.is_stated`` decides what counts as stated, so the two packages
    cannot disagree about which values are real.

    ``""`` is the right target on both axes, for different reasons. A
    version nobody stated is simply absent. An allele nobody stated is
    *allele-free* — a legitimate, load-bearing value: peptide-level
    predictions have no allele, and ``""`` is the group they live in.
    """
    global _IS_STATED
    if type(value) is str:
        cached = _STATED_STR_CACHE.get(value)
        if cached is not None:
            return cached
        if _IS_STATED is None:
            from topiary import is_stated
            _IS_STATED = is_stated
        result = value if _IS_STATED(value) else ""
        if len(_STATED_STR_CACHE) < 4096:
            _STATED_STR_CACHE[value] = result
        return result
    if _IS_STATED is None:
        from topiary import is_stated
        _IS_STATED = is_stated
    return value if _IS_STATED(value) else ""


def canonical_prediction(prediction):
    """Return ``prediction`` with its identity fields stated or blank.

    :func:`stated_or_blank` was first applied only where vaxrank keyed or
    ordered on these fields, leaving the record itself carrying whatever
    the producer wrote. That fixed the buckets and the sorts and nothing
    else: roughly sixty call sites read ``p.allele`` directly, and each one
    that asks ``if p.allele`` to mean "is this allele-scoped" gets the wrong
    answer for NaN and for the string "nan", both of which are truthy.

    Normalizing the record once, on the way in, makes the invariant hold
    everywhere instead of at whichever call sites were remembered. Nothing
    is lost: the four spellings carry no information beyond "the producer
    stated nothing", and which way it said nothing is not a fact worth
    keeping.
    """
    allele = stated_or_blank(prediction.allele)
    version = stated_or_blank(prediction.predictor_version)
    if allele == prediction.allele and version == prediction.predictor_version:
        return prediction
    return _dc_replace(
        prediction, allele=allele, predictor_version=version)


def copy_predictions_mapping(predictions: dict) -> dict:
    """Copy the mutable ``{kind: {predictor: {version: tuple}}}`` spine.

    The leaf ``Prediction`` objects are frozen/immutable; copying only the
    mutable dict levels (and any non-tuple leaf container) preserves full
    mutation isolation across sliced instances without deepcopying every
    ``Prediction`` object.
    """
    return {
        kind: {
            predictor: {
                version: (
                    records if isinstance(records, tuple)
                    else list(records) if isinstance(records, list)
                    else copy.deepcopy(records)
                )
                for version, records in by_version.items()
            }
            for predictor, by_version in by_predictor.items()
        }
        for kind, by_predictor in predictions.items()
    }


def _group_predictions(predictions) -> dict:
    """Flat ``Sequence[Prediction]`` → nested
    ``{kind: {predictor: {version: tuple}}}``. Producer-friendly:
    most call sites already have a flat list of ``Prediction``s
    coming out of mhctools / topiary."""
    nested: dict = {}
    for p in predictions:
        p = canonical_prediction(p)
        (nested.setdefault(p.kind, {})
               .setdefault(p.predictor_name, {})
               .setdefault(p.predictor_version, [])
               .append(p))
    return {
        k: {pn: {pv: tuple(records) for pv, records in by_version.items()}
            for pn, by_version in by_predictor.items()}
        for k, by_predictor in nested.items()
    }


# Reserved comparator names. Open-ended — callers can add new ones —
# but these are the canonical entries vaxrank knows about today or
# will populate as the related issues land. Documented here so
# downstream readers know what to expect.
COMPARATOR_WT = 'wt'                                # same position, ref allele
COMPARATOR_NEAREST_SELF = 'nearest_self'            # closest self-peptide (#254)
COMPARATOR_NEAREST_VITAL_SELF = 'nearest_vital_self'  # closest in vital tissues (#254)
COMPARATOR_NEAREST_NONCTA = 'nearest_nonCTA'        # closest non-CTA self (#257)
COMPARATOR_NEAREST_ONCOVIRUS = 'nearest_oncovirus'  # closest oncoviral peptide (#258)


# Source-class constants — what the candidate was *derived from*.
# Open-ended (callers can introduce new classes); these are the
# canonical entries vaxrank knows about today.
SOURCE_CLASS_MUTATION = 'mutation'  # somatic-mutation-derived neoepitope
SOURCE_CLASS_VIRUS = 'virus'        # oncoviral / pathogen-derived
SOURCE_CLASS_SELF = 'self'          # self-protein-derived (CTAs, overexpressed
                                    # WT targets, lineage antigens, etc.)


@dataclass(frozen=True)
class Peptide(DataclassSerializable):
    """One peptide sequence + flanking residues + (optional) MHC
    binding predictions.

    Generic — the same shape is used for reference comparator
    peptides (WT pair, nearest_self, …) and is the base class for
    ``CandidateEpitope`` (the vaccine-candidate itself). When a
    comparator carries predictions, it's answering "does the
    patient's MHC also bind this comparator?" — which is the actual
    safety question for autoimmunity scoring.

    ``sequence`` may be empty for an *anonymous comparator* — pVACseq
    inputs carry ``IC50 WT`` without ``WT Epitope Seq`` for some
    rows, and the resulting WT ``Peptide`` keeps the predictions
    while leaving the sequence blank. Renderers fall back to a
    blank display; predictions are accessed via
    ``predictions_flat()``.

    Hashability: instances are hashable by their *position identity*
    — ``(sequence, source_sequence, offset)`` — not by the full
    field set. The ``predictions`` dict is mutable so it can't
    participate in a hash, but two peptides at the same position
    are the natural dedup key (and match the grouping in
    ``candidate_epitopes_from_rows``). Equality is still
    field-wise, so the hash may collide for peptides with the same
    position but different predictions / flanks — that's a legal
    hash collision, resolved by ``__eq__``.

    See module docstring for the storage shape and disambiguation
    contract.
    """

    sequence: str
    n_flank: str = ''
    c_flank: str = ''
    # Source provenance — for the candidate: the assembled source
    # protein fragment (mutant protein, viral ORF, CTA protein, etc.).
    # For ``nearest_self``: the matching self protein. For
    # ``nearest_oncovirus``: the viral genome / ORF.
    source_sequence: str = ''
    source_name: str = ''         # gene / virus / "self_proteome" / …
    offset: int = 0
    # Nested storage; flat ``list[Prediction]`` is auto-grouped on
    # construction. Shape documented in the module docstring.
    predictions: Any = field(default_factory=dict)

    def __post_init__(self):
        # ``object.__setattr__`` is the escape hatch for writing to
        # a frozen-dataclass field.
        if isinstance(self.predictions, (list, tuple)):
            object.__setattr__(
                self, 'predictions', _group_predictions(self.predictions))

    def to_json(self) -> str:
        """Serialize this peptide graph using the native class allowlist."""
        return to_native_json(self)

    @classmethod
    def from_json(cls, json_string: str):
        """Load this peptide graph after validating every encoded class."""
        from .allele_validation import validate_peptide_alleles

        peptide = from_native_json(json_string, cls)
        validate_peptide_alleles(peptide, "Native peptide JSON")
        return peptide

    def __hash__(self) -> int:
        # Position identity. The dataclass-generated hash would
        # include ``predictions`` (a mutable dict), which raises
        # TypeError. ``(sequence, source_sequence, offset)`` is the
        # natural dedup key — matches the grouping used by
        # ``candidate_epitopes_from_rows`` and lets these instances
        # land in sets / dict keys without surprise.
        return hash((self.sequence, self.source_sequence, self.offset))

    @property
    def occurrence_flanks(self) -> tuple[Optional[str], Optional[str]]:
        """Return the flanks for this exact peptide occurrence.

        Returns
        -------
        tuple[str | None, str | None]
            N- and C-terminal flanks. When ``source_sequence`` is present,
            these are derived from its exact ``sequence``/``offset``
            geometry. Otherwise the recorded ``n_flank`` and ``c_flank``
            values are returned unchanged, including ``None`` for unknown
            context and ``""`` for a known sequence terminus.

        Notes
        -----
        Recorded flank fields describe the historical prediction invocation;
        they are not rewritten when a source window can supply current
        occurrence context.
        """
        if self.source_sequence:
            from topiary import peptide_occurrence_flanks
            return peptide_occurrence_flanks(
                self.source_sequence, self.sequence, self.offset)
        return self.n_flank, self.c_flank

    def kinds(self) -> tuple[str, ...]:
        """Sorted tuple of distinct ``kind`` values in this context.
        Empty when the context has no predictions (e.g. a
        ``nearest_self`` comparator that's just a sequence with no
        binding probe yet)."""
        return tuple(sorted(self.predictions))

    def predictors_for(self, kind: str) -> tuple[str, ...]:
        """Predictors that emitted ``kind`` for this peptide.
        Drives multi-predictor disambiguation in ``best`` and
        ``predictions_for``. Accepts kind aliases (``'ba'`` /
        ``'el'`` / …)."""
        canonical = _resolve_kind(kind)
        return tuple(sorted(self.predictions.get(canonical, {})))

    def versions_for(self, kind: str, *, predictor: str) -> tuple[str, ...]:
        """All versions of ``predictor`` that emitted ``kind``.

        Ordering: legacy / unparseable strings (lex-sorted) come
        first, followed by valid PEP 440 versions oldest → newest.
        That matches ``best`` / ``predictions_for`` defaulting to
        the *last* entry — i.e. the most-recent valid version when
        any exist, with legacy strings falling below.

        ``predictor`` is keyword-only for consistency with
        ``alleles_for`` / ``predictions_for``.
        """
        canonical = _resolve_kind(kind)
        by_version = self.predictions.get(canonical, {}).get(predictor, {})
        return tuple(sort_versions(by_version))

    def alleles_for(self, kind: str, *,
                    predictor: Optional[str] = None,
                    version: Optional[str] = None) -> tuple[str, ...]:
        """Alleles attested for ``kind``, optionally restricted by
        ``predictor`` and / or ``version``. Filters out empty
        alleles (processing kinds emit ``allele=""``).

        Predictor- and version-agnostic by default — alleles are a
        set property, not predictor-specific, so when multiple
        predictors emitted ``kind`` we union their alleles rather
        than raise. This is unlike ``best`` / ``predictions_for``,
        where score scales differ across predictors so ranking
        requires explicit disambiguation.

        Explicit ``predictor=`` / ``version=`` arguments are
        validated against what's actually present — a typo raises
        ``ValueError`` rather than silently returning ``()``.
        Missing kind itself still returns ``()`` (asking about a
        kind we don't have isn't a typo).
        """
        canonical = _resolve_kind(kind)
        by_predictor = self.predictions.get(canonical, {})
        if not by_predictor:
            return ()
        if predictor is not None and predictor not in by_predictor:
            raise ValueError(
                f"{canonical} has no predictions from predictor "
                f"{predictor!r}; available: {sorted(by_predictor)}.")
        leaves = [
            (ver, records)
            for pn, by_ver in by_predictor.items()
            if predictor is None or pn == predictor
            for ver, records in by_ver.items()
        ]
        available_versions = {ver for ver, _ in leaves}
        if version is not None and version not in available_versions:
            raise ValueError(
                f"{canonical} has no predictions at version "
                f"{version!r}; available: "
                f"{sorted(available_versions)}.")
        return tuple(sorted({
            p.allele
            for ver, records in leaves
            if version is None or ver == version
            for p in records
            if p.allele
        }))

    def predictions_for(self, kind: str, *,
                        predictor: Optional[str] = None,
                        version: Optional[str] = None
                        ) -> tuple["Prediction", ...]:
        """All ``Prediction`` records for ``(kind, predictor,
        version)``. Empty tuple when nothing matches.

        Predictor disambiguation:
        - One predictor emitted ``kind`` → ``predictor`` may be
          omitted.
        - Multiple predictors emitted ``kind`` → ``predictor`` is
          required; raises ``ValueError`` otherwise.

        Version disambiguation:
        - Multiple versions on file → defaults to the most recent
          (PEP 440 ordering). Pass ``version=`` to pin.

        Use this to rank predictions on a non-default axis (e.g.
        ``min(ctx.predictions_for('affinity'), key=lambda p:
        p.percentile_rank)``) — ``best`` does the common case
        (``max`` over normalized ``score``) but isn't parametric.
        """
        canonical = _resolve_kind(kind)
        by_predictor = self.predictions.get(canonical, {})
        if not by_predictor:
            return ()
        if predictor is None:
            if len(by_predictor) > 1:
                raise ValueError(
                    f"{canonical} has predictions from multiple "
                    f"predictors ({sorted(by_predictor)}); pass "
                    f"predictor= to disambiguate. Each predictor's "
                    f"score scale is its own — cross-predictor "
                    f"ranking is not meaningful.")
            predictor = next(iter(by_predictor))
        by_version = by_predictor.get(predictor, {})
        if not by_version:
            return ()
        if version is None:
            version = sort_versions(by_version)[-1]
        return by_version.get(version, ())

    def best(self, kind: str, *,
             predictor: Optional[str] = None,
             version: Optional[str] = None
             ) -> Optional["Prediction"]:
        """Best ``Prediction`` for ``(kind, predictor, version)``
        across alleles, ranked by ``Prediction.score``. Returns
        ``None`` when no record matches.

        ``kind`` accepts topiary's aliases (``'ba'`` / ``'el'`` /
        ``'aff'`` / ``'ic50'`` / ``'presentation'`` / …).

        For a different ranking axis (e.g. lowest IC50, lowest
        %-rank), call ``predictions_for(...)`` and rank the leaf
        tuple yourself — ``best`` is deliberately the common-case
        primitive only.

        CONTRACT: relies on mhctools normalizing
        ``Prediction.score`` so higher = better *within one
        predictor*. mhctools enforces this on producers; vaxrank
        consumes ``score`` directly. Cross-predictor max is *not*
        meaningful — handled by the ``predictor`` disambiguation
        in ``predictions_for``.
        """
        candidates = self.predictions_for(
            kind, predictor=predictor, version=version)
        if not candidates:
            return None
        scored = [
            p for p in candidates
            if p.score is not None and math.isfinite(p.score)
        ]
        if not scored:
            return None
        return max(scored, key=lambda p: p.score)

    # Kind-named sugar for the common ``best(kind)`` calls. For
    # predictor / version pinning, use ``best`` directly.
    def best_affinity(self): return self.best('pMHC_affinity')
    def best_presentation(self): return self.best('pMHC_presentation')
    def best_stability(self): return self.best('pMHC_stability')
    def best_immunogenicity(self): return self.best('immunogenicity')
    def best_foreignness(self): return self.best('foreignness')
    def best_cleavage(self): return self.best('proteasome_cleavage')
    def best_antigen_processing(self): return self.best('antigen_processing')

    def predictions_flat(self) -> tuple["Prediction", ...]:
        """Flatten the nested store back to a tuple of
        ``Prediction`` records. Sorted by ``(kind, predictor_name,
        predictor_version, allele, score, value, percentile_rank)``
        so the output is fully deterministic — even if a producer
        ever emits duplicate ``(kind, predictor, version, allele)``
        records, the score / value / %-rank tail breaks ties
        without falling back on input order. Float keys are wrapped
        with ``_nan_safe`` because mhctools sometimes emits NaN
        for ``percentile_rank`` and ``sorted`` is undefined on NaN;
        the version and allele go through
        :func:`stated_or_blank` because a missing one arrives as
        ``None``, ``NaN`` or ``""`` depending on the producer, and
        ``sorted`` cannot compare those to a string."""
        flat = (
            p
            for by_predictor in self.predictions.values()
            for by_version in by_predictor.values()
            for records in by_version.values()
            for p in records)
        return tuple(sorted(flat, key=lambda p: (
            stated_or_blank(p.kind),
            stated_or_blank(p.predictor_name),
            stated_or_blank(p.predictor_version),
            stated_or_blank(p.allele),
            _nan_safe(p.score), _nan_safe(p.value),
            _nan_safe(p.percentile_rank))))

    def _slice_fits(self, start_offset: int, end_offset: int) -> bool:
        """True when this peptide fits inside the requested window —
        i.e. ``sliced()`` would not return None. Shared between
        ``Peptide.sliced`` and ``CandidateEpitope.sliced``."""
        return (self.offset >= start_offset
                and self.offset + len(self.sequence) <= end_offset)

    def sliced(self, start_offset: int,
               end_offset: int) -> Optional["Peptide"]:
        """Return a new ``Peptide`` whose source window is narrowed
        to ``[start_offset, end_offset)``. Returns ``None`` if the
        peptide doesn't fit inside the window.

        The peptide sequence, historical flank metadata, source name, and
        predictions are preserved — only ``source_sequence`` is sliced and
        ``offset`` is rebased relative to the new source start. Read
        :attr:`occurrence_flanks` for the exact flanks of the narrowed window.
        """
        if not self._slice_fits(start_offset, end_offset):
            return None
        # Copy the mutable ``{kind: {predictor: {version: tuple}}}`` dict
        # spine so mutating one instance never leaks into another slice,
        # without deepcopying every immutable ``Prediction`` leaf.
        if type(self) is Peptide:
            obj = object.__new__(Peptide)
            obj.__dict__.update(self.__dict__)
            obj.__dict__["source_sequence"] = self.source_sequence[start_offset:end_offset]
            obj.__dict__["offset"] = self.offset - start_offset
            obj.__dict__["predictions"] = copy_predictions_mapping(self.predictions)
            return obj
        return Peptide(
            sequence=self.sequence,
            n_flank=self.n_flank,
            c_flank=self.c_flank,
            source_sequence=self.source_sequence[start_offset:end_offset],
            source_name=self.source_name,
            offset=self.offset - start_offset,
            predictions=copy_predictions_mapping(self.predictions))


@dataclass(frozen=True)
class CandidateEpitope(Peptide):
    """A vaccine-candidate epitope. *Is-a* ``Peptide`` — carries the
    candidate's sequence + predictions directly — plus comparator
    peptides for safety / immunogenicity scoring and a couple of
    optional source-context flags.

    Source-agnostic: works for mutation-derived neoepitopes, oncoviral
    peptides, and self-derived candidates (CTAs etc.). Each source
    class populates the comparators it knows how to compute; the
    wrapper itself doesn't branch on source.

    Comparator names (the ``comparators`` dict keys) are open-ended;
    vaxrank populates these as their respective issues land:

      ``'wt'``                  same position, reference allele
                                (drives mutation-specificity +
                                today's wt_ic50 column)
      ``'nearest_self'``        closest match in the patient's
                                reference proteome (#254 —
                                autoimmunity risk)
      ``'nearest_vital_self'``  closest match in vital-tissue
                                proteins (#254)
      ``'nearest_nonCTA'``      closest self-peptide that isn't
                                a cancer-testis antigen (#257)
      ``'nearest_oncovirus'``   closest match in oncovirus
                                reference genomes (#258)

    Each value is a bare ``Peptide``. When a comparator carries
    predictions, scorers can ask "does the patient's MHC also bind
    this comparator?" — the actual safety question for autoimmunity
    / off-target presentation.
    """

    comparators: dict = field(default_factory=dict)

    # Source provenance — what the candidate was derived from. One of
    # ``SOURCE_CLASS_MUTATION`` / ``SOURCE_CLASS_VIRUS`` /
    # ``SOURCE_CLASS_SELF`` (or None for legacy / unspecified inputs).
    # Producers set this; consumers can branch on it for source-aware
    # rendering or filtering, but most ranking logic stays
    # source-agnostic via the safety flags below.
    source_class: Optional[str] = None

    # Optional mutation-specific provenance — populated only when
    # ``source_class == SOURCE_CLASS_MUTATION``. Used internally by
    # ``predict_epitopes`` to gate WT-comparator generation and by
    # mutation-flavored reports / audits. Viral / self leave at False.
    overlaps_mutation: bool = False

    # Source-agnostic targetability. ``None`` means the legacy producer did
    # not supply a mask result and remains eligible for backwards-compatible
    # target/self splitting. New producers always supply a boolean.
    overlaps_targetable: Optional[bool] = None

    # Raw safety signal: this peptide's exact sequence appears
    # somewhere in the patient's reference proteome. True means a
    # cross-reactivity risk (the peptide matches a self-protein).
    # Conservative — flags CTA peptides as unsafe even when targeting
    # them is intended.
    occurs_in_reference: bool = False

    # CTA-aware safety signal: same as ``occurs_in_reference`` but with
    # source genes in oncoref's full CTA candidate universe excluded from
    # the reference set. Shared sequences in non-CTA genes remain present.
    # Consumers opt into CTA-friendly policy by reading this flag instead
    # of the raw one.
    occurs_in_non_CTA_reference: bool = False

    # Antigen-aware exact-self result. New producers populate this and
    # consumers read ``occurs_in_self_reference`` below. ``None`` retains the
    # raw-reference behavior for legacy files and external-input loaders.
    self_reference_match: Optional["SelfReferenceMatch"] = None

    # Raw host-inventory evidence is independent of antigen-specific exclusion
    # policy (e.g. OncoRef CTA roles). A frozen host snapshot keeps its own
    # identity even when the target policy uses a different reference bundle.
    host_reference_match: Optional["SelfReferenceMatch"] = None

    # Patient alleles for which this candidate has input evidence. This is
    # usually identical to the non-empty alleles on prediction leaves, but
    # must be retained separately for allele-independent evidence such as
    # antigen processing. External formats like LENS repeat that evidence on
    # one row per patient allele while the canonical Prediction remains
    # allele-less.
    patient_alleles: tuple[str, ...] = ()

    # Stable identity supplied by external prediction loaders. It encodes
    # variant, gene/transcript, peptide context, peptide, and offset; see
    # ``ExternalPredictionKey``. Empty for native pipeline predictions, whose
    # position identity remains ``(source_sequence, sequence, offset)``.
    prediction_id: str = ""

    # Report scope is distinct from the alleles covered by this candidate.
    # Evidence retains individual normalized source rows; it is never summed.
    input_provenance: Optional["InputProvenance"] = None
    input_evidence: tuple[dict, ...] = ()

    # Per-allele score for this epitope as computed by the configured
    # :class:`~vaxrank.epitope_config.EpitopeConfig` ``score_expr``
    # (see :mod:`vaxrank.epitope_dsl`). Keys are allele names exactly
    # as they appear on the predictions; values are the DSL output
    # summed over predictor leaves with the same (peptide, allele).
    # Populated by :func:`~vaxrank.epitope_logic.predict_epitopes`
    # (and equivalent loaders); empty when an epitope is loaded
    # without scores yet attached. Downstream consumers MUST read
    # from here and never recompute — the DSL is the single source
    # of truth.
    per_allele_scores: dict = field(default_factory=dict)
    ms_scoring: dict = field(default_factory=dict)

    # Why each allele was credited with this candidate's allele-free
    # evidence — from the input file, broadcast across the genotype, or
    # selected by ranking the peptide's own allele-scoped predictions, with
    # the axis, predictor, value and rank that produced the selection.
    # Recorded rather than recomputed, so a finished run can be explained
    # without rerunning it: see :mod:`vaxrank.allele_evidence`. Empty when a
    # candidate carries no allele-free evidence, which is the common case.
    allele_attributions: tuple = ()

    def __post_init__(self):
        """Normalize predictions and retain every explicitly known allele."""
        super().__post_init__()
        # Every source goes through stated_or_blank before the truthiness
        # test. A blank allele means peptide-level evidence and is not a
        # genotype entry, but "blank" has four spellings and two of them are
        # truthy: NaN sorts against the real names and raises, and the string
        # "nan" becomes a patient allele that no model ever scored.
        alleles = {
            stated
            for allele in self.patient_alleles
            if (stated := stated_or_blank(allele))
        }
        alleles.update(
            stated
            for prediction in self.predictions_flat()
            if (stated := stated_or_blank(prediction.allele))
        )
        alleles.update(
            stated
            for allele in self.per_allele_scores
            if (stated := stated_or_blank(allele)))
        object.__setattr__(self, 'patient_alleles', tuple(sorted(alleles)))

    @property
    def epitope_score(self) -> float:
        """Per-epitope total score = sum of per-allele scores.

        This is the binding fed to the combined-score DSL as
        ``target_epitope_score`` (aggregated across an epitope set)
        and the value used by the vaccine-peptide ranker. Defined
        here exactly once; no parallel formula exists in the
        codebase.
        """
        return float(sum(self.per_allele_scores.values())) + self.ms_increment

    @property
    def ms_increment(self) -> float:
        """One MS increment, restricted to the currently retained alleles."""
        if not self.ms_scoring:
            return 0.0
        return max((row['adjusted'] - row['baseline']
                    for allele, row in self.ms_scoring.items()
                    if allele in self.per_allele_scores), default=0.)

    @property
    def occurs_in_self_reference(self) -> bool:
        """Exact-self status under this epitope's antigen policy."""
        if self.self_reference_match is not None:
            return self.self_reference_match.occurs
        return self.occurs_in_reference

    @property
    def is_targetable(self) -> bool:
        """Whether this epitope overlaps explicitly targetable content."""
        if self.overlaps_targetable is not None:
            return self.overlaps_targetable
        return True

    def __hash__(self) -> int:
        # Inherited from Peptide in spirit, but ``@dataclass(frozen=True)``
        # regenerates ``__hash__`` on every subclass — and ours would
        # include the mutable ``comparators`` dict. External candidates add
        # their provenance ID to the normal peptide-position identity.
        position = (self.sequence, self.source_sequence, self.offset)
        if not self.prediction_id:
            return hash(position)
        return hash((self.prediction_id,) + position)

    @property
    def prediction_group_source(self) -> str:
        """First component of the Topiary score-group identity."""
        return self.prediction_id or self.source_sequence or self.sequence

    @property
    def prediction_group_key(self) -> tuple[str, str, int]:
        """Exact source/peptide/offset identity used for score joins."""
        return self.prediction_group_source, self.sequence, self.offset

    # Convenience: most call sites today read the WT alongside the
    # candidate. Common-case shortcut.
    @property
    def wt(self) -> Optional[Peptide]:
        return self.comparators.get(COMPARATOR_WT)

    @property
    def comparison_evidence(self):
        """Saved patient-background decision, including unavailable contexts."""
        return next((record for record in self.input_evidence
                     if record.get('kind') == 'patient_background_comparison'), None)

    @property
    def reference_comparator(self) -> Optional[Peptide]:
        """The explicitly selected reference; absent patient pairs never fall back."""
        role = 'patient_background' if self.comparison_evidence is not None else COMPARATOR_WT
        return self.comparators.get(role)

    def comparator(self, name: str) -> Optional[Peptide]:
        """Generic accessor for any comparator. Returns ``None``
        when the comparator isn't present for this candidate
        (typical when a safety scorer hasn't run yet)."""
        return self.comparators.get(name)

    @property
    def length(self) -> int:
        return len(self.sequence)

    def sliced(self, start_offset: int,
               end_offset: int) -> Optional["CandidateEpitope"]:
        """Return a new ``CandidateEpitope`` whose source window is
        narrowed to ``[start_offset, end_offset)``. Returns ``None``
        if the candidate peptide doesn't fit inside the window.
        Comparators (WT etc.) keep their own source windows
        unchanged — they're independent peptides, not slices of
        the candidate's source.
        """
        if not self._slice_fits(start_offset, end_offset):
            return None
        # See ``Peptide.sliced`` for why predictions get a shallow spine copy.
        # Comparators are independent ``Peptide`` instances and pass through by
        # reference. ``self`` already normalized ``predictions`` and
        # ``patient_alleles`` in ``__post_init__``, so slicing only rebases
        # ``source_sequence``/``offset`` and isolates mutable containers.
        if type(self) is CandidateEpitope:
            obj = object.__new__(CandidateEpitope)
            obj.__dict__.update(self.__dict__)
            obj.__dict__["source_sequence"] = self.source_sequence[start_offset:end_offset]
            obj.__dict__["offset"] = self.offset - start_offset
            obj.__dict__["predictions"] = copy_predictions_mapping(self.predictions)
            obj.__dict__["input_evidence"] = (
                copy.deepcopy(self.input_evidence) if self.input_evidence else ()
            )
            obj.__dict__["per_allele_scores"] = dict(self.per_allele_scores)
            obj.__dict__["ms_scoring"] = (
                copy.deepcopy(self.ms_scoring) if self.ms_scoring else {}
            )
            return obj
        return CandidateEpitope(
            sequence=self.sequence,
            n_flank=self.n_flank,
            c_flank=self.c_flank,
            source_sequence=self.source_sequence[start_offset:end_offset],
            source_name=self.source_name,
            offset=self.offset - start_offset,
            predictions=copy_predictions_mapping(self.predictions),
            comparators=self.comparators,
            source_class=self.source_class,
            overlaps_mutation=self.overlaps_mutation,
            overlaps_targetable=self.overlaps_targetable,
            occurs_in_reference=self.occurs_in_reference,
            occurs_in_non_CTA_reference=self.occurs_in_non_CTA_reference,
            self_reference_match=self.self_reference_match,
            host_reference_match=self.host_reference_match,
            patient_alleles=self.patient_alleles,
            prediction_id=self.prediction_id,
            input_provenance=self.input_provenance,
            input_evidence=copy.deepcopy(self.input_evidence) if self.input_evidence else (),
            per_allele_scores=dict(self.per_allele_scores),
            ms_scoring=copy.deepcopy(self.ms_scoring) if self.ms_scoring else {},
            allele_attributions=self.allele_attributions)

    @classmethod
    def from_peptide(cls, peptide: "Peptide",
                     **extras) -> "CandidateEpitope":
        """Alternate constructor: spread a ``Peptide``'s fields into a
        ``CandidateEpitope`` along with the candidate-specific
        ``extras`` (``comparators``, ``overlaps_mutation``,
        ``occurs_in_reference``).

        Convenient when a producer or test already has a fully-built
        ``Peptide`` in hand. Equivalent to passing the peptide fields
        as keyword args to the regular constructor.
        """
        return cls(
            sequence=peptide.sequence,
            n_flank=peptide.n_flank,
            c_flank=peptide.c_flank,
            source_sequence=peptide.source_sequence,
            source_name=peptide.source_name,
            offset=peptide.offset,
            predictions=dict(peptide.predictions),
            **extras,
        )


def candidate_epitopes_from_rows(rows) -> list["CandidateEpitope"]:
    """Group leaf predictions into ``CandidateEpitope`` objects.

    Producers (``predict_epitopes``, LENS / pVACseq loaders) iterate
    row-shaped inputs (topiary frame, TSV) and build a flat list of
    row dicts; this function groups them by ``(prediction_id, peptide,
    source, offset)`` and emits one ``CandidateEpitope`` per group, in
    first-seen order.

    Each row is a mapping with the following keys:

      ``peptide``    str             — candidate peptide sequence
      ``source``     str             — source protein / transcript window
      ``source_name`` str, optional  — human-readable name of that window
                                       (transcript, variant, contig …)
      ``n_flank`` / ``c_flank``      str, optional — residues flanking the
                                       peptide in its source protein; carried
                                       because processing predictors score
                                       them
      ``offset``     int             — peptide offset within ``source``
      ``prediction_id`` str, optional — complete external provenance key
      ``mutant``     Prediction|None — available leaf prediction for one
                                       (allele, predictor, version) cell
      ``wt``         Prediction|None — parallel WT prediction, optional
      ``source_class``               str|None, default None
      ``overlaps_mutation``          bool,     default False
      ``overlaps_targetable``        bool|None, default None for legacy rows
      ``occurs_in_reference``        bool,     default False
      ``occurs_in_non_CTA_reference`` bool,    default False — when
                                     producers don't yet integrate a
                                     CTA database, pass the same
                                     value as ``occurs_in_reference``.
      ``self_reference_match``       SelfReferenceMatch|None — explicit
                                     antigen-aware exact-self result.
      ``patient_alleles``            iterable[str], optional — alleles
                                     explicitly associated with this input
                                     row even when ``mutant.allele`` is empty.
      ``per_allele_scores``          mapping[str, float], optional — scores
                                     already evaluated by the configured DSL.

    Semantics:

    - A ``wt`` whose ``peptide`` equals the mutant peptide is treated
      as no WT signal (self-comparator is meaningless) and dropped.
    - A ``wt`` whose ``peptide`` is empty (anonymous WT — pVACseq with
      ``IC50 WT`` but no ``WT Epitope Seq``) is kept; the resulting
      WT comparator ``Peptide`` carries the predictions but an empty
      ``sequence``. Downstream renderers display blank for the
      sequence and use ``predictions_flat()`` for the IC50.
    - ``overlaps_mutation`` / ``occurs_in_reference`` OR across rows
      in the same group: any True row makes the group True. The flags
      are properties of the (peptide, source, offset) position, not
      of an individual leaf record — if a producer disagrees across
      rows, OR preserves the True signal rather than depending on
      iteration order.
    """
    groups: dict = {}
    for row in rows:
        # Normalize before anything reads mutant.allele. The group's
        # patient_alleles and allele_score are both decided by a truthiness
        # test on it below, and two spellings of blank are truthy.
        if row.get('mutant') is not None:
            row = {**row, 'mutant': canonical_prediction(row['mutant'])}
        peptide = row['peptide']
        prediction_id = row.get('prediction_id') or ''
        key = (prediction_id, peptide, row['source'], row['offset'])
        slot: dict[str, Any] | None = groups.get(key)
        if slot is None:
            slot = {
                'peptide': peptide,
                'source': row['source'],
                'source_name': row.get('source_name') or '',
                'n_flank': row.get('n_flank') or '',
                'c_flank': row.get('c_flank') or '',
                'offset': row['offset'],
                'prediction_id': prediction_id,
                'mutant_preds': [],
                'wt_preds': [],
                'wt_peptide': None,
                'source_class': row.get('source_class'),
                'overlaps_mutation': False,
                'overlaps_targetable': None,
                'occurs_in_reference': False,
                'occurs_in_non_CTA_reference': False,
                'self_reference_match': None,
                'host_reference_match': None,
                'patient_alleles': set(),
                # Accumulator for per-allele DSL scores. Same allele
                # may appear in multiple rows (different predictors);
                # all rows for one allele share the same score by
                # construction of the DSL eval, so last-write-wins.
                'per_allele_scores': {},
                'ms_scoring': {},
                'allele_attributions': (),
            }
            groups[key] = slot
        if row.get('mutant') is not None:
            slot['mutant_preds'].append(row['mutant'])
        if row.get('allele_attributions'):
            slot['allele_attributions'] = tuple(row['allele_attributions'])
        if row.get('mutant') is not None and row['mutant'].allele:
            slot['patient_alleles'].add(row['mutant'].allele)
        slot['patient_alleles'].update(
            stated
            for allele in (row.get('patient_alleles') or ())
            if (stated := stated_or_blank(allele)))
        for allele, trace in (row.get('ms_scoring') or {}).items():
            if allele in slot['ms_scoring'] and slot['ms_scoring'][allele] != trace:
                raise ValueError('Conflicting MS scoring traces for one occurrence and allele')
            slot['ms_scoring'][allele] = trace
        for allele, score in (row.get('per_allele_scores') or {}).items():
            score = float(score)
            existing_score = slot['per_allele_scores'].get(allele)
            if existing_score is not None and existing_score != score:
                raise ValueError(
                    "Conflicting per-allele scores for one candidate epitope")
            slot['per_allele_scores'][allele] = score
        slot['overlaps_mutation'] |= bool(row.get('overlaps_mutation', False))
        overlaps_targetable = row.get('overlaps_targetable')
        if overlaps_targetable is not None:
            existing_targetable = slot['overlaps_targetable']
            if (
                existing_targetable is not None
                and existing_targetable != bool(overlaps_targetable)
            ):
                raise ValueError(
                    "Conflicting targetable-mask results for one candidate epitope"
                )
            slot['overlaps_targetable'] = bool(overlaps_targetable)
        slot['occurs_in_reference'] |= bool(row.get('occurs_in_reference', False))
        slot['occurs_in_non_CTA_reference'] |= bool(
            row.get('occurs_in_non_CTA_reference', False))
        for name in ('self_reference_match', 'host_reference_match'):
            match = row.get(name)
            if match is not None:
                existing_match = slot[name]
                if existing_match is not None and existing_match != match:
                    raise ValueError('Conflicting %s matches for one candidate epitope' %
                                     name.removesuffix('_match').replace('_', '-'))
                slot[name] = match
        if 'allele_score' in row and row.get('mutant') is not None and row['mutant'].allele:
            # Allele-free leaves (antigen_processing, proteasome_cleavage)
            # carry a score for the peptide, not for an allele. Writing it
            # under '' would put a non-allele entry in a map whose contract
            # is explicitly per patient allele, and epitope_score sums the
            # map — so the candidate would score its processing evidence as
            # if it were an extra allele. attach_per_allele_scores applies
            # the same rule on the loader path.
            allele = row['mutant'].allele
            score = float(row['allele_score'])
            existing = slot['per_allele_scores'].get(allele)
            if existing is not None and existing != score:
                raise ValueError(
                    "Conflicting per-allele scores for one candidate epitope")
            slot['per_allele_scores'][allele] = score
        wt = row.get('wt')
        if wt is not None and wt.peptide and wt.peptide == peptide:
            # Self-WT: comparing the candidate against itself is meaningless.
            wt = None
        if wt is not None:
            slot['wt_preds'].append(wt)
            if slot['wt_peptide'] is None:
                slot['wt_peptide'] = wt.peptide

    out = []
    for slot in groups.values():
        comparators = {}
        if slot['wt_preds']:
            comparators[COMPARATOR_WT] = Peptide(
                sequence=slot['wt_peptide'] or '',
                # The row supplies a short WT peptide, not its surrounding
                # protein. The mutant source window is not a WT sequence and
                # must not be used to recover comparator flanks for rescoring.
                predictions=tuple(slot['wt_preds']),
            )
        out.append(CandidateEpitope(
            sequence=slot['peptide'],
            source_sequence=slot['source'],
            source_name=slot['source_name'],
            n_flank=slot['n_flank'],
            c_flank=slot['c_flank'],
            offset=slot['offset'],
            predictions=tuple(slot['mutant_preds']),
            comparators=comparators,
            source_class=slot['source_class'],
            overlaps_mutation=slot['overlaps_mutation'],
            overlaps_targetable=slot['overlaps_targetable'],
            occurs_in_reference=slot['occurs_in_reference'],
            occurs_in_non_CTA_reference=slot['occurs_in_non_CTA_reference'],
            self_reference_match=slot['self_reference_match'],
            host_reference_match=slot['host_reference_match'],
            patient_alleles=tuple(sorted(slot['patient_alleles'])),
            prediction_id=slot['prediction_id'],
            per_allele_scores=dict(slot['per_allele_scores']),
            ms_scoring=copy.deepcopy(slot['ms_scoring']),
            allele_attributions=slot['allele_attributions'],
        ))
    return out
