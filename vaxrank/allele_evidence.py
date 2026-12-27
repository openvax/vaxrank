# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Which alleles are credited with a peptide's allele-free evidence.

Some predictions describe a peptide-MHC pair — affinity, presentation,
stability. Others describe the peptide alone: proteasome cleavage, TAP
transport, ERAP trimming, mhcflurry's integrated processing score. The
second group has no allele, and vaxrank's per-allele scores do, so
something has to decide which alleles that evidence counts for.

Broadcasting it to the whole genotype is one answer and the historical
one. It is also a claim: that every allele the patient carries presents
this peptide equally well, which the allele-scoped evidence usually
contradicts. This module makes the choice explicit and records it, so a
ranking can be read back and explained.

Two things are deliberately separate here, and confusing them is the
mistake this module exists to avoid:

*Broadcasting* is data shape. topiary's ``peptide_view()`` spreads an
allele-free value across the allele groups a peptide already has, and
:func:`vaxrank.epitope_dsl.genotype_lookup` declares which groups exist.
That is not policy — it is what makes an allele-free value readable at
all in a grouping keyed by allele.

*Attribution* is policy. It decides which of those alleles should be
credited, and on what evidence. That is what lives here.

The unit is a **topiary frame**, not a ``CandidateEpitope``. Both input
paths share a frame — the native predictor pipeline and the external
report readers — and only one of them ever builds CandidateEpitopes at
the point scoring happens. Attribution written against CandidateEpitope
applied to LENS runs and silently did nothing on the path most runs take
(openvax/vaxrank#349).
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass

from serializable import DataclassSerializable

from . import cells

logger = logging.getLogger(__name__)


# ── Vocabulary ──────────────────────────────────────────────────────────────

# Why an allele ended up credited. Named for the mechanism that produced
# the attribution, not for the role the allele plays.
ALLELE_SOURCE_FROM_INPUT = "from_input"  # the source file paired these two
ALLELE_SOURCE_BROADCAST = "broadcast"    # nothing narrowed it; all alleles got it
ALLELE_SOURCE_SELECTED = "selected"      # vaxrank ranked the genotype and picked
ALLELE_SOURCES = frozenset({
    ALLELE_SOURCE_FROM_INPUT, ALLELE_SOURCE_BROADCAST, ALLELE_SOURCE_SELECTED})

# Policies for attributing allele-free evidence.
POLICY_ALL = "all"                # every allele in the patient's genotype
POLICY_SELECTED = "selected"      # the best-ranked allele, else the genotype
POLICY_FROM_INPUT = "from_input"  # only pairings the source file carried
POLICY_TOP = "top"                # ``top:N`` — the N best, else the genotype
POLICY_TOP_PREFIX = "top:"

# Ranking axes a selection may use, with the direction that means "better"
# and the frame column carrying the value. Presentation is preferred over
# affinity when both are available: it is the model's own statement about
# presentation, which is the question being asked.
SELECTION_AXES = (
    ("pMHC_presentation", "score", True),   # higher score is better
    ("pMHC_affinity", "value", False),      # lower IC50 is better
)
SELECTION_AUTO = "auto"

# Preference between predictors of one kind when the config names none.
# Ordered to match topiary's CANONICAL_METHOD_PREFERENCE so a selection and
# a score resolve to the same model.
_PREDICTOR_PREFERENCE = ("mhcflurry", "netmhcpan", "netmhcstabpan")


class AllelePolicyError(ValueError):
    """A configured allele policy could not be understood."""


# Concrete predictors whose kind defaults to single_allele in Topiary
# (``immunogenicity``) but whose model implementation is allele-free.
ALLELE_FREE_METHOD_KINDS = frozenset({
    ("calis", "immunogenicity"),
    ("neoag_gbm", "immunogenicity"),
    ("neoag-gbm", "immunogenicity"),
    ("repitope", "immunogenicity"),
})


def canonical_kind_name(kind):
    """Resolve a Topiary kind alias (e.g. ``'affinity'``) to its canonical name."""
    from topiary.ranking import KIND_ALIASES

    if kind is None:
        return kind
    text = cells.text(kind)
    if not text:
        return ""
    return KIND_ALIASES.get(text.lower(), text)


def mhc_dependence_text(value) -> str:
    """Return a normalized MHC-dependence token without treating ``'none'`` as missing.

    ``cells.text`` maps ``'none'`` to ``""`` because TSV readers use it as a
    null sentinel, whereas Topiary and mhctools use ``'none'`` to declare
    peptide-level (allele-free) evidence.
    """
    if value is None:
        return ""
    if not isinstance(value, str) and cells.missing(value):
        return ""
    text = str(value).strip()
    lower = text.lower()
    if lower == "none":
        return "none"
    return "" if lower in cells.MISSING_TEXT else text


def resolved_mhc_dependence(
    kind,
    *,
    predictor_name=None,
    kind_support=None,
    mhc_dependence=None,
) -> str | None:
    """Resolve effective MHC dependence for a prediction row or model.

    Precedence: explicit row ``mhc_dependence`` > ``kind_support`` entry >
    known allele-free method/kind pair > Topiary's ``KIND_MHC_DEPENDENCE``.
    """
    dep = mhc_dependence_text(mhc_dependence)
    if dep:
        return dep
    canonical_kind = canonical_kind_name(kind)
    method = cells.text(predictor_name)
    if kind_support and method:
        method_lower = method.lower()
        for key, per_kind in kind_support.items():
            if str(key).lower() == method_lower and isinstance(per_kind, dict):
                entry = per_kind.get(canonical_kind) or per_kind.get(kind)
                if isinstance(entry, dict) and entry.get("mhc_dependence"):
                    return str(entry["mhc_dependence"])
    if method and (method.lower(), canonical_kind) in ALLELE_FREE_METHOD_KINDS:
        return "none"
    from topiary import KIND_MHC_DEPENDENCE

    return KIND_MHC_DEPENDENCE.get(canonical_kind)


def is_peptide_level_kind(kind) -> bool:
    """True when a kind describes the peptide rather than a peptide-MHC pair.

    Asks ``topiary.KIND_MHC_DEPENDENCE``, which is the one table that knows
    (openvax/vaxrank#357). vaxrank kept its own copy of this partition while
    that table was private, and the copy named one kind where topiary names
    five.

    An unrecognized kind is *not* peptide-level. That is the safe direction:
    it is never attributed to an allele, so a topiary release adding a kind
    cannot make vaxrank credit an allele with evidence it has not classified.
    """
    from topiary import KIND_MHC_DEPENDENCE

    return KIND_MHC_DEPENDENCE.get(canonical_kind_name(kind)) == "none"


def is_allele_scoped_kind(kind) -> bool:
    """True when a kind describes a peptide-MHC pair."""
    from topiary import KIND_MHC_DEPENDENCE

    return KIND_MHC_DEPENDENCE.get(canonical_kind_name(kind)) == "single_allele"


def row_mhc_dependence(row, *, kind_support=None) -> str | None:
    """Resolve effective MHC dependence for one prediction frame record."""
    explicit = (
        mhc_dependence_text(row.get("source_prediction_mhc_dependence"))
        or mhc_dependence_text(row.get("mhc_dependence"))
    )
    return resolved_mhc_dependence(
        row.get("kind"),
        predictor_name=row.get("prediction_method_name"),
        kind_support=kind_support,
        mhc_dependence=explicit,
    )


def is_allele_free_row(row, *, kind_support=None) -> bool:
    """True when a prediction row represents allele-free (peptide-level) evidence."""
    return row_mhc_dependence(row, kind_support=kind_support) == "none"


def is_allele_scoped_row(row, *, kind_support=None) -> bool:
    """True when a prediction row represents single-allele peptide-MHC evidence."""
    return row_mhc_dependence(row, kind_support=kind_support) == "single_allele"


@dataclass(frozen=True)
class AllelePolicy:
    """A parsed allele-attribution policy."""

    name: str = POLICY_ALL
    limit: object = None           # for ``top:N``
    axis: str = SELECTION_AUTO     # kind used to rank, or "auto"

    @classmethod
    def parse(cls, value, axis=SELECTION_AUTO) -> "AllelePolicy":
        """Parse a config string into a policy.

        Accepts ``all``, ``selected``, ``from_input``, and ``top:N``.
        """
        known_axes = {a[0] for a in SELECTION_AXES} | {SELECTION_AUTO}
        if axis not in known_axes:
            raise AllelePolicyError(
                "Unknown allele selection axis %r (expected one of %s)"
                % (axis, ", ".join(sorted(known_axes))))
        text = (value or POLICY_ALL).strip().lower()
        if text in (POLICY_ALL, POLICY_SELECTED, POLICY_FROM_INPUT):
            return cls(name=text, axis=axis)
        if text.startswith(POLICY_TOP_PREFIX):
            suffix = text[len(POLICY_TOP_PREFIX):]
            try:
                limit = int(suffix)
            except ValueError:
                raise AllelePolicyError(
                    "Allele policy %r must be 'top:N' with an integer N"
                    % value) from None
            if limit < 1:
                raise AllelePolicyError(
                    "Allele policy %r must keep at least one allele" % value)
            return cls(name=POLICY_TOP, limit=limit, axis=axis)
        raise AllelePolicyError(
            "Unknown allele policy %r (expected 'all', 'selected', "
            "'from_input', or 'top:N')" % value)

    @property
    def narrows(self) -> bool:
        """True when this policy can credit fewer alleles than the genotype.

        ``all`` cannot, so the frame is left alone and topiary broadcasts
        as it already does. Anything else needs the allele-free rows
        written onto the credited alleles, because broadcasting reaches
        every group a peptide has and cannot be told to reach only some.
        """
        return self.name != POLICY_ALL


@dataclass(frozen=True)
class AlleleAttribution(DataclassSerializable):
    """Why one allele was credited with a peptide's allele-free evidence.

    ``source`` is one of :data:`ALLELE_SOURCE_FROM_INPUT`,
    :data:`ALLELE_SOURCE_BROADCAST` or :data:`ALLELE_SOURCE_SELECTED`. The
    remaining fields are populated only for a selection and are what makes it
    reproducible: the axis that ranked the alleles, the predictor whose value
    was read, the value itself, and the resulting 1-based position.
    """

    allele: str
    source: str
    rank_kind: str = ""
    rank_predictor: str = ""
    rank_value: object = None
    rank_position: object = None

    def __post_init__(self):
        if not self.allele:
            raise ValueError("An allele attribution requires an allele")
        if self.source not in ALLELE_SOURCES:
            raise ValueError(
                "Unknown allele attribution source %r (expected one of %s)"
                % (self.source, ", ".join(sorted(ALLELE_SOURCES))))
        if self.source == ALLELE_SOURCE_SELECTED and not self.rank_kind:
            raise ValueError(
                "A selected allele must record the axis that ranked it, or "
                "the selection cannot be reconstructed")
        if self.source != ALLELE_SOURCE_SELECTED and self.rank_kind:
            raise ValueError(
                "Only a selected allele carries ranking provenance")

    def reason(self) -> str:
        """Why this allele was credited, without naming it.

        Separate from :meth:`describe` because the report already has an
        Allele column, and the alternative was slicing the allele back off
        the front of ``describe()`` — string surgery that would break
        silently the first time the sentence changed.
        """
        if self.source == ALLELE_SOURCE_FROM_INPUT:
            return "from the input file"
        if self.source == ALLELE_SOURCE_BROADCAST:
            return "broadcast: no allele-specific evidence"
        return "selected: ranked #%s on %s%s = %s" % (
            self.rank_position if self.rank_position is not None else "?",
            self.rank_kind,
            " [%s]" % self.rank_predictor if self.rank_predictor else "",
            self.rank_value,
        )

    def describe(self) -> str:
        """One human-readable line, for reports and logs."""
        return "%s (%s)" % (self.allele, self.reason())


@dataclass(frozen=True)
class RankedEvidence:
    """One predictor's values for one kind, and the ranking they produce.

    The kind, the predictor and the values travel together in one object on
    purpose. An earlier version accumulated them in separate locals inside
    one loop — ``predictor`` latched to the first predictor seen while
    ``values`` kept the best across *all* predictors — so an attribution
    could record a ``(predictor, value)`` pair that predictor never emitted.
    Making them one value makes that class of mistake unrepresentable rather
    than merely fixed.
    """

    kind: str
    predictor: str
    values: dict
    higher_is_better: bool

    @property
    def coverage(self) -> int:
        """How many of the requested alleles this evidence can rank."""
        return len(self.values)

    @property
    def ordered(self) -> tuple:
        """Alleles best-first, ties broken by name for determinism."""
        return tuple(sorted(
            self.values,
            key=lambda a: (
                -self.values[a] if self.higher_is_better else self.values[a],
                a)))


def _plain_number(value):
    """Coerce a frame cell to a plain float, or ``None`` if it is not one.

    numpy scalars survive arithmetic and comparison unchanged, so they reach
    the attribution record and then fail serialization with "Cannot convert
    1 : numpy.int64". Coercing here keeps the record made of builtins.
    """
    if value is None:
        return None
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(number):
        return None
    return number


def _pick_predictor(by_predictor, default_methods, kind):
    """Choose the one predictor whose values will rank the alleles.

    An explicit ``default_methods`` entry is the user's stated choice of
    model and always wins, so a selection resolves to the same model the
    score does. Absent one, prefer the predictor that can rank the most
    alleles, and only then fall back to the canonical name order: a predictor
    covering one allele out of six would otherwise silently reduce a
    ``top:3`` to a single attribution.
    """
    named = (default_methods or {}).get(kind)
    if named and named in by_predictor:
        return named
    return max(
        by_predictor,
        key=lambda name: (
            len(by_predictor[name]),
            -_PREDICTOR_PREFERENCE.index(name)
            if name in _PREDICTOR_PREFERENCE else -len(_PREDICTOR_PREFERENCE),
            name,
        ))


def _version_sort_key(version_text: str):
    """PEP 440 version sort key with deterministic lexical fallback."""
    from packaging.version import InvalidVersion, Version

    try:
        return (1, Version(version_text), version_text)
    except InvalidVersion:
        return (0, Version("0"), version_text)


def _ranked_alleles(
    rows,
    alleles,
    axis,
    default_methods=None,
    default_versions=None,
    kind_support=None,
):
    """Return the :class:`RankedEvidence` best able to rank *alleles*.

    ``rows`` is one peptide's slice of a topiary frame, as a list of dicts.
    ``None`` when the peptide carries no usable allele-scoped evidence — the
    caller must then fall back rather than invent a ranking.

    The axis is chosen by how many of the requested alleles it actually
    covers, not by whether it covers any: a file carrying presentation for
    one allele and affinity for six should rank on affinity. Ties go to the
    earlier (preferred) axis.
    """
    from .candidate_epitope import stated_or_blank

    candidates = (
        SELECTION_AXES if axis == SELECTION_AUTO
        else tuple(a for a in SELECTION_AXES if a[0] == axis))
    if axis != SELECTION_AUTO and not candidates:
        raise AllelePolicyError(
            "Unknown allele selection axis %r (expected one of %s or %r)"
            % (axis, ", ".join(a[0] for a in SELECTION_AXES), SELECTION_AUTO))

    allowed = set(alleles)
    version_map = dict(default_versions or {})
    best = None
    best_key = None
    for rank, (kind, column, higher_is_better) in enumerate(candidates):
        # Partition by predictor_version before picking a winner so two
        # versions of the same method never mix incomparable scores across alleles.
        by_predictor_version: dict[str, dict[str, dict[str, float]]] = {}
        for row in rows:
            allele = stated_or_blank(row.get("allele"))
            if row.get("kind") != kind or allele not in allowed:
                continue
            if not is_allele_scoped_row(row, kind_support=kind_support):
                continue
            value = _plain_number(row.get(column))
            if value is None:
                continue
            method = stated_or_blank(row.get("prediction_method_name"))
            version = stated_or_blank(row.get("predictor_version"))
            expected_version = version_map.get((kind, method))
            if expected_version is not None and version != stated_or_blank(expected_version):
                continue
            per_ver = by_predictor_version.setdefault(method, {})
            slot = per_ver.setdefault(version, {})
            current = slot.get(allele)
            if current is None or (
                    value > current if higher_is_better else value < current):
                slot[allele] = value
        if not by_predictor_version:
            continue
        by_predictor: dict[str, dict[str, float]] = {}
        for method, per_ver in by_predictor_version.items():
            if len(per_ver) == 1:
                by_predictor[method] = next(iter(per_ver.values()))
            else:
                non_blank = [v for v in per_ver if v]
                chosen_ver = (
                    max(non_blank, key=_version_sort_key)
                    if non_blank
                    else ""
                )
                by_predictor[method] = per_ver[chosen_ver]
        predictor = _pick_predictor(by_predictor, default_methods, kind)
        evidence = RankedEvidence(
            kind=kind, predictor=predictor,
            values=dict(by_predictor[predictor]),
            higher_is_better=higher_is_better)
        # One key, not two locals that must stay in sync. More alleles
        # covered wins; ties go to the earlier (preferred) axis.
        key = (evidence.coverage, -rank)
        if best_key is None or key > best_key:
            best, best_key = evidence, key
    return best


def attribute_peptide(
    rows,
    genotype,
    policy,
    default_methods=None,
    *,
    default_versions=None,
    kind_support=None,
    inferred=(),
    reported=(),
) -> tuple:
    """Return the :class:`AlleleAttribution` list for one peptide's rows.

    ``rows`` is that peptide's slice of a topiary frame. ``genotype`` is the
    patient's allele set, or empty to use whatever the input paired. An
    inferred set can fill an entirely unpaired occurrence.
    """
    # LENS can explicitly pair a row with an allele even when its only
    # measurement is peptide-level. A genotype alone establishes no pair.
    from .candidate_epitope import stated_or_blank
    from_input = tuple(sorted(set(reported) | {
        stated
        for row in rows
        if is_allele_scoped_row(row, kind_support=kind_support)
        and (stated := stated_or_blank(row.get("allele")))
    }))
    # An explicit genotype is the patient's actual typing and wins outright.
    # Unioning the input's alleles in would mean an explicit genotype could
    # only ever widen the attributed set, never narrow it — so it could not
    # be used to correct an input produced with the wrong or a wider panel.
    genotype = (
        tuple(sorted({a for a in genotype if a})) if genotype else from_input or inferred)
    if not genotype:
        return ()

    if policy.name == POLICY_FROM_INPUT:
        return tuple(
            AlleleAttribution(allele=a, source=ALLELE_SOURCE_FROM_INPUT)
            for a in from_input)

    from_input_set = set(from_input)

    def unranked():
        return tuple(
            AlleleAttribution(
                allele=a,
                source=(ALLELE_SOURCE_FROM_INPUT if a in from_input_set
                        else ALLELE_SOURCE_BROADCAST))
            for a in genotype)

    if policy.name == POLICY_ALL:
        return unranked()

    if policy.name not in (POLICY_SELECTED, POLICY_TOP):
        raise AllelePolicyError(
            "Unknown allele policy name %r; AllelePolicy must come from "
            "AllelePolicy.parse" % policy.name)
    if policy.name == POLICY_TOP and not policy.limit:
        raise AllelePolicyError(
            "A 'top:N' allele policy requires a positive limit")

    evidence = _ranked_alleles(
        rows,
        genotype,
        policy.axis,
        default_methods=default_methods,
        default_versions=default_versions,
        kind_support=kind_support,
    )
    if evidence is None:
        # No allele-scoped evidence to select from. "We don't know which
        # allele presents this" is not the same as "this allele does", so
        # keep the whole genotype rather than inventing a winner.
        return unranked()

    # ``top:N`` means "up to N of the alleles this axis could actually rank".
    # When fewer are rankable the result is shorter; padding it with alleles
    # the model could not rank would assert a preference the data does not
    # support.
    limit = 1 if policy.name == POLICY_SELECTED else policy.limit
    return tuple(
        AlleleAttribution(
            allele=allele,
            source=ALLELE_SOURCE_SELECTED,
            rank_kind=evidence.kind,
            rank_predictor=evidence.predictor,
            rank_value=evidence.values[allele],
            rank_position=position,
        )
        for position, allele in enumerate(evidence.ordered[:limit], start=1))


def _identity_columns(group_columns):
    """The group columns that identify a peptide, i.e. all but the allele."""
    return [column for column in group_columns if column != "allele"]


def _frame_has_candidate_allele_free_rows(df, *, kind_support=None) -> bool:
    """Cheap pre-check before materializing frame records for allele attribution."""
    from topiary import KIND_MHC_DEPENDENCE

    kinds = {k for k in df["kind"].unique() if k is not None}
    if any(KIND_MHC_DEPENDENCE.get(canonical_kind_name(k)) == "none" for k in kinds):
        return True
    for col in ("source_prediction_mhc_dependence", "mhc_dependence"):
        if col in df.columns:
            if any(mhc_dependence_text(v) == "none" for v in df[col].unique()):
                return True
    if "prediction_method_name" in df.columns:
        methods = {cells.text(m).lower() for m in df["prediction_method_name"].unique()} - {""}
        canonical_kinds = {canonical_kind_name(k) for k in kinds}
        if any((m, k) in ALLELE_FREE_METHOD_KINDS for m in methods for k in canonical_kinds):
            return True
        if kind_support:
            for key, per_kind in kind_support.items():
                if str(key).lower() in methods and isinstance(per_kind, dict):
                    for k, entry in per_kind.items():
                        if (
                            canonical_kind_name(k) in canonical_kinds
                            and isinstance(entry, dict)
                            and entry.get("mhc_dependence") == "none"
                        ):
                            return True
    return False


def attribute_frame(
    df,
    policy,
    *,
    genotype_for=None,
    default_methods=None,
    default_versions=None,
    kind_support=None,
    group_columns=None,
    genotype=(),
    inferred=(),
    reported_pairs=None,
) -> dict:
    """Attribute every peptide in a topiary frame.

    Returns ``{identity_tuple: (AlleleAttribution, ...)}`` keyed by the group
    columns other than ``allele`` — the same identity both input paths group
    on, so the result joins back to either.

    A validated ``genotype`` takes precedence over reported pairs. When absent,
    ``genotype_for`` is called with an identity tuple and returns that
    peptide's genotype. Per peptide rather than per frame because the two
    paths differ: the native pipeline predicts every peptide against the
    patient's full typing, while LENS reports only the pairs that passed its
    own threshold, so candidates in one file arrive with different allele
    sets. ``reported_pairs`` maps occurrences to explicit source pairings.
    Use ``inferred`` from the same report only when no pair is known.

    Peptides with no allele-free evidence are skipped. Attribution is a
    statement about which alleles that evidence counts for, and a peptide
    that has none has nothing to attribute.
    """
    if df is None or len(df) == 0:
        return {}
    # Cheap vectorized pre-check before materializing records. Most frames
    # carry no allele-free evidence at all, and turning a large frame into
    # dicts to discover that costs real time on every scoring pass.
    if "kind" not in df.columns:
        return {}
    from .epitope_dsl import effective_kind_support

    effective_ks = effective_kind_support(df, kind_support)
    if not _frame_has_candidate_allele_free_rows(df, kind_support=effective_ks):
        return {}

    from .candidate_epitope import stated_or_blank
    if "allele" in df.columns:
        has_blank_allele = bool(df["allele"].map(lambda a: not stated_or_blank(a)).any())
        if not has_blank_allele:
            return {}
    group_columns = list(group_columns or ())
    identity = _identity_columns(group_columns)
    if not identity:
        raise ValueError(
            "Allele attribution needs peptide-identity group columns; got %r"
            % (group_columns,))

    resolved_versions = default_versions
    if resolved_versions is None and "predictor_version" in df.columns:
        from topiary import resolve_default_versions as topiary_resolve_versions

        resolved_versions = dict(topiary_resolve_versions(df)) or None

    records = df.to_dict("records")
    rows_by_identity: dict = {}
    has_allele_free: set = set()
    for row in records:
        key = tuple(row.get(column) for column in identity)
        rows_by_identity.setdefault(key, []).append(row)
        if is_allele_free_row(row, kind_support=effective_ks) and not stated_or_blank(
                row.get("allele")):
            has_allele_free.add(key)
    if not has_allele_free:
        return {}

    # A caller can pass a combined frame without a validated patient
    # scope. Never use another sample's alleles to fill an unpaired row.
    if not genotype and any(
            column in df and df[column].nunique(dropna=False) > 1
            for column in ("input_patient_id", "sample_name", "input_id")):
        inferred = ()
    elif not genotype and not inferred:
        inferred = tuple(sorted({
            allele for row in records
            if is_allele_scoped_row(row, kind_support=effective_ks)
            and (allele := stated_or_blank(row.get("allele")))
        }))
    attributions = {}
    for key in has_allele_free:
        eligible = genotype or (tuple(genotype_for(key)) if genotype_for else ())
        attributed = attribute_peptide(
            rows_by_identity[key], eligible, policy,
            reported=reported_pairs.get(key, ()) if reported_pairs else (),
            default_methods=default_methods,
            default_versions=resolved_versions,
            kind_support=effective_ks,
            inferred=inferred)
        if attributed:
            attributions[key] = attributed
    return attributions


def apply_attribution(df, attributions, policy, *, group_columns=None, kind_support=None):
    """Write allele-free rows onto the alleles they were attributed to.

    Under ``all`` Topiary broadcasts to the existing allele groups. Only
    materialize additional groups when a credited allele would be missing
    from that occurrence. The source observations stay unchanged.

    A narrowing policy has to be written into the frame, because
    broadcasting has no way to reach only some of a peptide's alleles.
    Naming the allele on the row is how the policy says "credit this
    evidence here"; topiary then lands it in that group and nowhere else.

    This was implemented, measured as a no-op and removed once already:
    topiary projected a peptide-level value across every allele group keyed
    on the *kind*, so a row naming an allele was projected onto the others
    anyway and every policy produced identical scores (openvax/topiary#232).
    Shipping the frame rewrite then would have meant the frame stating
    something the evaluation discarded. It is honest as of topiary 5.39.0,
    which is why the floor moved.
    """
    if not policy.narrows:
        attributions = {
            key: credits for key, credits in attributions.items()
            if any(a.source == ALLELE_SOURCE_BROADCAST for a in credits)}
    if not attributions and policy.name != POLICY_FROM_INPUT:
        return df

    from .candidate_epitope import stated_or_blank
    from .epitope_dsl import effective_kind_support
    import pandas as pd

    effective_ks = effective_kind_support(df, kind_support)
    group_columns = list(group_columns or ())
    identity = _identity_columns(group_columns)
    out = []
    for row in df.to_dict("records"):
        key = tuple(row.get(column) for column in identity)
        attributed = attributions.get(key)
        if (
            not is_allele_free_row(row, kind_support=effective_ks)
            or stated_or_blank(row.get("allele"))
        ):
            out.append(row)
            continue
        if not attributed:
            # Topiary would broadcast a blank allele over a declared
            # panel even when the source supplied no actual pairing.
            if policy.name != POLICY_FROM_INPUT:
                out.append(row)
            continue
        for attribution in attributed:
            out.append({**row, "allele": attribution.allele})
    return pd.DataFrame(out, columns=df.columns)
