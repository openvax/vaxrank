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

from dataclasses import dataclass, field, replace
from functools import cached_property
import math
from typing import Any, Optional

from serializable import DataclassSerializable

from .combined_score_dsl import (
    SOURCE_AGNOSTIC_BINDINGS,
    combined_score_binding_names,
    evaluate_combined_score,
    parse_combined_score_expr,
)
from .manufacturability import (
    ASSESSMENT_MANUFACTURABILITY_RULES,
    ManufacturabilityScores,
    compute_manufacturability_tuple,
    resolve_manufacturability_rules,
)
from .spps_manufacturability import normalize_process_profile_spec
from .ranking import (
    SOURCE_AGNOSTIC_RANKING_RULES,
    MUTATION_SPECIFIC_RANKING_RULES,
    compute_ranking_tuple,
)
from .vaccine_config import DEFAULT_COMBINED_SCORE_EXPR, SOURCE_AGNOSTIC_COMBINED_SCORE_EXPR
from .vaccine_antigen import ANTIGEN_KIND_MUTATION, VaccineAntigen


def epitope_affinity_sort_key(epitope, *, use_rank: bool = False) -> float:
    """Return the strongest ``pMHC_affinity`` IC50 or percentile rank for *epitope*.

    Used to order epitopes deterministically within a ``VaccinePeptide`` and
    to pre-index parent epitopes once before sliding-window enumeration.
    Returns ``+inf`` when no finite affinity record is present.
    """
    by_predictor = epitope.predictions.get('pMHC_affinity')
    if not by_predictor:
        return float("inf")
    best = float("inf")
    for by_version in by_predictor.values():
        for records in by_version.values():
            for p in records:
                if p.kind != 'pMHC_affinity':
                    continue
                value = p.percentile_rank if use_rank else p.value
                if value is None:
                    continue
                try:
                    if value != value:
                        continue
                    if value < best:
                        best = value
                except TypeError:
                    pass
    return best


@dataclass
class VaccinePeptide(DataclassSerializable):
    """
    VaccinePeptide combines the sequence information of MutantProteinFragment
    with MHC binding predictions for subsequences of the protein fragment.

    The resulting lists of target and self ``CandidateEpitope`` objects
    are sorted by best (target) affinity.

    Parameters
    ----------
    mutant_protein_fragment : MutantProteinFragment, optional
        Carries single-variant RNA support and a position-aligned WT comparator
        when available. Explicit assembled mutation antigens may omit it.

    epitopes : list of CandidateEpitope

    num_target_epitopes_to_keep : int or None
        If None or 0 then keep all mutant epitopes.

    epitope_score_params : dict or None
        Parameters for the per-prediction score (midpoint, width,
        ic50_cutoff, scoring_mode, percentile_rank_cutoff). Matches
        the topiary DSL default-score knobs byte-for-byte.

    sort_epitopes_by : str
        Field of the mutant's best affinity ``mhctools.Prediction``
        used for sorting epitopes overlapping mutation in ascending
        order. Can be either 'ic50' (Prediction.value) or
        'percentile_rank'.

    manufacturability_thresholds : dict or None
        Hydropathy thresholds for peptide synthesis difficulty scoring.
        Keys match the parameters of
        ``peptide_synthesis_difficulty_score_tuple``. When None the
        compiled-in defaults from ``config.defaults`` are used.

    manufacturability_rules : sequence of str or None
        Ordered list of manufacturability rule names to drive the
        lexicographic sort tuple. Names must appear in
        ``MANUFACTURABILITY_RULE_REGISTRY``. When None the legacy
        10-rule default order is used (byte-identical with prior
        releases).

    combined_score_expr : str or None
        DSL expression evaluated against this VaccinePeptide to
        produce ``combined_score``. See
        :mod:`vaxrank.combined_score_dsl` for grammar and bindings
        (``target_epitope_score``, ``n_alt_reads``,
        ``expression_score``, ...). ``None`` resolves to
        ``sqrt(n_rna_alt) * target_epitope_score`` with a mutation fragment,
        or ``target_epitope_score`` for an antigen without one. Explicit
        expressions are preserved and must use available bindings.

    ranking_rules : sequence of str or None
        Ordered list of ranking rule names driving the lexicographic
        sort tuple on ``lexicographic_sort_key``. Names must appear in
        ``RANKING_RULE_REGISTRY``; the special sentinel
        ``"manufacturability"`` expands to the peptide's manufacturability
        sort tuple. ``None`` uses the seven-entry mutation default when a
        fragment is present. Without a fragment it uses target epitope score,
        manufacturability, then self epitope score. Explicit rules are preserved;
        mutation-only rules require a fragment.

    antigen : VaccineAntigen, optional
        Source sequence, targetable intervals and provenance. Required when no
        mutation fragment is supplied. Its source kind does not fabricate RNA
        support: defaults depend on the available fragment evidence.
    """

    mutant_protein_fragment: Any = None
    epitopes: list = field(default_factory=list)
    num_target_epitopes_to_keep: Optional[int] = None
    sort_epitopes_by: str = "ic50"
    manufacturability_thresholds: Optional[dict] = None
    manufacturability_rules: Any = None
    manufacturability_process_profile: Any = None
    # DSL expression that produces this peptide's ``combined_score``.
    # ``None`` resolves from the available fragment evidence. The resolved
    # expression is used by the DSL and retained during serialization.
    combined_score_expr: Optional[str] = None
    ranking_rules: Optional[tuple] = None
    antigen: Optional[VaccineAntigen] = None
    window_selection_audit: dict = field(default_factory=dict)
    shared_sequence_rna_support: tuple = field(default_factory=tuple)

    # Derived attributes computed in __post_init__ — not part of the
    # serialized form. `init=False` keeps them out of the generated
    # __init__ signature; default=None gives them a sane pre-computed
    # value for any pathway that inspects fields before __post_init__.
    target_epitopes: list = field(default_factory=list, init=False, repr=False)
    self_epitopes: list = field(default_factory=list, init=False, repr=False)
    non_target_epitopes: list = field(default_factory=list, init=False, repr=False)
    self_epitope_score: float = field(default=0.0, init=False, repr=False)
    target_epitope_score: float = field(default=0.0, init=False, repr=False)

    def __post_init__(self):
        fragment = self.mutant_protein_fragment
        mutation_start = getattr(
            fragment, "mutant_amino_acid_start_offset", None
        )
        mutation_end = getattr(fragment, "mutant_amino_acid_end_offset", None)
        fragment_has_targetable_interval = (
            isinstance(getattr(fragment, "amino_acids", None), str)
            and isinstance(mutation_start, int)
            and isinstance(mutation_end, int)
        )
        if self.antigen is None and fragment_has_targetable_interval:
            self.antigen = VaccineAntigen.from_mutant_protein_fragment(fragment)
        if self.antigen is None:
            raise ValueError(
                "VaccinePeptide requires a VaccineAntigen or mutation fragment"
            )
        if not self.antigen.tumor_specificity.admits_construct:
            raise ValueError(
                "A held-out antigen cannot be used to construct a VaccinePeptide"
            )
        if self.antigen.kind != ANTIGEN_KIND_MUTATION and fragment is not None:
            from varcode import StructuralVariant
            if self.antigen.kind != 'SV' or not isinstance(fragment.variant, StructuralVariant):
                raise ValueError(
                    "A non-mutation VaccinePeptide must not carry a mutation fragment"
                )
        if (
            fragment is not None
            and fragment.amino_acids != self.antigen.amino_acids
        ):
            raise ValueError(
                "VaccineAntigen and fragment amino-acid sequences differ"
            )
        for epitope in self.epitopes:
            match = epitope.self_reference_match
            if match is not None and match.antigen_kind != self.antigen.kind:
                raise ValueError(
                    "Epitope self-reference policy does not match antigen kind"
                )

        # Normalize the optional collection/tuple fields.
        self.manufacturability_thresholds = self.manufacturability_thresholds or {}
        if self.manufacturability_rules is not None:
            self.manufacturability_rules = resolve_manufacturability_rules(
                self.manufacturability_rules
            )
        if self.manufacturability_process_profile is not None:
            self.manufacturability_process_profile = normalize_process_profile_spec(
                self.manufacturability_process_profile
            )
        if self.ranking_rules is not None:
            self.ranking_rules = tuple(self.ranking_rules)
        self.shared_sequence_rna_support = tuple(self.shared_sequence_rna_support or ())

        # Resolve the score expression: user-supplied or the canonical
        # default. Pre-parse once so syntax errors surface at config /
        # construction time, not after a full ranking run. The AST is
        # the single artifact ``combined_score`` evaluates against —
        # there is no fallback Python branch for the default formula.
        if self.combined_score_expr is None:
            self.combined_score_expr = (DEFAULT_COMBINED_SCORE_EXPR if fragment is not None
                                        else SOURCE_AGNOSTIC_COMBINED_SCORE_EXPR)
        if self.ranking_rules is None and fragment is None:
            self.ranking_rules = SOURCE_AGNOSTIC_RANKING_RULES
        self._combined_score_expr_ast = parse_combined_score_expr(
            self.combined_score_expr)
        if fragment is None:
            unavailable_bindings = (
                combined_score_binding_names(self._combined_score_expr_ast)
                - SOURCE_AGNOSTIC_BINDINGS
            )
            if unavailable_bindings:
                raise ValueError(
                    "Antigen-backed VaccinePeptide combined_score_expr uses "
                    "mutation-only or unknown binding(s): %s"
                    % ", ".join(sorted(unavailable_bindings))
                )
            assert self.ranking_rules is not None
            mutation_rules = set(self.ranking_rules) & MUTATION_SPECIFIC_RANKING_RULES
            if mutation_rules:
                raise ValueError(
                    "Antigen-backed VaccinePeptide ranking_rules use "
                    "mutation-only rule(s): %s"
                    % ", ".join(sorted(mutation_rules))
                )

        # Sort key over CandidateEpitope: pick the strongest pMHC_affinity
        # record across all predictors / alleles inside the CandidateEpitope.
        # Legacy semantic: sort by the SINGLE best (peptide, allele,
        # predictor) row's ic50 or percentile_rank — which here is
        # the min over the flat leaf set. ``best_affinity()`` would
        # raise on multi-predictor Epitopes (cross-predictor ranking
        # ambiguous), so we iterate ``predictions_flat()`` + filter
        # by kind and take ``min``. Epitopes with no affinity record
        # sort to the end via +inf.
        sort_by = self.sort_epitopes_by
        use_rank = sort_by == "percentile_rank"

        def _epitope_sort_key(e):
            return epitope_affinity_sort_key(e, use_rank=use_rank)

        # Source-agnostic target/self split. New producers require explicit
        # targetable-mask overlap and use the antigen-aware exact-self result.
        # Legacy rows have ``overlaps_targetable=None`` and retain their old
        # eligibility; ``occurs_in_self_reference`` falls back to the raw
        # reference boolean when no explicit result was serialized.
        target_list = []
        self_list = []
        non_target_list = []
        for e in self.epitopes:
            is_self = e.occurs_in_self_reference
            is_target = e.is_targetable
            if is_target and not is_self:
                target_list.append(e)
            if is_self:
                self_list.append(e)
            if not is_target:
                non_target_list.append(e)
        if len(target_list) > 1:
            target_list.sort(key=_epitope_sort_key)
        if self.num_target_epitopes_to_keep:
            target_list = target_list[: self.num_target_epitopes_to_keep]
        self.target_epitopes = target_list

        if len(self_list) > 1:
            self_list.sort(key=_epitope_sort_key)
        self.self_epitopes = self_list

        if len(non_target_list) > 1:
            non_target_list.sort(key=_epitope_sort_key)
        self.non_target_epitopes = non_target_list

        # The per-epitope total score lives on ``CandidateEpitope`` as
        # ``epitope_score`` (sum of its ``per_allele_scores`` populated
        # at predict time by the configured ``EpitopeConfig.score_expr``
        # — see :mod:`vaxrank.epitope_dsl`). VaccinePeptide is downstream
        # of scoring; it never recomputes from ic50 / percentile_rank.
        # This is what makes the DSL the single source of truth: change
        # the per-prediction formula in one place and the change flows
        # all the way through to ``combined_score``.
        def presentation_score(epitopes):
            increments = {}
            for epitope in epitopes:
                increments[epitope.sequence] = max(
                    increments.get(epitope.sequence, 0.), epitope.ms_increment)
            return sum(sum(e.per_allele_scores.values()) for e in epitopes) + sum(increments.values())
        self.self_epitope_score = presentation_score(self.self_epitopes)
        self.target_epitope_score = presentation_score(self.target_epitopes)

    @cached_property
    def manufacturability_scores(self) -> ManufacturabilityScores:
        """Compute Topiary properties on first use unless the caller supplied scores."""
        return ManufacturabilityScores.from_amino_acids(self.amino_acids)

    def with_isolated_epitopes(self):
        """Detach retained windows from mutable prediction and evidence mappings."""
        epitopes = []
        for epitope in self.epitopes:
            isolated = epitope.sliced(0, len(epitope.source_sequence))
            if isolated is None:
                raise ValueError("Retained epitope falls outside its source window")
            epitopes.append(isolated)
        return replace(self, epitopes=epitopes)

    @property
    def amino_acids(self):
        """Amino-acid sequence of this vaccine candidate."""
        assert self.antigen is not None
        return self.antigen.amino_acids

    def peptide_synthesis_difficulty_score_tuple(
            self,
            max_c_terminal_hydropathy=1.5,
            min_kmer_hydropathy=0.0,
            max_kmer_hydropathy_low_priority=1.5,
            max_kmer_hydropathy_high_priority=2.5,
            rules=None):
        """
        Generates a tuple of scores used for lexicographic sorting of vaccine
        peptides. Each entry corresponds to one rule in ``rules`` (defaults
        to ``DEFAULT_MANUFACTURABILITY_RULES`` — the legacy 10-rule order).

        The most important default criterion is to minimize the number of
        cysteines in the sequence (to prevent disulfide bonds), followed by
        keeping C-terminal 7-mer GRAVY below 1.5 and no 7-mer window above
        2.5 (Kyte & Doolittle 1982). Remaining tie-breakers target
        problematic terminal residues, Asp-Pro bonds, and lower-priority
        hydropathy bounds.

        Users can reorder, disable, or subset these by passing a ``rules``
        list (names from ``MANUFACTURABILITY_RULE_REGISTRY``) — typically
        set once on the config and threaded through.

        (Sort criteria determined through conversations with manufacturer)
        """
        thresholds = {
            "max_c_terminal_hydropathy": max_c_terminal_hydropathy,
            "min_kmer_hydropathy": min_kmer_hydropathy,
            "max_kmer_hydropathy_low_priority": max_kmer_hydropathy_low_priority,
            "max_kmer_hydropathy_high_priority": max_kmer_hydropathy_high_priority,
        }
        resolved_rules = resolve_manufacturability_rules(rules)
        needs_scores = any(
            name not in ASSESSMENT_MANUFACTURABILITY_RULES
            for name in resolved_rules
        )
        return compute_manufacturability_tuple(
            self.manufacturability_scores if needs_scores else None,
            thresholds,
            rules=resolved_rules,
            sequence=self.amino_acids,
            process_profile=self.manufacturability_process_profile,
        )

    def manufacturability_assessment(self, profile=None):
        """Return a process-parameterized :class:`ManufacturabilityAssessment`."""
        from .spps_manufacturability import assess_peptide_manufacturability

        effective_profile = (
            self.manufacturability_process_profile if profile is None else profile
        )
        return assess_peptide_manufacturability(self.amino_acids, effective_profile)

    def lexicographic_sort_key(self):
        """
        Build the tuple used to sort vaccine peptides lexicographically.

        Rules come from ``self.ranking_rules`` if supplied, otherwise
        ``DEFAULT_RANKING_RULES`` (see ``vaxrank.ranking``). The special
        ``"manufacturability"`` sentinel expands in place using this
        peptide's own manufacturability rules + thresholds. The default
        order is byte-identical to what this method produced before the
        rules were extracted — the parity is pinned by
        ``tests/test_ranking.py::test_default_rules_match_legacy_tuple``.
        """
        return compute_ranking_tuple(self, rules=self.ranking_rules)

    def contains_target_epitopes(self):
        return len(self.target_epitopes) > 0

    @property
    def expression_score(self):
        # Honest expression metric. Prefer fragments when the source reports
        # them: paired mates are one independent observation, and rewarding
        # both would bias the score toward duplicate-heavy loci. If the user
        # writes a different ``combined_score_expr`` that doesn't reference
        # this property, it is still queryable for reports.
        if self.mutant_protein_fragment is None:
            raise ValueError(
                "Mutation RNA expression_score is unavailable for this antigen"
            )
        fragment = self.mutant_protein_fragment
        # ``VaccinePeptide`` has long supported fragment-like inputs in the
        # public API. Fall back for callers built against the older shape;
        # current MutantProteinFragment instances always expose n_rna_alt.
        n_rna_alt = getattr(fragment, "n_rna_alt", fragment.n_alt_reads)
        return math.sqrt(n_rna_alt or 0)

    @property
    def combined_score(self):
        # Single code path: evaluate the (pre-parsed) DSL expression.
        # When the user didn't override, ``combined_score_expr`` was
        # resolved to ``DEFAULT_COMBINED_SCORE_EXPR`` in
        # ``__post_init__`` — the default formula is *evaluated*
        # through the DSL, not branched around.
        return evaluate_combined_score(
            self._combined_score_expr_ast, self)

    def to_dict(self):
        # The persisted form combines the filtered target + self lists
        # with non-target/non-self safety facts back into one ``epitopes``
        # list. Exact-self non-targets already appear in ``self_epitopes`` and
        # are not duplicated. Also trim fields that match their defaults.
        non_target_only = [
            epitope for epitope in self.non_target_epitopes
            if not epitope.occurs_in_self_reference
        ]
        epitopes = self.target_epitopes + self.self_epitopes + non_target_only
        d = {
            "epitopes": epitopes,
            "num_target_epitopes_to_keep": self.num_target_epitopes_to_keep,
            "sort_epitopes_by": self.sort_epitopes_by,
        }
        if self.mutant_protein_fragment is not None:
            d["mutant_protein_fragment"] = self.mutant_protein_fragment
        if self.antigen is not None:
            d["antigen"] = self.antigen
        if self.manufacturability_thresholds:
            d["manufacturability_thresholds"] = self.manufacturability_thresholds
        if self.manufacturability_rules is not None:
            d["manufacturability_rules"] = list(self.manufacturability_rules)
        if self.manufacturability_process_profile is not None:
            d["manufacturability_process_profile"] = self.manufacturability_process_profile
        if self.combined_score_expr != DEFAULT_COMBINED_SCORE_EXPR:
            d["combined_score_expr"] = self.combined_score_expr
        if self.ranking_rules is not None:
            d["ranking_rules"] = list(self.ranking_rules)
        if self.window_selection_audit:
            d['window_selection_audit'] = self.window_selection_audit
        if self.shared_sequence_rna_support:
            d['shared_sequence_rna_support'] = list(self.shared_sequence_rna_support)
        return d
