"""Opt-in window heuristics over scored ligands and typed cleavage evidence.

These are design utilities, not calibrated immunogenicity or serum survival
probabilities. See docs/selection-policies.md for assumptions and sources.
"""

from bisect import bisect_left
from dataclasses import asdict, dataclass, replace
import math
from operator import itemgetter
from typing import Any, Callable

import msgspec
from mhctools import PeptideInput
from mhctools.peptidases import get_cleavage_model

from .cleavage_inference import audit_peptidase_inputs
from .combined_score_dsl import (
    ABUNDANCE_BINDINGS,
    COUNT_BINDINGS,
    SOURCE_AGNOSTIC_BINDINGS,
    _FUNCTIONS as COMBINED_SCORE_FUNCTIONS,
    _abundance_bindings,
    _count as combined_score_count,
    combined_score_binding_names,
    compiled_combined_score_expr,
    evaluate_combined_score,
    parse_combined_score_expr,
)
from .epitope_logic import index_epitopes_by_offset, slice_indexed_epitopes
from .manufacturability import (
    ASSESSMENT_MANUFACTURABILITY_RULES,
    ManufacturabilityScores,
    compute_manufacturability_tuple,
    resolve_manufacturability_rules,
)
from .ranking import (
    DEFAULT_RANKING_RULES,
    MANUFACTURABILITY_SENTINEL,
    MUTATION_SPECIFIC_RANKING_RULES,
    RANKING_RULE_REGISTRY,
    SOURCE_AGNOSTIC_RANKING_RULES,
    select_near_best,
)
from .rna_support import RNA_BINDINGS
from .shared_sequence_rna import SHARED_RNA_BINDINGS
from .spps_manufacturability import normalize_process_profile_spec
from .vaccine_config import (
    DEFAULT_COMBINED_SCORE_EXPR,
    SOURCE_AGNOSTIC_COMBINED_SCORE_EXPR,
)
from .vaccine_peptide import VaccinePeptide, epitope_affinity_sort_key

_DEFAULT_LEXICOGRAPHIC_SORT_KEY = VaccinePeptide.lexicographic_sort_key


SERUM_PANEL = ('dpp4-qpisa', 'fap-endo-gp', 'fap-dipeptidyl',
               'ace-dipeptidyl', 'cpn-basic')


@dataclass(frozen=True)
class WindowSelection:
    self_weight: float = 0.0
    serum_weight: float = 0.0
    min_target_fraction: float = .95
    enumerate_lengths: bool = True
    serum_models: tuple[str, ...] = SERUM_PANEL
    dpp4_depletion_threshold: float = 1.0

    def __post_init__(self):
        if type(self.enumerate_lengths) is not bool:
            raise ValueError('enumerate_lengths must be a boolean')
        for name in ('self_weight', 'serum_weight', 'min_target_fraction', 'dpp4_depletion_threshold'):
            value = getattr(self, name)
            if isinstance(value, bool) or not math.isfinite(value) or value < 0:
                raise ValueError('%s must be finite and nonnegative' % name)
        if self.serum_weight > 1 or not 0 < self.min_target_fraction <= 1:
            raise ValueError('serum_weight must be <= 1 and min_target_fraction in (0, 1]')
        if not self.serum_models or len(set(self.serum_models)) != len(self.serum_models):
            raise ValueError('serum_models must be a nonempty, unique panel')
        if set(self.serum_models) - set(SERUM_PANEL):
            raise ValueError('Use reviewed serum models: %s' % ', '.join(SERUM_PANEL))

    @classmethod
    def resolve(cls, value):
        if isinstance(value, cls):
            return value
        unknown = set(value) - set(cls.__dataclass_fields__)
        if unknown:
            raise ValueError('Unknown window selection settings: %s' % sorted(unknown))
        return msgspec.convert(value, cls)


def candidate_window_coordinates(source, *, lengths, required_spans=None, targetable_mask=None):
    """Find eligible half-open windows before allocating peptide objects.

    Parameters
    ----------
    source : MutantProteinFragment or VaccineAntigen
        Mutation fragments use the same stable order as sorted_subsequences.
        Other antigens use increasing offsets.
    lengths : iterable of int
        Window lengths in the order requested, clipped to the source length.
    required_spans : iterable of (int, int), optional
        Require a window to contain at least one complete epitope interval.
        None disables this constraint. An empty collection matches no window.
    targetable_mask : TargetableMask, optional
        Require overlap with this mask in source coordinates.

    Returns
    -------
    list of (int, int)
        Zero-based start and exclusive end for each retained window.
    """
    total = len(source.amino_acids)
    mutation_start = getattr(source, 'mutant_amino_acid_start_offset', None)
    mutation_end = getattr(source, 'mutant_amino_acid_end_offset', None)
    if (mutation_start is None) != (mutation_end is None):
        raise ValueError("Mutation start and end must be specified together")
    # For the first span starting at or after a window's left edge, the
    # minimum end over that suffix tells us whether any complete span fits.
    starts, min_ends = [], []
    if required_spans is not None:
        for left, right in sorted(required_spans):
            if not 0 <= left < right <= total:
                raise ValueError("Epitope interval is outside the source sequence")
            starts.append(left)
            min_ends.append(right)
        if not starts:
            return []
        for i in range(len(min_ends) - 2, -1, -1):
            min_ends[i] = min(min_ends[i], min_ends[i + 1])

    coordinates = []
    for requested in lengths:
        if requested <= 0:
            raise ValueError("Window lengths must be positive")
        length = min(requested, total)
        eligible = []
        for start in range(total - length + 1):
            end = start + length
            if starts:
                index = bisect_left(starts, start)
                if index == len(starts) or min_ends[index] > end:
                    continue
            if targetable_mask is not None and not targetable_mask.overlaps(start, end):
                continue
            if mutation_start is None or mutation_end is None:
                coordinates.append((start, end))
            else:
                left = min(length, max(0, mutation_start - start))
                right = min(length, max(0, mutation_end - start))
                eligible.append((-min(left, length - right), left - right, start))
        coordinates.extend((start, start + length) for _, _, start in sorted(eligible))
    return coordinates


def serum_profiles(peptides, policy, *, n_term, c_term):
    """Evaluate each distinct substrate once per model, preserving panel order."""
    if not policy.serum_weight:
        return {}
    sequences = list(dict.fromkeys(p.amino_acids for p in peptides))
    substrates = [PeptideInput(seq, n_term=n_term, c_term=c_term) for seq in sequences]
    results = [audit_peptidase_inputs(substrates, get_cleavage_model(name))
               for name in policy.serum_models]
    return dict(zip(sequences, zip(*results, strict=True), strict=True))


def window_metrics(peptide, policy, *, n_term='free', c_term='free', include_details=True,
                   profiles_by_sequence=None):
    """Count each sequence/allele once. A surviving copy preserves its content.

    Only a supported cut strictly inside an epitope destroys that epitope.
    We evaluate first cuts on the actual substrate, not an assumed cascade.
    """
    profiles = ()
    cuts = set()
    if policy.serum_weight:
        if profiles_by_sequence is None:
            profiles_by_sequence = serum_profiles([peptide], policy, n_term=n_term, c_term=c_term)
        profiles = profiles_by_sequence[peptide.amino_acids]
        for profile in profiles:
            for site in profile.sites:
                if (site.status == 'matched' or (
                        profile.model.name == 'dpp4-qpisa' and site.status == 'scored'
                        and site.score >= policy.dpp4_depletion_threshold)):
                    cuts.add(site.bond)
    target, protected, self_scores = {}, {}, {}
    target_ms, protected_ms, self_ms = {}, {}, {}
    target_details, self_details = [], []
    has_cuts = bool(cuts)
    for epitope in peptide.target_epitopes:
        if has_cuts:
            internal_cuts = sorted(bond for bond in cuts
                                   if epitope.offset < bond < epitope.offset + len(epitope.sequence))
            damaged = bool(internal_cuts)
        else:
            internal_cuts = []
            damaged = False
        increment = epitope.ms_increment
        if not math.isfinite(increment) or increment < 0:
            raise ValueError('Window utility requires finite, nonnegative MS increments')
        target_ms[epitope.sequence] = max(target_ms.get(epitope.sequence, 0.), increment)
        if has_cuts:
            protected_ms[epitope.sequence] = max(protected_ms.get(epitope.sequence, 0.),
                                                 0. if damaged else increment)
        for allele, score in epitope.per_allele_scores.items():
            if not math.isfinite(score) or score < 0:
                raise ValueError('Window utility requires finite, nonnegative epitope scores')
            key = epitope.sequence, allele
            target[key] = max(target.get(key, 0.), score)
            if has_cuts:
                protected[key] = max(protected.get(key, 0.), 0. if damaged else score)
        if include_details:
            target_details.append(dict(sequence=epitope.sequence, offset=epitope.offset,
                                       **({'ms_increment': increment} if increment else {}),
                                       allele_scores=dict(epitope.per_allele_scores), internal_cuts=internal_cuts))
    for epitope in peptide.epitopes:
        if epitope.occurs_in_non_CTA_reference:
            increment = epitope.ms_increment
            if not math.isfinite(increment) or increment < 0:
                raise ValueError('Window utility requires finite, nonnegative MS increments')
            self_ms[epitope.sequence] = max(self_ms.get(epitope.sequence, 0.), increment)
            for allele, score in epitope.per_allele_scores.items():
                if not math.isfinite(score) or score < 0:
                    raise ValueError('Window utility requires finite, nonnegative self scores')
                key = epitope.sequence, allele
                self_scores[key] = max(self_scores.get(key, 0.), score)
            if include_details:
                self_details.append(dict(sequence=epitope.sequence, offset=epitope.offset,
                                         allele_scores=dict(epitope.per_allele_scores),
                                         source_match=(asdict(epitope.self_reference_match)
                                                       if epitope.self_reference_match else None)))
    total = sum(target.values()) + sum(target_ms.values())
    at_risk = (total - sum(protected.values()) - sum(protected_ms.values())) if has_cuts else 0.0
    burden = sum(self_scores.values()) + sum(self_ms.values())
    utility = (total - policy.serum_weight * at_risk) / (1 + policy.self_weight * burden)
    return dict(target_score=total, non_cta_self_score=burden, at_risk_target_score=at_risk,
                utility=utility, cuts=sorted(cuts),
                target_details=target_details, non_cta_self_details=self_details,
                self_provenance_complete=all(e.self_reference_match is not None and
                    e.self_reference_match.source_provenance_complete for e in peptide.epitopes),
                cleavage_profiles=[asdict(p) for p in profiles] if include_details else [],
                unassessed_models=[p.model.name for p in profiles
                                   if p.status in ('unassessed', 'failed')])


def _antigen_source_summary(antigen, cache):
    metadata = antigen.source_metadata
    try:
        key = (
            antigen.source_identifier,
            antigen.gene_name,
            antigen.gene_id,
            antigen.transcript_ids,
            antigen.protein_ids,
            antigen.species,
            metadata,
        )
        cached = cache.get(key)
        if cached is not None:
            return cached
    except TypeError:
        key = None
    summary = {
        field: getattr(antigen, field)
        for field in (
            'source_identifier', 'gene_name', 'gene_id', 'transcript_ids',
            'protein_ids', 'species', 'source_metadata',
        )
    }
    if key is not None:
        cache[key] = summary
    return summary


def window_priority(metric, policy, best_target, length, preferred_length):
    """Return the leading comparison fields, or None for an ineligible window."""
    if not (best_target > 0 and metric['target_score'] >= best_target * policy.min_target_fraction
            and not metric['unassessed_models']):
        return None
    return -metric['utility'], abs(length - preferred_length)


def select_windows(candidates, policy, *, preferred_length, limit,
                   n_term='free', c_term='free', audit_out=None):
    """Retain target content first, then minimize self/degradation burden."""
    policy = WindowSelection.resolve(policy)
    if not candidates:
        return []
    profiles_by_sequence = serum_profiles(candidates, policy, n_term=n_term, c_term=c_term)
    metrics = [
        window_metrics(vp, policy, include_details=False, profiles_by_sequence=profiles_by_sequence)
        for vp in candidates
    ]
    best_target = max(m['target_score'] for m in metrics)
    policy_dict = asdict(policy)
    source_cache = {}
    rules_cache = {}
    alternatives = []
    retained = []
    for index, (vp, metric) in enumerate(zip(candidates, metrics)):
        metric['source'] = _antigen_source_summary(vp.antigen, source_cache)
        priority = window_priority(metric, policy, best_target, len(vp.amino_acids), preferred_length)
        eligible = priority is not None
        parent_window = vp.window_selection_audit.get('parent_window')
        vp.window_selection_audit = dict(policy=policy_dict, **metric)
        ordering_key = ([*priority, list(vp.lexicographic_sort_key()), index]
                        if priority is not None else None)
        rules_key = vp.ranking_rules if vp.ranking_rules is not None else DEFAULT_RANKING_RULES
        ranking_rules = rules_cache.get(rules_key)
        if ranking_rules is None:
            ranking_rules = list(rules_key)
            rules_cache[rules_key] = ranking_rules
        alternatives.append(dict(sequence=vp.amino_acids, eligible=eligible,
                                 input_order=index, ordering_key=ordering_key,
                                 ranking_rules=ranking_rules,
                                 ineligibility_reason=('unassessed_serum_model' if metric['unassessed_models']
                                                       else 'target_retention' if not eligible else None),
                                 **{k: v for k, v in metric.items() if k not in (
                                     'cleavage_profiles', 'target_details', 'non_cta_self_details')}))
        if parent_window is not None:
            alternatives[-1]['parent_window'] = parent_window
        if eligible:
            retained.append(index)
    retained.sort(key=lambda index: alternatives[index]['ordering_key'])
    ranks = {index: rank for rank, index in enumerate(retained, 1)}
    chosen = set(retained[:limit])
    for index, (vp, alternative) in enumerate(zip(candidates, alternatives)):
        alternative.update(selection_rank=ranks.get(index), selected=index in chosen,
                           decision_reason=(alternative['ineligibility_reason'] or
                                            ('within_window_limit' if index in chosen else 'window_limit')))
        vp.window_selection_audit.update(
            decision={key: alternative[key] for key in (
                'input_order', 'ordering_key', 'ranking_rules', 'selection_rank', 'selected', 'decision_reason')},
            preferred_length=preferred_length, limit=limit)
        if 'parent_window' in alternative:
            vp.window_selection_audit['parent_window'] = alternative['parent_window']
    selected = [candidates[index] for index in retained[:limit]]
    for vp in selected:
        full_metrics = window_metrics(vp, policy, profiles_by_sequence=profiles_by_sequence)
        vp.window_selection_audit['target_details'] = full_metrics['target_details']
        vp.window_selection_audit['non_cta_self_details'] = full_metrics['non_cta_self_details']
        vp.window_selection_audit['cleavage_profiles'] = full_metrics['cleavage_profiles']
        vp.window_selection_audit['alternatives'] = alternatives
    if audit_out is not None:
        audit_out.append(dict(policy=policy_dict, alternatives=alternatives,
                              preferred_length=preferred_length, limit=limit,
                              selected=[vp.amino_acids for vp in selected]))
    return selected


def record_ranked_window_decisions(candidates, retained, selected, *, score_fraction, fraction_applied, limit):
    """Capture the existing score-fraction/lexicographic selection, without reranking."""
    ranks = {id(peptide): rank for rank, peptide in enumerate(retained, 1)}
    chosen = {id(peptide) for peptide in selected}
    alternatives = []
    for index, peptide in enumerate(candidates):
        eligible = id(peptide) in ranks
        alternatives.append(dict(sequence=peptide.amino_acids, input_order=index,
            eligible=eligible, selected=id(peptide) in chosen, selection_rank=ranks.get(id(peptide)),
            decision_reason=('score_fraction' if not eligible else
                             'within_window_limit' if id(peptide) in chosen else 'window_limit'),
            ordering_key=[list(peptide.lexicographic_sort_key()), index] if eligible else None,
            ranking_rules=list(peptide.ranking_rules if peptide.ranking_rules is not None else DEFAULT_RANKING_RULES),
            combined_score=peptide.combined_score, target_score=peptide.target_epitope_score,
            parent_window=peptide.window_selection_audit.get('parent_window')))
    for peptide in selected:
        index = next(i for i, candidate in enumerate(candidates) if candidate is peptide)
        decision = alternatives[index]
        peptide.window_selection_audit = dict(
            algorithm='score_fraction_then_ranking',
            policy=dict(score_fraction_of_best=score_fraction, fraction_applied=fraction_applied),
            limit=limit, decision={key: decision[key] for key in (
                'input_order', 'ordering_key', 'ranking_rules', 'selection_rank', 'selected', 'decision_reason')},
            parent_window=decision['parent_window'], alternatives=alternatives,
            target_score=peptide.target_epitope_score, combined_score=peptide.combined_score,
            target_details=[dict(sequence=e.sequence, offset=e.offset, allele_scores=dict(e.per_allele_scores))
                            for e in peptide.target_epitopes])


def target_content(peptide, *, positioned=False):
    """Target peptide/allele identities, optionally anchored to the source."""
    start = peptide.window_selection_audit.get('parent_window', {}).get('start', 0)
    return {(epitope.sequence, allele, start + epitope.offset) if positioned else (epitope.sequence, allele)
            for epitope in peptide.target_epitopes for allele in epitope.per_allele_scores}


def overlapping_windows(left, right):
    """Shared source residues, using zero-based half-open parent coordinates."""
    return (left['sequence'] == right['sequence']
            and left['start'] < right['end'] and right['start'] < left['end'])


def select_source_windows(candidates, *, limit=3, score_fraction=.99, policy=None,
                          preferred_length=25, n_term='free', c_term='free', audit_out=None,
                          required_content=None):
    """Greedily select distinct regions; near-best comparisons restart per region.

    Candidates must carry coordinates on one translated source. Scores remain
    the configured DSL scores; this adds a geometric constraint, not a score.
    """
    if type(limit) is not int or limit < 1:
        raise ValueError('Source window limit must be a positive integer')
    candidates = list(candidates)
    if not candidates:
        return []
    parents = [vp.window_selection_audit.get('parent_window') for vp in candidates]
    if any(p is None or p['sequence'][p['start']:p['end']] != vp.amino_acids
           for p, vp in zip(parents, candidates)):
        raise ValueError('Source windows require exact parent sequence coordinates')
    if len({p['sequence'] for p in parents}) != 1:
        raise ValueError('Select windows separately for competing translated source contexts')
    resolved_policy = WindowSelection.resolve(policy) if policy is not None else None
    profiles_by_sequence = {}
    if resolved_policy is not None:
        profiles_by_sequence = serum_profiles(candidates, resolved_policy, n_term=n_term, c_term=c_term)
        for vp in candidates:
            # Populate every score before comparing regions: a DSL expression
            # may use window utility, including self/cleavage penalties.
            vp.window_selection_audit.update(
                window_metrics(
                    vp, resolved_policy, include_details=False, profiles_by_sequence=profiles_by_sequence
                )
            )
    contents = [target_content(vp) for vp in candidates]
    available = [i for i, vp in enumerate(candidates) if not required_content
                 or required_content <= target_content(vp, positioned=True)]
    combined_scores = [vp.combined_score for vp in candidates]
    selected, used_content = [], set()
    excluded = set(range(len(candidates))).difference(available) if required_content else ()
    decisions = dict.fromkeys(excluded, 'target_preservation')
    # Uncompared alternatives keep their score and decision without running
    # the synthesis model solely to populate a hypothetical tie-break.
    ordering_keys = {}
    while available and len(selected) < limit:
        near_best = select_near_best(
            available,
            lambda i: combined_scores[i],
            score_fraction,
        )
        contenders = near_best
        if resolved_policy is not None:
            # This selector needs only the first of select_windows' results.
            # Compare utility and length before computing expensive tie-breaks.
            best_target = max(candidates[i].window_selection_audit['target_score'] for i in near_best)
            priorities = {}
            for i in near_best:
                vp = candidates[i]
                priority = window_priority(
                    vp.window_selection_audit, resolved_policy, best_target,
                    len(vp.amino_acids), preferred_length,
                )
                if priority is not None:
                    priorities[i] = priority
            if not priorities:
                decisions.update(dict.fromkeys(near_best, 'window_policy'))
                rejected = set(near_best)
                available = [i for i in available if i not in rejected]
                continue
            best_priority = min(priorities.values())
            contenders = [i for i, priority in priorities.items() if priority == best_priority]
        for i in contenders:
            if i not in ordering_keys:
                ordering_keys[i] = [list(candidates[i].lexicographic_sort_key()), i]
        chosen = min(contenders, key=ordering_keys.__getitem__)
        selected.append(chosen)
        used_content.update(contents[chosen])
        decisions[chosen] = 'selected_source_window'
        remaining = []
        for i in available:
            if i == chosen:
                continue
            if overlapping_windows(parents[i], parents[chosen]):
                decisions[i] = 'overlaps_selected_window'
            elif contents[i] and contents[i] <= used_content:
                decisions[i] = 'no_additional_target_content'
            else:
                remaining.append(i)
        available = remaining
    for i in available:
        decisions[i] = 'source_window_limit'
    selected_ranks = {idx: rank for rank, idx in enumerate(selected, 1)}
    source_cache = {}
    rules_cache = {}
    alternatives = []
    for i, vp in enumerate(candidates):
        rules_key = vp.ranking_rules if vp.ranking_rules is not None else DEFAULT_RANKING_RULES
        ranking_rules = rules_cache.get(rules_key)
        if ranking_rules is None:
            ranking_rules = list(rules_key)
            rules_cache[rules_key] = ranking_rules
        alternatives.append(dict(
            sequence=vp.amino_acids,
            parent_window=parents[i],
            input_order=i,
            eligible=decisions[i] not in ('window_policy', 'target_preservation'),
            selected=i in selected_ranks,
            selection_rank=selected_ranks.get(i),
            decision_reason=decisions[i],
            combined_score=combined_scores[i],
            target_score=vp.target_epitope_score,
            utility=vp.window_selection_audit.get('utility'),
            source=_antigen_source_summary(vp.antigen, source_cache),
            ranking_rules=ranking_rules,
            ordering_key=ordering_keys.get(i),
        ))
    positioned_cache: dict[int, set[tuple[str, str, int]]] = {}

    def positioned_content(idx):
        cached = positioned_cache.get(idx)
        if cached is None:
            cached = target_content(candidates[idx], positioned=True)
            positioned_cache[idx] = cached
        return cached

    resolved_policy_dict = asdict(resolved_policy) if resolved_policy is not None else {}
    policy_payload = {**resolved_policy_dict, 'score_fraction_of_best': score_fraction}
    result = []
    for rank, i in enumerate(selected, 1):
        vp = candidates[i]
        if resolved_policy is not None:
            full_metrics = window_metrics(
                vp, resolved_policy, profiles_by_sequence=profiles_by_sequence
            )
            vp.window_selection_audit = dict(
                full_metrics, source=alternatives[i]['source'], parent_window=parents[i]
            )
        required = positioned_content(i)
        if required:
            min_req_start = min(abs_pos for _, _, abs_pos in required)
            max_req_end = max(abs_pos + len(seq) for seq, _, abs_pos in required)
            other_selected = [parents[k] for k in selected if k != i]
            manufacturing = [
                dict(sequence=candidates[j].amino_acids, parent_window=parents[j])
                for j, parent_j in enumerate(parents)
                if j != i
                and parent_j['start'] <= min_req_start
                and parent_j['end'] >= max_req_end
                and required <= positioned_content(j)
                and not any(overlapping_windows(parent_j, other) for other in other_selected)
            ]
        else:
            manufacturing = []
        vp.window_selection_audit.update(
            algorithm='non_overlapping_source_windows',
            policy=dict(policy_payload),
            limit=limit, preferred_length=preferred_length, parent_window=parents[i],
            source_window=dict(index=rank, start=parents[i]['start'], end=parents[i]['end'],
                               required_targets=[list(item) for item in sorted(required)]),
            decision={key: alternatives[i][key] for key in (
                'input_order', 'ordering_key', 'ranking_rules', 'selection_rank', 'selected', 'decision_reason')},
            combined_score=combined_scores[i], target_score=vp.target_epitope_score,
            manufacturing_alternatives=manufacturing, alternatives=alternatives)
        result.append(vp)
    if audit_out is not None:
        audit_out.append(dict(algorithm='non_overlapping_source_windows', limit=limit,
                              alternatives=alternatives, selected=[vp.amino_acids for vp in result]))
    return result


_EVAL_GLOBALS: dict[str, Any] = {'__builtins__': {}}
_ITEM1 = itemgetter(1)


@dataclass(frozen=True, slots=True)
class IndexedParentEpitopes:
    """Pre-indexed parent epitope metadata for zero-allocation window scoring.

    Pre-computes per-epitope affinity sort keys, allele score totals, MS
    increments, and offset lookup tables once per parent sequence so sliding
    window selection evaluates thousands of candidate intervals without
    allocating transient ``CandidateEpitope`` or ``VaccinePeptide`` objects.
    """

    parent_sequence: str
    sequences: tuple[str, ...]
    offsets: tuple[int, ...]
    score_sums: tuple[float, ...]
    ms_increments: tuple[float, ...]
    allele_items: tuple[tuple[tuple[str, float], ...], ...]
    target_by_pos: tuple[tuple[tuple[int, int, float, int], ...], ...]
    self_by_pos: tuple[tuple[tuple[int, int, float, int], ...], ...]
    non_cta_self_by_pos: tuple[tuple[tuple[int, int, float, int], ...], ...]
    all_by_pos: tuple[tuple[tuple[int, int], ...], ...]
    min_target_len: int
    min_self_len: int
    min_non_cta_len: int
    min_any_len: int
    has_ms: bool
    has_self: bool
    has_non_cta_self: bool
    has_dup_target_seq: bool
    has_dup_non_cta_self_seq: bool
    single_allele_targets: bool
    all_targets_valid_metrics: bool
    all_non_cta_valid_metrics: bool
    all_self_prov_complete: bool
    all_self_prov_incomplete: bool
    self_prov_complete_flags: tuple[bool, ...]
    num_target_epitopes_to_keep: int | None

    @classmethod
    def from_epitopes(
        cls,
        parent_sequence: str,
        epitopes,
        *,
        sort_epitopes_by: str = 'ic50',
        num_target_epitopes_to_keep: int | None = None,
    ) -> 'IndexedParentEpitopes':
        """Build an offset-indexed summary of *epitopes* on *parent_sequence*."""
        total_len = len(parent_sequence)
        use_rank = sort_epitopes_by == 'percentile_rank'

        sequences: list[str] = []
        offsets: list[int] = []
        score_sums: list[float] = []
        ms_increments: list[float] = []
        allele_items: list[tuple[tuple[str, float], ...]] = []
        self_prov_flags: list[bool] = []

        target_entries: list[tuple[float, int, int, int, float]] = []
        self_entries: list[tuple[float, int, int, int, float]] = []
        non_cta_entries: list[tuple[int, int, int, float]] = []
        all_buckets: list[list[tuple[int, int]]] = [[] for _ in range(total_len)]

        has_ms = False
        target_seqs: set[str] = set()
        has_dup_target_seq = False
        non_cta_seqs: set[str] = set()
        has_dup_non_cta_self_seq = False
        single_allele_targets = True
        all_targets_valid_metrics = True
        all_non_cta_valid_metrics = True
        all_self_prov_complete = True
        all_self_prov_incomplete = True

        min_target_len = total_len + 1
        min_self_len = total_len + 1
        min_non_cta_len = total_len + 1
        min_any_len = total_len + 1

        for idx, ep in enumerate(epitopes):
            seq = ep.sequence
            start = ep.offset
            ep_len = len(seq)
            end = start + ep_len
            items = tuple(ep.per_allele_scores.items())
            score_sum = sum(ep.per_allele_scores.values())
            ms_inc = ep.ms_increment

            sequences.append(seq)
            offsets.append(start)
            score_sums.append(score_sum)
            ms_increments.append(ms_inc)
            allele_items.append(items)

            prov_ok = (
                ep.self_reference_match is not None
                and bool(ep.self_reference_match.source_provenance_complete)
            )
            self_prov_flags.append(prov_ok)
            if prov_ok:
                all_self_prov_incomplete = False
            else:
                all_self_prov_complete = False

            if ms_inc != 0.0:
                has_ms = True

            if start < 0 or end > total_len or ep_len <= 0:
                continue

            all_buckets[start].append((end, idx))
            if ep_len < min_any_len:
                min_any_len = ep_len

            is_self = bool(ep.occurs_in_self_reference)
            is_target = bool(ep.is_targetable) and not is_self
            is_non_cta_self = bool(ep.occurs_in_non_CTA_reference)

            if is_target or is_self:
                aff_key = epitope_affinity_sort_key(ep, use_rank=use_rank)
                if is_target:
                    target_entries.append((aff_key, idx, start, end, score_sum))
                    if ep_len < min_target_len:
                        min_target_len = ep_len
                    if seq in target_seqs:
                        has_dup_target_seq = True
                    else:
                        target_seqs.add(seq)
                    if len(items) > 1:
                        single_allele_targets = False
                    if all_targets_valid_metrics:
                        if (
                            not math.isfinite(ms_inc)
                            or ms_inc < 0.0
                            or any(not math.isfinite(s) or s < 0.0 for _, s in items)
                        ):
                            all_targets_valid_metrics = False
                if is_self:
                    self_entries.append((aff_key, idx, start, end, score_sum))
                    if ep_len < min_self_len:
                        min_self_len = ep_len

            if is_non_cta_self:
                non_cta_entries.append((idx, start, end, score_sum))
                if ep_len < min_non_cta_len:
                    min_non_cta_len = ep_len
                if seq in non_cta_seqs:
                    has_dup_non_cta_self_seq = True
                else:
                    non_cta_seqs.add(seq)
                if all_non_cta_valid_metrics:
                    if (
                        not math.isfinite(ms_inc)
                        or ms_inc < 0.0
                        or any(not math.isfinite(s) or s < 0.0 for _, s in items)
                    ):
                        all_non_cta_valid_metrics = False

        target_entries.sort()
        target_buckets: list[list[tuple[int, int, float, int]]] = [[] for _ in range(total_len)]
        for rank, (_, ep_idx, start, end, score_sum) in enumerate(target_entries):
            target_buckets[start].append((end, rank, score_sum, ep_idx))

        self_entries.sort()
        self_buckets: list[list[tuple[int, int, float, int]]] = [[] for _ in range(total_len)]
        for rank, (_, ep_idx, start, end, score_sum) in enumerate(self_entries):
            self_buckets[start].append((end, rank, score_sum, ep_idx))

        non_cta_buckets: list[list[tuple[int, int, float, int]]] = [[] for _ in range(total_len)]
        for ep_idx, start, end, score_sum in non_cta_entries:
            non_cta_buckets[start].append((end, ep_idx, score_sum, ep_idx))

        return cls(
            parent_sequence=parent_sequence,
            sequences=tuple(sequences),
            offsets=tuple(offsets),
            score_sums=tuple(score_sums),
            ms_increments=tuple(ms_increments),
            allele_items=tuple(allele_items),
            target_by_pos=tuple(tuple(b) for b in target_buckets),
            self_by_pos=tuple(tuple(b) for b in self_buckets),
            non_cta_self_by_pos=tuple(tuple(b) for b in non_cta_buckets),
            all_by_pos=tuple(tuple(b) for b in all_buckets),
            min_target_len=min_target_len,
            min_self_len=min_self_len,
            min_non_cta_len=min_non_cta_len,
            min_any_len=min_any_len,
            has_ms=has_ms,
            has_self=bool(self_entries),
            has_non_cta_self=bool(non_cta_entries),
            has_dup_target_seq=has_dup_target_seq,
            has_dup_non_cta_self_seq=has_dup_non_cta_self_seq,
            single_allele_targets=single_allele_targets,
            all_targets_valid_metrics=all_targets_valid_metrics,
            all_non_cta_valid_metrics=all_non_cta_valid_metrics,
            all_self_prov_complete=all_self_prov_complete,
            all_self_prov_incomplete=all_self_prov_incomplete,
            self_prov_complete_flags=tuple(self_prov_flags),
            num_target_epitopes_to_keep=num_target_epitopes_to_keep or None,
        )

    def window_target_items(self, start: int, end: int) -> list[tuple[int, float, int]]:
        """Return target epitope ``(rank, score_sum, ep_idx)`` inside ``[start, end)``."""
        limit_pos = end - self.min_target_len + 1
        if limit_pos <= start:
            return []
        by_pos = self.target_by_pos
        items: list[tuple[int, float, int]] = []
        append = items.append
        prev_rank = -1
        need_sort = False
        for pos in range(start, limit_pos):
            bucket = by_pos[pos]
            if bucket:
                for e_end, rank, score_sum, ep_idx in bucket:
                    if e_end <= end:
                        if rank < prev_rank:
                            need_sort = True
                        prev_rank = rank
                        append((rank, score_sum, ep_idx))
        if need_sort:
            items.sort()
        keep = self.num_target_epitopes_to_keep
        if keep is not None and len(items) > keep:
            del items[keep:]
        return items

    def has_any_epitope(self, start: int, end: int) -> bool:
        """Return True when at least one epitope lies completely within ``[start, end)``."""
        limit_pos = end - self.min_any_len + 1
        if limit_pos <= start:
            return False
        by_pos = self.all_by_pos
        for pos in range(start, limit_pos):
            bucket = by_pos[pos]
            if bucket:
                for e_end, _ in bucket:
                    if e_end <= end:
                        return True
        return False

    def window_self_score(self, start: int, end: int) -> int | float:
        """Compute exact ``VaccinePeptide.self_epitope_score`` for ``[start, end)``."""
        if not self.has_self:
            return 0
        limit_pos = end - self.min_self_len + 1
        if limit_pos <= start:
            return 0
        by_pos = self.self_by_pos
        items: list[tuple[int, float, int]] = []
        for pos in range(start, limit_pos):
            bucket = by_pos[pos]
            if bucket:
                for e_end, rank, score_sum, ep_idx in bucket:
                    if e_end <= end:
                        items.append((rank, score_sum, ep_idx))
        if not items:
            return 0
        if len(items) > 1:
            items.sort()
        if not self.has_ms:
            return sum(map(_ITEM1, items))
        seqs = self.sequences
        ms_incs = self.ms_increments
        increments: dict[str, float] = {}
        for _, _, ep_idx in items:
            seq = seqs[ep_idx]
            increments[seq] = max(increments.get(seq, 0.0), ms_incs[ep_idx])
        return sum(map(_ITEM1, items)) + sum(increments.values())

    def window_non_cta_self_score(self, start: int, end: int) -> int | float:
        """Compute exact ``window_metrics['non_cta_self_score']`` for ``[start, end)``."""
        if not self.has_non_cta_self:
            return 0
        limit_pos = end - self.min_non_cta_len + 1
        if limit_pos <= start:
            return 0
        by_pos = self.non_cta_self_by_pos
        items: list[tuple[int, float, int]] = []
        for pos in range(start, limit_pos):
            bucket = by_pos[pos]
            if bucket:
                for e_end, orig_idx, score_sum, ep_idx in bucket:
                    if e_end <= end:
                        items.append((orig_idx, score_sum, ep_idx))
        if not items:
            return 0
        if len(items) > 1:
            items.sort()
        if not self.all_non_cta_valid_metrics:
            ms_incs = self.ms_increments
            allele_items = self.allele_items
            for _, _, ep_idx in items:
                inc = ms_incs[ep_idx]
                if not math.isfinite(inc) or inc < 0.0:
                    raise ValueError('Window utility requires finite, nonnegative MS increments')
                for _, sc in allele_items[ep_idx]:
                    if not math.isfinite(sc) or sc < 0.0:
                        raise ValueError('Window utility requires finite, nonnegative self scores')
        if not self.has_dup_non_cta_self_seq and not self.has_ms:
            allele_items = self.allele_items
            return sum(
                sc
                for _, _, ep_idx in items
                for _, sc in allele_items[ep_idx]
            )
        seqs = self.sequences
        ms_incs = self.ms_increments
        allele_items = self.allele_items
        self_scores: dict[tuple[str, str], float] = {}
        self_ms: dict[str, float] = {}
        for _, _, ep_idx in items:
            seq = seqs[ep_idx]
            self_ms[seq] = max(self_ms.get(seq, 0.0), ms_incs[ep_idx])
            for allele, sc in allele_items[ep_idx]:
                key = (seq, allele)
                self_scores[key] = max(self_scores.get(key, 0.0), sc)
        return sum(self_scores.values()) + sum(self_ms.values())

    def window_self_provenance_complete(self, start: int, end: int) -> bool:
        """Return whether every epitope in ``[start, end)`` has complete self provenance."""
        if self.all_self_prov_complete:
            return True
        limit_pos = end - self.min_any_len + 1
        if limit_pos <= start:
            return True
        if self.all_self_prov_incomplete:
            return not self.has_any_epitope(start, end)
        flags = self.self_prov_complete_flags
        by_pos = self.all_by_pos
        for pos in range(start, limit_pos):
            bucket = by_pos[pos]
            if bucket:
                for e_end, ep_idx in bucket:
                    if e_end <= end and not flags[ep_idx]:
                        return False
        return True

    def window_target_content(
        self,
        start: int,
        end: int,
        *,
        positioned: bool = False,
        parent_start: int = 0,
    ) -> set[tuple[Any, ...]]:
        """Return target ``(sequence, allele[, abs_offset])`` set for ``[start, end)``."""
        items = self.window_target_items(start, end)
        if not items:
            return set()
        seqs = self.sequences
        allele_items = self.allele_items
        if positioned:
            offsets = self.offsets
            return {
                (seqs[ep_idx], allele, parent_start + offsets[ep_idx])
                for _, _, ep_idx in items
                for allele, _ in allele_items[ep_idx]
            }
        return {
            (seqs[ep_idx], allele)
            for _, _, ep_idx in items
            for allele, _ in allele_items[ep_idx]
        }

    def score_target_items(
        self,
        items: list[tuple[int, float, int]],
        *,
        compute_metric_target: bool,
    ) -> tuple[int | float, int | float]:
        """Return ``(target_epitope_score, metric_target_score)`` for *items*."""
        if not items:
            return 0, 0
        if not self.has_ms:
            target_score: int | float = sum(map(_ITEM1, items))
            if not compute_metric_target:
                return target_score, target_score
            if not self.all_targets_valid_metrics:
                ms_incs = self.ms_increments
                allele_items = self.allele_items
                for _, _, ep_idx in items:
                    inc = ms_incs[ep_idx]
                    if not math.isfinite(inc) or inc < 0.0:
                        raise ValueError('Window utility requires finite, nonnegative MS increments')
                    for _, sc in allele_items[ep_idx]:
                        if not math.isfinite(sc) or sc < 0.0:
                            raise ValueError('Window utility requires finite, nonnegative epitope scores')
            if self.single_allele_targets and not self.has_dup_target_seq:
                return target_score, target_score
            if not self.has_dup_target_seq:
                allele_items = self.allele_items
                metric_target: int | float = sum(
                    sc
                    for _, _, ep_idx in items
                    for _, sc in allele_items[ep_idx]
                )
                return target_score, metric_target
        else:
            seqs = self.sequences
            ms_incs = self.ms_increments
            increments: dict[str, float] = {}
            for _, _, ep_idx in items:
                seq = seqs[ep_idx]
                increments[seq] = max(increments.get(seq, 0.0), ms_incs[ep_idx])
            target_score = sum(map(_ITEM1, items)) + sum(increments.values())
            if not compute_metric_target:
                return target_score, target_score
            if not self.all_targets_valid_metrics:
                allele_items = self.allele_items
                for _, _, ep_idx in items:
                    inc = ms_incs[ep_idx]
                    if not math.isfinite(inc) or inc < 0.0:
                        raise ValueError('Window utility requires finite, nonnegative MS increments')
                    for _, sc in allele_items[ep_idx]:
                        if not math.isfinite(sc) or sc < 0.0:
                            raise ValueError('Window utility requires finite, nonnegative epitope scores')
        seqs = self.sequences
        ms_incs = self.ms_increments
        allele_items = self.allele_items
        target_map: dict[tuple[str, str], float] = {}
        target_ms: dict[str, float] = {}
        for _, _, ep_idx in items:
            seq = seqs[ep_idx]
            target_ms[seq] = max(target_ms.get(seq, 0.0), ms_incs[ep_idx])
            for allele, sc in allele_items[ep_idx]:
                key = (seq, allele)
                target_map[key] = max(target_map.get(key, 0.0), sc)
        return target_score, sum(target_map.values()) + sum(target_ms.values())


@dataclass(frozen=True, slots=True)
class WindowRankingContext:
    """Resolved per-parent scoring and tie-break context for interval selection."""

    parent_sequence: str
    fragment: Any
    base_antigen: Any
    combined_score_expr: str
    expr_tree: Any
    expr_code: Any
    needed_names: frozenset[str]
    static_bindings: dict[str, Any]
    missing_binding: bool
    ranking_rules: tuple[str, ...]
    mfg_rule_idx: int | None
    manufacturability_thresholds: dict[str, Any]
    resolved_mfg_rules: tuple[str, ...]
    needs_mfg_scores: bool
    resolved_mfg_profile: Any
    mut_start: int | None
    mut_end: int | None
    n_alt_reads: Any
    n_alt_reads_supporting: Any
    source_summary: dict[str, Any]

    @classmethod
    def build(
        cls,
        *,
        parent_sequence: str,
        fragment: Any,
        base_antigen: Any,
        combined_score_expr: str | None,
        ranking_rules: tuple[str, ...] | list[str] | None,
        manufacturability_thresholds: dict[str, Any] | None,
        manufacturability_rules: Any,
        manufacturability_process_profile: Any,
    ) -> 'WindowRankingContext | None':
        """Resolve static score bindings and ranking rules, or return None if ineligible."""
        resolved_expr = (
            combined_score_expr
            if combined_score_expr is not None
            else (
                DEFAULT_COMBINED_SCORE_EXPR
                if fragment is not None
                else SOURCE_AGNOSTIC_COMBINED_SCORE_EXPR
            )
        )
        tree = parse_combined_score_expr(resolved_expr)
        code = compiled_combined_score_expr(tree)
        needed = combined_score_binding_names(tree)

        if fragment is None:
            unavailable = needed - SOURCE_AGNOSTIC_BINDINGS
            if unavailable:
                raise ValueError(
                    "Antigen-backed VaccinePeptide combined_score_expr uses "
                    "mutation-only or unknown binding(s): %s"
                    % ", ".join(sorted(unavailable))
                )

        # Per-window RNA support or shared-sequence RNA unions require sliced antigens.
        if (needed & RNA_BINDINGS) and getattr(base_antigen, 'rna_support', ()):
            return None
        if needed & SHARED_RNA_BINDINGS:
            return None

        resolved_rules = (
            tuple(ranking_rules)
            if ranking_rules is not None
            else (DEFAULT_RANKING_RULES if fragment is not None else SOURCE_AGNOSTIC_RANKING_RULES)
        )
        if fragment is None:
            mutation_rules = set(resolved_rules) & MUTATION_SPECIFIC_RANKING_RULES
            if mutation_rules:
                raise ValueError(
                    "Antigen-backed VaccinePeptide ranking_rules use "
                    "mutation-only rule(s): %s"
                    % ", ".join(sorted(mutation_rules))
                )
        for rule_name in resolved_rules:
            if rule_name not in RANKING_RULE_REGISTRY:
                raise ValueError(
                    f"Unknown ranking rule '{rule_name}'. "
                    f"Available: {sorted(RANKING_RULE_REGISTRY)}"
                )

        static_bindings: dict[str, Any] = {}
        missing_binding = bool(needed & RNA_BINDINGS)
        if needed & ABUNDANCE_BINDINGS:
            from types import SimpleNamespace

            stub = SimpleNamespace(mutant_protein_fragment=fragment, antigen=base_antigen)
            ab = _abundance_bindings(stub)
            for name in needed & ABUNDANCE_BINDINGS:
                val = ab.get(name)
                static_bindings[name] = val
                if val is None:
                    missing_binding = True

        mut_start = None
        mut_end = None
        n_alt_reads = None
        n_alt_reads_supporting = None
        if fragment is not None:
            mut_start = fragment.mutant_amino_acid_start_offset
            mut_end = fragment.mutant_amino_acid_end_offset
            n_alt_reads = fragment.n_alt_reads
            n_alt_reads_supporting = fragment.n_alt_reads_supporting_protein_sequence
            if 'expression_score' in needed:
                n_rna_alt = getattr(fragment, 'n_rna_alt', fragment.n_alt_reads)
                static_bindings['expression_score'] = float(math.sqrt(n_rna_alt or 0))
            for name in needed & COUNT_BINDINGS:
                static_bindings[name] = combined_score_count(fragment, name)
            if 'proxy_expression_tpm' in needed:
                raw_proxy = getattr(fragment, 'proxy_expression_tpm', None)
                static_bindings['proxy_expression_tpm'] = (
                    float(raw_proxy) if raw_proxy is not None else None
                )
                if raw_proxy is None:
                    missing_binding = True
            if 'effective_expression' in needed:
                n_rna_alt_f = combined_score_count(fragment, 'n_rna_alt')
                raw_proxy = getattr(fragment, 'proxy_expression_tpm', None)
                static_bindings['effective_expression'] = (
                    n_rna_alt_f
                    if n_rna_alt_f > 0.0
                    else (float(raw_proxy) if raw_proxy is not None else 0.0)
                )

        resolved_mfg_rules = resolve_manufacturability_rules(manufacturability_rules)
        needs_mfg_scores = any(
            name not in ASSESSMENT_MANUFACTURABILITY_RULES for name in resolved_mfg_rules
        )
        resolved_mfg_profile = (
            normalize_process_profile_spec(manufacturability_process_profile)
            if manufacturability_process_profile is not None
            else None
        )
        mfg_rule_idx = (
            resolved_rules.index(MANUFACTURABILITY_SENTINEL)
            if MANUFACTURABILITY_SENTINEL in resolved_rules
            else None
        )
        source_summary = _antigen_source_summary(base_antigen, {})
        return cls(
            parent_sequence=parent_sequence,
            fragment=fragment,
            base_antigen=base_antigen,
            combined_score_expr=resolved_expr,
            expr_tree=tree,
            expr_code=code,
            needed_names=needed,
            static_bindings=static_bindings,
            missing_binding=missing_binding,
            ranking_rules=resolved_rules,
            mfg_rule_idx=mfg_rule_idx,
            manufacturability_thresholds=dict(manufacturability_thresholds or {}),
            resolved_mfg_rules=resolved_mfg_rules,
            needs_mfg_scores=needs_mfg_scores,
            resolved_mfg_profile=resolved_mfg_profile,
            mut_start=mut_start,
            mut_end=mut_end,
            n_alt_reads=n_alt_reads,
            n_alt_reads_supporting=n_alt_reads_supporting,
            source_summary=source_summary,
        )

    def eval_rule(
        self,
        rule_name: str,
        *,
        start: int,
        end: int,
        target_score: int | float,
        get_self_score: Callable[[], int | float],
    ) -> Any:
        """Evaluate one non-manufacturability ranking rule for window ``[start, end)``."""
        if rule_name == 'target_epitope_score':
            return -round(target_score, 6)
        if rule_name == 'n_alt_reads':
            return -self.n_alt_reads
        if rule_name == 'n_alt_reads_supporting':
            return -self.n_alt_reads_supporting
        if rule_name == 'self_epitope_score':
            return round(get_self_score(), 6)
        win_len = end - start
        assert self.mut_start is not None and self.mut_end is not None
        win_mut_start = min(win_len, max(0, self.mut_start - start))
        win_mut_end = min(win_len, max(0, self.mut_end - start))
        if rule_name == 'n_mutant_amino_acids':
            return -(win_mut_end - win_mut_start)
        if rule_name == 'mutation_distance_from_edge':
            return -min(win_mut_start, win_len - win_mut_end)
        raise ValueError(
            f"Unknown ranking rule '{rule_name}'. "
            f"Available: {sorted(RANKING_RULE_REGISTRY)}"
        )

    def ranking_prefix_tuple(
        self,
        *,
        start: int,
        end: int,
        target_score: int | float,
        get_self_score: Callable[[], int | float],
    ) -> tuple[Any, ...]:
        """Evaluate cheap ranking rules preceding ``manufacturability``."""
        assert self.mfg_rule_idx is not None
        return tuple(
            self.eval_rule(
                rule_name,
                start=start,
                end=end,
                target_score=target_score,
                get_self_score=get_self_score,
            )
            for rule_name in self.ranking_rules[:self.mfg_rule_idx]
        )

    def ranking_tuple(
        self,
        *,
        start: int,
        end: int,
        target_score: int | float,
        get_self_score: Callable[[], int | float],
    ) -> tuple[Any, ...]:
        """Compute the exact ``VaccinePeptide.lexicographic_sort_key()`` for ``[start, end)``."""
        values: list[Any] = []
        seq = self.parent_sequence[start:end]
        for rule_name in self.ranking_rules:
            if rule_name == MANUFACTURABILITY_SENTINEL:
                scores = (
                    ManufacturabilityScores.from_amino_acids(seq)
                    if self.needs_mfg_scores
                    else None
                )
                values.extend(
                    compute_manufacturability_tuple(
                        scores,
                        self.manufacturability_thresholds,
                        rules=self.resolved_mfg_rules,
                        sequence=seq,
                        process_profile=self.resolved_mfg_profile,
                    )
                )
            else:
                values.append(
                    self.eval_rule(
                        rule_name,
                        start=start,
                        end=end,
                        target_score=target_score,
                        get_self_score=get_self_score,
                    )
                )
        return tuple(values)


def evaluate_window_intervals(
    coords: list[tuple[int, int]],
    indexed: IndexedParentEpitopes,
    context: WindowRankingContext,
    *,
    resolved_policy: WindowSelection | None,
    materialize_window: Callable[[int, int], Any],
    require_any_epitope: bool = False,
    require_target_epitopes: bool = False,
    record_non_cta_self: bool = False,
) -> tuple[
    list[tuple[int, int]],
    list[float],
    list[int | float],
    list[int | float],
    list[int | float],
    list[float],
    int,
]:
    """Score candidate intervals without allocating ``VaccinePeptide`` objects.

    Returns ``(kept_coords, combined_scores, target_scores, metric_targets,
    non_cta_self_scores, utilities, n_without_epitopes)`` with exact IEEE-754
    parity against materialized ``VaccinePeptide`` scoring.
    """
    needed = context.needed_names
    need_self_in_expr = 'self_epitope_score' in needed
    need_window_score = 'window_epitope_score' in needed
    need_window_factor = 'window_selection_factor' in needed
    need_mut_aa = 'n_mutant_amino_acids' in needed

    has_policy = resolved_policy is not None
    self_weight = resolved_policy.self_weight if resolved_policy is not None else 0.0
    need_non_cta_self = has_policy and (
        record_non_cta_self
        or self_weight > 0.0
        or (indexed.has_non_cta_self and not indexed.all_non_cta_valid_metrics)
    )

    expr = context.combined_score_expr
    fast_default_mut = (
        expr == DEFAULT_COMBINED_SCORE_EXPR
        and not context.missing_binding
        and 'expression_score' in context.static_bindings
    )
    fast_target_only = expr == SOURCE_AGNOSTIC_COMBINED_SCORE_EXPR and not context.missing_binding
    fast_window_score = expr == 'window_epitope_score' and not context.missing_binding
    expr_factor = context.static_bindings.get('expression_score', 0.0) if fast_default_mut else 0.0

    eval_ns = (
        None
        if (fast_default_mut or fast_target_only or fast_window_score)
        else (COMBINED_SCORE_FUNCTIONS | context.static_bindings)
    )
    expr_code = context.expr_code
    mut_start = context.mut_start
    mut_end = context.mut_end

    kept_coords: list[tuple[int, int]] = []
    combined_scores: list[float] = []
    target_scores: list[int | float] = []
    metric_targets: list[int | float] = []
    non_cta_self_scores: list[int | float] = []
    utilities: list[float] = []
    n_without_epitopes = 0

    for start, end in coords:
        t_items = indexed.window_target_items(start, end)
        if require_target_epitopes and not t_items:
            if require_any_epitope and not indexed.has_any_epitope(start, end):
                n_without_epitopes += 1
            continue
        if require_any_epitope and not t_items and not indexed.has_any_epitope(start, end):
            n_without_epitopes += 1
            continue

        target_score, metric_target = indexed.score_target_items(
            t_items,
            compute_metric_target=has_policy,
        )
        if need_non_cta_self:
            burden: int | float = indexed.window_non_cta_self_score(start, end)
        else:
            burden = 0
        utility = (metric_target / (1.0 + self_weight * burden)) if has_policy else target_score

        if context.missing_binding:
            vp = materialize_window(start, end)
            if has_policy:
                vp.window_selection_audit['utility'] = utility
            combined = evaluate_combined_score(context.expr_tree, vp)
        elif fast_default_mut:
            combined = float(expr_factor * target_score)
        elif fast_target_only:
            combined = float(target_score)
        elif fast_window_score:
            combined = float(utility)
        else:
            assert eval_ns is not None
            if 'target_epitope_score' in needed:
                eval_ns['target_epitope_score'] = float(target_score)
            if need_self_in_expr:
                eval_ns['self_epitope_score'] = float(indexed.window_self_score(start, end))
            if need_window_score:
                eval_ns['window_epitope_score'] = float(utility)
            if need_window_factor:
                eval_ns['window_selection_factor'] = float(
                    utility / target_score if target_score > 0.0 else 0.0
                )
            if need_mut_aa:
                assert mut_start is not None and mut_end is not None
                win_len = end - start
                win_ms = min(win_len, max(0, mut_start - start))
                win_me = min(win_len, max(0, mut_end - start))
                eval_ns['n_mutant_amino_acids'] = float(win_me - win_ms)
            try:
                combined = float(eval(expr_code, _EVAL_GLOBALS, eval_ns))
            except Exception:
                vp = materialize_window(start, end)
                if has_policy:
                    vp.window_selection_audit['utility'] = utility
                combined = evaluate_combined_score(context.expr_tree, vp)

        kept_coords.append((start, end))
        combined_scores.append(combined)
        target_scores.append(target_score)
        metric_targets.append(metric_target)
        non_cta_self_scores.append(burden)
        utilities.append(utility)

    return (
        kept_coords,
        combined_scores,
        target_scores,
        metric_targets,
        non_cta_self_scores,
        utilities,
        n_without_epitopes,
    )


def select_source_window_intervals(
    coords: list[tuple[int, int]],
    indexed: IndexedParentEpitopes,
    context: WindowRankingContext,
    *,
    materialize_window: Callable[[int, int], Any],
    limit: int = 3,
    score_fraction: float = 0.99,
    policy=None,
    preferred_length: int = 25,
    audit_out=None,
    required_content=None,
    parent_sequence_for_audit: str | None = None,
    parent_start: int = 0,
    require_any_epitope: bool = False,
    require_target_epitopes: bool = False,
):
    """Run ``select_source_windows`` over scored intervals, materializing only winners."""
    if type(limit) is not int or limit < 1:
        raise ValueError('Source window limit must be a positive integer')
    if not coords:
        return []
    resolved_policy = WindowSelection.resolve(policy) if policy is not None else None
    (
        kept_coords,
        combined_scores,
        target_scores,
        metric_targets,
        _non_cta_self_scores,
        utilities,
        _n_without,
    ) = evaluate_window_intervals(
        coords,
        indexed,
        context,
        resolved_policy=resolved_policy,
        materialize_window=materialize_window,
        require_any_epitope=require_any_epitope,
        require_target_epitopes=require_target_epitopes,
        record_non_cta_self=False,
    )
    if not kept_coords:
        return []

    audit_seq = (
        parent_sequence_for_audit
        if parent_sequence_for_audit is not None
        else context.parent_sequence
    )
    n_candidates = len(kept_coords)

    positioned_cache: dict[int, set[tuple[Any, ...]]] = {}

    def positioned_content(idx: int) -> set[tuple[Any, ...]]:
        cached = positioned_cache.get(idx)
        if cached is None:
            s, e = kept_coords[idx]
            cached = indexed.window_target_content(
                s, e, positioned=True, parent_start=parent_start
            )
            positioned_cache[idx] = cached
        return cached

    unpositioned_cache: dict[int, set[tuple[Any, ...]]] = {}

    def unpositioned_content(idx: int) -> set[tuple[Any, ...]]:
        cached = unpositioned_cache.get(idx)
        if cached is None:
            s, e = kept_coords[idx]
            cached = indexed.window_target_content(s, e, positioned=False)
            unpositioned_cache[idx] = cached
        return cached

    if required_content:
        available = [i for i in range(n_candidates) if required_content <= positioned_content(i)]
        excluded = set(range(n_candidates)).difference(available)
        decisions: dict[int, str] = dict.fromkeys(excluded, 'target_preservation')
    else:
        available = list(range(n_candidates))
        decisions = {}

    self_score_cache: dict[int, int | float] = {}

    def get_self_score(idx: int) -> int | float:
        cached = self_score_cache.get(idx)
        if cached is None:
            s, e = kept_coords[idx]
            cached = indexed.window_self_score(s, e)
            self_score_cache[idx] = cached
        return cached

    ordering_keys: dict[int, list[Any]] = {}
    selected: list[int] = []
    used_content: set[tuple[Any, ...]] = set()
    check_dup_content = indexed.has_dup_target_seq
    mfg_idx = context.mfg_rule_idx
    custom_sort_key = VaccinePeptide.lexicographic_sort_key is not _DEFAULT_LEXICOGRAPHIC_SORT_KEY
    materialized_contenders: dict[int, Any] = {}

    def contender_key(idx: int) -> tuple[Any, ...]:
        s, e = kept_coords[idx]
        if custom_sort_key:
            vp = materialized_contenders.get(idx)
            if vp is None:
                vp = materialize_window(s, e)
                materialized_contenders[idx] = vp
            return vp.lexicographic_sort_key()
        return context.ranking_tuple(
            start=s,
            end=e,
            target_score=target_scores[idx],
            get_self_score=lambda i_idx=idx: get_self_score(i_idx),
        )

    while available and len(selected) < limit:
        near_best = select_near_best(
            available,
            combined_scores.__getitem__,
            score_fraction,
        )
        contenders = near_best
        if resolved_policy is not None:
            best_target = max(metric_targets[i] for i in near_best)
            if best_target <= 0.0:
                decisions.update(dict.fromkeys(near_best, 'window_policy'))
                rejected = set(near_best)
                available = [i for i in available if i not in rejected]
                continue
            cutoff = best_target * resolved_policy.min_target_fraction
            priorities: dict[int, tuple[float, int]] = {}
            for i in near_best:
                if metric_targets[i] >= cutoff:
                    s, e = kept_coords[i]
                    priorities[i] = (-utilities[i], abs((e - s) - preferred_length))
            if not priorities:
                decisions.update(dict.fromkeys(near_best, 'window_policy'))
                rejected = set(near_best)
                available = [i for i in available if i not in rejected]
                continue
            best_priority = min(priorities.values())
            contenders = [i for i, prio in priorities.items() if prio == best_priority]

        if not custom_sort_key and len(contenders) > 1 and mfg_idx is not None and mfg_idx > 0:
            prefix_by_idx = {
                i: context.ranking_prefix_tuple(
                    start=kept_coords[i][0],
                    end=kept_coords[i][1],
                    target_score=target_scores[i],
                    get_self_score=lambda idx=i: get_self_score(idx),
                )
                for i in contenders
            }
            best_prefix = min(prefix_by_idx.values())
            contenders = [i for i in contenders if prefix_by_idx[i] == best_prefix]

        for i in contenders:
            if i not in ordering_keys:
                ordering_keys[i] = [list(contender_key(i)), i]
        chosen = min(contenders, key=ordering_keys.__getitem__)
        selected.append(chosen)
        if check_dup_content:
            used_content.update(unpositioned_content(chosen))
        decisions[chosen] = 'selected_source_window'
        chosen_start, chosen_end = kept_coords[chosen]
        remaining: list[int] = []
        for i in available:
            if i == chosen:
                continue
            s_i, e_i = kept_coords[i]
            if s_i < chosen_end and chosen_start < e_i:
                decisions[i] = 'overlaps_selected_window'
            elif check_dup_content:
                content_i = unpositioned_content(i)
                if content_i and content_i <= used_content:
                    decisions[i] = 'no_additional_target_content'
                else:
                    remaining.append(i)
            else:
                remaining.append(i)
        available = remaining

    for i in available:
        decisions[i] = 'source_window_limit'

    selected_ranks = {idx: rank for rank, idx in enumerate(selected, 1)}
    parent_seq = context.parent_sequence
    ranking_rules_list = list(context.ranking_rules)
    source_summary = context.source_summary
    has_policy = resolved_policy is not None

    parents = [
        {'sequence': audit_seq, 'start': parent_start + s, 'end': parent_start + e}
        for s, e in kept_coords
    ]
    alternatives = [
        {
            'sequence': parent_seq[s:e],
            'parent_window': parents[i],
            'input_order': i,
            'eligible': decisions[i] not in ('window_policy', 'target_preservation'),
            'selected': i in selected_ranks,
            'selection_rank': selected_ranks.get(i),
            'decision_reason': decisions[i],
            'combined_score': combined_scores[i],
            'target_score': target_scores[i],
            'utility': utilities[i] if has_policy else None,
            'source': source_summary,
            'ranking_rules': ranking_rules_list,
            'ordering_key': ordering_keys.get(i),
        }
        for i, (s, e) in enumerate(kept_coords)
    ]

    resolved_policy_dict = asdict(resolved_policy) if resolved_policy is not None else {}
    policy_payload = {**resolved_policy_dict, 'score_fraction_of_best': score_fraction}
    result = []
    for rank, i in enumerate(selected, 1):
        s, e = kept_coords[i]
        vp = materialized_contenders.get(i) or materialize_window(s, e)
        audit_dict: dict[str, Any] = dict(vp.window_selection_audit)
        if resolved_policy is not None:
            full_metrics = window_metrics(vp, resolved_policy)
            audit_dict = dict(
                full_metrics, source=source_summary, parent_window=parents[i]
            )
        required = positioned_content(i)
        if required:
            min_req_start = min(abs_pos for _, _, abs_pos in required)
            max_req_end = max(abs_pos + len(seq) for seq, _, abs_pos in required)
            other_selected = [parents[k] for k in selected if k != i]
            manufacturing = [
                {'sequence': parent_seq[kept_coords[j][0]:kept_coords[j][1]], 'parent_window': parents[j]}
                for j, parent_j in enumerate(parents)
                if j != i
                and parent_j['start'] <= min_req_start
                and parent_j['end'] >= max_req_end
                and required <= positioned_content(j)
                and not any(overlapping_windows(parent_j, other) for other in other_selected)
            ]
        else:
            manufacturing = []
        audit_dict.update(
            algorithm='non_overlapping_source_windows',
            policy=dict(policy_payload),
            limit=limit,
            preferred_length=preferred_length,
            parent_window=parents[i],
            source_window={
                'index': rank,
                'start': parents[i]['start'],
                'end': parents[i]['end'],
                'required_targets': [list(item) for item in sorted(required)],
            },
            decision={
                key: alternatives[i][key]
                for key in (
                    'input_order',
                    'ordering_key',
                    'ranking_rules',
                    'selection_rank',
                    'selected',
                    'decision_reason',
                )
            },
            combined_score=combined_scores[i],
            target_score=target_scores[i],
            manufacturing_alternatives=manufacturing,
            alternatives=alternatives,
        )
        vp.window_selection_audit = audit_dict
        result.append(vp)

    if audit_out is not None:
        audit_out.append({
            'algorithm': 'non_overlapping_source_windows',
            'limit': limit,
            'alternatives': alternatives,
            'selected': [vp.amino_acids for vp in result],
        })
    return result


def select_policy_window_intervals(
    coords: list[tuple[int, int]],
    indexed: IndexedParentEpitopes,
    context: WindowRankingContext,
    *,
    policy,
    preferred_length: int,
    limit: int,
    materialize_window: Callable[[int, int], Any],
    audit_out=None,
    parent_sequence_for_audit: str | None = None,
    parent_start: int = 0,
    require_any_epitope: bool = False,
):
    """Run ``select_windows`` over scored intervals, materializing only winners."""
    resolved_policy = WindowSelection.resolve(policy)
    if not coords:
        return []
    (
        kept_coords,
        _combined_scores,
        target_scores,
        metric_targets,
        non_cta_self_scores,
        utilities,
        _n_without,
    ) = evaluate_window_intervals(
        coords,
        indexed,
        context,
        resolved_policy=resolved_policy,
        materialize_window=materialize_window,
        require_any_epitope=require_any_epitope,
        require_target_epitopes=False,
        record_non_cta_self=True,
    )
    if not kept_coords:
        return []

    best_target = max(metric_targets)
    cutoff = best_target * resolved_policy.min_target_fraction
    policy_dict = asdict(resolved_policy)
    audit_seq = (
        parent_sequence_for_audit
        if parent_sequence_for_audit is not None
        else context.parent_sequence
    )
    parent_seq = context.parent_sequence
    ranking_rules_list = list(context.ranking_rules)
    source_summary = context.source_summary

    self_score_cache: dict[int, int | float] = {}

    def get_self_score(idx: int) -> int | float:
        cached = self_score_cache.get(idx)
        if cached is None:
            s, e = kept_coords[idx]
            cached = indexed.window_self_score(s, e)
            self_score_cache[idx] = cached
        return cached

    custom_sort_key = VaccinePeptide.lexicographic_sort_key is not _DEFAULT_LEXICOGRAPHIC_SORT_KEY
    alternatives: list[dict[str, Any]] = []
    retained: list[int] = []
    for i, (s, e) in enumerate(kept_coords):
        eligible = best_target > 0.0 and metric_targets[i] >= cutoff
        if eligible:
            priority = (-utilities[i], abs((e - s) - preferred_length))
            rank_key = (
                materialize_window(s, e).lexicographic_sort_key()
                if custom_sort_key
                else context.ranking_tuple(
                    start=s,
                    end=e,
                    target_score=target_scores[i],
                    get_self_score=lambda idx=i: get_self_score(idx),
                )
            )
            ordering_key: list[Any] | None = [
                *priority,
                list(rank_key),
                i,
            ]
            retained.append(i)
        else:
            ordering_key = None
        parent_window = {
            'sequence': audit_seq,
            'start': parent_start + s,
            'end': parent_start + e,
        }
        alternatives.append({
            'sequence': parent_seq[s:e],
            'eligible': eligible,
            'input_order': i,
            'ordering_key': ordering_key,
            'ranking_rules': ranking_rules_list,
            'ineligibility_reason': None if eligible else 'target_retention',
            'target_score': metric_targets[i],
            'non_cta_self_score': non_cta_self_scores[i],
            'at_risk_target_score': 0.0,
            'utility': utilities[i],
            'cuts': [],
            'self_provenance_complete': indexed.window_self_provenance_complete(s, e),
            'unassessed_models': [],
            'source': source_summary,
            'parent_window': parent_window,
        })

    retained.sort(key=lambda idx: alternatives[idx]['ordering_key'])
    ranks = {idx: rank for rank, idx in enumerate(retained, 1)}
    chosen = set(retained[:limit])
    for i, alt in enumerate(alternatives):
        alt.update(
            selection_rank=ranks.get(i),
            selected=i in chosen,
            decision_reason=(
                alt['ineligibility_reason']
                or ('within_window_limit' if i in chosen else 'window_limit')
            ),
        )

    selected = []
    for i in retained[:limit]:
        s, e = kept_coords[i]
        vp = materialize_window(s, e)
        full_metrics = window_metrics(vp, resolved_policy)
        alt = alternatives[i]
        vp.window_selection_audit = {
            'policy': policy_dict,
            **full_metrics,
            'source': source_summary,
            'decision': {
                key: alt[key]
                for key in (
                    'input_order',
                    'ordering_key',
                    'ranking_rules',
                    'selection_rank',
                    'selected',
                    'decision_reason',
                )
            },
            'preferred_length': preferred_length,
            'limit': limit,
            'parent_window': alt['parent_window'],
            'alternatives': alternatives,
        }
        selected.append(vp)

    if audit_out is not None:
        audit_out.append({
            'policy': policy_dict,
            'alternatives': alternatives,
            'preferred_length': preferred_length,
            'limit': limit,
            'selected': [vp.amino_acids for vp in selected],
        })
    return selected


def select_score_fraction_window_intervals(
    coords: list[tuple[int, int]],
    indexed: IndexedParentEpitopes,
    context: WindowRankingContext,
    *,
    score_fraction: float,
    limit: int,
    materialize_window: Callable[[int, int], Any],
    require_any_epitope: bool = True,
) -> tuple[list[Any], int, int, int]:
    """Run legacy score-fraction + lexicographic selection over scored intervals.

    Returns ``(selected_peptides, n_filtered, n_total_candidates, n_without_epitopes)``.
    """
    if not coords:
        return [], 0, 0, 0
    (
        kept_coords,
        combined_scores,
        target_scores,
        _metric_targets,
        _non_cta_self_scores,
        _utilities,
        n_without,
    ) = evaluate_window_intervals(
        coords,
        indexed,
        context,
        resolved_policy=None,
        materialize_window=materialize_window,
        require_any_epitope=require_any_epitope,
        require_target_epitopes=False,
        record_non_cta_self=False,
    )
    n_total = len(kept_coords)
    if n_total == 0:
        return [], 0, 0, n_without

    finite_scores = [sc for sc in combined_scores if not math.isnan(sc)]
    max_score = max(finite_scores) if finite_scores else 0.0
    filtered = select_near_best(
        list(range(n_total)),
        combined_scores.__getitem__,
        score_fraction,
    )
    n_filtered = len(filtered)
    if n_filtered == 0:
        return [], 0, n_total, n_without

    self_score_cache: dict[int, int | float] = {}

    def get_self_score(idx: int) -> int | float:
        cached = self_score_cache.get(idx)
        if cached is None:
            s, e = kept_coords[idx]
            cached = indexed.window_self_score(s, e)
            self_score_cache[idx] = cached
        return cached

    custom_sort_key = VaccinePeptide.lexicographic_sort_key is not _DEFAULT_LEXICOGRAPHIC_SORT_KEY
    sort_keys = {
        i: (
            materialize_window(kept_coords[i][0], kept_coords[i][1]).lexicographic_sort_key()
            if custom_sort_key
            else context.ranking_tuple(
                start=kept_coords[i][0],
                end=kept_coords[i][1],
                target_score=target_scores[i],
                get_self_score=lambda idx=i: get_self_score(idx),
            )
        )
        for i in filtered
    }
    filtered.sort(key=sort_keys.__getitem__)
    selected_indices = filtered[:limit]

    ranks = {idx: rank for rank, idx in enumerate(filtered, 1)}
    chosen = set(selected_indices)
    parent_seq = context.parent_sequence
    ranking_rules_list = list(context.ranking_rules)
    alternatives = []
    for i, (s, e) in enumerate(kept_coords):
        eligible = i in ranks
        alternatives.append({
            'sequence': parent_seq[s:e],
            'input_order': i,
            'eligible': eligible,
            'selected': i in chosen,
            'selection_rank': ranks.get(i),
            'decision_reason': (
                'score_fraction'
                if not eligible
                else ('within_window_limit' if i in chosen else 'window_limit')
            ),
            'ordering_key': [list(sort_keys[i]), i] if eligible else None,
            'ranking_rules': ranking_rules_list,
            'combined_score': combined_scores[i],
            'target_score': target_scores[i],
            'parent_window': {'sequence': parent_seq, 'start': s, 'end': e},
        })

    fraction_applied = not math.isclose(max_score, 0.0, rel_tol=1e-5, abs_tol=1e-8)
    selected_peptides = []
    for i in selected_indices:
        s, e = kept_coords[i]
        vp = materialize_window(s, e)
        decision = alternatives[i]
        vp.window_selection_audit = {
            'algorithm': 'score_fraction_then_ranking',
            'policy': {
                'score_fraction_of_best': score_fraction,
                'fraction_applied': fraction_applied,
            },
            'limit': limit,
            'decision': {
                key: decision[key]
                for key in (
                    'input_order',
                    'ordering_key',
                    'ranking_rules',
                    'selection_rank',
                    'selected',
                    'decision_reason',
                )
            },
            'parent_window': decision['parent_window'],
            'alternatives': alternatives,
            'target_score': vp.target_epitope_score,
            'combined_score': vp.combined_score,
            'target_details': [
                {
                    'sequence': ep.sequence,
                    'offset': ep.offset,
                    'allele_scores': dict(ep.per_allele_scores),
                }
                for ep in vp.target_epitopes
            ],
        }
        selected_peptides.append(vp)
    return selected_peptides, n_filtered, n_total, n_without


def optimize_peptide_windows(ranked, options, audit_out=None, *, source_limit=None,
                             score_fraction=.99, required_content=None):
    """Refine available windows independently for the peptide modality.

    SLPs only: concatenated constructs and minimal epitope products require a
    different enumeration context. No new predictions are run during selection.
    """
    from .ranking import rank_constructs
    from .shared_sequence_rna import (
        SHARED_SEQUENCE_RNA_POLICY_SOURCE,
        SHARED_SEQUENCE_RNA_POLICY_UNION,
        attach_shared_sequence_rna_to_groups,
    )
    policy = WindowSelection.resolve(options.window_selection or {})
    shared_policy = getattr(options, 'shared_sequence_rna_policy', None)
    if shared_policy is None:
        shared_policy = (
            SHARED_SEQUENCE_RNA_POLICY_UNION
            if any(p.shared_sequence_rna_support for _, ps in ranked for p in ps)
            else SHARED_SEQUENCE_RNA_POLICY_SOURCE
        )

    tasks = []
    for source_idx, (source, peptides) in enumerate(ranked):
        # A manufacturing refinement operates within each biological region;
        # it cannot replace three independent windows with three nearby shifts.
        if source_limit is None and any(p.window_selection_audit.get('source_window') for p in peptides):
            for peptide in peptides:
                sw = peptide.window_selection_audit['source_window']
                required = set(tuple(x) for x in sw['required_targets'])
                stripped = replace(
                    peptide,
                    window_selection_audit={
                        k: v for k, v in peptide.window_selection_audit.items()
                        if k != 'source_window'
                    },
                )
                tasks.append((source_idx, source, [stripped], 1, required, sw))
        else:
            tasks.append((source_idx, source, peptides, source_limit, required_content, None))

    chosen_by_idx = {}
    if shared_policy == SHARED_SEQUENCE_RNA_POLICY_SOURCE and not policy.serum_weight:
        from .mutant_protein_fragment import MutantProteinFragment

        for source_idx, source, base_peptides, sub_limit, sub_required, saved_sw in tasks:
            if len(base_peptides) == 1:
                peptide = base_peptides[0]
                fragment = peptide.mutant_protein_fragment
                original_parent: dict[str, Any] = peptide.window_selection_audit.get('parent_window') or dict(
                    sequence=peptide.amino_acids, start=0, end=len(peptide.amino_acids))
                raw_parent_seq = original_parent['sequence']
                raw_parent_start = original_parent['start']
                parent_seq: str | None = raw_parent_seq if isinstance(raw_parent_seq, str) else None
                parent_start: int | None = raw_parent_start if isinstance(raw_parent_start, int) else None
                target_combined_expr = (
                    peptide.combined_score_expr
                    if options.window_selection is None
                    or any(
                        name in peptide.combined_score_expr
                        for name in ('window_epitope_score', 'window_selection_factor')
                    )
                    else '(' + peptide.combined_score_expr + ') * window_selection_factor'
                )
                can_use_intervals = (
                    (fragment is None or type(fragment) is MutantProteinFragment)
                    and parent_seq is not None
                    and parent_start is not None
                    and parent_seq[parent_start:parent_start + len(peptide.amino_acids)] == peptide.amino_acids
                    and all(
                        ep.source_sequence == peptide.amino_acids
                        and (
                            ep.self_reference_match is None
                            or ep.self_reference_match.antigen_kind == peptide.antigen.kind
                        )
                        for ep in peptide.epitopes
                    )
                )
                context = (
                    WindowRankingContext.build(
                        parent_sequence=peptide.amino_acids,
                        fragment=fragment,
                        base_antigen=peptide.antigen,
                        combined_score_expr=target_combined_expr,
                        ranking_rules=peptide.ranking_rules,
                        manufacturability_thresholds=peptide.manufacturability_thresholds,
                        manufacturability_rules=peptide.manufacturability_rules,
                        manufacturability_process_profile=peptide.manufacturability_process_profile,
                    )
                    if can_use_intervals
                    else None
                )
                if context is not None:
                    assert parent_seq is not None and parent_start is not None
                    maximum = min(len(peptide.amino_acids), options.max_antigen_length_aa)
                    lengths = (range(options.min_antigen_length_aa, maximum + 1)
                               if policy.enumerate_lengths else [maximum])
                    if sub_limit is not None and sub_required is None and maximum < options.min_antigen_length_aa:
                        lengths = [maximum]
                    require_targets = bool(sub_limit is not None and getattr(options, 'require_target_epitopes', True))
                    required_spans = (
                        [
                            (e.offset, e.offset + len(e.sequence))
                            for e in peptide.epitopes
                            if e.is_targetable and not e.occurs_in_self_reference
                        ]
                        if require_targets
                        else None
                    )
                    coords = candidate_window_coordinates(
                        fragment if fragment is not None else peptide.antigen,
                        lengths=lengths,
                        required_spans=required_spans,
                        targetable_mask=peptide.antigen.targetable_mask,
                    )
                    indexed = IndexedParentEpitopes.from_epitopes(
                        peptide.amino_acids,
                        peptide.epitopes,
                        sort_epitopes_by=peptide.sort_epitopes_by,
                        num_target_epitopes_to_keep=peptide.num_target_epitopes_to_keep,
                    )
                    offset_index_box: list[Any] = []

                    def _materialize(start: int, end: int, *, _pep=peptide, _frag=fragment,
                                     _pseq=parent_seq, _pstart=parent_start,
                                     _expr=target_combined_expr, _box=offset_index_box):
                        if not _box:
                            _box.append(index_epitopes_by_offset(_pep.epitopes))
                        return replace(
                            _pep,
                            mutant_protein_fragment=_frag.sliced(start, end) if _frag is not None else None,
                            antigen=_pep.antigen.sliced(start, end),
                            epitopes=slice_indexed_epitopes(
                                _box[0], start, end, isolate_mutable=True
                            ),
                            shared_sequence_rna_support=(),
                            combined_score_expr=_expr,
                            window_selection_audit={'parent_window': dict(
                                sequence=_pseq, start=_pstart + start, end=_pstart + end)},
                        )

                    if sub_limit is not None:
                        chosen = select_source_window_intervals(
                            coords,
                            indexed,
                            context,
                            materialize_window=_materialize,
                            limit=sub_limit,
                            score_fraction=score_fraction,
                            policy=options.window_selection,
                            preferred_length=options.max_antigen_length_aa,
                            audit_out=audit_out,
                            required_content=sub_required,
                            parent_sequence_for_audit=parent_seq,
                            parent_start=parent_start,
                            require_any_epitope=False,
                            require_target_epitopes=require_targets,
                        )
                    else:
                        chosen = select_policy_window_intervals(
                            coords,
                            indexed,
                            context,
                            policy=policy,
                            preferred_length=options.max_antigen_length_aa,
                            limit=options.candidates_per_slot,
                            materialize_window=_materialize,
                            audit_out=audit_out,
                            parent_sequence_for_audit=parent_seq,
                            parent_start=parent_start,
                            require_any_epitope=False,
                        )
                    if saved_sw is not None:
                        refined_item = next(
                            (p for p in chosen if sub_required <= target_content(p, positioned=True)),
                            None,
                        )
                        chosen = []
                        if refined_item is not None:
                            refined_item.window_selection_audit['source_window'] = saved_sw
                            chosen = [refined_item]
                    if chosen:
                        chosen_by_idx.setdefault(source_idx, (source, []))[1].extend(chosen)
                    continue

            # Fallback for multi-peptide tasks, per-window RNA support, or custom fragments.
            candidates = []
            for peptide in base_peptides:
                maximum = min(len(peptide.amino_acids), options.max_antigen_length_aa)
                lengths = (range(options.min_antigen_length_aa, maximum + 1)
                           if policy.enumerate_lengths else [maximum])
                if sub_limit is not None and sub_required is None and maximum < options.min_antigen_length_aa:
                    lengths = [maximum]
                indexed_epitopes = index_epitopes_by_offset(peptide.epitopes)
                original_parent = peptide.window_selection_audit.get('parent_window') or dict(
                    sequence=peptide.amino_acids, start=0, end=len(peptide.amino_acids))
                parent_seq = original_parent['sequence']
                parent_start = original_parent['start']
                target_combined_expr = (
                    peptide.combined_score_expr
                    if options.window_selection is None
                    or any(
                        name in peptide.combined_score_expr
                        for name in ('window_epitope_score', 'window_selection_factor')
                    )
                    else '(' + peptide.combined_score_expr + ') * window_selection_factor'
                )
                fragment = peptide.mutant_protein_fragment
                required_spans = None
                if sub_limit is not None and getattr(options, 'require_target_epitopes', True):
                    required_spans = [
                        (e.offset, e.offset + len(e.sequence)) for e in peptide.epitopes
                        if e.is_targetable and not e.occurs_in_self_reference
                    ]
                for start, end in candidate_window_coordinates(
                    fragment if fragment is not None else peptide.antigen,
                    lengths=lengths, required_spans=required_spans,
                    targetable_mask=peptide.antigen.targetable_mask,
                ):
                    candidates.append(replace(
                        peptide,
                        mutant_protein_fragment=fragment.sliced(start, end) if fragment is not None else None,
                        antigen=peptide.antigen.sliced(start, end),
                        epitopes=slice_indexed_epitopes(
                            indexed_epitopes, start, end, isolate_mutable=False
                        ),
                        shared_sequence_rna_support=(),
                        combined_score_expr=target_combined_expr,
                        window_selection_audit={'parent_window': dict(
                            sequence=parent_seq, start=parent_start + start,
                            end=parent_start + end)}))
            if sub_limit is not None and getattr(options, 'require_target_epitopes', True):
                candidates = [p for p in candidates if p.contains_target_epitopes()]
            if sub_limit is not None:
                chosen = select_source_windows(candidates, policy=options.window_selection,
                    limit=sub_limit, score_fraction=score_fraction,
                    preferred_length=options.max_antigen_length_aa,
                    n_term='acetylated' if options.n_terminal_acetylation else 'free',
                    c_term='amidated' if options.c_terminal_amidation else 'free', audit_out=audit_out,
                    required_content=sub_required)
            else:
                chosen = select_windows(candidates, policy,
                                    preferred_length=options.max_antigen_length_aa,
                                    limit=options.candidates_per_slot,
                                    n_term='acetylated' if options.n_terminal_acetylation else 'free',
                                    c_term='amidated' if options.c_terminal_amidation else 'free',
                                    audit_out=audit_out)
            if saved_sw is not None:
                refined_item = next(
                    (p for p in chosen if sub_required <= target_content(p, positioned=True)),
                    None,
                )
                chosen = []
                if refined_item is not None:
                    refined_item.window_selection_audit['source_window'] = saved_sw
                    chosen = [refined_item]
            if chosen:
                isolated = [vp.with_isolated_epitopes() for vp in chosen]
                chosen_by_idx.setdefault(source_idx, (source, []))[1].extend(isolated)
        output = [chosen_by_idx[idx] for idx in sorted(chosen_by_idx)]
        return rank_constructs(output)

    enumerated = []
    for task_idx, (_, _, base_peptides, sub_limit, sub_required, _) in enumerate(tasks):
        candidates = []
        for peptide in base_peptides:
            maximum = min(len(peptide.amino_acids), options.max_antigen_length_aa)
            lengths = (range(options.min_antigen_length_aa, maximum + 1)
                       if policy.enumerate_lengths else [maximum])
            if sub_limit is not None and sub_required is None and maximum < options.min_antigen_length_aa:
                # Imported contexts can be shorter than a requested window;
                # retain their real sequence (the writer reports the length).
                # Manufacturing refinement still enforces its own minimum.
                lengths = [maximum]
            indexed_epitopes = index_epitopes_by_offset(peptide.epitopes)
            original_parent = peptide.window_selection_audit.get('parent_window') or dict(
                sequence=peptide.amino_acids, start=0, end=len(peptide.amino_acids))
            parent_seq = original_parent['sequence']
            parent_start = original_parent['start']
            target_combined_expr = (
                peptide.combined_score_expr
                if options.window_selection is None
                or any(
                    name in peptide.combined_score_expr
                    for name in ('window_epitope_score', 'window_selection_factor')
                )
                else '(' + peptide.combined_score_expr + ') * window_selection_factor'
            )
            fragment = peptide.mutant_protein_fragment
            required_spans = None
            if sub_limit is not None and getattr(options, 'require_target_epitopes', True):
                required_spans = [
                    (e.offset, e.offset + len(e.sequence)) for e in peptide.epitopes
                    if e.is_targetable and not e.occurs_in_self_reference
                ]
            for start, end in candidate_window_coordinates(
                fragment if fragment is not None else peptide.antigen,
                lengths=lengths, required_spans=required_spans,
                targetable_mask=peptide.antigen.targetable_mask,
            ):
                candidates.append(replace(
                    peptide,
                    mutant_protein_fragment=fragment.sliced(start, end) if fragment is not None else None,
                    antigen=peptide.antigen.sliced(start, end),
                    epitopes=slice_indexed_epitopes(
                        indexed_epitopes, start, end, isolate_mutable=False
                    ),
                    shared_sequence_rna_support=(),
                    combined_score_expr=target_combined_expr,
                    window_selection_audit={'parent_window': dict(
                        sequence=parent_seq, start=parent_start + start,
                        end=parent_start + end)}))
        if sub_limit is not None and getattr(options, 'require_target_epitopes', True):
            candidates = [p for p in candidates if p.contains_target_epitopes()]
        enumerated.append((task_idx, candidates))

    if shared_policy != SHARED_SEQUENCE_RNA_POLICY_SOURCE:
        enumerated = attach_shared_sequence_rna_to_groups(enumerated, policy=shared_policy)

    for (source_idx, source, _, sub_limit, sub_required, saved_sw), (_, candidates) in zip(tasks, enumerated):
        if sub_limit is not None:
            chosen = select_source_windows(candidates, policy=options.window_selection,
                limit=sub_limit, score_fraction=score_fraction,
                preferred_length=options.max_antigen_length_aa,
                n_term='acetylated' if options.n_terminal_acetylation else 'free',
                c_term='amidated' if options.c_terminal_amidation else 'free', audit_out=audit_out,
                required_content=sub_required)
        else:
            chosen = select_windows(candidates, policy,
                                preferred_length=options.max_antigen_length_aa,
                                limit=options.candidates_per_slot,
                                n_term='acetylated' if options.n_terminal_acetylation else 'free',
                                c_term='amidated' if options.c_terminal_amidation else 'free',
                                audit_out=audit_out)
        if saved_sw is not None:
            # Refinement must preserve every selected target occurrence.
            refined_item = next(
                (p for p in chosen if sub_required <= target_content(p, positioned=True)),
                None,
            )
            chosen = []
            if refined_item is not None:
                refined_item.window_selection_audit['source_window'] = saved_sw
                chosen = [refined_item]
        if chosen:
            isolated = [vp.with_isolated_epitopes() for vp in chosen]
            chosen_by_idx.setdefault(source_idx, (source, []))[1].extend(isolated)
    output = [chosen_by_idx[idx] for idx in sorted(chosen_by_idx)]
    return rank_constructs(output)


def optimize_antigen_windows(ranked, config):
    """Use shared window settings for table-backed antigen contexts as well."""
    from types import SimpleNamespace
    options = SimpleNamespace(
        window_selection=config.window_selection,
        min_antigen_length_aa=config.min_peptide_length,
        max_antigen_length_aa=config.max_peptide_length,
        candidates_per_slot=config.max_vaccine_peptides_per_variant,
        require_target_epitopes=config.require_target_epitopes_in_variant,
        shared_sequence_rna_policy=config.shared_sequence_rna_policy,
        n_terminal_acetylation=False, c_terminal_amidation=False)
    return optimize_peptide_windows(ranked, options, source_limit=config.max_windows_per_antigen_source,
                                    score_fraction=config.score_fraction_of_best)
