"""Opt-in window heuristics over scored ligands and typed cleavage evidence.

These are design utilities, not calibrated immunogenicity or serum survival
probabilities. See docs/selection-policies.md for assumptions and sources.
"""

from bisect import bisect_left
from dataclasses import asdict, dataclass, replace
import math

import msgspec
from mhctools import PeptideInput
from mhctools.peptidases import get_cleavage_model

from .cleavage_inference import audit_peptidase_inputs
from .epitope_logic import index_epitopes_by_offset, slice_indexed_epitopes
from .ranking import DEFAULT_RANKING_RULES, select_near_best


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

    chosen_by_idx = {}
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
