"""Public ligand observations and their contribution to ranked and emitted windows."""

from collections import defaultdict
from functools import lru_cache
from typing import Any, cast

from mhcgnomes import parse as parse_mhc

from .ms_evidence import exact_allele, mhc_species_compatible, support_features
from .ms_lookup import normalize_observation


# Ordered from least to most specific evidence about the evaluated allele.
LABELS = {
    'none': ('MS: no eligible public observation', ''),
    'unavailable': ('MS: query unavailable', 'badge-ms-unavail'),
    'exact_ligand_observed_elsewhere': ('MS: exact ligand observed elsewhere', 'badge-ms-other'),
    'different_allele_monoallelic': ('MS: verified monoallelic on different allele', 'badge-ms-other'),
    'typed_source_overlap': ('MS: source typed for relevant allele', 'badge-ms-typed'),
    'direct_matching_restriction': ('MS: direct matching restriction', 'badge-ms-direct'),
}
PRIORITY = {tier: i for i, tier in enumerate(LABELS)}


def _priority(row):
    return PRIORITY[row['tier']], row['score_increment'], bool(row['citation']), row['citation']


def _citation(observation):
    parts = [observation.get('source_dataset'), observation.get('source_assay_id')]
    url = ''
    for ref in observation.get('references') or ():
        ref = str(ref)
        if ref.lower().startswith('pmid:') and ref[5:].isdigit():
            url = url or f'https://pubmed.ncbi.nlm.nih.gov/{ref[5:]}/'
            ref = 'PMID:' + ref[5:]
        if ref.startswith(('https://', 'http://')):
            url = url or ref
        parts.append(ref)
    parts = list(dict.fromkeys(part for part in parts if part))
    return ', '.join(parts) or observation.get('observation_id', ''), url


def _strongest(sequence, traces):
    rows = []
    flags = set()
    for allele, trace in traces.items():
        observations = [o for o in trace.get('observations', ()) if o.get('eligible')]
        status = trace.get('availability')
        # Older traces can establish a positive from their observations. An empty
        # historical trace alone cannot establish that a lookup took place.
        if not status:
            status = 'captured' if observations or trace.get('direct') or trace.get('presence') else 'unqueried'
        if status not in ('unqueried', 'disabled', 'no_candidates'):
            flags.add('queried_distinct_peptides')
        if status != 'captured':
            flags.add('unavailable_queries')
        inc = max(0., trace.get('adjusted', 0.) - trace.get('baseline', 0.))
        for obs in observations or [{}]:
            facets = set(obs.get('applicable_facets', ())) | {obs.get('facet')}
            if facets & {'experimental', 'monoallelic'} or (not obs and trace.get('direct')):
                tier = 'direct_matching_restriction'
                flags.add('with_direct_matching_restriction')
            elif obs.get('different_allele_monoallelic'):
                tier = 'different_allele_monoallelic'
            elif 'typed' in facets:
                tier = 'typed_source_overlap'
            elif obs or trace.get('presence'):
                tier = 'exact_ligand_observed_elsewhere'
            else:
                tier = 'none' if status == 'captured' else 'unavailable'
            if tier not in ('none', 'unavailable'):
                flags.add('with_eligible_public_observations')
            if 'typed' in facets:
                flags.add('with_typed_source_overlap')
            if obs.get('different_allele_monoallelic'):
                flags.add('with_different_allele_monoallelic')
            citation, url = _citation(obs)
            label, css = LABELS[tier]
            observed = obs.get('restriction', '')
            increment = f'+{inc:.4g}'
            admitted = trace.get('affected_eligibility')
            effect = ('admitted via MS' if admitted else 'eligibility unchanged'
                      if admitted is False else 'eligibility effect unrecorded')
            note = f'{label} ({allele})' if allele else label
            if tier == 'different_allele_monoallelic':
                note += f', observed on {observed}'
            note += f', allele score {increment}, {effect}'
            if citation:
                note += f', {citation}'
            rows.append(dict(peptide=sequence, tier=tier, label=label, badge_class=css,
                             credited_allele=allele, observed_allele=observed, citation=citation,
                             citation_url=url, score_increment=inc, score_increment_display=increment,
                             affected_eligibility=admitted, eligibility_label=effect,
                             has_eligible_observation=tier not in ('none', 'unavailable'),
                             unavailable=tier == 'unavailable', printable_summary=note))
    if rows:
        return dict(max(rows, key=_priority), counts=sorted(flags))


@lru_cache(maxsize=512)
def _allele_scope(allele):
    molecule = cast(Any, parse_mhc(allele, infer_class2_pairing=False))
    return molecule.species.name, 'I' if molecule.is_class1 else 'II'


def captured_summaries(selection, source_evidence, alleles):
    """Read saved Hitlist queries so annotation-only and unranked peptides are counted."""
    captures = defaultdict(lambda: defaultdict(list))
    statuses = defaultdict(lambda: defaultdict(set))
    for source in (selection, *source_evidence.values()):
        queries = list(source.get('hitlist_local_queries', ()))
        if source.get('hitlist_local_evidence'):
            queries.append(source['hitlist_local_evidence'])
        for query in queries:
            for seq in query.get('query', {}).get('peptides', ()):
                for species in query['query'].get('mhc_species') or ['']:
                    statuses[seq][species].add(query['status'])
            for species, table in query.get('species_observations', {}).items():
                for raw in table['rows']:
                    obs = normalize_observation(raw)
                    captures[obs['peptide']][species].append(obs)
    if not statuses:
        return {}
    exact = sorted({a for name in alleles if (a := exact_allele(name))})
    result = {}
    for seq, species_states in statuses.items():
        traces = {}
        for allele in exact:
            species, cls = _allele_scope(allele)
            matched_states = set()
            for queried_sp, st_set in species_states.items():
                if queried_sp and mhc_species_compatible(queried_sp, species):
                    matched_states.update(st_set)
            states = matched_states or species_states.get('', {'unqueried'})
            status = 'captured' if 'captured' in states else sorted(states)[0]
            obs = [
                o
                for captured_sp, group in captures[seq].items()
                if mhc_species_compatible(captured_sp, species)
                for o in group
                if o.get('mhc_class') in (None, '', cls)
            ]
            features = support_features(obs, allele)
            traces[allele] = dict(features, availability=status, affected_eligibility=False)
        if not traces:
            states = set().union(*species_states.values())
            status = 'captured' if 'captured' in states else sorted(states)[0]
            observations = [o for group in captures[seq].values() for o in group]
            traces[''] = dict(observations=observations, availability=status, affected_eligibility=False)
        result[seq] = _strongest(seq, traces)
    return result


def _epitope_summary(epitope, captured):
    if getattr(epitope, 'ms_scoring', None):
        traces = {a: t for a, t in epitope.ms_scoring.items() if a in epitope.per_allele_scores}
        if traces:
            return _strongest(epitope.sequence, traces)
    return captured.get(epitope.sequence)


def summarize_window_ms(epitopes, captured):
    rows = [_epitope_summary(e, captured) for e in epitopes]
    return max((row for row in rows if row), key=_priority, default=None)


def emitted_ms_targets(source_key, window, emitted_sequence, captured):
    """Match observed ligands to retained target positions of this product source."""
    start = window.amino_acids.find(emitted_sequence)
    if start < 0:
        return
    unique = window.amino_acids.find(emitted_sequence, start + 1) < 0
    for ep in window.target_epitopes:
        if ep.sequence != emitted_sequence and not (
                unique and start <= ep.offset and ep.offset + len(ep.sequence) <= start + len(emitted_sequence)):
            continue
        row = _epitope_summary(ep, captured)
        if row:
            yield source_key, row, ep.ms_increment > 0


def _counts(rows):
    fields = ('queried_distinct_peptides', 'with_eligible_public_observations', 'with_typed_source_overlap',
              'with_direct_matching_restriction', 'with_different_allele_monoallelic', 'unavailable_queries')
    return {field: len({row['peptide'] for row in rows if field in row['counts']}) for field in fields}


def build_ms_report_summary(ranked, groups, captured):
    """Count source rows separately from the distinct antigen sequences actually emitted."""
    run_rows = list(captured.values())
    details = {}
    source_gains = set()
    for source_index, (_, windows) in enumerate(ranked):
        for window in windows:
            for ep in window.target_epitopes:
                row = _epitope_summary(ep, captured)
                if row is None:
                    continue
                run_rows.append(row)
                if ep.ms_increment > 0:
                    source_gains.add(source_index)
                key = row['peptide'], row['credited_allele'], row['tier'], row['citation']
                detail = details.setdefault(key, dict(row, genes=set()))
                if window.antigen.gene_name:
                    detail['genes'].add(window.antigen.gene_name)
    emitted = set()
    designs = []
    for group in groups:
        sequences, gains, sources = set(), set(), set()
        rows = []
        for product in group['products']:
            for ag in product['antigens']:
                sequences.add(ag['sequence'])
                for source_key, row, gained in ag.pop('_ms_targets', ()):
                    rows.append(row)
                    if gained:
                        gains.add(ag['sequence'])
                        sources.add(source_key)
                    if not ag.get('ms_summary') or _priority(row) > _priority(ag['ms_summary']):
                        ag['ms_summary'] = row
        emitted.update(gains)
        designs.append(dict(modality=group['modality'], counts=dict(_counts(rows),
                            source_rows_with_score_gain=len(sources), unique_emitted_windows_total=len(sequences),
                            unique_emitted_windows_with_score_gain=len(gains))))
    if not run_rows:
        return None
    for row in details.values():
        row['genes'] = sorted(row['genes'])
    return dict(run_counts=dict(_counts(run_rows), source_rows_with_score_gain=len(source_gains),
                                unique_emitted_windows_with_score_gain=len(emitted)),
                designs=designs, detail_rows=sorted(details.values(), key=lambda r: (r['peptide'], r['citation'])))
