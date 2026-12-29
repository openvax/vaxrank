"""Original input-stage observations, preserved separately from current ranking."""

from .selection_policy import canonical_digest
from .version import __version__

from collections import Counter
from dataclasses import asdict
from typing import Any

from varcode import StructuralVariant, Variant

from .antigen_report import metadata_values
from .coding_context import coding_context_label, coding_contexts, initiation_comparison
from .config.defaults import (
    DEFAULT_MIN_FLANK_WARNING_AA,
    DEFAULT_MIN_PEPTIDE_LENGTH,
    DEFAULT_PREFERRED_PEPTIDE_LENGTH,
)
from .native_serialization import to_native_json


def fragment_truncation_warnings(
    amino_acids,
    target_start,
    target_end,
    *,
    min_peptide_length=DEFAULT_MIN_PEPTIDE_LENGTH,
    preferred_peptide_length=DEFAULT_PREFERRED_PEPTIDE_LENGTH,
    min_flank_aa=DEFAULT_MIN_FLANK_WARNING_AA,
    is_frameshift=False,
    ends_with_stop_codon=False,
):
    """Return diagnostics when an assembled fragment is short or flank-truncated.

    Flags fragments shorter than ``min_peptide_length`` as well as RNA-assembled
    coding fragments whose upstream or downstream flank around the mutation is
    shorter than ``min_flank_aa`` (excluding genuine biological stop codons).
    """
    if not amino_acids or target_start is None or target_end is None:
        return []
    length = len(amino_acids)
    start = max(0, min(int(target_start), length))
    end = max(start, min(int(target_end), length))
    upstream = start
    downstream = length - end
    warnings = []
    if min_peptide_length is not None and length < min_peptide_length:
        warnings.append(
            f"Assembled fragment ({length} aa) is shorter than minimum window length "
            f"({min_peptide_length} aa)"
        )
    if is_frameshift:
        if upstream < min_flank_aa or (
            not ends_with_stop_codon
            and preferred_peptide_length is not None
            and length < preferred_peptide_length
        ):
            warnings.append(
                f"Short frameshift fragment ({upstream} aa upstream, {end - start} aa mutant tail; "
                f"{length} aa total): possible RNA assembly truncation"
            )
    else:
        short_upstream = upstream < min_flank_aa
        short_downstream = (not ends_with_stop_codon) and (downstream < min_flank_aa)
        if short_upstream or short_downstream:
            warnings.append(
                f"Short mutation flank ({upstream} aa upstream, {downstream} aa downstream; "
                f"{length} aa total): possible RNA assembly truncation"
            )
    return warnings


FAMILIES = {
    'mutation': 'Small variants', 'variant_orfs': 'Additional variant ORFs',
    'sv': 'Structural variants', 'fusion': 'Fusions', 'isoforms': 'Isoforms',
    'cta': 'CTAs', 'viral': 'Viral sequences', 'erv': 'ERVs', 'splice': 'Splice antigens',
}


def report_source_key(source, antigen=None):
    # Same identity as the shared ranker's observation grouping. Input scope is
    # validated before pooling; duplicate observations do not become new events.
    # Multi-reading-frame variants disambiguate distinct frames via antigen.source_identifier.
    if (
        isinstance(source, Variant)
        and antigen is not None
        and getattr(antigen, "source_identifier", "")
        and antigen.source_identifier != source.short_description
    ):
        return canonical_digest([type(source).__name__, str(source), antigen.source_identifier])
    return canonical_digest([type(source).__name__, str(source)])


def _source_row(source):
    if isinstance(source, Variant):
        return dict(identity=source.short_description, gene='', context='',
                    family='sv' if isinstance(source, StructuralVariant) else 'mutation',
                    admitted=None, reasons=[])
    families = metadata_values(source).get('isovar_family', ())
    family = families[0] if len(set(families)) == 1 else source.kind.lower()
    family = {'isoform': 'isoforms'}.get(family, family)
    return dict(identity=source.display_identifier, gene=source.display_gene_name,
                context=' / '.join((*source.protein_ids, *source.transcript_ids)),
                family=family,
                admitted=source.tumor_specificity.admits_construct,
                reasons=[source.tumor_specificity.rationale_code]
                    if not source.tumor_specificity.admits_construct else [])


def ranking_coverage(
    dataset,
    reports,
    outcomes,
    ranked,
    *,
    min_peptide_length=DEFAULT_MIN_PEPTIDE_LENGTH,
    preferred_peptide_length=DEFAULT_PREFERRED_PEPTIDE_LENGTH,
):
    """Describe recorded sources and current ranking without re-running a filter.

    Catalogs include held-out/no-prediction antigens; ranker entries include
    direct variants and the existing external adapters' resolved sources. The
    inventory is explicitly not the unknown upstream discovery universe.
    """
    from .antigen_input import AntigenDataset, _antigen_from_dict

    rows: dict[str, dict[str, Any]] = {}
    retained = Counter()
    target_overlap = Counter()
    source_key_cache: dict[tuple[int, int], tuple[Any, Any, str]] = {}

    def cached_source_key(source, antigen=None):
        cache_id = (id(source), id(antigen))
        cached = source_key_cache.get(cache_id)
        if cached is not None and cached[0] is source and cached[1] is antigen:
            return cached[2]
        key = report_source_key(source, antigen)
        source_key_cache[cache_id] = (source, antigen, key)
        return key

    ranked_keys = {}
    for i, (source, peptides) in enumerate(ranked, 1):
        ranked_keys.setdefault(cached_source_key(source), i)
        if peptides:
            ranked_keys[cached_source_key(source, peptides[0].antigen)] = i
    selection_reasons = {d['source_key']: d['reason']
                         for d in dataset.selection.get('ranked_source_selection', ())}

    def add(source, input_ids=()):
        key = cached_source_key(source)
        row: dict[str, Any] | None = rows.get(key)
        if row is None:
            row = dict(_source_row(source), inputs=set(), has_window=False)
            if not isinstance(source, Variant):
                contexts = coding_contexts(source, dataset.selection.get('source_evidence'))
                if contexts or ('isovar_family', 'variant_orfs') in source.source_metadata:
                    row['context'] = ' / '.join((coding_context_label(contexts),
                        *source.protein_ids, *source.transcript_ids))
            rows[key] = row
        row['inputs'].update(input_ids)
        return row

    # Catalogs retain distinct assertions, even when sequences happen to match.
    for report, outcome in zip(reports, outcomes):
        original = report.dataset.provenance if report.dataset is not None else (report.input_provenance,)
        input_ids = [p.input_id for p in original]
        for exclusion in outcome.excluded_sources:
            family = exclusion['family'].lower()
            family = {'snv': 'mutation', 'indel': 'mutation', 'cta/self': 'cta'}.get(family, family) or 'unresolved'
            key = 'excluded:' + canonical_digest(exclusion)
            row = rows.setdefault(key, dict(identity=exclusion['identity'], family=family,
                gene='', context='', inputs=set(), has_window=False, admitted=False,
                recorded_stage=exclusion['stage'], reasons=[exclusion['reason']]))
            row['inputs'].update(input_ids)
        if report.dataset is not None:
            native = report.dataset
            origins = {}
            for input_id, records in native.selection.get('antigen_inputs', {}).items():
                for value in records.values():
                    origins.setdefault(to_native_json(_antigen_from_dict(value)), set()).add(input_id)
            fragment_antigen_ids = set()
            fragment_antigens = set()
            for k in native.mutation_fragments:
                antigen = native.antigens.get(k)
                if antigen is None:
                    continue
                antigen_id = id(antigen)
                if antigen_id not in fragment_antigen_ids:
                    fragment_antigen_ids.add(antigen_id)
                    fragment_antigens.add(to_native_json(antigen))
            for antigen in AntigenDataset.from_epitope_dataset(native).antigens.values():
                if id(antigen) in fragment_antigen_ids:
                    continue
                antigen_json = to_native_json(antigen)
                if antigen_json not in fragment_antigens:
                    add(antigen, origins.get(antigen_json, ()))
                    retained.setdefault(cached_source_key(antigen), 0)
            checked_fragments: set[str] = set()
            for epitope in native.epitopes:
                group = epitope.prediction_group_source
                source = (native.mutation_fragments[group].variant if group in native.mutation_fragments
                          else native.antigens.get(group))
                if source is not None:
                    key = cached_source_key(source)
                    row = add(source, [epitope.input_provenance.input_id] if epitope.input_provenance else ())
                    if group in native.antigens:
                        row['admitted'] = native.antigens[group].tumor_specificity.admits_construct
                    if group in native.mutation_fragments and group not in checked_fragments:
                        checked_fragments.add(group)
                        fragment = native.mutation_fragments[group]
                        row['gene'] = fragment.gene_name
                        if not getattr(fragment, 'is_dna_only_fallback', False):
                            effect = getattr(fragment, 'annotated_effect', None)
                            is_fs = (
                                (effect is not None and 'frameshift' in type(effect).__name__.lower())
                                or (
                                    fragment.mutant_amino_acid_end_offset == len(fragment.amino_acids)
                                    and (fragment.mutant_amino_acid_end_offset - fragment.mutant_amino_acid_start_offset) > 1
                                )
                            )
                            mut_warnings = fragment_truncation_warnings(
                                fragment.amino_acids,
                                fragment.mutant_amino_acid_start_offset,
                                fragment.mutant_amino_acid_end_offset,
                                min_peptide_length=min_peptide_length,
                                preferred_peptide_length=preferred_peptide_length,
                                is_frameshift=is_fs,
                            )
                            if mut_warnings:
                                existing = row.setdefault('truncation_warnings', [])
                                for msg in mut_warnings:
                                    if msg not in existing:
                                        existing.append(msg)
                    retained[key] += 1
                    target_overlap[key] += bool(epitope.is_targetable)
                elif not native.construction_reports:
                    key = 'unresolved:' + group
                    rows.setdefault(key, dict(identity=group, gene='', context='', family='unresolved',
                        admitted=None, inputs=set(input_ids), has_window=False, recorded_stage='Source resolution',
                        reasons=['Retained prediction group has no resolved source antigen']))
                    retained[key] += 1
        for entry in outcome.entries:
            row = add(entry.ranking_source, input_ids if report.dataset is None else ())
            row['has_window'] |= bool(entry.ranking_peptides)
            if entry.ranking_peptides:
                row['gene'] = entry.ranking_peptides[0].antigen.display_gene_name
    for key, row in rows.items():
        row['source_key'] = key
        row['inputs'] = sorted(row['inputs'])
        row['rank'] = ranked_keys.get(key)
        # Zero retained rows is a fact only for a known native source catalog.
        row['retained_epitopes'] = retained.get(key)
        if row.get('recorded_stage'):
            row['stage'] = row['recorded_stage']
        elif row['admitted'] is False:
            row['stage'] = 'Construct admission'
        elif row['rank'] is not None:
            row['stage'] = 'Ranked'
        elif row['has_window']:
            row['stage'] = 'Shared ranking'
            row['reasons'] = [{
                'antigen_type_disabled': 'Antigen category disabled by the effective selection policy',
                'ranked_source_limit': 'Ranked source limit reached',
                'variant_filter_mismatch': 'Recorded variant type or coding context does not match the selection policy',
            }.get(selection_reasons.get(key), 'Window available but absent from the final ranked list')]
        else:
            row['stage'] = 'Candidate windows'
            row['reasons'] = ['No ranked window under the effective configuration']
            for msg in row.get('truncation_warnings', ()):
                if msg not in row['reasons']:
                    row['reasons'].append(msg)
            if key in retained and retained[key] == 0:
                row['reasons'].append('No retained epitope predictions')
            elif key in retained and not target_overlap[key]:
                row['reasons'].append('No retained target-overlapping epitope')
    return dict(sources=list(rows.values()),
                original_inputs=[asdict(p) for p in dataset.provenance],
                current_inputs=[asdict(r.input_provenance) for r in reports])


def _format_event_label(event):
    if event is None or event == "":
        return "Not recorded"
    if isinstance(event, dict):
        contig = event.get("contig")
        start = event.get("start")
        ref = event.get("ref")
        alt = event.get("alt")
        if contig is not None and start is not None and (ref is not None or alt is not None):
            return f"{contig}:{start} {ref or '∅'}>{alt or '∅'}"
        event_id = event.get("event_id")
        if event_id:
            return str(event_id)
    return str(event)


def _summarize_producers(producer_rows):
    grouped = {}
    for row in producer_rows:
        key = (row['family'], row['sample'] or 'Unknown')
        bucket = grouped.setdefault(key, dict(
            family=key[0],
            sample=key[1],
            events=0,
            models=0,
            models_known=False,
            candidates=0,
            rna_reconstructions=0,
            rna_known=False,
            unresolved_models=0,
            states=Counter(),
        ))
        bucket['events'] += 1
        if row['models'] is not None:
            bucket['models'] += row['models']
            bucket['models_known'] = True
        bucket['candidates'] += row['candidates']
        if row['rna_reconstructions'] is not None:
            bucket['rna_reconstructions'] += row['rna_reconstructions']
            bucket['rna_known'] = True
        bucket['unresolved_models'] += len(row.get('unresolved', ()))
        bucket['states'][row['state'] or 'Not recorded'] += 1
    summaries = []
    for bucket in grouped.values():
        state_str = ', '.join(
            f"{state} ({count})" if count > 1 or len(bucket['states']) > 1 else state
            for state, count in bucket['states'].most_common()
        )
        summaries.append(dict(
            family=bucket['family'],
            sample=bucket['sample'],
            events=bucket['events'],
            models=bucket['models'] if bucket['models_known'] else None,
            candidates=bucket['candidates'],
            rna_reconstructions=bucket['rna_reconstructions'] if bucket['rna_known'] else None,
            unresolved_models=bucket['unresolved_models'],
            states=state_str,
        ))
    return summaries


def coverage_view(coverage, source_evidence, ranked_candidates, products):
    """Attach actual product outcomes to recorded input/ranking observations."""
    coverage = coverage or {}
    rows = [dict(row) for row in coverage.get('sources', ())]
    all_products = [p for group in products.values() for p in group]
    mappings_complete = all(p.antigen_names and set(p.antigen_sources) == set(p.antigen_names)
                            and all(p.antigen_sources.values())
                            for p in all_products)
    input_labels = {p['input_id']: 'Input %d' % (i + 1)
                    for i, p in enumerate(coverage.get('original_inputs', ()))}
    current_ranking = {row['source_key']: row for row in ranked_candidates}
    for row in rows:
        row['origin'] = '; '.join(input_labels.get(identity, identity) for identity in row['inputs']) or 'Origin not recorded'
        row['selected'] = None
        current = current_ranking.get(row.get('source_key'))
        if current is not None:
            row['rank'] = current['rank']
            row['product_outcome'] = current['products']
            if products and mappings_complete:
                row['selected'] = bool(current['selected_products'])
        elif row['rank'] is not None:
            row['rank'] = None
            row['stage'] = 'Current report ranking'
            row['product_outcome'] = 'Current source mapping unavailable'
            row['reasons'] = row['reasons'] + ['Previously ranked source absent from the current report ranking']
        else:
            row['product_outcome'] = 'Not ranked'
            if products and mappings_complete:
                row['selected'] = False

    observations, producer_rows, expression_rows = [], [], []
    supplied = {row['family'] for row in rows}
    for evidence_id, evidence in source_evidence.items():
        if 'direct_input_coverage' in evidence:
            observations.append(dict(evidence['direct_input_coverage'], evidence_id=evidence_id))
            supplied.add('mutation')
        if 'isovar_result' in evidence:
            result = evidence['isovar_result']
            family = evidence['family']
            supplied.add(family)
            models = result.get('models', ())
            event = result.get('variant') or result.get('event_id')
            # Unified candidate sets retain reference-only calls on unresolved
            # records. They have no candidate to attach to, including start loss.
            model_calls = models if 'models' in result else result.get('unresolved', ())
            producer_rows.append(dict(identity=evidence_id, family=FAMILIES.get(family, family),
                sample=result.get('sample_id') or result.get('provenance', {}).get('sample_id'),
                candidates=len(evidence.get('decisions', ())), models=len(models) if 'models' in result else None,
                rna_reconstructions=len(result['rna_candidates']) if 'rna_candidates' in result else None,
                event=event,
                event_label=_format_event_label(event),
                state=result.get('assembly_state') or result.get('status'),
                dna_initiation=[dict(identity=m['model_id'],
                    orf_id=m.get('reference', {}).get('orf_id') or m.get('orf_id'),
                    event=_format_event_label(m.get('variant') or event),
                    comparison=initiation_comparison(m['dna_initiation']))
                    for m in model_calls if 'dna_initiation' in m],
                model_outcomes=[dict(identity=m.get('model_id') or m.get('id') or str(i),
                    reference=m.get('reference', {}).get('orf_id') or m.get('reference', {}).get('kind'),
                    candidates=len(m['candidate_ids']) if 'candidate_ids' in m else None,
                    compatible_rna=m.get('compatible_rna_candidate_count'),
                    state=m.get('state') or m.get('status'), reason=m.get('reason'))
                    for i, m in enumerate(models, 1)],
                unresolved=[dict(identity=m.get('model_id') or m.get('id') or str(i),
                                 context=' / '.join(str(v) for v in (
                                     m.get('reference', {}).get('orf_id'),
                                     m.get('reference', {}).get('transcript_id')) if v),
                                 reason=m.get('reason'), status=m.get('state') or m.get('status'))
                            for i, m in enumerate(models, 1) if m.get('reason')]))
        if 'cta_expression_admission' in evidence:
            from .cta_expression import load_cta_expression_result
            admission = load_cta_expression_result(evidence['cta_expression_admission'])
            supplied.add('cta')
            decisions = []
            omitted_not_cta_count = 0
            background_statuses = {
                'not_cta', 'unresolved_reference', 'unsafe_reference',
                'not_current_cta', 'blocked_target_selection',
            }
            for decision in admission.decisions:
                if decision.status in background_statuses:
                    omitted_not_cta_count += 1
                else:
                    decisions.append(asdict(decision))
            expression_rows.append(dict(
                identity=evidence_id,
                contract=asdict(admission.input_contract),
                decisions=decisions,
                admitted_count=sum(1 for d in decisions if d.get('status') == 'admitted'),
                omitted_not_cta_count=omitted_not_cta_count,
            ))

    families = []
    for family in dict.fromkeys((*FAMILIES, *sorted(supplied))):
        sources = [row for row in rows if row['family'] == family]
        known_admission = all(r['admitted'] is not None for r in sources)
        families.append(dict(name=FAMILIES.get(family, family),
            status='Supplied' if family in supplied else 'No supplied evidence recorded',
            records=len(sources) if coverage else None,
            admitted=sum(r['admitted'] for r in sources) if known_admission and sources else None,
            ranked=sum(r['rank'] is not None for r in sources) if coverage else None,
            represented=(sum(r['selected'] for r in sources)
                         if products and mappings_complete and coverage
                         and all(r['selected'] is not None for r in sources) else None)))
    return dict(families=families, sources=rows, direct=observations,
                producers=producer_rows,
                producer_summaries=_summarize_producers(producer_rows),
                expression=expression_rows,
                original_inputs=coverage.get('original_inputs', ()),
                current_inputs=coverage.get('current_inputs', ()),
                available=bool(coverage),
                input_count=len({p['input_id'] for p in coverage.get('original_inputs', ())}))


def record_direct_coverage(dataset, results, loaded_variants, *, window_selection_performed=True,
                           filter_thresholds=None, min_peptide_length=DEFAULT_MIN_PEPTIDE_LENGTH,
                           preferred_peptide_length=DEFAULT_PREFERRED_PEPTIDE_LENGTH):
    """Retain direct VCF/BAM denominators and outcomes before native export.

    These are variant-record counts at the original pipeline stages, not
    antigen counts or a claim of complete peptide prediction coverage. Distinct
    observations of the same input remain distinct catalog records when their
    outcomes differ; pooled reports must not add them as independent inputs.
    """
    provenance, = dataset.provenance
    properties = results.variant_properties()
    for row, result in zip(properties, results.isovar_results):
        row['isovar_filter_results'] = {name: bool(passed) for name, passed in
                                      getattr(result, 'filter_values', {}).items()}
        row['rna_alt_reads'] = int(getattr(result, 'num_alt_reads', 0) or 0)
        row['rna_total_reads'] = int(getattr(result, 'num_total_reads', 0) or 0)
        nc_orf_raw = getattr(result, 'nc_orf_result', None)
        nc_orf_cands = getattr(result, 'nc_orf_protein_candidates', None) or ()
        if isinstance(nc_orf_raw, dict):
            inner = nc_orf_raw.get('result') if isinstance(nc_orf_raw.get('result'), dict) else None
            models = inner.get('models', ()) if inner is not None else ()
            protein_candidates = (
                len(inner.get('protein_candidates', ()))
                if inner is not None
                else len(nc_orf_cands)
            )
            orf_ids = sorted({
                str(m['reference']['orf_id'])
                for m in models
                if isinstance(m, dict)
                and isinstance(m.get('reference'), dict)
                and m['reference'].get('orf_id')
            })
            row['nc_orf_assessment'] = {
                'status': str(nc_orf_raw.get('status') or 'assessed'),
                'overlapping_models': int(
                    nc_orf_raw.get('overlapping_models')
                    if nc_orf_raw.get('overlapping_models') is not None
                    else len(models)
                ),
                'protein_candidates': protein_candidates,
                'orf_ids': orf_ids,
            }
        elif nc_orf_cands:
            row['nc_orf_assessment'] = {
                'status': 'assessed',
                'overlapping_models': 0,
                'protein_candidates': len(nc_orf_cands),
                'orf_ids': [],
            }
        else:
            row['nc_orf_assessment'] = {
                'status': 'not_assessed',
                'overlapping_models': 0,
                'protein_candidates': 0,
                'orf_ids': [],
            }
        protein = getattr(result, 'top_protein_sequence', None)
        if protein is not None and getattr(protein, 'amino_acids', None):
            aa = str(protein.amino_acids)
            start = getattr(protein, 'mutation_start_idx', None)
            end = getattr(protein, 'mutation_end_idx', None)
            warnings = fragment_truncation_warnings(
                aa,
                start,
                end,
                min_peptide_length=min_peptide_length,
                preferred_peptide_length=preferred_peptide_length,
                is_frameshift=bool(getattr(protein, 'frameshift', False)),
                ends_with_stop_codon=bool(getattr(protein, 'ends_with_stop_codon', False)),
            )
            if warnings:
                row['protein_length'] = len(aa)
                row['truncation_warnings'] = warnings
    if not window_selection_performed:
        properties = [dict(row, has_vaccine_peptide=None) for row in properties]
    processed = {result.variant for result in results.isovar_results}
    unavailable = [dict(contig=v.contig, start=v.start, ref=v.ref, alt=v.alt)
                   for v in loaded_variants if v not in processed]
    observation = dict(
        schema='vaxrank.direct_input_coverage.v1', input_id=provenance.input_id,
        producer_version=__version__, unit='parsed variant records',
        stage='original direct pipeline, before shared ranking and product assembly',
        window_selection_performed=window_selection_performed,
        isovar_filter_thresholds=filter_thresholds,
        counts=dict(loaded=len(loaded_variants), annotatable=len(properties),
                    coding_effect=sum(bool(p['is_coding_nonsynonymous']) for p in properties),
                    coding_with_rna_protein=sum(bool(p['is_coding_nonsynonymous'] and p['rna_support'])
                                               for p in properties),
                    with_candidate_windows=(sum(bool(p['has_vaccine_peptide']) for p in properties)
                                            if window_selection_performed else None)),
        nc_orf_counts=dict(
            with_rna_alt_reads=sum(bool(int(p.get('rna_alt_reads') or 0) > 0) for p in properties),
            nc_orf_assessed=sum(
                bool((p.get('nc_orf_assessment') or {}).get('status', 'not_assessed') != 'not_assessed')
                for p in properties
            ),
            nc_orf_with_candidates=sum(
                bool((p.get('nc_orf_assessment') or {}).get('protein_candidates', 0) > 0)
                for p in properties
            ),
            nc_orf_protein_candidates=sum(
                int((p.get('nc_orf_assessment') or {}).get('protein_candidates', 0))
                for p in properties
            ),
        ),
        variant_outcomes=properties, annotation_unavailable=unavailable)
    identity = 'direct-coverage:' + canonical_digest(observation)
    dataset.selection.setdefault('source_evidence', {})[identity] = {
        'direct_input_coverage': observation}
    return observation

