"""Recorded coding reference, separate from the source's event kind."""

import json


REFERENCE_FIELDS = ('kind', 'orf_type', 'orf_id', 'source', 'reference_key',
                    'source_transcript_id')


def reference_context(reference):
    """Retain the producer's reference fields without inferring missing values."""
    return {name: reference.get(name) for name in REFERENCE_FIELDS}


def isovar_candidates(antigen):
    candidates = []
    for name, value in antigen.source_metadata:
        if name != 'isovar_candidate':
            continue
        try:
            candidate = json.loads(value)
        except (ValueError, TypeError) as error:
            raise ValueError('Invalid isovar_candidate report metadata: expected a JSON object') from error
        if not isinstance(candidate, dict):
            raise ValueError('Invalid isovar_candidate report metadata: expected a JSON object')
        candidates.append(candidate)
    return candidates


def coding_contexts(antigen, source_evidence=None):
    """Return all recorded contexts; resolve legacy models only when unambiguous."""
    if antigen.origin is not None and antigen.origin.coding_references:
        from dataclasses import asdict
        return [asdict(reference) for reference in antigen.origin.coding_references]
    candidates = isovar_candidates(antigen)
    identities = [value for name, value in antigen.source_metadata if name == 'isovar_evidence_id']
    contexts = []
    for candidate in candidates:
        reference = candidate.get('coding_reference')
        if reference is None and len(candidates) == len(identities) == 1:
            result = (source_evidence or {}).get(identities[0], {}).get('isovar_result', {})
            models = [m for m in result.get('models', ())
                      if candidate.get('model_id') and m.get('model_id') == candidate['model_id']]
            if len(models) == 1:
                reference = models[0].get('reference')
        if reference is not None:
            if not isinstance(reference, dict):
                raise ValueError('Invalid Isovar coding_reference: expected a JSON object')
            context = reference_context(reference)
            if context not in contexts:
                contexts.append(context)
    return contexts


def coding_context_label(contexts):
    labels = []
    for context in contexts:
        kind, orf_type = context.get('kind'), context.get('orf_type')
        if kind == 'annotated':
            label = 'annotated CDS'
        elif kind == 'extra_orf':
            label = 'noncanonical ' + (orf_type or 'ORF')
        elif kind:
            label = str(kind) + (' / ' + str(orf_type) if orf_type else '')
        else:
            label = 'coding context not recorded'
        if label not in labels:
            labels.append(label)
    return '; '.join(labels) or 'coding context not recorded'


def initiation_efficiency_label(candidate: dict, field='initiation_efficiency') -> str | None:
    """Format one recorded estimate without predicting from a saved sequence.

    Parameters
    ----------
    candidate : dict
        Isovar candidate metadata for a single occurrence.
    field : str
        Recorded estimate to display for this allele.

    Returns
    -------
    str or None
        Display text, or None for records that predate this evidence.
    """
    if field not in candidate:
        return None
    prediction = candidate[field]
    if prediction is None:
        return 'Unavailable for this start'

    import msgspec
    from orfdata import InitiationEfficiency

    # Require an explicit model even though ORFdata supplies a default for
    # new predictions. Replay must never attribute a model by inference.
    if not isinstance(prediction, dict) or any(
            not isinstance(prediction.get(key), str) or not prediction[key].strip()
            for key in ('model', 'context')):
        raise ValueError('Invalid Isovar initiation_efficiency: model and context are required')
    try:
        estimate = msgspec.convert(prediction, type=InitiationEfficiency)
    except msgspec.ValidationError as exc:
        raise ValueError(f'Invalid Isovar initiation_efficiency: {exc}') from exc
    if not estimate.lower_bound <= estimate.efficiency <= estimate.upper_bound:
        raise ValueError('Invalid Isovar initiation_efficiency: estimate outside reported bounds')
    units, bounds = (' relative reporter units', '95% bounds') if estimate.model == 'noderer2014' else ('', 'bounds')
    return (f'{estimate.efficiency}{units} ({bounds} {estimate.lower_bound} to {estimate.upper_bound}, '
            f'{estimate.model}, context {prediction["context"]})')


def initiation_comparison(record, *, rna=False):
    """Describe a producer's paired values, checking the recorded signed change."""
    from isovar.variant_initiation import INITIATION_COLUMNS, initiation_columns

    if not isinstance(record, dict):
        raise ValueError('Expected an initiation comparison record')
    if not rna and set(record) == {'reason'}:
        reason = record['reason']
        if not isinstance(reason, str) or not reason.strip():
            raise ValueError('Missing DNA initiation reason')
        return f'Unavailable ({reason})'
    if not all(key in record for key in INITIATION_COLUMNS):
        raise ValueError('Incomplete initiation comparison')
    model = record['initiation_model']
    if not isinstance(model, str) or not model.strip():
        raise ValueError('Missing initiation model')
    if rna:
        for name in ('initiation_efficiency', 'reference_initiation_efficiency'):
            prediction = record[name]
            if prediction is not None and (not isinstance(prediction, dict) or prediction.get('model') != model):
                raise ValueError('Inconsistent RNA initiation model')
        record = initiation_columns(record)
    baseline = record['reference_initiation_efficiency']
    observed = record['initiation_efficiency']
    delta = record['initiation_efficiency_delta']
    if any(value is not None and type(value) is not int for value in (baseline, observed, delta)):
        raise ValueError('Invalid initiation comparison values')
    expected = None if baseline is None or observed is None else observed - baseline
    if delta != expected:
        raise ValueError('Inconsistent initiation_efficiency_delta')
    before, after = ('focal allele restored', 'observed allele') if rna else ('reference', 'mutant')
    change = 'unavailable' if delta is None else str(delta)
    if delta is not None and delta > 0:
        change = f'+{delta}'
    units = 'relative reporter units, ' if model == 'noderer2014' else ''
    return (f'{before} {baseline if baseline is not None else "unavailable"}, '
            f'{after} {observed if observed is not None else "unavailable"}, '
            f'change {change} ({units}{model})')


def initiation_evidence(candidate, *, details=False):
    """Keep reference-model predictions separate from the candidate's RNA context."""
    rows = []
    if support := candidate.get('start_support'):
        rows.append(('Proposed RNA start (0-based)', '%s at %d' % (support['codon'], support['start'])))
        for name, label in (('codon', 'Start codon'), ('context_11nt', '11-nt start context'),
                            ('context_203nt', '203-nt start context'), ('through_stop', 'Start through stop')):
            count = support[name + '_fragments']
            rows.append((label + ' exact fragments', 'unassessed' if count is None else str(count)))
        for junction in support['junctions']:
            label = 'Junction %d' % (junction['index'] + 1)
            rows.append((label + ' continuous fragments with start', str(junction['fragments'])))
            rows.append((label + ' crossed by proposed coding interval', 'yes' if junction['crosses'] else 'no'))
    if 'dna_initiation' in candidate:
        rows.append(('Varcode DNA initiation', initiation_comparison(candidate['dna_initiation'])))
    if any(key in candidate for key in ('reference_initiation_efficiency', 'initiation_efficiency_delta',
                                        'initiation_model')):
        observed = initiation_efficiency_label(candidate)
        baseline = initiation_efficiency_label(candidate, 'reference_initiation_efficiency')
        rows.append(('Isovar RNA initiation', initiation_comparison(candidate, rna=True)))
        if details:
            rows.extend([('RNA with focal allele restored', baseline), ('RNA with observed allele', observed)])
    elif 'initiation_efficiency' in candidate:
        if details and ('path_id' in candidate or 'occurrence_index' in candidate):
            rows.extend([('RNA path identity', candidate.get('path_id')),
                         ('ORF occurrence index (0-based)', candidate.get('occurrence_index'))])
        rows.append(('Predicted initiation efficiency', initiation_efficiency_label(candidate)))
    return rows


def source_label(kind, origin=None, contexts=(), *, show_context=False):
    from .antigen_origin import variant_labels
    labels = variant_labels(origin)
    label = ', '.join(labels) if labels and kind in {'mutation', 'SV'} else kind
    return label + ' / ' + coding_context_label(contexts) if contexts or show_context else label


def antigen_source_label(antigen, source_evidence=None):
    base = source_label(antigen.kind, antigen.origin, coding_contexts(antigen, source_evidence),
        show_context=('isovar_family', 'variant_orfs') in antigen.source_metadata)
    if antigen.kind == 'CTA':
        ts_cat = dict(antigen.source_metadata).get('oncoref_target_selection_category')
        if ts_cat and ts_cat != 'CTA' and base == 'CTA':
            return ts_cat
    return base
