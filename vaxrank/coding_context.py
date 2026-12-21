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


def initiation_efficiency_label(candidate: dict) -> str | None:
    """Format one recorded estimate without predicting from a saved sequence.

    Parameters
    ----------
    candidate : dict
        Isovar candidate metadata for a single occurrence.

    Returns
    -------
    str or None
        Display text, or None for records that predate this evidence.
    """
    if 'initiation_efficiency' not in candidate:
        return None
    prediction = candidate['initiation_efficiency']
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
