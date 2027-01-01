"""Cold-path verification for historical construct replay contract v1 snapshots.

Live writes in :mod:`vaxrank.construct_replay` use contract v2 (shared
:class:`~vaxrank.construct_replay.AssemblyInputSnapshot` with deterministic
MessagePack SHA-256 digests). This module isolates pre-4.7 contract v1
compatibility verification—including pre-3.108 parenthesized antigen naming and
canonical dict stripping—so live runs never pay its overhead.
"""

from __future__ import annotations

from dataclasses import asdict, replace
import json
from typing import Any

from .native_serialization import (
    WindowAuditArchive,
    _json_loads,
    from_native_repr,
    to_native_repr,
)

_CLASS_CANDIDATE_EPITOPE = {"__module__": "vaxrank.candidate_epitope", "__name__": "CandidateEpitope"}
_CLASS_PEPTIDE_CONSTRUCT = {"__module__": "vaxrank.peptide", "__name__": "PeptideConstruct"}
_CLASS_INPUT_SCOPE = {"__module__": "vaxrank.input_scope", "__name__": "InputScope"}
_CLASS_SELF_REF_SOURCE = {"__module__": "vaxrank.vaccine_antigen", "__name__": "SelfReferenceSource"}
_CLASS_SELF_REF_MATCH = {"__module__": "vaxrank.vaccine_antigen", "__name__": "SelfReferenceMatch"}
_CLASS_VACCINE_ANTIGEN = {"__module__": "vaxrank.vaccine_antigen", "__name__": "VaccineAntigen"}
_CLASS_MUTANT_FRAGMENT = {"__module__": "vaxrank.mutant_protein_fragment", "__name__": "MutantProteinFragment"}
_CLASS_TUPLE = {"__module__": "builtins", "__name__": "tuple"}
_CLASS_SET = {"__module__": "builtins", "__name__": "set"}
_CLASS_PREDICTION = {"__module__": "mhctools.pred", "__name__": "Prediction"}
_EMPTY_TUPLE_DICT = {"__class__": _CLASS_TUPLE, "__value__": []}


def legacy_antigen_construct_name(
    source, antigen, *, include_source=False, alternate_index=0
):
    """Pre-3.108.3 parenthesized antigen naming for historical contract v1 replay."""
    from varcode import StructuralVariant, Variant

    if isinstance(source, StructuralVariant):
        category = 'SV ' + source.sv_type
    elif isinstance(source, Variant):
        if getattr(source, 'is_snv', False):
            category = 'SNV'
        elif (
            getattr(source, 'is_insertion', False)
            or getattr(source, 'is_deletion', False)
            or getattr(source, 'is_indel', False)
        ):
            category = 'INDEL'
        else:
            category = 'variant'
    else:
        category = antigen.kind
    if include_source:
        if isinstance(source, StructuralVariant):
            source_detail = source.short_description
        elif isinstance(source, Variant):
            source_detail = "%s:%s %s>%s" % (
                source.contig,
                source.start,
                source.ref or '-',
                source.alt or '-',
            )
        else:
            source_detail = antigen.display_identifier
        category = "%s @ %s" % (category, source_detail)
    if alternate_index > 0:
        category = "%s alt%d" % (category, alternate_index)
    return "%s (%s)" % (antigen.display_gene_name, category)


def legacy_iter_named_antigens(ranked_vaccine_peptides, candidates_per_slot=1):
    """Pre-3.108.3 naming iterator used solely to verify historical contract v1 digests."""
    from varcode import StructuralVariant, Variant

    identities_per_gene: dict[str, set[Any]] = {}
    for source, peptides in ranked_vaccine_peptides:
        if not peptides:
            continue
        antigen = peptides[0].antigen
        gene = antigen.display_gene_name
        identity = (
            (antigen.kind, source.short_description)
            if isinstance(source, StructuralVariant)
            else (
                antigen.kind,
                source.contig,
                source.start,
                source.ref,
                source.alt,
            )
            if isinstance(source, Variant)
            else (
                antigen.kind,
                antigen.source_identifier,
                antigen.gene_id,
                antigen.transcript_ids,
                antigen.protein_ids,
            )
            if 'source_window' in peptides[0].window_selection_audit
            else antigen
        )
        identities_per_gene.setdefault(gene, set()).add(identity)
    ambiguous_genes = {
        gene for gene, identities in identities_per_gene.items()
        if len(identities) > 1
    }
    for source, peptides in ranked_vaccine_peptides:
        if not peptides:
            continue
        windows = (
            peptides
            if all('source_window' in p.window_selection_audit for p in peptides)
            else peptides[:max(1, candidates_per_slot)]
        )
        for idx, peptide in enumerate(windows):
            antigen = peptide.antigen
            gene = antigen.display_gene_name
            name = legacy_antigen_construct_name(
                source,
                antigen,
                include_source=gene in ambiguous_genes,
                alternate_index=0 if 'source_window' in peptide.window_selection_audit else idx,
            )
            if 'source_window' in peptide.window_selection_audit:
                region = peptide.window_selection_audit['source_window']
                name += ' [window %d: %d-%d]' % (region['index'], region['start'] + 1, region['end'])
            yield name, antigen, peptide


def canonical_legacy_native(value, _memo=None):
    """Strip historical default fields when verifying contract v1 replay digests."""
    if _memo is None:
        _memo = {}
    if isinstance(value, list):
        memoize = len(value) >= 8
        if memoize:
            cached = _memo.get(id(value))
            if cached is not None and cached[0] is value:
                return cached[1]
        out_list = None
        for idx, item in enumerate(value):
            if isinstance(item, (dict, list)):
                new_item = canonical_legacy_native(item, _memo)
                if new_item is not item:
                    if out_list is None:
                        out_list = list(value)
                    out_list[idx] = new_item
        result = value if out_list is None else out_list
        if memoize:
            _memo[id(value)] = (value, result)
        return result
    if not isinstance(value, dict):
        return value
    memoize = len(value) >= 4
    if memoize:
        cached = _memo.get(id(value))
        if cached is not None and cached[0] is value:
            return cached[1]
    original = value
    metadata = value.get('__class__')
    if metadata == _CLASS_PREDICTION:
        value = value.copy()
        for key in ('software_version', 'model_name', 'weights_version', 'weights_sha256'):
            if value.get(key) == '':
                del value[key]
        mc = value.get('measurement_context')
        if value.get('peptide_input') is None and (
            mc is None or (isinstance(mc, dict) and '__class__' not in mc)
        ):
            if memoize:
                _memo[id(original)] = (original, value)
            return value
    out_dict = None
    for key, item in value.items():
        if key == '__class__':
            continue
        if isinstance(item, (dict, list)):
            new_item = canonical_legacy_native(item, _memo)
            if new_item is not item:
                if out_dict is None:
                    out_dict = dict(value)
                out_dict[key] = new_item
    result = value if out_dict is None else out_dict
    if metadata is None:
        if memoize:
            _memo[id(original)] = (original, result)
        return result
    if result is value:
        result = dict(value)
    if metadata == _CLASS_CANDIDATE_EPITOPE:
        if result.get('host_reference_match') is None:
            result.pop('host_reference_match', None)
        if not result.get('ms_scoring'):
            result.pop('ms_scoring', None)
    elif metadata == _CLASS_PEPTIDE_CONSTRUCT:
        if not result.get('antigens'):
            result.pop('antigens', None)
    elif metadata == _CLASS_INPUT_SCOPE:
        for key in ('host_taxon_id', 'mhc_species', 'host_reference_sha256', 'rna_evidence_extent'):
            if result.get(key) is None:
                result.pop(key, None)
    elif metadata == _CLASS_SELF_REF_SOURCE:
        for key in ('orf_id', 'reference_entry', 'reference_occurrence'):
            if result.get(key) in ('', None):
                result.pop(key, None)
    elif metadata == _CLASS_SELF_REF_MATCH:
        if not result.get('reference_sha256'):
            result.pop('reference_sha256', None)
    elif metadata == _CLASS_VACCINE_ANTIGEN:
        if result.get('origin') is None:
            result.pop('origin', None)
        if result.get('source_protein_completeness', 'unassessed') == 'unassessed':
            result.pop('source_protein_completeness', None)
        if not result.get('source_protein_sha256'):
            result.pop('source_protein_sha256', None)
        if result.get('source_protein_length') is None:
            result.pop('source_protein_length', None)
        if result.get('source_protein_offset', 0) == 0:
            result.pop('source_protein_offset', None)
        if result.get('rna_support') == _EMPTY_TUPLE_DICT:
            result.pop('rna_support')
        if result.get('normal_observations') == _EMPTY_TUPLE_DICT:
            result.pop('normal_observations')
    elif metadata == _CLASS_MUTANT_FRAGMENT:
        for key in ('proxy_expression_tpm', 'proxy_expression_q1_tpm', 'proxy_expression_q3_tpm'):
            if result.get(key) is None:
                result.pop(key, None)
        for key in ('proxy_expression_cancer_code', 'proxy_expression_source', 'proxy_expression_gene_name'):
            if result.get(key, '') == '':
                result.pop(key, None)
        if result.get('rna_support') == _EMPTY_TUPLE_DICT:
            result.pop('rna_support')
        if result.get('normal_observations') == _EMPTY_TUPLE_DICT:
            result.pop('normal_observations')
    elif metadata == _CLASS_SET:
        items = result['__value__']
        if len(items) > 1:
            result['__value__'] = sorted(
                items, key=lambda item: json.dumps(item, sort_keys=True, allow_nan=False)
            )
    elif metadata == _CLASS_TUPLE:
        items = result['__value__']
        if len(items) > 1 and all(
            isinstance(item, dict) and item.get('__class__') == _CLASS_PREDICTION
            for item in items
        ):
            result['__value__'] = sorted(
                items, key=lambda item: json.dumps(item, sort_keys=True, allow_nan=False)
            )
    if memoize:
        _memo[id(original)] = (original, result)
    return result


def legacy_design_digest(references, value) -> str:
    """Compute canonical JSON SHA-256 digest with contract v1 field stripping."""
    from .selection_policy import canonical_digest

    native_repr = to_native_repr(value)
    if references is not None:
        native_repr = references.source_identity_repr(native_repr)
    return canonical_digest(canonical_legacy_native(native_repr))


def _legacy_source_graph(ranked, options, *, legacy_names=False):
    from .vaccine_library import iter_named_antigens, top_target_epitopes

    namer = legacy_iter_named_antigens if legacy_names else iter_named_antigens
    names = {id(p): name for name, _, p in namer(ranked, options.candidates_per_slot)}

    def emitted_names(peptide):
        name = names.get(id(peptide))
        if name is None:
            return []
        if options.antigen_content != 'minimal_epitope':
            return [name]
        targets = top_target_epitopes(peptide, n=options.epitopes_per_antigen)
        return [
            name + ('_epitope' if len(targets) == 1 else '_epitope%d' % (i + 1))
            for i in range(len(targets))
        ]

    return [
        dict(
            source=source,
            candidates=[
                dict(
                    name=names.get(id(p)),
                    antigen=p.antigen,
                    amino_acids=p.amino_acids,
                    emitted_antigen_names=emitted_names(p),
                    mutation_fragment=p.mutant_protein_fragment,
                    epitopes=tuple(p.epitopes),
                    target_epitope_score=p.target_epitope_score,
                    window_selection=p.window_selection_audit,
                    **(
                        {'shared_sequence_rna_support': list(p.shared_sequence_rna_support)}
                        if p.shared_sequence_rna_support
                        else {}
                    ),
                )
                for p in peptides
            ],
        )
        for source, peptides in ranked
    ]


def legacy_assembly_identity(
    args,
    ranked,
    options,
    context,
    *,
    dataset,
    references,
    policy_source,
    legacy_names=False,
) -> str:
    """Compute historical contract v1 assembly identity digest."""
    configuration = asdict(options)
    if configuration.get('junction_rank_kind') == 'auto':
        configuration.pop('junction_rank_kind')
    if configuration.get('num_pools', 1) == 1:
        configuration.pop('num_pools', None)
    if configuration.get('process_profile') is None:
        configuration.pop('process_profile', None)
    if configuration.get('max_failure_probability') is None:
        configuration.pop('max_failure_probability', None)
    from .peptide_pools import PeptidePoolPolicy
    resolved_pool = PeptidePoolPolicy.resolve(configuration.get('pool_partition'))
    if resolved_pool == PeptidePoolPolicy():
        configuration.pop('pool_partition', None)
    else:
        configuration['pool_partition'] = resolved_pool.to_dict()
    from .mrna_cds import MRNACDSOptimizationPolicy
    resolved_cds = MRNACDSOptimizationPolicy.resolve(configuration.get('cds_optimization'))
    if resolved_cds == MRNACDSOptimizationPolicy():
        configuration.pop('cds_optimization', None)
    else:
        configuration['cds_optimization'] = resolved_cds.to_dict()
    from .junction_swap import MRNAJunctionOptimizationPolicy
    resolved_junc = MRNAJunctionOptimizationPolicy.resolve(configuration.get('junction_optimization'))
    if resolved_junc == MRNAJunctionOptimizationPolicy():
        configuration.pop('junction_optimization', None)
    else:
        configuration['junction_optimization'] = resolved_junc.to_dict()
    from .antigen_allocation import AntigenAllocation
    if AntigenAllocation.resolve(configuration.get('antigen_allocation')) == AntigenAllocation(mode='ranked'):
        configuration.pop('antigen_allocation', None)
    if configuration.get('antigen_allocation'):
        for key in ('variant_types', 'variant_contexts'):
            if not configuration['antigen_allocation'].get(key):
                configuration['antigen_allocation'].pop(key, None)

    graph = _legacy_source_graph(ranked, options, legacy_names=legacy_names)
    stripped_alternatives_cache: dict[int, tuple[Any, list[dict[str, Any]]]] = {}
    alt_excluded_keys = frozenset((
        'input_order', 'ordering_key', 'ranking_rules', 'selection_rank',
        'selected', 'decision_reason', 'parent_window',
    ))
    for source in graph:
        for candidate in source['candidates']:
            candidate['antigen'] = replace(
                candidate['antigen'],
                source_protein_offset=0,
                source_protein_completeness='unassessed',
                source_protein_sha256='',
                source_protein_length=None,
            )
            audit = candidate['window_selection']
            if audit.get('algorithm') == 'score_fraction_then_ranking':
                candidate['window_selection'] = {}
            else:
                audit = {
                    key: value
                    for key, value in audit.items()
                    if key not in ('decision', 'parent_window', 'preferred_length', 'limit')
                }
                if 'alternatives' in audit:
                    raw_alts = audit['alternatives']
                    cached_alts = stripped_alternatives_cache.get(id(raw_alts))
                    if cached_alts is not None and cached_alts[0] is raw_alts:
                        audit['alternatives'] = cached_alts[1]
                    else:
                        stripped = [
                            {key: value for key, value in item.items() if key not in alt_excluded_keys}
                            for item in raw_alts
                        ]
                        stripped_alternatives_cache[id(raw_alts)] = (raw_alts, stripped)
                        audit['alternatives'] = stripped
                candidate['window_selection'] = audit

    policy = dict(policy_source or {})
    vaccine = dict(policy.get('vaccine_peptides') or {})
    if vaccine.get('max_windows_per_antigen_source') is None:
        vaccine.pop('max_windows_per_antigen_source', None)
    if AntigenAllocation.resolve(vaccine.get('antigen_allocation')) == AntigenAllocation(mode='ranked'):
        vaccine.pop('antigen_allocation', None)
    if vaccine.get('antigen_allocation'):
        for key in ('variant_types', 'variant_contexts'):
            if not vaccine['antigen_allocation'].get(key):
                vaccine['antigen_allocation'].pop(key, None)
    if vaccine.get('shared_sequence_rna_policy', 'source') == 'source':
        vaccine.pop('shared_sequence_rna_policy', None)
    if vaccine.get('min_proxy_expression_tpm') is None:
        vaccine.pop('min_proxy_expression_tpm', None)
    if 'included_lens_sources' in vaccine:
        vaccine['included_antigen_sources'] = vaccine.pop('included_lens_sources')
    if 'vaccine_peptides' in policy:
        policy['vaccine_peptides'] = vaccine
    epitopes = dict(policy.get('epitopes') or {})
    if (
        epitopes.get('comparison_reference', 'annotation_reference') == 'annotation_reference'
        and epitopes.get('patient_background_baseline', 'focal') == 'focal'
    ):
        epitopes.pop('comparison_reference', None)
        epitopes.pop('patient_background_baseline', None)
    if epitopes.get('ms_evidence') is None:
        epitopes.pop('ms_evidence', None)
    if epitopes.get('cta_sequence_bundle') is None:
        epitopes.pop('cta_sequence_bundle', None)
    if epitopes.get('cta_target_policy') is None:
        epitopes.pop('cta_target_policy', None)
    if 'epitopes' in policy:
        policy['epitopes'] = epitopes
    if isinstance(policy.get('manufacturability'), dict):
        mfg_policy = dict(policy['manufacturability'])
        if mfg_policy.get('process_profile') is None:
            mfg_policy.pop('process_profile', None)
        if mfg_policy.get('max_failure_probability') is None:
            mfg_policy.pop('max_failure_probability', None)
        policy['manufacturability'] = mfg_policy

    definition: tuple[Any, ...] = (graph, configuration, context, policy)
    if dataset is not None and dataset.host_reference is not None:
        definition += (dataset.host_reference.identity,)
    return legacy_design_digest(references, definition)


def legacy_payload_digest(references, products, window_audit, graph) -> str:
    """Compute historical contract v1 payload SHA-256 digest."""
    from .selection_policy import canonical_digest

    walk_memo: dict[int, tuple[Any, Any]] = {}
    if references is not None:
        products_id = (
            references.source_identity(products)
            if isinstance(products, str)
            else references.source_identity_repr(products, memo=walk_memo)
        )
        graph_id = (
            references.source_identity(graph)
            if isinstance(graph, str)
            else references.source_identity_repr(graph, memo=walk_memo)
        )
    else:
        products_id = _json_loads(products) if isinstance(products, str) else products
        graph_id = _json_loads(graph) if isinstance(graph, str) else graph
    canon_memo: dict[int, tuple[Any, Any]] = {}
    return canonical_digest((
        canonical_legacy_native(products_id, canon_memo),
        window_audit,
        canonical_legacy_native(graph_id, canon_memo),
    ))


def restore_legacy_contract_v1(
    args,
    ranked,
    modality,
    options,
    context,
    saved,
    *,
    dataset,
    references,
    policy_source,
):
    """Verify and decode a historical contract v1 saved construct assembly."""
    products_repr = _json_loads(saved['products'])
    graph_repr = WindowAuditArchive.restore(_json_loads(saved['source_graph']))
    if isinstance(products_repr, list):
        seen_alts: list[Any] = []
        if isinstance(graph_repr, dict):
            for source_entry in graph_repr.get('inputs') or ():
                if not isinstance(source_entry, dict):
                    continue
                for candidate_entry in source_entry.get('candidates') or ():
                    if not isinstance(candidate_entry, dict):
                        continue
                    c_ws = candidate_entry.get('window_selection')
                    if isinstance(c_ws, dict):
                        c_alts = c_ws.get('alternatives')
                        if isinstance(c_alts, list) and len(c_alts) >= 32:
                            if not any(prev is c_alts for prev in seen_alts):
                                seen_alts.append(c_alts)
        for item in products_repr:
            if not isinstance(item, dict):
                continue
            components = item.get('components')
            if not isinstance(components, dict):
                continue
            ws = components.get('window_selection')
            if not isinstance(ws, dict):
                continue
            alts = ws.get('alternatives')
            if isinstance(alts, list) and len(alts) >= 32:
                matched = next(
                    (prev for prev in seen_alts if len(prev) == len(alts) and prev == alts),
                    None,
                )
                if matched is not None:
                    ws['alternatives'] = matched
                else:
                    seen_alts.append(alts)
    if saved['payload_sha256'] != legacy_payload_digest(
        references, products_repr, saved.get('window_audit'), graph_repr
    ):
        raise ValueError('Saved construct products do not match their checksum')
    if (
        saved['identity'] == legacy_assembly_identity(
            args, ranked, options, context,
            dataset=dataset, references=references, policy_source=policy_source,
        )
        or saved['identity'] == legacy_assembly_identity(
            args, ranked, options, context,
            dataset=dataset, references=references, policy_source=policy_source,
            legacy_names=True,
        )
    ):
        products = from_native_repr(products_repr, list)
        if products and not any(p.antigen_sources for p in products):
            if modality == 'mrna':
                sequences = [a['aa'] for p in products for a in p.antigens]
            elif options.antigens_per_construct <= 1:
                sequences = [p.sequence for p in products]
            else:
                from .assembly_antigens import antigen_occurrences
                selected_names = {name for p in products for name in p.antigen_names}
                sequences = [
                    a.amino_acids
                    for a in antigen_occurrences(ranked, options, modality)
                    if a.name in selected_names
                ]
            if len(sequences) != len(set(sequences)):
                return None
        return products
    return None
