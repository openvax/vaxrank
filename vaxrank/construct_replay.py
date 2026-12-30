"""Retain actual modality products and their complete assembly inputs."""

from dataclasses import asdict, replace
import json
from pathlib import Path

import msgspec

from .modalities import known_modalities
from .native_serialization import (
    WindowAuditArchive,
    _json_loads,
    from_native_repr,
    to_native_json,
    to_native_repr,
)


def pipeline_native_dataset(args, variants, epitope_config, *, patient_background=None):
    """Capture original VCF/BAM evidence without requiring a pooling manifest."""
    from .direct_input import direct_input_paths, direct_content_identity
    from .epitope_dataset import EpitopeDataset
    from .input_scope import (
        InputProvenance, InputScope, normalize_alleles, scope_dict,
        combine_scopes, host_scope_from_args, load_reference_context,
    )
    from .selection_policy import canonical_digest
    from mhctools.cli import mhc_alleles_from_args

    paths = direct_input_paths(args)
    content_hash, hashes = direct_content_identity(args, variants)
    genomes = {(v.genome.reference_name, getattr(v.genome, 'release', None)) for v in variants}
    reference, release = next(iter(genomes)) if len(genomes) == 1 else (None, None)
    scope = InputScope(patient_id=getattr(args, 'output_patient_id', None) or None,
                       reference_assembly=reference,
                       annotation='ensembl:' + str(release) if release is not None else None,
                       mhc_alleles=normalize_alleles(mhc_alleles_from_args(args), 'Direct prediction'))
    scope = combine_scopes(scope, host_scope_from_args(args), 'Direct prediction')
    from .patient_background import direct_rna_scope
    scope = combine_scopes(scope, direct_rna_scope(args, patient_background), 'Direct RNA')
    context = load_reference_context(getattr(args, 'reference_context', None))
    declarations = dict(file_sha256=hashes)
    if context is not None:
        declarations['reference_context'] = context.to_dict()
    provenance = InputProvenance(
        input_id='vcf_bam:' + content_hash + ':' + canonical_digest(scope_dict(scope)),
        source_format='vcf_bam', path='; '.join(paths), content_sha256=content_hash,
        scope=scope, report_declarations=declarations)
    dataset = EpitopeDataset.from_predictions((), config=epitope_config)
    dataset.provenance = (provenance,)
    return dataset


def saved_modalities(dataset):
    from .selection_policy import modality_configuration
    record = dataset.selection.get('run_configuration') or {}
    assembly = dataset.selection.get('construct_assembly', dataset.selection.get('cta_assembly', {}))
    return {
        modality: {**record.get('configuration', {}).get(modality, {}),
                   **modality_configuration(modality, record.get('effective_constructs', {}).get(modality, {})),
                   **assembly.get(modality, {}).get('configuration', {})}
        for modality in known_modalities()}


def capture_direct_sources(dataset, results, **property_options):
    """Keep every annotated direct source, including those with no predictions."""
    if 'gene_pathway_check' not in property_options:
        from .gene_pathway_check import GenePathwayCheck
        property_options['gene_pathway_check'] = GenePathwayCheck()
    dataset.direct_sources = [
        {'variant': to_native_json(result.variant), 'properties': properties}
        for result, properties in zip(results.isovar_results, results.variant_properties(**property_options))]


def resolved_saved_design(args, config, dataset, *, state=None):
    """Compare saved defaults after explicit current YAML and CLI overrides."""
    from .config.loader import extract_construct_kwargs
    from .cli.vaccine_config_args import vaccine_config_from_args
    from .selection_policy import canonical_digest
    cli = (
        state.external_vaccine_overrides
        if state is not None and state.external_vaccine_overrides is not None
        else getattr(args, '_external_vaccine_args', args)
    )
    explicit = getattr(cli, '_explicit_cli_args', ())
    modalities = saved_modalities(dataset)
    for modality, values in modalities.items():
        values.update(extract_construct_kwargs(config, modality))
        for key in ('antigen_content', 'epitopes_per_antigen'):
            if key in explicit:
                values[key] = getattr(cli, key)
        for attribute in explicit:
            if attribute.startswith(modality + '_'):
                key = attribute[len(modality) + 1:]
                key = {'5p_utr': 'utr_5p', '3p_utr': 'utr_3p'}.get(key, key)
                if key in values:
                    values[key] = getattr(cli, attribute)
        if modality == 'peptide':
            from .spps_manufacturability import (
                apply_process_profile_overrides,
                extract_cli_process_profile_overrides,
            )
            cli_profile = (
                getattr(cli, 'peptide_process_profile', None)
                if 'peptide_process_profile' in explicit
                else None
            )
            cli_overrides = extract_cli_process_profile_overrides(
                cli, explicit_attrs=explicit
            )
            cli_max_fail = cli_overrides.pop('max_failure_probability', None)
            if cli_profile is not None or cli_overrides:
                base_prof = cli_profile if cli_profile is not None else values.get('process_profile')
                values['process_profile'] = apply_process_profile_overrides(
                    base_prof, **cli_overrides
                )
            if cli_max_fail is not None:
                values['max_failure_probability'] = cli_max_fail
            if (
                'peptide_manufacturability_rules' in explicit
                and getattr(cli, 'peptide_manufacturability_rules', None) is not None
            ):
                from .manufacturability import resolve_manufacturability_rules
                values['manufacturability_rules'] = list(
                    resolve_manufacturability_rules(getattr(cli, 'peptide_manufacturability_rules'))
                )
        if modality == 'mrna':
            if 'mrna_cds_synthesis_safe' in explicit and getattr(cli, 'mrna_cds_synthesis_safe', False):
                from .mrna_cds import MRNACDSOptimizationPolicy
                baseline = MRNACDSOptimizationPolicy().to_dict()
                preset = MRNACDSOptimizationPolicy.synthesis_safe().to_dict()
                cur = dict(values.get('cds_optimization') or {})
                for k, v in preset.items():
                    if k not in cur or cur[k] is None or cur[k] == baseline.get(k):
                        cur[k] = v
                values['cds_optimization'] = cur
            if 'mrna_codon_optimizer' in explicit and getattr(cli, 'mrna_codon_optimizer', None) is not None:
                cur = dict(values.get('cds_optimization') or {})
                cur['optimizer'] = getattr(cli, 'mrna_codon_optimizer')
                values['cds_optimization'] = cur
            if 'mrna_codonfm_model' in explicit and getattr(cli, 'mrna_codonfm_model', None) is not None:
                cur = dict(values.get('cds_optimization') or {})
                cur['codonfm_model'] = getattr(cli, 'mrna_codonfm_model')
                values['cds_optimization'] = cur
            if 'mrna_codonfm_mode' in explicit and getattr(cli, 'mrna_codonfm_mode', None) is not None:
                cur = dict(values.get('cds_optimization') or {})
                cur['codonfm_mode'] = getattr(cli, 'mrna_codonfm_mode')
                values['cds_optimization'] = cur
            if 'mrna_optimize_antigen_order' in explicit and getattr(cli, 'mrna_optimize_antigen_order', False):
                cur = dict(values.get('junction_optimization') or {})
                cur['optimize_order'] = True
                values['junction_optimization'] = cur
            if (
                'mrna_junction_cleavage_scoring' in explicit
                and getattr(cli, 'mrna_junction_cleavage_scoring', None) is not None
            ):
                cur = dict(values.get('junction_optimization') or {})
                cur['cleavage_scoring'] = getattr(cli, 'mrna_junction_cleavage_scoring')
                values['junction_optimization'] = cur
    limit = (getattr(cli, 'max_sources', None) if 'max_sources' in explicit
             else dataset.selection.get('run_configuration', {}).get('effective_design', {}).get('max_ranked_sources'))
    vaccine = msgspec.to_builtins(vaccine_config_from_args(cli, merged_config=config))
    types = (getattr(cli, 'vaccine_type', None) if 'vaccine_type' in explicit else
             dataset.selection.get('run_configuration', {}).get('effective_design', {}).get('vaccine_types'))
    return canonical_digest(dict(vaccine_peptides=vaccine, modalities=modalities, max_ranked_sources=limit,
                                 vaccine_types=types,
                                 metadata={k: v for k, v in config.items()
                                           if k not in ('vaccine_peptides', *known_modalities())}))


def initialize_construct_replay(
    args,
    dataset,
    vaccine_config,
    manufacturability_config=None,
    *,
    state=None,
):
    """Attach one native design to its writers, without acquiring evidence."""
    from .native_references import NativeReferences
    from .run_state import RunState

    if state is None:
        state = RunState()
    state.dataset = dataset
    path = (getattr(args, 'output_epitopes', None)
            or str(Path(getattr(args, 'output_dir', None) or '.') / 'assembly.tsv'))
    dataset.assembly_references = NativeReferences(path, dataset.native_references)
    state.construct_assembly = dataset.selection.setdefault(
        'construct_assembly', dataset.selection.pop('cta_assembly', {}))
    record = dataset.selection.get('run_configuration') or {}
    if (args is not None
            and 'max_sources' not in getattr(args, '_explicit_cli_args', ())
            and getattr(args, 'max_sources', None) is None):
        args.max_sources = record.get('effective_design', {}).get(
            'max_ranked_sources', state.inherited_source_limit)
    inherited = state.inherited_modality_config or {}
    state.saved_modality_config = {modality: {**inherited.get(modality, {}), **values}
                                   for modality, values in saved_modalities(dataset).items()}
    state.construct_policy = json.loads(json.dumps(dict(
        epitopes=msgspec.to_builtins(dataset.config),
        vaccine_peptides=msgspec.to_builtins(vaccine_config),
        manufacturability=msgspec.to_builtins(manufacturability_config)), allow_nan=False))
    return state


def _legacy_antigen_construct_name(
        source, antigen, *, include_source=False, alternate_index=0):
    """Pre-3.108.3 parenthesized antigen naming for historical replay verification."""
    from varcode import StructuralVariant, Variant

    if isinstance(source, StructuralVariant):
        category = 'SV ' + source.sv_type
    elif isinstance(source, Variant):
        if getattr(source, 'is_snv', False):
            category = 'SNV'
        elif (getattr(source, 'is_insertion', False)
              or getattr(source, 'is_deletion', False)
              or getattr(source, 'is_indel', False)):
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


def _legacy_iter_named_antigens(ranked_vaccine_peptides, candidates_per_slot=1):
    """Pre-3.108.3 naming iterator used solely to verify historical replay digests."""
    from varcode import StructuralVariant, Variant

    identities_per_gene = {}
    for source, peptides in ranked_vaccine_peptides:
        if not peptides:
            continue
        antigen = peptides[0].antigen
        gene = antigen.display_gene_name
        identity = (
            (antigen.kind, source.short_description) if isinstance(source, StructuralVariant) else (
                antigen.kind,
                source.contig,
                source.start,
                source.ref,
                source.alt,
            )
            if isinstance(source, Variant)
            else (antigen.kind, antigen.source_identifier, antigen.gene_id,
                  antigen.transcript_ids, antigen.protein_ids)
            if 'source_window' in peptides[0].window_selection_audit else antigen
        )
        identities_per_gene.setdefault(gene, set()).add(identity)
    ambiguous_genes = {
        gene for gene, identities in identities_per_gene.items()
        if len(identities) > 1
    }
    for source, peptides in ranked_vaccine_peptides:
        if not peptides:
            continue
        windows = (peptides if all('source_window' in p.window_selection_audit for p in peptides)
                   else peptides[:max(1, candidates_per_slot)])
        for idx, peptide in enumerate(windows):
            antigen = peptide.antigen
            gene = antigen.display_gene_name
            name = _legacy_antigen_construct_name(
                source,
                antigen,
                include_source=gene in ambiguous_genes,
                alternate_index=0 if 'source_window' in peptide.window_selection_audit else idx,
            )
            if 'source_window' in peptide.window_selection_audit:
                region = peptide.window_selection_audit['source_window']
                name += ' [window %d: %d-%d]' % (region['index'], region['start'] + 1, region['end'])
            yield name, antigen, peptide


def _source_graph(ranked, options, *, legacy_names=False):
    from .vaccine_library import iter_named_antigens, top_target_epitopes
    namer = _legacy_iter_named_antigens if legacy_names else iter_named_antigens
    names = {id(p): name for name, _, p in namer(ranked, options.candidates_per_slot)}
    def emitted_names(peptide):
        name = names.get(id(peptide))
        if name is None:
            return []
        if options.antigen_content != 'minimal_epitope':
            return [name]
        targets = top_target_epitopes(peptide, n=options.epitopes_per_antigen)
        return [name + ('_epitope' if len(targets) == 1 else '_epitope%d' % (i + 1))
                for i in range(len(targets))]
    return [dict(source=source, candidates=[dict(
        name=names.get(id(p)), antigen=p.antigen, amino_acids=p.amino_acids,
        emitted_antigen_names=emitted_names(p),
        mutation_fragment=p.mutant_protein_fragment,
        epitopes=tuple(p.epitopes), target_epitope_score=p.target_epitope_score,
        window_selection=p.window_selection_audit,
        **({'shared_sequence_rna_support': list(p.shared_sequence_rna_support)}
           if p.shared_sequence_rna_support else {})) for p in peptides])
        for source, peptides in ranked]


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


def _canonical_native(value, _memo=None):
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
                new_item = _canonical_native(item, _memo)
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
        # MHCtools 4.32 added four empty defaults to older predictions.
        # Ignore them only in replay digests. Keep the native record intact.
        value = value.copy()
        for key in ('software_version', 'model_name', 'weights_version', 'weights_sha256'):
            if value.get(key) == '':
                del value[key]
        mc = value.get('measurement_context')
        if value.get('peptide_input') is None and (mc is None or (isinstance(mc, dict) and '__class__' not in mc)):
            if memoize:
                _memo[id(original)] = (original, value)
            return value
    out_dict = None
    for key, item in value.items():
        if key == '__class__':
            continue
        if isinstance(item, (dict, list)):
            new_item = _canonical_native(item, _memo)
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


def _state_dataset(args, state):
    if state is not None and state.dataset is not None:
        return state.dataset
    return getattr(args, '_design_dataset', None) if args is not None else None


def _state_assembly_references(dataset):
    references = getattr(dataset, 'assembly_references', None)
    if references is not None:
        return references
    return getattr(dataset, '_assembly_references', None)


def design_digest(args, value, *, state=None):
    from .selection_policy import canonical_digest
    references = _state_assembly_references(_state_dataset(args, state))
    return canonical_digest(_canonical_native(references.source_identity_repr(to_native_repr(value))))


def _assembly_identity(args, ranked, options, context, *, legacy_names=False, source_graph=None, state=None):
    configuration = asdict(options)
    # The explicit auto spelling preserves the historical endpoint rule.
    # Adding that spelling must not force inference during native replay.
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
    graph = (
        [dict(source=row['source'], candidates=[dict(c) for c in row['candidates']]) for row in source_graph]
        if source_graph is not None
        else _source_graph(ranked, options, legacy_names=legacy_names)
    )
    # Explanatory metadata added in 3.47.24 is protected by the payload
    # checksum, but does not change assembly inputs or invalidate old designs.
    stripped_alternatives_cache = {}
    _ALT_EXCLUDED_KEYS = frozenset((
        'input_order', 'ordering_key', 'ranking_rules', 'selection_rank',
        'selected', 'decision_reason', 'parent_window',
    ))
    for source in graph:
        for candidate in source['candidates']:
            # Display coordinates and source-protein completeness provenance do
            # not change a recorded assembly decision. Non-default fields
            # remain protected by the payload checksum.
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
                audit = {key: value for key, value in audit.items() if key not in (
                    'decision', 'parent_window', 'preferred_length', 'limit')}
                if 'alternatives' in audit:
                    raw_alts = audit['alternatives']
                    cached_alts = stripped_alternatives_cache.get(id(raw_alts))
                    if cached_alts is not None and cached_alts[0] is raw_alts:
                        audit['alternatives'] = cached_alts[1]
                    else:
                        stripped = [
                            {key: value for key, value in item.items() if key not in _ALT_EXCLUDED_KEYS}
                            for item in raw_alts
                        ]
                        stripped_alternatives_cache[id(raw_alts)] = (raw_alts, stripped)
                        audit['alternatives'] = stripped
                candidate['window_selection'] = audit
    policy_source = (
        state.construct_policy
        if state is not None and state.construct_policy is not None
        else getattr(args, '_construct_policy', {})
    )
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
    # The LENS source gate was recorded as ``included_antigen_sources`` in
    # every design saved before it was renamed. Hash it under that spelling
    # so those designs keep their identity and replay offline.
    if 'included_lens_sources' in vaccine:
        vaccine['included_antigen_sources'] = vaccine.pop('included_lens_sources')
    if 'vaccine_peptides' in policy:
        policy['vaccine_peptides'] = vaccine
    epitopes = dict(policy.get('epitopes') or {})
    # Historical annotation-reference designs predate these explicit defaults.
    # Preserve their identity; a patient-background policy still changes it.
    if (epitopes.get('comparison_reference', 'annotation_reference') == 'annotation_reference'
            and epitopes.get('patient_background_baseline', 'focal') == 'focal'):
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
    dataset = _state_dataset(args, state)
    definition = (graph, configuration, context, policy)
    if dataset is not None and dataset.host_reference is not None:
        definition += (dataset.host_reference.identity,)
    return design_digest(args, definition, state=state)


def _payload_digest(args, products, window_audit, graph, *, state=None):
    from .selection_policy import canonical_digest
    references = _state_assembly_references(_state_dataset(args, state))
    walk_memo: dict = {}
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
    canon_memo: dict = {}
    return canonical_digest((
        _canonical_native(products_id, canon_memo),
        window_audit,
        _canonical_native(graph_id, canon_memo),
    ))


def restore_products(args, ranked, modality, options, context=None, *, state=None):
    """Reuse actual products only for identical sources, policy and settings."""
    assembly = (
        state.construct_assembly
        if state is not None
        else getattr(args, '_construct_assembly', None)
    )
    saved = assembly.get(modality) if assembly is not None else None
    # Earlier CTA snapshots lack the complete identity contract. Their settings
    # remain useful defaults, but cannot establish an identical modern assembly.
    if not saved or saved.get('contract') is None:
        return None
    if saved['contract'] != 1:
        raise ValueError('Unsupported saved construct replay contract')
    products_repr = _json_loads(saved['products'])
    graph_repr = WindowAuditArchive.restore(_json_loads(saved['source_graph']))
    if isinstance(products_repr, list):
        # Share identical window-selection alternatives lists decoded from inline
        # JSON across constructs and with graph_repr so downstream digests walk
        # and hash each unique list once.
        seen_alts: list = []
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
                matched = next((prev for prev in seen_alts if len(prev) == len(alts) and prev == alts), None)
                if matched is not None:
                    ws['alternatives'] = matched
                else:
                    seen_alts.append(alts)
    if saved['payload_sha256'] != _payload_digest(
            args, products_repr, saved.get('window_audit'), graph_repr, state=state):
        raise ValueError('Saved construct products do not match their checksum')
    if (
        saved['identity'] == _assembly_identity(args, ranked, options, context, state=state)
        or saved['identity'] == _assembly_identity(
            args, ranked, options, context, legacy_names=True, state=state)
    ):
        products = from_native_repr(products_repr, list)
        # Older snapshots can contain the duplicate-slot bug. Rebuild those
        # designs under the corrected policy, retaining their input evidence.
        # Unique historical products remain exactly replayable offline.
        if products and not any(p.antigen_sources for p in products):
            if modality == 'mrna':
                sequences = [a['aa'] for p in products for a in p.antigens]
            elif options.antigens_per_construct <= 1:
                sequences = [p.sequence for p in products]
            else:
                from .assembly_antigens import antigen_occurrences
                selected_names = {name for p in products for name in p.antigen_names}
                sequences = [a.amino_acids for a in antigen_occurrences(ranked, options, modality)
                             if a.name in selected_names]
            if len(sequences) != len(set(sequences)):
                return None
        return products
    return None


def record_products(args, ranked, modality, options, products, context=None, window_audit=None,
                    selection_audit=None, *, state=None):
    assembly = (
        state.construct_assembly
        if state is not None
        else getattr(args, '_construct_assembly', None)
    )
    if assembly is None:
        return
    from .selection_policy import modality_configuration
    configuration = modality_configuration(modality, asdict(options))
    configuration.update(context or {})
    serialize_memo: dict = {}
    payload_repr = to_native_repr(products, _memo=serialize_memo)
    payload = json.dumps(payload_repr, allow_nan=False)
    window_audit = json.loads(json.dumps(window_audit, allow_nan=False))
    inputs = _source_graph(ranked, options)
    # Compute assembly identity from the unmutated source graph before
    # emitted_antigen_names are rewritten below, avoiding a second graph build.
    identity = _assembly_identity(args, ranked, options, context, source_graph=inputs, state=state)
    if any(p.antigen_sources for p in products):
        from .assembly_antigens import source_matches_candidate
        # Pre-index product antigen sources by (source_identifier, gene_name)
        # so linking every ranked candidate is O(candidates) instead of
        # O(candidates * products * antigens).
        sources_by_key: dict[tuple, list[tuple[str, dict]]] = {}
        for product in products:
            for name, sources in product.antigen_sources.items():
                for source in sources:
                    key = (source['source_identifier'], source['gene_name'])
                    sources_by_key.setdefault(key, []).append((name, source))
        for row in inputs:
            for candidate in row['candidates']:
                antigen = candidate['antigen']
                matched_sources = sources_by_key.get((antigen.source_identifier, antigen.gene_name))
                if not matched_sources:
                    candidate['emitted_antigen_names'] = []
                    continue
                # Window refinement can crop a candidate and renumber its
                # alternates. Link by retained source/evidence identities and
                # exact contained sequence, not the mutable display label.
                epitopes = candidate['epitopes']
                sequence = candidate['amino_acids']
                prediction_ids = {e.prediction_group_source for e in epitopes}
                input_ids = {e.input_provenance.input_id for e in epitopes if e.input_provenance}
                candidate['emitted_antigen_names'] = sorted({
                    name
                    for name, source in matched_sources
                    if source_matches_candidate(source, antigen, sequence, prediction_ids, input_ids)
                })
    graph_obj = dict(
        inputs=inputs,
        products={p.name: list(p.antigen_names) for p in products})
    if selection_audit is not None:
        graph_obj['assembly_decisions'] = selection_audit
    graph_repr = to_native_repr(graph_obj, _memo=serialize_memo)
    payload_sha256 = _payload_digest(
        args, payload_repr, window_audit, graph_repr, state=state
    )
    compact_graph_repr = WindowAuditArchive.compact_copy(graph_repr)
    graph = json.dumps(compact_graph_repr, allow_nan=False)
    assembly[modality] = dict(
        contract=1, identity=identity,
        configuration=configuration, products=payload, window_audit=window_audit,
        source_graph=graph, payload_sha256=payload_sha256)
