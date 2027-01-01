"""Retain actual modality products and their complete assembly inputs."""

from __future__ import annotations

from dataclasses import asdict
import json
from pathlib import Path
from typing import Any

import msgspec

from .construct_replay_legacy import (
    legacy_assembly_identity,
    legacy_design_digest,
    restore_legacy_contract_v1,
)
from .file_digest import msgpack_sha256
from .modalities import known_modalities
from .native_serialization import (
    WindowAuditArchive,
    _json_loads,
    from_native_repr,
    to_native_json,
    to_native_repr,
)

CONSTRUCT_REPLAY_CONTRACT = 2


def pipeline_native_dataset(args, variants, epitope_config, *, patient_background=None):
    """Capture original VCF/BAM evidence without requiring a pooling manifest."""
    from .direct_input import build_direct_input_provenance
    from .epitope_dataset import EpitopeDataset
    from .input_scope import (
        InputScope, normalize_alleles,
        combine_scopes, host_scope_from_args, load_reference_context,
    )
    from mhctools.cli import mhc_alleles_from_args

    genomes = {(v.genome.reference_name, getattr(v.genome, 'release', None)) for v in variants}
    reference, release = next(iter(genomes)) if len(genomes) == 1 else (None, None)
    scope = InputScope(
        patient_id=getattr(args, 'output_patient_id', None) or None,
        reference_assembly=reference,
        annotation='ensembl:' + str(release) if release is not None else None,
        mhc_alleles=normalize_alleles(mhc_alleles_from_args(args), 'Direct prediction'),
    )
    scope = combine_scopes(scope, host_scope_from_args(args), 'Direct prediction')
    from .patient_background import direct_rna_scope
    scope = combine_scopes(scope, direct_rna_scope(args, patient_background), 'Direct RNA')
    context = load_reference_context(getattr(args, 'reference_context', None))
    declarations = {'reference_context': context.to_dict()} if context is not None else {}
    provenance = build_direct_input_provenance(
        args,
        variants,
        scope=scope,
        report_declarations=declarations,
        default_empty_path='',
    )
    dataset = EpitopeDataset.from_predictions((), config=epitope_config)
    dataset.provenance = (provenance,)
    return dataset


def saved_modalities(dataset):
    from .selection_policy import modality_configuration
    record = dataset.selection.get('run_configuration') or {}
    assembly = dataset.selection.get('construct_assembly', dataset.selection.get('cta_assembly', {}))
    return {
        modality: {
            **record.get('configuration', {}).get(modality, {}),
            **modality_configuration(modality, record.get('effective_constructs', {}).get(modality, {})),
            **assembly.get(modality, {}).get('configuration', {}),
        }
        for modality in known_modalities()
    }


def capture_direct_sources(dataset, results, **property_options):
    """Keep every annotated direct source, including those with no predictions."""
    if 'gene_pathway_check' not in property_options:
        from .gene_pathway_check import GenePathwayCheck
        property_options['gene_pathway_check'] = GenePathwayCheck()
    dataset.direct_sources = [
        {'variant': to_native_json(result.variant), 'properties': properties}
        for result, properties in zip(results.isovar_results, results.variant_properties(**property_options))
    ]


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
    limit = (
        getattr(cli, 'max_sources', None)
        if 'max_sources' in explicit
        else dataset.selection.get('run_configuration', {}).get('effective_design', {}).get('max_ranked_sources')
    )
    vaccine = msgspec.to_builtins(vaccine_config_from_args(cli, merged_config=config))
    types = (
        getattr(cli, 'vaccine_type', None)
        if 'vaccine_type' in explicit
        else dataset.selection.get('run_configuration', {}).get('effective_design', {}).get('vaccine_types')
    )
    return canonical_digest(dict(
        vaccine_peptides=vaccine,
        modalities=modalities,
        max_ranked_sources=limit,
        vaccine_types=types,
        metadata={
            k: v for k, v in config.items()
            if k not in ('vaccine_peptides', *known_modalities())
        },
    ))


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
    path = (
        getattr(args, 'output_epitopes', None)
        or str(Path(getattr(args, 'output_dir', None) or '.') / 'assembly.tsv')
    )
    dataset.assembly_references = NativeReferences(path, dataset.native_references)
    state.construct_assembly = dataset.selection.setdefault(
        'construct_assembly', dataset.selection.pop('cta_assembly', {})
    )
    state.assembly_input_snapshot = None
    record = dataset.selection.get('run_configuration') or {}
    if (
        args is not None
        and 'max_sources' not in getattr(args, '_explicit_cli_args', ())
        and getattr(args, 'max_sources', None) is None
    ):
        args.max_sources = record.get('effective_design', {}).get(
            'max_ranked_sources', state.inherited_source_limit
        )
    inherited = state.inherited_modality_config or {}
    state.saved_modality_config = {
        modality: {**inherited.get(modality, {}), **values}
        for modality, values in saved_modalities(dataset).items()
    }
    state.construct_policy = json.loads(json.dumps(dict(
        epitopes=msgspec.to_builtins(dataset.config),
        vaccine_peptides=msgspec.to_builtins(vaccine_config),
        manufacturability=msgspec.to_builtins(manufacturability_config),
    ), allow_nan=False))
    return state


def _state_dataset(args, state):
    if state is not None and state.dataset is not None:
        return state.dataset
    return getattr(args, '_design_dataset', None) if args is not None else None


def _state_assembly_references(dataset):
    references = getattr(dataset, 'assembly_references', None)
    if references is not None:
        return references
    return getattr(dataset, '_assembly_references', None)


def _state_policy_source(args, state):
    if state is not None and state.construct_policy is not None:
        return state.construct_policy
    return getattr(args, '_construct_policy', {}) if args is not None else {}


def design_digest(args, value, *, state=None) -> str:
    """Compute canonical JSON SHA-256 digest for a native design definition."""
    references = _state_assembly_references(_state_dataset(args, state))
    return legacy_design_digest(references, value)


def normalize_assembly_configuration(options) -> dict[str, Any]:
    """Return a canonical builtin dict for construct assembly options."""
    from .antigen_allocation import AntigenAllocation
    from .junction_swap import MRNAJunctionOptimizationPolicy
    from .mrna_cds import MRNACDSOptimizationPolicy
    from .peptide_pools import PeptidePoolPolicy

    configuration = asdict(options)
    if 'pool_partition' in configuration:
        configuration['pool_partition'] = PeptidePoolPolicy.resolve(
            configuration.get('pool_partition')
        ).to_dict()
    if 'cds_optimization' in configuration:
        configuration['cds_optimization'] = MRNACDSOptimizationPolicy.resolve(
            configuration.get('cds_optimization')
        ).to_dict()
    if 'junction_optimization' in configuration:
        configuration['junction_optimization'] = MRNAJunctionOptimizationPolicy.resolve(
            configuration.get('junction_optimization')
        ).to_dict()
    if 'antigen_allocation' in configuration:
        configuration['antigen_allocation'] = AntigenAllocation.resolve(
            configuration.get('antigen_allocation')
        ).to_dict()
    return msgspec.to_builtins(configuration)


def payload_digest(references, products_repr, window_audit, graph_repr, *, memo=None) -> str:
    """Compute deterministic MessagePack SHA-256 checksum for saved products and graph."""
    walk_memo: dict[int, tuple[Any, Any]] = {} if memo is None else memo
    if references is not None:
        products_id = (
            references.source_identity(products_repr)
            if isinstance(products_repr, str)
            else references.source_identity_repr(products_repr, memo=walk_memo)
        )
        graph_id = (
            references.source_identity(graph_repr)
            if isinstance(graph_repr, str)
            else references.source_identity_repr(graph_repr, memo=walk_memo)
        )
    else:
        products_id = _json_loads(products_repr) if isinstance(products_repr, str) else products_repr
        graph_id = _json_loads(graph_repr) if isinstance(graph_repr, str) else graph_repr
    return msgpack_sha256((products_id, window_audit, graph_id))


class AssemblyInputSnapshot:
    """Modality-shared serialized snapshot of ranked assembly inputs.

    Serializes each ranked source and candidate ``VaccinePeptide`` into its
    native representation once, shares ``NativeReferences.source_identity_repr``
    memo tables across modalities (peptide, mRNA, DNA), and caches deterministic
    MessagePack input digests so multi-modality runs avoid repeating graph
    serialization and hashing.

    Parameters
    ----------
    ranked : sequence of tuple[Any, sequence[VaccinePeptide]]
        Ranked antigen sources and their candidate vaccine peptides.
    references : NativeReferences or None
        Active reference normalizer for portable genome checksums.
    """

    __slots__ = (
        'ranked',
        'references',
        'candidate_ids',
        'serialize_memo',
        'identity_walk_memo',
        '_source_reprs',
        '_candidate_reprs',
        '_inputs_repr_cache',
        '_inputs_digest_cache',
    )

    def __init__(self, ranked, references=None):
        self.ranked = ranked
        self.references = references
        self.candidate_ids = tuple(id(p) for _, peptides in ranked for p in peptides)
        self.serialize_memo: dict[int, tuple[Any, Any]] = {}
        self.identity_walk_memo: dict[int, tuple[Any, Any]] = {}
        self._source_reprs: dict[int, Any] = {}
        self._candidate_reprs: dict[int, dict[str, Any]] = {}
        self._inputs_repr_cache: dict[tuple[int, str, int], list[dict[str, Any]]] = {}
        self._inputs_digest_cache: dict[tuple[int, str, int], str] = {}

    def matches(self, ranked, references) -> bool:
        """Return True when *ranked* and *references* match this snapshot."""
        if self.ranked is not ranked or self.references is not references:
            return False
        current_ids = tuple(id(p) for _, peptides in ranked for p in peptides)
        return current_ids == self.candidate_ids

    def _serialize(self, value):
        return to_native_repr(value, _memo=self.serialize_memo, _strict_floats=True)

    def _source_repr(self, source):
        sid = id(source)
        if sid not in self._source_reprs:
            self._source_reprs[sid] = self._serialize(source)
        return self._source_reprs[sid]

    def _base_candidate_repr(self, peptide) -> dict[str, Any]:
        pid = id(peptide)
        cached = self._candidate_reprs.get(pid)
        if cached is not None:
            return cached
        entry: dict[str, Any] = {
            'antigen': self._serialize(peptide.antigen),
            'amino_acids': peptide.amino_acids,
            'mutation_fragment': self._serialize(peptide.mutant_protein_fragment),
            'epitopes': self._serialize(tuple(peptide.epitopes)),
            'target_epitope_score': self._serialize(peptide.target_epitope_score),
            'window_selection': self._serialize(peptide.window_selection_audit),
        }
        if peptide.shared_sequence_rna_support:
            entry['shared_sequence_rna_support'] = self._serialize(
                list(peptide.shared_sequence_rna_support)
            )
        self._candidate_reprs[pid] = entry
        return entry

    def _base_inputs_repr(
        self,
        candidates_per_slot: int,
        antigen_content: str,
        epitopes_per_antigen: int,
    ) -> list[dict[str, Any]]:
        key = (int(candidates_per_slot), str(antigen_content), int(epitopes_per_antigen))
        cached = self._inputs_repr_cache.get(key)
        if cached is not None:
            return cached

        from .vaccine_library import iter_named_antigens, top_target_epitopes

        names = {id(p): name for name, _, p in iter_named_antigens(self.ranked, candidates_per_slot)}

        def emitted_names(peptide) -> list[str]:
            name = names.get(id(peptide))
            if name is None:
                return []
            if antigen_content != 'minimal_epitope':
                return [name]
            targets = top_target_epitopes(peptide, n=epitopes_per_antigen)
            return [
                name + ('_epitope' if len(targets) == 1 else '_epitope%d' % (i + 1))
                for i in range(len(targets))
            ]

        inputs_repr = [
            {
                'source': self._source_repr(source),
                'candidates': [
                    {
                        'name': names.get(id(p)),
                        'emitted_antigen_names': emitted_names(p),
                        **self._base_candidate_repr(p),
                    }
                    for p in peptides
                ],
            }
            for source, peptides in self.ranked
        ]
        self._inputs_repr_cache[key] = inputs_repr
        return inputs_repr

    def inputs_identity_digest(
        self,
        candidates_per_slot: int,
        antigen_content: str,
        epitopes_per_antigen: int,
    ) -> str:
        """Return cached deterministic SHA-256 of the named assembly input graph."""
        key = (int(candidates_per_slot), str(antigen_content), int(epitopes_per_antigen))
        cached = self._inputs_digest_cache.get(key)
        if cached is not None:
            return cached
        inputs_repr = self._base_inputs_repr(
            candidates_per_slot, antigen_content, epitopes_per_antigen
        )
        identity_inputs = (
            self.references.source_identity_repr(inputs_repr, memo=self.identity_walk_memo)
            if self.references is not None
            else inputs_repr
        )
        digest = msgpack_sha256(identity_inputs)
        self._inputs_digest_cache[key] = digest
        return digest

    def assembly_identity(self, args, options, context=None, *, state=None) -> str:
        """Compute contract v2 assembly identity digest for *options* and *context*."""
        inputs_digest = self.inputs_identity_digest(
            options.candidates_per_slot,
            options.antigen_content,
            options.epitopes_per_antigen,
        )
        configuration = normalize_assembly_configuration(options)
        policy = dict(_state_policy_source(args, state) or {})
        dataset = _state_dataset(args, state)
        host_identity = (
            dataset.host_reference.identity
            if dataset is not None and dataset.host_reference is not None
            else None
        )
        return msgpack_sha256((
            CONSTRUCT_REPLAY_CONTRACT,
            inputs_digest,
            configuration,
            context,
            policy,
            host_identity,
        ))

    def build_modality_graph_repr(
        self,
        options,
        products,
        *,
        selection_audit=None,
    ) -> dict[str, Any]:
        """Build serialized source-graph payload for one modality without re-serializing inputs."""
        base_inputs = self._base_inputs_repr(
            options.candidates_per_slot,
            options.antigen_content,
            options.epitopes_per_antigen,
        )
        if any(p.antigen_sources for p in products):
            from .assembly_antigens import source_matches_candidate

            sources_by_key: dict[tuple[Any, Any], list[tuple[str, dict[str, Any]]]] = {}
            for product in products:
                for name, sources in product.antigen_sources.items():
                    for source in sources:
                        key = (source['source_identifier'], source['gene_name'])
                        sources_by_key.setdefault(key, []).append((name, source))

            linked_inputs: list[dict[str, Any]] = []
            for (_, peptides), row_repr in zip(self.ranked, base_inputs):
                linked_candidates: list[dict[str, Any]] = []
                for peptide, cand_repr in zip(peptides, row_repr['candidates']):
                    antigen = peptide.antigen
                    matched_sources = sources_by_key.get(
                        (antigen.source_identifier, antigen.gene_name)
                    )
                    if not matched_sources:
                        emitted: list[str] = []
                    else:
                        epitopes = tuple(peptide.epitopes)
                        sequence = peptide.amino_acids
                        prediction_ids = {e.prediction_group_source for e in epitopes}
                        input_ids = {
                            e.input_provenance.input_id for e in epitopes if e.input_provenance
                        }
                        emitted = sorted({
                            name
                            for name, source in matched_sources
                            if source_matches_candidate(
                                source, antigen, sequence, prediction_ids, input_ids
                            )
                        })
                    linked_candidates.append({**cand_repr, 'emitted_antigen_names': emitted})
                linked_inputs.append({'source': row_repr['source'], 'candidates': linked_candidates})
            inputs_repr = linked_inputs
        else:
            inputs_repr = base_inputs

        graph_repr: dict[str, Any] = {
            'inputs': inputs_repr,
            'products': {p.name: list(p.antigen_names) for p in products},
        }
        if selection_audit is not None:
            graph_repr['assembly_decisions'] = self._serialize(selection_audit)
        return graph_repr


def snapshot_for_run(args, ranked, *, state=None) -> AssemblyInputSnapshot:
    """Return the shared :class:`AssemblyInputSnapshot` cached on *state* (or build one)."""
    references = _state_assembly_references(_state_dataset(args, state))
    if state is not None:
        existing = state.assembly_input_snapshot
        if isinstance(existing, AssemblyInputSnapshot) and existing.matches(ranked, references):
            return existing
        snapshot = AssemblyInputSnapshot(ranked, references=references)
        state.assembly_input_snapshot = snapshot
        return snapshot
    return AssemblyInputSnapshot(ranked, references=references)


def _assembly_identity(
    args,
    ranked,
    options,
    context,
    *,
    legacy_names=False,
    source_graph=None,
    state=None,
) -> str:
    """Compute assembly identity digest (contract v2 by default; contract v1 when *legacy_names*)."""
    if legacy_names:
        dataset = _state_dataset(args, state)
        references = _state_assembly_references(dataset)
        return legacy_assembly_identity(
            args,
            ranked,
            options,
            context,
            dataset=dataset,
            references=references,
            policy_source=_state_policy_source(args, state),
            legacy_names=True,
        )
    return snapshot_for_run(args, ranked, state=state).assembly_identity(
        args, options, context, state=state
    )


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
    contract = saved['contract']
    dataset = _state_dataset(args, state)
    references = _state_assembly_references(dataset)
    if contract == 1:
        return restore_legacy_contract_v1(
            args,
            ranked,
            modality,
            options,
            context,
            saved,
            dataset=dataset,
            references=references,
            policy_source=_state_policy_source(args, state),
        )
    if contract != CONSTRUCT_REPLAY_CONTRACT:
        raise ValueError('Unsupported saved construct replay contract')

    products_repr = _json_loads(saved['products'])
    graph_repr = WindowAuditArchive.restore(_json_loads(saved['source_graph']))
    snapshot = snapshot_for_run(args, ranked, state=state)
    if saved['payload_sha256'] != payload_digest(
        references,
        products_repr,
        saved.get('window_audit'),
        graph_repr,
        memo=snapshot.identity_walk_memo,
    ):
        raise ValueError('Saved construct products do not match their checksum')
    if saved['identity'] == snapshot.assembly_identity(args, options, context, state=state):
        return from_native_repr(products_repr, list)
    return None


def record_products(
    args,
    ranked,
    modality,
    options,
    products,
    context=None,
    window_audit=None,
    selection_audit=None,
    *,
    state=None,
):
    """Record actual modality products and shared assembly inputs under contract v2."""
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
    snapshot = snapshot_for_run(args, ranked, state=state)
    payload_repr = to_native_repr(
        products, _memo=snapshot.serialize_memo, _strict_floats=True
    )
    payload = msgspec.json.encode(payload_repr).decode('utf-8')
    window_audit = json.loads(json.dumps(window_audit, allow_nan=False))
    identity = snapshot.assembly_identity(args, options, context, state=state)
    graph_repr = snapshot.build_modality_graph_repr(
        options, products, selection_audit=selection_audit
    )
    checksum = payload_digest(
        snapshot.references,
        payload_repr,
        window_audit,
        graph_repr,
        memo=snapshot.identity_walk_memo,
    )
    compact_graph_repr = WindowAuditArchive.compact_copy(graph_repr)
    graph = msgspec.json.encode(compact_graph_repr).decode('utf-8')
    assembly[modality] = dict(
        contract=CONSTRUCT_REPLAY_CONTRACT,
        identity=identity,
        configuration=configuration,
        products=payload,
        window_audit=window_audit,
        source_graph=graph,
        payload_sha256=checksum,
    )
