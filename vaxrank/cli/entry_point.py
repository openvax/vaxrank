# PYTHON_ARGCOMPLETE_OK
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



from concurrent.futures import Future, ThreadPoolExecutor
from functools import partial
from contextlib import ExitStack, contextmanager, nullcontext
from importlib import import_module
import json
import logging
import logging.config
import os
import sys
import threading

from ..config.defaults import PRIMARY_OUTPUT_FLAGS as _PRIMARY_OUTPUT_FLAGS
from ..modalities import known_modalities, resolve_vaccine_types
from ..run_state import RunState
from .discoverability import (
    format_outputs_block,
    print_bare_summary,
    resolve_command_line,
    written_outputs,
)
from .epitope_config_args import epitope_config_from_args, has_epitope_config_overrides
from .errors import exit_with_user_error, user_error_types
from .vaccine_config_args import (
    manufacturability_config_from_args,
    vaccine_config_from_args,
)

_UNSET = object()
_LAZY_ORIGINALS: dict[str, object] = {}
_LAZY_IMPORTS = {
    "serializable": ("serializable", None),
    "VariantCollection": ("varcode", "VariantCollection"),
    "variant_collection_from_args": ("varcode.cli", "variant_collection_from_args"),
    "isovar_results_to_dataframe": ("isovar", "isovar_results_to_dataframe"),
    "run_isovar": ("isovar", "run_isovar"),
    "protein_sequence_creator_from_args": ("isovar.cli", "protein_sequence_creator_from_args"),
    "read_collector_from_args": ("isovar.cli", "read_collector_from_args"),
    "alignment_file_from_args": ("isovar.cli.rna_args", "alignment_file_from_args"),
    "filter_threshold_dict_from_args": ("isovar.cli.filter_args", "filter_threshold_dict_from_args"),
    "germline_variants_from_args": ("isovar.cli.validation", "germline_variants_from_args"),
    "phasing_parameters_from_args": ("isovar.cli", "phasing_parameters_from_args"),
    "mhc_alleles_from_args": ("mhctools.cli", "mhc_alleles_from_args"),
    "mhc_binding_predictor_from_args": ("mhctools.cli", "mhc_binding_predictor_from_args"),
    "parse_vaxrank_args": (".arg_parser", "parse_vaxrank_args"),
    "check_args": (".arg_parser", "check_args"),
    "require_annotations_for_template_reports": (
        ".arg_parser",
        "require_annotations_for_template_reports",
    ),
    "load_vaxrank_config": ("..config", "load_vaxrank_config"),
    "validate_allele_arguments": ("..allele_validation", "validate_allele_arguments"),
    "run_vaxrank": ("..core_logic", "run_vaxrank"),
    "ensure_parent_dir": ("..epitope_io", "ensure_parent_dir"),
    "save_predictions": ("..epitope_io", "save_predictions"),
    "write_neoepitope_report": ("..epitope_io", "write_neoepitope_report"),
    "make_ascii_report": ("..report", "make_ascii_report"),
    "make_html_report": ("..report", "make_html_report"),
    "make_pdf_report": ("..report", "make_pdf_report"),
    "make_csv_report": ("..report", "make_csv_report"),
    "make_minimal_neoepitope_report": ("..report", "make_minimal_neoepitope_report"),
    "TemplateDataCreator": ("..report", "TemplateDataCreator"),
    "run_provenance_arguments": ("..report_display", "run_provenance_arguments"),
    "RNAConstructConfig": ("..mrna", "RNAConstructConfig"),
    "assemble_mrna_constructs": ("..mrna", "assemble_mrna_constructs"),
    "write_mrna_outputs": ("..mrna", "write_mrna_outputs"),
    "PeptideConstructConfig": ("..peptide", "PeptideConstructConfig"),
    "assemble_peptide_constructs": ("..peptide", "assemble_peptide_constructs"),
    "write_peptide_outputs": ("..peptide", "write_peptide_outputs"),
    "normalize_json_value": ("..proteome", "normalize_json_value"),
    "extract_dna_vaf_by_variant": ("..vaf", "extract_dna_vaf_by_variant"),
    "extract_dna_allele_depths_by_variant": ("..vaf", "extract_dna_allele_depths_by_variant"),
    "filter_unannotatable_variants": ("..direct_input", "filter_unannotatable_variants"),
    "maybe_combine_cis_snvs": ("..direct_input", "maybe_combine_cis_snvs"),
    "run_direct_variants": ("..direct_input", "run_direct_variants"),
    "_dna_only_isovar_results": ("..direct_input", "dna_only_isovar_results"),
}


def _resolve_upstream(name):
    module_name, attr_name = _LAZY_IMPORTS[name]
    mod = import_module(module_name, package=__package__)
    return mod if attr_name is None else getattr(mod, attr_name)


def _lazy(name):
    """Resolve a lazily imported symbol without leaking monkeypatches across calls.

    Explicit overrides placed directly on this module (such as
    ``monkeypatch.setattr(entry_point, name, fake)``) take precedence over the
    upstream module attribute. When ``monkeypatch`` later restores the original
    symbol onto ``entry_point`` during teardown, the restored value matches the
    upstream default recorded by ``__getattr__``, so subsequent patches on the
    upstream module (``monkeypatch.setattr(varcode.cli, name, fake)``) continue
    to take effect cleanly.
    """
    upstream = _resolve_upstream(name)
    local = globals().get(name, _UNSET)
    if local is _UNSET or local is _LAZY_ORIGINALS.get(name, _UNSET):
        return upstream
    return local


def __getattr__(name):
    if name in _LAZY_IMPORTS:
        value = _resolve_upstream(name)
        _LAZY_ORIGINALS.setdefault(name, value)
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")

logger = logging.getLogger(__name__)


def serialize_json_nan_tolerant(obj):
    """Serialize ``obj`` to strict JSON, rendering NaN/Inf as ``null``.

    Producers should already coerce non-finite floats to None. This writer
    also normalizes them so one bad float cannot lose the report (#289).
    """
    return json.dumps(_lazy("normalize_json_value")(obj), allow_nan=False)


def annotate_predictions_with_processing(ranked_vaccine_peptides,
                                         lens_epitopes,
                                         human_only=False,
                                         threshold=0.5, *, runtime_status=None):
    """Run pepsickle credibility tagging across all CandidateEpitope records.
    Pulls them from BOTH the ranked-vaccine-peptides intermediate
    (one VP per variant; each VP has its own epitopes) AND the
    LENS/pVACseq epitopes list (which is the union).

    The result is a map of ``ProcessingPrediction`` records keyed by
    ``(peptide, source, peptide_offset, predictor_name)``; report writers join in at
    render time. CandidateEpitope objects are not mutated.

    Dedup strategy: identity (``id()``) wins when the two paths share
    the same Python object, but external-input loaders may produce
    distinct CandidateEpitope objects with the same content. To stay correct
    in both cases, we *also* dedup on
    ``(peptide_sequence, source_sequence, offset)`` so an CandidateEpitope
    reachable as two distinct objects with the same semantic
    identity still gets annotated only once.
    """
    from ..processing import annotate_processing
    all_epitopes = []
    seen_ids = set()
    seen_keys = set()

    def _key(e):
        return (
            e.sequence or '',
            e.source_sequence or '',
            e.offset or 0,
        )

    def _maybe_add(e):
        eid = id(e)
        if eid in seen_ids:
            return
        seen_ids.add(eid)
        if not e.sequence:
            all_epitopes.append(e)
            return
        k = _key(e)
        if k in seen_keys:
            return
        seen_keys.add(k)
        all_epitopes.append(e)

    for _, peptides in (ranked_vaccine_peptides or []):
        for vp in peptides or []:
            for e in (getattr(vp, 'target_epitopes', None) or []):
                _maybe_add(e)
    for e in (lens_epitopes or []):
        _maybe_add(e)
    if not all_epitopes:
        return 0, {}
    return annotate_processing(
        all_epitopes, human_only=human_only, threshold=threshold, runtime_status=runtime_status)


def coalesce_config_value(args, cli_attr, config_kwargs, config_key):
    """Resolve a single construct knob across CLI flag, YAML config,
    and built-in default. Precedence (highest first):

      1. CLI flag was explicitly passed, even if equal to its default.
         Library-created namespaces retain value-comparison fallback.
      2. YAML config has a value for the key.
      3. Built-in default (the parser default; what ``args.X``
         already holds).

    Lets a YAML ``vaccine_constructs.peptide.linker: AAY`` take
    effect when the user runs ``vaxrank --config ...`` without
    repeating ``--peptide-linker AAY`` on the CLI, while still
    allowing the CLI to override the YAML.
    """
    cli_val = getattr(args, cli_attr, None)
    parser_defaults = getattr(args, '_parser_defaults', None) or {}
    cli_default = parser_defaults.get(cli_attr, cli_val)
    if cli_attr in getattr(args, '_explicit_cli_args', ()) or cli_val != cli_default:
        return cli_val   # user supplied; CLI wins
    if config_key in config_kwargs:
        return config_kwargs[config_key]
    return cli_val       # built-in default


def construct_config_for_modality(args, modality, *, state=None):
    """Return ``extract_construct_kwargs(merged_config, modality)``
    or ``{}`` if the YAML config can't be loaded (e.g. tests that
    bypass the CLI and don't supply a --config attribute, or a path
    that doesn't exist). Matches the ``epitope_config_from_args_safe``
    pattern used elsewhere.

    We deliberately catch ONLY the I/O / shape errors that mean
    "no config to load." ``msgspec.ValidationError`` (raised when a
    config file *does* exist but has typos / wrong types) is allowed
    to propagate — those are user mistakes that should fail loudly at
    the CLI surface, not be swallowed into a silent ``{}``.
    """
    try:
        from ..config.loader import load_vaxrank_config, extract_construct_kwargs
        merged = load_vaxrank_config(args, state=state)
        saved_map = (
            state.saved_modality_config
            if state is not None
            else getattr(args, '_saved_modality_config', {})
        )
        saved = (saved_map or {}).get(modality, {})
        result = {**saved, **extract_construct_kwargs(merged, modality)}
        from .vaccine_config_args import antigen_allocation_from_args
        result['antigen_allocation'] = antigen_allocation_from_args(args, result.get('antigen_allocation'))
        return result
    except (FileNotFoundError, OSError, AttributeError) as e:
        logger.debug(
            "vaccine_constructs config not loaded for %s (%s); "
            "using CLI defaults only.", modality, e)
        return {}


def vaccine_target_dir(output_dir, vaccine_type, all_active_types):
    """Where this writer should put its files.

    Single-mode runs (one type) write directly into ``output_dir``.
    Multi-mode runs (2+ types) get per-modality subdirs so peptide
    and mRNA outputs don't collide on filenames like ``manifest.json``.
    """
    if not output_dir:
        return None
    if len(all_active_types) > 1:
        return os.path.join(output_dir, vaccine_type)
    return output_dir


def emit_external_neoepitope_report(
        args, report_df, epitopes, epitope_config, *, state=None, report_pool=None):
    """Update evidence on the caller thread, then write the per-allele table.

    With a pool, the returned future supplies the prediction keys needed for
    a rank-limited native export. The caller must wait before subsetting it.
    """
    dataset = report_df.attrs.get('epitope_dataset') if report_df is not None else None
    if dataset is not None:
        epitope_config = dataset.config
    design_dataset = (
        state.dataset
        if state is not None and state.dataset is not None
        else getattr(args, '_design_dataset', None)
    )
    if design_dataset is not None and design_dataset is dataset:
        design_dataset.epitopes = tuple(epitopes)
    elif getattr(args, 'output_epitopes', ''):
        _lazy("save_predictions")(epitopes, args.output_epitopes, dataset=dataset)
    if report_df is None:
        return
    write_table = partial(
        _lazy("write_neoepitope_report"),
        report_df=report_df,
        max_rank=getattr(args, 'output_epitopes_max_rank', None),
        epitopes=tuple(epitopes) if report_pool is not None else epitopes,
        excel_report_path=getattr(args, 'output_neoepitope_report', '') or None,
        csv_report_path=None,
        epitope_config=epitope_config,
    )
    if report_pool is not None and getattr(args, 'output_neoepitope_report', ''):
        return report_pool.submit(write_table)
    return write_table()


def _resolve_axis(args, per_type_attr, shared_attr, fallback):
    """Resolve a shared antigen-design axis with per-type override.

    Resolution: per-type explicit > shared > fallback. Per-type and
    shared values of None mean "unset" (defer to the next layer).
    """
    per = getattr(args, per_type_attr, None)
    if per is not None:
        return per
    shared = getattr(args, shared_attr, None)
    if shared is not None:
        return shared
    return fallback


def _peptide_construct_options(args, *, state=None):
    """Resolve one set of peptide settings for assembly and its reports."""
    # YAML overrides for any knob not explicitly passed on the CLI.
    yaml_kwargs = construct_config_for_modality(args, 'peptide', state=state)

    def cfg(cli_attr, yaml_key):
        return coalesce_config_value(args, cli_attr, yaml_kwargs, yaml_key)

    # Resolve the orthogonal antigen-design axes once at input time (#1167):
    # explicit CLI antigen_content > explicit CLI --peptide-mode >
    # YAML peptide.antigen_content > YAML peptide.mode shorthand >
    # YAML vaccine_peptides.antigen_content > built-in default.
    explicit_cli = set(getattr(args, '_explicit_cli_args', ()))
    parser_defaults = getattr(args, '_parser_defaults', None) or {}
    cli_content = _resolve_axis(
        args, 'peptide_antigen_content', 'antigen_content', None)
    cli_mode = getattr(args, 'peptide_mode', None)
    cli_mode_explicit = (
        'peptide_mode' in explicit_cli
        or (cli_mode is not None and cli_mode != parser_defaults.get('peptide_mode', 'slp'))
    )
    yaml_mode = yaml_kwargs.get('mode')
    yaml_content = yaml_kwargs.get('antigen_content')
    peptide_section_content = None
    mfg_kwargs = {}
    try:
        from ..config.loader import (
            extract_manufacturability_config_kwargs,
            load_vaxrank_config,
        )
        merged_cfg = load_vaxrank_config(args, state=state)
        mfg_kwargs = extract_manufacturability_config_kwargs(merged_cfg)
        peptide_section = merged_cfg.get('peptide')
        if isinstance(peptide_section, dict) and peptide_section.get('antigen_content') is not None:
            peptide_section_content = peptide_section['antigen_content']
    except (FileNotFoundError, OSError, AttributeError):
        pass

    resolved_mode = cli_mode if cli_mode_explicit else (yaml_mode or "")
    if cli_content is not None:
        antigen_content = cli_content
    elif cli_mode_explicit and cli_mode:
        antigen_content = ""
    elif peptide_section_content is not None:
        antigen_content = peptide_section_content
    elif yaml_mode is not None and str(yaml_mode).lower() != 'slp':
        antigen_content = ""
    elif yaml_content is not None:
        antigen_content = yaml_content
    else:
        antigen_content = ""

    epitopes_per_antigen = _resolve_axis(
        args, 'peptide_epitopes_per_antigen', 'epitopes_per_antigen', None)
    if epitopes_per_antigen is None:
        epitopes_per_antigen = yaml_kwargs.get('epitopes_per_antigen', 1)
    num_pools = cfg('peptide_num_pools', 'num_pools')
    if num_pools is None:
        num_pools = 1
    from ..spps_manufacturability import (
        apply_process_profile_overrides,
        extract_cli_process_profile_overrides,
    )
    cli_process_profile = getattr(args, 'peptide_process_profile', None)
    base_process_profile = (
        cli_process_profile
        if cli_process_profile is not None
        else mfg_kwargs.get('process_profile')
    )
    cli_profile_overrides = extract_cli_process_profile_overrides(args)
    cli_max_fail = cli_profile_overrides.pop('max_failure_probability', None)
    process_profile = apply_process_profile_overrides(
        base_process_profile,
        **cli_profile_overrides,
    )
    max_failure_probability = (
        cli_max_fail
        if cli_max_fail is not None
        else mfg_kwargs.get('max_failure_probability')
    )
    config_kwargs = dict(
        mode=resolved_mode,
        antigen_content=antigen_content,
        linker=cfg('peptide_linker', 'linker'),
        min_antigen_length_aa=cfg(
            'peptide_min_antigen_length_aa', 'min_antigen_length_aa'),
        max_antigen_length_aa=cfg(
            'peptide_max_antigen_length_aa', 'max_antigen_length_aa'),
        antigens_per_construct=cfg(
            'peptide_antigens_per_construct', 'antigens_per_construct'),
        max_constructs=cfg('peptide_max_constructs', 'max_constructs'),
        candidates_per_slot=cfg(
            'peptide_candidates_per_slot', 'candidates_per_slot'),
        n_terminal_acetylation=cfg(
            'peptide_n_terminal_acetyl', 'n_terminal_acetyl'),
        c_terminal_amidation=cfg(
            'peptide_c_terminal_amide', 'c_terminal_amide'),
        scale_mg=cfg('peptide_scale_mg', 'scale_mg'),
        purity_percent=cfg('peptide_purity_percent', 'purity_percent'),
        counterion=cfg('peptide_counterion', 'counterion'),
        num_pools=num_pools,
        pool_partition=yaml_kwargs.get('pool_partition'),
        epitopes_per_antigen=epitopes_per_antigen,
        window_selection=yaml_kwargs.get('window_selection'),
        antigen_allocation=yaml_kwargs.get('antigen_allocation'),
        process_profile=process_profile,
        max_failure_probability=max_failure_probability,
    )
    return _lazy("PeptideConstructConfig")(**config_kwargs)


def _emit_peptide_constructs(args, ranked, target_dir, *, state=None):
    """Build + write peptide-vaccine constructs. Modality-specific."""
    peptide_options = _peptide_construct_options(args, state=state)
    from ..selection_policy import record_construct_configuration
    record_construct_configuration(args, 'peptide', peptide_options, state=state)
    # Coverage-aware antigen selection (#269): when patient alleles
    # are known, the selector reorders ``ranked`` greedily by
    # coverage tier before bin-packing. No-op when alleles aren't
    # available (e.g. external arg parser without
    # ``--mhc-alleles`` and no LENS-inferred set).
    target_alleles = resolve_target_alleles(args, state=state)
    window_audit = []
    from ..input_scope import normalize_alleles
    context = dict(target_alleles=list(normalize_alleles(target_alleles, 'Assembly genotype'))
                   if target_alleles else [])
    from ..construct_replay import restore_products, record_products
    constructs = restore_products(args, ranked, 'peptide', peptide_options, context, state=state)
    selection_audit = {}
    if constructs is None:
        dataset = (
            state.dataset
            if state is not None and state.dataset is not None
            else getattr(args, '_design_dataset', None)
        )
        constructs = _lazy("assemble_peptide_constructs")(
            ranked, options=peptide_options, target_alleles=target_alleles,
            source_evidence=dataset.selection.get('source_evidence') if dataset else None,
            **({'selection_audit': selection_audit} if dataset is not None else {}),
            **({'window_audit': window_audit} if peptide_options.window_selection else {}))
        record_products(args, ranked, 'peptide', peptide_options, constructs, context,
                        window_audit=window_audit, selection_audit=selection_audit, state=state)
    else:
        assembly = (
            state.construct_assembly
            if state is not None
            else getattr(args, '_construct_assembly', None)
        )
        window_audit = (assembly or {}).get('peptide', {}).get('window_audit') or []
    # Canonical filenames inside the per-modality target directory:
    # vaccine.fasta + manifest.json + order_form.csv. Single-mode
    # runs land directly in args.output_dir; multi-mode runs land in
    # args.output_dir/peptide/.
    os.makedirs(target_dir, exist_ok=True)
    if peptide_options.window_selection is not None:
        with open(os.path.join(target_dir, 'window_selection.json'), 'w') as stream:
            json.dump(window_audit, stream, indent=2, allow_nan=False)
    fasta_path = os.path.join(target_dir, 'vaccine.fasta')
    manifest_path = os.path.join(target_dir, 'manifest.json')
    order_form_path = os.path.join(target_dir, 'order_form.csv')
    _lazy("write_peptide_outputs")(
        constructs,
        fasta_path=fasta_path,
        manifest_path=manifest_path,
        order_form_path=order_form_path,
        options=peptide_options,
    )
    logger.info(
        "Wrote %d peptide construct(s) to %s",
        len(constructs), target_dir)
    return constructs


_MISSING_SENTINEL = object()


_ARG_GROUPS = (
    ("Inputs", (
        'vcf', 'bam', 'normal_bam', 'normal_cram_reference', 'sample_manifest', 'fusions', 'min_fusion_reads', 'fusion_padding',
        'external_input', 'input_manifest', 'input_isovar', 'input_antigens',
        'external_policy', 'external_prediction_prefix', 'external_peptide_only',
        'gene_expression', 'cancer_type', 'reference_fallback', 'fallback_min_alt_reads', 'min_proxy_expression_tpm', 'min_flank_aa',
        'ensembl_release', 'genome', 'tumor_sample_name',
        'input_json_file', 'selection_overrides',
    )),
    ("MHC", (
        'mhc_predictor', 'mhc_alleles', 'mhc_alleles_file',
        'mhc_peptide_lengths', 'mhc_allele_status', 'mhc_loh_alleles',
        'clonality_input', 'cn_segments', 'tumor_purity',
        'purity_evidence', 'purity_aliquot_id', 'allow_rna_purity_proxy',
        'clonality_mode',
        'detect_apm_variants',
    )),
    ("Reference comparisons", (
        'comparison_reference', 'patient_background_baseline', 'patient_background_pairs',
        'rna_sample_id', 'rna_source',
    )),
    ("Vaccine design", (
        'vaccine_type', 'vaccine_peptide_length',
        'padding_around_mutation', 'antigen_content',
        'epitopes_per_antigen', 'max_sources',
    )),
    ("Peptide", (
        'peptide_mode', 'peptide_linker',
        'peptide_min_antigen_length_aa', 'peptide_max_antigen_length_aa',
        'peptide_antigens_per_construct', 'peptide_max_constructs',
        'peptide_candidates_per_slot', 'peptide_n_terminal_acetyl',
        'peptide_c_terminal_amide', 'peptide_scale_mg',
        'peptide_purity_percent', 'peptide_counterion',
        'peptide_num_pools', 'peptide_process_profile',
        'peptide_synthesis_mode', 'peptide_resin', 'peptide_coupling',
        'peptide_formulation', 'peptide_pseudoprolines',
        'peptide_backbone_asp_protection', 'peptide_his_boc',
        'peptide_max_failure_probability', 'peptide_manufacturability_rules',
        'peptide_antigen_content', 'peptide_epitopes_per_antigen',
    )),
    ("mRNA", (
        'mrna_signal_peptide', 'mrna_linker', 'mrna_include_mitd',
        'mrna_mitd', 'mrna_5p_utr', 'mrna_3p_utr',
        'mrna_min_antigen_length_aa', 'mrna_max_antigen_length_aa',
        'mrna_antigens_per_construct', 'mrna_max_constructs',
        'mrna_candidates_per_slot', 'mrna_max_length_nt',
        'mrna_codon_species', 'mrna_codon_method',
        'mrna_cds_synthesis_safe', 'mrna_codon_optimizer',
        'mrna_codonfm_model', 'mrna_codonfm_mode',
        'mrna_optimize_linkers', 'mrna_optimize_antigen_order',
        'mrna_junction_cleavage_scoring', 'mrna_junction_candidates',
        'mrna_junction_predictor', 'mrna_junction_alleles',
        'mrna_junction_predictor_path', 'mrna_junction_predictor_models_path',
        'mrna_junction_rank_strong', 'mrna_junction_rank_mild', 'mrna_junction_rank_kind',
        'mrna_poly_a_length', 'mrna_poly_a_segmented',
        'mrna_poly_a_first_segment', 'mrna_poly_a_segment_linker',
        'mrna_csv_full_rows', 'mrna_antigen_content',
        'mrna_epitopes_per_antigen',
    )),
    ("Processing-aware annotation", (
        'processing_aware_annotation', 'pepsickle_human_only',
        'pepsickle_threshold',
    )),
    ("Outputs", (
        'output_dir', 'output_policy_dir', 'output_csv', 'output_xlsx_report',
        'output_ascii_report', 'output_html_report',
        'output_pdf_report', 'output_neoepitope_report',
        'output_tumor_board_dossier', 'interactive_review_html',
        'output_json_file', 'output_passing_variants_csv',
        'output_isovar_csv', 'output_rna_candidates',
        'output_effects_json', 'output_phase_refined_effects_json',
        'output_topiary_tsv',
        'output_epitopes',
        'output_patient_id', 'output_reviewed_by',
        'output_final_review', 'pdf_backend', 'log_path',
    )),
    ("Reports", (
        'manufacturability', 'wt_epitopes',
    )),
    ("Config", (
        'config', 'config_set_overrides', 'config_expr_overrides',
    )),
)

# Cached lookup for the section -> keys mapping. Built once at module
# import; the per-section "(N defaults hidden)" footer in
# ``log_args_summary`` reads from here instead of rebuilding the
# dict on every call.
_ARG_GROUPS_BY_NAME = dict(_ARG_GROUPS)


def log_args_summary(args):
    """Pretty-print the resolved args. Replaces ``logger.info(args)``
    which was a single flat ``Namespace(...)`` dump that scrolled past
    100 keys without grouping. We log:

    * Section header per :data:`_ARG_GROUPS` group (only sections
      with at least one set value).
    * Within each section: ``key = value`` rows for keys whose value
      differs from the parser default. The parser-defaults snapshot
      in ``args._parser_defaults`` lets us hide everything boring.
    * A single ``(N defaults hidden — pass --verbose to see all)``
      footer per section so the user knows the noise is suppressed,
      not lost.

    With ``--verbose``, every public key prints (including defaults). Resolved
    provenance such as LENS-inferred MHC alleles is surfaced separately. Other
    underscore-prefixed runtime state remains internal even in verbose mode.
    """
    parser_defaults = getattr(args, '_parser_defaults', None) or {}
    namespace = vars(args).copy()
    namespace.pop('_parser_defaults', None)
    namespace.pop('rna_sample', None)

    verbose = bool(getattr(args, 'verbose', False))

    grouped: dict[str, list[tuple[str, object, bool]]] = {}
    consumed: set[str] = set()
    for section_name, keys in _ARG_GROUPS:
        rows = []
        for k in keys:
            if k not in namespace:
                continue
            consumed.add(k)
            v = namespace[k]
            default = parser_defaults.get(k, _MISSING_SENTINEL)
            is_default = (default is not _MISSING_SENTINEL and v == default)
            if is_default and not verbose:
                continue
            rows.append((k, v, is_default))
        if rows:
            grouped[section_name] = rows
    # Anything not claimed by a known section goes under "Other".
    other_rows = []
    for k, v in sorted(namespace.items()):
        if k in consumed or k.startswith('_'):
            continue
        default = parser_defaults.get(k, _MISSING_SENTINEL)
        is_default = (default is not _MISSING_SENTINEL and v == default)
        if is_default and not verbose:
            continue
        other_rows.append((k, v, is_default))
    if other_rows:
        grouped['Other'] = other_rows

    provenance_rows = sorted(_lazy("run_provenance_arguments")(vars(args)).items())

    lines = ["Vaxrank run configuration:"]
    for section, rows in grouped.items():
        lines.append("  [%s]" % section)
        for k, v, is_default in rows:
            marker = " (default)" if is_default and verbose else ""
            lines.append("    %-32s = %r%s" % (k, v, marker))
        if not verbose:
            hidden = sum(
                1 for kk in _ARG_GROUPS_BY_NAME.get(section, ())
                if kk in namespace
                and namespace[kk] == parser_defaults.get(kk, _MISSING_SENTINEL)
            )
            if hidden:
                lines.append(
                    "    (%d default(s) hidden — pass --verbose for all)"
                    % hidden)
    if provenance_rows:
        lines.append("  [resolved provenance]")
        for k, v in provenance_rows:
            lines.append("    %-32s = %r" % (k, v))
    logger.info("\n".join(lines))


def resolve_target_alleles(args, *, state=None):
    """Return the list of active (non-masked) patient MHC alleles for
    coverage-aware antigen selection, SLP pool partitioning, and report display.

    Resolution mirrors :func:`resolve_mhc_for_linker_optimizer`:

    * Pipeline path: from ``--mhc-alleles`` on the CLI.
    * External path (LENS / pVACseq): from ``state.inferred_mhc_alleles``.

    Alleles masked by ``--mhc-allele-status`` / ``--mhc-loh-alleles``
    (``state.masked_mhc_alleles``) are excluded after ``mhcgnomes`` normalization
    so lost or silenced alleles cannot be promoted by coverage selection or
    distort multi-pool competition.

    Returns an empty list when neither source has data — callers
    treat that as "coverage selection / display disabled, fall back
    to pure-score order." Animal-agnostic: HLA, canine DLA, mouse H-2, swine
    SLA all flow through here.
    """
    def _filter_masked(raw_alleles):
        masked = (
            state.masked_mhc_alleles
            if state is not None
            else getattr(args, '_masked_mhc_alleles', None)
        )
        if not masked:
            return list(raw_alleles or [])
        from ..mhc_allele_status import normalize_mhc_allele_name
        masked_norm = {normalize_mhc_allele_name(a) for a in masked}
        return [
            a for a in (raw_alleles or [])
            if normalize_mhc_allele_name(a) not in masked_norm
        ]

    declared = (
        state.declared_mhc_alleles
        if state is not None and state.declared_mhc_alleles is not None
        else getattr(args, '_declared_mhc_alleles', None)
    )
    if getattr(args, 'vcf', None) and declared:
        # Direct prediction can target a subset; pooled vaccine coverage uses
        # the complete declared genotype, including table-only alleles.
        return _filter_masked(declared)
    _ARG_LOAD_ERRORS = (AttributeError, ValueError, KeyError)
    alleles = None
    try:
        alleles = _lazy("mhc_alleles_from_args")(args)
    except _ARG_LOAD_ERRORS:
        pass
    if not alleles:
        alleles = (
            state.inferred_mhc_alleles
            if state is not None and state.inferred_mhc_alleles
            else (getattr(args, '_inferred_mhc_alleles_from_lens', None) or [])
        )
    return _filter_masked(alleles)


def _linker_prediction_configuration(args, config_kwargs=None, *, state=None):
    """Resolve junction-only prediction without altering candidate settings.

    Automatic mode reuses a single configured VCF/BAM predictor. With multiple
    candidate models it keeps the shared linker unless a junction model is
    selected explicitly. External reports require an explicit junction model
    and a declared or explicit allele set.
    No missing configuration triggers a substitute model.
    """
    from copy import copy
    from ..input_scope import normalize_alleles

    config_kwargs = (construct_config_for_modality(args, 'mrna', state=state)
                     if config_kwargs is None else config_kwargs)

    def cfg(name):
        return coalesce_config_value(args, 'mrna_' + name, config_kwargs, name)

    if cfg('optimize_linkers') is False:
        return None, None
    model = cfg('junction_predictor')
    query = cfg('junction_alleles')
    model_path = cfg('junction_predictor_path')
    models_path = cfg('junction_predictor_models_path')
    from ..external_rescoring import cta_gene_expression_path
    external = any(getattr(args, name, None) for name in (
        'input_manifest', 'external_input', 'fusions', 'input_antigens', 'input_isovar',
    )) or bool(cta_gene_expression_path(args))
    if not model and (external or not getattr(args, 'mhc_predictor', None)):
        if cfg('optimize_linkers') is True or query or model_path or models_path:
            raise ValueError(
                'Junction prediction requires --mrna-junction-predictor. '
                'Use --mrna-no-optimize-linkers to keep the shared linker.')
        logger.info('Junction prediction disabled: no junction model selected; '
                    'using the shared linker without new MHC predictions.')
        return None, None

    prediction_args = copy(args)
    if model:
        prediction_args.mhc_predictor = [[model]]
        # A separate model must not inherit executable/weights paths belonging
        # to the candidate model.
        prediction_args.mhc_predictor_path = model_path
        prediction_args.mhc_predictor_models_path = models_path
    else:
        if model_path or models_path:
            raise ValueError('Junction model paths require --mrna-junction-predictor')
        candidate_models = [name for group in args.mhc_predictor for name in group]
        if len(candidate_models) > 1:
            if cfg('optimize_linkers') is True or query:
                raise ValueError(
                    'Multiple candidate predictors are configured; junction prediction '
                    'requires --mrna-junction-predictor to select one model.')
            logger.info(
                'Junction prediction disabled: multiple candidate predictors (%s); '
                'using the shared linker. Select --mrna-junction-predictor to optimize.',
                ', '.join(candidate_models))
            return None, None
    declared = (
        state.declared_mhc_alleles
        if state is not None and state.declared_mhc_alleles is not None
        else getattr(args, '_declared_mhc_alleles', None)
    )
    if not external and not getattr(args, 'input_json_file', None):
        declared = _lazy("mhc_alleles_from_args")(args)
    if query:
        prediction_args.mhc_alleles = query
        prediction_args.mhc_alleles_file = None
        alleles = _lazy("mhc_alleles_from_args")(prediction_args)
    elif declared:
        alleles = declared
    else:
        raise ValueError(
            'Junction prediction requires --mrna-junction-alleles or a declared '
            'manifest genotype; report allele coverage does not establish genotype.')
    alleles = list(normalize_alleles(alleles, 'Junction prediction'))
    if declared:
        outside = set(alleles) - set(normalize_alleles(declared, 'Declared genotype'))
        if outside:
            raise ValueError('Junction prediction alleles outside declared genotype: %s'
                             % sorted(outside))
    from ..input_scope import validate_prediction_species
    validate_prediction_species(
        args, [getattr(args, 'genome', None)], alleles, 'Junction prediction', state=state
    )
    prediction_args.mhc_alleles = ','.join(alleles)
    prediction_args.mhc_alleles_file = None
    prediction_args.mhc_peptide_lengths = list(_lazy("RNAConstructConfig")().junction_kmer_lengths)
    return prediction_args, alleles


def resolve_mhc_for_linker_optimizer(args, config_kwargs=None, *, state=None):
    """Initialize the planned junction model only when a new assembly needs it."""
    prediction_args, alleles = _linker_prediction_configuration(
        args, config_kwargs, state=state
    )
    if prediction_args is None:
        return None, None
    try:
        predictor = _lazy("mhc_binding_predictor_from_args")(prediction_args)
    except (KeyError, ValueError) as error:
        raise ValueError('Could not configure junction prediction. Select one '
                         '--mrna-junction-predictor: %s' % error) from error
    logger.info('Junction prediction enabled for %s using %s; candidate scores are unchanged.',
                ', '.join(alleles), type(predictor).__name__)
    return predictor, alleles


def _emit_mrna_constructs(args, ranked, target_dir, *, state=None):
    """Build + write mRNA-vaccine constructs. Modality-specific."""
    from ..selection_policy import record_construct_configuration
    yaml_kwargs = construct_config_for_modality(args, 'mrna', state=state)
    from ..input_scope import host_scope_from_args
    from ..mrna import resolve_codon_species
    host = host_scope_from_args(
        args, [getattr(source, 'genome', None) for source, _ in ranked], state=state
    )

    def cfg(cli_attr, yaml_key):
        return coalesce_config_value(args, cli_attr, yaml_kwargs, yaml_key)

    prediction_args, mhc_alleles = _linker_prediction_configuration(
        args, yaml_kwargs, state=state
    )
    from ..input_scope import normalize_alleles
    target_alleles = resolve_target_alleles(args, state=state)
    junction_context = dict(
        junction_predictor=prediction_args.mhc_predictor[0][0] if prediction_args else None,
        junction_alleles=','.join(mhc_alleles) if mhc_alleles else None,
        junction_predictor_path=getattr(prediction_args, 'mhc_predictor_path', None),
        junction_predictor_models_path=getattr(prediction_args, 'mhc_predictor_models_path', None),
        target_alleles=list(normalize_alleles(target_alleles, 'Assembly genotype')) if target_alleles else [])
    junction_candidates_raw = cfg(
        'mrna_junction_candidates', 'junction_candidates') or ''
    junction_candidates = tuple(
        s.strip() for s in junction_candidates_raw.split(",")
        if s.strip()
    )
    antigen_content = _resolve_axis(
        args, 'mrna_antigen_content', 'antigen_content', None)
    if antigen_content is None:
        antigen_content = yaml_kwargs.get(
            'antigen_content', 'mutation_spanning')
    epitopes_per_antigen = _resolve_axis(
        args, 'mrna_epitopes_per_antigen', 'epitopes_per_antigen', None)
    if epitopes_per_antigen is None:
        epitopes_per_antigen = yaml_kwargs.get('epitopes_per_antigen', 1)
    from ..mrna_cds import MRNACDSOptimizationPolicy
    cds_opt_yaml = yaml_kwargs.get('cds_optimization')
    cds_opt_dict = dict(cds_opt_yaml) if isinstance(cds_opt_yaml, dict) else {}
    if getattr(args, 'mrna_cds_synthesis_safe', False):
        baseline = MRNACDSOptimizationPolicy().to_dict()
        preset = MRNACDSOptimizationPolicy.synthesis_safe().to_dict()
        # Apply synthesis-safe defaults over baseline/default.yaml values while
        # preserving explicit per-trial YAML customizations away from baseline.
        for k, v in preset.items():
            cur = cds_opt_dict.get(k)
            if k not in cds_opt_dict or cur is None or cur == baseline.get(k):
                cds_opt_dict[k] = v
    cli_optimizer = getattr(args, 'mrna_codon_optimizer', None)
    if cli_optimizer is not None:
        cds_opt_dict['optimizer'] = cli_optimizer
    cli_codonfm_model = getattr(args, 'mrna_codonfm_model', None)
    if cli_codonfm_model is not None:
        cds_opt_dict['codonfm_model'] = cli_codonfm_model
    cli_codonfm_mode = getattr(args, 'mrna_codonfm_mode', None)
    if cli_codonfm_mode is not None:
        cds_opt_dict['codonfm_mode'] = cli_codonfm_mode
    cds_optimization = cds_opt_dict or None
    junction_opt_yaml = yaml_kwargs.get('junction_optimization')
    junction_opt_dict = (
        dict(junction_opt_yaml) if isinstance(junction_opt_yaml, dict) else {}
    )
    if getattr(args, 'mrna_optimize_antigen_order', False):
        junction_opt_dict['optimize_order'] = True
    cli_cleavage = getattr(args, 'mrna_junction_cleavage_scoring', None)
    if cli_cleavage is not None:
        junction_opt_dict['cleavage_scoring'] = cli_cleavage
    junction_optimization = junction_opt_dict or None
    options = _lazy("RNAConstructConfig")(
        signal_peptide=(cfg('mrna_signal_peptide', 'signal_peptide') or None),
        linker=cfg('mrna_linker', 'linker'),
        include_mitd=cfg('mrna_include_mitd', 'include_mitd'),
        mitd=cfg('mrna_mitd', 'mitd'),
        utr_5p=cfg('mrna_5p_utr', 'utr_5p'),
        utr_3p=cfg('mrna_3p_utr', 'utr_3p'),
        codon_species=(resolve_codon_species(cfg('mrna_codon_species', 'codon_species'), host.host_taxon_id)
                       if ranked else cfg('mrna_codon_species', 'codon_species')),
        codon_method=cfg('mrna_codon_method', 'codon_method'),
        cds_optimization=cds_optimization,
        antigen_content=antigen_content,
        epitopes_per_antigen=epitopes_per_antigen,
        min_antigen_length_aa=cfg(
            'mrna_min_antigen_length_aa', 'min_antigen_length_aa'),
        max_antigen_length_aa=cfg(
            'mrna_max_antigen_length_aa', 'max_antigen_length_aa'),
        antigens_per_construct=cfg(
            'mrna_antigens_per_construct', 'antigens_per_construct'),
        max_constructs=cfg('mrna_max_constructs', 'max_constructs'),
        candidates_per_slot=cfg(
            'mrna_candidates_per_slot', 'candidates_per_slot'),
        antigen_allocation=yaml_kwargs.get('antigen_allocation'),
        max_length_nt=cfg('mrna_max_length_nt', 'max_length_nt'),
        optimize_linkers=prediction_args is not None,
        junction_swap_candidates=junction_candidates,
        junction_rank_strong=cfg(
            'mrna_junction_rank_strong', 'junction_rank_strong'),
        junction_rank_mild=cfg(
            'mrna_junction_rank_mild', 'junction_rank_mild'),
        junction_rank_kind=cfg('mrna_junction_rank_kind', 'junction_rank_kind'),
        junction_optimization=junction_optimization,
        poly_a_length=cfg('mrna_poly_a_length', 'poly_a_length'),
        poly_a_segmented=cfg('mrna_poly_a_segmented', 'poly_a_segmented'),
        poly_a_first_segment=cfg(
            'mrna_poly_a_first_segment', 'poly_a_first_segment'),
        poly_a_segment_linker=cfg(
            'mrna_poly_a_segment_linker', 'poly_a_segment_linker'),
    )
    record_construct_configuration(args, 'mrna', options, state=state)
    target_alleles = resolve_target_alleles(args, state=state)
    from ..construct_replay import restore_products, record_products
    constructs = restore_products(args, ranked, 'mrna', options, junction_context, state=state)
    if state is not None:
        state.junction_replayed = constructs is not None
    selection_audit = {}
    if constructs is None:
        mhc_predictor, mhc_alleles = resolve_mhc_for_linker_optimizer(
            args, yaml_kwargs, state=state
        )
        dataset = (
            state.dataset
            if state is not None and state.dataset is not None
            else getattr(args, '_design_dataset', None)
        )
        constructs = _lazy("assemble_mrna_constructs")(
            ranked, options=options,
            mhc_predictor=mhc_predictor, mhc_alleles=mhc_alleles,
            target_alleles=target_alleles,
            source_evidence=dataset.selection.get('source_evidence') if dataset else None,
            **({'selection_audit': selection_audit} if dataset is not None else {}))
        policy = 'none'
        if mhc_predictor is not None:
            policy = ('explicit_junction_model' if cfg('mrna_junction_predictor', 'junction_predictor')
                      else 'candidate_model')
        for construct in constructs:
            construct.elements['junction_swap']['policy'] = policy
        record_products(args, ranked, 'mrna', options, constructs, junction_context,
                        selection_audit=selection_audit, state=state)
    # Canonical filenames inside the per-modality target directory:
    # cds.fasta + no_polyA.fasta + full.fasta + manifest.json +
    # mrna-sequence-parts.csv. The cds/no_polyA/full FASTAs are
    # written by ``write_mrna_outputs`` directly into ``target_dir``.
    # The CSV name was ``layers.csv`` through 2.17 — too cryptic
    # next to ``cds.fasta`` / ``full.fasta``; renamed to spell out
    # what the rows describe (per-element decomposition of each
    # mRNA construct).
    os.makedirs(target_dir, exist_ok=True)
    _lazy("write_mrna_outputs")(
        constructs,
        output_dir=target_dir,
        manifest_path=os.path.join(target_dir, 'manifest.json'),
        csv_path=os.path.join(target_dir, 'mrna-sequence-parts.csv'),
        csv_include_full_rows=getattr(
            args, 'mrna_csv_full_rows', True),
    )
    logger.info(
        "Wrote %d mRNA construct(s) to %s/{cds,no_polyA,full}.fasta",
        len(constructs), target_dir)
    return constructs


# Multi-mode dispatch table: vaccine-type → writer.
# ``emit_outputs`` iterates over the active types from
# ``resolve_vaccine_types`` and fires each writer with its own
# target dir. Kept in strict sync with :func:`vaxrank.modalities.known_modalities`.
_VACCINE_TYPE_DISPATCH = {
    'peptide': _emit_peptide_constructs,
    'mrna': _emit_mrna_constructs,
}

if tuple(_VACCINE_TYPE_DISPATCH) != known_modalities():
    raise RuntimeError(
        "_VACCINE_TYPE_DISPATCH keys %r must match known_modalities() %r"
        % (tuple(_VACCINE_TYPE_DISPATCH), known_modalities())
    )


def emit_outputs(args, ranked, source, *, state=None, report_pool=None):
    """Single fan-out point for everything downstream of ranking.

    ``ranked`` is the shared ``[(Variant, [VaccinePeptide])]``
    intermediate; ``source='pipeline'`` retains the minimal report writer
    for historical JSON without full prediction evidence. Current producers
    all supply the common per-allele report before this dispatch.

    Active vaccine types come from :func:`resolve_vaccine_types`
    (``--vaccine-type`` is multi-valued). Each writer fires when
    ``--output-dir`` is set; single-mode runs land directly in
    ``--output-dir``, multi-mode runs land in per-modality subdirs
    so their canonical filenames (manifest.json, vaccine.fasta, …)
    don't collide.
    """
    vaccine_types = resolve_vaccine_types(args)
    dataset = (
        state.dataset
        if state is not None and state.dataset is not None
        else getattr(args, '_design_dataset', None)
    )

    csv_future = None
    if args.output_csv or args.output_xlsx_report:
        write_candidates = partial(
            _lazy("make_csv_report"), ranked,
            excel_report_path=args.output_xlsx_report,
            csv_report_path=args.output_csv,
            source_evidence=dataset.selection.get('source_evidence', {}) if dataset is not None else None,
            mhc_allele_status=dataset.selection.get('mhc_allele_status') if dataset is not None else None,
        )
        if report_pool is None:
            write_candidates()
        else:
            csv_future = report_pool.submit(write_candidates)

    if args.output_neoepitope_report and source == 'pipeline':
        num_epitopes = getattr(args, 'num_epitopes_per_vaccine_peptide', None)
        _lazy("make_minimal_neoepitope_report")(
            ranked,
            num_epitopes_per_peptide=num_epitopes,
            excel_report_path=args.output_neoepitope_report)

    output_dir = getattr(args, 'output_dir', '') or ''
    fired = []
    products = {}
    for vtype in vaccine_types:
        writer = _VACCINE_TYPE_DISPATCH.get(vtype)
        if writer is None:
            logger.warning(
                "vaccine type %r recognized but has no writer "
                "registered (future-type stub); skipping.", vtype)
            continue
        if not output_dir:
            # No --output-dir → ranking-only for every type. With the
            # default ``vaccine_type=['peptide', 'mrna']`` this is
            # the common report-only path; logging here would just
            # be noise on top of the dispatch line below. The user
            # sees ``wrote=[]`` and can act on it.
            continue
        target_dir = vaccine_target_dir(output_dir, vtype, vaccine_types)
        # Multi-mode is "all-or-nothing": any writer failure aborts
        # the whole run. Partial output is worse than no output —
        # ending up with a peptide vaccine on disk but no mRNA
        # vaccine (or vice versa) is the kind of half-state that
        # quietly ships to a downstream reviewer. Name the
        # successfully-written modalities AND the in-progress one
        # before we let the exception propagate, since the failed
        # writer may have left partial files behind in ``target_dir``
        # that the operator needs to find and clean up.
        try:
            products[vtype] = writer(args, ranked, target_dir, state=state)
        except Exception:
            written = [
                (t, vaccine_target_dir(output_dir, t, vaccine_types))
                for t in fired
            ]
            written_desc = (
                ", ".join("%s -> %s" % (t, d) for t, d in written)
                if written else "(none)")
            logger.error(
                "Writer for --vaccine-type=%s failed; aborting the "
                "run. Fully written modalities: %s. Possibly-partial "
                "output in: %s -> %s (inspect and remove if needed). "
                "Re-run after fixing the issue, or pass a single "
                "--vaccine-type if you want partial output.",
                vtype, written_desc, vtype, target_dir)
            raise
        fired.append(vtype)

    if csv_future is not None:
        csv_future.result()
    if source == 'external':
        from ..direct_input import has_direct_input
        from ..external_rescoring import external_inputs
        ext_fmts = {fmt for fmt, _ in external_inputs(args)}
        source_label = (
            'direct variant evidence' if has_direct_input(args)
            else 'fusion import' if ext_fmts == {'fusions'}
            else 'LENS import' if ext_fmts == {'lens'}
            else 'pVACseq import' if ext_fmts == {'pvacseq'}
            else 'external import')
    else:
        source_label = 'full pipeline'
    types_desc = ", ".join(vaccine_types) if vaccine_types else "none"
    if fired:
        logger.info(
            "Vaccine-type dispatch [%s]: types=%s wrote=%s",
            source_label, types_desc, ", ".join(fired))
    else:
        logger.info(
            "Vaccine-type dispatch [%s]: types=%s (no construct output directory specified)",
            source_label, types_desc)
    return products


_AUTO_OUTPUT_FILENAMES = {
    'output_csv': 'ranked_candidates.csv',
    'output_epitopes': 'candidate_predictions.parquet',
    'output_ascii_report': 'vaccine_report.txt',
    'output_pdf_report': 'vaccine_report.pdf',
}


# Output flags whose value is a directory; the directory itself must be creatable.
_OUTPUT_DIRECTORY_FLAGS = ('output_dir', 'output_policy_dir')

# Derived from arg_parser._PRIMARY_OUTPUT_FLAGS so new --output-* flags cannot
# drift out of fail-fast validation (openvax/vaxrank#781), plus secondary file
# outputs that do not act as standalone run-gate flags.
_SECONDARY_OUTPUT_FILE_FLAGS = (
    'output_cta_admission',
    'output_safety_exclusions_html',
    'output_safety_exclusions_csv',
    'output_safety_audit_json',
)
_OUTPUT_FILE_FLAGS = tuple(
    attr for _, attr, _ in _PRIMARY_OUTPUT_FLAGS
    if attr not in _OUTPUT_DIRECTORY_FLAGS
) + _SECONDARY_OUTPUT_FILE_FLAGS


_PRIMARY_OUTPUT_FLAG_BY_ATTR = {
    attr: flag for flag, attr, _ in _PRIMARY_OUTPUT_FLAGS
}


def _output_flag_name(attr):
    return _PRIMARY_OUTPUT_FLAG_BY_ATTR.get(attr, '--' + attr.replace('_', '-'))


def _collect_output_destinations(args):
    """Return ``(dir_targets, file_targets)`` as ``(flag, path)`` pairs for *args*."""
    dir_targets = []
    for attr in _OUTPUT_DIRECTORY_FLAGS:
        path = getattr(args, attr, None)
        if path and isinstance(path, str):
            dir_targets.append((_output_flag_name(attr), path))
    file_targets = []
    for attr in _OUTPUT_FILE_FLAGS:
        path = getattr(args, attr, None)
        if path and isinstance(path, str):
            file_targets.append((_output_flag_name(attr), path))
    return dir_targets, file_targets


def _require_creatable_directory(path, flag, *, warned_parents=None):
    """Fail now, not after the pipeline, if ``path`` could never be written.

    Output directories are created only when output emission begins, so
    an unwritable ``--output-dir`` used to surface after the full analysis.
    Nothing is created here: a run that fails for another reason leaves no
    empty directory behind.
    """
    abs_path = os.path.abspath(path)
    missing_levels = []
    ancestor = abs_path
    while not os.path.exists(ancestor):
        missing_levels.append(ancestor)
        parent = os.path.dirname(ancestor)
        if parent == ancestor:
            break
        ancestor = parent
    if not os.path.isdir(ancestor):
        raise ValueError("%s: %s is not a directory, so %s cannot be created"
                         % (flag, ancestor, path))
    if not os.access(ancestor, os.W_OK | os.X_OK):
        raise ValueError("%s: cannot create %s, %s is not writable" % (flag, path, ancestor))
    # Warn when more than one missing directory level would be created so a
    # typo in an ancestor path (e.g. ``/tpm/results``) is immediately visible (#465).
    if len(missing_levels) > 1:
        top_missing = missing_levels[-1]
        if warned_parents is None or top_missing not in warned_parents:
            logger.warning(
                "%s: ancestor directory %r does not exist yet and will be created for %r",
                flag, top_missing, path)
            if warned_parents is not None:
                warned_parents.add(top_missing)


_MODALITY_OUTPUT_FILENAMES = {
    'peptide': ('vaccine.fasta', 'manifest.json', 'order_form.csv', 'window_selection.json'),
    'mrna': ('full.fasta', 'cds.fasta', 'no_polyA.fasta', 'manifest.json', 'mrna-sequence-parts.csv'),
}


def _canonical_path(path):
    """Resolve symlinks, user-home expansion and relative segments for path comparison."""
    return os.path.realpath(os.path.abspath(os.path.expanduser(path)))


def _same_resolved_path(path_a, canon_a, path_b, canon_b):
    if canon_a == canon_b:
        return True
    if os.path.exists(path_a) and os.path.exists(path_b):
        try:
            return os.path.samefile(path_a, path_b)
        except OSError:
            return False
    return False


def _path_is_within_dir(canon_file, canon_dir):
    return canon_file == canon_dir or canon_file.startswith(canon_dir + os.sep)


def collect_planned_output_files(args):
    """Return ``(file_owners, managed_dirs)`` for every file/subdir this run may write.

    Includes explicit and auto-populated report flags, ``--log-path``, derived
    ``--output-dir`` files (``run_summary.txt``, active modality bundle files,
    CTA design / single-cell / interactive-review files), and
    ``--output-policy-dir`` files (``selection_policy.json`` and
    ``policy_evidence/``).
    """
    file_owners = []
    managed_dirs = []

    for attr in _OUTPUT_FILE_FLAGS:
        path = getattr(args, attr, None)
        if path and isinstance(path, str):
            file_owners.append((_output_flag_name(attr), path))

    log_path = getattr(args, 'log_path', None)
    if log_path and isinstance(log_path, str):
        file_owners.append(('--log-path', log_path))

    output_dir = getattr(args, 'output_dir', '') or ''
    if output_dir and isinstance(output_dir, str):
        # Include effective auto-populated defaults even when called before
        # populate_default_output_paths(args) (e.g. direct check_args() callers).
        auto_paths = dict(_AUTO_OUTPUT_FILENAMES)
        if getattr(args, 'input_json_file', None) or getattr(args, 'no_output_epitopes', False):
            auto_paths.pop('output_epitopes', None)
        for attr, filename in auto_paths.items():
            if not getattr(args, attr, ''):
                flag = '--' + attr.replace('_', '-')
                file_owners.append((f"{flag} (default in --output-dir)", os.path.join(output_dir, filename)))

        from ..external_rescoring import cta_gene_expression_path
        if cta_gene_expression_path(args):
            if not getattr(args, 'output_cta_admission', None):
                file_owners.append((
                    '--output-cta-admission (default in --output-dir)',
                    os.path.join(output_dir, 'cta_admission.json'),
                ))
            for cta_file in (
                'cta_target_decisions.csv',
                'cta_design.json',
                'cta_product_predictions.tsv',
            ):
                file_owners.append((
                    f"--output-dir CTA design ({cta_file})",
                    os.path.join(output_dir, cta_file),
                ))

        if getattr(args, 'interactive_review_html', False):
            if not getattr(args, 'output_tumor_board_dossier', None):
                file_owners.append((
                    '--output-tumor-board-dossier (default for --interactive-review-html)',
                    os.path.join(output_dir, 'tumor_board_dossier.json'),
                ))
            if not getattr(args, 'output_html_report', None):
                file_owners.append((
                    '--output-html-report (default for --interactive-review-html)',
                    os.path.join(output_dir, 'vaccine_report.html'),
                ))

        if (
            getattr(args, 'tumor_single_cell_evidence', None)
            or getattr(args, 'require_tumor_single_cell', False)
        ):
            file_owners.append((
                '--output-dir tumor single-cell audit (tumor_single_cell_audit.json)',
                os.path.join(output_dir, 'tumor_single_cell_audit.json'),
            ))

        safety_mode_arg = str(getattr(args, 'safety_mode', '') or '').strip().lower()
        if safety_mode_arg in ('audit', 'enforce'):
            for attr, filename in (
                ('output_safety_exclusions_html', 'safety-exclusions.html'),
                ('output_safety_exclusions_csv', 'safety-exclusions.csv'),
                ('output_safety_audit_json', 'safety-audit.json'),
            ):
                if not getattr(args, attr, None):
                    flag = '--' + attr.replace('_', '-')
                    file_owners.append((
                        f"{flag} (default in --output-dir)",
                        os.path.join(output_dir, filename),
                    ))

        file_owners.append((
            '--output-dir (run_summary.txt)',
            os.path.join(output_dir, 'run_summary.txt'),
        ))
        vaccine_types = resolve_vaccine_types(args)
        for vtype in vaccine_types:
            target_dir = vaccine_target_dir(output_dir, vtype, vaccine_types)
            if not target_dir:
                continue
            for filename in _MODALITY_OUTPUT_FILENAMES.get(vtype, ()):
                full_path = os.path.join(target_dir, filename)
                rel_name = os.path.relpath(full_path, output_dir)
                file_owners.append((f"--output-dir {vtype} writer ({rel_name})", full_path))

    policy_dir = getattr(args, 'output_policy_dir', '') or ''
    if policy_dir and isinstance(policy_dir, str):
        file_owners.append((
            '--output-policy-dir (selection_policy.json)',
            os.path.join(policy_dir, 'selection_policy.json'),
        ))
        managed_dirs.append((
            '--output-policy-dir (policy_evidence/)',
            os.path.join(policy_dir, 'policy_evidence'),
        ))

    return file_owners, managed_dirs


def collect_local_input_paths(args):
    """Return ``(input_files, input_dirs)`` as ``(flag, path)`` pairs for local inputs."""
    explicit_flags = getattr(args, '_explicit_cli_flags', None) or {}
    input_files = []
    input_dirs = []

    def _iter_strings(value):
        if isinstance(value, str):
            yield value
        elif isinstance(value, (list, tuple)):
            for item in value:
                if isinstance(item, str):
                    yield item

    file_attrs = _INPUT_FILE_FLAGS + (
        'cram_reference',
        'tumor_single_cell_evidence',
        'longitudinal_observations',
        'exclude_fasta',
    )
    for attr in file_attrs:
        flag = explicit_flags.get(attr) or ('--' + attr.replace('_', '-'))
        for path in _iter_strings(getattr(args, attr, None)):
            if path and '://' not in path:
                input_files.append((flag, path))

    for path in _iter_strings(getattr(args, 'config', None)):
        if not path or '://' in path or path.startswith('builtin:'):
            continue
        if os.path.exists(path) or os.sep in path or path.endswith(('.yaml', '.yml', '.json')):
            input_files.append(('--config', path))

    for attr in ('host_reference', 'reference_context'):
        flag = explicit_flags.get(attr) or ('--' + attr.replace('_', '-'))
        for path in _iter_strings(getattr(args, attr, None)):
            if not path or '://' in path:
                continue
            if os.path.exists(path) or os.sep in path or path.endswith(('.json', '.yaml', '.yml')):
                input_files.append((flag, path))

    for value in getattr(args, 'external_input', None) or ():
        if not isinstance(value, str):
            continue
        _, sep, maybe_path = value.partition('=')
        path = maybe_path if sep else value
        if path and '://' not in path:
            input_files.append(('--external-input', path))

    for attr in _INPUT_DIRECTORY_FLAGS:
        flag = explicit_flags.get(attr) or ('--' + attr.replace('_', '-'))
        for path in _iter_strings(getattr(args, attr, None)):
            if path and '://' not in path:
                input_dirs.append((flag, path))

    for attr in _INPUT_FILE_OR_DIRECTORY_FLAGS:
        flag = explicit_flags.get(attr) or ('--' + attr.replace('_', '-'))
        for path in _iter_strings(getattr(args, attr, None)):
            if not path or '://' in path:
                continue
            if os.path.isdir(path):
                input_dirs.append((flag, path))
            else:
                input_files.append((flag, path))

    return input_files, input_dirs


def validate_output_path_collisions(args):
    """Reject writer-vs-writer and writer-vs-input path collisions before opening files (#1162).

    ``--force-overwrite`` never permits two writers in the same run to share a
    file or any writer to overwrite a local input file.
    """
    file_owners, managed_dirs = collect_planned_output_files(args)
    input_files, input_dirs = collect_local_input_paths(args)

    resolved_managed_dirs = [
        (owner, _canonical_path(raw_dir)) for owner, raw_dir in managed_dirs
    ]
    seen_by_canon = {}
    seen_entries = []

    for owner, raw_path in file_owners:
        canon = _canonical_path(raw_path)
        prev_owner = seen_by_canon.get(canon)
        if prev_owner is None and os.path.exists(raw_path):
            for existing_owner, existing_raw, existing_canon in seen_entries:
                if _same_resolved_path(raw_path, canon, existing_raw, existing_canon):
                    prev_owner = existing_owner
                    break
        if prev_owner is not None:
            raise ValueError(
                "%s and %s must use different output files (both resolve to %r)"
                % (prev_owner, owner, canon)
            )
        for dir_owner, canon_dir in resolved_managed_dirs:
            if _path_is_within_dir(canon, canon_dir):
                raise ValueError(
                    "%s and %s must use different output files (%r collides with %r)"
                    % (dir_owner, owner, canon, canon_dir)
                )
        seen_by_canon[canon] = owner
        seen_entries.append((owner, raw_path, canon))

    resolved_input_files = [
        (in_owner, in_raw, _canonical_path(in_raw)) for in_owner, in_raw in input_files
    ]
    resolved_input_dirs = [
        (in_owner, _canonical_path(in_raw)) for in_owner, in_raw in input_dirs
    ]

    for out_owner, out_raw, out_canon in seen_entries:
        for in_owner, in_raw, in_canon in resolved_input_files:
            if _same_resolved_path(out_raw, out_canon, in_raw, in_canon):
                raise ValueError(
                    "%s must not overwrite input %s (both resolve to %r)"
                    % (out_owner, in_owner, out_canon)
                )
        for in_dir_owner, in_dir_canon in resolved_input_dirs:
            if _path_is_within_dir(out_canon, in_dir_canon):
                raise ValueError(
                    "%s must not write inside input directory %s (%r is inside %r)"
                    % (out_owner, in_dir_owner, out_canon, in_dir_canon)
                )


def validate_output_destinations(args):
    """Check every output destination is unique and writable before any work starts (#465, #1162)."""
    validate_output_path_collisions(args)
    dir_targets, file_targets = _collect_output_destinations(args)
    warned_parents = set()
    # Directories first: defaults filled in from --output-dir must not take the blame.
    for flag, path in dir_targets:
        _require_creatable_directory(path, flag, warned_parents=warned_parents)
    for flag, path in file_targets:
        if os.path.isdir(path):
            raise ValueError(
                "%s: %r is an existing directory, expected a file path" % (flag, path)
            )
        _require_creatable_directory(
            os.path.dirname(os.path.abspath(path)), flag, warned_parents=warned_parents)
    log_path = getattr(args, 'log_path', None)
    if log_path and isinstance(log_path, str):
        if os.path.isdir(log_path):
            raise ValueError(
                "--log-path: %r is an existing directory, expected a file path" % (log_path,)
            )
        _require_creatable_directory(
            os.path.dirname(os.path.abspath(log_path)), '--log-path', warned_parents=warned_parents)


def prepare_output_destinations(args):
    """Create all validated output directories and parent directories in one place (#465)."""
    dir_targets, file_targets = _collect_output_destinations(args)
    created = set()
    for _flag, path in dir_targets:
        abs_dir = os.path.abspath(path)
        if abs_dir not in created and not os.path.exists(abs_dir):
            os.makedirs(abs_dir, exist_ok=True)
            logger.info("Created output directory: %s", abs_dir)
            created.add(abs_dir)
    for _flag, path in file_targets:
        parent = os.path.dirname(os.path.abspath(path))
        if parent and parent not in created and not os.path.exists(parent):
            os.makedirs(parent, exist_ok=True)
            logger.info("Created output directory: %s", parent)
            created.add(parent)


def populate_default_output_paths(args):
    """Use one predictable output bundle for all evidence input routes.

    Explicit paths win. Legacy ranked-object JSON lacks a complete native
    prediction dataset, so its compatibility reader only emits reports/products.
    """
    output_dir = getattr(args, 'output_dir', '') or ''
    if not output_dir:
        return
    auto_paths = dict(_AUTO_OUTPUT_FILENAMES)
    if getattr(args, 'input_json_file', None) or getattr(args, 'no_output_epitopes', False):
        auto_paths.pop('output_epitopes')
    filled = []
    for attr, filename in auto_paths.items():
        if not getattr(args, attr, ''):
            path = os.path.join(output_dir, filename)
            setattr(args, attr, path)
            filled.append((attr, path))
    if getattr(args, 'interactive_review_html', False):
        if not getattr(args, 'output_tumor_board_dossier', ''):
            path = os.path.join(output_dir, 'tumor_board_dossier.json')
            setattr(args, 'output_tumor_board_dossier', path)
            filled.append(('output_tumor_board_dossier', path))
        if not getattr(args, 'output_html_report', ''):
            path = os.path.join(output_dir, 'vaccine_report.html')
            setattr(args, 'output_html_report', path)
            filled.append(('output_html_report', path))
    if filled:
        logger.info(
            "Auto-populating output paths inside --output-dir (%s): %s. "
            "Pass the explicit flag to override.",
            output_dir,
            ", ".join("%s -> %s" % (a, p) for a, p in filled))


def warn_if_no_vaccine_peptides(patient_info, *, source_evidence=None):
    """Say so when a run finished but produced nothing to put in a vaccine.

    Such a run exits 0 and writes a complete-looking report, so without this the
    only sign is a count in ``run_summary.txt`` (openvax/vaxrank#767). The hint
    follows the stage where the funnel emptied, distinguishing no assessment,
    no ALT reads, no ordinary coding protein, and observed ncORFs withheld for
    a stated reason (openvax/vaxrank#1190).
    """
    if (patient_info is None
            or getattr(patient_info, 'cta_expression_summary', None) is not None
            or (patient_info.num_variants_with_vaccine_peptides or 0) > 0):
        return

    direct_coverages = [
        ev['direct_input_coverage']
        for ev in (source_evidence or {}).values()
        if isinstance(ev, dict) and isinstance(ev.get('direct_input_coverage'), dict)
    ]
    if direct_coverages:
        from collections import Counter

        counts = direct_coverages[0].get('counts') or {}
        nc_counts = direct_coverages[0].get('nc_orf_counts') or {}
        outcomes = direct_coverages[0].get('variant_outcomes') or []
        loaded = int(counts.get('loaded', 0) or 0)
        coding = int(counts.get('coding_effect', 0) or 0)
        ordinary_rna = int(counts.get('coding_with_rna_protein', 0) or 0)
        alt_reads_variants = int(
            nc_counts.get('with_rna_alt_reads', counts.get('with_rna_alt_reads', 0)) or 0
        )
        nc_orf_assessed = int(
            nc_counts.get('nc_orf_assessed', counts.get('nc_orf_assessed', 0)) or 0
        )
        nc_orf_candidates = int(
            nc_counts.get(
                'nc_orf_protein_candidates', counts.get('nc_orf_protein_candidates', 0)
            ) or 0
        )

        hold_reasons = Counter()
        held_nc_orfs = 0
        for ev in (source_evidence or {}).values():
            if not isinstance(ev, dict) or ev.get('family') != 'variant_orfs':
                continue
            for decision in ev.get('decisions') or ():
                if decision.get('status') == 'held_out':
                    held_nc_orfs += 1
                    reasons = decision.get('reasons') or []
                    if reasons:
                        for r in reasons:
                            hold_reasons[str(r)] += 1
                    else:
                        code = (decision.get('requested_tumor_specificity') or {}).get('rationale_code')
                        hold_reasons[str(code or 'held_out')] += 1

        orf_ids = sorted({
            orf_id
            for row in outcomes
            for orf_id in ((row.get('nc_orf_assessment') or {}).get('orf_ids') or ())
        })
        nc_statuses = Counter(
            str((row.get('nc_orf_assessment') or {}).get('status') or 'not_assessed')
            for row in outcomes
        )

        if not loaded:
            hint = "no variants were loaded; check the variant input and --genome"
        elif not alt_reads_variants and not ordinary_rna:
            if not nc_orf_assessed:
                nc_note = "; ncORF assessment was not performed"
            else:
                nc_note = "; ncORF assessment statuses: " + ", ".join(
                    f"{k} ({v})" for k, v in sorted(nc_statuses.items())
                )
            hint = (
                f"no RNA ALT reads covered the loaded variant(s) ({coding} with an ordinary coding effect); "
                f"check that --bam is the tumor RNA and covers the variant(s){nc_note}"
            )
        elif not ordinary_rna:
            if nc_orf_candidates > 0 or held_nc_orfs > 0:
                reason_summary = ", ".join(
                    f"{reason} ({count})" for reason, count in sorted(hold_reasons.items())
                ) or "withheld before ranking"
                orf_label = f" ({', '.join(orf_ids)})" if orf_ids else ""
                hint = (
                    f"{nc_orf_candidates or held_nc_orfs} observed ncORF candidate(s)"
                    f"{orf_label} were withheld ({reason_summary})"
                )
            elif not nc_orf_assessed:
                hint = (
                    "no ordinary coding protein was assembled and ncORF assessment was not performed"
                )
            else:
                status_summary = ", ".join(
                    f"{k} ({v})" for k, v in sorted(nc_statuses.items())
                )
                hint = (
                    f"no ordinary coding protein was assembled and ncORF assessment "
                    f"found no candidates ({status_summary})"
                )
        else:
            hint = (
                "none survived the RNA-evidence and peptide filters; check "
                "--min-ratio-alt-to-other-fragments, --min-epitope-score and --scoring-mode"
            )
        logger.warning(
            "No vaccine peptides were produced: %d variant(s) loaded, %d with an ordinary coding effect, "
            "%d with RNA ALT reads, %d with an ordinary coding RNA protein; %s. "
            "The reports and constructs are empty.",
            loaded, coding, alt_reads_variants, ordinary_rna, hint,
        )
        return

    if getattr(patient_info, 'antigen_summary', None) is not None:
        return
    loaded = patient_info.num_somatic_variants or 0
    coding = patient_info.num_coding_effect_variants or 0
    rna = patient_info.num_variants_with_rna_support or 0
    if not loaded:
        hint = "no variants were loaded; check the variant input and --genome"
    elif not coding:
        hint = "none has a coding effect on a known transcript; check --genome and --ensembl-release"
    elif not rna:
        hint = ("none has RNA support; check that --bam is the tumor RNA and covers the variant, "
                "and the --min-alt-rna-* thresholds")
    else:
        hint = ("none survived the RNA-evidence and peptide filters; check "
                "--min-ratio-alt-to-other-fragments, --min-epitope-score and --scoring-mode")
    logger.warning(
        "No vaccine peptides were produced: %d variant(s) loaded, %d with a coding effect, "
        "%d with RNA support; %s. The reports and constructs are empty.",
        loaded, coding, rna, hint)


def _explicit_processing_aware_requested(args_or_list):
    """Return True when ``--processing-aware-annotation`` was explicitly enabled.

    Accepts a parsed ``argparse.Namespace`` (preferred, using
    ``_explicit_cli_args`` and the resolved boolean value so prefix
    abbreviations like ``--processing-aware`` and trailing
    ``--no-processing-aware-annotation`` overrides both work accurately, #783)
    or a raw ``argv`` sequence for legacy callers.
    """
    if isinstance(args_or_list, (list, tuple)):
        requested = False
        for token in args_or_list:
            if not isinstance(token, str) or not token.startswith('--'):
                continue
            if '--processing-aware-annotation'.startswith(token) and len(token) >= len('--processing'):
                requested = True
            elif '--no-processing-aware-annotation'.startswith(token) and len(token) >= len('--no-processing'):
                requested = False
        return requested
    return (
        'processing_aware_annotation' in getattr(args_or_list, '_explicit_cli_args', ())
        and bool(getattr(args_or_list, 'processing_aware_annotation', False))
    )


def require_pepsickle_if_requested(args_or_list):
    """Check explicit requests before the pipeline and reuse the worker identity."""
    if not _explicit_processing_aware_requested(args_or_list):
        return None
    from mhctools import pepsickle_runtime_status
    human_only = ('--pepsickle-human-only' in args_or_list if isinstance(args_or_list, (list, tuple))
                  else getattr(args_or_list, 'pepsickle_human_only', False))
    status = pepsickle_runtime_status("epitope", human_only=human_only)
    if not status.available:
        raise ValueError("--processing-aware-annotation: Pepsickle epitope runtime unavailable. "
                         + status.detail)
    return status


# Input flags whose value is a local file, a directory, or either.
# ``--host-reference`` and ``--reference-context`` are left out on purpose: they
# can name a snapshot rather than a path.
# ``--prediction-cache`` accepts either a single file or a partitioned Parquet
# dataset directory supported by topiary (#783).
_INPUT_FILE_FLAGS = (
    'vcf', 'maf', 'bam', 'normal_bam', 'normal_cram_reference', 'json_variants', 'germline_vcf', 'genome_fasta', 'mhc_alleles_file',
    'mhc_allele_status', 'selection_overrides', 'clonality_input', 'cn_segments',
    'purity_evidence', 'fusions', 'gene_expression', 'input_antigens',
    'input_isovar', 'input_manifest', 'sample_manifest',
    'input_json_file', 'patient_background_pairs', 'viral_antigens_fasta')
_INPUT_DIRECTORY_FLAGS = ('hitlist_evidence_bundle',)
_INPUT_FILE_OR_DIRECTORY_FLAGS = ('prediction_cache',)


def validate_input_paths(args):
    """Fail in the first second, naming the flag, if an input path is unusable.

    A missing input used to surface as a bare ``[Errno 2]`` after the config dump
    and Ensembl load, with no hint which flag it belonged to (openvax/vaxrank#769).
    Values containing ``://`` are remote and left to their reader.
    """
    explicit_flags = getattr(args, '_explicit_cli_flags', None) or {}
    for attrs, want_directory in (
        (_INPUT_FILE_FLAGS, False),
        (_INPUT_DIRECTORY_FLAGS, True),
        (_INPUT_FILE_OR_DIRECTORY_FLAGS, None),
    ):
        for attr in attrs:
            value = getattr(args, attr, None)
            for path in ([value] if isinstance(value, str) else value if isinstance(value, list) else []):
                if not isinstance(path, str) or '://' in path:
                    continue
                flag = explicit_flags.get(attr) or ('--' + attr.replace('_', '-'))
                if not os.path.exists(path):
                    expected_kind = (
                        'file or directory' if want_directory is None
                        else 'directory' if want_directory else 'file'
                    )
                    raise ValueError("%s: no such %s: %r" % (flag, expected_kind, path))
                if want_directory is not None and os.path.isdir(path) != want_directory:
                    raise ValueError("%s: %r is a %s, expected a %s" % (
                        flag, path, 'directory' if os.path.isdir(path) else 'file',
                        'directory' if want_directory else 'file'))
    for value in getattr(args, 'external_input', None) or ():
        if not isinstance(value, str):
            continue
        _, sep, maybe_path = value.partition('=')
        path = maybe_path if sep else value
        if not path or '://' in path:
            continue
        if not os.path.exists(path):
            raise ValueError("--external-input: no such file: %r" % (path,))
        if os.path.isdir(path):
            raise ValueError("--external-input: %r is a directory, expected a file" % (path,))
    viral_fasta = getattr(args, 'viral_antigens_fasta', None)
    if isinstance(viral_fasta, str) and viral_fasta and '://' not in viral_fasta:
        from ..oncovirus import load_oncovirus_catalog

        load_oncovirus_catalog(viral_fasta)


def write_run_summary(
    args, patient_info, source, products=None, oncovirus_classification=None, *, state=None
):
    """Write a top-level ``run_summary.txt`` in --output-dir.

    In multi-vaccine-type runs the constructs live in per-modality
    subdirs (peptide/, mrna/), but this summary — plus the neoepitope
    table and ASCII/PDF reports — sits at the top level as the shared
    context both branches were built from: the inputs, the MHC alleles
    in play, the antigen counts, and where each output landed. The
    detailed LENS load funnel is in the run log."""
    output_dir = getattr(args, 'output_dir', '') or ''
    if not output_dir:
        return
    os.makedirs(output_dir, exist_ok=True)
    lines = ["Vaxrank run summary", "=" * 19, ""]
    if getattr(args, 'cancer_type', None):
        lines.append(f"Cancer type: {args.cancer_type}")
        if getattr(args, 'cancer_lineage', None):
            lines.append(f"Lineage: {args.cancer_lineage}")
    from ..reference_coverage import coverage_lines
    dataset = (
        state.dataset
        if state is not None and state.dataset is not None
        else getattr(args, '_design_dataset', None)
    )
    host = getattr(dataset, 'host_reference', None)
    lines.extend(coverage_lines(host.coverage if host is not None else None))
    lines.append('')
    provenance = getattr(patient_info, 'input_provenance', ())
    if source == 'external':
        if not getattr(patient_info, 'inputs', None):
            from ..external_rescoring import external_inputs
            labels = {'lens': 'LENS', 'pvacseq': 'pVACseq', 'exacto': 'Exacto',
                      'topiary': 'Topiary', 'epitopes': 'native epitopes',
                      'fusions': 'RNA fusions', 'isovar': 'Isovar',
                      'antigens': 'native antigens', 'cta_expression': 'CTA expression'}
            input_labels = [(labels.get(fmt, fmt) + ' report', path) for fmt, path in external_inputs(args)]
        else:
            input_labels = patient_info.inputs
        for label, path in input_labels:
            lines.append("Input: %s — %s" % (label, path))
        from ..direct_input import has_direct_input
        from ..external_rescoring import cta_gene_expression_path, normalize_external_prediction_mode
        raw_policy = getattr(args, 'external_policy', None)
        if raw_policy is None:
            raw_policy = getattr(args, 'external_predictions', 'keep')
        prediction_mode = normalize_external_prediction_mode(raw_policy)
        if has_direct_input(args):
            lines.append("Prediction evidence: direct variant predictions")
            if any(p.source_format != 'vcf_bam' for p in provenance):
                lines.append("Imported prediction evidence: %s" % prediction_mode)
        else:
            lines.append("Prediction evidence: %s" % prediction_mode)
        prefix = getattr(args, 'external_prediction_prefix', None)
        if prefix:
            lines.append("Added prediction namespace: %s" % prefix)
        if getattr(args, 'external_peptide_only', False):
            lines.append("New prediction context: peptide only (flanks excluded)")
        is_cta_expr = bool(cta_gene_expression_path(args))
        if getattr(args, 'gene_expression', None) and not is_cta_expr:
            proxy_summary = (
                state.proxy_expression_summary
                if state is not None and state.proxy_expression_summary is not None
                else getattr(args, '_proxy_expression_summary', None)
            )
            label = (
                proxy_summary['source_label']
                if proxy_summary
                else args.gene_expression
            )
            if getattr(args, 'bam', None):
                lines.append(
                    "Expression fallback: %s (applied to 0-read DNA-only loci; n_alt_reads stays 0)"
                    % label
                )
            else:
                lines.append(
                    "Expression source: %s (DNA-only translation; n_alt_reads stays 0)"
                    % label
                )
        elif getattr(args, 'cancer_type', None) and not is_cta_expr and has_direct_input(args):
            proxy_summary = (
                state.proxy_expression_summary
                if state is not None and state.proxy_expression_summary is not None
                else getattr(args, '_proxy_expression_summary', None)
            )
            if proxy_summary:
                lines.append(
                    "Expression proxy: OncoRef whole-gene cohort median TPM — %s (%s; not patient RNA)"
                    % (proxy_summary['cancer_code'], proxy_summary['source_label'])
                )
            else:
                lines.append(
                    "Expression proxy: OncoRef whole-gene cohort median TPM — %s (not patient RNA)"
                    % args.cancer_type
                )
        elif has_direct_input(args) and not getattr(args, 'bam', None):
            lines.append("Expression source: DNA-only translation (no patient RNA-seq BAM supplied)")
        if provenance:
            for source_input in provenance:
                scope = source_input.scope
                lines.append(
                    "  %s: patient=%s, sample=%s, library=%s, timepoint=%s, reference=%s, annotation=%s"
                    % (source_input.path, scope.patient_id or 'unknown', scope.sample_id or 'unknown',
                       scope.library_id or 'unknown', scope.timepoint or 'unknown',
                       scope.reference_assembly or 'unknown', scope.annotation or 'unknown'))
                lines.append("    Declared genotype: %s; report coverage: %s" % (
                    ', '.join(scope.mhc_alleles) if scope.mhc_alleles else 'unknown',
                    ', '.join(source_input.observed_mhc_alleles) or 'none'))
    else:
        lines.append("Input: full pipeline")
        for label, attr in (("vcf", "vcf"), ("bam", "bam")):
            val = getattr(args, attr, None)
            if val:
                formatted = ", ".join(str(item) for item in val) if isinstance(val, (list, tuple)) else str(val)
                lines.append("  %s: %s" % (label, formatted))

    alleles = resolve_target_alleles(args, state=state)
    if alleles:
        inferred = (
            state.inferred_mhc_alleles
            if state is not None and state.inferred_mhc_alleles
            else getattr(args, '_inferred_mhc_alleles_from_lens', None)
        )
        declared = any(p.scope.mhc_alleles is not None for p in provenance)
        from ..external_rescoring import normalize_external_prediction_mode
        raw_policy_for_note = getattr(args, 'external_policy', None)
        if raw_policy_for_note is None:
            raw_policy_for_note = getattr(args, 'external_predictions', 'keep')
        mode_for_note = normalize_external_prediction_mode(raw_policy_for_note)
        if source == 'external' and mode_for_note == 'fresh':
            note = " (fresh prediction targets)"
        elif source == 'external' and mode_for_note == 'additive':
            note = " (additive prediction targets)"
        elif declared:
            note = " (declared genotype)"
        elif source == 'external' and inferred:
            note = " (inferred from report)"
        else:
            note = ""
        lines += ["", "MHC alleles%s: %s" % (note, ", ".join(alleles))]

    antigen_summary = getattr(patient_info, 'antigen_summary', None)
    if antigen_summary is not None:
        lines += ['', 'Experimental antigen design']
    if patient_info is not None and getattr(patient_info, 'cta_expression_summary', None) is not None:
        summary = patient_info.cta_expression_summary
        lines += ['', 'CTA expression targets:',
                  '  input expression features: %d' % summary['input_features'],
                  '  admitted CTA proteins:     %d' % summary['admitted_targets'],
                  '  with selected regions:     %d' % summary['selected_targets'],
                  '  measurement level / units: %s / %s' % (
                      summary['measurement_level'], summary['expression_unit'])]
    elif antigen_summary is not None:
        lines += [
            'Resolved antigen records: %d' % antigen_summary['resolved_records'],
            'Admitted antigen records: %d' % antigen_summary['admitted_records'],
            'Held-out antigen records: %d' % antigen_summary['held_out_records'],
            'Antigen records by source kind: ' + ', '.join(
                f'{kind}: {count}' for kind, count in antigen_summary['by_kind'].items()),
            'Ranked antigen sources: %d' % antigen_summary['ranked_sources'],
            'Candidate groups without resolved antigen records: %d' % antigen_summary['unresolved_candidate_groups'],
        ]
        lines += ['Isovar source: ' + row for row in antigen_summary.get('isovar_inputs', ())]
    elif patient_info is not None:
        lines += [
            "",
            "Antigen counts:",
            "  variants with antigens:    %d" % (
                patient_info.num_somatic_variants or 0),
            "  with resolved transcript:  %d" % (
                patient_info.num_coding_effect_variants or 0),
            "  with RNA support:          %d" % (
                patient_info.num_variants_with_rna_support or 0),
            "  with vaccine peptide(s):   %d" % (
                patient_info.num_variants_with_vaccine_peptides or 0),
        ]

    if products is not None:
        from ..assembly_antigens import summarize_products
        lines += ['', 'Emitted products:']
        for modality, constructed in products.items():
            counts = summarize_products(constructed)
            lines.append('  %s: constructs %d (%d unique sequences); antigen slots %d; '
                         'unique antigen sequences: %s' % (
                             modality, counts['constructs'], counts['unique_construct_sequences'],
                             counts['antigen_slots'], counts['unique_antigen_sequences']
                             if counts['unique_antigen_sequences'] is not None else 'unavailable'))
            if counts['source_candidates']:
                lines.append('    recorded source events: %d; candidate mappings without an event: %d; '
                             'shared evidence groups: %d' % (
                                 counts['source_events'], counts['source_candidates_without_event'],
                                 counts['evidence_groups']))
        lines.append('  Related alternative sequences do not establish independent target coverage.')

    if oncovirus_classification is not None and (
        getattr(args, 'viral_antigens_fasta', None)
        or oncovirus_classification.get('viral_ligand_count', 0) > 0
    ):
        lines += [
            '',
            'Oncovirus catalog: %s (%d viral ligand(s) matched out of %d classified)'
            % (
                oncovirus_classification.get('catalog_source', 'unknown'),
                oncovirus_classification.get('viral_ligand_count', 0),
                oncovirus_classification.get('classified_ligand_count', 0),
            ),
        ]
        for match in oncovirus_classification.get('viral_ligands', ()):
            lines.append(
                '  %s -> %s %s (%s)'
                % (
                    match['peptide'],
                    match.get('virus', '') or 'viral',
                    match.get('protein', ''),
                    match.get('target_class', 'on_target_viral'),
                )
            )
    from ..prediction_policy import prediction_summary
    effective_pred_cfg = (
        state.effective_prediction_configuration
        if state is not None and state.effective_prediction_configuration
        else getattr(args, '_effective_prediction_configuration', {})
    )
    stages = prediction_summary(effective_pred_cfg)
    if stages:
        lines += ['', 'Effective prediction configuration:']
        for stage in stages:
            lines.append('  %s: %s' % (stage['stage'], stage['status']))
            lines += ['    ' + detail for detail in stage['details']]
    lines += ["", "Outputs (relative to this directory):"]
    for label, attr in (
            ("ranked candidates", "output_csv"),
            ("ranked workbook", "output_xlsx_report"),
            ("prediction table", "output_neoepitope_report"),
            ("native evidence", "output_epitopes"),
            ("policy exports", "output_policy_dir"),
            ("input predictions", "output_input_predictions"),
            ("tumor board report", "output_tumor_board_dossier"),
            ("safety exclusions HTML", "output_safety_exclusions_html"),
            ("safety exclusions CSV", "output_safety_exclusions_csv"),
            ("safety audit JSON", "output_safety_audit_json"),
            ("JSON data", "output_json_file"),
            ("HTML report", "output_html_report"),
            ("ASCII report", "output_ascii_report"),
            ("PDF report", "output_pdf_report")):
        path = getattr(args, attr, '') or ''
        if path:
            lines.append("  %-18s %s" % (
                label + ":", os.path.relpath(path, output_dir)))
    vaccine_types = resolve_vaccine_types(args)
    for vtype in vaccine_types:
        target_dir = vaccine_target_dir(output_dir, vtype, vaccine_types)
        if target_dir:
            lines.append("  %-18s %s/  (constructs)" % (
                vtype + ":", os.path.relpath(target_dir, output_dir)))

    summary_path = os.path.join(output_dir, "run_summary.txt")
    with open(summary_path, 'w') as f:
        f.write("\n".join(lines) + "\n")
    logger.info("Wrote run summary to %s", summary_path)


def confirm_output_dir_overwrite(args):
    """Confirm before writing into an existing, non-empty --output-dir.

    Interactive (TTY) runs get a ``y/N`` prompt and abort on anything
    but yes. Non-interactive / batch runs don't prompt (that would hang
    a pipeline) — they proceed with a visible WARNING; pass
    ``--force-overwrite`` to silence it. A missing or empty directory
    needs no confirmation.
    """
    output_dir = getattr(args, 'output_dir', '') or ''
    if not output_dir or not os.path.isdir(output_dir) or not os.listdir(
            output_dir):
        return
    if getattr(args, 'force_overwrite', False):
        logger.info(
            "--output-dir %r exists and is non-empty; --force-overwrite "
            "set, writing into it.", output_dir)
        return
    if not (sys.stdin.isatty() and sys.stderr.isatty()):
        logger.warning(
            "--output-dir %r already exists and is non-empty; writing "
            "into it (non-interactive run — pass --force-overwrite to "
            "silence this warning).", output_dir)
        return
    try:
        reply = input(
            "Output directory %r already exists and is non-empty. "
            "Vaxrank will write into it, overwriting any files with the "
            "same names (other files are left in place). Continue? "
            "[y/N] " % output_dir)
    except EOFError:
        reply = ''
    if reply.strip().lower() not in ('y', 'yes'):
        logger.error("Aborted: --output-dir %r left untouched.", output_dir)
        sys.exit(1)


_LOGGING_SCOPE_LOCAL = threading.local()


def _iter_live_loggers():
    root = logging.getLogger()
    yield root
    for candidate in list(logging.Logger.manager.loggerDict.values()):
        if isinstance(candidate, logging.Logger):
            yield candidate


def _snapshot_logging_state():
    snapshot = {}
    existing_handler_ids = set()
    for log_obj in _iter_live_loggers():
        handlers = list(log_obj.handlers)
        snapshot[log_obj] = (handlers, log_obj.level, log_obj.propagate, log_obj.disabled)
        for handler in handlers:
            existing_handler_ids.add(id(handler))
    return snapshot, existing_handler_ids


def _restore_logging_state(snapshot, existing_handler_ids):
    added_handlers = {}
    for log_obj in _iter_live_loggers():
        for handler in list(log_obj.handlers):
            if id(handler) not in existing_handler_ids:
                added_handlers[id(handler)] = handler
    for log_obj, (handlers, level, propagate, disabled) in snapshot.items():
        log_obj.handlers[:] = handlers
        log_obj.setLevel(level)
        log_obj.propagate = propagate
        log_obj.disabled = disabled
    for log_obj in _iter_live_loggers():
        if log_obj not in snapshot:
            log_obj.handlers[:] = [
                h for h in log_obj.handlers if id(h) in existing_handler_ids
            ]
    for handler in added_handlers.values():
        try:
            handler.flush()
        except (OSError, ValueError):
            pass
        try:
            handler.close()
        except (OSError, ValueError):
            pass


@contextmanager
def preserve_logging_state():
    """Snapshot and restore stdlib logging handlers/levels around a CLI invocation.

    ``configure_logging`` calls ``logging.config.fileConfig``, which binds
    console ``StreamHandler`` instances to the active ``sys.stdout`` and opens
    a ``FileHandler`` on ``args.log_path``. Restoring the prior logger state on
    exit prevents captured test streams from outliving their capture context
    and leaking ``ValueError: I/O operation on closed file`` into subsequent
    operations (openvax/vaxrank#882).
    """
    snapshot, existing_handler_ids = _snapshot_logging_state()
    try:
        yield
    finally:
        _restore_logging_state(snapshot, existing_handler_ids)


def configure_logging(args):
    log_path = os.fspath(args.log_path)
    log_dir = os.path.dirname(log_path)
    if log_dir:
        os.makedirs(log_dir, exist_ok=True)

    console_level = "DEBUG" if getattr(args, "verbose", False) else "INFO"
    logging.config.dictConfig(
        {
            "version": 1,
            "disable_existing_loggers": True,
            "formatters": {
                "simpleFormatter": {
                    "format": "%(asctime)s - %(name)s:%(lineno)s - %(levelname)s - %(message)s",
                },
            },
            "handlers": {
                "consoleHandler": {
                    "class": "logging.StreamHandler",
                    "level": console_level,
                    "formatter": "simpleFormatter",
                    "stream": "ext://sys.stderr",
                },
                "consoleHandlerCritical": {
                    "class": "logging.StreamHandler",
                    "level": "CRITICAL",
                    "formatter": "simpleFormatter",
                    "stream": "ext://sys.stderr",
                },
                "fileHandler": {
                    "class": "logging.FileHandler",
                    "level": "DEBUG",
                    "formatter": "simpleFormatter",
                    "filename": log_path,
                    "mode": "w",
                },
            },
            "root": {
                "level": "INFO",
                "handlers": ["consoleHandlerCritical"],
            },
            "loggers": {
                "vaxrank": {
                    "level": "DEBUG",
                    "handlers": ["consoleHandler", "fileHandler"],
                    "propagate": False,
                },
                "isovar": {
                    "level": "DEBUG",
                    "handlers": ["consoleHandler", "fileHandler"],
                    "propagate": False,
                },
                "varcode": {
                    "level": "DEBUG",
                    "handlers": ["consoleHandler", "fileHandler"],
                    "propagate": False,
                },
                "pyensembl": {
                    "level": "DEBUG",
                    "handlers": ["consoleHandler"],
                    "propagate": False,
                },
                "mhctools": {
                    "level": "DEBUG",
                    "handlers": ["consoleHandler", "fileHandler"],
                    "propagate": False,
                },
                "datacache": {
                    "level": "DEBUG",
                    "handlers": ["consoleHandler", "fileHandler"],
                    "propagate": False,
                },
            },
        }
    )


def resolve_ensembl_release(args):
    """Select a release without changing an explicit species/build/release pin."""
    ensembl_release = getattr(args, 'ensembl_release', None)
    requested = getattr(args, 'genome', None)
    if isinstance(requested, str) and requested.isdecimal():
        requested = int(requested)
        if ensembl_release is None:
            args.ensembl_release = ensembl_release = requested
    if ensembl_release is not None:
        import pyensembl
        if requested is None:
            args.genome = pyensembl.EnsemblRelease(ensembl_release)
        else:
            from ..input_scope import resolve_input_genome
            # Use the same release grammar as Varcode's genome resolver, including
            # aliases and dated releases, without confusing assembly suffixes for pins.
            import varcode.reference as varcode_reference
            split_release = (
                getattr(varcode_reference, 'split_release', None)
                or getattr(varcode_reference, '_split_release')
            )
            reference = resolve_input_genome(requested)
            pinned_release = (split_release(requested)[1] if isinstance(requested, str)
                              else getattr(reference, 'release', None))
            if pinned_release is not None:
                if pinned_release != ensembl_release:
                    raise ValueError(f'--ensembl-release {ensembl_release} conflicts with '
                                     f'--genome annotation release {pinned_release}; '
                                     'use matching releases or specify an unpinned assembly')
                args.genome = reference
                logger.info("Using Ensembl release %s", ensembl_release)
                return
            species = getattr(reference, 'species', None)
            if species is None:
                raise ValueError('Cannot select an Ensembl release for a genome without species metadata')
            selected = pyensembl.EnsemblRelease(ensembl_release, species=species)
            if selected.reference_name != reference.reference_name:
                raise ValueError(f'Ensembl release {ensembl_release} uses {selected.reference_name}, '
                                 f'which conflicts with requested genome {reference.reference_name}')
            args.genome = selected
        logger.info("Using Ensembl release %d", ensembl_release)


def run_cli(args_list=None):
    """
    Rank personalized cancer neoantigens from somatic variants + tumor
    RNA (or a pre-computed LENS / pVACseq report) and emit the ranked
    candidates as one or more vaccine types plus optional analysis
    reports.

    Inputs (one of):
      - --vcf + --bam: full pipeline (variant calling → Isovar
        transcript assembly → MHC prediction → ranking)
      - --external-input: external neoepitope report (LENS, pVACseq,
        Exacto, Topiary, or native dataset), skipping genome stages

    Vaccine-type dispatch is multi-valued (``--vaccine-type``;
    default ``[peptide, mrna]``). Each active type's writer fires when
    ``--output-dir`` is set. Single-mode runs land directly in the
    directory; multi-mode runs land in per-modality subdirs.

    Example (full pipeline, peptide vaccine):

        vaxrank \\
            --vcf somatic.vcf \\
            --bam rnaseq.bam \\
            --mhc-predictor netmhc \\
            --mhc-alleles HLA-A*02:01 \\
            --vaccine-peptide-length 25 \\
            --vaccine-type peptide \\
            --output-pdf-report report.pdf \\
            --output-dir vaccine_out/

        # Writes vaccine_out/{vaccine.fasta,manifest.json,order_form.csv}

    Example (both modalities at once):

        vaxrank ... --vaccine-type peptide mrna --output-dir vaccine_out/

        # Writes vaccine_out/peptide/... and vaccine_out/mrna/...

    Example (LENS-driven mRNA design):

        vaxrank \\
            --external-input patient.lens.tsv \\
            --vaccine-type mrna \\
            --output-dir mrna_out/
    """
    if args_list is None and "_ARGCOMPLETE" in os.environ:
        from .completion import autocomplete_vaxrank

        autocomplete_vaxrank()

    if args_list is None:
        args_list = sys.argv[1:]

    if not args_list:
        print_bare_summary()
        return None
    handled, args_list = resolve_command_line(args_list)
    if handled:
        return None
    args = _lazy("parse_vaxrank_args")(args_list)
    from collections import deque

    runs = deque(rna_sample_runs(args))
    scope = nullcontext() if getattr(_LOGGING_SCOPE_LOCAL, 'in_main', False) else preserve_logging_state()
    with scope:
        while runs:
            run = runs.popleft()  # Release each dataset before ranking the next sample.
            _run_parsed_cli(run, args_list)
            print_outputs_written(run)


def rna_sample_runs(args):
    """Plan independent outputs and validate inputs for every sample before ranking."""
    from argparse import Namespace
    from copy import deepcopy
    from pathlib import Path
    from .arg_parser import select_rna_sample

    samples = getattr(args, 'rna_samples', ())
    if not samples:
        return [args]
    from isovar import normal_rna_paths

    controls = normal_rna_paths(
        getattr(args, 'normal_bam', None), getattr(args, 'normal_cram_reference', None),
        sample_ids=[sample.sample_id for sample in samples],
        tumor_paths=(lib.path for sample in samples for lib in sample.libraries),
    )
    template = Namespace(**{k: v for k, v in vars(args).items() if k != 'rna_samples'})
    runs = []
    seen = set()
    for sample in samples:
        sid = sample.sample_id
        if sid in ('.', '..') or Path(sid).name != sid or sid.casefold() in seen:
            raise ValueError(f"Unsafe or colliding RNA sample directory name: {sid!r}")
        seen.add(sid.casefold())
        run = deepcopy(template)
        select_rna_sample(run, sample)
        vars(run).update(controls.get(sid, {}))
        if run.output_dir:
            directory = Path(run.output_dir) / sid
            if directory.is_symlink():
                raise ValueError(f"RNA sample output directory is a symlink: {directory}")
            run.output_dir = str(directory)
        if 'log_path' not in run._explicit_cli_args:
            run.log_path = 'python.{sample_id}.log'
        for attr in (*_OUTPUT_FILE_FLAGS, 'output_policy_dir', 'log_path', 'mhc_allele_status'):
            path = getattr(run, attr, None)
            if not path:
                continue
            if '{sample_id}' not in path and attr != 'mhc_allele_status':
                raise ValueError(f"--{attr.replace('_', '-')} must include {{sample_id}} "
                                 "for separate RNA samples")
            setattr(run, attr, path.replace('{sample_id}', sid))
        validate_input_paths(run)
        validate_output_destinations(run)
        runs.append(run)
    # Reject cross-sample output-vs-output and output-vs-input collisions
    # before launching any sample (#1162, #1357).
    all_outputs: list[tuple[str, str, str]] = []
    all_managed_dirs: list[tuple[str, str]] = []
    all_input_files: list[tuple[str, str, str]] = []
    all_input_dirs: list[tuple[str, str]] = []
    for sample, run in zip(samples, runs):
        file_owners, managed_dirs = collect_planned_output_files(run)
        for owner, raw_path in file_owners:
            all_outputs.append((f"{sample.sample_id}:{owner}", raw_path, _canonical_path(raw_path)))
        for dir_owner, raw_dir in managed_dirs:
            all_managed_dirs.append((f"{sample.sample_id}:{dir_owner}", _canonical_path(raw_dir)))
        input_files, input_dirs = collect_local_input_paths(run)
        for in_owner, in_raw in input_files:
            all_input_files.append((f"{sample.sample_id}:{in_owner}", in_raw, _canonical_path(in_raw)))
        for in_dir_owner, in_dir_raw in input_dirs:
            all_input_dirs.append((f"{sample.sample_id}:{in_dir_owner}", _canonical_path(in_dir_raw)))

    seen_by_canon: dict[str, str] = {}
    seen_entries: list[tuple[str, str, str]] = []
    for labeled, raw_path, canon in all_outputs:
        prev_owner = seen_by_canon.get(canon)
        if prev_owner is None and os.path.exists(raw_path):
            for existing_owner, existing_raw, existing_canon in seen_entries:
                if _same_resolved_path(raw_path, canon, existing_raw, existing_canon):
                    prev_owner = existing_owner
                    break
        if prev_owner is not None:
            raise ValueError(
                "%s and %s must use different output files (both resolve to %r)"
                % (prev_owner, labeled, canon)
            )
        for dir_owner, canon_dir in all_managed_dirs:
            if _path_is_within_dir(canon, canon_dir):
                raise ValueError(
                    "%s and %s must use different output files (%r collides with %r)"
                    % (dir_owner, labeled, canon, canon_dir)
                )
        for in_owner, in_raw, in_canon in all_input_files:
            if _same_resolved_path(raw_path, canon, in_raw, in_canon):
                raise ValueError(
                    "%s must not overwrite input %s (both resolve to %r)"
                    % (labeled, in_owner, canon)
                )
        for in_dir_owner, in_dir_canon in all_input_dirs:
            if _path_is_within_dir(canon, in_dir_canon):
                raise ValueError(
                    "%s must not write inside input directory %s (%r is inside %r)"
                    % (labeled, in_dir_owner, canon, in_dir_canon)
                )
        seen_by_canon[canon] = labeled
        seen_entries.append((labeled, raw_path, canon))
    return runs


def print_outputs_written(args):
    """Close a run with one list of what it wrote, not a dozen scattered log lines."""
    output_dir = getattr(args, 'output_dir', '') or ''
    types = resolve_vaccine_types(args)
    constructs = [(vtype + ' constructs', vaccine_target_dir(output_dir, vtype, types))
                  for vtype in types] if output_dir else []
    block = format_outputs_block(written_outputs(args, constructs))
    if block:
        print("\n" + block, end="", file=sys.stderr)


def public_serializable_args(args_or_dict):
    """Return a clean dict of public CLI arguments, excluding internal runtime state."""
    mapping = vars(args_or_dict) if not isinstance(args_or_dict, dict) else args_or_dict
    return {
        key: value
        for key, value in mapping.items()
        if not key.startswith('_') and key != 'rna_sample'
    }


def sync_selected_candidate_counts(patient_info, ranked):
    """Synchronize selected-candidate counts on *patient_info* with *ranked*."""
    if patient_info is None:
        return
    selected_count = sum(bool(peptides) for _, peptides in ranked)
    patient_info.num_variants_with_vaccine_peptides = selected_count
    if isinstance(getattr(patient_info, 'antigen_summary', None), dict):
        patient_info.antigen_summary = {
            **patient_info.antigen_summary,
            'ranked_sources': selected_count,
        }


def write_ranked_json_report(args, data):
    """Serialize final post-selection ranked JSON using public args only (#1164)."""
    output_json = getattr(args, 'output_json_file', None)
    if not output_json:
        return
    payload = dict(data)
    raw_args = payload.get('args')
    payload['args'] = public_serializable_args(
        raw_args if isinstance(raw_args, dict) else args
    )
    _lazy("ensure_parent_dir")(output_json)
    with open(output_json, 'w') as stream:
        stream.write(serialize_json_nan_tolerant(payload))
    logger.info('Wrote JSON report data to %s', output_json)


def _load_ranked_input_data(args, *, state=None):
    """Resolve one policy and rank all direct, imported or saved evidence."""
    from types import SimpleNamespace
    from ..external_input import load_ranked_run

    if state is None:
        state = RunState()
    merged_config = _lazy("load_vaxrank_config")(args, state=state)
    epitope_config = epitope_config_from_args(
        args, merged_config=merged_config)
    if not has_epitope_config_overrides(args, merged_config):
        epitope_config = None  # Use a saved input policy, or the ordinary defaults.
    vaccine_config = vaccine_config_from_args(
        args, merged_config=merged_config)
    # Keep actual CLI choices before resolved defaults are materialized on
    # args. Native replay restores its construct defaults underneath them.
    state.external_vaccine_overrides = SimpleNamespace(**vars(args))
    if 'peptide' in resolve_vaccine_types(args):
        manufacturability_config = manufacturability_config_from_args(
            args, merged_config=merged_config)
    else:
        manufacturability_config = None
    args.vaccine_peptide_length = vaccine_config.preferred_peptide_length
    args.num_epitopes_per_vaccine_peptide = (
        vaccine_config.num_target_epitopes_to_keep)
    args.max_vaccine_peptides_per_variant = (
        vaccine_config.max_vaccine_peptides_per_variant)
    args.included_lens_sources = list(
        vaccine_config.included_lens_sources
    )

    run = load_ranked_run(
        args,
        epitope_config=epitope_config,
        vaccine_config=vaccine_config,
        manufacturability_config=manufacturability_config,
        state=state,
        direct_runner=_invoke_entry_direct_runner,
        build_report_frame=bool(getattr(args, 'output_neoepitope_report', None)),
    )
    if run is None:
        raise ValueError('No antigen input supplied; provide direct variants, an antigen input or a saved report')
    dataset = run.dataset
    if dataset is not None:
        if getattr(args, 'cancer_type', None):
            dataset.selection['cancer_context'] = {
                'cancer_type': args.cancer_type, 'cancer_lineage': getattr(args, 'cancer_lineage', None)}
        elif dataset.selection.get('cancer_context'):
            context = dataset.selection['cancer_context']
            args.cancer_type = context['cancer_type']
            args.cancer_lineage = context.get('cancer_lineage')
    data = dict(
        variants=run.ranked,
        patient_info=run.patient_info,
        args=public_serializable_args(args),
        dna_vaf_by_variant=run.dna_vaf_by_variant,
    )
    return data, run


def _invoke_entry_direct_runner(args, *, state=None, **kwargs):
    """Call module-level ``run_vaxrank_from_parsed_args`` respecting test patches."""
    import inspect

    fn = globals()['run_vaxrank_from_parsed_args']
    if state is not None:
        try:
            sig = inspect.signature(fn)
            accepts_state = 'state' in sig.parameters
        except (TypeError, ValueError):
            accepts_state = False
        if accepts_state:
            kwargs['state'] = state
    return fn(args, **kwargs)


def export_post_assembly_artifacts(
    args,
    *,
    ranked_variants_with_vaccine_peptides,
    patient_info,
    source,
    products,
    dataset,
    export_keys,
    args_for_report,
    data,
    processing_predictions_by_key,
    mhc_status_audit,
    tumor_board_dossier,
    dossier_path,
    tumor_board_overrides_audit,
    interactive_review,
    oncovirus_classification,
    state,
):
    """Persist post-assembly datasets, summaries, dossiers, and reports concurrently.

    Prepares all read-only structures on the calling thread, overlaps
    independent I/O writes (Parquet dataset, AntigenDataset, run summary, tumor
    board dossier, ASCII and HTML reports) across a bounded thread pool, and
    runs WeasyPrint PDF layout on the calling thread so macOS CoreText/Pango
    stays main-thread-safe while overlapping with disk serialization.
    """
    export_dataset = None
    if dataset is not None and args.output_epitopes:
        from ..report import recorded_source_ranking

        export_dataset = dataset
        export_dataset.selection['source_ranking'] = recorded_source_ranking(
            ranked_variants_with_vaccine_peptides,
            export_dataset.selection.get('source_evidence', {}),
        )
        if export_keys is not None:
            logger.info(
                "Writing a ranked prediction subset without full design replay to %s",
                args.output_epitopes,
            )
            export_dataset = export_dataset.prediction_subset(export_keys)

    antigen_dataset = None
    if getattr(args, 'output_antigens', None):
        from ..antigen_input import AntigenDataset

        if dataset is None:
            raise ValueError('Antigen export requires resolved native input evidence')
        antigen_dataset = AntigenDataset.from_epitope_dataset(dataset)

    need_templates = bool(
        args.output_ascii_report or args.output_html_report or args.output_pdf_report
    )
    template_data = None
    if need_templates:
        product_files = {}
        output_dir = getattr(args, 'output_dir', None)
        if output_dir:
            types = resolve_vaccine_types(args)
            for modality in products:
                directory = vaccine_target_dir(output_dir, modality, types)
                names = (
                    ('vaccine.fasta', 'manifest.json', 'order_form.csv')
                    if modality == 'peptide'
                    else (
                        'full.fasta',
                        'cds.fasta',
                        'no_polyA.fasta',
                        'manifest.json',
                        'mrna-sequence-parts.csv',
                    )
                )
                product_files[modality] = [
                    os.path.relpath(os.path.join(directory, name), output_dir)
                    for name in names
                ]
        template_data = _lazy("TemplateDataCreator")(
            ranked_variants_with_vaccine_peptides=ranked_variants_with_vaccine_peptides,
            patient_info=patient_info,
            final_review=getattr(args, 'output_final_review', '') or '',
            reviewers=getattr(args, 'output_reviewed_by', '') or '',
            args_for_report=args_for_report,
            input_json_file=getattr(args, 'input_json_file', None),
            dna_vaf_by_variant=data.get('dna_vaf_by_variant') or {},
            processing_predictions_by_key=processing_predictions_by_key,
            products=products,
            product_files=product_files,
            candidate_details=getattr(args, 'report_candidate_details', False),
            source_evidence=(
                dataset.selection.get('source_evidence', {}) if dataset is not None else {}
            ),
            selection=(dataset.selection if dataset is not None else {}),
            host_reference=getattr(dataset, 'host_reference', None),
            mhc_allele_status=mhc_status_audit,
            tumor_board_dossier=tumor_board_dossier,
            tumor_board_overrides_audit=tumor_board_overrides_audit,
            interactive_review_html=interactive_review,
            prediction_configuration=state.effective_prediction_configuration,
            proxy_expression_summary=state.proxy_expression_summary,
            run_provenance=state.provenance_arguments(),
        ).compute_template_data()

    bg_tasks = []
    if dossier_path and tumor_board_dossier is not None:
        from ..tumor_board import write_tumor_board_dossier

        def _write_dossier():
            write_tumor_board_dossier(tumor_board_dossier, dossier_path)
            logger.info("Wrote tumor board report to %s", dossier_path)

        bg_tasks.append(_write_dossier)
    if export_dataset is not None:
        bg_tasks.append(lambda: export_dataset.save(args.output_epitopes))
    if antigen_dataset is not None:
        bg_tasks.append(lambda: antigen_dataset.save(args.output_antigens))
    bg_tasks.append(
        lambda: write_run_summary(
            args,
            patient_info,
            source,
            products=products,
            oncovirus_classification=oncovirus_classification,
            state=state,
        )
    )
    if template_data is not None and args.output_ascii_report:
        bg_tasks.append(
            lambda: _lazy("make_ascii_report")(
                template_data=template_data,
                ascii_report_path=args.output_ascii_report,
            )
        )
    if template_data is not None and args.output_html_report:
        bg_tasks.append(
            lambda: _lazy("make_html_report")(
                template_data=template_data,
                html_report_path=args.output_html_report,
            )
        )

    run_pdf_on_main = bool(template_data is not None and args.output_pdf_report)
    if len(bg_tasks) > 1 or (bg_tasks and run_pdf_on_main):
        with ThreadPoolExecutor(
            max_workers=min(4, len(bg_tasks)),
            thread_name_prefix="vaxrank-export",
        ) as pool:
            futures = [pool.submit(task) for task in bg_tasks]
            pdf_error = None
            if run_pdf_on_main:
                try:
                    _lazy("make_pdf_report")(
                        template_data=template_data,
                        pdf_report_path=args.output_pdf_report,
                        backend=args.pdf_backend,
                    )
                except BaseException as exc:
                    pdf_error = exc
            bg_error = None
            for future in futures:
                try:
                    future.result()
                except BaseException as exc:
                    if bg_error is None:
                        bg_error = exc
            if pdf_error is not None:
                raise pdf_error
            if bg_error is not None:
                raise bg_error
    else:
        for task in bg_tasks:
            task()
        if run_pdf_on_main:
            _lazy("make_pdf_report")(
                template_data=template_data,
                pdf_report_path=args.output_pdf_report,
                backend=args.pdf_backend,
            )

    warn_if_no_vaccine_peptides(
        patient_info,
        source_evidence=(
            dataset.selection.get('source_evidence') if dataset is not None else None
        ),
    )


def _run_parsed_cli(args, args_list):
    with ExitStack() as cleanup:
        return run_parsed_cli(args, args_list, cleanup=cleanup)


def run_parsed_cli(args, args_list, *, cleanup):
    if getattr(args, 'reference_context', None):
        from ..external_rescoring import cta_gene_expression_path
        direct = any(getattr(args, name, None) for name in ('vcf', 'maf', 'variant', 'json_variants'))
        external = any(getattr(args, name, None) for name in (
            'fusions', 'input_antigens', 'input_isovar', 'external_input', 'input_manifest'
        )) or bool(cta_gene_expression_path(args))
        if not direct or (external and not getattr(args, 'input_manifest', None)):
            raise ValueError('--reference-context requires direct variants; pooled inputs also require --input-manifest')
    # Fail fast on unsupported direct DNA clonality flag combinations (#991)
    if getattr(args, 'tumor_purity', None) is not None and not (0.0 < float(args.tumor_purity) <= 1.0):
        raise ValueError(f"--tumor-purity must be in (0.0, 1.0], got {args.tumor_purity!r}")
    if getattr(args, 'tumor_purity', None) is not None and getattr(args, 'purity_evidence', None) is not None:
        raise ValueError("--tumor-purity and --purity-evidence are mutually exclusive.")
    if getattr(args, 'purity_aliquot_id', None) is not None and getattr(args, 'purity_evidence', None) is None:
        raise ValueError("--purity-aliquot-id requires --purity-evidence.")
    if getattr(args, 'allow_rna_purity_proxy', False) and getattr(args, 'purity_evidence', None) is None:
        raise ValueError("--allow-rna-purity-proxy requires --purity-evidence.")
    if (
        getattr(args, 'cn_segments', None) is not None
        and getattr(args, 'tumor_purity', None) is None
        and getattr(args, 'purity_evidence', None) is None
    ):
        from pathlib import Path
        from ..clonality import load_sequenza_segments
        seg_p = Path(args.cn_segments)
        confints_cand = (
            seg_p.with_name(seg_p.name[:-len("_segments.txt")] + "_confints_CP.txt")
            if seg_p.name.endswith("_segments.txt") else None
        )
        seq_purity = None
        if confints_cand is not None and confints_cand.is_file():
            _, seq_purity, _ = load_sequenza_segments(seg_p, confints_path=confints_cand)
        if seq_purity is None or not (0.0 < float(seq_purity) <= 1.0):
            raise ValueError(
                "--cn-segments requires --tumor-purity or --purity-evidence "
                "(unless cellularity is provided in a companion Sequenza *_confints_CP.txt)."
            )
    if (
        getattr(args, 'clonality_mode', None) is not None
        and not (getattr(args, 'clonality_input', None) or [])
        and getattr(args, 'tumor_purity', None) is None
        and getattr(args, 'purity_evidence', None) is None
        and getattr(args, 'cn_segments', None) is None
        and not any(
            getattr(args, name, None)
            for name in ('input_antigens', 'input_json_file', 'external_input', 'input_manifest')
        )
    ):
        raise ValueError(
            "--clonality-mode requires --clonality-input, --tumor-purity, "
            "--purity-evidence (with optional --cn-segments), or saved native clonality evidence."
        )
    # Manufacturability default depends on whether peptide is one of
    # the active vaccine types: those metrics (GRAVY / Cys content /
    # N-terminal Q / Asp-Pro bonds) apply to peptide synthesis but
    # not to mRNA constructs (translated in vivo). Show the section
    # when peptide is being designed; hide it when only mRNA. Users
    # can force either way via the explicit flags. Reuse
    # ``resolve_vaccine_types`` so the shape-tolerance and dedup
    # logic lives in exactly one place.
    if getattr(args, 'manufacturability', None) is None and not getattr(args, 'input_json_file', None):
        args.manufacturability = 'peptide' in resolve_vaccine_types(args)
    # When ``--output-dir`` is set, auto-fill the canonical
    # CSV / JSON output paths inside the directory so a user
    # who passes just ``--output-dir mydir/`` gets the full
    # bundle (FASTAs + manifest + ranked-peptides CSV +
    # JSON dump) without listing every flag. Explicit
    # ``--output-csv`` / ``--output-json-file`` paths win.
    explicit_pdf = bool(getattr(args, 'output_pdf_report', None))
    populate_default_output_paths(args)
    from ..external_rescoring import cta_gene_expression_path
    if (cta_gene_expression_path(args)
            and getattr(args, 'output_dir', None)
            and not getattr(args, 'output_cta_admission', None)):
        args.output_cta_admission = os.path.join(args.output_dir, 'cta_admission.json')
    # Validate output collisions and destination writability BEFORE opening
    # the log file or any input/output files (#1162).
    validate_output_destinations(args)
    configure_logging(args)
    if getattr(args, 'output_pdf_report', None) and args.pdf_backend == 'weasyprint':
        from ..report import WeasyPrintUnavailable, require_weasyprint
        try:
            require_weasyprint(probe=True)
        except WeasyPrintUnavailable as error:
            if explicit_pdf:
                raise ValueError(f"--output-pdf-report: {error}") from error
            logger.warning("Skipping automatic PDF %s. %s", args.output_pdf_report, error)
            args.output_pdf_report = ''
    resolve_ensembl_release(args)

    # Fail fast when no output path is set, *before* loading inputs or
    # running predictions. Otherwise a long --external-input run silently
    # produces nothing on disk (every output is opt-in via its own
    # --output-* flag, with no default destination). Applies to both
    # the VCF/BAM pipeline path and the external-input path.
    _lazy("check_args")(args)
    log_args_summary(args)
    validate_input_paths(args)
    from ..oncovirus import classify_ranked_ligands, load_oncovirus_catalog
    viral_catalog = load_oncovirus_catalog(getattr(args, 'viral_antigens_fasta', None))
    resolved_purity_evidence = None
    if getattr(args, 'purity_evidence', None) is not None:
        from ..purity_evidence import resolve_purity_evidence
        resolved_purity_evidence = resolve_purity_evidence(
            args.purity_evidence,
            target_aliquot_id=getattr(args, 'purity_aliquot_id', None),
            allow_rna_purity_proxy=bool(getattr(args, 'allow_rna_purity_proxy', False)),
        )
        for warning_msg in resolved_purity_evidence.warnings:
            logger.warning("Purity evidence: %s", warning_msg)
    # Direct variant/RNA runs validate alleles up front; external-input runs
    # accept unparseable allele strings from legacy third-party tables.
    if getattr(args, 'bam', None) or any(
        getattr(args, name, None) for name in ('vcf', 'maf', 'variant', 'json_variants')
    ):
        _lazy("validate_allele_arguments")(args)
    # Probe explicitly requested models before the expensive input stage.
    processing_runtime = require_pepsickle_if_requested(args)
    confirm_output_dir_overwrite(args)

    # Every producer enters the same evidence scoring, selection and output
    # path. Historical report JSON remains an explicit compatibility reader.
    state = RunState()
    patient_info = None
    args_for_report = args
    report_df = None
    predictions = None
    export_keys = None
    # Assembly shares replay state across modalities. Only the independent
    # report writers run concurrently, and ExitStack joins them on errors.
    report_pool = None
    if getattr(args, 'output_dir', ''):
        report_pool = cleanup.enter_context(
            ThreadPoolExecutor(max_workers=3, thread_name_prefix="vaxrank-reports")
        )
    data = {}

    if not getattr(args, 'input_json_file', None):
        data, run = _load_ranked_input_data(args, state=state)
        report_df = run.report_df
        predictions = run.predictions
        epitope_config = run.epitope_config
        ranked_variants_with_vaccine_peptides = data['variants']
        patient_info = data['patient_info']
        if (report_df.attrs.get('saved_evidence_input')
                and not _explicit_processing_aware_requested(args)):
            args.processing_aware_annotation = False
        if not ranked_variants_with_vaccine_peptides:
            logger.warning(
                "No input candidates produced ranked vaccine peptides; "
                "writing only the per-(peptide, allele) neoepitope "
                "report (if requested).")
        # Input flags do not describe annotation needs: native antigens carry
        # source provenance, and saved mutation fragments may retain transcripts.
        _lazy("require_annotations_for_template_reports")(args, ranked_variants_with_vaccine_peptides)
        # Keep the declared genotype separate from report coverage. Only the
        # declaration can supply default alleles for new junction queries.
        if patient_info is not None:
            from ..external_input import LENS_PROVENANCE_MARKER
            state.declared_mhc_alleles = next((
                p.scope.mhc_alleles for p in patient_info.input_provenance
                if p.scope.mhc_alleles is not None), None)
            state.inferred_mhc_alleles = [
                a for a in (patient_info.mhc_alleles or [])
                if a and a != LENS_PROVENANCE_MARKER
            ]
            # Coverage selection and reporting can still use the observed
            # allele set when no complete genotype was declared.
            if state.inferred_mhc_alleles:
                alleles = state.inferred_mhc_alleles
                logger.info(
                    "%s %d MHC allele(s): %s",
                    "Declared genotype" if any(
                        p.scope.mhc_alleles is not None for p in patient_info.input_provenance)
                    else "Configured" if getattr(args, 'external_predictions', 'input') in ('fresh', 'additive')
                    else "Inferred from the report",
                    len(alleles), ", ".join(alleles))
        # Emit the same per-(peptide, allele) report for every input producer.
        prepare_output_destinations(args)
        if getattr(args, 'output_topiary_tsv', None) and state.topiary_result is not None:
            from ..epitope_logic import write_topiary_result
            state.upstream_exports['topiary_tsv'] = write_topiary_result(
                state.topiary_result, args.output_topiary_tsv
            )
        export_keys = emit_external_neoepitope_report(
            args, report_df, predictions, epitope_config, state=state, report_pool=report_pool)
        # Template reports want a dict here, not a Namespace —
        # ``public_serializable_args(args)`` matches the pipeline path's
        # ``data['args']`` shape without leaking private runtime fields.
        args_for_report = public_serializable_args(args)
        data['args'] = dict(args_for_report)
        source = 'external'
    else:
        data = ranked_vaccine_peptides_with_metadata_from_parsed_args(args, state=state)
        ranked_variants_with_vaccine_peptides = data['variants']
        patient_info = data['patient_info']
        args_for_report = data['args']
        source = 'pipeline'
        prepare_output_destinations(args)

    # Issue #249 / #272: build per-(peptide, source) ProcessingPrediction
    # records via pepsickle. Doesn't affect ranking — purely additional
    # information surfaced in the per-epitope report tables, joined in
    # at render time by ``(peptide, source, peptide_offset, predictor_name)``. On by
    # default; opt-out via --no-processing-aware-annotation.
    from ..prediction_policy import retained_processing, effective_prediction_configuration
    dataset = state.dataset
    processing_predictions_by_key = retained_processing([dataset]) if dataset is not None else {}
    from ..input_scope import validate_processing_host
    validate_processing_host(args, [getattr(source, 'genome', None)
                                    for source, _ in ranked_variants_with_vaccine_peptides], state=state)
    pepsickle_future = None
    if getattr(args, 'processing_aware_annotation', True):
        # Snapshot the immutable epitope lists and overlap the Pepsickle
        # subprocess with post-ranking policies and construct assembly (#1419).
        pepsickle_ranked = [
            (src, list(vps)) for src, vps in ranked_variants_with_vaccine_peptides
        ]
        pepsickle_preds = list(predictions or ())
        pepsickle_pool = cleanup.enter_context(
            ThreadPoolExecutor(max_workers=1, thread_name_prefix="vaxrank-pepsickle")
        )
        pepsickle_future = pepsickle_pool.submit(
            annotate_predictions_with_processing,
            pepsickle_ranked,
            pepsickle_preds,
            human_only=getattr(args, 'pepsickle_human_only', False),
            threshold=getattr(args, 'pepsickle_threshold', 0.5),
            runtime_status=processing_runtime,
        )

    # Cross-species MHC allele status / expression masking (#921, #932, #935)
    mhc_status_audit = None
    mhc_status_path = getattr(args, 'mhc_allele_status', None)
    mhc_loh_alleles = getattr(args, 'mhc_loh_alleles', None)
    detected_mhc_apm_bundle = state.detected_dna_mhc_apm_bundle
    saved_mhc_bundle_dict = (
        dataset.selection.get('mhc_allele_status_bundle')
        if dataset is not None else None
    )
    if mhc_status_path or mhc_loh_alleles or detected_mhc_apm_bundle or saved_mhc_bundle_dict:
        from ..mhc_allele_status import (
            apply_mhc_allele_status_to_ranked,
            bundle_from_dict,
            bundle_from_loh_alleles,
            load_mhc_allele_status,
            merge_mhc_allele_status_bundles,
        )
        if mhc_status_path or mhc_loh_alleles or detected_mhc_apm_bundle:
            file_bundle = load_mhc_allele_status(mhc_status_path) if mhc_status_path else None
            cli_bundle = bundle_from_loh_alleles(mhc_loh_alleles) if mhc_loh_alleles else None
            user_bundle = merge_mhc_allele_status_bundles(file_bundle, cli_bundle)
            status_bundle = merge_mhc_allele_status_bundles(
                detected_mhc_apm_bundle, user_bundle
            )
            mhc_policy = _lazy("load_vaxrank_config")(args, state=state).get('mhc_allele_status')
        elif saved_mhc_bundle_dict is not None:
            status_bundle = bundle_from_dict(saved_mhc_bundle_dict)
            mhc_policy = (
                (dataset.selection.get('mhc_allele_status_policy') if dataset is not None else None)
                or _lazy("load_vaxrank_config")(args, state=state).get('mhc_allele_status')
            )
        else:
            status_bundle = None
            mhc_policy = None
        if status_bundle is not None and not status_bundle.is_empty():
            ranked_variants_with_vaccine_peptides, mhc_status_audit = (
                apply_mhc_allele_status_to_ranked(
                    ranked_variants_with_vaccine_peptides,
                    status_bundle,
                    policy=mhc_policy,
                )
            )
            data['variants'] = ranked_variants_with_vaccine_peptides
            state.masked_mhc_alleles = list(mhc_status_audit['masked_alleles'])
            if dataset is not None:
                dataset.selection['mhc_allele_status'] = mhc_status_audit
                dataset.selection['mhc_allele_status_bundle'] = status_bundle.to_dict()
                dataset.selection['mhc_allele_status_policy'] = mhc_status_audit['policy']
            logger.info(
                "Applied MHC allele status (%d allele(s), %d masked, %d epitope(s) adjusted).",
                len(mhc_status_audit['alleles']),
                len(mhc_status_audit['masked_alleles']),
                mhc_status_audit['affected_epitope_count'],
            )

    # Multi-modality AntigenClonality integration (#4, #991, #992)
    clonality_bundle = None
    clonality_audit = None
    clonality_inputs = getattr(args, 'clonality_input', None) or []
    cn_segments_path = getattr(args, 'cn_segments', None)
    tumor_purity_arg = getattr(args, 'tumor_purity', None)
    purity_evidence_path = getattr(args, 'purity_evidence', None)
    clonality_mode_override = getattr(args, 'clonality_mode', None)
    saved_clonality_dict = (
        dataset.selection.get('clonality')
        if dataset is not None else None
    )
    direct_dna_requested = (
        cn_segments_path is not None
        or tumor_purity_arg is not None
        or purity_evidence_path is not None
    )
    if clonality_inputs or direct_dna_requested or clonality_mode_override or saved_clonality_dict:
        from pathlib import Path
        from ..clonality import (
            ClonalityBundle,
            ClonalityPolicy,
            apply_clonality_to_ranked,
            build_direct_dna_clonality_records,
            detect_and_load_clonality_file,
            load_sequenza_segments,
            merge_clonality_records,
        )
        if not (clonality_inputs or direct_dna_requested or saved_clonality_dict):
            raise ValueError(
                "--clonality-mode requires --clonality-input, --tumor-purity, "
                "--purity-evidence (with optional --cn-segments), or saved native clonality evidence."
            )
        if tumor_purity_arg is not None and not (0.0 < float(tumor_purity_arg) <= 1.0):
            raise ValueError(
                f"--tumor-purity must be in (0.0, 1.0], got {tumor_purity_arg!r}"
            )
        raw_clonality_cfg = dict(_lazy("load_vaxrank_config")(args).get('clonality') or {})
        if clonality_mode_override:
            raw_clonality_cfg['mode'] = clonality_mode_override
        elif saved_clonality_dict and not (clonality_inputs or direct_dna_requested):
            raw_clonality_cfg = dict(saved_clonality_dict.get('policy') or raw_clonality_cfg)
        clonality_policy = ClonalityPolicy.from_dict(raw_clonality_cfg)

        loaded_maps = []
        if saved_clonality_dict and not (clonality_inputs or direct_dna_requested):
            restored_bundle = ClonalityBundle.from_dict(saved_clonality_dict)
            loaded_maps.append(restored_bundle.records)
            clonality_audit = dict((dataset.selection.get('clonality_audit') if dataset is not None else None) or {})
        else:
            for cpath in clonality_inputs:
                loaded_maps.append(detect_and_load_clonality_file(cpath, policy=clonality_policy))

        direct_summary = None
        if direct_dna_requested:
            cn_segments = None
            seq_purity = None
            purity_source = "cli:--tumor-purity"
            purity_modality = "dna"
            purity_ci = None
            allow_rna_proxy = False
            aliquot_id = ""
            resolved_specimen_id = str(
                getattr(args, 'tumor_sample_name', None)
                or getattr(args, 'output_patient_id', None)
                or ""
            )
            if cn_segments_path is not None:
                seg_p = Path(cn_segments_path)
                confints_candidate = None
                if seg_p.name.endswith("_segments.txt"):
                    cand = seg_p.with_name(seg_p.name[:-len("_segments.txt")] + "_confints_CP.txt")
                    if cand.is_file():
                        confints_candidate = cand
                cn_segments, seq_purity, _ploidy = load_sequenza_segments(
                    seg_p, confints_path=confints_candidate,
                )
            if resolved_purity_evidence is not None:
                resolved_purity = resolved_purity_evidence.tumor_purity
                purity_source = resolved_purity_evidence.purity_source
                purity_modality = resolved_purity_evidence.purity_modality
                purity_ci = resolved_purity_evidence.purity_ci
                allow_rna_proxy = resolved_purity_evidence.allow_rna_purity_proxy
                aliquot_id = resolved_purity_evidence.aliquot_id
                resolved_specimen_id = resolved_purity_evidence.specimen_id or resolved_specimen_id
            else:
                resolved_purity = tumor_purity_arg
                if resolved_purity is None:
                    if seq_purity is not None and 0.0 < float(seq_purity) <= 1.0:
                        resolved_purity = float(seq_purity)
                        purity_source = f"sequenza_confints:{confints_candidate}"
                    else:
                        raise ValueError(
                            "--cn-segments requires --tumor-purity or --purity-evidence "
                            "(unless cellularity is provided in a companion Sequenza *_confints_CP.txt)."
                        )
            dna_depths = state.dna_allele_depths_by_variant or {}
            direct_records, direct_summary = build_direct_dna_clonality_records(
                ranked_variants_with_vaccine_peptides,
                dna_depths,
                tumor_purity=float(resolved_purity),
                cn_segments=cn_segments,
                cn_segments_path=str(cn_segments_path or ""),
                purity_source=purity_source,
                purity_modality=purity_modality,
                purity_ci=purity_ci,
                allow_rna_purity_proxy=allow_rna_proxy,
                specimen_id=resolved_specimen_id,
                aliquot_id=aliquot_id,
                policy=clonality_policy,
            )
            if resolved_purity_evidence is not None:
                direct_summary['purity'].update({
                    'schema': resolved_purity_evidence.to_dict()['schema'],
                    'status': resolved_purity_evidence.status,
                    'estimate_id': resolved_purity_evidence.estimate_id,
                    'assay': resolved_purity_evidence.assay,
                    'quantity': resolved_purity_evidence.quantity,
                    'units': resolved_purity_evidence.units,
                    'interval_type': resolved_purity_evidence.interval_type,
                    'is_calibrated_ci': resolved_purity_evidence.is_calibrated_ci,
                    'allow_rna_purity_proxy': resolved_purity_evidence.allow_rna_purity_proxy,
                    'qc_status': resolved_purity_evidence.qc_status,
                    'qc_flags': list(resolved_purity_evidence.qc_flags),
                    'qc_caveats': list(resolved_purity_evidence.qc_caveats),
                    'conflicts': list(resolved_purity_evidence.conflicts),
                    'warnings': list(resolved_purity_evidence.warnings),
                    'evidence_path': resolved_purity_evidence.source_path,
                })
            loaded_maps.append(direct_records)

        if saved_clonality_dict and not (clonality_inputs or direct_dna_requested or clonality_mode_override):
            clonality_bundle = ClonalityBundle.from_dict(saved_clonality_dict)
            if not clonality_audit:
                _, clonality_audit = apply_clonality_to_ranked(
                    ranked_variants_with_vaccine_peptides,
                    clonality_bundle,
                )
                if dataset is not None:
                    dataset.selection['clonality_audit'] = clonality_audit
        else:
            merged_clonality_records = merge_clonality_records(loaded_maps, policy=clonality_policy)
            clonality_bundle = ClonalityBundle(
                policy=clonality_policy,
                records=merged_clonality_records,
            )
            ranked_variants_with_vaccine_peptides, clonality_audit = apply_clonality_to_ranked(
                ranked_variants_with_vaccine_peptides,
                clonality_bundle,
            )
            if clonality_inputs and direct_dna_requested:
                clonality_audit['precedence_rule'] = 'imported_caller_over_direct_dna'
            elif direct_dna_requested:
                clonality_audit['precedence_rule'] = 'direct_dna_only'
            elif clonality_inputs:
                clonality_audit['precedence_rule'] = 'imported_caller_only'
            if clonality_inputs:
                clonality_audit['input_paths'] = [str(p) for p in clonality_inputs]
            if direct_summary is not None:
                clonality_audit['direct_dna_provenance'] = direct_summary
            data['variants'] = ranked_variants_with_vaccine_peptides
            if dataset is not None:
                dataset.selection['clonality'] = clonality_bundle.to_dict()
                dataset.selection['clonality_audit'] = clonality_audit
            logger.info(
                "Applied AntigenClonality (%s mode, %d record(s), %d dropped).",
                clonality_policy.mode,
                len(merged_clonality_records),
                len(clonality_audit.get('dropped', ())),
            )

    from ..longitudinal_observations import (
        AssayObservation,
        collect_observations,
        observation_report,
    )
    from ..tumor_single_cell import (
        TumorSingleCellReport,
        build_incomplete_single_cell_report,
        to_assay_observations,
    )

    sc_evidence_path = getattr(args, 'tumor_single_cell_evidence', None)
    saved_sc = dataset.selection.get('tumor_single_cell') if dataset is not None else None
    sc_report = None
    if sc_evidence_path:
        sc_report = TumorSingleCellReport.load(sc_evidence_path)
    elif saved_sc:
        sc_report = TumorSingleCellReport.from_dict(saved_sc)
    elif getattr(args, 'require_tumor_single_cell', False):
        expected_visits = tuple(
            v.strip()
            for v in (getattr(args, 'tumor_single_cell_expected_visits', 'T1,T2,T3') or '').split(',')
            if v.strip()
        ) or ('T1', 'T2', 'T3')
        from ..external_rescoring import external_inputs
        is_native_replay = any(fmt == 'epitopes' for fmt, _ in external_inputs(args))
        sc_report = build_incomplete_single_cell_report(
            patient_id=getattr(patient_info, 'patient_id', '') or '',
            expected_visits=expected_visits,
            archived_scope_note=(
                "Historical native-evidence replay without supplied tumor single-cell evidence."
                if is_native_replay else ""
            ),
        )
    if sc_report is not None:
        sc_dict = sc_report.to_dict()
        if dataset is not None:
            dataset.selection['tumor_single_cell'] = sc_dict
        data.setdefault('selection', {})['tumor_single_cell'] = sc_dict
        if getattr(args, 'output_dir', None):
            sc_audit_path = os.path.join(args.output_dir, 'tumor_single_cell_audit.json')
            sc_report.save(sc_audit_path)

    observations = collect_observations(
        getattr(args, 'longitudinal_observations', None) or (),
        dataset.selection.get('longitudinal_observations') if dataset is not None else None,
        clonality_bundle,
        getattr(patient_info, 'patient_id', None),
    )
    if sc_report is not None and sc_report.target_evidence and sc_evidence_path:
        sc_obs = to_assay_observations(sc_report)
        if sc_obs:
            existing_obs = [
                AssayObservation.from_dict(row)
                for row in (observations or {}).get('observations', ())
            ]
            seen_keys = {
                (o.target_id, o.assay, o.specimen_id, o.sorted_fraction, o.timepoint, o.measurement_type)
                for o in existing_obs
            }
            for o in sc_obs:
                key = (o.target_id, o.assay, o.specimen_id, o.sorted_fraction, o.timepoint, o.measurement_type)
                if key not in seen_keys:
                    existing_obs.append(o)
                    seen_keys.add(key)
            observations = observation_report(
                existing_obs,
                patient_id=getattr(patient_info, 'patient_id', None),
            )
    if observations:
        if dataset is not None:
            dataset.selection['longitudinal_observations'] = observations
        data.setdefault('selection', {})['longitudinal_observations'] = observations

    from ..longitudinal_policy import apply_longitudinal_policy, policy_from_args

    selection = dataset.selection if dataset is not None else data.get('selection') or {}
    saved_audit = selection.get('longitudinal_selection') or {}
    visit_policy = policy_from_args(args, saved_audit.get('policy'), observations)
    if visit_policy is not None:
        ranked_variants_with_vaccine_peptides, audit = apply_longitudinal_policy(
            ranked_variants_with_vaccine_peptides, observations, visit_policy, args, state=state)
        data['variants'] = ranked_variants_with_vaccine_peptides
        selection['longitudinal_selection'] = audit
        data.setdefault('selection', {})['longitudinal_selection'] = audit
        if 'run_configuration' in selection:
            selection['run_configuration']['effective_longitudinal_policy'] = audit['policy']
            selection['run_configuration']['longitudinal_selection'] = audit

    # AI-ready tumor_board_dossier.json + audited --selection-overrides replay (#922, #932)
    tumor_board_dossier = None
    tumor_board_overrides_audit = None
    dossier_path = getattr(args, 'output_tumor_board_dossier', None)
    interactive_review = bool(getattr(args, 'interactive_review_html', False))
    overrides_path = getattr(args, 'selection_overrides', None)
    saved_overrides_dict = (
        dataset.selection.get('tumor_board_overrides_bundle')
        if dataset is not None else None
    )
    if interactive_review and getattr(args, 'output_dir', None):
        if not dossier_path:
            dossier_path = os.path.join(args.output_dir, 'tumor_board_dossier.json')
            args.output_tumor_board_dossier = dossier_path
        if not getattr(args, 'output_html_report', None):
            args.output_html_report = os.path.join(args.output_dir, 'vaccine_report.html')

    tb_cfg = None
    tb_alleles = None
    tb_patient_id = ''
    pre_override_oncovirus = classify_ranked_ligands(
        ranked_variants_with_vaccine_peptides,
        viral_catalog=viral_catalog,
    )
    need_dossier = bool(
        dossier_path or interactive_review or overrides_path or saved_overrides_dict
    )
    if need_dossier:
        from ..external_input import LENS_PROVENANCE_MARKER
        from ..tumor_board import (
            build_tumor_board_dossier,
            load_tumor_board_overrides,
            overrides_from_dict,
            validate_and_apply_overrides,
        )
        tb_cfg = (
            _lazy("load_vaxrank_config")(args).get('tumor_board')
            if overrides_path or not saved_overrides_dict
            else (
                (dataset.selection.get('tumor_board_policy') if dataset is not None else None)
                or _lazy("load_vaxrank_config")(args).get('tumor_board')
            )
        )
        raw_tb_alleles = (
            getattr(patient_info, 'mhc_alleles', None)
            if patient_info is not None else None
        )
        tb_alleles = (
            [a for a in raw_tb_alleles if a and a != LENS_PROVENANCE_MARKER]
            if raw_tb_alleles else None
        )
        tb_patient_id = (
            getattr(patient_info, 'patient_id', '')
            if patient_info is not None else ''
        )
        if overrides_path or saved_overrides_dict is not None:
            tumor_board_dossier = build_tumor_board_dossier(
                ranked_variants_with_vaccine_peptides,
                patient_id=tb_patient_id,
                cancer_type=args_for_report.get('cancer_type'),
                cancer_lineage=args_for_report.get('cancer_lineage'),
                mhc_alleles=tb_alleles,
                mhc_allele_status=mhc_status_audit,
                dna_vaf_by_variant=data.get('dna_vaf_by_variant') or {},
                clonality_bundle=clonality_bundle,
                longitudinal_observations=observations,
                oncovirus_classification=pre_override_oncovirus,
                policy=tb_cfg,
            )
            if overrides_path:
                loaded_overrides = load_tumor_board_overrides(overrides_path)
            else:
                assert saved_overrides_dict is not None
                loaded_overrides = overrides_from_dict(
                    saved_overrides_dict,
                    source_label='dataset.selection.tumor_board_overrides_bundle',
                )
            ranked_variants_with_vaccine_peptides, tumor_board_overrides_audit = (
                validate_and_apply_overrides(
                    ranked_variants_with_vaccine_peptides,
                    tumor_board_dossier,
                    loaded_overrides,
                    policy=tb_cfg,
                )
            )
            data['variants'] = ranked_variants_with_vaccine_peptides
            data['tumor_board_overrides'] = tumor_board_overrides_audit
            data.setdefault('selection', {})['tumor_board_overrides'] = tumor_board_overrides_audit
            if dataset is not None:
                dataset.selection['tumor_board_overrides'] = tumor_board_overrides_audit
                dataset.selection['tumor_board_overrides_bundle'] = loaded_overrides.to_dict()
                dataset.selection['tumor_board_policy'] = tumor_board_overrides_audit['policy']
            logger.info(
                "Applied validated tumor board overrides from %s (%s/%s): "
                "%d Accept, %d Review, %d Reject.",
                overrides_path or 'saved native dataset',
                tumor_board_overrides_audit['reviewer_id'],
                tumor_board_overrides_audit['reviewer_kind'],
                len(tumor_board_overrides_audit['accepted_ids']),
                len(tumor_board_overrides_audit['review_ids']),
                len(tumor_board_overrides_audit['rejected_ids']),
            )

    sync_selected_candidate_counts(patient_info, ranked_variants_with_vaccine_peptides)

    # Vaccine safety avoidance / auditing / enforcement (vaxrank#311)
    from .vaccine_config_args import safety_policy_config_from_args
    safety_policy = safety_policy_config_from_args(args)
    safety_result = None
    safety_risk_index = None
    safety_validated_self_index = None
    safety_predictor = None
    safety_genome = None
    safety_alleles: tuple[str, ...] = ()
    safety_lengths: tuple[int, ...] = (8, 9, 10, 11)
    if safety_policy.is_active:
        from ..safety_enforcement import run_safety_policy
        safety_alleles = tuple(getattr(patient_info, 'mhc_alleles', None) or ())
        if not safety_alleles and (
            getattr(args, 'mhc_alleles', None) or getattr(args, 'mhc_alleles_file', None)
        ):
            safety_alleles = tuple(_lazy("mhc_alleles_from_args")(args) or ())
        if safety_policy.uses_predicted_near_self:
            from ..prediction_policy import configured_prediction_models
            if report_df is not None and report_df.attrs.get('cta_predictor') is not None:
                safety_predictor = report_df.attrs['cta_predictor']
            elif getattr(args, 'mhc_predictor', None) and safety_alleles:
                models = configured_prediction_models(args, list(safety_alleles), state=state)
                if len(models) == 1:
                    safety_predictor = models[0]
                elif len(models) > 1:
                    from topiary import TopiaryPredictor
                    safety_predictor = TopiaryPredictor(models=models)
        safety_lengths = tuple(getattr(args, 'mhc_peptide_lengths', None) or (8, 9, 10, 11))
        for variant, _vps in ranked_variants_with_vaccine_peptides:
            cand_genome = getattr(variant, 'genome', None)
            if cand_genome is not None:
                safety_genome = cand_genome
                break
        if safety_genome is None:
            safety_genome = getattr(args, 'genome', None)
        safety_run = run_safety_policy(
            ranked_variants_with_vaccine_peptides,
            policy=safety_policy,
            mhc_predictor=safety_predictor,
            genome=safety_genome,
            host_reference=(dataset.host_reference if dataset is not None else None),
            dataset=dataset,
            mhc_alleles=safety_alleles,
            peptide_lengths=safety_lengths,
        )
        ranked_variants_with_vaccine_peptides = safety_run.ranked
        safety_result = safety_run.result
        safety_risk_index = safety_run.risk_index
        safety_validated_self_index = safety_run.validated_self_index
        sync_selected_candidate_counts(patient_info, ranked_variants_with_vaccine_peptides)

    data['variants'] = ranked_variants_with_vaccine_peptides
    oncovirus_classification = (
        classify_ranked_ligands(
            ranked_variants_with_vaccine_peptides,
            viral_catalog=viral_catalog,
        )
        if tumor_board_overrides_audit is not None
        else pre_override_oncovirus
    )
    if dataset is not None:
        dataset.selection['oncovirus_classification'] = oncovirus_classification
    data.setdefault('selection', {})['oncovirus_classification'] = oncovirus_classification
    json_future = None
    if report_pool is not None and getattr(args, 'output_json_file', None):
        # Assembly adds replay data to the selection mapping. The ranked JSON
        # captures the pre-assembly state, as in sequential report-only runs.
        snapshot = dict(data)
        if isinstance(snapshot.get('selection'), dict):
            snapshot['selection'] = dict(snapshot['selection'])
        json_future = report_pool.submit(write_ranked_json_report, args, snapshot)
    else:
        write_ranked_json_report(args, data)

    products = emit_outputs(
        args, ranked_variants_with_vaccine_peptides, source, state=state, report_pool=report_pool)
    if json_future is not None:
        json_future.result()
    if isinstance(export_keys, Future):
        export_keys = export_keys.result()
    if safety_policy.is_active and safety_result is not None:
        from ..safety_enforcement import (
            construct_sequences_from_emitted_products,
            rescan_final_constructs,
            summarize_enforcement_result,
            write_safety_exclusion_reports,
        )
        final_scans = ()
        if safety_policy.rescan_final_construct and products:
            emitted_constructs = construct_sequences_from_emitted_products(products)
            should_rescan = bool(emitted_constructs) and (
                safety_result.provenance.get("hitlist_status") == "captured"
                if safety_policy.mode == "avoid"
                else safety_predictor is not None
            )
            if should_rescan:
                final_scans = rescan_final_constructs(
                    emitted_constructs,
                    mhc_predictor=safety_predictor,
                    genome=safety_genome if not isinstance(safety_genome, str) else None,
                    host_reference=(dataset.host_reference if dataset is not None else None),
                    risk_index=safety_risk_index,
                    validated_self_index=safety_validated_self_index,
                    mhc_alleles=safety_alleles,
                    peptide_lengths=safety_lengths,
                    policy=safety_policy,
                )
        if final_scans:
            safety_result = summarize_enforcement_result(
                safety_result.mode,
                safety_result.policy,
                safety_result.outcomes,
                final_scans,
                provenance=safety_result.provenance,
            )
        out_dir = getattr(args, 'output_dir', '') or ''
        avoid_has_notable_events = (
            safety_policy.mode == "avoid"
            and (
                any(
                    o.action in ("shifted", "trimmed", "retained_with_warning")
                    for o in safety_result.outcomes
                )
                or any(not scan.safe for scan in safety_result.final_construct_scans)
            )
        )
        auto_write_in_out_dir = bool(out_dir) and (
            safety_policy.mode in ("audit", "enforce") or avoid_has_notable_events
        )
        html_dest = getattr(args, 'output_safety_exclusions_html', None) or (
            os.path.join(out_dir, 'safety-exclusions.html') if auto_write_in_out_dir else None
        )
        csv_dest = getattr(args, 'output_safety_exclusions_csv', None) or (
            os.path.join(out_dir, 'safety-exclusions.csv') if auto_write_in_out_dir else None
        )
        json_dest = getattr(args, 'output_safety_audit_json', None) or (
            os.path.join(out_dir, 'safety-audit.json') if auto_write_in_out_dir else None
        )
        if html_dest:
            args.output_safety_exclusions_html = html_dest
        if csv_dest:
            args.output_safety_exclusions_csv = csv_dest
        if json_dest:
            args.output_safety_audit_json = json_dest
        written_safety = write_safety_exclusion_reports(
            safety_result,
            html_path=html_dest,
            csv_path=csv_dest,
            json_path=json_dest,
        )
        safety_summary = {
            "mode": safety_result.mode,
            "summary_by_action": safety_result.summary_by_action,
            "summary_by_reason": safety_result.summary_by_reason,
            "excluded_candidate_ids": list(safety_result.excluded_candidate_ids),
            "final_construct_count": len(safety_result.final_construct_scans),
            "reports": written_safety,
            "provenance": safety_result.provenance,
        }
        data.setdefault('selection', {})['safety_enforcement'] = safety_summary
        if dataset is not None:
            dataset.selection['safety_enforcement'] = safety_summary
    if need_dossier and not (overrides_path or saved_overrides_dict):
        from ..tumor_board import build_tumor_board_dossier
        # Build review dossier once with emitted products and pool assignments
        # (dossier_sha256 excludes post-assembly fields).
        tumor_board_dossier = build_tumor_board_dossier(
            ranked_variants_with_vaccine_peptides,
            patient_id=tb_patient_id,
            cancer_type=args_for_report.get('cancer_type'),
            cancer_lineage=args_for_report.get('cancer_lineage'),
            mhc_alleles=tb_alleles,
            mhc_allele_status=mhc_status_audit,
            dna_vaf_by_variant=data.get('dna_vaf_by_variant') or {},
            products=products,
            clonality_bundle=clonality_bundle,
            longitudinal_observations=observations,
            oncovirus_classification=oncovirus_classification,
            policy=tb_cfg,
        )
    if pepsickle_future is not None:
        _, processing_predictions_by_key = pepsickle_future.result()
    prediction_configuration = effective_prediction_configuration(
        args, ranked_variants_with_vaccine_peptides, predictions, products,
        processing_predictions_by_key, state=state)
    state.effective_prediction_configuration = prediction_configuration
    from ..selection_policy import record_prediction_configuration
    record_prediction_configuration(args, prediction_configuration, state=state)
    if report_df is not None and report_df.attrs.get('epitope_dataset') is not None:
        from ..cta_design import write_cta_design
        write_cta_design(args, ranked_variants_with_vaccine_peptides,
                         report_df.attrs['epitope_dataset'], products,
                         predictor=report_df.attrs.get('cta_predictor'), state=state)
    export_post_assembly_artifacts(
        args,
        ranked_variants_with_vaccine_peptides=ranked_variants_with_vaccine_peptides,
        patient_info=patient_info,
        source=source,
        products=products,
        dataset=dataset,
        export_keys=export_keys,
        args_for_report=args_for_report,
        data=data,
        processing_predictions_by_key=processing_predictions_by_key,
        mhc_status_audit=mhc_status_audit,
        tumor_board_dossier=tumor_board_dossier,
        dossier_path=dossier_path,
        tumor_board_overrides_audit=tumor_board_overrides_audit,
        interactive_review=interactive_review,
        oncovirus_classification=oncovirus_classification,
        state=state,
    )


def main(args_list=None):
    """Console-script entry point: run the CLI, reporting mistakes as one line.

    argparse already exits with a single line for the choices it validates.
    This gives vaxrank's own validation and its input loading the same manners
    instead of ending in a traceback (openvax/vaxrank#457). ``run_cli`` above
    carries the usage documentation.
    """
    with preserve_logging_state():
        previous = getattr(_LOGGING_SCOPE_LOCAL, 'in_main', False)
        _LOGGING_SCOPE_LOCAL.in_main = True
        try:
            return run_cli(args_list)
        except user_error_types() as error:
            exit_with_user_error(error, args_list)
        finally:
            _LOGGING_SCOPE_LOCAL.in_main = previous


def run_vaxrank_from_parsed_args(
    args,
    *,
    epitope_dataset=None,
    epitope_config_override=None,
    loaded_variants=None,
    variants_already_filtered=False,
    state=None,
):
    """CLI wrapper around :func:`vaxrank.direct_input.run_direct_variants`."""
    hooks = {
        "load_vaxrank_config": _lazy("load_vaxrank_config"),
        "protein_sequence_creator_from_args": _lazy("protein_sequence_creator_from_args"),
        "variant_collection_from_args": _lazy("variant_collection_from_args"),
        "VariantCollection": _lazy("VariantCollection"),
        "filter_unannotatable_variants": _lazy("filter_unannotatable_variants"),
        "maybe_combine_cis_snvs": _lazy("maybe_combine_cis_snvs"),
        "mhc_alleles_from_args": _lazy("mhc_alleles_from_args"),
        "germline_variants_from_args": _lazy("germline_variants_from_args"),
        "alignment_file_from_args": _lazy("alignment_file_from_args"),
        "read_collector_from_args": _lazy("read_collector_from_args"),
        "filter_threshold_dict_from_args": _lazy("filter_threshold_dict_from_args"),
        "phasing_parameters_from_args": _lazy("phasing_parameters_from_args"),
        "run_isovar": _lazy("run_isovar"),
        "isovar_results_to_dataframe": _lazy("isovar_results_to_dataframe"),
        "ensure_parent_dir": _lazy("ensure_parent_dir"),
        "extract_dna_allele_depths_by_variant": _lazy("extract_dna_allele_depths_by_variant"),
        "extract_dna_vaf_by_variant": _lazy("extract_dna_vaf_by_variant"),
        "run_vaxrank": _lazy("run_vaxrank"),
    }
    return _lazy("run_direct_variants")(
        args,
        epitope_dataset=epitope_dataset,
        epitope_config_override=epitope_config_override,
        loaded_variants=loaded_variants,
        variants_already_filtered=variants_already_filtered,
        state=state,
        hooks=hooks,
    )


_REPLAY_RESTORABLE_ARGS = frozenset({
    'vaccine_type', 'manufacturability', 'wt_epitopes',
    'antigen_content', 'epitopes_per_antigen', 'candidates_per_slot',
    'min_antigen_length_aa', 'max_antigen_length_aa',
    'max_constructs', 'antigens_per_construct',
    'cancer_type', 'cancer_lineage',
})


def merge_replay_args(saved_args, args) -> dict:
    """Merge explicit replay CLI overrides onto saved JSON run args (#1163, #1164, #1291).

    Preserves saved design settings (such as ``vaccine_type``, ``manufacturability``,
    ``wt_epitopes``, and construct knobs) whenever the replay parser only supplied
    its own defaults, and syncs restored settings back onto ``args`` (and
    ``_parser_defaults`` so downstream config loading does not mistake a restored
    value for a new CLI override).
    """
    merged_args = (
        public_serializable_args(saved_args)
        if isinstance(saved_args, dict)
        else {}
    )
    explicit_cli = set(getattr(args, '_explicit_cli_args', ()))
    parser_defaults = getattr(args, '_parser_defaults', None)
    has_parser_metadata = bool(explicit_cli or parser_defaults)
    defaults_map = dict(parser_defaults) if isinstance(parser_defaults, dict) else {}

    for key, value in public_serializable_args(args).items():
        if not has_parser_metadata:
            if (
                key == 'input_json_file'
                or (key.startswith('output_') and value)
                or key not in merged_args
            ):
                merged_args[key] = value
            continue
        if (
            key in explicit_cli
            or key == 'input_json_file'
            or key not in merged_args
            or (key in defaults_map and value != defaults_map[key])
        ):
            merged_args[key] = value
        elif hasattr(args, key) and (
            key in _REPLAY_RESTORABLE_ARGS
            or key.startswith(('peptide_', 'mrna_'))
        ):
            saved_val = merged_args[key]
            setattr(args, key, saved_val)
            # Keep parser_defaults aligned so load_vaxrank_config() still sees
            # this key as un-overridden on the replay CLI.
            if isinstance(parser_defaults, dict) and key in parser_defaults:
                parser_defaults[key] = saved_val

    if merged_args.get('manufacturability') is None:
        resolved_mfg = 'peptide' in resolve_vaccine_types(
            merged_args.get('vaccine_type')
        )
        merged_args['manufacturability'] = resolved_mfg
        if getattr(args, 'manufacturability', None) is None:
            args.manufacturability = resolved_mfg
    return merged_args


def ranked_vaccine_peptides_with_metadata_from_parsed_args(args, *, state=None):
    """
    Computes all the data needed for report generation.

    Parameters
    ----------
    args : Namespace
      Parsed user args from this run

    Returns a dictionary containing 3 items:
    - ranked variant/vaccine peptide list
    - a dictionary of command-line arguments used to generate it
    - patient info object
    """

    if getattr(args, 'input_json_file', None):
        from ..text_io import open_text_auto

        with open_text_auto(args.input_json_file) as f:

            data = _lazy("serializable").from_json(f.read())
            from ..allele_validation import validate_peptide_alleles
            for variant_index, (_, peptides) in enumerate(data["variants"], start=1):
                for peptide_index, peptide in enumerate(peptides, start=1):
                    for epitope in peptide.epitopes:
                        validate_peptide_alleles(
                            epitope, f"{args.input_json_file}, variant {variant_index}, "
                            f"vaccine peptide {peptide_index}")
            data['args'] = merge_replay_args(data.get('args'), args)

            max_sources = getattr(args, 'max_sources', None)
            if max_sources is not None:
                if max_sources < 0:
                    raise ValueError(
                        f"--max-sources must be a non-negative integer, got {max_sources!r}"
                    )
                # Apply --max-sources directly to saved rankings without
                # reconstructing a full design VaccineConfig on the report-only
                # replay parser (#1163).
                data['variants'] = [
                    (source, peptides)
                    for source, peptides in data['variants']
                    if peptides
                ][:max_sources]
            sync_selected_candidate_counts(data.get('patient_info'), data['variants'])
            return data
    if state is None:
        state = RunState()
    data, run = _load_ranked_input_data(args, state=state)
    write_ranked_json_report(args, data)
    if getattr(args, 'output_epitopes', None) and run.dataset is not None:
        run.dataset.save(args.output_epitopes)
    return data
