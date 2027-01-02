"""Adapt direct variant/RNA prediction to shared, reloadable input evidence."""
from copy import copy
from dataclasses import replace
import inspect
import logging
from pathlib import Path
from typing import Any

from topiary import combine_sources

from .epitope_dataset import EpitopeDataset
from .epitope_dsl import epitopes_to_topiary_df
from .epitope_io import normalize_hla_allele
from .file_digest import hash_files_parallel
from .external_report import ExternalReport
from .input_scope import (
    InputProvenance, InputScope, combine_scopes, normalize_alleles, provenance_columns,
    read_input_manifest, resolve_host_scope, resolved_reference_assembly, scope_from_mapping,
    scope_dict, validate_input_scopes, validate_prediction_species,
    species_scope_from_args, with_species_declarations, load_reference_context,
)
from .modalities import resolve_vaccine_types

logger = logging.getLogger(__name__)


def has_direct_input(args):
    return any(getattr(args, name, None) for name in ('vcf', 'maf', 'variant', 'json_variants', 'bam'))


def direct_input_paths(args):
    """File-backed variant and RNA evidence; inline alleles are hashed separately."""
    paths = []
    for name in ('vcf', 'maf', 'json_variants', 'germline_vcf', 'bam', 'normal_bam', 'normal_cram_reference'):
        value = getattr(args, name, None)
        paths.extend([value] if isinstance(value, str) else value or ())
    return list(dict.fromkeys(paths))


def direct_variant_fingerprint_payload(variants):
    """Build a compact canonical payload for ``variants`` without repeating genome JSON per locus.

    Captures the exact serialization fields of :meth:`varcode.Variant.to_dict`
    while indexing each distinct ``variant.genome`` object once instead of
    re-serializing genome metadata for every variant locus.
    """
    from varcode import Variant
    from .native_serialization import to_native_json

    genome_index_by_id: dict[int, int] = {}
    genomes_json: list[str] = []
    entries: list[Any] = []
    for variant in variants:
        if type(variant) is Variant and not getattr(variant, "source_variants", None):
            genome = variant.genome
            gid = id(genome)
            g_idx = genome_index_by_id.get(gid)
            if g_idx is None:
                g_idx = len(genomes_json)
                genome_index_by_id[gid] = g_idx
                genomes_json.append(to_native_json(genome))
            orig_genome = variant.original_genome
            entries.append([
                g_idx,
                variant.original_contig,
                variant.original_start,
                variant.original_ref,
                variant.original_alt,
                variant.original_reference_name,
                bool(variant.original_genome_was_ucsc),
                orig_genome if isinstance(orig_genome, (str, int)) else None,
                bool(variant.allow_extended_nucleotides),
                bool(variant.normalize_contig_names),
                bool(variant.convert_ucsc_contig_names),
                bool(variant.chrm_is_rcrs),
            ])
        else:
            entries.append(to_native_json(variant))
    return genomes_json, entries


def direct_content_identity(args, variants, *, precomputed_hashes=None):
    """Compute canonical content digest and per-file SHA-256 map for direct inputs.

    Honors verified ``precomputed_hashes`` (such as Wave-1/2 file digests supplied
    via ``--input-manifest`` ``direct.file_sha256``), hashes remaining files
    concurrently via C-level :func:`hashlib.file_digest`, and serializes each
    distinct genome once instead of repeating genome metadata for every variant.
    """
    from .selection_policy import canonical_digest

    hashes = hash_files_parallel(direct_input_paths(args), precomputed=precomputed_hashes)
    genomes_json, variant_entries = direct_variant_fingerprint_payload(variants)
    content = dict(
        file_sha256=list(hashes.values()),
        genomes=genomes_json,
        variants=variant_entries,
    )
    return canonical_digest(content), hashes


def build_direct_input_provenance(
    args,
    variants,
    *,
    scope,
    paths=None,
    report_declarations=None,
    manifest_path=None,
    manifest_declarations=None,
    precomputed_hashes=None,
    default_empty_path='inline variants',
):
    """Build a canonical ``InputProvenance`` for direct VCF/BAM inputs."""
    from .selection_policy import canonical_digest

    resolved_paths = list(direct_input_paths(args) if paths is None else paths)
    content_hash, hashes = direct_content_identity(
        args, variants, precomputed_hashes=precomputed_hashes
    )
    merged_declarations = dict(report_declarations or {}, file_sha256=hashes)
    return InputProvenance(
        input_id='vcf_bam:' + content_hash + ':' + canonical_digest(scope_dict(scope)),
        source_format='vcf_bam',
        path='; '.join(resolved_paths) or default_empty_path,
        content_sha256=content_hash,
        scope=scope,
        manifest_path=manifest_path,
        manifest_declarations=dict(manifest_declarations or {}),
        report_declarations=merged_declarations,
    )


def filter_unannotatable_variants(variants):
    """Filter out variants whose contigs cannot be resolved by varcode/pyensembl.

    Checks ``variant.contig`` against each distinct genome's cached ``contigs()``
    set in O(1) per variant (avoiding one PyEnsembl SQLite locus query per call),
    falling back to ``variant.gene_names`` only for custom mock genomes without
    ``.contigs()``.

    See: https://github.com/openvax/vaxrank/issues/193
    """
    if len(variants) == 0:
        return variants

    from varcode import VariantCollection

    contigs_by_genome: dict[int, frozenset[str] | None] = {}
    valid = []
    skipped_contigs: set[str] = set()
    for v in variants:
        genome = getattr(v, "genome", None)
        contig = getattr(v, "contig", None)
        known_contigs = None
        if genome is not None and isinstance(contig, str):
            gid = id(genome)
            if gid not in contigs_by_genome:
                contigs_fn = getattr(genome, "contigs", None)
                if callable(contigs_fn):
                    try:
                        raw_contigs = contigs_fn()
                        if (
                            isinstance(raw_contigs, (list, tuple, set, frozenset))
                            and raw_contigs
                            and all(isinstance(c, str) for c in raw_contigs)
                        ):
                            contigs_by_genome[gid] = frozenset(raw_contigs)
                        else:
                            contigs_by_genome[gid] = None
                    except Exception:
                        contigs_by_genome[gid] = None
                else:
                    contigs_by_genome[gid] = None
            known_contigs = contigs_by_genome[gid]
        if known_contigs is not None:
            if contig in known_contigs:
                valid.append(v)
            else:
                skipped_contigs.add(str(contig))
        else:
            try:
                v.gene_names
                valid.append(v)
            except ValueError:
                skipped_contigs.add(str(v.contig))

    if skipped_contigs:
        logger.warning(
            "Skipping %d variant(s) on contigs not recognized by %s: %s. "
            "These cannot be annotated with gene information.",
            len(variants) - len(valid),
            variants[0].genome.reference_name,
            ", ".join(sorted(skipped_contigs)),
        )
        if isinstance(variants, VariantCollection):
            valid_set = set(valid)
            return variants.filter(lambda v: v in valid_set)
        return VariantCollection(valid)
    return variants


def resolve_variants_genome(variants, references=(), fallback_genome=None):
    """Resolve a reference genome from a variant collection, its elements, or a fallback."""
    direct = getattr(variants, "genome", None)
    if direct is not None:
        return direct
    for variant in variants or ():
        genome = getattr(variant, "genome", None)
        if genome is not None:
            return genome
    for reference in references or ():
        if reference is not None:
            return reference
    return fallback_genome


def recombine_variant_collections(
    small_variants,
    sv_variants,
    *,
    base_collection=None,
    variant_collection_cls=None,
):
    """Recombine cis-merged small variants and SVs while preserving VCF metadata."""
    from varcode import VariantCollection

    target_cls = VariantCollection if variant_collection_cls is None else variant_collection_cls
    elements = [*small_variants, *sv_variants]
    if not isinstance(target_cls, type) or not issubclass(target_cls, VariantCollection):
        return target_cls(elements)
    template = (
        base_collection
        if isinstance(base_collection, VariantCollection)
        else (small_variants if isinstance(small_variants, VariantCollection) else None)
    )
    if template is None:
        return target_cls(elements)
    merged_metadata = {}
    for collection in (base_collection, sv_variants, small_variants):
        src_map = getattr(collection, "source_to_metadata_dict", None)
        if isinstance(src_map, dict):
            for source, meta_dict in src_map.items():
                if isinstance(meta_dict, dict):
                    merged_metadata.setdefault(source, {}).update(meta_dict)
    sources = list(dict.fromkeys([
        *(getattr(template, "sources", None) or ()),
        *(getattr(small_variants, "sources", None) or ()),
        *(getattr(sv_variants, "sources", None) or ()),
    ]))
    return target_cls(
        variants=elements,
        distinct=template.distinct,
        sort_key=template.sort_key,
        sources=sources or None,
        source_to_metadata_dict=merged_metadata or None,
        declared_samples=getattr(template, "declared_samples", ()),
        spanning_deletion_records=getattr(template, "spanning_deletion_records", ()),
    )


def maybe_combine_cis_snvs(variants, args):
    """Optionally combine phased cis in-codon SNVs into MNVs via varcode (#898)."""
    if not getattr(args, "combine_cis_snvs", False) or len(variants) == 0:
        return variants
    from varcode.transforms import combine_cis_snvs

    sample = getattr(args, "tumor_sample_name", None)
    if sample is None:
        samples = list(getattr(variants, "samples", ()))
        if len(samples) == 1:
            sample = samples[0]
        elif len(samples) == 0:
            raise ValueError(
                "--combine-cis-snvs requires --tumor-sample-name with phased VCF "
                "genotypes (GT/PS/PGT), but the input has 0 VCF sample(s) (site-only "
                "VCF). Pre-merge cis MNV records or supply a tumor RNA --bam for "
                "read-backed phasing."
            )
        else:
            raise ValueError(
                "--combine-cis-snvs requires --tumor-sample-name when the "
                "input has %d VCF sample(s) (found: %s)"
                % (len(samples), ", ".join(samples))
            )
    combined = combine_cis_snvs(variants, sample=sample)
    if len(combined) != len(variants):
        logger.info(
            "Combined cis in-codon SNVs into MNVs for sample %s: %d -> %d variants",
            sample,
            len(variants),
            len(combined),
        )
    return combined


def dna_only_isovar_results(
    variants,
    germline_variants=None,
    phase_resolver=None,
    *,
    precomputed_effects=None,
    dna_annotation_options=None,
):
    """Build RNA-free IsovarResult shells for DNA-only direct runs without a BAM."""
    from isovar import IsovarResult, ReadEvidence
    from .mutant_protein_fragment import resolve_germline_context

    germline_context = resolve_germline_context(germline_variants)
    phased_effects_by_variant = {}
    if phase_resolver is not None and len(variants) > 0:
        from varcode import VariantCollection

        collection = VariantCollection(list(variants))
        extra_orfs = (
            getattr(dna_annotation_options, "extra_orfs", None)
            if dna_annotation_options is not None
            else None
        )
        annotator = (
            getattr(dna_annotation_options, "annotator", None)
            if dna_annotation_options is not None
            else None
        )
        all_effects = collection.effects(
            raise_on_error=False,
            phase_resolver=phase_resolver,
            germline=germline_context,
            extra_orfs=extra_orfs,
            annotator=annotator,
            collapse_cis=True,
        )
        phased_effects_by_variant = dict(
            all_effects.top_priority_effect_per_variant(
                include_haplotype_members=True,
            )
        )

    results = []
    for variant in variants:
        if variant in phased_effects_by_variant:
            predicted_effect = phased_effects_by_variant[variant]
        elif precomputed_effects is not None:
            effects = precomputed_effects.effects_for_variant(variant)
            predicted_effect = effects.top_priority_effect() if effects else None
        elif dna_annotation_options is not None:
            from isovar.effect_prediction import predicted_effects_for_variant

            effects = predicted_effects_for_variant(
                variant,
                germline=germline_context,
                extra_orfs=dna_annotation_options.extra_orfs,
                annotator=dna_annotation_options.annotator,
                raise_on_error=dna_annotation_options.raise_on_error,
            )
            predicted_effect = effects.top_priority_effect() if effects else None
        else:
            effects = (
                variant.effects(germline=germline_context)
                if germline_context is not None
                else variant.effects()
            )
            predicted_effect = effects.top_priority_effect() if effects else None
        read_evidence = ReadEvidence(
            trimmed_base1_start=variant.start,
            trimmed_ref=getattr(variant, 'ref', '') or '',
            trimmed_alt=getattr(variant, 'alt', '') or '',
            ref_reads=[],
            alt_reads=[],
            other_reads=[],
        )
        results.append(
            IsovarResult(
                variant=variant,
                read_evidence=read_evidence,
                predicted_effect=predicted_effect,
                sorted_protein_sequences=[],
                filter_values={"rna_support": False, "dna_only_placeholder": True},
            )
        )
    return results


def resolve_direct_dna_annotation_options(
    args,
    loaded_variants,
    *,
    has_bam: bool,
    dropped_unannotatable=(),
    cis_combined_applied: bool = False,
    executed_small_count: int = 0,
    executed_sv_count: int = 0,
):
    """Resolve Varcode DNA annotation options and Vaxrank transformation provenance (#1192).

    Returns ``(options, output_effects_json, has_dna_override)``.
    """
    from isovar import DNAAnnotationOptions
    from isovar.cli import dna_annotation_options_from_args

    output_effects_json = getattr(args, "output_effects_json", None) or None
    output_phase_refined = getattr(args, "output_phase_refined_effects_json", None) or None
    has_dna_flags = any(
        getattr(args, name, None)
        for name in (
            "extra_orfs",
            "output_effects_json",
            "output_phase_refined_effects_json",
            "skip_errors",
            "skip_unannotated_contigs",
        )
    )
    if has_dna_flags:
        dna_options, resolved_output = dna_annotation_options_from_args(args, loaded_variants)
        output_effects_json = resolved_output or output_effects_json
    else:
        dna_options = DNAAnnotationOptions()

    input_settings = dict(dna_options.input_settings)
    input_settings["consumer"] = "vaxrank"
    input_settings["execution_mode"] = "rna_backed" if has_bam else "dna_only"
    input_settings["unavailable_stages"] = (
        [] if has_bam else ["rna_reconstruction", "rna_phase_refinement"]
    )
    input_settings["vaxrank_transformations"] = {
        "filtered_unannotatable_variants": [
            getattr(v, "short_description", str(v)) for v in dropped_unannotatable
        ],
        "cis_snv_combination_applied": bool(cis_combined_applied),
        "input_variant_count": len(loaded_variants),
        "executed_small_variant_count": int(executed_small_count),
        "executed_sv_variant_count": int(executed_sv_count),
    }
    enriched = DNAAnnotationOptions(
        extra_orfs=dna_options.extra_orfs,
        annotator=dna_options.annotator,
        raise_on_error=dna_options.raise_on_error,
        input_settings=input_settings,
    )
    has_override = bool(
        dna_options.extra_orfs is not None
        or dna_options.annotator is not None
        or dna_options.raise_on_error is not None
        or output_effects_json is not None
        or output_phase_refined is not None
    )
    return enriched, output_effects_json, has_override


def resolve_germline_window_bp(args):
    """Resolve ``--germline-window-bp`` to an integer window or ``None`` for ``'all'``."""
    from varcode import DEFAULT_GERMLINE_WINDOW_BP

    germline_window = getattr(args, "germline_window_bp", None)
    if germline_window is None:
        return DEFAULT_GERMLINE_WINDOW_BP
    if isinstance(germline_window, str) and germline_window.strip().lower() == "all":
        return None
    return int(germline_window)


def build_direct_isovar_run_config(
    args,
    *,
    read_collector,
    protein_sequence_creator,
    filter_thresholds,
    nc_orf_catalog,
    phasing_params,
    sv_options,
    num_workers,
    decompression_threads,
    skip_non_coding_bam_fetch=False,
    dna_annotation_options=None,
):
    """Build an :class:`isovar.IsovarRunConfig` mirroring the exact resolved Vaxrank run (#1192)."""
    from isovar import IsovarRunConfig, ProteinSequenceCreator, ReadCollector
    from varcode import DEFAULT_GERMLINE_OVERLAP

    germline_window = resolve_germline_window_bp(args)
    kwargs: dict[str, Any] = {
        "read_collector": (
            read_collector if isinstance(read_collector, ReadCollector) else ReadCollector()
        ),
        "protein_sequence_creator": (
            protein_sequence_creator
            if isinstance(protein_sequence_creator, ProteinSequenceCreator)
            else ProteinSequenceCreator()
        ),
        "filter_thresholds": filter_thresholds or {},
        "nc_orf_catalog": nc_orf_catalog,
        "phasing_error_rates": (phasing_params or {}).get("phasing_error_rates"),
        "sv_options": sv_options,
        "decompression_threads": decompression_threads,
        "skip_non_coding_bam_fetch": skip_non_coding_bam_fetch,
        "num_workers": num_workers,
        "germline_window_bp": germline_window,
        "germline_overlap": getattr(args, "germline_overlap", DEFAULT_GERMLINE_OVERLAP),
        "dna_annotation_options": dna_annotation_options,
    }
    if phasing_params and "phasing_error_rate" in phasing_params:
        kwargs["phasing_error_rate"] = phasing_params["phasing_error_rate"]
    if phasing_params and "max_p_value_for_phasing" in phasing_params:
        kwargs["max_p_value_for_phasing"] = phasing_params["max_p_value_for_phasing"]
    return IsovarRunConfig(**kwargs)


def write_direct_isovar_exports(
    isovar_results,
    *,
    table_path=None,
    rna_candidates_path=None,
    sample_id=None,
    source=None,
    library_ids=None,
    config=None,
    hook_isovar_to_df=None,
    hook_ensure_parent=None,
):
    """Write Isovar summary CSV/TSV and/or replayable RNACandidateSet via Isovar's writers (#1192)."""
    from isovar import isovar_results_to_dataframe, write_live_exports
    from isovar.cli.output_args import table_separator_for_path

    written: dict[str, Path] = {}
    candidate_set = None

    use_custom_df_hook = (
        hook_isovar_to_df is not None
        and hook_isovar_to_df is not isovar_results_to_dataframe
    )
    if table_path and hook_ensure_parent is not None:
        hook_ensure_parent(table_path)
    if rna_candidates_path and hook_ensure_parent is not None:
        hook_ensure_parent(rna_candidates_path)

    if rna_candidates_path or (table_path and not use_custom_df_hook):
        candidate_set, _, live_written = write_live_exports(
            isovar_results,
            table_path=None if use_custom_df_hook else (table_path or None),
            rna_candidates_path=rna_candidates_path or None,
            write_rna_candidates_tsv=False,
            sample_id=sample_id,
            source=source,
            config=config,
            library_ids=library_ids,
        )
        written.update(live_written)

    if table_path and use_custom_df_hook:
        assert hook_isovar_to_df is not None
        df = hook_isovar_to_df(isovar_results)
        out_path = Path(table_path).expanduser()
        out_path.parent.mkdir(parents=True, exist_ok=True)
        sep = table_separator_for_path(out_path)
        df.to_csv(out_path, sep=sep, index=False, float_format="%.6g", lineterminator="\n")
        written["table"] = out_path

    return candidate_set, written


def _active_target_alleles(args, state):
    masked = (
        state.masked_mhc_alleles
        if state is not None
        else getattr(args, '_masked_mhc_alleles', None)
    )
    declared = (
        state.declared_mhc_alleles
        if state is not None and state.declared_mhc_alleles is not None
        else getattr(args, '_declared_mhc_alleles', None)
    )
    inferred = (
        state.inferred_mhc_alleles
        if state is not None and state.inferred_mhc_alleles
        else getattr(args, '_inferred_mhc_alleles_from_lens', None)
    )
    if getattr(args, 'vcf', None) and declared:
        alleles = list(declared)
    else:
        alleles = None
        try:
            from mhctools.cli import mhc_alleles_from_args
            alleles = mhc_alleles_from_args(args)
        except (AttributeError, ValueError, KeyError):
            pass
        if not alleles:
            alleles = list(inferred or [])
    if not masked:
        return list(alleles or [])
    from .mhc_allele_status import normalize_mhc_allele_name
    masked_norm = {normalize_mhc_allele_name(a) for a in masked}
    return [
        a for a in (alleles or [])
        if normalize_mhc_allele_name(a) not in masked_norm
    ]


def _callable_accepts_kwarg(fn, name: str) -> bool:
    try:
        params = inspect.signature(fn).parameters
    except (TypeError, ValueError):
        return False
    return name in params or any(
        p.kind is inspect.Parameter.VAR_KEYWORD for p in params.values()
    )


def attach_direct_nc_orf_candidates(
    dataset,
    isovar_results,
    *,
    args,
    predictor,
    genome,
    epitope_config,
    merged_config=None,
    hitlist_lookup=None,
    state=None,
    raw_predictions_out=None,
):
    """Adapt and predict bundled Isovar ncORF assessments on a direct VCF/BAM run (#1190).

    Routes live ``IsovarResult.nc_orf_result`` / ``nc_orf_protein_candidates``
    through :func:`vaxrank.isovar_input.nc_orf_antigens_from_isovar_results` and
    :func:`vaxrank.antigen_input.predict_antigens` using the same Topiary
    conversion and Vaxrank ``IsovarAdmission`` policy as saved ``--input-isovar``
    inputs, never inferring tumor specificity from RNA alone.
    """
    if dataset is None or not dataset.provenance or not isovar_results:
        return None
    has_nc_orf_payload = any(
        (
            isinstance(getattr(r, "nc_orf_result", None), dict)
            and isinstance(r.nc_orf_result.get("result"), dict)
        )
        or bool(getattr(r, "nc_orf_protein_candidates", None))
        for r in isovar_results
    )
    if not has_nc_orf_payload:
        return None

    from .antigen_input import predict_antigens
    from .config.loader import load_vaxrank_config
    from .isovar_input import nc_orf_antigens_from_isovar_results
    from .isovar_options import IsovarSourceOptions, merge_options

    cfg = merged_config if merged_config is not None else load_vaxrank_config(args, state=state)
    raw_variant_orfs = (cfg.get("isovar") or {}).get("sources", {}).get("variant_orfs")
    admission_options = IsovarSourceOptions(
        admission=merge_options(raw_variant_orfs).admission
    )

    provenance = dataset.provenance[0]
    species = ""
    if genome is not None and getattr(genome, "species", None) is not None:
        species = str(getattr(genome.species, "latin_name", "") or "")

    nc_orf_dataset = nc_orf_antigens_from_isovar_results(
        isovar_results,
        scope=provenance.scope,
        species=species,
        somatic=False,
        options=admission_options,
    )
    if not nc_orf_dataset.antigens and not nc_orf_dataset.source_evidence:
        return None

    from topiary import TopiaryPredictor

    topiary_predictor = (
        predictor
        if isinstance(predictor, TopiaryPredictor)
        or callable(getattr(predictor, "predict_from_fragments", None))
        or callable(getattr(predictor, "predict_from_named_sequences", None))
        else TopiaryPredictor(models=predictor)
    )
    nc_provenance = replace(provenance, scope=nc_orf_dataset.scope)
    nc_dataset = predict_antigens(
        nc_orf_dataset.antigens,
        topiary_predictor,
        genome=genome,
        provenance=nc_provenance,
        config=epitope_config,
        annotate=hitlist_lookup,
        source_evidence=nc_orf_dataset.source_evidence,
        allow_empty_predictions=True,
        raw_predictions_out=raw_predictions_out,
        window_scope=getattr(args, "vaxrank_window_scope", None) or "isovar_default",
        context_source="bundled_nc_orf",
    )
    dataset.epitopes = (*dataset.epitopes, *nc_dataset.epitopes)
    dataset.antigens.update(nc_dataset.antigens)
    antigen_inputs = dataset.selection.setdefault("antigen_inputs", {})
    nc_inputs = nc_dataset.selection.get("antigen_inputs", {}).get(provenance.input_id, {})
    if nc_inputs or provenance.input_id in nc_dataset.selection.get("antigen_inputs", {}):
        antigen_inputs.setdefault(provenance.input_id, {}).update(nc_inputs)
    dataset.selection.setdefault("source_evidence", {}).update(
        nc_dataset.selection.get("source_evidence", {})
    )
    nc_hitlist_queries = nc_dataset.selection.get("hitlist_local_queries")
    if nc_hitlist_queries:
        dataset.selection.setdefault("hitlist_local_queries", []).extend(nc_hitlist_queries)
    return nc_orf_dataset


def _iter_dsl_nodes(node):
    """Yield *node* and every nested Topiary ``DSLNode`` descendant."""
    from topiary.ranking.nodes import DSLNode

    if not isinstance(node, DSLNode):
        return
    yield node
    for attr in dir(node):
        if attr.startswith("_"):
            continue
        try:
            val = getattr(node, attr)
        except Exception:
            continue
        if isinstance(val, DSLNode):
            yield from _iter_dsl_nodes(val)
        elif isinstance(val, (list, tuple)):
            for item in val:
                if isinstance(item, DSLNode):
                    yield from _iter_dsl_nodes(item)


def _dsl_expression_is_row_local_mhc(expr, criteria_map=None) -> bool:
    """True when *expr* only references row-local MHC predictor measurements."""
    if expr is None:
        return True
    from topiary.ranking.nodes import Column, Includes, IsIn
    from topiary.ranking.parser import parse

    try:
        node = parse(expr, criteria=criteria_map) if isinstance(expr, str) else expr
    except Exception:
        return False
    for child in _iter_dsl_nodes(node):
        if isinstance(child, (Column, Includes)):
            return False
        if isinstance(child, IsIn) and isinstance(child.target, str):
            return False
        if getattr(child, "scope", ""):
            return False
    return True


def can_prefilter_direct_predictions(
    epitope_config,
    *,
    mode: str = "input",
    hitlist_local_evidence: bool = False,
    output_policy_dir=None,
) -> bool:
    """Whether pooled direct prediction can apply ``epitope_config`` before self/WT work.

    In unified runs (``--vcf`` + ``--input-manifest``), ``prepare_reports`` later
    scores each report's rows with ``epitope_config``. When ``epitope_config``
    depends only on row-local MHC prediction measurements (such as default
    logistic affinity, ``openvax-v1``, ``presentation-v1``, ``presentation-ba-v1``,
    or pure-MHC DSL filters/scores) and no deferred additive models, Hitlist/MS
    evidence, or policy decision directory exports are active, applying
    ``epitope_config`` inside ``run_direct_variants`` eliminates non-binders
    before exact-self lookups, WT comparator prediction, and dataset construction
    with identical surviving binders and rankings (#1397).

    Parameters
    ----------
    epitope_config : EpitopeConfig
        Active epitope scoring and filtering configuration.
    mode : str, default "input"
        Normalized external prediction mode (``"input"``, ``"additive"``, ``"fresh"``).
    hitlist_local_evidence : bool, default False
        Whether deferred Hitlist local evidence annotation is enabled.
    output_policy_dir : str or Path, optional
        When set, preserve full unfiltered criterion audits for export.

    Returns
    -------
    bool
    """
    from .allele_evidence import POLICY_ALL

    if mode != "input":
        return False
    if hitlist_local_evidence or output_policy_dir:
        return False
    if epitope_config.ms_evidence is not None:
        return False
    if epitope_config.allele_free_evidence != POLICY_ALL:
        return False
    if not _dsl_expression_is_row_local_mhc(epitope_config.filter_expr):
        return False
    if not _dsl_expression_is_row_local_mhc(epitope_config.score_expr):
        return False
    if epitope_config.selection_policy is not None:
        from topiary import SelectionPolicy
        from topiary.ranking.parser import parse

        try:
            policy = SelectionPolicy.from_dict(epitope_config.selection_policy)
        except Exception:
            return False
        if policy.ranking_by:
            return False
        criteria_map = {}
        for criterion in policy.criteria:
            if not _dsl_expression_is_row_local_mhc(criterion.expression, criteria_map):
                return False
            if criterion.applies_to is not None and not _dsl_expression_is_row_local_mhc(
                criterion.applies_to, criteria_map
            ):
                return False
            try:
                criteria_map[criterion.name] = (
                    parse(criterion.expression, criteria=criteria_map)
                    if isinstance(criterion.expression, str)
                    else criterion.expression
                )
            except Exception:
                return False
        if not _dsl_expression_is_row_local_mhc(policy.score_by, criteria_map):
            return False
        if not _dsl_expression_is_row_local_mhc(policy.filter_by, criteria_map):
            return False
    return True


def run_direct_variants(
    args,
    *,
    epitope_dataset=None,
    epitope_config_override=None,
    loaded_variants=None,
    variants_already_filtered=False,
    state=None,
    hooks: dict[str, Any] | None = None,
):
    """Run direct variant/RNA reconstruction and MHC prediction without CLI coupling.

    Parameters
    ----------
    args : object
        Parsed CLI arguments or plain namespace carrying direct-run options.
    epitope_dataset : EpitopeDataset, optional
        Optional native dataset to populate during direct prediction.
    epitope_config_override : EpitopeConfig, optional
        Explicit epitope configuration overriding *args*.
    loaded_variants : VariantCollection, optional
        Pre-loaded variants (avoids re-reading VCF/MAF files).
    variants_already_filtered : bool, default False
        Skip unannotatable contig filtering and cis-SNV merging when already run.
    state : RunState, optional
        Mutable per-run state container; populated instead of mutating ``args._*``.
    hooks : dict, optional
        Optional explicit integration callables (e.g. ``run_isovar``,
        ``alignment_file_from_args``, ``filter_unannotatable_variants``,
        ``run_vaxrank``) for callers supplying custom Isovar results or test stubs.
    """
    from .cli.epitope_config_args import epitope_config_from_args
    from .cli.isovar_config_args import resolve_isovar_args
    from .cli.vaccine_config_args import (
        manufacturability_config_from_args,
        vaccine_config_from_args,
    )
    from .config.loader import load_vaxrank_config
    from .core_logic import resolve_reference_fallback, run_vaxrank
    from .epitope_logic import validate_candidate_models
    from .patient_background import direct_patient_background
    from .prediction_policy import configured_prediction_models
    from .progress import timed_step
    from .run_state import RunState
    from .selection_policy import write_run_policy
    from .epitope_io import ensure_parent_dir
    from .vaf import extract_dna_allele_depths_by_variant, extract_dna_vaf_by_variant

    from isovar import (
        DEFAULT_NUM_WORKERS,
        NUM_RNA_DECOMPRESSION_THREADS,
        isovar_results_to_dataframe,
        run_isovar,
    )
    from isovar.cli import (
        nc_orf_catalog_from_args,
        phasing_parameters_from_args,
        protein_sequence_creator_from_args,
        sv_kwargs_from_args,
    )
    from isovar.cli.filter_args import filter_threshold_dict_from_args
    from isovar.cli.rna_args import (
        alignment_file_from_args as isovar_alignment_file_from_args,
        cram_reference_from_args as isovar_cram_reference_from_args,
        normal_rna_kwargs_from_args,
        read_collector_from_args,
    )
    from isovar.cli.validation import germline_variants_from_args
    from mhctools.cli import mhc_alleles_from_args
    from varcode import VariantCollection
    from varcode.cli import variant_collection_from_args

    if state is None:
        state = RunState()
    resolved_hooks = dict(hooks or {})
    hook_load_config = resolved_hooks.get("load_vaxrank_config", load_vaxrank_config)
    hook_protein_creator = resolved_hooks.get(
        "protein_sequence_creator_from_args", protein_sequence_creator_from_args
    )
    hook_variant_collection = resolved_hooks.get(
        "variant_collection_from_args", variant_collection_from_args
    )
    hook_variant_collection_cls = resolved_hooks.get("VariantCollection", VariantCollection)
    hook_filter_variants = resolved_hooks.get(
        "filter_unannotatable_variants", filter_unannotatable_variants
    )
    hook_combine_cis = resolved_hooks.get("maybe_combine_cis_snvs", maybe_combine_cis_snvs)
    hook_mhc_alleles = resolved_hooks.get("mhc_alleles_from_args", mhc_alleles_from_args)
    hook_germline_variants = resolved_hooks.get(
        "germline_variants_from_args", germline_variants_from_args
    )
    hook_alignment_file = resolved_hooks.get(
        "alignment_file_from_args", isovar_alignment_file_from_args
    )
    hook_read_collector = resolved_hooks.get("read_collector_from_args", read_collector_from_args)
    hook_filter_thresholds = resolved_hooks.get(
        "filter_threshold_dict_from_args", filter_threshold_dict_from_args
    )
    hook_phasing_params = resolved_hooks.get(
        "phasing_parameters_from_args", phasing_parameters_from_args
    )
    hook_run_isovar = resolved_hooks.get("run_isovar", run_isovar)
    hook_isovar_to_df = resolved_hooks.get(
        "isovar_results_to_dataframe", isovar_results_to_dataframe
    )
    hook_ensure_parent = resolved_hooks.get("ensure_parent_dir", ensure_parent_dir)
    hook_dna_depths = resolved_hooks.get(
        "extract_dna_allele_depths_by_variant", extract_dna_allele_depths_by_variant
    )
    hook_dna_vaf = resolved_hooks.get(
        "extract_dna_vaf_by_variant", extract_dna_vaf_by_variant
    )
    hook_run_vaxrank = resolved_hooks.get("run_vaxrank", run_vaxrank)

    if getattr(args, 'rna_samples', None):
        raise ValueError("Use rna_sample_runs(args) to rank separate RNA samples independently.")

    merged_config = hook_load_config(args)
    epitope_config = epitope_config_override or epitope_config_from_args(args, merged_config=merged_config)
    prepared_background = direct_patient_background(args, epitope_config)
    vaccine_config = vaccine_config_from_args(args, merged_config=merged_config)
    resolve_isovar_args(args, vaccine_config, merged_config)
    protein_sequence_creator = hook_protein_creator(args)
    args.protein_sequence_length = protein_sequence_creator.protein_sequence_length
    logger.info(
        "RNA context target: %d aa for %d-aa peptides; selection=%s, "
        "compatible read-name support fraction=%s, minimum coverage=%d read objects/base",
        args.protein_sequence_length, args.protein_context_peptide_length,
        args.protein_sequence_preference, args.min_protein_sequence_support_fraction,
        args.min_variant_sequence_coverage)
    if 'peptide' in resolve_vaccine_types(args):
        manufacturability_config = manufacturability_config_from_args(
            args, merged_config=merged_config)
    else:
        manufacturability_config = None

    args.vaccine_peptide_length = vaccine_config.preferred_peptide_length
    args.padding_around_mutation = vaccine_config.padding_around_mutation
    args.max_vaccine_peptides_per_variant = vaccine_config.max_vaccine_peptides_per_variant
    args.max_vaccine_peptides_per_mutation = vaccine_config.max_vaccine_peptides_per_variant
    args.num_epitopes_per_vaccine_peptide = vaccine_config.num_target_epitopes_to_keep

    if loaded_variants is None:
        has_variant_args = any(
            getattr(args, name, None) for name in ('vcf', 'maf', 'variant', 'json_variants')
        )
        if has_variant_args:
            loaded_variants = hook_variant_collection(args)
        else:
            loaded_variants = hook_variant_collection_cls([])
    if variants_already_filtered:
        filtered_variants = loaded_variants
    else:
        filtered_variants = hook_filter_variants(loaded_variants)
    filtered_set = set(filtered_variants) if len(filtered_variants) != len(loaded_variants) else None
    dropped_unannotatable = (
        [v for v in loaded_variants if v not in filtered_set]
        if filtered_set is not None
        else []
    )
    if isinstance(hook_variant_collection_cls, type) and isinstance(filtered_variants, hook_variant_collection_cls):
        small_variants, sv_variants_from_vcf = filtered_variants.partition_structural_variants()
    else:
        small_variants = filtered_variants
        sv_variants_from_vcf = hook_variant_collection_cls([])
    pre_combine_small = list(small_variants)
    if not variants_already_filtered:
        small_variants = hook_combine_cis(small_variants, args)
    cis_combined_applied = (
        len(small_variants) != len(pre_combine_small)
        or list(small_variants) != pre_combine_small
    )
    if len(sv_variants_from_vcf) > 0 and not getattr(args, 'bam', None):
        if cis_combined_applied:
            variants = recombine_variant_collections(
                small_variants,
                sv_variants_from_vcf,
                base_collection=filtered_variants,
                variant_collection_cls=hook_variant_collection_cls,
            )
        else:
            variants = filtered_variants
    else:
        variants = small_variants
    if getattr(args, 'host_reference', None):
        raise ValueError('Use --host-reference with native antigen inputs or saved --external-input epitopes')
    references = list({id(v.genome): v.genome for v in loaded_variants}.values())
    if getattr(args, 'genome', None) is not None:
        references.append(args.genome)
    state.input_species_scope = scope_dict(validate_prediction_species(
        args, references, hook_mhc_alleles(args), 'Direct prediction', state=state))
    proxy_expression_lookup = None
    proxy_cancer = getattr(args, 'cancer_type', None)
    from .external_rescoring import cta_gene_expression_path
    gene_expr_table = None if cta_gene_expression_path(args) else getattr(args, 'gene_expression', None)
    if gene_expr_table:
        from .proxy_expression import PatientBulkExpressionLookup

        proxy_expression_lookup = PatientBulkExpressionLookup(
            gene_expr_table,
            id_column=getattr(args, 'gene_expression_id_column', None),
            value_column=getattr(args, 'gene_expression_value_column', None),
            genome=(references[0] if references else None),
        )
        state.proxy_expression_summary = {
            'requested': str(gene_expr_table),
            'cancer_code': proxy_expression_lookup.cancer_code,
            'source_cohort': proxy_expression_lookup.source_cohort,
            'source_label': proxy_expression_lookup.source_label,
            'n_reference_samples': 1,
        }
        logger.info(
            "Loaded patient bulk-RNA gene expression table %s (%s; id=%s, value=%s) "
            "for 0-read DNA-only fallback loci.",
            gene_expr_table,
            proxy_expression_lookup.source_label,
            proxy_expression_lookup.id_column,
            proxy_expression_lookup.value_column,
        )
    elif proxy_cancer and not getattr(args, 'gene_expression', None):
        from .proxy_expression import (
            OncoRefProxyExpressionLookup,
            validate_human_host_for_proxy_expression,
        )
        validate_human_host_for_proxy_expression(
            state.input_species_scope.get('host_taxon_id'),
            proxy_cancer,
        )
        proxy_expression_lookup = OncoRefProxyExpressionLookup(proxy_cancer)
        state.proxy_expression_summary = {
            'requested': proxy_cancer,
            'cancer_code': proxy_expression_lookup.cancer_code,
            'source_cohort': proxy_expression_lookup.source_cohort,
            'source_label': proxy_expression_lookup.source_label,
            'n_reference_samples': proxy_expression_lookup.n_reference_samples,
        }
        logger.info(
            "Loaded OncoRef whole-gene cohort proxy expression for %s (%s); "
            "clearly labeled as cohort proxy expression, never patient RNA.",
            proxy_expression_lookup.cancer_code,
            proxy_expression_lookup.source_label,
        )
    predictors_list = configured_prediction_models(args, hook_mhc_alleles(args), state=state)
    state.candidate_prediction_mode = 'direct inference'
    if len(predictors_list) == 1:
        mhc_predictor = predictors_list[0]
    else:
        from topiary import TopiaryPredictor
        mhc_predictor = TopiaryPredictor(models=predictors_list)
        logger.info(
            "Running %d MHC/epitope predictors: %s. Combine scores opt-in via "
            "``epitopes.score_expr`` (e.g. "
            "``affinity[mhcflurry] * 0.5 + affinity[netmhcpan] * 0.5``, "
            "``peptide_view(immunogenicity[calis].score)``, or "
            "``peptide_view(foreignness[weirdo].score)``).",
            len(predictors_list),
            [getattr(p, '__class__', type(p)).__name__
             for p in predictors_list])

    resolved_host_genome = resolve_variants_genome(
        variants, references=references, fallback_genome=getattr(args, 'genome', None)
    )
    host_taxon_id = (
        resolve_host_scope(InputScope(), resolved_host_genome).host_taxon_id
        if resolved_host_genome is not None
        else state.input_species_scope.get('host_taxon_id')
    )
    validate_candidate_models(mhc_predictor, host_taxon_id=host_taxon_id)

    capture_native = epitope_dataset is None and any(getattr(args, name, None) for name in (
        'output_epitopes', 'output_antigens', 'output_ascii_report', 'output_html_report', 'output_pdf_report'))
    if capture_native:
        from .construct_replay import pipeline_native_dataset
        epitope_dataset = pipeline_native_dataset(args, variants, epitope_config,
                                                 patient_background=prepared_background)
    nominated = [*variants, *sv_variants_from_vcf] if getattr(args, "bam", None) else variants
    if hook_germline_variants is germline_variants_from_args:
        from .germline_proteome import load_scoped_germline_contexts

        germline_variants, patient_normal = load_scoped_germline_contexts(
            args,
            nominated,
            genome=resolved_host_genome,
        )
    else:
        germline_variants = hook_germline_variants(args, nominated)
        patient_normal = germline_variants
        if germline_variants is not None and getattr(args, "germline_window_bp", None) != "all":
            full_args = copy(args)
            full_args.germline_window_bp = "all"
            patient_normal = hook_germline_variants(full_args, nominated)
    has_bam = bool(getattr(args, 'bam', None))
    output_isovar_csv = getattr(args, 'output_isovar_csv', None) or None
    output_rna_candidates = getattr(args, 'output_rna_candidates', None) or None
    output_phase_refined_effects = getattr(args, 'output_phase_refined_effects_json', None) or None
    dna_options, output_effects_json, has_dna_override = resolve_direct_dna_annotation_options(
        args,
        loaded_variants,
        has_bam=has_bam,
        dropped_unannotatable=dropped_unannotatable,
        cis_combined_applied=cis_combined_applied,
        executed_small_count=len(variants),
        executed_sv_count=len(sv_variants_from_vcf),
    )

    state.upstream_stage_status = (
        {
            "dna_annotation": "available",
            "rna_reconstruction": "available",
            "rna_phase_refinement": "available",
        }
        if has_bam
        else {
            "dna_annotation": "available",
            "rna_reconstruction": "unavailable_dna_only",
            "rna_phase_refinement": "unavailable_dna_only",
        }
    )

    from varcode import DEFAULT_GERMLINE_OVERLAP

    germline_window_val = resolve_germline_window_bp(args)
    germline_overlap_val = getattr(args, "germline_overlap", DEFAULT_GERMLINE_OVERLAP)

    input_dna_annotation = None
    phase_refined_annotation = None
    written_upstream: dict[str, Path] = {}
    need_input_dna_annotation = bool(
        output_effects_json is not None
        or output_phase_refined_effects is not None
        or (not has_bam and has_dna_override)
    )
    if need_input_dna_annotation:
        from isovar import annotate_input_dna_effects
        from isovar.main import matched_germline_context

        if output_effects_json is not None:
            hook_ensure_parent(output_effects_json)
        dna_genome = resolve_variants_genome(
            loaded_variants,
            references=references,
            fallback_genome=getattr(args, "genome", None),
        )
        dna_germline_ctx = (
            matched_germline_context(
                germline_variants,
                loaded_variants,
                dna_genome,
                window_bp=germline_window_val,
                overlap_policy=germline_overlap_val,
            )
            if germline_variants is not None
            else None
        )
        input_dna_annotation = annotate_input_dna_effects(
            loaded_variants,
            options=dna_options,
            germline=dna_germline_ctx,
            stage="input",
            nc_orf_catalog=nc_orf_catalog_from_args(args) if has_bam else None,
            output_effects_json=output_effects_json,
        )
        state.dna_annotation = input_dna_annotation
        if output_effects_json is not None:
            written_upstream["varcode_effects_json"] = Path(output_effects_json).expanduser()

    isovar_run_config = None
    effective_sample_id = None
    effective_source = None
    effective_library_ids = None

    if has_bam:
        sv_inputs = sv_variants_from_vcf
        # Forward all inherited Isovar SV search limits and exploratory ORF flags (#1191).
        isovar_kwargs = dict(sv_kwargs_from_args(args))
        if sv_inputs:
            sv_genome = resolve_variants_genome(
                filtered_variants,
                references=references,
                fallback_genome=getattr(args, "genome", None),
            )
            if sv_genome is None:
                raise ValueError(
                    "SV RNA reconstruction requires a reference genome "
                    "(pass --genome or supply variants with a resolved reference)."
                )
            isovar_kwargs.update(sv_variants=sv_inputs, sv_genome=sv_genome)
        with timed_step(
                logger, "Collecting RNA reads and assembling protein sequences for %d variant(s)",
                "Assembled RNA-supported sequences for %d variant(s) in %.0fs", len(variants) + len(sv_inputs)):
            variant_genome = (
                variants[0].genome
                if len(variants) > 0
                else (sv_inputs[0].genome if sv_inputs else None)
            )
            rna_sample = getattr(args, 'rna_sample', None)
            if rna_sample is not None:
                alignment_file = rna_sample
                effective_library_ids = tuple(getattr(rna_sample, 'library_ids', ()) or ()) or None
            elif hook_alignment_file is isovar_alignment_file_from_args:
                alignment_file = hook_alignment_file(args, genome=variant_genome)
            else:
                alignment_file = hook_alignment_file(args)
            cram_ref = isovar_cram_reference_from_args(args, genome=variant_genome)
            num_workers = getattr(args, "num_workers", DEFAULT_NUM_WORKERS)
            if num_workers != DEFAULT_NUM_WORKERS:
                isovar_kwargs["num_workers"] = num_workers
            # Workers reopen the alignment even when the parent already has a BAM handle.
            threads = getattr(args, "num_rna_decompression_threads", NUM_RNA_DECOMPRESSION_THREADS)
            if threads != NUM_RNA_DECOMPRESSION_THREADS:
                isovar_kwargs["decompression_threads"] = threads
            skip_non_coding = getattr(args, "skip_non_coding_bam_fetch", False)
            if skip_non_coding is not False:
                isovar_kwargs["skip_non_coding_bam_fetch"] = skip_non_coding
            direct_sample_id = getattr(args, "rna_sample_id", None) or (
                epitope_dataset.provenance[0].scope.sample_id
                if epitope_dataset is not None and epitope_dataset.provenance
                else None
            )
            if direct_sample_id is None and rna_sample is not None:
                direct_sample_id = getattr(rna_sample, "sample_id", None)
            effective_sample_id = str(direct_sample_id) if direct_sample_id else None
            effective_source = (
                getattr(args, "rna_source", None)
                or (
                    epitope_dataset.provenance[0].scope.library_id
                    if epitope_dataset is not None and epitope_dataset.provenance
                    else None
                )
                or (
                    str(args.bam[0])
                    if isinstance(args.bam, (list, tuple)) and args.bam
                    else (str(args.bam) if isinstance(args.bam, str) else None)
                )
            )
            resolved_read_collector = hook_read_collector(args)
            resolved_filter_thresholds = hook_filter_thresholds(args)
            resolved_nc_orf_catalog = nc_orf_catalog_from_args(args)
            resolved_phasing_params = hook_phasing_params(args, variants)

            if output_rna_candidates or output_isovar_csv or has_dna_override:
                isovar_run_config = build_direct_isovar_run_config(
                    args,
                    read_collector=resolved_read_collector,
                    protein_sequence_creator=protein_sequence_creator,
                    filter_thresholds=resolved_filter_thresholds,
                    nc_orf_catalog=resolved_nc_orf_catalog,
                    phasing_params=resolved_phasing_params,
                    sv_options=isovar_kwargs.get("sv_options"),
                    num_workers=num_workers,
                    decompression_threads=threads,
                    skip_non_coding_bam_fetch=skip_non_coding,
                    dna_annotation_options=dna_options if has_dna_override else None,
                )

            reusable_dna = (
                input_dna_annotation
                if input_dna_annotation is not None and not cis_combined_applied
                else None
            )
            use_execute_isovar = (
                hook_run_isovar is run_isovar
                and (
                    has_dna_override
                    or output_rna_candidates is not None
                    or output_phase_refined_effects is not None
                )
            )
            if use_execute_isovar:
                from isovar.main import execute_isovar_run

                if output_phase_refined_effects is not None:
                    hook_ensure_parent(output_phase_refined_effects)
                exec_kwargs = dict(isovar_kwargs)
                if effective_sample_id is not None:
                    exec_kwargs["sample_id"] = effective_sample_id
                if effective_source is not None:
                    exec_kwargs["source"] = effective_source
                if effective_library_ids is not None:
                    exec_kwargs["library_ids"] = effective_library_ids
                isovar_results, executed_dna_annotation, phase_refined_annotation = execute_isovar_run(
                    variants=variants,
                    germline_variants=germline_variants,
                    germline_window_bp=germline_window_val,
                    germline_overlap=germline_overlap_val,
                    alignment_file=alignment_file,
                    read_collector=resolved_read_collector,
                    protein_sequence_creator=protein_sequence_creator,
                    filter_thresholds=resolved_filter_thresholds,
                    nc_orf_catalog=resolved_nc_orf_catalog,
                    dna_annotation_options=dna_options if has_dna_override else None,
                    dna_annotation=reusable_dna,
                    output_varcode_effects=None,
                    output_phase_refined_effects=output_phase_refined_effects,
                    retain_rna_assessment=True,
                    **({"reference_filename": cram_ref} if cram_ref is not None else {}),
                    **normal_rna_kwargs_from_args(args),
                    **resolved_phasing_params,
                    **exec_kwargs,
                )
                if state.dna_annotation is None and executed_dna_annotation is not None:
                    state.dna_annotation = executed_dna_annotation
                state.phase_refined_annotation = phase_refined_annotation
                if output_phase_refined_effects is not None:
                    written_upstream["phase_refined_effects_json"] = Path(
                        output_phase_refined_effects
                    ).expanduser()
            else:
                if effective_sample_id and _callable_accepts_kwarg(hook_run_isovar, "sample_id"):
                    isovar_kwargs["sample_id"] = effective_sample_id
                if _callable_accepts_kwarg(hook_run_isovar, "germline_window_bp"):
                    isovar_kwargs["germline_window_bp"] = germline_window_val
                if _callable_accepts_kwarg(hook_run_isovar, "germline_overlap"):
                    isovar_kwargs["germline_overlap"] = germline_overlap_val
                if reusable_dna is not None and _callable_accepts_kwarg(hook_run_isovar, "dna_annotation"):
                    isovar_kwargs["dna_annotation"] = reusable_dna
                isovar_results = hook_run_isovar(
                    variants=variants,
                    germline_variants=germline_variants,
                    alignment_file=alignment_file,
                    read_collector=resolved_read_collector,
                    protein_sequence_creator=protein_sequence_creator,
                    filter_thresholds=resolved_filter_thresholds,
                    nc_orf_catalog=resolved_nc_orf_catalog,
                    **({"reference_filename": cram_ref} if cram_ref is not None else {}),
                    **normal_rna_kwargs_from_args(args),
                    **resolved_phasing_params,
                    **isovar_kwargs,
                )
    else:
        with timed_step(
                logger, "Annotating %d somatic variant(s) in DNA-only mode (no --bam supplied)",
                "Annotated %d somatic variant(s) in DNA-only mode in %.0fs", len(variants)):
            reusable_effects = (
                input_dna_annotation.effects
                if input_dna_annotation is not None and not cis_combined_applied
                else None
            )
            isovar_results = dna_only_isovar_results(
                variants,
                germline_variants=germline_variants,
                precomputed_effects=reusable_effects,
                dna_annotation_options=dna_options if has_dna_override else None,
            )

    if output_isovar_csv or output_rna_candidates:
        candidate_set, isovar_written = write_direct_isovar_exports(
            isovar_results,
            table_path=output_isovar_csv,
            rna_candidates_path=output_rna_candidates,
            sample_id=effective_sample_id,
            source=effective_source,
            library_ids=effective_library_ids,
            config=isovar_run_config,
            hook_isovar_to_df=hook_isovar_to_df,
            hook_ensure_parent=hook_ensure_parent,
        )
        state.isovar_candidate_set = candidate_set
        written_upstream.update(isovar_written)

    if written_upstream:
        state.upstream_exports.update(written_upstream)

    state.dna_allele_depths_by_variant = hook_dna_depths(
        loaded_variants,
        tumor_sample_name=getattr(args, 'tumor_sample_name', None),
    )

    dna_vaf_map = None
    if getattr(args, 'detect_apm_variants', True):
        from .apm_variants import detect_dna_mhc_and_apm_variants
        apm_pol = hook_load_config(args).get('apm_variants')
        dna_vaf_map = hook_dna_vaf(
            loaded_variants,
            tumor_sample_name=getattr(args, 'tumor_sample_name', None),
        )
        state.dna_vaf_by_variant = dna_vaf_map
        apm_detection = detect_dna_mhc_and_apm_variants(
            loaded_variants,
            isovar_results=isovar_results,
            patient_mhc_alleles=_active_target_alleles(args, state),
            dna_vaf_by_variant=dna_vaf_map,
            policy=apm_pol,
        )
        if apm_detection.has_findings:
            state.detected_dna_mhc_apm_bundle = apm_detection.to_mhc_allele_status_bundle()
            logger.info(
                "Detected %d DNA somatic MHC/APM variant(s) (%s).",
                len(apm_detection.variants),
                ", ".join(sorted({f"{v.gene}:{v.impact_class}" for v in apm_detection.variants})),
            )

    from .hitlist_evidence import LocalHitlistLookup
    hitlist_lookup = (LocalHitlistLookup() if getattr(args, 'hitlist_local_evidence', False)
                      and (epitope_dataset is None or capture_native) else None)
    if epitope_config.ms_evidence is not None and (epitope_dataset is None or capture_native):
        from .ms_lookup import MSLookup
        hitlist_lookup = MSLookup(epitope_config.ms_evidence)
    prediction_config = epitope_config
    if epitope_dataset is not None and not capture_native:
        from .external_rescoring import normalize_external_prediction_mode

        external_mode = normalize_external_prediction_mode(
            getattr(args, 'external_policy', None)
            or getattr(args, 'external_predictions', 'keep')
        )
        if not can_prefilter_direct_predictions(
            epitope_config,
            mode=external_mode,
            hitlist_local_evidence=bool(getattr(args, 'hitlist_local_evidence', False)),
            output_policy_dir=getattr(args, 'output_policy_dir', None),
        ):
            from msgspec.structs import replace as struct_replace
            prediction_config = struct_replace(
                epitope_config,
                selection_policy=None,
                filter_expr=None,
                score_expr='1.0',
                min_epitope_score=0,
                ms_evidence=None,
            )
    policy_evaluations = []
    patient_background = prepared_background or direct_patient_background(args, epitope_config, isovar_results)
    ref_fallback_arg = getattr(args, 'reference_fallback', None)
    legacy_fallback_arg = getattr(args, 'allow_dna_only_fallback', None)
    effective_fallback = resolve_reference_fallback(ref_fallback_arg, legacy_fallback_arg)
    min_rna_alt_arg = getattr(args, 'fallback_min_alt_reads', None)
    if min_rna_alt_arg is None:
        min_rna_alt_arg = getattr(args, 'min_rna_alt_reads', None)
    min_flank_aa_arg = getattr(args, 'min_flank_aa', None)
    raw_topiary_frames: list[Any] = []
    direct_window_scope = getattr(args, "vaxrank_window_scope", None) or (
        "isovar_default" if has_bam else "dna_fallback_window"
    )
    direct_context_source = getattr(args, "vaxrank_context_source", None) or (
        "isovar_default" if has_bam else "dna_fallback"
    )
    direct_sample_name = effective_sample_id or getattr(args, "rna_sample_id", None) or (
        epitope_dataset.provenance[0].scope.sample_id
        if epitope_dataset is not None and epitope_dataset.provenance
        else None
    )
    extra_vaxrank_kwargs: dict[str, Any] = {}
    if _callable_accepts_kwarg(hook_run_vaxrank, "raw_predictions_out"):
        extra_vaxrank_kwargs["raw_predictions_out"] = raw_topiary_frames
    if _callable_accepts_kwarg(hook_run_vaxrank, "sample_name") and direct_sample_name:
        extra_vaxrank_kwargs["sample_name"] = str(direct_sample_name)
    if _callable_accepts_kwarg(hook_run_vaxrank, "window_scope"):
        extra_vaxrank_kwargs["window_scope"] = direct_window_scope
    if _callable_accepts_kwarg(hook_run_vaxrank, "context_source"):
        extra_vaxrank_kwargs["context_source"] = direct_context_source

    vaxrank_results = hook_run_vaxrank(
        isovar_results=isovar_results,
        mhc_predictor=mhc_predictor,
        vaccine_peptide_length=args.vaccine_peptide_length,
        max_vaccine_peptides_per_variant=args.max_vaccine_peptides_per_variant,
        num_target_epitopes_to_keep=args.num_epitopes_per_vaccine_peptide,
        epitope_config=prediction_config,
        vaccine_config=vaccine_config,
        manufacturability_config=manufacturability_config,
        reference_fallback=effective_fallback,
        **({'min_rna_alt_reads': int(min_rna_alt_arg)} if min_rna_alt_arg is not None else {}),
        **({'min_flank_aa': int(min_flank_aa_arg)} if min_flank_aa_arg is not None else {}),
        proxy_expression_lookup=proxy_expression_lookup,
        **({'epitope_dataset': epitope_dataset} if epitope_dataset is not None else {}),
        **({'defer_window_selection': False} if capture_native else {}),
        **({'policy_evaluations': policy_evaluations} if (
            prediction_config.selection_policy and (capture_native or epitope_dataset is None)
        ) else {}),
        **({'patient_background': patient_background} if patient_background is not None else {}),
        **({'annotate': hitlist_lookup} if hitlist_lookup is not None else {}),
        **({'germline_variants': patient_normal} if patient_normal is not None else {}),
        **extra_vaxrank_kwargs,
    )

    run_policy = write_run_policy(args, policy_evaluations, epitope_config, vaccine_config, state=state)
    if epitope_dataset is not None:
        direct_genome = resolve_variants_genome(
            variants,
            references=references,
            fallback_genome=getattr(args, "genome", None),
        )
        attach_direct_nc_orf_candidates(
            epitope_dataset,
            vaxrank_results.isovar_results,
            args=args,
            predictor=mhc_predictor,
            genome=direct_genome,
            epitope_config=prediction_config,
            merged_config=merged_config,
            hitlist_lookup=hitlist_lookup,
            state=state,
            raw_predictions_out=raw_topiary_frames,
        )
        from .input_coverage import record_direct_coverage
        record_direct_coverage(
            epitope_dataset, vaxrank_results, loaded_variants,
            window_selection_performed=capture_native,
            filter_thresholds=hook_filter_thresholds(args),
            min_peptide_length=vaccine_config.min_peptide_length,
            preferred_peptide_length=vaccine_config.preferred_peptide_length,
        )
    from .epitope_logic import build_pre_ranking_topiary_result
    state.topiary_result = build_pre_ranking_topiary_result(
        raw_topiary_frames,
        consumer_mode="direct_rna" if has_bam else "direct_dna_only",
        sample_name=str(direct_sample_name) if direct_sample_name else None,
        context_source=direct_context_source,
        window_scope=direct_window_scope,
    )
    if capture_native and epitope_dataset is not None:
        from .construct_replay import initialize_construct_replay, capture_direct_sources
        epitope_dataset.result = EpitopeDataset.from_predictions(epitope_dataset.epitopes).result
        annotate_direct_sources(epitope_dataset.result.df, epitope_dataset)
        if hitlist_lookup is not None:
            hitlist_lookup.annotate_captured(epitope_dataset.result.df)
            epitope_dataset.selection['hitlist_local_queries'] = hitlist_lookup.queries
            evidence = epitope_dataset.selection.setdefault('source_evidence', {})
            for provenance in epitope_dataset.provenance:
                evidence.setdefault(provenance.input_id, {})['hitlist_local_queries'] = hitlist_lookup.queries
        capture_direct_sources(
            epitope_dataset,
            vaxrank_results,
            dna_vaf_by_variant=(
                dna_vaf_map
                if dna_vaf_map is not None
                else hook_dna_vaf(
                    loaded_variants,
                    tumor_sample_name=getattr(args, 'tumor_sample_name', None),
                )
            ),
        )
        epitope_dataset.policy_evaluations = policy_evaluations
        if run_policy is not None:
            epitope_dataset.selection['run_configuration'] = run_policy
        initialize_construct_replay(
            args, epitope_dataset, vaccine_config, manufacturability_config, state=state
        )
        if getattr(args, 'output_epitopes', None):
            epitope_dataset.save(args.output_epitopes)
    return vaxrank_results


def direct_input_scope(args, epitope_config, *, pooled=False):
    """Resolve actual variant/RNA scope before any source starts prediction."""
    from .epitope_config import EpitopeConfig
    epitope_config = epitope_config or EpitopeConfig()
    from mhctools.cli import mhc_alleles_from_args
    from varcode.cli import variant_collection_from_args

    manifest = getattr(args, 'input_manifest', None)
    if pooled and not manifest:
        raise ValueError('Combining direct variants/RNA with other sources requires --input-manifest '
                         'to declare their shared patient, reference_assembly and mhc_alleles')
    declarations = read_input_manifest(manifest, include_direct=True)[1] if manifest else {
        'patient_id': getattr(args, 'output_patient_id', None) or None}
    precomputed_hashes = declarations.pop('file_sha256', None)
    declarations = with_species_declarations(declarations, species_scope_from_args(args), 'Direct variant/RNA input')
    scope = scope_from_mapping(declarations, 'Direct variant/RNA input')
    from .patient_background import direct_patient_background, direct_rna_scope
    background = direct_patient_background(args, epitope_config)
    scope = combine_scopes(scope, direct_rna_scope(args, background), 'Direct RNA')
    alleles = normalize_alleles(mhc_alleles_from_args(args), 'Direct prediction')
    if not alleles:
        raise ValueError('Direct variant/RNA predictions require explicit MHC alleles')
    if scope.mhc_alleles is None and not manifest:
        scope = combine_scopes(scope, scope_from_mapping({'mhc_alleles': alleles}, 'Direct alleles'), 'Direct alleles')
    has_small_variants = any(
        getattr(args, name, None) for name in ('vcf', 'maf', 'variant', 'json_variants')
    )
    if has_small_variants:
        variants = variant_collection_from_args(args)
    else:
        from varcode import VariantCollection
        variants = VariantCollection([])
    if getattr(args, 'combine_cis_snvs', False):
        variants = maybe_combine_cis_snvs(filter_unannotatable_variants(variants), args)
    context = load_reference_context(getattr(args, 'reference_context', None))
    if context is not None:
        scope = combine_scopes(scope, scope_from_mapping({
            'host_taxon_id': context.taxon_id, 'reference_assembly': context.genome_build,
            'annotation': f'{context.annotation_name}:{context.annotation_version}',
        }, 'Direct reference_context'), 'Direct reference_context')
    distinct_genomes = tuple({id(v.genome): v.genome for v in variants}.values())
    for genome in distinct_genomes:
        scope = combine_scopes(scope, scope_from_mapping({
            'reference_assembly': resolved_reference_assembly(genome),
            'annotation': 'ensembl:' + str(genome.release) if hasattr(genome, 'release') else None,
        }, 'Direct variant reference'), 'Direct variant reference')
    paths = direct_input_paths(args)
    provisional_declarations: dict[str, Any] = {}
    if context is not None:
        provisional_declarations['reference_context'] = context.to_dict()
    if precomputed_hashes:
        provisional_declarations['file_sha256'] = dict(precomputed_hashes)
    provisional = InputProvenance(
        input_id='direct', source_format='vcf_bam', path='; '.join(paths) or 'inline variants', scope=scope,
        content_sha256='', report_declarations=provisional_declarations)
    validate_input_scopes([provisional], prediction_alleles=alleles,
        retained_genomes={'direct': distinct_genomes},
        reference_context=context)
    return provisional, variants, context, declarations, paths, alleles


def _invoke_direct_runner(runner, args, run_kwargs, state):
    """Pass *state* only when *runner* explicitly declares a ``state`` parameter."""
    if state is not None:
        try:
            sig = inspect.signature(runner)
            accepts_state = 'state' in sig.parameters
        except (TypeError, ValueError):
            accepts_state = False
        if accepts_state:
            return runner(args, **run_kwargs, state=state)
    return runner(args, **run_kwargs)


def annotate_direct_sources(frame, dataset: EpitopeDataset) -> None:
    """Attach source and comparator fields to direct measurements in place.

    Parameters
    ----------
    frame : pandas.DataFrame
        Long-form predictions before Topiary assigns observation identifiers.
    dataset : EpitopeDataset
        Captured direct occurrences, with one provenance record.

    Returns
    -------
    None
        All measurement rows of an occurrence receive its recorded fields.
    """
    import pandas as pd

    if frame.empty:
        return
    provenance, = dataset.provenance
    sources = []
    source_index = {}
    by_prediction = {}
    fragment_fields = (
        'n_rna_alt', 'n_rna_ref', 'n_rna_overlapping', 'n_rna_supporting_protein_sequence',
        'rna_evidence_method', 'rna_evidence_subject', 'sequence_source', 'sequence_source_version', 'dna_vaf',
    )
    if any(f.proxy_expression_cancer_code for f in dataset.mutation_fragments.values()):
        fragment_fields += ('proxy_expression_tpm', 'proxy_expression_cancer_code', 'proxy_expression_source')

    for key, antigen in dataset.antigens.items():
        fragment = dataset.mutation_fragments.get(key)
        identity = (id(antigen), id(fragment))
        if identity not in source_index:
            protein = antigen.to_protein_fragment(protein_fragment=fragment)
            fields = {name: getattr(fragment, name, None) for name in fragment_fields}
            fields.update({name: getattr(antigen, name) for name in (
                'gene_id', 'transcript_ids', 'protein_ids', 'species', 'source_identifier')})
            fields.update({name: getattr(protein, name) for name in (
                'source_type', 'variant', 'effect', 'effect_type', 'gene', 'transcript_id', 'transcript_name')})
            fields['gene_name'] = fragment.gene_name if fragment is not None else antigen.display_gene_name
            source_index[identity] = len(sources)
            sources.append(fields)
        by_prediction[key] = source_index[identity]

    # Equal peptides and even equal offsets can have different source records.
    # Do not key this join by sequence or allele (processing rows lack one).
    ids = frame['prediction_id']
    if sources:
        metadata = pd.DataFrame.from_records(sources).reindex(ids.map(by_prediction))
        metadata.index = frame.index
        frame[metadata.columns] = metadata
    epitopes = {e.prediction_group_source: e for e in dataset.epitopes}
    names = {key: e.source_name for key, e in epitopes.items() if e.source_name}
    if names:
        mapped = ids.map(names)
        frame['source_sequence_name'] = mapped.where(mapped.notna(), frame['source_sequence_name'])
    for column in ('occurs_in_reference', 'occurs_in_non_CTA_reference'):
        frame[column] = ids.map({key: getattr(e, column) for key, e in epitopes.items()})
    frame['contains_mutant_residues'] = ids.map({
        key: e.overlaps_mutation for key, e in epitopes.items()
        if key in dataset.mutation_fragments
    })
    frame['wt_peptide'] = ids.map({
        key: e.wt.sequence for key, e in epitopes.items() if e.wt and e.wt.sequence
    }).astype('str')
    frame['wt_peptide_length'] = frame['wt_peptide'].str.len().astype('Int64')
    for name, value in provenance_columns(provenance).items():
        frame[name] = value
    frame['input_source'] = provenance.input_id
    frame['input_format'] = provenance.source_format
    frame['input_path'] = provenance.path


def prepare_direct_report(
    args,
    reports,
    epitope_config,
    *,
    prepared_input=None,
    state=None,
    direct_runner=None,
):
    """Validate input scope, then predict only the direct candidates."""
    from .run_state import RunState
    from .vaf import extract_dna_vaf_by_variant

    if state is None:
        state = RunState()
    provisional, variants, context, declarations, paths, alleles = (
        prepared_input or direct_input_scope(args, epitope_config, pooled=bool(reports)))
    scope = provisional.scope
    manifest = getattr(args, 'input_manifest', None)
    shared = validate_input_scopes([provisional] + [r.input_provenance for r in reports],
                          prediction_alleles=alleles,
                          retained_genomes={'direct': tuple({id(v.genome): v.genome for v in variants}.values())},
                          reference_context=context)
    state.input_species_scope = scope_dict(shared)
    precomputed_hashes = provisional.report_declarations.get('file_sha256')
    report_declarations = {
        k: v for k, v in provisional.report_declarations.items() if k != 'file_sha256'
    }
    if getattr(args, 'normal_bam', None):
        from isovar.cli.rna_args import normal_rna_kwargs_from_args
        report_declarations['normal_rna'] = normal_rna_kwargs_from_args(args)
    sample = getattr(args, 'rna_sample', None)
    if sample is not None:
        report_declarations['rna_libraries'] = {
            lib.library_id: str(lib.path) for lib in sample.libraries}
    provenance = build_direct_input_provenance(
        args,
        variants,
        scope=scope,
        paths=paths,
        report_declarations=report_declarations,
        manifest_path=str(Path(manifest).resolve()) if manifest else None,
        manifest_declarations=declarations,
        precomputed_hashes=precomputed_hashes,
    )
    dataset = EpitopeDataset.from_predictions((), config=epitope_config)
    dataset.provenance = (provenance,)
    run_kwargs: dict[str, Any] = dict(
        epitope_dataset=dataset,
        epitope_config_override=epitope_config,
        loaded_variants=variants,
    )
    if getattr(args, 'combine_cis_snvs', False):
        run_kwargs['variants_already_filtered'] = True
    runner = direct_runner or run_direct_variants
    results = _invoke_direct_runner(runner, args, run_kwargs, state)
    dna_vaf = (
        state.dna_vaf_by_variant
        if state.dna_vaf_by_variant is not None
        else extract_dna_vaf_by_variant(
            variants, tumor_sample_name=getattr(args, 'tumor_sample_name', None)
        )
    )
    from .construct_replay import capture_direct_sources
    capture_direct_sources(dataset, results, dna_vaf_by_variant=dna_vaf)
    # Preserve shared MutantProteinFragment object identity across epitopes
    # belonging to the same variant so downstream serialization/grouping
    # deduplicates by id(fragment) instead of repeating work per epitope.
    updated_fragments = {}
    for fragment in dataset.mutation_fragments.values():
        frag_id = id(fragment)
        if frag_id not in updated_fragments:
            new_vaf = dna_vaf.get(fragment.variant, fragment.dna_vaf)
            updated_fragments[frag_id] = (
                fragment if new_vaf == fragment.dna_vaf
                else replace(fragment, dna_vaf=new_vaf)
            )
    dataset.mutation_fragments = {
        key: updated_fragments[id(fragment)]
        for key, fragment in dataset.mutation_fragments.items()
    }
    normalized_alleles: dict[str, str] = {'': ''}

    def norm_allele(allele):
        if not allele:
            return ''
        cached = normalized_alleles.get(allele)
        if cached is None:
            cached = normalize_hla_allele(allele)
            normalized_alleles[allele] = cached
        return cached

    def canonical_predictions(peptide):
        flat = peptide.predictions_flat()
        if all(p.allele == norm_allele(p.allele) for p in flat):
            return flat
        return tuple(
            p if p.allele == (na := norm_allele(p.allele)) else replace(p, allele=na)
            for p in flat
        )
    observed = sorted({norm_allele(p.allele)
                       for e in dataset.epitopes for p in e.predictions_flat() if p.allele})
    provenance = replace(provenance, observed_mhc_alleles=tuple(observed))
    dataset.provenance = (provenance,)
    dataset.epitopes = tuple(replace(
        e, predictions=canonical_predictions(e), input_provenance=provenance,
        comparators={name: replace(c, predictions=canonical_predictions(c))
                     for name, c in e.comparators.items()},
        patient_alleles=tuple(norm_allele(a) for a in e.patient_alleles),
        per_allele_scores={}, allele_attributions=()) for e in dataset.epitopes)
    frame = epitopes_to_topiary_df(dataset.epitopes)
    if frame.empty:
        frame = dataset.result.df.copy()
    annotate_direct_sources(frame, dataset)
    from .epitope_dsl import result_with_kind_support
    dataset.result = combine_sources(
        {provenance.input_id: result_with_kind_support(frame)},
        sample_name=scope.sample_id or scope.patient_id or provenance.input_id,
    )
    identities = dataset.result.df[['prediction_id', 'source_observation_id']].drop_duplicates()
    if identities.prediction_id.duplicated().any():
        raise ValueError('Direct prediction rows disagree about source occurrence identity')
    ids = dict(identities.itertuples(index=False, name=None))
    dataset.epitopes = tuple(replace(e, prediction_id=ids[e.prediction_id]) for e in dataset.epitopes)
    dataset.antigens = {ids.get(key, key): value for key, value in dataset.antigens.items()}
    dataset.mutation_fragments = {ids.get(key, key): value for key, value in dataset.mutation_fragments.items()}
    direct_topiary_frames = (
        (state.topiary_result.df,)
        if state.topiary_result is not None and not state.topiary_result.df.empty
        else ()
    )
    return ExternalReport('vcf_bam', provenance.path, report_df=dataset.report_frame(),
                          epitopes=dataset.epitopes, dataset=dataset,
                          input_provenance=provenance,
                          topiary_frames=direct_topiary_frames)
