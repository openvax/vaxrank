"""msgspec schemas for the vaxrank YAML config.

Top-level shape (post-2.19):

    epitopes:               # filter / score MHC ligand predictions
    vaccine_peptides:       # rank + antigen-window selection
                            # (modality-agnostic; absorbs the
                            # antigen-design knobs that used to
                            # live at the ``vaccine_constructs:``
                            # top level — antigen_content,
                            # epitopes_per_antigen,
                            # candidates_per_slot,
                            # min/max_antigen_length_aa)
    peptide:                # peptide-vaccine assembly +
                            # ``manufacturability`` sub-section
    mrna:                   # mRNA-vaccine assembly
    # future: dna:, ...

The pre-2.19 layout (``vaccine_constructs:`` wrapper, top-level
``manufacturability:``, ``vaccine_peptides.manufacturability:``) is
still accepted by the loader for one deprecation cycle — see
:func:`vaxrank.config.loader._migrate_legacy_layout`. The schema
itself is the new shape.
"""

from typing import Any, Optional, Union

import msgspec

from ..modalities import known_modalities


class EpitopesConfigSchema(
    msgspec.Struct,
    frozen=True,
    kw_only=True,
    forbid_unknown_fields=True,
):
    min_score: Optional[float] = None
    scoring_mode: Optional[str] = None
    logistic_midpoint: Optional[float] = None
    logistic_width: Optional[float] = None
    affinity_cutoff: Optional[float] = None
    percentile_rank_cutoff: Optional[float] = None
    top_epitopes_per_candidate: Optional[int] = None
    filter_expr: Optional[str] = None
    score_expr: Optional[str] = None
    default_methods: Optional[dict[str, str]] = None
    selection_policy: Optional[dict] = None
    # How peptide-level evidence (antigen processing, proteasomal cleavage)
    # is attributed to alleles — see vaxrank.allele_evidence.
    allele_free_evidence: Optional[str] = None
    allele_selection_axis: Optional[str] = None
    comparison_reference: Optional[str] = None
    patient_background_baseline: Optional[str] = None


class ManufacturabilityConfigSchema(
    msgspec.Struct,
    frozen=True,
    kw_only=True,
    forbid_unknown_fields=True,
):
    """Peptide-synthesis difficulty rules + thresholds.

    Lives under ``peptide.manufacturability:`` in the YAML (was
    top-level ``manufacturability:`` pre-2.19; the loader still
    accepts the old location with a deprecation warning).
    """
    max_c_terminal_hydropathy: Optional[float] = None
    min_kmer_hydropathy: Optional[float] = None
    max_kmer_hydropathy_low_priority: Optional[float] = None
    max_kmer_hydropathy_high_priority: Optional[float] = None
    rules: Optional[Union[str, list[str]]] = None
    process_profile: Optional[Union[str, dict[str, Any]]] = None
    max_failure_probability: Optional[float] = None


class SafetyPolicyConfigSchema(
    msgspec.Struct,
    frozen=True,
    kw_only=True,
    forbid_unknown_fields=True,
):
    """Vaccine safety avoidance, auditing, window repair, and near-self gate policy."""
    mode: Optional[Union[str, bool]] = None
    essential_tissue_tiers: Optional[list[str]] = None
    min_essential_ntpm: Optional[float] = None
    min_ms_observations: Optional[int] = None
    match_patient_alleles: Optional[bool] = None
    min_target_score_fraction: Optional[float] = None
    hitlist_release_path: Optional[str] = None
    binding_percentile_max: Optional[float] = None
    presentation_percentile_max: Optional[float] = None
    model_combination: Optional[str] = None
    min_distance: Optional[int] = None
    conservative_min_distance: Optional[int] = None
    conservative_blosum62_min_score: Optional[int] = None
    additional_conservative_pairs: Optional[list[Any]] = None
    allow_shift: Optional[bool] = None
    allow_trim: Optional[bool] = None
    max_shift_aa: Optional[int] = None
    min_repaired_length_aa: Optional[int] = None
    preserve_required_safe_targets: Optional[bool] = None
    rescan_final_construct: Optional[bool] = None
    cta_set: Optional[str] = None
    additional_cta_gene_ids: Optional[list[str]] = None
    force_negative_gene_ids: Optional[list[str]] = None
    tissue_groups: Optional[list[str]] = None
    additional_tissues: Optional[list[str]] = None
    excluded_tissues: Optional[list[str]] = None
    ihc_levels: Optional[list[str]] = None
    ihc_reliabilities: Optional[list[str]] = None


class VaccinePeptidesConfigSchema(
    msgspec.Struct,
    frozen=True,
    kw_only=True,
    forbid_unknown_fields=True,
):
    """Modality-agnostic ranking + antigen-window selection.

    Absorbs the antigen-design knobs (``antigen_content``,
    ``epitopes_per_antigen``, ``candidates_per_slot``,
    ``min_antigen_length_aa`` / ``max_antigen_length_aa``) that
    lived at the ``vaccine_constructs:`` top level pre-2.19 — those
    are antigen *design*, consumed by every modality's writer, so
    they belong here next to the rest of the antigen-design knobs
    rather than bolted onto a "constructs" wrapper.

    Section name kept as ``vaccine_peptides`` for back-compat with
    pre-mRNA configs even though the contents are modality-agnostic.
    """
    preferred_length: Optional[int] = None
    min_length: Optional[int] = None
    max_length: Optional[int] = None
    padding_around_mutation: Optional[int] = None
    per_mutation: Optional[int] = None
    max_windows_per_antigen_source: Optional[int] = None
    antigen_allocation: Optional[dict] = None
    max_epitopes_per_candidate: Optional[int] = None
    score_fraction_of_best: Optional[float] = None
    combined_score_expr: Optional[str] = None
    ranking_rules: Optional[list[str]] = None
    included_lens_sources: Optional[list[str]] = None
    require_target_epitopes_in_variant: Optional[bool] = None
    window_selection: Optional[dict] = None
    shared_sequence_rna_policy: Optional[str] = None
    min_proxy_expression_tpm: Optional[float] = None
    # Antigen-design knobs hoisted from ``vaccine_constructs:`` top
    # level (post-2.19).
    antigen_content: Optional[str] = None
    epitopes_per_antigen: Optional[int] = None
    candidates_per_slot: Optional[int] = None
    min_antigen_length_aa: Optional[int] = None
    max_antigen_length_aa: Optional[int] = None
    safety: Optional[SafetyPolicyConfigSchema] = None


class PeptidePoolConfigSchema(
    msgspec.Struct,
    frozen=True,
    kw_only=True,
    forbid_unknown_fields=True,
):
    """Per-trial formulation policy for multi-pool peptide partitioning.

    Lives under ``peptide.pool_partition:`` in YAML configs. Every tier
    cutoff, allele competition weight, physicochemical balance weight, and
    formulation pH can be tuned and saved as a versioned trial policy.
    """
    strong_rank_threshold: Optional[float] = None
    medium_rank_threshold: Optional[float] = None
    strong_score_threshold: Optional[float] = None
    medium_score_threshold: Optional[float] = None
    strong_allele_weight: Optional[float] = None
    medium_allele_weight: Optional[float] = None
    allele_competition_weight: Optional[float] = None
    cysteine_pair_weight: Optional[float] = None
    gravy_balance_weight: Optional[float] = None
    charge_balance_weight: Optional[float] = None
    charge_ph: Optional[float] = None
    max_swap_passes: Optional[int] = None


class PeptideConstructConfigSchema(
    msgspec.Struct,
    frozen=True,
    kw_only=True,
    forbid_unknown_fields=True,
):
    """Top-level ``peptide:`` section — peptide-vaccine assembly +
    peptide-only manufacturability.

    Pre-2.19 this lived under ``vaccine_constructs.peptide:``; the
    wrapper got dropped because the cross-modality knobs that used
    to justify it (``antigen_content`` etc.) actually belong with
    the antigen-design knobs in ``vaccine_peptides:``.
    """
    mode: Optional[str] = None
    linker: Optional[str] = None
    antigens_per_construct: Optional[int] = None
    max_constructs: Optional[int] = None
    n_terminal_acetyl: Optional[bool] = None
    c_terminal_amide: Optional[bool] = None
    scale_mg: Optional[float] = None
    purity_percent: Optional[float] = None
    counterion: Optional[str] = None
    num_pools: Optional[int] = None
    pool_partition: Optional[PeptidePoolConfigSchema] = None
    manufacturability: Optional[ManufacturabilityConfigSchema] = None
    window_selection: Optional[dict] = None


class MrnaCDSOptimizationSchema(
    msgspec.Struct,
    frozen=True,
    kw_only=True,
    forbid_unknown_fields=True,
):
    """Per-trial policy for synthesis-safe mRNA CDS optimization and QC."""
    optimizer: Optional[str] = None
    lineardesign_executable: Optional[str] = None
    lineardesign_lambda: Optional[float] = None
    codonfm_model: Optional[str] = None
    codonfm_mode: Optional[str] = None
    codonfm_device: Optional[str] = None
    codonfm_num_candidates: Optional[int] = None
    codonfm_rounds: Optional[int] = None
    codonfm_seed: Optional[int] = None
    codonfm_executable: Optional[str] = None
    codonfm_python: Optional[str] = None
    codonfm_home: Optional[str] = None
    codonfm_timeout_seconds: Optional[float] = None
    gc_min: Optional[float] = None
    gc_max: Optional[float] = None
    gc_window_nt: Optional[int] = None
    max_homopolymer_length: Optional[int] = None
    avoid_t7_terminator: Optional[bool] = None
    avoid_restriction_sites: Optional[list[str]] = None
    uridine_depletion: Optional[bool] = None
    uridine_depletion_weight: Optional[float] = None
    avoid_uu_dinucleotides: Optional[bool] = None
    compute_mfe: Optional[bool] = None
    initiation_window_nt: Optional[int] = None


class MrnaJunctionOptimizationSchema(
    msgspec.Struct,
    frozen=True,
    kw_only=True,
    forbid_unknown_fields=True,
):
    """Per-trial policy for joint mRNA antigen ordering, linker selection,
    and optional proteasomal cleavage optimization."""
    optimize_order: Optional[bool] = None
    exact_dp_max_antigens: Optional[int] = None
    include_signal_peptide_boundary: Optional[bool] = None
    include_mitd_boundary: Optional[bool] = None
    strong_burden_weight: Optional[float] = None
    mild_burden_weight: Optional[float] = None
    cleavage_penalty_weight: Optional[float] = None
    cleavage_scoring: Optional[str] = None
    pepsickle_human_only: Optional[bool] = None
    pepsickle_threshold: Optional[float] = None
    linker_length_penalty: Optional[float] = None
    worst_rank_tiebreak_weight: Optional[float] = None
    max_2opt_passes: Optional[int] = None


class MrnaConstructConfigSchema(
    msgspec.Struct,
    frozen=True,
    kw_only=True,
    forbid_unknown_fields=True,
):
    """Top-level ``mrna:`` section — mRNA-vaccine assembly.

    No manufacturability sub-section: solid-phase peptide synthesis
    rules don't apply to in-vivo-translated mRNA. If mRNA grows its
    own assembly-difficulty rules (codon-optimization friction, IVT
    yield, …), add them as a parallel sub-section under a different
    name.
    """
    linker: Optional[str] = None
    antigens_per_construct: Optional[int] = None
    max_constructs: Optional[int] = None
    max_length_nt: Optional[int] = None
    signal_peptide: Optional[str] = None
    include_mitd: Optional[bool] = None
    mitd: Optional[str] = None
    utr_5p: Optional[str] = None
    utr_3p: Optional[str] = None
    poly_a_length: Optional[int] = None
    poly_a_segmented: Optional[bool] = None
    poly_a_first_segment: Optional[int] = None
    poly_a_segment_linker: Optional[str] = None
    codon_species: Optional[str] = None
    codon_method: Optional[str] = None
    cds_optimization: Optional[MrnaCDSOptimizationSchema] = None
    optimize_linkers: Optional[bool] = None
    junction_optimization: Optional[MrnaJunctionOptimizationSchema] = None
    junction_predictor: Optional[str] = None
    junction_alleles: Optional[str] = None
    junction_predictor_path: Optional[str] = None
    junction_predictor_models_path: Optional[str] = None
    junction_candidates: Optional[str] = None
    junction_rank_strong: Optional[float] = None
    junction_rank_kind: Optional[str] = None
    junction_rank_mild: Optional[float] = None


class IsovarConfigSchema(
    msgspec.Struct,
    frozen=True,
    kw_only=True,
    forbid_unknown_fields=True,
):
    """RNA context controls; null means use the resolved default."""

    protein_sequence_length: Optional[int] = None
    protein_context_peptide_length: Optional[int] = None
    protein_sequence_preference: Optional[str] = None
    min_protein_sequence_support_fraction: Optional[float] = None
    min_variant_sequence_coverage: Optional[int] = None
    sources: Optional[dict[str, dict]] = None


class EvidenceConfigSchema(msgspec.Struct, frozen=True, kw_only=True, forbid_unknown_fields=True):
    ms: Optional[dict] = None


class CompareConfigSchema(
    msgspec.Struct,
    frozen=True,
    kw_only=True,
    forbid_unknown_fields=True,
):
    """Per-trial thresholds for ``vaxrank compare`` run-to-run diff reports."""
    top_k_values: Optional[list[int]] = None
    primary_top_k: Optional[int] = None
    score_relative_change_threshold: Optional[float] = None
    expression_fold_change_threshold: Optional[float] = None
    rank_shift_highlight_threshold: Optional[int] = None
    include_pdf: Optional[bool] = None


class MHCAlleleStatusConfigSchema(
    msgspec.Struct,
    frozen=True,
    kw_only=True,
    forbid_unknown_fields=True,
):
    """Per-trial policy for cross-species MHC allele status / expression masking."""
    mask_lost_alleles: Optional[bool] = None
    mask_silenced_alleles: Optional[bool] = None
    mask_unresolvable_alleles: Optional[bool] = None
    expression_weight_mode: Optional[str] = None
    dna_loh_max_copy_number: Optional[float] = None
    min_scrna_resolvable_umis: Optional[int] = None
    silenced_tumor_to_immune_ratio: Optional[float] = None
    silenced_bulk_allele_ratio: Optional[float] = None
    min_purity_for_bulk_ase_call: Optional[float] = None


class APMVariantsConfigSchema(
    msgspec.Struct,
    frozen=True,
    kw_only=True,
    forbid_unknown_fields=True,
):
    """Per-trial policy for cross-species DNA somatic MHC & APM variant detection."""
    enabled: Optional[bool] = None
    flag_missense_as_review: Optional[bool] = None
    auto_mask_mhc_gene_lof_when_homozygous_locus: Optional[bool] = None
    min_rna_alt_reads_confirmed: Optional[int] = None
    extra_apm_genes: Optional[list[str]] = None
    extra_mhc_genes: Optional[list[str]] = None


class MHCExpressionConfigSchema(
    msgspec.Struct,
    frozen=True,
    kw_only=True,
    forbid_unknown_fields=True,
):
    """Per-trial policy for bulk RNA-seq MHC ASE estimation & companion tool ingestion."""
    kmer_size: Optional[int] = None
    min_discriminating_kmers: Optional[int] = None
    min_locus_supporting_reads: Optional[int] = None
    default_tumor_purity: Optional[float] = None
    lohhla_pvalue_threshold: Optional[float] = None
    dash_deletion_threshold: Optional[float] = None
    lilac_min_copy_number: Optional[float] = None


class SCRNATumorConfigSchema(
    msgspec.Struct,
    frozen=True,
    kw_only=True,
    forbid_unknown_fields=True,
):
    """Per-trial policy for single-cell tumor-cluster extraction, nTPM, and MHC ASE."""
    min_cells_per_cluster: Optional[int] = None
    min_somatic_variant_cells_for_tumor: Optional[int] = None
    min_somatic_variant_fraction_for_tumor: Optional[float] = None
    max_immune_marker_ntpm_for_tumor: Optional[float] = None
    min_immune_marker_ntpm_for_control: Optional[float] = None
    max_stromal_marker_ntpm_for_tumor: Optional[float] = None
    silenced_apm_tumor_to_immune_ratio: Optional[float] = None
    min_scrna_resolvable_umis: Optional[int] = None
    chemistry: Optional[str] = None
    tumor_markers: Optional[list[str]] = None
    explicit_tumor_clusters: Optional[list[str]] = None
    explicit_immune_clusters: Optional[list[str]] = None


class ClonalityConfigSchema(
    msgspec.Struct,
    frozen=True,
    kw_only=True,
    forbid_unknown_fields=True,
):
    """Per-trial policy for multi-modality AntigenClonality estimation and integration (#4)."""
    mode: Optional[str] = None
    clonal_threshold: Optional[float] = None
    subclonal_threshold: Optional[float] = None
    min_clonal_probability: Optional[float] = None
    min_clonality: Optional[float] = None
    weight_exponent: Optional[float] = None
    subclonal_floor: Optional[float] = None
    unassessed_weight: Optional[float] = None
    persistence_bonus: Optional[float] = None
    caller_discordance_threshold: Optional[float] = None
    caller_precedence: Optional[list[str]] = None
    min_scrna_detection_power: Optional[float] = None
    min_scrna_covered_cells: Optional[int] = None
    min_subcluster_cells: Optional[int] = None
    min_subcluster_ntpm: Optional[float] = None
    min_subcluster_alt_reads: Optional[int] = None
    min_latest_depth_for_loss: Optional[int] = None
    gene_level_combination: Optional[str] = None
    multi_region_aggregation: Optional[str] = None
    require_measured: Optional[bool] = None
    by_antigen_kind: Optional[dict[str, dict]] = None


class TumorBoardConfigSchema(
    msgspec.Struct,
    frozen=True,
    kw_only=True,
    forbid_unknown_fields=True,
):
    """Per-trial policy for tumor board dossier hard gates, review flags, and override replay."""
    forbid_override_exact_unsafe_self: Optional[bool] = None
    forbid_override_all_mhc_lost: Optional[bool] = None
    max_normal_alt_vaf: Optional[float] = None
    min_retained_mhc_score: Optional[float] = None
    require_dossier_sha256_match: Optional[bool] = None
    require_citation_keys: Optional[bool] = None
    require_rationale: Optional[bool] = None
    max_gravy_review_threshold: Optional[float] = None
    min_rna_alt_reads_review_threshold: Optional[int] = None
    flag_dna_only_proxy_for_review: Optional[bool] = None


class VaxrankConfigSchema(
    msgspec.Struct,
    frozen=True,
    kw_only=True,
    forbid_unknown_fields=True,
):
    name: Optional[str] = None
    policy_metadata: Optional[dict] = None
    evidence: Optional[EvidenceConfigSchema] = None
    isovar: Optional[IsovarConfigSchema] = None
    epitopes: Optional[EpitopesConfigSchema] = None
    vaccine_peptides: Optional[VaccinePeptidesConfigSchema] = None
    peptide: Optional[PeptideConstructConfigSchema] = None
    mrna: Optional[MrnaConstructConfigSchema] = None
    compare: Optional[CompareConfigSchema] = None
    mhc_allele_status: Optional[MHCAlleleStatusConfigSchema] = None
    apm_variants: Optional[APMVariantsConfigSchema] = None
    mhc_expression: Optional[MHCExpressionConfigSchema] = None
    scrna_tumor: Optional[SCRNATumorConfigSchema] = None
    clonality: Optional[ClonalityConfigSchema] = None
    tumor_board: Optional[TumorBoardConfigSchema] = None


MODALITY_CONFIG_SCHEMAS = {
    "peptide": PeptideConstructConfigSchema,
    "mrna": MrnaConstructConfigSchema,
}

if tuple(MODALITY_CONFIG_SCHEMAS) != known_modalities():
    raise RuntimeError(
        "MODALITY_CONFIG_SCHEMAS keys %r must match known_modalities() %r"
        % (tuple(MODALITY_CONFIG_SCHEMAS), known_modalities())
    )
for _modality in known_modalities():
    if _modality not in VaxrankConfigSchema.__struct_fields__:
        raise RuntimeError(
            "VaxrankConfigSchema is missing top-level field for modality %r" % (_modality,)
        )
