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


from contextlib import nullcontext
import logging
import math
from dataclasses import replace
from typing import Optional

from typing import Union

from numpy import isclose

from isovar import IsovarResult
from mhctools.base_predictor import BasePredictor
from topiary import (
    DEFAULT_MIN_RNA_ALT_READS,
    DEFAULT_REFERENCE_FALLBACK,
    REFERENCE_FALLBACK_MODES,
    TopiaryPredictor,
)

from .cis_phasing import (
    reconcile_cis_somatic_isovar_results,
    warn_if_focal_patient_background_with_cis_somatic,
)
from .epitope_config import EpitopeConfig
from .vaccine_config import (
    DEFAULT_COMBINED_SCORE_EXPR,
    MIXED_EXPRESSION_COMBINED_SCORE_EXPR,
    PROXY_EXPRESSION_COMBINED_SCORE_EXPR,
    VaccineConfig,
)
from .manufacturability_config import ManufacturabilityConfig
from .progress import progress, redirect_logging_for_progress, timed_step
from .epitope_logic import (
    EpitopePredictionRequest,
    index_epitopes_by_offset,
    predict_epitopes,
    predict_epitopes_batch,
    slice_indexed_epitopes,
)
from .mutant_protein_fragment import (
    MutantProteinFragment,
    RNA_EVIDENCE_METHOD_ALIGNMENT,
    effect_needs_germline_reannotation,
    reading_frame_key,
    reading_frame_label,
    resolve_germline_context,
)
from .reference_proteome import GermlineProteomeOverlay
from .ranking import (
    rank_constructs,
    select_near_best,
    SOURCE_AGNOSTIC_RANKING_RULES as SOURCE_AGNOSTIC_RANKING_RULES,
)
from .rna_support import slice_rna_support
from .vaccine_antigen import VaccineAntigen
from .vaccine_peptide import VaccinePeptide
from .vaxrank_results import VaxrankResults

logger = logging.getLogger(__name__)

_MULTIPLICATIVE_PROXY_EXPRS = frozenset({
    DEFAULT_COMBINED_SCORE_EXPR,
    PROXY_EXPRESSION_COMBINED_SCORE_EXPR,
    MIXED_EXPRESSION_COMBINED_SCORE_EXPR,
})


def resolve_proxy_expression_filter(
    proxy_expression_lookup,
    vaccine_config: Optional[VaccineConfig] = None,
) -> tuple[bool, float, bool]:
    """Return ``(enabled, min_tpm, strict_gt)`` for skipping unexpressed DNA-only loci.

    Only applies to 0-RNA-alt-read DNA-only fallback loci; RNA-backed variants
    are never filtered here.

    - Explicit ``vaccine_config.min_proxy_expression_tpm == 0.0`` disables
      filtering (retaining 0.0-TPM DNA-only loci).
    - Explicit ``vaccine_config.min_proxy_expression_tpm > 0.0`` requires
      ``tpm >= min_tpm`` for any ``proxy_expression_lookup`` (bulk RNA or cohort).
    - Default (``None``) skips ``tpm <= 0.0`` DNA-only loci when a measured
      :class:`~vaxrank.proxy_expression.PatientBulkExpressionLookup` is active
      under multiplicative expression scoring (where 0.0 TPM yields 0.0 score).
    """
    if proxy_expression_lookup is None:
        return False, 0.0, False
    configured = (
        vaccine_config.min_proxy_expression_tpm
        if vaccine_config is not None
        else None
    )
    if configured is not None:
        if configured <= 0.0:
            return False, 0.0, False
        return True, float(configured), False

    from .proxy_expression import PatientBulkExpressionLookup

    if not isinstance(proxy_expression_lookup, PatientBulkExpressionLookup):
        return False, 0.0, False
    expr = (
        vaccine_config.combined_score_expr
        if vaccine_config is not None
        else PROXY_EXPRESSION_COMBINED_SCORE_EXPR
    )
    if expr in _MULTIPLICATIVE_PROXY_EXPRS:
        return True, 0.0, True
    return False, 0.0, False


def _proxy_tpm_passes(tpm: float, *, min_tpm: float, strict_gt: bool) -> bool:
    return (tpm > min_tpm) if strict_gt else (tpm >= min_tpm)


def variant_is_unexpressed_in_bulk_rna(
    variant,
    proxy_expression_lookup,
    *,
    min_tpm: float = 0.0,
    strict_gt: bool = True,
) -> bool:
    """Return True when every annotated gene overlapping a non-SV variant is below ``min_tpm``.

    Structural variants are never pre-skipped here because fusion expression
    depends on the 5' upstream partner resolved during effect annotation.
    """
    from varcode import StructuralVariant

    if isinstance(variant, StructuralVariant):
        return False
    try:
        genes = getattr(variant, "genes", None)
    except Exception:
        return False
    if not genes:
        return False
    for gene in genes:
        gid = getattr(gene, "id", None) or getattr(gene, "gene_id", None)
        gname = getattr(gene, "name", None) or getattr(gene, "gene_name", None)
        if not gid and not gname:
            return False
        entry = proxy_expression_lookup.lookup(
            gene_id=str(gid) if gid else None,
            gene_name=str(gname) if gname else None,
        )
        tpm = float(entry.tpm) if entry is not None else 0.0
        if _proxy_tpm_passes(tpm, min_tpm=min_tpm, strict_gt=strict_gt):
            return False
    return True


def resolve_reference_fallback(
    reference_fallback: Optional[str] = None,
    allow_dna_only_fallback: Optional[bool] = None,
) -> str:
    """Resolve effective DNA reference-fallback policy (``never``, ``rna_alt``, or ``always``).

    When ``reference_fallback`` is omitted (``None``), translates the legacy
    ``allow_dna_only_fallback`` boolean (``True`` -> ``'always'``,
    ``False``/``None`` -> ``'never'``). Explicit contradictory pairs (such as
    ``reference_fallback='never'`` with ``allow_dna_only_fallback=True``, or
    ``reference_fallback='always'`` with ``allow_dna_only_fallback=False``)
    raise ``ValueError`` rather than silently reversing the explicit choice (#1176).
    """
    if allow_dna_only_fallback is not None and not isinstance(allow_dna_only_fallback, bool):
        raise ValueError(
            f"allow_dna_only_fallback must be a bool or None; got {allow_dna_only_fallback!r}."
        )
    if reference_fallback is None:
        return "always" if allow_dna_only_fallback else DEFAULT_REFERENCE_FALLBACK
    if not isinstance(reference_fallback, str) or reference_fallback not in REFERENCE_FALLBACK_MODES:
        raise ValueError(
            f"reference_fallback must be one of {REFERENCE_FALLBACK_MODES}; got {reference_fallback!r}."
        )
    if allow_dna_only_fallback is True and reference_fallback == "never":
        raise ValueError(
            "Contradictory fallback settings: reference_fallback='never' cannot be combined "
            "with allow_dna_only_fallback=True. Pass only reference_fallback."
        )
    if allow_dna_only_fallback is False and reference_fallback != "never":
        raise ValueError(
            f"Contradictory fallback settings: reference_fallback={reference_fallback!r} cannot be "
            "combined with allow_dna_only_fallback=False. Pass only reference_fallback."
        )
    return reference_fallback


def resolve_fragment_window_scope(
    protein_fragment: MutantProteinFragment,
    *,
    default_window_scope: Optional[str] = None,
    default_context_source: Optional[str] = None,
) -> tuple[str, str]:
    """Classify why *protein_fragment* has its amino-acid context window (#1193)."""
    seq_source = str(getattr(protein_fragment, "sequence_source", "") or "")
    if seq_source == "isovar_assembly_with_reference_flank":
        return "vaccine_design_extended", "reference_flank_extension"
    if seq_source in ("varcode_translation", "predicted_effect_rna_alt_confirmed"):
        return "dna_fallback_window", "dna_fallback"
    return (
        default_window_scope or "isovar_default",
        default_context_source or "isovar_default",
    )


def run_vaxrank(
    isovar_results: list[IsovarResult],
    mhc_predictor: Union[BasePredictor, TopiaryPredictor],
    vaccine_peptide_length: int = 25,
    max_vaccine_peptides_per_variant: int = 1,
    num_target_epitopes_to_keep: int = 1000,
    epitope_config: Optional[EpitopeConfig] = None,
    vaccine_config: Optional[VaccineConfig] = None,
    manufacturability_config: Optional[ManufacturabilityConfig] = None,
    allow_dna_only_fallback: Optional[bool] = None,
    reference_fallback: Optional[str] = None,
    min_rna_alt_reads: int = DEFAULT_MIN_RNA_ALT_READS,
    min_flank_aa: Optional[int] = None,
    proxy_expression_lookup=None,
    epitope_dataset=None,
    policy_evaluations=None,
    defer_window_selection=True,
    patient_background=None,
    annotate=None,
    germline_variants=None,
    phase_resolver=None,
    *,
    sample_name: Optional[str] = None,
    window_scope: Optional[str] = None,
    context_source: Optional[str] = None,
    raw_predictions_out=None,
):
    """
    Parameters
    ----------
    isovar_results
        Each IsovarResult corresponds to one somatic variant and its collection
         of protein sequences determined from RNA.

    mhc_predictor
        Object with predict_peptides method, used for making pMHC binding
        predictions

    vaccine_peptide_length
        Length of vaccine SLP to construct

    max_vaccine_peptides_per_variant
        Number of vaccine peptides to generate for each variant.

    num_target_epitopes_to_keep
        Number of top-ranking epitopes for each vaccine peptide to include in
        computation.

    epitope_config
        Configuration options for epitope scoring, using defaults if not provided

    vaccine_config
        Configuration options for vaccine peptide selection, using defaults if not provided

    epitope_dataset
        Optional shared evidence collector. Captures predicted occurrences and
        mutation fragments. Selection is deferred unless defer_window_selection
        is False, which captures evidence while retaining ordinary selection.

    patient_background : PatientBackgroundPairs or mapping or path, optional
        Exact Isovar comparison export for the selected RNA hypotheses. Requires
        ``epitope_config.comparison_reference='patient_background'`` and the same
        baseline policy. No source is inferred by sequence similarity. Missing
        contexts remain unavailable, including for DNA-only fallback fragments.

    annotate
        Optional callback enriching each prediction frame before epitope
        filtering and scoring. The caller owns persistence of captured evidence.

    defer_window_selection
        When False, collect evidence and also return selected vaccine peptides.

    allow_dna_only_fallback
        When True, variants without RNA support will attempt to construct
        vaccine peptides from DNA annotation using varcode's MutantTranscript.

    The returned results retain every constructed fragment before peptide
    selection, including DNA fallback windows that produce no MHC binder.
    """
    retained_protein_fragments = []
    comparison_contexts = None
    if patient_background is not None:
        from .patient_background import PatientBackgroundPairs
        resolved_epitope_config = epitope_config or EpitopeConfig()
        if resolved_epitope_config.comparison_reference != 'patient_background':
            raise ValueError('Patient-background evidence requires comparison_reference=patient_background')
        if not isinstance(patient_background, PatientBackgroundPairs):
            patient_background = PatientBackgroundPairs(patient_background)
        if patient_background.export['baseline_policy'] != resolved_epitope_config.patient_background_baseline:
            raise ValueError('Patient-background evidence and configured baseline disagree')
        isovar_results = list(isovar_results)
        warn_if_focal_patient_background_with_cis_somatic(isovar_results, epitope_config)
        comparison_contexts = patient_background.contexts_for_results(isovar_results)
        if epitope_dataset is not None:
            epitope_dataset.selection.setdefault('source_evidence', {}).update(patient_background.source_evidence)
    effective_fallback = resolve_reference_fallback(
        reference_fallback, allow_dna_only_fallback
    )
    variant_to_vaccine_peptides_dict = create_vaccine_peptides_dict(
        isovar_results=isovar_results,
        mhc_predictor=mhc_predictor,
        vaccine_peptide_length=vaccine_peptide_length,
        max_vaccine_peptides_per_variant=max_vaccine_peptides_per_variant,
        num_target_epitopes_to_keep=num_target_epitopes_to_keep,
        epitope_config=epitope_config,
        vaccine_config=vaccine_config,
        manufacturability_config=manufacturability_config,
        reference_fallback=effective_fallback,
        min_rna_alt_reads=min_rna_alt_reads,
        min_flank_aa=min_flank_aa,
        proxy_expression_lookup=proxy_expression_lookup,
        epitope_dataset=epitope_dataset,
        policy_evaluations=policy_evaluations,
        defer_window_selection=defer_window_selection,
        retained_protein_fragments=retained_protein_fragments,
        patient_background_contexts=comparison_contexts,
        annotate=annotate,
        germline_variants=germline_variants,
        **({"phase_resolver": phase_resolver} if phase_resolver is not None else {}),
        **({"sample_name": sample_name} if sample_name is not None else {}),
        **({"window_scope": window_scope} if window_scope is not None else {}),
        **({"context_source": context_source} if context_source is not None else {}),
        **({"raw_predictions_out": raw_predictions_out} if raw_predictions_out is not None else {}),
    )
    ranked_list = ranked_vaccine_peptides(variant_to_vaccine_peptides_dict)

    return VaxrankResults(
        isovar_results=isovar_results,
        variant_to_vaccine_peptides_dict=variant_to_vaccine_peptides_dict,
        ranked_vaccine_peptides=ranked_list,
        retained_protein_fragments=retained_protein_fragments,
        patient_background_pairs=patient_background.export if patient_background is not None else None,
    )


def create_vaccine_peptides_dict(
    isovar_results: list[IsovarResult],
    mhc_predictor: Union[BasePredictor, TopiaryPredictor],
    vaccine_peptide_length: int = 25,
    max_vaccine_peptides_per_variant: int = 1,
    num_target_epitopes_to_keep: int = 1000,
    epitope_config: Optional[EpitopeConfig] = None,
    vaccine_config: Optional[VaccineConfig] = None,
    manufacturability_config: Optional[ManufacturabilityConfig] = None,
    allow_dna_only_fallback: Optional[bool] = None,
    reference_fallback: Optional[str] = None,
    min_rna_alt_reads: int = DEFAULT_MIN_RNA_ALT_READS,
    min_flank_aa: Optional[int] = None,
    proxy_expression_lookup=None,
    epitope_dataset=None,
    policy_evaluations=None,
    defer_window_selection=True,
    retained_protein_fragments=None,
    patient_background_contexts=None,
    annotate=None,
    germline_variants=None,
    phase_resolver=None,
    *,
    sample_name: Optional[str] = None,
    window_scope: Optional[str] = None,
    context_source: Optional[str] = None,
    raw_predictions_out=None,
):
    """
    Parameters
    ----------
    isovar_results
        List with one object per variant optionally containing protein sequences

    mhc_predictor
        Object with predict_peptides method, used for making pMHC binding
        predictions

    vaccine_peptide_length
        Length of vaccine SLP to construct

    max_vaccine_peptides_per_variant
        Number of vaccine peptides to generate for each variant.

    num_target_epitopes_to_keep
        Number of top-ranking epitopes for each vaccine peptide to include in
        computation.

    epitope_config
        Configuration options for epitope scoring, using defaults if not provided

    vaccine_config
        Configuration options for vaccine peptide selection, using defaults if not provided

    Returns
    -------
    Returns a dictionary of varcode.Variant objects to a list of
    VaccinePeptides.

    ``retained_protein_fragments`` may collect the exact candidate windows
    before MHC or vaccine selection, independently of this dictionary.
    """
    effective_fallback = resolve_reference_fallback(
        reference_fallback, allow_dna_only_fallback
    )
    germline_context = resolve_germline_context(germline_variants)
    germline_overlay = GermlineProteomeOverlay.from_variants(germline_context)
    reconciled = reconcile_cis_somatic_isovar_results(
        isovar_results,
        allow_dna_only_fallback=(effective_fallback != "never"),
        germline_context=germline_context,
        phase_resolver=phase_resolver,
    )
    require_target_epitopes = (
        vaccine_config.require_target_epitopes_in_variant
        if vaccine_config is not None else True
    )
    vaccine_peptides_dict = {}
    use_batched_prediction = (
        len(reconciled.results) > 1
        and vaccine_peptides_for_variant is _DEFAULT_VACCINE_PEPTIDES_FOR_VARIANT
        and predict_epitopes is _DEFAULT_PREDICT_EPITOPES
    )
    dataset_batch_ctx = (
        epitope_dataset.batch_mutations()
        if epitope_dataset is not None and hasattr(epitope_dataset, "batch_mutations")
        else nullcontext()
    )
    with redirect_logging_for_progress(), dataset_batch_ctx:
        if not use_batched_prediction:
            for isovar_result in progress(reconciled.results, "Selecting vaccine peptides", "variant"):
                variant = isovar_result.variant
                effect_override = reconciled.effect_overrides.get(id(isovar_result))
                co_somatic = reconciled.co_somatic_by_id.get(id(isovar_result), ())
                vaccine_peptides = vaccine_peptides_for_variant(
                    isovar_result=isovar_result,
                    mhc_predictor=mhc_predictor,
                    vaccine_peptide_length=vaccine_peptide_length,
                    max_vaccine_peptides_per_variant=max_vaccine_peptides_per_variant,
                    num_target_epitopes_to_keep=num_target_epitopes_to_keep,
                    epitope_config=epitope_config,
                    vaccine_config=vaccine_config,
                    manufacturability_config=manufacturability_config,
                    reference_fallback=effective_fallback,
                    min_rna_alt_reads=min_rna_alt_reads,
                    min_flank_aa=min_flank_aa,
                    proxy_expression_lookup=proxy_expression_lookup,
                    epitope_dataset=epitope_dataset,
                    policy_evaluations=policy_evaluations,
                    defer_window_selection=defer_window_selection,
                    retained_protein_fragments=retained_protein_fragments,
                    **({"annotate": annotate} if annotate is not None else {}),
                    **({'patient_background': patient_background_contexts.get(id(isovar_result))}
                       if patient_background_contexts is not None else {}),
                    **({'germline_variants': germline_context}
                       if germline_context is not None else {}),
                    **({'germline_proteome_overlay': germline_overlay}
                       if germline_overlay is not None else {}),
                    **({'predicted_effect_override': effect_override}
                       if effect_override is not None else {}),
                    **({'co_somatic_variants': co_somatic}
                       if co_somatic else {}),
                    **({'sample_name': sample_name} if sample_name is not None else {}),
                    **({'window_scope': window_scope} if window_scope is not None else {}),
                    **({'context_source': context_source} if context_source is not None else {}),
                    **({'raw_predictions_out': raw_predictions_out}
                       if raw_predictions_out is not None else {}),
                )

                if not vaccine_peptides:
                    continue
                if require_target_epitopes and not any(
                        x.contains_target_epitopes() for x in vaccine_peptides):
                    continue
                vaccine_peptides_dict[variant] = vaccine_peptides
        else:
            prepared: list[tuple[IsovarResult, MutantProteinFragment]] = []
            requests: list[EpitopePredictionRequest] = []
            for isovar_result in reconciled.results:
                effect_override = reconciled.effect_overrides.get(id(isovar_result))
                co_somatic = reconciled.co_somatic_by_id.get(id(isovar_result), ())
                fragments = build_protein_fragments_for_variant(
                    isovar_result=isovar_result,
                    vaccine_peptide_length=vaccine_peptide_length,
                    vaccine_config=vaccine_config,
                    reference_fallback=effective_fallback,
                    min_rna_alt_reads=min_rna_alt_reads,
                    min_flank_aa=min_flank_aa,
                    proxy_expression_lookup=proxy_expression_lookup,
                    germline_variants=germline_context,
                    predicted_effect_override=effect_override,
                    co_somatic_variants=co_somatic,
                )
                for long_protein_fragment in fragments:
                    if retained_protein_fragments is not None:
                        retained_protein_fragments.append(long_protein_fragment)
                    frag_scope, frag_context = resolve_fragment_window_scope(
                        long_protein_fragment,
                        default_window_scope=window_scope,
                        default_context_source=context_source,
                    )
                    prepared.append((isovar_result, long_protein_fragment))
                    requests.append(
                        EpitopePredictionRequest(
                            protein_fragment=long_protein_fragment,
                            genome=isovar_result.variant.genome,
                            patient_background=(
                                patient_background_contexts.get(id(isovar_result))
                                if patient_background_contexts is not None
                                else None
                            ),
                            germline_variants=germline_overlay,
                            sample_name=sample_name,
                            window_scope=frag_scope,
                            context_source=frag_context,
                        )
                    )

            with timed_step(
                logger,
                "Running batched MHC prediction across %d protein fragment(s)",
                "Completed batched MHC prediction across %d protein fragment(s) in %.0fs",
                len(requests),
            ):
                epitopes_per_fragment = predict_epitopes_batch(
                    mhc_predictor=mhc_predictor,
                    requests=requests,
                    epitope_config=epitope_config,
                    policy_evaluations=policy_evaluations,
                    annotate=annotate,
                    raw_predictions_out=raw_predictions_out,
                )
            per_variant_peptides: dict = {}
            selection_step = (
                timed_step(
                    logger,
                    "Selecting vaccine peptide windows across %d protein fragment(s)",
                    "Selected vaccine peptide windows across %d protein fragment(s) in %.0fs",
                    len(prepared),
                )
                if not (epitope_dataset is not None and defer_window_selection)
                else nullcontext()
            )
            with selection_step:
                for (isovar_result, long_protein_fragment), epitopes in progress(
                    list(zip(prepared, epitopes_per_fragment)),
                    "Selecting vaccine peptides",
                    "variant",
                ):
                    variant = isovar_result.variant
                    if epitope_dataset is not None:
                        epitopes = epitope_dataset.add_mutation(long_protein_fragment, epitopes)
                        if defer_window_selection:
                            continue
                    vaccine_peptides = vaccine_peptides_from_epitopes(
                        variant=variant,
                        long_protein_fragment=long_protein_fragment,
                        epitopes=epitopes,
                        vaccine_peptide_length=vaccine_peptide_length,
                        max_vaccine_peptides_per_variant=max_vaccine_peptides_per_variant,
                        num_target_epitopes_to_keep=num_target_epitopes_to_keep,
                        epitope_config=epitope_config,
                        vaccine_config=vaccine_config,
                        manufacturability_config=manufacturability_config,
                    )
                    per_variant_peptides.setdefault(variant, []).append(vaccine_peptides)

            for variant, fragment_peptide_lists in per_variant_peptides.items():
                vaccine_peptides = select_vaccine_peptides_across_fragments(
                    fragment_peptide_lists,
                    vaccine_config=vaccine_config,
                    max_vaccine_peptides_per_variant=max_vaccine_peptides_per_variant,
                    require_target_epitopes=require_target_epitopes,
                )
                if not vaccine_peptides:
                    continue
                if require_target_epitopes and not any(
                        x.contains_target_epitopes() for x in vaccine_peptides):
                    continue
                vaccine_peptides_dict[variant] = vaccine_peptides

    return vaccine_peptides_dict


def _select_within_single_frame(
    eligible_lists,
    *,
    score_fraction: float,
    limit: int,
):
    if len(eligible_lists) == 1:
        return list(eligible_lists[0])

    has_source_windows = any(
        "source_window" in vp.window_selection_audit
        for vps in eligible_lists
        for vp in vps
    )

    if has_source_windows or limit <= 1:
        near_best = select_near_best(
            eligible_lists,
            lambda vps: vps[0].combined_score,
            score_fraction,
        )
        near_best.sort(key=lambda vps: VaccinePeptide.lexicographic_sort_key(vps[0]))
        return list(near_best[0])

    pooled = [vp for vps in eligible_lists for vp in vps]
    filtered = select_near_best(
        pooled,
        lambda vp: vp.combined_score,
        score_fraction,
    )
    filtered.sort(key=VaccinePeptide.lexicographic_sort_key)
    deduped = []
    seen_seqs: set[str] = set()
    for vp in filtered:
        if vp.amino_acids in seen_seqs:
            continue
        seen_seqs.add(vp.amino_acids)
        deduped.append(vp)
        if len(deduped) >= limit:
            break
    return deduped


def disambiguate_multi_frame_peptides(frame_peptide_lists):
    """Stamp distinct frame-suffixed ``source_identifier``s when >1 reading frame survives."""
    if len(frame_peptide_lists) <= 1:
        return frame_peptide_lists

    raw_labels = [
        reading_frame_label(vps[0].mutant_protein_fragment) for vps in frame_peptide_lists
    ]
    used: set[str] = set()
    tagged_lists = []
    for idx, (vps, label) in enumerate(zip(frame_peptide_lists, raw_labels, strict=True)):
        chosen = label
        if chosen in used:
            frag = vps[0].mutant_protein_fragment
            tx = getattr(getattr(frag, "annotated_effect", None), "transcript", None)
            tid = getattr(tx, "id", None) or getattr(tx, "transcript_id", None)
            if isinstance(tid, str) and tid.strip() and tid.strip() not in used:
                chosen = tid.strip()
            else:
                chosen = f"{label}_frame{idx + 1}"
        used.add(chosen)
        updated = []
        for vp in vps:
            frag = vp.mutant_protein_fragment
            variant = getattr(frag, "variant", None)
            base_id = (
                getattr(variant, "short_description", "")
                or vp.antigen.source_identifier
                or str(variant or "")
            )
            prefix = f"{base_id}:"
            new_id = (
                vp.antigen.source_identifier
                if vp.antigen.source_identifier.startswith(prefix)
                else f"{base_id}:{chosen}"
            )
            if vp.antigen.source_identifier != new_id:
                vp.antigen = replace(vp.antigen, source_identifier=new_id)
                audit = getattr(vp, "window_selection_audit", None)
                if isinstance(audit, dict) and isinstance(audit.get("source"), dict):
                    vp.window_selection_audit = {
                        **audit,
                        "source": {**audit["source"], "source_identifier": new_id},
                    }
            updated.append(vp)
        tagged_lists.append(updated)
    return tagged_lists


def select_vaccine_peptides_by_reading_frame(
    vaccine_peptides_per_fragment,
    *,
    vaccine_config=None,
    max_vaccine_peptides_per_variant=1,
    require_target_epitopes=True,
):
    """Select winning ``VaccinePeptide`` lists per distinct reading frame for one variant.

    Same-frame splice isoforms (for example canonical vs alternate DNA-only
    isoforms of ``ADAR``) compete within their shared reading frame so minor
    isoforms do not flood the vaccine. Distinct overlapping reading frames (for
    example ``CDKN2A`` ``p14ARF`` vs ``p16INK4a``) are selected independently
    and disambiguated by Ensembl transcript name so one reading frame never
    eliminates another under ``max_vaccine_peptides_per_variant=1`` (#1377).

    Returns
    -------
    list[list[VaccinePeptide]]
        Selected peptide list per surviving reading frame, ordered by best
        frame score descending.
    """
    non_empty = [list(vps) for vps in vaccine_peptides_per_fragment if vps]
    if not non_empty:
        return []
    if require_target_epitopes:
        eligible_lists = [
            [vp for vp in vps if vp.contains_target_epitopes()]
            for vps in non_empty
        ]
        eligible_lists = [vps for vps in eligible_lists if vps]
        if not eligible_lists:
            return [non_empty[0]]
    else:
        eligible_lists = non_empty

    score_fraction = (
        vaccine_config.score_fraction_of_best
        if vaccine_config is not None
        else 0.99
    )
    limit = (
        vaccine_config.max_vaccine_peptides_per_variant
        if vaccine_config is not None
        else max_vaccine_peptides_per_variant
    )

    frame_buckets: dict[tuple[str, str, int] | None, list[list[VaccinePeptide]]] = {}
    for vps in eligible_lists:
        fkey = reading_frame_key(vps[0].mutant_protein_fragment)
        frame_buckets.setdefault(fkey, []).append(vps)

    # Only treat fragments as distinct reading frames when at least two concrete
    # genomic CDS reading frames are resolved (unknown/None frames stay pooled).
    concrete_frames = [k for k in frame_buckets if k is not None]
    if len(concrete_frames) <= 1:
        selected = _select_within_single_frame(
            eligible_lists,
            score_fraction=score_fraction,
            limit=limit,
        )
        return [selected] if selected else []

    per_frame_selected = []
    for bucket_lists in frame_buckets.values():
        chosen = _select_within_single_frame(
            bucket_lists,
            score_fraction=score_fraction,
            limit=limit,
        )
        if chosen:
            per_frame_selected.append(chosen)

    per_frame_selected.sort(
        key=lambda vps: (
            0 if not math.isnan(vps[0].combined_score) else 1,
            -vps[0].combined_score if not math.isnan(vps[0].combined_score) else 0.0,
            VaccinePeptide.lexicographic_sort_key(vps[0]),
        )
    )
    return disambiguate_multi_frame_peptides(per_frame_selected)


def select_vaccine_peptides_across_fragments(
    vaccine_peptides_per_fragment,
    *,
    vaccine_config=None,
    max_vaccine_peptides_per_variant=1,
    require_target_epitopes=True,
):
    """Select ``VaccinePeptide`` candidates across reading frames / isoforms for one variant.

    Delegates per-frame selection to :func:`select_vaccine_peptides_by_reading_frame`
    and returns the flattened peptide list ordered by reading frame score.
    """
    frame_lists = select_vaccine_peptides_by_reading_frame(
        vaccine_peptides_per_fragment,
        vaccine_config=vaccine_config,
        max_vaccine_peptides_per_variant=max_vaccine_peptides_per_variant,
        require_target_epitopes=require_target_epitopes,
    )
    return [vp for frame_vps in frame_lists for vp in frame_vps]


def _log_protein_fragment(variant, long_protein_fragment):
    amino_acids = getattr(long_protein_fragment, "amino_acids", None)
    if (
        isinstance(amino_acids, str)
        and hasattr(long_protein_fragment, "gene_name")
        and isinstance(getattr(long_protein_fragment, "n_alt_reads", None), int)
        and isinstance(getattr(long_protein_fragment, "n_ref_reads", None), int)
    ):
        logger.info(
            "Mutant protein fragment for %s: gene=%s len=%d alt_reads=%d ref_reads=%d source=%s",
            getattr(variant, "short_description", variant),
            long_protein_fragment.gene_name,
            len(amino_acids),
            long_protein_fragment.n_alt_reads,
            long_protein_fragment.n_ref_reads,
            getattr(long_protein_fragment, "sequence_source", ""),
        )
    else:
        logger.info("Mutant protein fragment for %s: %s", variant, long_protein_fragment)
    logger.debug("Mutant protein fragment details for %s: %r", variant, long_protein_fragment)


def build_protein_fragments_for_variant(
    isovar_result: IsovarResult,
    vaccine_peptide_length: int = 25,
    vaccine_config: Optional[VaccineConfig] = None,
    allow_dna_only_fallback: Optional[bool] = None,
    reference_fallback: Optional[str] = None,
    min_rna_alt_reads: int = DEFAULT_MIN_RNA_ALT_READS,
    min_flank_aa: Optional[int] = None,
    proxy_expression_lookup=None,
    germline_variants=None,
    predicted_effect_override=None,
    co_somatic_variants=(),
) -> list[MutantProteinFragment]:
    """Construct and log all distinct ``MutantProteinFragment`` objects for one variant.

    - When tumor RNA passes filters, emits one fragment per distinct expressed
      coding reading frame in
      ``isovar_result.distinct_reading_frame_protein_sequences`` (single-frame
      loci produce 1 fragment; dual-frame loci such as ``CDKN2A`` p16INK4a /
      p14ARF emit both reading frames with frame-matched Varcode effects,
      #1107).
    - When DNA fallback runs (``rna_alt`` / ``always``), emits all distinct
      coding isoform windows via :meth:`MutantProteinFragment.from_variant_dna_all`
      so canonical coding isoforms (e.g. HCC1395 ``ADAR`` p.E806V /
      ``AERMGFTVVT``) are scored alongside alternate isoforms (#1112).
    """
    from topiary import FRAGMENTS

    variant = isovar_result.variant
    effective_fallback = resolve_reference_fallback(
        reference_fallback, allow_dna_only_fallback
    )
    if min_flank_aa is not None and (isinstance(min_flank_aa, bool) or int(min_flank_aa) < 1):
        raise ValueError(f"min_flank_aa must be a positive integer; got {min_flank_aa!r}.")
    if isinstance(min_rna_alt_reads, bool) or int(min_rna_alt_reads) < 1:
        raise ValueError(
            f"min_rna_alt_reads must be a positive integer; got {min_rna_alt_reads!r}."
        )

    fragments: list[MutantProteinFragment] = []
    if isovar_result.passes_all_filters:
        germline_context = resolve_germline_context(germline_variants)
        top_protein = getattr(isovar_result, "top_protein_sequence", None)
        distinct_proteins = list(
            getattr(isovar_result, "distinct_reading_frame_protein_sequences", None) or ()
        )
        if not distinct_proteins:
            distinct_proteins = [top_protein]
        override_tx_id = getattr(
            getattr(predicted_effect_override, "transcript", None), "id", None
        )
        override_matches_any_frame = override_tx_id is not None and any(
            override_tx_id
            in {
                getattr(tx, "id", None)
                for tx in (getattr(ps, "transcripts", None) or ())
            }
            for ps in distinct_proteins
            if ps is not None
        )
        seen_windows: set[tuple[str, int, int]] = set()
        for protein_sequence in distinct_proteins:
            from_isovar_kwargs: dict = {}
            is_top = protein_sequence is top_protein
            prot_tx_ids = {
                getattr(tx, "id", None)
                for tx in (getattr(protein_sequence, "transcripts", None) or ())
            } - {None}
            override_matches = predicted_effect_override is not None and (
                (override_tx_id in prot_tx_ids)
                if override_matches_any_frame
                else is_top
            )
            if override_matches:
                from_isovar_kwargs["annotated_effect"] = predicted_effect_override
            if co_somatic_variants and (override_matches or (is_top and not override_matches_any_frame)):
                from_isovar_kwargs["co_somatic_variants"] = co_somatic_variants
            if not is_top:
                from_isovar_kwargs["protein_sequence"] = protein_sequence
            if germline_context is not None and not override_matches and (not is_top or override_matches_any_frame):
                from_isovar_kwargs["germline"] = germline_context
            long_protein_fragment = MutantProteinFragment.from_isovar_result(
                isovar_result, **from_isovar_kwargs
            )
            if long_protein_fragment is None:
                continue
            if (
                min_flank_aa is not None
                and getattr(isovar_result, "sv_rna_result", None) is None
            ):
                from topiary.io_isovar import _extend_rna_sequence_from_predicted_effect

                extended = _extend_rna_sequence_from_predicted_effect(
                    isovar_result,
                    long_protein_fragment.amino_acids,
                    long_protein_fragment.mutant_amino_acid_start_offset,
                    long_protein_fragment.mutant_amino_acid_end_offset,
                    int(min_flank_aa),
                    predicted_effect=long_protein_fragment.annotated_effect,
                )
                if extended is not None:
                    extended_seq, new_start, new_end, _ = extended
                    left_shift = new_start - long_protein_fragment.mutant_amino_acid_start_offset
                    new_protein_start = (
                        max(0, long_protein_fragment.protein_start_offset - left_shift)
                        if long_protein_fragment.protein_start_offset is not None
                        else None
                    )
                    long_protein_fragment = replace(
                        long_protein_fragment,
                        amino_acids=extended_seq,
                        mutant_amino_acid_start_offset=new_start,
                        mutant_amino_acid_end_offset=new_end,
                        protein_start_offset=new_protein_start,
                        sequence_source="isovar_assembly_with_reference_flank",
                    )
                    logger.info(
                        "Extended truncated RNA flanks for %s from predicted_effect (min_flank_aa=%d, len=%d)",
                        variant.short_description,
                        int(min_flank_aa),
                        len(extended_seq),
                    )
            amino_acids = getattr(long_protein_fragment, "amino_acids", None)
            if isinstance(amino_acids, str):
                window_key = (
                    amino_acids,
                    long_protein_fragment.mutant_amino_acid_start_offset,
                    long_protein_fragment.mutant_amino_acid_end_offset,
                )
                if window_key in seen_windows:
                    continue
                seen_windows.add(window_key)
            fragments.append(long_protein_fragment)
        if not fragments:
            logger.info(
                "RNA assembly produced no protein fragment for %s",
                variant.short_description,
            )
            return []
    elif effective_fallback in ("rna_alt", "always"):
        has_alignment_reads = getattr(isovar_result, "read_evidence", None) is not None
        alt_frags = getattr(isovar_result, "num_alt_fragments", None)
        alt_reads = getattr(isovar_result, "num_alt_reads", None)
        observed_alt = alt_frags if alt_frags is not None else alt_reads
        if effective_fallback == "rna_alt" and (
            not has_alignment_reads
            or observed_alt is None
            or observed_alt < int(min_rna_alt_reads)
        ):
            return []
        has_measured_alt = (
            has_alignment_reads
            and isinstance(observed_alt, int)
            and observed_alt > 0
        )
        filter_unexpressed, min_proxy_tpm, strict_proxy_gt = (
            resolve_proxy_expression_filter(proxy_expression_lookup, vaccine_config)
        )
        if (
            filter_unexpressed
            and proxy_expression_lookup is not None
            and not has_measured_alt
            and predicted_effect_override is None
            and not co_somatic_variants
            and variant_is_unexpressed_in_bulk_rna(
                variant,
                proxy_expression_lookup,
                min_tpm=min_proxy_tpm,
                strict_gt=strict_proxy_gt,
            )
        ):
            logger.debug(
                "Skipping unexpressed DNA-only fallback variant %s (0 RNA alt reads; "
                "all overlapping genes <= %.4g TPM in %s)",
                variant.short_description,
                min_proxy_tpm,
                proxy_expression_lookup.source_label,
            )
            return []
        vc = vaccine_config or VaccineConfig(
            preferred_peptide_length=vaccine_peptide_length
        )
        protein_sequence_length = max(
            vc.preferred_peptide_length + 2 * vc.padding_around_mutation,
            2 * int(min_flank_aa or 0) + 1,
        )
        germline_context = resolve_germline_context(germline_variants)
        if predicted_effect_override is not None:
            dna_effects = [predicted_effect_override]
        else:
            supplied_effect = isovar_result.predicted_effect
            if effect_needs_germline_reannotation(variant, supplied_effect, germline_context):
                dna_effects = None
            elif supplied_effect is None:
                dna_effects = None
            else:
                from varcode import iter_candidate_paths
                from varcode.effects import Unresolved

                candidate_paths = list(iter_candidate_paths(supplied_effect))
                has_multi_variant = (
                    bool(co_somatic_variants)
                    or len(getattr(supplied_effect, "variants", None) or ()) > 1
                    or any(
                        len(getattr(eff, "variants", None) or ()) > 1
                        for eff, _ in candidate_paths
                    )
                )
                has_supplied_phase = germline_context is None and any(
                    getattr(c, "phase", None)
                    for _, path in candidate_paths
                    for c in path
                )
                has_custom_baseline = False
                if germline_context is None:
                    for eff, _ in candidate_paths:
                        orig_seq = getattr(eff, "original_protein_sequence", None)
                        tx_seq = getattr(
                            getattr(eff, "transcript", None), "protein_sequence", None
                        )
                        if (
                            isinstance(orig_seq, str)
                            and isinstance(tx_seq, str)
                            and orig_seq != tx_seq
                        ):
                            has_custom_baseline = True
                            break
                if (
                    isinstance(supplied_effect, Unresolved)
                    or has_multi_variant
                    or has_supplied_phase
                    or has_custom_baseline
                ):
                    dna_effects = [supplied_effect]
                else:
                    supplied_tx_id = getattr(
                        getattr(supplied_effect, "transcript", None), "id", None
                    )
                    all_effects = []
                    if callable(getattr(variant, "effects", None)):
                        try:
                            raw_effects = (
                                variant.effects(germline=germline_context)
                                if germline_context is not None
                                else variant.effects()
                            )
                            all_effects = list(raw_effects or ())
                        except Exception:
                            all_effects = []
                    if all_effects:
                        dna_effects = [supplied_effect] + [
                            eff
                            for eff in all_effects
                            if getattr(getattr(eff, "transcript", None), "id", None)
                            != supplied_tx_id
                        ]
                    else:
                        dna_effects = [supplied_effect]
        raw_dna_fragments = MutantProteinFragment.from_variant_dna_all(
            variant,
            protein_sequence_length,
            effects=dna_effects,
            germline=germline_context,
            **({"co_somatic_variants": co_somatic_variants} if co_somatic_variants else {}),
        )
        if not raw_dna_fragments:
            logger.info(
                "DNA-only fallback produced no protein fragment for %s",
                variant.short_description,
            )
            return []
        total_reads = getattr(isovar_result, "num_total_reads", None)
        for long_protein_fragment in raw_dna_fragments:
            if has_alignment_reads and isinstance(total_reads, int) and total_reads > 0:
                alt_r = getattr(isovar_result, "num_alt_reads", 0)
                ref_r = getattr(isovar_result, "num_ref_reads", 0)
                total_f = getattr(isovar_result, "num_total_fragments", None)
                alt_f = getattr(isovar_result, "num_alt_fragments", None)
                ref_f = getattr(isovar_result, "num_ref_fragments", None)
                long_protein_fragment = replace(
                    long_protein_fragment,
                    n_overlapping_reads=int(total_reads),
                    n_alt_reads=int(alt_r) if isinstance(alt_r, int) else 0,
                    n_ref_reads=int(ref_r) if isinstance(ref_r, int) else 0,
                    n_alt_reads_supporting_protein_sequence=0,
                    n_overlapping_fragments=total_f if isinstance(total_f, int) else None,
                    n_alt_fragments=alt_f if isinstance(alt_f, int) else None,
                    n_ref_fragments=ref_f if isinstance(ref_f, int) else None,
                    n_alt_fragments_supporting_protein_sequence=0,
                    rna_evidence_method=RNA_EVIDENCE_METHOD_ALIGNMENT,
                    rna_evidence_subject=FRAGMENTS,
                )
            if proxy_expression_lookup is not None and long_protein_fragment.n_alt_reads == 0:
                from .proxy_expression import resolve_proxy_expression_gene

                gene_id, proxy_gene_name, is_upstream_complex = resolve_proxy_expression_gene(
                    long_protein_fragment
                )
                proxy_gene_name = proxy_gene_name or long_protein_fragment.gene_name
                proxy = proxy_expression_lookup.lookup(
                    gene_id=gene_id,
                    gene_name=proxy_gene_name,
                )
                proxy_tpm = float(proxy.tpm) if proxy is not None else 0.0
                if filter_unexpressed and not _proxy_tpm_passes(
                    proxy_tpm, min_tpm=min_proxy_tpm, strict_gt=strict_proxy_gt
                ):
                    logger.debug(
                        "Skipping unexpressed DNA-only fallback fragment for %s "
                        "(gene=%s, 0 RNA alt reads, %.4g TPM in %s)",
                        variant.short_description,
                        proxy_gene_name or gene_id or "",
                        proxy_tpm,
                        proxy_expression_lookup.source_label,
                    )
                    continue
                role_note = (
                    f" (5' upstream gene {proxy_gene_name})"
                    if is_upstream_complex and proxy_gene_name
                    else ""
                )
                if proxy is not None:
                    long_protein_fragment = replace(
                        long_protein_fragment,
                        proxy_expression_tpm=proxy.tpm,
                        proxy_expression_q1_tpm=proxy.q1_tpm,
                        proxy_expression_q3_tpm=proxy.q3_tpm,
                        proxy_expression_cancer_code=proxy.cancer_code,
                        proxy_expression_source=proxy_expression_lookup.source_label + role_note,
                        proxy_expression_gene_name=proxy_gene_name or "",
                    )
                    logger.info(
                        "Using DNA-only fallback for %s (no variant-covering RNA reads; %s %.2f TPM%s)",
                        variant.short_description,
                        proxy_expression_lookup.source_label,
                        proxy.tpm,
                        role_note,
                    )
                else:
                    long_protein_fragment = replace(
                        long_protein_fragment,
                        proxy_expression_tpm=0.0,
                        proxy_expression_cancer_code=proxy_expression_lookup.cancer_code,
                        proxy_expression_source=(
                            proxy_expression_lookup.source_label
                            + role_note
                            + " (gene absent from expression table)"
                        ),
                        proxy_expression_gene_name=proxy_gene_name or "",
                    )
                    logger.info(
                        "Using DNA-only fallback for %s (no variant-covering RNA reads; gene %s absent from %s, proxy=0.0 TPM)",
                        variant.short_description,
                        proxy_gene_name,
                        proxy_expression_lookup.source_label,
                    )
            else:
                logger.info(
                    "Using DNA-only fallback for %s (no RNA support)",
                    variant.short_description,
                )
            fragments.append(long_protein_fragment)
    else:
        return []

    for long_protein_fragment in fragments:
        _log_protein_fragment(variant, long_protein_fragment)
    return fragments


def build_protein_fragment_for_variant(
    isovar_result: IsovarResult,
    vaccine_peptide_length: int = 25,
    vaccine_config: Optional[VaccineConfig] = None,
    allow_dna_only_fallback: Optional[bool] = None,
    reference_fallback: Optional[str] = None,
    min_rna_alt_reads: int = DEFAULT_MIN_RNA_ALT_READS,
    min_flank_aa: Optional[int] = None,
    proxy_expression_lookup=None,
    germline_variants=None,
    predicted_effect_override=None,
    co_somatic_variants=(),
) -> Optional[MutantProteinFragment]:
    """Construct and log the primary ``MutantProteinFragment`` for one variant, or return ``None``."""
    fragments = build_protein_fragments_for_variant(
        isovar_result=isovar_result,
        vaccine_peptide_length=vaccine_peptide_length,
        vaccine_config=vaccine_config,
        allow_dna_only_fallback=allow_dna_only_fallback,
        reference_fallback=reference_fallback,
        min_rna_alt_reads=min_rna_alt_reads,
        min_flank_aa=min_flank_aa,
        proxy_expression_lookup=proxy_expression_lookup,
        germline_variants=germline_variants,
        predicted_effect_override=predicted_effect_override,
        co_somatic_variants=co_somatic_variants,
    )
    return fragments[0] if fragments else None


def vaccine_peptides_for_variant(
    isovar_result: IsovarResult,
    mhc_predictor: Union[BasePredictor, TopiaryPredictor],
    vaccine_peptide_length: int = 25,
    max_vaccine_peptides_per_variant: int = 1,
    num_target_epitopes_to_keep: int = 1000,
    epitope_config: Optional[EpitopeConfig] = None,
    vaccine_config: Optional[VaccineConfig] = None,
    manufacturability_config: Optional[ManufacturabilityConfig] = None,
    allow_dna_only_fallback: Optional[bool] = None,
    reference_fallback: Optional[str] = None,
    min_rna_alt_reads: int = DEFAULT_MIN_RNA_ALT_READS,
    min_flank_aa: Optional[int] = None,
    proxy_expression_lookup=None,
    epitope_dataset=None,
    policy_evaluations=None,
    defer_window_selection=True,
    retained_protein_fragments=None,
    patient_background=None,
    annotate=None,
    germline_variants=None,
    germline_proteome_overlay=None,
    predicted_effect_override=None,
    co_somatic_variants=(),
    *,
    sample_name: Optional[str] = None,
    window_scope: Optional[str] = None,
    context_source: Optional[str] = None,
    raw_predictions_out=None,
):
    """
    Parameters
    ----------
    isovar_result

    mhc_predictor
        Object with predict_peptides method, used for making pMHC binding
        predictions

    vaccine_peptide_length
        Length of vaccine SLP to construct

    max_vaccine_peptides_per_variant
        Number of vaccine peptides to generate for each variant.

    num_target_epitopes_to_keep
        Number of top-ranking epitopes for each vaccine peptide to include in
        computation.

    epitope_config
        Configuration options for epitope scoring, using defaults if not provided

    vaccine_config
        Configuration options for vaccine peptide selection, using defaults if not provided

    Returns
    -------
    Sorted list of VaccinePeptide objects. If there are no suitable vaccine
    peptides (no strong MHC binder subsequences), returns an empty list.
    """
    variant = isovar_result.variant
    fragments = build_protein_fragments_for_variant(
        isovar_result=isovar_result,
        vaccine_peptide_length=vaccine_peptide_length,
        vaccine_config=vaccine_config,
        allow_dna_only_fallback=allow_dna_only_fallback,
        reference_fallback=reference_fallback,
        min_rna_alt_reads=min_rna_alt_reads,
        min_flank_aa=min_flank_aa,
        proxy_expression_lookup=proxy_expression_lookup,
        germline_variants=germline_variants,
        predicted_effect_override=predicted_effect_override,
        co_somatic_variants=co_somatic_variants,
    )
    if not fragments:
        return []
    if retained_protein_fragments is not None:
        retained_protein_fragments.extend(fragments)

    self_germline = (
        germline_proteome_overlay
        if germline_proteome_overlay is not None
        else GermlineProteomeOverlay.from_variants(germline_variants)
    )
    require_target_epitopes = (
        vaccine_config.require_target_epitopes_in_variant
        if vaccine_config is not None
        else True
    )
    per_fragment_peptides = []
    for long_protein_fragment in fragments:
        frag_scope, frag_context = resolve_fragment_window_scope(
            long_protein_fragment,
            default_window_scope=window_scope,
            default_context_source=context_source,
        )
        extra_predict_kwargs = {}
        if predict_epitopes is _DEFAULT_PREDICT_EPITOPES:
            extra_predict_kwargs = {
                "sample_name": sample_name,
                "window_scope": frag_scope,
                "context_source": frag_context,
                "raw_predictions_out": raw_predictions_out,
            }
        epitopes = predict_epitopes(
            mhc_predictor=mhc_predictor,
            protein_fragment=long_protein_fragment,
            epitope_config=epitope_config,
            genome=variant.genome,
            **({"annotate": annotate} if annotate is not None else {}),
            **({"policy_evaluations": policy_evaluations} if policy_evaluations is not None else {}),
            **({'patient_background': patient_background} if patient_background is not None else {}),
            **({'germline_variants': self_germline} if self_germline is not None else {}),
            **extra_predict_kwargs,
        )
        if epitope_dataset is not None:
            epitopes = epitope_dataset.add_mutation(long_protein_fragment, epitopes)
            if defer_window_selection:
                continue
        per_fragment_peptides.append(
            vaccine_peptides_from_epitopes(
                variant=variant,
                long_protein_fragment=long_protein_fragment,
                epitopes=epitopes,
                vaccine_peptide_length=vaccine_peptide_length,
                max_vaccine_peptides_per_variant=max_vaccine_peptides_per_variant,
                num_target_epitopes_to_keep=num_target_epitopes_to_keep,
                epitope_config=epitope_config,
                vaccine_config=vaccine_config,
                manufacturability_config=manufacturability_config,
            )
        )
    if epitope_dataset is not None and defer_window_selection:
        return []  # The common workflow selects windows after scoring all inputs.
    return select_vaccine_peptides_across_fragments(
        per_fragment_peptides,
        vaccine_config=vaccine_config,
        max_vaccine_peptides_per_variant=max_vaccine_peptides_per_variant,
        require_target_epitopes=require_target_epitopes,
    )


def vaccine_peptides_for_antigen(
    antigen: VaccineAntigen,
    mhc_predictor: Union[BasePredictor, TopiaryPredictor],
    genome=None,
    vaccine_peptide_length: int = 25,
    max_vaccine_peptides: int = 1,
    num_target_epitopes_to_keep: int = 1000,
    epitope_config: Optional[EpitopeConfig] = None,
    manufacturability_config: Optional[ManufacturabilityConfig] = None,
    require_target_epitopes: bool = True,
    max_windows_per_antigen_source: Optional[int] = 3,
):
    """Predict and rank windows from an explicit assembled antigen.

    This path is intended for compound/phased mutation products and other
    antigens whose translated sequence and targetable intervals are known but
    which do not have one position-aligned ``MutantProteinFragment``. Its score
    and ranking rules are consequently source-agnostic; RNA support remains
    attached to ``antigen.source_metadata`` rather than being fabricated as a
    single-variant read count.

    Pass a full reference ``genome`` to evaluate exact-self peptide matches.
    With ``genome=None``, reference provenance is explicitly incomplete and
    the output should be treated as an exploratory binding rank.
    """
    if not antigen.tumor_specificity.admits_construct:
        return []
    if vaccine_peptide_length <= 0:
        raise ValueError("Vaccine peptide length must be positive")
    if max_vaccine_peptides <= 0:
        raise ValueError("Maximum vaccine peptide count must be positive")
    epitopes = predict_epitopes(
        mhc_predictor=mhc_predictor,
        epitope_config=epitope_config,
        genome=genome,
        antigen=antigen,
    )
    if not epitopes:
        return []
    sequence_length = len(antigen.amino_acids)
    window_length = min(vaccine_peptide_length, sequence_length)
    indexed_epitopes = index_epitopes_by_offset(epitopes)
    candidates = []
    mfg = manufacturability_config or ManufacturabilityConfig()
    for start in range(sequence_length - window_length + 1):
        end = start + window_length
        if not antigen.interval_is_targetable(start, end):
            continue
        candidate_antigen = antigen.sliced(start, end)
        candidate_epitopes = slice_indexed_epitopes(indexed_epitopes, start, end)
        if not candidate_epitopes:
            continue
        candidate = VaccinePeptide(
            antigen=candidate_antigen,
            epitopes=candidate_epitopes,
            num_target_epitopes_to_keep=num_target_epitopes_to_keep,
            manufacturability_thresholds=mfg.thresholds_dict(),
            manufacturability_rules=mfg.rules,
            manufacturability_process_profile=mfg.process_profile,
            window_selection_audit={'parent_window': dict(sequence=antigen.amino_acids, start=start, end=end)},
        )
        if require_target_epitopes and not candidate.contains_target_epitopes():
            continue
        candidates.append(candidate)
    if not candidates:
        return []
    if max_windows_per_antigen_source is not None:
        from .window_selection import select_source_windows
        return select_source_windows(candidates, limit=max_windows_per_antigen_source,
                                     preferred_length=vaccine_peptide_length)
    all_candidates = list(candidates)
    finite_scores = [c.combined_score for c in candidates if not math.isnan(c.combined_score)]
    max_score = max(finite_scores) if finite_scores else 0.0
    candidates = select_near_best(candidates, lambda c: c.combined_score, 0.99)
    candidates.sort(key=VaccinePeptide.lexicographic_sort_key)
    selected = candidates[:max_vaccine_peptides]
    from .window_selection import record_ranked_window_decisions
    record_ranked_window_decisions(all_candidates, candidates, selected,
                                  score_fraction=.99, fraction_applied=not isclose(max_score, 0.0),
                                  limit=max_vaccine_peptides)
    return selected


def vaccine_peptides_from_epitopes(
    variant,
    long_protein_fragment: MutantProteinFragment,
    epitopes: list,
    vaccine_peptide_length: int = 25,
    max_vaccine_peptides_per_variant: int = 1,
    num_target_epitopes_to_keep: int = 1000,
    epitope_config: Optional[EpitopeConfig] = None,
    vaccine_config: Optional[VaccineConfig] = None,
    manufacturability_config: Optional[ManufacturabilityConfig] = None,
    antigen: Optional[VaccineAntigen] = None,
):
    """
    Generate vaccine peptide candidates from epitopes.

    Parameters
    ----------
    variant
        The variant being processed

    long_protein_fragment
        The protein fragment containing the mutation

    epitopes
        List of CandidateEpitope objects

    vaccine_peptide_length
        Length of vaccine SLP to construct

    max_vaccine_peptides_per_variant
        Number of vaccine peptides to generate for each variant

    num_target_epitopes_to_keep
        Number of top-ranking epitopes for each vaccine peptide to include

    epitope_config
        Configuration options for epitope scoring, using defaults if not provided

    antigen
        Retained source annotation when replaying or ranking an imported
        fragment. Preserve its annotation while the retained mutation fragment
        supplies the window coordinates.

    Returns
    -------
    Sorted list of VaccinePeptide objects
    """
    if epitope_config is None:
        epitope_config = EpitopeConfig()

    if vaccine_config is None:
        from .config.defaults import DEFAULT_MIN_PEPTIDE_LENGTH
        vaccine_config = VaccineConfig(
            preferred_peptide_length=vaccine_peptide_length,
            min_peptide_length=min(DEFAULT_MIN_PEPTIDE_LENGTH, vaccine_peptide_length),
            max_peptide_length=vaccine_peptide_length,
            max_vaccine_peptides_per_variant=max_vaccine_peptides_per_variant,
            num_target_epitopes_to_keep=num_target_epitopes_to_keep,
        )
    else:
        _defaults = VaccineConfig()
        for param_name, explicit_val, config_val, default_val in [
            ("preferred_peptide_length", vaccine_peptide_length,
             vaccine_config.preferred_peptide_length, _defaults.preferred_peptide_length),
            ("max_vaccine_peptides_per_variant", max_vaccine_peptides_per_variant,
             vaccine_config.max_vaccine_peptides_per_variant, _defaults.max_vaccine_peptides_per_variant),
            ("num_target_epitopes_to_keep", num_target_epitopes_to_keep,
             vaccine_config.num_target_epitopes_to_keep, _defaults.num_target_epitopes_to_keep),
        ]:
            if explicit_val != default_val and explicit_val != config_val:
                logger.warning(
                    "vaccine_config.%s=%s overrides explicit %s=%s",
                    param_name, config_val, param_name, explicit_val,
                )
    if antigen is not None:
        if antigen.amino_acids != long_protein_fragment.amino_acids:
            raise ValueError('Retained antigen and mutation fragment sequences disagree')
        if antigen.targetable_mask != VaccineAntigen.from_mutant_protein_fragment(long_protein_fragment).targetable_mask:
            raise ValueError('Retained antigen and mutation fragment target intervals disagree')
    candidate_vaccine_peptides = []
    n_fragments_without_epitopes = 0

    lengths = [vaccine_config.preferred_peptide_length]
    if vaccine_config.window_selection is not None:
        from .window_selection import WindowSelection
        if WindowSelection.resolve(vaccine_config.window_selection).enumerate_lengths:
            max_len = min(vaccine_config.max_peptide_length, len(long_protein_fragment))
            if max_len >= vaccine_config.min_peptide_length:
                lengths = range(vaccine_config.min_peptide_length, max_len + 1)
            else:
                lengths = [len(long_protein_fragment)]
    base_antigen = None
    if vaccine_config.window_selection is not None:
        base_antigen = antigen or VaccineAntigen.from_mutant_protein_fragment(long_protein_fragment)
    require_target_windows = bool(
        vaccine_config.require_target_epitopes_in_variant
        and vaccine_config.max_windows_per_antigen_source is not None
    )
    target_spans = sorted(
        (e.offset, e.offset + len(e.sequence))
        for e in epitopes
        if e.is_targetable and not e.occurs_in_self_reference
    )
    if epitopes and vaccine_config.require_target_epitopes_in_variant and not target_spans:
        logger.info("No targetable non-self epitopes for variant %s", variant.short_description)
        return []

    mfg = manufacturability_config or ManufacturabilityConfig()
    debug_enabled = logger.isEnabledFor(logging.DEBUG)
    if type(long_protein_fragment) is MutantProteinFragment:
        from .window_selection import (
            IndexedParentEpitopes,
            WindowRankingContext,
            WindowSelection,
            candidate_window_coordinates,
            select_policy_window_intervals,
            select_score_fraction_window_intervals,
            select_source_window_intervals,
        )

        spans = target_spans if require_target_windows else [
            (e.offset, e.offset + len(e.sequence)) for e in epitopes
        ]
        coordinates = candidate_window_coordinates(
            long_protein_fragment,
            lengths=lengths,
            required_spans=spans,
            targetable_mask=base_antigen.targetable_mask if base_antigen is not None else None,
        )
        parent_seq = long_protein_fragment.amino_acids
        resolved_ws_policy = (
            WindowSelection.resolve(vaccine_config.window_selection)
            if vaccine_config.window_selection is not None
            else None
        )
        interval_antigen = base_antigen or (
            antigen or VaccineAntigen.from_mutant_protein_fragment(long_protein_fragment)
        )
        can_use_intervals = (
            not debug_enabled
            and (resolved_ws_policy is None or not resolved_ws_policy.serum_weight)
            and interval_antigen.tumor_specificity.admits_construct
            and all(
                ep.source_sequence == parent_seq
                and (
                    ep.self_reference_match is None
                    or ep.self_reference_match.antigen_kind == interval_antigen.kind
                )
                for ep in epitopes
            )
        )
        ranking_context = (
            WindowRankingContext.build(
                parent_sequence=parent_seq,
                fragment=long_protein_fragment,
                base_antigen=interval_antigen,
                combined_score_expr=vaccine_config.combined_score_expr,
                ranking_rules=vaccine_config.ranking_rules,
                manufacturability_thresholds=mfg.thresholds_dict(),
                manufacturability_rules=mfg.rules,
                manufacturability_process_profile=mfg.process_profile,
            )
            if can_use_intervals
            else None
        )
        if ranking_context is not None:
            eligible_coords: list[tuple[int, int]] = []
            for start, end in coordinates:
                win_len = end - start
                if win_len < vaccine_config.min_peptide_length:
                    logger.warning(
                        "Skipping %d-aa RNA/antigen fragment below minimum peptide length %d for %s",
                        win_len,
                        vaccine_config.min_peptide_length,
                        variant.short_description,
                    )
                    continue
                eligible_coords.append((start, end))

            indexed = IndexedParentEpitopes.from_epitopes(
                parent_seq,
                epitopes,
                num_target_epitopes_to_keep=vaccine_config.num_target_epitopes_to_keep,
            )
            offset_index_box: list = []
            mfg_thresholds = mfg.thresholds_dict()

            def _materialize(start: int, end: int):
                if not offset_index_box:
                    offset_index_box.append(index_epitopes_by_offset(epitopes))
                candidate_fragment = long_protein_fragment.sliced(start, end)
                subsequence_epitopes = slice_indexed_epitopes(
                    offset_index_box[0],
                    start_offset=start,
                    end_offset=end,
                    isolate_mutable=True,
                )
                candidate_antigen = None
                if antigen is not None:
                    window = VaccineAntigen.from_mutant_protein_fragment(candidate_fragment)
                    candidate_antigen = replace(
                        antigen,
                        amino_acids=window.amino_acids,
                        targetable_mask=window.targetable_mask,
                        rna_support=slice_rna_support(antigen.rna_support, start, end) or window.rna_support,
                        source_protein_offset=antigen.source_protein_offset + start,
                    )
                return VaccinePeptide(
                    mutant_protein_fragment=candidate_fragment,
                    antigen=candidate_antigen,
                    epitopes=subsequence_epitopes,
                    num_target_epitopes_to_keep=vaccine_config.num_target_epitopes_to_keep,
                    manufacturability_thresholds=mfg_thresholds,
                    manufacturability_rules=mfg.rules,
                    manufacturability_process_profile=mfg.process_profile,
                    combined_score_expr=vaccine_config.combined_score_expr,
                    ranking_rules=vaccine_config.ranking_rules,
                    window_selection_audit={'parent_window': dict(
                        sequence=parent_seq, start=start, end=end)},
                )

            if vaccine_config.max_windows_per_antigen_source is not None:
                return select_source_window_intervals(
                    eligible_coords,
                    indexed,
                    ranking_context,
                    materialize_window=_materialize,
                    limit=vaccine_config.max_windows_per_antigen_source,
                    score_fraction=vaccine_config.score_fraction_of_best,
                    preferred_length=vaccine_config.preferred_peptide_length,
                    policy=vaccine_config.window_selection,
                    require_any_epitope=True,
                    require_target_epitopes=bool(vaccine_config.require_target_epitopes_in_variant),
                )
            if vaccine_config.window_selection is not None:
                return select_policy_window_intervals(
                    eligible_coords,
                    indexed,
                    ranking_context,
                    policy=vaccine_config.window_selection,
                    preferred_length=vaccine_config.preferred_peptide_length,
                    limit=vaccine_config.max_vaccine_peptides_per_variant,
                    materialize_window=_materialize,
                    require_any_epitope=True,
                )
            selected_sf, n_filtered, n_total, n_without = select_score_fraction_window_intervals(
                eligible_coords,
                indexed,
                ranking_context,
                score_fraction=vaccine_config.score_fraction_of_best,
                limit=vaccine_config.max_vaccine_peptides_per_variant,
                materialize_window=_materialize,
                require_any_epitope=True,
            )
            if n_total == 0:
                logger.info("No candidate peptides for variant %s", variant.short_description)
                return []
            logger.info(
                "Keeping %d/%d vaccine peptides for %s%s", n_filtered, n_total, variant,
                " (%d candidate fragment(s) had no epitopes; --verbose lists them)"
                % n_without if n_without else "",
            )
            return selected_sf

        windows = ((start, long_protein_fragment.sliced(start, end)) for start, end in coordinates)
    else:
        # Custom fragment implementations own their subsequence order.
        windows = (
            (start, part)
            for length in lengths
            for start, part in long_protein_fragment.sorted_subsequences(subsequence_length=length)
            if (base_antigen is None or base_antigen.interval_is_targetable(start, start + len(part)))
            and (not require_target_windows or any(
                start <= left and right <= start + len(part) for left, right in target_spans
            ))
        )
    indexed_epitopes = index_epitopes_by_offset(epitopes)

    for offset, candidate_fragment in windows:
        win_end = offset + len(candidate_fragment)
        win_len = win_end - offset
        # Isovar can legitimately return a shorter protein when no full
        # context meets its support/coverage requirements. Window generation
        # retains such fragments, but they are not eligible vaccine peptides
        # unless the caller explicitly permits that length.
        if win_len < vaccine_config.min_peptide_length:
            logger.warning(
                "Skipping %d-aa RNA/antigen fragment below minimum peptide length %d for %s",
                win_len, vaccine_config.min_peptide_length,
                variant.short_description)
            continue
        subsequence_epitopes = slice_indexed_epitopes(
            indexed_epitopes,
            start_offset=offset,
            end_offset=win_end,
            isolate_mutable=False,
        )
        # filter out peptides that have no epitopes
        if not subsequence_epitopes:
            n_fragments_without_epitopes += 1
            if debug_enabled:
                logger.debug(
                    "No epitopes for mutant protein fragment [%d:%d]",
                    offset, win_end,
                )
            continue

        if any(e.source_sequence != candidate_fragment.amino_acids for e in subsequence_epitopes):
            raise ValueError("Epitope source sequence differs from its candidate window")

        candidate_antigen = None
        if antigen is not None:
            window = VaccineAntigen.from_mutant_protein_fragment(candidate_fragment)
            candidate_antigen = replace(
                antigen,
                amino_acids=window.amino_acids,
                targetable_mask=window.targetable_mask,
                rna_support=slice_rna_support(antigen.rna_support, offset, win_end) or window.rna_support,
                source_protein_offset=antigen.source_protein_offset + offset,
            )
        candidate_vaccine_peptide = VaccinePeptide(
            mutant_protein_fragment=candidate_fragment,
            antigen=candidate_antigen,
            epitopes=subsequence_epitopes,
            num_target_epitopes_to_keep=vaccine_config.num_target_epitopes_to_keep,
            manufacturability_thresholds=mfg.thresholds_dict(),
            manufacturability_rules=mfg.rules,
            manufacturability_process_profile=mfg.process_profile,
            combined_score_expr=vaccine_config.combined_score_expr,
            ranking_rules=vaccine_config.ranking_rules,
            window_selection_audit={'parent_window': dict(
                sequence=long_protein_fragment.amino_acids, start=offset, end=win_end)},
        )

        if debug_enabled:
            logger.debug(
                "%s, combined score: %0.4f",
                candidate_vaccine_peptide,
                candidate_vaccine_peptide.combined_score,
            )
        candidate_vaccine_peptides.append(candidate_vaccine_peptide)

    n_total_candidates = len(candidate_vaccine_peptides)
    if vaccine_config.max_windows_per_antigen_source is not None:
        from .window_selection import select_source_windows
        selected_source = select_source_windows([p for p in candidate_vaccine_peptides
            if not vaccine_config.require_target_epitopes_in_variant or p.contains_target_epitopes()],
            limit=vaccine_config.max_windows_per_antigen_source,
            score_fraction=vaccine_config.score_fraction_of_best,
            preferred_length=vaccine_config.preferred_peptide_length,
            policy=vaccine_config.window_selection)
        return [vp.with_isolated_epitopes() for vp in selected_source]
    if vaccine_config.window_selection is not None:
        from .window_selection import select_windows
        selected_win = select_windows(candidate_vaccine_peptides, vaccine_config.window_selection,
                              preferred_length=vaccine_config.preferred_peptide_length,
                              limit=vaccine_config.max_vaccine_peptides_per_variant)
        return [vp.with_isolated_epitopes() for vp in selected_win]
    if n_total_candidates == 0:
        logger.info("No candidate peptides for variant %s", variant.short_description)
        return []

    scores = {id(vp): vp.combined_score for vp in candidate_vaccine_peptides}
    max_score = max((score for score in scores.values() if not math.isnan(score)), default=0.0)
    filtered_candidate_vaccine_peptides = select_near_best(
        candidate_vaccine_peptides,
        lambda vp: scores[id(vp)],
        vaccine_config.score_fraction_of_best,
    )
    n_filtered = len(filtered_candidate_vaccine_peptides)
    logger.info(
        "Keeping %d/%d vaccine peptides for %s%s", n_filtered, n_total_candidates, variant,
        " (%d candidate fragment(s) had no epitopes; --verbose lists them)"
        % n_fragments_without_epitopes if n_fragments_without_epitopes else "",
    )

    if n_filtered == 0:
        return []

    filtered_candidate_vaccine_peptides.sort(key=VaccinePeptide.lexicographic_sort_key)

    if debug_enabled:
        logger.debug("Top vaccine peptides for %s:", variant)
        for i, vaccine_peptide in enumerate(filtered_candidate_vaccine_peptides):
            logger.debug(
                "%d) %s (combined score = %0.4f)",
                i + 1,
                vaccine_peptide,
                vaccine_peptide.combined_score,
            )

    selected = filtered_candidate_vaccine_peptides[:vaccine_config.max_vaccine_peptides_per_variant]
    from .window_selection import record_ranked_window_decisions
    record_ranked_window_decisions(candidate_vaccine_peptides, filtered_candidate_vaccine_peptides, selected,
                                  score_fraction=vaccine_config.score_fraction_of_best,
                                  fraction_applied=not isclose(max_score, 0.0),
                                  limit=vaccine_config.max_vaccine_peptides_per_variant)
    return [vp.with_isolated_epitopes() for vp in selected]


def ranked_vaccine_peptides(variant_to_vaccine_peptides_dict):
    """
    This function returns a sorted list whose first element is a Variant and whose second
    element is a list of VaccinePeptide objects.

    Delegate final ordering to the same policy as external inputs:
    combined score, comparable RNA support, then target-epitope score.
    See :func:`vaxrank.ranking.rank_constructs` for tie and missing-evidence
    semantics. Window selection within each reading frame remains separate,
    while distinct reading frames of a single variant (e.g. ``CDKN2A``
    ``p14ARF`` / ``p16INK4a``) compete as independent ranked entries (#1377).

    Parameters
    ----------
    variant_to_vaccine_peptides_dict : dict
        Dictionary from varcode.Variant to list of VaccinePeptide

    Returns list of (varcode.Variant, VaccinePeptide list) tuples
    """
    entries = []
    for variant, peptides in variant_to_vaccine_peptides_dict.items():
        if not peptides:
            entries.append((variant, peptides))
            continue
        by_source_id: dict[str, list] = {}
        for vp in peptides:
            sid = getattr(getattr(vp, "antigen", None), "source_identifier", "") or ""
            by_source_id.setdefault(sid, []).append(vp)
        if len(by_source_id) <= 1:
            entries.append((variant, peptides))
        else:
            for frame_vps in by_source_id.values():
                entries.append((variant, frame_vps))
    return rank_constructs(entries)


_DEFAULT_VACCINE_PEPTIDES_FOR_VARIANT = vaccine_peptides_for_variant
_DEFAULT_PREDICT_EPITOPES = predict_epitopes
