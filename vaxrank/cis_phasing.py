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

"""Cis-somatic MNV / haplotype reconciliation and unphased same-codon guards (#1010)."""

from __future__ import annotations

from dataclasses import dataclass
import logging
from typing import Any

from .mutant_protein_fragment import effect_needs_germline_reannotation

logger = logging.getLogger(__name__)


@dataclass(frozen=True)
class ReconciledIsovarResults:
    """Reconciled IsovarResult sequence plus non-mutating per-result annotations."""

    results: list
    effect_overrides: dict[int, Any]
    co_somatic_by_id: dict[int, tuple]
    skipped_unphased_same_codon: tuple = ()


def _variant_sort_key(variant):
    return (
        str(getattr(variant, "contig", "")),
        int(getattr(variant, "start", -1) or -1),
        str(getattr(variant, "ref", "")),
        str(getattr(variant, "alt", "")),
    )


def _effect_variants(effect) -> tuple:
    variants = getattr(effect, "variants", None)
    if variants is None:
        return ()
    return tuple(variants)


def _has_joint_somatic_effect(effect) -> bool:
    return len(_effect_variants(effect)) > 1


def _co_somatic_variants(isovar_result) -> tuple:
    raw = getattr(isovar_result, "co_somatic_variants_in_top_protein_sequence", None)
    if not raw:
        return ()
    return tuple(raw)


def _germline_variants_in_rna(isovar_result) -> tuple:
    raw = getattr(isovar_result, "germline_variants_in_top_protein_sequence", None)
    if not raw:
        return ()
    return tuple(raw)


def _rna_support_rank(isovar_result):
    top = getattr(isovar_result, "top_protein_sequence", None)
    supp_frags = getattr(top, "num_supporting_fragments", None)
    if supp_frags is None:
        supp_frags = getattr(top, "num_supporting_reads", 0) or 0
    alt_reads = getattr(isovar_result, "num_alt_reads", 0) or 0
    return (
        -int(supp_frags),
        -int(alt_reads),
        _variant_sort_key(isovar_result.variant),
    )


def _is_snv(variant) -> bool:
    ref = getattr(variant, "ref", None)
    alt = getattr(variant, "alt", None)
    return isinstance(ref, str) and isinstance(alt, str) and len(ref) == 1 and len(alt) == 1


class _ClusterCisSource:
    """Minimal ReadPhasingSource declaring all variants in a cluster as cis."""

    source = "rna_read_phasing"

    def __init__(self, cis_variants):
        self._variants = tuple(cis_variants)
        self._variant_set = set(self._variants)

    def has_evidence(self, variant):
        return variant in self._variant_set

    def partners_in_cis(self, variant):
        if variant not in self._variant_set:
            return ()
        return tuple(v for v in self._variants if v != variant)


def _effect_covers_variant(effect, variant) -> bool:
    members = getattr(effect, "variants", None)
    if members:
        return variant in members
    return getattr(effect, "variant", None) == variant


def top_collapsed_effect_for_variant(variant, effects, transcript_whitelist=None):
    """Select the top effect for ``variant`` after collapsing cis haplotypes.

    Uses Varcode's ``EffectCollection.collapse_cis_haplotypes()`` (idempotent,
    keyed per ``(transcript_id, orf_id)``, and fail-closed on ``Failure`` /
    ``Unresolved`` joint haplotypes rather than falling back to ghost single-SNV
    effects).
    """
    collapsed = effects.collapse_cis_haplotypes()
    selected = [e for e in collapsed if _effect_covers_variant(e, variant)]
    if not selected:
        return None
    if transcript_whitelist:
        wl = set(transcript_whitelist)
        filtered = [
            e
            for e in selected
            if getattr(getattr(e, "transcript", None), "id", None) in wl
        ]
        if filtered:
            selected = filtered
    return collapsed.clone_with_new_elements(selected).top_priority_effect()


def _refine_cluster_effects(variants, *, germline_context=None, phase_resolver=None, transcript_whitelist=None):
    """Compute joint cis-phased Varcode effects for a somatic cluster."""
    from varcode import MolecularPhaseResolver, VariantCollection

    resolver = phase_resolver or MolecularPhaseResolver(_ClusterCisSource(variants))
    transcript_filter = None
    if transcript_whitelist:
        wl = set(transcript_whitelist)

        def transcript_filter(t, allowed=wl):
            return t.id in allowed
    try:
        effects = VariantCollection(list(variants)).effects(
            raise_on_error=False,
            phase_resolver=resolver,
            germline=germline_context,
            transcript_filter=transcript_filter,
            collapse_cis=True,
        )
    except Exception as exc:
        logger.debug("Failed to refine phased haplotype effects for %s: %s", variants, exc)
        return {}
    refined = {}
    for variant in variants:
        top = top_collapsed_effect_for_variant(
            variant,
            effects,
            transcript_whitelist=transcript_whitelist,
        )
        if top is not None:
            refined[variant] = top
    return refined


def _refine_germline_effect_for_rna_result(isovar_result, germline_context):
    """Refine a single RNA-backed result's predicted_effect with GermlineContext."""
    from varcode import MolecularPhaseResolver, VariantCollection

    variant = isovar_result.variant
    top = getattr(isovar_result, "top_protein_sequence", None)
    transcripts = getattr(top, "transcripts", None) or ()
    transcript_ids = {t.id for t in transcripts if getattr(t, "id", None)}
    cis_germline = _germline_variants_in_rna(isovar_result)
    resolver = (
        MolecularPhaseResolver(_ClusterCisSource((variant, *cis_germline)))
        if cis_germline
        else None
    )
    predicted_effect = getattr(isovar_result, "predicted_effect", None)
    predicted_tx = getattr(predicted_effect, "reference_transcript", None)
    predicted_tx_id = getattr(predicted_tx, "id", None)
    if predicted_effect is not None and predicted_tx is not None and (
        not transcript_ids or predicted_tx_id in transcript_ids
    ):
        try:
            return predicted_effect.refine(
                phase_resolver=resolver,
                germline=germline_context,
            )
        except Exception as exc:
            logger.debug("Germline effect.refine() failed for %s: %s", variant, exc)
            return None

    transcript_filter = (
        (lambda t, allowed=transcript_ids: t.id in allowed)
        if transcript_ids
        else None
    )
    try:
        effects = VariantCollection([variant]).effects(
            raise_on_error=False,
            germline=germline_context,
            phase_resolver=resolver,
            transcript_filter=transcript_filter,
            collapse_cis=True,
        )
    except Exception as exc:
        logger.debug("Germline re-annotation failed for %s: %s", variant, exc)
        return None
    if not effects:
        return None
    return effects.top_priority_effect()


def _affected_codons_for_effect(variant, tx, eff) -> set[int]:
    """Return 0-based coding codon indices touched by ``variant`` on ``tx``."""
    if getattr(tx, "is_protein_coding", True) is False:
        return set()
    codons: set[int] = set()
    cds_start = None
    cds_end = None
    spliced_offset_fn = getattr(tx, "spliced_offset", None)
    if getattr(tx, "complete", True) and callable(spliced_offset_fn):
        try:
            cds_start = getattr(tx, "first_start_codon_spliced_offset", None)
            cds_end = getattr(tx, "last_stop_codon_spliced_offset", None)
        except (AttributeError, ValueError):
            cds_start = cds_end = None
    if cds_start is not None and cds_end is not None and callable(spliced_offset_fn):
        start = getattr(variant, "trimmed_base1_start", None)
        end = getattr(variant, "trimmed_base1_end", None)
        if start is None:
            start = getattr(variant, "start", None)
        if end is None:
            end = getattr(variant, "end", None)
        if start is not None and end is not None:
            start_i, end_i = int(start), int(end)
            ref = getattr(variant, "trimmed_ref", getattr(variant, "ref", None))
            if ref == "":
                # Pure insertion sits between start_i and start_i + 1 in 1-based
                # genomic coordinates; map both flanking CDS bases to codons.
                flank_codons: list[int] = []
                for pos in (start_i, start_i + 1):
                    try:
                        off = spliced_offset_fn(pos)
                    except (KeyError, ValueError):
                        continue
                    if cds_start <= off < cds_end:
                        flank_codons.append((off - cds_start) // 3)
                if len(flank_codons) == 2:
                    # Inside a single codon both match; at a codon boundary
                    # max(flank_codons) is the 3'-downstream codon in transcript order.
                    codons.add(max(flank_codons))
                elif flank_codons:
                    codons.add(flank_codons[0])
            elif 0 <= end_i - start_i <= 10_000:
                for pos in range(start_i, end_i + 1):
                    try:
                        off = spliced_offset_fn(pos)
                    except (KeyError, ValueError):
                        continue
                    if cds_start <= off < cds_end:
                        codons.add((off - cds_start) // 3)
    if not codons:
        aa_start = getattr(eff, "aa_mutation_start_offset", None)
        if aa_start is not None:
            codons.add(int(aa_start))
    return codons


def _find_unphased_same_codon_dna_variants(dna_results, effect_overrides):
    """Identify unphased DNA-fallback variants landing in the same coding codon.

    When two or more unphased somatic variants (SNVs, MNVs, or indels) without
    RNA support touch the same coding codon of a shared transcript (e.g. UV
    CC>TT / GG>AA dinucleotide MNVs like COLO829 PTBP3 or KATNA1 emitted as
    split VCF records, or an unphased SNV + indel / indel + indel in the same
    codon), emitting single-variant translations produces nonexistent ghost
    peptides.
    """
    # Map (transcript_id, aa_offset) -> list of result indices
    codon_buckets: dict[tuple[str, int], list[int]] = {}
    for idx, result in enumerate(dna_results):
        variant = result.variant
        if getattr(variant, "is_structural", False):
            continue
        effect = effect_overrides.get(id(result), getattr(result, "predicted_effect", None))
        if _has_joint_somatic_effect(effect):
            continue
        # Inspect all protein-coding transcript effects for this variant so we
        # catch same-codon collisions even if two variants picked different top
        # isoforms.
        try:
            effects = variant.effects()
        except Exception:
            effects = [effect] if effect is not None else []
        seen_keys = set()
        for eff in effects:
            if eff is None:
                continue
            tx = getattr(eff, "transcript", None)
            if tx is None:
                continue
            for aa_offset in _affected_codons_for_effect(variant, tx, eff):
                key = (tx.id, aa_offset)
                if key not in seen_keys:
                    seen_keys.add(key)
                    codon_buckets.setdefault(key, []).append(idx)

    ambiguous_indices: set[int] = set()
    reported_clusters: set[tuple] = set()
    for (transcript_id, aa_offset), indices in sorted(codon_buckets.items()):
        if len(indices) < 2:
            continue
        variants_in_codon = sorted(
            {dna_results[i].variant for i in indices},
            key=_variant_sort_key,
        )
        if len(variants_in_codon) < 2:
            continue
        ambiguous_indices.update(indices)
        cluster_key = tuple(_variant_sort_key(v) for v in variants_in_codon)
        if cluster_key not in reported_clusters:
            reported_clusters.add(cluster_key)
            sample_effect = effect_overrides.get(
                id(dna_results[indices[0]]),
                getattr(dna_results[indices[0]], "predicted_effect", None),
            )
            gene_name = (
                getattr(sample_effect, "gene_name", None)
                or getattr(getattr(sample_effect, "transcript", None), "gene_name", None)
                or transcript_id
            )
            all_snvs = all(_is_snv(v) for v in variants_in_codon)
            noun = "SNVs" if all_snvs else "variants"
            single_noun = "single-SNV" if all_snvs else "single-variant"
            logger.warning(
                "Skipping %d unphased same-codon somatic %s in %s (%s codon %d) on "
                "DNA-only/fallback path to avoid emitting nonexistent %s ghost "
                "peptides: %s. Supply RNA BAM phasing, phased VCF genotypes with "
                "--combine-cis-snvs, or pre-merged MNV/indel records.",
                len(variants_in_codon),
                noun,
                gene_name,
                transcript_id,
                aa_offset + 1,
                single_noun,
                ", ".join(getattr(v, "short_description", str(v)) for v in variants_in_codon),
            )
    return ambiguous_indices


def reconcile_cis_somatic_isovar_results(
    isovar_results,
    *,
    allow_dna_only_fallback: bool = False,
    germline_context=None,
    phase_resolver=None,
) -> ReconciledIsovarResults:
    """Reconcile split cis-somatic MNVs/haplotypes across RNA and DNA-fallback results.

    1. On RNA-backed results:
       - Clusters variants proven cis in RNA (via ``co_somatic_variants_in_top_protein_sequence``
         or shared multi-variant ``predicted_effect.variants``).
       - Refines any unphased single-SNV ``predicted_effect`` in a cis cluster to the
         true joint Varcode haplotype effect (e.g. ``PTBP3 p.P43F``, ``KATNA1 p.P241L``).
       - Deduplicates split variants that yield the exact same assembled protein
         sequence ``(gene_name, amino_acids)`` so MHC prediction and vaccine ranking
         run once while preserving all constituent somatic variants in provenance.
       - Applies ``germline_context`` re-annotation when an RNA result lacks germline
         context despite nearby germline variants (e.g. COLO829 ``PRC1``).
    2. On DNA-only / DNA-fallback results (when ``allow_dna_only_fallback=True``):
       - When phase is established (via ``phase_resolver`` or a pre-supplied joint
         ``HaplotypeEffect``), resolves and deduplicates split variants sharing that
         haplotype into one entry carrying all constituent variants.
       - When phase is NOT established for >=2 somatic SNVs landing in the same
         coding codon, fails closed (skips emitting ghost single-SNV peptides) with
         an explicit warning.
    """
    results = list(isovar_results)
    if not results:
        return ReconciledIsovarResults(results=[], effect_overrides={}, co_somatic_by_id={})

    effect_overrides: dict[int, Any] = {}
    co_somatic_by_id: dict[int, tuple] = {}
    dropped_ids: set[int] = set()
    skipped_unphased: list = []

    # ------------------------------------------------------------------
    # 1. RNA-backed passing results: cis-somatic clustering & dedup
    # ------------------------------------------------------------------
    rna_results = [
        r for r in results
        if getattr(r, "passes_all_filters", False)
        and getattr(r, "top_protein_sequence", None) is not None
    ]
    if rna_results:
        variant_to_indices: dict[Any, list[int]] = {}
        for idx, res in enumerate(rna_results):
            variant_to_indices.setdefault(res.variant, []).append(idx)

        parent = list(range(len(rna_results)))

        def _find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        def _union(a, b):
            ra, rb = _find(a), _find(b)
            if ra != rb:
                parent[rb] = ra

        for idx, res in enumerate(rna_results):
            partners = set(_co_somatic_variants(res))
            eff_vars = _effect_variants(getattr(res, "predicted_effect", None))
            if len(eff_vars) > 1:
                partners.update(eff_vars)
            for partner in partners:
                for other_idx in variant_to_indices.get(partner, ()):
                    _union(idx, other_idx)

        clusters: dict[int, list[int]] = {}
        for idx in range(len(rna_results)):
            clusters.setdefault(_find(idx), []).append(idx)

        for member_indices in clusters.values():
            members = [rna_results[i] for i in member_indices]
            all_variants = sorted(
                {m.variant for m in members}
                | {v for m in members for v in _co_somatic_variants(m)}
                | {
                    v
                    for m in members
                    for v in _effect_variants(getattr(m, "predicted_effect", None))
                    if len(_effect_variants(getattr(m, "predicted_effect", None))) > 1
                },
                key=_variant_sort_key,
            )
            if len(all_variants) > 1:
                # Ensure every member has a joint phased HaplotypeEffect rather than
                # an unphased single-SNV ghost label.
                needs_refinement = any(
                    not _has_joint_somatic_effect(getattr(m, "predicted_effect", None))
                    or (
                        germline_context is not None
                        and effect_needs_germline_reannotation(
                            m.variant, getattr(m, "predicted_effect", None), germline_context
                        )
                    )
                    for m in members
                )
                if needs_refinement:
                    wl = {
                        t.id
                        for m in members
                        for t in (getattr(m.top_protein_sequence, "transcripts", None) or ())
                        if getattr(t, "id", None)
                    }
                    refined = _refine_cluster_effects(
                        all_variants,
                        germline_context=germline_context,
                        phase_resolver=phase_resolver,
                        transcript_whitelist=wl or None,
                    )
                    for m in members:
                        if m.variant in refined:
                            effect_overrides[id(m)] = refined[m.variant]

                # Deduplicate members that assembled the identical protein fragment
                # (e.g. split in-codon MNV lines PTBP3 / KATNA1 / FKTN).
                by_protein: dict[tuple[str, str], list] = {}
                for m in members:
                    top = m.top_protein_sequence
                    key = (
                        str(getattr(top, "gene_name", "") or ""),
                        str(getattr(top, "amino_acids", "") or ""),
                    )
                    by_protein.setdefault(key, []).append(m)

                for (gene_name, _seq), group in by_protein.items():
                    group.sort(key=_rna_support_rank)
                    canonical = group[0]
                    siblings = [v for v in all_variants if v != canonical.variant]
                    if siblings:
                        co_somatic_by_id[id(canonical)] = tuple(siblings)
                    if len(group) > 1:
                        for dup in group[1:]:
                            dropped_ids.add(id(dup))
                        eff = effect_overrides.get(
                            id(canonical), getattr(canonical, "predicted_effect", None)
                        )
                        logger.info(
                            "Consolidated %d cis-phased somatic variant records in %s (%s) "
                            "into one phased haplotype entry: %s",
                            len(group),
                            gene_name or "unknown",
                            getattr(eff, "short_description", "phased"),
                            ", ".join(
                                getattr(m.variant, "short_description", str(m.variant))
                                for m in group
                            ),
                        )
            else:
                # Singleton RNA result: if germline_context is supplied and the
                # effect lacks germline context, re-annotate so WT comparator uses
                # the patient's germline normal sequence.
                member = members[0]
                if germline_context is not None and effect_needs_germline_reannotation(
                    member.variant, getattr(member, "predicted_effect", None), germline_context
                ):
                    refined_eff = _refine_germline_effect_for_rna_result(
                        member, germline_context
                    )
                    if refined_eff is not None:
                        effect_overrides[id(member)] = refined_eff

    # ------------------------------------------------------------------
    # 2. DNA-only / DNA-fallback results: phased dedup + unphased guard
    # ------------------------------------------------------------------
    if allow_dna_only_fallback:
        dna_results = [
            r for r in results
            if not getattr(r, "passes_all_filters", False)
        ]
        if dna_results:
            # If caller supplied a DNA phase_resolver, refine multi-variant
            # somatic clusters up front (handles both in-codon and cross-codon
            # cis-somatic pairs without requiring VCF FORMAT/GT).
            if phase_resolver is not None and len(dna_results) >= 2:
                dna_variants = [r.variant for r in dna_results]
                refined = _refine_cluster_effects(
                    dna_variants,
                    germline_context=germline_context,
                    phase_resolver=phase_resolver,
                )
                for res in dna_results:
                    if res.variant in refined:
                        effect_overrides[id(res)] = refined[res.variant]

            # Deduplicate DNA-fallback results that share an established joint
            # phased HaplotypeEffect (e.g. from phase_resolver or pre-phased input).
            phased_groups: dict[tuple, list] = {}
            for res in dna_results:
                eff = effect_overrides.get(id(res), getattr(res, "predicted_effect", None))
                eff_vars = _effect_variants(eff)
                if len(eff_vars) > 1:
                    tx_id = getattr(getattr(eff, "transcript", None), "id", None) or ""
                    key = (tx_id, tuple(sorted(eff_vars, key=_variant_sort_key)))
                    phased_groups.setdefault(key, []).append(res)

            for (_tx_id, sorted_vars), group in phased_groups.items():
                group.sort(key=lambda r: _variant_sort_key(r.variant))
                canonical = group[0]
                siblings = tuple(v for v in sorted_vars if v != canonical.variant)
                if siblings:
                    co_somatic_by_id[id(canonical)] = siblings
                for dup in group[1:]:
                    dropped_ids.add(id(dup))

            remaining_dna = [r for r in dna_results if id(r) not in dropped_ids]
            ambiguous_indices = _find_unphased_same_codon_dna_variants(
                remaining_dna, effect_overrides
            )
            for idx in sorted(ambiguous_indices):
                res = remaining_dna[idx]
                dropped_ids.add(id(res))
                skipped_unphased.append(res.variant)

    reconciled_list = [r for r in results if id(r) not in dropped_ids]
    return ReconciledIsovarResults(
        results=reconciled_list,
        effect_overrides=effect_overrides,
        co_somatic_by_id=co_somatic_by_id,
        skipped_unphased_same_codon=tuple(skipped_unphased),
    )


def warn_if_focal_patient_background_with_cis_somatic(isovar_results, epitope_config) -> None:
    """Warn when patient_background uses baseline='focal' on cis co-somatic haplotypes (#1010)."""
    if epitope_config is None:
        return
    if getattr(epitope_config, "comparison_reference", None) != "patient_background":
        return
    if getattr(epitope_config, "patient_background_baseline", None) != "focal":
        return
    cis_variants = []
    for res in isovar_results:
        if _co_somatic_variants(res) or _has_joint_somatic_effect(
            getattr(res, "predicted_effect", None)
        ):
            cis_variants.append(getattr(res.variant, "short_description", str(res.variant)))
    if cis_variants:
        logger.warning(
            "--comparison-reference patient_background with --patient-background-baseline "
            "focal reverts only one SNV of a cis co-somatic haplotype/MNV (%s), which can "
            "produce a nonexistent single-SNV wild-type comparator. Consider "
            "--patient-background-baseline supplied_somatic_haplotype.",
            ", ".join(cis_variants),
        )
