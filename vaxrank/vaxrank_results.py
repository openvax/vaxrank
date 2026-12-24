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

from collections import OrderedDict
from dataclasses import dataclass, field, replace
from typing import Any

from serializable import DataclassSerializable


def is_dna_only_isovar_result(isovar_result: Any) -> bool:
    """Return True when *isovar_result* is an RNA-free DNA-only placeholder (#1169).

    Distinguishes placeholders synthesized by :func:`dna_only_isovar_results`
    from genuine RNA-backed ``run_isovar`` results that happened to observe
    zero supporting reads (which carry RNA assessment metadata or Isovar's
    filter keys and must retain RNA provenance).
    """
    filter_values = getattr(isovar_result, "filter_values", None) or {}
    if filter_values.get("dna_only_placeholder") is True:
        return True
    if set(filter_values) != {"rna_support"} or filter_values.get("rna_support") is not False:
        return False
    if any(
        getattr(isovar_result, attr, None)
        for attr in (
            "sorted_protein_sequences",
            "rna_assessment",
            "sample_id",
            "library_ids",
            "library_counts",
            "nc_orf_result",
            "sv_rna_result",
            "normal_rna",
            "protein_sequence_settings",
        )
    ):
        return False
    read_evidence = getattr(isovar_result, "read_evidence", None)
    if read_evidence is not None:
        if any(
            getattr(read_evidence, attr, None)
            for attr in ("ref_reads", "alt_reads", "other_reads")
        ):
            return False
    return True


@dataclass
class VaxrankResults(DataclassSerializable):
    """
    Data class used to represent all results captured by running Vaxrank.

    Parameters
    ----------
    isovar_results : list of isovar.IsovarResult
        IsovarResult object for each variant without any filtering

    variant_to_vaccine_peptides_dict : dict
        Dictionary mapping variant to a list of possible vaccine peptides

    ranked_vaccine_peptides : list of tuple(varcode.Variant, list of VaccinePeptide)

    retained_protein_fragments : list of MutantProteinFragment
        Exact windows constructed while considering variants, including those
        later excluded by peptide selection. Isovar alternatives remain in
        ``isovar_results`` rather than being copied into this list.

    isovar_protein_hypotheses : dict, optional
        Isovar's portable, versioned hypothesis export for offline replay.
        Present in saved RNA-backed results instead of live ``isovar_results``.
    """

    isovar_results: list[Any]
    variant_to_vaccine_peptides_dict: dict[Any, Any]
    ranked_vaccine_peptides: list[Any]
    # Exact fragments generated while considering variants, including windows
    # later excluded by MHC prediction or vaccine ranking. These are partial
    # products; Isovar's unfiltered results retain its complete alternatives.
    retained_protein_fragments: list[Any] = field(default_factory=list)
    isovar_protein_hypotheses: Any = None
    patient_background_pairs: Any = None

    def to_json(self, *, sample_id=None, source=None):
        """Save RNA hypotheses portably without serializing live read objects.

        RNA-backed results require their original sample and run identifiers.
        DNA-only results (including runs carrying RNA-free Isovar placeholders)
        keep the ordinary dataclass JSON format (#1169).
        """
        if not self.isovar_results or all(
            is_dna_only_isovar_result(r) for r in self.isovar_results
        ):
            return super().to_json()
        if self.isovar_protein_hypotheses is not None:
            raise ValueError('Results cannot contain both live and saved Isovar hypotheses')
        if any(not isinstance(value, str) or not value.strip()
               for value in (sample_id, source)):
            raise ValueError('RNA-backed results need sample_id and source for portable JSON')
        from isovar import export_protein_hypotheses
        portable = replace(self, isovar_results=[],
            isovar_protein_hypotheses=export_protein_hypotheses(
                self.isovar_results, sample_id=sample_id, source=source))
        return DataclassSerializable.to_json(portable)

    @property
    def variants(self):
        """
        Unfiltered list of variants

        Returns
        -------
        list of varcode.Variant
        """
        if self.isovar_protein_hypotheses is not None:
            raise ValueError('Saved Isovar hypotheses cannot supply live variant objects')
        return [
            isovar_result.variant
            for isovar_result
            in self.isovar_results
        ]

    def variant_counts(self):
        """
        Summarize Vaxrank counts for total variants, variants with coding effects,
        variants with RNA support, and variants with associated vaccine peptides.

        Returns
        -------
        dict
        """
        variant_properties = self.variant_properties()

        counts_dict = {}
        counts_dict['num_total_variants'] = len(self.isovar_results)
        counts_dict['num_coding_effect_variants'] = sum(
            bool(v['is_coding_nonsynonymous']) for v in variant_properties)
        counts_dict['num_variants_with_rna_support'] = sum(
            bool(v['is_coding_nonsynonymous'] and v['rna_support'])
            for v in variant_properties)
        counts_dict['num_variants_with_vaccine_peptides'] = sum(
            bool(v['has_vaccine_peptide'])
            for v in variant_properties)
        return counts_dict

    def variant_properties(self, gene_pathway_check=None, dna_vaf_by_variant=None):
        """
        Parameters
        ----------
        gene_pathway_check : GenePathwayCheck (optional)
            Used to look up whether a mutation or its affected gene are in some
            biologically important pathway.
        dna_vaf_by_variant : dict[varcode.Variant, float] (optional)
            DNA VAF values extracted from the source VCF's FORMAT/AF (or AD)
            fields. Variants without a DNA VAF entry get ``None``.

        Returns
        -------
        list of dictionaries containing properties we want to analyze later,
        including coding effect, RNA support, variant allele fractions, and
        whether any vaccine peptide was produced. Binding status is not
        inferred from the presence or absence of a vaccine peptide.
        """
        if self.isovar_protein_hypotheses is not None:
            raise ValueError('Saved Isovar hypotheses cannot supply live variant properties')
        dna_vaf_by_variant = dna_vaf_by_variant or {}
        variant_properties_list = []
        for isovar_result in self.isovar_results:
            variant = isovar_result.variant

            rna_vaf = None
            num_alt = getattr(isovar_result, 'num_alt_fragments', None)
            num_ref = getattr(isovar_result, 'num_ref_fragments', None)
            if num_alt is not None and num_ref is not None and (num_alt + num_ref) > 0:
                rna_vaf = num_alt / (num_alt + num_ref)

            variant_dict = OrderedDict((
                ('gene_name', isovar_result.top_gene_name),
                ('contig', variant.contig),
                ('start', variant.start),
                ('ref', variant.ref),
                ('alt', variant.alt),
                ('is_coding_nonsynonymous',
                    isovar_result.predicted_effect_modifies_protein_sequence),
                ('rna_support',
                    isovar_result.has_mutant_protein_sequence_from_rna),
                ('dna_vaf', dna_vaf_by_variant.get(variant)),
                ('rna_vaf', rna_vaf),
            ))

            normal = getattr(isovar_result, "normal_rna", None)
            if normal is not None:
                variant_dict.update(normal.to_record())

            variant_dict["has_vaccine_peptide"] = bool(
                self.variant_to_vaccine_peptides_dict.get(variant))

            if gene_pathway_check is not None:
                pathway_dict = gene_pathway_check.make_variant_dict(
                    variant,
                    effect=getattr(isovar_result, "predicted_effect", None),
                )
                variant_dict.update(pathway_dict)

            variant_properties_list.append(variant_dict)
        return variant_properties_list


def selected_variant_properties(rows, variants, ranked):
    """Use final source selection for both live and saved variant summaries."""
    selected = {source for source, peptides in ranked if peptides}
    return [{**row, 'has_vaccine_peptide': variant in selected}
            for row, variant in zip(rows, variants, strict=True)]
