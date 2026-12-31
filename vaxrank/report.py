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
from dataclasses import dataclass
from importlib import import_module
import logging
import json
import math
import os
import sys
import tempfile
from typing import Any

import jinja2
import pandas as pd
from mhctools.pred import Prediction
from varcode import Variant

from .cancer_hotspots import get_hotspot_url
from . import cells
from .epitope_io import ensure_parent_dir
from .manufacturability import ManufacturabilityScores
from .antigen_report import ADMISSION_NOTE, antigen_evidence_sections, metadata_values, rna_support_sections
from .coding_context import antigen_source_label, coding_context_label, coding_contexts, source_label as origin_label
from .report_grouping import (group_report_evidence, prediction_origins, prediction_table_key,
                             source_evidence_key, window_contexts, window_evidence_key,
                             window_measurements_key)
from .prediction_input import finite_prediction_value
from .processing import PEPSICKLE_PREDICTOR_NAME, resolve_peptide_offset
from .progress import timed_step
from .report_display import (
    compact_allele,
    compact_manufacturability,
    compact_variant_label,
    effective_target_intervals,
    epitope_display,
    marked_sequence,
    model_inventory,
    product_sequence_highlights,
    protein_context_key,
    reference_affinity_values,
    run_provenance_arguments,
)
from .varcode_effects import (
    OUTCOME_SELECTION_MULTI_OUTCOME,
    summarize_varcode_effect_outcomes,
)

logger = logging.getLogger(__name__)


JINJA_ENVIRONMENT = jinja2.Environment(
    loader=jinja2.FileSystemLoader(os.path.dirname(__file__)),
    extensions=[],
    autoescape=jinja2.select_autoescape(("html", "xml")),
    trim_blocks=True,
    lstrip_blocks=True,
)


def _format_report_allele(allele):
    """Format an MHC allele for compact report tables via ``mhcgnomes``.

    Human HLA alleles omit the redundant ``HLA-`` prefix (e.g. ``A*02:01``),
    while non-human alleles retain their species prefix (e.g. ``DLA-88*034:01``,
    ``H2-K*b``, ``SLA-1*04:01``) so cross-species tables remain unambiguous.
    """
    text = str(allele or "").strip()
    if not text:
        return ""
    try:
        import mhcgnomes
        parsed = mhcgnomes.parse(text, raise_on_error=False)
        if parsed is not None:
            if getattr(parsed, "species_prefix", None) == "HLA":
                return parsed.to_string(include_species=False)
            return parsed.to_string()
    except Exception:
        pass
    return text


def display_epitope_value(value):
    """Format missing numeric evidence only at the presentation boundary."""
    if cells.missing(value):
        return ""
    if isinstance(value, float):
        return _sanitize(value) if math.isfinite(value) else ""
    return value


JINJA_ENVIRONMENT.filters["display_epitope_value"] = display_epitope_value
JINJA_ENVIRONMENT.filters["compact_allele"] = compact_allele
JINJA_ENVIRONMENT.filters["compact_manufacturability"] = compact_manufacturability
JINJA_ENVIRONMENT.filters["compact_variant"] = compact_variant_label

_ROMAN_NUMERALS = (
    (1000, "M"), (900, "CM"), (500, "D"), (400, "CD"),
    (100, "C"), (90, "XC"), (50, "L"), (40, "XL"),
    (10, "X"), (9, "IX"), (5, "V"), (4, "IV"), (1, "I"),
)


def _to_roman(n):
    """Convert an integer in ``1..3999`` to an uppercase Roman numeral."""
    if not isinstance(n, int) or isinstance(n, bool) or not 0 < n < 4000:
        raise ValueError(f"number out of range (must be 1..3999): {n!r}")
    parts = []
    for value, numeral in _ROMAN_NUMERALS:
        count, n = divmod(n, value)
        if count:
            parts.append(numeral * count)
    return "".join(parts)


def _format_fixed_width_table(rows):
    """Format dict rows as a right-aligned two-line fixed-width ASCII table."""
    if not rows:
        return "\n\n"
    columns = []
    seen = set()
    for row in rows:
        for key in row:
            if key not in seen:
                seen.add(key)
                columns.append(key)
    headers = [f"col{i}" if col == "" else str(col) for i, col in enumerate(columns)]
    formatted_rows = [
        ["" if col not in row else str(row[col]) for col in columns]
        for row in rows
    ]
    widths = [
        max(len(header), *(len(row[i]) for row in formatted_rows))
        for i, header in enumerate(headers)
    ]
    sep = "   "
    lines = [
        sep.join(header.rjust(w) for header, w in zip(headers, widths)),
        sep.join("-" * w for w in widths),
    ]
    for row in formatted_rows:
        lines.append(sep.join(cell.rjust(w) for cell, w in zip(row, widths)))
    return "\n".join(lines) + "\n"


@dataclass(frozen=True)
class EpitopeReportRowInput:
    """Prediction evidence and patient allele used for one report row."""

    prediction: Prediction
    allele: str


def epitope_report_row_inputs(epitope):
    """Return explicit row inputs for a candidate's template table.

    Select one anchor per ``(patient allele, predictor, version)``. Affinity
    is preferred, followed by presentation, followed by allele-independent
    processing for combinations not covered by either allele-specific kind.
    This preserves every scored allele and predictor in mixed-evidence inputs
    without duplicating the canonical processing Prediction.
    """
    predictions = epitope.predictions_flat()
    row_inputs_by_key = {}
    for kind in ('pMHC_affinity', 'pMHC_presentation'):
        for prediction in predictions:
            if prediction.kind != kind:
                continue
            # Loaders reject malformed allele-scoped data with file/row
            # provenance. Directly supplied legacy objects can still display
            # unavailable evidence without destroying the rest of the report.
            allele = cells.text(prediction.allele)
            key = (
                allele,
                prediction.predictor_name,
                prediction.predictor_version,
            )
            row_inputs_by_key.setdefault(
                key,
                EpitopeReportRowInput(prediction, allele),
            )

    processing_predictions = tuple(
        prediction for prediction in predictions
        if prediction.kind == 'antigen_processing')
    for prediction in processing_predictions:
        for allele in epitope.patient_alleles or ("",):
            key = (
                allele,
                prediction.predictor_name,
                prediction.predictor_version,
            )
            row_inputs_by_key.setdefault(
                key,
                EpitopeReportRowInput(prediction, allele),
            )
    if not row_inputs_by_key:
        for kind in ('pMHC_stability', 'immunogenicity', 'foreignness'):
            for prediction in predictions:
                if prediction.kind != kind:
                    continue
                alleles = (
                    (cells.text(prediction.allele),)
                    if cells.text(prediction.allele)
                    else (epitope.patient_alleles or ("",))
                )
                for allele in alleles:
                    key = (
                        allele,
                        prediction.predictor_name,
                        prediction.predictor_version,
                    )
                    row_inputs_by_key.setdefault(
                        key,
                        EpitopeReportRowInput(prediction, allele),
                    )
    return tuple(row_inputs_by_key.values())


def format_supplementary_prediction_summary(peptide_obj, kind, row_allele):
    """Format immunogenicity, foreignness, or stability predictions for one report row."""
    if peptide_obj is None:
        return '—'
    parts = []
    seen = set()
    for pred in peptide_obj.predictions_flat():
        if pred.kind != kind:
            continue
        pred_allele = cells.text(pred.allele)
        if pred_allele and row_allele and pred_allele != row_allele:
            continue
        name = pred.predictor_name or kind
        score = finite_prediction_value(pred.score)
        value = finite_prediction_value(pred.value)
        pr = finite_prediction_value(pred.percentile_rank)
        if kind == 'pMHC_stability' and value is not None:
            metric = '%.2fh' % value
        elif score is not None:
            metric = '%.3f' % score
        elif value is not None:
            metric = '%.3f' % value
        else:
            continue
        if pr is not None:
            metric = '%s (%.1f%%)' % (metric, pr)
        label = '%s: %s' % (name, metric)
        if label not in seen:
            seen.add(label)
            parts.append(label)
    return '; '.join(parts) if parts else '—'


class TemplateDataCreator(object):
    def __init__(
            self,
            ranked_variants_with_vaccine_peptides,
            patient_info,
            final_review,
            reviewers,
            args_for_report,
            input_json_file,
            dna_vaf_by_variant=None,
            source_vaf_by_variant=None,
            processing_predictions_by_key=None,
            include_manufacturability=None,
            products=None,
            product_files=None,
            candidate_details=False,
            source_evidence=None,
            selection=None,
            host_reference=None,
            mhc_allele_status=None,
            tumor_board_dossier=None,
            tumor_board_overrides_audit=None,
            interactive_review_html=False,
            prediction_configuration=None,
            proxy_expression_summary=None,
            run_provenance=None):
        """
        Build a report from ranked candidates and actual assembly products.

        ``products`` maps modality names (``peptide`` / ``mrna``) to emitted
        construct objects. Omit it for analysis-only reports. Empty modality
        lists represent successful runs with no products. ``product_files``
        supplies paths for the file listing. ``candidate_details=True`` adds
        the annotated candidate-window and epitope appendix; the default
        shows products and a compact ranking without querying annotation.

        ``source_evidence`` is the native antigen source catalog. It supplies
        sample support, coding context and reference attribution in candidate
        details; absent historical fields are displayed as unrecorded.

        ``selection`` is the existing native dataset's selection record. It
        supplies resolved policy and saved assembly decisions. Invocation
        defaults do not substitute for missing historical settings.

        ``processing_predictions_by_key`` is the map returned by
        :func:`vaxrank.processing.annotate_processing` —
        ``(peptide, source, peptide_offset, predictor_name) -> ProcessingPrediction``.
        Report writers join this in at render time. ``None`` means
        the processing-aware annotation pass didn't run; the
        per-epitope tables then omit the processing columns.
        """
        self.ranked_variants_with_vaccine_peptides = ranked_variants_with_vaccine_peptides
        self.patient_info = patient_info
        self.dna_vaf_by_variant = dna_vaf_by_variant or {}
        self.source_vaf_by_variant = source_vaf_by_variant or {}
        self.processing_predictions_by_key = (
            processing_predictions_by_key or {})
        self.products = products or {}
        self.product_files = product_files or {}
        self.candidate_details = candidate_details
        self.source_evidence = source_evidence or {}
        self.selection = selection or {}
        from .ms_report import captured_summaries
        self.captured_ms = captured_summaries(self.selection, self.source_evidence, patient_info.mhc_alleles)
        self.host_reference = host_reference
        self.mhc_allele_status = mhc_allele_status or self.selection.get('mhc_allele_status')
        self.tumor_board_dossier = tumor_board_dossier
        self.tumor_board_overrides_audit = (
            tumor_board_overrides_audit or self.selection.get('tumor_board_overrides')
        )
        self.interactive_review_html = bool(interactive_review_html)
        self.prediction_configuration = (
            prediction_configuration
            if prediction_configuration is not None
            else args_for_report.get('_effective_prediction_configuration', {})
        )
        self.processing_enabled = args_for_report.get('processing_aware_annotation')
        self.proxy_expression_summary = (
            proxy_expression_summary
            if proxy_expression_summary is not None
            else args_for_report.get('_proxy_expression_summary')
        )
        self.cancer_type = args_for_report.get('cancer_type')
        self.cancer_lineage = args_for_report.get('cancer_lineage')
        self.proxy_expression_cancer_type = args_for_report.get('proxy_expression_cancer_type')
        self.dna_only_mode = bool(
            (
                args_for_report.get('reference_fallback') == 'always'
                or args_for_report.get('allow_dna_only_fallback')
            )
            and not args_for_report.get('bam')
            and any(args_for_report.get(k) for k in ('vcf', 'maf', 'variant', 'json_variants'))
        )

        # ``vaccine_type`` is rendered in the patient-info block so
        # the reader can tell at a glance what's being designed.
        # Multi-valued (CLI default ``['peptide', 'mrna']``); render as a
        # comma-list so multi-mode runs (peptide+mrna) read cleanly.
        from .modalities import known_modalities
        raw_types = args_for_report.get('vaccine_type') or list(known_modalities())
        if isinstance(raw_types, str):
            raw_types = [raw_types]
        self.vaccine_type = ', '.join(raw_types)

        # Show the *effective* run parameters, not the raw argparse
        # Namespace. We drop: output-path args (covered by the Inputs /
        # file listing), the argparse ``version`` SUPPRESS sentinel,
        # internal config-plumbing keys, the ``_parser_defaults``
        # snapshot that ``parse_vaxrank_args`` stashes on the namespace
        # (a ~110-key dict whose repr filled the first page of every PDF
        # report), and any value that is unset (None / ''). A None here
        # means "not set / inherits a default" — noise in a record of
        # what actually ran, and the source of the confusing
        # ``manufacturability: None`` / ``version: ==SUPPRESS==`` lines.
        _internal_keys = {
            'version', 'config', 'config_set_overrides',
            'config_expr_overrides', '_parser_defaults',
        }
        # Retain resolved biological scope, while assembly graphs, policy
        # internals and future runtime fields stay in their native artifacts.
        provenance_arguments = run_provenance_arguments(args_for_report)
        if run_provenance:
            provenance_arguments = {**provenance_arguments, **run_provenance_arguments(run_provenance)}
        args_to_display_in_report = {
            k: v for k, v in args_for_report.items()
            if not k.startswith("output")
            and k not in _internal_keys
            and v is not None
            and v != ''
            and v != '==SUPPRESS=='
            and (not k.startswith("_") or k in provenance_arguments)
        }
        for k, v in provenance_arguments.items():
            args_to_display_in_report.setdefault(k, v)

        self.template_data: dict[str, Any] = {
            'args': sorted(args_to_display_in_report.items()),
            'reviewers': reviewers.split(',') if reviewers else [],
            'final_review': final_review,
            'input_json_file': input_json_file,
            # Optional product metrics and detailed candidate epitope tables.
            'include_manufacturability': (
                args_for_report['manufacturability']
                if include_manufacturability is None
                else include_manufacturability),
            'include_wt_epitopes': args_for_report['wt_epitopes'],
        }

    def _patient_info(self):
        """
        Returns an OrderedDict with patient info.

        Inputs section: prefer the explicit ``inputs`` list when
        populated (LENS / pVACseq external paths set this directly so
        the file is labelled accurately); fall back to the legacy
        ``vcf_paths`` + ``bam_path`` fields for the VCF/BAM pipeline
        path and for backward-compatible loading of older
        serialized PatientInfo JSON.
        """
        patient_info = OrderedDict()
        if str(self.patient_info.patient_id or '').strip():
            patient_info['Patient ID'] = self.patient_info.patient_id
        # Modality is part of the report's identity — what the user
        # is actually designing. Generic up here; modality-specific
        # construct details (signal peptide, UTRs, etc. for mRNA;
        # synthesis flags for peptide) belong in a per-construct
        # section rendered next to the assembled FASTA / directory.
        patient_info['Vaccine type'] = self.vaccine_type

        if self.patient_info.inputs:
            for label, path in self.patient_info.inputs:
                patient_info[label] = path
        else:
            if self.patient_info.vcf_paths:
                patient_info['VCF (somatic variants) path(s)'] = (
                    '; '.join(self.patient_info.vcf_paths))
            if self.patient_info.bam_path:
                patient_info['BAM (RNAseq reads) path'] = (
                    self.patient_info.bam_path)

        patient_info['MHC alleles'] = ' '.join(self.patient_info.mhc_alleles)
        if self.patient_info.input_provenance:
            declared = self.patient_info.input_provenance[0].scope.mhc_alleles
            patient_info['Declared patient genotype'] = (
                ' '.join(declared) if declared else 'Unknown; report alleles are prediction coverage')
            for index, source in enumerate(self.patient_info.input_provenance, start=1):
                scope = source.scope
                patient_info[f'Input {index} scope'] = (
                    f'patient: {scope.patient_id or "unknown"}; sample: {scope.sample_id or "unknown"}; '
                    f'reference: {scope.reference_assembly or "unknown"}; '
                    f'annotation: {scope.annotation or "unknown"}')
        # Name the processing-credibility predictor explicitly so the
        # ``Processing: …`` columns in the per-VP epitope tables can
        # use predictor-agnostic header names without losing
        # provenance. Today there's only one (pepsickle, see
        # ``vaxrank.processing``); a future per-position predictor
        # plugged in via the same flat record fields would
        # show its own name here.
        if self.processing_predictions_by_key:
            patient_info['Processing predictor'] = PEPSICKLE_PREDICTOR_NAME
        has_antigen_sources = any(
            not isinstance(source, Variant)
            for source, peptides in self.ranked_variants_with_vaccine_peptides
            if peptides
        )
        antigen_summary = getattr(self.patient_info, 'antigen_summary', None)
        if antigen_summary is not None:
            patient_info['Workflow'] = 'Experimental antigen design'
        if getattr(self.patient_info, 'input_coverage', None) is not None:
            patient_info['Recorded source identities'] = len(self.patient_info.input_coverage['sources'])
        elif getattr(self.patient_info, 'cta_expression_summary', None) is not None:
            summary = self.patient_info.cta_expression_summary
            patient_info['Expression features'] = summary['input_features']
            patient_info['Admitted CTA reference proteins'] = summary['admitted_targets']
            patient_info['CTA targets with selected vaccine regions'] = summary['selected_targets']
            patient_info['Expression measurement level / units'] = (
                summary['measurement_level'] + ' / ' + summary['expression_unit'])
        elif antigen_summary is not None:
            patient_info['Resolved antigen records'] = antigen_summary['resolved_records']
            patient_info['Admitted antigen records'] = antigen_summary['admitted_records']
            patient_info['Held-out antigen records'] = antigen_summary['held_out_records']
            patient_info['Antigen records by source kind'] = ', '.join(
                f'{kind}: {count}' for kind, count in antigen_summary['by_kind'].items())
            patient_info['Ranked antigen sources'] = antigen_summary['ranked_sources']
            patient_info['Candidate groups without resolved antigen records'] = antigen_summary['unresolved_candidate_groups']
            if antigen_summary.get('isovar_inputs'):
                patient_info['Isovar source outcomes'] = '; '.join(antigen_summary['isovar_inputs'])
        elif has_antigen_sources:
            patient_info['Total number of input antigens'] = (
                self.patient_info.num_somatic_variants)
            patient_info['Input antigens with resolved protein context'] = (
                self.patient_info.num_coding_effect_variants)
            patient_info['Input antigens with RNA support'] = (
                self.patient_info.num_variants_with_rna_support)
            patient_info['Input antigens with predicted MHC ligands'] = (
                self.patient_info.num_variants_with_vaccine_peptides)
        else:
            patient_info['Total number of somatic variants'] = (
                self.patient_info.num_somatic_variants)
            patient_info['Somatic variants with predicted coding effects'] = (
                self.patient_info.num_coding_effect_variants)
            if self.dna_only_mode:
                patient_info[
                    'Somatic variants with predicted coding effects and predicted MHC ligands (DNA-only)'
                ] = self.patient_info.num_variants_with_vaccine_peptides
            else:
                patient_info[
                    'Somatic variants with predicted coding effects and RNA support'
                ] = self.patient_info.num_variants_with_rna_support
                patient_info[
                    'Somatic variants with predicted coding effects, RNA support and '
                    'predicted MHC ligands'
                ] = self.patient_info.num_variants_with_vaccine_peptides
        if self.cancer_type:
            patient_info['Cancer type'] = self.cancer_type
            if self.cancer_lineage:
                patient_info['Cancer lineage'] = self.cancer_lineage
        if self.proxy_expression_summary:
            if self.proxy_expression_summary.get('cancer_code') == 'patient_bulk_rna':
                patient_info['Expression fallback (0-read DNA-only loci)'] = (
                    '%s (gene-level TPM; n_alt_reads remains 0)'
                    % self.proxy_expression_summary['source_label']
                )
            else:
                patient_info['Expression source (cohort proxy, not patient RNA)'] = (
                    '%s whole-gene median clean TPM (%s)'
                    % (
                        self.proxy_expression_summary['cancer_code'],
                        self.proxy_expression_summary['source_label'],
                    )
                )
        elif self.proxy_expression_cancer_type:
            patient_info['Expression source (cohort proxy, not patient RNA)'] = (
                '%s whole-gene median clean TPM (OncoRef)' % self.proxy_expression_cancer_type
            )
        elif self.dna_only_mode:
            patient_info['Expression source'] = 'DNA-only translation (no patient RNA-seq BAM)'
        return patient_info

    def _variant_data(self, variant, top_vaccine_peptide):
        """
        Returns an OrderedDict with info used to populate variant info section.
        """
        mutant_protein_fragment = top_vaccine_peptide.mutant_protein_fragment
        top_score = _sanitize(top_vaccine_peptide.combined_score)
        igv_locus = "chr%s:%d" % (variant.contig, variant.start)
        rna_vaf = mutant_protein_fragment.rna_vaf
        # The fragment's own DNA VAF wins: it comes from the same row as
        # the DNA counts below, so the fraction and the depth it came from
        # describe one observation. The per-variant map is the fallback for
        # sources that report a fraction without counts, and taking it
        # first would let a report show a VAF from one row beside counts
        # from another.
        dna_vaf = mutant_protein_fragment.dna_vaf
        if dna_vaf is None:
            dna_vaf = self.dna_vaf_by_variant.get(variant)
        source_vaf = self.source_vaf_by_variant.get(variant)
        variant_data = OrderedDict([
            ('IGV locus', igv_locus),
            ('Gene name', mutant_protein_fragment.gene_name),
        ])
        try:
            overlapping_genes = [gene for gene in (variant.gene_names or ()) if gene]
        except (AttributeError, ValueError):
            overlapping_genes = []
        if len(overlapping_genes) > 1 or (
            overlapping_genes and mutant_protein_fragment.gene_name not in overlapping_genes
        ):
            variant_data['Overlapping genes'] = ', '.join(overlapping_genes)
        variant_data.update([
            ('Top score', top_score),
            ('DNA VAF', '%.3f' % dna_vaf if dna_vaf is not None else 'n/a'),
            ('RNA VAF', '%.3f' % rna_vaf if rna_vaf is not None else 'n/a'),
            ('RNA reads supporting variant allele', mutant_protein_fragment.n_alt_reads),
            ('RNA reads supporting reference allele', mutant_protein_fragment.n_ref_reads),
        ])
        proxy_code = getattr(mutant_protein_fragment, 'proxy_expression_cancer_code', '') or ''
        proxy_tpm = getattr(mutant_protein_fragment, 'proxy_expression_tpm', None)
        if proxy_code and proxy_tpm is not None:
            q1 = getattr(mutant_protein_fragment, 'proxy_expression_q1_tpm', None)
            q3 = getattr(mutant_protein_fragment, 'proxy_expression_q3_tpm', None)
            src = getattr(mutant_protein_fragment, 'proxy_expression_source', '') or 'OncoRef'
            if proxy_code == 'patient_bulk_rna':
                variant_data['Patient bulk-RNA gene expression (DNA-only locus)'] = (
                    '%.1f TPM · %s' % (float(proxy_tpm), src)
                )
            else:
                iqr = (' (IQR %.1f–%.1f)' % (float(q1), float(q3))) if (q1 is not None and q3 is not None) else ''
                variant_data['Cohort proxy expression (not patient RNA)'] = (
                    '%s: %.1f TPM%s · %s' % (proxy_code, float(proxy_tpm), iqr, src)
                )
        # DNA support for the call itself, where the source reports a
        # depth to derive it from. A fraction alone cannot say how well a
        # variant is backed: 0.45 from two reads and 0.45 from two hundred
        # are not the same claim, and until now the report showed only the
        # fraction. Absent where the source did not answer — LENS never
        # does, since its single fraction states no assay.
        if mutant_protein_fragment.n_dna_alt is not None:
            variant_data['DNA reads supporting variant allele'] = (
                mutant_protein_fragment.n_dna_alt)
        if mutant_protein_fragment.n_dna_ref is not None:
            variant_data['DNA reads supporting reference allele'] = (
                mutant_protein_fragment.n_dna_ref)
        if mutant_protein_fragment.n_dna_overlapping is not None:
            variant_data['DNA reads covering the position'] = (
                mutant_protein_fragment.n_dna_overlapping)
        if mutant_protein_fragment.dna_evidence_method:
            variant_data['DNA read count method'] = (
                mutant_protein_fragment.dna_evidence_method)
        # Only when the reference count was counted rather than derived.
        # Where a source reports a depth and a fraction, ref is depth minus
        # alt, so this subtraction is structurally zero — and the whole
        # depth when no fraction was reported at all. Printing either as
        # "reads supporting other alleles" describes the locus wrongly.
        if mutant_protein_fragment.n_other_reads is not None:
            variant_data['RNA reads supporting other alleles'] = (
                mutant_protein_fragment.n_other_reads)
        if mutant_protein_fragment.n_alt_fragments is not None:
            variant_data['RNA fragments supporting variant allele'] = (
                mutant_protein_fragment.n_alt_fragments)
        if mutant_protein_fragment.n_ref_fragments is not None:
            variant_data['RNA fragments supporting reference allele'] = (
                mutant_protein_fragment.n_ref_fragments)
        if mutant_protein_fragment.n_other_fragments is not None:
            variant_data['RNA fragments supporting other alleles'] = (
                mutant_protein_fragment.n_other_fragments)
        # A variant fraction the source did not qualify. Shown under its
        # own label rather than as DNA VAF, which is what LENS's bare
        # `vaf` used to be printed as — asserting an assay the file never
        # stated.
        if source_vaf is not None:
            variant_data['Variant fraction (assay unstated)'] = (
                '%.3f' % source_vaf)
        # Say how those counts were obtained. "51 reads" from an alignment
        # and "51" from depth x VAF are the same integer and not the same
        # claim, and the combined-score DSL weights them identically.
        if mutant_protein_fragment.rna_evidence_method:
            variant_data['RNA evidence method'] = (
                mutant_protein_fragment.rna_evidence_method)
        # Which unit backs the canonical n_rna_* accessors. Counts above name
        # their own units, so don't attach this preference to read-valued rows.
        if mutant_protein_fragment.rna_evidence_subject:
            variant_data['Preferred RNA evidence unit'] = (
                mutant_protein_fragment.rna_evidence_subject)
        if mutant_protein_fragment.sequence_source:
            variant_data['Protein sequence source'] = (
                mutant_protein_fragment.sequence_source)
        return variant_data

    def _antigen_data(self, top_vaccine_peptide):
        """Report summary for a source that is not a single-locus variant."""
        antigen = top_vaccine_peptide.antigen
        source_metadata = metadata_values(antigen)
        result = OrderedDict([
            ('Antigen source', antigen_source_label(antigen, self.source_evidence)),
            ('Gene name', antigen.display_gene_name),
            ('Source identifier', antigen.display_identifier),
            ('Top score', _sanitize(top_vaccine_peptide.combined_score)),
            ('Transcript IDs', ', '.join(antigen.transcript_ids) or '—'),
            ('Protein / ORF IDs', ', '.join(antigen.protein_ids) or '—'),
            ('Source species', antigen.species or '—'),
            ('Admission evidence type', antigen.tumor_specificity.evidence_kind),
            ('Admission evidence source', antigen.tumor_specificity.evidence_source),
            ('Construct admission', antigen.tumor_specificity.status),
            ('Admission rationale',
             antigen.tumor_specificity.rationale_code or '—'),
            ('Admission review flag',
             'review requested' if antigen.tumor_specificity.requires_review else
             'not set; completed scientific review is not recorded by this flag'),
        ])
        if antigen.tumor_specificity.override_reason:
            result['Override reason'] = (
                antigen.tumor_specificity.override_reason
            )
        if source_metadata.get('sequence_source'):
            result['Protein sequence source'] = '; '.join(source_metadata['sequence_source'])
        return result

    def _antigen_effect_data(self, antigen):
        """Render caller provenance where a varcode effect does not exist."""
        result = OrderedDict([
            ('Source event type', antigen.kind),
            ('Coding context', coding_context_label(coding_contexts(antigen, self.source_evidence))),
            ('Source identifier', antigen.display_identifier),
        ])
        metadata = metadata_values(antigen)
        for name in (
                'antigen_source', 'isovar_family', 'isovar_evidence_id', 'sequence_source',
                'junction_offset_aa', 'origin_descriptor', 'left_breakpoint', 'right_breakpoint',
                'left_gene', 'right_gene', 'left_transcript', 'right_transcript', 'fusion_type',
                'rna_reads_covering_breakpoint', 'rna_reads_supporting_fusion'):
            if name in metadata:
                result[name.replace('_', ' ').title()] = '; '.join(metadata[name])
        if metadata:
            result['Full source evidence'] = 'Retained in the native dataset and source mappings in the manifest'
        return result

    def effect_data(self, predicted_effect, selected_effect=None):
        """OrderedDict with info about the given varcode effect.

        ``predicted_effect`` may be ``None`` on external-input paths
        when the transcript IDs in the source file (LENS / pVACseq)
        couldn't be resolved against the configured pyensembl release.
        Render those rows with ``"—"`` placeholders rather than
        crash.
        """
        display_effect = selected_effect or predicted_effect
        if display_effect is None:
            return OrderedDict([
                ('Effect type', '—'),
                ('Transcript name', '—'),
                ('Transcript ID', '—'),
                ('Effect description', '—'),
            ])
        effect_data = OrderedDict([
            ('Effect type', display_effect.__class__.__name__),
            ('Transcript name', display_effect.transcript_name or '—'),
            ('Transcript ID', display_effect.transcript_id or '—'),
            ('Effect description', display_effect.short_description),
        ])
        effect_data.update(summarize_varcode_effect_outcomes(predicted_effect))
        return effect_data

    def _peptide_header_display_data(self, vaccine_peptide, rank):
        """
        Returns a dictionary with info used to populate the header section of a peptide table.

        Parameters
        ----------
        vaccine_peptide : VaccinePeptide
          The given peptide to convert to display form

        rank : int
          Rank of vaccine peptide in list
        """
        mutant_protein_fragment = vaccine_peptide.mutant_protein_fragment
        if mutant_protein_fragment is None:
            amino_acids = vaccine_peptide.antigen.amino_acids
            targetable_span = vaccine_peptide.antigen.targetable_span()
            mutation_start = targetable_span.start
            mutation_end = targetable_span.end
        else:
            amino_acids = mutant_protein_fragment.amino_acids
            mutation_start = mutant_protein_fragment.mutant_amino_acid_start_offset
            mutation_end = mutant_protein_fragment.mutant_amino_acid_end_offset
        aa_before_mutation = amino_acids[:mutation_start]
        aa_mutant = amino_acids[mutation_start:mutation_end]
        aa_after_mutation = amino_acids[mutation_end:]

        header_display_data = {
            'num': _to_roman(rank + 1).lower(),
            'aa_before_mutation': aa_before_mutation,
            'aa_mutant': aa_mutant,
            'aa_after_mutation': aa_after_mutation,
            'sequence_html': marked_sequence(vaccine_peptide.antigen.amino_acids,
                [(i.start, i.end) for i in vaccine_peptide.antigen.targetable_mask.intervals]),
        }
        return header_display_data

    def _peptide_data(self, vaccine_peptide, transcript_name):
        """
        Returns a dictionary with info used to populate peptide table contents.

        Parameters
        ----------
        vaccine_peptide : VaccinePeptide
          The given peptide to convert to display form

        transcript_name : str
            RNA transcript name (should match that displayed in effect section)
        """
        mutant_protein_fragment = vaccine_peptide.mutant_protein_fragment
        if mutant_protein_fragment is None:
            antigen = vaccine_peptide.antigen
            targetable_span = antigen.targetable_span()
            return OrderedDict([
                ('Transcript name', transcript_name),
                ('Length', len(antigen.amino_acids)),
                ('Target epitope score', _sanitize(
                    vaccine_peptide.target_epitope_score)),
                ('Combined score', _sanitize(vaccine_peptide.combined_score)),
                ('Targetable amino acids', sum(
                    interval.end - interval.start
                    for interval in antigen.targetable_mask.intervals)),
                ('Targetable distance from edge', min(
                    targetable_span.start,
                    len(antigen.amino_acids) - targetable_span.end)),
            ])
        amino_acids = mutant_protein_fragment.amino_acids
        peptide_data = OrderedDict([
            ('Transcript name', transcript_name),
            ('Length', len(amino_acids)),
            ('Expression score', _sanitize(vaccine_peptide.expression_score)),
            ('Mutant epitope score', _sanitize(vaccine_peptide.target_epitope_score)),
            ('Combined score', _sanitize(vaccine_peptide.combined_score)),
            ('Max coding sequence coverage',
                mutant_protein_fragment.n_alt_reads_supporting_protein_sequence),
            ('Mutant amino acids', mutant_protein_fragment.n_mutant_amino_acids),
            ('Mutation distance from edge',
                mutant_protein_fragment.mutation_distance_from_edge),
        ])
        return peptide_data

    def _manufacturability_data(self, vaccine_peptide):
        """
        Returns an OrderedDict with manufacturability data for the given peptide.
        """
        scores = vaccine_peptide.manufacturability_scores
        manufacturability_data = OrderedDict([
            ('C-terminal 7mer GRAVY score', _sanitize(scores.cterm_7mer_gravy_score)),
            ('Max 7mer GRAVY score', _sanitize(scores.max_7mer_gravy_score)),
            ('N-terminal Glutamine, Glutamic Acid, or Cysteine',
                int(scores.difficult_n_terminal_residue)),
            ('C-terminal Cysteine', int(scores.c_terminal_cysteine)),
            ('C-terminal Proline', int(scores.c_terminal_proline)),
            ('Total number of Cysteine residues', scores.cysteine_count),
            ('N-terminal Asparagine', int(scores.n_terminal_asparagine)),
            ('Number of Aspartate-Proline bonds', scores.aspartate_proline_bond_count),
        ])
        return manufacturability_data

    def _processing_prediction_for(self, epitope, prediction):
        """Look up the ProcessingPrediction for this epitope+prediction
        by ``(peptide, source, peptide_offset, predictor_name)``. Returns ``None`` when
        no record exists (annotation pass didn't run, or this
        prediction had no usable source sequence).

        Predictor name is currently always
        :data:`vaxrank.processing.PEPSICKLE_PREDICTOR_NAME`; when a
        second per-position cleavage predictor (NetChop, PAProC, …)
        lands, this method becomes the swap point — read the
        predictor name from a config knob and fall back as needed.
        """
        if not self.processing_predictions_by_key:
            return None
        peptide = epitope.sequence or ''
        source = epitope.source_sequence or ''
        if not peptide or not source:
            return None
        offset = resolve_peptide_offset(source, peptide, epitope)
        if offset is None:
            return None
        key = (peptide, source, offset, PEPSICKLE_PREDICTOR_NAME)
        return self.processing_predictions_by_key.get(key)

    def epitope_data(self, epitope, prediction, include_processing=False,
                     include_additional_prediction_axes=False, allele=None,
                     include_comparison=False, include_immunogenicity=False,
                     include_wt_immunogenicity=False, include_foreignness=False,
                     include_wt_foreignness=False, include_stability=False):
        """Returns an OrderedDict with epitope data for one
        (CandidateEpitope, mutant Prediction) row.

        One mutant ``CandidateEpitope`` carries N per-allele × per-predictor
        ``mhctools.Prediction`` records. The report keeps one row per explicit
        :func:`epitope_report_row_inputs` result, using affinity as the
        preferred anchor and presentation or processing when affinity is
        absent.

        ``allele`` defaults to ``prediction.allele``. Report rows anchored by
        canonical allele-independent processing evidence pass an explicitly
        retained patient allele here.

        ``include_processing``: when True, always emit the three
        proteasomal-cleavage credibility columns
        (``Processing: C-term`` / ``Processing: max internal`` /
        ``Processing: combined``), using ``'—'`` as the placeholder
        for predictions that weren't annotated. The caller decides
        per-list (per-VaccinePeptide) whether *any* prediction in
        the list has a ProcessingPrediction; if so, every row gets
        the columns so the rendered table has consistent headers
        and column widths.

        When False (default), the legacy 7-column dict is returned
        unchanged — reports that don't run pepsickle keep their
        original shape.

        Processing scores come from
        ``self.processing_predictions_by_key`` (built by
        :func:`vaxrank.processing.annotate_processing`), looked up
        by ``(peptide, source, peptide_offset, predictor_name)``. Pre-2.23 these
        lived as ``pepsickle_*`` attributes on the flat record
        itself; the join is the new contract (#272).

        ``include_additional_prediction_axes`` appends presentation
        score/percentile and integrated antigen-processing score leaves
        from the same predictor/version. Missing axes render as ``'—'``
        so mixed-predictor tables retain consistent columns.
        """
        row_allele = cells.text(prediction.allele if allele is None else allele)
        reference_values = reference_affinity_values(
            epitope, row_allele, prediction.predictor_name, prediction.predictor_version)
        wt_ic50_str = ('Conflicting predictions' if len(reference_values) > 1 else
                      _format_ic50(next(iter(reference_values), None)))
        ic50_str = _format_ic50(prediction.value)
        wt_peptide_sequence = (
            epitope.reference_comparator.sequence if epitope.reference_comparator is not None else '')
        epitope_data = OrderedDict([
            ('Sequence', epitope.sequence),
            # ``Predictor`` names which MHC affinity tool produced
            # ``IC50`` / ``Score`` / ``WT IC50`` for this row —
            # mhcflurry / netmhcpan / mhcflurry-presentation / etc.
            # Pipeline runs are usually single-predictor; LENS files
            # are sometimes multi-predictor (e.g. mhcflurry +
            # netmhcpan), so making the source explicit per row is
            # the only honest answer.
            ('Predictor', prediction.predictor_name or '—'),
            ('IC50', ic50_str),
            # ``Score`` is the per-allele DSL score for this epitope
            # as computed at predict time by the configured
            # ``EpitopeConfig.score_expr`` (default: logistic of
            # IC50, range [0, 1]; higher = stronger). Read directly
            # from ``epitope.per_allele_scores`` — the single source
            # of truth — rather than recomputing from the raw IC50.
            ('Score',
                finite_prediction_value(cells.number(epitope.per_allele_scores.get(row_allele)))
                if row_allele else None),
            ('Allele', _format_report_allele(row_allele)),
            ('WT sequence', wt_peptide_sequence),
            ('WT IC50', wt_ic50_str),
        ])
        if include_comparison or epitope.comparison_evidence is not None:
            evidence = epitope.comparison_evidence
            epitope_data['Comparison reference'] = ('Patient background (' + evidence['baseline_policy'] + ')'
                if evidence else 'Annotation / supplied WT')
            epitope_data['Comparison sequence'] = epitope_data.pop('WT sequence')
            epitope_data['Comparison IC50'] = epitope_data.pop('WT IC50')
            epitope_data['Comparison state'] = (evidence['comparison'] if evidence else
                'recorded' if epitope.reference_comparator is not None else 'unavailable')
            epitope_data['Comparison prediction state'] = (
                evidence.get('prediction_state', '').replace('_', ' ') if evidence else '')
        if include_additional_prediction_axes:
            presentation = None
            sibling_presentation = None
            antigen_processing = None
            for related in epitope.predictions_flat():
                same_model = (
                    related.predictor_name == prediction.predictor_name
                    and related.predictor_version == prediction.predictor_version
                )
                if (
                    related.kind == 'pMHC_presentation'
                    and related.allele == row_allele
                ):
                    if same_model:
                        presentation = related
                    elif sibling_presentation is None:
                        sibling_presentation = related
                elif (
                    same_model
                    and related.kind == 'antigen_processing'
                    and not related.allele
                ):
                    antigen_processing = related
            if presentation is None:
                presentation = sibling_presentation
            epitope_data['Presentation score'] = (
                '%.3f' % presentation.score
                if (
                    presentation is not None
                    and presentation.score is not None
                    and math.isfinite(presentation.score)
                ) else '—')
            epitope_data['Presentation %ile'] = (
                '%.3f' % presentation.percentile_rank
                if (
                    presentation is not None
                    and presentation.percentile_rank is not None
                    and math.isfinite(presentation.percentile_rank)
                ) else '—')
            epitope_data['Integrated processing score'] = (
                '%.3f' % antigen_processing.score
                if (
                    antigen_processing is not None
                    and antigen_processing.score is not None
                    and math.isfinite(antigen_processing.score)
                ) else '—')
        if include_stability:
            epitope_data['Stability'] = format_supplementary_prediction_summary(
                epitope, 'pMHC_stability', row_allele)
        if include_immunogenicity:
            epitope_data['Immunogenicity'] = format_supplementary_prediction_summary(
                epitope, 'immunogenicity', row_allele)
        if include_wt_immunogenicity:
            epitope_data['WT immunogenicity'] = format_supplementary_prediction_summary(
                epitope.reference_comparator, 'immunogenicity', row_allele)
        if include_foreignness:
            epitope_data['Foreignness'] = format_supplementary_prediction_summary(
                epitope, 'foreignness', row_allele)
        if include_wt_foreignness:
            epitope_data['WT foreignness'] = format_supplementary_prediction_summary(
                epitope.reference_comparator, 'foreignness', row_allele)
        if include_processing:
            # Column headers are predictor-agnostic ("Processing: …")
            # so a future per-position predictor (NetChop, PAProC)
            # can render through the same table without renaming.
            # The active predictor is named in the patient-info
            # header (``Processing predictor: pepsickle``) so the
            # reader can trace which model produced the values.
            pp = self._processing_prediction_for(epitope, prediction)
            if pp is None:
                c_term = max_int = proc = None
            else:
                c_term = pp.c_term_cleavage_prob
                max_int = pp.max_internal_cut_prob
                proc = pp.processing_score
            epitope_data['Processing: C-term'] = (
                'sequence endpoint' if pp is not None and pp.c_boundary_status == 'sequence_endpoint'
                else ('%.2f' % c_term if c_term is not None else '—'))
            epitope_data['Processing: max internal'] = (
                '%.2f' % max_int if max_int is not None else '—')
            epitope_data['Processing: combined'] = (
                '%.2f' % proc if proc is not None else '—')
        return epitope_data

    def _query_cancer_hotspots(self, predicted_effect, gene_name):
        """
        Check if variant is a known cancer hotspot and return link if so.

        Uses bundled cancer hotspots data from Chang et al. 2016/2017.
        Returns ``None`` when ``predicted_effect`` is None (no
        transcript context — common on external-input paths).
        """
        if predicted_effect is None:
            return None
        amino_acids = predicted_effect.short_description
        hotspot_url = get_hotspot_url(gene_name, amino_acids)
        if hotspot_url:
            logger.info("Cancer hotspot found: %s %s -> %s", gene_name, amino_acids, hotspot_url)
        return hotspot_url

    def _databases(self, variant, predicted_effect, gene_name):
        databases = {}
        hotspot_link = self._query_cancer_hotspots(predicted_effect, gene_name)
        if hotspot_link:
            databases['Cancer Hotspots'] = hotspot_link
        return databases

    @staticmethod
    def _candidate_ranking_highlights(top, *, source_evidence=None, protein_context=None, captured_ms=None):
        """Compact per-candidate ranking evidence for the executive ranking table."""
        from .antigen_biology import _format_excluded_title, _interval_aa_count
        from .antigen_origin import biology_origin
        from .coding_context import isovar_candidates
        from .ms_report import summarize_window_ms
        from .normal_observations import (
            STATE_OBSERVED_ALT,
            STATE_ZERO_ALT_ADEQUATE,
            summarize_normal_assessment,
        )

        target_eps = list(getattr(top, 'target_epitopes', ()) or ())
        epitope_count = len(target_eps)
        ms_supported = any((getattr(e, 'ms_increment', 0.0) or 0.0) > 0 for e in target_eps)
        ms_summary = summarize_window_ms(target_eps, captured_ms or {})
        top_epitope = ''
        if target_eps:
            best = max(target_eps, key=lambda e: float(getattr(e, 'epitope_score', 0.0) or 0.0))
            allele = ''
            per_allele = getattr(best, 'per_allele_scores', None) or {}
            if per_allele:
                allele = max(per_allele.items(), key=lambda kv: float(kv[1] or 0.0))[0]
            metric = ''
            preds = list(best.predictions_flat()) if hasattr(best, 'predictions_flat') else []
            if not allele and preds:
                allele = getattr(preds[0], 'allele', '') or ''
            aff = [p for p in preds if p.kind == 'pMHC_affinity' and (not allele or p.allele == allele)
                   and p.value is not None]
            pres = [p for p in preds if p.kind == 'pMHC_presentation' and (not allele or p.allele == allele)
                    and p.percentile_rank is not None]
            if aff:
                metric = '%.1f nM' % min(float(p.value) for p in aff)
            elif pres:
                metric = 'rank %.3g%%' % min(float(p.percentile_rank) for p in pres)
            parts = [best.sequence]
            if allele:
                parts.append(allele)
            top_epitope = ' · '.join(parts) + (f' ({metric})' if metric else '')

        rna_parts = []
        rna_support = getattr(top.antigen, 'rna_support', ()) or ()
        if rna_support:
            ev = rna_support[0]
            vals = ev.measurement.get('values', {})
            sample_id = ev.measurement.get('sample_id') or ''
            if vals.get('fragments') is not None:
                text = '%d frags' % int(vals['fragments'])
            elif vals.get('reads') is not None:
                text = '%d reads' % int(vals['reads'])
            else:
                text = ''
            if text:
                rna_parts.append(f'{text} ({sample_id})' if sample_id else text)
        elif getattr(top, 'mutant_protein_fragment', None) is not None:
            frag = top.mutant_protein_fragment
            proxy_code = getattr(frag, 'proxy_expression_cancer_code', '') or ''
            proxy_tpm = getattr(frag, 'proxy_expression_tpm', None)
            if getattr(frag, 'n_alt_fragments', None) is not None and int(frag.n_alt_fragments) > 0:
                rna_parts.append('%d alt frags' % int(frag.n_alt_fragments))
            elif getattr(frag, 'n_alt_reads', None) is not None and int(frag.n_alt_reads) > 0:
                rna_parts.append('%d alt reads' % int(frag.n_alt_reads))
            elif proxy_code and proxy_tpm is not None:
                proxy_gene = getattr(frag, 'proxy_expression_gene_name', '') or ''
                gene_tag = (
                    ' [%s]' % proxy_gene
                    if proxy_gene and proxy_gene != (getattr(frag, 'gene_name', '') or '')
                    else ''
                )
                if proxy_code == 'patient_bulk_rna':
                    rna_parts.append('Bulk RNA%s: %.1f TPM (DNA-only locus)' % (gene_tag, float(proxy_tpm)))
                else:
                    rna_parts.append('Proxy %s%s: %.1f TPM (OncoRef)' % (proxy_code, gene_tag, float(proxy_tpm)))
            elif getattr(frag, 'n_alt_fragments', None) is not None:
                rna_parts.append('%d alt frags' % int(frag.n_alt_fragments))
            elif getattr(frag, 'n_alt_reads', None) is not None:
                rna_parts.append('%d alt reads' % int(frag.n_alt_reads))
        ts = getattr(top.antigen, 'tumor_specificity', None)
        if ts is not None:
            for rec in getattr(ts, 'evidence_records', ()) or ():
                if rec.numeric_value is not None and rec.unit and rec.evidence_kind == 'patient_expression':
                    rna_parts.append('%.1f %s' % (float(rec.numeric_value), rec.unit))
                    break

        normal_badge = ''
        normal_flag = ''
        normals = getattr(top.antigen, 'normal_observations', ()) or ()
        if normals and ts is not None:
            summary = summarize_normal_assessment(ts, normals)
            if (summary['normal_dna_state'] == STATE_OBSERVED_ALT
                    or summary['normal_rna_state'] == STATE_OBSERVED_ALT):
                normal_badge = 'Normal review'
                normal_flag = 'review'
            elif summary['normal_dna_state'] == STATE_ZERO_ALT_ADEQUATE:
                normal_badge = 'Normal DNA clean'
                normal_flag = 'clean'

        variant_label = ''
        if top.antigen.kind != 'CTA':
            frag = getattr(top, 'mutant_protein_fragment', None)
            if frag is not None and getattr(frag, 'variant', None) is not None:
                variant_label = compact_variant_label(frag.variant.short_description)
            else:
                candidates = isovar_candidates(top.antigen)
                identities = [value for key, value in top.antigen.source_metadata if key == 'isovar_evidence_id']
                ev_rec = (source_evidence or {}).get(identities[0], {}) if len(identities) == 1 else {}
                origin = biology_origin(top.antigen, result=ev_rec.get('isovar_result', {}),
                                        candidates=candidates, peptides=[top])
                if origin is not None and origin.variants:
                    v = origin.variants[0]
                    if v.contig and v.start is not None:
                        variant_label = '%s:%s %s→%s' % (
                            v.contig,
                            v.start,
                            compact_allele(v.ref) or '∅',
                            compact_allele(v.alt) or '∅',
                        )
                    elif v.sv_type:
                        variant_label = '%s:%s' % (v.variant_type, v.sv_type)

        ctx = protein_context or {}
        eff = effective_target_intervals(
            top.antigen,
            getattr(top, 'epitopes', ()) or (),
            extra_excluded=ctx.get('window_excluded_intervals', ()),
            extra_genes=ctx.get('window_excluded_genes', ()),
        )
        is_cta = top.antigen.kind == 'CTA'
        css_class = 'targetable' if is_cta else 'mutant'
        window_html = marked_sequence(
            top.amino_acids,
            eff['target'],
            css_class=css_class,
            excluded_intervals=eff['excluded'],
            excluded_title=_format_excluded_title(eff['excluded_genes']),
        )
        return dict(
            target_score=_sanitize(getattr(top, 'target_epitope_score', 0.0)),
            epitope_count=epitope_count,
            top_epitope=top_epitope,
            ms_supported=ms_supported,
            ms_summary=ms_summary,
            rna_summary=' · '.join(rna_parts),
            normal_badge=normal_badge,
            normal_flag=normal_flag,
            variant_label=variant_label,
            is_cta=is_cta,
            excluded_genes=eff['excluded_genes'],
            excluded_aa=_interval_aa_count(eff['excluded']),
            window_html=window_html,
        )

    def _ranked_candidates(self, *, protein_contexts=None):
        """Compact ranking with selection links and key per-candidate evidence."""
        from .assembly_antigens import emitted_antigens_for_candidate
        from .input_coverage import report_source_key
        from .longitudinal_observations import candidate_assessments
        protein_contexts = protein_contexts or {}
        products = [p for group in self.products.values() for p in group]
        if not products:
            unmapped_label = 'No products emitted'
        elif not any(p.antigen_sources for p in products):
            unmapped_label = 'Selection mappings unavailable'
        elif all(p.antigen_names and set(p.antigen_sources) == set(p.antigen_names) for p in products):
            unmapped_label = 'Not selected'
        else:
            unmapped_label = 'Selection mappings incomplete'
        rows = []
        for source, peptides in self.ranked_variants_with_vaccine_peptides:
            if not peptides:
                continue
            top = peptides[0]
            selected = {name for peptide in peptides for name, antigens in emitted_antigens_for_candidate(
                peptide.antigen, peptide.amino_acids, peptide.epitopes, products).items() if antigens}
            highlights = self._candidate_ranking_highlights(
                top, captured_ms=self.captured_ms,
                source_evidence=self.source_evidence,
                protein_context=protein_contexts.get(protein_context_key(top.antigen)),
            )
            assessments = candidate_assessments(
                (self.selection or {}).get('longitudinal_observations'), top.antigen, source)
            rows.append(dict(rank=len(rows) + 1, gene=top.antigen.display_gene_name,
                assay_badges=[f"{row['assay']} ({row['target_resolution']}): {_trajectory_label(row)}"
                             for row in assessments],
                source_key=report_source_key(source, top.antigen),
                identifier=(
                    top.antigen.source_identifier
                    or (source.short_description if isinstance(source, Variant) else top.antigen.display_identifier)
                ),
                kind=antigen_source_label(top.antigen, self.source_evidence), score=_sanitize(top.combined_score),
                window=top.amino_acids, window_count=len(peptides),
                products=', '.join(sorted(selected)) if selected else unmapped_label,
                selected_products=sorted(selected),
                selected=bool(selected),
                **highlights))
        return rows

    def _biological_candidates(self, *, protein_contexts=None):
        from .antigen_biology import antigen_biology
        from .input_coverage import report_source_key
        protein_contexts = protein_contexts or {}
        rows = []
        for source, peptides in self.ranked_variants_with_vaccine_peptides:
            if not peptides:
                continue
            row = antigen_biology(
                peptides[0].antigen,
                source_evidence=self.source_evidence,
                peptides=peptides[:1],
                protein_context=protein_contexts.get(protein_context_key(peptides[0].antigen)),
            )
            row['rank'] = len(rows) + 1
            row['source_key'] = report_source_key(source, peptides[0].antigen)
            rows.append(row)
        return rows

    def _product_data(self, *, protein_contexts=None):
        """Small template view of the products already written by the CLI."""
        from .antigen_biology import _format_excluded_title
        from .assembly_antigens import (
            _source_gene_label, group_source_proteins, source_matches_candidate, summarize_products,
        )
        from .input_coverage import report_source_key
        from .ms_report import emitted_ms_targets
        candidates = {}
        for source, peptides in self.ranked_variants_with_vaccine_peptides:
            for peptide in peptides:
                candidates.setdefault(peptide.antigen.source_identifier, []).append((source, peptide))

        def matching_candidates(source):
            return [(key, peptide) for key, peptide in candidates.get(source['source_identifier'], ())
                    if source_matches_candidate(source, peptide.antigen, peptide.amino_acids,
                        {e.prediction_group_source for e in peptide.epitopes},
                        {e.input_provenance.input_id for e in peptide.epitopes if e.input_provenance})]

        def source_label(source):
            if 'coding_contexts' in source:
                return origin_label(source['kind'], source.get('origin'), source['coding_contexts'], show_context=True)
            contexts = []
            applicable = False
            for _, peptide in matching_candidates(source):
                applicable |= ('isovar_family', 'variant_orfs') in peptide.antigen.source_metadata
                for context in coding_contexts(peptide.antigen, self.source_evidence):
                    if context not in contexts:
                        contexts.append(context)
            return origin_label(source['kind'], source.get('origin'), contexts, show_context=applicable)

        def summarize_shared_origins(antigen, sources):
            if len(sources) <= 1:
                return [], '', []
            raw_groups = antigen.get('source_protein_groups') or group_source_proteins(sources)
            protein_groups = []
            for group in raw_groups:
                members = [sources[idx] for idx in group['member_indices'] if idx < len(sources)]
                protein_groups.append(dict(
                    completeness=group['completeness'],
                    length_aa=group['length_aa'],
                    protein_sha256=group.get('protein_sha256'),
                    genes=', '.join(group['gene_names']) or 'unidentified',
                    transcripts=', '.join(group['transcript_ids']),
                    proteins=', '.join(group['protein_ids']),
                    member_count=len(group['member_indices']),
                    source_keys=list(dict.fromkeys(
                        report_source_key(key, cand.antigen)
                        for member in members
                        for key, cand in matching_candidates(member)
                    )),
                ))
            if protein_groups and all(g['completeness'] == 'complete' for g in protein_groups):
                if len(protein_groups) == 1:
                    protein_note = (
                        'Identical complete supplied source protein (%d aa) across recorded origins; '
                        'shared window or RNA/MS evidence alone does not establish patient proteoform translation.'
                        % protein_groups[0]['length_aa']
                    )
                else:
                    protein_note = (
                        '%d distinct complete source proteins share this window. '
                        'Complete protein identity is not established by this window.'
                        % len(protein_groups)
                    )
            else:
                protein_note = 'Complete protein identity is not established by this window.'

            shared_unions = []
            seen_union_ids = set()
            for source in sources:
                for _, cand in matching_candidates(source):
                    for rec in getattr(cand, 'shared_sequence_rna_support', ()) or ():
                        uid = rec.get('union_id')
                        if uid not in seen_union_ids:
                            seen_union_ids.add(uid)
                            vals = rec['values']
                            shared_unions.append(
                                '%s: %d reads, %d fragments (naive sum %d fragments; %s)'
                                % (
                                    '/'.join(rec['evidence_scope']),
                                    vals['reads'],
                                    vals['fragments'],
                                    vals['sum_of_source_fragments'],
                                    rec['evidence_set_id'],
                                )
                            )
            if shared_unions:
                protein_note += ' Within-library RNA union: ' + '; '.join(shared_unions) + '.'

            origin_summaries = []
            for index, source in enumerate(sources):
                matches = matching_candidates(source)
                peptide = matches[0][1] if matches else None
                protein_meta = source.get('source_protein') or {'completeness': 'unassessed'}
                completeness = protein_meta.get('completeness', 'unassessed')
                completeness_label = (
                    'complete (%d aa)' % protein_meta['length_aa']
                    if completeness == 'complete' and protein_meta.get('length_aa')
                    else completeness
                )
                score = (
                    _sanitize(peptide.combined_score) if peptide is not None
                    else _sanitize(source['combined_score']) if source.get('combined_score') is not None
                    else 'unavailable'
                )
                admission = peptide.antigen.tumor_specificity.status if peptide is not None else None
                evidence_parts = []
                if peptide is not None:
                    if peptide.antigen.rna_support:
                        for ev in peptide.antigen.rna_support:
                            scope_text = '/'.join(ev.measurement['evidence_scope'])
                            values = ev.measurement['values']
                            items = ['%d reads' % values['reads'], '%d fragments' % values['fragments']]
                            eff = (
                                values.get('effective_length_fragments')
                                if values.get('effective_length_fragments') is not None
                                else values.get('effective_length_reads')
                            )
                            if eff is not None:
                                items.append('effective length %.1f nt' % eff)
                            evidence_parts.append('%s (%s): %s' % (scope_text, ev.scope, ', '.join(items)))
                    elif peptide.mutant_protein_fragment is not None:
                        frag = peptide.mutant_protein_fragment
                        proxy_code = getattr(frag, 'proxy_expression_cancer_code', '') or ''
                        proxy_tpm = getattr(frag, 'proxy_expression_tpm', None)
                        items = ['%d alt reads' % frag.n_alt_reads]
                        if frag.n_alt_fragments is not None:
                            items.append('%d alt fragments' % frag.n_alt_fragments)
                        if proxy_code and proxy_tpm is not None:
                            if proxy_code == 'patient_bulk_rna':
                                items.append('Patient bulk RNA gene: %.1f TPM (DNA-only locus)' % float(proxy_tpm))
                            else:
                                items.append('Proxy %s cohort: %.1f TPM (OncoRef; not patient RNA)' % (
                                    proxy_code, float(proxy_tpm)))
                        evidence_parts.append(', '.join(items))
                    for rec in peptide.antigen.tumor_specificity.evidence_records:
                        if rec.numeric_value is not None and rec.unit:
                            prefix = (rec.sample_id + ': ') if rec.sample_id else ''
                            evidence_parts.append('%s%g %s' % (prefix, rec.numeric_value, rec.unit))
                identifiers = list(dict.fromkeys([
                    *source.get('protein_ids', ()),
                    *source.get('transcript_ids', ()),
                ]))
                origin_summaries.append(dict(
                    name=source['candidate_name'],
                    is_representative=bool(source.get('is_representative', index == 0)),
                    identifiers=', '.join(identifiers),
                    completeness=completeness_label,
                    score=score,
                    admission=admission,
                    evidence='; '.join(evidence_parts),
                    source_keys=list(dict.fromkeys(
                        report_source_key(key, cand.antigen) for key, cand in matches
                    )),
                ))
            return protein_groups, protein_note, origin_summaries

        groups = []
        for modality, products in self.products.items():
            rows = []
            for product in products:
                antigens = []
                highlights = product_sequence_highlights(
                    product, self.ranked_variants_with_vaccine_peptides,
                    protein_contexts=protein_contexts,
                )
                product_intervals = []
                product_excluded = []
                product_excluded_genes = set()
                all_cta = bool(product.antigens)
                for antigen_index, antigen in enumerate(product.antigens, 1):
                    sources = antigen.get('sources', ())
                    context_labels = list(dict.fromkeys(source_label(source) for source in sources))
                    gene_list = antigen.get('gene_names') or list(dict.fromkeys(
                        label for s in sources if (label := _source_gene_label(s))
                    ))
                    genes = ', '.join(gene_list)
                    protein_groups, protein_note, origin_summaries = summarize_shared_origins(antigen, sources)
                    normal_summary_lines = []
                    normal_summary_details = []
                    seen_normal_keys = set()
                    from .normal_observations import (
                        format_normal_product_summary,
                        summarize_normal_assessment,
                    )
                    for source in sources:
                        for _, cand in matching_candidates(source):
                            obs = getattr(cand.antigen, 'normal_observations', ()) or ()
                            if not obs:
                                continue
                            norm = summarize_normal_assessment(cand.antigen.tumor_specificity, obs)
                            nkey = json.dumps(norm, sort_keys=True)
                            if nkey in seen_normal_keys:
                                continue
                            seen_normal_keys.add(nkey)
                            formatted = format_normal_product_summary(norm)
                            normal_summary_lines.append(formatted['text_line'])
                            normal_summary_details.append(formatted)
                    info = highlights[antigen['name']]
                    intervals = info['target']
                    excluded = info['excluded']
                    excluded_genes = info['excluded_genes']
                    all_cta = all_cta and info['is_cta']
                    if intervals is not None:
                        product_intervals.extend((start + antigen['start_aa'], end + antigen['start_aa'])
                                                 for start, end in intervals)
                    if excluded:
                        product_excluded.extend((start + antigen['start_aa'], end + antigen['start_aa'])
                                                for start, end in excluded)
                        product_excluded_genes.update(excluded_genes)
                    css_class = 'targetable' if info['is_cta'] else 'mutant'
                    ms_targets = []
                    for source in sources:
                        for key, candidate in matching_candidates(source):
                            ms_targets.extend(emitted_ms_targets(
                                report_source_key(key, candidate.antigen), candidate, antigen['aa'], self.captured_ms))
                    from .vaccine_library import gene_names_from_antigen_names
                    parsed_name_genes = ', '.join(gene_names_from_antigen_names([antigen['name']]))
                    antigens.append(dict(name=antigen['name'], sequence=antigen['aa'], _ms_targets=ms_targets,
                        display_name=genes or 'Antigen %d' % antigen_index,
                        source_keys=list(dict.fromkeys(report_source_key(key, cand.antigen)
                            for source in sources for key, cand in matching_candidates(source))),
                        context_labels=context_labels,
                        candidate_contexts=len({s['candidate_sequence'] for s in sources}) if sources else None,
                        protein_groups=protein_groups,
                        protein_identity_note=protein_note,
                        origin_summaries=origin_summaries,
                        normal_summaries=normal_summary_lines,
                        normal_details=normal_summary_details,
                        representative=(dict(name=sources[0]['candidate_name'],
                            source_keys=list(dict.fromkeys(report_source_key(key, cand.antigen)
                                for key, cand in matching_candidates(sources[0])))) if sources else None),
                        sequence_html=marked_sequence(
                            antigen['aa'],
                            intervals or (),
                            css_class=css_class,
                            excluded_intervals=excluded,
                            excluded_title=_format_excluded_title(excluded_genes),
                        ),
                        target_coordinates_known=intervals is not None,
                        target_intervals=intervals,
                        excluded_intervals=excluded,
                        excluded_genes=excluded_genes,
                        start=antigen['start_aa'], end=antigen['end_aa'], length=len(antigen['aa']),
                        sources=len(sources) if 'sources' in antigen else None,
                        genes=genes if genes != parsed_name_genes else '',
                        transcripts=len({t for s in sources for t in s['transcript_ids']}) if 'sources' in antigen else None))
                prod_css = 'targetable' if (modality == 'peptide' and all_cta) else 'mutant'
                prod_excl_title = _format_excluded_title(sorted(product_excluded_genes))
                rows.append(dict(name=product.name, sequence=product.sequence, length=len(product.sequence),
                    sequence_html=(
                        marked_sequence(
                            product.sequence, product_intervals,
                            css_class=prod_css,
                            excluded_intervals=product_excluded,
                            excluded_title=prod_excl_title,
                        ) if modality == 'peptide' else None
                    ),
                    protein_html=(
                        marked_sequence(
                            product.cds_aa, product_intervals,
                            css_class=prod_css,
                            excluded_intervals=product_excluded,
                            excluded_title=prod_excl_title,
                        ) if modality == 'mrna' else None
                    ),
                    display_name=' / '.join(dict.fromkeys(str(a['display_name']) for a in antigens)) or product.name,
                    unit='aa' if modality == 'peptide' else 'nt',
                    protein=product.cds_aa if modality == 'mrna' else None,
                    sequence_qc=(
                        (product.elements.get('sequence_qc') or product.components.get('sequence_qc'))
                        if modality == 'mrna' else None
                    ),
                    pool=product.components.get('pool') if modality == 'peptide' else None,
                    antigens=antigens, antigen_names=product.antigen_names,
                    n_terminal_acetylation=product.components.get('n_terminal_acetylation'),
                    c_terminal_amidation=product.components.get('c_terminal_amidation'),
                    manufacturability={
                        k: _sanitize(v)
                        for k, v in product.manufacturability.items()
                        if not (isinstance(v, (list, tuple)) and len(v) == 0)
                    } if modality == 'peptide' else {}))
            pool_summary = None
            if modality == 'peptide':
                from .peptide_pools import summarize_peptide_pools
                pool_summary = summarize_peptide_pools(products)
            groups.append(dict(modality=modality, products=rows, counts=summarize_products(products),
                               files=self.product_files.get(modality, ()),
                               **({'pool_summary': pool_summary} if pool_summary else {})))
        return groups

    def compute_template_data(self):
        from .input_coverage import report_source_key
        patient_info = self._patient_info()

        # list ranked variants with their peptides
        variants = []
        num = 0
        detailed = self.ranked_variants_with_vaccine_peptides if self.candidate_details else ()
        for (variant, vaccine_peptides) in detailed:
            if len(vaccine_peptides) == 0:
                try:
                    gene_names = variant.gene_names
                except (AttributeError, ValueError):
                    gene_names = ["(unknown — invalid contig)"]
                source_description = (
                    getattr(variant, 'short_description', None)
                    or getattr(variant, 'display_identifier', None)
                    or str(variant))
                logger.info(
                    "Skipping gene(s) %s, source %s: no vaccine peptides",
                    gene_names, source_description)
                continue
            num += 1

            top_peptide = vaccine_peptides[0]
            mutant_protein_fragment = top_peptide.mutant_protein_fragment
            antigen = getattr(top_peptide, 'antigen', None)
            if isinstance(variant, Variant):
                variant_short_description = (
                    antigen.source_identifier
                    if antigen is not None and antigen.source_identifier
                    else variant.short_description
                )
                variant_data = self._variant_data(variant, top_peptide)
                predicted_effect = mutant_protein_fragment.predicted_effect()
                predicted_effect_outcomes = mutant_protein_fragment.predicted_effect(
                    outcome_selection=OUTCOME_SELECTION_MULTI_OUTCOME)
                effect_data = self.effect_data(
                    predicted_effect_outcomes,
                    selected_effect=predicted_effect)
                databases = self._databases(
                    variant, predicted_effect, mutant_protein_fragment.gene_name)
                transcript_name = (
                    predicted_effect.transcript_name
                    if predicted_effect is not None else '—')
                entity_label = 'Variant'
                effect_label = 'Predicted Effect'
            else:
                assert antigen is not None
                variant_short_description = antigen.display_identifier
                variant_data = self._antigen_data(top_peptide)
                effect_data = self._antigen_effect_data(antigen)
                databases = {}
                transcript_name = ', '.join(antigen.transcript_ids) or '—'
                entity_label = 'Antigen'
                effect_label = 'Source provenance'

            peptides = []
            for j, vaccine_peptide in enumerate(vaccine_peptides):
                if not vaccine_peptide.contains_target_epitopes():
                    logger.info('No epitopes for peptide: %s', vaccine_peptide)
                    continue

                header_display_data = self._peptide_header_display_data(vaccine_peptide, j)
                peptide_data = self._peptide_data(vaccine_peptide, transcript_name)
                manufacturability_data = self._manufacturability_data(vaccine_peptide)

                # Issue #249 / #272: processing-credibility columns
                # are added to every row in this VP's per-epitope
                # table iff *any* mutant epitope in the list has a
                # ProcessingPrediction in the map. Keeps the rendered
                # HTML/PDF/ASCII table headers consistent with the
                # rows even when some predictions failed annotation
                # (per-source pepsickle errors are graceful, so
                # mixed annotated/unannotated lists are possible).
                #
                # Pepsickle keys off (peptide, source) — independent
                # of allele — so we look up once per CandidateEpitope using
                # the first available leaf Prediction as a probe.
                def _has_processing(e):
                    for p in e.predictions_flat():
                        if self._processing_prediction_for(e, p) is not None:
                            return True
                    return False

                any_processing = any(
                    _has_processing(e)
                    for e in vaccine_peptide.target_epitopes)
                any_additional_prediction_axes = any(
                    prediction.kind in {
                        'pMHC_presentation', 'antigen_processing'}
                    for epitope in vaccine_peptide.target_epitopes
                    for prediction in epitope.predictions_flat())
                any_stability = any(
                    prediction.kind == 'pMHC_stability'
                    for epitope in vaccine_peptide.target_epitopes
                    for prediction in epitope.predictions_flat())
                any_immunogenicity = any(
                    prediction.kind == 'immunogenicity'
                    for epitope in vaccine_peptide.target_epitopes
                    for prediction in epitope.predictions_flat())
                any_wt_immunogenicity = any(
                    prediction.kind == 'immunogenicity'
                    for epitope in vaccine_peptide.target_epitopes
                    if epitope.reference_comparator is not None
                    for prediction in epitope.reference_comparator.predictions_flat())
                any_foreignness = any(
                    prediction.kind == 'foreignness'
                    for epitope in vaccine_peptide.target_epitopes
                    for prediction in epitope.predictions_flat())
                any_wt_foreignness = any(
                    prediction.kind == 'foreignness'
                    for epitope in vaccine_peptide.target_epitopes
                    if epitope.reference_comparator is not None
                    for prediction in epitope.reference_comparator.predictions_flat())

                epitopes = []
                any_patient_comparison = any(e.comparison_evidence is not None
                                             for e in vaccine_peptide.target_epitopes)
                epitope_displays = []
                wt_epitopes = []
                # One row per explicit report input. Affinity remains the
                # preferred anchor; presentation-only and processing-only
                # candidates still render rather than disappearing.
                for e in vaccine_peptide.target_epitopes:
                    for row_input in epitope_report_row_inputs(e):
                        row = self.epitope_data(
                            e, row_input.prediction,
                            include_processing=any_processing,
                            include_additional_prediction_axes=(
                                any_additional_prediction_axes),
                            allele=row_input.allele,
                            include_comparison=any_patient_comparison,
                            include_immunogenicity=any_immunogenicity,
                            include_wt_immunogenicity=any_wt_immunogenicity,
                            include_foreignness=any_foreignness,
                            include_wt_foreignness=any_wt_foreignness,
                            include_stability=any_stability)
                        epitopes.append(row)
                        epitope_displays.append(epitope_display(
                            e, vaccine_peptide.antigen, row, row_input.prediction))

                for e in vaccine_peptide.self_epitopes:
                    for p in e.predictions_flat():
                        if p.kind != 'pMHC_affinity':
                            continue
                        epitope_data = self.epitope_data(e, p)
                        key_list = ['Allele', 'IC50', 'Sequence']
                        wt_epitopes.append(
                            {key: epitope_data[key] for key in key_list})

                display_rows = [{key: display_epitope_value(value)
                                 for key, value in row.items()} for row in epitopes]
                ascii_epitopes = _format_fixed_width_table(display_rows)

                ascii_wt_epitopes = (
                    _format_fixed_width_table(wt_epitopes)
                    if len(wt_epitopes) > 0 else None
                )
                peptide_dict = {
                    'header_display_data': header_display_data,
                    'peptide_data': peptide_data,
                    'manufacturability_data': manufacturability_data,
                    'epitopes': epitopes,
                    'epitope_displays': epitope_displays,
                    'ascii_epitopes': ascii_epitopes,
                    'wt_epitopes': wt_epitopes,
                    'ascii_wt_epitopes': ascii_wt_epitopes,
                }
                processing = [
                    self._processing_prediction_for(e, prediction)
                    for e in vaccine_peptide.epitopes for prediction in e.predictions_flat()]
                peptide_dict['_evidence_key'] = window_evidence_key(vaccine_peptide, processing)
                peptide_dict['_prediction_key'] = prediction_table_key(vaccine_peptide, processing)
                peptide_dict['_measurement_key'] = window_measurements_key(vaccine_peptide)
                peptide_dict['contexts'] = window_contexts(vaccine_peptide)
                peptides.append(peptide_dict)

            # if there are no peptides for this variant, exclude from report
            if len(peptides) == 0:
                logger.info('No peptides for variant: %s', variant)
                continue

            variant_dict = {
                'num': num,
                'short_description': variant_short_description,
                'entity_label': entity_label,
                'effect_label': effect_label,
                'variant_data': variant_data,
                'effect_data': effect_data,
                'peptides': peptides,
                'databases': databases,
                'source_id': 'S%d' % num,
                'source_key': report_source_key(variant, antigen),
                '_evidence_key': source_evidence_key(antigen),
                'prediction_origins': prediction_origins(vaccine_peptides),
            }
            variant_dict['admission_note'] = ADMISSION_NOTE if entity_label == 'Antigen' else ''
            from .antigen_report import (
                normal_observation_sections,
                patient_background_sections,
                shared_sequence_rna_sections,
            )
            variant_dict['source_evidence_sections'] = (
                antigen_evidence_sections(antigen, self.source_evidence)
                if entity_label == 'Antigen'
                else rna_support_sections(antigen) + normal_observation_sections(antigen)
            )
            variant_dict['source_evidence_sections'] += shared_sequence_rna_sections(vaccine_peptides)
            variant_dict['source_evidence_sections'] += patient_background_sections(
                vaccine_peptides, self.source_evidence)
            variants.append(variant_dict)

        # add package metadata to the report
        package_versions = {}
        for name in ['vaxrank', 'isovar', 'mhctools', 'varcode', 'pyensembl']:
            module = import_module(name)
            version = getattr(module, '__version__')
            package_versions[name] = version

        from .antigen_biology import resolve_cta_protein_contexts
        from .assembly_antigens import emitted_antigens_for_candidate
        all_products = [p for group in self.products.values() for p in group]
        cta_include_keys = set()
        for _, peptides in self.ranked_variants_with_vaccine_peptides:
            if not peptides:
                continue
            if peptides[0].antigen.kind == 'CTA':
                cta_include_keys.add(protein_context_key(peptides[0].antigen))
            for peptide in peptides:
                if peptide.antigen.kind == 'CTA' and any(
                    emitted_antigens_for_candidate(
                        peptide.antigen, peptide.amino_acids, peptide.epitopes, all_products
                    ).values()
                ):
                    cta_include_keys.add(protein_context_key(peptide.antigen))
        protein_contexts = resolve_cta_protein_contexts(
            self.ranked_variants_with_vaccine_peptides,
            self.source_evidence,
            include_keys=cta_include_keys,
        )

        self.template_data.update({
            'patient_info': patient_info,
            'biological_candidates': self._biological_candidates(protein_contexts=protein_contexts),
            'cta_targeting_summary': [value for value in self.source_evidence.values()
                if value.get('schema') == 'vaxrank.cta_targeting_summary.v1'],
            'patient_summary': {key: value for key, value in patient_info.items()
                                if key in {
                                    'Patient ID', 'Vaccine type', 'MHC alleles',
                                    'Expression source',
                                    'Expression source (cohort proxy, not patient RNA)',
                                }},
            'prediction_models': model_inventory(self.ranked_variants_with_vaccine_peptides,
                self.processing_predictions_by_key, self.processing_enabled),
            'variants': variants,
            'package_versions': package_versions,
            'ranked_candidates': self._ranked_candidates(protein_contexts=protein_contexts),
            'product_groups': self._product_data(protein_contexts=protein_contexts),
            'candidate_details': self.candidate_details,
        })
        from .input_coverage import coverage_view
        self.template_data['input_coverage'] = coverage_view(
            getattr(self.patient_info, 'input_coverage', None), self.source_evidence,
            self.template_data['ranked_candidates'], self.products)
        from .longitudinal_support import build_longitudinal_support_view
        longitudinal = build_longitudinal_support_view(
            self.ranked_variants_with_vaccine_peptides,
            self.products,
            self.selection,
            self.patient_info,
        )
        self.template_data['longitudinal_support'] = longitudinal
        self.template_data['longitudinal_selection'] = self.selection.get('longitudinal_selection')
        self.template_data['assay_observations'] = (
            _assay_observations_view(self.selection)
        )
        from .tumor_single_cell import build_tumor_single_cell_view
        self.template_data['tumor_single_cell'] = build_tumor_single_cell_view(
            (self.selection or {}).get('tumor_single_cell')
        )
        self.template_data['mhc_allele_status'] = self.mhc_allele_status
        self.template_data['clonality_summary'] = build_clonality_report_view(
            self.selection,
            ranked_variants=self.ranked_variants_with_vaccine_peptides,
        )
        self.template_data['tumor_board_dossier'] = self.tumor_board_dossier
        self.template_data['tumor_board_overrides_audit'] = self.tumor_board_overrides_audit
        self.template_data['interactive_review_html'] = self.interactive_review_html
        ranked_rows = self.template_data['ranked_candidates']
        selected_keys = {r['source_key'] for r in ranked_rows if r.get('selected_products')}
        self.template_data['has_selected_candidates'] = bool(selected_keys)
        longitudinal_by_key = {}
        longitudinal_by_key_window = {}
        if longitudinal:
            for lrow in longitudinal.get('rows', ()):
                lwin = lrow.get('window') or ''
                for key in lrow.get('source_keys', ()):
                    longitudinal_by_key.setdefault(key, lrow)
                    if lwin:
                        longitudinal_by_key_window.setdefault((key, lwin), lrow)
        for rrow in ranked_rows:
            lrow = (
                longitudinal_by_key_window.get((rrow['source_key'], rrow.get('window') or ''))
                or longitudinal_by_key.get(rrow['source_key'])
            )
            rrow['qualifying_timepoints'] = (
                list(lrow.get('qualifying_timepoints') or ()) if lrow else []
            )
            rrow['qualified_only_earlier'] = bool(lrow.get('qualified_only_earlier')) if lrow else False
            rrow['below_threshold_at_latest'] = bool(lrow.get('below_threshold_at_latest')) if lrow else False
            rrow['latest_timepoint'] = longitudinal.get('latest_timepoint') if longitudinal else None
            rrow['latest_timepoint_state'] = lrow.get('latest_timepoint_state') if lrow else None
            rrow['last_qualified_timepoint'] = lrow.get('last_qualified_timepoint') if lrow else None
            rrow['latest_unmeasured'] = bool(lrow.get('latest_unmeasured')) if lrow else False
            rrow['alternative_window_at_latest'] = bool(lrow.get('alternative_window_at_latest')) if lrow else False
            rrow['longitudinal_badge'] = (lrow.get('longitudinal_badge') or '') if lrow else ''
            rrow['longitudinal_badge_class'] = (lrow.get('longitudinal_badge_class') or '') if lrow else ''
            rrow['longitudinal_headline'] = (lrow.get('longitudinal_headline') or '') if lrow else ''
        for brow in self.template_data['biological_candidates']:
            brow['selected'] = brow.get('source_key') in selected_keys
        has_cta = any(r.get('is_cta') for r in ranked_rows)
        non_cta_rows = [r for r in ranked_rows if not r.get('is_cta')]
        if has_cta and non_cta_rows:
            selected_non_cta = [r for r in non_cta_rows if r.get('selected')]
            unselected_non_cta = [r for r in non_cta_rows if not r.get('selected')]
            extra_slots = max(0, 10 - len(selected_non_cta))
            top_somatic = sorted(
                selected_non_cta + unselected_non_cta[:extra_slots],
                key=lambda r: r['rank'],
            )
        else:
            top_somatic = []
        self.template_data['top_somatic_candidates'] = top_somatic
        self.template_data['total_somatic_candidates'] = len(non_cta_rows)
        modality_summary = [
            '%d %s construct%s' % (
                g['counts']['constructs'], g['modality'], '' if g['counts']['constructs'] == 1 else 's'
            )
            for g in self.template_data['product_groups'] if g['counts']['constructs']
        ]
        supplied_families = [
            f['name'] for f in self.template_data['input_coverage']['families']
            if f['status'] == 'Supplied' and (f['records'] or f['ranked'] or f['represented'])
        ]
        self.template_data['design_overview'] = dict(
            n_ranked=len(ranked_rows),
            n_selected=len(selected_keys),
            modalities=modality_summary,
            families=supplied_families,
        )
        from .reference_coverage import coverage_view as host_coverage_view
        self.template_data['host_coverage'] = host_coverage_view(
            self.host_reference.coverage if self.host_reference is not None else None)
        from .prediction_policy import prediction_summary
        self.template_data['prediction_configuration'] = prediction_summary(self.prediction_configuration)
        group_report_evidence(self.template_data)
        from .report_selection import selection_policy_view, score_calculations, attach_selection_decisions
        self.template_data['selection_policy'] = selection_policy_view(self.selection)
        self.template_data['score_calculations'] = score_calculations(
            self.ranked_variants_with_vaccine_peptides, self.template_data['ranked_candidates'])
        attach_selection_decisions(self.template_data, self.selection,
                                   self.ranked_variants_with_vaccine_peptides, self.products)
        from .ms_report import build_ms_report_summary
        self.template_data['ms_report'] = build_ms_report_summary(
            self.ranked_variants_with_vaccine_peptides, self.template_data['product_groups'], self.captured_ms)
        return self.template_data


def _trajectory_label(row):
    if row['trajectory'] == 'prior_sites_unassessed':
        return 'Below threshold at sampled site. Earlier positive site unresolved.'
    if row['trajectory'] == 'lost_in_latest':
        return 'Below threshold at previously positive sites'
    return row['trajectory'].replace('_', ' ').capitalize()


def _assay_observations_view(selection):
    report = (selection or {}).get('longitudinal_observations') or {}
    summary = report.get('summary') or {}
    rows = []
    for series in summary.get('targets', {}).values():
        for assessment in series:
            visits = []
            notes = set()
            for visit in assessment['timepoints']:
                visits.append(
                    f"{visit['timepoint'] or 'Unknown visit'}: {visit['regions_positive']}/"
                    f"{visit['regions_adequately_assessed']} positive, {visit['regions_unassessed']} "
                    f"unassessed, {visit['regions_discordant']} discordant")
                for region in visit['regions']:
                    if region['libraries']:
                        site = region['region_key'] or 'unknown site'
                        value = f" ({region['value']:.3g} {assessment['unit']})" if region['value'] is not None else ''
                        visits[-1] += f", {site}: {region['state'].replace('_', ' ')}{value}"
                    for library in region['libraries']:
                        for index in library['observations']:
                            notes.update(report['observations'][index]['uncertainty_notes'])
            if assessment.get('threshold') is not None:
                notes.add(f"Detection threshold {assessment['threshold']:.3g} {assessment['unit']}")
            if assessment['geographic_sampling_changed']:
                notes.add('Sampled regions changed between visits')
            if assessment.get('unresolved_positive_regions'):
                notes.add('Earlier positive sites awaiting reassessment: ' + ', '.join(
                    r or 'unknown site' for r in assessment['unresolved_positive_regions']))
            if assessment['presence_only_ccf_unknown']:
                notes.add('Alternate reads observed with unknown CCF')
            rows.append(dict(assessment, visits=visits, notes=sorted(notes),
                             trajectory_label=_trajectory_label(assessment)))
    return dict(rows=rows, ordered_timepoints=summary['ordered_timepoints']) if rows else None


DEFAULT_MAX_CLONALITY_REPORT_ROWS = 500
DEFAULT_MAX_CLONALITY_ISSUE_VARIANTS = 25


def lookup_clonality_record(records, *, antigen_id=None, variant=None, gene_name=None):
    """Look up a serialized clonality record without deserializing the whole cohort.

    Parameters
    ----------
    records : dict
        Mapping from canonical clonality identifier to serialized record dict.
    antigen_id : str, optional
        Candidate antigen or variant identifier.
    variant : object, optional
        Variant-like object exposing ``contig``, ``start``, ``ref``, ``alt``,
        and/or ``short_description``.
    gene_name : str, optional
        Fallback gene symbol.

    Returns
    -------
    tuple[str or None, dict or None]
        Matched ``(record_key, record_dict)`` pair, or ``(None, None)``.
    """
    from .clonality import normalize_contig

    candidates = []
    if antigen_id:
        candidates.append(str(antigen_id))
    if variant is not None:
        contig = getattr(variant, 'contig', None)
        start = getattr(variant, 'start', None)
        ref = getattr(variant, 'ref', None)
        alt = getattr(variant, 'alt', None)
        if contig and start is not None and ref is not None and alt is not None:
            norm_contig = normalize_contig(contig)
            candidates.append(f'{norm_contig}:{int(start)}:{str(ref).upper()}:{str(alt).upper()}')
            candidates.append(f'{contig}:{start}:{ref}:{alt}')
            candidates.append(f'chr{norm_contig}:{start}:{ref}:{alt}')
        short = getattr(variant, 'short_description', None)
        if short:
            candidates.append(str(short))
    if gene_name:
        candidates.append(str(gene_name))
        candidates.append(str(gene_name).upper())
    for key in candidates:
        rec = records.get(key)
        if isinstance(rec, dict):
            return key, rec
    return None, None


def summarize_clonality_cohort(records, fallback_entries=()):
    """Compute status and cluster counts across the full loaded clonality cohort.

    Parameters
    ----------
    records : dict
        Full cohort mapping from antigen/variant ID to serialized clonality record.
    fallback_entries : iterable of tuple, optional
        Fallback ``(antigen_id, record_dict)`` pairs used when ``records`` is empty.

    Returns
    -------
    tuple[dict[str, int], dict[str, int]]
        ``(status_counts, cluster_counts)`` sorted by key.
    """
    status_counts = {}
    cluster_counts = {}
    iterable = records.values() if records else (rec for _aid, rec in fallback_entries)
    for rec in iterable:
        if not isinstance(rec, dict):
            continue
        status = str(rec.get('clonality_status') or 'unassessed')
        status_counts[status] = status_counts.get(status, 0) + 1
        genomic = rec.get('genomic') or {}
        cluster_id = genomic.get('cluster_id')
        if cluster_id is None:
            for caller in genomic.get('callers') or ():
                if isinstance(caller, dict) and caller.get('cluster_id') is not None:
                    cluster_id = caller.get('cluster_id')
                    break
        if cluster_id is not None and str(cluster_id).strip():
            cid = str(cluster_id).strip()
            cluster_counts[cid] = cluster_counts.get(cid, 0) + 1
    return dict(sorted(status_counts.items())), dict(sorted(cluster_counts.items()))


def build_clonality_report_view(
    selection,
    ranked_variants=None,
    *,
    max_rows=DEFAULT_MAX_CLONALITY_REPORT_ROWS,
    max_issue_variants=DEFAULT_MAX_CLONALITY_ISSUE_VARIANTS,
):
    """Build compact clonality and direct DNA CCF provenance summary for reports.

    Restricts per-variant rows in HTML/PDF/ASCII reports to ranked candidate
    antigens (from ``selection['clonality_audit']['annotated']`` or matching
    ``ranked_variants``) and caps rendered rows at ``max_rows`` while preserving
    full-cohort totals, status breakdowns, and cluster counts (#991, #992, #1414).

    Parameters
    ----------
    selection : dict or None
        Selection/provenance dictionary containing ``'clonality'`` and/or
        ``'clonality_audit'``.
    ranked_variants : sequence of tuple, optional
        Ranked ``(source, vaccine_peptides)`` pairs used to order and scope
        rendered clonality rows to evaluated candidate antigens.
    max_rows : int or None, default 500
        Maximum number of per-antigen rows emitted into human-readable reports.
        Pass ``None`` to disable capping.
    max_issue_variants : int, default 25
        Maximum number of example variant identifiers listed per direct-DNA
        provenance issue line (the exact total ``count`` is always preserved).

    Returns
    -------
    dict or None
        Template-ready clonality summary dictionary, or ``None`` when no
        clonality information is present.
    """
    if not selection or not isinstance(selection, dict):
        return None
    clon = selection.get('clonality')
    audit = selection.get('clonality_audit') or {}
    if not clon and not audit:
        return None
    clon = clon or {}
    policy = clon.get('policy') or {}
    summary = clon.get('summary') or {}
    records = clon.get('records') or {}
    direct_prov = audit.get('direct_dna_provenance') or {}

    annotated = audit.get('annotated')
    if isinstance(annotated, dict):
        filtered_to_ranked = True
        source_entries = []
        seen_sids = set()
        if ranked_variants is not None:
            for source, _peptides in ranked_variants:
                sid = str(getattr(source, 'short_description', None) or source)
                rec = annotated.get(sid)
                if isinstance(rec, dict) and sid not in seen_sids:
                    source_entries.append((sid, rec))
                    seen_sids.add(sid)
        for sid, rec in annotated.items():
            sid_str = str(sid)
            if isinstance(rec, dict) and sid_str not in seen_sids:
                source_entries.append((sid_str, rec))
                seen_sids.add(sid_str)
    elif ranked_variants is not None:
        filtered_to_ranked = True
        source_entries = []
        seen_keys = set()
        for source, _peptides in ranked_variants:
            sid = str(getattr(source, 'short_description', None) or source)
            gene = getattr(source, 'gene_name', None)
            matched_key, rec = lookup_clonality_record(
                records,
                antigen_id=sid,
                variant=source,
                gene_name=gene,
            )
            if rec is not None and matched_key not in seen_keys:
                source_entries.append((matched_key, rec))
                seen_keys.add(matched_key)
    else:
        filtered_to_ranked = False
        source_entries = [
            (str(aid), rec)
            for aid, rec in sorted(records.items())
            if isinstance(rec, dict)
        ]

    cohort_status_counts, cluster_counts = summarize_clonality_cohort(records, source_entries)
    status_counts = dict(summary.get('status_counts') or {}) or cohort_status_counts
    if summary.get('n_antigens') is not None:
        total_records = int(summary['n_antigens'])
    elif records:
        total_records = len(records)
    else:
        total_records = len(source_entries)

    matched_candidate_count = len(source_entries)
    ranked_status_counts = {}
    if filtered_to_ranked:
        for _aid, rec in source_entries:
            status = str(rec.get('clonality_status') or 'unassessed')
            ranked_status_counts[status] = ranked_status_counts.get(status, 0) + 1
        ranked_status_counts = dict(sorted(ranked_status_counts.items()))

    if max_rows is not None and max_rows >= 0 and len(source_entries) > max_rows:
        truncated = True
        display_entries = source_entries[:max_rows]
    else:
        truncated = False
        display_entries = source_entries

    rows = []
    for aid, rec in display_entries:
        genomic = rec.get('genomic') or {}
        prov = rec.get('provenance') or genomic.get('provenance') or {}
        cn_seg = prov.get('cn_segment') or {}
        seg_label = ''
        if cn_seg:
            seg_label = (
                f"{cn_seg.get('contig')}:{cn_seg.get('start')}-{cn_seg.get('end')} "
                f"(CNt={cn_seg.get('cn_total')}, minor={cn_seg.get('cn_minor')})"
            )
        elif prov.get('cn_segment_match'):
            seg_label = str(prov['cn_segment_match']).replace('_', ' ')
        purity_info = prov.get('purity') or {}
        purity_label = ''
        if purity_info.get('value') is not None:
            purity_label = f"{float(purity_info['value']):.2f} ({purity_info.get('source') or 'unknown'})"
        elif genomic.get('tumor_purity') is not None:
            purity_label = f"{float(genomic['tumor_purity']):.2f}"
        display_id = str(rec.get('antigen_id') or aid)
        rows.append(dict(
            antigen_id=display_id,
            status=rec.get('clonality_status') or 'unassessed',
            effective_clonality=rec.get('effective_clonality'),
            ci_lower=rec.get('ci_lower'),
            ci_upper=rec.get('ci_upper'),
            source=genomic.get('primary_source') or rec.get('combination_rule') or '',
            alt_reads=genomic.get('alt_reads'),
            depth=genomic.get('depth'),
            purity=purity_label,
            cn_segment=seg_label,
            specimen=prov.get('specimen_id') or '',
            precedence=prov.get('precedence_rule') or '',
            caveats=list(rec.get('caveats') or ()),
        ))
    issues = []
    for key, label in (
        ('missing_depth_variants', 'Missing DNA allele depth'),
        ('ambiguous_sample_variants', 'Ambiguous multi-sample VCF (no --tumor-sample-name)'),
        ('unmatched_sample_variants', 'Unmatched --tumor-sample-name'),
        ('missing_cn_segment_variants', 'Missing local CN segment (diploid fallback)'),
        ('ambiguous_cn_segment_variants', 'Conflicting overlapping CN segments'),
    ):
        vals = list(direct_prov.get(key) or ())
        if vals:
            shown_vals = vals[:max_issue_variants] if max_issue_variants is not None else vals
            issues.append(dict(
                label=label,
                count=len(vals),
                variants=shown_vals,
                omitted_count=max(0, len(vals) - len(shown_vals)),
            ))
    input_paths = [str(p) for p in (audit.get('input_paths') or ()) if str(p).strip()]
    return dict(
        mode=policy.get('mode') or audit.get('mode') or 'annotate',
        precedence_rule=audit.get('precedence_rule') or '',
        n_antigens=total_records,
        total_records=total_records,
        matched_candidate_count=matched_candidate_count,
        shown_rows=len(rows),
        max_rows=max_rows,
        filtered_to_ranked=filtered_to_ranked,
        truncated=truncated,
        n_clusters=len(cluster_counts),
        cluster_counts=cluster_counts,
        status_counts=status_counts,
        ranked_status_counts=ranked_status_counts,
        input_paths=input_paths,
        direct_dna_provenance=direct_prov or None,
        issues=issues,
        rows=rows,
    )


def render_report(
        template_data,
        file_handle,
        template_path):
    """Render one packaged Jinja template into an open text stream."""
    template = JINJA_ENVIRONMENT.get_template(template_path)
    report = template.render(template_data)
    file_handle.write(report)

def make_ascii_report(
        template_data,
        ascii_report_path):
    ensure_parent_dir(ascii_report_path)
    with open(ascii_report_path, "w") as f:
        render_report(template_data, f, 'templates/template.txt')
    logger.info('Wrote ASCII report to %s', ascii_report_path)

def make_html_report(
        template_data,
        html_report_path):
    ensure_parent_dir(html_report_path)
    with open(html_report_path, "w") as f:
        render_report(template_data, f, 'templates/template.html')
    logger.info('Wrote HTML report to %s', html_report_path)

def _pdf_via_pdfkit(html_path, pdf_report_path):
    import pdfkit

    options = {
        'page-size': 'A4',
        'margin-top': '13mm', 'margin-bottom': '13mm',
        'margin-left': '13mm', 'margin-right': '13mm',
        'disable-smart-shrinking': '',
    }

    if sys.platform in ('linux', 'linux2'):
        # pdfkit uses wkhtmltopdf, which doesn't work on headless servers;
        # recommended workaround is to use xvfb, as documented here:
        # https://github.com/wkhtmltopdf/wkhtmltopdf/issues/2037#issuecomment-62019521
        from xvfbwrapper import Xvfb
        logger.info('Running pdfkit inside xvfb wrapper')
        with Xvfb():
            pdfkit.from_file(html_path, pdf_report_path, options=options)
    else:
        pdfkit.from_file(html_path, pdf_report_path, options=options)


class WeasyPrintUnavailable(ValueError):
    """The native PDF renderer could not load."""


def require_weasyprint(*, probe=False):
    """Load WeasyPrint and optionally exercise its native text renderer in memory."""
    try:
        import weasyprint
        if probe:
            weasyprint.HTML(string="<p>Vaxrank</p>").write_pdf()
        return weasyprint
    except (ImportError, OSError) as error:
        # WeasyPrint loads Pango/Cairo through ctypes at import, so a machine
        # without them raises a dlopen failure from inside cffi. The fix is
        # known -- test.sh and AGENTS.md both carry it -- so say it here rather
        # than printing the loader's stack.
        raise WeasyPrintUnavailable(
            "The weasyprint PDF backend needs Pango and Cairo: %s. On macOS "
            "with Homebrew, export DYLD_FALLBACK_LIBRARY_PATH=/opt/homebrew/lib "
            "(./test.sh and ./deploy.sh do this already); on Debian or Ubuntu "
            "install libpango-1.0-0 and libpangocairo-1.0-0. Or run with "
            "--pdf-backend pdfkit." % error) from error


def _pdf_via_weasyprint(html_path, pdf_report_path):
    doc = require_weasyprint().HTML(filename=html_path)
    doc.write_pdf(pdf_report_path)


def make_pdf_report(
        template_data,
        pdf_report_path,
        backend='weasyprint'):
    if backend not in ('pdfkit', 'weasyprint'):
        raise ValueError(
            "Unknown PDF backend: %s (choose 'weasyprint' or 'pdfkit')" % backend)
    ensure_parent_dir(pdf_report_path)
    with timed_step(
        logger,
        'Rendering PDF report with %s to %s (a few seconds to a minute for large reports)',
        'Wrote PDF report with %s to %s in %.0fs',
        backend,
        pdf_report_path,
    ):
        with tempfile.NamedTemporaryFile(mode='w', suffix='.html') as f:
            pdf_template_data = dict(template_data, interactive_review_html=False)
            render_report(pdf_template_data, f, 'templates/template.html')
            f.flush()

            if backend == 'pdfkit':
                _pdf_via_pdfkit(f.name, pdf_report_path)
            else:
                _pdf_via_weasyprint(f.name, pdf_report_path)

def new_columns():
    """Stable candidate-window schema, including successful empty results."""
    names = [
        'source_rank', 'window_rank', 'source_kind', 'source_identifier',
        'variant_types', 'rna_product', 'origin', 'coding_context', 'coding_references',
        'source_protein_start', 'source_protein_end', 'biological_evidence',
        'reference_comparisons', 'junctions', 'cta_targeting',
        'gene_name', 'gene_ids', 'transcript_ids', 'protein_ids', 'source_species',
        'amino_acids', 'targetable_intervals', 'chr', 'pos', 'ref', 'alt',
        'mutation_start', 'mutation_end', 'combined_score', 'expression_score',
        'target_epitope_score', 'active_mhc_alleles', 'masked_mhc_alleles',
        *ManufacturabilityScores._fields,
    ]
    return OrderedDict((name, []) for name in names)


def _str_sig_figs(input, n_sig_figs):
    return '{:g}'.format(float('{:.{p}g}'.format(input, p=n_sig_figs)))

def _sanitize(val):
    """
    Converts values into display-friendly scalars/strings.
    """
    if isinstance(val, bool):
        return int(val)
    if isinstance(val, (int, float)):
        return _str_sig_figs(val, 5)
    if isinstance(val, (list, tuple)):
        return "; ".join(str(item) for item in val) if val else "none"
    return str(val)

def _format_ic50(value):
    try:
        if pd.isna(value):
            return 'No prediction'
    except (TypeError, ValueError):
        pass
    return '%.2f nM' % value

def make_minimal_neoepitope_report(
        ranked_variants_with_vaccine_peptides,
        num_epitopes_per_peptide=None,
        excel_report_path=None):
    """
    Creates a simple Excel spreadsheet containing one neoepitope per row

    Parameters
    ----------
    ranked_variants_with_vaccine_peptides :
      Ranked list of (variant, list of its vaccine peptides)

    num_epitopes_per_peptide : int
      The number of epitopes to include for each vaccine peptide; these are sorted before cutoff.
      If None, all epitopes will be included in the output

    excel_report_path : str
      Path to which to write the output Excel file
    """
    rows = []
    # each row in the spreadsheet is one (peptide, allele) record
    for (variant, vaccine_peptides) in ranked_variants_with_vaccine_peptides:
        for vaccine_peptide in vaccine_peptides:
            epitopes = vaccine_peptide.target_epitopes
            if num_epitopes_per_peptide is not None:
                epitopes = epitopes[:num_epitopes_per_peptide]
            for epitope in epitopes:
                wt_peptide_sequence = (
                    epitope.wt.sequence
                    if epitope.wt is not None else '')
                affinity_leaves = [
                    p for p in epitope.predictions_flat()
                    if p.kind == 'pMHC_affinity']
                for p in affinity_leaves:
                    wt_ic50 = None
                    if epitope.wt is not None:
                        for wt_p in epitope.wt.predictions_flat():
                            if (wt_p.kind == 'pMHC_affinity'
                                    and wt_p.allele == p.allele
                                    and wt_p.predictor_name == p.predictor_name
                                    and wt_p.value is not None):
                                wt_ic50 = wt_p.value
                                break
                    # Build the shared core columns via the same helper
                    # the LENS / pVACseq report builders use, so all
                    # three input paths emit identical core columns and
                    # the same missing-value convention. The RNA-read
                    # count is this path's only source-specific column.
                    fragment = vaccine_peptide.mutant_protein_fragment
                    antigen = getattr(vaccine_peptide, 'antigen', None)
                    gene_name = (
                        fragment.gene_name if fragment is not None
                        else getattr(antigen, 'gene_name', '') or ''
                    )
                    variant_desc = (
                        getattr(variant, 'short_description', None)
                        or getattr(antigen, 'display_identifier', None)
                        or getattr(antigen, 'source_identifier', None)
                        or str(variant)
                    )
                    from .epitope_io import neoepitope_core_row, neoepitope_comparison_row
                    row = neoepitope_core_row(
                        allele=p.allele,
                        mutant_peptide=epitope.sequence,
                        mutant_affinity=p.value,
                        wt_peptide=wt_peptide_sequence,
                        wt_affinity=wt_ic50,
                        gene_name=gene_name,
                        variant=variant_desc,
                        score=vaccine_peptide.target_epitope_score)
                    row.update(neoepitope_comparison_row(epitope, p.allele, p.predictor_name,
                                                        p.predictor_version))
                    row['Variant allele RNA read count'] = (
                        fragment.n_alt_reads if fragment is not None else None)
                    rows.append(row)

    if excel_report_path:
        from .epitope_io import neoepitope_core_row, write_neoepitope_table
        columns = list(neoepitope_core_row('', '', None, '', None, '', '', score=0))
        columns.append('Variant allele RNA read count')
        columns.extend(key for row in rows for key in row if key not in columns)
        columns = list(dict.fromkeys(columns))
        write_neoepitope_table(pd.DataFrame(rows, columns=columns), excel_report_path)


_XLSX_NUMBER_FORMATS = {
    'source_rank': '0',
    'window_rank': '0',
    'pos': '0',
    'mutation_start': '0',
    'mutation_end': '0',
    'source_protein_start': '0',
    'source_protein_end': '0',
    'combined_score': '0.0000',
    'expression_score': '0.0000',
    'target_epitope_score': '0.0000',
    'cterm_7mer_gravy_score': '0.00',
    'max_7mer_gravy_score': '0.00',
    'difficult_n_terminal_residue': '0',
    'c_terminal_cysteine': '0',
    'c_terminal_proline': '0',
    'cysteine_count': '0',
    'n_terminal_asparagine': '0',
    'asparagine_proline_bond_count': '0',
    'aspartate_proline_bond_count': '0',
}


def _source_rank_fields(source, peptide, rank, biology):
    from .antigen_origin import variant_labels
    from .identifiers import clean_gene_name

    antigen = peptide.antigen
    fragment = peptide.mutant_protein_fragment
    variant = source if fragment is not None else None
    return dict(
        source_rank=rank, source_kind=antigen.kind,
        variant_types=';'.join(variant_labels(antigen.origin)),
        rna_product=antigen.origin.rna_product if antigen.origin else '',
        biological_evidence='; '.join('%s: %s' % pair for pair in biology['facts']),
        cta_targeting=json.dumps(biology['targeting']),
        source_identifier=(
            antigen.source_identifier
            or (variant.short_description if variant is not None else antigen.display_identifier)
        ),
        gene_name=clean_gene_name(antigen.gene_name),
        amino_acids=peptide.amino_acids,
        chr=variant.contig if variant is not None else None,
        pos=variant.original_start if variant is not None else None,
        ref=variant.original_ref if variant is not None else None,
        alt=variant.original_alt if variant is not None else None,
        combined_score=peptide.combined_score,
        expression_score=peptide.expression_score if fragment is not None else None,
        target_epitope_score=peptide.target_epitope_score
    )


def recorded_source_ranking(ranked, source_evidence):
    """Primary candidate windows in final source order, using the ranked CSV fields."""
    from .antigen_biology import antigen_biology

    rows = []
    for rank, (source, peptides) in enumerate(ranked, 1):
        if peptides:
            top = peptides[0]
            biology = antigen_biology(top.antigen, source_evidence=source_evidence, peptides=[top])
            rows.append(_source_rank_fields(source, top, rank, biology))
    return rows


def make_csv_report(
        ranked_variants_with_vaccine_peptides,
        excel_report_path=None,
        csv_report_path=None, *, source_evidence=None, mhc_allele_status=None):
    """Write ranked source windows with one schema for every input route.

    Rows describe candidate windows, not emitted products. Missing mutation
    coordinates/RNA evidence remain empty for antigen-only sources. Empty
    results still write headers and an empty ``All`` workbook sheet.
    """
    from .mhc_allele_status import normalize_mhc_allele_name

    masked_status_alleles: set[str] = set()
    if isinstance(mhc_allele_status, dict):
        for entry in mhc_allele_status.get('alleles') or ():
            if isinstance(entry, dict) and entry.get('masked') and entry.get('allele'):
                masked_status_alleles.add(normalize_mhc_allele_name(entry['allele']))
        for allele in mhc_allele_status.get('masked_alleles') or ():
            if allele:
                masked_status_alleles.add(normalize_mhc_allele_name(allele))
    columns = list(new_columns())
    frames = OrderedDict()
    for i, (source, peptides) in enumerate(ranked_variants_with_vaccine_peptides, 1):
        rows = []
        for j, peptide in enumerate(peptides, 1):
            antigen = peptide.antigen
            from .antigen_biology import antigen_biology
            biology = antigen_biology(antigen, source_evidence=source_evidence, peptides=[peptide])
            fragment = peptide.mutant_protein_fragment
            genes = set(json.loads(dict(antigen.source_metadata).get('gene_ids', '[]')))
            if antigen.gene_id:
                genes.add(antigen.gene_id)
            genes.update(t.gene_id for t in getattr(fragment, 'supporting_reference_transcripts', ())
                         if getattr(t, 'gene_id', None))
            active_alleles: set[str] = set()
            masked_alleles_here: set[str] = set()
            for ep in getattr(peptide, 'target_epitopes', ()) or ():
                per_allele = getattr(ep, 'per_allele_scores', None) or {}
                if per_allele:
                    for allele, score in per_allele.items():
                        if not allele:
                            continue
                        norm_a = normalize_mhc_allele_name(allele)
                        if norm_a in masked_status_alleles:
                            masked_alleles_here.add(norm_a)
                        elif score is not None and float(score) > 0.0:
                            active_alleles.add(norm_a)
                else:
                    for pred in ep.predictions_flat():
                        if not pred.allele:
                            continue
                        norm_a = normalize_mhc_allele_name(pred.allele)
                        if norm_a in masked_status_alleles:
                            masked_alleles_here.add(norm_a)
                        else:
                            active_alleles.add(norm_a)
            from .antigen_origin import origin_dict
            row = dict(
                **_source_rank_fields(source, peptide, i, biology),
                window_rank=j,
                origin=json.dumps(origin_dict(antigen), sort_keys=True),
                coding_context=coding_context_label(coding_contexts(antigen, source_evidence)),
                coding_references=json.dumps(coding_contexts(antigen, source_evidence), sort_keys=True),
                source_protein_start=biology['sequence_start'], source_protein_end=biology['sequence_end'],
                reference_comparisons=json.dumps(biology['comparisons']),
                junctions=json.dumps(biology['junctions']),
                gene_ids=json.dumps(sorted(genes)),
                transcript_ids=json.dumps(list(antigen.transcript_ids)),
                protein_ids=json.dumps(list(antigen.protein_ids)), source_species=antigen.species,
                targetable_intervals=json.dumps([[r.start, r.end] for r in antigen.targetable_mask.intervals]),
                mutation_start=fragment.mutant_amino_acid_start_offset if fragment is not None else None,
                mutation_end=fragment.mutant_amino_acid_end_offset if fragment is not None else None,
                active_mhc_alleles=';'.join(sorted(active_alleles)),
                masked_mhc_alleles=';'.join(sorted(masked_alleles_here)),
            )
            row.update({name: getattr(peptide.manufacturability_scores, name)
                        for name in ManufacturabilityScores._fields})
            rows.append(row)
        if rows:
            label = peptides[0].antigen.display_gene_name
            label = ''.join('_' if c in '\\/*?:[]' else c for c in label)
            frames[('%d_%s' % (i, label))[:31]] = pd.DataFrame(rows, columns=columns)
    combined = (pd.concat(frames.values(), ignore_index=True) if frames else pd.DataFrame(columns=columns))
    if csv_report_path:
        ensure_parent_dir(csv_report_path)
        combined.to_csv(csv_report_path, index=False)
        logger.info('Wrote ranked candidate CSV to %s (%d windows)', csv_report_path, len(combined))
    if excel_report_path:
        ensure_parent_dir(excel_report_path)
        with pd.ExcelWriter(excel_report_path, engine='openpyxl') as writer:
            cta_rows = [dict(gene=source['gene'], source_identifier=source['identifier'],
                            bundle_id=source['bundle_id'], **row)
                        for source in (source_evidence or {}).values()
                        if source.get('schema') == 'vaxrank.cta_targeting_summary.v1'
                        for row in source['rows']]
            if cta_rows:
                frames['CTA targeting'] = pd.DataFrame(cta_rows)
            for sheet, frame in [('All', combined), *frames.items()]:
                frame.to_excel(writer, sheet_name=sheet, index=False)
                worksheet = writer.sheets[sheet]
                worksheet.freeze_panes = 'A2'
                worksheet.auto_filter.ref = worksheet.dimensions
                for col_idx, cell in enumerate(worksheet[1], 1):
                    worksheet.column_dimensions[cell.column_letter].width = (
                        40 if cell.value in ('amino_acids', 'source_identifier') else 20)
                    number_format = _XLSX_NUMBER_FORMATS.get(cell.value)
                    if number_format:
                        for row_idx in range(2, worksheet.max_row + 1):
                            data_cell = worksheet.cell(row=row_idx, column=col_idx)
                            if (isinstance(data_cell.value, (int, float))
                                    and not isinstance(data_cell.value, bool)):
                                data_cell.number_format = number_format
        logger.info('Wrote ranked candidate workbook to %s (%d windows)', excel_report_path, len(combined))
