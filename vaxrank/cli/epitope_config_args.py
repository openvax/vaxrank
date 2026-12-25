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

import argparse
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from ..epitope_config import EpitopeConfig


def add_epitope_prediction_args(arg_parser : argparse.ArgumentParser):
    epitope_prediction_args = arg_parser.add_argument_group("T-cell epitope prediction options")
    epitope_prediction_args.add_argument('--ms-evidence', action='store_true',
        help='Apply the ms-evidence-v1 prediction-scaling policy using installed Hitlist data. '
             'Configure evidence.ms for acquisition, weights, gain and optional cap.')
    epitope_prediction_args.add_argument('--ms-evidence-package', metavar='DIRECTORY',
        help='Verified Hitlist evidence package for --ms-evidence (also enables the policy).')
    epitope_prediction_args.add_argument(
        '--comparison-reference', choices=('annotation_reference', 'patient_background'),
        help='Comparator sequence policy. Default: annotation_reference. Patient backgrounds '
             'require exact Isovar pair provenance; unavailable comparisons never fall back to annotation.')
    epitope_prediction_args.add_argument(
        '--patient-background-baseline', choices=('focal', 'supplied_somatic_haplotype'),
        help='Somatic edits reverted for patient_background comparisons: focal (default) or '
             'all supplied somatic edits on the RNA haplotype. Germline edits remain.')
    epitope_prediction_args.add_argument(
        '--patient-background-pairs', action='append', metavar='JSON_OR_GZ',
        help='Isovar patient-background pair export for new comparisons. Repeat for distinct '
             'sample/read sets. Saved native comparisons need no source file. Live VCF/RNA '
             'runs can export their own pairs with --rna-sample-id and --rna-source, '
             'or a manifest declaring direct sample_id and library_id.')
    epitope_prediction_args.add_argument('--rna-sample-id',
        help='Sample identity for the direct VCF/RNA input and its patient-background evidence.')
    epitope_prediction_args.add_argument('--rna-source',
        help='Read-set/library identity for the direct RNA input; preserved as library_id in native scope.')
    epitope_prediction_args.add_argument(
        "--min-epitope-score",
        type=float,
        help=(
            "Ignore predicted MHC ligands whose normalized binding score "
            "falls below this threshold (default: 1e-05)."))
    epitope_prediction_args.add_argument(
        "--scoring-mode",
        choices=["affinity", "percentile_rank"],
        default=None,
        help=(
            "How to score epitopes. 'affinity' (default) uses IC50 binding "
            "affinity with logistic scoring. 'percentile_rank' uses the "
            "percentile rank directly (lower rank = better)."))

    # Per-Kind default methods. Apply whenever an input exposes multiple
    # models for a Kind (e.g. LENS with both mhcflurry and netmhcpan for
    # pMHC_affinity) — the unqualified ``affinity`` / ``stability`` /
    # ``presentation`` references in DSL formulas (and the synthesized
    # default score node) resolve to these. Bracketed references like
    # ``affinity['netmhcpan']`` still pick up their specific model. If
    # omitted and the data has multiple models, vaxrank auto-picks a
    # canonical method (mhcflurry > netmhcpan > alphabetical).
    # Antigen processing and proteasomal cleavage describe a peptide, not a
    # peptide-MHC pair, so crediting them to an allele is a choice. See
    # :mod:`vaxrank.allele_evidence`; every attributed allele records why.
    allele_evidence_args = arg_parser.add_argument_group(
        "Attribution of peptide-level evidence to alleles")
    allele_evidence_args.add_argument(
        "--allele-free-evidence",
        default=None,
        metavar="POLICY",
        help="Credit peptide-level evidence to 'all' eligible alleles (default), "
             "the best ('selected'), up to N rankable alleles ('top:N'), or "
             "only reported pairs ('from_input'). Both ranking modes use all "
             "eligible alleles if none can be ranked. With --external-policy keep, "
             "--mhc-alleles or --mhc-alleles-file declares patient typing.")
    allele_evidence_args.add_argument(
        "--allele-selection-axis",
        default=None,
        metavar="KIND",
        help="Which prediction kind ranks alleles for 'selected' / 'top:N'. "
             "'auto' (default) uses the better-covered of pMHC_presentation "
             "and pMHC_affinity, preferring presentation on ties.")

    default_method_args = arg_parser.add_argument_group(
        "Default predictor methods (for unqualified DSL references)")
    default_method_args.add_argument(
        "--default-affinity-predictor",
        default=None,
        metavar="METHOD",
        help="Method name to use for unqualified pMHC_affinity DSL "
             "references when multiple affinity models are present "
             "(e.g. 'mhcflurry').")
    default_method_args.add_argument(
        "--default-stability-predictor",
        default=None,
        metavar="METHOD",
        help="Method name to use for unqualified pMHC_stability DSL "
             "references (e.g. 'netmhcstabpan').")
    default_method_args.add_argument(
        "--default-presentation-predictor",
        default=None,
        metavar="METHOD",
        help="Method name to use for unqualified pMHC_presentation DSL "
             "references.")
    default_method_args.add_argument(
        "--default-immunogenicity-predictor",
        default=None,
        metavar="METHOD",
        help="Method name to use for unqualified immunogenicity DSL "
             "references when multiple immunogenicity models are present "
             "(e.g. 'calis', 'prime', 'bigmhc_im', 'deepimmuno', 'tlimmuno2').")
    default_method_args.add_argument(
        "--default-foreignness-predictor",
        default=None,
        metavar="METHOD",
        help="Method name to use for unqualified foreignness DSL "
             "references (e.g. 'weirdo').")
    default_method_args.add_argument(
        "--default-processing-predictor",
        default=None,
        metavar="METHOD",
        help="Method name to use for unqualified antigen_processing DSL "
             "references when multiple processing models are present "
             "(e.g. 'class1_processing', 'mhcflurry_processing', 'mhcflurry').")


def epitope_config_from_args(args: argparse.Namespace, merged_config=None) -> "EpitopeConfig":
    """
    Extract config path and overrides from argument namespace.

    Parameters
    ----------
    args : argparse.Namespace
    merged_config : dict, optional
        Pre-loaded merged config dict.  When supplied the YAML file is
        not re-read, avoiding duplicate I/O when both epitope and
        vaccine configs are built from the same args.
    """
    import msgspec
    from ..config.loader import extract_epitope_config_kwargs, load_vaxrank_config
    from ..epitope_config import EpitopeConfig

    if merged_config is None:
        merged_config = load_vaxrank_config(args)
    epitope_config_kwargs = extract_epitope_config_kwargs(merged_config)
    if getattr(args, 'cta_sequence_bundle', None) is not None:
        epitope_config_kwargs['cta_sequence_bundle'] = args.cta_sequence_bundle
    if getattr(args, 'cta_target_policy', None) is not None:
        epitope_config_kwargs['cta_target_policy'] = args.cta_target_policy
    if getattr(args, 'ms_evidence', False) or getattr(args, 'ms_evidence_package', None):
        options = dict(epitope_config_kwargs.get('ms_evidence') or {})
        if getattr(args, 'ms_evidence_package', None):
            options['package'] = args.ms_evidence_package
        epitope_config_kwargs['ms_evidence'] = options
    for name in ('comparison_reference', 'patient_background_baseline'):
        value = getattr(args, name, None)
        if value is not None:
            epitope_config_kwargs[name] = value

    if args.min_epitope_score is not None:
        epitope_config_kwargs["min_epitope_score"] = args.min_epitope_score
        if epitope_config_kwargs.get("selection_policy") is not None:
            epitope_config_kwargs["selection_policy"] = {
                **epitope_config_kwargs["selection_policy"], "min_score": args.min_epitope_score}
    if getattr(args, "allele_free_evidence", None) is not None:
        epitope_config_kwargs["allele_free_evidence"] = (
            args.allele_free_evidence)
    if getattr(args, "allele_selection_axis", None) is not None:
        epitope_config_kwargs["allele_selection_axis"] = (
            args.allele_selection_axis)
    if getattr(args, 'scoring_mode', None) is not None:
        if epitope_config_kwargs.get("selection_policy") is not None:
            raise ValueError("With a selection_policy, override epitopes.selection_policy.score_by instead of --scoring-mode")
        epitope_config_kwargs["scoring_mode"] = args.scoring_mode

    # Merge CLI --default-{affinity,stability,presentation,immunogenicity,foreignness,processing}-predictor
    # into default_methods. CLI values override YAML.
    cli_defaults = {}
    for cli_attr, kind in (
        ("default_affinity_predictor", "pMHC_affinity"),
        ("default_stability_predictor", "pMHC_stability"),
        ("default_presentation_predictor", "pMHC_presentation"),
        ("default_immunogenicity_predictor", "immunogenicity"),
        ("default_foreignness_predictor", "foreignness"),
        ("default_processing_predictor", "antigen_processing"),
    ):
        val = getattr(args, cli_attr, None)
        if val is not None:
            cli_defaults[kind] = val
    if cli_defaults:
        merged = dict(epitope_config_kwargs.get("default_methods") or {})
        merged.update(cli_defaults)
        epitope_config_kwargs["default_methods"] = merged

    epitope_config = msgspec.convert(epitope_config_kwargs, EpitopeConfig)
    return epitope_config


def has_epitope_config_overrides(args, merged_config):
    """Distinguish an explicit scoring policy from a native reload default."""
    from ..config.loader import extract_epitope_config_kwargs

    return (bool(getattr(args, 'ms_evidence', False) or getattr(args, 'ms_evidence_package', None))
            or bool(extract_epitope_config_kwargs(merged_config))) or any(
        getattr(args, name, None) is not None for name in (
            "min_epitope_score", "scoring_mode", "allele_free_evidence",
            "allele_selection_axis", "default_affinity_predictor",
            "default_stability_predictor", "default_presentation_predictor",
            "default_immunogenicity_predictor", "default_foreignness_predictor",
            "default_processing_predictor",
            "comparison_reference", "patient_background_baseline",
            "cta_sequence_bundle", "cta_target_policy"))
