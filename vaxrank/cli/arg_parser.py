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



import math
import os
from functools import partial
from argparse import Action, BooleanOptionalAction, ArgumentTypeError

import argcomplete
from isovar.cli import add_nc_orf_catalog_arg, make_isovar_arg_parser
from isovar.cli.rna_args import (
    add_normal_rna_args, enable_multi_bam_args, normal_rna_kwargs_from_args, sample_manifest_from_args,
)
from mhctools.cli import add_mhc_args


from .discoverability import EXAMPLES, ExamplesHelpFormatter, check_unknown_flags
from .epitope_config_args import add_epitope_prediction_args
from .help import HelpArgumentParser
from .isovar_config_args import ISOVAR_CONFIG_FIELDS
from .vaccine_config_args import add_vaccine_peptide_args
from ..config.defaults import (
    PRIMARY_OUTPUT_FLAGS as _PRIMARY_OUTPUT_FLAGS,
    SPPS_COUPLINGS,
    SPPS_FORMULATIONS,
    SPPS_PROCESS_PROFILE_NAMES,
    SPPS_RESINS,
    SPPS_SYNTHESIS_MODES,
)
from ..modalities import known_modalities
from ..version import __version__


def _linker_arg(value):
    """argparse type=callable for --*-linker flags.

    Uppercases the input, then validates via vaccine_library.get_linker
    so the compositional grammar ((BASE)N / GnSm / AnY) resolves at
    parse time. Returns the canonical input string for downstream use.
    """
    from ..vaccine_library import get_linker
    upper = value.upper()
    try:
        get_linker(upper)
    except ValueError as e:
        raise ArgumentTypeError(str(e))
    return upper



def _concise_error(parser, message):
    """Exit 2 with the error and a pointer to the full option reference.

    The default argparse error repeats the complete usage string, which for
    vaxrank is over 150 lines and pushes the one line that matters off screen.
    Because ``vaxrank --help`` renders the compact activity overview rather than
    every option, flag-first / ``run`` / import errors point to
    ``vaxrank help all`` (or a parser-specific ``_help_command`` such as
    ``vaxrank help replay``) (#1406).
    """
    note = getattr(parser, "_mode_note", "")
    help_cmd = getattr(parser, "_help_command", None)
    if not help_cmd:
        help_cmd = (
            "%s help all" % parser.prog
            if parser.prog == "vaxrank"
            else "%s --help" % parser.prog
        )
    parser.exit(2, "%s: error: %s\n%sRun '%s' to see every option.\n"
                % (parser.prog, message, note, help_cmd))


class _ConciseErrorParser(HelpArgumentParser):
    _help_command: str | None = None
    _mode_note: str = ""

    def error(self, message):
        _concise_error(self, message)


_VARIANT_GROUP_OPTIONS = frozenset({
    "--vcf",
    "--maf",
    "--variant",
    "--json-variants",
    "--genome",
    "--genome-fasta",
    "--extra-orfs",
    "--output-effects-json",
    "--include-sv-exploratory-orfs",
    "--sv-max-scanned-records",
})

_GLOBAL_OPTIONS = frozenset({"-h", "--help", "--version"})


def register_topic_groups(parser, topic, groups):
    """Attach argparse argument groups to a named help topic by object identity."""
    registry = getattr(parser, "_vaxrank_topic_groups", None)
    if registry is None:
        registry = {}
        parser._vaxrank_topic_groups = registry
    bucket = registry.setdefault(topic, [])
    seen = {id(g) for g in bucket}
    for group in groups:
        if group is not None and id(group) not in seen:
            bucket.append(group)
            seen.add(id(group))


def capture_topic_groups(parser, topic, builder, *args, **kwargs):
    """Invoke *builder(parser, ...)* and register every newly created argument group."""
    before = {id(g) for g in parser._action_groups}
    result = builder(parser, *args, **kwargs)
    added = [g for g in parser._action_groups if id(g) not in before]
    register_topic_groups(parser, topic, added)
    return result


def _move_ungrouped_actions(parser, target_group, *, exclude_options=_GLOBAL_OPTIONS):
    """Move non-global actions out of argparse's default 'options' group into *target_group*."""
    default_group = next(
        (g for g in parser._action_groups if g.title in ("options", "optional arguments")),
        None,
    )
    if default_group is None:
        return
    kept = []
    for action in default_group._group_actions:
        if set(action.option_strings) & exclude_options:
            kept.append(action)
        else:
            action.container = target_group
            target_group._group_actions.append(action)
    default_group._group_actions[:] = kept


def _classify_isovar_groups(parser):
    """Assign groups created by make_isovar_arg_parser to 'variants' vs 'isovar' by option membership."""
    for group in parser._action_groups:
        if group.title in ("positional arguments", "options", "optional arguments"):
            continue
        group_opts = {opt for action in group._group_actions for opt in action.option_strings}
        topic = "variants" if (group_opts & _VARIANT_GROUP_OPTIONS) else "isovar"
        register_topic_groups(parser, topic, [group])


def add_vaxrank_mhc_args(arg_parser, *, predictor_required=True):
    """Use the embedded parser so --num-workers remains an Isovar option."""
    return add_mhc_args(
        arg_parser, predictor_required=predictor_required,
        predictor_list_command="vaxrank list-predictors",
    )


def make_vaxrank_arg_parser():
    # inherit commandline options from Isovar (varcode>=12.0.1 omits --version by default)
    arg_parser = make_isovar_arg_parser(
        defer_defaults=ISOVAR_CONFIG_FIELDS,
        prog="vaxrank",
        description=(
            "Rank personalized cancer neoantigens from somatic variants, "
            "tumor RNA, and patient HLA type, and emit them as analysis "
            "reports, peptide constructs, or mRNA constructs."),
    )
    _classify_isovar_groups(arg_parser)
    arg_parser.add_argument('--version', action='version', version='Vaxrank %s' % (__version__,))

    rna_group = capture_topic_groups(arg_parser, "isovar", enable_multi_bam_args)
    capture_topic_groups(arg_parser, "isovar", add_normal_rna_args)
    rna_group.description = (
        "Separate samples get independent rankings under --output-dir/SAMPLE_ID. "
        "Use {sample_id} in explicit output paths and sample-specific --mhc-allele-status files."
    )
    # Allow DNA-only runs (--reference-fallback always / --cancer-type / --gene-expression)
    # without requiring a dummy --bam file (openvax/vaxrank#907). Missing --bam
    # without DNA-only opt-in is validated cleanly in check_args().
    for action in arg_parser._actions:
        if '--genome' in action.option_strings:
            action.help += " A bare number (e.g. 115) pins a human Ensembl release."
        if '--bam' in action.option_strings:
            action.help = (
                "Indexed tumor RNA BAM/CRAM. Repeating requires --rna-combine-alignment-files "
                "or --rna-multiple-samples. Optional when "
                "--reference-fallback always, --cancer-type, or --gene-expression is set."
            )

    config_group = arg_parser.add_argument_group("Configuration & host reference")
    register_topic_groups(arg_parser, "config", [config_group])
    # Move any ungrouped upstream options (such as Isovar's --nc-orf-catalog)
    # out of the generic 'options' bucket into the config & reference section.
    _move_ungrouped_actions(arg_parser, config_group)
    config_group.add_argument(
        "--config",
        action="append",
        default=None,
        help="YAML path or bundled name (e.g. builtin:openvax-v1). May be repeated; later files deep-merge "
             "over earlier ones. Each file may contain any of the top-level "
             "sections 'isovar', 'epitopes', 'vaccine_peptides', 'peptide', and 'mrna'; "
             "split them across files or keep them together.")
    add_config_override_args(config_group)
    config_group.add_argument(
        "--ensembl-release",
        default=None,
        type=int,
        help="Ensembl release number to use for gene annotations (e.g. 75, 93, 102). "
             "By default, pyensembl picks the most recent locally installed release "
             "for the reference assembly specified by --genome. An explicit --genome "
             "release pin (e.g. GRCh38:93) must match --ensembl-release.")

    add_external_rescoring_args(arg_parser, config_group=config_group)
    capture_topic_groups(arg_parser, "predict", add_vaxrank_mhc_args)
    capture_topic_groups(arg_parser, "design", add_vaccine_peptide_args)
    add_safety_enforcement_args(arg_parser)
    capture_topic_groups(arg_parser, "predict", add_epitope_prediction_args)
    add_advanced_args(arg_parser)
    output_group, annotation_group = add_output_args(arg_parser)
    add_external_output_args(output_group)
    add_hitlist_args(annotation_group)
    add_optional_output_args(arg_parser, output_group)
    add_supplemental_report_args(arg_parser)
    # isovar built this parser, so it does not inherit _ConciseErrorParser.
    arg_parser.error = partial(_concise_error, arg_parser)
    arg_parser.epilog = EXAMPLES
    arg_parser.formatter_class = ExamplesHelpFormatter
    return arg_parser


def cached_run_arg_parser():
    arg_parser = _ConciseErrorParser(
        prog="vaxrank",
        description=(
            "Re-emit reports or constructs from a cached legacy JSON run "
            "(for native Parquet/TSV datasets, use --external-input or `vaxrank replay FILE`)."),
        epilog=EXAMPLES,
        formatter_class=ExamplesHelpFormatter,
    )
    arg_parser.add_argument(
        '--version',
        action='version',
        version='Vaxrank %s' % (__version__,))
    replay_group = arg_parser.add_argument_group("Replay input")
    register_topic_groups(arg_parser, "replay", [replay_group])
    replay_group.add_argument(
        "--input-json-file",
        default="",
        help="Path to JSON file containing the cached vaxrank results "
             "(same shape as --output-json-file). Used to re-render "
             "reports without re-running the full pipeline.")
    output_group, annotation_group = add_output_args(arg_parser)
    add_hitlist_args(annotation_group)
    add_optional_output_args(arg_parser, output_group)
    add_supplemental_report_args(arg_parser)
    arg_parser._help_command = "vaxrank help replay"
    return arg_parser



# Lets the user specify whether they want to see particular sections in the report.
def add_optional_output_args(arg_parser, output_group=None):
    # Manufacturability defaults to None so we can resolve it later
    # against ``--vaccine-type``: peptide-mode runs include the
    # GRAVY / Cys-content / N-terminal-Q manufacturability section
    # by default (it's relevant to peptide synthesis); mRNA-mode
    # runs exclude it (those features don't apply to mRNA
    # constructs). Users can still force either way explicitly.
    container = output_group if output_group is not None else arg_parser
    manufacturability_args = container.add_mutually_exclusive_group(required=False)
    manufacturability_args.add_argument(
        "--include-manufacturability-in-report",
        dest="manufacturability",
        action="store_true",
        help="Force-include the peptide manufacturability section "
             "(GRAVY scores, Cys content, N-terminal Q/E/C, etc.) "
             "in template reports. Default depends on --vaccine-type: "
             "on for peptide, off for mrna.")

    manufacturability_args.add_argument(
        "--no-manufacturability-in-report",
        dest="manufacturability",
        action="store_false",
        help="Force-exclude the peptide manufacturability section "
             "from template reports. See "
             "--include-manufacturability-in-report for the default.")
    arg_parser.set_defaults(manufacturability=None)

    wt_epitope_args = container.add_mutually_exclusive_group(required=False)
    wt_epitope_args.add_argument(
        "--include-non-overlapping-epitopes-in-report",
        dest="wt_epitopes",
        action="store_true",
        help="Set to true to include a report section for each vaccine peptide containing "
             "strong binders that do not overlap the mutation")

    wt_epitope_args.add_argument(
        "--no-non-overlapping-epitopes-in-report",
        dest="wt_epitopes",
        action="store_false",
        help="Set to false to exclude report information for each vaccine peptide about "
             "strong binders that do not overlap the mutation")
    arg_parser.set_defaults(wt_epitopes=True)


def add_prediction_cache_arg(arg_parser):
    arg_parser.add_argument(
        "--input-predictions", "--prediction-cache",
        dest="prediction_cache",
        default=None,
        help="Path to pre-computed MHC binding predictions (topiary TSV/Parquet "
             "or CSV). Exact context/genotype hits are reused and misses use "
             "the single configured live predictor. (--prediction-cache is a "
             "deprecated alias.)")


def add_advanced_args(arg_parser):
    advanced_group = arg_parser.add_argument_group("Advanced options")
    register_topic_groups(arg_parser, "advanced", [advanced_group])
    advanced_group.add_argument(
        "--reference-fallback",
        choices=("never", "rna_alt", "always"),
        default=None,
        help="When to fall back from Isovar RNA assembly to reference-transcript DNA "
             "translation: 'never' (require assembled RNA), 'rna_alt' (fall back when "
             "at least --fallback-min-alt-reads tumor RNA ALT reads are present), or "
             "'always' (allow DNA-only translation even with zero RNA reads).",
    )
    advanced_group.add_argument(
        "--fallback-min-alt-reads",
        dest="fallback_min_alt_reads",
        default=None,
        type=int,
        metavar="N",
        help="Minimum tumor RNA ALT read count required to permit "
             "--reference-fallback rna_alt (default: 1). Distinct from Isovar's "
             "--min-alt-rna-reads (default: 3), which filters assembled RNA protein sequences.",
    )
    advanced_group.add_argument(
        "--min-proxy-expression-tpm",
        default=None,
        type=float,
        help="Minimum bulk-RNA / cohort-proxy TPM required to retain and score "
             "0-RNA-read DNA-only fallback loci (never filters RNA-backed loci). "
             "Default: skip 0.0-TPM DNA-only loci when --gene-expression is "
             "supplied under multiplicative expression scoring; pass 0 to "
             "retain 0.0-TPM DNA-only loci, or a positive floor (e.g. 1.0).")
    advanced_group.add_argument(
        "--min-flank-aa",
        default=None,
        type=int,
        help="Extend verified matching flanks of truncated Isovar RNA fragments "
             "from predicted_effect up to this many amino acids per side "
             "(requires --bam, e.g. 14).")
    add_prediction_cache_arg(advanced_group)
    advanced_group.add_argument(
        "--tumor-sample-name",
        default=None,
        help="Name of the tumor sample column in the VCF FORMAT fields, used "
             "to read DNA VAF (FORMAT/AF, falling back to AD). Required for "
             "multi-sample VCFs; auto-picked when only one sample is present.")
    advanced_group.add_argument(
        "--combine-cis-snvs",
        action="store_true",
        default=False,
        help="Combine phased cis in-codon SNVs from the input VCF into MNVs via "
             "varcode.transforms.combine_cis_snvs before annotation (uses "
             "--tumor-sample-name or the sole VCF sample; useful for phased "
             "DNA-only fallback or caller-phased MNVs).")


def add_output_args(arg_parser):
    design_group = arg_parser.add_argument_group("Vaccine design options")
    mrna_group = arg_parser.add_argument_group("mRNA construct options")
    peptide_group = arg_parser.add_argument_group("Peptide construct options")
    annotation_group = arg_parser.add_argument_group("Processing-aware annotation options")
    output_args_group = arg_parser.add_argument_group("Output options")
    register_topic_groups(arg_parser, "design", [design_group])
    register_topic_groups(arg_parser, "mrna", [mrna_group])
    register_topic_groups(arg_parser, "peptide", [peptide_group])
    register_topic_groups(arg_parser, "annotation", [annotation_group])
    register_topic_groups(arg_parser, "output", [output_args_group])

    modalities = list(known_modalities())
    design_group.add_argument(
        "--vaccine-type",
        nargs='+',
        default=list(modalities),
        choices=modalities,
        metavar="TYPE",
        help="Which vaccine type(s) to design. One or more of "
             "{%s}. Default: '%s' (all); pass "
             "a subset to design just one. Single-mode runs (one "
             "type) write directly into --output-dir. Multi-mode "
             "runs (2 or more) write into per-modality subdirs "
             "(--output-dir/peptide/, --output-dir/mrna/, etc.) so the "
             "same flag set works regardless of how many modalities "
             "are active. Future modalities (DNA, etc.) plug in here."
             % (", ".join(modalities), " ".join(modalities)))

    # Unified output directory. ``--output-dir`` is always a
    # directory; vaxrank chooses canonical filenames inside it.
    # Single-mode: files go directly in DIR. Multi-mode: per-type
    # subdirs (DIR/peptide/, DIR/mrna/, …).
    #
    # Canonical filenames per type:
    #   peptide/  vaccine.fasta, manifest.json, order_form.csv
    #   mrna/     cds.fasta, no_polyA.fasta, full.fasta,
    #             manifest.json, mrna-sequence-parts.csv
    #
    # No file-extension-based mode switching: ``--output-dir`` is
    # never a file path. Tradeoff: single-file output ergonomics
    # gone; gain: one rule for every modality count and a clean
    # directory layout for hand-off.
    output_args_group.add_argument(
        "--output-dir",
        default="",
        metavar="DIR",
        help="Directory for assembled products and reports. Construct files "
             "go directly into DIR for one --vaccine-type, or into "
             "per-modality subdirs for multiple types. Default analysis files "
             "in DIR are ranked_candidates.csv, candidate_predictions.parquet, "
             "vaccine_report.txt and vaccine_report.pdf. Omit for "
             "ranking-only / report-only runs with explicit output paths.")
    output_args_group.add_argument(
        "--force-overwrite",
        dest="force_overwrite",
        action="store_true",
        default=False,
        help="Skip the confirmation prompt and write into --output-dir "
             "even if it already exists and is non-empty. Use in "
             "non-interactive / batch runs.")
    mrna_group.add_argument(
        "--mrna-csv-no-full-rows",
        dest="mrna_csv_full_rows",
        action="store_false",
        default=True,
        help="mRNA-only. Suppress the per-construct cds / no_polyA / "
             "full summary rows in the mRNA mrna-sequence-parts.csv (the rows "
             "with the longest nt cells). Per-element rows are "
             "unaffected.")

    # Shared antigen-design axes — apply to BOTH peptide and mRNA
    # unless overridden by the per-type flag (--peptide-* / --mrna-*).
    # The two orthogonal axes:
    #   antigen_content: what each antigen *is*
    #   antigens_per_construct: how many to concatenate per construct
    design_group.add_argument(
        "--antigen-content",
        default=None,
        choices=["mutation_spanning", "minimal_epitope"],
        help="Default antigen content for both peptide and mRNA "
             "vaccines: 'mutation_spanning' (centered SLP-style window "
             "of --max-antigen-length-aa, default) or 'minimal_epitope' "
             "(top mutant MHC ligand(s), ~9 aa each). Per-type flags "
             "(--peptide-antigen-content / --mrna-antigen-content) "
             "override.")
    design_group.add_argument(
        "--epitopes-per-antigen",
        default=None,
        type=int,
        help="When --antigen-content=minimal_epitope, take this many "
             "top score-sorted ligands per ranked vaccine peptide as "
             "separate antigens. Default: 1 (the legacy single-top "
             "ligand semantics). Set >1 to pack multiple top ligands "
             "from the same variant.")

    # Issue #249: pepsickle proteasome-cleavage credibility annotations.
    # On by default; doesn't change vaccine ranking — purely surfaces
    # cleavage credibility on each predicted MHC ligand for clinical
    # review.
    annotation_group.add_argument(
        "--processing-aware-annotation",
        dest="processing_aware_annotation",
        action="store_true",
        default=True,
        help="Build pepsickle proteasome-cleavage credibility scores "
             "for each predicted MHC ligand (c_term_cleavage_prob, "
             "max_internal_cut_prob, processing_score). On by default except "
             "for native/Topiary inputs, where new inference is opt-in. "
             "MHCtools runs Pepsickle in a subprocess. Set PEPSICKLE_PYTHON "
             "to select a Python interpreter with the epitope model. An explicit "
             "request requires an available model. Native annotations retain "
             "its version and weight SHA-256. Ranking is unchanged.")
    annotation_group.add_argument(
        "--no-processing-aware-annotation",
        dest="processing_aware_annotation",
        action="store_false",
        help="Disable pepsickle credibility annotation (e.g. when "
             "pepsickle isn't installed or you want a faster run).")
    annotation_group.add_argument(
        "--pepsickle-human-only",
        action="store_true",
        default=False,
        help="Use pepsickle's experimental human-only training subset; requires "
             "a resolved human host. Default: all-mammal, including human runs.")
    annotation_group.add_argument(
        "--pepsickle-threshold",
        type=float,
        default=0.5,
        help="Cleavage probability threshold used internally by "
             "pepsickle (default 0.5). Doesn't affect the continuous "
             "scores attached to each ligand, only pepsickle's "
             "internal binarization.")

    output_args_group.add_argument(
        "--output-patient-id",
        default="",
        help="Patient ID to use in report")

    output_args_group.add_argument(
        "--output-csv",
        default="",
        help="CSV of ranked candidate windows, with source identity and scores. "
             "Same schema for VCF/BAM, native and external inputs; not final products.")

    output_args_group.add_argument(
        "--output-ascii-report",
        default="",
        help="Plain-text report of emitted products and a compact candidate "
             "ranking. Add --report-candidate-details for source windows "
             "and epitope tables. The same flag works for all vaccine types.")

    output_args_group.add_argument(
        "--output-html-report",
        default="",
        help="Path to HTML summary report (same content as "
             "--output-ascii-report, rendered to HTML).")

    output_args_group.add_argument(
        "--output-pdf-report",
        default="",
        help="Path to PDF summary report (same content as "
             "--output-ascii-report, rendered to PDF).")

    output_args_group.add_argument(
        "--pdf-backend",
        choices=["weasyprint", "pdfkit"],
        default="weasyprint",
        help="Library to use for PDF generation. 'weasyprint' (default) renders "
             "HTML/CSS via Pango/Cairo without wkhtmltopdf; 'pdfkit' is the "
             "legacy wkhtmltopdf backend.")

    output_args_group.add_argument(
        "--output-json-file",
        default="",
        help="Explicit legacy JSON export of ranked candidates and "
             "command-line state. Use --output-epitopes for the "
             "native prediction dataset and replay evidence.")

    output_args_group.add_argument(
        "--output-xlsx-report",
        default="",
        help="XLSX of ranked candidate windows: All sheet plus one per source. "
             "Same rows and columns as --output-csv; not final products.")

    output_args_group.add_argument(
        "--output-neoepitope-report",
        default="",
        help="Per-(peptide, allele) prediction table as CSV or TSV (optionally .gz), or XLSX. "
             "Focused on the predicted minimal MHC ligands; available "
             "from any --vaccine-type and from the LENS / pVACseq "
             "external paths.")

    output_args_group.add_argument(
        '--output-policy-dir', default='', metavar='DIRECTORY',
        help='Optional resolved configuration and policy decision/evidence tables. '
             'Native datasets already retain this replay evidence.')

    output_args_group.add_argument(
        "--output-reviewed-by",
        default="",
        help="Comma-separated list of reviewer names")

    output_args_group.add_argument(
        "--output-final-review",
        default="",
        help="Name of final reviewer of report")

    output_args_group.add_argument(
        "--output-passing-variants-csv",
        default="",
        help="Path to CSV file containing some metadata about every variant that has passed all "
             "variant caller filters")

    native_output_group = output_args_group.add_mutually_exclusive_group()
    native_output_group.add_argument(
        "--output-epitopes",
        default="",
        help="Path to save native prediction evidence and design state as Parquet "
             "(.parquet) or TSV/CSV (.tsv, .csv, .tsv.gz, .csv.gz). Replay with --external-input.")
    native_output_group.add_argument(
        '--no-output-epitopes', action='store_true',
        help='Do not write the default candidate_predictions.parquet under --output-dir. '
             'Reports and product files still use the loaded native evidence and saved design.')

    output_args_group.add_argument(
        "--output-epitopes-max-rank", type=int, metavar="N",
        help="Export only the first N rows by global Vaxrank prediction rank. "
             "Native output keeps all measurements for those epitope occurrences "
             "as a prediction subset without the full design. Does not change ranking or products.")

    output_args_group.add_argument(
        "--output-isovar-csv",
        default="",
        help="Path to CSV/TSV file containing raw RNA counts and filtering metadata "
             "for all variants (written with Isovar's table serializer)")

    output_args_group.add_argument(
        "--output-rna-candidates",
        default="",
        metavar="FILE",
        help="Path to write a replayable Isovar RNACandidateSet (.json or .json.gz) "
             "from a live direct RNA run, preserving small variants, ncORFs, SVs, "
             "unresolved/empty events, scoped sample/library IDs, and retention "
             "settings (usable directly with --input-isovar). Include {sample_id} "
             "for separate RNA samples.")

    output_args_group.add_argument(
        "--output-phase-refined-effects-json",
        default="",
        metavar="FILE",
        help="Path to write the separate stage='phase_refined' Varcode DNA effects "
             "archive (.json) after RNA read phasing, distinct from pre-selection "
             "--output-effects-json. Include {sample_id} for separate RNA samples.")

    if "--output-effects-json" not in arg_parser._option_string_actions:
        output_args_group.add_argument(
            "--output-effects-json",
            default=None,
            metavar="FILE",
            help="Write the complete pre-selection Varcode DNA effects archive "
                 "(.json) for direct variant inputs (unavailable for imported reports).")

    output_args_group.add_argument(
        "--output-topiary-tsv",
        default="",
        metavar="FILE",
        help="Path to write the native pre-ranking Topiary prediction table "
             "(.tsv, .tsv.gz, .csv, or .csv.gz) before Vaxrank filtering, "
             "scoring, self-proteome checks, admission, and ranking, preserving "
             "fragment, sample, transcript, ORF, interval, support, and window-scope "
             "identity. Include {sample_id} for separate RNA samples.")

    add_mrna_output_args(mrna_group)
    add_peptide_output_args(peptide_group)

    output_args_group.add_argument(
        "--log-path",
        default="python.log",
        help="File path to write the vaxrank Python log to (default: python.log)")
    output_args_group.add_argument(
        "--verbose", "-v",
        action="store_true",
        default=False,
        help="Print debug-level log messages to the console (by default only "
             "INFO and above are printed; DEBUG is always written to the log file).")
    output_args_group.add_argument(
        "--output-tumor-board-report",
        "--output-tumor-board-dossier",
        dest="output_tumor_board_dossier",
        default=None,
        metavar="PATH",
        help="Write the structured tumor board report bundle as YAML (.yaml/.yml) "
             "or JSON (.json) (6-layer evidence, explicit MHC LOH masking, "
             "deterministic safety gates, review flags, and content SHA-256).")

    design_group.add_argument(
        "--max-sources", "--max-mutations-in-report",
        dest="max_sources",
        default=None,
        type=int,
        help="Keep only the top N ranked sources (mutations or antigens) "
             "when assembling vaccine products (default: all). Sources beyond N cannot "
             "appear in any product or report, so this changes the "
             "design, not only its length. --max-mutations-in-report is "
             "the older spelling of the same option.")
    design_group.add_argument(
        "--no-detect-apm-variants",
        dest="detect_apm_variants",
        action="store_false",
        default=True,
        help="Disable automatic cross-species detection of DNA somatic MHC and "
             "APM/IFN-gamma pathway variants (B2M, TAP1/2, NLRC5, JAK1/2, "
             "HLA-A/B/C, DLA-88, H2-K1/D1, SLA-1/2/3, etc.) from direct variant inputs.",
    )
    design_group.add_argument(
        "--mhc-allele-status",
        default=None,
        metavar="PATH",
        help="Path to a JSON or TSV MHC allele status/expression file "
             "(DNA LOH, bulk RNA ASE, scRNA tumor-cluster nTPM, and optional "
             "APM status). Alleles are matched cross-species via mhcgnomes; "
             "masking/weighting thresholds are configurable under "
             "mhc_allele_status: in a per-trial YAML policy.")
    design_group.add_argument(
        "--mhc-loh-alleles",
        default=None,
        metavar="ALLELES",
        help="Comma-separated list of MHC alleles with confirmed somatic LOH "
             "(e.g. 'HLA-A*02:01' or 'DLA-88*034:01'). Shorthand for marking "
             "those alleles status=lost under the mhc_allele_status policy.")
    design_group.add_argument(
        "--selection-overrides",
        default=None,
        metavar="PATH",
        help="Path to a validated tumor_board_overrides.json file (exported "
             "from --interactive-review-html or an automated AI reviewer). "
             "Deterministically validated against the current dossier and "
             "tumor_board policy (hard safety gates cannot be bypassed) "
             "before construct assembly.")
    design_group.add_argument(
        "--longitudinal-observations",
        action="append",
        default=None,
        metavar="PATH",
        help="Assay measurements by target, visit and region (JSON, TSV or CSV). "
             "Repeat to include multiple files for the same patient.")
    design_group.add_argument(
        "--tumor-single-cell-evidence",
        default=None,
        metavar="PATH",
        help="Tumor single-cell evidence JSON (schema vaxrank.tumor_single_cell_report.v1) "
             "covering per-visit inventory, malignant-cell barcode assignments, target x "
             "timepoint metrics, and optional same-budget design comparison (#995).")
    design_group.add_argument(
        "--require-tumor-single-cell",
        action="store_true",
        default=False,
        help="Require tumor single-cell coverage; when no single-cell input is supplied, "
             "prominently flag an incomplete assessment so bulk-only results cannot silently "
             "stand in for a full standard report.")
    design_group.add_argument(
        "--tumor-single-cell-expected-visits",
        default="T1,T2,T3",
        metavar="VISITS",
        help="Comma-separated expected tumor single-cell visits (default: T1,T2,T3).")
    design_group.add_argument("--longitudinal-policy", choices=("any_time_discovery", "latest_assessed_support", "persistence"),
                              help="Select windows using observations by visit. Discovery preserves the original ranking.")
    design_group.add_argument("--longitudinal-required-assays", help="Comma-separated assays. Each must qualify independently.")
    design_group.add_argument("--longitudinal-required-timepoints", help="Comma-separated visits required for persistence.")
    design_group.add_argument("--longitudinal-required-regions", help="Comma-separated sites required in each qualifying visit.")
    design_group.add_argument("--longitudinal-resolution", help="Required target resolution, such as gene or allele.")
    design_group.add_argument("--longitudinal-measurement", help="Required measurement type, such as dna_ccf.")
    design_group.add_argument("--longitudinal-min-power", action="append", metavar="ASSAY=NUMBER",
                              help="Minimum measured power or coverage, in that assay's units. Repeat for different assays.")
    design_group.add_argument("--longitudinal-min-visits", type=int, help="Minimum distinct positive visits for persistence (default 2).")
    design_group.add_argument("--longitudinal-min-regions", type=int, help="Minimum distinct positive biological regions.")
    design_group.add_argument("--longitudinal-carry-forward", action=BooleanOptionalAction, default=None,
                              help="Allow an earlier positive when the latest visit lacks the required measurement.")
    design_group.add_argument(
        "--longitudinal-unknown-handling",
        choices=("exclude", "retain_lower_tier"),
        help="How to handle targets with missing/unknown longitudinal measurements: "
             "'exclude' (default) or 'retain_lower_tier' for review below measured positives.")
    design_group.add_argument(
        "--longitudinal-conflict-handling",
        choices=("exclude", "retain_with_flag"),
        help="How to handle targets with conflicting longitudinal measurements across "
             "assays or regions: 'exclude' (default) or 'retain_with_flag' for review.")
    design_group.add_argument(
        "--clonality-input",
        action="append",
        default=None,
        metavar="PATH",
        help="Repeatable path to upstream clonality file (PyClone-VI TSV, PURPLE "
             "somatic VCF, FACETS/facets-suite MAF, PureCN CSV, or canonical "
             "vaxrank multi-sample/longitudinal JSON/TSV). Configured via the "
             "clonality: section in a per-trial YAML policy.")
    design_group.add_argument(
        "--cn-segments",
        default=None,
        metavar="PATH",
        help="Optional allele-specific copy-number segments file (Sequenza "
             "*_segments.txt or TSV) for direct cross-species Beta-Binomial DNA "
             "CCF estimation when no upstream CCF caller is supplied.")
    design_group.add_argument(
        "--tumor-purity",
        type=float,
        default=None,
        metavar="FLOAT",
        help="Optional tumor purity in (0, 1] for direct DNA CCF estimation "
             "from somatic variant allele depths (refuses diploid CCF on MT).")
    design_group.add_argument(
        "--purity-evidence",
        default=None,
        metavar="PATH",
        help="Path to an openvax2.purity_evidence.v1 JSON record providing "
             "specimen/aliquot-scoped tumor purity evidence for direct DNA CCF "
             "estimation (mutually exclusive with --tumor-purity).")
    design_group.add_argument(
        "--purity-aliquot-id",
        default=None,
        metavar="ID",
        help="Optional target aliquot_id when resolving --purity-evidence across "
             "multiple aliquots or enrichment fractions.")
    design_group.add_argument(
        "--allow-rna-purity-proxy",
        action="store_true",
        default=False,
        help="Explicitly authorize RNA-derived tumor content from --purity-evidence "
             "as a fallback proxy for direct DNA CCF estimation when no DNA purity "
             "estimate is available (propagates purity uncertainty into CCF CIs).")
    design_group.add_argument(
        "--clonality-mode",
        choices=("annotate", "weight", "gate", "tier"),
        default=None,
        help="Override clonality.mode from YAML policy: annotate (default, "
             "preserves rankings), weight, gate, or tier.")
    return output_args_group, annotation_group



def add_mrna_output_args(group):
    """mRNA-vaccine design knobs (see vaxrank/mrna.py for assembly).

    Output destinations are unified under ``--output-dir`` (see
    ``add_output_args``); the mRNA writer picks canonical filenames
    inside it (cds.fasta / no_polyA.fasta / full.fasta /
    manifest.json / mrna-sequence-parts.csv). Only mrna-specific design
    parameters live here.
    """
    from ..mrna_library import MITDS, SIGNAL_PEPTIDES, UTRS_3P, UTRS_5P
    group.add_argument(
        "--mrna-signal-peptide",
        default="HLA_B",
        help="Signal peptide name from the mRNA library (one of: %s) or '' "
             "to omit. Default: HLA_B (BioNTech FixVac canonical, "
             "Sahin 2017)." % ", ".join(sorted(SIGNAL_PEPTIDES)))
    group.add_argument(
        "--mrna-linker",
        # ``G4Sx2`` is self-documenting; ``(G4S)2`` parses to the
        # same string but the parens require shell escaping. Avoid
        # the ambiguous bare ``GS2`` shorthand — see --peptide-linker.
        default="G4Sx2",
        type=_linker_arg,
        help="Linker name from the shared vocabulary (case-insensitive). "
             "Accepts named entries (G4S, AAY, EAAAK, P2A, ...) and "
             "compositional forms: (BASE)N / (BASE)xN / BASExN for repeats, "
             "GnSm for n-glycines + m-serines literal, AnY for n-alanines + Y. "
             "Examples: G4Sx2, (G4S)2, A3Y, G6S. "
             "Default: G4Sx2 = (G4S)2 = GGGGSGGGGS (BioNTech FixVac "
             "canonical, Sahin 2017).")
    group.add_argument(
        "--mrna-include-mitd",
        action="store_true",
        default=True,
        help="Append the MHC-I trafficking domain (MITD) at the C-terminus to "
             "route antigens through the endolysosomal compartment. "
             "On by default to match BioNTech FixVac (Sahin 2017).")
    group.add_argument(
        "--mrna-no-mitd",
        action="store_false",
        dest="mrna_include_mitd",
        help="Disable MITD inclusion (rare for neoantigen vaccines).")
    group.add_argument(
        "--mrna-mitd",
        default="HLA_B",
        help="MITD name when --mrna-include-mitd is set (one of: %s). "
             "Default: HLA_B (BioNTech FixVac canonical)."
             % ", ".join(sorted(MITDS)))
    group.add_argument(
        "--mrna-5p-utr",
        default="HBB",
        help="5' UTR name (one of: %s). Default: HBB."
             % ", ".join(sorted(UTRS_5P)))
    group.add_argument(
        "--mrna-3p-utr",
        default="HBB_FI",
        help="3' UTR name (one of: %s). Default: HBB_FI (tandem 2x HBB / "
             "FI element, BioNTech FixVac canonical)."
             % ", ".join(sorted(UTRS_3P)))
    group.add_argument(
        "--mrna-poly-a-length",
        default=120,
        type=int,
        help="PolyA tail length in nt. Default: 120 (BioNTech FixVac / "
             "BNT122 per Sahin 2017). Set 0 to omit the polyA tail "
             "(full.fasta will then equal no_polyA.fasta).")
    group.add_argument(
        "--mrna-poly-a-segmented",
        action="store_true",
        default=False,
        help="Split the polyA into two segments separated by a 10-nt "
             "linker (BNT162b2 architecture: A30 + GCATATGACT + A70 per "
             "Xia 2021, PMC8310186). Increases mRNA stability by "
             "reducing template recombination during in vitro "
             "transcription.")
    group.add_argument(
        "--mrna-poly-a-first-segment",
        default=30,
        type=int,
        help="Length (nt) of the first polyA segment when "
             "--mrna-poly-a-segmented is set. Default: 30.")
    group.add_argument(
        "--mrna-poly-a-segment-linker",
        default="GCATATGACT",
        help="Linker sequence between segmented polyA segments. "
             "Default: GCATATGACT (BNT162b2 canonical).")
    group.add_argument(
        "--mrna-codon-species",
        default=None,
        help="Species key passed to DnaChisel CodonOptimize (e.g. h_sapiens, "
             "m_musculus). Default: resolved host species from the reference "
             "or --host-species. Required when the host is unknown.")
    group.add_argument(
        "--mrna-codon-method",
        default="use_best_codon",
        choices=["use_best_codon", "match_codon_usage", "harmonize_rca"],
        help="DnaChisel codon-optimization method. Default: use_best_codon.")
    group.add_argument(
        "--mrna-cds-synthesis-safe",
        action="store_true",
        default=False,
        help="Enable synthesis-safe mRNA CDS constraints (35–68%% GC over 50-nt "
             "windows, homopolymers <=5 nt, cryptic T7 terminator avoidance, "
             "and uridine depletion). Fine-grained knobs can be saved under "
             "mrna.cds_optimization in a per-trial YAML policy.")
    group.add_argument(
        "--mrna-codon-optimizer",
        default=None,
        choices=["dnachisel", "lineardesign", "codonfm"],
        help="CDS optimization backend (dnachisel, optional external "
             "LinearDesign CLI, or optional isolated NVIDIA/Arc CodonFM). "
             "Default: dnachisel.")
    group.add_argument(
        "--mrna-codonfm-model",
        default=None,
        help="CodonFM Encodon checkpoint alias (80m, 600m, 1b, 1b-cdwt, "
             "5b, 5b-cdwt), Hugging Face repo ID, or local checkpoint "
             "path (used when --mrna-codon-optimizer=codonfm; default: 80m).")
    group.add_argument(
        "--mrna-codonfm-mode",
        default=None,
        choices=["rerank", "iterative"],
        help="CodonFM optimization mode: 'rerank' scores diverse synthesis-safe "
             "DnaChisel candidates; 'iterative' runs bounded synonymous masked-"
             "codon refinement with DnaChisel constraint repair (default: rerank).")
    group.add_argument(
        "--mrna-optimize-linkers",
        dest="mrna_optimize_linkers",
        action="store_true",
        default=None,
        help="Enable per-junction linker optimization to minimize predicted "
             "MHC presentation of chimeric k-mers spanning antigen junctions "
             "using --mrna-junction-predictor. By default, VCF/BAM runs reuse "
             "a single configured candidate predictor and keep the shared linker "
             "when multiple candidate predictors are configured; external-report runs only "
             "optimize when a junction predictor is explicitly selected. "
             "The shared linker is kept if no candidate outperforms it.")
    group.add_argument(
        "--mrna-no-optimize-linkers",
        dest="mrna_optimize_linkers",
        action="store_false",
        default=None,
        help="Disable per-junction linker optimization. The shared linker "
             "is used at every junction without optimization.")
    group.add_argument(
        "--mrna-optimize-antigen-order",
        action="store_true",
        default=False,
        help="Jointly optimize mRNA antigen ordering and per-junction linkers "
             "(exact Held-Karp DP for <=12 antigens, 2-opt/Or-opt for larger "
             "constructs) to minimize chimeric junctional MHC binding across "
             "inter-antigen, signal-peptide, and MITD boundaries. Weights and "
             "solver knobs can be saved under mrna.junction_optimization in a "
             "per-trial YAML policy.")
    group.add_argument(
        "--mrna-junction-cleavage-scoring",
        default=None,
        choices=["none", "pepsickle"],
        help="Optional proteasomal C-terminal cleavage penalty during joint "
             "mRNA antigen ordering + linker optimization (none or pepsickle). "
             "Default: none.")
    group.add_argument(
        "--mrna-junction-predictor", default=None, metavar="NAME",
        help="One mhctools predictor for new junction queries only. Imported "
             "candidate predictions and scores are unchanged. No model is "
             "chosen automatically for external reports.")
    group.add_argument(
        "--mrna-junction-alleles", default=None, metavar="ALLELES",
        help="Comma/space-separated alleles for junction queries. Defaults to "
             "the declared manifest genotype, or --mhc-alleles on VCF/BAM runs. "
             "Required for reports with no declared genotype; report allele "
             "coverage is not a genotype declaration.")
    group.add_argument(
        "--mrna-junction-predictor-path", default=None, metavar="PATH",
        help="Executable path for the junction predictor, independent of the "
             "candidate predictor path.")
    group.add_argument(
        "--mrna-junction-predictor-models-path", default=None, metavar="PATH",
        help="Model directory for the junction predictor, independent of the "
             "candidate predictor models.")
    group.add_argument(
        "--mrna-junction-candidates",
        default="",
        help="Comma-separated linker names to try at each junction "
             "(e.g. 'G3S,G4S,(G3S)2,(G4S)2,AAA'). Empty = use the "
             "library default JUNCTION_SWAP_CANDIDATES.")
    group.add_argument(
        "--mrna-junction-rank-kind", default="auto",
        choices=("auto", "pMHC_affinity", "pMHC_presentation"),
        help="Endpoint whose percentile ranks guide junction optimization. "
             "auto uses affinity when declared by the model, otherwise presentation. "
             "Complete rank coverage is required; endpoints are never pooled.")
    group.add_argument(
        "--mrna-junction-rank-strong",
        default=0.5,
        type=float,
        help="Selected endpoint percentile rank at or below which a chimeric k-mer counts as "
             "a strong-binder hit (primary minimization target). "
             "Default: 0.5%%.")
    group.add_argument(
        "--mrna-junction-rank-mild",
        default=2.0,
        type=float,
        help="Selected endpoint percentile rank at or below which a chimeric k-mer counts as "
             "a mild-binder hit (secondary minimization target). "
             "Default: 2.0%%.")
    group.add_argument(
        "--mrna-min-antigen-length-aa",
        default=15,
        type=int,
        help="Minimum amino-acid window per antigen. Default: 15.")
    group.add_argument(
        "--mrna-max-antigen-length-aa",
        default=25,
        type=int,
        help="Maximum amino-acid window per antigen. Default: 25 "
             "(BioNTech FixVac uses 27mers; 25 is the typical neoantigen "
             "vaccine SLP target).")
    group.add_argument(
        "--mrna-antigens-per-construct",
        default=5,
        type=int,
        help="Antigens packed into a single mRNA construct. Default: 5. "
             "Antigens beyond the cap spill into additional constructs.")
    group.add_argument(
        "--mrna-antigen-content",
        default=None,
        choices=["mutation_spanning", "minimal_epitope"],
        help="Override --antigen-content for mRNA. 'mutation_spanning' "
             "(default if --antigen-content unset) emits 25-aa SLP-style "
             "windows; 'minimal_epitope' emits top MHC ligands as "
             "antigens; concatenated minimal-epitope mRNA "
             "(\"string of beads\") is a first-class design.")
    group.add_argument(
        "--mrna-epitopes-per-antigen",
        default=None,
        type=int,
        help="Override --epitopes-per-antigen for mRNA. Only used when "
             "antigen content is 'minimal_epitope'.")
    group.add_argument(
        "--mrna-max-constructs",
        default=2,
        type=int,
        help="Maximum number of mRNA constructs in the vaccine. "
             "Default: 2 (BioNTech FixVac canonical: 2x pentatope, "
             "10 antigens at 5/construct, Sahin 2017). Set to 1 for "
             "a single construct; raise for broader coverage.")
    group.add_argument(
        "--mrna-candidates-per-slot",
        default=1,
        type=int,
        help="Candidate windows considered per ranked source group. Default: 1. "
             "Distinct emitted sequences occupy separate antigen slots; "
             "identical sequences share a slot and retain all source mappings.")
    group.add_argument(
        "--mrna-max-length-nt",
        default=4000,
        type=int,
        help="Maximum nucleotide length before poly(A) (UTRs + CDS + stop). "
             "Antigens spill into additional constructs when available; an antigen "
             "that cannot fit alone is excluded and reported.")


def add_peptide_output_args(group):
    """Peptide-vaccine design knobs (see vaxrank/peptide.py).

    Output destinations are unified under ``--output-dir`` (see
    ``add_output_args``); only peptide-specific design parameters
    live here.
    """
    group.add_argument(
        "--peptide-mode",
        default="slp",
        # ``type=str.lower`` so SLP / Slp / slp all reach the choice
        # comparison as the lowercase canonical form.
        type=str.lower,
        choices=["slp", "minimal_epitope", "multi_epitope"],
        help="Back-compat shorthand for the orthogonal axes "
             "(--antigen-content + --peptide-antigens-per-construct). "
             "slp (default): mutation_spanning, 1 per construct. "
             "minimal_epitope: minimal_epitope, 1 per construct. "
             "multi_epitope: mutation_spanning, N per construct (set N "
             "via --peptide-antigens-per-construct). Prefer the new "
             "axis flags for new designs.")
    group.add_argument(
        "--peptide-antigen-content",
        default=None,
        choices=["mutation_spanning", "minimal_epitope"],
        help="Override --antigen-content for peptide vaccines. When "
             "set, overrides whatever --peptide-mode would derive.")
    group.add_argument(
        "--peptide-epitopes-per-antigen",
        default=None,
        type=int,
        help="Override --epitopes-per-antigen for peptide vaccines.")
    group.add_argument(
        "--peptide-linker",
        # ``G4Sx3`` is self-documenting: "G4S repeated 3x" =
        # GGGGSGGGGSGGGGS. The shorter alias ``GS3`` and the bare
        # form ``G4S3`` both also parse, but G4S3 means literally
        # ``GGGGSSS`` (4 G + 3 S, GnSm form) and GS3 reads as
        # ambiguous "G + S + 3"; G4Sx3 leaves no doubt about which
        # was meant.
        default="G4Sx3",
        type=_linker_arg,
        help="Linker used in --peptide-mode=multi_epitope (case-insensitive). "
             "Accepts named entries (P2A, AAY, EAAAK, etc.), compositional "
             "forms ((BASE)N or BASExN for repeats, GnSm for n-glycines + "
             "m-serines literal, AnY for n-alanines + Y), and aliases. "
             "Shared with mRNA mode. Default: G4Sx3 = (G4S)3 = "
             "GGGGSGGGGSGGGGS (15 aa, BioNTech FixVac canonical).")
    group.add_argument(
        "--peptide-min-antigen-length-aa",
        default=15,
        type=int,
        help="Minimum amino-acid window per antigen. Default: 15.")
    group.add_argument(
        "--peptide-max-antigen-length-aa",
        default=25,
        type=int,
        help="Maximum amino-acid window per antigen (SLP target). Default: 25.")
    group.add_argument(
        "--peptide-antigens-per-construct",
        default=1,
        type=int,
        help="Antigens per construct. Default: 1 (one antigen per peptide, "
             "the standard SLP layout). Higher values are only meaningful "
             "in --peptide-mode=multi_epitope.")
    group.add_argument(
        "--peptide-max-constructs",
        default=20,
        type=int,
        help="Maximum number of peptide constructs in the vaccine pool. "
             "Default: 20 (the typical PGV-001 personalized peptide vaccine "
             "pool size).")
    group.add_argument(
        "--peptide-candidates-per-slot",
        default=1,
        type=int,
        help="Candidate windows considered per ranked source group. Default: 1. "
             "Distinct emitted sequences occupy separate antigen slots; "
             "identical sequences share a slot and retain all source mappings.")
    group.add_argument(
        "--peptide-n-terminal-acetyl",
        action="store_true",
        default=False,
        help="Mark constructs for N-terminal acetylation in the order form.")
    group.add_argument(
        "--peptide-c-terminal-amide",
        action="store_true",
        default=False,
        help="Mark constructs for C-terminal amidation in the order form.")
    group.add_argument(
        "--peptide-scale-mg",
        default=5.0,
        type=float,
        help="Synthesis scale in mg per peptide for the vendor order form. "
             "Default: 5.0.")
    group.add_argument(
        "--peptide-purity-percent",
        default=95.0,
        type=float,
        help="HPLC purity target (%%) for the vendor order form. Default: 95.0.")
    group.add_argument(
        "--peptide-counterion",
        default="TFA",
        help="Salt form / counterion for the vendor order form "
             "(e.g. TFA, acetate, HCl, free). Default: TFA.")
    group.add_argument(
        "--peptide-num-pools",
        default=1,
        type=int,
        help="Number of formulation injection pools to partition emitted "
             "peptides across (e.g. 4 for clinical SLP multi-site pooling). "
             "When >1, separates peptides competing for the same MHC allele "
             "and balances cysteine count, GRAVY, and net charge. Default: 1.")
    group.add_argument(
        "--peptide-process-profile",
        default=None,
        choices=list(SPPS_PROCESS_PROFILE_NAMES),
        help="SPPS synthesis and formulation process profile preset used for "
             "chemistry-parameterized risk assessment, advisories, and "
             "portfolio delivery forecasting (e.g. gmp_batch_wang, "
             "gmp_batch_2ctc, fast_flow_afps, jpt_spot). Individual chemistry "
             "knobs below override fields on the selected preset. Default: "
             "peptide.manufacturability.process_profile or gmp_batch_wang.")
    group.add_argument(
        "--peptide-synthesis-mode",
        default=None,
        choices=list(SPPS_SYNTHESIS_MODES),
        help="Override SPPS synthesis mode on the active process profile "
             "(batch_fmoc, microwave_fmoc, fast_flow_afps, spot_cellulose).")
    group.add_argument(
        "--peptide-resin",
        default=None,
        choices=list(SPPS_RESINS),
        help="Override solid-phase synthesis resin on the active process "
             "profile (wang, 2ctc, rink_amide, cellulose_ester).")
    group.add_argument(
        "--peptide-coupling",
        default=None,
        choices=list(SPPS_COUPLINGS),
        help="Override activation/coupling chemistry on the active process "
             "profile (uronium_base, carbodiimide_oxyma, pyaop).")
    group.add_argument(
        "--peptide-formulation",
        default=None,
        choices=list(SPPS_FORMULATIONS),
        help="Override formulation storage mode on the active process profile "
             "(lyophilized, aqueous_acidic, aqueous_neutral).")
    group.add_argument(
        "--peptide-pseudoprolines",
        action=BooleanOptionalAction,
        default=None,
        help="Enable/disable Ser/Thr pseudoproline dipeptide mitigation for "
             "on-resin beta-sheet aggregation on the active process profile.")
    group.add_argument(
        "--peptide-backbone-asp-protection",
        action=BooleanOptionalAction,
        default=None,
        help="Enable/disable Asp(OMpe)/Dmb backbone protection against "
             "aspartimide formation on the active process profile.")
    group.add_argument(
        "--peptide-his-boc",
        action=BooleanOptionalAction,
        default=None,
        help="Enable/disable Fmoc-His(Boc)-OH protection against C-terminal "
             "and internal histidine epimerization on the active process profile.")
    group.add_argument(
        "--peptide-max-failure-probability",
        default=None,
        type=float,
        help="Calibrated failure-probability cutoff in (0, 1] for tagging "
             "peptides as high_risk (default: 0.50).")
    group.add_argument(
        "--peptide-manufacturability-rules",
        default=None,
        help="Manufacturability window-selection rule preset ('default' for "
             "data-grounded pepsynth rules, 'openvax-v1' for the historical "
             "2017 10-rule tuple) or comma-separated rule names from "
             "MANUFACTURABILITY_RULE_REGISTRY.")


def add_safety_enforcement_args(arg_parser):
    """Add CLI flags for vaccine safety avoidance, auditing, enforcement, and reports."""
    group = arg_parser.add_argument_group(
        "Safety screening",
        "Default conservative avoidance of Hitlist MS-validated MHC ligands from "
        "highly expressed OncoRef essential-tissue genes, plus opt-in counterfactual "
        "auditing and strict predicted near-self enforcement.",
    )
    register_topic_groups(arg_parser, "safety", [group])
    group.add_argument(
        "--safety-mode",
        choices=("off", "avoid", "audit", "enforce"),
        default=None,
        help="Vaccine safety mode: 'avoid' (default: avoid encoding Hitlist "
             "MS-validated self MHC ligands from highly expressed OncoRef essential "
             "tissues by shifting/trimming windows without dropping candidates), "
             "'off' (disabled), 'audit' (counterfactual safety report without "
             "changing selection), or 'enforce' (strict predicted near-self gating, "
             "exclusion, and fail-closed construct rescanning).",
    )
    group.add_argument(
        "--safety-essential-tissue-tier",
        dest="safety_essential_tissue_tiers",
        action="append",
        choices=("vital", "protected", "manageable", "disposable"),
        default=None,
        metavar="TIER",
        help="OncoRef tissue_tiers severity tier treated as essential in 'avoid' "
             "mode (repeatable; default: vital).",
    )
    group.add_argument(
        "--safety-min-essential-ntpm",
        type=float,
        default=None,
        metavar="NTPM",
        help="Minimum OncoRef HPA consensus RNA expression (nTPM) in an essential "
             "tissue for a gene to count as highly expressed in 'avoid' mode "
             "(default: 50.0).",
    )
    group.add_argument(
        "--safety-min-ms-observations",
        type=int,
        default=None,
        metavar="COUNT",
        help="Minimum Hitlist MS-eluted MHC ligand observations required per "
             "validated self peptide in 'avoid' mode (default: 1).",
    )
    group.add_argument(
        "--safety-match-patient-alleles",
        action=BooleanOptionalAction,
        default=None,
        help="Restrict Hitlist validated self ligands to observations compatible "
             "with the patient's MHC alleles when alleles are provided (default: enabled).",
    )
    group.add_argument(
        "--safety-min-target-score-fraction",
        type=float,
        default=None,
        metavar="FRACTION",
        help="Preferred fraction of baseline target-epitope score retained when "
             "shifting/trimming windows to avoid validated self epitopes (default: 0.95).",
    )
    group.add_argument(
        "--safety-hitlist-release",
        dest="safety_hitlist_release_path",
        default=None,
        metavar="DIR",
        help="Optional path to a local Hitlist v2 release or v1 dataset bundle "
             "directory for validated self-ligand lookup (default: auto-discover "
             "local HITLIST_DATA_DIR without downloading).",
    )
    group.add_argument(
        "--safety-binding-percentile-max",
        type=float,
        default=None,
        help="Maximum MHC binding percentile rank (0..100] counted as an emitted or "
             "vital-organ risk ligand (default: 1.0).",
    )
    group.add_argument(
        "--safety-presentation-percentile-max",
        type=float,
        default=None,
        help="Maximum MHC presentation percentile rank (0..100] counted as an emitted or "
             "vital-organ risk ligand (default: 1.0).",
    )
    group.add_argument(
        "--safety-model-combination",
        choices=("union", "any", "intersection", "all"),
        default=None,
        help="How binding and presentation rank thresholds combine: 'union'/'any' "
             "(default) or 'intersection'/'all'.",
    )
    group.add_argument(
        "--safety-min-distance",
        type=int,
        default=None,
        help="Minimum non-conservative Hamming distance from a vital-organ risk "
             "ligand required to pass (default: 2; distance 0 or 1 fails).",
    )
    group.add_argument(
        "--safety-conservative-min-distance",
        type=int,
        default=None,
        help="Minimum Hamming distance required when any differing residue pair is "
             "conservative (default: 3; conservative distance 2 such as Leu/Ile fails).",
    )
    group.add_argument(
        "--safety-conservative-blosum62-min-score",
        type=int,
        default=None,
        help="BLOSUM62 score threshold classifying a substitution as conservative "
             "(default: 2; includes Leu/Ile).",
    )
    group.add_argument(
        "--safety-conservative-pair",
        dest="safety_additional_conservative_pairs",
        action="append",
        default=None,
        metavar="AA1AA2",
        help="Extra symmetric residue pair treated as conservative (e.g. DE; repeatable).",
    )
    group.add_argument(
        "--safety-allow-shift",
        action=BooleanOptionalAction,
        default=None,
        help="Enable/disable fixed-length window shifts during safety repair (default: enabled).",
    )
    group.add_argument(
        "--safety-allow-trim",
        action=BooleanOptionalAction,
        default=None,
        help="Enable/disable shorter trimmed windows when no safe shift exists (default: enabled).",
    )
    group.add_argument(
        "--safety-max-shift-aa",
        type=int,
        default=None,
        help="Optional maximum shift distance in amino acids during window repair (default: unbounded).",
    )
    group.add_argument(
        "--safety-min-repaired-length-aa",
        type=int,
        default=None,
        help="Minimum amino-acid length allowed when trimming an unsafe window (default: 15).",
    )
    group.add_argument(
        "--safety-rescan-final-construct",
        action=BooleanOptionalAction,
        default=None,
        help="Rescan final peptide SLPs and translated mRNA ORFs after assembly (default: enabled).",
    )
    group.add_argument(
        "--safety-cta-set",
        choices=("screened", "unfiltered"),
        default=None,
        help="OncoRef CTA gene set excluded from negative vital-organ source proteins: "
             "'screened' (default) or 'unfiltered'.",
    )
    group.add_argument(
        "--safety-tissue-group",
        dest="safety_tissue_groups",
        action="append",
        default=None,
        metavar="GROUP",
        help="OncoRef HPA safety tissue group to include (repeatable; default: all groups).",
    )
    group.add_argument(
        "--safety-additional-tissue",
        dest="safety_additional_tissues",
        action="append",
        default=None,
        metavar="TISSUE",
        help="Extra source-native HPA tissue name added to vital-organ risk screening (repeatable).",
    )
    group.add_argument(
        "--safety-excluded-tissue",
        dest="safety_excluded_tissues",
        action="append",
        default=None,
        metavar="TISSUE",
        help="Source-native HPA tissue name excluded from vital-organ risk screening (repeatable).",
    )
    group.add_argument(
        "--output-safety-exclusions-html",
        default=None,
        metavar="HTML",
        help="Destination path for the counterfactual safety-exclusion HTML report.",
    )
    group.add_argument(
        "--output-safety-exclusions-csv",
        default=None,
        metavar="CSV",
        help="Destination path for the counterfactual safety-exclusion CSV table.",
    )
    group.add_argument(
        "--output-safety-audit-json",
        default=None,
        metavar="JSON",
        help="Destination path for the full counterfactual safety-audit JSON artifact.",
    )


def add_supplemental_report_args(arg_parser):
    report_args_group = arg_parser.add_argument_group("Supplemental report options")
    register_topic_groups(arg_parser, "output", [report_args_group])
    report_args_group.add_argument(
        '--report-candidate-details', action='store_true',
        help='Lead with detailed candidate windows and epitope tables; put products in an appendix. '
             'The default shows emitted products and a compact candidate ranking.')
    report_args_group.add_argument(
        '--interactive-review-html', action='store_true', default=False,
        help='Embed a self-contained, zero-server interactive Tumor Board review '
             'workspace in the HTML report (filter/sort, Accept/Review/Reject '
             'toggles, notes, and one-click export of tumor_board_overrides.json).')



def check_args(args):
    """Fail fast when no primary --output-* flag is set, or when
    type-specific companion flags don't match --vaccine-type.

    Every output path is opt-in via its own flag; there is no default
    destination. Without this guard a user can run a long pipeline (or
    a LENS / pVACseq import) and end up with nothing on disk — exactly
    the surprise we want to prevent.
    """
    if not any(getattr(args, attr, '') for _, attr, _ in _PRIMARY_OUTPUT_FLAGS):
        flag_lines = "\n".join(
            "  %-32s %s" % (flag, purpose)
            for flag, _, purpose in _PRIMARY_OUTPUT_FLAGS)
        raise ValueError(
            "No output path specified. Pass at least one of the "
            "following flags so vaxrank knows where to write "
            "results:\n%s" % flag_lines)

    limit = getattr(args, 'output_epitopes_max_rank', None)
    if limit is not None:
        if limit < 1:
            raise ValueError('--output-epitopes-max-rank must be a positive integer')
        if getattr(args, 'input_json_file', None):
            raise ValueError('--output-epitopes-max-rank requires prediction evidence, unavailable in legacy JSON')
        if not (getattr(args, 'output_epitopes', None) or getattr(args, 'output_neoepitope_report', None)
                or (getattr(args, 'output_dir', None) and not getattr(args, 'no_output_epitopes', False))):
            raise ValueError('--output-epitopes-max-rank requires --output-epitopes or --output-neoepitope-report')
    from .entry_point import validate_output_path_collisions

    validate_output_path_collisions(args)
    policy_dir = getattr(args, 'output_policy_dir', None)
    if policy_dir and getattr(args, 'input_json_file', None):
        raise ValueError('--output-policy-dir requires a native selection policy, unavailable in ranked JSON')
    if policy_dir and os.path.isfile(policy_dir):
        raise ValueError('--output-policy-dir must be a directory, not an existing file')

    max_sources = getattr(args, 'max_sources', None)
    if max_sources is not None and (isinstance(max_sources, bool) or max_sources < 0):
        raise ValueError(
            f"--max-sources must be a non-negative integer, got {max_sources!r}"
        )
    if not getattr(args, 'input_json_file', None) and hasattr(args, 'min_epitope_score'):
        from .epitope_config_args import epitope_config_from_args
        epitope_config_from_args(args)

    from ..cta_input import validate_cta_args
    from ..antigen_input import validate_antigen_args
    validate_cta_args(args)
    validate_antigen_args(args)

    if getattr(args, 'input_json_file', None) and getattr(args, 'hitlist_local_evidence', False):
        raise ValueError('--hitlist-local-evidence requires candidate predictions; '
                         'legacy ranked JSON cannot be rescored. Use --external-input.')
    if getattr(args, 'input_json_file', None) and getattr(args, 'output_epitopes', None):
        raise ValueError('Legacy ranked JSON has no complete native prediction dataset. '
                         'Use --external-input for replayable native evidence export.')

    from ..external_rescoring import cta_gene_expression_path

    has_direct_variants = any(
        getattr(args, name, None) for name in ('vcf', 'maf', 'variant', 'json_variants')
    )
    has_rna_alignments = bool(
        getattr(args, 'bam', None)
        or getattr(args, 'rna_sample', None)
        or getattr(args, 'rna_samples', None)
    )
    if getattr(args, 'output_isovar_csv', None) and not has_direct_variants:
        raise ValueError(
            "--output-isovar-csv requires direct variant inputs (--vcf, --maf, "
            "--variant, or --json-variants); it is unavailable for imported reports."
        )
    if getattr(args, 'output_rna_candidates', None):
        if not has_direct_variants:
            raise ValueError(
                "--output-rna-candidates requires direct variant inputs (--vcf, --maf, "
                "--variant, or --json-variants) with RNA alignments (--bam); "
                "RNA reconstruction is unavailable for imported reports."
            )
        if not has_rna_alignments:
            raise ValueError(
                "--output-rna-candidates requires tumor RNA alignments (--bam or "
                "--sample-manifest); RNA reconstruction is unavailable in DNA-only mode."
            )
    if getattr(args, 'output_effects_json', None) and not has_direct_variants:
        raise ValueError(
            "--output-effects-json requires direct variant inputs (--vcf, --maf, "
            "--variant, or --json-variants); Varcode DNA annotation is unavailable "
            "for imported reports."
        )
    if getattr(args, 'output_phase_refined_effects_json', None):
        if not has_direct_variants:
            raise ValueError(
                "--output-phase-refined-effects-json requires direct variant inputs "
                "(--vcf, --maf, --variant, or --json-variants) with RNA alignments "
                "(--bam); RNA phase refinement is unavailable for imported reports."
            )
        if not has_rna_alignments:
            raise ValueError(
                "--output-phase-refined-effects-json requires tumor RNA alignments "
                "(--bam or --sample-manifest); RNA phase refinement is unavailable "
                "in DNA-only mode."
            )
    if getattr(args, 'output_topiary_tsv', None) and getattr(args, 'input_json_file', None):
        raise ValueError(
            "--output-topiary-tsv requires direct or native/external prediction inputs; "
            "it is unavailable for legacy --input-json-file replays."
        )
    if getattr(args, 'output_passing_variants_csv', None) and getattr(args, 'input_json_file', None):
        raise ValueError(
            "--output-passing-variants-csv requires direct variant inputs or a saved "
            "native prediction dataset carrying direct_sources; it is unavailable for legacy JSON."
        )
    cancer_type = getattr(args, 'cancer_type', None)
    if cancer_type is not None:
        from oncoref.cancer_types import cancer_lineage_group, resolve_cancer_type
        args.cancer_type = resolve_cancer_type(cancer_type)
        args.cancer_lineage = cancer_lineage_group(args.cancer_type)
    is_cta_expr = bool(cta_gene_expression_path(args))
    gene_expr_table = None if is_cta_expr else getattr(args, 'gene_expression', None)
    ref_fallback = getattr(args, 'reference_fallback', None)
    fallback_min_alt_reads = getattr(args, 'fallback_min_alt_reads', None)
    min_proxy_expression_tpm = getattr(args, 'min_proxy_expression_tpm', None)
    min_flank_aa = getattr(args, 'min_flank_aa', None)
    if fallback_min_alt_reads is not None and fallback_min_alt_reads < 1:
        raise ValueError(
            f"--fallback-min-alt-reads must be a positive integer; got {fallback_min_alt_reads!r}."
        )
    if min_proxy_expression_tpm is not None and (
        not math.isfinite(min_proxy_expression_tpm) or min_proxy_expression_tpm < 0
    ):
        raise ValueError(
            f"--min-proxy-expression-tpm must be a finite non-negative number; "
            f"got {min_proxy_expression_tpm!r}."
        )
    if min_flank_aa is not None:
        if min_flank_aa < 1:
            raise ValueError(f"--min-flank-aa must be a positive integer; got {min_flank_aa!r}.")
        if not getattr(args, 'bam', None):
            raise ValueError("--min-flank-aa requires --bam.")
    if getattr(args, 'cram_reference', None) and not getattr(args, 'bam', None):
        raise ValueError("--cram-reference requires --bam.")
    if (
        getattr(args, 'gene_expression_id_column', None)
        or getattr(args, 'gene_expression_value_column', None)
    ) and not gene_expr_table:
        raise ValueError(
            "--gene-expression-id-column and --gene-expression-value-column require "
            "--gene-expression."
        )
    if cancer_type and not getattr(args, 'gene_expression', None):
        if getattr(args, 'bam', None):
            raise ValueError(
                "Cohort expression from --cancer-type cannot be combined with --bam. "
                "Omit --bam when using whole-gene cohort proxy expression for DNA-only runs, "
                "or supply --gene-expression for patient bulk-RNA fallback on zero-read loci."
            )
        if not has_direct_variants:
            raise ValueError(
                "--cancer-type requires direct somatic variant input "
                "(--vcf, --maf, --variant, or --json-variants)."
            )
        if ref_fallback == 'never':
            raise ValueError(
                "--cancer-type conflicts with --reference-fallback never."
            )
        if ref_fallback is None:
            args.reference_fallback = 'always'
            ref_fallback = 'always'
    if gene_expr_table and has_direct_variants:
        if ref_fallback == 'never':
            raise ValueError("--gene-expression for direct variants conflicts with --reference-fallback never.")
        if ref_fallback is None:
            args.reference_fallback = 'always'
            ref_fallback = 'always'
    if (
        has_direct_variants
        and not getattr(args, 'bam', None)
        and ref_fallback != 'always'
    ):
        raise ValueError(
            "No --bam file supplied. Pass --bam for tumor RNA-seq support, or pass "
            "--reference-fallback always (optionally with --gene-expression or "
            "--cancer-type) to translate somatic variants from DNA annotation alone."
        )

    # ``--output-dir`` is contractually a directory; the file-path
    # form was removed when single-file outputs went away. Reject
    # paths that point at an existing file or look like a FASTA
    # (``out.fasta``) so the user sees the mismatch immediately
    # rather than burning ranking time and crashing in the writer.
    _reject_output_dir_misuse(args)


# Suffixes that look like a single-file output but ``--output-dir``
# always wants a directory; same set ``mrna.py`` enforces locally for
# its own writer, hoisted here so both writers get the check.
#
# Scoped narrowly to FASTA-family extensions and archive containers:
# those are the formats this tree actually emits or that a user is
# reasonably likely to mistake for a vaccine output. Tabular suffixes
# (``.json`` / ``.csv`` / ``.tsv`` / ``.txt``) are deliberately *not*
# included — those happen to be common directory names too (e.g.
# ``runs/csv/`` for batch job outputs), and rejecting them
# unconditionally trips users who picked a sensible directory name.
# Mistakes in the tabular space surface as soon as the writer tries
# to ``os.makedirs`` an existing file (caught by the ``isfile`` check
# above).
_OUTPUT_DIR_REJECTED_SUFFIXES = (
    '.fasta', '.fa', '.fna', '.ffn', '.fas',
    '.zip', '.tar')


def _reject_output_dir_misuse(args):
    """Catch the "user passed a file path to --output-dir" case
    early. Three rejection categories:

    1. The path already exists and is a file (vaxrank would
       ``os.makedirs(path)`` and crash deep in the writer).
    2. The path doesn't exist but ends in a suffix that strongly
       suggests a single-file target — ``out.fasta``, ``out.zip``,
       etc. (See ``_OUTPUT_DIR_REJECTED_SUFFIXES`` for the exact
       list — kept narrow so common directory names like
       ``runs/csv/`` aren't rejected.) Better to refuse than create
       a directory called ``out.fasta/``.
    3. (Multi-mode-only) the path resolves to a sub-path of an
       existing modality subdir — handled by the writers.
    """
    import os
    output_dir = getattr(args, 'output_dir', '') or ''
    if not output_dir:
        return
    if os.path.isfile(output_dir):
        raise ValueError(
            "--output-dir points at an existing file (%r); the flag "
            "wants a directory. Pass a directory path or a path that "
            "doesn't exist yet." % output_dir)
    if any(output_dir.lower().endswith(s)
           for s in _OUTPUT_DIR_REJECTED_SUFFIXES):
        raise ValueError(
            "--output-dir is %r, which looks like a single-file "
            "target. Vaxrank picks canonical filenames inside the "
            "directory (vaccine.fasta / cds.fasta / manifest.json / "
            "etc.); pass a directory path instead (e.g. drop the "
            "suffix)." % output_dir)


def require_annotations_for_template_reports(args, ranked):
    """Require annotation context for the mutation rows a report will render.

    Native nonmutation antigens render their retained source provenance.
    Native mutation fragments can retain their own transcript/reference
    context, independently of the current CLI's Ensembl release argument.
    """
    from varcode import Variant

    needs_transcripts = any(
        getattr(args, attr, '') for attr in (
            'output_ascii_report',
            'output_html_report',
            'output_pdf_report',
        )
    )
    if not needs_transcripts or not getattr(args, 'report_candidate_details', False):
        return
    if getattr(args, 'ensembl_release', None) is not None:
        return
    mutations = [source for source, peptides in ranked
                 if isinstance(source, Variant) and peptides
                 and not peptides[0].mutant_protein_fragment.supporting_reference_transcripts]
    if not mutations:
        return
    from ..external_rescoring import external_inputs
    lens_path = next((path for fmt, path in external_inputs(args) if fmt == 'lens'), None)
    # Try to infer the build from the LENS file so the hint can name
    # a plausible release. pVACseq aggregates don't carry a build
    # marker we can read here. Be honest about uncertainty:
    # ``origin_descriptor`` only pins the build (GRCh37 vs GRCh38),
    # not the Ensembl release — a build spans many releases. We
    # suggest something the user *already has installed* via the
    # pyensembl cache, falling back to the canonical build-final
    # release (GRCh37 → 75) when nothing is installed.
    hint = " Pass --ensembl-release N to populate them."
    if lens_path:
        from ..external_input import (
            infer_genome_build_from_lens,
            installed_ensembl_releases_for_build,
            _BUILD_TO_CANONICAL_RELEASE)
        try:
            build = infer_genome_build_from_lens(lens_path)
        except Exception:
            build = None
        if build:
            installed = installed_ensembl_releases_for_build(build)
            if installed:
                # Suggest the latest installed release for this build
                # — it's a real candidate the user can use without
                # downloading anything. Show the full list so they
                # know what else is available.
                hint = (
                    " The LENS file's origin_descriptor looks like "
                    "%s; you have these %s releases installed: %s. "
                    "Try --ensembl-release %d (or whichever matches "
                    "the build LENS used)."
                    % (build, build, installed, installed[-1]))
            elif build in _BUILD_TO_CANONICAL_RELEASE:
                # GRCh37 has a canonical "last release" (75); GRCh38
                # doesn't — we don't pick a number out of thin air.
                rel = _BUILD_TO_CANONICAL_RELEASE[build]
                hint = (
                    " The LENS file's origin_descriptor looks like "
                    "%s; the canonical final %s release is %d. "
                    "Install with `pyensembl install --release %d "
                    "--reference-name %s`."
                    % (build, build, rel, rel, build))
            else:
                hint = (
                    " The LENS file's origin_descriptor looks like "
                    "%s, but no %s releases are installed in your "
                    "pyensembl cache. Install one with `pyensembl "
                    "install --release N --reference-name %s` "
                    "(N must match the build LENS used)."
                    % (build, build, build))
    raise ValueError(
        "Template report(s) include %d mutation antigen(s) without retained "
        "transcript annotation and no --ensembl-release set (%s). Transcript "
        "effect annotations would be empty (rendered as '—'), so "
        "vaxrank refuses to write a degraded report.%s" % (
            len(mutations), ', '.join(v.short_description for v in mutations[:3]), hint))


def add_external_output_args(output_group):
    output_group.add_argument(
        '--output-antigens', metavar='JSON',
        help='Experimental: export resolved source antigens and admission evidence, without predictions.')
    output_group.add_argument(
        "--output-input-predictions", default=None,
        help="Also save original candidate predictions in Vaxrank's native Parquet/TSV/CSV "
             "format, including unknown versions and comparator provenance.")


def add_external_rescoring_args(arg_parser, *, config_group=None):
    imports_group = arg_parser.add_argument_group("Imported reports, fusions & expression")
    register_topic_groups(arg_parser, "imports", [imports_group])
    host_group = config_group
    if host_group is None:
        host_group = arg_parser.add_argument_group("Configuration & host reference")
        register_topic_groups(arg_parser, "config", [host_group])

    imports_group.add_argument('--cta-sequence-bundle', metavar='PATH',
        help='Verified OncoRef sequence bundle for CTA peptide targeting. Use current for the installed '
             'bundle. Unsafe matches are excluded; unresolved matches require review. Saved decisions replay offline.')
    imports_group.add_argument('--cta-target-policy',
        choices=('sequence_bundle', 'target_selection', 'target_selection_cancer_antigens'),
        default=None,
        help='OncoRef CTA target policy layered over --cta-sequence-bundle: sequence_bundle (default), '
             'target_selection (confirmed CTA only), or target_selection_cancer_antigens (CTA + Cancer Antigen only).')
    host_group.add_argument('--host-reference', metavar='SNAPSHOT',
                            help='Experimental: ORFdata host proteome snapshot, including selected extra ORFs.')
    host_group.add_argument('--reference-context', metavar='JSON',
                            help='Experimental: ORFdata ReferenceContext JSON for direct variants with a custom genome.')
    host_group.add_argument('--host-species', metavar='SPECIES',
                            help='Host species name or NCBI taxonomy ID, e.g. mouse. Derived from the reference '
                                 'when available; an explicit declaration must agree.')
    host_group.add_argument('--host-taxon-id', type=int,
                            help='Experimental: numeric alias for --host-species.')
    host_group.add_argument('--mhc-species', nargs='+', metavar='SPECIES',
                            help='Experimental: intended MHC species names or taxonomy IDs, e.g. human for an HLA mouse. '
                                 'Defaults to the known host species; does not change its reference.')
    imports_group.add_argument('--input-antigens', metavar='JSON',
                            help='Experimental: predict and design from a unified antigen dataset with explicit admission evidence.')
    imports_group.add_argument('--input-isovar', action='append', default=None, metavar='JSON',
                            help='Predict from an Isovar result or vaxrank.isovar_input.v1 request (repeatable). '
                                 'Controls: --set isovar.sources.FAMILY.admission.allow_partial=true, '
                                 'or source-specific reconstruction controls in the input file.')
    imports_group.add_argument('--fusions', action='append', default=None, metavar='PATH',
                            help='RNA fusion caller table (Arriba, STAR-Fusion, generic/pVACfuse/INTEGRATE TSV) '
                                 'or Isovar fusion JSON (format auto-detected; repeatable; no --bam required).')
    imports_group.add_argument('--min-fusion-reads', type=int, default=None, metavar='N',
                            help='Minimum supporting junction/spanning read count required to retain a fusion from --fusions.')
    imports_group.add_argument('--fusion-padding', type=int, default=None, metavar='AA',
                            help='Optional amino-acid flank padding around the fusion junction for --fusions.')
    imports_group.add_argument(
        '--cancer-type',
        metavar='CANCER_TYPE',
        help="OncoRef code or name (e.g. SKCM or melanoma). With --gene-expression, "
             "record cancer type and lineage as context only. For DNA-only variants "
             "without a patient table, use OncoRef whole-gene cohort median TPM "
             "as a proxy and enable --reference-fallback always.")
    imports_group.add_argument(
        '--gene-expression',
        default=None,
        metavar='PATH',
        help='Patient bulk-RNA gene-level expression table (TSV/CSV, e.g. Salmon, Kallisto, '
             'STAR, or Cufflinks TPM). With direct variants (--vcf/--maf/--variant), supplies '
             'expression for zero-read loci (defaults --reference-fallback to always, even with --bam). '
             'With --fusions, attaches whole-gene '
             'expression; standalone with --cta-* options, runs patient CTA expression targeting.',
    )
    imports_group.add_argument(
        '--gene-expression-id-column',
        default=None,
        metavar='COL',
        help='Optional gene ID or symbol column name in --gene-expression (auto-detected by default).',
    )
    imports_group.add_argument(
        '--gene-expression-value-column',
        default=None,
        metavar='COL',
        help='Optional linear TPM column name in --gene-expression (auto-detected by default, '
             'e.g. tpm, ntpm, tpm_unstranded; non-TPM columns such as counts, FPKM, RPKM, CPM, '
             'or log-TPM are rejected).',
    )
    cta = arg_parser.add_argument_group('Patient CTA expression input')
    register_topic_groups(arg_parser, "cta", [cta])
    cta.add_argument(
        '--cta-expression-level',
        choices=('gene', 'transcript'),
        help="Measurement level of the patient CTA expression table: 'gene' or 'transcript'.")
    for name, help_text in (
        ('id-column', 'Identifier column: human Ensembl IDs, or NCBI Gene/versioned RefSeq IDs for a mapped species reference.'),
        ('value-column', 'Patient expression measurement column.'),
        ('expression-unit', 'Declared measurement units, e.g. TPM.'),
        ('sample-id', 'Patient sample identity.'),
        ('expression-source', 'Expression producer, e.g. Salmon.'),
        ('expression-version', 'Expression producer version.'),
        ('expression-assay', 'Assay declaration, e.g. bulk RNA-seq.'),
    ):
        cta.add_argument('--cta-' + name, help=help_text)
    cta.add_argument('--cta-min-expression', type=float,
                     help='Positive admission minimum in the declared units (explicitly required).')
    cta.add_argument('--cta-exclude-gene-pattern', action='append',
                     help='Target exclusion glob; repeat to replace the default MAGE*.')
    cta.add_argument('--cta-no-gene-exclusions', action='store_true',
                     help='Explicitly disable target gene exclusions without changing the self reference.')
    cta.add_argument('--cta-allow-gene', action='append',
                     help='Exact target exclusion exception; repeat to replace the default MAGEA4.')
    cta.add_argument('--hitlist-evidence-bundle', metavar='DIRECTORY',
                     help='Verified portable Hitlist CTA-expression evidence bundle; overrides automatic local MS evidence.')
    cta.add_argument('--output-cta-admission', metavar='JSON',
                     help='Save admission decisions for one CTA input. With multiple CTA inputs, --output-dir writes separate files.')
    host_group.add_argument(
        "--index-native-references", action="store_true", default=False,
        help="Prepare verified bundled annotation indexes for native input reports. "
             "Uses local resources only; unnecessary for scoring or construct replay.")
    imports_group.add_argument(
        "--input-manifest", default=None, metavar="PATH",
        help="YAML/JSON manifest listing inputs and their shared patient, "
             "reference_assembly and mhc_alleles, with sample/library details per input. "
             "Experimental antigens, fusions and cta_expression entries can mix new sequences "
             "and expression with saved evidence. "
             "Required when combined reports do not declare their own scope. "
             "Required with direct variants plus other sources; shared declarations also apply to "
             "direct inputs, with optional direct sample/library scope. "
             "Not needed for VCF + BAM alone or a single report.")
    imports_group.add_argument(
        "--external-input", action="append", default=None, metavar="PATH",
        help="External epitope report or saved native evidence file (LENS, pVACseq, Exacto, "
             "Topiary TSV/CSV/Parquet, Vaxrank native epitopes, or fusion table; format auto-detected "
             "from headers, or explicit FORMAT=PATH). Repeat to rank inputs together; use "
             "--input-manifest when their patient, reference assembly or genotype is not declared.")
    imports_group.add_argument(
        "--external-policy",
        choices=("keep", "augment", "rescore"),
        default="keep",
        help="Scoring policy for --external-input: 'keep' original prediction values (default), "
             "'augment' with additional predictor features while retaining original measurements, "
             "or 'rescore' legacy report predictions with fresh exact-window predictions.")
    imports_group.add_argument(
        '--external-prediction-prefix', default=None,
        help='Required unique feature namespace for --external-policy augment. '
             'Select added features through the existing epitope DSL configuration.')
    imports_group.add_argument(
        '--external-peptide-only', action='store_true', default=False,
        help='Explicitly predict selected external peptides without flank context. '
             'Required for flank-dependent models when either flank is unknown.')
    imports_group.add_argument(
        "--duplicate-candidates", choices=("error", "best", "worst"), default=None,
        help="Topiary observation selection when the same candidate has differing scores: "
             "require agreement (default), or explicitly choose the best/worst observation.")


def external_input_arg_parser():
    """Parser for --external-input / --fusions / --input-isovar / --gene-expression mode (no BAM/VCF required)."""
    arg_parser = _ConciseErrorParser(
        prog="vaxrank",
        description=(
            "Score and rank pre-computed epitope predictions, RNA fusions, "
            "Isovar reconstructions, or CTA expression tables."),
        epilog=EXAMPLES,
        formatter_class=ExamplesHelpFormatter,
    )
    arg_parser.add_argument(
        '--version',
        action='version',
        version='Vaxrank %s' % (__version__,))
    config_group = arg_parser.add_argument_group("Configuration & host reference")
    register_topic_groups(arg_parser, "config", [config_group])
    config_group.add_argument(
        "--config", action="append", default=None,
        help="YAML path or builtin:NAME; repeat to overlay configurations.")
    add_config_override_args(config_group)
    config_group.add_argument(
        "--genome",
        default=None,
        help="Reference assembly (e.g. GRCh38 or GRCm38) or human Ensembl release (e.g. 115). "
             "With --ensembl-release, requires a matching assembly and any explicit "
             "release pin (e.g. GRCh38:93).")
    # Mutation reports need annotation; native inputs may retain it already.
    config_group.add_argument(
        "--ensembl-release",
        default=None,
        type=int,
        help="Ensembl release for resolving transcript IDs (e.g. 75, 102). "
             "Required for mutation ASCII/HTML/PDF reports without retained "
             "transcript annotation; match the input annotation release. "
             "Must agree with any explicit --genome release pin. "
             "Native nonmutation antigen reports use their source provenance.")
    add_nc_orf_catalog_arg(config_group)
    add_external_rescoring_args(arg_parser, config_group=config_group)
    capture_topic_groups(arg_parser, "predict", add_vaxrank_mhc_args, predictor_required=False)
    advanced_group = arg_parser.add_argument_group("Advanced options")
    register_topic_groups(arg_parser, "advanced", [advanced_group])
    add_prediction_cache_arg(advanced_group)
    output_group, annotation_group = add_output_args(arg_parser)
    add_external_output_args(output_group)
    # Vaccine-peptide options apply to external inputs exactly as they do to
    # the VCF pipeline: the construct window, how many target epitopes it
    # keeps, and how it is scored are all vaccine-design decisions, not
    # properties of where the predictions came from.
    capture_topic_groups(arg_parser, "design", add_vaccine_peptide_args)
    add_safety_enforcement_args(arg_parser)
    # Template reports (ASCII / HTML / PDF) work on this path too once
    # transcripts are resolved (#268). The supplemental + optional groups
    # contribute the namespace shape ``TemplateDataCreator`` expects
    # (manufacturability / wt_epitopes).
    add_hitlist_args(annotation_group)
    add_optional_output_args(arg_parser, output_group)
    add_supplemental_report_args(arg_parser)
    capture_topic_groups(arg_parser, "predict", add_epitope_prediction_args)
    return arg_parser


def add_config_override_args(arg_parser):
    arg_parser.add_argument(
        "--config-value", "--set",
        dest="config_set_overrides",
        action=_ConfigOverrideAction,
        override_kind="set",
        default=None,
        metavar="PATH=VALUE",
        help=(
            "Override a config value using dotted.path=value. VALUE is parsed as "
            "YAML, so numbers, booleans, null, lists, and maps are supported."
        ),
    )
    arg_parser.add_argument(
        "--config-text",
        dest="config_expr_overrides",
        action=_ConfigOverrideAction,
        override_kind="expr",
        default=None,
        metavar="PATH=EXPR",
        help=(
            "Override a config value using dotted.path=text without YAML parsing. "
            "The right-hand side is stored as a raw string."
        ),
    )


_RUN_FLAGS = ("--vcf", "--maf", "--variant", "--json-variants", "--bam", "--sample-manifest")

_IMPORT_FLAGS = (
    "--external-input", "--fusions", "--input-manifest", "--gene-expression",
    "--input-antigens", "--input-isovar")

_MODE_DESCRIPTIONS = {
    "replay": "the re-rendering of a saved run",
    "run": "a variant and RNA run",
    "import": "the import of a pre-computed report",
}


def infer_mode(args_list):
    """Return ``(mode, trigger)``: which parser a command line selects, and why.

    ``trigger`` is the first flag that decided the mode, or None when no flag
    did and the command line defaults to the variant and RNA run.
    """
    flags = [arg.split("=", 1)[0] for arg in args_list if arg.startswith("--")]
    for flag in flags:
        if flag == "--input-json-file":
            return "replay", flag
    for flag in flags:
        if flag in _RUN_FLAGS:
            return "run", flag
    for flag in flags:
        if flag in _IMPORT_FLAGS:
            return "import", flag
    return "run", None


def choose_arg_parser(args_list):
    """Parser for a command line, chosen by the flags it contains."""
    mode, trigger = infer_mode(args_list)
    if mode == "replay":
        parser = cached_run_arg_parser()
    elif mode == "import":
        parser = external_input_arg_parser()
    else:
        parser = make_vaxrank_arg_parser()
    if trigger:
        # The flag sets differ by mode, so an error can be a surprise: say
        # which mode the flags selected and why — and call out mixed inputs
        # directly when flags from another mode were also passed (#766).
        flags = [arg.split("=", 1)[0] for arg in args_list if arg.startswith("--")]
        note = "Read as %s because %s was given." % (_MODE_DESCRIPTIONS[mode], trigger)
        if mode == "run":
            mixed = next((flag for flag in flags if flag in _IMPORT_FLAGS), None)
            if mixed:
                note += (
                    " Drop %s to import %s on its own, or supply --mhc-predictor"
                    " to combine both inputs."
                ) % (trigger, mixed)
        elif mode == "replay":
            mixed = next(
                (flag for flag in flags if flag in _RUN_FLAGS or flag in _IMPORT_FLAGS),
                None,
            )
            if mixed:
                note += " Saved JSON replay cannot be combined with %s; run them separately." % mixed
        parser._mode_note = note + "\n"
    return parser


def parse_vaxrank_args(args_list):
    arg_parser = choose_arg_parser(args_list)
    argcomplete.autocomplete(arg_parser)
    check_unknown_flags(arg_parser, args_list)
    parsed = arg_parser.parse_args(args_list)
    # Record supplied destinations, including values equal to defaults,
    # aliases, abbreviations and --option=value. Value comparison alone
    # cannot distinguish an explicit reset from an omitted option.
    explicit = set()
    explicit_flags = {}
    option_actions = {name: action for action in arg_parser._actions
                      for name in action.option_strings}
    for token in args_list:
        if token == '--':
            break
        option = token.split('=', 1)[0]
        action = option_actions.get(option)
        if action is not None:
            explicit.add(action.dest)
            explicit_flags[action.dest] = option
        elif arg_parser.allow_abbrev and option.startswith('--'):
            # Parsing already succeeded, so a long-option abbreviation
            # resolves to one action. Do not call _parse_optional: its
            # return format differs across supported Python versions.
            matched_options = [(name, a) for name, a in option_actions.items()
                               if name.startswith(option)]
            matches = {a.dest for _, a in matched_options}
            if len(matches) == 1:
                explicit.update(matches)
                explicit_flags[next(iter(matches))] = matched_options[0][0]
    parsed._explicit_cli_args = explicit
    parsed._explicit_cli_flags = explicit_flags
    # Keep defaults for summaries and library callers which construct their
    # own Namespace rather than going through this parser.
    #
    # Apply ``action.type`` to string defaults the same way argparse
    # does at parse time — otherwise the snapshot stores the raw
    # default (e.g. ``'G4Sx3'``) while ``args.peptide_linker`` holds
    # the type-converted form (``'G4SX3'`` after _linker_arg
    # uppercases), and the equality check falsely flags the
    # unmodified default as user-supplied.
    defaults = {}
    for a in arg_parser._actions:
        if not a.dest or a.dest == 'help':
            continue
        val = a.default
        if isinstance(val, str) and a.type and callable(a.type):
            try:
                val = a.type(val)
            except Exception:
                pass
        defaults[a.dest] = val
    parsed._parser_defaults = defaults
    if hasattr(parsed, 'bams'):
        if parsed.rna_combine_alignment_files and not parsed.pooled_sample_id:
            parsed.pooled_sample_id = parsed.rna_sample_id
        if (parsed.bams or parsed.sample_manifest is not None or parsed.pooled_sample_id is not None
                or parsed.rna_multiple_samples or parsed.rna_combine_alignment_files):
            manifest = sample_manifest_from_args(parsed)
            if manifest is not None:
                if len(manifest.samples) == 1 and not parsed.rna_multiple_samples:
                    select_rna_sample(parsed, manifest.samples[0])
                else:
                    parsed.rna_samples = manifest.samples
                    parsed.bam = None  # No single alignment represents this cohort.
        del parsed.bams
        controls = normal_rna_kwargs_from_args(parsed)
        if controls and not getattr(parsed, 'rna_samples', None):
            if not parsed.bam:
                raise ValueError("--normal-bam requires tumor --bam or --sample-manifest")
            from isovar import normal_rna_paths

            sid = parsed.rna_sample_id or "sample"
            paths = normal_rna_paths(
                parsed.normal_bam, parsed.normal_cram_reference, sample_ids=[sid],
                tumor_paths=[parsed.bam] if isinstance(parsed.bam, str) else parsed.bam,
            )
            vars(parsed).update(paths[sid])
    return parsed


def select_rna_sample(args, sample):
    """Bind one Isovar group to the paths and identities used for direct evidence."""
    if args.rna_sample_id and args.rna_sample_id != sample.sample_id:
        raise ValueError(f"--rna-sample-id conflicts with sample {sample.sample_id!r}")
    args.rna_sample = sample
    args.rna_sample_id = sample.sample_id
    args.bam = [str(lib.path) for lib in sample.libraries]
    if not args.rna_source:
        args.rna_source = '+'.join(sample.library_ids)


class _ConfigOverrideAction(Action):
    def __init__(self, option_strings, dest, **kwargs):
        self.override_kind = kwargs.pop("override_kind")
        super().__init__(option_strings, dest, **kwargs)

    def __call__(self, parser, namespace, values, option_string=None):
        existing = getattr(namespace, self.dest, None)
        if existing is None:
            existing = []
        existing.append(values)
        setattr(namespace, self.dest, existing)

        ordered = getattr(namespace, "config_overrides", None)
        if ordered is None:
            ordered = []
        ordered.append((self.override_kind, values))
        setattr(namespace, "config_overrides", ordered)


def add_hitlist_args(arg_parser):
    arg_parser.add_argument('--hitlist-local-evidence', action='store_true',
                            help='Annotate all candidate inputs with exact MS evidence from the current '
                                 'local Hitlist index before scoring. Never downloads or builds data. '
                                 'CTA inputs do this automatically; captured native evidence is retained.')
