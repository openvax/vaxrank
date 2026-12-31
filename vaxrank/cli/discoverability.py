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

"""Help a user find the right command (openvax/vaxrank#772, #1394).

Worked examples for ``--help``, a short screen for a bare ``vaxrank``, a
"did you mean" for mistyped flags, topic-scoped option listings driven by
parser group registration (never hardcoded English upstream titles), and the
closing list of what a run wrote.
"""

import argparse
import difflib
from importlib.resources import files
import os
import sys

from .help import HelpFormatter, style_help

_EXAMPLES_TEMPLATE = """\
Examples:
  Rank variants against tumor RNA and write peptide and mRNA constructs:
    vaxrank --vcf somatic.vcf --bam rnaseq.bam \\
        --predictor netmhcpan --alleles 'HLA-A*02:01,HLA-B*07:02' \\
        --output-dir vaccine_out/

  Import a pVACseq, LENS, Topiary, or native evidence file (format auto-detected, no BAM needed):
    vaxrank --external-input patient.all_epitopes.tsv --output-dir vaccine_out/
    vaxrank --external-input patient.lens.tsv --output-dir vaccine_out/

  Rank RNA fusion calls (Arriba, STAR-Fusion, generic TSV, or Isovar JSON; format auto-detected):
    vaxrank --fusions fusions.tsv --genome GRCh38 \\
        --predictor netmhcpan --alleles 'HLA-A*02:01' --output-dir vaccine_out/

  Replay a saved native dataset (Parquet/TSV) or legacy ranked JSON:
    vaxrank replay candidate_predictions.parquet --output-dir replay_out/

Running a design takes flags only; `vaxrank run FLAGS` means the same thing.
Global flags:
    -h, --help                     show this overview (run `vaxrank help all` for every option)
    --version                      print the Vaxrank version and exit

Other activities start with a word:
    vaxrank list-predictors        list predictor names and aliases offline
    vaxrank data COMMAND           inspect/prebake/prune caches or export test data (dirs, status, path, prebake, prune, test-data)
    vaxrank audit FILE -o OUT.json audit final constructs (whole-peptide half-life, site cleavage profiles)
    vaxrank compare RUN_A RUN_B    diff two runs (ranks, Top-K attribution, constructs)
    vaxrank mhc-status -o FILE ... build cross-species MHC/APM status & scRNA tumor nTPM
    vaxrank policies [show NAME]   list the bundled selection policies, or show one
    vaxrank config                 print the default YAML configuration
    vaxrank replay FILE            re-emit a saved run (native .parquet/.tsv or legacy .json)
    vaxrank help [TOPIC|all]       options for one topic, or `vaxrank help all` for every option

Help topics: @TOPICS@, all."""

_INTRO = """\
vaxrank ranks personalized cancer neoantigens from somatic variants, tumor RNA
and patient HLA type, and writes peptide or mRNA vaccine constructs plus reports.

"""


# topic -> human summary. Group membership is registered directly on each parser
# via register_topic_groups() / capture_topic_groups() in arg_parser.py so
# upstream English group title renames (isovar#1078, mhctools#961) never drop
# options from topic help (#1394).
HELP_TOPICS = {
    "variants": "variant input: VCF, MAF, structural variants, genome",
    "isovar": "RNA reads, assembly, translation and filtering (Isovar)",
    "imports": "imported reports, manifests, fusions, antigens and expression",
    "cta": "patient cancer-testis antigen expression input",
    "predict": "MHC / T-cell epitope prediction and scoring",
    "design": "what goes in the vaccine: limits, antigen types, LENS labels",
    "safety": "validated essential-tissue self avoidance, near-self enforcement and safety reports",
    "peptide": "peptide construct options",
    "mrna": "mRNA construct options",
    "annotation": "processing-aware and MS evidence annotation",
    "output": "output files and reports",
    "config": "configuration files, overrides, host reference and species",
    "advanced": "advanced options (DNA fallback, caches, phasing)",
    "replay": "re-emitting saved native datasets or legacy ranked JSON runs",
}

ACTIVITIES = ("run", "list-predictors", "data", "audit", "compare", "mhc-status", "policies", "config", "replay", "help")

_RETIRED_FLAG_HINTS = {
    "--min-rna-alt-reads": (
        "renamed to --fallback-min-alt-reads in vaxrank 4.0 "
        "(distinct from Isovar's --min-alt-rna-reads)"
    ),
    "--mhc-epitope-lengths": "use --peptide-lengths instead",
    "--print-default-config": "replaced by 'vaxrank config' in vaxrank 4.0",
    "--list-policies": "replaced by 'vaxrank policies' in vaxrank 4.0",
    "--show-policy": "replaced by 'vaxrank policies show NAME' in vaxrank 4.0",
}

# Built once, after HELP_TOPICS: no literal "%" in the text can break import.
EXAMPLES = _EXAMPLES_TEMPLATE.replace("@TOPICS@", ", ".join(HELP_TOPICS))
BARE_SUMMARY = _INTRO + EXAMPLES + "\n"


class ExamplesHelpFormatter(HelpFormatter):
    """Wrap descriptions as usual but keep the examples epilog as written."""

    def _fill_text(self, text, width, indent):
        if text.startswith("Examples:"):
            return text
        return argparse.HelpFormatter._fill_text(self, text, width, indent)


def suggest_flag(flag, known_flags, cutoff=0.6):
    """Return the closest known option to ``flag``, or None."""
    matches = difflib.get_close_matches(flag, known_flags, n=1, cutoff=cutoff)
    return matches[0] if matches else None


def check_unknown_flags(parser, args_list):
    """Fail with a suggestion when a long option is not one the parser knows.

    argparse only reports an unknown option after it has reported missing
    required ones, so ``--bamm x.bam`` surfaces as "required: --bam". Looking
    at the flags first names the mistake. Unique prefixes stay legal
    (``allow_abbrev``).
    """
    known = {name for action in parser._actions for name in action.option_strings}
    longs = sorted(name for name in known if name.startswith("--"))
    for token in args_list:
        if token == "--":
            return
        if not token.startswith("--"):
            continue
        flag = token.split("=", 1)[0]
        if flag in known:
            continue
        retired = _RETIRED_FLAG_HINTS.get(flag)
        if retired is not None:
            parser.error("unrecognized argument: %s (%s)" % (flag, retired))
        if parser.allow_abbrev and any(name.startswith(flag) for name in longs):
            continue
        suggestion = suggest_flag(flag, longs)
        hint = " (did you mean %s?)" % suggestion if suggestion else ""
        parser.error("unrecognized argument: %s%s" % (flag, hint))


def print_bare_summary(stream=None):
    (stream or sys.stdout).write(BARE_SUMMARY)


SHORT_USAGE = (
    "usage: vaxrank [run] FLAGS   run a design from variants and RNA, "
    "or an imported report\n"
    "       vaxrank data COMMAND | audit FILE -o OUT.json | compare A B | mhc-status ... | policies [show NAME] | config | replay FILE | help [TOPIC]\n\n")


def print_short_help(stream=None):
    """The one-screen ``--help``: modes, activities and help topics."""
    out = stream or sys.stdout
    out.write(style_help(SHORT_USAGE + BARE_SUMMARY, out))


def _command_error(message):
    """One line on stderr, exit 2: the manners of an argparse usage error."""
    print("vaxrank: error: %s" % message, file=sys.stderr)
    raise SystemExit(2)


def _visible_group_actions(group):
    return [
        action for action in group._group_actions
        if action.help is not argparse.SUPPRESS
    ]


def _render_groups(formatter, groups):
    seen = set()
    for group in groups:
        if id(group) in seen:
            continue
        seen.add(id(group))
        actions = _visible_group_actions(group)
        if not actions:
            continue
        formatter.start_section(group.title)
        formatter.add_text(group.description)
        formatter.add_arguments(actions)
        formatter.end_section()


def topic_help(topic):
    """Help text for one topic, from the parser's registered argument groups."""
    from .arg_parser import cached_run_arg_parser, make_vaxrank_arg_parser

    if topic not in HELP_TOPICS and topic != "all":
        _command_error("unknown help topic %r; choose from %s, all"
                       % (topic, ", ".join(HELP_TOPICS)))

    if topic == "replay":
        parser = cached_run_arg_parser()
        formatter = parser._get_formatter()
        formatter.add_text(
            "usage: vaxrank replay FILE [flags]\n"
            "       vaxrank --input-json-file FILE [flags]"
        )
        formatter.add_text(
            "vaxrank help replay: %s\n\n"
            "Native datasets (.parquet, .tsv, .tsv.gz, .csv) route to --external-input "
            "and accept all import/design/output flags. Legacy ranked JSON files (.json, "
            ".json.gz) route to --input-json-file and support the options below."
            % HELP_TOPICS["replay"]
        )
        replay_groups = list(getattr(parser, "_vaxrank_topic_groups", {}).get("replay", ()))
        other_groups = [
            group for group in parser._action_groups
            if group.title not in ("positional arguments", "options")
            and group not in replay_groups
        ]
        _render_groups(formatter, replay_groups + other_groups)
        return formatter.format_help()

    parser = make_vaxrank_arg_parser()
    if topic == "all":
        base_help = parser.format_help()
        replay_parser = cached_run_arg_parser()
        replay_groups = list(
            getattr(replay_parser, "_vaxrank_topic_groups", {}).get("replay", ())
        )
        if not replay_groups:
            return base_help
        formatter = replay_parser._get_formatter()
        for group in replay_groups:
            actions = _visible_group_actions(group)
            if not actions:
                continue
            formatter.start_section("%s [replay mode only]" % group.title)
            formatter.add_text(group.description)
            formatter.add_arguments(actions)
            formatter.end_section()
        replay_section = formatter.format_help()
        if not replay_section.strip():
            return base_help
        return base_help.rstrip("\n") + "\n\n" + replay_section

    description = HELP_TOPICS[topic]
    topic_groups = list(getattr(parser, "_vaxrank_topic_groups", {}).get(topic, ()))
    formatter = parser._get_formatter()
    formatter.add_text("vaxrank help %s: %s" % (topic, description))
    _render_groups(formatter, topic_groups)
    return formatter.format_help()


_POLICIES_HELP = """\
usage: vaxrank policies [-h] [show NAME]

List bundled selection policies, or print one resolved policy as YAML.

commands:
  (none)      list bundled selection policies and their descriptions
  show NAME   print the resolved YAML configuration for bundled policy NAME

Apply a bundled policy to a run with `--config builtin:NAME`.
"""

_CONFIG_HELP = """\
usage: vaxrank config [-h]

Print Vaxrank's default YAML configuration to stdout.

Save and customize it, then pass it to a run with `--config FILE`.
"""


def _print_default_config(stream=None):
    text = files("vaxrank.config").joinpath("default.yaml").read_text()
    (stream or sys.stdout).write(text)


def _run_policies_command(rest):
    if not rest:
        from ..config.policies import list_policies
        for policy in list_policies():
            sys.stdout.write("%s\t%s\n" % (policy["name"], policy["description"]))
        return
    if rest[0] == "show" and len(rest) == 2:
        import msgspec
        from ..config.policies import show_policy
        try:
            configuration = show_policy(rest[1])
        except ValueError as error:
            _command_error(str(error))
        sys.stdout.write(msgspec.yaml.encode(configuration).decode("utf-8"))
        return
    _command_error("policies takes nothing, or `show NAME`")


def resolve_command_line(args_list):
    """Interpret a bare first word and the help flags.

    Returns ``(handled, args_list)``. Running a design takes flags only. A
    first word that is not a flag names another activity: it is answered here
    (``help``, ``config``, ``policies``, ``data``, ``audit``, ``compare``,
    ``mhc-status``) or rewritten to the equivalent flags (``replay``, ``run``).
    Help flags print the short screen; ``vaxrank help all`` lists every option.
    """
    tokens = list(args_list)
    if tokens and tokens[0] == "run":
        # Optional spelling of the default: what follows is an ordinary run.
        tokens = tokens[1:]
        if not tokens:
            print_bare_summary()
            return True, tokens
        if not tokens[0].startswith("-"):
            _command_error("run takes flags, starting with --; the other "
                           "commands are %s" % ", ".join(ACTIVITIES[1:]))
    end = tokens.index("--") if "--" in tokens else len(tokens)
    if tokens and not tokens[0].startswith("-"):
        word, rest = tokens[0], tokens[1:]
        if word == "list-predictors":
            from mhctools.cli.integrations import format_predictor_catalog

            if rest in (["-h"], ["--help"]):
                print("usage: vaxrank list-predictors\n\nList predictor names and aliases offline.")
            elif rest:
                _command_error("list-predictors takes no arguments")
            else:
                print(format_predictor_catalog())
            return True, tokens
        if word == "data":
            from .data_cli import run as run_data_cli
            run_data_cli(rest)
            return True, tokens
        if word == "audit":
            from .audit_cli import run as run_audit_cli
            run_audit_cli(rest)
            return True, tokens
        if word == "compare":
            from .compare_cli import run as run_compare_cli
            run_compare_cli(rest)
            return True, tokens
        if word == "mhc-status":
            from .mhc_status_cli import run as run_mhc_status_cli
            run_mhc_status_cli(rest)
            return True, tokens
        if word == "replay" and ("-h" in rest or "--help" in rest):
            sys.stdout.write(style_help(topic_help("replay"), sys.stdout))
            raise SystemExit(0)
        if word == "policies" and ("-h" in rest or "--help" in rest):
            sys.stdout.write(style_help(_POLICIES_HELP, sys.stdout))
            raise SystemExit(0)
        if word == "config" and ("-h" in rest or "--help" in rest):
            sys.stdout.write(style_help(_CONFIG_HELP, sys.stdout))
            raise SystemExit(0)
        if word != "help" and ("-h" in rest or "--help" in rest):
            print_short_help()
            raise SystemExit(0)
        if word == "help":
            if rest in (["-h"], ["--help"]):
                rest = []
            if not rest:
                print_short_help()
            elif len(rest) == 1:
                sys.stdout.write(style_help(topic_help(rest[0]), sys.stdout))
            else:
                _command_error("help takes one topic; choose from %s, all"
                               % ", ".join(HELP_TOPICS))
            return True, tokens
        if word == "policies":
            _run_policies_command(rest)
            return True, tokens
        if word == "config":
            if rest:
                _command_error("vaxrank config takes no arguments; use "
                                 "--config FILE on a run to apply one")
            _print_default_config()
            return True, tokens
        if word == "replay":
            if not rest or rest[0].startswith("-"):
                _command_error("replay needs the saved run first: vaxrank replay FILE [flags]")
            flag = ("--input-json-file" if rest[0].lower().endswith((".json", ".json.gz"))
                    else "--external-input")
            return False, [flag, rest[0]] + rest[1:]
        _command_error(
            "unknown command %r; the commands are %s (a run takes flags, "
            "starting with --)" % (word, ", ".join(ACTIVITIES[1:])))
    head = tokens[:end]
    if "-h" in head or "--help" in head:
        print_short_help()
        raise SystemExit(0)
    return False, tokens


OUTPUT_LABELS = (
    ("ranked candidates", "output_csv"),
    ("ranked workbook", "output_xlsx_report"),
    ("prediction table", "output_neoepitope_report"),
    ("native evidence", "output_epitopes"),
    ("antigen export", "output_antigens"),
    ("policy exports", "output_policy_dir"),
    ("input predictions", "output_input_predictions"),
    ("Isovar summary CSV", "output_isovar_csv"),
    ("Isovar RNA candidates", "output_rna_candidates"),
    ("Varcode DNA effects", "output_effects_json"),
    ("phase-refined DNA effects", "output_phase_refined_effects_json"),
    ("Topiary predictions", "output_topiary_tsv"),
    ("JSON data", "output_json_file"),
    ("ASCII report", "output_ascii_report"),
    ("HTML report", "output_html_report"),
    ("PDF report", "output_pdf_report"),
    ("tumor board dossier", "output_tumor_board_dossier"),
    ("safety exclusions", "output_safety_exclusions_html"),
    ("safety CSV", "output_safety_exclusions_csv"),
    ("safety audit JSON", "output_safety_audit_json"),
)


def written_outputs(args, construct_dirs=()):
    """(label, path) pairs for the requested outputs that exist on disk."""
    found = []
    for label, attr in OUTPUT_LABELS:
        path = getattr(args, attr, "") or ""
        if path and os.path.exists(path):
            found.append((label, path))
    for label, path in construct_dirs:
        if path and os.path.exists(path):
            found.append((label, path))
    output_dir = getattr(args, "output_dir", "") or ""
    summary = os.path.join(output_dir, "run_summary.txt") if output_dir else ""
    if summary and os.path.exists(summary):
        found.append(("run summary", summary))
    return found


def format_outputs_block(entries):
    if not entries:
        return ""
    lines = ["Outputs written:"]
    lines += ["  %-18s %s" % (label + ":", path) for label, path in entries]
    return "\n".join(lines) + "\n"
