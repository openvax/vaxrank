"""Mode inference in errors and design flags grouped by purpose (#766)."""

import sys

import pytest

from vaxrank.cli.arg_parser import infer_mode, parse_vaxrank_args


@pytest.mark.parametrize("argv, mode, trigger", [
    (["--input-json-file", "r.json"], "replay", "--input-json-file"),
    (["--input-json-file=r.json"], "replay", "--input-json-file"),
    (["--vcf", "a.vcf", "--bam", "x.bam"], "run", "--vcf"),
    (["--maf", "a.maf"], "run", "--maf"),
    (["--variant", "chr1", "100", "A", "T"], "run", "--variant"),
    (["--json-variants", "a.json"], "run", "--json-variants"),
    (["--maf", "a.maf", "--external-input", "l.tsv"], "run", "--maf"),
    (["--external-input", "p.tsv"], "import", "--external-input"),
    (["--external-input=l.tsv"], "import", "--external-input"),
    (["--external-input", "e.tsv"], "import", "--external-input"),
    ([], "run", None),
    (["--output-dir", "o"], "run", None),
])
def test_infer_mode_names_the_flag_that_decided_it(argv, mode, trigger):
    assert infer_mode(argv) == (mode, trigger)


def test_a_saved_run_wins_over_pipeline_flags():
    assert infer_mode(["--vcf", "a.vcf", "--input-json-file", "r.json"]) == ("replay", "--input-json-file")


def test_error_says_which_mode_a_flag_selected(capsys):
    """``--vcf`` with a LENS report explains both the chosen mode and the mixed inputs."""
    with pytest.raises(SystemExit) as raised:
        parse_vaxrank_args(["--external-input", "x.tsv", "--vcf", "y.vcf"])
    assert raised.value.code == 2
    err = capsys.readouterr().err
    assert "required:" in err and "--mhc-predictor" in err
    assert "Read as a variant and RNA run because --vcf was given." in err
    assert "Drop --vcf to import --external-input on its own" in err


def test_flag_from_another_mode_names_the_mode_that_rejected_it(capsys):
    with pytest.raises(SystemExit):
        parse_vaxrank_args(["--input-json-file", "r.json", "--vcf", "a.vcf"])
    err = capsys.readouterr().err
    assert "unrecognized argument: --vcf" in err
    assert "Read as the re-rendering of a saved run because --input-json-file was given." in err
    assert "Saved JSON replay cannot be combined with --vcf" in err


def test_error_without_a_deciding_flag_stays_one_line_plus_pointer(capsys):
    with pytest.raises(SystemExit):
        parse_vaxrank_args(["--bamm", "x.bam", "--mhc-predictor", "random"])
    err = capsys.readouterr().err
    assert "Read as" not in err
    assert len(err.strip().splitlines()) == 2


def _option_sections(help_text):
    """Map each help section to the flags it defines (not flags its prose mentions)."""
    sections, current = {}, None
    for line in help_text.splitlines():
        if line and not line.startswith(" ") and line.endswith(":"):
            current = line[:-1]
            sections[current] = set()
        elif current and line.startswith("  -"):
            sections[current].update(word.rstrip(",") for word in line.split() if word.startswith("--"))
    return sections


def test_design_flags_are_not_listed_under_output_options(capsys):
    with pytest.raises(SystemExit):
        parse_vaxrank_args(["--vcf", "a.vcf", "--help"])
    sections = _option_sections(capsys.readouterr().out)
    for flag in ("--vaccine-type", "--antigen-content", "--max-sources", "--mrna-poly-a-length",
                 "--peptide-linker", "--pepsickle-threshold"):
        assert flag not in sections["Output options"], flag
    assert "--vaccine-type" in sections["Vaccine design options"]
    assert "--max-sources" in sections["Vaccine design options"]
    assert "--mrna-poly-a-length" in sections["mRNA construct options"]
    assert "--peptide-linker" in sections["Peptide construct options"]
    assert "--pepsickle-threshold" in sections["Processing-aware annotation options"]
    assert "--output-dir" in sections["Output options"]


# --- activities and help topics -------------------------------------------

def test_activity_words_rewrite_to_the_equivalent_flags(capsys):
    from vaxrank.cli.discoverability import resolve_command_line

    assert resolve_command_line(["policies"]) == (True, ["policies"])
    assert "openvax-v1" in capsys.readouterr().out
    assert resolve_command_line(["policies", "show", "lens-v1"]) == (
        True, ["policies", "show", "lens-v1"])
    assert "lens-v1" in capsys.readouterr().out
    assert resolve_command_line(["config"]) == (True, ["config"])
    assert "vaccine_peptides" in capsys.readouterr().out
    assert resolve_command_line(["replay", "ranked.json", "--output-dir", "o"]) == (
        False, ["--input-json-file", "ranked.json", "--output-dir", "o"])
    assert resolve_command_line(["replay", "candidate_predictions.parquet"]) == (
        False, ["--external-input", "candidate_predictions.parquet"])
    assert resolve_command_line(["replay", "design.tsv"]) == (
        False, ["--external-input", "design.tsv"])
    # A run takes flags only: nothing is rewritten.
    run = ["--vcf", "a.vcf", "--bam", "b.bam"]
    assert resolve_command_line(run) == (False, run)
    # `run` is an optional spelling of the default.
    assert resolve_command_line(["run", "--vcf", "a.vcf"]) == (
        False, ["--vcf", "a.vcf"])


@pytest.mark.parametrize("argv", [
    ["frobnicate"], ["run", "policies"], ["policies", "bogus"], ["replay"], ["config", "x"],
    ["help", "nope"], ["help", "cta", "extra"]])
def test_activity_mistakes_are_one_line_usage_errors(argv, capsys):
    from vaxrank.cli.entry_point import main

    with pytest.raises(SystemExit) as exit_info:
        main(argv)
    assert exit_info.value.code == 2
    err = capsys.readouterr().err
    assert err.startswith("vaxrank: error: ")
    assert len(err.strip().splitlines()) == 1


def test_short_help_is_one_screen_and_help_all_topic_is_the_full_listing(capsys):
    from vaxrank.cli.entry_point import main

    for argv in (["--help"], ["run", "--help"]):
        with pytest.raises(SystemExit) as exit_info:
            main(argv)
        assert exit_info.value.code == 0
        short = capsys.readouterr().out
        assert short.startswith("usage: vaxrank")
        assert "Examples:" in short
        assert "--version" in short
        assert "-h, --help" in short
        assert "vaxrank help all" in short
        assert len(short.splitlines()) <= 40
    assert main(["help", "all"]) is None
    full = capsys.readouterr().out
    assert len(full.splitlines()) > 400
    assert "--include-lens-source" in full
    assert "--version" in full


def test_policies_and_config_run_without_flags(capsys):
    from vaxrank.cli.entry_point import main

    assert main(["policies"]) is None
    assert "openvax-v1" in capsys.readouterr().out
    assert main(["config"]) is None
    assert "vaccine_peptides" in capsys.readouterr().out


def test_every_visible_action_across_all_parsers_is_covered_by_topics():
    """Union of named help topics + help all covers 100% of visible actions across all 3 modes (#1394)."""
    import argparse
    from vaxrank.cli.arg_parser import (
        _GLOBAL_OPTIONS,
        cached_run_arg_parser,
        external_input_arg_parser,
        make_vaxrank_arg_parser,
    )
    from vaxrank.cli.discoverability import HELP_TOPICS, topic_help

    topic_texts = {topic: topic_help(topic) for topic in HELP_TOPICS}
    for topic, text in topic_texts.items():
        if topic == "replay":
            assert text.startswith("usage: vaxrank replay")
            assert "--input-json-file" in text
        else:
            assert text.startswith("vaxrank help %s:" % topic)

    all_topics_text = "\n".join(topic_texts.values())
    help_all_text = topic_help("all")
    assert "--input-json-file" in help_all_text
    assert "[replay mode only]" in help_all_text

    for mode_name, parser in (
        ("main", make_vaxrank_arg_parser()),
        ("external", external_input_arg_parser()),
        ("replay", cached_run_arg_parser()),
    ):
        # No non-global options stranded in argparse's default 'options' bucket.
        for group in parser._action_groups:
            if group.title in ("options", "optional arguments"):
                for action in group._group_actions:
                    assert set(action.option_strings) <= _GLOBAL_OPTIONS, (
                        f"{mode_name} parser left {action.option_strings} in generic 'options' group"
                    )
        # Every visible non-global option is reachable in a named topic and in `help all`.
        for action in parser._actions:
            if action.help is argparse.SUPPRESS or not action.option_strings:
                continue
            if set(action.option_strings) & _GLOBAL_OPTIONS:
                continue
            assert isinstance(action.help, str) and action.help.strip(), (
                f"{mode_name} option {action.option_strings} is missing help text"
            )
            assert any(opt in all_topics_text for opt in action.option_strings), (
                f"{mode_name} option {action.option_strings} missing from HELP_TOPICS"
            )
            assert any(opt in help_all_text for opt in action.option_strings), (
                f"{mode_name} option {action.option_strings} missing from `vaxrank help all`"
            )


def test_upstream_group_title_rename_does_not_drop_options_from_topic_help(monkeypatch):
    """Renaming upstream Isovar or MHCtools group titles preserves topic coverage (#1394)."""
    from vaxrank.cli import arg_parser as ap
    from vaxrank.cli.discoverability import topic_help

    orig_make_isovar = ap.make_isovar_arg_parser
    orig_add_mhc = ap.add_mhc_args

    def renamed_isovar(*args, **kwargs):
        parser = orig_make_isovar(*args, **kwargs)
        for group in parser._action_groups:
            if group.title == "RNA":
                group.title = "Renamed Upstream RNA Inputs"
        return parser

    def renamed_mhc(parser, *args, **kwargs):
        before = {id(g) for g in parser._action_groups}
        res = orig_add_mhc(parser, *args, **kwargs)
        for group in parser._action_groups:
            if id(group) not in before:
                group.title = "Renamed Upstream MHC Predictor Options"
        return res

    monkeypatch.setattr(ap, "make_isovar_arg_parser", renamed_isovar)
    monkeypatch.setattr(ap, "add_mhc_args", renamed_mhc)

    isovar_text = topic_help("isovar")
    assert "Renamed Upstream RNA Inputs:" in isovar_text
    assert "--bam" in isovar_text

    predict_text = topic_help("predict")
    assert "Renamed Upstream MHC Predictor Options:" in predict_text
    assert "--mhc-predictor" in predict_text


def test_replay_help_shows_replay_parser_options(capsys):
    """`vaxrank replay --help` renders replay-specific usage and options (#1394)."""
    from vaxrank.cli.entry_point import main

    for argv in (["replay", "--help"], ["replay", "x.json", "--help"]):
        with pytest.raises(SystemExit) as exit_info:
            main(argv)
        assert exit_info.value.code == 0
        out = capsys.readouterr().out
        assert out.startswith("usage: vaxrank replay")
        assert "--input-json-file" in out
        assert "--output-dir" in out


def test_independent_rna_thresholds_and_worker_counts_and_retired_flag_hints(capsys):
    """Isovar --min-alt-rna-reads and fallback --fallback-min-alt-reads parse independently (#1394)."""
    ns = parse_vaxrank_args([
        "--vcf", "a.vcf",
        "--bam", "b.bam",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--output-dir", "out",
        "--min-alt-rna-reads", "7",
        "--reference-fallback", "rna_alt",
        "--fallback-min-alt-reads", "2",
        "--num-workers", "3",
        "--mhc-num-workers", "4",
    ])
    assert ns.min_alt_rna_reads == 7
    assert ns.fallback_min_alt_reads == 2
    assert ns.num_workers == 3
    assert ns.mhc_num_workers == 4

    for retired, expected_hint in (
        ("--min-rna-alt-reads", "--fallback-min-alt-reads"),
        ("--print-default-config", "vaxrank config"),
        ("--list-policies", "vaxrank policies"),
        ("--show-policy", "vaxrank policies show"),
    ):
        with pytest.raises(SystemExit) as exit_info:
            parse_vaxrank_args([retired])
        assert exit_info.value.code == 2
        assert expected_hint in capsys.readouterr().err


@pytest.mark.parametrize("argv", [
    ["config", "--help"], ["policies", "-h"], ["help", "--help"],
    ["replay", "x.json", "--help"]])
def test_help_flag_after_an_activity_word_shows_help(argv, capsys):
    from vaxrank.cli.entry_point import main

    with pytest.raises(SystemExit) as exit_info:
        main(argv) or sys.exit(0)
    assert exit_info.value.code == 0
    assert capsys.readouterr().out.startswith("usage: vaxrank")


def test_config_and_policies_help_show_dedicated_subcommand_usage(capsys):
    from vaxrank.cli.entry_point import main

    with pytest.raises(SystemExit) as exit_info:
        main(["config", "--help"])
    assert exit_info.value.code == 0
    config_help = capsys.readouterr().out
    assert config_help.startswith("usage: vaxrank config")
    assert "--config FILE" in config_help
    assert "Examples:" not in config_help

    for argv in (["policies", "--help"], ["policies", "show", "--help"]):
        with pytest.raises(SystemExit) as exit_info:
            main(argv)
        assert exit_info.value.code == 0
        pol_help = capsys.readouterr().out
        assert pol_help.startswith("usage: vaxrank policies")
        assert "show NAME" in pol_help
        assert "builtin:NAME" in pol_help
        assert "Examples:" not in pol_help


@pytest.mark.parametrize(
    "bad_argv, expected_hint, omitted_option",
    [
        (["--bogus-openvax-option"], "vaxrank help all", "--peptide-process-profile"),
        (["run", "--bogus-openvax-option"], "vaxrank help all", "--peptide-process-profile"),
        (
            ["--external-input", "x.tsv", "--bogus-openvax-option"],
            "vaxrank help all",
            "--include-lens-source",
        ),
        (
            ["--input-json-file", "r.json", "--bogus-openvax-option"],
            "vaxrank help replay",
            "--input-json-file",
        ),
    ],
)
def test_bad_flag_error_points_to_full_reference_that_runs_and_lists_real_options(
    bad_argv, expected_hint, omitted_option, capsys
):
    """Following the hint printed on a bad flag succeeds and displays options absent from --help (#1406)."""
    import re
    import shlex
    from vaxrank.cli.entry_point import main

    # Confirm the option we look for is genuinely omitted from the compact short screen.
    with pytest.raises(SystemExit) as short_exit:
        main(["--help"])
    assert short_exit.value.code == 0
    short_out = capsys.readouterr().out
    assert omitted_option not in short_out

    with pytest.raises(SystemExit) as err_exit:
        main(bad_argv)
    assert err_exit.value.code == 2
    captured = capsys.readouterr()
    assert captured.out == "", f"Expected empty stdout on error, got: {captured.out!r}"
    assert "unrecognized argument: --bogus-openvax-option" in captured.err
    match = re.search(r"Run '([^']+)' to see every option\.", captured.err)
    assert match is not None, captured.err
    hinted_cmd = match.group(1)
    assert hinted_cmd == expected_hint

    # Execute the exact hinted command and verify it succeeds and lists the omitted option.
    hinted_tokens = shlex.split(hinted_cmd)
    assert hinted_tokens[0] == "vaxrank"
    try:
        main(hinted_tokens[1:])
    except SystemExit as help_exit:
        assert help_exit.code == 0
    hinted_out = capsys.readouterr().out
    assert omitted_option in hinted_out


@pytest.mark.parametrize(
    "subcmd, bad_argv, expected_usage_prefix",
    [
        ("audit", ["audit", "--bogus-openvax-option"], "usage: vaxrank audit"),
        ("compare", ["compare", "--bogus-openvax-option"], "usage: vaxrank compare"),
        ("mhc-status", ["mhc-status", "--bogus-openvax-option"], "usage: vaxrank mhc-status"),
    ],
)
def test_activity_subcommands_keep_accurate_error_and_help_guidance(
    subcmd, bad_argv, expected_usage_prefix, capsys
):
    """Activity subcommands keep their own accurate usage/help output (#1406)."""
    from vaxrank.cli.entry_point import main

    with pytest.raises(SystemExit) as err_exit:
        main(bad_argv)
    assert err_exit.value.code == 2
    captured = capsys.readouterr()
    assert captured.out == ""
    assert expected_usage_prefix in captured.err
    assert "vaxrank help all" not in captured.err

    with pytest.raises(SystemExit) as help_exit:
        main([subcmd, "--help"])
    assert help_exit.value.code == 0
    assert capsys.readouterr().out.startswith(expected_usage_prefix)


def test_predictor_catalog_and_shared_options_reach_live_models(capsys):
    from mhctools.cli import predictors_from_args
    from vaxrank.cli.discoverability import resolve_command_line, topic_help

    handled, _ = resolve_command_line(["list-predictors"])
    assert handled
    catalog = capsys.readouterr().out
    assert "netmhcpan42-el" in catalog and "tap-smm = tap-smm-human" in catalog
    help_text = " ".join(topic_help("predict").split())
    assert "vaxrank list-predictors" in help_text and "Predictor runtime" in help_text
    ns = parse_vaxrank_args([
        "--vcf", "a.vcf", "--bam", "b.bam", "--output-dir", "out",
        "--predictor", "random", "--alleles", "HLA-A*02:01",
        "--peptide-lengths", "8", "--mhc-peptide-lengths", "10-11", "--num-workers", "3",
    ])
    assert ns.mhc_num_workers is None
    model, = predictors_from_args(ns)
    assert model.default_peptide_lengths == [8, 10, 11]
