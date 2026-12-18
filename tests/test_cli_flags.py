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

"""
Tests for --ensembl-release and --verbose CLI flags.

See: https://github.com/openvax/vaxrank/issues/29
      https://github.com/openvax/vaxrank/issues/62
"""

import logging
import os
import subprocess
import sys
from types import SimpleNamespace
from unittest.mock import MagicMock, patch

import pytest

from vaxrank.cli import make_vaxrank_arg_parser
from vaxrank.cli.entry_point import (
    resolve_ensembl_release,
    configure_logging,
)


def test_help_succeeds_under_ascii_locale():
    """CLI help must not depend on a UTF-8 terminal (issue #308)."""
    env = os.environ.copy()
    env.update({
        "LANG": "C",
        "LC_ALL": "C",
        "PYTHONCOERCECLOCALE": "0",
        "PYTHONUTF8": "0",
    })
    command = (
        "from vaxrank.cli.entry_point import main; "
        "main(['-h'])"
    )

    result = subprocess.run(
        [sys.executable, "-c", command],
        capture_output=True,
        text=True,
        check=False,
        env=env,
    )

    assert result.returncode == 0, result.stderr
    assert result.stdout.startswith("usage: vaxrank")
    assert result.stdout.isascii()


# ---- --ensembl-release (#29) ------------------------------------------------

def test_ensembl_release_arg_parsed():
    parser = make_vaxrank_arg_parser()
    args = parser.parse_args([
        "--vcf", "dummy.vcf",
        "--bam", "dummy.bam",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--ensembl-release", "75",
        "--output-csv", "out.csv",
    ])
    assert args.ensembl_release == 75


def test_ensembl_release_default_is_none():
    parser = make_vaxrank_arg_parser()
    args = parser.parse_args([
        "--vcf", "dummy.vcf",
        "--bam", "dummy.bam",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--output-csv", "out.csv",
    ])
    assert args.ensembl_release is None


def test_resolve_ensembl_release_sets_genome():
    args = MagicMock()
    args.ensembl_release = 75
    args.genome = None

    with patch(
        "pyensembl.EnsemblRelease",
    ) as mock_cls:
        mock_genome = MagicMock()
        mock_cls.return_value = mock_genome
        resolve_ensembl_release(args)

    mock_cls.assert_called_once_with(75)
    assert args.genome is mock_genome


@pytest.mark.parametrize("inputs", [
    ["--vcf", "tumor.vcf", "--mhc-predictor", "random", "--mhc-alleles", "HLA-A*02:01"],
    ["--external-input", "predictions.tsv"],
])
def test_numeric_genome_pins_human_release(inputs):
    from vaxrank.cli.arg_parser import parse_vaxrank_args

    for extra in [[], ["--ensembl-release", "115"]]:
        args = parse_vaxrank_args(inputs + ["--genome", "115", *extra])
        resolve_ensembl_release(args)
        assert args.genome.release == args.ensembl_release == 115
        assert args.genome.reference_name == "GRCh38"
    conflict = parse_vaxrank_args(inputs + ["--genome", "115", "--ensembl-release", "93"])
    with pytest.raises(ValueError, match="conflicts with --genome annotation release 115"):
        resolve_ensembl_release(conflict)


def test_resolve_ensembl_release_noop_when_not_set():
    args = MagicMock()
    args.ensembl_release = None
    args.genome = "GRCh38"
    resolve_ensembl_release(args)
    assert args.genome == "GRCh38"


@pytest.mark.parametrize('assembly,species', [('GRCm38', 'mus_musculus'), ('CanFam3.1', 'canis_familiaris')])
def test_release_selection_preserves_nonhuman_species(assembly, species):
    args = SimpleNamespace(genome=assembly, ensembl_release=93)
    resolve_ensembl_release(args)
    assert args.genome.reference_name == assembly
    assert args.genome.species.latin_name == species
    assert args.genome.release == 93


def test_release_selection_rejects_an_incompatible_assembly():
    args = SimpleNamespace(genome='GRCh37', ensembl_release=93)
    with pytest.raises(ValueError, match='conflicts with requested genome GRCh37'):
        resolve_ensembl_release(args)


@pytest.mark.parametrize('genome', ['GRCh38:93', 'hg38:93', 'GRCh38.93', 'GRCh38_93',
                                  'GRCh38-93', 'GRCh38 93', 'GRCm38:93', 'CanFam3.1:93', 93])
def test_release_selection_respects_explicit_pins(genome):
    from vaxrank.input_scope import resolve_input_genome

    reference = resolve_input_genome(genome)
    args = SimpleNamespace(genome=genome, ensembl_release=93)
    resolve_ensembl_release(args)
    assert args.genome is reference
    args = SimpleNamespace(genome=genome, ensembl_release=94)
    with pytest.raises(ValueError, match='--ensembl-release 94 conflicts with --genome annotation release 93'):
        resolve_ensembl_release(args)
    assert args.genome == genome


def test_release_selection_preserves_explicit_genome_object():
    from pyensembl import EnsemblRelease

    reference = EnsemblRelease(93)
    args = SimpleNamespace(genome=reference, ensembl_release=93)
    resolve_ensembl_release(args)
    assert args.genome is reference
    args.ensembl_release = 94
    with pytest.raises(ValueError, match='conflicts with --genome annotation release 93'):
        resolve_ensembl_release(args)


def test_release_selection_rejects_overriding_a_dated_pin():
    args = SimpleNamespace(genome='GRCh38:2026_04', ensembl_release=102)
    with patch('vaxrank.input_scope.resolve_input_genome', return_value=SimpleNamespace(release='2026_04')):
        with pytest.raises(ValueError, match='conflicts with --genome annotation release 2026_04'):
            resolve_ensembl_release(args)


@pytest.mark.parametrize('assembly', ['GRCh38', 'hg38', 'Felis_catus_9.0'])
def test_unpinned_assembly_still_allows_explicit_release_selection(assembly):
    args = SimpleNamespace(genome=assembly, ensembl_release=102)
    resolve_ensembl_release(args)
    assert args.genome.release == 102


@pytest.mark.parametrize('input_args', [
    ['--vcf', 'missing.vcf', '--bam', 'missing.bam', '--mhc-alleles', 'HLA-A*02:01',
     '--mhc-predictor', 'random'],
    ['--external-input', 'missing.tsv'],
])
def test_cli_rejects_conflicting_release_before_loading_any_inputs(input_args, tmp_path):
    from vaxrank.cli.entry_point import run_cli

    with pytest.raises(ValueError, match='conflicts with --genome annotation release 93'):
        run_cli(input_args + ['--genome', 'GRCh38:93', '--ensembl-release', '102',
                             '--output-dir', str(tmp_path / 'output')])
    assert not (tmp_path / 'output').exists()


# ---- --verbose (#62) --------------------------------------------------------

def test_verbose_arg_parsed():
    parser = make_vaxrank_arg_parser()
    args = parser.parse_args([
        "--vcf", "dummy.vcf",
        "--bam", "dummy.bam",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--verbose",
        "--output-csv", "out.csv",
    ])
    assert args.verbose is True


def test_verbose_default_is_false():
    parser = make_vaxrank_arg_parser()
    args = parser.parse_args([
        "--vcf", "dummy.vcf",
        "--bam", "dummy.bam",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--output-csv", "out.csv",
    ])
    assert args.verbose is False


def test_verbose_sets_console_handlers_to_debug(tmp_path):
    """When --verbose is set, console handlers for vaxrank loggers
    should be set to DEBUG level."""
    args = MagicMock()
    args.verbose = True
    args.log_path = str(tmp_path / "test.log")

    configure_logging(args)

    vaxrank_logger = logging.getLogger("vaxrank")
    console_handlers = [
        h for h in vaxrank_logger.handlers
        if isinstance(h, logging.StreamHandler)
        and not isinstance(h, logging.FileHandler)
    ]
    assert len(console_handlers) > 0
    for h in console_handlers:
        assert h.level == logging.DEBUG


def test_no_verbose_keeps_console_handlers_at_info(tmp_path):
    """Without --verbose, console handlers should stay at INFO level."""
    args = MagicMock()
    args.verbose = False
    args.log_path = str(tmp_path / "test.log")

    configure_logging(args)

    vaxrank_logger = logging.getLogger("vaxrank")
    console_handlers = [
        h for h in vaxrank_logger.handlers
        if isinstance(h, logging.StreamHandler)
        and not isinstance(h, logging.FileHandler)
    ]
    assert len(console_handlers) > 0
    for h in console_handlers:
        assert h.level == logging.INFO
        assert h.stream is sys.stderr


def test_console_logging_routes_to_stderr_not_stdout(tmp_path, capsys):
    """#460: console handlers must bind to sys.stderr so stdout stays clean."""
    args = MagicMock()
    args.verbose = False
    args.log_path = str(tmp_path / "stderr_check.log")

    configure_logging(args)

    for logger_name in ("", "vaxrank", "isovar", "varcode", "mhctools"):
        for handler in logging.getLogger(logger_name).handlers:
            if isinstance(handler, logging.StreamHandler) and not isinstance(handler, logging.FileHandler):
                assert handler.stream is sys.stderr, (
                    f"{logger_name!r} console handler writes to {handler.stream!r}, expected sys.stderr"
                )

    logging.getLogger("vaxrank").info("diagnostic line for stderr")
    captured = capsys.readouterr()
    assert captured.out == ""
    assert "diagnostic line for stderr" in captured.err


# ---- linker arg validation (#246) -------------------------------------------

def test_peptide_linker_rejects_unknown(capsys):
    """argparse should reject unknown --peptide-linker before assembly runs."""
    parser = make_vaxrank_arg_parser()
    try:
        parser.parse_args([
            "--vcf", "dummy.vcf", "--bam", "dummy.bam",
            "--mhc-predictor", "random", "--mhc-alleles", "HLA-A*02:01",
            "--output-csv", "out.csv",
            "--peptide-linker", "NOTREAL",
        ])
    except SystemExit:
        captured = capsys.readouterr()
        assert "NOTREAL" in captured.err
    else:
        raise AssertionError("argparse did not reject --peptide-linker NOTREAL")


def test_mrna_linker_rejects_unknown(capsys):
    parser = make_vaxrank_arg_parser()
    try:
        parser.parse_args([
            "--vcf", "dummy.vcf", "--bam", "dummy.bam",
            "--mhc-predictor", "random", "--mhc-alleles", "HLA-A*02:01",
            "--output-csv", "out.csv",
            "--mrna-linker", "NOTREAL",
        ])
    except SystemExit:
        captured = capsys.readouterr()
        assert "NOTREAL" in captured.err
    else:
        raise AssertionError("argparse did not reject --mrna-linker NOTREAL")


def test_peptide_linker_accepts_lowercase():
    """`--peptide-linker p2a` should work the same as `P2A` via str.upper."""
    parser = make_vaxrank_arg_parser()
    args = parser.parse_args([
        "--vcf", "dummy.vcf", "--bam", "dummy.bam",
        "--mhc-predictor", "random", "--mhc-alleles", "HLA-A*02:01",
        "--output-csv", "out.csv",
        "--peptide-linker", "p2a",
    ])
    assert args.peptide_linker == "P2A"


def test_mrna_linker_accepts_lowercase():
    parser = make_vaxrank_arg_parser()
    args = parser.parse_args([
        "--vcf", "dummy.vcf", "--bam", "dummy.bam",
        "--mhc-predictor", "random", "--mhc-alleles", "HLA-A*02:01",
        "--output-csv", "out.csv",
        "--mrna-linker", "gs3",
    ])
    assert args.mrna_linker == "GS3"


def test_peptide_mode_is_case_insensitive():
    """``--peptide-mode SLP`` / ``Slp`` / ``slp`` all parse to the
    same canonical lowercase ``'slp'`` so users don't get bitten by
    case mismatch in YAML configs or scripts."""
    parser = make_vaxrank_arg_parser()
    for raw in ['slp', 'SLP', 'Slp', 'sLP']:
        args = parser.parse_args([
            "--vcf", "dummy.vcf", "--bam", "dummy.bam",
            "--mhc-predictor", "random", "--mhc-alleles", "HLA-A*02:01",
            "--output-csv", "out.csv",
            "--peptide-mode", raw,
        ])
        assert args.peptide_mode == "slp"


def test_peptide_construct_config_normalizes_uppercase_mode():
    """YAML configs bypass argparse, so the normalization must also
    happen in ``PeptideConstructConfig.__post_init__``."""
    from vaxrank.peptide import PeptideConstructConfig
    cfg = PeptideConstructConfig(mode='SLP', antigens_per_construct=1)
    assert cfg.mode == 'slp'
    cfg2 = PeptideConstructConfig(
        mode='Minimal_Epitope', antigens_per_construct=1)
    assert cfg2.mode == 'minimal_epitope'
    assert cfg2.antigen_content == 'minimal_epitope'


def test_default_peptide_linker_is_unambiguous_and_canonical():
    """Default ``--peptide-linker G4Sx3`` is the self-documenting
    "(G4S) repeated 3x" form — resolves to GGGGSGGGGSGGGGS (15 aa,
    canonical FixVac flexible linker). The bare ``G4S3`` parses as
    a different 7aa literal (4 G + 3 S, GnSm grammar) and the
    legacy ``GS3`` reads ambiguously as "G + S + 3," so neither is
    used as the default."""
    from vaxrank.vaccine_library import get_linker
    parser = make_vaxrank_arg_parser()
    args = parser.parse_args([
        "--vcf", "dummy.vcf", "--bam", "dummy.bam",
        "--mhc-predictor", "random", "--mhc-alleles", "HLA-A*02:01",
        "--output-csv", "out.csv",
    ])
    assert args.peptide_linker == "G4SX3"   # _linker_arg uppercases
    linker = get_linker(args.peptide_linker)
    assert linker.amino_acids == "GGGGSGGGGSGGGGS"
    assert len(linker.amino_acids) == 15


def test_default_mrna_linker_is_unambiguous_and_canonical():
    """Default ``--mrna-linker G4Sx2`` resolves to GGGGSGGGGS (10 aa,
    canonical FixVac mRNA inter-antigen linker). Same self-
    documenting compositional form as the peptide-side default."""
    from vaxrank.vaccine_library import get_linker
    parser = make_vaxrank_arg_parser()
    args = parser.parse_args([
        "--vcf", "dummy.vcf", "--bam", "dummy.bam",
        "--mhc-predictor", "random", "--mhc-alleles", "HLA-A*02:01",
        "--output-csv", "out.csv",
    ])
    assert args.mrna_linker == "G4SX2"
    linker = get_linker(args.mrna_linker)
    assert linker.amino_acids == "GGGGSGGGGS"
    assert len(linker.amino_acids) == 10


def _template_data_for_args(args):
    from vaxrank.patient_info import PatientInfo
    from vaxrank.report import TemplateDataCreator

    return TemplateDataCreator(
        ranked_variants_with_vaccine_peptides=[],
        patient_info=PatientInfo("TEST"),
        final_review="",
        reviewers="",
        args_for_report=vars(args),
        input_json_file=None,
    ).compute_template_data()


def _args_for_report_test():
    from vaxrank.cli.arg_parser import parse_vaxrank_args

    args = parse_vaxrank_args([
        "--vcf", "dummy.vcf", "--bam", "dummy.bam",
        "--mhc-predictor", "random", "--mhc-alleles", "HLA-A*02:01",
        "--output-csv", "out.csv",
    ])
    assert "_parser_defaults" in vars(args), "test no longer exercises the leak"
    args.manufacturability = True
    return args


def test_report_args_table_omits_internal_parser_state(tmp_path):
    """``parse_vaxrank_args`` stashes the parser-defaults snapshot on the
    namespace as ``_parser_defaults``; ``vars(args)`` is what the template
    reports render as COMMAND LINE ARGUMENTS. That snapshot must not reach
    the report — the dict's repr used to fill the first page of every HTML /
    PDF report."""
    from vaxrank.report import make_ascii_report, make_html_report

    args = _args_for_report_test()
    private_state = {
        '_construct_assembly': {'products': ['internal-assembly-marker']},
        '_construct_policy': {'policy': 'internal-policy-marker'},
        '_explicit_cli_args': {'vcf', 'bam'},
        '_future_runtime_state': {'state': 'internal-future-marker'},
    }
    vars(args).update(private_state)
    template_data = _template_data_for_args(args)

    assert "_parser_defaults" not in dict(template_data["args"])
    assert not private_state.keys() & dict(template_data['args']).keys()
    for suffix, writer in (("html", make_html_report), ("txt", make_ascii_report)):
        path = tmp_path / ("report." + suffix)
        writer(template_data, path)
        assert "_parser_defaults" not in path.read_text()
        assert 'internal-assembly-marker' not in path.read_text()
        assert 'internal-policy-marker' not in path.read_text()
        assert 'internal-future-marker' not in path.read_text()


def test_report_args_table_keeps_auto_wired_provenance():
    """Dropping ``_parser_defaults`` must not take the auto-wired keys with
    it. On the LENS / pVACseq path the MHC alleles are inferred from the
    report rather than passed on the command line, and stashed as
    ``_inferred_mhc_alleles_from_lens`` (vaxrank/cli/entry_point.py). The
    console surfaces those in its own auto-wired block; a report of what
    actually ran needs them for the same reason. An empty one means nothing
    was wired, so it stays out."""
    args = _args_for_report_test()
    args._inferred_mhc_alleles_from_lens = ["HLA-A*02:01", "HLA-B*07:02"]
    args._declared_mhc_alleles = ["HLA-A*02:01"]
    args._input_species_scope = {'host_taxon_id': 9606}
    rows = dict(_template_data_for_args(args)["args"])
    assert rows["_inferred_mhc_alleles_from_lens"] == ["HLA-A*02:01", "HLA-B*07:02"]
    assert rows['_declared_mhc_alleles'] == ['HLA-A*02:01']
    assert rows['_input_species_scope'] == {'host_taxon_id': 9606}

    args._inferred_mhc_alleles_from_lens = []
    rows = dict(_template_data_for_args(args)["args"])
    assert "_inferred_mhc_alleles_from_lens" not in rows


def test_console_and_report_share_run_provenance_classification():
    """The two human-readable views expose the same private provenance keys."""
    from vaxrank.cli.entry_point import log_args_summary

    args = _args_for_report_test()
    visible = {
        '_inferred_mhc_alleles_from_lens': ['HLA-A*02:01'],
        '_declared_mhc_alleles': ['HLA-B*07:02'],
        '_input_species_scope': {'host_taxon_id': 9606},
    }
    internal = {
        '_construct_assembly': {'product': 'internal-product'},
        '_future_runtime_state': {'value': 'internal-state'},
    }
    vars(args).update(visible | internal)

    with patch.object(logging.getLogger('vaxrank.cli.entry_point'), 'info') as log:
        log_args_summary(args)
    console = log.call_args.args[0]
    report = dict(_template_data_for_args(args)['args'])

    for name, value in visible.items():
        assert name in console
        assert report[name] == value
    for name, value in internal.items():
        assert name not in console
        assert name not in report
        assert next(iter(value.values())) not in console


def test_cosmic_vcf_filename_flag_removed_and_hotspots_retained():
    """#838: dead/broken --cosmic-vcf-filename flag is removed; bundled hotspots remain."""
    from types import SimpleNamespace
    from vaxrank.report import TemplateDataCreator

    parser = make_vaxrank_arg_parser()
    option_strings = {
        opt for action in parser._actions for opt in action.option_strings
    }
    assert "--cosmic-vcf-filename" not in option_strings
    assert "--cosmic_vcf_filename" not in option_strings
    assert not hasattr(TemplateDataCreator, "_query_cosmic")

    creator = TemplateDataCreator.__new__(TemplateDataCreator)
    databases = creator._databases(
        variant=None,
        predicted_effect=SimpleNamespace(short_description="p.V600E"),
        gene_name="BRAF",
    )
    assert "Cancer Hotspots" in databases
    assert "COSMIC" not in databases


def test_pdf_backend_defaults_to_weasyprint():
    """#452: weasyprint is the default PDF backend; pdfkit remains opt-in."""
    import inspect
    from vaxrank.report import make_pdf_report

    parser = make_vaxrank_arg_parser()
    assert parser.get_default("pdf_backend") == "weasyprint"
    assert inspect.signature(make_pdf_report).parameters["backend"].default == "weasyprint"
    parsed_legacy = parser.parse_args(["--mhc-predictor", "random", "--pdf-backend", "pdfkit"])
    assert parsed_legacy.pdf_backend == "pdfkit"


def test_help_defaults_default_yaml_and_run_summary_accuracy(tmp_path):
    """#462: isovar defaults render cleanly, default.yaml is complete, run_summary formats paths."""
    from pathlib import Path
    from types import SimpleNamespace
    import yaml
    from importlib.resources import files
    from vaxrank.cli.entry_point import write_run_summary

    parser = make_vaxrank_arg_parser()
    help_text = parser.format_help()
    assert "(default None)" not in help_text
    assert "(default: python.log)" in help_text
    assert "(default: 1e-05)" in help_text
    assert "(default: all)" in help_text
    # Still uses None sentinel internally so YAML overrides can distinguish omission.
    assert parser.get_default("min_variant_sequence_coverage") is None

    default_cfg = yaml.safe_load(files("vaxrank.config").joinpath("default.yaml").read_text())
    assert default_cfg["epitopes"]["allele_free_evidence"] == "all"
    assert default_cfg["epitopes"]["allele_selection_axis"] == "auto"
    for key in (
        "antigen_content",
        "epitopes_per_antigen",
        "candidates_per_slot",
        "min_antigen_length_aa",
        "max_antigen_length_aa",
    ):
        assert key in default_cfg["vaccine_peptides"]

    smoke = (Path(__file__).resolve().parent.parent / "run-vaxrank-b16-test-data.sh").read_text()
    assert "--mhc-epitope-lengths" not in smoke
    assert "--mhc-peptide-lengths" in smoke

    out_dir = tmp_path / "run_out"
    args = SimpleNamespace(
        output_dir=str(out_dir),
        vcf=["/tmp/a.vcf", "/tmp/b.vcf"],
        bam="/tmp/reads.bam",
        output_json_file=str(out_dir / "ranked.json"),
        vaccine_type=["peptide"],
    )
    write_run_summary(args, patient_info=None, source="pipeline")
    summary = (out_dir / "run_summary.txt").read_text()
    assert "vcf: /tmp/a.vcf, /tmp/b.vcf" in summary
    assert "['/tmp/a.vcf'" not in summary
    assert "JSON data:" in summary
    assert "ranked.json" in summary
