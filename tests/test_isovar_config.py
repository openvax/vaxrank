"""Exercise the actual Isovar factory through Vaxrank's public RNA entry point."""

from importlib.resources import files
import json
from types import SimpleNamespace
from unittest.mock import Mock

import msgspec
import pytest
from mhctools import RandomBindingPredictor
from isovar.cli import protein_sequence_creator_from_args

from vaxrank.cli import make_vaxrank_arg_parser, run_vaxrank_from_parsed_args
from vaxrank.cli.isovar_config_args import resolve_isovar_args
from vaxrank.vaccine_config import VaccineConfig


@pytest.fixture
def run_config(monkeypatch, tmp_path):
    import mhctools.cli
    from vaxrank.cli import entry_point

    # Stub only I/O and expensive downstream ranking, not config or the creator.
    monkeypatch.setattr(entry_point, "variant_collection_from_args", lambda args: [])
    monkeypatch.setattr(entry_point, "filter_unannotatable_variants", lambda v: v)
    monkeypatch.setattr(entry_point, "alignment_file_from_args", lambda args: None)
    monkeypatch.setattr(entry_point, "read_collector_from_args", lambda args: None)
    monkeypatch.setattr(mhctools.cli, "predictors_from_args",
                        lambda args: [RandomBindingPredictor(['A0201'])])
    monkeypatch.setattr(entry_point, "run_vaxrank", lambda **kwargs: kwargs)
    captured = {}

    def capture(**kwargs):
        captured["creator"] = kwargs["protein_sequence_creator"]
        captured["germline_variants"] = kwargs["germline_variants"]
        captured["phasing"] = {k: v for k, v in kwargs.items() if "phasing" in k}
        captured["nc_orf_catalog"] = kwargs.get("nc_orf_catalog")
        captured["sv_options"] = kwargs.get("sv_options")
        return []

    monkeypatch.setattr(entry_point, "run_isovar", capture)

    def run(flags=(), yaml=None):
        options = ["--vcf", "unused.vcf", "--bam", "unused.bam",
                   "--mhc-predictor", "random", "--mhc-alleles", "HLA-A*02:01"]
        if yaml is not None:
            config = tmp_path / "config.yaml"
            config.write_text(yaml)
            options += ["--config", str(config)]
        args = make_vaxrank_arg_parser().parse_args(options + list(flags))
        result = run_vaxrank_from_parsed_args(args)
        run.germline_variants = captured["germline_variants"]
        run.phasing = captured["phasing"]
        run.nc_orf_catalog = captured["nc_orf_catalog"]
        run.sv_options = captured["sv_options"]
        return args, captured["creator"], result

    return run


@pytest.mark.parametrize("peptide,context", [(15, 29), (25, 49), (30, 59)])
@pytest.mark.parametrize("source", ["cli", "yaml"])
def test_adaptive_context_uses_resolved_peptide_size(run_config, peptide, context, source):
    flags = ["--vaccine-peptide-length", str(peptide)] if source == "cli" else []
    yaml = f"vaccine_peptides:\n  preferred_length: {peptide}\n" if source == "yaml" else None
    args, creator, result = run_config(flags, yaml)
    assert creator.protein_sequence_length == context
    assert args.protein_sequence_length == context  # effective run provenance
    assert args.protein_context_peptide_length == peptide
    assert creator.protein_sequence_preference == args.protein_sequence_preference == "balanced"
    assert creator.min_protein_sequence_support_fraction == args.min_protein_sequence_support_fraction == .85
    assert creator.min_variant_sequence_coverage == args.min_variant_sequence_coverage == 2
    assert result["vaccine_config"].padding_around_mutation == 5  # DNA fallback unchanged


def test_printed_default_yaml_does_not_reenable_old_padding(run_config):
    yaml = files("vaxrank.config").joinpath("default.yaml").read_text()
    args, creator, _ = run_config(yaml=yaml)
    assert args.protein_sequence_length == creator.protein_sequence_length == 49


@pytest.mark.parametrize("padding", [0, 5, 12])
@pytest.mark.parametrize("source", ["cli", "yaml"])
def test_explicit_legacy_padding_is_preserved(run_config, padding, source):
    flags = ["--padding-around-mutation", str(padding)] if source == "cli" else []
    yaml = f"vaccine_peptides:\n  padding_around_mutation: {padding}\n" if source == "yaml" else None
    args, creator, _ = run_config(flags, yaml)
    assert creator.protein_sequence_length == args.protein_sequence_length == 25 + 2 * padding


def test_explicit_context_length_wins_over_yaml_and_padding(run_config):
    args, creator, _ = run_config(
        ["--protein-sequence-length", "40", "--padding-around-mutation", "12"],
        "isovar:\n  protein_sequence_length: 60\nvaccine_peptides:\n  padding_around_mutation: 7\n")
    assert creator.protein_sequence_length == args.protein_sequence_length == 40


def test_yaml_context_length_wins_over_legacy_padding(run_config):
    _, creator, _ = run_config(
        ["--padding-around-mutation", "12"], "isovar:\n  protein_sequence_length: 40\n")
    assert creator.protein_sequence_length == 40


def test_isovar_peptide_override_is_separate_from_vaccine_size(run_config):
    args, creator, result = run_config(
        ["--protein-context-peptide-length", "30"],
        "vaccine_peptides:\n  preferred_length: 15\nisovar:\n  protein_context_peptide_length: 20\n")
    assert creator.protein_sequence_length == 59
    assert args.protein_context_peptide_length == 30
    assert result["vaccine_config"].preferred_peptide_length == 15


def test_yaml_controls_and_cli_explicit_defaults(run_config):
    yaml = ("isovar:\n  protein_sequence_preference: context\n"
            "  min_protein_sequence_support_fraction: 0.95\n"
            "  min_variant_sequence_coverage: 5\n")
    _, creator, _ = run_config(yaml=yaml)
    assert (creator.protein_sequence_preference, creator.min_protein_sequence_support_fraction,
            creator.min_variant_sequence_coverage) == ("context", .95, 5)
    _, creator, _ = run_config(
        ["--protein-sequence-preference", "balanced", "--min-protein-sequence-support-fraction", ".85",
         "--min-variant-sequence-coverage", "2"], yaml)
    assert (creator.protein_sequence_preference, creator.min_protein_sequence_support_fraction,
            creator.min_variant_sequence_coverage) == ("balanced", .85, 2)


def test_set_overrides_and_explicit_zero_coverage(run_config):
    _, creator, _ = run_config([
        "--config-value", "isovar.protein_context_peptide_length=30",
        "--config-value", "isovar.min_variant_sequence_coverage=0",
        "--config-value", "isovar.min_protein_sequence_support_fraction=0.95",
    ])
    assert creator.protein_sequence_length == 59
    assert creator.min_variant_sequence_coverage == 0
    assert creator.min_protein_sequence_support_fraction == .95


def test_historical_policy_remains_explicit(run_config):
    args, creator, _ = run_config([
        "--protein-sequence-length", "20", "--protein-sequence-preference", "support"])
    assert creator.protein_sequence_preference == args.protein_sequence_preference == "support"
    assert creator.candidate_context_lengths() == [20]


@pytest.mark.parametrize("name,value", [
    ("protein_sequence_preference", "invalid"),
    ("min_protein_sequence_support_fraction", "1.01"),
    ("min_protein_sequence_support_fraction", ".nan"),
    ("min_variant_sequence_coverage", "-1"),
    ("min_variant_sequence_coverage", "true"),
    ("protein_context_peptide_length", "0"),
    ("protein_sequence_length", "-1"),
    ("min_variant_sequence_coverge", "2"),
])
def test_invalid_yaml_fails_before_io(run_config, name, value):
    with pytest.raises((ValueError, msgspec.ValidationError)):
        run_config(yaml=f"isovar:\n  {name}: {value}\n")


def test_null_yaml_and_null_python_namespace_use_defaults(run_config):
    yaml = "isovar:\n" + "".join(f"  {name}: null\n" for name in (
        "protein_sequence_length", "protein_context_peptide_length", "protein_sequence_preference",
        "min_protein_sequence_support_fraction", "min_variant_sequence_coverage"))
    _, creator, _ = run_config(yaml=yaml)
    assert creator.protein_sequence_length == 49
    args = SimpleNamespace(protein_sequence_length=None, protein_context_peptide_length=None,
                           protein_sequence_preference=None, min_protein_sequence_support_fraction=None,
                           min_variant_sequence_coverage=None)
    resolve_isovar_args(args, VaccineConfig(preferred_peptide_length=30, max_peptide_length=30), {})
    assert args.protein_sequence_length is None  # Isovar, not Vaxrank, derives this
    assert args.protein_context_peptide_length == 30
    assert args.min_variant_sequence_coverage == 2


def test_python_callers_explicit_requests_survive_resolution():
    args = make_vaxrank_arg_parser().parse_args([
        "--vcf", "unused", "--bam", "unused", "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01"])
    args.protein_sequence_length = 40
    args.min_variant_sequence_coverage = 5
    resolve_isovar_args(args, VaccineConfig(preferred_peptide_length=30, max_peptide_length=30), {})
    creator = protein_sequence_creator_from_args(args)
    assert creator.protein_sequence_length == 40
    assert creator.min_variant_sequence_coverage == 5


def test_prediction_cache_does_not_change_rna_context_and_provenance(run_config, monkeypatch):
    from topiary import CachedPredictor

    cached = RandomBindingPredictor(['A0201'])
    loader = Mock(return_value=cached)
    monkeypatch.setattr(CachedPredictor, "from_topiary_output", loader)
    args, creator, result = run_config([
        "--prediction-cache", "predictions.tsv", "--vaccine-peptide-length", "30",
        "--min-variant-sequence-coverage", "5"])
    assert result["mhc_predictor"] is cached
    assert creator.protein_sequence_length == 59
    loader.assert_called_once()
    saved_args = json.loads(json.dumps(vars(args)))
    assert saved_args["protein_sequence_length"] == 59
    assert saved_args["protein_context_peptide_length"] == 30
    assert saved_args["protein_sequence_preference"] == "balanced"
    assert saved_args["min_protein_sequence_support_fraction"] == .85
    assert saved_args["min_variant_sequence_coverage"] == 5


def test_cached_report_parser_does_not_overwrite_saved_rna_policy():
    from vaxrank.cli.arg_parser import parse_vaxrank_args

    # Cached reporting updates saved arguments with only report-time options.
    # It must not introduce fresh RNA defaults into the old run's provenance.
    args = parse_vaxrank_args(["--input-json-file", "old-run.json"])
    saved = {"protein_sequence_length": 40, "protein_context_peptide_length": 30,
             "protein_sequence_preference": "support", "min_variant_sequence_coverage": 5,
             "min_protein_sequence_support_fraction": .95}
    updated = dict(saved, **vars(args))
    assert {key: updated[key] for key in saved} == saved


def test_germline_vcf_reaches_isovar(run_config, monkeypatch, tmp_path):
    """--germline-vcf comes from Isovar's parser and must not be dropped."""
    from pyensembl import cached_release
    from varcode import Variant
    from vaxrank.cli import entry_point

    genome = cached_release(75)
    somatic = Variant("17", 7577121, "G", "A", genome=genome)
    monkeypatch.setattr(entry_point, "variant_collection_from_args", lambda args: [somatic])
    normal = tmp_path / "normal.vcf"
    normal.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "17\t7577100\t.\tC\tT\t.\tPASS\t.\n")

    run_config(["--germline-vcf", str(normal)])
    (germline,) = run_config.germline_variants
    assert (germline.contig, germline.start, germline.ref, germline.alt) == (
        "17", 7577100, "C", "T")
    assert germline.genome == genome

    run_config()
    assert run_config.germline_variants is None




def test_directional_phasing_calibration_reaches_isovar(run_config, monkeypatch, tmp_path):
    from varcode import Variant
    from vaxrank.cli import entry_point
    variant = Variant("1", 123, "A", "G")
    monkeypatch.setattr(entry_point, "variant_collection_from_args", lambda args: [variant])
    profile = tmp_path / "rates.json"
    profile.write_text(json.dumps([dict(contig="1", start=123, ref="A", alt="G",
                                       ref_to_alt=0.1, alt_to_ref=0.02)]))
    run_config(["--phasing-error-rate", "0.03", "--max-p-value-for-phasing", "0.01",
                "--phasing-error-rates", str(profile)])
    assert run_config.phasing == dict(phasing_error_rate=0.03, max_p_value_for_phasing=0.01,
                                     phasing_error_rates={variant: (0.1, 0.02)})


def test_nc_orf_catalog_flag_reaches_isovar(run_config):
    """--nc-orf-catalog defaults to 'bundled', supports 'none' opt-out, and forwards paths."""
    run_config()
    assert run_config.nc_orf_catalog == "bundled"

    run_config(["--nc-orf-catalog", "none"])
    assert run_config.nc_orf_catalog is None

    run_config(["--nc-orf-catalog", "/tmp/custom-ncorfs.json.gz"])
    assert run_config.nc_orf_catalog == "/tmp/custom-ncorfs.json.gz"


def test_add_external_rescoring_args_reuses_upstream_nc_orf_catalog():
    """Parsers that already inherit --nc-orf-catalog from isovar>=2.29.0 do not collide."""
    import argparse
    from vaxrank.cli.arg_parser import add_external_rescoring_args

    parser = argparse.ArgumentParser()
    parser.add_argument("--nc-orf-catalog", default="bundled", metavar="CATALOG")
    add_external_rescoring_args(parser)
    parsed = parser.parse_args([])
    assert parsed.nc_orf_catalog == "bundled"

def test_normal_scope_preserves_complete_patient_baseline(run_config, monkeypatch, tmp_path):
    from pyensembl import cached_release
    from varcode import Variant, VariantCollection
    from vaxrank.cli import entry_point

    genome = cached_release(87)
    somatic = Variant("1", 20000, "A", "C", genome)
    monkeypatch.setattr(entry_point, "variant_collection_from_args", lambda args: VariantCollection([somatic]))
    # 1:69511 is inside OR4F5 coding exon ENSE00002319515 (49.5 kb from 1:20000),
    # whereas 1:50000 is deep intergenic (>14 kb from any annotated GRCh38 exon).
    path = tmp_path / "normal.vcf"
    path.write_text(
        "##fileformat=VCFv4.2\n##reference=GRCh38\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t20000\t.\tA\tC,G\t.\tPASS\t.\n"
        "1\t50000\t.\tC\tA\t.\tPASS\t.\n"
        "1\t69511\t.\tG\tT\t.\tPASS\t.\n")
    flags = ["--germline-vcf", str(path)]
    _, _, ranked = run_config(flags)
    assert {v.alt for v in run_config.germline_variants} == {"C", "G"}
    assert {v.alt for v in ranked["germline_variants"]} == {"C", "G", "T"}
    assert ranked["germline_variants"].metadata.get("exon_filtered") is True
    # Explicit --germline-window-bp all retains deep-intergenic calls as well.
    _, _, ranked_all = run_config(flags + ["--germline-window-bp", "all"])
    assert {v.alt for v in run_config.germline_variants} == {"C", "G", "A", "T"}
    assert {v.alt for v in ranked_all["germline_variants"]} == {"C", "G", "A", "T"}
    with pytest.warns(UserWarning, match="Dropping"):
        _, _, ranked = run_config(flags + ["--germline-overlap", "drop"])
    assert [v.alt for v in run_config.germline_variants] == ["G"]
    assert {v.alt for v in ranked["germline_variants"]} == {"G", "T"}
    with pytest.raises(ValueError, match="exact somatic/germline overlap"):
        run_config(flags + ["--germline-overlap", "error"])


def test_live_defaults_and_explicit_sv_limits_match_isovar(run_config):
    import isovar
    import topiary
    import varcode
    import vaxrank
    from isovar.cli import make_isovar_arg_parser, sv_kwargs_from_args
    from vaxrank.core_logic import resolve_reference_fallback

    args, creator, _ = run_config()
    assert creator.settings() == isovar.ProteinSequenceCreator().settings()
    assert args.germline_overlap == varcode.DEFAULT_GERMLINE_OVERLAP
    assert (not args.include_filtered) == varcode.DEFAULT_ONLY_PASSING
    assert run_config.nc_orf_catalog == isovar.DEFAULT_NC_ORF_CATALOG
    assert run_config.sv_options is None
    assert vaxrank.DEFAULT_CLASS1_PEPTIDE_LENGTHS == topiary.DEFAULT_CLASS1_EPITOPE_LENGTHS
    assert resolve_reference_fallback() == topiary.DEFAULT_REFERENCE_FALLBACK

    # Literal indels can use junction search even without separate SV inputs.
    flags = [
        "--sv-max-scanned-records", "401", "--sv-max-read-groups", "59",
        "--sv-max-query-bases", "6001", "--sv-timeout-seconds", "16",
        "--include-sv-exploratory-orfs", "--disable-variant-sequence-assembly",
        "--min-variant-sequence-coverage", "0", "--max-protein-sequences-per-variant", "0",
    ]
    standalone = make_isovar_arg_parser().parse_args(["--bam", "unused.bam", *flags])
    _, creator, _ = run_config(flags)
    assert run_config.sv_options == sv_kwargs_from_args(standalone)["sv_options"] == {
        "max_scanned_records": 401, "max_read_groups": 59, "max_query_bases": 6001,
        "timeout_seconds": 16, "include_exploratory_orfs": True,
    }
    assert creator.settings() == protein_sequence_creator_from_args(standalone).settings()


def test_changed_upstream_objective_only_applies_when_size_omitted(monkeypatch, run_config):
    from vaxrank.cli import isovar_config_args

    # The current Isovar objective and Vaxrank vaccine size happen to agree.
    # Exercise a future Isovar release where they differ.
    settings = dict(isovar_config_args.PROTEIN_SEQUENCE_DEFAULTS, protein_context_peptide_length=31)
    monkeypatch.setattr(isovar_config_args, "PROTEIN_SEQUENCE_DEFAULTS", settings)
    _, inherited, _ = run_config()
    assert inherited.protein_context_peptide_length == 31
    _, from_cli, _ = run_config(["--vaccine-peptide-length", "25"])
    _, from_yaml, _ = run_config(yaml="vaccine_peptides:\n  preferred_length: 25\n")
    assert from_cli.protein_context_peptide_length == from_yaml.protein_context_peptide_length == 25
