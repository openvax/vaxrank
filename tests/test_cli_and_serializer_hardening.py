"""Regression tests for #1160, #1165, #1169, #1170, #1172, and #1178."""

import io
import logging
import logging.config
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest
from isovar import AlleleRead, IsovarResult, ReadEvidence
from pyensembl import EnsemblRelease
from topiary import TopiaryResult, combine_sources
from varcode import Variant

from vaxrank.antigen_allocation import select_ranked_sources
from vaxrank.cli.arg_parser import check_args, parse_vaxrank_args
from vaxrank.cli.compare_cli import _build_parser as build_compare_parser
from vaxrank.cli.entry_point import run_cli
from vaxrank.compare import load_run_bundle
from vaxrank.direct_input import dna_only_isovar_results
from vaxrank.epitope_config import EpitopeConfig
from vaxrank.epitope_dataset import EpitopeDataset
from vaxrank.mutant_protein_fragment import MutantProteinFragment
from vaxrank.progress import redirect_logging_for_progress
from vaxrank.vaxrank_results import VaxrankResults, is_dna_only_isovar_result
from .test_core_logic_config import _make_epitope


LENS_EXAMPLE = Path(__file__).parent / "data/epitope_fixtures/lens_example.tsv"


# ---------------------------------------------------------------------------
# #1178 — redirect_logging_for_progress preserves handler levels and stops DEBUG leaks
# ---------------------------------------------------------------------------


def test_logging_conf_disables_propagation_and_redirect_preserves_levels(tmp_path):
    """Package loggers do not propagate to root and redirected handlers keep their level (#1178)."""
    conf_path = Path(__file__).resolve().parents[1] / "vaxrank" / "logging.conf"
    log_file = tmp_path / "vaxrank.log"
    logging.config.fileConfig(
        str(conf_path),
        defaults={"logfilename": str(log_file)},
        disable_existing_loggers=False,
    )
    for name in ("vaxrank", "isovar", "varcode", "pyensembl", "mhctools", "datacache"):
        assert not logging.getLogger(name).propagate

    # Capture console output through a custom stderr stream on both root and vaxrank
    buf = io.StringIO()
    vax_logger = logging.getLogger("vaxrank.test_redirect_1178")
    root = logging.getLogger()
    for h in root.handlers:
        if isinstance(h, logging.StreamHandler) and not isinstance(h, logging.FileHandler):
            h.stream = buf
    parent = logging.getLogger("vaxrank")
    for h in parent.handlers:
        if isinstance(h, logging.StreamHandler) and not isinstance(h, logging.FileHandler):
            h.stream = buf

    with redirect_logging_for_progress():
        vax_logger.debug("secret_debug_line_1178")
        vax_logger.info("single_info_line_1178")

    emitted = buf.getvalue()
    assert "secret_debug_line_1178" not in emitted
    assert emitted.count("single_info_line_1178") == 1

    # Also verify redirecting a logger whose console handler is CRITICAL preserves CRITICAL
    custom = logging.getLogger("vaxrank.test_custom_critical_1178")
    custom.propagate = False
    custom_buf = io.StringIO()
    crit_handler = logging.StreamHandler(custom_buf)
    crit_handler.setLevel(logging.CRITICAL)
    custom.handlers = [crit_handler]
    with redirect_logging_for_progress(loggers=[custom]):
        custom.debug("suppressed_debug")
        custom.info("suppressed_info")
        custom.warning("suppressed_warning")
        custom.critical("visible_critical")
    assert "suppressed_" not in custom_buf.getvalue()
    assert "visible_critical" in custom_buf.getvalue()


# ---------------------------------------------------------------------------
# #1170 — Reject negative --max-sources and NaN/inf scoring thresholds early
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("field, bad_value", [
    ("logistic_epitope_score_midpoint", float("nan")),
    ("logistic_epitope_score_midpoint", float("inf")),
    ("logistic_epitope_score_width", float("nan")),
    ("logistic_epitope_score_width", float("inf")),
    ("min_epitope_score", float("nan")),
    ("min_epitope_score", float("inf")),
    ("binding_affinity_cutoff", float("nan")),
    ("binding_affinity_cutoff", float("inf")),
    ("percentile_rank_cutoff", float("nan")),
    ("percentile_rank_cutoff", float("inf")),
])
def test_epitope_config_rejects_non_finite_thresholds(field, bad_value):
    with pytest.raises(ValueError, match=f"{field} must be finite"):
        EpitopeConfig(**{field: bad_value})


def test_select_ranked_sources_rejects_negative_limit_and_allows_zero():
    assert select_ranked_sources([], limit=0) == []
    with pytest.raises(ValueError, match="max_sources must be a non-negative integer"):
        select_ranked_sources([], limit=-1)


def test_cli_rejects_negative_max_sources_and_non_finite_scoring_before_loading(tmp_path):
    missing_input = tmp_path / "does_not_exist.tsv"
    out_csv = tmp_path / "ranked.csv"

    # Negative --max-sources fails in check_args before opening input files
    args_neg = parse_vaxrank_args([
        "--external-input", str(missing_input),
        "--max-sources", "-1",
        "--output-csv", str(out_csv),
    ])
    with pytest.raises(ValueError, match="--max-sources"):
        check_args(args_neg)

    # Zero --max-sources stays supported
    args_zero = parse_vaxrank_args([
        "--external-input", str(LENS_EXAMPLE),
        "--max-sources", "0",
        "--no-processing-aware-annotation",
        "--output-csv", str(out_csv),
    ])
    check_args(args_zero)

    import msgspec

    # Non-finite --min-epitope-score fails before opening inputs
    args_nan = parse_vaxrank_args([
        "--external-input", str(missing_input),
        "--min-epitope-score", "nan",
        "--output-csv", str(out_csv),
    ])
    with pytest.raises((ValueError, msgspec.ValidationError), match="min_epitope_score must be finite"):
        check_args(args_nan)

    # Non-finite YAML overrides (.inf / .nan) via --config-value fail before opening inputs
    args_yaml_inf = parse_vaxrank_args([
        "--external-input", str(missing_input),
        "--config-value", "epitopes.logistic_midpoint=.inf",
        "--output-csv", str(out_csv),
    ])
    with pytest.raises((ValueError, msgspec.ValidationError), match="logistic_epitope_score_midpoint must be finite"):
        check_args(args_yaml_inf)

    args_yaml_nan = parse_vaxrank_args([
        "--external-input", str(missing_input),
        "--config-value", "epitopes.logistic_width=.nan",
        "--output-csv", str(out_csv),
    ])
    with pytest.raises((ValueError, msgspec.ValidationError), match="logistic_epitope_score_width must be finite"):
        check_args(args_yaml_nan)


# ---------------------------------------------------------------------------
# #1169 — VaxrankResults.to_json treats DNA-only placeholders as DNA-only
# ---------------------------------------------------------------------------


def test_vaxrank_results_to_json_roundtrips_dna_only_placeholders_and_keeps_rna_provenance():
    genome = EnsemblRelease(93)
    variant = Variant("17", 58089866, "G", "A", genome=genome)
    placeholders = dna_only_isovar_results([variant])
    assert len(placeholders) == 1
    assert is_dna_only_isovar_result(placeholders[0])

    # DNA-only with retained fragment serializes without sample_id/source and preserves variants/summaries
    dna_fragment = MutantProteinFragment(
        variant=variant,
        gene_name="DYNLL2",
        amino_acids="ACDEFGHIKLMNPQRSTVWY",
        mutant_amino_acid_start_offset=5,
        mutant_amino_acid_end_offset=6,
        supporting_reference_transcripts=[],
        n_overlapping_reads=0,
        n_alt_reads=0,
        n_ref_reads=0,
        n_alt_reads_supporting_protein_sequence=0,
        n_overlapping_fragments=0,
        n_alt_fragments=0,
        n_ref_fragments=0,
        n_alt_fragments_supporting_protein_sequence=0,
        sequence_source="varcode_translation",
    )
    dna_res = VaxrankResults(
        isovar_results=placeholders,
        variant_to_vaccine_peptides_dict={},
        ranked_vaccine_peptides=[],
        retained_protein_fragments=[dna_fragment],
    )
    raw_json = dna_res.to_json()
    restored = VaxrankResults.from_json(raw_json)
    assert restored.isovar_protein_hypotheses is None
    assert restored.variants == [variant]
    assert restored.variant_counts()["num_total_variants"] == 1
    assert len(restored.retained_protein_fragments) == 1
    assert restored.retained_protein_fragments[0].amino_acids == dna_fragment.amino_acids

    # Real RNA run with zero supporting reads still requires sample_id & source and retains provenance
    rna_zero_reads = IsovarResult(
        variant=variant,
        read_evidence=ReadEvidence(
            trimmed_base1_start=variant.start,
            trimmed_ref=variant.ref,
            trimmed_alt=variant.alt,
            ref_reads=[],
            alt_reads=[],
            other_reads=[],
        ),
        predicted_effect=placeholders[0].predicted_effect,
        sorted_protein_sequences=[],
        filter_values={"min_alt_rna_reads": False, "min_alt_rna_fragments": False},
    )
    assert not is_dna_only_isovar_result(rna_zero_reads)
    rna_res = VaxrankResults(
        isovar_results=[rna_zero_reads],
        variant_to_vaccine_peptides_dict={},
        ranked_vaccine_peptides=[],
    )
    with pytest.raises(ValueError, match="sample_id and source"):
        rna_res.to_json()
    rna_json = rna_res.to_json(sample_id="S1", source="tumor.bam")
    restored_rna = VaxrankResults.from_json(rna_json)
    assert restored_rna.isovar_protein_hypotheses is not None
    assert restored_rna.isovar_protein_hypotheses["sample_id"] == "S1"
    assert restored_rna.isovar_protein_hypotheses["source"] == "tumor.bam"

    # Real RNA result carrying reads is never mistaken for DNA-only
    rna_with_read = IsovarResult(
        variant=variant,
        read_evidence=ReadEvidence(
            trimmed_base1_start=variant.start,
            trimmed_ref=variant.ref,
            trimmed_alt=variant.alt,
            ref_reads=[],
            alt_reads=[AlleleRead(prefix="AAAA", allele="A", suffix="TTTT", name="r1")],
            other_reads=[],
        ),
        predicted_effect=placeholders[0].predicted_effect,
        sorted_protein_sequences=[],
        filter_values={"rna_support": False},
    )
    assert not is_dna_only_isovar_result(rna_with_read)


# ---------------------------------------------------------------------------
# #1172 — vaxrank compare loads native .tsv, .csv, .tsv.gz, .csv.gz and dirs
# ---------------------------------------------------------------------------


def test_compare_loads_all_native_encodings_and_gzip_directory(tmp_path):
    """load_run_bundle produces identical order, keys, and policy across .tsv/.csv/.tsv.gz/.csv.gz (#1172)."""
    base_tsv = tmp_path / "native.tsv"
    run_cli([
        "--external-input", str(LENS_EXAMPLE),
        "--no-processing-aware-annotation",
        "--output-epitopes", str(base_tsv),
    ])
    ds = EpitopeDataset.load(base_tsv)

    paths = {}
    for ext in (".tsv", ".csv", ".tsv.gz", ".csv.gz"):
        out_path = tmp_path / f"exported{ext}"
        ds.save(out_path)
        paths[ext] = out_path

    bundles = {ext: load_run_bundle(path) for ext, path in paths.items()}
    ref = bundles[".tsv"]
    assert len(ref["ranked"]) == 3
    assert ref["policy"] is not None

    ref_keys = [r["target_key"] for r in ref["ranked"]]
    for ext, bundle in bundles.items():
        assert [r["target_key"] for r in bundle["ranked"]] == ref_keys, ext
        assert bundle["policy"] is not None, ext
        assert bundle["policy"]["effective_sha256"] == ref["policy"]["effective_sha256"]

    # Directory containing only a compressed native file loads cleanly
    gz_dir = tmp_path / "run_gz_dir"
    gz_dir.mkdir()
    ds.save(gz_dir / "candidate_predictions.tsv.gz")
    dir_bundle = load_run_bundle(gz_dir)
    assert [r["target_key"] for r in dir_bundle["ranked"]] == ref_keys
    assert dir_bundle["policy"]["effective_sha256"] == ref["policy"]["effective_sha256"]

    # Help text advertises the supported native encodings
    help_text = build_compare_parser().format_help()
    assert ".tsv.gz" in help_text and ".csv.gz" in help_text


# ---------------------------------------------------------------------------
# #1165 — Reject unavailable --output-isovar-csv / --output-passing-variants-csv
# ---------------------------------------------------------------------------


def test_imported_reports_reject_unavailable_direct_csv_outputs(tmp_path):
    """Imported reports fail loudly instead of succeeding without writing requested CSVs (#1165)."""
    reads_csv = tmp_path / "reads.csv"
    passing_csv = tmp_path / "passing.csv"
    ranked_csv = tmp_path / "ranked.csv"

    with pytest.raises(ValueError, match="--output-isovar-csv"):
        run_cli([
            "--external-input", str(LENS_EXAMPLE),
            "--output-isovar-csv", str(reads_csv),
            "--no-processing-aware-annotation",
        ])
    assert not reads_csv.exists()

    # Even alongside a valid --output-csv, unavailable --output-isovar-csv still fails
    with pytest.raises(ValueError, match="--output-isovar-csv"):
        run_cli([
            "--external-input", str(LENS_EXAMPLE),
            "--output-csv", str(ranked_csv),
            "--output-isovar-csv", str(reads_csv),
            "--no-processing-aware-annotation",
        ])
    assert not reads_csv.exists()

    with pytest.raises(ValueError, match="--output-passing-variants-csv"):
        run_cli([
            "--external-input", str(LENS_EXAMPLE),
            "--output-passing-variants-csv", str(passing_csv),
            "--no-processing-aware-annotation",
        ])
    assert not passing_csv.exists()

    # Direct empty result writes a valid header-only passing-variants CSV
    empty_vcf = tmp_path / "empty.vcf"
    empty_vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    empty_passing = tmp_path / "empty_passing.csv"
    empty_isovar = tmp_path / "empty_isovar.csv"
    run_cli([
        "--genome", "GRCh38:93",
        "--vcf", str(empty_vcf),
        "--reference-fallback", "always",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--no-processing-aware-annotation",
        "--output-isovar-csv", str(empty_isovar),
        "--output-passing-variants-csv", str(empty_passing),
    ])
    assert empty_isovar.is_file()
    assert empty_passing.is_file()
    assert "has_vaccine_peptide" in empty_passing.read_text(encoding="utf-8")


# ---------------------------------------------------------------------------
# #1160 — Conflicting duplicate candidate scores report CLI flag and default 'best' on direct runs
# ---------------------------------------------------------------------------


def test_select_representatives_conflict_message_includes_cli_flag_and_offenders():
    """Conflicting score error reports offending IDs, scores, and --duplicate-candidates (#1160)."""
    ep_a = _make_epitope("SIINFEKL", 25.0, source_sequence="AASIINFEKLKK", offset=2)
    ep_b = _make_epitope("SIINFEKL", 100.0, source_sequence="GGSIINFEKLRR", offset=2)
    ep_a = SimpleNamespace(**{**ep_a.__dict__, "prediction_id": "obs_a", "per_allele_scores": {"HLA-A*02:01": 0.9}})
    ep_b = SimpleNamespace(**{**ep_b.__dict__, "prediction_id": "obs_b", "per_allele_scores": {"HLA-A*02:01": 0.4}})

    frame_a = pd.DataFrame([{
        "prediction_id": "obs_a",
        "source_sequence_name": "frag_a",
        "peptide": "SIINFEKL",
        "peptide_offset": 2,
        "peptide_length": 8,
        "allele": "HLA-A*02:01",
        "prediction_method_name": "mhcflurry",
        "predictor_version": "2.1",
        "kind": "pMHC_affinity",
        "value": 25.0,
        "affinity": 25.0,
        "percentile_rank": 0.2,
        "score": 0.9,
    }])
    frame_b = pd.DataFrame([{
        "prediction_id": "obs_b",
        "source_sequence_name": "frag_b",
        "peptide": "SIINFEKL",
        "peptide_offset": 2,
        "peptide_length": 8,
        "allele": "HLA-A*02:01",
        "prediction_method_name": "mhcflurry",
        "predictor_version": "2.1",
        "kind": "pMHC_affinity",
        "value": 100.0,
        "affinity": 100.0,
        "percentile_rank": 1.0,
        "score": 0.4,
    }])
    combined = combine_sources({"src_a": TopiaryResult(frame_a), "src_b": TopiaryResult(frame_b)}, sample_name="S")
    obs_by_pred = dict(
        combined.df[["prediction_id", "source_observation_id"]].drop_duplicates().itertuples(index=False, name=None)
    )
    ep_a.prediction_id = obs_by_pred["obs_a"]
    ep_b.prediction_id = obs_by_pred["obs_b"]
    ep_a.prediction_group_source = ep_a.prediction_id
    ep_b.prediction_group_source = ep_b.prediction_id

    ds = EpitopeDataset(epitopes=(ep_a, ep_b), result=combined)
    with pytest.raises(ValueError) as exc_info:
        ds.select_representatives("error")
    msg = str(exc_info.value)
    assert "conflicting scores" in msg.lower()
    assert "--duplicate-candidates best" in msg
    assert "HLA-A*02:01" in msg
    assert "0.9" in msg and "0.4" in msg

    best = ds.select_representatives("best")
    assert best == {(ep_a.prediction_id, "HLA-A*02:01")}
