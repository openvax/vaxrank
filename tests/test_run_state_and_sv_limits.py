"""Regression tests for explicit RunState/Python API (#1173) and Isovar SV limits (#1191)."""

import ast
import csv
import json
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest
from isovar.cli.protein_sequence_args import sv_kwargs_from_args

from vaxrank import RankedRun, RunState, rank_inputs, replay_saved_design
from vaxrank.cli import entry_point
from vaxrank.cli.arg_parser import parse_vaxrank_args
from vaxrank.direct_input import run_direct_variants
from vaxrank.peptide import PeptideConstructConfig

REPO_ROOT = Path(__file__).resolve().parents[1]
LENS_FIXTURE = REPO_ROOT / "tests" / "data" / "epitope_fixtures" / "lens_example.tsv"
PARSER_BOOKKEEPING_ATTRS = frozenset({
    "_parser_defaults",
    "_explicit_cli_args",
    "_explicit_cli_flags",
})


# ---------------------------------------------------------------------------
# #1173 — Explicit RunState, zero library imports of cli.entry_point, Python API
# ---------------------------------------------------------------------------


def test_library_modules_do_not_import_cli_entry_point_or_mutate_private_args():
    """No non-CLI module imports vaxrank.cli.entry_point or assigns args._* (#1173)."""
    vaxrank_dir = REPO_ROOT / "vaxrank"
    offending_imports: list[str] = []
    offending_attr_writes: list[str] = []

    for path in sorted(vaxrank_dir.rglob("*.py")):
        rel = path.relative_to(vaxrank_dir)
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        is_cli = rel.parts[0] == "cli"
        is_arg_parser = rel == Path("cli/arg_parser.py")

        for node in ast.walk(tree):
            if not is_cli:
                if isinstance(node, ast.ImportFrom):
                    mod = node.module or ""
                    if "cli.entry_point" in mod or (mod == "cli" and any(a.name == "entry_point" for a in node.names)):
                        offending_imports.append(f"{rel}:{node.lineno}")
                elif isinstance(node, ast.Import):
                    for alias in node.names:
                        if "cli.entry_point" in alias.name:
                            offending_imports.append(f"{rel}:{node.lineno}")

            if not is_arg_parser and isinstance(node, ast.Assign):
                for target in node.targets:
                    if (
                        isinstance(target, ast.Attribute)
                        and isinstance(target.value, ast.Name)
                        and target.value.id == "args"
                        and target.attr.startswith("_")
                    ):
                        offending_attr_writes.append(f"{rel}:{node.lineno}: args.{target.attr}")

    assert offending_imports == []
    assert offending_attr_writes == []


def test_python_rank_inputs_and_replay_without_argparse_matches_cli(tmp_path):
    """Python rank_inputs and replay_saved_design work without argparse and match CLI order (#1173)."""
    cli_dir = tmp_path / "cli_out"
    saved_epitopes = tmp_path / "saved_predictions.tsv"
    ranked_json = tmp_path / "ranked.json"

    cli_args = parse_vaxrank_args([
        "--external-input", str(LENS_FIXTURE),
        "--vaccine-type", "peptide",
        "--output-dir", str(cli_dir),
        "--output-epitopes", str(saved_epitopes),
        "--output-json-file", str(ranked_json),
        "--no-processing-aware-annotation",
    ])
    entry_point._run_parsed_cli(cli_args, [])

    # CLI run must not attach private runtime state onto the parsed Namespace
    private_on_args = {k for k in vars(cli_args) if k.startswith("_")}
    assert private_on_args <= PARSER_BOOKKEEPING_ATTRS

    # Ranked JSON must not serialize private runtime attributes
    ranked_payload = json.loads(ranked_json.read_text(encoding="utf-8"))
    assert not any(k.startswith("_") for k in ranked_payload.get("args", {}))

    with (cli_dir / "ranked_candidates.csv").open(newline="", encoding="utf-8") as handle:
        cli_rows = list(csv.DictReader(handle))
    cli_peptides = [row["amino_acids"] for row in cli_rows]
    assert cli_peptides

    # Pure Python import without argparse.Namespace
    py_run = rank_inputs(LENS_FIXTURE, vaccine_types=["peptide"])
    assert isinstance(py_run, RankedRun)
    assert isinstance(py_run.state, RunState)
    assert py_run.dataset is not None
    assert py_run.patient_info is not None
    assert py_run.dataset.assembly_references is not None
    assert not hasattr(py_run.dataset, "_assembly_references")

    py_peptides = [peptides[0].amino_acids for _, peptides in py_run.ranked if peptides]
    assert py_peptides == cli_peptides

    # Pure Python replay of saved native EpitopeDataset without argparse.Namespace
    replayed = replay_saved_design(saved_epitopes)
    assert isinstance(replayed, RankedRun)
    assert replayed.dataset is not None
    assert replayed.dataset.assembly_references is not None
    assert not hasattr(replayed.dataset, "_assembly_references")
    replayed_peptides = [
        peptides[0].amino_acids for _, peptides in replayed.ranked if peptides
    ]
    assert replayed_peptides == cli_peptides

    # Replay restores the exact saved peptide products when policy & options match
    saved_peptide_cfg = replayed.state.saved_modality_config.get("peptide", {})
    restored = replayed.restore_products(
        "peptide",
        PeptideConstructConfig(**{
            k: v for k, v in saved_peptide_cfg.items()
            if k in PeptideConstructConfig.__dataclass_fields__
        }),
        context={"target_alleles": list(saved_peptide_cfg.get("target_alleles") or [])},
    )
    assert restored is not None
    assert len(restored) == len(cli_peptides)


def test_two_python_runs_in_one_process_have_independent_state():
    """Two concurrent/sequential rank_inputs runs keep completely separate RunState (#1173)."""
    run_full = rank_inputs(LENS_FIXTURE, vaccine_types=["peptide"])
    run_capped = rank_inputs(LENS_FIXTURE, vaccine_types=["peptide"], max_sources=1)

    assert run_full.state is not run_capped.state
    assert run_full.dataset is not run_capped.dataset
    assert len(run_capped.ranked) == 1
    assert len(run_full.ranked) >= len(run_capped.ranked)

    # Mutating one run's state cannot bleed into the other
    run_full.state.masked_mhc_alleles.append("HLA-A*02:01")
    assert run_capped.state.masked_mhc_alleles == []


# ---------------------------------------------------------------------------
# #1191 — Forward all inherited Isovar SV search limits to run_isovar
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "sv_flags",
    [
        [],
        ["--sv-max-scanned-records", "100"],
        ["--sv-max-read-groups", "5"],
        ["--sv-max-query-bases", "900"],
        ["--sv-timeout-seconds", "8"],
        ["--include-sv-exploratory-orfs"],
        [
            "--sv-max-scanned-records", "100",
            "--sv-max-read-groups", "5",
            "--sv-max-query-bases", "900",
            "--sv-timeout-seconds", "8",
        ],
        [
            "--sv-max-scanned-records", "100",
            "--sv-max-read-groups", "5",
            "--sv-max-query-bases", "900",
            "--sv-timeout-seconds", "8",
            "--include-sv-exploratory-orfs",
        ],
    ],
)
def test_direct_run_forwards_all_isovar_sv_limits_matching_standalone_isovar(
    tmp_path, sv_flags
):
    """All four Isovar SV search limits and exploratory ORFs reach run_isovar (#1191)."""
    from pyensembl import ensembl_grch38
    from varcode import Variant, VariantCollection

    bam_path = tmp_path / "tumor.bam"
    bam_path.write_bytes(b"BAM")
    snv = Variant(contig="17", start=7674220, ref="C", alt="T", genome=ensembl_grch38)

    args = parse_vaxrank_args([
        "--variant", "17", "7674220", "C", "T",
        "--bam", str(bam_path),
        "--genome", "GRCh38",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--output-csv", str(tmp_path / "out.csv"),
        *sv_flags,
    ])
    expected = sv_kwargs_from_args(args)

    captured: dict = {}

    def fake_run_isovar(**kwargs):
        captured.update(kwargs)
        return []

    state = RunState()
    run_direct_variants(
        args,
        loaded_variants=VariantCollection([snv]),
        state=state,
        hooks={
            "run_isovar": fake_run_isovar,
            "alignment_file_from_args": lambda _args: MagicMock(),
            "read_collector_from_args": lambda _args: MagicMock(),
            "protein_sequence_creator_from_args": lambda _args: SimpleNamespace(
                protein_sequence_length=35
            ),
            "filter_threshold_dict_from_args": lambda _args: {},
            "phasing_parameters_from_args": lambda _args, _variants: {},
            "germline_variants_from_args": lambda _args, _variants: None,
        },
    )

    # Exact parity with isovar.cli.protein_sequence_args.sv_kwargs_from_args
    if expected:
        assert captured.get("sv_options") == expected["sv_options"]
    else:
        assert "sv_options" not in captured

    # Direct run populated RunState without mutating private attrs onto args
    assert state.candidate_prediction_mode == "direct inference"
    assert state.input_species_scope
    assert {k for k in vars(args) if k.startswith("_")} <= PARSER_BOOKKEEPING_ATTRS


def test_sv_budget_exhaustion_matches_standalone_isovar_and_saved_evidence(tmp_path):
    """Budget exhaustion yields the same unassessed reason and saved evidence as Isovar (#1191)."""
    from isovar import run_isovar
    from isovar.cli.rna_args import alignment_file_from_args
    from varcode.cli import variant_collection_from_args
    from vaxrank.epitope_dataset import EpitopeDataset

    b16_bam = REPO_ROOT / "tests" / "data" / "b16.f10" / "b16.combined.bam"
    vcf = tmp_path / "sv_budget.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr9\t82927100\tsv_del\tG\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=82927300\n",
        encoding="utf-8",
    )
    saved_epitopes = tmp_path / "saved_sv.tsv"
    args = parse_vaxrank_args([
        "--vcf", str(vcf),
        "--bam", str(b16_bam),
        "--genome", "GRCm38",
        "--mhc-predictor", "random",
        "--mhc-alleles", "H2-Kb",
        "--mhc-peptide-lengths", "8",
        "--sv-max-scanned-records", "1",
        "--output-epitopes", str(saved_epitopes),
        "--output-csv", str(tmp_path / "out.csv"),
    ])

    vc = variant_collection_from_args(args)
    small, svs = vc.partition_structural_variants()
    sv_genome = svs[0].genome
    iso_results = run_isovar(
        variants=small,
        alignment_file=alignment_file_from_args(args, genome=sv_genome),
        sv_variants=svs,
        sv_genome=sv_genome,
        **sv_kwargs_from_args(args),
    )

    state = RunState()
    vax_results = run_direct_variants(args, state=state)

    iso_sv = iso_results[0].sv_rna_result
    vax_sv = vax_results.isovar_results[0].sv_rna_result
    assert iso_sv["status"] == "unassessed"
    assert iso_sv["budget_exceeded"] == "scanned_record_limit"
    assert vax_sv["status"] == iso_sv["status"]
    assert vax_sv["budget_exceeded"] == iso_sv["budget_exceeded"]
    assert vax_sv["limitations"] == iso_sv["limitations"]
    assert vax_sv["budget"]["max_scanned_records"] == 1

    # Saved native EpitopeDataset preserves the exact direct-source outcome
    reloaded = EpitopeDataset.load(saved_epitopes)
    assert len(reloaded.direct_sources) == 1
    assert state.dataset is not None

