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

"""CLI handler for ``vaxrank audit <constructs_or_manifest.json>``."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
from typing import Sequence

import argcomplete

from .help import HelpArgumentParser


def _build_parser(prog: str = "vaxrank audit") -> argparse.ArgumentParser:
    parser = HelpArgumentParser(
        prog=prog,
        description=(
            "Run a non-mutating final-construct audit (whole-peptide half-life, "
            "site-resolved cleavage profiles, and opt-in complete-construct MHC, "
            "exact-self, and tissue-risk near-self safety inventories) on explicit "
            "ConstructSequence JSON files or emitted peptide/mRNA manifest.json files."
        ),
    )
    parser.add_argument(
        "input_json",
        help="Path to a ConstructSequence list JSON (save_construct_sequences) "
             "or an emitted peptide/mRNA manifest.json with construct_provenance.",
    )
    parser.add_argument(
        "--output-json", "-o", required=True,
        help="Destination path for lossless native ConstructAudit JSON.",
    )
    parser.add_argument(
        "--output-html", default=None,
        help="Optional destination path for the escaped HTML construct audit report.",
    )
    parser.add_argument(
        "--half-life-cache", action="append", default=[],
        help="Optional Topiary output cache (TSV/CSV/Parquet) of allele-free "
             "whole-peptide half-life predictions loaded via CachedPredictor. "
             "Repeat to compose multiple single-model caches.",
    )
    parser.add_argument(
        "--plifepred2-verified-hours", action="store_true", default=False,
        help="Opt in to treating PlifePred2 value entries as verified physical "
             "hours (off by default; PlifePred2 native scores are never "
             "interpreted as verified hours automatically).",
    )
    parser.add_argument(
        "--pepsickle", action="store_true", default=False,
        help="Run site-resolved proteasomal cleavage auditing (Pepsickle) on "
             "each final construct.",
    )
    parser.add_argument(
        "--pepsickle-human-only", action="store_true", default=False,
        help="Use Pepsickle's experimental human-only model subset.",
    )
    parser.add_argument(
        "--serum-peptidases", action="store_true", default=False,
        help="Run the reviewed extracellular/serum peptidase panel on each "
             "final construct.",
    )
    parser.add_argument(
        "--mhc-cache", action="append", default=[],
        help="Optional Topiary output cache (TSV/CSV/Parquet) of MHC predictions "
             "over final construct sequences for opt-in complete-window safety "
             "auditing. Repeat to compose multiple cached models. Requires "
             "--genome or --host-reference for self-proteome screening.",
    )
    parser.add_argument(
        "--predictor", "--mhc-predictor", dest="mhc_predictor", default=None,
        help="Optional live mhctools predictor name (e.g. random, netmhcpan, mhcflurry) "
             "for opt-in final-construct MHC safety auditing. Requires --mhc-alleles "
             "and a self reference (--genome or --host-reference).",
    )
    parser.add_argument(
        "--mhc-alleles", action="append", default=[],
        help="MHC allele(s) (comma- or space-separated, repeatable) used with "
             "--mhc-predictor and/or --tissue-risk-predictions.",
    )
    parser.add_argument(
        "--mhc-peptide-lengths", action="append", nargs="+", default=None,
        help="Peptide length(s) (e.g. 8 9 10 11; repeatable or comma-separated) "
             "used with --mhc-predictor and/or --tissue-risk-predictions.",
    )
    parser.add_argument(
        "--genome", default=None,
        help="Reference genome name or Ensembl release (e.g. GRCh38, 93, 110) "
             "for provenance-complete exact-self screening and tissue-risk protein resolution.",
    )
    parser.add_argument(
        "--host-reference", default=None,
        help="Optional serialized HostReference JSON path for exact-self screening "
             "(mutually exclusive with --genome).",
    )
    parser.add_argument(
        "--mhc-species", default=None,
        help="Optional host/MHC species name for explicit host-taxon validation.",
    )
    parser.add_argument(
        "--risk-ligand-index", default=None,
        help="Optional precomputed native JSON PatientHLARiskLigandIndex for opt-in "
             "near-self tissue-risk similarity auditing (requires MHC + self-reference).",
    )
    parser.add_argument(
        "--tissue-risk-predictions", default=None,
        help="Optional Topiary prediction table (TSV/CSV/Parquet) over OncoRef "
             "tissue-risk proteins to build a PatientHLARiskLigandIndex on the fly "
             "(requires --genome, --mhc-alleles, and --mhc-peptide-lengths).",
    )
    parser.add_argument(
        "--safety-tissue-group", action="append", default=[],
        help="Optional OncoRef safety tissue group name (repeatable) used with "
             "--tissue-risk-predictions (defaults to all OncoRef safety tissue groups).",
    )
    parser.add_argument(
        "--protein-resolution",
        choices=("representative", "all_isoforms"),
        default="representative",
        help="Isoform resolution mode when building a risk ligand index from "
             "--tissue-risk-predictions (default: representative).",
    )
    parser.add_argument(
        "--save-risk-ligand-index", default=None,
        help="Optional destination JSON path to save a risk ligand index built "
             "from --tissue-risk-predictions for reuse in subsequent audits.",
    )
    parser.add_argument(
        "--viral-antigens-fasta", default=None, metavar="FASTA",
        help="Optional FASTA of trial-specific viral antigen proteins overriding "
             "the bundled canonical oncovirus catalog (HPV16/18, EBV, HBV, MCPyV).",
    )
    parser.add_argument(
        "--intended-ligand", action="append", default=[], metavar="PEPTIDE",
        help="Optional intended target ligand sequence (repeatable) to overlay "
             "exact internal vs boundary cleavage sites and separate from "
             "strong non-target non-CTA self-ligand findings.",
    )
    parser.add_argument(
        "--cta-catalog-ids", default=None, metavar="PATH",
        help="Optional JSON or newline-delimited list of pinned CTA gene IDs "
             "for separating CTA vs non-CTA self-reference sources (shared "
             "CTA/non-CTA ligands remain flagged).",
    )
    parser.add_argument(
        "--comparison-json", default=None, metavar="PATH",
        help="Optional destination path for a lossless native ConstructComparisonReport JSON.",
    )
    parser.add_argument(
        "--comparison-html", default=None, metavar="PATH",
        help="Optional destination path for the escaped HTML construct comparison report.",
    )
    return parser


def parse_allele_list(raw_values: Sequence[str]) -> tuple[str, ...]:
    """Split repeatable comma/whitespace-separated allele arguments."""
    alleles: list[str] = []
    for entry in raw_values:
        for token in str(entry).replace(",", " ").split():
            if token:
                alleles.append(token)
    return tuple(alleles)


def parse_peptide_length_list(
    raw_values: Sequence[int | str | Sequence[int | str]] | None,
) -> tuple[int, ...] | None:
    """Accumulate repeatable comma/whitespace-separated positive peptide lengths (#1203)."""
    if not raw_values:
        return None
    lengths: list[int] = []
    seen: set[int] = set()
    for entry in raw_values:
        items = (
            [entry]
            if isinstance(entry, (int, str))
            else list(entry)
        )
        for item in items:
            for token in str(item).replace(",", " ").split():
                try:
                    value = int(token)
                except ValueError as error:
                    raise ValueError(
                        f"Invalid --mhc-peptide-lengths value {token!r}: expected positive integer"
                    ) from error
                if value <= 0:
                    raise ValueError(
                        f"Invalid --mhc-peptide-lengths value {value}: expected positive integer"
                    )
                if value not in seen:
                    seen.add(value)
                    lengths.append(value)
    return tuple(lengths) if lengths else None


def validate_cli_file_paths(
    planned_outputs: Sequence[tuple[str, Path]],
    input_paths: Sequence[tuple[str, Path]],
) -> None:
    """Reject directory destinations and same-file / hard-link collisions before writing (#1201, #1202)."""
    from ..construct_audit import same_filesystem_target

    checked_outputs: list[tuple[str, Path]] = []
    for out_flag, out_path in planned_outputs:
        expanded = out_path.expanduser()
        if expanded.exists() and expanded.is_dir():
            raise IsADirectoryError(
                f"{out_flag} must be a file path, not an existing directory: {str(expanded)!r}"
            )
        if expanded.parent.exists() and not expanded.parent.is_dir():
            raise NotADirectoryError(
                f"{out_flag} parent is not a directory: {str(expanded.parent)!r}"
            )
        for prev_flag, prev_path in checked_outputs:
            if same_filesystem_target(prev_path, expanded):
                raise ValueError(
                    f"{prev_flag} and {out_flag} must use different output files "
                    f"({str(prev_path)!r} and {str(expanded)!r} refer to the same file)"
                )
        checked_outputs.append((out_flag, expanded))

    expanded_inputs = [(in_flag, in_path.expanduser()) for in_flag, in_path in input_paths]
    for out_flag, out_path in checked_outputs:
        for in_flag, in_path in expanded_inputs:
            if same_filesystem_target(in_path, out_path):
                raise ValueError(
                    f"{out_flag} must not overwrite input {in_flag} "
                    f"({str(out_path)!r} and {str(in_path)!r} refer to the same file)"
                )


def resolve_audit_genome(spec: str):
    """Resolve an Ensembl release number or reference genome name."""
    from pyensembl import EnsemblRelease, genome_for_reference_name

    text = str(spec).strip()
    if text.isdigit():
        return EnsemblRelease(int(text))
    return genome_for_reference_name(text)


def build_audit_mhc_predictor(
    *,
    mhc_caches: Sequence[str],
    mhc_predictor_name: str | None,
    alleles: tuple[str, ...],
    peptide_lengths: tuple[int, ...] | None,
):
    """Build an optional TopiaryPredictor for complete-construct MHC auditing."""
    models = []
    if mhc_caches:
        from topiary import CachedPredictor

        models.extend(CachedPredictor.from_topiary_output(path) for path in mhc_caches)
    if mhc_predictor_name:
        if not alleles:
            raise ValueError("--mhc-predictor requires --mhc-alleles")
        from mhctools.cli import make_mhc_arg_parser, mhc_binding_predictor_from_args

        mhc_argv = ["--mhc-predictor", mhc_predictor_name, "--mhc-alleles", *alleles]
        if peptide_lengths:
            mhc_argv.extend([
                "--mhc-peptide-lengths",
                ",".join(str(int(length)) for length in peptide_lengths),
            ])
        mhc_ns = make_mhc_arg_parser().parse_args(mhc_argv)
        models.append(mhc_binding_predictor_from_args(mhc_ns))
    if not models:
        return None
    from topiary import TopiaryPredictor

    return TopiaryPredictor(models=models)


def load_or_build_risk_ligand_index(
    *,
    risk_ligand_index_path: str | None,
    tissue_risk_predictions_path: str | None,
    genome,
    alleles: tuple[str, ...],
    peptide_lengths: tuple[int, ...] | None,
    tissue_group_names: Sequence[str],
    protein_resolution: str,
    save_path: str | None,
):
    """Load a serialized PatientHLARiskLigandIndex or build one from cached tissue predictions."""
    if risk_ligand_index_path and tissue_risk_predictions_path:
        raise ValueError(
            "Pass --risk-ligand-index or --tissue-risk-predictions, not both"
        )
    if save_path and not tissue_risk_predictions_path:
        raise ValueError(
            "--save-risk-ligand-index requires --tissue-risk-predictions"
        )
    if risk_ligand_index_path:
        from ..construct_audit import load_risk_ligand_index

        return load_risk_ligand_index(risk_ligand_index_path)
    if not tissue_risk_predictions_path:
        return None
    if genome is None:
        raise ValueError("--tissue-risk-predictions requires --genome")
    if not alleles:
        raise ValueError("--tissue-risk-predictions requires --mhc-alleles")
    if not peptide_lengths:
        raise ValueError("--tissue-risk-predictions requires --mhc-peptide-lengths")

    from topiary import read_csv, read_tsv
    from ..construct_audit import save_risk_ligand_index
    from ..risk_ligand import (
        PROTEIN_RESOLUTION_ALL_ISOFORMS,
        PROTEIN_RESOLUTION_REPRESENTATIVE,
        resolve_tissue_risk_protein_sequences,
        risk_ligand_index_from_prediction_frame,
    )
    from ..text_io import native_table_separator
    from ..tissue_risk import derive_tissue_risk_proteins

    resolution_map = {
        "representative": PROTEIN_RESOLUTION_REPRESENTATIVE,
        "all_isoforms": PROTEIN_RESOLUTION_ALL_ISOFORMS,
    }
    resolution_policy = resolution_map.get(protein_resolution, protein_resolution)

    pred_path = Path(tissue_risk_predictions_path)
    if pred_path.suffix.lower() == ".parquet":
        import pandas as pd

        predictions_df = pd.read_parquet(pred_path)
    else:
        reader = read_tsv if native_table_separator(str(pred_path)) == "\t" else read_csv
        predictions_df = reader(str(pred_path)).df

    tissue_risk = derive_tissue_risk_proteins(
        tissue_group_names=tuple(tissue_group_names) if tissue_group_names else None,
    )
    protein_sequences = resolve_tissue_risk_protein_sequences(
        tissue_risk,
        genome,
        resolution_policy=resolution_policy,
    )
    index = risk_ligand_index_from_prediction_frame(
        predictions_df,
        protein_sequences=protein_sequences,
        alleles=alleles,
        peptide_lengths=peptide_lengths,
    )
    if save_path:
        save_dest = Path(save_path)
        save_dest.parent.mkdir(parents=True, exist_ok=True)
        save_risk_ligand_index(index, save_dest)
    return index


def _peptide_input_for_construct(construct):
    from mhctools import PeptideInput

    n_term = "free"
    c_term = "free"
    length = len(construct.sequence)
    for mod in construct.chemical_modifications:
        name = mod.name.lower()
        if mod.start == 0 and mod.end == 0:
            n_term = "acetylated" if "acetyl" in name else mod.name
        elif mod.start == length and mod.end == length:
            c_term = "amidated" if "amid" in name else mod.name
    return PeptideInput(construct.sequence, n_term=n_term, c_term=c_term)


def _load_constructs_from_input(path: Path):
    from ..construct_audit import load_construct_sequences
    from ..construct_sequence import ConstructPlacement, ConstructSequence
    from ..native_serialization import from_native_json

    try:
        return load_construct_sequences(path)
    except ValueError as primary_error:
        raw = json.loads(path.read_text(encoding="utf8"))
        if not isinstance(raw, list):
            raise primary_error
        constructs: list[ConstructSequence] = []
        for idx, item in enumerate(raw):
            if not isinstance(item, dict) or "construct_provenance" not in item:
                raise primary_error
            placements = from_native_json(
                json.dumps(item["construct_provenance"]), tuple
            )
            for placement in placements:
                if not isinstance(placement, ConstructPlacement):
                    raise ValueError(
                        f"Manifest item {idx + 1} construct_provenance entry is not a ConstructPlacement"
                    )
                constructs.append(placement.construct)
        if not constructs:
            raise ValueError(f"No ConstructSequence records found in {str(path)!r}")
        return constructs


def run(args_list: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    argcomplete.autocomplete(parser)
    args = parser.parse_args(list(args_list) if args_list is not None else None)

    input_path = Path(args.input_json)
    if not input_path.is_file():
        raise FileNotFoundError(f"Construct input file not found: {input_path}")

    # Guard against directory destinations, hard-link / same-file collisions (#1162, #1201, #1202).
    planned_outputs = [("--output-json", Path(args.output_json))]
    if args.output_html:
        planned_outputs.append(("--output-html", Path(args.output_html)))
    if args.save_risk_ligand_index:
        planned_outputs.append(("--save-risk-ligand-index", Path(args.save_risk_ligand_index)))
    if args.comparison_json:
        planned_outputs.append(("--comparison-json", Path(args.comparison_json)))
    if args.comparison_html:
        planned_outputs.append(("--comparison-html", Path(args.comparison_html)))
    audit_inputs: list[tuple[str, Path]] = [("input_json", input_path)]
    for in_flag, raw_vals in (
        ("--half-life-cache", args.half_life_cache),
        ("--mhc-cache", args.mhc_cache),
        ("--host-reference", [args.host_reference] if args.host_reference else ()),
        ("--risk-ligand-index", [args.risk_ligand_index] if args.risk_ligand_index else ()),
        ("--tissue-risk-predictions", [args.tissue_risk_predictions] if args.tissue_risk_predictions else ()),
        ("--viral-antigens-fasta", [args.viral_antigens_fasta] if args.viral_antigens_fasta else ()),
        ("--cta-catalog-ids", [args.cta_catalog_ids] if args.cta_catalog_ids else ()),
    ):
        for raw_val in raw_vals:
            if raw_val:
                audit_inputs.append((in_flag, Path(raw_val)))
    validate_cli_file_paths(planned_outputs, audit_inputs)

    constructs = _load_constructs_from_input(input_path)

    if args.genome and args.host_reference:
        raise ValueError("Pass --genome or --host-reference, not both")
    if args.risk_ligand_index and args.tissue_risk_predictions:
        raise ValueError("Pass --risk-ligand-index or --tissue-risk-predictions, not both")
    if args.save_risk_ligand_index and not args.tissue_risk_predictions:
        raise ValueError("--save-risk-ligand-index requires --tissue-risk-predictions")

    alleles = parse_allele_list(args.mhc_alleles)
    peptide_lengths = parse_peptide_length_list(args.mhc_peptide_lengths)
    mhc_requested = bool(args.mhc_cache or args.mhc_predictor)
    near_self_requested = bool(args.risk_ligand_index or args.tissue_risk_predictions)
    if args.mhc_predictor and not alleles:
        raise ValueError("--mhc-predictor requires --mhc-alleles")
    if near_self_requested and (not mhc_requested or (not args.genome and not args.host_reference)):
        raise ValueError(
            "Near-self risk ligand auditing requires both an MHC predictor "
            "(--mhc-cache or --mhc-predictor) and a self reference "
            "(--genome or --host-reference)"
        )
    if mhc_requested and not args.genome and not args.host_reference:
        raise ValueError(
            "Complete-construct MHC auditing (--mhc-predictor or --mhc-cache) "
            "requires a self reference (--genome or --host-reference)"
        )

    from ..oncovirus import load_oncovirus_catalog

    viral_catalog = load_oncovirus_catalog(args.viral_antigens_fasta)

    genome = resolve_audit_genome(args.genome) if args.genome else None
    host_reference = args.host_reference or None

    mhc_predictor = build_audit_mhc_predictor(
        mhc_caches=args.mhc_cache,
        mhc_predictor_name=args.mhc_predictor,
        alleles=alleles,
        peptide_lengths=peptide_lengths,
    )
    risk_ligand_index = load_or_build_risk_ligand_index(
        risk_ligand_index_path=args.risk_ligand_index,
        tissue_risk_predictions_path=args.tissue_risk_predictions,
        genome=genome,
        alleles=alleles,
        peptide_lengths=peptide_lengths,
        tissue_group_names=args.safety_tissue_group,
        protein_resolution=args.protein_resolution,
        save_path=None,
    )

    half_life_predictor = None
    if args.half_life_cache:
        from topiary import CachedPredictor, TopiaryPredictor

        caches = [CachedPredictor.from_topiary_output(path) for path in args.half_life_cache]
        half_life_predictor = TopiaryPredictor(models=caches)

    profiles_by_index: list[list] = [[] for _ in constructs]
    if args.pepsickle or args.serum_peptidases:
        peptide_inputs = [_peptide_input_for_construct(c) for c in constructs]
        if args.pepsickle:
            from ..cleavage_inference import audit_pepsickle_inputs

            pepsickle_profiles = audit_pepsickle_inputs(
                peptide_inputs, human_only=args.pepsickle_human_only
            )
            for idx, profile in enumerate(pepsickle_profiles):
                profiles_by_index[idx].append(profile)
        if args.serum_peptidases:
            from mhctools.peptidases import get_cleavage_model
            from ..cleavage_inference import audit_peptidase_inputs
            from ..window_selection import SERUM_PANEL

            for model_name in SERUM_PANEL:
                model_profiles = audit_peptidase_inputs(
                    peptide_inputs, get_cleavage_model(model_name)
                )
                for idx, profile in enumerate(model_profiles):
                    profiles_by_index[idx].append(profile)

    from ..construct_audit import (
        audit_construct_sequence,
        build_construct_comparison_report,
        load_cta_gene_ids,
        render_construct_comparison_html,
        write_construct_audits,
    )

    intended_ligands = tuple(
        item.strip() for item in (args.intended_ligand or ()) if str(item).strip()
    )
    cta_gene_ids = load_cta_gene_ids(args.cta_catalog_ids) if args.cta_catalog_ids else None

    audits = [
        audit_construct_sequence(
            construct,
            mhc_predictor=mhc_predictor,
            genome=genome,
            host_reference=host_reference,
            mhc_species=args.mhc_species,
            half_life_predictor=half_life_predictor,
            cleavage_profiles=tuple(profiles_by_index[idx]),
            plifepred2_value_verified_hours=args.plifepred2_verified_hours,
            risk_ligand_index=risk_ligand_index,
            viral_catalog=viral_catalog,
        )
        for idx, construct in enumerate(constructs)
    ]

    output_json = Path(args.output_json)
    output_html = Path(args.output_html) if args.output_html else None
    extra_outputs: list[tuple[str | Path, str]] = []
    if args.save_risk_ligand_index and risk_ligand_index is not None:
        from ..native_serialization import to_native_json

        extra_outputs.append((Path(args.save_risk_ligand_index), to_native_json(risk_ligand_index)))
    if args.comparison_json or args.comparison_html:
        from ..native_serialization import to_native_json

        comparison = build_construct_comparison_report(
            audits,
            intended_ligands=intended_ligands,
            cta_gene_ids=cta_gene_ids,
            alleles=alleles,
        )
        if args.comparison_json:
            extra_outputs.append((Path(args.comparison_json), to_native_json(comparison)))
        if args.comparison_html:
            extra_outputs.append(
                (Path(args.comparison_html), render_construct_comparison_html(comparison))
            )

    write_construct_audits(
        audits,
        json_path=output_json,
        html_path=output_html,
        extra_outputs=extra_outputs,
        intended_ligands=intended_ligands,
        cta_gene_ids=cta_gene_ids,
    )
    summary = f"Wrote {len(audits)} construct audit(s) to {output_json}"
    if mhc_predictor is not None:
        returned = sum(1 for a in audits if a.mhc_status == "predictions_returned")
        no_preds = sum(1 for a in audits if a.mhc_status == "no_predictions")
        unassessed = sum(1 for a in audits if a.mhc_status == "unassessed")
        failed = sum(1 for a in audits if a.mhc_status == "failed")
        summary += (
            f" (MHC: {returned} predictions_returned, {no_preds} no_predictions, "
            f"{unassessed} unassessed, {failed} failed)"
        )
        if failed or unassessed:
            details = [
                f"{a.construct.name}: {a.mhc_status}"
                + (f" ({a.error_message})" if a.error_message else f" ({', '.join(a.reason_codes)})")
                for a in audits
                if a.mhc_status in ("failed", "unassessed")
            ]
            print(
                f"WARNING: MHC auditing did not complete for {failed} failed and "
                f"{unassessed} unassessed construct(s): {'; '.join(details)}",
                file=sys.stderr,
            )
    print(summary, file=sys.stderr)
    return 0
