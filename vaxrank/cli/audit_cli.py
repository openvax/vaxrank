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
            "Run a non-mutating final-construct audit (whole-peptide half-life "
            "via Topiary predict_from_named_peptides and/or site-resolved "
            "cleavage profiles) on explicit ConstructSequence JSON files or "
            "emitted peptide/mRNA manifest.json files."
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
    return parser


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

    constructs = _load_constructs_from_input(input_path)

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

    from ..construct_audit import audit_construct_sequence, write_construct_audits

    audits = [
        audit_construct_sequence(
            construct,
            half_life_predictor=half_life_predictor,
            cleavage_profiles=tuple(profiles_by_index[idx]),
            plifepred2_value_verified_hours=args.plifepred2_verified_hours,
        )
        for idx, construct in enumerate(constructs)
    ]

    output_json = Path(args.output_json)
    output_json.parent.mkdir(parents=True, exist_ok=True)
    output_html = Path(args.output_html) if args.output_html else None
    if output_html is not None:
        output_html.parent.mkdir(parents=True, exist_ok=True)

    write_construct_audits(audits, json_path=output_json, html_path=output_html)
    print(f"Wrote {len(audits)} construct audit(s) to {output_json}", file=sys.stderr)
    return 0
