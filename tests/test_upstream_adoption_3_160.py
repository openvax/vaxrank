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

"""Integration tests for pyensembl 2.48 / varcode 15.21.1 / isovar 2.34.1 /
mhctools 4.43.0 / topiary 6.36.0 adoption in Vaxrank 3.160.0."""

from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock
import hashlib
import random

import mhctools
import pandas as pd
import pytest
import topiary
import varcode
from mhctools import (
    BindingPrediction,
    BindingPredictionCollection,
    HumanTAPSMM,
    MouseTAPSMM,
    Panel,
    RandomBindingPredictor,
)
from pyensembl import ensembl_grch38
from topiary import TopiaryPredictor
from topiary.ranking import EvalContext

from vaxrank.cli.arg_parser import parse_vaxrank_args
from vaxrank.cli.entry_point import run_cli
from vaxrank.cli.epitope_config_args import (
    epitope_config_from_args,
    has_epitope_config_overrides,
)
from vaxrank.direct_input import resolve_germline_window_bp, run_direct_variants
from vaxrank.epitope_config import EpitopeConfig
from vaxrank.epitope_dsl import build_score_node, prediction_kind_for_method
from vaxrank.epitope_logic import (
    EpitopePredictionRequest,
    IncompatibleCandidateModelError,
    predict_epitopes,
    predict_epitopes_batch,
    validate_candidate_models,
)
from vaxrank.mutant_protein_fragment import MutantProteinFragment
from vaxrank.run_state import RunState

B16_DIR = Path(__file__).parent / "data/b16.f10"
B16_VCF = B16_DIR / "b16.vcf"
B16_BAM = B16_DIR / "b16.combined.bam"


class _DeterministicBindingPredictor(RandomBindingPredictor):
    """Deterministic MHC predictor for multi-worker parity checks."""

    def predict_peptides(self, peptides):
        rows = []
        for peptide in peptides:
            for allele in self.alleles:
                digest = hashlib.sha256(f"{allele}:{peptide}".encode()).digest()
                val = int.from_bytes(digest[:4], "big") / float(2**32)
                affinity = 20.0 + val * 400.0
                rows.append(
                    BindingPrediction(
                        allele=allele,
                        peptide=peptide,
                        score=1.0 - val * 0.5,
                        affinity=affinity,
                        percentile_rank=0.1 + val * 1.5,
                        prediction_method_name="random",
                    )
                )
        return BindingPredictionCollection(rows)


def test_direct_run_forwards_germline_window_overlap_and_dna_annotation(tmp_path):
    """--germline-window-bp, --germline-overlap, and precomputed DNAAnnotation reach Isovar."""
    bam_path = tmp_path / "tumor.bam"
    bam_path.write_bytes(b"BAM")
    effects_json = tmp_path / "effects.json"
    snv = varcode.Variant(contig="17", start=7674220, ref="C", alt="T", genome=ensembl_grch38)

    args = parse_vaxrank_args([
        "--variant", "17", "7674220", "C", "T",
        "--bam", str(bam_path),
        "--genome", "GRCh38",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--germline-window-bp", "2500",
        "--germline-overlap", "drop",
        "--output-effects-json", str(effects_json),
        "--output-csv", str(tmp_path / "out.csv"),
    ])
    assert resolve_germline_window_bp(args) == 2500

    captured = {}

    def fake_run_isovar(**kwargs):
        captured.update(kwargs)
        return []

    state = RunState()
    run_direct_variants(
        args,
        loaded_variants=varcode.VariantCollection([snv]),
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

    assert captured["germline_window_bp"] == 2500
    assert captured["germline_overlap"] == "drop"
    assert captured["dna_annotation"] is state.dna_annotation
    assert state.dna_annotation is not None
    assert effects_json.is_file()

    args_all = parse_vaxrank_args([
        "--variant", "17", "7674220", "C", "T",
        "--bam", str(bam_path),
        "--genome", "GRCh38",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--germline-window-bp", "all",
    ])
    assert resolve_germline_window_bp(args_all) is None


def test_b16_multi_worker_isovar_matches_serial_with_precomputed_dna(tmp_path, monkeypatch):
    """Isovar 2.34.1 persistent worker pool + precomputed DNA effects match serial B16 output."""
    import mhctools.cli

    def _make_predictors(args):
        alleles = mhctools.cli.mhc_alleles_from_args(args)
        lengths = getattr(args, "mhc_peptide_lengths", None) or getattr(args, "mhc_epitope_lengths", None) or [8]
        return [_DeterministicBindingPredictor(alleles=alleles, default_peptide_lengths=lengths)]

    monkeypatch.setattr(mhctools.cli, "predictors_from_args", _make_predictors)

    serial_csv = tmp_path / "serial.csv"
    parallel_csv = tmp_path / "parallel.csv"
    serial_effects = tmp_path / "serial_effects.json"
    parallel_effects = tmp_path / "parallel_effects.json"

    common = [
        "--vcf", str(B16_VCF),
        "--bam", str(B16_BAM),
        "--genome", "GRCm38:102",
        "--mhc-predictor", "random",
        "--mhc-alleles", "H2-Kb,H2-Db",
        "--mhc-peptide-lengths", "8",
        "--no-processing-aware-annotation",
    ]
    run_cli(common + [
        "--num-workers", "1",
        "--output-effects-json", str(serial_effects),
        "--output-csv", str(serial_csv),
    ])
    run_cli(common + [
        "--num-workers", "2",
        "--output-effects-json", str(parallel_effects),
        "--output-csv", str(parallel_csv),
    ])

    serial_df = pd.read_csv(serial_csv)
    parallel_df = pd.read_csv(parallel_csv)
    assert not serial_df.empty
    pd.testing.assert_frame_equal(serial_df, parallel_df)


def test_varcode_vcf45_svlen_only_and_invalid_end_rejection(tmp_path):
    """Varcode 15.21.1 VCF 4.5 SVLEN-only symbolic deletions parse cleanly; END<=POS fails loudly."""
    from varcode.cli import variant_collection_from_args

    good_vcf = tmp_path / "vcf45_svlen.vcf"
    good_vcf.write_text(
        "##fileformat=VCFv4.5\n"
        "##reference=GRCh38\n"
        '##ALT=<ID=DEL,Description="Deletion">\n'
        '##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="Length of SV">\n'
        '##INFO=<ID=SVCLAIM,Number=A,Type=String,Description="Claim for SV">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr17\t7674220\tsv_del_1\tC\t<DEL>\t.\tPASS\tSVLEN=-300;SVCLAIM=D\n",
        encoding="utf-8",
    )
    args = parse_vaxrank_args([
        "--vcf", str(good_vcf),
        "--genome", "GRCh38",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
    ])
    vc = variant_collection_from_args(args)
    small, svs = vc.partition_structural_variants()
    assert len(small) == 0
    assert len(svs) == 1
    assert svs[0].start == 7674220
    assert svs[0].end == 7674520

    bad_vcf = tmp_path / "vcf45_bad_end.vcf"
    bad_vcf.write_text(
        "##fileformat=VCFv4.5\n"
        "##reference=GRCh38\n"
        '##ALT=<ID=INV,Description="Inversion">\n'
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n'
        '##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="Length of SV">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr17\t7674220\tsv_inv_bad\tC\t<INV>\t.\tPASS\tEND=7674100;SVLEN=500\n",
        encoding="utf-8",
    )
    bad_args = parse_vaxrank_args([
        "--vcf", str(bad_vcf),
        "--genome", "GRCh38",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
    ])
    with pytest.raises(ValueError, match="END"):
        variant_collection_from_args(bad_args)


def test_validate_candidate_models_enforces_species_for_class1_and_tapsmm():
    """Class1Processing/Class1Presentation and Human/Mouse TAPSMM fail early on wrong host or alleles."""
    human_mhc = RandomBindingPredictor(alleles=["HLA-A*02:01"], default_peptide_lengths=[9])
    mouse_mhc = RandomBindingPredictor(alleles=["H2-Kb"], default_peptide_lengths=[9])
    human_tap = HumanTAPSMM()
    mouse_tap = MouseTAPSMM()

    # Matching host & alleles pass cleanly.
    validate_candidate_models(TopiaryPredictor(models=[human_mhc, human_tap]), host_taxon_id=9606)
    validate_candidate_models(TopiaryPredictor(models=[mouse_mhc, mouse_tap]), host_taxon_id=10090)

    # Cross-species host taxon mismatches raise IncompatibleCandidateModelError.
    with pytest.raises(IncompatibleCandidateModelError, match="Homo sapiens"):
        validate_candidate_models(human_tap, host_taxon_id=10090)
    with pytest.raises(IncompatibleCandidateModelError, match="Mus musculus"):
        validate_candidate_models(mouse_tap, host_taxon_id=9606)

    # Cross-species sibling MHC allele mismatches are rejected eagerly by
    # TopiaryPredictor.__init__ (topiary>=6.37.0, openvax/topiary#835) and by
    # validate_candidate_models when wrapped in a Panel.
    with pytest.raises(ValueError, match="HumanTAPSMM"):
        TopiaryPredictor(models=[mouse_mhc, human_tap])
    with pytest.raises(ValueError, match="MouseTAPSMM"):
        TopiaryPredictor(models=[human_mhc, mouse_tap])
    with pytest.raises(IncompatibleCandidateModelError, match="HumanTAPSMM"):
        validate_candidate_models(Panel([mouse_mhc, human_tap]))
    with pytest.raises(IncompatibleCandidateModelError, match="MouseTAPSMM"):
        validate_candidate_models(Panel([human_mhc, mouse_tap]))

    # Wrapped Panel models are unwrapped and validated against host_taxon_id.
    with pytest.raises(IncompatibleCandidateModelError, match="Homo sapiens"):
        validate_candidate_models(Panel([human_tap]), host_taxon_id=10090)

    # Topiary and mhctools Class1Processing composites reject non-human hosts and alleles.
    # Supply lightweight stub components so CI runners without DeepTAP/MHCflurry weights
    # exercise the real composite classes without external artifact downloads.
    stub_component = SimpleNamespace(
        default_peptide_lengths=(9,),
        alleles=None,
        kind_support=lambda: {},
    )
    for cls in (topiary.Class1Processing, mhctools.Class1Processing):
        model = cls(
            mhcflurry_predictor=stub_component,
            deeptap_predictor=stub_component,
        )
        validate_candidate_models(model, host_taxon_id=9606)
        with pytest.raises(IncompatibleCandidateModelError, match="Class1Processing"):
            validate_candidate_models(model, host_taxon_id=10090)
        # TopiaryPredictor.__init__ already rejects non-human alleles eagerly.
        with pytest.raises(ValueError, match="Class1Processing"):
            TopiaryPredictor(models=[mouse_mhc, model])


def test_tapsmm_and_class1_processing_dsl_through_vaxrank(human_genome_grch37):
    """TAPSMM predictions flow through single and batched Vaxrank scoring and Topiary 6.36 DSL."""
    variant = varcode.Variant("7", 140453136, "A", "T", human_genome_grch37)  # BRAF V600E
    fragment = MutantProteinFragment.from_variant_dna(
        variant,
        protein_sequence_length=25,
        effects=[variant.effects().top_priority_effect()],
    )
    assert fragment is not None

    alleles = ["HLA-A*02:01"]
    ec_default = EpitopeConfig(binding_affinity_cutoff=50000.0, min_epitope_score=1e-5)

    random.seed(11)
    base_eps = predict_epitopes(
        RandomBindingPredictor(alleles=alleles, default_peptide_lengths=[9]),
        protein_fragment=fragment,
        epitope_config=ec_default,
        genome=human_genome_grch37,
    )

    random.seed(11)
    combo = TopiaryPredictor(
        models=[
            RandomBindingPredictor(alleles=alleles, default_peptide_lengths=[9]),
            HumanTAPSMM(),
        ]
    )
    combo_eps = predict_epitopes(
        combo,
        protein_fragment=fragment,
        epitope_config=ec_default,
        genome=human_genome_grch37,
    )
    assert len(combo_eps) == len(base_eps)
    assert {e.sequence: e.per_allele_scores for e in combo_eps} == {
        e.sequence: e.per_allele_scores for e in base_eps
    }

    target_eps = [e for e in combo_eps if e.overlaps_mutation and not e.occurs_in_reference]
    assert target_eps
    for ep in target_eps:
        tap_preds = ep.predictions_for("tap_transport")
        assert [p.predictor_name for p in tap_preds] == ["tap_smm_human"]
        assert ep.reference_comparator is not None
        wt_tap = ep.reference_comparator.predictions_for("tap_transport")
        assert [p.predictor_name for p in wt_tap] == ["tap_smm_human"]

    # Batched prediction parity with TAPSMM + opt-in tap_transport DSL scoring.
    ec_tap = EpitopeConfig(
        score_expr="affinity.logistic(350, 150) + 0.05 * peptide_view(tap_transport.score)",
        min_epitope_score=0.0,
    )
    random.seed(11)
    single_tap = predict_epitopes(
        combo,
        protein_fragment=fragment,
        epitope_config=ec_tap,
        genome=human_genome_grch37,
    )
    random.seed(11)
    (batch_tap,) = predict_epitopes_batch(
        combo,
        [EpitopePredictionRequest(protein_fragment=fragment, genome=human_genome_grch37)],
        epitope_config=ec_tap,
    )
    assert {e.sequence: e.per_allele_scores for e in single_tap} == {
        e.sequence: e.per_allele_scores for e in batch_tap
    }
    assert any(
        single_tap[i].per_allele_scores != combo_eps[i].per_allele_scores
        for i in range(min(len(single_tap), len(combo_eps)))
    )

    # Topiary 6.36 class1_processing_expression evaluates through Vaxrank EpitopeConfig DSL.
    expr_str = str(topiary.class1_processing_expression())
    ec_proc = EpitopeConfig(score_expr=expr_str, min_epitope_score=0.0)
    df = pd.DataFrame(
        [
            {
                "source_sequence_name": "seq1",
                "peptide": "LATEKSRWS",
                "peptide_length": 9,
                "peptide_offset": 0,
                "allele": "HLA-A*02:01",
                "kind": "pMHC_affinity",
                "prediction_method_name": "mhcflurry",
                "predictor_version": "2.1.1",
                "value": 50.0,
                "affinity": 50.0,
                "score": 0.9,
                "percentile_rank": 0.4,
            },
            {
                "source_sequence_name": "seq1",
                "peptide": "LATEKSRWS",
                "peptide_length": 9,
                "peptide_offset": 0,
                "allele": "",
                "kind": "antigen_processing",
                "prediction_method_name": "mhcflurry",
                "predictor_version": "2.1.1",
                "value": None,
                "affinity": None,
                "score": 0.65,
                "percentile_rank": None,
            },
            {
                "source_sequence_name": "seq1",
                "peptide": "LATEKSRWS",
                "peptide_length": 9,
                "peptide_offset": 0,
                "allele": "",
                "kind": "tap_transport",
                "prediction_method_name": "deeptap_cla",
                "predictor_version": "1.0",
                "value": None,
                "affinity": None,
                "score": 0.85,
                "percentile_rank": None,
            },
        ]
    )
    ctx = EvalContext(df)
    scores = build_score_node(ec_proc).eval(ctx).reindex(ctx.group_index)
    score = float(scores.loc[("seq1", "LATEKSRWS", 0, "HLA-A*02:01")])
    assert 0.5 < score < 1.0


def test_method_kind_map_and_default_processing_predictor_cli():
    """New mhctools 4.43 / topiary 6.36 methods map to canonical kinds and CLI defaults."""
    assert prediction_kind_for_method("mhcflurry_processing") == "antigen_processing"
    assert prediction_kind_for_method("class1_processing") == "antigen_processing"
    assert prediction_kind_for_method("class1_presentation") == "pMHC_presentation"
    assert prediction_kind_for_method("deeptap") == "tap_transport"
    assert prediction_kind_for_method("tap_smm_human") == "tap_transport"
    assert prediction_kind_for_method("tap_smm_mouse") == "tap_transport"
    assert prediction_kind_for_method("eramer") == "erap_trimming"
    assert prediction_kind_for_method("pepsickle") == "proteasome_cleavage"

    args = parse_vaxrank_args([
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--default-processing-predictor", "class1_processing",
    ])
    cfg = epitope_config_from_args(args, merged_config={})
    assert cfg.default_methods == {"antigen_processing": "class1_processing"}
    assert has_epitope_config_overrides(args, {})
