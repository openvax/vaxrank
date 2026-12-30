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

"""Regression tests for openvax/vaxrank#1397 runtime bottlenecks."""

from dataclasses import replace
from types import SimpleNamespace

import varcode

from vaxrank.config.policies import show_policy
from vaxrank.direct_input import can_prefilter_direct_predictions
from vaxrank.epitope_config import EpitopeConfig
from vaxrank.mutant_protein_fragment import MutantProteinFragment
from vaxrank.prediction_policy import configured_prediction_models
from vaxrank.reference_proteome import GermlineProteomeOverlay
from vaxrank.run_state import RunState


def test_dna_fallback_caches_predicted_effect_and_global_start_pos(
    human_genome_grch37, monkeypatch
):
    """#1397(1): DNA-fallback predicted_effect() and global_start_pos() cache across calls."""
    import vaxrank.mutant_protein_fragment as mpf

    variant = varcode.Variant("7", 117171154, "T", "A", genome=human_genome_grch37)
    fragment = MutantProteinFragment.from_variant_dna(variant, 35)
    assert fragment is not None
    assert fragment.dna_effect_selection is not None

    calls = 0
    real_candidates = mpf._dna_protein_candidates

    def counting_candidates(*args, **kwargs):
        nonlocal calls
        calls += 1
        return real_candidates(*args, **kwargs)

    monkeypatch.setattr(mpf, "_dna_protein_candidates", counting_candidates)

    # Freshly built DNA-fallback fragment already has its effect cached from construction.
    first_effect = fragment.predicted_effect()
    assert first_effect is not None
    wt_peptides = [
        fragment.wildtype_peptide_at(offset, 9)
        for offset in range(len(fragment.amino_acids) - 8)
    ]
    assert any(wt_peptides)
    for _offset, sub in fragment.generate_subsequences(25):
        assert sub.predicted_effect() is first_effect
        assert sub.wildtype_peptide_at(0, 9) is not None
    assert calls == 0

    # Deserialized DNA-fallback fragment validates once, then stays O(1) cached across
    # repeated wildtype_peptide_at(), global_start_pos(), and subsequence calls.
    restored = MutantProteinFragment.from_json(fragment.to_json())
    restored_no_offset = replace(restored, protein_start_offset=None)
    restored_wt = [
        restored.wildtype_peptide_at(offset, 9)
        for offset in range(len(restored.amino_acids) - 8)
    ]
    assert restored_wt == wt_peptides
    assert calls == 1
    for _offset, sub in restored.generate_subsequences(25):
        assert sub.predicted_effect() is not None
        assert sub.wildtype_peptide_at(0, 9) is not None
    assert calls == 1

    start_pos = restored_no_offset.global_start_pos()
    assert start_pos == fragment.global_start_pos()
    for _ in range(10):
        assert restored_no_offset.global_start_pos() == start_pos
    # Cold call on restored_no_offset (independent cache dict) runs once, never 10 times.
    assert calls == 2


def test_can_prefilter_direct_predictions_policy_classification():
    """#1397(2): Pure-MHC configs prefilter; column/WT/additive/MS configs defer."""
    # Pure row-local MHC configs prefilter safely.
    assert can_prefilter_direct_predictions(EpitopeConfig()) is True
    assert can_prefilter_direct_predictions(
        EpitopeConfig(filter_expr="affinity <= 500 & affinity.rank <= 2.0")
    ) is True
    assert can_prefilter_direct_predictions(
        EpitopeConfig(score_expr="1 / affinity.value", min_epitope_score=0.0)
    ) is True
    for name in ("openvax-v1", "presentation-v1", "presentation-ba-v1"):
        pol = show_policy(name)["epitopes"]["selection_policy"]
        assert can_prefilter_direct_predictions(EpitopeConfig(selection_policy=pol)) is True

    # Policies needing post-enrichment columns, WT comparators, or ranking_by must defer.
    for name in (
        "presentation-ba-cterm-v1",
        "lens-v1",
        "pvacseq-aggregate-v1",
        "protein-synthesis-odds-v1",
        "protein-synthesis-inv-rank-v1",
        "tesla-presentation-v1",
        "tesla-recognition-v1",
    ):
        pol = show_policy(name)["epitopes"]["selection_policy"]
        assert can_prefilter_direct_predictions(EpitopeConfig(selection_policy=pol)) is False

    # Custom expressions referencing non-MHC columns or WT comparators must defer.
    assert can_prefilter_direct_predictions(
        EpitopeConfig(filter_expr="wt.affinity.value > 500")
    ) is False
    assert can_prefilter_direct_predictions(
        EpitopeConfig(filter_expr="n_rna_alt >= 3")
    ) is False

    # Mode/evidence/export flags that depend on unfiltered rows must defer.
    assert can_prefilter_direct_predictions(EpitopeConfig(), mode="additive") is False
    assert can_prefilter_direct_predictions(
        EpitopeConfig(), hitlist_local_evidence=True
    ) is False
    assert can_prefilter_direct_predictions(
        EpitopeConfig(), output_policy_dir="/tmp/pol"
    ) is False
    assert can_prefilter_direct_predictions(
        EpitopeConfig(allele_free_evidence="selected")
    ) is False


def test_pooled_direct_prefiltering_drops_nonbinders_before_self_and_wt(
    tmp_path, mouse_genome, monkeypatch
):
    """#1397(2): Pooled --vcf + --input-manifest under openvax-v1 drops non-binders early."""
    import mhctools.cli
    from mhctools import BindingPrediction, BindingPredictionCollection
    from mhctools.base_predictor import BasePredictor

    from vaxrank.cli.entry_point import run_cli
    from vaxrank.epitope_dataset import EpitopeDataset
    from .input_scope_helpers import write_input_manifest
    from .test_epitope_dataset import evidence
    from .testing_helpers import data_path

    class SparseBinderPredictor(BasePredictor):
        def __init__(self, alleles):
            super().__init__(
                alleles=alleles,
                default_peptide_lengths=[8],
                min_peptide_length=8,
                max_peptide_length=8,
            )

        def predict_peptides(self, peptides):
            preds = []
            for idx, pep in enumerate(peptides):
                for allele in self.alleles:
                    # Only the first peptide passes the 5000 nM cutoff; all others are strong non-binders.
                    ic50 = 25.0 if idx == 0 else 45000.0
                    preds.append(
                        BindingPrediction(
                            allele=allele,
                            peptide=pep,
                            affinity=ic50,
                            percentile_rank=0.2 if idx == 0 else 95.0,
                            prediction_method_name="sparse_test",
                        )
                    )
            return BindingPredictionCollection(preds)

    table = tmp_path / "mouse-table.tsv"
    evidence(allele=["H2-Kb", "H2-Kb"]).to_tsv(table)
    manifest = write_input_manifest(
        tmp_path / "mouse-inputs.json",
        [("topiary", table)],
        reference_assembly=mouse_genome.reference_name,
        mhc_alleles=["H2-Kb", "H2-Db"],
    )

    import vaxrank.epitope_logic as epitope_logic

    self_lookup_sizes = []
    real_self_matches = epitope_logic.self_reference_matches

    def spy_self_matches(peptides, *args, **kwargs):
        peps = list(peptides)
        self_lookup_sizes.append(len(peps))
        return real_self_matches(peps, *args, **kwargs)

    monkeypatch.setattr(epitope_logic, "self_reference_matches", spy_self_matches)
    monkeypatch.setattr(
        mhctools.cli,
        "predictors_from_args",
        lambda args: [SparseBinderPredictor(["H2-Kb", "H2-Db"])],
    )
    saved = tmp_path / "pooled.parquet"
    run_cli([
        "--vcf", data_path("b16.f10/b16.vcf"),
        "--bam", data_path("b16.f10/b16.combined.bam"),
        "--genome", f"{mouse_genome.reference_name}:{mouse_genome.release}",
        "--mhc-predictor", "random",
        "--mhc-alleles", "H2-Kb,H2-Db",
        "--mhc-peptide-lengths", "8",
        "--padding-around-mutation", "0",
        "--config", "builtin:openvax-v1",
        "--input-manifest", manifest,
        "--output-epitopes", str(saved),
        "--no-processing-aware-annotation",
    ])
    dataset = EpitopeDataset.load(saved)
    direct_df = dataset.result.df.loc[dataset.result.df["input_format"] == "vcf_bam"]
    assert not direct_df.empty
    # Every surviving direct prediction must be a binder (< 5000 nM), never 45000 nM non-binders.
    assert (direct_df["value"] < 5000.0).all()
    # Self-proteome lookup only saw the surviving binder peptide(s), not all non-binder k-mers.
    assert self_lookup_sizes and max(self_lookup_sizes) <= 2


def test_configured_prediction_models_reused_within_run_state(monkeypatch):
    """#1397(3): Identical predictor/allele stages on one RunState initialize models once."""
    import mhctools.cli
    from mhctools import RandomBindingPredictor

    init_calls = []

    def fake_predictors_from_args(args):
        init_calls.append(args.mhc_alleles)
        return [RandomBindingPredictor(["HLA-A*02:01", "HLA-B*07:02"])]

    monkeypatch.setattr(mhctools.cli, "predictors_from_args", fake_predictors_from_args)

    state = RunState()
    args = SimpleNamespace(
        mhc_predictor=["random"],
        mhc_alleles="HLA-A*02:01,HLA-B*07:02",
        mhc_alleles_file=None,
        mhc_peptide_lengths=[9],
        mhc_epitope_lengths=None,
        prediction_cache=None,
    )

    first = configured_prediction_models(
        args, ["HLA-A*02:01", "HLA-B*07:02"], state=state
    )
    second = configured_prediction_models(
        args, ["HLA-B*07:02", "HLA-A*02:01"], state=state
    )
    assert len(init_calls) == 1
    assert first[0] is second[0]

    # Different allele panel or a fresh RunState initializes a fresh predictor.
    third = configured_prediction_models(args, ["HLA-A*02:01"], state=state)
    assert len(init_calls) == 2
    assert third[0] is not first[0]

    fourth = configured_prediction_models(
        args, ["HLA-A*02:01", "HLA-B*07:02"], state=RunState()
    )
    assert len(init_calls) == 3
    assert fourth[0] is not first[0]


def test_unified_run_initializes_mhc_predictor_once_across_antigens_and_direct(
    tmp_path, mouse_genome, monkeypatch
):
    """#1397(3): Unified --vcf + --bam + antigen manifest initializes MHC predictor once."""
    import mhctools.cli
    from mhctools import RandomBindingPredictor

    from vaxrank.antigen_input import AntigenDataset
    from vaxrank.cli.entry_point import run_cli
    from vaxrank.input_scope import InputScope
    from vaxrank.vaccine_antigen import (
        AminoAcidInterval,
        TargetableMask,
        TumorSpecificityAttestation,
        VaccineAntigen,
    )
    from .input_scope_helpers import write_input_manifest
    from .testing_helpers import data_path

    fusion_seq = "MLKAAAKRPELSGKNTISNNSDMAEVKSMF"
    fusion = VaccineAntigen(
        kind="fusion",
        amino_acids=fusion_seq,
        targetable_mask=TargetableMask((AminoAcidInterval(10, 20),)),
        tumor_specificity=TumorSpecificityAttestation(
            status="admitted",
            evidence_kind="fusion_junction",
            evidence_source="test_fusion",
        ),
        source_identifier="FUS1-FUS2",
        gene_name="FUS1-FUS2",
        species="mus_musculus",
    )
    antigens_path = tmp_path / "fusions.json"
    AntigenDataset(
        {"FUS1-FUS2": fusion},
        scope=InputScope(
            patient_id="patient",
            sample_id="sample",
            reference_assembly=mouse_genome.reference_name,
            annotation=f"ensembl:{mouse_genome.release}",
            mhc_alleles=("H2-D*b", "H2-K*b"),
        ),
    ).save(antigens_path)
    manifest = write_input_manifest(
        tmp_path / "unified.json",
        [("antigens", antigens_path)],
        patient_id="patient",
        sample_id="sample",
        reference_assembly=mouse_genome.reference_name,
        annotation=f"ensembl:{mouse_genome.release}",
        mhc_alleles=["H2-Kb", "H2-Db"],
    )

    init_calls = []

    def counting_predictors_from_args(args):
        init_calls.append(getattr(args, "mhc_alleles", None))
        return [RandomBindingPredictor(["H2-Kb", "H2-Db"], default_peptide_lengths=[8])]

    monkeypatch.setattr(mhctools.cli, "predictors_from_args", counting_predictors_from_args)
    saved = tmp_path / "unified.parquet"
    run_cli([
        "--vcf", data_path("b16.f10/b16.vcf"),
        "--bam", data_path("b16.f10/b16.combined.bam"),
        "--genome", f"{mouse_genome.reference_name}:{mouse_genome.release}",
        "--mhc-predictor", "random",
        "--mhc-alleles", "H2-Kb,H2-Db",
        "--mhc-peptide-lengths", "8",
        "--padding-around-mutation", "0",
        "--vaccine-peptide-length", "15",
        "--input-manifest", manifest,
        "--output-epitopes", str(saved),
        "--no-processing-aware-annotation",
        "--config-text", "vaccine_peptides.combined_score_expr=target_epitope_score",
    ])
    assert len(init_calls) == 1
    assert saved.is_file()


def test_germline_overlay_prefilter_matches_full_effects_and_skips_deep_introns(
    human_genome_grch37, monkeypatch
):
    """#1397(4): GermlineProteomeOverlay skips deep-intronic SQLite/Varcode work with exact parity."""
    from vaxrank.reference_proteome import _germline_altered_window

    gene = human_genome_grch37.genes_by_name("CFTR")[0]
    tx = human_genome_grch37.transcript_by_id("ENST00000003084")
    # Pick a coding missense variant in CFTR + deep-intronic variants >1000 bp from any exon.
    coding_variant = varcode.Variant("7", 117171154, "T", "A", genome=human_genome_grch37)
    deep_intronic = []
    exons = sorted(tx.exons, key=lambda ex: ex.start)
    for left, right in zip(exons, exons[1:]):
        if right.start - left.end > 4000:
            mid = (left.end + right.start) // 2
            deep_intronic.append(
                varcode.Variant(gene.contig, mid, "A", "G", genome=human_genome_grch37)
            )
            if len(deep_intronic) >= 10:
                break
    assert len(deep_intronic) >= 5

    all_variants = [coding_variant, *deep_intronic]
    overlay = GermlineProteomeOverlay.from_variants(all_variants)
    assert overlay is not None

    # Compare against un-prefiltered full variant.effects() baseline.
    expected_windows = set()
    for v in all_variants:
        for eff in v.effects(raise_on_error=False):
            if getattr(eff, "modifies_protein_sequence", False) is not True:
                continue
            mut = getattr(eff, "mutant_protein_sequence", None)
            ref = getattr(eff, "original_protein_sequence", None) or getattr(
                eff.transcript, "protein_sequence", None
            )
            if mut and ref and mut != ref:
                w = _germline_altered_window(eff, ref, mut, overlay.max_kmer_length)
                if w:
                    expected_windows.add(w)
    assert {seq for seq, _ in overlay._entries} == expected_windows
    assert expected_windows

    # Verify deep-intronic variants do not call effect_on_transcript at all.
    called_positions = []
    orig_eot = varcode.Variant.effect_on_transcript

    def spy_eot(self, transcript, *args, **kwargs):
        called_positions.append(self.start)
        return orig_eot(self, transcript, *args, **kwargs)

    monkeypatch.setattr(varcode.Variant, "effect_on_transcript", spy_eot)
    overlay2 = GermlineProteomeOverlay.from_variants(all_variants)
    assert overlay2 is not None
    assert overlay2._entries == overlay._entries
    assert coding_variant.start in called_positions
    assert all(v.start not in called_positions for v in deep_intronic)
