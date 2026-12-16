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

"""End-to-end tests for immunogenicity, foreignness, and whole-peptide epitope predictors (#638)."""

import json
import random

import pytest
import varcode
from mhctools import (
    Calis,
    Kind,
    MeasurementContext,
    PeptideResult,
    Prediction,
    RandomBindingPredictor,
    WEIRDO,
)
from mhctools.wrapper_base import AlleleFreePredictor, NewModelPredictorMixin
from topiary import TopiaryPredictor

from vaxrank.cli import entry_point
from vaxrank.cli.arg_parser import parse_vaxrank_args
from vaxrank.cli.epitope_config_args import epitope_config_from_args
from vaxrank.epitope_config import EpitopeConfig
from vaxrank.epitope_dataset import EpitopeDataset
from vaxrank.epitope_logic import (
    EpitopePredictionRequest,
    IncompatibleCandidateModelError,
    predict_epitopes,
    predict_epitopes_batch,
    validate_candidate_models,
)
from vaxrank.mutant_protein_fragment import MutantProteinFragment
from vaxrank.patient_info import PatientInfo
from vaxrank.report import TemplateDataCreator
from vaxrank.vaccine_peptide import VaccinePeptide


class StubAlleleImmunogenicityPredictor(NewModelPredictorMixin):
    """Minimal whole-peptide allele-specific immunogenicity model (BigMHC_IM/DeepImmuno shape)."""

    prediction_method_name = "stub_bigmhc_im"
    predictor_version = "1.0"
    min_peptide_length = 8
    max_peptide_length = 11

    def __init__(self, alleles, default_peptide_lengths=(9,)):
        self.alleles = list(alleles)
        self.default_peptide_lengths = tuple(default_peptide_lengths)

    def kind_support(self):
        return {
            Kind.immunogenicity: {
                "mhc_dependence": "single_allele",
                "mhc_class": "I",
            }
        }

    def predict(self, peptides):
        peptides = self._normalize_peptides(peptides)
        results = []
        for pep in peptides:
            score = round(min(1.0, (pep.count("W") * 0.4 + pep.count("E") * 0.25 + 0.15)), 4)
            preds = tuple(
                Prediction(
                    kind=Kind.immunogenicity,
                    peptide=pep,
                    allele=allele,
                    score=score,
                    percentile_rank=round((1.0 - score) * 10.0, 2),
                    predictor_name=self.prediction_method_name,
                    predictor_version=self.predictor_version,
                )
                for allele in self.alleles
            )
            results.append(PeptideResult(preds=preds))
        return results


class StubWholeConstructHalfLifePredictor(AlleleFreePredictor):
    """Whole-construct PK predictor that must be rejected for epitope window scanning."""

    prediction_method_name = "stub_halflife"
    predictor_version = "1.0"

    def _default_pred_kind(self):
        return Kind.serum_half_life

    def predict(self, peptides):
        return [
            PeptideResult(
                preds=(
                    Prediction(
                        kind=Kind.serum_half_life,
                        peptide=p,
                        value=120.0,
                        score=120.0,
                        predictor_name=self.prediction_method_name,
                        predictor_version=self.predictor_version,
                        measurement_context=MeasurementContext(unit="seconds"),
                    ),
                )
            )
            for p in self._normalize_peptides(peptides)
        ]


def test_validate_candidate_models_rejects_construct_pk_and_wrong_host_species():
    pytest.importorskip("weirdo")

    # Whole-construct serum half-life model must fail early instead of dropping variants.
    pk_model = StubWholeConstructHalfLifePredictor()
    with pytest.raises(IncompatibleCandidateModelError, match="whole-construct properties"):
        validate_candidate_models(pk_model)

    # WEIRDO human-self-complement-v1 (host 9606) must fail early on mouse (10090).
    weirdo_model = WEIRDO(default_peptide_lengths=[9])
    validate_candidate_models(weirdo_model, host_taxon_id=9606)
    with pytest.raises(IncompatibleCandidateModelError, match="host taxon 9606.*10090"):
        validate_candidate_models(weirdo_model, host_taxon_id=10090)


def test_two_stage_prediction_retains_calis_weirdo_and_allele_immunogenicity(human_genome_grch37):
    """Mixing protein-window binding models with whole-peptide immunogenicity & foreignness
    models keeps default affinity scores identical while retaining all mutant + WT evidence."""
    pytest.importorskip("weirdo")

    variant = varcode.Variant("7", 140453136, "A", "T", human_genome_grch37)  # BRAF V600E
    fragment = MutantProteinFragment.from_variant_dna(
        variant,
        protein_sequence_length=25,
        effects=[variant.effects().top_priority_effect()],
    )
    assert fragment is not None

    alleles = ["HLA-A*02:01", "HLA-B*07:02"]
    ec_default = EpitopeConfig(binding_affinity_cutoff=50000.0, min_epitope_score=1e-5)

    random.seed(7)
    base_predictor = RandomBindingPredictor(alleles=alleles, default_peptide_lengths=[9])
    baseline_epitopes = predict_epitopes(
        mhc_predictor=base_predictor,
        protein_fragment=fragment,
        epitope_config=ec_default,
        genome=human_genome_grch37,
    )
    assert baseline_epitopes

    random.seed(7)
    combo_predictor = TopiaryPredictor(
        models=[
            RandomBindingPredictor(alleles=alleles, default_peptide_lengths=[9]),
            Calis(),
            WEIRDO(default_peptide_lengths=[9]),
            StubAlleleImmunogenicityPredictor(alleles=alleles, default_peptide_lengths=[9]),
        ]
    )
    combo_epitopes = predict_epitopes(
        mhc_predictor=combo_predictor,
        protein_fragment=fragment,
        epitope_config=ec_default,
        genome=human_genome_grch37,
    )
    assert len(combo_epitopes) == len(baseline_epitopes)

    # Default binding scores remain identical despite attaching immunogenicity + foreignness.
    assert {e.sequence: e.per_allele_scores for e in combo_epitopes} == {
        e.sequence: e.per_allele_scores for e in baseline_epitopes
    }

    # Every surviving mutant epitope retains Calis, stub_bigmhc_im, and WEIRDO (plus WT comparators).
    target_epitopes = [e for e in combo_epitopes if e.overlaps_mutation and not e.occurs_in_reference]
    assert target_epitopes
    for ep in target_epitopes:
        immuno = [p for p in ep.predictions_flat() if p.kind == "immunogenicity"]
        foreign = ep.predictions_for("foreignness")
        assert {p.predictor_name for p in immuno} == {"calis", "stub_bigmhc_im"}
        assert {p.predictor_name for p in foreign} == {"weirdo"}
        assert ep.best_foreignness() is not None
        assert ep.best("immunogenicity", predictor="calis") is not None
        assert ep.best("immunogenicity", predictor="stub_bigmhc_im") is not None
        assert ep.reference_comparator is not None
        wt_immuno = [p for p in ep.reference_comparator.predictions_flat() if p.kind == "immunogenicity"]
        assert {p.predictor_name for p in wt_immuno} == {"calis", "stub_bigmhc_im"}
        assert {p.predictor_name for p in ep.reference_comparator.predictions_for("foreignness")} == {
            "weirdo",
        }

    # Opt-in DSL scoring with explicit immunogenicity / foreignness changes scores deterministically.
    ec_calis = EpitopeConfig(
        score_expr="peptide_view(immunogenicity[calis].score) + 10.0",
        min_epitope_score=0.0,
    )
    scored_calis = predict_epitopes(
        mhc_predictor=combo_predictor,
        protein_fragment=fragment,
        epitope_config=ec_calis,
        genome=human_genome_grch37,
    )
    by_seq_calis = {e.sequence: e for e in scored_calis}
    sample_ep = target_epitopes[0]
    calis_pred = sample_ep.predictions_for("immunogenicity", predictor="calis")[0]
    assert by_seq_calis[sample_ep.sequence].per_allele_scores["HLA-A*02:01"] == pytest.approx(
        calis_pred.score + 10.0
    )

    # Explicit allele-specific immunogenicity model scoring works alongside Calis + WEIRDO.
    ec_stub = EpitopeConfig(
        score_expr="immunogenicity[stub_bigmhc_im].score",
        min_epitope_score=0.0,
    )
    scored_stub = predict_epitopes(
        mhc_predictor=combo_predictor,
        protein_fragment=fragment,
        epitope_config=ec_stub,
        genome=human_genome_grch37,
    )
    stub_pred = sample_ep.predictions_for("immunogenicity", predictor="stub_bigmhc_im")[0]
    assert {e.sequence: e for e in scored_stub}[sample_ep.sequence].per_allele_scores[
        "HLA-A*02:01"
    ] == pytest.approx(stub_pred.score)

    # Unqualified immunogenicity.score respects default_methods['immunogenicity'] when
    # multiple allele-specific immunogenicity models share the same mhc_dependence.
    class StubSecondAlleleImmunogenicity(StubAlleleImmunogenicityPredictor):
        prediction_method_name = "stub_prime"

    two_immuno = TopiaryPredictor(
        models=[
            RandomBindingPredictor(alleles=alleles, default_peptide_lengths=[9]),
            StubAlleleImmunogenicityPredictor(alleles=alleles, default_peptide_lengths=[9]),
            StubSecondAlleleImmunogenicity(alleles=alleles, default_peptide_lengths=[9]),
        ]
    )
    scored_unq = predict_epitopes(
        mhc_predictor=two_immuno,
        protein_fragment=fragment,
        epitope_config=EpitopeConfig(
            score_expr="immunogenicity.score",
            default_methods={"immunogenicity": "stub_bigmhc_im"},
            min_epitope_score=0.0,
        ),
        genome=human_genome_grch37,
    )
    assert {e.sequence: e for e in scored_unq}[sample_ep.sequence].per_allele_scores[
        "HLA-A*02:01"
    ] == pytest.approx(stub_pred.score)


def test_standalone_whole_peptide_models_and_mixed_length_batch(human_genome_grch37):
    """Whole-peptide models run standalone (without a protein-scanning BasePredictor)
    and tolerate mixed peptide lengths (e.g. 9-mer + 15-mer) in batched prediction."""
    variant = varcode.Variant("7", 140453136, "A", "T", human_genome_grch37)
    fragment = MutantProteinFragment.from_variant_dna(
        variant,
        protein_sequence_length=25,
        effects=[variant.effects().top_priority_effect()],
    )
    assert fragment is not None

    # 1. Standalone whole-peptide models (no protein-scanning model in TopiaryPredictor)
    standalone = TopiaryPredictor(
        models=[
            StubAlleleImmunogenicityPredictor(alleles=["HLA-A*02:01"], default_peptide_lengths=[9]),
            Calis(),
        ]
    )
    ep_standalone = predict_epitopes(
        mhc_predictor=standalone,
        protein_fragment=fragment,
        epitope_config=EpitopeConfig(
            score_expr="immunogenicity[stub_bigmhc_im].score",
            min_epitope_score=0.0,
        ),
        genome=human_genome_grch37,
    )
    assert ep_standalone
    assert {len(e.sequence) for e in ep_standalone} <= {8, 9, 10, 11}
    assert any(len(e.sequence) == 9 for e in ep_standalone)
    assert all(e.predictions_for("immunogenicity", predictor="calis") for e in ep_standalone)

    # 2. Mixed 9-mer + 15-mer batch: Calis (8-11mer) cleanly scores 9-mers and skips 15-mers.
    mixed_predictor = TopiaryPredictor(
        models=[
            RandomBindingPredictor(alleles=["HLA-A*02:01"], default_peptide_lengths=[9, 15]),
            Calis(),
        ]
    )
    req = EpitopePredictionRequest(protein_fragment=fragment, genome=human_genome_grch37)
    batch_out = predict_epitopes_batch(
        mhc_predictor=mixed_predictor,
        requests=[req, req],
        epitope_config=EpitopeConfig(binding_affinity_cutoff=50000.0, min_epitope_score=0.0),
    )
    assert len(batch_out) == 2
    lengths_present = {len(e.sequence) for e in batch_out[0]}
    assert lengths_present == {9, 15}
    assert all(e.predictions_for("immunogenicity", predictor="calis") for e in batch_out[0] if len(e.sequence) == 9)
    assert all(not e.predictions_for("immunogenicity", predictor="calis") for e in batch_out[0] if len(e.sequence) == 15)


def test_cli_default_immunogenicity_and_foreignness_predictor_flags():
    args = parse_vaxrank_args([
        "--vcf", "somatic.vcf",
        "--reference-fallback", "always",
        "--mhc-predictor", "random", "calis", "weirdo",
        "--mhc-alleles", "HLA-A*02:01",
        "--default-immunogenicity-predictor", "calis",
        "--default-foreignness-predictor", "weirdo",
        "--output-csv", "out.csv",
    ])
    ec = epitope_config_from_args(args)
    assert ec.default_methods == {
        "immunogenicity": "calis",
        "foreignness": "weirdo",
    }


def test_cli_end_to_end_calis_and_weirdo_in_reports_dossier_and_native_replay(tmp_path):
    """Live CLI run with --mhc-predictor random calis weirdo populates ASCII/HTML
    Immunogenicity & Foreignness columns, Tumor Board Dossier JSON, and replays cleanly."""
    pytest.importorskip("weirdo")

    random.seed(0)
    vcf = tmp_path / "braf.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "7\t140453136\t.\tA\tT\t.\tPASS\t.\n",
        encoding="utf-8",
    )
    out_csv = tmp_path / "ranked.csv"
    out_txt = tmp_path / "report.txt"
    out_html = tmp_path / "report.html"
    out_ep = tmp_path / "epitopes.tsv"
    out_dossier = tmp_path / "dossier.json"

    entry_point.main([
        "--vcf", str(vcf),
        "--genome", "GRCh37",
        "--ensembl-release", "75",
        "--reference-fallback", "always",
        "--mhc-predictor", "random", "calis", "weirdo",
        "--mhc-alleles", "HLA-A*02:01,HLA-A*01:01,HLA-B*07:02,HLA-B*08:01",
        "--mhc-peptide-lengths", "9",
        "--set", "epitopes.affinity_cutoff=50000.0",
        "--min-epitope-score", "0.0",
        "--no-processing-aware-annotation",
        "--report-candidate-details",
        "--output-csv", str(out_csv),
        "--output-ascii-report", str(out_txt),
        "--output-html-report", str(out_html),
        "--output-epitopes", str(out_ep),
        "--output-tumor-board-dossier", str(out_dossier),
        "--log-path", str(tmp_path / "vaxrank.log"),
    ])

    # ASCII & HTML reports show Immunogenicity, WT immunogenicity, Foreignness, WT foreignness.
    txt = out_txt.read_text(encoding="utf-8")
    html = out_html.read_text(encoding="utf-8")
    for col in ("Immunogenicity", "WT immunogenicity", "Foreignness", "WT foreignness"):
        assert col in txt, f"Missing {col!r} in ASCII report"
        assert col in html, f"Missing {col!r} in HTML report"
    assert "calis:" in txt
    assert "weirdo:" in txt

    # Tumor Board Dossier carries structured immunogenicity + foreignness + wt_score.
    dossier = json.loads(out_dossier.read_text(encoding="utf-8"))
    top_eps = dossier["candidates"][0]["immunogenicity_and_geometry"]["top_epitopes"]
    assert top_eps
    first = top_eps[0]
    assert first["immunogenicity"][0]["predictor_name"] == "calis"
    assert first["immunogenicity"][0]["wt_score"] is not None
    assert first["foreignness"][0]["predictor_name"] == "weirdo"
    assert first["foreignness"][0]["score_semantics"] == "human-self-complement-v1"
    assert first["foreignness"][0]["wt_score"] is not None

    # Saved native epitopes.tsv reloads cleanly with all three kinds preserved
    # and accurate allele-free mhc_dependence on Calis rows.
    reloaded = EpitopeDataset.load(out_ep)
    kinds = {p.kind for e in reloaded.epitopes for p in e.predictions_flat()}
    assert {"pMHC_affinity", "immunogenicity", "foreignness"} <= kinds
    calis_rows = reloaded.result.df[reloaded.result.df["prediction_method_name"] == "calis"]
    assert not calis_rows.empty
    assert set(calis_rows["source_prediction_mhc_dependence"].dropna()) == {"none"}


def test_report_renders_stability_and_multiple_immunogenicity_models(human_genome_grch37):
    """Report table formats Stability and multiple Immunogenicity models cleanly
    without altering legacy column sets when absent."""
    from vaxrank.candidate_epitope import CandidateEpitope, Peptide

    variant = varcode.Variant("7", 140453136, "A", "T", human_genome_grch37)
    fragment = MutantProteinFragment.from_variant_dna(
        variant,
        protein_sequence_length=25,
        effects=[variant.effects().top_priority_effect()],
    )
    assert fragment is not None
    seq = fragment.amino_acids[10:19]
    allele = "HLA-A*02:01"
    ep = CandidateEpitope(
        sequence=seq,
        source_sequence=fragment.amino_acids,
        offset=10,
        prediction_id="id1",
        patient_alleles=(allele,),
        per_allele_scores={allele: 0.75},
        overlaps_mutation=True,
        overlaps_targetable=True,
        occurs_in_reference=False,
        predictions=(
            Prediction(kind=Kind.pMHC_affinity, peptide=seq, allele=allele, value=45.0, score=0.75, predictor_name="mhcflurry", predictor_version="2.1"),
            Prediction(kind=Kind.pMHC_stability, peptide=seq, allele=allele, value=14.2, score=0.8, percentile_rank=0.6, predictor_name="netmhcstabpan", predictor_version="1.0"),
            Prediction(kind=Kind.immunogenicity, peptide=seq, allele="", score=0.241, predictor_name="calis", predictor_version=""),
            Prediction(kind=Kind.immunogenicity, peptide=seq, allele=allele, score=0.812, percentile_rank=0.4, predictor_name="prime", predictor_version="2.0"),
        ),
        comparators={"wt": Peptide(sequence=seq, predictions=())},
    )
    vp = VaccinePeptide(mutant_protein_fragment=fragment, epitopes=[ep])
    patient = PatientInfo(
        patient_id="P1",
        vcf_paths=["braf.vcf"],
        bam_path="",
        mhc_alleles=[allele],
        num_somatic_variants=1,
        num_coding_effect_variants=1,
        num_variants_with_rna_support=0,
        num_variants_with_vaccine_peptides=1,
    )
    tdata = TemplateDataCreator(
        ranked_variants_with_vaccine_peptides=[(variant, [vp])],
        patient_info=patient,
        final_review="",
        reviewers="",
        args_for_report={"vcf": ["braf.vcf"], "vaccine_type": ["peptide"], "manufacturability": False, "wt_epitopes": False},
        input_json_file=None,
        candidate_details=True,
    ).compute_template_data()
    row = tdata["variants"][0]["peptides"][0]["epitopes"][0]
    assert row["Stability"] == "netmhcstabpan: 14.20h (0.6%)"
    assert "calis: 0.241" in row["Immunogenicity"]
    assert "prime: 0.812 (0.4%)" in row["Immunogenicity"]
    assert "Foreignness" not in row
