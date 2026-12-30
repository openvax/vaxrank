"""Regression tests for openvax/vaxrank#1099 (Biognosys COLO829/HCC1395 MS recall)."""

from dataclasses import replace
from types import SimpleNamespace

from mhctools import BindingPrediction, BindingPredictionCollection, RandomBindingPredictor
from mhctools.base_predictor import BasePredictor
from pyensembl import EnsemblRelease
from varcode import Variant

from vaxrank.config.defaults import (
    DEFAULT_CLASS1_PEPTIDE_LENGTHS,
    DEFAULT_MIN_PEPTIDE_LENGTH,
    DEFAULT_PREFERRED_PEPTIDE_LENGTH,
)
from vaxrank.core_logic import vaccine_peptides_from_epitopes
from vaxrank.epitope_config import EpitopeConfig
from vaxrank.epitope_dataset import EpitopeDataset
from vaxrank.external_input import ExternalRankingResult, ExternalVariantEntry
from vaxrank.external_report import ExternalReport
from vaxrank.input_coverage import (
    coverage_view,
    fragment_truncation_warnings,
    ranking_coverage,
    record_direct_coverage,
)
from vaxrank.input_scope import InputProvenance, InputScope
from vaxrank.mutant_protein_fragment import MutantProteinFragment
from vaxrank.patient_info import PatientInfo
from vaxrank.prediction_policy import (
    apply_default_class1_peptide_lengths,
    configured_prediction_models,
)
from vaxrank.report import TemplateDataCreator
from vaxrank.vaccine_config import VaccineConfig
from vaxrank.vaccine_antigen import SelfReferenceMatch

from .test_product_reports import render
from .test_variant_counts import _isovar_result, _results


# COLO829 CDKN2A p.A68fs (24 aa unmerged RNA fragment, 7,080 alt reads, MS hits:
# AELLLLHGGAQL [12-mer] and AELLLLHGGA [10-mer]).
CDKN2A_24AA = "MMMGSARVAELLLLHGGAQLRRPR"
# HCC1395 GALK2 p.A197S truncated at 3' exon boundary (29 aa, mutation at idx 24,
# only 4 aa downstream).
GALK2_TRUNCATED_29AA = "EICAKSERYIGTEGGGMDQSISFLSEEGT"
# COLO829 EPHB4 p.P346L truncated vs full (MS hit: LLESGGREDLTY [12-mer]).
EPHB4_TRUNCATED_27AA = "PPSAPRSVVSRLNGSSLHLEWSALLES"
EPHB4_FULL_48AA = "PPSAPRSVVSRLNGSSLHLEWSALLESGGREDLTYALRCRECRPGGSC"


class _StubClassIPredictor(RandomBindingPredictor):
    """Deterministic Class I predictor returning strong binding for target peptides."""

    mhc_class = "I"

    def __init__(self, alleles, strong_peptides, *, default_peptide_lengths=(9,), max_peptide_length=15):
        super().__init__(
            alleles=alleles,
            default_peptide_lengths=list(default_peptide_lengths),
        )
        self.min_peptide_length = 8
        self.max_peptide_length = max_peptide_length
        self._strong = set(strong_peptides)

    def predict_peptides(self, peptides):
        return BindingPredictionCollection([
            BindingPrediction(
                allele=allele,
                peptide=p,
                score=0.95 if p in self._strong else 0.01,
                affinity=25.0 if p in self._strong else 8000.0,
                percentile_rank=0.2 if p in self._strong else 50.0,
                prediction_method_name="stub_class1",
            )
            for p in peptides
            for allele in self.alleles
        ])


class _StubClassIIPredictor(BasePredictor):
    mhc_class = "II"

    def __init__(self):
        self.alleles = ["HLA-DRB1*01:01"]
        self.default_peptide_lengths = [15]
        self.min_peptide_length = 12
        self.max_peptide_length = 25


class _StubNonMHCPredictor:
    mhc_class = "none"
    default_peptide_lengths = [9]
    min_peptide_length = 8
    max_peptide_length = 15


def _make_fragment(sequence, start, end, *, gene_name, n_alt_reads=100):
    genome = EnsemblRelease.cached(93)
    variant = Variant("9", 21971154, "CCG", "C", genome)
    return MutantProteinFragment(
        variant=variant,
        gene_name=gene_name,
        amino_acids=sequence,
        mutant_amino_acid_start_offset=start,
        mutant_amino_acid_end_offset=end,
        supporting_reference_transcripts=[],
        n_overlapping_reads=n_alt_reads + 100,
        n_alt_reads=n_alt_reads,
        n_alt_reads_supporting_protein_sequence=n_alt_reads,
        n_ref_reads=100,
        n_overlapping_fragments=n_alt_reads + 100,
        n_alt_fragments=n_alt_reads,
        n_alt_fragments_supporting_protein_sequence=n_alt_reads,
        n_ref_fragments=100,
    )


def test_default_min_peptide_length_and_class1_lengths_support_12mers():
    config = VaccineConfig()
    assert DEFAULT_MIN_PEPTIDE_LENGTH == 15
    assert DEFAULT_PREFERRED_PEPTIDE_LENGTH == 25
    assert DEFAULT_CLASS1_PEPTIDE_LENGTHS == (8, 9, 10, 11, 12)
    assert config.min_peptide_length == 15
    assert config.preferred_peptide_length == 25
    assert config.max_peptide_length == 25

    class1_full = _StubClassIPredictor(["HLA-B*40:02"], set(), max_peptide_length=15)
    class1_capped = _StubClassIPredictor(["HLA-B*40:02"], set(), max_peptide_length=11)
    class1_custom = _StubClassIPredictor(
        ["HLA-B*40:02"], set(), default_peptide_lengths=(8, 9), max_peptide_length=15
    )
    class2 = _StubClassIIPredictor()
    non_mhc = _StubNonMHCPredictor()

    apply_default_class1_peptide_lengths(
        [class1_full, class1_capped, class1_custom, class2, non_mhc]
    )
    assert list(class1_full.default_peptide_lengths) == [8, 9, 10, 11, 12]
    assert list(class1_capped.default_peptide_lengths) == [8, 9, 10, 11]
    assert list(class1_custom.default_peptide_lengths) == [8, 9]
    assert list(class2.default_peptide_lengths) == [15]
    assert list(non_mhc.default_peptide_lengths) == [9]


def test_configured_prediction_models_respects_explicit_lengths_and_expands_default(monkeypatch):
    import mhctools.cli

    monkeypatch.setattr(
        mhctools.cli,
        "predictors_from_args",
        lambda args: [
            RandomBindingPredictor(
                alleles=["HLA-B*40:02"],
                default_peptide_lengths=args.mhc_peptide_lengths or [9],
            )
        ],
    )
    default_args = SimpleNamespace(
        mhc_peptide_lengths=None,
        mhc_epitope_lengths=None,
        prediction_cache=None,
    )
    default_models = configured_prediction_models(default_args, ["HLA-B*40:02"])
    assert list(default_models[0].default_peptide_lengths) == [8, 9, 10, 11, 12]

    explicit_args = SimpleNamespace(
        mhc_peptide_lengths=[9],
        mhc_epitope_lengths=None,
        prediction_cache=None,
    )
    explicit_models = configured_prediction_models(explicit_args, ["HLA-B*40:02"])
    assert list(explicit_models[0].default_peptide_lengths) == [9]


def test_colo829_cdkn2a_24aa_frameshift_ranked_and_scores_12mer_and_10mer(monkeypatch):
    from unittest.mock import MagicMock
    from topiary import TopiaryPredictor
    from vaxrank.epitope_logic import predict_epitopes

    assert len(CDKN2A_24AA) == 24
    assert "AELLLLHGGAQL" in CDKN2A_24AA
    assert "AELLLLHGGA" in CDKN2A_24AA

    fragment = _make_fragment(
        CDKN2A_24AA,
        start=16,
        end=24,
        gene_name="CDKN2A",
        n_alt_reads=7080,
    )
    model = _StubClassIPredictor(
        alleles=["HLA-B*40:02"],
        strong_peptides={"AELLLLHGGAQL", "AELLLLHGGA"},
    )
    apply_default_class1_peptide_lengths([model])
    monkeypatch.setattr("vaxrank.epitope_logic.ReferenceProteome", MagicMock())
    monkeypatch.setattr(
        "vaxrank.epitope_logic.self_reference_matches",
        lambda peptides, antigen, genome: {
            p: SelfReferenceMatch(p, False, antigen.kind) for p in peptides
        },
    )
    epitopes = predict_epitopes(
        TopiaryPredictor(models=[model]),
        protein_fragment=fragment,
        genome=EnsemblRelease.cached(93),
        epitope_config=EpitopeConfig(),
    )
    target_seqs = {e.sequence for e in epitopes if e.is_targetable and e.epitope_score > 0}
    assert "AELLLLHGGAQL" in target_seqs
    assert "AELLLLHGGA" in target_seqs

    # Default VaccineConfig (min_length=15, preferred_length=25) rescues the 24-aa fragment.
    peptides = vaccine_peptides_from_epitopes(
        variant=fragment.variant,
        long_protein_fragment=fragment,
        epitopes=epitopes,
        vaccine_config=VaccineConfig(),
    )
    assert len(peptides) == 1
    assert peptides[0].amino_acids == CDKN2A_24AA
    scored_seqs = {e.sequence for e in peptides[0].target_epitopes}
    assert {"AELLLLHGGAQL", "AELLLLHGGA"} <= scored_seqs

    # Legacy min_length=25 still rejects the 24-aa fragment.
    legacy = vaccine_peptides_from_epitopes(
        variant=fragment.variant,
        long_protein_fragment=fragment,
        epitopes=epitopes,
        vaccine_config=VaccineConfig(min_peptide_length=25, preferred_peptide_length=25, max_peptide_length=25),
    )
    assert legacy == []


def test_colo829_ephb4_12mer_scored_and_truncation_warnings_distinguish_stop_codons():
    # Full 48-aa EPHB4 has >= 12 aa flanks on both sides -> no truncation warning.
    ephb4_mut_idx = EPHB4_FULL_48AA.index("LLESGGREDLTY") + 1  # P346L at second L
    assert fragment_truncation_warnings(EPHB4_FULL_48AA, ephb4_mut_idx, ephb4_mut_idx + 1) == []

    # Truncated 27-aa EPHB4 (3 aa downstream) triggers short-flank truncation warning.
    ephb4_short_warnings = fragment_truncation_warnings(EPHB4_TRUNCATED_27AA, 23, 24)
    assert len(ephb4_short_warnings) == 1
    assert "23 aa upstream, 3 aa downstream" in ephb4_short_warnings[0]

    # Truncated 29-aa GALK2 (4 aa downstream) triggers short-flank truncation warning.
    galk2_warnings = fragment_truncation_warnings(GALK2_TRUNCATED_29AA, 24, 25)
    assert len(galk2_warnings) == 1
    assert "24 aa upstream, 4 aa downstream" in galk2_warnings[0]

    # Genuine stop codon at the C-terminus is not flagged as downstream RNA truncation.
    assert fragment_truncation_warnings(
        GALK2_TRUNCATED_29AA, 24, 25, ends_with_stop_codon=True
    ) == []

    # 24-aa CDKN2A under explicit min_peptide_length=25 reports both min-length and frameshift size.
    cdkn2a_strict = fragment_truncation_warnings(
        CDKN2A_24AA, 16, 24, min_peptide_length=25, is_frameshift=True
    )
    assert any("shorter than minimum window length (25 aa)" in w for w in cdkn2a_strict)
    assert any("Short frameshift fragment" in w for w in cdkn2a_strict)


def test_truncation_warnings_flow_through_direct_coverage_ranking_and_reports():
    variant, iso_res = _isovar_result(coding=True, rna=True)
    iso_res.top_protein_sequence = SimpleNamespace(
        amino_acids=GALK2_TRUNCATED_29AA,
        mutation_start_idx=24,
        mutation_end_idx=25,
        frameshift=False,
        ends_with_stop_codon=False,
    )
    dataset = EpitopeDataset.from_predictions(())
    provenance = InputProvenance("original", "vcf_bam", "colo.vcf; colo.bam", "test", InputScope())
    dataset.provenance = (provenance,)
    direct_obs = record_direct_coverage(dataset, _results([iso_res]), [variant])
    outcome_row = direct_obs["variant_outcomes"][0]
    assert outcome_row["protein_length"] == 29
    assert outcome_row["truncation_warnings"]
    assert "24 aa upstream, 4 aa downstream" in outcome_row["truncation_warnings"][0]

    # Also verify ranking_coverage + source_outcomes.{txt,html} surface warnings for unranked fragments.
    galk2_frag = _make_fragment(GALK2_TRUNCATED_29AA, 24, 25, gene_name="GALK2", n_alt_reads=184)
    from .test_core_logic_config import _make_epitope

    ep = _make_epitope("SFLSEEGT", ic50=50.0, offset=21, source_sequence=GALK2_TRUNCATED_29AA)
    ep = replace(ep, prediction_id="galk2-1", input_provenance=provenance)
    ep_dataset = EpitopeDataset.from_predictions([ep])
    ep_dataset.provenance = (provenance,)
    ep_dataset.mutation_fragments = {"galk2-1": galk2_frag}
    ep_dataset.selection["source_evidence"] = dataset.selection["source_evidence"]
    report = ExternalReport("vcf_bam", "colo.vcf", dataset=ep_dataset, input_provenance=provenance)
    outcome = ExternalRankingResult(entries=(ExternalVariantEntry(variant=galk2_frag.variant),))
    cov = ranking_coverage(ep_dataset, [report], [outcome], [])
    galk2_cov = next(r for r in cov["sources"] if r["gene"] == "GALK2")
    assert any("24 aa upstream, 4 aa downstream" in r for r in galk2_cov["reasons"])
    assert galk2_cov["truncation_warnings"]

    view = coverage_view(cov, ep_dataset.selection["source_evidence"], [], {})
    data = TemplateDataCreator(
        [],
        PatientInfo("COLO829", input_coverage=view),
        "",
        "",
        dict(manufacturability=False, wt_epitopes=False),
        None,
    ).compute_template_data()
    for ext in ("txt", "html"):
        rendered = render(data, ext)
        assert "24 aa upstream, 4 aa downstream" in rendered
