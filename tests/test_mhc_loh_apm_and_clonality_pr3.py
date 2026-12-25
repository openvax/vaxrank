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

"""Regression tests for PR 3: HLA LOH resolution, LENS/APM classification,
2-field allele normalization, gzipped MHC/scRNA loaders, classical MHC gene
filtering, allele-normalized coverage, and multi-region spatial clonality CI.

Issues covered: #1248, #1249, #1250, #1251, #1257, #1258, #1259, #1260, #1261, #1269.
"""

from __future__ import annotations

import gzip
import json
from types import SimpleNamespace

import pytest
from mhctools.pred import Prediction

from vaxrank.apm_variants import (
    classify_gene_role,
    classify_variant_effect_impact,
    detect_dna_mhc_and_apm_variants,
)
from vaxrank.candidate_epitope import CandidateEpitope, Peptide
from vaxrank.clonality import (
    CallerClonalityEstimate,
    ClonalityPolicy,
    ExpressionalClonality,
    GenomicClonality,
    SampleClonalityObservation,
    combine_spatial_and_longitudinal,
)
from vaxrank.coverage import compute_coverage
from vaxrank.mhc_allele_status import (
    MHCAlleleStatus,
    MHCAlleleStatusBundle,
    _classify_dna_somatic_variants,
    apply_mhc_allele_status_to_ranked,
    classify_apm_status,
    load_mhc_allele_status,
    merge_mhc_allele_status_bundles,
    normalize_mhc_allele_name,
    resolve_effective_status,
)
from vaxrank.mhc_expression import (
    extract_lens_mhc_allele_status,
    load_arcashla_mhc_expression,
    load_dash_dna_loh,
    load_hlapers_mhc_expression,
    load_lilac_mhc_status,
    load_lohhla_dna_loh,
    load_polysolver_mutations,
)
from vaxrank.scrna_tumor import (
    load_cluster_assignments,
    load_scrna_mhc_allele_umis,
    load_somatic_barcode_calls,
)
from vaxrank.vaccine_peptide import VaccinePeptide


def _make_epitope(seq: str, allele: str, *, score: float = 0.8, pct: float = 0.2) -> CandidateEpitope:
    pred = Prediction(
        peptide=seq,
        allele=allele,
        kind="pMHC_affinity",
        predictor_name="netmhcpan",
        predictor_version="4.1",
        score=score,
        percentile_rank=pct,
        value=12.0,
    )
    return CandidateEpitope.from_peptide(
        Peptide(sequence=seq, predictions=(pred,)),
        overlaps_mutation=True,
        occurs_in_reference=False,
        per_allele_scores={allele: score},
    )


# ---------------------------------------------------------------------------
# #1248: Explicit dna_loh=False and non-significant dna_loh_pvalue
# ---------------------------------------------------------------------------


def test_resolve_effective_status_respects_dna_loh_false_and_nonsignificant_pvalue():
    # Explicit dna_loh=False with low copy number must NOT be overridden to 'lost'
    rec_false = MHCAlleleStatus(
        allele="HLA-A*02:01",
        dna_loh=False,
        dna_loh_pvalue=0.85,
        dna_copy_number=0.4,
    )
    dec_false = resolve_effective_status(rec_false)
    assert dec_false.dna_status == "intact"
    assert dec_false.effective_status == "retained"
    assert dec_false.masked is False

    # Unset dna_loh with non-significant p-value must NOT call 'lost' from CN alone
    rec_nonsig = MHCAlleleStatus(
        allele="HLA-A*02:01",
        dna_loh=None,
        dna_loh_pvalue=0.85,
        dna_copy_number=0.4,
    )
    dec_nonsig = resolve_effective_status(rec_nonsig)
    assert dec_nonsig.dna_status == "intact"
    assert dec_nonsig.effective_status == "retained"
    assert dec_nonsig.masked is False

    # Significant p-value with low copy number DOES call 'lost'
    rec_sig = MHCAlleleStatus(
        allele="HLA-A*02:01",
        dna_loh=None,
        dna_loh_pvalue=0.001,
        dna_copy_number=0.3,
    )
    dec_sig = resolve_effective_status(rec_sig)
    assert dec_sig.dna_status == "lost"
    assert dec_sig.effective_status == "lost"
    assert dec_sig.masked is True


# ---------------------------------------------------------------------------
# #1249: LENS non-significant LOHHLA must not block RNA silencing / DNA LoF
# ---------------------------------------------------------------------------


def test_lens_nonsignificant_lohhla_allows_rna_silencing_and_dna_lof_masking():
    lens_bundle = extract_lens_mhc_allele_status(
        [
            {
                "allele": "HLA-B*07:02",
                "lohhla_allele_loss_pval": "0.62",
            }
        ],
        source_path="pt.lens.tsv",
    )
    assert lens_bundle is not None
    b07 = lens_bundle.by_allele()["HLA-B*07:02"]
    assert b07.status == "unknown"
    assert b07.dna_loh is False
    # Alone -> retained
    assert resolve_effective_status(b07).effective_status == "retained"
    assert resolve_effective_status(b07).masked is False

    # Merged with high-purity bulk RNA silencing -> masked as 'silenced'
    rna_bundle = MHCAlleleStatusBundle(
        alleles=(
            MHCAlleleStatus(
                allele="HLA-B*07:02",
                bulk_rna_allele_ratio=0.02,
                tumor_purity=0.85,
                assay_source="T1K",
            ),
        )
    )
    merged_rna = merge_mhc_allele_status_bundles(lens_bundle, rna_bundle)
    assert merged_rna is not None
    dec_rna = resolve_effective_status(merged_rna.by_allele()["HLA-B*07:02"])
    assert dec_rna.effective_status == "silenced"
    assert dec_rna.masked is True

    # Merged with somatic DNA LoF mutation -> masked as 'lost'
    lof_bundle = MHCAlleleStatusBundle(
        alleles=(
            MHCAlleleStatus(
                allele="HLA-B*07:02",
                dna_somatic_variants=({"consequence": "frameshift", "is_lof": True},),
                assay_source="POLYSOLVER",
            ),
        )
    )
    merged_lof = merge_mhc_allele_status_bundles(lens_bundle, lof_bundle)
    assert merged_lof is not None
    dec_lof = resolve_effective_status(merged_lof.by_allele()["HLA-B*07:02"])
    assert dec_lof.effective_status == "lost"
    assert dec_lof.masked is True


# ---------------------------------------------------------------------------
# #1250 & #1260: Pathology protein loss vs negated/synonymous/WT APM text
# ---------------------------------------------------------------------------


def test_classify_apm_status_handles_pathology_protein_loss_and_negations():
    for disrupted_text in (
        "B2M lost, IHC negative",
        "B2M deleted, protein absent",
        "B2M loss (IHC negative)",
        "IHC negative",
        "protein absent",
        "expression absent",
        "loss of B2M expression",
    ):
        assert classify_apm_status(disrupted_text) == "disrupted", disrupted_text

    for intact_text in (
        "no B2M loss",
        "no mutations",
        "negative for B2M loss",
        "negative for B2M mutation",
        "wild-type",
        "synonymous",
        "no evidence of LOH",
        "deletion not detected",
    ):
        assert classify_apm_status(intact_text) == "intact", intact_text

    for unknown_text in (
        "possible IHC negative",
        "B2M IHC negative?",
        "not intact",
        "unknown",
        "VUS",
    ):
        assert classify_apm_status(unknown_text) == "unknown", unknown_text


def test_extract_lens_apm_does_not_flag_negated_synonymous_wildtype_or_unknown():
    bundle = extract_lens_mhc_allele_status(
        [
            {
                "allele": "HLA-A*02:01",
                "b2m_status": "no mutations",
                "tap1_mutations": "synonymous",
                "tap2_mutations": "wild-type",
                "nlrc5_mutations": "unknown",
                "jak1_mutations": "frameshift",
                "jak2_mutations": "missense_variant",
            }
        ],
        source_path="pt.lens.tsv",
    )
    assert bundle is not None and bundle.apm is not None
    by_gene = {g.gene: g for g in bundle.apm.genes}
    assert by_gene["B2M"].dna_status == "intact"
    assert by_gene["B2M"].is_disrupted is False
    assert by_gene["TAP1"].dna_status == "intact"
    assert by_gene["TAP2"].dna_status == "intact"
    assert by_gene["NLRC5"].dna_status == "unknown"
    assert by_gene["NLRC5"].is_disrupted is False
    assert by_gene["JAK1"].dna_status == "mutated"
    assert by_gene["JAK1"].is_disrupted is True
    assert by_gene["JAK2"].dna_status == "missense_or_inframe"
    assert by_gene["JAK2"].is_disrupted is False
    assert bundle.apm.disrupted_genes() == ["JAK1"]


# ---------------------------------------------------------------------------
# #1251: Spatial aggregation CI alignment & multi-timepoint provenance flags
# ---------------------------------------------------------------------------


def test_combine_spatial_and_longitudinal_attaches_matching_ci_and_flags():
    reg_low = SampleClonalityObservation(
        sample_id="S1",
        region_label="R1",
        timepoint_index=0,
        timepoint_label="T0",
        genomic=GenomicClonality(
            dna_ccf=0.20,
            ci_lower=0.10,
            ci_upper=0.30,
            clonal_probability=0.05,
        ),
    )
    reg_high = SampleClonalityObservation(
        sample_id="S2",
        region_label="R2",
        timepoint_index=0,
        timepoint_label="T0",
        genomic=GenomicClonality(
            dna_ccf=0.95,
            ci_lower=0.85,
            ci_upper=1.00,
            clonal_probability=0.98,
        ),
    )

    pol_min = ClonalityPolicy(multi_region_aggregation="min")
    res_min = combine_spatial_and_longitudinal("var1", "mutation", [reg_low, reg_high], policy=pol_min)
    assert res_min.effective_clonality == pytest.approx(0.20)
    assert res_min.ci_lower == pytest.approx(0.10)
    assert res_min.ci_upper == pytest.approx(0.30)
    assert res_min.clonality_status == "subclonal"

    pol_mean = ClonalityPolicy(multi_region_aggregation="mean")
    res_mean = combine_spatial_and_longitudinal("var1", "mutation", [reg_low, reg_high], policy=pol_mean)
    assert res_mean.effective_clonality == pytest.approx(0.575)
    assert res_mean.ci_lower == pytest.approx(0.475)
    assert res_mean.ci_upper == pytest.approx(0.65)
    assert res_mean.ci_lower <= res_mean.effective_clonality <= res_mean.ci_upper

    # Multi-timepoint path must preserve caller_discordance & abundance_confounded
    t0 = SampleClonalityObservation(
        sample_id="T0",
        region_label="R1",
        timepoint_index=0,
        timepoint_label="baseline",
        genomic=GenomicClonality(dna_ccf=0.90, ci_lower=0.82, ci_upper=0.96, clonal_probability=0.95),
    )
    t1_discordant = SampleClonalityObservation(
        sample_id="T1",
        region_label="R1",
        timepoint_index=1,
        timepoint_label="relapse",
        genomic=GenomicClonality(
            dna_ccf=0.85,
            ci_lower=0.80,
            ci_upper=0.90,
            caller_estimates=(
                CallerClonalityEstimate(source_tool="pyclone_vi", ccf=0.95, ci_lower=0.88, ci_upper=1.0),
                CallerClonalityEstimate(source_tool="facets", ccf=0.40, ci_lower=0.30, ci_upper=0.50),
            ),
            caller_discordance=True,
        ),
    )
    res_disc = combine_spatial_and_longitudinal("var2", "mutation", [t0, t1_discordant])
    assert res_disc.clonality_status == "uncertain"

    t1_low_cprob = SampleClonalityObservation(
        sample_id="T1_lowp",
        region_label="R1",
        timepoint_index=1,
        timepoint_label="relapse",
        genomic=GenomicClonality(
            dna_ccf=0.85,
            ci_lower=0.75,
            ci_upper=0.95,
            clonal_probability=0.20,
        ),
    )
    res_lowp = combine_spatial_and_longitudinal("var_lowp", "mutation", [t0, t1_low_cprob])
    assert res_lowp.clonality_status == "uncertain"

    t1_confounded = SampleClonalityObservation(
        sample_id="T1_sc",
        region_label="R1",
        timepoint_index=1,
        timepoint_label="relapse",
        expressional=ExpressionalClonality(
            assay_platform="10x_3p",
            measurement_level="gene",
            n_tumor_cells=200,
            n_covered_tumor_cells=200,
            selected_clonality=0.25,
            selected_ci_lower=0.18,
            selected_ci_upper=0.32,
            selected_scale="cell",
            abundance_confounded=True,
        ),
    )
    res_conf = combine_spatial_and_longitudinal("cta1", "cta", [t0, t1_confounded])
    assert res_conf.clonality_status == "uncertain"


# ---------------------------------------------------------------------------
# #1257 & #1258: Gzipped tool loaders & LOHHLA "NA" fallback skipping
# ---------------------------------------------------------------------------


def test_gzipped_mhc_and_scrna_loaders_and_lohhla_na_fallbacks(tmp_path):
    # 1. Gzipped LOHHLA TSV with NA sentinels in PVal_unique and withBAFBin (#1257, #1258)
    lohhla_gz = tmp_path / "patient.HLAlossPrediction.TSV.GZ"
    with gzip.open(lohhla_gz, "wt", encoding="utf-8") as fh:
        fh.write(
            "HLA_A_type1\tHLA_A_type2\tHLA_type1copyNum_withBAFBin\tHLA_type1copyNum_withBAF\t"
            "HLA_type2copyNum_withBAFBin\tHLA_type2copyNum_withBAF\tPVal_unique\tPVal_total\n"
            "HLA-A*02:01:01:01\tHLA-A*03:01:01:01\tNA\t0.35\tNA\t1.20\tNA\t0.92\n"
        )
    lohhla_bundle = load_lohhla_dna_loh(lohhla_gz)
    a02 = lohhla_bundle.by_allele()["HLA-A*02:01"]
    assert a02.dna_copy_number == pytest.approx(0.35)
    assert a02.dna_loh_pvalue == pytest.approx(0.92)
    assert a02.dna_loh is False  # Non-significant PVal_total=0.92 prevents false-positive LOH
    assert resolve_effective_status(a02).effective_status == "retained"

    # 2. Gzipped JSON arcasHLA & gzipped TSV HLApers (#1257, #1259)
    arcas_gz = tmp_path / "sample.quant.json.gz"
    with gzip.open(arcas_gz, "wt", encoding="utf-8") as fh:
        json.dump({"HLA-A*02:01:01:01": 0.5, "HLA-A*03:01:01:01": 99.5}, fh)
    arcas_bundle = load_arcashla_mhc_expression(arcas_gz, tumor_purity=0.85)
    assert "HLA-A*02:01" in arcas_bundle.by_allele()
    assert arcas_bundle.by_allele()["HLA-A*02:01"].bulk_rna_allele_ratio == pytest.approx(0.005)

    hlapers_gz = tmp_path / "sample.hlapers.txt.gz"
    with gzip.open(hlapers_gz, "wt", encoding="utf-8") as fh:
        fh.write("target_id\ttpm\nHLA-B*07:02:01\t1.0\nHLA-B*08:01:01\t99.0\n")
    hlapers_bundle = load_hlapers_mhc_expression(hlapers_gz, tumor_purity=0.85)
    assert "HLA-B*07:02" in hlapers_bundle.by_allele()

    # 3. Gzipped DASH, LILAC, POLYSOLVER, and canonical bundle JSON/TSV (#1257)
    dash_gz = tmp_path / "dash.tsv.gz"
    with gzip.open(dash_gz, "wt", encoding="utf-8") as fh:
        fh.write("allele\tpredicted_deletion\tcopy_number\nHLA-A*02:01:01\ttrue\t0.1\n")
    assert load_dash_dna_loh(dash_gz).by_allele()["HLA-A*02:01"].dna_loh is True

    lilac_gz = tmp_path / "sample.lilac.tsv.gz"
    with gzip.open(lilac_gz, "wt", encoding="utf-8") as fh:
        fh.write("Allele\tTumorCopyNumber\tTumorTotal\nA*02:01:01\t0.2\t10\nA*03:01\t1.8\t90\n")
    assert load_lilac_mhc_status(lilac_gz).by_allele()["HLA-A*02:01"].dna_loh is True

    poly_gz = tmp_path / "poly.txt.gz"
    with gzip.open(poly_gz, "wt", encoding="utf-8") as fh:
        fh.write("allele\tconsequence\thgvs_p\nHLA-A*02:01:01:01\tframeshift\tp.Q10fs\n")
    assert "HLA-A*02:01" in load_polysolver_mutations(poly_gz).by_allele()

    status_gz = tmp_path / "status.json.gz"
    with gzip.open(status_gz, "wt", encoding="utf-8") as fh:
        json.dump({"alleles": [{"allele": "HLA-A*02:01:01", "status": "lost"}]}, fh)
    assert load_mhc_allele_status(status_gz).by_allele()["HLA-A*02:01"].status == "lost"

    # 4. Gzipped scRNA .txt.gz & .TSV.GZ tables (#1257, #1259)
    clusters_gz = tmp_path / "clusters.txt.gz"
    with gzip.open(clusters_gz, "wt", encoding="utf-8") as fh:
        fh.write("barcode\tcluster\nBC1\ttumor_1\n")
    assert load_cluster_assignments(clusters_gz) == {"BC1": "tumor_1"}

    somatic_gz = tmp_path / "somatic.TSV.GZ"
    with gzip.open(somatic_gz, "wt", encoding="utf-8") as fh:
        fh.write("barcode\talt_count\tref_count\nBC1\t5\t2\n")
    assert load_somatic_barcode_calls(somatic_gz) == {"BC1": (5, 2)}

    umi_gz = tmp_path / "mhc_umis.txt.gz"
    with gzip.open(umi_gz, "wt", encoding="utf-8") as fh:
        fh.write("barcode\tallele\tumi_count\nBC1\tHLA-A*02:01:01:01\t12\n")
    assert load_scrna_mhc_allele_umis(umi_gz) == {"BC1": {"HLA-A*02:01": 12.0}}


# ---------------------------------------------------------------------------
# #1259: 3- and 4-field alleles collapse to 2-field and mask ranked predictions
# ---------------------------------------------------------------------------


def test_four_field_silenced_allele_masks_two_field_ranked_predictions(tmp_path):
    assert normalize_mhc_allele_name("HLA-A*02:01:01:01") == "HLA-A*02:01"
    assert normalize_mhc_allele_name("HLA-B*07:02:01") == "HLA-B*07:02"
    assert normalize_mhc_allele_name("H2-Kb") == "H2-K*b"

    arcas_tsv = tmp_path / "arcas.tsv"
    arcas_tsv.write_text(
        "allele\ttpm\nHLA-A*02:01:01:01\t0.1\nHLA-A*03:01:01:01\t99.9\n",
        encoding="utf-8",
    )
    bundle = load_arcashla_mhc_expression(arcas_tsv, tumor_purity=0.9)

    ep = _make_epitope("SIINFEKLA", "HLA-A*02:01", score=0.9, pct=0.1)
    vp = VaccinePeptide(
        mutant_protein_fragment=SimpleNamespace(
            amino_acids="M" + "SIINFEKLA" + "G" * 15,
            variant=SimpleNamespace(short_description="chr1:100A>T"),
            gene_name="TP53",
            n_alt_reads=50,
            n_ref_reads=10,
            n_overlapping_reads=60,
            n_alt_reads_supporting_protein_sequence=50,
            supporting_reference_transcripts=(),
            mutant_amino_acid_start_offset=1,
            mutant_amino_acid_end_offset=2,
        ),
        epitopes=[ep],
        combined_score_expr="sqrt(n_alt_reads) * target_epitope_score",
    )
    updated, audit = apply_mhc_allele_status_to_ranked([(vp.mutant_protein_fragment.variant, [vp])], bundle)
    assert "HLA-A*02:01" in audit["masked_alleles"]
    assert audit["total_credit_removed"] > 0.0
    assert updated[0][1][0].target_epitope_score == pytest.approx(0.0)


# ---------------------------------------------------------------------------
# #1261: nonsynonymous_SNV, classical Class Ia filtering, overlapping gene isolation
# ---------------------------------------------------------------------------


def test_apm_variants_nonsynonymous_classical_class1_and_overlapping_gene_isolation():
    # 1. nonsynonymous_SNV must be missense_or_inframe, never silent
    for label in ("nonsynonymous_SNV", "non_synonymous_coding", "nonsynonymous"):
        impact, _, _ = classify_variant_effect_impact({"consequence": label})
        assert impact == "missense_or_inframe", label
        has_lof, has_missense = _classify_dna_somatic_variants(({"consequence": label},))
        assert has_lof is False and has_missense is True, label

    # 2. Non-classical Class Ib (HLA-E/F/G, H2-Q1) and pseudogenes (HLA-H/J/K/V) excluded
    for non_classical in ("HLA-E", "HLA-F", "HLA-G", "HLA-H", "HLA-J", "HLA-K", "HLA-V", "H2-Q1"):
        canon, role, locus = classify_gene_role(non_classical)
        assert (canon, role, locus) == (None, None, None), non_classical

    # Classical Class Ia loci across species are retained
    for classical in ("HLA-A", "HLA-B", "HLA-C", "DLA-88", "BoLA-1", "Eqca-1", "RT1-A"):
        canon, role, locus = classify_gene_role(classical)
        assert canon is not None and role == "mhc_class_i" and locus is not None, classical

    # 3. Overlapping non-APM gene frameshift must NOT be attributed to B2M
    class FrameShiftEffect:
        gene_name = "OVERLAP_NON_APM"
        short_description = "p.K10fs"

    class SilentB2MEffect:
        gene_name = "B2M"
        short_description = "p.A5A"

    class FakeEffectCollection(list):
        def top_priority_effect(self):
            return self[0]

    overlapping_variant = SimpleNamespace(
        short_description="chr15:45003700G>T",
        gene_names=["OVERLAP_NON_APM", "B2M"],
        genome=SimpleNamespace(species="homo_sapiens"),
        effects=lambda: FakeEffectCollection([FrameShiftEffect(), SilentB2MEffect()]),
    )
    res = detect_dna_mhc_and_apm_variants([overlapping_variant])
    assert res.variants == ()
    assert len(res.silent_variants) == 1
    assert res.silent_variants[0].gene == "B2M"
    assert res.silent_variants[0].impact_class == "silent_or_noncoding"


# ---------------------------------------------------------------------------
# #1269: compute_coverage uses mhcgnomes allele normalization
# ---------------------------------------------------------------------------


def test_compute_coverage_matches_mhcgnomes_equivalent_alleles():
    ep_mouse = _make_epitope("SIINFEKL", "H2-K*b", score=0.95, pct=0.15)
    ep_human = _make_epitope("ELAGIGILTV", "HLA-A*02:01:01:01", score=0.90, pct=0.25)

    cov = compute_coverage([ep_mouse, ep_human], ["H-2-Kb", "A*02:01", "HLA-B*07:02"])
    assert set(cov) == {"H-2-Kb", "A*02:01", "HLA-B*07:02"}
    assert cov["H-2-Kb"].tier == "strong"
    assert cov["H-2-Kb"].n_peptides == 1
    assert cov["A*02:01"].tier == "strong"
    assert cov["A*02:01"].n_peptides == 1
    assert cov["HLA-B*07:02"].tier is None
    assert cov["HLA-B*07:02"].n_peptides == 0
