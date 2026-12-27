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

"""Regression tests for PR 8: Clonality estimators, scRNA count-matrix barcode
intersection, VAF/multi-VCF depth preservation, longitudinal policy/support,
single-cell observation alignment, purity evidence ambiguity/case matching,
and cancer hotspot normalization.

Issues covered: #1252, #1253, #1254, #1255, #1256, #1262, #1263, #1264,
#1265, #1266, #1267, #1268, #1270, #1271, #1272, #1273.
"""

from __future__ import annotations

from types import SimpleNamespace

import pytest

from vaxrank.cancer_hotspots import get_hotspot_info, is_hotspot
from vaxrank.clonality import (
    AntigenClonality,
    ClonalityBundle,
    ClonalityPolicy,
    ExpressionalClonality,
    GenomicClonality,
    LongitudinalClonality,
    SampleClonalityObservation,
    apply_clonality_to_ranked,
    combine_sample_clonality,
    combine_spatial_and_longitudinal,
    estimate_direct_dna_ccf,
    estimate_scrna_gene_expressional_clonality,
    load_canonical_clonality_table,
    merge_clonality_records,
)
from vaxrank.longitudinal_observations import (
    AssayObservation,
    OBS_STATE_DETECTED,
    OBS_STATE_UNASSESSED,
    candidate_assessments,
    observation_report,
)
from vaxrank.longitudinal_policy import LATEST, LongitudinalPolicy, _series_decision
from vaxrank.longitudinal_support import _summarize_latest_timepoint_status
from vaxrank.purity_evidence import resolve_purity_evidence
from vaxrank.scrna_tumor import (
    SCRNACountMatrix,
    estimate_scrna_tumor_expressional_clonality,
)
from vaxrank.tumor_single_cell import (
    MalignantCellAssignment,
    SingleCellSpecimenInventory,
    SingleCellTargetTimepointEvidence,
    TumorSingleCellReport,
    to_assay_observations,
)
from vaxrank.vaf import _parse_af, _vaf_from_ad, extract_dna_allele_depths_by_variant
from vaxrank.vaccine_antigen import (
    ATTESTATION_ADMITTED,
    AminoAcidInterval,
    TargetableMask,
    TumorSpecificityAttestation,
    VaccineAntigen,
)


# ---------------------------------------------------------------------------
# #1252: Total-CN-only inputs must NOT fabricate local_cn_minor=0.0 or LOH
# ---------------------------------------------------------------------------


def test_estimate_direct_dna_ccf_total_cn_only_does_not_fabricate_loh():
    est = estimate_direct_dna_ccf(
        alt_reads=20,
        total_depth=100,
        tumor_purity=0.5,
        cn_total=2.0,
        cn_major=None,
        cn_minor=None,
    )
    assert est.local_cn_total == 2.0
    assert est.local_cn_minor is None
    assert "local_loh_or_cnloh" not in est.notes

    # Explicit CN-LOH (cn_major=2.0, cn_minor=0.0) still flags LOH
    est_loh = estimate_direct_dna_ccf(
        alt_reads=40,
        total_depth=100,
        tumor_purity=0.5,
        cn_total=2.0,
        cn_major=2.0,
        cn_minor=0.0,
    )
    assert est_loh.local_cn_minor == 0.0
    assert "local_loh_or_cnloh" in est_loh.notes


# ---------------------------------------------------------------------------
# #1253: combine_sample_clonality product preserves 0.0 lower CI bound
# ---------------------------------------------------------------------------


def test_combine_sample_clonality_product_preserves_zero_ci_lower():
    genomic = GenomicClonality(
        dna_ccf=1.0,
        ci_lower=0.0,
        ci_upper=1.0,
        primary_source="pyclone",
    )
    expr = ExpressionalClonality(
        assay_platform="10x",
        measurement_level="gene",
        selected_clonality=0.9,
        selected_ci_lower=0.8,
        selected_ci_upper=1.0,
        selected_scale="per_cell",
        detection_power=0.95,
    )
    pol = ClonalityPolicy(gene_level_combination="product")
    combined = combine_sample_clonality("v1", "mutation", genomic=genomic, expressional=expr, policy=pol)
    assert combined.ci_lower == 0.0
    assert combined.clonality_status != "clonal"


# ---------------------------------------------------------------------------
# #1254: Subcluster pseudobulk CI contains cell-weighted selected_clonality
# ---------------------------------------------------------------------------


def test_subcluster_pseudobulk_ci_consistent_with_cell_weighted_point_estimate():
    # 1 large negative subcluster (1000 cells, 0 UMI) + 9 tiny positive subclusters (10 cells each)
    counts = {}
    subclusters = {}
    totals = {}
    for i in range(1000):
        bc = f"neg_{i}"
        counts[bc] = 0
        subclusters[bc] = "S_big_neg"
        totals[bc] = 5000.0
    for s in range(9):
        for j in range(10):
            bc = f"pos_{s}_{j}"
            # Low per-cell UMI so per-cell power falls below threshold and falls back to subcluster
            counts[bc] = 1 if j == 0 else 0
            subclusters[bc] = f"S_tiny_pos_{s}"
            totals[bc] = 100.0
    pol = ClonalityPolicy(
        min_scrna_detection_power=0.999,
        min_subcluster_cells=5,
        min_subcluster_ntpm=10.0,
    )
    ec = estimate_scrna_gene_expressional_clonality(
        counts,
        cell_to_subcluster=subclusters,
        cell_total_umis=totals,
        policy=pol,
    )
    assert ec.selected_scale == "subcluster_pseudobulk"
    assert ec.selected_clonality is not None
    assert ec.selected_ci_lower is not None and ec.selected_ci_upper is not None
    assert ec.selected_ci_lower <= ec.selected_clonality <= ec.selected_ci_upper


# ---------------------------------------------------------------------------
# #1255: load_canonical_clonality_table maps NA/null/. in 'present' to None
# ---------------------------------------------------------------------------


def test_load_canonical_clonality_table_maps_missing_present_sentinels_to_none(tmp_path):
    tsv = tmp_path / "clonality.tsv"
    tsv.write_text(
        "antigen_id\tantigen_kind\tsample_id\ttimepoint_index\ttimepoint_label\tregion_label\tpresent\n"
        "v1\tmutation\tS1\t0\tT0\tR1\tNA\n"
        "v2\tmutation\tS1\t0\tT0\tR1\tnull\n"
        "v3\tmutation\tS1\t0\tT0\tR1\t.\n"
        "v4\tmutation\tS1\t0\tT0\tR1\tfalse\n",
        encoding="utf-8",
    )
    records = load_canonical_clonality_table(tsv)
    for vid in ("v1", "v2", "v3"):
        assert records[vid].effective_clonality is None
        assert records[vid].clonality_status == "unassessed"
    assert records["v4"].effective_clonality == 0.0


# ---------------------------------------------------------------------------
# #1256: merge_clonality_records preserves scRNA ExpressionalClonality with longitudinal DNA
# ---------------------------------------------------------------------------


def test_merge_clonality_records_retains_scrna_with_longitudinal_dna():
    long_rec = AntigenClonality(
        antigen_id="v1",
        antigen_kind="mutation",
        genomic=GenomicClonality(dna_ccf=0.95, ci_lower=0.85, ci_upper=1.0, primary_source="pyclone"),
        longitudinal=LongitudinalClonality(
            timepoints_ordered=("T0", "T1"),
            timepoints_powered=2,
            timepoints_present=2,
            latest_timepoint="T1",
            present_in_latest=True,
            latest_clonality=0.95,
            trajectory="persistent",
        ),
        effective_clonality=0.95,
        ci_lower=0.85,
        ci_upper=1.0,
        clonality_status="clonal",
        combination_rule="longitudinal_dna_only",
    )
    expr_rec = AntigenClonality(
        antigen_id="v1",
        antigen_kind="mutation",
        expressional=ExpressionalClonality(
            assay_platform="10x",
            measurement_level="gene",
            selected_clonality=0.85,
            selected_ci_lower=0.75,
            selected_ci_upper=0.95,
            selected_scale="per_cell",
            detection_power=0.9,
            n_covered_tumor_cells=200,
        ),
        effective_clonality=0.85,
        ci_lower=0.75,
        ci_upper=0.95,
        clonality_status="clonal",
    )
    merged = merge_clonality_records([{"v1": long_rec}, {"v1": expr_rec}])
    rec = merged["v1"]
    assert rec.longitudinal is not None
    assert rec.expressional is not None
    assert rec.expressional.selected_clonality == pytest.approx(0.85)


# ---------------------------------------------------------------------------
# #1262: estimate_scrna_tumor_expressional_clonality intersects matrix barcodes
# ---------------------------------------------------------------------------


def test_estimate_scrna_tumor_expressional_clonality_intersects_matrix_barcodes():
    present_bcs = [f"cell_{i}" for i in range(100)]
    missing_bcs = [f"filtered_{i}" for i in range(400)]
    matrix = SCRNACountMatrix(
        genes=("PRAME", "ACTB"),
        barcodes=tuple(present_bcs),
        counts_by_barcode={bc: {"PRAME": 5.0, "ACTB": 100.0} for bc in present_bcs},
        display_gene_name={"PRAME": "PRAME", "ACTB": "ACTB"},
    )
    cluster_by_barcode = {bc: "TUMOR_1" for bc in present_bcs + missing_bcs}
    tumor_res = SimpleNamespace(tumor_cluster_ids=("TUMOR_1",))
    out = estimate_scrna_tumor_expressional_clonality(
        matrix, cluster_by_barcode, tumor_res, ["PRAME"]
    )
    prame = out["PRAME"]
    assert prame.n_tumor_cells == 100
    assert prame.detected_cell_fraction == pytest.approx(1.0)


# ---------------------------------------------------------------------------
# #1263: VAF multi-VCF measured preservation + NaN/negative AF/AD guards
# ---------------------------------------------------------------------------


def test_vaf_af_ad_validation_and_multi_vcf_measured_preservation():
    assert _parse_af(float("nan")) is None
    assert _parse_af(-0.1) is None
    assert _parse_af(1.5) is None
    assert _parse_af(True) is None
    assert _parse_af(0.4) == pytest.approx(0.4)

    assert _vaf_from_ad([-5, 10], 0) is None
    assert _vaf_from_ad([10, -2], 0) is None
    assert _vaf_from_ad([10, 10], -1) is None
    assert _vaf_from_ad([80, 20], 0) == pytest.approx(0.2)

    from varcode import Variant

    variant = Variant("1", 100, "A", "T", normalize_contig_names=False)
    vc = SimpleNamespace(
        source_to_metadata_dict={
            "vcf1.vcf": {variant: {"sample_info": {"TUMOR": {"AD": [80, 20]}}, "alt_allele_index": 0}},
            "vcf2.vcf": {variant: {"sample_info": {}, "alt_allele_index": 0}},
        }
    )
    depths = extract_dna_allele_depths_by_variant(vc)
    assert depths[variant].status == "measured"
    assert depths[variant].alt_reads == 20
    assert depths[variant].total_depth == 100


# ---------------------------------------------------------------------------
# #1264: latest_assessed_support with min_regions > 1 routes unassessed regions properly
# ---------------------------------------------------------------------------


def test_latest_assessed_support_routes_unassessed_regions_to_unassessed():
    obs = [
        AssayObservation(
            target_id="v1", assay="bulk_dna", target_resolution="allele",
            measurement_type="dna_ccf", timepoint="T1", timepoint_order=1,
            region_id="R1", value=0.9, explicit_state=OBS_STATE_DETECTED,
        ),
        AssayObservation(
            target_id="v1", assay="bulk_dna", target_resolution="allele",
            measurement_type="dna_ccf", timepoint="T1", timepoint_order=1,
            region_id="R2", value=None, explicit_state=OBS_STATE_UNASSESSED,
        ),
    ]
    report = observation_report(obs, patient_id="P1")
    series = report["summary"]["targets"]["v1"][0]
    pol = LongitudinalPolicy(name=LATEST, min_regions=2)
    decision = _series_decision(series, pol)
    assert decision["status"] == "unassessed"


# ---------------------------------------------------------------------------
# #1265 & #1270: tumor_single_cell target_resolution, coverage_or_power, CD45, timepoints, bools
# ---------------------------------------------------------------------------


def test_tumor_single_cell_guards_ordering_and_cta_assay_matching():
    # #1270: CD45-negative hyphenated guard & strict bool parsing in from_dict
    assign = MalignantCellAssignment.from_dict({
        "specimen_id": "SP1",
        "timepoint": "T1",
        "sorted_fraction": "CD45-negative",
        "annotation_available": "true",
        "annotation_method": "cd45_negative_sort",
        "evaluable_malignant_cells": 500,
    })
    assert assign.annotation_available is False
    assert assign.evaluable_malignant_cells is None

    inv = SingleCellSpecimenInventory.from_dict({
        "specimen_id": "SP1",
        "timepoint": "T2",
        "assay": "10x_3prime",
        "used_in_ranking": "false",
        "timepoint_order": 2,
    })
    assert inv.used_in_ranking is False

    ev = SingleCellTargetTimepointEvidence.from_dict({
        "target_id": "PRAME",
        "gene_name": "PRAME",
        "target_kind": "cta",
        "timepoint": "T2",
        "specimen_id": "SP1",
        "assay": "10x_3prime",
        "used_in_ranking": "false",
        "paralog_ambiguous": "false",
        "expressing_malignant_cells": 80,
        "evaluable_malignant_cells": 100,
        "detection_power": None,
        "timepoint_order": 2,
    })
    assert ev.used_in_ranking is False
    assert ev.paralog_ambiguous is False

    # #1270: ordered_timepoints preserves expected_visits order when T1/T3 are unvisited
    report = TumorSingleCellReport(
        patient_id="P1",
        expected_visits=("T1", "T2", "T3"),
        inventory=(inv,),
        malignant_assignments=(assign,),
        target_evidence=(ev,),
    )
    assert report.ordered_timepoints == ["T1", "T2", "T3"]

    # #1265: coverage_or_power does not substitute cell count for detection_power,
    # and candidate_assessments matches CTA gene targets with malignant_cell_expression
    obs = to_assay_observations(report)
    assert len(obs) == 1
    assert obs[0].coverage_or_power is None
    assert obs[0].denominator == 100.0
    obs_rep = observation_report(obs, patient_id="P1")
    cta_antigen = VaccineAntigen(
        kind="CTA",
        amino_acids="AAAASIINFEKLAAA",
        targetable_mask=TargetableMask((AminoAcidInterval(0, 15),)),
        tumor_specificity=TumorSpecificityAttestation(
            status=ATTESTATION_ADMITTED,
            evidence_kind="test",
            evidence_source="fixture",
        ),
        gene_name="PRAME",
        gene_id="ENSG00000185686",
    )
    matched = candidate_assessments(obs_rep, cta_antigen, cta_antigen)
    assert len(matched) == 1
    assert matched[0]["target_id"] == "PRAME"


# ---------------------------------------------------------------------------
# #1266: Trace CCF at reassessed site is not mislabeled as prior_sites_unassessed
# ---------------------------------------------------------------------------


def test_trace_ccf_at_reassessed_site_not_mislabeled_prior_sites_unassessed():
    obs_t0 = SampleClonalityObservation(
        sample_id="S0",
        timepoint_index=0,
        timepoint_label="T0",
        region_label="R1",
        genomic=GenomicClonality(
            dna_ccf=0.80,
            ci_lower=0.70,
            ci_upper=0.90,
            depth=100,
            alt_reads=40,
            primary_source="pyclone",
        ),
        depth=100,
        alt_reads=40,
    )
    obs_t1 = SampleClonalityObservation(
        sample_id="S1",
        timepoint_index=1,
        timepoint_label="T1",
        region_label="R1",
        genomic=GenomicClonality(
            dna_ccf=0.01,
            ci_lower=0.0,
            ci_upper=0.03,
            depth=200,
            alt_reads=1,
            primary_source="pyclone",
        ),
        depth=200,
        alt_reads=1,
    )
    res = combine_spatial_and_longitudinal("v1", "mutation", [obs_t0, obs_t1])
    assert res.longitudinal is not None
    assert res.longitudinal.trajectory == "lost_in_latest"


# ---------------------------------------------------------------------------
# #1267 & #1268: ClonalityPolicy.for_antigen_kind & apply_clonality_to_ranked
# ---------------------------------------------------------------------------


def test_clonality_policy_for_antigen_kind_and_apply_modes():
    # #1267: string "false" and None numeric overrides
    pol = ClonalityPolicy(
        require_measured=True,
        min_clonality=0.5,
        by_antigen_kind={
            "cta": {
                "require_measured": "false",
                "min_clonality": None,
                "unassessed_weight": None,
            }
        },
    )
    eff = pol.for_antigen_kind("cta")
    assert eff["require_measured"] is False
    assert eff["min_clonality"] == 0.5
    assert eff["unassessed_weight"] == pol.unassessed_weight

    # #1268: annotate mode includes gene_name lookup; tier mode sorts by raw top_score within tier
    cta_src = SimpleNamespace(short_description="cta_entry", gene_name="PRAME")
    rec_cta = AntigenClonality(
        antigen_id="PRAME",
        antigen_kind="cta",
        effective_clonality=0.9,
        clonality_status="clonal",
    )
    bundle_ann = ClonalityBundle(
        policy=ClonalityPolicy(mode="annotate"),
        records={"PRAME": rec_cta},
    )
    _, audit = apply_clonality_to_ranked([(cta_src, [SimpleNamespace(combined_score=10.0)])], bundle_ann)
    assert "cta_entry" in audit["annotated"]
    assert audit["annotated"]["cta_entry"]["clonality_status"] == "clonal"

    # Tier mode: both subclonal (tier 3); s1 has higher raw score (10.0) & lower ccf (0.10),
    # s2 has lower raw score (6.0) & higher ccf (0.45). Tier mode must rank s1 before s2!
    s1 = SimpleNamespace(short_description="v1", gene_name="G1")
    s2 = SimpleNamespace(short_description="v2", gene_name="G2")
    bundle_tier = ClonalityBundle(
        policy=ClonalityPolicy(mode="tier"),
        records={
            "v1": AntigenClonality("v1", "mutation", effective_clonality=0.10, clonality_status="subclonal"),
            "v2": AntigenClonality("v2", "mutation", effective_clonality=0.45, clonality_status="subclonal"),
        },
    )
    ranked_tier, _ = apply_clonality_to_ranked(
        [(s2, [SimpleNamespace(combined_score=6.0)]), (s1, [SimpleNamespace(combined_score=10.0)])],
        bundle_tier,
    )
    assert [src.short_description for src, _ in ranked_tier] == ["v1", "v2"]


# ---------------------------------------------------------------------------
# #1271: purity_evidence ambiguity across timepoints/regions & case-insensitive methods
# ---------------------------------------------------------------------------


def test_purity_evidence_ambiguity_across_timepoints_and_case_insensitive_methods():
    def _est(eid: str, *, method: str = "facets", point: float = 0.60, tp: str = "T0"):
        return {
            "estimate_id": eid,
            "specimen": {
                "specimen_id": "SP1",
                "aliquot_id": "A1",
                "fraction": "unsorted_bulk",
                "collection_timepoint": tp,
                "anatomic_region": "primary",
            },
            "assay": "dna_wgs",
            "modality": "dna",
            "quantity": "dna_tumor_cell_fraction",
            "units": "fraction_of_cells",
            "point_estimate": point,
            "uncertainty": {
                "status": "point_only_unquantified",
                "lower": None,
                "upper": None,
                "interval_type": None,
                "confidence_level": None,
                "is_calibrated_ci": False,
                "notes": "",
            },
            "method": {"name": method, "version": "1.0"},
            "qc": {"status": "pass", "flags": [], "caveats": []},
        }

    # Two DNA estimates with same aliquot_id but different timepoints must raise ambiguity error
    payload_ambig = {
        "schema": "openvax2.purity_evidence.v1",
        "schema_version": 1,
        "specimen_id": "SP1",
        "estimates": [
            _est("e1", method="facets", point=0.60, tp="T0"),
            _est("e2", method="facets", point=0.62, tp="T1"),
        ],
    }
    with pytest.raises(ValueError, match="Ambiguous DNA purity"):
        resolve_purity_evidence(payload_ambig)

    # Case-insensitive preferred_dna_methods ("FACETS" matches "facets")
    payload_methods = {
        "schema": "openvax2.purity_evidence.v1",
        "schema_version": 1,
        "specimen_id": "SP1",
        "estimates": [
            _est("e_a", method="purecn", point=0.55, tp="T0"),
            _est("e_b", method="facets", point=0.58, tp="T0"),
        ],
    }
    resolved = resolve_purity_evidence(
        payload_methods, preferred_dna_methods=("FACETS", "PURECN")
    )
    assert resolved.estimate_id == "e_b"


# ---------------------------------------------------------------------------
# #1272: longitudinal_support does not report 'qualified' when latest_qualified=False
# ---------------------------------------------------------------------------


def test_longitudinal_support_unqualified_exact_window_not_reported_qualified():
    summary = _summarize_latest_timepoint_status(
        design_scope="longitudinal_union",
        latest_timepoint="T2",
        qualifying_timepoints=("T1",),
        exact_qualifying_timepoints=("T1",),
        latest_qualified=False,
        latest_cell_states=("exact_window",),
    )
    assert summary["latest_timepoint_state"] != "qualified"
    assert summary["latest_timepoint_state"] == "window_rna_only"


# ---------------------------------------------------------------------------
# #1273: cancer_hotspots.is_hotspot handles 'P.V600E' and None cleanly
# ---------------------------------------------------------------------------


def test_cancer_hotspots_case_insensitive_prefix_and_none_safety():
    assert is_hotspot("BRAF", "P.V600E") is True
    assert is_hotspot("braf", "p.v600e") is True
    assert is_hotspot("BRAF", None) is False
    assert is_hotspot(None, "V600E") is False
    assert get_hotspot_info("BRAF", "P.V600E") is not None
    assert get_hotspot_info("BRAF", None) is None
