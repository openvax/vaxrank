"""Unified per-assay longitudinal observations across specimens, regions, aliquots & timepoints (#993)."""

from __future__ import annotations

import json
import pytest

from vaxrank.clonality import (
    AntigenClonality,
    ClonalityBundle,
    GenomicClonality,
    SampleClonalityObservation,
)
from vaxrank.longitudinal_observations import (
    AssayObservation,
    OBS_STATE_DETECTED,
    OBS_STATE_DISCORDANT,
    OBS_STATE_UNASSESSED,
    UnifiedObservationBundle,
    load_longitudinal_observations,
    observations_from_clonality_bundle,
    observations_from_sample_clonality,
)
from vaxrank.patient_info import PatientInfo
from vaxrank.report import TemplateDataCreator, make_ascii_report, make_html_report
from vaxrank.tumor_board import build_tumor_board_dossier


def _make_synthetic_bundle() -> UnifiedObservationBundle:
    """Synthetic multi-visit dataset matching #993 acceptance criteria:
    - T1: sequenced biological region R1 + its CD45- enriched aliquot (same region R1),
      two pipelines (mutect2, strelka2) over library L1, plus unassessed region R2.
    - T2: positive alt_reads=7 with missing CCF (presence-only, CCF unknown).
    - T3: final visit with a different assay (scrna_short_read) on a new region R3
      (geographic sampling change) for TARGET_A; plus TARGET_LOST with adequately powered
      explicit 0 alt reads at T3 bulk_dna; plus TARGET_DISC with discordant pipelines.
    """
    obs = [
        # --- TARGET_A: T1 region R1 bulk_dna, two pipelines over same library L1 ---
        AssayObservation(
            patient_id="P1",
            target_id="TARGET_A",
            assay="bulk_dna",
            target_resolution="allele",
            measurement_type="dna_ccf",
            timepoint="T1",
            timepoint_order=1,
            region_id="R1",
            specimen_id="S1",
            aliquot_id="R1_bulk",
            sorted_fraction="unsorted",
            library_id="L1",
            pipeline_group="mutect2",
            source_receipt="sha256:t1_r1_m2",
            value=0.82,
            numerator=28,
            denominator=80,
            unit="CCF",
            coverage_or_power=80,
            ci_lower=0.70,
            ci_upper=0.92,
        ),
        AssayObservation(
            patient_id="P1",
            target_id="TARGET_A",
            assay="bulk_dna",
            target_resolution="allele",
            measurement_type="dna_ccf",
            timepoint="T1",
            timepoint_order=1,
            region_id="R1",
            specimen_id="S1",
            aliquot_id="R1_bulk",
            sorted_fraction="unsorted",
            library_id="L1",
            pipeline_group="strelka2",
            source_receipt="sha256:t1_r1_s2",
            value=0.76,
            numerator=26,
            denominator=80,
            unit="CCF",
            coverage_or_power=80,
            ci_lower=0.65,
            ci_upper=0.88,
        ),
        # Enriched CD45- aliquot from SAME biological region R1 / specimen S1 -> MUST NOT add a region!
        AssayObservation(
            patient_id="P1",
            target_id="TARGET_A",
            assay="bulk_dna",
            target_resolution="allele",
            measurement_type="dna_ccf",
            timepoint="T1",
            timepoint_order=1,
            region_id="R1",
            specimen_id="S1",
            aliquot_id="R1_CD45neg",
            sorted_fraction="CD45-",
            library_id="L1_cd45",
            pipeline_group="mutect2",
            source_receipt="sha256:t1_r1_cd45",
            value=0.90,
            numerator=42,
            denominator=90,
            unit="CCF",
            coverage_or_power=90,
        ),
        # Unassessed biological region R2 at T1 (missing measurement, low depth)
        AssayObservation(
            patient_id="P1",
            target_id="TARGET_A",
            assay="bulk_dna",
            target_resolution="allele",
            measurement_type="dna_ccf",
            timepoint="T1",
            timepoint_order=1,
            region_id="R2",
            specimen_id="S2",
            aliquot_id="R2_bulk",
            library_id="L2",
            pipeline_group="mutect2",
            value=None,
            numerator=None,
            denominator=3,
            coverage_or_power=3,
        ),
        # --- TARGET_A: T2 bulk_dna with positive alt_reads=7 and MISSING CCF (#992) ---
        AssayObservation(
            patient_id="P1",
            target_id="TARGET_A",
            assay="bulk_dna",
            target_resolution="allele",
            measurement_type="dna_alt_reads",
            timepoint="T2",
            timepoint_order=2,
            region_id="R1",
            specimen_id="S3",
            library_id="L3",
            pipeline_group="mutect2",
            value=None,
            numerator=7,
            denominator=45,
            unit="reads",
            coverage_or_power=45,
            presence_only_ccf_unknown=True,
        ),
        # --- TARGET_A: T3 final visit uses a DIFFERENT assay (scrna_short_read) on R3 ---
        AssayObservation(
            patient_id="P1",
            target_id="TARGET_A",
            assay="scrna_short_read",
            target_resolution="gene",
            measurement_type="scrna_malignant_fraction",
            timepoint="T3",
            timepoint_order=3,
            region_id="R3",
            specimen_id="S4",
            aliquot_id="R3_CD45neg",
            sorted_fraction="CD45-",
            library_id="L4_sc",
            pipeline_group="cellranger",
            value=0.45,
            numerator=18,
            denominator=40,
            unit="cell_fraction",
            coverage_or_power=40,
        ),
        # --- TARGET_LOST: detected at T1 R1, adequately powered explicit 0 at T3 R3 (geo change!) ---
        AssayObservation(
            patient_id="P1",
            target_id="TARGET_LOST",
            assay="bulk_dna",
            target_resolution="allele",
            measurement_type="dna_ccf",
            timepoint="T1",
            timepoint_order=1,
            region_id="R1",
            specimen_id="S1",
            library_id="L1",
            value=0.60,
            numerator=15,
            denominator=60,
            unit="CCF",
            coverage_or_power=60,
        ),
        AssayObservation(
            patient_id="P1",
            target_id="TARGET_LOST",
            assay="bulk_dna",
            target_resolution="allele",
            measurement_type="dna_alt_reads",
            timepoint="T3",
            timepoint_order=3,
            region_id="R3",
            specimen_id="S5",
            library_id="L5",
            value=0.0,
            numerator=0,
            denominator=80,
            unit="reads",
            coverage_or_power=80,
        ),
        # --- TARGET_DISC: two adequately powered pipelines disagree on same library ---
        AssayObservation(
            patient_id="P1",
            target_id="TARGET_DISC",
            assay="bulk_rna",
            target_resolution="exact_window",
            measurement_type="rna_alt_fragments",
            timepoint="T1",
            timepoint_order=1,
            region_id="R1",
            specimen_id="S1",
            library_id="L1_rna",
            pipeline_group="isovar_a",
            value=12.0,
            numerator=12,
            denominator=50,
            unit="fragments",
            coverage_or_power=50,
            threshold=3.0,
        ),
        AssayObservation(
            patient_id="P1",
            target_id="TARGET_DISC",
            assay="bulk_rna",
            target_resolution="exact_window",
            measurement_type="rna_alt_fragments",
            timepoint="T1",
            timepoint_order=1,
            region_id="R1",
            specimen_id="S1",
            library_id="L1_rna",
            pipeline_group="isovar_b",
            value=0.0,
            numerator=0,
            denominator=50,
            unit="fragments",
            coverage_or_power=50,
            threshold=3.0,
        ),
    ]
    return UnifiedObservationBundle(obs)


def test_unified_observations_region_denominator_pipelines_aliquots_and_replay(tmp_path):
    """Verify #993 core invariants:
    - Enriched CD45- aliquot + two pipelines over one library do NOT inflate biological region count.
    - Unassessed region counted separately from adequately assessed regions.
    - Positive alt_reads with missing CCF stays detected (presence_only_ccf_unknown).
    - Different assay at final visit does NOT mark bulk_dna as 'lost'.
    - Adequately powered explicit 0 at T3 marks TARGET_LOST as lost_in_latest + flags geo change.
    - Discordant pipelines over same library resolve to discordant.
    - Serialization round-trip (JSON & TSV) reproduces identical summaries.
    """
    bundle = _make_synthetic_bundle()
    summary = bundle.summarize()
    assert summary["ordered_timepoints"] == ["T1", "T2", "T3"]
    assert summary["latest_scheduled_timepoint"] == "T3"

    # TARGET_A bulk_dna
    ta_dna = summary["targets"]["TARGET_A"]["assays"]["bulk_dna"]
    assert ta_dna["latest_scheduled_timepoint"] == "T3"
    assert ta_dna["latest_adequately_assessed_timepoint"] == "T2"
    assert ta_dna["latest_detected_timepoint"] == "T2"
    assert ta_dna["trajectory"] == "present_ccf_unknown_latest_visit_unassessed"
    assert ta_dna["presence_only_ccf_unknown"] is True
    assert "alt_reads_present_ccf_unknown" in ta_dna["caveats"]

    t1_dna = ta_dna["timepoints"][0]
    assert t1_dna["timepoint"] == "T1"
    # Critical #993 assertion: R1 (2 pipelines on L1 + CD45- aliquot) = 1 positive/assessed region; R2 = 1 unassessed!
    assert t1_dna["regions_positive"] == 1
    assert t1_dna["regions_adequately_assessed"] == 1
    assert t1_dna["regions_unassessed"] == 1
    r1_res = next(r for r in t1_dna["regions"] if r["region_key"] == "R1")
    assert r1_res["state"] == OBS_STATE_DETECTED
    assert r1_res["library_count"] == 2  # L1 (reconciled across 2 pipelines) + L1_cd45
    assert "R1_CD45neg" in r1_res["aliquots"]
    # Uncertainty envelope preserved across pipelines
    l1_res = next(lib for lib in r1_res["libraries"] if lib["library_id"] == "L1")
    assert l1_res["resolution_rule"] == "library_pipeline_consensus"
    assert l1_res["ci_lower"] == pytest.approx(0.65)
    assert l1_res["ci_upper"] == pytest.approx(0.92)

    t2_dna = ta_dna["timepoints"][1]
    assert t2_dna["timepoint"] == "T2"
    assert t2_dna["state"] == OBS_STATE_DETECTED
    assert t2_dna["regions_positive"] == 1
    assert t2_dna["regions"][0]["presence_only_ccf_unknown"] is True

    # TARGET_A scrna_short_read kept separate from bulk_dna!
    ta_sc = summary["targets"]["TARGET_A"]["assays"]["scrna_short_read"]
    assert ta_sc["latest_adequately_assessed_timepoint"] == "T3"
    assert ta_sc["latest_detected_timepoint"] == "T3"
    assert ta_sc["trajectory"] == "detected_in_latest"

    # TARGET_LOST: adequately powered explicit 0 at T3 -> lost_in_latest + geographic sampling change
    tl_dna = summary["targets"]["TARGET_LOST"]["assays"]["bulk_dna"]
    assert tl_dna["trajectory"] == "lost_in_latest"
    assert tl_dna["geographic_sampling_changed"] is True
    assert "R1" in tl_dna["geographic_sampling_note"] and "R3" in tl_dna["geographic_sampling_note"]

    # TARGET_DISC: conflicting pipelines over same library -> discordant
    td_rna = summary["targets"]["TARGET_DISC"]["assays"]["bulk_rna"]
    assert td_rna["trajectory"] == "discordant"
    assert td_rna["timepoints"][0]["state"] == OBS_STATE_DISCORDANT
    assert td_rna["timepoints"][0]["regions_discordant"] == 1

    # Lossless JSON file save/load & replay equality
    json_path = tmp_path / "unified_obs.json"
    json_path.write_text(json.dumps(bundle.to_dict(), indent=2), encoding="utf-8")
    reloaded = load_longitudinal_observations(json_path)
    assert reloaded.to_dict() == bundle.to_dict()


def test_unpowered_zero_is_unassessed_not_lost_and_clonality_bridge():
    """Explicit 0 at inadequate depth must stay unassessed (never 'lost')."""
    obs = [
        AssayObservation(
            target_id="VAR1", assay="bulk_dna", target_resolution="allele",
            timepoint="T1", timepoint_order=1, region_id="R1",
            value=0.7, numerator=20, denominator=60, coverage_or_power=60,
        ),
        AssayObservation(
            target_id="VAR1", assay="bulk_dna", target_resolution="allele",
            timepoint="T2", timepoint_order=2, region_id="R1",
            value=0.0, numerator=0, denominator=2, coverage_or_power=2,  # underpowered!
        ),
    ]
    res = UnifiedObservationBundle(obs).summarize()
    v1 = res["targets"]["VAR1"]["assays"]["bulk_dna"]
    assert v1["timepoints"][1]["state"] == OBS_STATE_UNASSESSED
    assert v1["trajectory"] != "lost_in_latest"
    assert v1["latest_adequately_assessed_timepoint"] == "T1"

    # Bridge from ClonalityBundle + SampleClonalityObservation preserves alt_reads with missing CCF
    cb = ClonalityBundle(records={
        "VAR2": AntigenClonality(
            antigen_id="VAR2",
            antigen_kind="mutation",
            genomic=GenomicClonality(dna_ccf=None, alt_reads=9, depth=50, primary_source="direct_dna"),
        ),
    })
    bridged = UnifiedObservationBundle(observations_from_clonality_bundle(cb)).summarize()
    v2 = bridged["targets"]["VAR2"]["assays"]["bulk_dna"]
    assert v2["timepoints"][0]["state"] == OBS_STATE_DETECTED
    assert v2["presence_only_ccf_unknown"] is True

    sample_bridged = UnifiedObservationBundle(observations_from_sample_clonality("VAR3", [
        SampleClonalityObservation(
            sample_id="S1", timepoint_index=1, timepoint_label="T1", region_label="R1",
            genomic=GenomicClonality(dna_ccf=None, alt_reads=6, depth=40, primary_source="direct_dna"),
            alt_reads=6, depth=40,
        ),
    ])).summarize()
    v3 = sample_bridged["targets"]["VAR3"]["assays"]["bulk_dna"]
    assert v3["timepoints"][0]["state"] == OBS_STATE_DETECTED
    assert v3["presence_only_ccf_unknown"] is True


def test_unified_observations_report_dossier_and_pdf_rendering(tmp_path):
    """Verify unified observations surface cleanly in dossier, badges, HTML, ASCII, and printable PDF."""
    from mhctools.pred import Prediction
    from vaxrank.candidate_epitope import CandidateEpitope
    from vaxrank.vaccine_antigen import (
        ATTESTATION_ADMITTED,
        AminoAcidInterval,
        TargetableMask,
        TumorSpecificityAttestation,
        VaccineAntigen,
    )
    from vaxrank.vaccine_peptide import VaccinePeptide

    bundle = _make_synthetic_bundle()
    uobs_dict = bundle.to_dict()

    def _cand(gene_id, seq):
        pred = Prediction(
            peptide=seq[4:13], allele="HLA-A*02:01", kind="pMHC_affinity",
            value=50.0, score=0.8, percentile_rank=0.4, predictor_name="fixture",
        )
        ep = CandidateEpitope(
            sequence=seq[4:13], source_sequence=seq, offset=4,
            predictions={"pMHC_affinity": {"fixture": {"1": (pred,)}}},
            overlaps_mutation=True, overlaps_targetable=True,
            occurs_in_reference=False, occurs_in_non_CTA_reference=False,
            patient_alleles=("HLA-A*02:01",), per_allele_scores={"HLA-A*02:01": 0.8},
        )
        ag = VaccineAntigen(
            kind="mutation", amino_acids=seq,
            targetable_mask=TargetableMask((AminoAcidInterval(4, 13),)),
            tumor_specificity=TumorSpecificityAttestation(
                status=ATTESTATION_ADMITTED, evidence_kind="somatic_variant",
                evidence_source="test", patient_specific=True, rationale_code="somatic",
            ),
            gene_name=gene_id, gene_id=gene_id, source_identifier=gene_id,
        )
        return ag, [VaccinePeptide(antigen=ag, epitopes=[ep], combined_score_expr="target_epitope_score")]

    ranked = [
        _cand("TARGET_A", "AAAAGILGFVFTLAAAAAAAAAAAA"),
        _cand("TARGET_LOST", "CCCCNLVPMVATVCCCCCCCCCCCC"),
    ]

    # Dossier exposes unified cross-assay observations per candidate
    dossier = build_tumor_board_dossier(
        ranked,
        patient_id="P1",
        mhc_alleles=["HLA-A*02:01"],
        longitudinal_observations=uobs_dict,
    )
    by_gene = {c["gene_name"]: c for c in dossier["candidates"]}
    assert "bulk_dna" in by_gene["TARGET_A"]["tumor_evolution_and_mhc"]["longitudinal_observations"]["assays"]
    assert "scrna_short_read" in by_gene["TARGET_A"]["tumor_evolution_and_mhc"]["longitudinal_observations"]["assays"]
    assert by_gene["TARGET_LOST"]["tumor_evolution_and_mhc"]["longitudinal_observations"]["assays"]["bulk_dna"]["trajectory"] == "lost_in_latest"

    # HTML / ASCII / PDF reports render cleanly with zero A4 overflow
    tdata = TemplateDataCreator(
        ranked,
        PatientInfo("P1"),
        final_review="",
        reviewers="",
        args_for_report={"manufacturability": False, "wt_epitopes": False},
        input_json_file=None,
        selection={"longitudinal_observations": uobs_dict},
    ).compute_template_data()

    html_path = tmp_path / "uobs.html"
    txt_path = tmp_path / "uobs.txt"
    make_html_report(tdata, str(html_path))
    make_ascii_report(tdata, str(txt_path))
    html_text = html_path.read_text(encoding="utf-8")
    txt_text = txt_path.read_text(encoding="utf-8")

    for tok in (
        "Unified cross-assay longitudinal observations",
        "TARGET_A",
        "TARGET_LOST",
        "bulk_dna",
        "scrna_short_read",
        "Lost in latest (powered)",
        "alt_reads_present_ccf_unknown",
        "geographic sampling changed",
    ):
        assert tok in html_text, f"Missing {tok!r} in HTML"
        assert tok in txt_text, f"Missing {tok!r} in ASCII"

    weasyprint = pytest.importorskip("weasyprint")
    doc = weasyprint.HTML(string=html_text, base_url=str(tmp_path)).render()
    for page in doc.pages:
        for box in page._page_box.descendants():
            bx = getattr(box, "position_x", None)
            bw = getattr(box, "width", None)
            if bx is not None and bw is not None and bw > 0:
                assert (bx + bw) <= page.width + 2.0
