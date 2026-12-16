"""Assay observations by visit, region and measured target."""

import json
from dataclasses import replace

import pytest

from vaxrank.clonality import ClonalityBundle, load_canonical_clonality_table
from vaxrank.longitudinal_observations import (
    AssayObservation, collect_observations, load_longitudinal_observations, observation_report,
)
from vaxrank.patient_info import PatientInfo
from vaxrank.report import TemplateDataCreator, make_ascii_report, make_html_report
from vaxrank.tumor_board import build_tumor_board_dossier


def visits():
    base = AssayObservation(patient_id="P1", target_id="TARGET_A", target_resolution="allele",
        assay="bulk_dna", measurement_type="dna_ccf", timepoint="T1", region_id="R1", specimen_id="S1",
        library_id="L1", pipeline_group="caller1", value=.8, unit="fraction", threshold=.1,
        coverage_or_power=35, minimum_power=20, uncertainty_notes=("caller interval",))
    return [
        base, replace(base, pipeline_group="caller2"),
        replace(base, aliquot_id="sorted", library_id="L2", sorted_fraction="CD45-"),
        replace(base, region_id="R2", specimen_id="S2", library_id="L3", value=None),
        replace(base, timepoint="T2", value=None, numerator=7, presence_only_ccf_unknown=True),
        replace(base, timepoint="T3", assay="scrna_short_read", region_id="R3", value=.25),
        replace(base, target_id="TARGET_LOST"),
        replace(base, target_id="TARGET_LOST", timepoint="T3", value=0),
        replace(base, target_id="TARGET_LOST", region_id="R2", timepoint="T3", value=0),
    ]


def test_regions_libraries_latest_assessment_and_replay(tmp_path):
    report = observation_report(visits())
    dna, rna = report["summary"]["targets"]["TARGET_A"]
    assert dna["latest_scheduled_timepoint"] == "T3"
    assert dna["latest_adequately_assessed_timepoint"] == dna["latest_detected_timepoint"] == "T2"
    assert dna["trajectory"] == "latest_unassessed"
    first, second, final = dna["timepoints"]
    assert (first["regions_positive"], first["regions_adequately_assessed"], first["regions_unassessed"]) == (1, 1, 1)
    assert [group["observations"] for group in first["regions"][0]["libraries"]] == [[0, 1], [2]]
    assert first["region_min"] == first["region_mean"] == .8
    assert second["regions"][0]["value"] is None
    assert second["state"] == "detected" and final["state"] == "unassessed"
    assert rna["timepoints"][-1]["regions_adequately_assessed"] == 1
    assert report["summary"]["targets"]["TARGET_LOST"][0]["trajectory"] == "lost_in_latest"
    path = tmp_path / "observations.json"
    path.write_text(json.dumps(report))
    assert observation_report(load_longitudinal_observations(path)) == report
    assert collect_observations([], json.loads(path.read_text()), None, "P1") == report


def test_power_conflicts_and_changed_sampling():
    base = visits()[0]
    for depth, region, trajectory in [(2, "R1", "latest_unassessed"),
                                      (30, "R1", "lost_in_latest"),
                                      (30, "R2", "prior_sites_unassessed")]:
        latest = replace(base, timepoint="T2", value=0, coverage_or_power=depth, region_id=region)
        result = observation_report([base, latest])["summary"]["targets"]["TARGET_A"][0]
        assert result["trajectory"] == trajectory
        assert result["geographic_sampling_changed"] == (region == "R2")
    explicit = replace(base, explicit_state="assessed_below_threshold", value=0, adequately_powered=False)
    assert explicit.resolved_state() == "unassessed"
    assert replace(base, coverage_or_power=2).resolved_state(min_power=30) == "unassessed"
    changed_limit = [base, replace(base, timepoint="T2", value=base.value, threshold=.9)]
    limits = observation_report(changed_limit)["summary"]["targets"]["TARGET_A"]
    assert [(r["threshold"], r["trajectory"]) for r in limits] == [
        (.1, "latest_unassessed"), (.9, "assessed_below_threshold")]
    # A second positive site does not erase an earlier unresolved site.
    history = [base, replace(base, timepoint="T2", region_id="R2"),
               replace(base, timepoint="T3", region_id="R2", value=0)]
    series = observation_report(history)["summary"]["targets"]["TARGET_A"][0]
    assert series["trajectory"] == "prior_sites_unassessed" and series["unresolved_positive_regions"] == ["R1"]
    conflict = observation_report([base, replace(base, value=0, pipeline_group="caller2")])
    assert conflict["summary"]["targets"]["TARGET_A"][0]["trajectory"] == "discordant"
    unknown = observation_report([replace(base, region_id="")])["summary"]["targets"]["TARGET_A"][0]
    assert unknown["timepoints"][0]["regions_adequately_assessed"] == 0


def test_patients_resolutions_measures_and_units_stay_distinct():
    base = visits()[0]
    with pytest.raises(ValueError, match="patient"):
        observation_report([base, replace(base, patient_id="P2", value=0)])
    with pytest.raises(ValueError, match="patient"):
        observation_report([base], patient_id="P2")
    independent = [replace(base, **change) for change in
                   ({"target_resolution": "gene"}, {"measurement_type": "depth"}, {"unit": "reads"})]
    result = observation_report([base, *independent])
    assert len(result["summary"]["targets"]["TARGET_A"]) == 4


def test_canonical_loader_preserves_original_specimens_and_visits(tmp_path):
    source = tmp_path / "clonality.json"
    source.write_text(json.dumps([
        dict(antigen_id="variant", timepoint_label="baseline", region_label="left", sample_id="S1",
             patient_id="P", dna_ccf=.8, depth=30, alt_reads=8),
        dict(antigen_id="variant", timepoint_label="relapse", region_label="right", sample_id="S2",
             patient_id="P", timepoint_index=2, alt_reads=6, depth=50),
        dict(antigen_id="other", scrna_clonality=.3, scrna_platform="barcoded-long-read", scrna_level="transcript"),
    ]))
    records = load_canonical_clonality_table(source)
    archive = ClonalityBundle(records=records).to_dict()
    serialized = collect_observations([], None, ClonalityBundle.from_dict(archive), "P")
    by_specimen = {row["specimen_id"]: row for row in serialized["observations"]}
    a, b, c = by_specimen["S1"], by_specimen["S2"], by_specimen[""]
    assert (a["region_id"], b["region_id"], b["specimen_id"]) == ("left", "right", "S2")
    assert serialized["summary"]["targets"]["variant"][0]["trajectory"] == "visit_order_unknown"
    assert b["source_receipt"] == str(source)
    assert b["presence_only_ccf_unknown"] and b["value"] is None
    assert c["timepoint"] == c["region_id"] == ""
    assert (c["value"], c["assay"], c["target_resolution"]) == (.3, "barcoded-long-read", "transcript")


def test_cli_native_replay_and_tsv_metadata(tmp_path):
    from vaxrank.cli.entry_point import run_cli
    from vaxrank.epitope_dataset import EpitopeDataset
    from .test_source_windows_allocation import mixed_source_table

    source, obs, native, replay = (tmp_path / name for name in
                                   ("inputs.tsv", "observations.tsv", "native.tsv", "replay.tsv"))
    mixed_source_table(source)
    obs.write_text("target_id\ttarget_resolution\tassay\ttimepoint\tregion_id\tvalue\treceipt_version\n"
                   "synthetic_CTA\tgene\tRNA\tbaseline\tleft\t0.4\tv2\n")
    run_cli(["--external-input", str(source), "--longitudinal-observations", str(obs),
             "--output-epitopes", str(native), "--no-processing-aware-annotation",
             "--config-text", "epitopes.score_expr=1 / affinity.value"])
    assayed = EpitopeDataset.load(native).selection["longitudinal_observations"]
    assert assayed["observations"][0]["metadata"] == {"receipt_version": "v2"}
    run_cli(["--external-input", str(native), "--output-epitopes", str(replay),
             "--no-processing-aware-annotation", "--output-ascii-report", str(tmp_path / "report.txt")])
    assert EpitopeDataset.load(replay).selection["longitudinal_observations"] == assayed
    assert "Detected in latest" in (tmp_path / "report.txt").read_text()


def test_dossier_badges_and_printed_report(tmp_path):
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

    uobs_dict = observation_report(visits())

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
    reported = by_gene["TARGET_A"]["tumor_evolution_and_mhc"]["longitudinal_observations"]
    assert {r["assay"] for r in reported} == {"bulk_dna", "scrna_short_read"}
    lost = by_gene["TARGET_LOST"]["tumor_evolution_and_mhc"]["longitudinal_observations"]
    assert lost[0]["trajectory"] == "lost_in_latest"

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
        "Assay observations by visit",
        "TARGET_A",
        "TARGET_LOST",
        "bulk_dna",
        "scrna_short_read",
        "Below threshold at previously positive sites",
        "Alternate reads observed with unknown CCF",
        "Sampled regions changed between visits",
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


def test_observation_report_and_summarizer_materialize_iterators():
    """Regression test for openvax/vaxrank#1046."""
    from vaxrank.longitudinal_observations import summarize_observations

    rows = [AssayObservation(target_id="x", patient_id="A", timepoint="T1", value=1)]
    rep_list = observation_report(rows, patient_id="A")
    rep_iter = observation_report(iter(rows), patient_id="A")
    assert rep_iter == rep_list
    assert list(rep_iter["summary"]["targets"]) == ["x"]
    assert summarize_observations(iter(rows), patient_id="A") == rep_list["summary"]

    mixed = rows + [AssayObservation(target_id="x", patient_id="B", timepoint="T2", value=1)]
    with pytest.raises(ValueError, match="patient"):
        observation_report(iter(mixed), patient_id="A")
    with pytest.raises(ValueError, match="patient"):
        summarize_observations(iter(mixed), patient_id="A")


def test_qualitative_detection_does_not_inherit_unassessed_library_value():
    """Regression test for openvax/vaxrank#1047."""
    common = dict(
        target_id="x",
        assay="bulk_dna",
        measurement_type="dna_ccf",
        unit="fraction",
        target_resolution="allele",
        region_id="R",
        timepoint="T1",
    )
    positive = AssayObservation(
        **common,
        library_id="positive",
        numerator=3,
        denominator=27,
        presence_only_ccf_unknown=True,
    )
    unassessed = AssayObservation(
        **common,
        library_id="low_coverage",
        value=0,
        coverage_or_power=2,
        minimum_power=30,
    )

    pos_visit = observation_report([positive])["summary"]["targets"]["x"][0]["timepoints"][0]
    assert (pos_visit["state"], pos_visit["regions"][0]["value"], pos_visit["region_mean"]) == (
        "detected", None, None
    )

    unass_visit = observation_report([unassessed])["summary"]["targets"]["x"][0]["timepoints"][0]
    assert (unass_visit["state"], unass_visit["regions"][0]["value"], unass_visit["region_mean"]) == (
        "unassessed", 0, None
    )

    combined = observation_report([positive, unassessed])["summary"]["targets"]["x"][0]["timepoints"][0]
    assert combined["state"] == "detected"
    assert combined["regions"][0]["value"] is None
    assert combined["region_mean"] is None
    by_lib = {lib["library_id"]: lib for lib in combined["regions"][0]["libraries"]}
    assert by_lib["positive"]["state"] == "detected" and by_lib["positive"]["value"] is None
    assert by_lib["low_coverage"]["state"] == "unassessed" and by_lib["low_coverage"]["value"] == 0
