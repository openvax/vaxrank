"""Replay the independent full-region Sid audit through the current assessment API."""

from dataclasses import replace
import gzip
from hashlib import sha256
import json

from mhctools.cleavage import CleavageModel
import pandas as pd
import pytest
from topiary.ranking import apply_filter, parse

from vaxrank.construct_audit import (
    ConstructComparisonEntry,
    ConstructComparisonReport,
    audit_construct_sequence,
    build_construct_comparison_report,
    comparison_entry_from_audit,
    non_target_self_findings,
    target_ligand_cleavage_overlays,
    write_construct_audits,
    write_construct_comparison_report,
)
from vaxrank.native_serialization import from_native_json, to_native_json
from vaxrank.safety_assessment import ConstructBoundary, safety_assessment_from_prediction_frame

from .osteosarc_construct_helpers import DATA, DOCUMENTED, RNA


pytestmark = pytest.mark.usefixtures("offline_sid_audit")


@pytest.fixture(scope="module")
def evidence():
    metadata = json.loads((DATA / "predictions.json").read_text())
    raw = (DATA / "predictions.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == metadata["fixture_sha256"]
    assert sha256((DATA / "documented.json").read_bytes()).hexdigest() == metadata["documented_sha256"]
    return from_native_json(gzip.decompress(raw).decode(), dict)


def prediction_frame(audit):
    """Unfiltered observations, with occurrence offsets relative to one complete sequence."""
    return pd.DataFrame([
        dict(peptide=ligand["peptide"], peptide_offset=ligand["start"],
             peptide_length=len(ligand["peptide"]), kind=p.kind, allele=p.allele,
             prediction_method_name=p.predictor_name, predictor_version=p.predictor_version,
             score=p.score, value=p.value, percentile_rank=p.percentile_rank)
        for ligand in audit["ligands"] for p in ligand["predictions"]])


def replay_window(audit, matches):
    context = audit["context"]
    construct = context["construct"]
    antigen = construct.assessment_antigen() if construct else context["native_antigen"]
    assert antigen.amino_acids == context["sequence"]
    boundaries = tuple(ConstructBoundary(i, "construct_edit", "construct_edit")
                       for i in construct.modification_boundaries) if construct else ()
    return safety_assessment_from_prediction_frame(
        prediction_frame(audit), antigen=antigen, self_reference_results=matches,
        construct_boundaries=boundaries, prediction_requests=audit["mhc_requests"])


@pytest.fixture(scope="module")
def windows(evidence):
    return {a["context"]["name"]: replay_window(a, evidence["self_matches"])
            for a in evidence["audits"]}


def test_real_cache_has_full_reference_and_actual_model_provenance(evidence):
    metadata = json.loads((DATA / "predictions.json").read_text())
    assert metadata["package_versions"]["isovar"] == "1.8.1"
    assert metadata["package_versions"]["mhctools"] == "3.41.0"
    assert metadata["asset_count"] == 24880
    assert len(metadata["asset_index_sha256"]) == len(metadata["executable_sha256"]) == 64
    assert metadata["alleles"] == DOCUMENTED["prediction_alleles"]
    assert "HLA-A*01:11N" not in metadata["alleles"]
    reference = evidence["self_reference"]
    assert reference["release"] == 114 and len(reference["dataset_identity"]) == 64
    assert reference["annotated_protein_ids"] == 112375
    assert reference["protein_coding_transcripts"] == 89872
    assert reference["policy_id"] == "annotated-protein-sequences-v2"
    assert reference["indexed_transcripts_by_biotype"]["nonsense_mediated_decay"] == 21902
    assert sum(reference["indexed_transcripts_by_biotype"].values()) == 112375
    assert len(reference["files"]) == 2
    catalog = evidence["cta_catalog"]
    assert len(catalog["gene_ids"]) == 390
    assert sha256(("\n".join(catalog["gene_ids"]) + "\n").encode()).hexdigest() == catalog["gene_ids_sha256"]


def test_full_region_observations_remain_distinct_from_selected_reads(evidence, windows):
    rows = {r["source_id"]: r for r in evidence["rna_results"]}
    assert len(rows) == 9
    for case in RNA["cases"]:
        row = rows[case["source_id"]]
        assert row["input_scope"] == "full_original_region"
        assert row["regional_bam_sha256"] == case["regional_bam_sha256"]
        antigen = windows["rna-" + case["source_id"]].antigen
        assert row["sequence"] == antigen.amino_acids
        assert "rna_scope=full_original_region" in antigen.source_identifier
    assert rows["53f498a544883d51"]["n_alt_reads"] == 1560
    assert rows["1b66c15da594a3ef"]["n_alt_reads"] == 627
    assert rows["1b66c15da594a3ef"]["n_alt_fragments"] == 454
    assert not rows["0066232879babe83"]["passes_all_filters"]
    for sid in ("53f498a544883d51", "1120a096937e29e1", "8b8a9a02cbcbcf4b"):
        long_window = next(w for w in rows[sid]["windows"] if w["construct_id"] == "dync1h1-mrna-long")
        assert long_window["status"] == "absent_from_selected_rna_context"


def test_every_requested_ligand_and_internal_bond_is_preserved(evidence, windows):
    assert len(windows) == len(evidence["audits"]) == 13
    for audit in evidence["audits"]:
        context = audit["context"]
        window = windows[context["name"]]
        assert audit["mhc_status"] == "predictions_returned"
        assert len(window.prediction_requests) == 40 and window.has_complete_prediction_coverage
        assert len(window.ligands) == sum(max(0, len(context["sequence"]) - k + 1) for k in (8, 9, 10, 11))
        observed = {(ligand.window_start_offset, ligand.peptide): ligand.predictions for ligand in window.ligands}
        assert observed == {(ligand["start"], ligand["peptide"]): ligand["predictions"] for ligand in audit["ligands"]}
        assert all(len(predictions) == 10 for predictions in observed.values())
        profile = audit["profiles"][0]
        assert profile.model.version == "0.1.3"
        assert profile.model.scored_endpoint == "site_cleavage"
        assert profile.model_asset_sha256 == "96da1619131413722c6f4e21e6ff3435985073bceb61aec5fb02b32ed597affa"
        assert len(profile.raw_residue_scores) == len(context["sequence"])
        assert {s.bond for s in profile.sites} == set(range(1, len(context["sequence"])))
        assert profile.terminal_output == 0


def test_reordering_model_outputs_preserves_the_assessment(evidence, windows):
    audit = evidence["audits"][0]
    reversed_rows = tuple(dict(row, predictions=row["predictions"][::-1]) for row in audit["ligands"][::-1])
    replay = replay_window(dict(audit, ligands=reversed_rows), evidence["self_matches"])
    assert replay == windows[audit["context"]["name"]]


def test_unknown_quantitative_endpoint_is_never_guessed():
    raw = json.loads(gzip.decompress((DATA / "predictions.json.gz").read_bytes()))
    model = raw["audits"]["__value__"][0]["profiles"]["__value__"][0]["model"]
    assert "scored_endpoint" not in model
    model["name"] = "unknown-model"
    with pytest.raises(ValueError, match="cannot be inferred"):
        from_native_json(json.dumps(model), CleavageModel)


def test_target_overlay_uses_the_whole_documented_ligand(evidence, windows):
    target = DOCUMENTED["intended_ligand"]
    for audit in evidence["audits"]:
        context = audit["context"]
        assert context["sequence"].count(target) == 1
        start = context["sequence"].index(target)
        end = start + len(target)
        mask = windows[context["name"]].antigen.targetable_mask
        assert all(i.end - i.start == 1 for i in mask.intervals)
        profile = audit["profiles"][0]
        interval = profile.interval_evidence(start, end)
        assert len(interval.internal_sites) == 8
        assert {s.bond for s in interval.internal_sites} == set(range(start + 1, end))
        assert all(s in profile.sites for s in interval.internal_sites)
        if context["name"] == "dync1h1-mrna-minimal":
            assert interval.n_boundary_status == interval.c_boundary_status == "sequence_endpoint"
            assert interval.n_boundary is interval.c_boundary is None


def strong_predictions(frame):
    """Apply the historical strict rank threshold per method, allele, kind and offset."""
    keys = ["peptide", "peptide_offset", "kind", "prediction_method_name", "predictor_version", "allele"]
    return pd.concat([
        apply_filter(frame[frame["kind"] == kind], parse(f"{axis}.percentile_rank < 0.5"), group_keys=keys)
        for kind, axis in (("pMHC_affinity", "affinity"), ("pMHC_presentation", "presentation"))])


@pytest.mark.parametrize("name,offset", [("dync1h1-jlf-v2-v3", 12), ("dync1h1-mrna-long", 22)])
def test_real_non_target_self_flag_retains_all_source_transcripts(evidence, windows, name, offset):
    target = DOCUMENTED["intended_ligand"]
    assert not evidence["self_matches"][target].occurs
    assert evidence["self_matches"][target].source_provenance_complete
    audit = next(a for a in evidence["audits"] if a["context"]["name"] == name)
    frame = prediction_frame(audit)
    strong = strong_predictions(frame)
    cta_ids = set(evidence["cta_catalog"]["gene_ids"])
    sources = {ligand.peptide: [s for s in ligand.self_reference_match.sources if s.gene_id not in cta_ids]
               for ligand in windows[name].ligands}
    finding, = [r for r in strong.itertuples() if r.peptide != target and sources[r.peptide]]
    assert (finding.peptide, finding.peptide_offset) == ("DTGLKQAL", offset)
    assert audit["context"]["sequence"].index(target) + len(target) <= offset
    assert finding.kind == "pMHC_presentation" and finding.allele == "HLA-B*08:01"
    assert finding.percentile_rank == .47
    hits = sources[finding.peptide]
    assert len(hits) == 30
    assert sum(s.transcript_biotype == "protein_coding" for s in hits) == 8
    assert sum(s.transcript_biotype == "nonsense_mediated_decay" for s in hits) == 22
    assert {s.gene_id for s in hits} == {"ENSG00000197102"}
    assert all(s.transcript_id and s.protein_id and s.species == "homo_sapiens" for s in hits)
    ligand = frame[frame["peptide"] == finding.peptide].copy()
    ligand.loc[ligand["kind"] == "pMHC_presentation", "percentile_rank"] = .5
    assert strong_predictions(ligand).empty


def test_enzyme_scope_and_manufactured_chemistry_stay_conditional(evidence):
    for audit in evidence["audits"]:
        context = audit["context"]
        enzyme = audit["profiles"][1]
        if context["kind"] == "native_context" or context["construct"].modality == "mrna":
            assert enzyme.status == "unassessed"
        else:
            assert "Conditional" in context["chemistry_basis"]
            assert context["construct"].chemical_modifications == ()
            if context["name"] == "dync1h1-jlf-v2-v3":
                assert [s.bond for s in enzyme.sites] == [23]
                assert enzyme.sites[0].score is None


def test_current_audit_reports_roundtrip_the_four_documented_constructs(evidence, windows, tmp_path):
    audits = []
    for row in evidence["audits"]:
        construct = row["context"]["construct"]
        if construct is not None:
            audit = audit_construct_sequence(construct, cleavage_profiles=row["profiles"])
            window = windows[construct.name]
            audits.append(replace(audit, mhc_status=row["mhc_status"], mhc_assessment=window,
                                  reason_codes=window.reason_codes))
    assert {a.construct.name: a.construct.sequence for a in audits} == {
        record["id"]: record["sequence"] for record in DOCUMENTED["records"]}
    output, report = tmp_path / "audit.json", tmp_path / "audit.html"
    write_construct_audits(
        audits,
        json_path=output,
        html_path=report,
        intended_ligands=(DOCUMENTED["intended_ligand"],),
        cta_gene_ids=evidence["cta_catalog"]["gene_ids"],
    )
    assert from_native_json(output.read_text(), list) == audits
    html = report.read_text()
    for text in (
        [a.construct.name for a in audits]
        + [
            "Target-ligand cleavage overlays",
            "Strong non-target self ligands",
            DOCUMENTED["intended_ligand"],
            "DTGLKQAL",
            "0.47",
            "ENSG00000197102",
            "nonsense_mediated_decay",
        ]
    ):
        assert text in html
    assert from_native_json(to_native_json(evidence), dict) == evidence


def test_sid_dync1h1_pilot_comparison_report_cleavage_self_and_unassessed_coverage(
    evidence, windows, tmp_path
):
    """Build and verify the reproducible Sid DYNC1H1 construct comparison report (#423)."""
    target = DOCUMENTED["intended_ligand"]
    cta_ids = set(evidence["cta_catalog"]["gene_ids"])
    metadata = json.loads((DATA / "predictions.json").read_text())
    rna_by_id = {row["source_id"]: row for row in evidence["rna_results"]}
    case_by_id = {case["source_id"]: case for case in RNA["cases"]}
    doc_by_id = {rec["id"]: rec for rec in DOCUMENTED["records"]}

    entries = []
    for row in evidence["audits"]:
        context = row["context"]
        name = context["name"]
        window = windows[name]
        construct = context["construct"]
        if construct is not None:
            audit = audit_construct_sequence(construct, cleavage_profiles=row["profiles"])
            audit = replace(
                audit,
                mhc_status=row["mhc_status"],
                mhc_assessment=window,
                reason_codes=window.reason_codes,
            )
            rec = doc_by_id[name]
            entries.append(
                comparison_entry_from_audit(
                    audit,
                    intended_ligands=(target,),
                    cta_gene_ids=cta_ids,
                    chemistry_basis=context.get("chemistry_basis", ""),
                    sequence_scope=rec.get("sequence_scope", ""),
                )
            )
        else:
            source_id = name.removeprefix("rna-")
            rna_row = rna_by_id[source_id]
            case = case_by_id[source_id]
            overlays = target_ligand_cleavage_overlays(
                context["sequence"],
                row["profiles"],
                intended_ligands=(target,),
            )
            findings = non_target_self_findings(
                window,
                intended_ligands=(target,),
                cta_gene_ids=cta_ids,
            )
            entries.append(
                ConstructComparisonEntry(
                    name=name,
                    entry_kind="native_context",
                    sequence=context["sequence"],
                    modality=case["modality"],
                    mhc_status=row["mhc_status"],
                    sequence_scope="full_original_region_rna_context",
                    native_antigen=context["native_antigen"],
                    reason_codes=window.reason_codes,
                    unassessed_processing_compartments=("extracellular_serum", "endolysosomal"),
                    cleavage_profiles=tuple(row["profiles"]),
                    target_cleavage_overlays=overlays,
                    non_target_self_findings=findings,
                    rna_evidence={
                        "source_id": source_id,
                        "timepoint": case["timepoint"],
                        "modality": case["modality"],
                        "input_scope": rna_row["input_scope"],
                        "n_alt_reads": rna_row["n_alt_reads"],
                        "n_alt_fragments": rna_row["n_alt_fragments"],
                        "passes_all_filters": rna_row["passes_all_filters"],
                        "regional_bam_sha256": rna_row["regional_bam_sha256"],
                    },
                )
            )

    report = build_construct_comparison_report(
        entries=entries,
        title="Sid DYNC1H1 p.Val314Ile documented construct audit comparison (#423)",
        variant_id=DOCUMENTED["variant_id"],
        intended_ligands=(target,),
        strong_ligand_policy=(
            "NetMHCpan 4.2c separate pMHC_affinity and pMHC_presentation "
            "percentile_rank < 0.5 (strict Topiary DSL; no ranking changes)"
        ),
        policy_source="https://services.healthtech.dtu.dk/services/NetMHCpan-4.2/",
        alleles=DOCUMENTED["prediction_alleles"],
        excluded_alleles=("HLA-A*01:11N",),
        typing_notes=DOCUMENTED["typing_discrepancy"],
        unassessed_coverage={
            "unassessed_vaccine_variants": f"{RNA['inventory_loci'] - 1} of {RNA['inventory_loci']} loci (DYNC1H1 pilot only)",
            "unassessed_dync1h1_constructs": (
                "JLF V1 exact sequence, complete historical mRNA CDS/UTRs/linkers, "
                "and unresolved manufactured terminal chemistry"
            ),
            "unassessed_models_and_compartments": (
                "Class II HLA, endolysosomal processing, quantitative extracellular/serum "
                "kinetics and half-life, near-self/TCR cross-reactivity, and tissue presentation"
            ),
            "rna_inventory_outcomes": dict(RNA["inventory_status_counts"]),
            "missing_rna_notice": (
                "Missing or failed RNA acquisitions across the 164-product inventory are "
                "not proof of absent expression."
            ),
        },
        provenance={
            "documented_source": DOCUMENTED["source"],
            "documented_sha256": metadata["documented_sha256"],
            "fixture_sha256": metadata["fixture_sha256"],
            "package_versions": metadata["package_versions"],
            "self_reference_policy": evidence["self_reference"]["policy_id"],
            "self_reference_release": evidence["self_reference"]["release"],
            "cta_catalog_genes": len(cta_ids),
        },
    )

    assert len(report.entries) == 13
    by_name = {entry.name: entry for entry in report.entries}

    # Exact target-disrupting internal cuts separated from N/C boundaries
    mrna_long_peps = next(
        ov
        for ov in by_name["dync1h1-mrna-long"].target_cleavage_overlays
        if ov.model_name == "pepsickle-epitope-mammal"
    )
    assert mrna_long_peps.start == 11 and mrna_long_peps.end == 20
    assert mrna_long_peps.padded_internal_bonds == ()
    assert mrna_long_peps.interval.c_boundary is not None
    assert round(mrna_long_peps.interval.c_boundary.score, 3) == 0.911
    high_internal = {
        site.bond: round(site.score, 3)
        for site in mrna_long_peps.interval.internal_sites
        if site.score is not None and site.score >= 0.5
    }
    assert high_internal == {12: 0.805, 14: 0.55, 18: 0.515}

    # Minimal 9-mer has sequence_endpoint boundaries, all internal bonds padded, sentinel 0
    mrna_min_peps = next(
        ov
        for ov in by_name["dync1h1-mrna-minimal"].target_cleavage_overlays
        if ov.model_name == "pepsickle-epitope-mammal"
    )
    assert mrna_min_peps.interval.n_boundary_status == "sequence_endpoint"
    assert mrna_min_peps.interval.c_boundary_status == "sequence_endpoint"
    assert len(mrna_min_peps.padded_internal_bonds) == 8
    assert mrna_min_peps.terminal_output == 0

    # JLF V2/V3 retains unpadded C-boundary (0.911) and conditional CPN bond 23 (K|K)
    jlf_entry = by_name["dync1h1-jlf-v2-v3"]
    jlf_peps = next(
        ov for ov in jlf_entry.target_cleavage_overlays if ov.model_name == "pepsickle-epitope-mammal"
    )
    assert jlf_peps.c_boundary_padded is False
    assert jlf_peps.n_boundary_padded is True
    assert round(jlf_peps.interval.c_boundary.score, 3) == 0.911
    jlf_cpn = next(p for p in jlf_entry.cleavage_profiles if p.model.name == "cpn-basic")
    assert jlf_cpn.status == "observations_returned"
    assert [(s.bond, s.status) for s in jlf_cpn.sites] == [(23, "matched")]

    # Non-target non-CTA self findings: DTGLKQAL on JLF V2/V3 and mRNA long only
    for flagged_name, expected_offset in (("dync1h1-jlf-v2-v3", 12), ("dync1h1-mrna-long", 22)):
        (finding,) = by_name[flagged_name].non_target_self_findings
        assert (finding.peptide, finding.start, finding.end) == (
            "DTGLKQAL",
            expected_offset,
            expected_offset + 8,
        )
        assert finding.overlaps_intended_ligand is False
        assert finding.shared_with_cta is False
        assert finding.source_provenance_complete is True
        assert len(finding.non_cta_sources) == 30
        assert finding.cta_sources == ()
        assert [(p.kind, p.allele, p.percentile_rank) for p in finding.predictions] == [
            ("pMHC_presentation", "HLA-B*08:01", 0.47)
        ]
    assert by_name["dync1h1-cegat"].non_target_self_findings == ()
    assert by_name["dync1h1-mrna-minimal"].non_target_self_findings == ()

    # Lossless JSON round-trip and escaped HTML report output
    json_path = tmp_path / "sid_comparison.json"
    html_path = tmp_path / "sid_comparison.html"
    write_construct_comparison_report(report, json_path=json_path, html_path=html_path)
    restored = from_native_json(json_path.read_text(encoding="utf8"), ConstructComparisonReport)
    assert restored == report
    html = html_path.read_text(encoding="utf8")
    for expected_text in (
        "DYNC1H1-chr14-101980529",
        "KRFHATISF",
        "DTGLKQAL",
        "HLA-A*01:11N",
        "0.805",
        "0.911",
        "0.47",
        "ENSG00000197102",
        "nonsense_mediated_decay",
        "43 of 44 loci",
        "acquisition_failed",
        "dync1h1-jlf-v2-v3",
        "dync1h1-cegat",
        "dync1h1-mrna-long",
        "dync1h1-mrna-minimal",
    ):
        assert expected_text in html
