"""Final-context assessment and actual emitted-file regressions."""

import csv
from dataclasses import replace
import json

import pandas as pd
import pytest
from topiary import TopiaryPredictor

from vaxrank.construct_audit import (
    ConstructAudit,
    audit_construct_sequence,
    load_construct_sequences,
    save_construct_sequences,
    write_construct_audits,
)
from vaxrank.construct_sequence import (
    ConstructChemicalModification,
    ConstructPlacement,
    ConstructSequenceEdit,
)
from vaxrank.mrna import RNAConstruct, write_mrna_outputs
from vaxrank.native_serialization import from_native_json, to_native_json
from vaxrank.peptide import (
    PeptideConstructConfig,
    peptide_construct_from_sequence,
    write_peptide_outputs,
)

from .test_construct_sequence import DOCUMENTED, JLF, NATIVE, RATIONALE, construct, native_antigen
from .test_reference_proteome import create_mock_genome, create_mock_transcript


class RecordingPredictor(TopiaryPredictor):
    """Software-contract fixture, not a biological prediction cache."""
    def __init__(self, failure=False, empty=False):
        self.calls = []
        self.failure = failure
        self.empty = empty

    def predict_from_named_sequences(self, sequences):
        self.calls.append(dict(sequences))
        if self.failure:
            raise RuntimeError("fixture model unavailable")
        if self.empty:
            return pd.DataFrame()
        rows = []
        for name, sequence in sequences.items():
            for offset in range(len(sequence) - 8):
                rows.append(dict(
                    peptide=sequence[offset:offset + 9], peptide_offset=offset,
                    peptide_length=9, kind="pMHC_affinity", allele="HLA-B*27:05",
                    prediction_method_name="software_fixture", predictor_version="1",
                    source_sequence_name=name, score=0.5, value=100.0, percentile_rank=1.0))
        return pd.DataFrame(rows)


def jlf_construct():
    return construct(JLF, edits=(ConstructSequenceEdit(22, 22, "KK", DOCUMENTED, RATIONALE),))


def test_final_context_is_scanned_including_new_tail_boundary_and_self_sources():
    record = jlf_construct()
    self_peptide = JLF[-9:]
    genome = create_mock_genome([
        create_mock_transcript("SELF_TX", "M" + self_peptide, gene_id="ENSG_SELF")],
        species_name="Homo sapiens", release=114)
    predictor = RecordingPredictor()
    audit = audit_construct_sequence(record, predictor, genome=genome)
    assert predictor.calls == [{record.cache_identity: JLF}]
    assert record.native_sequence == NATIVE
    assert audit.mhc_status == "predictions_returned"
    assert len(audit.mhc_assessment.ligands) == 16
    tail = audit.mhc_assessment.ligands[-1]
    assert tail.peptide == self_peptide
    assert tail.crosses_construct_boundary
    assert not tail.overlaps_targetable
    assert tail.self_reference_match.source_provenance_complete
    assert tail.self_reference_match.sources[0].gene_id == "ENSG_SELF"
    assert set(audit.unassessed_processing_compartments) == {
        "proteasomal", "extracellular_serum", "endolysosomal"}
    assert from_native_json(to_native_json(audit), ConstructAudit) == audit


def test_shared_cta_non_cta_sources_survive_final_construct_assessment():
    cta_gene = "ENSG00000185686"
    native = replace(native_antigen(kind="CTA"), self_reference_excluded_gene_ids=(cta_gene,))
    record = replace(jlf_construct(), native_antigen=native)
    shared = JLF[:9]
    genome = create_mock_genome([
        create_mock_transcript("CTA_TX", shared, gene_id=cta_gene),
        create_mock_transcript("SELF_TX", shared, gene_id="ENSG_SELF")])
    audit = audit_construct_sequence(record, RecordingPredictor(), genome=genome)
    match = audit.mhc_assessment.ligands[0].self_reference_match
    assert [source.gene_id for source in match.sources] == ["ENSG_SELF"]
    assert match.occurs


def test_unavailable_chemical_prediction_never_calls_backend():
    record = replace(jlf_construct(), chemical_modifications=(
        ConstructChemicalModification(24, 24, "amidation", DOCUMENTED),))
    predictor = RecordingPredictor()
    audit = audit_construct_sequence(record, predictor)
    assert audit.mhc_status == "unassessed"
    assert audit.reason_codes == ("unsupported_chemical_modifications",)
    assert predictor.calls == []
    assert audit.mhc_assessment is None


def test_no_model_missing_reference_empty_output_and_failure_stay_distinct():
    record = jlf_construct()
    assert audit_construct_sequence(record).reason_codes == ("mhc_predictor_not_requested",)
    assert audit_construct_sequence(record, RecordingPredictor()).reason_codes == (
        "self_reference_unavailable",)
    genome = create_mock_genome([])
    assert audit_construct_sequence(record, RecordingPredictor(empty=True), genome=genome).mhc_status == (
        "no_predictions")
    failed = audit_construct_sequence(record, RecordingPredictor(failure=True), genome=genome)
    assert failed.mhc_status == "failed"
    assert failed.error_message
    with pytest.raises(ValueError, match="Processing remains unassessed"):
        replace(failed, unassessed_processing_compartments=())


def test_actual_construct_input_and_report_outputs_preserve_provenance_and_escape_html(tmp_path):
    record = replace(jlf_construct(), name="<script>not markup</script>")
    input_path = tmp_path / "input.json"
    save_construct_sequences([record], input_path)
    assert load_construct_sequences(input_path) == [record]
    audit = audit_construct_sequence(record)
    json_path, html_path = tmp_path / "audit.json", tmp_path / "audit.html"
    write_construct_audits([audit], json_path=json_path, html_path=html_path)
    assert from_native_json(json_path.read_text(), list) == [audit]
    html = html_path.read_text()
    assert "<script>" not in html
    assert "&lt;script&gt;" in html
    for expected in (JLF, NATIVE, "reported", "solubility", "extracellular_serum", "unassessed"):
        assert expected in html
    input_path.write_text(to_native_json(["not a construct"]))
    with pytest.raises(ValueError, match="input.json.*Record 1"):
        load_construct_sequences(input_path)


def test_actual_manufacturing_fasta_manifest_and_order_form_roundtrip(tmp_path):
    record = jlf_construct()
    product = peptide_construct_from_sequence(record)
    fasta, manifest, order = (tmp_path / name for name in ("vaccine.fa", "manifest.json", "order.csv"))
    write_peptide_outputs([product], fasta, manifest, order)
    assert JLF in fasta.read_text()
    item = json.loads(manifest.read_text())[0]
    assert item["sequence"] == JLF
    restored = from_native_json(json.dumps(item["construct_provenance"]), tuple)
    assert restored == (ConstructPlacement(record, 0),)
    with order.open() as handle:
        row = next(csv.DictReader(handle))
    assert row["sequence"] == JLF
    assert from_native_json(row["construct_provenance_json"], tuple) == restored


def test_chemical_order_form_uses_recorded_modification_not_writer_defaults(tmp_path):
    record = replace(jlf_construct(), chemical_modifications=(
        ConstructChemicalModification(24, 24, "C-terminal amidation", DOCUMENTED),))
    product = peptide_construct_from_sequence(record)
    write_peptide_outputs([product], tmp_path / "seq.fa", tmp_path / "seq.json", tmp_path / "seq.csv")
    with (tmp_path / "seq.csv").open() as handle:
        row = next(csv.DictReader(handle))
    assert row["c_terminal_modification"] == "C-terminal amidation"
    assert row["sequence"] == JLF
    assert "amidation" in row["displayed_sequence"]
    with pytest.raises(ValueError, match="writer options"):
        write_peptide_outputs([product], tmp_path / "bad.fa", tmp_path / "bad.json",
                              options=PeptideConstructConfig(n_terminal_acetylation=True))
    assert not (tmp_path / "bad.fa").exists()


def test_modified_product_cannot_export_stale_provenance_or_lose_sidecar(tmp_path):
    product = peptide_construct_from_sequence(jlf_construct())
    with pytest.raises(ValueError, match="sidecar"):
        write_peptide_outputs([product], tmp_path / "seq.fa")
    product.sequence = NATIVE
    with pytest.raises(ValueError, match="does not match"):
        write_peptide_outputs([product], tmp_path / "seq.fa", tmp_path / "seq.json")
    assert not (tmp_path / "seq.fa").exists()


def test_mrna_manifest_records_encoded_changes_and_checks_actual_translation(tmp_path):
    native = native_antigen("MACDE", ((2, 3),))
    record = replace(construct("MACDEK", native=native, edits=(
        ConstructSequenceEdit(5, 5, "K", DOCUMENTED),)), modality="mrna")
    coding = "ATGGCTTGTGATGAAAAATAA"
    product = RNAConstruct(
        name="test", antigen_names=["DYNC1H1"], sequence=coding,
        cds_aa="MACDEK", cds_nt=coding, no_polya_nt=coding, full_nt=coding,
        construct_placements=(ConstructPlacement(record, 0),))
    manifest = tmp_path / "mrna.json"
    write_mrna_outputs([product], tmp_path / "mrna", manifest_path=manifest)
    item = json.loads(manifest.read_text())[0]
    assert item["cds"]["aa"] == "MACDEK"
    assert from_native_json(json.dumps(item["construct_provenance"]), tuple) == product.construct_placements
    product.cds_nt = "ATGAAATAA"
    with pytest.raises(ValueError, match="actual CDS translation"):
        write_mrna_outputs([product], tmp_path / "bad", manifest_path=tmp_path / "bad.json")
    assert not (tmp_path / "bad").exists()


@pytest.mark.parametrize("changed", ["cds_nt", "full_nt", "no_polya_nt", "sequence"])
def test_mrna_all_emitted_views_must_match_provenance(tmp_path, changed):
    native = native_antigen("MACDE", ((2, 3),))
    record = replace(construct(native=native, sequence="MACDE"), modality="mrna")
    coding = "ATGGCTTGTGATGAATAA"
    product = RNAConstruct(
        name="test", antigen_names=["x"], sequence=coding, cds_aa="MACDE",
        cds_nt=coding, no_polya_nt=coding, full_nt=coding,
        construct_placements=(ConstructPlacement(record, 0),))
    setattr(product, changed, getattr(product, changed)[:-3])
    with pytest.raises(ValueError):
        write_mrna_outputs([product], tmp_path / "out", manifest_path=tmp_path / "out.json")
    assert not (tmp_path / "out").exists()


def test_pathlike_fasta_suffix_rejection_is_preserved(tmp_path):
    with pytest.raises(ValueError, match="looks like a FASTA"):
        write_mrna_outputs([], tmp_path / "not-a-directory.fasta")


def test_chemical_termini_cannot_be_embedded_inside_a_longer_product():
    from vaxrank.construct_sequence import validate_construct_placements

    record = replace(jlf_construct(), chemical_modifications=(
        ConstructChemicalModification(0, 0, "N-acetylation", DOCUMENTED),))
    with pytest.raises(ValueError, match="terminus is internal"):
        validate_construct_placements((ConstructPlacement(record, 1),), "M" + JLF, "peptide")


@pytest.mark.parametrize("biotype", ["nonsense_mediated_decay", "protein_coding_LoF", "unknown<annotation>"])
def test_construct_report_preserves_reference_source_biotype(tmp_path, biotype):
    record = jlf_construct()
    genome = create_mock_genome([
        create_mock_transcript("REFERENCE_TX", JLF, gene_id="REFERENCE_GENE",
                               is_protein_coding=False, biotype=biotype)])
    audit = audit_construct_sequence(record, RecordingPredictor(), genome=genome)
    json_path, html_path = tmp_path / "audit.json", tmp_path / "audit.html"
    write_construct_audits([audit], json_path=json_path, html_path=html_path)
    restored, = from_native_json(json_path.read_text(), list)
    source, = restored.mhc_assessment.ligands[0].self_reference_match.sources
    assert source.transcript_biotype == biotype
    html = html_path.read_text()
    assert biotype.replace("<", "&lt;").replace(">", "&gt;") in html
    assert "unknown<annotation>" not in html
    assert "does not establish expression or presentation" in html


def _make_risk_ligand_index_for_peptide(peptide: str, allele: str = "HLA-B*27:05"):
    from vaxrank.risk_ligand import (
        PROTEIN_RESOLUTION_REPRESENTATIVE,
        PatientHLARiskLigandIndex,
        ProteinResolutionCoverage,
        RiskLigand,
        RiskLigandCoverage,
        RiskLigandIndexProvenance,
        RiskLigandPrediction,
        RiskLigandSelectionPolicy,
        RiskLigandSource,
    )
    from vaxrank.tissue_risk import TissueRiskEvidence

    digest = "a" * 64
    ligand = RiskLigand(
        peptide=peptide,
        allele=allele,
        inclusion_kinds=("pMHC_affinity",),
        predictions=(
            RiskLigandPrediction(
                kind="pMHC_affinity",
                predictor_name="software_fixture",
                predictor_version="1",
                allele=allele,
                score=0.9,
                value=25.0,
                percentile_rank=0.4,
            ),
        ),
        sources=(
            RiskLigandSource(
                source_sequence_name="risk_protein_1",
                protein_sequence_sha256=digest,
                gene_id="ENSG00000100000",
                gene_name="MYH6",
                transcript_ids=("ENST00000100000",),
                protein_ids=("ENSP00000100000",),
                protein_offsets=(10,),
                tissue_evidence=(
                    TissueRiskEvidence(
                        tissue_group="cardiac",
                        hpa_tissue="heart muscle",
                        cell_type="cardiomyocytes",
                        level="High",
                        reliability="Enhanced",
                    ),
                ),
            ),
        ),
    )
    return PatientHLARiskLigandIndex(
        alleles=(allele,),
        peptide_lengths=(len(peptide),),
        selection_policy=RiskLigandSelectionPolicy(),
        ligands=(ligand,),
        protein_resolution_coverage=ProteinResolutionCoverage(
            requested_gene_count=1,
            resolved_gene_count=1,
            unresolved_gene_ids=(),
            protein_coding_transcript_count=1,
            invalid_sequence_transcript_count=0,
            distinct_sequence_count=1,
        ),
        coverage=RiskLigandCoverage(
            prediction_row_count=1,
            configured_prediction_row_count=1,
            passing_prediction_row_count=1,
            retained_ligand_count=1,
        ),
        provenance=RiskLigandIndexProvenance(
            genome_release="93",
            species="Homo sapiens",
            protein_resolution_policy=PROTEIN_RESOLUTION_REPRESENTATIVE,
            tissue_risk_policy_sha256="b" * 64,
            hpa_source_sha256="c" * 64,
            cta_source_gene_ids_sha256="d" * 64,
            predictor_identities=("pMHC_affinity|software_fixture|1",),
            cache_identity_sha256="e" * 64,
        ),
    )


def test_construct_audit_attaches_opt_in_near_self_assessment_and_renders_html(tmp_path):
    from vaxrank.construct_audit import load_risk_ligand_index, save_risk_ligand_index

    record = jlf_construct()
    query_pep = JLF[:9]
    # Single-residue conservative substitution (distance 1) against the first 9-mer.
    alt_first = "I" if query_pep[0] == "L" else "L"
    risk_pep = alt_first + query_pep[1:]
    index = _make_risk_ligand_index_for_peptide(risk_pep)

    index_path = tmp_path / "risk_index.json"
    save_risk_ligand_index(index, index_path)
    assert load_risk_ligand_index(index_path) == index

    genome = create_mock_genome([
        create_mock_transcript("SELF_TX", "M" + JLF[-9:], gene_id="ENSG_SELF")],
        species_name="Homo sapiens", release=93)
    audit = audit_construct_sequence(
        record, RecordingPredictor(), genome=genome, risk_ligand_index=index
    )
    assert audit.near_self_assessment is not None
    assert audit.near_self_assessment.has_complete_near_self_coverage is True
    hits_by_query = {
        ns.query.peptide: ns for ns in audit.near_self_assessment.near_self_assessments
    }
    assert hits_by_query[query_pep].nearest_distance == 1
    assert hits_by_query[query_pep].nearest_hits[0].risk_ligand.peptide == risk_pep

    json_path, html_path = tmp_path / "audit.json", tmp_path / "audit.html"
    write_construct_audits([audit], json_path=json_path, html_path=html_path)
    restored, = from_native_json(json_path.read_text(), list)
    assert restored == audit
    html = html_path.read_text()
    assert "Opt-in tissue-risk near-self similarity" in html
    assert risk_pep in html
    assert "MYH6" in html
    assert "heart muscle" in html


def test_audit_cli_runs_opt_in_mhc_cache_and_risk_ligand_index(tmp_path, monkeypatch):
    from topiary import TopiaryResult
    from vaxrank.cli import audit_cli
    from vaxrank.construct_audit import save_risk_ligand_index

    record = jlf_construct()
    constructs_path = tmp_path / "constructs.json"
    save_construct_sequences([record], constructs_path)

    query_pep = JLF[:9]
    alt_first = "I" if query_pep[0] == "L" else "L"
    risk_pep = alt_first + query_pep[1:]
    index_path = tmp_path / "risk_index.json"
    save_risk_ligand_index(_make_risk_ligand_index_for_peptide(risk_pep), index_path)

    cache_rows = []
    for offset in range(len(JLF) - 8):
        cache_rows.append(dict(
            peptide=JLF[offset:offset + 9],
            peptide_offset=offset,
            peptide_length=9,
            kind="pMHC_affinity",
            allele="HLA-B*27:05",
            prediction_method_name="software_fixture",
            predictor_version="1",
            source_sequence_name=record.cache_identity,
            score=0.5,
            value=100.0,
            percentile_rank=1.0,
        ))
    cache_path = tmp_path / "mhc_cache.tsv"
    TopiaryResult(pd.DataFrame(cache_rows)).to_tsv(cache_path)

    genome = create_mock_genome([
        create_mock_transcript("SELF_TX", "M" + JLF[-9:], gene_id="ENSG_SELF")],
        species_name="Homo sapiens", release=93)
    monkeypatch.setattr(audit_cli, "resolve_audit_genome", lambda spec: genome)

    out_json = tmp_path / "cli_audit.json"
    out_html = tmp_path / "cli_audit.html"
    rc = audit_cli.run([
        str(constructs_path),
        "--output-json", str(out_json),
        "--output-html", str(out_html),
        "--mhc-cache", str(cache_path),
        "--genome", "93",
        "--risk-ligand-index", str(index_path),
    ])
    assert rc == 0
    restored, = from_native_json(out_json.read_text(), list)
    assert restored.mhc_status == "predictions_returned"
    assert restored.near_self_assessment is not None
    assert any(
        ns.query.peptide == query_pep and ns.nearest_distance == 1
        for ns in restored.near_self_assessment.near_self_assessments
    )
    assert "Opt-in tissue-risk near-self similarity" in out_html.read_text()


def test_audit_cli_rejects_inconsistent_safety_flags(tmp_path):
    from vaxrank.cli import audit_cli
    from vaxrank.construct_audit import save_risk_ligand_index

    record = jlf_construct()
    constructs_path = tmp_path / "constructs.json"
    save_construct_sequences([record], constructs_path)
    index_path = tmp_path / "risk_index.json"
    save_risk_ligand_index(_make_risk_ligand_index_for_peptide("SIINFEKLA"), index_path)
    out_json = tmp_path / "out.json"

    with pytest.raises(ValueError, match="not both"):
        audit_cli.run([
            str(constructs_path), "-o", str(out_json),
            "--genome", "93", "--host-reference", str(tmp_path / "hr.json"),
        ])

    with pytest.raises(ValueError, match="Near-self risk ligand auditing requires"):
        audit_cli.run([
            str(constructs_path), "-o", str(out_json),
            "--risk-ligand-index", str(index_path),
        ])

    with pytest.raises(ValueError, match="--mhc-predictor requires --mhc-alleles"):
        audit_cli.run([
            str(constructs_path), "-o", str(out_json),
            "--mhc-predictor", "random",
        ])

    with pytest.raises(ValueError, match="--save-risk-ligand-index requires"):
        audit_cli.run([
            str(constructs_path), "-o", str(out_json),
            "--save-risk-ligand-index", str(tmp_path / "saved.json"),
        ])


def test_audit_cli_forwards_multiple_mhc_peptide_lengths_to_live_predictor(tmp_path, monkeypatch, capsys):
    """Documented and repeated --mhc-peptide-lengths reach live predictor and serialized inventory (#1199, #1203, #1204)."""
    from vaxrank.cli import audit_cli

    predictor = audit_cli.build_audit_mhc_predictor(
        mhc_caches=(),
        mhc_predictor_name="random",
        alleles=("HLA-A*02:01", "HLA-B*07:02"),
        peptide_lengths=(8, 9, 10, 11),
    )
    assert predictor is not None
    assert len(predictor.models) == 1
    assert list(predictor.models[0].default_peptide_lengths) == [8, 9, 10, 11]
    preds_df = predictor.predict_from_named_sequences({"construct": JLF})
    assert {len(pep) for pep in preds_df["peptide"]} == {8, 9, 10, 11}

    record = jlf_construct()
    constructs_path = tmp_path / "constructs.json"
    save_construct_sequences([record], constructs_path)
    out_single = tmp_path / "live_audit_single.json"
    out_repeated = tmp_path / "live_audit_repeated.json"

    genome = create_mock_genome(
        [create_mock_transcript("SELF_TX", "M" + JLF[-9:], gene_id="ENSG_SELF")],
        species_name="Homo sapiens",
        release=93,
    )
    monkeypatch.setattr(audit_cli, "resolve_audit_genome", lambda spec: genome)

    built_predictors = []
    real_builder = audit_cli.build_audit_mhc_predictor

    def spy_builder(**kwargs):
        result = real_builder(**kwargs)
        # Ensure compatibility with both mhctools <4.38.9 (unversioned RandomBindingPredictor)
        # and mhctools >=4.38.9 (versioned RandomBindingPredictor).
        if result is not None:
            orig_predict = result.predict_from_named_sequences

            def _versioned_predict(sequences):
                df = orig_predict(sequences)
                if "predictor_version" in df.columns:
                    missing = df["predictor_version"].isna() | (df["predictor_version"].astype(str) == "")
                    if missing.any():
                        df = df.copy()
                        df.loc[missing, "predictor_version"] = "test-random"
                return df

            result.predict_from_named_sequences = _versioned_predict
        built_predictors.append((kwargs, result))
        return result

    monkeypatch.setattr(audit_cli, "build_audit_mhc_predictor", spy_builder)

    # Single multi-value group
    rc = audit_cli.run([
        str(constructs_path),
        "--output-json", str(out_single),
        "--genome", "93",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--mhc-alleles", "HLA-B*07:02",
        "--mhc-peptide-lengths", "8", "9", "10", "11",
    ])
    assert rc == 0
    err_single = capsys.readouterr().err
    assert "1 predictions_returned" in err_single
    assert "0 failed" in err_single and "0 unassessed" in err_single

    # Repeated --mhc-peptide-lengths groups accumulate all distinct lengths (#1203)
    rc = audit_cli.run([
        str(constructs_path),
        "--output-json", str(out_repeated),
        "--genome", "93",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--mhc-alleles", "HLA-B*07:02",
        "--mhc-peptide-lengths", "8", "9",
        "--mhc-peptide-lengths", "10", "11",
    ])
    assert rc == 0
    assert len(built_predictors) == 2
    for builder_kwargs, cli_predictor in built_predictors:
        assert builder_kwargs["peptide_lengths"] == (8, 9, 10, 11)
        assert cli_predictor is not None
        assert list(cli_predictor.models[0].default_peptide_lengths) == [8, 9, 10, 11]

    for path in (out_single, out_repeated):
        (restored,) = from_native_json(path.read_text(encoding="utf8"), list)
        assert restored.mhc_status == "predictions_returned"
        assert restored.mhc_assessment is not None
        # 24-aa JLF construct yields 17 + 16 + 15 + 14 = 62 distinct windows across 8..11-mers
        ligands = restored.mhc_assessment.ligands
        distinct_windows = {(ligand.window_start_offset, ligand.peptide) for ligand in ligands}
        assert len(distinct_windows) == 62
        assert {len(ligand.peptide) for ligand in ligands} == {8, 9, 10, 11}
        assert sum(len(ligand.predictions) for ligand in ligands) == 124


def test_audit_cli_repeated_peptide_lengths_reach_risk_ligand_index_builder(tmp_path, monkeypatch):
    """Repeated --mhc-peptide-lengths are accumulated before tissue-risk index construction (#1203)."""
    from vaxrank.cli import audit_cli

    record = jlf_construct()
    constructs_path = tmp_path / "constructs.json"
    save_construct_sequences([record], constructs_path)
    tissue_preds = tmp_path / "tissue_preds.tsv"
    tissue_preds.write_text("peptide\tallele\n", encoding="utf8")
    genome = create_mock_genome(
        [create_mock_transcript("SELF_TX", "M" + JLF[-9:], gene_id="ENSG_SELF")],
        species_name="Homo sapiens",
        release=93,
    )
    monkeypatch.setattr(audit_cli, "resolve_audit_genome", lambda spec: genome)

    captured = {}

    def fake_index_builder(**kwargs):
        captured.update(kwargs)
        return _make_risk_ligand_index_for_peptide(JLF[:9])

    monkeypatch.setattr(audit_cli, "load_or_build_risk_ligand_index", fake_index_builder)
    # Use a real predictor object so audit_cli treats MHC as configured
    from topiary import TopiaryPredictor
    from mhctools import RandomBindingPredictor

    model = RandomBindingPredictor(alleles=["HLA-A*02:01"], default_peptide_lengths=[8, 9, 10, 11])
    if not getattr(model, "version", None):
        model.version = "test-random"
    monkeypatch.setattr(
        audit_cli,
        "build_audit_mhc_predictor",
        lambda **kwargs: TopiaryPredictor(models=[model]),
    )

    out_json = tmp_path / "audit.json"
    saved_index = tmp_path / "saved_risk_index.json"
    rc = audit_cli.run([
        str(constructs_path),
        "-o", str(out_json),
        "--genome", "93",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--mhc-peptide-lengths", "8", "9",
        "--mhc-peptide-lengths", "10", "11",
        "--tissue-risk-predictions", str(tissue_preds),
        "--save-risk-ligand-index", str(saved_index),
    ])
    assert rc == 0
    assert captured["peptide_lengths"] == (8, 9, 10, 11)
    assert captured["save_path"] is None
    assert saved_index.is_file()


def test_audit_cli_rejects_hard_link_input_and_output_collisions(tmp_path):
    """Hard-linked input/output and JSON/HTML output pairs fail before modifying any bytes (#1201)."""
    import os
    from vaxrank.cli import audit_cli

    # Case 1: hard link from input to --output-json
    dir1 = tmp_path / "case1"
    dir1.mkdir()
    constructs_path = dir1 / "constructs.json"
    save_construct_sequences([jlf_construct()], constructs_path)
    original_input_bytes = constructs_path.read_bytes()
    report_json = dir1 / "report.json"
    report_html = dir1 / "report.html"
    os.link(constructs_path, report_json)

    with pytest.raises(ValueError, match="must not overwrite input"):
        audit_cli.run([
            str(constructs_path),
            "-o", str(report_json),
            "--output-html", str(report_html),
        ])
    assert constructs_path.read_bytes() == original_input_bytes
    assert not report_html.exists()

    # Case 2: hard link between --output-json and --output-html
    dir2 = tmp_path / "case2"
    dir2.mkdir()
    constructs2 = dir2 / "constructs.json"
    save_construct_sequences([jlf_construct()], constructs2)
    json2 = dir2 / "report.json"
    html2 = dir2 / "report.html"
    json2.write_text('{"prior": true}', encoding="utf8")
    os.link(json2, html2)

    with pytest.raises(ValueError, match="must use different output files"):
        audit_cli.run([
            str(constructs2),
            "-o", str(json2),
            "--output-html", str(html2),
        ])
    assert json2.read_text(encoding="utf8") == '{"prior": true}'
    assert html2.read_text(encoding="utf8") == '{"prior": true}'


def test_audit_cli_staged_writes_and_rollback_on_html_or_replace_failure(tmp_path, monkeypatch):
    """Directory destinations and mid-publication failures preserve/restore prior outputs (#1202)."""
    import os
    from vaxrank.cli import audit_cli

    constructs_path = tmp_path / "constructs.json"
    save_construct_sequences([jlf_construct()], constructs_path)

    # Case 1a: --output-html is an existing directory WITH pre-existing JSON
    dir_existing = tmp_path / "dir_existing"
    dir_existing.mkdir()
    report_json = dir_existing / "report.json"
    report_json.write_text("[]", encoding="utf8")
    report_html_dir = dir_existing / "report.html"
    report_html_dir.mkdir()

    with pytest.raises(IsADirectoryError):
        audit_cli.run([
            str(constructs_path),
            "-o", str(report_json),
            "--output-html", str(report_html_dir),
        ])
    assert report_json.read_text(encoding="utf8") == "[]"

    # Case 1b: --output-html is an existing directory WITHOUT pre-existing JSON
    dir_fresh = tmp_path / "dir_fresh"
    dir_fresh.mkdir()
    fresh_json = dir_fresh / "report.json"
    fresh_html_dir = dir_fresh / "report.html"
    fresh_html_dir.mkdir()

    with pytest.raises(IsADirectoryError):
        audit_cli.run([
            str(constructs_path),
            "-o", str(fresh_json),
            "--output-html", str(fresh_html_dir),
        ])
    assert not fresh_json.exists()

    # Case 2a & 2b: Injected second os.replace failure WITH and WITHOUT pre-existing JSON
    for label, preexist in (("with_prior", True), ("without_prior", False)):
        sub = tmp_path / label
        sub.mkdir()
        target_json = sub / "report.json"
        target_html = sub / "report.html"
        if preexist:
            target_json.write_text("[]", encoding="utf8")

        real_replace = os.replace
        calls = {"count": 0}

        def fail_second_replace(src, dst):
            calls["count"] += 1
            if calls["count"] == 2:
                raise OSError("injected second replace failure")
            return real_replace(src, dst)

        monkeypatch.setattr(os, "replace", fail_second_replace)
        with pytest.raises(OSError, match="injected second replace failure"):
            audit_cli.run([
                str(constructs_path),
                "-o", str(target_json),
                "--output-html", str(target_html),
            ])
        monkeypatch.setattr(os, "replace", real_replace)

        if preexist:
            assert target_json.read_text(encoding="utf8") == "[]"
        else:
            assert not target_json.exists()
        assert not target_html.exists()
        assert [p.name for p in sub.iterdir() if p.name.endswith(".tmp")] == []

    # Case 3: --save-risk-ligand-index is NOT written when required MHC predictor is missing
    tissue_preds = tmp_path / "tissue_preds.tsv"
    tissue_preds.write_text("peptide\tallele\n", encoding="utf8")
    unsaved_index = tmp_path / "should_not_exist.json"
    with pytest.raises(ValueError, match="Near-self risk ligand auditing requires"):
        audit_cli.run([
            str(constructs_path),
            "-o", str(tmp_path / "never.json"),
            "--genome", "93",
            "--mhc-alleles", "HLA-A*02:01",
            "--mhc-peptide-lengths", "9",
            "--tissue-risk-predictions", str(tissue_preds),
            "--save-risk-ligand-index", str(unsaved_index),
        ])
    assert not unsaved_index.exists()


def test_audit_cli_requires_reference_for_mhc_and_surfaces_failed_counts(tmp_path, monkeypatch, capsys):
    """Explicit MHC requests require --genome/--host-reference, help explains it, and failures surface on stderr (#1204)."""
    from vaxrank.cli import audit_cli

    help_text = " ".join(audit_cli._build_parser().format_help().split())
    assert "--genome or --host-reference" in help_text

    constructs_path = tmp_path / "constructs.json"
    save_construct_sequences([jlf_construct()], constructs_path)
    out_json = tmp_path / "audit.json"

    # Live predictor without --genome or --host-reference fails loudly before writing
    with pytest.raises(ValueError, match="--genome or --host-reference"):
        audit_cli.run([
            str(constructs_path),
            "-o", str(out_json),
            "--mhc-predictor", "random",
            "--mhc-alleles", "HLA-A*02:01",
            "--mhc-peptide-lengths", "8", "9", "10", "11",
        ])
    assert not out_json.exists()

    # Cached predictor without --genome or --host-reference also fails loudly before writing
    cache_path = tmp_path / "cache.tsv"
    cache_path.write_text("peptide\tallele\n", encoding="utf8")
    with pytest.raises(ValueError, match="--genome or --host-reference"):
        audit_cli.run([
            str(constructs_path),
            "-o", str(out_json),
            "--mhc-cache", str(cache_path),
        ])
    assert not out_json.exists()

    # Reference-free audit without MHC flags still succeeds cleanly
    assert audit_cli.run([str(constructs_path), "-o", str(out_json)]) == 0
    assert out_json.is_file()

    # When MHC is requested with a reference and prediction fails, stderr surfaces failed counts
    genome = create_mock_genome(
        [create_mock_transcript("SELF_TX", "M" + JLF[-9:], gene_id="ENSG_SELF")],
        species_name="Homo sapiens",
        release=93,
    )
    monkeypatch.setattr(audit_cli, "resolve_audit_genome", lambda spec: genome)

    from topiary import TopiaryPredictor

    class _FailingPredictor(TopiaryPredictor):
        def __init__(self):
            pass

        def predict_from_named_sequences(self, sequences):
            raise RuntimeError("predictor boom")

    monkeypatch.setattr(audit_cli, "build_audit_mhc_predictor", lambda **kwargs: _FailingPredictor())
    failed_json = tmp_path / "failed_audit.json"
    rc = audit_cli.run([
        str(constructs_path),
        "-o", str(failed_json),
        "--genome", "93",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--mhc-peptide-lengths", "9",
    ])
    assert rc == 0
    err = capsys.readouterr().err
    assert "1 failed" in err
    assert "WARNING:" in err
    (restored_failed,) = from_native_json(failed_json.read_text(encoding="utf8"), list)
    assert restored_failed.mhc_status == "failed"


def test_target_cleavage_overlays_and_non_target_self_findings_cta_shared(tmp_path):
    """Target cleavage overlays separate internal/boundary cuts; CTA/non-CTA shared ligands stay flagged (#423)."""
    from mhctools import PeptideInput
    from mhctools.cleavage import CleavageModel
    import pandas as pd

    from vaxrank.cleavage_profile import profile_from_residue_scores
    from vaxrank.construct_audit import (
        ConstructComparisonReport,
        build_construct_comparison_report,
        non_target_self_findings,
        target_ligand_cleavage_overlays,
        write_construct_comparison_report,
    )
    from vaxrank.construct_sequence import ConstructEvidence, ConstructSequence
    from vaxrank.safety_assessment import safety_assessment_from_prediction_frame
    from vaxrank.vaccine_antigen import (
        AminoAcidInterval,
        SelfReferenceMatch,
        SelfReferenceSource,
        TargetableMask,
        TumorSpecificityAttestation,
        VaccineAntigen,
    )

    # Sequence layout (all 20 standard amino acids):
    #   [0..2)  "AA"
    #   [2..11) "KRFHATISF"  (intended target ligand)
    #   [11..20) "SHAREDPEP" (matches BOTH a CTA gene and a non-CTA gene -> must remain flagged!)
    #   [20..29) "CTAGLYPEP" (matches ONLY a CTA gene -> excluded from non-CTA self flags)
    #   [29..38) "MINPRVPEP" (occurs in self reference with incomplete provenance -> must remain flagged!)
    seq = "AAKRFHATISFSHAREDPEPCTAGLYPEPMINPRVPEP"
    assert len(seq) == 38

    model = CleavageModel(
        "pepsickle-epitope-mammal",
        "0.1.3",
        "proteasome",
        "",
        "Homo sapiens",
        ("proteasomal",),
        "quantitative_model",
        ("https://doi.org/10.1093/bioinformatics/btab628",),
        "synthetic",
        "Synthetic unit-test fixture",
        "cleavage_probability",
        "dimensionless",
        scored_endpoint="site_cleavage",
    )
    scores = [0.05] * len(seq)
    scores[1] = 0.30   # bond 2 (A|K): N-boundary of KRFHATISF
    scores[2] = 0.85   # bond 3 (K|R): strong internal target-disrupting cut
    scores[10] = 0.92  # bond 11 (F|S): C-boundary of KRFHATISF
    scores[-1] = 0.0   # terminal sentinel
    profile = profile_from_residue_scores(
        PeptideInput(seq, n_term="free", c_term="free"),
        model,
        scores,
        upstream_context=2,
    )

    overlays = target_ligand_cleavage_overlays(seq, (profile,), intended_ligands=("KRFHATISF",))
    assert len(overlays) == 1
    ov = overlays[0]
    assert (ov.ligand, ov.start, ov.end) == ("KRFHATISF", 2, 11)
    assert ov.n_boundary_padded is True
    assert ov.c_boundary_padded is False
    assert ov.interval.n_boundary.bond == 2 and ov.interval.n_boundary.score == pytest.approx(0.30)
    assert ov.interval.c_boundary.bond == 11 and ov.interval.c_boundary.score == pytest.approx(0.92)
    internal_by_bond = {s.bond: s.score for s in ov.interval.internal_sites}
    assert internal_by_bond[3] == pytest.approx(0.85)
    assert len(internal_by_bond) == 8

    # Missing or ambiguous bare ligands fail loudly rather than guessing offsets
    with pytest.raises(ValueError, match="must occur uniquely"):
        target_ligand_cleavage_overlays(seq, (profile,), intended_ligands=("ZZZZZZZZZ",))
    with pytest.raises(ValueError, match="must occur uniquely"):
        target_ligand_cleavage_overlays("KRFHATISFKRFHATISF", (), intended_ligands=("KRFHATISF",))
    # Explicit coordinates work cleanly even when a ligand repeats
    repeated = "KRFHATISFKRFHATISF"
    rep_profile = profile_from_residue_scores(
        PeptideInput(repeated, n_term="free", c_term="free"),
        model,
        [0.1] * (len(repeated) - 1) + [0.0],
    )
    rep_overlays = target_ligand_cleavage_overlays(
        repeated, (rep_profile,), intended_ligands=(("KRFHATISF", 9, 18),)
    )
    assert (rep_overlays[0].start, rep_overlays[0].end) == (9, 18)

    antigen = VaccineAntigen(
        kind="mutation",
        amino_acids=seq,
        targetable_mask=TargetableMask((AminoAcidInterval(8, 9),)),
        tumor_specificity=TumorSpecificityAttestation(
            status="admitted",
            evidence_kind="synthetic_fixture",
            evidence_source="test",
            patient_specific=True,
        ),
        gene_name="DYNC1H1",
        gene_id="ENSG00000197102",
        transcript_ids=("ENST00000360184",),
        protein_ids=("ENSP00000348965",),
        species="Homo sapiens",
        source_identifier="test-construct",
    )
    pred_rows = [
        # Intended target ligand (excluded from non-target findings)
        dict(peptide="KRFHATISF", peptide_offset=2, peptide_length=9, kind="pMHC_presentation",
             allele="HLA-B*27:05", prediction_method_name="netmhcpan", predictor_version="4.2",
             score=0.99, value=0.99, percentile_rank=0.01),
        # Shared CTA + non-CTA strong ligand -> MUST be flagged with shared_with_cta=True
        dict(peptide="SHAREDPEP", peptide_offset=11, peptide_length=9, kind="pMHC_presentation",
             allele="HLA-B*08:01", prediction_method_name="netmhcpan", predictor_version="4.2",
             score=0.65, value=0.65, percentile_rank=0.25),
        # CTA-only strong ligand -> NOT flagged as non-CTA self
        dict(peptide="CTAGLYPEP", peptide_offset=20, peptide_length=9, kind="pMHC_presentation",
             allele="HLA-B*08:01", prediction_method_name="netmhcpan", predictor_version="4.2",
             score=0.70, value=0.70, percentile_rank=0.20),
        # Exact-self ligand with incomplete source provenance -> MUST be flagged
        dict(peptide="MINPRVPEP", peptide_offset=29, peptide_length=9, kind="pMHC_affinity",
             allele="HLA-A*01:01", prediction_method_name="netmhcpan", predictor_version="4.2",
             score=0.80, value=45.0, percentile_rank=0.30),
        # Non-CTA self ligand at exact boundary (0.5, not < 0.5) -> NOT flagged
        dict(peptide="SHAREDPEP", peptide_offset=11, peptide_length=9, kind="pMHC_affinity",
             allele="HLA-A*01:01", prediction_method_name="netmhcpan", predictor_version="4.2",
             score=0.50, value=200.0, percentile_rank=0.50),
    ]
    self_matches = {
        "KRFHATISF": SelfReferenceMatch(peptide="KRFHATISF", occurs=False, antigen_kind="mutation", source_provenance_complete=True),
        "SHAREDPEP": SelfReferenceMatch(
            peptide="SHAREDPEP",
            occurs=True,
            antigen_kind="mutation",
            source_provenance_complete=True,
            sources=(
                SelfReferenceSource(
                    gene_name="PRAME",
                    gene_id="ENSG_CTA_1",
                    transcript_id="ENST_CTA_1",
                    protein_id="ENSP_CTA_1",
                    species="homo_sapiens",
                    transcript_biotype="protein_coding",
                ),
                SelfReferenceSource(
                    gene_name="ACTB",
                    gene_id="ENSG_NON_CTA_1",
                    transcript_id="ENST_NON_CTA_1",
                    protein_id="ENSP_NON_CTA_1",
                    species="homo_sapiens",
                    transcript_biotype="protein_coding",
                ),
            ),
        ),
        "CTAGLYPEP": SelfReferenceMatch(
            peptide="CTAGLYPEP",
            occurs=True,
            antigen_kind="mutation",
            source_provenance_complete=True,
            sources=(
                SelfReferenceSource(
                    gene_name="PRAME",
                    gene_id="ENSG_CTA_1",
                    transcript_id="ENST_CTA_1",
                    protein_id="ENSP_CTA_1",
                    species="homo_sapiens",
                    transcript_biotype="protein_coding",
                ),
            ),
        ),
        "MINPRVPEP": SelfReferenceMatch(
            peptide="MINPRVPEP",
            occurs=True,
            antigen_kind="mutation",
            source_provenance_complete=False,
            sources=(),
        ),
    }
    construct = ConstructSequence(
        name="cta-shared-construct",
        sequence=seq,
        modality="peptide",
        evidence=ConstructEvidence("test", "documented", "test construct", provider="Test"),
        native_antigen=antigen,
        native_start=0,
        native_end=len(seq),
    )
    window = safety_assessment_from_prediction_frame(
        pd.DataFrame(pred_rows),
        antigen=construct.assessment_antigen(),
        self_reference_results=self_matches,
    )
    findings = non_target_self_findings(
        window,
        intended_ligands=("KRFHATISF",),
        cta_gene_ids={"ENSG_CTA_1"},
    )
    assert [f.peptide for f in findings] == ["SHAREDPEP", "MINPRVPEP"]

    shared_finding, incomplete_finding = findings
    assert shared_finding.shared_with_cta is True
    assert [s.gene_id for s in shared_finding.non_cta_sources] == ["ENSG_NON_CTA_1"]
    assert [s.gene_id for s in shared_finding.cta_sources] == ["ENSG_CTA_1"]
    # Boundary rank 0.50 was strictly excluded; only rank 0.25 survived
    assert [(p.kind, p.percentile_rank) for p in shared_finding.predictions] == [
        ("pMHC_presentation", 0.25)
    ]

    assert incomplete_finding.source_provenance_complete is False
    assert incomplete_finding.non_cta_sources == ()
    assert incomplete_finding.shared_with_cta is False

    # Build + write comparison report and verify lossless round-trip and HTML rendering
    audit = audit_construct_sequence(construct, cleavage_profiles=(profile,))
    audit = replace(audit, mhc_status="predictions_returned", mhc_assessment=window, reason_codes=window.reason_codes)
    comp = build_construct_comparison_report(
        [audit],
        intended_ligands=("KRFHATISF",),
        cta_gene_ids={"ENSG_CTA_1"},
    )
    comp_json = tmp_path / "comp.json"
    comp_html = tmp_path / "comp.html"
    write_construct_comparison_report(comp, json_path=comp_json, html_path=comp_html)
    assert from_native_json(comp_json.read_text(encoding="utf8"), ConstructComparisonReport) == comp
    html = comp_html.read_text(encoding="utf8")
    assert "CTA / non-CTA shared" in html
    assert "Incomplete self provenance" in html
    assert "ENSG_NON_CTA_1" in html
    assert "ENSG_CTA_1" in html


def test_audit_cli_intended_ligand_cta_catalog_and_comparison_outputs(tmp_path, monkeypatch):
    """vaxrank audit emits comparison JSON/HTML with intended-ligand overlays and CTA/non-CTA flags (#423)."""
    import json
    from vaxrank.cli import audit_cli
    from vaxrank.construct_audit import ConstructComparisonReport

    record = jlf_construct()
    constructs_path = tmp_path / "constructs.json"
    save_construct_sequences([record], constructs_path)

    cta_path = tmp_path / "cta_ids.json"
    cta_path.write_text(json.dumps({"gene_ids": ["ENSG_CTA_ONLY"]}), encoding="utf8")

    # Complete 8-mer/9-mer cache over the construct sequence with strong KRFHATISF and DTGLKQAL
    cache_lines = [
        "source_sequence_name\tpeptide\tpeptide_offset\tpeptide_length\tallele\tkind\t"
        "value\tscore\tpercentile_rank\tprediction_method_name\tpredictor_version"
    ]
    for length in (8, 9):
        for off in range(len(record.sequence) - length + 1):
            pep = record.sequence[off:off + length]
            for allele in ("HLA-B*08:01", "HLA-B*27:05"):
                if pep == "KRFHATISF" and allele == "HLA-B*27:05":
                    val, score, rank = 0.99, 0.99, 0.01
                elif pep == "DTGLKQAL" and allele == "HLA-B*08:01":
                    val, score, rank = 0.30, 0.30, 0.47
                else:
                    val, score, rank = 0.01, 0.01, 50.0
                cache_lines.append(
                    f"{record.cache_identity}\t{pep}\t{off}\t{length}\t{allele}\t"
                    f"pMHC_presentation\t{val}\t{score}\t{rank}\tnetmhcpan\t4.2"
                )
    cache_path = tmp_path / "mhc_cache.tsv"
    cache_path.write_text("\n".join(cache_lines) + "\n", encoding="utf8")

    genome = create_mock_genome(
        [create_mock_transcript("ENST_DYNC1H1", "MDTGLKQALAA", gene_id="ENSG00000197102")],
        species_name="Homo sapiens",
        release=114,
    )
    monkeypatch.setattr(audit_cli, "resolve_audit_genome", lambda spec: genome)

    out_json = tmp_path / "audit.json"
    out_html = tmp_path / "audit.html"
    comp_json = tmp_path / "comparison.json"
    comp_html = tmp_path / "comparison.html"

    rc = audit_cli.run([
        str(constructs_path),
        "--output-json", str(out_json),
        "--output-html", str(out_html),
        "--comparison-json", str(comp_json),
        "--comparison-html", str(comp_html),
        "--mhc-cache", str(cache_path),
        "--genome", "114",
        "--serum-peptidases",
        "--intended-ligand", "KRFHATISF",
        "--cta-catalog-ids", str(cta_path),
    ])
    assert rc == 0
    comp = from_native_json(comp_json.read_text(encoding="utf8"), ConstructComparisonReport)
    assert len(comp.entries) == 1
    entry = comp.entries[0]
    assert entry.name == record.name
    assert entry.target_cleavage_overlays
    assert [(f.peptide, f.start) for f in entry.non_target_self_findings] == [("DTGLKQAL", 12)]
    assert "DTGLKQAL" in comp_html.read_text(encoding="utf8")
    assert "DTGLKQAL" in out_html.read_text(encoding="utf8")
    assert "Target-ligand cleavage overlays" in out_html.read_text(encoding="utf8")

    # Output collision with --comparison-html is rejected before writing
    with pytest.raises(ValueError, match="different output files"):
        audit_cli.run([
            str(constructs_path),
            "--output-json", str(out_json),
            "--comparison-html", str(out_json),
        ])
