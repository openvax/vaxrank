"""Offline SiHa HPV16 E7 viral antigen provenance and report regression (#656).

Replays Isovar's bounded original-read SiHa-1 slice (GSM4785628 / SRR12650977,
46 alignments from 23 fragments) through Vaxrank ranking, construct assembly,
HTML/ASCII reporting, and native replay without downloading external data or
silently substituting the canonical HPV16 E7 reference sequence (NP_041326.1).
"""

from dataclasses import asdict
import gzip
from hashlib import sha256
import json
from pathlib import Path

from isovar.cli.commands import run as isovar_run

from vaxrank.antigen_input import AntigenDataset
from vaxrank.cli.entry_point import run_cli
from vaxrank.epitope_dataset import EpitopeDataset
from vaxrank.input_scope import InputScope
from vaxrank.isovar_antigens import antigens_from_isovar
from vaxrank.isovar_input import ISOVAR_INPUT_SCHEMA
from vaxrank.vaccine_antigen import TumorSpecificityAttestation, TumorSpecificityEvidence

SIHA_DATA = Path(__file__).parent / "data" / "siha_hpv16"


def _run_isovar_siha_viral(tmp_path):
    """Run Isovar viral-rna offline on the pinned SiHa-1 original-read slice."""
    manifest = json.loads((SIHA_DATA / "manifest.json").read_text(encoding="utf-8"))
    for filename, digest in manifest["files"].items():
        if filename == "full-input-replay.json.gz":
            continue
        assert sha256((SIHA_DATA / filename).read_bytes()).hexdigest() == digest
    assert sha256((SIHA_DATA / "hpv16-GDC.fa.gz").read_bytes()).hexdigest() == (
        manifest["reference_fasta"]["sha256"]
    )

    fasta = tmp_path / "hpv16.fa"
    fasta.write_bytes(gzip.decompress((SIHA_DATA / "hpv16-GDC.fa.gz").read_bytes()))
    iso_dir = tmp_path / "isovar_siha"
    isovar_run([
        "viral-rna",
        "--bam", str(SIHA_DATA / "original-rna.bam"),
        "--genome-fasta", str(fasta),
        "--sample-id", "SiHa-1",
        "--alignment-reference", "custom",
        "--contig", "HPV16",
        "--max-discovery-reads", "500",
        "--max-paths", "32",
        "--reference-cache", str(tmp_path / "ref_cache"),
        "--output-dir", str(iso_dir),
    ])
    viral_json_path = iso_dir / "viral.json"
    result = json.loads(viral_json_path.read_text(encoding="utf-8"))
    return manifest, viral_json_path, result


def test_siha_hpv16_e7_viral_provenance_admission_and_partial_boundaries(tmp_path):
    """Verify #656 core invariants:
    - Sample-derived E7 (98 aa with L28F vs NP_041326.1) stays distinct from reference.
    - Without explicit tumor-specificity policy, zero candidates are admitted.
    - With allow_partial=False, partial viral fragments are never promoted to
      observed full-length proteins.
    - Full source evidence and uncertainty round-trip through AntigenDataset save/load.
    """
    manifest, _viral_json_path, result = _run_isovar_siha_viral(tmp_path)
    expected = manifest["expected"]

    # Confirm Isovar viral reconstruction reproduces exact original-read evidence
    # (isovar>=2.41.1 / isovar#1123 stops cloning SRR12650977.380150's unbridged
    # pos-519 T>A read onto spliced E6*I, yielding 6 exact paths and 11 ORFs
    # while keeping target E7 RNA/protein hashes and fragment support identical).
    assert result["schema"] == "isovar.viral_sequences.v1"
    assert len(result["sequences"]) == 6
    assert result["support"]["target_fragments"] == expected["target_fragments"] == 23
    assert result["reference"]["bam_sequence_identity_unverified"] == ["HPV16"]

    # 1) Without an explicit tumor-specificity attestation, RNA alone NEVER admits
    unadmitted = antigens_from_isovar(result)
    assert len(unadmitted.antigens) == 11
    assert sum(a.tumor_specificity.admits_construct for a in unadmitted.antigens.values()) == 0
    assert all(
        a.tumor_specificity.rationale_code == "rna_is_not_tumor_specificity"
        for a in unadmitted.antigens.values()
    )

    # 2) Explicit viral tumor-specificity policy with allow_partial=False:
    # ONLY the single complete local E7 CDS (98 aa, L28F) is admitted; all 10
    # partial viral fragments stay held out and marked partial.
    attestation = TumorSpecificityAttestation(
        status="admitted",
        evidence_kind="viral_oncoprotein",
        evidence_source="SiHa_GSM4785628_HPV16_policy",
        patient_specific=True,
        rationale_code="foreign_viral_oncoprotein_observed_in_tumor_rna",
        evidence_records=(
            TumorSpecificityEvidence(
                evidence_kind="viral_rna_observation",
                evidence_source="GSM4785628/SRR12650977",
                patient_specific=True,
                details=(
                    ("note", "Bounded 23-fragment SiHa-1 HPV16 RNA slice; RNA support is not translation or MHC presentation."),
                ),
            ),
        ),
    )
    scope = InputScope(
        patient_id="SiHa",
        sample_id="SiHa-1",
        reference_assembly="HPV16-GDC",
        mhc_alleles=("HLA-A*24:02", "HLA-B*40:02"),
    )
    admitted_ds = antigens_from_isovar(
        result,
        scope=scope,
        tumor_specificity=attestation,
        options={"admission": {"allow_partial": False, "min_fragments": 2}},
    )
    admitted = [a for a in admitted_ds.antigens.values() if a.tumor_specificity.admits_construct]
    held_out = [a for a in admitted_ds.antigens.values() if not a.tumor_specificity.admits_construct]
    assert len(admitted) == 1
    assert len(held_out) == 10
    assert all(a.source_protein_completeness == "partial" for a in held_out)

    e7 = admitted[0]
    assert e7.kind == "viral"
    assert e7.gene_name == "E7"
    assert e7.protein_ids == ("NP_041326.1",)
    assert e7.species and e7.species != "homo_sapiens"
    assert e7.source_protein_completeness == "complete"
    assert len(e7.amino_acids) == 98
    assert sha256(e7.amino_acids.encode()).hexdigest() == expected["target_protein_sha256"]
    # Sample-derived L28F must NEVER be silently replaced by canonical reference L28
    assert e7.amino_acids[27] == "F"
    iso_cand = json.loads(dict(e7.source_metadata)["isovar_candidate"])
    ref_orf, = iso_cand["reference_orfs"]
    assert ref_orf["protein_id"] == "NP_041326.1"
    assert ref_orf["reference_amino_acids"][27] == "L"
    assert ref_orf["protein_matches_reference"] is False
    # Tiled RNA segments, not a single full-length molecule
    assert iso_cand["whole_cds_segments"] == []
    assert iso_cand["all_bases_observed"] is True

    # Native save/load roundtrip preserves complete source provenance without loss
    saved_antigens = tmp_path / "siha_antigens.json"
    admitted_ds.save(saved_antigens)
    reloaded_ds = AntigenDataset.load(saved_antigens)
    assert reloaded_ds == admitted_ds


def test_siha_hpv16_e7_end_to_end_cli_report_and_native_replay(tmp_path, monkeypatch):
    """Run SiHa-1 HPV16 E7 through the main Vaxrank CLI, HTML/ASCII reports,
    product assembly, and predictor-free native replay (#656)."""
    _manifest, viral_json_path, result = _run_isovar_siha_viral(tmp_path)
    monkeypatch.setenv("VAXRANK_REF_PEPTIDES_DIR", str(tmp_path / "ref-cache"))

    attestation = TumorSpecificityAttestation(
        status="admitted",
        evidence_kind="viral_oncoprotein",
        evidence_source="SiHa_GSM4785628_HPV16_policy",
        patient_specific=True,
        rationale_code="foreign_viral_oncoprotein_observed_in_tumor_rna",
    )
    isovar_request = tmp_path / "siha_viral_input.json"
    isovar_request.write_text(
        json.dumps(
            {
                "schema": ISOVAR_INPUT_SCHEMA,
                "result": str(viral_json_path),
                "tumor_specificity": asdict(attestation),
                "options": {"admission": {"allow_partial": False, "min_fragments": 2}},
                "scope": {
                    "patient_id": "SiHa",
                    "sample_id": "SiHa-1",
                    "reference_assembly": "GRCh38",
                },
            }
        ),
        encoding="utf-8",
    )

    out_dir = tmp_path / "design_out"
    html_report = out_dir / "siha_report.html"
    txt_report = out_dir / "siha_report.txt"
    native_tsv = out_dir / "candidate_predictions.tsv"

    run_cli([
        "--input-isovar", str(isovar_request),
        "--host-species", "human",
        "--genome", "GRCh38",
        "--ensembl-release", "93",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*24:02,HLA-B*40:02",
        "--mhc-peptide-lengths", "9",
        "--vaccine-peptide-length", "25",
        "--vaccine-type", "peptide",
        "--min-epitope-score", "1e-100",
        "--no-processing-aware-annotation",
        "--output-patient-id", "SiHa",
        "--output-dir", str(out_dir),
        "--output-epitopes", str(native_tsv),
        "--output-html-report", str(html_report),
        "--output-ascii-report", str(txt_report),
    ])

    expected_admitted = [
        a for a in antigens_from_isovar(
            result,
            tumor_specificity=attestation,
            options={"admission": {"allow_partial": False, "min_fragments": 2}},
        ).antigens.values()
        if a.kind == "viral" and a.tumor_specificity.admits_construct
    ]
    assert len(expected_admitted) == 1
    expected_e7_id = expected_admitted[0].source_identifier
    assert expected_e7_id.startswith("isovar_viral_orf_")

    assert native_tsv.is_file()
    reloaded = EpitopeDataset.load(native_tsv)
    admitted_antigens = [
        a for a in reloaded.antigens.values()
        if a.kind == "viral" and a.tumor_specificity.admits_construct
    ]
    assert {a.source_identifier for a in admitted_antigens} == {expected_e7_id}
    assert {a.gene_name for a in admitted_antigens} == {"E7"}
    assert {a.protein_ids for a in admitted_antigens} == {("NP_041326.1",)}
    unique_seqs = {a.amino_acids for a in admitted_antigens}
    assert len(unique_seqs) == 1
    e7_seq = next(iter(unique_seqs))
    assert sha256(e7_seq.encode()).hexdigest() == _manifest["expected"]["target_protein_sha256"]
    assert len(e7_seq) == 98 and e7_seq[27] == "F"

    for text in (html_report.read_text(encoding="utf-8"), txt_report.read_text(encoding="utf-8")):
        assert "E7" in text
        assert "viral" in text.lower()
        assert "SiHa" in text

    # Native replay must succeed completely offline without invoking predictors
    def _forbid_predictor(*_args, **_kwargs):
        raise AssertionError("Native replay must not re-run MHC predictors")

    monkeypatch.setattr("mhctools.cli.predictors_from_args", _forbid_predictor)
    replay_txt = tmp_path / "siha_replay.txt"
    replay_html = tmp_path / "siha_replay.html"
    run_cli([
        "--external-input", str(native_tsv),
        "--no-processing-aware-annotation",
        "--output-ascii-report", str(replay_txt),
        "--output-html-report", str(replay_html),
    ])
    for text in (replay_txt.read_text(encoding="utf-8"), replay_html.read_text(encoding="utf-8")):
        assert "E7" in text
        assert "SiHa" in text
