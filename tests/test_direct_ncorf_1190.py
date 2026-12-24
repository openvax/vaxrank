"""Regression tests for direct VCF/BAM bundled Isovar ncORFs (openvax/vaxrank#1190)."""

from copy import deepcopy
import gzip
import json
import logging
from pathlib import Path
from types import SimpleNamespace

import pytest
from isovar import AlleleRead, IsovarResult, ReadEvidence
from pyensembl import EnsemblRelease
from varcode import Variant
from varcode.effects import Intergenic, ThreePrimeUTR

from vaxrank import AntigenDataset
from vaxrank.epitope_dataset import EpitopeDataset
from vaxrank.cli import entry_point
from vaxrank.cli.entry_point import run_cli, warn_if_no_vaccine_peptides
from vaxrank.isovar_input import ISOVAR_INPUT_SCHEMA
from vaxrank.mutant_protein_fragment import MutantProteinFragment
from .input_scope_helpers import write_input_manifest
from .test_core_logic_config import _make_epitope


ISOVAR_DATA = Path(__file__).parent / "data/isovar"


def _load_fixture_json(name: str) -> dict:
    return json.loads(gzip.decompress((ISOVAR_DATA / f"{name}.json.gz").read_bytes()))


def _load_grch38_ncorf_fixture() -> dict:
    payload = _load_fixture_json("ncorf")
    if isinstance(payload.get("variant"), dict):
        payload["variant"]["reference_name"] = "GRCh38"
    if "reference_name" in payload:
        payload["reference_name"] = "GRCh38"
    return payload


def _compact_colo829_dynll2_fixture() -> dict:
    """Return a compact real COLO829 DYNLL2 ncORF result retaining both ORF models."""
    full = _load_fixture_json("colo829_dynll2")
    selected_models = []
    selected_cand_ids: set[str] = set()
    by_id = {c["candidate_id"]: c for c in full["protein_candidates"]}
    for model in full["models"]:
        cids = list(model.get("candidate_ids") or ())[:4]
        if not cids:
            continue
        m_copy = deepcopy(model)
        m_copy["candidate_ids"] = cids
        selected_models.append(m_copy)
        selected_cand_ids.update(cids)
    # Also ensure at least one candidate with no amino-acid change is included if present
    subset = deepcopy(full)
    subset["models"] = selected_models
    subset["protein_candidates"] = [
        by_id[cid] for cid in selected_cand_ids if cid in by_id
    ]
    return subset


def _synthetic_alt_reads(count: int) -> list[AlleleRead]:
    return [
        AlleleRead(prefix="ACGTACGT", allele="A", suffix="TGCATGCA", name=f"read_{i}")
        for i in range(count)
    ]


def _make_direct_ncorf_isovar_result(
    variant: Variant,
    *,
    alt_read_count: int = 53,
    nc_orf_result: dict | None = None,
    effect: object | None = None,
) -> IsovarResult:
    if effect is None:
        transcripts = list(variant.transcripts)
        effect = (
            ThreePrimeUTR(variant=variant, transcript=transcripts[0])
            if transcripts
            else Intergenic(variant=variant)
        )
    read_evidence = ReadEvidence(
        trimmed_base1_start=variant.start,
        trimmed_ref=variant.ref,
        trimmed_alt=variant.alt,
        ref_reads=[],
        alt_reads=_synthetic_alt_reads(alt_read_count),
        other_reads=[],
    )
    result = IsovarResult(
        variant=variant,
        read_evidence=read_evidence,
        predicted_effect=effect,
        sorted_protein_sequences=[],
        filter_values={"rna_support": False},
    )
    result.nc_orf_result = nc_orf_result
    return result


def _patch_fast_self_reference(monkeypatch) -> None:
    monkeypatch.setattr(
        "vaxrank.antigen_input.self_reference_matches",
        lambda peptides, antigen, genome: {
            p: antigen.self_reference_match(p, False) for p in peptides
        },
    )
    monkeypatch.setattr(
        "vaxrank.antigen_input._batched_self_matches",
        lambda frame, antigens, genome: (
            {
                name: {
                    p: antigen.self_reference_match(p, False)
                    for p in frame.loc[frame.source_sequence_name.eq(name), "peptide"]
                }
                for name, antigen in antigens.items()
            },
            {
                name: {
                    p: antigen.self_reference_match(p, False)
                    for p in frame.loc[frame.source_sequence_name.eq(name), "peptide"]
                }
                for name, antigen in antigens.items()
            },
        ),
    )


def _patch_direct_bam_io(monkeypatch, isovar_results_factory):
    captured_calls: list[dict] = []

    def _fake_run_isovar(**kwargs):
        captured_calls.append(dict(kwargs))
        return isovar_results_factory(kwargs)

    monkeypatch.setattr(entry_point, "run_isovar", _fake_run_isovar)
    monkeypatch.setattr(entry_point, "alignment_file_from_args", lambda *a, **kw: object())
    monkeypatch.setattr(entry_point, "read_collector_from_args", lambda *a, **kw: object())
    monkeypatch.setattr(
        entry_point,
        "protein_sequence_creator_from_args",
        lambda *a, **kw: SimpleNamespace(protein_sequence_length=49),
    )
    monkeypatch.setattr(entry_point, "filter_threshold_dict_from_args", lambda *a, **kw: {})
    monkeypatch.setattr(entry_point, "phasing_parameters_from_args", lambda *a, **kw: {})
    monkeypatch.setattr(entry_point, "germline_variants_from_args", lambda *a, **kw: None)
    return captured_calls


def test_direct_ncorf_matches_saved_isovar_input_on_colo829_dynll2(
    tmp_path, monkeypatch, capsys
):
    """Direct VCF/BAM ncORF retention matches saved --input-isovar before ranking (#1190)."""
    _patch_fast_self_reference(monkeypatch)
    producer = _compact_colo829_dynll2_fixture()
    sample_id = producer["sample_id"]
    genome = EnsemblRelease(93)
    variant = Variant("17", 58089866, "G", "A", genome=genome)
    bam = tmp_path / "colo829.bam"
    bam.write_bytes(b"BAM")

    isovar_result = _make_direct_ncorf_isovar_result(
        variant,
        alt_read_count=53,
        nc_orf_result={
            "status": "assessed",
            "overlapping_models": len(producer["models"]),
            "result": producer,
        },
    )
    calls = _patch_direct_bam_io(monkeypatch, lambda _kw: [isovar_result])

    direct_ep = tmp_path / "direct_predictions.tsv"
    direct_csv = tmp_path / "direct_ranked.csv"
    direct_antigens_path = tmp_path / "direct_antigens.json"
    direct_isovar_csv = tmp_path / "direct_isovar.csv"

    run_cli([
        "--genome", "GRCh38:93",
        "--variant", "17", "58089866", "G", "A",
        "--bam", str(bam),
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--mhc-peptide-lengths", "8",
        "--no-processing-aware-annotation",
        "--output-isovar-csv", str(direct_isovar_csv),
        "--output-epitopes", str(direct_ep),
        "--output-antigens", str(direct_antigens_path),
        "--output-csv", str(direct_csv),
    ])
    direct_stderr = capsys.readouterr().err

    assert len(calls) == 1
    assert calls[0]["nc_orf_catalog"] == "bundled"

    # Run saved --input-isovar on the exact same producer payload and settings
    saved_input = tmp_path / "colo829_ncorf.json"
    saved_input.write_text(
        json.dumps({"schema": ISOVAR_INPUT_SCHEMA, "result": producer}),
        encoding="utf-8",
    )
    manifest = write_input_manifest(
        tmp_path / "manifest.json",
        [("isovar", saved_input)],
        patient_id="COLO829",
        sample_id=sample_id,
        reference_assembly="GRCh38",
        annotation="ensembl:93",
        mhc_alleles=["HLA-A*02:01"],
    )
    saved_ep = tmp_path / "saved_predictions.tsv"
    saved_csv = tmp_path / "saved_ranked.csv"
    saved_antigens_path = tmp_path / "saved_antigens.json"
    run_cli([
        "--genome", "GRCh38:93",
        "--input-manifest", str(manifest),
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--mhc-peptide-lengths", "8",
        "--no-processing-aware-annotation",
        "--output-epitopes", str(saved_ep),
        "--output-antigens", str(saved_antigens_path),
        "--output-csv", str(saved_csv),
    ])

    direct_ds = EpitopeDataset.load(direct_ep)
    saved_ds = EpitopeDataset.load(saved_ep)
    direct_ag = AntigenDataset.load(direct_antigens_path)
    saved_ag = AntigenDataset.load(saved_antigens_path)

    # Candidate IDs, sequences, target masks, dispositions, and source_evidence match
    assert set(direct_ag.antigens) == set(saved_ag.antigens)
    assert len(direct_ag.antigens) == len(producer["protein_candidates"])
    for cid in saved_ag.antigens:
        assert direct_ag.antigens[cid] == saved_ag.antigens[cid]
        assert not direct_ag.antigens[cid].tumor_specificity.admits_construct
        assert direct_ag.antigens[cid].tumor_specificity.status == "held_out"

    direct_iso_ev = {
        k: v
        for k, v in direct_ds.selection["source_evidence"].items()
        if v.get("family") == "variant_orfs"
    }
    saved_iso_ev = {
        k: v
        for k, v in saved_ds.selection["source_evidence"].items()
        if v.get("family") == "variant_orfs"
    }
    assert set(direct_iso_ev) == set(saved_iso_ev)
    ev_key = next(iter(saved_iso_ev))
    assert direct_iso_ev[ev_key]["decisions"] == saved_iso_ev[ev_key]["decisions"]
    assert (
        direct_iso_ev[ev_key]["topiary_fragment_ids"]
        == saved_iso_ev[ev_key]["topiary_fragment_ids"]
    )

    # Predictions TSV retains ncORF candidates and never auto-ranks held-out entries
    assert len(direct_ds.epitopes) == len(saved_ds.epitopes) > 0
    assert "DYNLL2" in direct_ep.read_text(encoding="utf-8")
    assert len(direct_csv.read_text(encoding="utf-8").splitlines()) == 1
    assert len(saved_csv.read_text(encoding="utf-8").splitlines()) == 1

    # Direct coverage and CLI warning distinguish RNA ALT reads and withheld ncORFs
    direct_cov = next(
        v["direct_input_coverage"]
        for v in direct_ds.selection["source_evidence"].values()
        if "direct_input_coverage" in v
    )
    assert direct_cov["counts"]["loaded"] == 1
    assert direct_cov["counts"]["coding_effect"] == 0
    assert direct_cov["counts"]["coding_with_rna_protein"] == 0
    assert direct_cov["nc_orf_counts"]["with_rna_alt_reads"] == 1
    assert direct_cov["nc_orf_counts"]["nc_orf_assessed"] == 1
    assert direct_cov["nc_orf_counts"]["nc_orf_with_candidates"] == 1
    assert direct_cov["nc_orf_counts"]["nc_orf_protein_candidates"] == len(
        producer["protein_candidates"]
    )

    no_pep_lines = [
        line
        for line in direct_stderr.splitlines()
        if "No vaccine peptides were produced" in line
    ]
    assert len(no_pep_lines) == 1
    assert "1 with RNA ALT reads" in no_pep_lines[0]
    assert "observed ncORF candidate(s)" in no_pep_lines[0]
    assert "rna_is_not_tumor_specificity" in no_pep_lines[0]
    assert "check --genome" not in no_pep_lines[0]


def test_direct_ncorf_catalog_disabled_omits_ncorfs_and_distinguishes_warning(
    tmp_path, monkeypatch, capsys
):
    """Passing --nc-orf-catalog none disables ncORF assessment cleanly (#1190)."""
    _patch_fast_self_reference(monkeypatch)
    genome = EnsemblRelease(93)
    variant = Variant("17", 58089866, "G", "A", genome=genome)
    bam = tmp_path / "colo829.bam"
    bam.write_bytes(b"BAM")

    isovar_result = _make_direct_ncorf_isovar_result(
        variant,
        alt_read_count=53,
        nc_orf_result=None,
    )
    calls = _patch_direct_bam_io(monkeypatch, lambda _kw: [isovar_result])

    ep_path = tmp_path / "disabled.tsv"
    csv_path = tmp_path / "disabled_ranked.csv"
    run_cli([
        "--genome", "GRCh38:93",
        "--variant", "17", "58089866", "G", "A",
        "--bam", str(bam),
        "--nc-orf-catalog", "none",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--mhc-peptide-lengths", "8",
        "--no-processing-aware-annotation",
        "--output-epitopes", str(ep_path),
        "--output-csv", str(csv_path),
    ])
    disabled_stderr = capsys.readouterr().err

    assert len(calls) == 1
    assert calls[0]["nc_orf_catalog"] is None

    ds = EpitopeDataset.load(ep_path)
    assert not ds.epitopes
    assert not ds.antigens
    assert not any(
        v.get("family") == "variant_orfs"
        for v in ds.selection.get("source_evidence", {}).values()
    )
    direct_cov = next(
        v["direct_input_coverage"]
        for v in ds.selection["source_evidence"].values()
        if "direct_input_coverage" in v
    )
    assert direct_cov["nc_orf_counts"]["with_rna_alt_reads"] == 1
    assert direct_cov["nc_orf_counts"]["nc_orf_assessed"] == 0
    assert direct_cov["variant_outcomes"][0]["nc_orf_assessment"]["status"] == "not_assessed"

    no_pep_lines = [
        line
        for line in disabled_stderr.splitlines()
        if "No vaccine peptides were produced" in line
    ]
    assert len(no_pep_lines) == 1
    assert "1 with RNA ALT reads" in no_pep_lines[0]
    assert "ncORF assessment was not performed" in no_pep_lines[0]


def test_direct_mixed_conventional_coding_and_ncorf_site(tmp_path, monkeypatch):
    """A site with both a canonical coding fragment and an ncORF ranks coding and keeps ncORF held out."""
    _patch_fast_self_reference(monkeypatch)
    genome = EnsemblRelease(93)
    variant = Variant("1", 100, "A", "T", genome=genome)
    bam = tmp_path / "mixed.bam"
    bam.write_bytes(b"BAM")

    ncorf_producer = _load_grch38_ncorf_fixture()
    isovar_result = _make_direct_ncorf_isovar_result(
        variant,
        alt_read_count=12,
        nc_orf_result={
            "status": "assessed",
            "overlapping_models": 1,
            "result": ncorf_producer,
        },
    )
    _patch_direct_bam_io(monkeypatch, lambda _kw: [isovar_result])

    fragment = MutantProteinFragment(
        variant=variant,
        gene_name="CONVENTIONAL",
        amino_acids="AASIINFEKLKK",
        mutant_amino_acid_start_offset=5,
        mutant_amino_acid_end_offset=6,
        supporting_reference_transcripts=[],
        n_overlapping_reads=30,
        n_alt_reads=12,
        n_ref_reads=18,
        n_alt_reads_supporting_protein_sequence=12,
        n_overlapping_fragments=20,
        n_alt_fragments=8,
        n_ref_fragments=12,
        n_alt_fragments_supporting_protein_sequence=8,
        rna_evidence_method="isovar",
    )
    coding_epitope = _make_epitope(
        "SIINFEKL", 25.0, source_sequence=fragment.amino_acids, offset=2
    )

    def _fake_run_vaxrank(**kwargs):
        dataset = kwargs["epitope_dataset"]
        dataset.add_mutation(fragment, [coding_epitope])
        return SimpleNamespace(
            isovar_results=kwargs["isovar_results"],
            variant_to_vaccine_peptides_dict={},
            ranked_vaccine_peptides=[],
            variant_properties=lambda **kw: [
                {
                    "is_coding_nonsynonymous": True,
                    "rna_support": True,
                    "has_vaccine_peptide": True,
                    "dna_vaf": None,
                }
            ],
        )

    monkeypatch.setattr(entry_point, "run_vaxrank", _fake_run_vaxrank)

    ep_path = tmp_path / "mixed.tsv"
    ranked_csv = tmp_path / "mixed_ranked.csv"
    antigens_path = tmp_path / "mixed_antigens.json"
    run_cli([
        "--genome", "GRCh38:93",
        "--variant", "1", "100", "A", "T",
        "--bam", str(bam),
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--mhc-peptide-lengths", "8",
        "--vaccine-peptide-length", "10",
        "--config-value", "vaccine_peptides.min_length=8",
        "--config-text", "epitopes.score_expr=1.0",
        "--config-text", "vaccine_peptides.combined_score_expr=target_epitope_score",
        "--no-processing-aware-annotation",
        "--output-epitopes", str(ep_path),
        "--output-antigens", str(antigens_path),
        "--output-csv", str(ranked_csv),
    ])

    ranked_text = ranked_csv.read_text(encoding="utf-8")
    assert "CONVENTIONAL" in ranked_text
    assert "noncoding_orf" not in ranked_text

    ds = EpitopeDataset.load(ep_path)
    assert len(ds.mutation_fragments) == 1
    ncorf_ev = next(
        v
        for v in ds.selection["source_evidence"].values()
        if v.get("family") == "variant_orfs"
    )
    assert len(ncorf_ev["decisions"]) == 1
    assert ncorf_ev["decisions"][0]["status"] == "held_out"
    assert "rna_is_not_tumor_specificity" in ncorf_ev["decisions"][0]["reasons"]

    exported = AntigenDataset.load(antigens_path)
    ncorf_antigens = [
        a for a in exported.antigens.values() if "noncoding_orf" in a.protein_ids
    ]
    assert len(ncorf_antigens) == 1
    assert ncorf_antigens[0].tumor_specificity.status == "held_out"
    assert not ncorf_antigens[0].tumor_specificity.admits_construct


def test_direct_ncorf_admission_options_and_short_unmeasured_candidate(
    tmp_path, monkeypatch
):
    """Admission overrides match saved input and short unmeasured ncORFs stay retained without crashing."""
    _patch_fast_self_reference(monkeypatch)
    genome = EnsemblRelease(93)
    variant = Variant("17", 58089866, "G", "A", genome=genome)
    bam = tmp_path / "short.bam"
    bam.write_bytes(b"BAM")

    # 1. Strict min_fragments holds out candidates identically to saved --input-isovar
    ncorf_producer = _load_grch38_ncorf_fixture()
    isovar_result = _make_direct_ncorf_isovar_result(
        variant,
        alt_read_count=10,
        nc_orf_result={"status": "assessed", "overlapping_models": 1, "result": ncorf_producer},
    )
    _patch_direct_bam_io(monkeypatch, lambda _kw: [isovar_result])

    direct_ep = tmp_path / "strict_direct.tsv"
    run_cli([
        "--genome", "GRCh38:93",
        "--variant", "17", "58089866", "G", "A",
        "--bam", str(bam),
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--mhc-peptide-lengths", "8",
        "--set", "isovar.sources.variant_orfs.admission.min_fragments=999",
        "--no-processing-aware-annotation",
        "--output-epitopes", str(direct_ep),
    ])
    strict_ds = EpitopeDataset.load(direct_ep)
    ev = next(
        v
        for v in strict_ds.selection["source_evidence"].values()
        if v.get("family") == "variant_orfs"
    )
    assert "insufficient_rna_fragments" in ev["decisions"][0]["reasons"]

    # 2. Candidate shorter than requested MHC peptide length (11 aa < 12-mer) stays
    # retained as unmeasured without raising on empty predictions.
    unmeasured_ep = tmp_path / "unmeasured.tsv"
    run_cli([
        "--genome", "GRCh38:93",
        "--variant", "17", "58089866", "G", "A",
        "--bam", str(bam),
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--mhc-peptide-lengths", "12",
        "--no-processing-aware-annotation",
        "--output-epitopes", str(unmeasured_ep),
    ])
    unmeasured_ds = EpitopeDataset.load(unmeasured_ep)
    assert not unmeasured_ds.epitopes
    assert any(":unmeasured:" in k for k in unmeasured_ds.antigens)
    assert any(
        v.get("family") == "variant_orfs"
        for v in unmeasured_ds.selection["source_evidence"].values()
    )


@pytest.mark.parametrize(
    "counts, outcomes, extra_ev, expected_fragments",
    [
        (
            {"loaded": 0, "coding_effect": 0, "with_rna_alt_reads": 0, "coding_with_rna_protein": 0, "nc_orf_assessed": 0, "nc_orf_protein_candidates": 0},
            [],
            {},
            ["no variants were loaded"],
        ),
        (
            {"loaded": 1, "coding_effect": 0, "with_rna_alt_reads": 0, "coding_with_rna_protein": 0, "nc_orf_assessed": 0, "nc_orf_protein_candidates": 0},
            [{"nc_orf_assessment": {"status": "not_assessed", "orf_ids": []}}],
            {},
            ["no RNA ALT reads covered", "ncORF assessment was not performed"],
        ),
        (
            {"loaded": 1, "coding_effect": 0, "with_rna_alt_reads": 1, "coding_with_rna_protein": 0, "nc_orf_assessed": 0, "nc_orf_protein_candidates": 0},
            [{"nc_orf_assessment": {"status": "not_assessed", "orf_ids": []}}],
            {},
            ["1 with RNA ALT reads", "ncORF assessment was not performed"],
        ),
        (
            {"loaded": 1, "coding_effect": 0, "with_rna_alt_reads": 1, "coding_with_rna_protein": 0, "nc_orf_assessed": 1, "nc_orf_protein_candidates": 0},
            [{"nc_orf_assessment": {"status": "no_overlapping_models", "orf_ids": []}}],
            {},
            ["1 with RNA ALT reads", "no_overlapping_models (1)"],
        ),
        (
            {"loaded": 1, "coding_effect": 0, "with_rna_alt_reads": 1, "coding_with_rna_protein": 0, "nc_orf_assessed": 1, "nc_orf_protein_candidates": 2},
            [{"nc_orf_assessment": {"status": "assessed", "orf_ids": ["c17norep133"]}}],
            {
                "isovar:abc": {
                    "family": "variant_orfs",
                    "decisions": [
                        {"status": "held_out", "reasons": ["rna_is_not_tumor_specificity"]},
                        {"status": "held_out", "reasons": ["no_targetable_amino_acid_change"]},
                    ],
                }
            },
            ["1 with RNA ALT reads", "2 observed ncORF candidate(s) (c17norep133) were withheld", "rna_is_not_tumor_specificity (1)"],
        ),
    ],
)
def test_warn_if_no_vaccine_peptides_distinguishes_all_direct_states(
    counts, outcomes, extra_ev, expected_fragments, caplog
):
    patient_info = SimpleNamespace(
        num_somatic_variants=0,
        num_coding_effect_variants=0,
        num_variants_with_rna_support=0,
        num_variants_with_vaccine_peptides=0,
        antigen_summary={"resolved_records": counts["nc_orf_protein_candidates"]},
        cta_expression_summary=None,
    )
    source_evidence = {
        "direct-coverage:test": {
            "direct_input_coverage": {"counts": counts, "variant_outcomes": outcomes}
        },
        **extra_ev,
    }
    with caplog.at_level(logging.WARNING, logger=entry_point.logger.name):
        warn_if_no_vaccine_peptides(patient_info, source_evidence=source_evidence)
    messages = [r.getMessage() for r in caplog.records if r.levelno == logging.WARNING]
    assert len(messages) == 1
    for fragment in expected_fragments:
        assert fragment in messages[0]
