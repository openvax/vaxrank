"""End-to-end tests for saving upstream Isovar and Varcode results from direct runs (#1192)."""

import gzip
import hashlib
from importlib.metadata import version as pkg_version
import json
from pathlib import Path

from packaging.version import Version
import pandas as pd
import pytest
from isovar import load_rna_candidates, run_isovar_with_exports
from mhctools import BindingPrediction, BindingPredictionCollection, RandomBindingPredictor
from pyensembl import cached_release
from varcode import DNAAnnotation, load_vcf

from vaxrank.cli import entry_point
from vaxrank.cli.arg_parser import parse_vaxrank_args
from vaxrank.cli.entry_point import run_cli
from vaxrank.isovar_input import ISOVAR_INPUT_SCHEMA, load_isovar_input
from vaxrank.run_state import RunState
from .test_direct_ncorf_1190 import (
    _compact_colo829_dynll2_fixture,
    _make_direct_ncorf_isovar_result,
)

B16_DIR = Path(__file__).parent / "data/b16.f10"
B16_VCF = B16_DIR / "b16.vcf"
B16_NOT_EXPRESSED_VCF = B16_DIR / "b16.not-expressed.vcf"
B16_BAM = B16_DIR / "b16.combined.bam"
LENS_EXAMPLE = Path(__file__).parent / "data/epitope_fixtures/lens_example.tsv"
# Isovar 2.39.3 (#1070) fixed MD-less indel left-alignment, rescuing the 57-read
# Klf6 homopolymer frameshift insertion (chr13:5864876 C>CG) in B16.
ISOVAR_2_39_3_PLUS = Version(pkg_version("isovar")) >= Version("2.39.3")


class _DeterministicBindingPredictor(RandomBindingPredictor):
    """Deterministic MHC predictor for exact ranking-invariance checks."""

    def predict_peptides(self, peptides):
        rows = []
        for peptide in peptides:
            for allele in self.alleles:
                digest = hashlib.sha256(f"{allele}:{peptide}".encode()).digest()
                val = int.from_bytes(digest[:4], "big") / float(2**32)
                affinity = 20.0 + val * 400.0
                rows.append(
                    BindingPrediction(
                        allele=allele,
                        peptide=peptide,
                        score=1.0 - val * 0.5,
                        affinity=affinity,
                        percentile_rank=0.1 + val * 1.5,
                        prediction_method_name="random",
                    )
                )
        return BindingPredictionCollection(rows)


def _patch_deterministic_predictor(monkeypatch):
    import mhctools.cli

    def _make_predictors(args):
        alleles = mhctools.cli.mhc_alleles_from_args(args)
        lengths = getattr(args, "mhc_peptide_lengths", None) or [8]
        return [_DeterministicBindingPredictor(alleles=alleles, default_peptide_lengths=lengths)]

    monkeypatch.setattr(mhctools.cli, "predictors_from_args", _make_predictors)


@pytest.mark.parametrize(
    "max_proteins,expected_candidates",
    [(1, 3 if ISOVAR_2_39_3_PLUS else 2), (0, 274 if ISOVAR_2_39_3_PLUS else 185)],
)
def test_b16_direct_upstream_exports_match_isovar_and_preserve_ranking(
    tmp_path, monkeypatch, max_proteins, expected_candidates
):
    """Direct B16 runs emit upstream Varcode/Isovar archives matching standalone tools
    at both limited (1) and unlimited (0) protein retention without changing ranking."""
    _patch_deterministic_predictor(monkeypatch)

    baseline_csv = tmp_path / f"baseline_{max_proteins}.csv"
    export_csv = tmp_path / f"with_exports_{max_proteins}.csv"
    isovar_csv = tmp_path / f"isovar_{max_proteins}.csv"
    rna_candidates_gz = tmp_path / f"rna_candidates_{max_proteins}.json.gz"
    effects_json = tmp_path / f"effects_{max_proteins}.json"
    phased_json = tmp_path / f"phase_refined_{max_proteins}.json"

    common_flags = [
        "--vcf", str(B16_VCF),
        "--bam", str(B16_BAM),
        "--genome", "GRCm38:102",
        "--mhc-predictor", "random",
        "--mhc-alleles", "H2-Kb,H2-Db",
        "--mhc-peptide-lengths", "8",
        "--rna-sample-id", "B16_F10",
        "--rna-source", "b16_combined_rna",
        "--max-protein-sequences-per-variant", str(max_proteins),
        "--no-processing-aware-annotation",
    ]

    run_cli(common_flags + ["--output-csv", str(baseline_csv)])
    run_cli(
        common_flags
        + [
            "--output-csv", str(export_csv),
            "--output-isovar-csv", str(isovar_csv),
            "--output-rna-candidates", str(rna_candidates_gz),
            "--output-effects-json", str(effects_json),
            "--output-phase-refined-effects-json", str(phased_json),
        ]
    )

    # Saving upstream exports must not change what enters or leaves ranking.
    pd.testing.assert_frame_equal(pd.read_csv(baseline_csv), pd.read_csv(export_csv))

    # Align CSV serialization precision and schema with standalone Isovar.
    genome = cached_release(102, "mouse")
    standalone_csv = tmp_path / f"standalone_isovar_{max_proteins}.csv"
    from isovar import IsovarRunConfig, ProteinSequenceCreator

    run_isovar_with_exports(
        variants=load_vcf(str(B16_VCF), genome=genome),
        alignment_file=str(B16_BAM),
        config=IsovarRunConfig(
            protein_sequence_creator=ProteinSequenceCreator(
                max_protein_sequences_per_variant=max_proteins
            )
        ),
        sample_id="B16_F10",
        source="b16_combined_rna",
        table_path=standalone_csv,
    )
    assert isovar_csv.read_text() == standalone_csv.read_text()

    # Complete unfiltered Varcode DNA annotation archive (stage='input') is distinct
    # from the phase-refined archive (stage='phase_refined').
    input_dna = DNAAnnotation.from_json(effects_json.read_text())
    assert input_dna.settings["stage"] == "input"
    assert input_dna.settings["transcript_scope"] == "all"
    assert len(input_dna.effects) == 18
    assert input_dna.settings["input"]["execution_mode"] == "rna_backed"
    assert input_dna.settings["input"]["unavailable_stages"] == []
    assert "catalog_comparison" in input_dna.settings["input"]

    phased_dna = DNAAnnotation.from_json(phased_json.read_text())
    assert phased_dna.settings["stage"] == "phase_refined"

    # Replayable RNACandidateSet preserves retention policy, scope, and all hypotheses.
    candidate_set = load_rna_candidates(rna_candidates_gz)
    assert candidate_set.sample_id == "B16_F10"
    assert candidate_set.source == "b16_combined_rna"
    assert len(candidate_set.candidates) == expected_candidates
    retention = candidate_set.metadata["retention_policy"]
    assert retention["max_protein_sequences_per_variant"] == max_proteins
    assert retention["retains_all_protein_sequences"] is (max_proteins == 0)

    # Save -> reload round trip via Vaxrank's --input-isovar preserves upstream
    # candidates independently of vaccine admission (held out without attestation).
    reloaded_antigens = load_isovar_input(rna_candidates_gz)
    assert reloaded_antigens.scope.sample_id == "B16_F10"
    assert len(reloaded_antigens.antigens) == expected_candidates
    assert {a.amino_acids for a in reloaded_antigens.antigens.values()} == {
        c.amino_acids for c in candidate_set.candidates
    }
    assert all(
        a.tumor_specificity.status == "held_out"
        for a in reloaded_antigens.antigens.values()
    )

    # Reload via CLI --input-isovar with a matching envelope writes native predictions
    # preserving every candidate sequence while keeping them held out of constructs.
    envelope = tmp_path / f"envelope_{max_proteins}.json"
    envelope.write_text(
        json.dumps(
            {
                "schema": ISOVAR_INPUT_SCHEMA,
                "scope": {
                    "patient_id": "P_B16",
                    "sample_id": "B16_F10",
                    "reference_assembly": "GRCm38",
                    "mhc_alleles": ["H2-Kb", "H2-Db"],
                },
                "result": str(rna_candidates_gz),
            }
        )
    )
    reloaded_epitopes = tmp_path / f"reloaded_epitopes_{max_proteins}.tsv"
    reloaded_csv = tmp_path / f"reloaded_ranked_{max_proteins}.csv"
    run_cli(
        [
            "--input-isovar", str(envelope),
            "--genome", "GRCm38:102",
            "--mhc-predictor", "random",
            "--mhc-alleles", "H2-Kb,H2-Db",
            "--mhc-peptide-lengths", "8",
            "--no-processing-aware-annotation",
            "--output-epitopes", str(reloaded_epitopes),
            "--output-csv", str(reloaded_csv),
        ]
    )
    assert reloaded_epitopes.exists()
    assert pd.read_csv(reloaded_csv).empty  # held out without tumor specificity


def test_dynll2_ncorf_live_exports_and_reload_round_trip(tmp_path, monkeypatch):
    """Direct DYNLL2 ncORF runs export both full DNA effects (with catalog comparison)
    and replayable RNACandidateSet retaining ncORF models independently of admission."""
    _patch_deterministic_predictor(monkeypatch)
    genome = cached_release(93, "human")
    from varcode import Variant

    dynll2_variant = Variant("17", 58090944, "C", "T", genome=genome)
    compact_ncorf = _compact_colo829_dynll2_fixture()
    direct_result = _make_direct_ncorf_isovar_result(
        dynll2_variant, nc_orf_result=compact_ncorf
    )

    vcf_path = tmp_path / "dynll2.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        "##reference=GRCh38\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "17\t58090944\t.\tC\tT\t.\tPASS\t.\n"
    )
    bam_stub = tmp_path / "dynll2.bam"
    bam_stub.write_bytes(b"")

    monkeypatch.setattr(entry_point, "alignment_file_from_args", lambda args: None)
    monkeypatch.setattr(entry_point, "run_isovar", lambda **kwargs: [direct_result])

    effects_json = tmp_path / "dynll2_effects.json"
    rna_candidates_gz = tmp_path / "dynll2_rna_candidates.json.gz"
    isovar_csv = tmp_path / "dynll2_isovar.csv"
    ranked_csv = tmp_path / "dynll2_ranked.csv"

    run_cli(
        [
            "--vcf", str(vcf_path),
            "--bam", str(bam_stub),
            "--genome", "GRCh38:93",
            "--mhc-predictor", "random",
            "--mhc-alleles", "HLA-A*02:01",
            "--mhc-peptide-lengths", "9",
            "--rna-sample-id", "COLO829",
            "--rna-source", "SRR8615617",
            "--no-processing-aware-annotation",
            "--output-csv", str(ranked_csv),
            "--output-isovar-csv", str(isovar_csv),
            "--output-effects-json", str(effects_json),
            "--output-rna-candidates", str(rna_candidates_gz),
        ]
    )

    dna = DNAAnnotation.from_json(effects_json.read_text())
    assert dna.settings["stage"] == "input"
    assert len(dna.effects) >= 1
    assert any(type(e).__name__ == "ThreePrimeUTR" for e in dna.effects)
    rna_catalogs = dna.settings["input"]["catalog_comparison"]["rna_nc_orf_catalog"]
    assert any(
        entry["reference_name"] == "GRCh38"
        and entry["requested"] == "bundled"
        and entry["status"] == "assessed"
        for entry in rna_catalogs
    )

    cand_set = load_rna_candidates(rna_candidates_gz)
    assert cand_set.sample_id == "COLO829"
    ncorf_cands = [c for c in cand_set.candidates if c.kind == "ncorf"]
    assert len(ncorf_cands) > 0

    reloaded = load_isovar_input(rna_candidates_gz)
    assert reloaded.scope.sample_id == "COLO829"
    assert len(reloaded.antigens) == len(ncorf_cands)
    assert {a.amino_acids for a in reloaded.antigens.values()} == {
        c.amino_acids for c in ncorf_cands
    }
    assert pd.read_csv(ranked_csv).empty


def test_unannotatable_contig_failure_and_mixed_sv_preserved_in_dna_export(
    tmp_path, monkeypatch
):
    """Unannotatable contigs and SVs remain in --output-effects-json with Failure/SV
    records and explicit transformation provenance while Vaxrank filters contigs cleanly."""
    _patch_deterministic_predictor(monkeypatch)

    mixed_vcf = tmp_path / "mixed_sv_and_missing_contig.vcf"
    mixed_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">\n'
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n'
        '##ALT=<ID=DEL,Description="Deletion">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "9\t82927102\tphip_snv\tG\tT\t.\tPASS\t.\n"
        "chrUn_missing\t12345\tmissing_contig\tA\tG\t.\tPASS\t.\n"
        "9\t82927000\tphip_del\tG\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=82927500\n"
    )

    effects_json = tmp_path / "mixed_effects.json"
    rna_candidates_gz = tmp_path / "mixed_rna.json.gz"
    ranked_csv = tmp_path / "mixed_ranked.csv"

    run_cli(
        [
            "--vcf", str(mixed_vcf),
            "--bam", str(B16_BAM),
            "--genome", "GRCm38:102",
            "--mhc-predictor", "random",
            "--mhc-alleles", "H2-Kb,H2-Db",
            "--mhc-peptide-lengths", "8",
            "--rna-sample-id", "B16_MIXED",
            "--no-processing-aware-annotation",
            "--output-csv", str(ranked_csv),
            "--output-effects-json", str(effects_json),
            "--output-rna-candidates", str(rna_candidates_gz),
        ]
    )

    dna = DNAAnnotation.from_json(effects_json.read_text())
    assert dna.settings["stage"] == "input"
    assert dna.settings["input"]["vaxrank_transformations"]["input_variant_count"] == 3
    filtered_out = dna.settings["input"]["vaxrank_transformations"]["filtered_unannotatable_variants"]
    assert any("chrUn_missing" in desc for desc in filtered_out)
    assert any(type(e).__name__ == "Failure" for e in dna.effects)
    assert any(getattr(e.variant, "is_structural", False) for e in dna.effects)

    cand_set = load_rna_candidates(rna_candidates_gz)
    assert cand_set.sample_id == "B16_MIXED"
    assert len(cand_set.candidates) >= 1  # Phip SNV still reconstructed cleanly


@pytest.mark.parametrize("pooled", [False, True])
@pytest.mark.parametrize("export_candidates", [False, True])
def test_direct_rna_fetch_and_worker_settings(tmp_path, monkeypatch, pooled, export_candidates):
    """Direct and replayable runs pass single and pooled BAM settings to Isovar (#1432)."""
    import isovar.main

    calls = []
    execute = isovar.main.execute_isovar_run

    def record_execution(**kwargs):
        calls.append((kwargs.get("num_workers"), kwargs.get("decompression_threads")))
        return execute(**kwargs)

    monkeypatch.setattr(isovar.main, "execute_isovar_run", record_execution)
    inputs = ["--bam", str(B16_BAM)]
    if pooled:
        inputs += [
            "--bam", str(B16_DIR / "b16.combined.sorted.bam"),
            "--rna-combine-alignment-files", "--pooled-sample-id", "B16",
        ]
    table = tmp_path / "isovar.csv"
    candidates = tmp_path / "rna.json"
    threads = "auto" if pooled else 3
    run_cli([
        "--genome", "GRCm38:102", "--variant", "4", "101", "A", "T", *inputs,
        "--rna-sample-id", "B16",
        "--mhc-predictor", "random", "--mhc-alleles", "H2-Kb",
        "--no-processing-aware-annotation", "--skip-non-coding-bam-fetch",
        "--num-workers", "2", "--num-rna-decompression-threads", str(threads),
        "--output-isovar-csv", str(table), "--output-csv", str(tmp_path / "ranked.csv"),
        *(["--output-rna-candidates", str(candidates)] if export_candidates else []),
    ])
    assert calls == [(2, threads)]
    assert pd.read_csv(table)["rna_fetch_skip_reason"].tolist() == ["non_coding"]
    if export_candidates:
        saved = load_rna_candidates(candidates)
        assert saved.metadata["run_settings"]["skip_non_coding_bam_fetch"] is True
        assert saved.unresolved[0]["rna_fetch_skip_reason"] == "non_coding"


def test_zero_support_rna_candidates_round_trip_and_somatic_envelope(
    tmp_path, monkeypatch
):
    """Zero-RNA-support variants export an empty/unresolved RNACandidateSet that reloads
    cleanly both raw and inside a somatic vaxrank.isovar_input.v1 envelope."""
    _patch_deterministic_predictor(monkeypatch)

    rna_candidates_gz = tmp_path / "zero_support.json.gz"
    effects_json = tmp_path / "zero_support_effects.json"
    ranked_csv = tmp_path / "zero_support_ranked.csv"

    # Use only the genuinely 0-read chr4:45802539 G>C variant (b16.not-expressed.vcf
    # also lists chr13:5864876 C>CG Klf6, which has 57 alt reads rescued by isovar>=2.39.3).
    zero_vcf = tmp_path / "zero_support.vcf"
    zero_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "##reference=mm10\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr4\t45802539\t.\tG\tC\t.\t.\t.\n"
    )

    run_cli(
        [
            "--vcf", str(zero_vcf),
            "--bam", str(B16_BAM),
            "--genome", "GRCm38:102",
            "--mhc-predictor", "random",
            "--mhc-alleles", "H2-Kb",
            "--mhc-peptide-lengths", "8",
            "--rna-sample-id", "B16_ZERO",
            "--no-processing-aware-annotation",
            "--output-csv", str(ranked_csv),
            "--output-effects-json", str(effects_json),
            "--output-rna-candidates", str(rna_candidates_gz),
        ]
    )

    cand_set = load_rna_candidates(rna_candidates_gz)
    assert cand_set.sample_id == "B16_ZERO"
    assert len(cand_set.candidates) == 0
    assert len(cand_set.unresolved) >= 1

    raw_reloaded = load_isovar_input(rna_candidates_gz)
    assert raw_reloaded.scope.sample_id == "B16_ZERO"
    assert raw_reloaded.antigens == {}

    somatic_envelope = tmp_path / "zero_somatic_envelope.json"
    somatic_envelope.write_text(
        json.dumps(
            {
                "schema": ISOVAR_INPUT_SCHEMA,
                "somatic": True,
                "scope": {
                    "patient_id": "P_ZERO",
                    "sample_id": "B16_ZERO",
                    "reference_assembly": "GRCm38",
                    "mhc_alleles": ["H2-Kb"],
                },
                "result": str(rna_candidates_gz),
            }
        )
    )
    somatic_reloaded = load_isovar_input(somatic_envelope)
    assert somatic_reloaded.antigens == {}
    assert somatic_reloaded.source_evidence

    reloaded_csv = tmp_path / "reloaded_zero_ranked.csv"
    run_cli(
        [
            "--input-isovar", str(somatic_envelope),
            "--genome", "GRCm38:102",
            "--mhc-predictor", "random",
            "--mhc-alleles", "H2-Kb",
            "--no-processing-aware-annotation",
            "--output-csv", str(reloaded_csv),
        ]
    )
    assert pd.read_csv(reloaded_csv).empty


def test_normal_dna_and_normal_rna_provenance_preserved_in_exports(
    tmp_path, monkeypatch
):
    """Matched --germline-vcf and --normal-bam provenance are preserved in direct exports."""
    _patch_deterministic_predictor(monkeypatch)

    germline_vcf = tmp_path / "germline.vcf"
    germline_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "9\t82927105\t.\tA\tG\t.\tPASS\t.\n"
    )
    normal_bam = tmp_path / "normal_copy.bam"
    normal_bam.write_bytes(B16_BAM.read_bytes())
    (tmp_path / "normal_copy.bam.bai").write_bytes(
        (B16_DIR / "b16.combined.bam.bai").read_bytes()
    )

    effects_json = tmp_path / "normal_effects.json"
    rna_candidates_gz = tmp_path / "normal_rna.json.gz"
    ranked_csv = tmp_path / "normal_ranked.csv"

    run_cli(
        [
            "--vcf", str(B16_VCF),
            "--bam", str(B16_BAM),
            "--germline-vcf", str(germline_vcf),
            "--normal-bam", str(normal_bam),
            "--genome", "GRCm38:102",
            "--mhc-predictor", "random",
            "--mhc-alleles", "H2-Kb",
            "--mhc-peptide-lengths", "8",
            "--rna-sample-id", "B16_NORMAL_CHECK",
            "--no-processing-aware-annotation",
            "--output-csv", str(ranked_csv),
            "--output-effects-json", str(effects_json),
            "--output-rna-candidates", str(rna_candidates_gz),
        ]
    )

    dna = DNAAnnotation.from_json(effects_json.read_text())
    assert dna.settings["germline"] is not None
    assert any("germline.vcf" in s for s in dna.settings["germline"]["sources"])

    raw_payload = json.loads(gzip.decompress(rna_candidates_gz.read_bytes()))
    assert raw_payload["sample_id"] == "B16_NORMAL_CHECK"
    assert len(raw_payload["candidates"]) >= 1
    assert any(
        "normal_rna" in (c.get("metadata") or {})
        or "normal_rna" in json.dumps(c)
        for c in raw_payload["candidates"]
    )


def test_separate_samples_per_sample_upstream_exports_and_validation(
    tmp_path, monkeypatch
):
    """--rna-multiple-samples requires {sample_id} on upstream exports and writes
    independently scoped archives per sample."""
    _patch_deterministic_predictor(monkeypatch)

    bam_s1 = tmp_path / "S1.bam"
    bam_s2 = tmp_path / "S2.bam"
    for target in (bam_s1, bam_s2):
        target.write_bytes(B16_BAM.read_bytes())
        Path(str(target) + ".bai").write_bytes((B16_DIR / "b16.combined.bam.bai").read_bytes())

    manifest = tmp_path / "samples.tsv"
    manifest.write_text(
        f"sample_id\tlibrary_id\tpath\n"
        f"S1\tL1\t{bam_s1}\n"
        f"S2\tL2\t{bam_s2}\n"
    )

    # Missing {sample_id} placeholder fails loudly before running any sample.
    with pytest.raises(ValueError, match=r"--output-rna-candidates must include \{sample_id\}"):
        run_cli(
            [
                "--vcf", str(B16_VCF),
                "--sample-manifest", str(manifest),
                "--genome", "GRCm38:102",
                "--mhc-predictor", "random",
                "--mhc-alleles", "H2-Kb",
                "--mhc-peptide-lengths", "8",
                "--no-processing-aware-annotation",
                "--output-rna-candidates", str(tmp_path / "shared_collision.json.gz"),
            ]
        )

    run_cli(
        [
            "--vcf", str(B16_VCF),
            "--sample-manifest", str(manifest),
            "--genome", "GRCm38:102",
            "--mhc-predictor", "random",
            "--mhc-alleles", "H2-Kb",
            "--mhc-peptide-lengths", "8",
            "--no-processing-aware-annotation",
            "--output-csv", str(tmp_path / "{sample_id}_ranked.csv"),
            "--output-isovar-csv", str(tmp_path / "{sample_id}_isovar.csv"),
            "--output-rna-candidates", str(tmp_path / "{sample_id}_rna.json.gz"),
            "--output-effects-json", str(tmp_path / "{sample_id}_effects.json"),
            "--output-phase-refined-effects-json", str(tmp_path / "{sample_id}_phased.json"),
        ]
    )

    for sid in ("S1", "S2"):
        assert (tmp_path / f"{sid}_isovar.csv").is_file()
        assert (tmp_path / f"{sid}_effects.json").is_file()
        assert (tmp_path / f"{sid}_phased.json").is_file()
        cs = load_rna_candidates(tmp_path / f"{sid}_rna.json.gz")
        assert cs.sample_id == sid
        assert len(cs.candidates) == (3 if ISOVAR_2_39_3_PLUS else 2)


def test_unavailable_stage_labeling_and_rejection_for_dna_only_and_imported_inputs(
    tmp_path, monkeypatch
):
    """DNA-only runs export DNA effects with explicit unavailable RNA stages and reject
    RNA-only exports; imported reports reject all direct upstream export flags."""
    _patch_deterministic_predictor(monkeypatch)

    dna_effects = tmp_path / "dna_only_effects.json"
    dna_isovar_csv = tmp_path / "dna_only_isovar.csv"
    dna_ranked_csv = tmp_path / "dna_only_ranked.csv"

    args = parse_vaxrank_args(
        [
            "--vcf", str(B16_VCF),
            "--genome", "GRCm38:102",
            "--reference-fallback", "always",
            "--mhc-predictor", "random",
            "--mhc-alleles", "H2-Kb",
            "--mhc-peptide-lengths", "8",
            "--no-processing-aware-annotation",
            "--output-csv", str(dna_ranked_csv),
            "--output-isovar-csv", str(dna_isovar_csv),
            "--output-effects-json", str(dna_effects),
        ]
    )
    state = RunState()
    entry_point.run_vaxrank_from_parsed_args(args, state=state)

    assert state.upstream_stage_status == {
        "dna_annotation": "available",
        "rna_reconstruction": "unavailable_dna_only",
        "rna_phase_refinement": "unavailable_dna_only",
    }
    assert state.dna_annotation is not None
    assert state.phase_refined_annotation is None
    assert state.isovar_candidate_set is None
    assert "varcode_effects_json" in state.upstream_exports

    dna = DNAAnnotation.from_json(dna_effects.read_text())
    assert dna.settings["stage"] == "input"
    assert len(dna.effects) == 18
    assert dna.settings["input"]["execution_mode"] == "dna_only"
    assert dna.settings["input"]["unavailable_stages"] == [
        "rna_reconstruction",
        "rna_phase_refinement",
    ]

    # DNA-only mode rejects RNA-only upstream exports loudly.
    with pytest.raises(ValueError, match="unavailable in DNA-only mode"):
        run_cli(
            [
                "--vcf", str(B16_VCF),
                "--genome", "GRCm38:102",
                "--reference-fallback", "always",
                "--mhc-predictor", "random",
                "--mhc-alleles", "H2-Kb",
                "--output-rna-candidates", str(tmp_path / "bad_dna_only.json.gz"),
            ]
        )
    with pytest.raises(ValueError, match="unavailable in DNA-only mode"):
        run_cli(
            [
                "--vcf", str(B16_VCF),
                "--genome", "GRCm38:102",
                "--reference-fallback", "always",
                "--mhc-predictor", "random",
                "--mhc-alleles", "H2-Kb",
                "--output-phase-refined-effects-json", str(tmp_path / "bad_dna_only_phased.json"),
            ]
        )

    # Imported external reports reject all direct upstream exports loudly.
    for flag, fname in (
        ("--output-rna-candidates", "imp_rna.json.gz"),
        ("--output-effects-json", "imp_effects.json"),
        ("--output-phase-refined-effects-json", "imp_phased.json"),
    ):
        with pytest.raises(ValueError, match="unavailable for imported reports"):
            run_cli(
                [
                    "--external-input", str(LENS_EXAMPLE),
                    "--no-processing-aware-annotation",
                    flag, str(tmp_path / fname),
                ]
            )

    # Output colliding with an input VCF fails fast before annotation.
    vcf_copy = tmp_path / "input_copy.vcf"
    vcf_copy.write_bytes(B16_VCF.read_bytes())
    with pytest.raises(ValueError, match="overwrite input"):
        run_cli(
            [
                "--vcf", str(vcf_copy),
                "--genome", "GRCm38:102",
                "--reference-fallback", "always",
                "--mhc-predictor", "random",
                "--mhc-alleles", "H2-Kb",
                "--output-effects-json", str(vcf_copy),
            ]
        )
