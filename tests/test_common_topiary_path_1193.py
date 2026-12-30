"""End-to-end tests for the common Topiary prediction path and pre-ranking export (#1193)."""

import hashlib
from importlib.metadata import version as pkg_version
import json
from pathlib import Path
from types import SimpleNamespace

from packaging.version import Version
import pandas as pd
import pytest
import topiary
import varcode
from isovar import run_isovar
from mhctools import BindingPrediction, BindingPredictionCollection, RandomBindingPredictor
from pyensembl import cached_release
from topiary import TopiaryPredictor, fragments_from_isovar, fragments_from_isovar_results

from vaxrank.antigen_origin import AntigenOrigin, CodingReference, VariantOrigin
from vaxrank.cli import entry_point
from vaxrank.cli.entry_point import run_cli
from vaxrank.core_logic import build_protein_fragment_for_variant, run_vaxrank
from vaxrank.epitope_config import EpitopeConfig
from vaxrank.epitope_logic import (
    EpitopePredictionRequest,
    build_pre_ranking_topiary_result,
    predict_epitopes_batch,
)
from vaxrank.isovar_input import ISOVAR_INPUT_SCHEMA
from vaxrank.vaccine_antigen import (
    AminoAcidInterval,
    TargetableMask,
    TumorSpecificityAttestation,
    VaccineAntigen,
)
from .test_direct_ncorf_1190 import (
    _compact_colo829_dynll2_fixture,
    _make_direct_ncorf_isovar_result,
)

B16_DIR = Path(__file__).parent / "data/b16.f10"
B16_VCF = B16_DIR / "b16.vcf"
B16_BAM = B16_DIR / "b16.combined.bam"
# Isovar 2.39.3 (#1070) rescued the 57-read Klf6 frameshift insertion (chr13:5864876 C>CG),
# adding 31 8-mer peptides per allele (+62 rows for 2 alleles, +31 for 1 allele).
ISOVAR_2_39_3_PLUS = Version(pkg_version("isovar")) >= Version("2.39.3")


class _DeterministicVersionedPredictor(RandomBindingPredictor):
    """Deterministic MHC predictor carrying explicit version and measurement units."""

    def __init__(self, alleles, default_peptide_lengths=(8,), **kwargs):
        super().__init__(
            alleles=alleles,
            default_peptide_lengths=list(default_peptide_lengths),
            **kwargs,
        )
        self.predict_peptides_calls: list[list[str]] = []

    def predict_peptides(self, peptides):
        peptides = list(peptides)
        self.predict_peptides_calls.append(peptides)
        rows = []
        for peptide in peptides:
            for allele in self.alleles:
                digest = hashlib.sha256(f"{allele}:{peptide}".encode()).digest()
                val = int.from_bytes(digest[:4], "big") / float(2**32)
                affinity = round(15.0 + val * 1200.0, 6)
                score = round(max(0.0, 1.0 - val * 0.8), 6)
                rank = round(0.1 + val * 4.0, 6)
                rows.append(
                    BindingPrediction(
                        allele=allele,
                        peptide=peptide,
                        score=score,
                        affinity=affinity,
                        percentile_rank=rank,
                        prediction_method_name="random",
                    )
                )
        return BindingPredictionCollection(rows)


def _patch_deterministic_predictor(monkeypatch):
    import mhctools.cli

    def _make_predictors(args):
        alleles = mhctools.cli.mhc_alleles_from_args(args)
        lengths = getattr(args, "mhc_peptide_lengths", None) or getattr(args, "mhc_epitope_lengths", None) or [8]
        return [
            _DeterministicVersionedPredictor(
                alleles=alleles, default_peptide_lengths=lengths
            )
        ]

    monkeypatch.setattr(mhctools.cli, "predictors_from_args", _make_predictors)


def _keyed_prediction_map(df: pd.DataFrame, *, key_col: str) -> dict[tuple, dict]:
    """Index Topiary prediction rows by (key_col, peptide, peptide_offset, allele, kind)."""
    indexed = {}
    for row in df.to_dict(orient="records"):
        key = (
            str(row[key_col]),
            str(row["peptide"]),
            int(row["peptide_offset"]),
            str(row["allele"]),
            str(row.get("kind") or "pMHC_affinity"),
        )
        assert key not in indexed, f"Duplicate prediction key {key}"
        ctx = row.get("measurement_context")
        unit = ctx.get("unit") if isinstance(ctx, dict) else getattr(ctx, "unit", None)
        indexed[key] = {
            "score": round(float(row["score"]), 6),
            "value": round(float(row["value"]), 6),
            "affinity": round(float(row["affinity"]), 6),
            "percentile_rank": round(float(row["percentile_rank"]), 6),
            "method": str(row["prediction_method_name"]),
            "version": str(row["predictor_version"]),
            "unit": unit,
            "overlaps_target": bool(row["overlaps_target"]),
            "gene": str(row.get("gene") or ""),
        }
    return indexed


def test_b16_direct_embedded_and_reloaded_topiary_parity_and_invariance(
    tmp_path, monkeypatch
):
    """Direct Vaxrank, standalone Topiary predict_from_fragments, and reloaded --input-isovar
    agree row-for-row on B16 keyed rows, values, units, versions, and provenance; exporting
    --output-topiary-tsv preserves pre-ranking rows without altering ranking or --output-epitopes."""
    _patch_deterministic_predictor(monkeypatch)

    baseline_csv = tmp_path / "baseline.csv"
    baseline_epitopes = tmp_path / "baseline_epitopes.tsv"
    export_csv = tmp_path / "with_topiary.csv"
    export_epitopes = tmp_path / "with_topiary_epitopes.tsv"
    direct_topiary_tsv = tmp_path / "direct_topiary.tsv"
    rna_candidates_gz = tmp_path / "b16_candidates.json.gz"

    common_flags = [
        "--vcf", str(B16_VCF),
        "--bam", str(B16_BAM),
        "--genome", "GRCm38:102",
        "--mhc-predictor", "random",
        "--mhc-alleles", "H2-Kb,H2-Db",
        "--mhc-peptide-lengths", "8",
        "--rna-sample-id", "B16_F10",
        "--rna-source", "b16_combined_rna",
        "--max-protein-sequences-per-variant", "1",
        "--no-processing-aware-annotation",
    ]

    run_cli(
        common_flags
        + [
            "--output-csv", str(baseline_csv),
            "--output-epitopes", str(baseline_epitopes),
        ]
    )
    run_cli(
        common_flags
        + [
            "--output-csv", str(export_csv),
            "--output-epitopes", str(export_epitopes),
            "--output-topiary-tsv", str(direct_topiary_tsv),
            "--output-rna-candidates", str(rna_candidates_gz),
        ]
    )

    # Adding --output-topiary-tsv must not change vaccine ranking or design dataset.
    pd.testing.assert_frame_equal(pd.read_csv(baseline_csv), pd.read_csv(export_csv))
    pd.testing.assert_frame_equal(
        topiary.read_tsv(baseline_epitopes).df.drop(columns=["source"], errors="ignore"),
        topiary.read_tsv(export_epitopes).df.drop(columns=["source"], errors="ignore"),
    )

    # Read native pre-ranking Topiary TSV directly with topiary.read_tsv.
    direct_res = topiary.read_tsv(direct_topiary_tsv)
    direct_df = direct_res.df
    assert len(direct_df) == (230 if ISOVAR_2_39_3_PLUS else 168)
    assert direct_res.metadata.extra["prediction_stage"] == "pre_ranking_topiary"
    assert direct_res.metadata.extra["vaxrank_window_scope"] == "isovar_default"
    assert direct_res.metadata.extra["vaxrank_context_source"] == "isovar_default"
    assert set(direct_df["sample_name"]) == {"B16_F10"}
    assert set(direct_df["vaxrank_window_scope"]) == {"isovar_default"}
    assert set(direct_df["vaxrank_context_source"]) == {"isovar_default"}
    assert set(direct_df["overlaps_target"]) == {True, False}
    assert direct_df["n_rna_alt_fragments_supporting_protein_sequence"].notna().all()

    # Pre-ranking table retains rows that Vaxrank later filters out by score/threshold.
    assert (direct_df["affinity"] > 500.0).any()

    # Compare against standalone embedded Topiary predict_from_fragments on exact same Isovar output.
    genome = cached_release(102, "mouse")
    variants = varcode.load_vcf(str(B16_VCF), genome=genome)
    iso_results = run_isovar(variants=variants, alignment_file=str(B16_BAM))
    embedded_frags = fragments_from_isovar_results(iso_results)
    embedded_pred = _DeterministicVersionedPredictor(
        alleles=["H2-Kb", "H2-Db"], default_peptide_lengths=[8]
    )
    embedded_df = TopiaryPredictor(models=[embedded_pred]).predict_from_fragments(
        embedded_frags
    )
    assert len(embedded_df) == (230 if ISOVAR_2_39_3_PLUS else 168)
    assert _keyed_prediction_map(direct_df, key_col="gene") == _keyed_prediction_map(
        embedded_df, key_col="gene"
    )

    # Reload the exact saved RNACandidateSet via --input-isovar and compare pre-ranking Topiary TSV.
    envelope = tmp_path / "b16_envelope.json"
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
    reloaded_topiary_tsv = tmp_path / "reloaded_topiary.tsv.gz"
    reloaded_csv = tmp_path / "reloaded_ranked.csv"
    run_cli(
        [
            "--input-isovar", str(envelope),
            "--genome", "GRCm38:102",
            "--mhc-predictor", "random",
            "--mhc-alleles", "H2-Kb,H2-Db",
            "--mhc-peptide-lengths", "8",
            "--no-processing-aware-annotation",
            "--output-topiary-tsv", str(reloaded_topiary_tsv),
            "--output-csv", str(reloaded_csv),
        ]
    )
    reloaded_res = topiary.read_tsv(reloaded_topiary_tsv)
    reloaded_df = reloaded_res.df
    assert len(reloaded_df) == (230 if ISOVAR_2_39_3_PLUS else 168)
    assert set(reloaded_df["sample_name"]) == {"B16_F10"}
    assert set(reloaded_df["vaxrank_window_scope"]) == {"saved_input"}
    assert _keyed_prediction_map(direct_df, key_col="gene") == _keyed_prediction_map(
        reloaded_df, key_col="gene"
    )
    # Candidate set without tumor specificity stays held out of constructs even though
    # all 168 pre-ranking Topiary rows were exposed.
    assert pd.read_csv(reloaded_csv).empty


def test_b16_unlimited_hypotheses_reloaded_matches_standalone_topiary(
    tmp_path, monkeypatch
):
    """Unlimited retention (--max-protein-sequences-per-variant 0 -> 185 windows, 7,528 rows)
    reloaded via --input-isovar matches standalone Topiary fragments_from_isovar row-for-row."""
    _patch_deterministic_predictor(monkeypatch)

    rna_candidates_gz = tmp_path / "b16_all.json.gz"
    run_cli(
        [
            "--vcf", str(B16_VCF),
            "--bam", str(B16_BAM),
            "--genome", "GRCm38:102",
            "--mhc-predictor", "random",
            "--mhc-alleles", "H2-Kb,H2-Db",
            "--mhc-peptide-lengths", "8",
            "--rna-sample-id", "B16_F10",
            "--rna-source", "b16_combined_rna",
            "--max-protein-sequences-per-variant", "0",
            "--no-processing-aware-annotation",
            "--output-rna-candidates", str(rna_candidates_gz),
            "--output-csv", str(tmp_path / "direct_all.csv"),
        ]
    )

    envelope = tmp_path / "b16_all_envelope.json"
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
    reloaded_topiary_tsv = tmp_path / "reloaded_all_topiary.tsv"
    run_cli(
        [
            "--input-isovar", str(envelope),
            "--genome", "GRCm38:102",
            "--mhc-predictor", "random",
            "--mhc-alleles", "H2-Kb,H2-Db",
            "--mhc-peptide-lengths", "8",
            "--no-processing-aware-annotation",
            "--output-topiary-tsv", str(reloaded_topiary_tsv),
        ]
    )

    reloaded_df = topiary.read_tsv(reloaded_topiary_tsv).df
    standalone_frags = fragments_from_isovar(str(rna_candidates_gz), sample_name="B16_F10")
    standalone_pred = _DeterministicVersionedPredictor(
        alleles=["H2-Kb", "H2-Db"], default_peptide_lengths=[8]
    )
    standalone_df = TopiaryPredictor(models=[standalone_pred]).predict_from_fragments(
        standalone_frags
    )

    assert len(reloaded_df) == len(standalone_df) == (10548 if ISOVAR_2_39_3_PLUS else 7528)
    assert _keyed_prediction_map(
        reloaded_df, key_col="isovar_fragment_id"
    ) == _keyed_prediction_map(standalone_df, key_col="fragment_id")


def test_extra_vaccine_design_windows_and_flank_extension_are_explicit(
    tmp_path, monkeypatch
):
    """Widened vaccine context (--vaccine-peptide-length 31), reference-flank extension
    (min_flank_aa), and DNA-only fallback windows are explicitly labeled in pre-ranking rows."""
    _patch_deterministic_predictor(monkeypatch)

    widened_tsv = tmp_path / "widened_topiary.tsv"
    run_cli(
        [
            "--vcf", str(B16_VCF),
            "--bam", str(B16_BAM),
            "--genome", "GRCm38:102",
            "--mhc-predictor", "random",
            "--mhc-alleles", "H2-Kb,H2-Db",
            "--mhc-peptide-lengths", "8",
            "--vaccine-peptide-length", "31",
            "--rna-sample-id", "B16_WIDE",
            "--no-processing-aware-annotation",
            "--output-topiary-tsv", str(widened_tsv),
        ]
    )
    widened_res = topiary.read_tsv(widened_tsv)
    assert widened_res.metadata.extra["vaxrank_window_scope"] == "vaccine_design_extended"
    assert widened_res.metadata.extra["vaxrank_context_source"] == "vaccine_design_size"
    assert set(widened_res.df["vaxrank_window_scope"]) == {"vaccine_design_extended"}
    assert set(widened_res.df["vaxrank_context_source"]) == {"vaccine_design_size"}

    # DNA-only fallback stamps dna_fallback_window / dna_fallback.
    dna_tsv = tmp_path / "dna_only_topiary.csv"
    run_cli(
        [
            "--vcf", str(B16_VCF),
            "--genome", "GRCm38:102",
            "--reference-fallback", "always",
            "--mhc-predictor", "random",
            "--mhc-alleles", "H2-Kb",
            "--mhc-peptide-lengths", "8",
            "--no-processing-aware-annotation",
            "--output-topiary-tsv", str(dna_tsv),
        ]
    )
    dna_res = topiary.read_csv(dna_tsv)
    assert not dna_res.df.empty
    assert set(dna_res.df["vaxrank_window_scope"]) == {"dna_fallback_window"}
    assert set(dna_res.df["vaxrank_context_source"]) == {"dna_fallback"}

    # Truncated RNA fragment extended via min_flank_aa=12 stamps reference_flank_extension.
    genome = cached_release(102, "mouse")
    variant = None
    effect = None
    for candidate_var in varcode.load_vcf(str(B16_VCF), genome=genome):
        candidate_eff = candidate_var.effects().top_priority_effect()
        if (
            getattr(candidate_eff, "mutant_protein_sequence", None)
            and getattr(candidate_eff, "aa_mutation_start_offset", None) is not None
            and getattr(candidate_eff, "aa_mutation_end_offset", None) is not None
            and candidate_eff.aa_mutation_start_offset >= 12
        ):
            variant = candidate_var
            effect = candidate_eff
            break
    assert variant is not None and effect is not None
    mut_prot = effect.mutant_protein_sequence
    mut_start = effect.aa_mutation_start_offset
    mut_end = effect.aa_mutation_end_offset
    short_seq = mut_prot[mut_start - 4 : mut_end + 4]
    short_top = SimpleNamespace(
        gene_name=effect.gene_name,
        amino_acids=short_seq,
        mutation_start_idx=4,
        mutation_end_idx=4 + (mut_end - mut_start),
        num_supporting_reads=8,
        num_supporting_fragments=6,
        transcripts=[effect.transcript],
    )
    truncated_result = SimpleNamespace(
        variant=variant,
        predicted_effect=effect,
        passes_all_filters=True,
        top_protein_sequence=short_top,
        read_evidence=object(),
        num_total_reads=12,
        num_alt_reads=8,
        num_ref_reads=4,
        num_total_fragments=10,
        num_alt_fragments=6,
        num_ref_fragments=4,
        sv_rna_result=None,
    )
    extended_frag = build_protein_fragment_for_variant(truncated_result, min_flank_aa=12)
    assert extended_frag is not None
    assert extended_frag.sequence_source == "isovar_assembly_with_reference_flank"

    raw_frames: list[pd.DataFrame] = []
    pred = _DeterministicVersionedPredictor(alleles=["H2-Kb"], default_peptide_lengths=[8])
    run_vaxrank(
        isovar_results=[truncated_result],
        mhc_predictor=pred,
        min_flank_aa=12,
        sample_name="EXT_SAMPLE",
        raw_predictions_out=raw_frames,
    )
    ext_res = build_pre_ranking_topiary_result(raw_frames)
    assert not ext_res.df.empty
    assert set(ext_res.df["vaxrank_window_scope"]) == {"vaccine_design_extended"}
    assert set(ext_res.df["vaxrank_context_source"]) == {"reference_flank_extension"}
    assert set(ext_res.df["vaxrank_flank_extended"]) == {True}
    assert set(ext_res.df["sample_name"]) == {"EXT_SAMPLE"}


def test_batch_deduplication_preserves_distinct_isoforms_orfs_and_repeated_sequences():
    """Distinct isoforms, ORFs, intervals, and support sharing identical amino acids stay
    distinct in Topiary fragment prediction while unique peptides are scored only once."""
    shared_seq = "MKLSTVAAALLVLLGCQAKSIINFEKLAA"
    alt_seq = "MKLSTVAAALLVLLGCQAKSYFPEITHIA"
    admitted = TumorSpecificityAttestation(
        status="admitted",
        evidence_kind="somatic_variant",
        evidence_source="test",
        patient_specific=True,
        rationale_code="somatic",
    )

    isoform_a = VaccineAntigen(
        kind="mutation",
        amino_acids=shared_seq,
        origin=AntigenOrigin(
            variants=(VariantOrigin("SNV", contig="9", start=21971000, ref="G", alt="A"),),
            coding_references=(
                CodingReference(
                    kind="annotated",
                    source_transcript_id="ENST00000304494",
                    orf_id="ORF_ISO_A",
                ),
            ),
        ),
        targetable_mask=TargetableMask((AminoAcidInterval(10, 11),)),
        tumor_specificity=admitted,
        gene_name="CDKN2A",
        gene_id="ENSG00000147889",
        transcript_ids=("ENST00000304494",),
        source_identifier="chr9:g.21971000G>A",
    )
    # Same amino-acid sequence, distinct transcript/ORF/target interval.
    isoform_b = VaccineAntigen(
        kind="mutation",
        amino_acids=shared_seq,
        origin=AntigenOrigin(
            variants=(VariantOrigin("SNV", contig="9", start=21971000, ref="G", alt="A"),),
            coding_references=(
                CodingReference(
                    kind="extra_orf",
                    source_transcript_id="ENST00000361570",
                    orf_id="ORF_ISO_B",
                ),
            ),
        ),
        targetable_mask=TargetableMask((AminoAcidInterval(15, 16),)),
        tumor_specificity=admitted,
        gene_name="CDKN2A",
        gene_id="ENSG00000147889",
        transcript_ids=("ENST00000361570",),
        source_identifier="chr9:g.21971000G>A",
    )
    # Distinct reading frame sequence from the same variant.
    alt_frame = VaccineAntigen(
        kind="mutation",
        amino_acids=alt_seq,
        origin=AntigenOrigin(
            variants=(VariantOrigin("SNV", contig="9", start=21971000, ref="G", alt="A"),),
            coding_references=(
                CodingReference(
                    kind="annotated",
                    source_transcript_id="ENST00000579755",
                    orf_id="ORF_ALT_FRAME",
                ),
            ),
        ),
        targetable_mask=TargetableMask((AminoAcidInterval(10, 11),)),
        tumor_specificity=admitted,
        gene_name="CDKN2A",
        gene_id="ENSG00000147889",
        transcript_ids=("ENST00000579755",),
        source_identifier="chr9:g.21971000G>A",
    )

    class _SpyFragmentPredictor(TopiaryPredictor):
        def __init__(self, models):
            super().__init__(models=models)
            self.fragment_calls = 0
            self.named_seq_calls = 0

        def predict_from_fragments(self, fragments):
            self.fragment_calls += 1
            return super().predict_from_fragments(fragments)

        def predict_from_named_sequences(self, name_to_sequence_dict, *args, **kwargs):
            self.named_seq_calls += 1
            return super().predict_from_named_sequences(
                name_to_sequence_dict, *args, **kwargs
            )

    model = _DeterministicVersionedPredictor(
        alleles=["HLA-A*02:01"], default_peptide_lengths=[9]
    )
    predictor = _SpyFragmentPredictor(models=[model])
    raw_frames: list[pd.DataFrame] = []
    out_a, out_b, out_alt = predict_epitopes_batch(
        mhc_predictor=predictor,
        requests=[
            EpitopePredictionRequest(
                antigen=isoform_a, sample_name="S1", window_scope="isovar_default"
            ),
            EpitopePredictionRequest(
                antigen=isoform_b, sample_name="S1", window_scope="isovar_default"
            ),
            EpitopePredictionRequest(
                antigen=alt_frame, sample_name="S1", window_scope="isovar_default"
            ),
        ],
        epitope_config=EpitopeConfig(min_epitope_score=0.0, binding_affinity_cutoff=50000.0),
        raw_predictions_out=raw_frames,
    )

    assert predictor.fragment_calls == 1
    assert predictor.named_seq_calls == 0
    # Model was called ONCE on deduplicated unique peptides across all 3 fragments.
    assert len(model.predict_peptides_calls) == 1
    expected_unique_9mers = {
        seq[i : i + 9] for seq in (shared_seq, alt_seq) for i in range(len(seq) - 8)
    }
    assert set(model.predict_peptides_calls[0]) == expected_unique_9mers

    # Raw Topiary frame preserved all 3 distinct fragments, transcripts, ORFs, and intervals!
    raw_df = raw_frames[0]
    assert raw_df["fragment_id"].nunique() == 3
    assert set(raw_df["transcript_id"]) == {
        "ENST00000304494",
        "ENST00000361570",
        "ENST00000579755",
    }
    assert set(raw_df["orf_id"]) == {"ORF_ISO_A", "ORF_ISO_B", "ORF_ALT_FRAME"}
    assert set(raw_df["sample_name"]) == {"S1"}
    # Distinct target intervals on identical sequence yield distinct overlaps_target masks.
    ov_a = set(
        raw_df.loc[raw_df["orf_id"] == "ORF_ISO_A"]
        .loc[lambda d: d["overlaps_target"], "peptide_offset"]
    )
    ov_b = set(
        raw_df.loc[raw_df["orf_id"] == "ORF_ISO_B"]
        .loc[lambda d: d["overlaps_target"], "peptide_offset"]
    )
    assert ov_a != ov_b
    assert len(out_a) == len(out_b) == len(shared_seq) - 8
    assert len(out_alt) == len(alt_seq) - 8


def test_direct_dynll2_ncorf_exposed_in_topiary_export_and_matches_reload(
    tmp_path, monkeypatch
):
    """Bundled direct ncORFs (#1190) are exposed in --output-topiary-tsv with ORF identity
    and RNA support, matching reloaded --input-isovar predictions row-for-row."""
    _patch_deterministic_predictor(monkeypatch)
    genome = cached_release(93, "human")
    dynll2_variant = varcode.Variant("17", 58090944, "C", "T", genome=genome)
    compact_ncorf = _compact_colo829_dynll2_fixture()
    sample_id = compact_ncorf["sample_id"]
    direct_result = _make_direct_ncorf_isovar_result(
        dynll2_variant,
        nc_orf_result={
            "status": "assessed",
            "overlapping_models": len(compact_ncorf["models"]),
            "result": compact_ncorf,
        },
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

    direct_topiary_tsv = tmp_path / "dynll2_direct_topiary.tsv"
    rna_candidates_gz = tmp_path / "dynll2_candidates.json.gz"
    run_cli(
        [
            "--vcf", str(vcf_path),
            "--bam", str(bam_stub),
            "--genome", "GRCh38:93",
            "--mhc-predictor", "random",
            "--mhc-alleles", "HLA-A*02:01",
            "--mhc-peptide-lengths", "9",
            "--rna-sample-id", sample_id,
            "--rna-source", "SRR8615617",
            "--no-processing-aware-annotation",
            "--output-topiary-tsv", str(direct_topiary_tsv),
            "--output-rna-candidates", str(rna_candidates_gz),
        ]
    )

    direct_df = topiary.read_tsv(direct_topiary_tsv).df
    assert not direct_df.empty
    assert set(direct_df["sample_name"]) == {sample_id}
    assert "bundled_nc_orf" in set(direct_df["vaxrank_context_source"])
    assert direct_df["orf_id"].notna().any()
    assert direct_df["n_rna_alt_fragments_supporting_protein_sequence"].notna().any()

    # Reload via --input-isovar and compare ncORF rows keyed by (fragment_id, peptide, offset, allele).
    envelope = tmp_path / "dynll2_envelope.json"
    envelope.write_text(
        json.dumps(
            {
                "schema": ISOVAR_INPUT_SCHEMA,
                "scope": {
                    "patient_id": "COLO829",
                    "sample_id": sample_id,
                    "reference_assembly": "GRCh38",
                    "mhc_alleles": ["HLA-A*02:01"],
                },
                "result": str(rna_candidates_gz),
            }
        )
    )
    reloaded_topiary_tsv = tmp_path / "dynll2_reloaded_topiary.tsv"
    run_cli(
        [
            "--input-isovar", str(envelope),
            "--genome", "GRCh38:93",
            "--mhc-predictor", "random",
            "--mhc-alleles", "HLA-A*02:01",
            "--mhc-peptide-lengths", "9",
            "--no-processing-aware-annotation",
            "--output-topiary-tsv", str(reloaded_topiary_tsv),
        ]
    )
    reloaded_df = topiary.read_tsv(reloaded_topiary_tsv).df
    nc_direct = direct_df[direct_df["vaxrank_context_source"] == "bundled_nc_orf"]
    assert _keyed_prediction_map(nc_direct, key_col="fragment_id") == _keyed_prediction_map(
        reloaded_df, key_col="fragment_id"
    )


def test_output_topiary_tsv_validation_and_multi_sample_manifest(tmp_path, monkeypatch):
    """--output-topiary-tsv rejects legacy JSON replay, guards against input overwrite,
    and requires/expands {sample_id} for separate RNA samples."""
    _patch_deterministic_predictor(monkeypatch)

    dummy_json = tmp_path / "legacy.json"
    dummy_json.write_text("{}")
    with pytest.raises(ValueError, match="--output-topiary-tsv.*--input-json-file"):
        run_cli(
            [
                "--input-json-file", str(dummy_json),
                "--output-topiary-tsv", str(tmp_path / "out.tsv"),
            ]
        )

    # Guard against overwriting an input file.
    with pytest.raises(ValueError, match="must not overwrite input"):
        run_cli(
            [
                "--vcf", str(B16_VCF),
                "--genome", "GRCm38:102",
                "--reference-fallback", "always",
                "--mhc-predictor", "random",
                "--mhc-alleles", "H2-Kb",
                "--mhc-peptide-lengths", "8",
                "--output-topiary-tsv", str(B16_VCF),
            ]
        )

    # Multi-sample manifest enforces {sample_id} and writes per-sample pre-ranking TSVs.
    # Give each sample its own alignment path (isovar>=2.34.14 rejects reusing one BAM
    # across distinct samples).
    import shutil

    bam_paths = {}
    for sid in ("S_A", "S_B"):
        dst = tmp_path / f"{sid}.bam"
        shutil.copy2(B16_BAM, dst)
        bai_src = Path(f"{B16_BAM}.bai")
        if bai_src.exists():
            shutil.copy2(bai_src, Path(f"{dst}.bai"))
        bam_paths[sid] = dst

    manifest = tmp_path / "samples.tsv"
    manifest.write_text(
        f"sample_id\tlibrary_id\tpath\n"
        f"S_A\tL1\t{bam_paths['S_A']}\n"
        f"S_B\tL2\t{bam_paths['S_B']}\n"
    )
    with pytest.raises(ValueError, match=r"--output-topiary-tsv must include \{sample_id\}"):
        run_cli(
            [
                "--vcf", str(B16_VCF),
                "--sample-manifest", str(manifest),
                "--genome", "GRCm38:102",
                "--mhc-predictor", "random",
                "--mhc-alleles", "H2-Kb",
                "--mhc-peptide-lengths", "8",
                "--no-processing-aware-annotation",
                "--output-topiary-tsv", str(tmp_path / "missing_placeholder.tsv"),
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
            "--output-topiary-tsv", str(tmp_path / "topiary_{sample_id}.tsv"),
        ]
    )
    for sid in ("S_A", "S_B"):
        res = topiary.read_tsv(tmp_path / f"topiary_{sid}.tsv")
        assert len(res.df) == (115 if ISOVAR_2_39_3_PLUS else 84)
        assert set(res.df["sample_name"]) == {sid}
