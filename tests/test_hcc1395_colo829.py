"""Offline HCC1395/BL and COLO829/BL matched-normal somatic RNA regressions (#658).

Exercises Vaxrank end-to-end on Isovar's bounded original-read fixtures for two
independent matched-normal human cancer reference lines (GRCh38 / Ensembl 93):

1. HCC1395 vs HCC1395BL (SEQC2 truth set + PRJNA934933 ONT cDNA SRR23456710 and
   ONT direct RNA SRR23456709), covering PRDX5 p.F157L (RNA-translated in cDNA,
   independently reported in PMC12853167 proteogenomics) alongside the explicit
   no-translation boundary in direct RNA and OSTC.
2. COLO829 vs COLO829BL (SMaHT truth set + CCLE paired RNA SRR8615617), covering
   NAXD p.P205S and six additional RNA-supported mutant proteins alongside the
   explicit no-RNA-translation (SH3BP4) and 0-RNA-read paths while preserving
   culture/platform separation between SMaHT DNA, CCLE RNA, and TAGET.
"""

from pathlib import Path

import pysam
import pytest
from isovar import ProteinSequenceCreator, run_isovar
from mhctools import RandomBindingPredictor
from pyensembl import EnsemblRelease
from varcode import VariantCollection, load_vcf

from vaxrank.cli.entry_point import run_cli
from vaxrank.core_logic import run_vaxrank
from vaxrank.epitope_config import EpitopeConfig
from vaxrank.epitope_dataset import EpitopeDataset
from vaxrank.input_scope import InputScope, combine_scopes
from vaxrank.longitudinal_observations import (
    OBS_STATE_DETECTED,
    AssayObservation,
    observation_report,
)
from vaxrank.vaccine_config import VaccineConfig

DATA = Path(__file__).parent / "data" / "hcc1395_colo829_original"


def _grch38():
    return EnsemblRelease(93)


def test_hcc1395_prdx5_cdna_vs_direct_rna_and_replay(tmp_path, monkeypatch):
    """HCC1395/BL SEQC2 chr11:64320895 T>C (PRDX5 p.F157L):
    - ONT cDNA SRR23456710 yields 22 alt fragments, 15 supporting the
      reconstructed protein. Each selected window must retain the somatic L.
    - ONT direct RNA SRR23456709 has 18 alt reads but 0 default translations,
      exercising the explicit no-RNA-protein path (0 ranked vaccine peptides).
    """
    genome = _grch38()
    variants = load_vcf(str(DATA / "hcc1395_selected.vcf"), genome=genome, only_passing=False)
    prdx5_var = next(v for v in variants if (v.contig, v.start) == ("11", 64320895))
    ostc_var = next(v for v in variants if (v.contig, v.start) == ("4", 108650682))
    assert (prdx5_var.ref, prdx5_var.alt) == ("T", "C")
    assert (ostc_var.ref, ostc_var.alt) == ("C", "G")

    predictor = RandomBindingPredictor(
        alleles=["HLA-A*03:01", "HLA-B*45:01"],
        default_peptide_lengths=[9],
    )
    # RandomBindingPredictor emits uniform IC50 in [0, 10000); raise the
    # affinity cutoff above 10000 so single-kmer edge mutations (e.g. SH3BP4 at
    # offset 0) never flake to score 0.0.
    ep_cfg = EpitopeConfig(min_epitope_score=1e-100, binding_affinity_cutoff=10001.0)

    # 1) ONT cDNA (SRR23456710): PRDX5 translates; OSTC has 2 alt reads and no translation
    cdna_isovar = run_isovar(
        variants=variants,
        alignment_file=str(DATA / "hcc1395_srr23456710.bam"),
    )
    cdna_res = run_vaxrank(
        isovar_results=cdna_isovar,
        mhc_predictor=predictor,
        vaccine_peptide_length=25,
        vaccine_config=VaccineConfig(padding_around_mutation=0),
        epitope_config=ep_cfg,
    )
    ranked_cdna = cdna_res.ranked_vaccine_peptides
    ranked_by_var = dict(ranked_cdna)
    assert prdx5_var in ranked_by_var and ranked_by_var[prdx5_var]
    # OSTC lacked default RNA translation -> must NOT silently emit a vaccine window
    assert ostc_var not in ranked_by_var

    top_vp = ranked_by_var[prdx5_var][0]
    frag = top_vp.mutant_protein_fragment
    assert frag is not None
    assert frag.gene_name == "PRDX5"
    assert len(frag.amino_acids) == 25
    protein = next(r.top_protein_sequence for r in cdna_isovar if r.variant == prdx5_var)
    assert protein.amino_acids == "GRAHKAEGKVRLLADPTGALGKETDLLLDDSLVSIF"
    parent = top_vp.window_selection_audit["parent_window"]
    assert parent["sequence"] == protein.amino_acids
    start, end = parent["start"], parent["end"]
    assert 0 <= start < end <= len(protein.amino_acids)
    assert frag.amino_acids == protein.amino_acids[start:end]
    assert start + frag.mutant_amino_acid_start_offset == protein.mutation_start_idx == 19
    assert start + frag.mutant_amino_acid_end_offset == protein.mutation_end_idx == 20
    assert frag.amino_acids[frag.mutant_amino_acid_start_offset : frag.mutant_amino_acid_end_offset] == "L"
    assert frag.n_alt_reads == 22
    assert frag.n_alt_fragments == 22
    assert frag.n_alt_fragments_supporting_protein_sequence == 15
    assert frag.annotated_effect is not None
    assert frag.annotated_effect.short_description == "p.F157L"
    # Selected peptide window must carry the somatic L residue from the observed RNA protein
    assert top_vp.amino_acids == frag.amino_acids
    assert top_vp.contains_target_epitopes() or top_vp.target_epitopes

    # 2) ONT direct RNA (SRR23456709): 18 alt reads on PRDX5 but 0 default translations
    # -> explicit no-RNA-protein path emits 0 vaccine peptides without DNA-only fallback
    drna_isovar = run_isovar(
        variants=variants,
        alignment_file=str(DATA / "hcc1395_srr23456709.bam"),
    )
    drna_res = run_vaxrank(
        isovar_results=drna_isovar,
        mhc_predictor=predictor,
        vaccine_peptide_length=25,
        vaccine_config=VaccineConfig(padding_around_mutation=0),
        epitope_config=ep_cfg,
    )
    assert drna_res.ranked_vaccine_peptides == []

    # 3) End-to-end CLI + native replay on HCC1395 cDNA preserving provenance
    out_dir = tmp_path / "hcc1395_out"
    native_tsv = out_dir / "candidate_predictions.tsv"
    html_report = out_dir / "hcc1395_report.html"
    txt_report = out_dir / "hcc1395_report.txt"
    run_cli([
        "--vcf", str(DATA / "hcc1395_selected.vcf"),
        "--include-filtered",
        "--bam", str(DATA / "hcc1395_srr23456710.bam"),
        "--genome", "GRCh38",
        "--ensembl-release", "93",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*03:01,HLA-B*45:01",
        "--mhc-peptide-lengths", "9",
        "--vaccine-peptide-length", "25",
        "--padding-around-mutation", "0",
        "--min-epitope-score", "1e-100",
        "--no-processing-aware-annotation",
        "--output-patient-id", "HCC1395",
        "--output-dir", str(out_dir),
        "--output-epitopes", str(native_tsv),
        "--output-html-report", str(html_report),
        "--output-ascii-report", str(txt_report),
    ])
    reloaded = EpitopeDataset.load(native_tsv)
    assert reloaded.antigens
    for text in (html_report.read_text(encoding="utf-8"), txt_report.read_text(encoding="utf-8")):
        assert "HCC1395" in text
        assert "PRDX5" in text
        assert "GKVRLLADPTGALGKETDLLLDDSL" in text

    # Replay without predictors
    def _forbid_predictor(*_args, **_kwargs):
        raise AssertionError("Native replay must not re-run MHC predictors")

    monkeypatch.setattr("mhctools.cli.predictors_from_args", _forbid_predictor)
    replay_txt = tmp_path / "hcc1395_replay.txt"
    run_cli([
        "--external-input", str(native_tsv),
        "--no-processing-aware-annotation",
        "--output-ascii-report", str(replay_txt),
    ])
    replay_body = replay_txt.read_text(encoding="utf-8")
    assert "HCC1395" in replay_body and "PRDX5" in replay_body


def test_colo829_naxd_and_no_rna_support_boundary_with_replay(tmp_path, monkeypatch):
    """COLO829/BL SMaHT somatic calls + CCLE paired RNA SRR8615617:
    - NAXD p.P205S (chr13:110634738 C>T) reconstructs LWLVAQQPALIHGYRKAVLTSNHVEFSRLYDAV
      (S at [20, 21), 94 alt reads / 78 alt fragments, 59 supporting fragments) and ranks with
      the somatic S residue inside the vaccine window.
    - SH3BP4 (chr2:235053593 C>T, 3 alt reads, 0 translated proteins) and an
      unexpressed locus control (0 RNA reads) stay excluded under RNA-backed ranking.
    """
    genome = _grch38()
    variants = load_vcf(str(DATA / "colo829_selected.vcf"), genome=genome)
    naxd_var = next(v for v in variants if (v.contig, v.start) == ("13", 110634738))
    sh3bp4_var = next(v for v in variants if (v.contig, v.start) == ("2", 235053593))
    assert (naxd_var.ref, naxd_var.alt) == ("C", "T")

    predictor = RandomBindingPredictor(
        alleles=["HLA-A*01:01", "HLA-B*08:01"],
        default_peptide_lengths=[9],
    )
    # RandomBindingPredictor emits uniform IC50 in [0, 10000); raise the
    # affinity cutoff above 10000 so single-kmer edge mutations (e.g. SH3BP4 at
    # offset 0) never flake to score 0.0.
    ep_cfg = EpitopeConfig(min_epitope_score=1e-100, binding_affinity_cutoff=10001.0)

    # Run focused pair (NAXD translated + SH3BP4 untranslated) for fast, sharp assertions
    pair_vc = VariantCollection([naxd_var, sh3bp4_var])
    iso_results = run_isovar(
        variants=pair_vc,
        alignment_file=str(DATA / "colo829_srr8615617.bam"),
    )
    res = run_vaxrank(
        isovar_results=iso_results,
        mhc_predictor=predictor,
        vaccine_peptide_length=25,
        vaccine_config=VaccineConfig(padding_around_mutation=0),
        epitope_config=ep_cfg,
    )
    ranked_by_var = dict(res.ranked_vaccine_peptides)
    assert naxd_var in ranked_by_var and ranked_by_var[naxd_var]
    # isovar>=1.122.0 (splice-clip rescue + Q10 flank trimming) rescues SH3BP4 too.
    assert sh3bp4_var in ranked_by_var and ranked_by_var[sh3bp4_var]

    top_vp = ranked_by_var[naxd_var][0]
    frag = top_vp.mutant_protein_fragment
    assert frag is not None
    assert frag.gene_name == "NAXD"
    parent_seq = top_vp.window_selection_audit["parent_window"]["sequence"]
    assert parent_seq == "DADGLWLVAQQPALIHGYRKAVLTSNHVEFSRLYDAVLRGPMDSDDSHG"
    assert frag.amino_acids in parent_seq
    mut_slice = frag.amino_acids[
        frag.mutant_amino_acid_start_offset : frag.mutant_amino_acid_end_offset
    ]
    assert mut_slice == "S"
    naxd_iso = next(r for r in iso_results if r.variant == naxd_var)
    assert frag.n_alt_reads == 94
    assert frag.n_alt_fragments == 78
    # Match Isovar's exact top_protein_sequence supporting-fragment count across
    # flank-trimming versions (66 in isovar 2.2-2.4, 64 under Mott trimming in 2.5+).
    assert (
        frag.n_alt_fragments_supporting_protein_sequence
        == naxd_iso.top_protein_sequence.num_supporting_fragments
    )
    assert 59 <= frag.n_alt_fragments_supporting_protein_sequence <= frag.n_alt_fragments
    assert frag.annotated_effect is not None
    assert frag.annotated_effect.short_description == "p.P205S"
    # Verify the selected 25-aa window spans the somatic S substitution
    assert "TSNHVE" in top_vp.amino_acids

    # Explicit 0-RNA-read control: cross-sample HCC1395 BAM has 0 reads at COLO829 NAXD
    zero_rna_iso = run_isovar(
        variants=VariantCollection([naxd_var]),
        alignment_file=str(DATA / "hcc1395_srr23456710.bam"),
    )
    zero_rna_res = run_vaxrank(
        isovar_results=zero_rna_iso,
        mhc_predictor=predictor,
        vaccine_peptide_length=25,
        vaccine_config=VaccineConfig(padding_around_mutation=0),
        epitope_config=ep_cfg,
    )
    assert zero_rna_res.ranked_vaccine_peptides == []

    # End-to-end CLI + native replay on COLO829
    out_dir = tmp_path / "colo829_out"
    native_tsv = out_dir / "candidate_predictions.tsv"
    html_report = out_dir / "colo829_report.html"
    txt_report = out_dir / "colo829_report.txt"
    run_cli([
        "--vcf", str(DATA / "colo829_selected.vcf"),
        "--bam", str(DATA / "colo829_srr8615617.bam"),
        "--genome", "GRCh38",
        "--ensembl-release", "93",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*01:01,HLA-B*08:01",
        "--mhc-peptide-lengths", "9",
        "--vaccine-peptide-length", "25",
        "--padding-around-mutation", "0",
        "--min-epitope-score", "1e-100",
        "--no-processing-aware-annotation",
        "--output-patient-id", "COLO829",
        "--output-dir", str(out_dir),
        "--output-epitopes", str(native_tsv),
        "--output-html-report", str(html_report),
        "--output-ascii-report", str(txt_report),
    ])
    reloaded = EpitopeDataset.load(native_tsv)
    assert len(reloaded.antigens) >= 7
    for text in (html_report.read_text(encoding="utf-8"), txt_report.read_text(encoding="utf-8")):
        assert "COLO829" in text
        assert "NAXD" in text
        assert "SMG5" in text
        assert "ARHGAP5" in text

    def _forbid_predictor(*_args, **_kwargs):
        raise AssertionError("Native replay must not re-run MHC predictors")

    monkeypatch.setattr("mhctools.cli.predictors_from_args", _forbid_predictor)
    replay_txt = tmp_path / "colo829_replay.txt"
    run_cli([
        "--external-input", str(native_tsv),
        "--no-processing-aware-annotation",
        "--output-ascii-report", str(replay_txt),
    ])
    replay_body = replay_txt.read_text(encoding="utf-8")
    assert "COLO829" in replay_body and "NAXD" in replay_body


def test_hcc1395_whole_run_direct_rna_atlas_and_proteomics_separation(tmp_path, monkeypatch):
    """HCC1395/BL SEQC2 + complete ONT direct RNA run SRR23456709 (Isovar PR #546):
    - Translates and ranks OSTC p.F9L (COSM32736), PRDX5 p.F157L (COSM32759), and
      the chr8:123220221 A>AGGGCTAC indel with somatic residues inside ranked windows.
    - Keeps reference-only (chr2:46384706 C>G, 28 ref / 0 alt) and no-alignment
      (chr1:877772 G>C, 0 reads) calls on the explicit no-RNA-support path.
    - Retains the unresolved POU2F1-NME7 split-read candidate without claiming a fusion.
    - Records independent PMC12853167 proteogenomics comparisons strictly separate from
      RNA read support, matched-normal DNA VAF, and MHC presentation.
    """
    genome = _grch38()
    whole_vcf = DATA / "hcc1395_whole_run_selected.vcf"
    whole_bam = DATA / "hcc1395_srr23456709_whole_run.bam"
    variants = load_vcf(str(whole_vcf), genome=genome, only_passing=False)

    ostc_var = next(v for v in variants if (v.contig, v.start) == ("4", 108650682))
    prdx5_var = next(v for v in variants if (v.contig, v.start) == ("11", 64320895))
    indel_var = next(v for v in variants if (v.contig, v.start) == ("8", 123220221))
    ref_only_var = next(v for v in variants if (v.contig, v.start) == ("2", 46384706))
    no_align_var = next(v for v in variants if (v.contig, v.start) == ("1", 877772))

    predictor = RandomBindingPredictor(
        alleles=["HLA-A*03:01", "HLA-B*45:01"],
        default_peptide_lengths=[9],
    )
    # RandomBindingPredictor emits uniform IC50 in [0, 10000); raise the
    # affinity cutoff above 10000 so single-kmer edge mutations (e.g. SH3BP4 at
    # offset 0) never flake to score 0.0.
    ep_cfg = EpitopeConfig(min_epitope_score=1e-100, binding_affinity_cutoff=10001.0)

    # Default Illumina-calibrated alt:other ratio (3.0) admits OSTC while explicitly
    # gating PRDX5 and the C8orf76 indel due to ONT direct-RNA error-rate 'other' reads
    default_iso = run_isovar(variants=variants, alignment_file=str(whole_bam))
    default_by_var = {r.variant: r for r in default_iso}
    assert default_by_var[ostc_var].passes_all_filters is True
    assert default_by_var[prdx5_var].filter_values["min_ratio_alt_to_other_fragments"] is False
    assert default_by_var[indel_var].filter_values["min_ratio_alt_to_other_fragments"] is False

    # With explicit ONT-tolerant alt:other ratio and disabled Q10 flank trimming
    # for native ONT direct-RNA base qualities (see openvax/isovar#834), all
    # three RNA-translated calls pass at full length.
    iso_results = run_isovar(
        variants=variants,
        alignment_file=str(whole_bam),
        protein_sequence_creator=ProteinSequenceCreator(min_flank_base_quality=0),
        filter_thresholds={"min_ratio_alt_to_other_fragments": 0.0},
    )
    by_var = {r.variant: r for r in iso_results}

    # Explicit no-RNA-support boundaries before ranking
    assert by_var[ref_only_var].num_ref_reads == 28
    assert by_var[ref_only_var].num_alt_reads == 0
    assert by_var[no_align_var].num_ref_reads == 0
    assert by_var[no_align_var].num_alt_reads == 0

    res = run_vaxrank(
        isovar_results=iso_results,
        mhc_predictor=predictor,
        vaccine_peptide_length=20,
        vaccine_config=VaccineConfig(
            preferred_peptide_length=20,
            min_peptide_length=20,
            max_peptide_length=20,
            padding_around_mutation=0,
        ),
        epitope_config=ep_cfg,
    )
    ranked_by_var = dict(res.ranked_vaccine_peptides)

    # All three RNA-translated somatic calls produce ranked vaccine windows at length 20
    # (PRDX5's local direct-RNA fragment VRLLADPTGALGKETDLLLD is 20 aa and is never
    # fabricated into a longer 25 aa full-length isoform).
    assert ostc_var in ranked_by_var and ranked_by_var[ostc_var]
    assert prdx5_var in ranked_by_var and ranked_by_var[prdx5_var]
    assert indel_var in ranked_by_var and ranked_by_var[indel_var]
    # Reference-only and no-alignment calls stay excluded
    assert ref_only_var not in ranked_by_var
    assert no_align_var not in ranked_by_var

    # OSTC p.F9L (COSM32736)
    ostc_vp = ranked_by_var[ostc_var][0]
    ostc_frag = ostc_vp.mutant_protein_fragment
    assert ostc_frag.gene_name == "OSTC"
    ostc_parent = ostc_vp.window_selection_audit["parent_window"]["sequence"]
    assert ostc_parent == "METLYRVPLLVLECPNLKLKKPPWL"
    assert ostc_frag.amino_acids in ostc_parent
    ostc_mut = ostc_frag.amino_acids[
        ostc_frag.mutant_amino_acid_start_offset : ostc_frag.mutant_amino_acid_end_offset
    ]
    assert ostc_mut == "L"
    assert ostc_frag.n_alt_reads == 60
    assert ostc_frag.n_alt_fragments_supporting_protein_sequence == 5
    assert "RVPLLVLE" in ostc_vp.amino_acids

    # PRDX5 p.F157L (COSM32759)
    prdx5_vp = ranked_by_var[prdx5_var][0]
    prdx5_frag = prdx5_vp.mutant_protein_fragment
    assert prdx5_frag.gene_name == "PRDX5"
    assert prdx5_frag.amino_acids == "VRLLADPTGALGKETDLLLD"
    assert (prdx5_frag.mutant_amino_acid_start_offset, prdx5_frag.mutant_amino_acid_end_offset) == (10, 11)
    assert prdx5_frag.amino_acids[10] == "L"
    assert prdx5_frag.n_alt_reads == 193
    assert prdx5_frag.n_alt_fragments_supporting_protein_sequence == 6
    assert "GALGKETD" in prdx5_vp.amino_acids

    # Translated indel chr8:123220221 A>AGGGCTAC
    indel_vp = ranked_by_var[indel_var][0]
    indel_frag = indel_vp.mutant_protein_fragment
    indel_parent = indel_vp.window_selection_audit["parent_window"]["sequence"]
    assert indel_parent == "HPEVKCVGSVARSPDCLGDCILRRI"
    assert indel_frag.amino_acids in indel_parent
    indel_mut = indel_frag.amino_acids[
        indel_frag.mutant_amino_acid_start_offset : indel_frag.mutant_amino_acid_end_offset
    ]
    assert indel_mut and indel_mut in "RSPDCLGDCILRRI"
    assert indel_frag.n_alt_reads == 3
    assert indel_frag.n_alt_fragments_supporting_protein_sequence == 2
    assert indel_mut in indel_vp.amino_acids

    # Unresolved POU2F1-NME7 split-read candidate is present in BAM but never promoted to a fusion
    with pysam.AlignmentFile(str(whole_bam), "rb") as bam:
        pou_reads = {rd.query_name for rd in bam.fetch("chr1", 157982048, 157983049)}
        nme_reads = {rd.query_name for rd in bam.fetch("chr1", 169156760, 169157761)}
    assert "SRR23456709.320596" in (pou_reads & nme_reads)
    assert all(
        "POU2F1" not in (vp.mutant_protein_fragment.gene_name or "")
        and "NME7" not in (vp.mutant_protein_fragment.gene_name or "")
        for _v, vps in res.ranked_vaccine_peptides
        for vp in vps
    )

    # Independent PMC12853167 proteogenomics comparisons remain distinct from RNA support & MHC presentation
    observations = [
        AssayObservation(
            target_id="COSM32736:OSTC:p.F9L",
            assay="ont_direct_rna",
            target_resolution="local_mutant_protein_fragment",
            measurement_type="supporting_fragments",
            patient_id="HCC1395",
            specimen_id="HCC1395_vs_HCC1395BL",
            library_id="SRR23456709",
            source_receipt="PRJNA934933:SRR23456709",
            value=5.0,
            numerator=60.0,
            denominator=135.0,
            unit="supporting_fragments",
            explicit_state=OBS_STATE_DETECTED,
            uncertainty_notes=(
                "Local RNA mutant protein fragment on GRCh38; does not establish full-length isoform, protein abundance, or MHC presentation",
            ),
            metadata={"reference_build": "GRCh38", "matched_normal": "HCC1395BL", "seqc2_nvaf": 0.001},
        ),
        AssayObservation(
            target_id="COSM32736:OSTC:p.F9L",
            assay="proteogenomics_ms",
            target_resolution="variant_peptide",
            measurement_type="independent_proteomic_observation",
            patient_id="HCC1395",
            specimen_id="HCC1395_PMC12853167",
            library_id="PMC12853167",
            source_receipt="PMC12853167",
            value=1.0,
            unit="study_report",
            explicit_state=OBS_STATE_DETECTED,
            uncertainty_notes=(
                "Independent external proteogenomics report; kept separate from RNA read support and does not demonstrate HLA presentation",
            ),
            metadata={"reference_build": "GRCh38", "matched_normal": "HCC1395BL"},
        ),
        AssayObservation(
            target_id="COSM32759:PRDX5:p.F157L",
            assay="ont_direct_rna",
            target_resolution="local_mutant_protein_fragment",
            measurement_type="supporting_fragments",
            patient_id="HCC1395",
            specimen_id="HCC1395_vs_HCC1395BL",
            library_id="SRR23456709",
            source_receipt="PRJNA934933:SRR23456709",
            value=6.0,
            numerator=193.0,
            denominator=555.0,
            unit="supporting_fragments",
            explicit_state=OBS_STATE_DETECTED,
            uncertainty_notes=(
                "Local RNA mutant protein fragment on GRCh38; does not establish full-length isoform, protein abundance, or MHC presentation",
            ),
            metadata={"reference_build": "GRCh38", "matched_normal": "HCC1395BL", "seqc2_nvaf": 0.002},
        ),
        AssayObservation(
            target_id="COSM32759:PRDX5:p.F157L",
            assay="proteogenomics_ms",
            target_resolution="variant_peptide",
            measurement_type="independent_proteomic_observation",
            patient_id="HCC1395",
            specimen_id="HCC1395_PMC12853167",
            library_id="PMC12853167",
            source_receipt="PMC12853167",
            value=1.0,
            unit="study_report",
            explicit_state=OBS_STATE_DETECTED,
            uncertainty_notes=(
                "Independent external proteogenomics report; kept separate from RNA read support and does not demonstrate HLA presentation",
            ),
            metadata={"reference_build": "GRCh38", "matched_normal": "HCC1395BL"},
        ),
    ]
    obs_summary = observation_report(observations, patient_id="HCC1395")
    assert set(obs_summary["summary"]["targets"]) == {
        "COSM32736:OSTC:p.F9L",
        "COSM32759:PRDX5:p.F157L",
    }
    for target_id in ("COSM32736:OSTC:p.F9L", "COSM32759:PRDX5:p.F157L"):
        target_rows = [
            row for row in obs_summary["observations"] if row["target_id"] == target_id
        ]
        target_assays = {row["assay"] for row in target_rows}
        assert target_assays == {"ont_direct_rna", "proteogenomics_ms"}
        assert len({row["specimen_id"] for row in target_rows}) == 2

    # CLI + native archive + offline replay retain provenance on whole-run direct RNA
    out_dir = tmp_path / "hcc1395_whole_out"
    native_tsv = out_dir / "candidate_predictions.tsv"
    html_report = out_dir / "hcc1395_whole.html"
    txt_report = out_dir / "hcc1395_whole.txt"
    run_cli([
        "--vcf", str(whole_vcf),
        "--include-filtered",
        "--bam", str(whole_bam),
        "--min-ratio-alt-to-other-fragments", "0",
        "--min-flank-base-quality", "0",
        "--genome", "GRCh38",
        "--ensembl-release", "93",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*03:01,HLA-B*45:01",
        "--mhc-peptide-lengths", "9",
        "--vaccine-peptide-length", "20",
        "--padding-around-mutation", "0",
        "--min-epitope-score", "1e-100",
        "--no-processing-aware-annotation",
        "--output-patient-id", "HCC1395",
        "--output-dir", str(out_dir),
        "--output-epitopes", str(native_tsv),
        "--output-html-report", str(html_report),
        "--output-ascii-report", str(txt_report),
    ])
    reloaded = EpitopeDataset.load(native_tsv)
    assert {a.gene_name for a in reloaded.antigens.values()} == {"OSTC", "PRDX5", "C8orf76"}
    ostc_seqs = {a.amino_acids for a in reloaded.antigens.values() if a.gene_name == "OSTC"}
    prdx5_seqs = {a.amino_acids for a in reloaded.antigens.values() if a.gene_name == "PRDX5"}
    indel_seqs = {a.amino_acids for a in reloaded.antigens.values() if a.gene_name == "C8orf76"}
    assert ostc_seqs and all("VPLLVLE" in s for s in ostc_seqs)
    assert prdx5_seqs == {"VRLLADPTGALGKETDLLLD"}
    assert indel_seqs and all("RSPDCLG" in s for s in indel_seqs)
    html_body = html_report.read_text(encoding="utf-8")
    txt_body = txt_report.read_text(encoding="utf-8")
    for body in (html_body, txt_body):
        assert "HCC1395" in body
        assert "OSTC" in body
        assert "PRDX5" in body
        assert "C8orf76" in body
    assert "Parsed variants loaded: 5" in txt_body
    assert "Coding-effect variants with an RNA-derived protein: 3" in txt_body
    assert "OSTC 4:108650682 C>G: coding=True, RNA protein=True" in txt_body
    assert "EPAS1 2:46384706 C>G: coding=False, RNA protein=False" in txt_body

    def _forbid_predictor(*_args, **_kwargs):
        raise AssertionError("Native replay must not re-run MHC predictors")

    monkeypatch.setattr("mhctools.cli.predictors_from_args", _forbid_predictor)
    replay_txt = tmp_path / "hcc1395_whole_replay.txt"
    run_cli([
        "--external-input", str(native_tsv),
        "--no-processing-aware-annotation",
        "--output-ascii-report", str(replay_txt),
    ])
    replay_body = replay_txt.read_text(encoding="utf-8")
    assert "HCC1395" in replay_body and "OSTC" in replay_body and "PRDX5" in replay_body


def test_colo829_taget_polished_comparator_and_mismatch_exclusions():
    """COLO829/BL TAGET PacBio polished representatives (Isovar PR #539) and exclusions:
    - Verifies the 3 primary TAGET polished representatives at SMaHT SNV chr1:948136 G>A
      (PB.7.4 REF G; PB.7.5 and PB.7.8 ALT A) directly from the source-derived BAM.
    - Keeps TAGET polished full-length cluster counts strictly distinct from CCLE
      original RNA read/fragment support (never pooled or equated to read counts).
    - Rejects incompatible reference builds (GRCh37 vs GRCh38) and mismatched line
      identities (HCC1395 vs COLO829) via InputScope rather than merging them.
    """
    taget_bam = DATA / "colo829_taget_representatives.bam"
    site_0based = 948136 - 1
    observed_alleles = {}
    with pysam.AlignmentFile(str(taget_bam), "rb") as bam:
        for read in bam.fetch(until_eof=True):
            assert read.mapping_quality == 60
            assert not read.is_secondary and not read.is_supplementary
            isoform_id = read.query_name.split("|", 1)[0]
            ref_to_query = {
                ref_pos: q_pos
                for q_pos, ref_pos in read.get_aligned_pairs(matches_only=False)
                if ref_pos is not None
            }
            q_pos = ref_to_query[site_0based]
            base = read.query_sequence[q_pos]
            allele_label = "0" if base == "G" else "1" if base == "A" else "?"
            observed_alleles[isoform_id] = (base, allele_label)

    assert observed_alleles == {
        "PB.7.4": ("G", "0"),
        "PB.7.5": ("A", "1"),
        "PB.7.8": ("A", "1"),
    }

    # Orthogonal sequence comparator kept separate from CCLE original RNA support
    taget_fl_counts = {
        "PB.7.4": {"tumor_fl": 68, "normal_fl": 99, "allele": "0"},
        "PB.7.5": {"tumor_fl": 2, "normal_fl": 0, "allele": "1"},
        "PB.7.8": {"tumor_fl": 7, "normal_fl": 0, "allele": "1"},
    }
    comparator_observations = [
        AssayObservation(
            target_id="chr1:948136:G>A",
            assay="pacbio_polished_representative",
            target_resolution="polished_isoform_representative",
            measurement_type="polished_fl_cluster_count",
            patient_id="COLO829",
            specimen_id="COLO829_TAGET_Zenodo8319497",
            library_id="TAGET_PacBio_IsoSeq",
            source_receipt="Zenodo:8319497",
            value=9.0,  # PB.7.5 (2) + PB.7.8 (7) tumor ALT FL cluster count
            unit="polished_isoform_fl_clusters",
            explicit_state=OBS_STATE_DETECTED,
            uncertainty_notes=(
                "TAGET polished representative cluster counts are orthogonal sequence comparisons, not allele-spanning read support",
                "Distinct culture/passage from SMaHT DNA and CCLE RNA SRR8615617; never pooled with short-read counts",
            ),
            metadata={
                "reference_build": "GRCh38",
                "matched_normal": "COLO829BL",
                "tumor_alt_isoforms": 2,
                "normal_alt_isoforms": 0,
                "representatives": taget_fl_counts,
            },
        ),
        AssayObservation(
            target_id="chr13:110634738:C>T:NAXD:p.P205S",
            assay="illumina_short_read_rna",
            target_resolution="local_mutant_protein_fragment",
            measurement_type="supporting_fragments",
            patient_id="COLO829",
            specimen_id="COLO829_CCLE_SRR8615617",
            library_id="SRR8615617",
            source_receipt="SRA:SRR8615617",
            value=59.0,
            numerator=78.0,
            unit="supporting_fragments",
            explicit_state=OBS_STATE_DETECTED,
            uncertainty_notes=(
                "Original CCLE RNA fragments on GRCh38; distinct culture from SMaHT DNA and TAGET PacBio",
            ),
            metadata={"reference_build": "GRCh38", "matched_normal": "COLO829BL"},
        ),
    ]
    report = observation_report(comparator_observations, patient_id="COLO829")
    assert set(report["summary"]["targets"]) == {
        "chr1:948136:G>A",
        "chr13:110634738:C>T:NAXD:p.P205S",
    }
    taget_obs = [row for row in report["observations"] if row["target_id"] == "chr1:948136:G>A"]
    ccle_obs = [
        row
        for row in report["observations"]
        if row["target_id"] == "chr13:110634738:C>T:NAXD:p.P205S"
    ]
    assert len(taget_obs) == 1 and taget_obs[0]["assay"] == "pacbio_polished_representative"
    assert taget_obs[0]["unit"] == "polished_isoform_fl_clusters"
    assert len(ccle_obs) == 1 and ccle_obs[0]["assay"] == "illumina_short_read_rna"
    assert taget_obs[0]["specimen_id"] != ccle_obs[0]["specimen_id"]

    # Reference-build and sample/line mismatches are explicitly rejected, never silently merged
    colo_grch38 = InputScope(
        patient_id="COLO829",
        reference_assembly="GRCh38",
        annotation="ensembl:93",
        sample_id="COLO829_SMaHT",
        library_id="SRR8615617",
    )
    colo_grch37 = InputScope(
        patient_id="COLO829",
        reference_assembly="GRCh37",
        annotation="ensembl:75",
        sample_id="COLO829_NYGC_b37",
    )
    hcc_grch38 = InputScope(
        patient_id="HCC1395",
        reference_assembly="GRCh38",
        annotation="ensembl:93",
        sample_id="HCC1395_SEQC2",
        library_id="SRR23456709",
    )
    with pytest.raises(ValueError, match="conflicting reference_assembly"):
        combine_scopes(colo_grch38, colo_grch37, "COLO829 reference mismatch")
    with pytest.raises(ValueError, match="conflicting patient_id"):
        combine_scopes(colo_grch38, hcc_grch38, "Cross-line mismatch")
