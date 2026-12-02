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

from isovar import run_isovar
from mhctools import RandomBindingPredictor
from pyensembl import EnsemblRelease
from varcode import VariantCollection, load_vcf

from vaxrank.cli.entry_point import run_cli
from vaxrank.core_logic import run_vaxrank
from vaxrank.epitope_config import EpitopeConfig
from vaxrank.epitope_dataset import EpitopeDataset
from vaxrank.vaccine_config import VaccineConfig

DATA = Path(__file__).parent / "data" / "hcc1395_colo829_original"


def _grch38():
    return EnsemblRelease(93)


def test_hcc1395_prdx5_cdna_vs_direct_rna_and_replay(tmp_path, monkeypatch):
    """HCC1395/BL SEQC2 chr11:64320895 T>C (PRDX5 p.F157L):
    - ONT cDNA SRR23456710 reconstructs local mutant protein GKVRLLADPTGALGKETDLLLDDSL
      (L at [12, 13), 22 alt reads / 22 alt fragments, 6 supporting fragments) and produces ranked peptide windows
      containing the somatic L substitution.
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
    ep_cfg = EpitopeConfig(min_epitope_score=1e-100)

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
    assert frag.amino_acids == "GKVRLLADPTGALGKETDLLLDDSL"
    assert (frag.mutant_amino_acid_start_offset, frag.mutant_amino_acid_end_offset) == (12, 13)
    assert frag.amino_acids[12] == "L"
    assert frag.n_alt_reads == 22
    assert frag.n_alt_fragments == 22
    assert frag.n_alt_fragments_supporting_protein_sequence == 6
    assert frag.annotated_effect is not None
    assert frag.annotated_effect.short_description == "p.F157L"
    # Selected peptide window must carry the somatic L residue from the observed RNA protein
    assert "L" in top_vp.amino_acids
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
        "--input-epitopes", str(native_tsv),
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
    ep_cfg = EpitopeConfig(min_epitope_score=1e-100)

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
    assert sh3bp4_var not in ranked_by_var

    top_vp = ranked_by_var[naxd_var][0]
    frag = top_vp.mutant_protein_fragment
    assert frag is not None
    assert frag.gene_name == "NAXD"
    parent_seq = top_vp.window_selection_audit["parent_window"]["sequence"]
    assert parent_seq == "LWLVAQQPALIHGYRKAVLTSNHVEFSRLYDAV"
    assert frag.amino_acids in parent_seq
    mut_slice = frag.amino_acids[
        frag.mutant_amino_acid_start_offset : frag.mutant_amino_acid_end_offset
    ]
    assert mut_slice == "S"
    assert frag.n_alt_reads == 94
    assert frag.n_alt_fragments == 78
    assert frag.n_alt_fragments_supporting_protein_sequence == 59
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
        "--input-epitopes", str(native_tsv),
        "--no-processing-aware-annotation",
        "--output-ascii-report", str(replay_txt),
    ])
    replay_body = replay_txt.read_text(encoding="utf-8")
    assert "COLO829" in replay_body and "NAXD" in replay_body
