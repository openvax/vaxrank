"""Tests for stack-wide CLI input harmonization (openvax/vaxrank#1101)."""

from types import SimpleNamespace
from unittest.mock import MagicMock

import pytest
from pyensembl import ensembl_grch38
from varcode import StructuralVariant, Variant, VariantCollection
from topiary import DEFAULT_CLASS1_EPITOPE_LENGTHS

from vaxrank import (
    antigens_from_fusions,
    detect_external_input_format,
    load_fusion_input,
    self_proteome_from_bundle,
)
from vaxrank.cli.arg_parser import check_args, infer_mode, parse_vaxrank_args
from vaxrank.cli import entry_point
from vaxrank.core_logic import build_protein_fragment_for_variant
from vaxrank.prediction_policy import DEFAULT_CLASS1_PEPTIDE_LENGTHS


ARRIBA_FIXTURE = "\n".join([
    "#gene1\tgene2\tstrand1(gene/fusion)\tstrand2(gene/fusion)\tbreakpoint1\tbreakpoint2\tsite1\tsite2\ttype\tsplit_reads1\tsplit_reads2\tdiscordant_mates\tcoverage1\tcoverage2\tconfidence\treading_frame\ttags\tretained_protein_domains\tclosest_genomic_breakpoint1\tclosest_genomic_breakpoint2\tgene_id1\tgene_id2\ttranscript_id1\ttranscript_id2\tdirection1\tdirection2\tfilters\tfusion_transcript\tpeptide_sequence\tread_identifiers",
    "EIF3K\tCYP39A1\t+/+\t-/-\t19:38620000\t6:46630000\tCDS\tCDS\ttranslocation\t5\t4\t3\t20\t20\thigh\tin-frame\t.\t.\t.\t.\tENSG00000178982\tENSG00000079101\tENST00000249330\tENST00000275016\tdownstream\tupstream\t.\t.\tACDEFGHIKLMNPQ|RSTVWYACDEFGHIK\t.",
    "LOWSUP\tPARTNER\t+/+\t+/+\t1:1000\t2:2000\tCDS\tCDS\ttranslocation\t1\t0\t0\t10\t10\tlow\tin-frame\t.\t.\t.\t.\tENSG00000000003\tENSG00000000005\tENST00000373020\tENST00000373031\tdownstream\tupstream\t.\t.\tMNPQRSTVWYACDE|FGHIKLMNPQRSTVW\t.",
])

STAR_FUSION_FIXTURE = "\n".join([
    "#FusionName\tJunctionReadCount\tSpanningFragCount\tSpliceType\tLeftGene\tLeftBreakpoint\tRightGene\tRightBreakpoint\tLargeAnchorSupport\tFFPM\tLeftBreakDinuc\tLeftBreakEntropy\tRightBreakDinuc\tRightBreakEntropy\tannots\tCDS_LEFT_ID\tCDS_LEFT_RANGE\tCDS_RIGHT_ID\tCDS_RIGHT_RANGE\tPROT_FUSION_TYPE\tFUSION_MODEL\tFUSION_CDS\tFUSION_TRANSL",
    "BCR--ABL1\t14\t6\tONLY_REF_SPLICE\tBCR^ENSG00000186716.19\tchr22:23290413:+\tABL1^ENSG00000097007.17\tchr9:130854064:+\tYES_LDAS\t2.5\tGT\t1.9\tAG\t1.9\t[]\tENST00000305877\t1-42\tENST00000318560\t43-84\tINFRAME\t.\t.\tACDEFGHIKLMNPQ^RSTVWYACDEFGHIK",
])

GENERIC_FUSION_FIXTURE = "\n".join([
    "fusion_name\tpeptide_sequence\tjunction_position\tsupporting_reads\tgene1\tgene2",
    "TMPRSS2--ERG\tQWERTYIPASDFGHKLMNVCAFWQERTYI\t14\t18\tTMPRSS2\tERG",
])


def test_default_class1_lengths_deduplicated_onto_topiary():
    assert DEFAULT_CLASS1_PEPTIDE_LENGTHS == DEFAULT_CLASS1_EPITOPE_LENGTHS
    assert DEFAULT_CLASS1_PEPTIDE_LENGTHS == (8, 9, 10, 11, 12)


def test_self_proteome_from_bundle_defaults_to_topiary_8_to_12mers(monkeypatch):
    captured = {}

    class _FakeSelfProteome:
        @classmethod
        def from_oncoref_bundle(cls, bundle, **kwargs):
            captured["bundle"] = bundle
            captured.update(kwargs)
            return "fake-proteome"

    import topiary
    monkeypatch.setattr(topiary, "SelfProteome", _FakeSelfProteome)
    result = self_proteome_from_bundle("current")
    assert result == "fake-proteome"
    assert captured["bundle"] is None
    assert tuple(captured["peptide_lengths"]) == (8, 9, 10, 11, 12)


def test_retired_flags_are_rejected_as_unrecognized():
    for flag in (
        "--input-lens",
        "--input-pvacseq",
        "--input-topiary",
        "--input-epitopes",
        "--external-predictions",
        "--allow-dna-only-fallback",
        "--proxy-expression-cancer-type",
        "--gene-expression-table",
        "--input-cta-expression",
    ):
        with pytest.raises(SystemExit) as exc:
            parse_vaxrank_args([flag, "value"])
        assert exc.value.code == 2


def test_harmonized_mode_inference():
    assert infer_mode(["--vcf", "somatic.vcf", "--bam", "rna.bam"]) == ("run", "--vcf")
    assert infer_mode(["--sv-vcf", "manta.vcf", "--bam", "rna.bam"]) == ("run", "--sv-vcf")
    assert infer_mode(["--vcf", "somatic.vcf", "--gene-expression", "tpm.tsv"]) == ("run", "--vcf")
    assert infer_mode(["--fusions", "arriba.tsv"]) == ("import", "--fusions")
    assert infer_mode(["--external-input", "report.tsv"]) == ("import", "--external-input")
    assert infer_mode(["--gene-expression", "cta.tsv"]) == ("import", "--gene-expression")


def test_antigens_from_fusions_auto_detects_all_table_formats(tmp_path):
    arriba = tmp_path / "fusions.tsv"
    arriba.write_text(ARRIBA_FIXTURE)
    star = tmp_path / "star_fusion.coding_effect.tsv"
    star.write_text(STAR_FUSION_FIXTURE)
    generic = tmp_path / "generic_fusions.tsv"
    generic.write_text(GENERIC_FUSION_FIXTURE)

    for path in (arriba, star, generic):
        assert detect_external_input_format(path) == "fusions"

    arriba_ds = antigens_from_fusions(arriba, min_supporting_reads=5)
    assert len(arriba_ds.antigens) == 1
    antigen = next(iter(arriba_ds.antigens.values()))
    assert antigen.kind == "fusion"
    assert antigen.gene_name == "EIF3K--CYP39A1"
    assert antigen.tumor_specificity.admits_construct
    # Junction is at position 14 ([14, 14]); peptide [10, 19) spans it, [5, 14) does not.
    assert antigen.interval_is_targetable(10, 19)
    assert not antigen.interval_is_targetable(5, 14)
    assert not antigen.interval_is_targetable(14, 23)

    star_ds = load_fusion_input(star)
    assert len(star_ds.antigens) == 1
    assert next(iter(star_ds.antigens.values())).gene_name == "BCR--ABL1"

    generic_ds = load_fusion_input(generic)
    assert len(generic_ds.antigens) == 1
    assert next(iter(generic_ds.antigens.values())).gene_name == "TMPRSS2--ERG"


def test_fusions_cli_end_to_end_repeatable_and_manifest(tmp_path):
    arriba = tmp_path / "arriba.tsv"
    arriba.write_text(ARRIBA_FIXTURE)
    generic = tmp_path / "generic.tsv"
    generic.write_text(GENERIC_FUSION_FIXTURE)
    out_dir = tmp_path / "fusion_out"

    entry_point.run_cli([
        "--fusions", str(arriba),
        "--fusions", str(generic),
        "--min-fusion-reads", "5",
        "--genome", "GRCh38",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--mhc-peptide-lengths", "9",
        "--set", "epitopes.affinity_cutoff=50000.0",
        "--set", "epitopes.min_score=0.0",
        "--no-processing-aware-annotation",
        "--output-dir", str(out_dir),
    ])
    ranked_csv = out_dir / "ranked_candidates.csv"
    assert ranked_csv.is_file()
    content = ranked_csv.read_text()
    assert "EIF3K--CYP39A1" in content
    assert "TMPRSS2--ERG" in content
    assert "LOWSUP--PARTNER" not in content

    # Verify bare --external-input auto-detects fusions and manifest accepts format: fusions
    manifest_path = tmp_path / "manifest.yaml"
    manifest_path.write_text(
        "schema: vaxrank.input_manifest.v1\n"
        "patient_id: P1\n"
        "reference_assembly: GRCh38\n"
        "mhc_alleles: [HLA-A*02:01]\n"
        "inputs:\n"
        "  - format: fusions\n"
        f"    path: {arriba.name}\n"
        "    fusions:\n"
        "      min_supporting_reads: 5\n"
    )
    manifest_out = tmp_path / "manifest_out"
    entry_point.run_cli([
        "--input-manifest", str(manifest_path),
        "--genome", "GRCh38",
        "--mhc-predictor", "random",
        "--mhc-peptide-lengths", "9",
        "--set", "epitopes.affinity_cutoff=50000.0",
        "--set", "epitopes.min_score=0.0",
        "--no-processing-aware-annotation",
        "--output-dir", str(manifest_out),
    ])
    assert "EIF3K--CYP39A1" in (manifest_out / "ranked_candidates.csv").read_text()


def test_sv_routing_from_mixed_vcf_and_sv_vcf_into_run_isovar(tmp_path, monkeypatch):
    """Verify both StructuralVariants in --vcf and --sv-vcf reach isovar.run_isovar."""
    snv = Variant(contig="17", start=7674220, ref="C", alt="T", genome=ensembl_grch38)
    sv = StructuralVariant(contig="17", start=7674220, end=7675000, sv_type="DEL", genome=ensembl_grch38)
    mixed_collection = VariantCollection([snv, sv])

    bam_path = tmp_path / "tumor.bam"
    bam_path.write_bytes(b"BAM")
    sv_vcf = tmp_path / "manta.vcf"
    sv_vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

    captured = {}

    def _fake_run_isovar(**kwargs):
        captured.update(kwargs)
        return []

    monkeypatch.setattr(entry_point, "run_isovar", _fake_run_isovar)
    monkeypatch.setattr(entry_point, "alignment_file_from_args", lambda args: MagicMock())
    monkeypatch.setattr(entry_point, "read_collector_from_args", lambda args: MagicMock())
    monkeypatch.setattr(entry_point, "protein_sequence_creator_from_args", lambda args: SimpleNamespace(protein_sequence_length=35))
    monkeypatch.setattr(entry_point, "filter_threshold_dict_from_args", lambda args: {})
    monkeypatch.setattr(entry_point, "phasing_parameters_from_args", lambda args, variants: {})
    monkeypatch.setattr(entry_point, "germline_variants_from_args", lambda args, variants: None)
    monkeypatch.setattr(entry_point, "variant_collection_from_args", lambda args: mixed_collection)

    args = parse_vaxrank_args([
        "--vcf", str(sv_vcf),
        "--sv-vcf", str(sv_vcf),
        "--sv-source-profile", "colo829_paulin_paz_v2",
        "--include-sv-exploratory-orfs",
        "--bam", str(bam_path),
        "--genome", "GRCh38",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--output-csv", str(tmp_path / "out.csv"),
    ])
    entry_point.run_vaxrank_from_parsed_args(args)

    assert len(captured["variants"]) == 1
    assert captured["variants"][0] == snv
    assert len(captured["sv_variants"]) == 2
    assert captured["sv_variants"][0] == sv
    assert captured["sv_variants"][1] == str(sv_vcf)
    assert captured["sv_source_profile"] == "colo829_paulin_paz_v2"
    assert captured["sv_options"] == {"include_exploratory_orfs": True}
    assert captured["sv_genome"] is not None


def test_sv_vcf_without_bam_fails_loudly(tmp_path):
    sv_vcf = tmp_path / "manta.vcf"
    sv_vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    args = parse_vaxrank_args([
        "--sv-vcf", str(sv_vcf),
        "--genome", "GRCh38",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--output-csv", str(tmp_path / "out.csv"),
    ])
    with pytest.raises(ValueError, match="--sv-vcf requires --bam"):
        check_args(args)


def test_reference_fallback_rna_alt_and_min_flank_aa():
    """Verify rna_alt fallback preserves alt counts and min_flank_aa extends truncated RNA."""
    # BRAF V600E on GRCh38 (real Ensembl 93/GRCh38 coding variant)
    variant = Variant(contig="7", start=140753336, ref="A", alt="T", genome=ensembl_grch38)
    effect = variant.effects().top_priority_effect()
    assert effect is not None

    # 1. Failed RNA assembly with 3 alt reads: rna_alt rescues & preserves counts; min=5 skips.
    failed_with_reads = SimpleNamespace(
        variant=variant,
        predicted_effect=effect,
        passes_all_filters=False,
        top_protein_sequence=None,
        read_evidence=object(),
        num_total_reads=10,
        num_alt_reads=3,
        num_ref_reads=7,
        num_total_fragments=10,
        num_alt_fragments=3,
        num_ref_fragments=7,
    )
    assert build_protein_fragment_for_variant(
        failed_with_reads, reference_fallback="never"
    ) is None
    assert build_protein_fragment_for_variant(
        failed_with_reads, reference_fallback="rna_alt", min_rna_alt_reads=5
    ) is None
    rescued = build_protein_fragment_for_variant(
        failed_with_reads, reference_fallback="rna_alt", min_rna_alt_reads=2
    )
    assert rescued is not None
    assert rescued.n_alt_reads == 3
    assert rescued.n_ref_reads == 7
    assert rescued.n_alt_reads_supporting_protein_sequence == 0
    assert rescued.sequence_source == "varcode_translation"

    # 2. Failed RNA assembly with 0 alt reads: skipped by rna_alt, rescued by always.
    failed_zero_reads = SimpleNamespace(
        variant=variant,
        predicted_effect=effect,
        passes_all_filters=False,
        top_protein_sequence=None,
        read_evidence=object(),
        num_total_reads=10,
        num_alt_reads=0,
        num_ref_reads=10,
        num_total_fragments=10,
        num_alt_fragments=0,
        num_ref_fragments=10,
    )
    assert build_protein_fragment_for_variant(
        failed_zero_reads, reference_fallback="rna_alt"
    ) is None
    always_frag = build_protein_fragment_for_variant(
        failed_zero_reads, reference_fallback="always"
    )
    assert always_frag is not None
    assert always_frag.n_alt_reads == 0

    # 3. Truncated RNA-assembled fragment (only 4 aa flanks) extended by min_flank_aa=12.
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
        num_supporting_fragments=8,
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
        num_total_fragments=12,
        num_alt_fragments=8,
        num_ref_fragments=4,
        sv_rna_result=None,
    )
    unextended = build_protein_fragment_for_variant(truncated_result)
    assert unextended is not None
    assert len(unextended.amino_acids) == len(short_seq)
    extended = build_protein_fragment_for_variant(truncated_result, min_flank_aa=12)
    assert extended is not None
    assert extended.mutant_amino_acid_start_offset == 12
    assert len(extended.amino_acids) - extended.mutant_amino_acid_end_offset == 12
    assert short_seq in extended.amino_acids
