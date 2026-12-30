"""CRAM reference forwarding, tumor pooling and matched-normal RNA (#1114, #1124)."""

from __future__ import annotations

import csv
import hashlib
import json
import shutil

import pysam
import pytest

from orfdata import ORFCatalog, ORFRecord, TranscriptORF
from pyensembl import Genome
from varcode import StructuralVariant, Variant, VariantCollection, allele_key, load_vcf
import varcode.cli

from vaxrank import load_isovar_input
from vaxrank.cli.arg_parser import check_args, parse_vaxrank_args
from vaxrank.cli.entry_point import run_cli
from vaxrank.epitope_dataset import EpitopeDataset
from vaxrank.isovar_input import ISOVAR_INPUT_SCHEMA


_REF_CDNA = "ATG" + "GCT" * 4 + "AAA" + "GGC" * 4 + "TAA"
_MUT_CDNA = "ATG" + "GCT" * 4 + "CAA" + "GGC" * 4 + "TAA"


def coding_genome(tmp_path, gtf, transcript, amino_acids):
    cdna = tmp_path / "cdna.fa"
    protein = tmp_path / "protein.fa"
    cdna.write_text(f">t1\n{transcript}\n")
    protein.write_text(f">p1 transcript:t1\n{amino_acids}\n")
    genome = Genome(
        reference_name="GRCm38",
        annotation_name="test",
        annotation_version=1,
        gtf_path_or_url=str(gtf),
        transcript_fasta_paths_or_urls=[str(cdna)],
        protein_fasta_paths_or_urls=[str(protein)],
        cache_directory_path=str(tmp_path / "cache"),
    )
    genome.index()
    return genome


def _build_detached_cram_fixture(tmp_path, monkeypatch):
    """Build a tiny self-contained genome and a CRAM whose @SQ UR: FASTA was moved away."""
    monkeypatch.setenv("REF_PATH", "")
    monkeypatch.setenv("REF_CACHE", "")

    attrs = (
        'gene_id "g1"; gene_name "CRAMGENE"; transcript_id "t1"; transcript_name "T1"; '
        'protein_id "p1"; gene_biotype "protein_coding"; transcript_biotype "protein_coding";'
    )
    gtf = tmp_path / "ref.gtf"
    gtf.write_text(
        f"1\ttest\tgene\t1001\t1033\t.\t+\t.\t{attrs}\n"
        f"1\ttest\ttranscript\t1001\t1033\t.\t+\t.\t{attrs}\n"
        f'1\ttest\texon\t1001\t1033\t.\t+\t.\t{attrs} exon_number "1"; exon_id "e1";\n'
        f"1\ttest\tCDS\t1001\t1030\t.\t+\t0\t{attrs}\n"
        f"1\ttest\tstart_codon\t1001\t1003\t.\t+\t0\t{attrs}\n"
        f"1\ttest\tstop_codon\t1031\t1033\t.\t+\t0\t{attrs}\n"
    )
    genome = coding_genome(tmp_path, gtf, _REF_CDNA, "MAAAAKGGGG")

    chrom_seq = "A" * 1000 + _REF_CDNA + "A" * 1000
    orig_fa = tmp_path / "orig_ref.fa"
    orig_fa.write_text(f">1\n{chrom_seq}\n")
    pysam.faidx(str(orig_fa))

    cram_path = tmp_path / "tumor.cram"
    header = pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "1", "LN": len(chrom_seq)}],
        "RG": [{"ID": "rg", "SM": "sample"}],
    })
    with pysam.AlignmentFile(
        str(cram_path), "wc", header=header, reference_filename=str(orig_fa)
    ) as out:
        for idx in range(3):
            read = pysam.AlignedSegment(header)
            read.query_name = f"r{idx}"
            read.query_sequence = _MUT_CDNA
            read.flag = 0
            read.reference_id = 0
            read.reference_start = 1000
            read.mapping_quality = 60
            read.cigarstring = f"{len(_MUT_CDNA)}M"
            read.query_qualities = pysam.qualitystring_to_array("I" * len(_MUT_CDNA))
            read.set_tag("RG", "rg")
            out.write(read)
    pysam.index(str(cram_path))

    moved_fa = tmp_path / "moved_ref.fa"
    shutil.move(str(orig_fa), str(moved_fa))
    shutil.move(str(orig_fa) + ".fai", str(moved_fa) + ".fai")

    vcf = tmp_path / "somatic.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t1016\t.\tA\tC\t.\tPASS\t.\n"
    )
    return genome, cram_path, moved_fa, vcf


def test_cli_cram_reference_requires_bam(tmp_path):
    vcf = tmp_path / "somatic.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "7\t140453136\t.\tA\tT\t.\tPASS\t.\n"
    )
    ref = tmp_path / "ref.fa"
    ref.write_text(">1\nACGT\n")
    with pytest.raises(ValueError, match="--cram-reference requires --bam"):
        check_args(parse_vaxrank_args([
            "--vcf", str(vcf),
            "--cram-reference", str(ref),
            "--reference-fallback", "always",
            "--mhc-predictor", "random",
            "--mhc-alleles", "HLA-A*02:01",
            "--output-epitopes", str(tmp_path / "out.tsv"),
        ]))


@pytest.mark.parametrize("pool", [False, True])
def test_cli_cram_reference_decodes_detached_cram_without_genome_fasta(tmp_path, monkeypatch, pool):
    genome, cram_path, moved_fa, vcf = _build_detached_cram_fixture(tmp_path, monkeypatch)

    monkeypatch.setattr(
        varcode.cli,
        "variant_collection_from_args",
        lambda args: VariantCollection([Variant("1", 1016, "A", "C", genome=genome)]),
    )
    out_epitopes = tmp_path / "out_cram_ref.tsv"
    inputs = []
    if pool:
        bam = tmp_path / "second.bam"
        with pysam.AlignmentFile(str(cram_path), "rc", reference_filename=str(moved_fa)) as reads:
            with pysam.AlignmentFile(str(bam), "wb", template=reads) as out:
                for read in reads:
                    out.write(read)
        pysam.index(str(bam))
        inputs = ["--bam", str(bam), "--rna-combine-alignment-files", "--pooled-sample-id", "stock"]
    run_cli([
        "--vcf", str(vcf),
        *inputs, "--bam", str(cram_path),
        "--cram-reference", str(moved_fa),
        "--mhc-predictor", "random",
        "--mhc-alleles", "H2-Kb",
        "--mhc-peptide-lengths", "8",
        "--vaccine-peptide-length", "10",
        "--min-alt-rna-reads", "1",
        "--min-epitope-score", "0",
        "--config-text", "epitopes.score_expr=1.0",
        "--no-processing-aware-annotation",
        "--output-epitopes", str(out_epitopes),
    ])
    loaded = EpitopeDataset.load(out_epitopes)
    assert loaded.mutation_fragments
    frag = next(iter(loaded.mutation_fragments.values()))
    assert frag.n_alt_reads == (6 if pool else 3)
    if pool:
        source = loaded.provenance[0]
        assert source.scope.sample_id == "stock"
        assert source.report_declarations["rna_libraries"] == {
            "second": str(bam), "tumor": str(cram_path)}
        assert set(source.report_declarations["file_sha256"]) == {
            str(vcf.resolve()), str(bam.resolve()), str(cram_path.resolve())}
    assert "MAAAAQGGGG" in frag.amino_acids


@pytest.mark.parametrize("ref_key", ["cram_reference", "reference_filename"])
def test_isovar_input_reconstruct_variant_orfs_with_cram_reference(tmp_path, monkeypatch, ref_key):
    genome, cram_path, moved_fa, _vcf = _build_detached_cram_fixture(tmp_path, monkeypatch)

    req_path = tmp_path / f"variant_orfs_{ref_key}.json"
    req_path.write_text(json.dumps({
        "schema": ISOVAR_INPUT_SCHEMA,
        "somatic": True,
        "scope": {"sample_id": "sample"},
        "options": {"protein": {"min_variant_sequence_coverage": 1}},
        "reconstruct": {
            "family": "variant_orfs",
            "inputs": {
                "bam": cram_path.name,
                ref_key: moved_fa.name,
                "sample_id": "sample",
                "source": cram_path.name,
                "variant": {"contig": "1", "start": 1016, "ref": "A", "alt": "C"},
                "reference_orfs": [{"transcript_id": "t1", "annotated": True}],
            },
        },
    }))
    dataset = load_isovar_input(req_path, genome=genome)
    assert any(
        a.amino_acids == "MAAAAQGGGG" and a.tumor_specificity.admits_construct
        for a in dataset.antigens.values()
    )


@pytest.mark.parametrize("ref_key", ["cram_reference", "reference_filename"])
def test_isovar_input_catalogue_reconstruct_with_cram_reference(tmp_path, monkeypatch, ref_key):
    genome, cram_path, moved_fa, vcf = _build_detached_cram_fixture(tmp_path, monkeypatch)

    tx = genome.transcript_by_id("t1")
    reference = TranscriptORF.from_annotation(tx)
    exported = reference.to_dict()
    record = ORFRecord(
        orf_id="orf1",
        gene_id="g1",
        gene_name="CRAMGENE",
        transcript_id="t1",
        contig="1",
        strand="+",
        coding_blocks=tuple(map(tuple, exported["coding_blocks"])),
        protein_sequence=exported["protein_sequence"],
        biotype="protein_coding",
        ribosome_studies=(),
        peptides=(),
        genome_build=reference.context.genome_build,
        species=reference.context.species,
        taxon_id=reference.context.taxon_id,
        reference_context=reference.context,
        source="synthetic_cram_test",
    )
    catalog = ORFCatalog(
        [record],
        {
            "genome_build": reference.context.genome_build,
            "species": reference.context.species,
            "taxon_id": reference.context.taxon_id,
            "coordinates": "1-based-inclusive",
            "sources": ["synthetic_cram_test"],
        },
    )
    catalog_path = tmp_path / "catalog.json"
    catalog.save(catalog_path)
    catalog_sha = hashlib.sha256(catalog_path.read_bytes()).hexdigest()

    req_path = tmp_path / f"catalog_{ref_key}.json"
    req_path.write_text(json.dumps({
        "schema": ISOVAR_INPUT_SCHEMA,
        "somatic": True,
        "scope": {"sample_id": "sample"},
        "options": {"protein": {"min_variant_sequence_coverage": 1}},
        "reconstruct": {
            "family": "variant_orfs",
            "inputs": {
                "vcf": vcf.name,
                "bam": cram_path.name,
                ref_key: moved_fa.name,
                "catalog": catalog_path.name,
                "expected_sha256": catalog_sha,
            },
        },
    }))
    dataset = load_isovar_input(req_path, genome=genome)
    assert any(
        a.amino_acids == "MAAAAQGGGG" and a.tumor_specificity.admits_construct
        for a in dataset.antigens.values()
    )


def test_isovar_input_rejects_conflicting_cram_reference_and_reference_filename(tmp_path, monkeypatch):
    genome, cram_path, moved_fa, _vcf = _build_detached_cram_fixture(tmp_path, monkeypatch)
    other_fa = tmp_path / "other_ref.fa"
    other_fa.write_text(">1\nACGT\n")

    req_path = tmp_path / "conflict.json"
    req_path.write_text(json.dumps({
        "schema": ISOVAR_INPUT_SCHEMA,
        "somatic": True,
        "scope": {"sample_id": "sample"},
        "reconstruct": {
            "family": "variant_orfs",
            "inputs": {
                "bam": cram_path.name,
                "cram_reference": moved_fa.name,
                "reference_filename": other_fa.name,
                "sample_id": "sample",
                "source": cram_path.name,
                "variant": {"contig": "1", "start": 1016, "ref": "A", "alt": "C"},
                "reference_orfs": [{"transcript_id": "t1", "annotated": True}],
            },
        },
    }))
    with pytest.raises(ValueError, match="not both with different paths"):
        load_isovar_input(req_path, genome=genome)


def test_repeated_bam_requires_grouping():
    with pytest.raises(ValueError, match="Multiple --bam"):
        run_cli(["--vcf", "tumor.vcf", "--bam", "one.bam", "--bam=two.cram",
                 "--mhc-predictor", "random", "--mhc-alleles", "H2-Kb"])


@pytest.mark.parametrize("use_manifest", [False, True])
def test_separate_rna_samples_have_independent_inputs_and_outputs(tmp_path, use_manifest):
    from vaxrank.cli.entry_point import rna_sample_runs

    vcf = tmp_path / "tumor.vcf"
    vcf.touch()
    inputs = []
    manifest = tmp_path / "samples.tsv"
    rows = ["sample_id\tlibrary_id\tpath"]
    for sample in ["early", "late"]:
        bam = tmp_path / f"{sample}.bam"
        bam.touch()
        (tmp_path / f"{sample}.json").touch()
        inputs.extend(["--bam", str(bam)])
        rows.append(f"{sample}\tlib\t{bam.name}")
    manifest.write_text("\n".join(rows))
    inputs = ["--sample-manifest", str(manifest)] if use_manifest else inputs + ["--rna-multiple-samples"]
    args = parse_vaxrank_args([
        "--vcf", str(vcf), *inputs, "--mhc-predictor", "random", "--mhc-alleles", "H2-Kb",
        "--output-dir", str(tmp_path / "results"),
        "--mhc-allele-status", str(tmp_path / "{sample_id}.json"),
        "--output-csv", str(tmp_path / "{sample_id}.csv"),
    ])
    first, second = rna_sample_runs(args)
    for run, sample in [(first, "early"), (second, "late")]:
        assert run.bam == [str(tmp_path / f"{sample}.bam")]
        assert run.rna_sample_id == sample
        assert run.output_dir == str(tmp_path / "results" / sample)
        assert run.mhc_allele_status == str(tmp_path / f"{sample}.json")
        assert run.output_csv == str(tmp_path / f"{sample}.csv")
    args.output_csv = str(tmp_path / "shared.csv")
    with pytest.raises(ValueError, match="--output-csv must include"):
        rna_sample_runs(args)


@pytest.mark.parametrize(
    "normal_reads, expected_status, expected_alt, expected_ref",
    [("alt", "alt_observed", 3, 0), ("reference", "ref_observed", 0, 3), ("empty", "no_coverage", 0, 0)],
)
def test_direct_normal_rna_evidence_survives_reload(
    tmp_path, monkeypatch, normal_reads, expected_status, expected_alt, expected_ref,
):
    genome, cram, fasta, vcf = _build_detached_cram_fixture(tmp_path, monkeypatch)
    variant = Variant("1", 1016, "A", "C", genome=genome)
    monkeypatch.setattr(varcode.cli, "variant_collection_from_args", lambda args: VariantCollection([variant]))
    # Intentionally reuse read names between tumor and control. The normal CRAM
    # needs its own reference even though the tumor library is a BAM.
    tumor = tmp_path / "sample.bam"
    normal = tmp_path / "normal.cram"
    with pysam.AlignmentFile(str(cram), "rc", reference_filename=str(fasta)) as reads:
        with pysam.AlignmentFile(str(tumor), "wb", template=reads) as case, \
                pysam.AlignmentFile(str(normal), "wc", template=reads, reference_filename=str(fasta)) as ctrl:
            for read in reads:
                case.write(read)
                if normal_reads == "empty":
                    continue
                if normal_reads == "reference":
                    read.query_sequence = _REF_CDNA
                    read.query_qualities = pysam.qualitystring_to_array("I" * len(_REF_CDNA))
                ctrl.write(read)
    pysam.index(str(tumor))
    pysam.index(str(normal))
    table = tmp_path / "isovar.csv"
    evidence = tmp_path / "evidence.tsv.gz"
    passing = tmp_path / "passing.csv"
    run_cli([
        "--vcf", str(vcf), "--bam", str(tumor),
        "--normal-bam", str(normal), "--normal-cram-reference", str(fasta),
        "--mhc-predictor", "random", "--mhc-alleles", "H2-Kb", "--mhc-peptide-lengths", "8",
        "--vaccine-peptide-length", "10", "--min-alt-rna-reads", "1",
        "--min-epitope-score", "0", "--config-text", "epitopes.score_expr=1.0",
        "--no-processing-aware-annotation", "--output-isovar-csv", str(table),
        "--output-epitopes", str(evidence), "--output-passing-variants-csv", str(passing),
    ])
    with table.open() as stream:
        row, = csv.DictReader(stream)
    assert row["num_alt_reads"] == "3"
    assert row["normal_rna_status"] == expected_status
    assert int(row["num_normal_alt_reads"]) == expected_alt
    assert int(row["num_normal_ref_reads"]) == expected_ref
    loaded = EpitopeDataset.load(evidence)
    assert {frag.n_alt_reads for frag in loaded.mutation_fragments.values()} == {3}
    props = loaded.direct_sources[0]["properties"]
    assert props["num_normal_alt_reads"] == expected_alt
    assert props["num_normal_ref_reads"] == expected_ref
    assert props["normal_rna_status"] == expected_status
    declaration = loaded.provenance[0].report_declarations
    assert declaration["normal_rna"] == {"normal_bam": str(normal), "normal_cram_reference": str(fasta)}
    for source in (normal, fasta):
        assert declaration["file_sha256"][str(source.resolve())] == hashlib.sha256(source.read_bytes()).hexdigest()

    normal.unlink()
    replay = tmp_path / "replayed.csv"
    run_cli(["--external-input", str(evidence), "--output-passing-variants-csv", str(replay),
             "--no-processing-aware-annotation"])
    assert replay.read_bytes() == passing.read_bytes()


def pooled_deletion_inputs(tmp_path, symbolic):
    # The deletion removes six bases from each coding exon and the entire intron.
    left, right = "ATGGCAGAAGGTTCTAAAGTTCTTCGTCCT", "TTTTGGGATTATATTAATCAGAAATAA"
    reference = left + "C" * 1188 + right
    joined = left[:24] + right[6:]
    attrs = ('gene_id "g1"; gene_name "DELGENE"; transcript_id "t1"; transcript_name "T1"; '
             'protein_id "p1"; gene_biotype "protein_coding"; transcript_biotype "protein_coding";')
    gtf = tmp_path / "ref.gtf"
    gtf.write_text(
        f"1\ttest\tgene\t1001\t2245\t.\t+\t.\t{attrs}\n"
        f"1\ttest\ttranscript\t1001\t2245\t.\t+\t.\t{attrs}\n"
        f'1\ttest\texon\t1001\t1030\t.\t+\t.\t{attrs} exon_number "1"; exon_id "e1";\n'
        f'1\ttest\texon\t2219\t2245\t.\t+\t.\t{attrs} exon_number "2"; exon_id "e2";\n'
        f"1\ttest\tCDS\t1001\t1030\t.\t+\t0\t{attrs}\n"
        f"1\ttest\tCDS\t2219\t2242\t.\t+\t0\t{attrs}\n"
        f"1\ttest\tstart_codon\t1001\t1003\t.\t+\t0\t{attrs}\n"
        f"1\ttest\tstop_codon\t2243\t2245\t.\t+\t0\t{attrs}\n")
    genome = coding_genome(tmp_path, gtf, left + right, "MAEGSKVLRPFWDYINQK")
    vcf = tmp_path / "deletion.vcf"
    ref, alt, info = ((left[23], "<DEL>", "SVTYPE=DEL;END=2224") if symbolic
                      else (reference[23:1224], left[23], "."))
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                   f"1\t1024\tdel\t{ref}\t{alt}\t.\tPASS\t{info}\n")
    variants = load_vcf(str(vcf), genome=genome, parse_structural_variants=True)

    tumor_a, tumor_b, normal = (tmp_path / name for name in ("a.bam", "b.bam", "normal.bam"))
    deletion = ("24M1200D21M", joined)
    for bam in (tumor_a, tumor_b, normal):
        records = [deletion] * 3 if bam != normal else [
            deletion, ("24M1200N21M", joined), ("1245M", reference)]
        header = dict(SQ=[dict(SN="1", LN=3000)], RG=[dict(ID="rg")])
        with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
            for i, (cigar, sequence) in enumerate(records):
                read = pysam.AlignedSegment(out.header)
                read.query_name = f"r{i}"
                read.reference_id = 0
                read.reference_start = 1000
                read.mapping_quality = 60
                read.cigarstring = cigar
                read.query_sequence = sequence
                read.query_qualities = pysam.qualitystring_to_array("I" * len(sequence))
                read.set_tag("RG", "rg")
                out.write(read)
        pysam.index(str(bam))

    return vcf, variants, tumor_a, tumor_b, normal


@pytest.mark.parametrize("symbolic", [False, True], ids=["literal", "symbolic"])
def test_pooled_long_deletion_and_matched_normal_replay(tmp_path, monkeypatch, symbolic):
    """Two technical libraries share read names. Only the normal has a competing allele."""
    vcf, variants, tumor_a, tumor_b, normal = pooled_deletion_inputs(tmp_path, symbolic)
    monkeypatch.setattr(varcode.cli, "variant_collection_from_args", lambda args: variants)
    evidence, passing = tmp_path / "evidence.tsv.gz", tmp_path / "passing.csv"
    run_cli([
        "--vcf", str(vcf), "--bam", str(tumor_a), "--bam", str(tumor_b),
        "--rna-combine-alignment-files", "--pooled-sample-id", "tumor", "--normal-bam", str(normal),
        "--mhc-predictor", "random", "--mhc-alleles", "H2-Kb", "--mhc-peptide-lengths", "8",
        "--vaccine-peptide-length", "10", "--min-alt-rna-reads", "1",
        "--min-epitope-score", "0", "--config-text", "epitopes.score_expr=1.0",
        "--no-processing-aware-annotation", "--output-epitopes", str(evidence),
        "--output-passing-variants-csv", str(passing),
    ])
    for path in (vcf, tumor_a, tumor_b, normal):
        path.unlink()
    loaded = EpitopeDataset.load(evidence)
    assert loaded.mutation_fragments
    for fragment in loaded.mutation_fragments.values():
        # The archive relocates the custom GTF and FASTAs. Compare DNA identity
        # independently of local paths and verify the input encoding separately.
        assert allele_key(fragment.variant) == allele_key(variants[0])
        assert isinstance(fragment.variant, StructuralVariant) == symbolic
        assert fragment.amino_acids == "MAEGSKVLDYINQK"
        assert fragment.n_alt_reads == fragment.n_alt_fragments == 6
        assert fragment.n_alt_fragments_supporting_protein_sequence == 6
    source, = loaded.provenance
    assert source.scope.sample_id == "tumor"
    assert source.report_declarations["rna_libraries"] == {"a": str(tumor_a), "b": str(tumor_b)}
    assert source.report_declarations["normal_rna"] == {"normal_bam": str(normal)}
    direct, = loaded.direct_sources
    props = direct["properties"]
    assert props["normal_rna_source"] == normal.name
    assert props["normal_rna_status"] == "alt_observed"
    assert props["num_normal_alt_reads"] == 1
    assert props["num_normal_ref_reads"] == (None if symbolic else 1)
    assert props["num_normal_other_reads"] == (None if symbolic else 0)
    replay = tmp_path / "replayed.csv"
    run_cli(["--external-input", str(evidence), "--output-passing-variants-csv", str(replay),
             "--no-processing-aware-annotation"])
    assert replay.read_bytes() == passing.read_bytes()
    with replay.open() as stream:
        row, = csv.DictReader(stream)
    assert row["num_normal_alt_reads"] == "1"
    assert row["num_normal_ref_reads"] == ("" if symbolic else "1")
    assert row["num_normal_other_reads"] == ("" if symbolic else "0")


def test_normal_rna_pairs_every_sample_before_processing(tmp_path):
    from vaxrank.cli.entry_point import rna_sample_runs

    manifest = tmp_path / "samples.tsv"
    manifest.write_text("sample_id\tlibrary_id\tpath\nearly\ta\ta.bam\nearly\tb\tb.bam\nlate\tc\tc.bam\n")
    for name in ["case.vcf", "a.bam", "b.bam", "c.bam", "early.normal.cram", "early.fa", "late.fa"]:
        (tmp_path / name).touch()
    flags = [
        "--vcf", str(tmp_path / "case.vcf"), "--sample-manifest", str(manifest),
        "--mhc-predictor", "random", "--mhc-alleles", "H2-Kb", "--output-dir", str(tmp_path / "out"),
    ]
    with pytest.raises(ValueError, match="must include"):
        rna_sample_runs(parse_vaxrank_args(flags + ["--normal-bam", str(tmp_path / "early.normal.cram")]))
    controls = ["--normal-bam", str(tmp_path / "{sample_id}.normal.cram"),
                "--normal-cram-reference", str(tmp_path / "{sample_id}.fa")]
    args = parse_vaxrank_args(flags + controls)
    with pytest.raises(ValueError, match="late.normal.cram"):
        rna_sample_runs(args)
    (tmp_path / "late.normal.cram").touch()
    early, late = rna_sample_runs(args)
    assert early.bam == [str(tmp_path / "a.bam"), str(tmp_path / "b.bam")]
    assert late.bam == [str(tmp_path / "c.bam")]
    for run in (early, late):
        assert run.normal_bam == str(tmp_path / f"{run.rna_sample_id}.normal.cram")
        assert run.normal_cram_reference == str(tmp_path / f"{run.rna_sample_id}.fa")


def test_control_requires_tumor_and_cannot_be_repeated(tmp_path):
    flags = ["--vcf", "case.vcf", "--mhc-predictor", "random", "--mhc-alleles", "H2-Kb"]
    with pytest.raises(ValueError, match="requires tumor"):
        parse_vaxrank_args(flags + ["--normal-bam", "normal.bam", "--reference-fallback", "always"])
    with pytest.raises(ValueError, match="requires --normal-bam"):
        parse_vaxrank_args(flags + ["--bam", "case.bam", "--normal-cram-reference", "assembly.fa"])
    with pytest.raises(SystemExit):
        parse_vaxrank_args(flags + ["--bam", "case.bam", "--normal-bam", "n1.bam", "--normal-bam=n2.bam"])
    bam = tmp_path / "case.bam"
    bam.touch()
    with pytest.raises(ValueError, match="distinct from every tumor"):
        parse_vaxrank_args(flags + ["--bam", str(bam), "--normal-bam", str(bam)])
