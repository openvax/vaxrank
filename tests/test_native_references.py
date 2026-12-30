"""Actual mutation evidence and annotations survive relocation independently."""

from dataclasses import replace
import json
from pathlib import Path
import shutil
import subprocess
import sys

import pandas as pd
import pytest
from pyensembl.download_cache import MissingLocalFile

from vaxrank.cli.entry_point import run_cli
from vaxrank.epitope_config import EpitopeConfig
from vaxrank.epitope_dataset import EpitopeDataset, read_table
from vaxrank.epitope_dsl import attach_per_allele_scores
from vaxrank.native_references import NativeReferences, REFERENCE_FIELD
from vaxrank.mutant_protein_fragment import MutantProteinFragment
from vaxrank.native_serialization import from_native_json, to_native_json
from vaxrank.vaccine_antigen import VaccineAntigen
from .test_core_logic_config import _make_epitope
from .test_epitope_dataset import forbidden
from .test_isovar_support_contract import MUTANT, reconstruct, reference as _support_reference


@pytest.fixture(params=["+", "-"])
def reference(tmp_path, request):
    return _support_reference.__wrapped__(tmp_path, request)


def native_dataset(tmp_path, reference):
    result = reconstruct(tmp_path, reference, [(MUTANT, [(len(MUTANT), "M")], 0)] * 2)
    fragment = MutantProteinFragment.from_isovar_result(result)
    epitope = replace(_make_epitope(fragment.amino_acids[1:10], ic50=100., wt_ic50=1000.,
        source_sequence=fragment.amino_acids, offset=1), prediction_id="occurrence")
    config = EpitopeConfig(score_expr="1 / affinity.value", min_epitope_score=0)
    dataset = EpitopeDataset.from_predictions([epitope], config=config)
    dataset.epitopes = tuple(attach_per_allele_scores(dataset.epitopes, config,
                                                     topiary_df=dataset.scoring_frame()))
    dataset.mutation_fragments["occurrence"] = fragment
    dataset.antigens["occurrence"] = VaccineAntigen.from_mutant_protein_fragment(fragment)
    path = tmp_path / "archive" / "native.tsv"
    dataset.save(path)
    return dataset, path


def delete_original_reference(tmp_path):
    for name in ("ref.gtf", "cdna.fa", "protein.fa"):
        (tmp_path / name).unlink()
    shutil.rmtree(tmp_path / "cache")


def test_compare_native_fragment_uses_ranked_csv_variant_coordinates(tmp_path, reference):
    from vaxrank.compare import compare_runs
    from .test_compare_cli import _write_ranked_csv

    dataset, path = native_dataset(tmp_path, reference)
    fragment = dataset.mutation_fragments["occurrence"]
    dataset.mutation_fragments["other-occurrence"] = fragment
    dataset.save(path)
    variant = fragment.variant
    ranked = tmp_path / "ranked.csv"
    _write_ranked_csv(ranked, [{"chr": variant.contig, "pos": variant.original_start,
                                "ref": variant.original_ref, "alt": variant.original_alt,
                                "source_identifier": variant.short_description}])
    target, = compare_runs(ranked, path)["targets"]
    assert target["status"] == "shared"


def test_mutation_native_bundle_relocates_without_old_sources_or_predictors(tmp_path, reference, monkeypatch):
    import mhctools.cli
    import pyensembl.download_cache
    before, path = native_dataset(tmp_path, reference)
    shutil.move(str(path.parent), str(tmp_path / "relocated"))
    path = tmp_path / "relocated" / "native.tsv"
    delete_original_reference(tmp_path)
    monkeypatch.setattr(mhctools.cli, "predictors_from_args", forbidden)
    monkeypatch.setattr(pyensembl.download_cache.DownloadCache, "_fetch", forbidden)
    loaded = EpitopeDataset.load(path)
    assert all(item["available"] for item in loaded.native_references.availability)
    fragment = loaded.mutation_fragments["occurrence"]
    transcript, = fragment.supporting_reference_transcripts
    assert transcript.id == "t" and transcript.gene_id == "g"
    assert transcript.genome.reference_name == before.mutation_fragments["occurrence"].variant.reference_name
    assert (transcript.genome.annotation_name, transcript.genome.annotation_version) == ("test", 1)
    pd.testing.assert_frame_equal(loaded.result.df[before.result.df.columns], before.result.df)
    rescored = attach_per_allele_scores(loaded.epitopes, loaded.config, topiary_df=loaded.scoring_frame())
    assert [e.per_allele_scores for e in rescored] == [e.per_allele_scores for e in before.epitopes]
    # Explicitly prepare local annotation indexes, never a remote/default release.
    loaded.index_native_references()
    assert transcript.gene.name == "G" and transcript.protein_sequence == "MAAAAKGGGG"
    assert fragment.predicted_effect() is not None
    again = tmp_path / "second" / "again.tsv"
    loaded.save(again)
    second = EpitopeDataset.load(again)
    assert second.antigens == loaded.antigens
    assert second.mutation_fragments["occurrence"].supporting_reference_transcripts[0].id == "t"
    # A fresh process must resolve the moved relative resources independently.
    code = """
import sys
from pyensembl.download_cache import DownloadCache
from vaxrank.epitope_dataset import EpitopeDataset
DownloadCache._fetch = lambda *a, **k: (_ for _ in ()).throw(AssertionError('no downloads'))
d = EpitopeDataset.load(sys.argv[1])
assert d.mutation_fragments['occurrence'].supporting_reference_transcripts[0].id == 't'
d.index_native_references()
assert d.mutation_fragments['occurrence'].supporting_reference_transcripts[0].gene.name == 'G'
"""
    subprocess.run([sys.executable, "-c", code, str(again)], check=True)


def test_missing_bundle_allows_evidence_replay_and_reports_unavailable_annotation(tmp_path, reference):
    _, path = native_dataset(tmp_path, reference)
    delete_original_reference(tmp_path)
    shutil.rmtree(Path(str(path) + ".references"))
    loaded = EpitopeDataset.load(path)
    assert not any(item["available"] for item in loaded.native_references.availability)
    assert loaded.epitopes[0].per_allele_scores == {"HLA-A*02:01": .01}
    assert loaded.mutation_fragments["occurrence"].supporting_reference_transcripts[0].id == "t"
    with pytest.raises(ValueError, match="resources are unavailable"):
        loaded.index_native_references()
    with pytest.raises(MissingLocalFile, match="references"):
        loaded.mutation_fragments["occurrence"].supporting_reference_transcripts[0].gene


def test_missing_reference_identity_survives_cli_resave(tmp_path, reference, monkeypatch):
    import mhctools.cli
    import pyensembl.download_cache
    _, path = native_dataset(tmp_path, reference)
    expected = EpitopeDataset.load(path).native_references.availability
    delete_original_reference(tmp_path)
    shutil.rmtree(Path(str(path) + ".references"))
    monkeypatch.setattr(mhctools.cli, "predictors_from_args", forbidden)
    monkeypatch.setattr(pyensembl.download_cache.DownloadCache, "_fetch", forbidden)
    second = tmp_path / "replay" / "native.tsv"
    run_cli(["--external-input", str(path), "--output-epitopes", str(second),
             "--vaccine-peptide-length", "10", "--no-processing-aware-annotation"])
    loaded = EpitopeDataset.load(second)
    def identity(resources):
        return {(r['field'], r['index'], r['sha256'], r['size']) for r in resources}
    assert identity(loaded.native_references.availability) == identity(expected)
    assert not any(r['available'] for r in loaded.native_references.availability)
    assert loaded.antigens
    with pytest.raises(ValueError, match="resources are unavailable"):
        loaded.index_native_references()


def test_legacy_archive_reuses_recorded_protein_ids_without_annotation(tmp_path, reference, monkeypatch):
    import pyensembl.download_cache
    from vaxrank.dataset_codec import zstd_compress_msgpack, zstd_decompress_msgpack
    from vaxrank.text_io import DATASET_METADATA_V2

    _, path = native_dataset(tmp_path, reference)
    table = read_table(path)
    payload = zstd_decompress_msgpack(table.extra[DATASET_METADATA_V2])
    def legacy(value):
        if isinstance(value, list):
            return [legacy(v) for v in value]
        if isinstance(value, dict):
            return {k: legacy(v) for k, v in value.items()
                    if k not in (REFERENCE_FIELD, 'supporting_reference_protein_ids')}
        return value
    payload['fragment_pool'] = [
        json.dumps(legacy(json.loads(value))) for value in payload['fragment_pool']
    ]
    table.extra[DATASET_METADATA_V2] = zstd_compress_msgpack(payload)
    # Write through the public table codec, preserving its typed evidence.
    table.to_tsv(path)
    delete_original_reference(tmp_path)
    shutil.rmtree(Path(str(path) + ".references"))
    monkeypatch.setattr(pyensembl.download_cache.DownloadCache, "_fetch", forbidden)
    loaded = EpitopeDataset.load(path)
    assert loaded.mutation_fragments['occurrence'].supporting_reference_protein_ids == ('p',)
    second = tmp_path / 'legacy-replay.tsv'
    run_cli(['--external-input', str(path), '--output-epitopes', str(second),
             '--vaccine-peptide-length', '10', '--no-processing-aware-annotation'])
    assert EpitopeDataset.load(second).antigens


def test_changed_bundle_is_rejected_even_if_original_reference_still_exists(tmp_path, reference):
    _, path = native_dataset(tmp_path, reference)
    source = next(Path(str(path) + ".references").glob("*.gtf"))
    source.write_text(source.read_text().replace("gene_name", "gene_fame"))  # Same byte length.
    with pytest.raises(ValueError, match="checksum mismatch"):
        EpitopeDataset.load(path)


def test_reference_change_after_loading_is_rejected_on_resave(tmp_path, reference):
    _, path = native_dataset(tmp_path, reference)
    loaded = EpitopeDataset.load(path)
    source = next(Path(str(path) + ".references").glob("*.gtf"))
    source.write_text(source.read_text().replace("gene_name", "gene_fame"))
    with pytest.raises(ValueError, match="checksum mismatch"):
        loaded.save(tmp_path / "changed.tsv")


def test_ensembl_release_preserves_identity_and_bundles_attached_dna(tmp_path, monkeypatch):
    from pyensembl import EnsemblRelease
    from varcode import Variant
    import pyensembl.download_cache
    monkeypatch.setenv('PYENSEMBL_CACHE_DIR', str(tmp_path / 'release-cache'))
    monkeypatch.setattr(pyensembl.download_cache.DownloadCache, "_fetch", forbidden)
    dna = tmp_path / "dna.fa"
    dna.write_text(">1\nACGTACGTACGT\n")
    genome = EnsemblRelease(104, species="mouse", genome_fasta=str(dna))
    dataset = EpitopeDataset.from_predictions([_make_epitope("SIINFEKL", ic50=100.)])
    dataset.direct_sources = [{'variant': to_native_json(Variant('1', 2, 'C', 'T', genome=genome)),
                               'properties': {}}]
    path = tmp_path / "archive" / "native.tsv"
    dataset.save(path)
    shutil.move(str(path.parent), str(tmp_path / 'moved'))
    dna.unlink()
    loaded = EpitopeDataset.load(tmp_path / 'moved' / 'native.tsv')
    variant = from_native_json(loaded.direct_sources[0]['variant'], Variant)
    assert variant.genome.release == 104 and variant.genome.species.latin_name == 'mus_musculus'
    assert variant.reference_name == genome.reference_name
    assert variant.genome.sequence('1', 1, 4) == 'ACGT'


@pytest.mark.parametrize("damage,match", [
    (lambda resource: resource.update(path="../outside.gtf"), "inside"),
    (lambda resource: resource.update(field="annotation_version"), "resource field"),
    (lambda resource: resource.update(index=True), "scalar index"),
    (lambda resource: resource.update(sha256="unknown"), "checksum"),
])
def test_invalid_reference_manifest_rejected(tmp_path, reference, damage, match):
    from vaxrank.dataset_codec import zstd_decompress_msgpack
    from vaxrank.text_io import DATASET_METADATA_V2

    _, path = native_dataset(tmp_path, reference)
    table = read_table(path)
    payload = zstd_decompress_msgpack(table.extra[DATASET_METADATA_V2])
    frag_idx = payload["fragment_map"]["occurrence"]
    fragment = json.loads(payload["fragment_pool"][frag_idx])
    genome = fragment["variant"]["ensembl"] if "ensembl" in fragment["variant"] else fragment["variant"]["genome"]
    damage(genome[REFERENCE_FIELD]["resources"][0])
    ref_container = {
        "epitopes": [],
        "provenance": payload.get("provenance", []),
        "antigens": {str(i): raw for i, raw in enumerate(payload.get("antigen_pool", []))},
        "mutation_fragments": {"occurrence": json.dumps(fragment)},
        "selection": payload.get("selection", {}),
        "construction_reports": payload.get("construction_reports", []),
        "direct_sources": payload.get("direct_sources", []),
    }
    with pytest.raises(ValueError, match=match):
        NativeReferences(path).transform(ref_container, decode=True)


def test_native_cli_scores_and_constructs_replay_after_relocation(tmp_path, reference, monkeypatch):
    import mhctools.cli
    import pyensembl.download_cache
    _, path = native_dataset(tmp_path, reference)
    first = tmp_path / "first.tsv"
    options = ["--vaccine-peptide-length", "10", "--no-processing-aware-annotation",
               "--mrna-codon-species", "h_sapiens"]
    run_cli(["--external-input", str(path), "--output-epitopes", str(first)] + options)
    # Move the original archive, then remove both raw annotations and indexes.
    moved = tmp_path / "moved"
    shutil.move(str(path.parent), str(moved))
    path = moved / "native.tsv"
    delete_original_reference(tmp_path)
    monkeypatch.setattr(mhctools.cli, "predictors_from_args", forbidden)
    monkeypatch.setattr(pyensembl.download_cache.DownloadCache, "_fetch", forbidden)
    output = tmp_path / "report"
    run_cli(["--external-input", str(path), "--index-native-references",
             "--output-dir", str(output), "--output-epitopes", str(tmp_path / "second.tsv")] + options)
    before, after = EpitopeDataset.load(first), EpitopeDataset.load(tmp_path / "second.tsv")
    assert [e.per_allele_scores for e in before.epitopes] == [e.per_allele_scores for e in after.epitopes]
    assert list(output.rglob("*.fasta")) and list(output.rglob("*.pdf"))


def test_index_option_requires_native_input(tmp_path):
    from .test_epitope_dataset import evidence
    table = tmp_path / "table.tsv"
    evidence().to_tsv(table)
    with pytest.raises(ValueError, match="requires a native"):
        run_cli(["--external-input", str(table), "--index-native-references",
                 "--output-csv", str(tmp_path / "report.csv")])


def test_varcode_genome_with_fasta_roundtrips_without_copying_fasta_or_leaking_fds(tmp_path, reference):
    """--genome-fasta wraps pyensembl.Genome in varcode.genome.Genome cleanly."""
    from types import SimpleNamespace
    from varcode import Variant
    from varcode.genome import Genome as VarcodeGenome

    from vaxrank.direct_input import direct_content_identity
    from vaxrank.reference_proteome import ensembl_dataset_cache_identity

    _, base_variant = reference
    base_genome = base_variant.genome
    fa = tmp_path / "external_genome.fa"
    fa.write_text(">1\n" + "ACGT" * 600 + "\n")

    vg = VarcodeGenome(base_genome, fasta=str(fa), verify=False)
    wrapped_variant = Variant(
        base_variant.contig,
        base_variant.original_start,
        base_variant.original_ref,
        base_variant.original_alt,
        genome=vg,
    )

    # 1. Native JSON round-trip & direct_content_identity (used immediately on --genome-fasta)
    payload = to_native_json(wrapped_variant)
    replayed = from_native_json(payload, Variant)
    assert isinstance(replayed.genome, VarcodeGenome)
    assert replayed.genome.sequence("1", 1, 8) == "ACGTACGT"
    content_hash, _ = direct_content_identity(SimpleNamespace(), [wrapped_variant])
    assert len(content_hash) == 64

    # 2. Ensembl proteome cache identity unwraps varcode.genome.Genome to reuse caches
    assert ensembl_dataset_cache_identity(vg) == ensembl_dataset_cache_identity(base_genome)

    # 3. EpitopeDataset.save() does NOT copy external --genome-fasta into .references/
    dataset = EpitopeDataset.from_predictions([_make_epitope("SIINFEKL", ic50=100.0)])
    dataset.direct_sources = [{"variant": payload, "properties": {}}]
    archive = tmp_path / "varcode_genome_archive" / "native.tsv"
    dataset.save(archive)
    refs_dir = Path(str(archive) + ".references")
    bundled_files = list(refs_dir.glob("*")) if refs_dir.exists() else []
    assert not any(
        f.is_file() and f.read_bytes() == fa.read_bytes()
        for f in bundled_files
    ), "External --genome-fasta must not be copied into .references/"
    loaded = EpitopeDataset.load(archive)
    loaded_variant = from_native_json(loaded.direct_sources[0]["variant"], Variant)
    assert isinstance(loaded_variant.genome, VarcodeGenome)
    assert loaded_variant.genome.sequence("1", 1, 8) == "ACGTACGT"

    # 4. Deserializing >300 variants sharing one --genome-fasta interns Genome and avoids FD exhaustion
    decoded = [from_native_json(payload, Variant) for _ in range(300)]
    assert decoded[0].genome is decoded[-1].genome
    assert decoded[0].genome == decoded[-1].genome


def test_cli_cram_with_genome_fasta_forwards_reference_and_completes(tmp_path, monkeypatch):
    """Passing --bam *.cram with --genome-fasta works end-to-end even when CRAM UR moved."""
    import pysam
    from pyensembl import Genome

    from .test_isovar_support_contract import CDNA, MUTANT

    attrs = (
        'gene_id "g"; gene_name "G"; transcript_id "t"; transcript_name "T"; '
        'exon_number "1"; exon_id "e"; protein_id "p"; '
        'gene_biotype "protein_coding"; transcript_biotype "protein_coding";'
    )
    features = [
        ("gene", 1001, 1033), ("transcript", 1001, 1033), ("exon", 1001, 1033),
        ("CDS", 1001, 1030), ("start_codon", 1001, 1003), ("stop_codon", 1031, 1033),
    ]
    gtf = tmp_path / "ref.gtf"
    gtf.write_text("".join(
        f"1\ttest\t{name}\t{start}\t{end}\t.\t+\t0\t{attrs}\n"
        for name, start, end in features
    ))
    cdna, protein = tmp_path / "cdna.fa", tmp_path / "protein.fa"
    cdna.write_text(">t\n" + CDNA + "\n")
    protein.write_text(">p transcript:t\nMAAAAKGGGG\n")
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

    # Build a chromosome FASTA matching the transcript on chr1:1001..1033
    chrom_seq = "A" * 1000 + CDNA + "A" * 1000
    orig_fa = tmp_path / "orig_ref.fa"
    orig_fa.write_text(">1\n" + chrom_seq + "\n")
    pysam.faidx(str(orig_fa))

    # Write a CRAM referencing orig_fa, then move orig_fa -> moved_ref.fa so
    # decoding requires forwarding reference_filename=--genome-fasta.
    cram_path = tmp_path / "reads.cram"
    header = pysam.AlignmentHeader.from_dict({
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": "1", "LN": len(chrom_seq)}],
        "RG": [{"ID": "rg", "SM": "sample"}],
    })
    with pysam.AlignmentFile(str(cram_path), "wc", header=header, reference_filename=str(orig_fa)) as out:
        for idx in range(3):
            read = pysam.AlignedSegment(header)
            read.query_name = f"r{idx}"
            read.query_sequence = MUTANT
            read.flag = 0
            read.reference_id = 0
            read.reference_start = 1000
            read.mapping_quality = 60
            read.cigarstring = f"{len(MUTANT)}M"
            read.query_qualities = pysam.qualitystring_to_array("I" * len(MUTANT))
            read.set_tag("RG", "rg")
            out.write(read)
    pysam.index(str(cram_path))

    moved_fa = tmp_path / "moved_ref.fa"
    shutil.move(str(orig_fa), str(moved_fa))
    shutil.move(str(orig_fa) + ".fai", str(moved_fa) + ".fai")

    vcf = tmp_path / "variants.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t1016\t.\tA\tC\t.\tPASS\t.\n"
    )

    from varcode import Variant, VariantCollection
    from varcode.genome import Genome as VarcodeGenome
    import varcode.cli

    def load_with_fasta(args):
        vg = VarcodeGenome(genome, fasta=args.genome_fasta, verify=False)
        return VariantCollection([Variant("1", 1016, "A", "C", genome=vg)])

    monkeypatch.setattr(varcode.cli, "variant_collection_from_args", load_with_fasta)
    out_epitopes = tmp_path / "out_cram.tsv"
    run_cli([
        "--vcf", str(vcf),
        "--bam", str(cram_path),
        "--genome-fasta", str(moved_fa),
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
    assert isinstance(frag.variant.genome, VarcodeGenome)
    assert frag.n_alt_reads >= 2
