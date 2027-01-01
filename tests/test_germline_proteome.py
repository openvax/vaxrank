"""Tests for CodingExonIndex, single-pass germline VCF loading, and GermlineProteomeOverlay (#1416)."""

import gzip
from types import SimpleNamespace
import warnings

import numpy as np
import pytest
from pyensembl import EnsemblRelease, cached_release
import varcode
from varcode import Completeness, Variant

from vaxrank.germline_proteome import (
    CodingExonIndex,
    DEFAULT_GERMLINE_EXON_MARGIN_BP,
    GermlineProteomeOverlay,
    load_scoped_germline_contexts,
)


def test_coding_exon_index_scalar_batch_and_parakeet_intervals():
    genome = cached_release(93)
    index = CodingExonIndex.for_genome(genome)
    assert index is not None
    assert index is CodingExonIndex.for_genome(genome)
    assert index.margin == DEFAULT_GERMLINE_EXON_MARGIN_BP
    assert index.has_contig("1")
    assert not index.has_contig("NOT_A_CONTIG")

    # OR4F5 exons span 1:69037-71585 in Ensembl 93; 1:50000 is deep intergenic.
    assert index.overlaps("1", 69511, 69511)
    assert index.overlaps("1", 69037 - 20, 69037 - 20)
    assert not index.overlaps("1", 50000, 50000)

    q_starts = np.array([50000, 69511, 69017, 68990, 71605, 71650], dtype=np.int64)
    q_ends = q_starts.copy()
    batch_hits = index.overlaps_batch("1", q_starts, q_ends)
    expected_hits = np.array(
        [index.overlaps("1", int(s), int(e)) for s, e in zip(q_starts, q_ends)],
        dtype=bool,
    )
    assert np.array_equal(batch_hits, expected_hits)
    assert list(batch_hits) == [False, True, True, False, True, False]

    pk = index.to_parakeet_intervals(contigs=["1"])
    s_arr, e_arr = index.intervals_for_contig("1")
    assert len(pk.start) == len(s_arr)
    assert np.array_equal(pk.start, s_arr - 1)
    assert np.array_equal(pk.end, e_arr)

    assert CodingExonIndex.for_genome(SimpleNamespace()) is None

    class _UninstalledDB:
        @property
        def connection(self):
            raise ValueError("GTF database needs to be created")

    assert CodingExonIndex.for_genome(SimpleNamespace(db=_UninstalledDB())) is None


def test_load_scoped_germline_contexts_reads_vcf_once_and_matches_overlay(
    monkeypatch, tmp_path
):
    """#1416: single sequential VCF stream skips intergenic rows and matches full overlay."""
    grch38 = EnsemblRelease(93)
    somatic = Variant("1", 20000, "A", "C", genome=grch38)
    # Real coding germline variant PRC1 p.Y511C (15:90970444 T>C) far from chr1 somatic locus,
    # plus 200 deep-intergenic rows on chr1 and one somatic-window germline variant.
    vcf_path = tmp_path / "patient_normal.vcf.gz"
    lines = [
        "##fileformat=VCFv4.2",
        "##reference=GRCh38",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL",
        "1\t20000\t.\tA\tG\t99\tPASS\t.\tGT\t0/1",
    ]
    for pos in range(40000, 50000, 50):
        lines.append(f"1\t{pos}\t.\tC\tT\t99\tPASS\t.\tGT\t0/1")
    lines.append("15\t90970444\t.\tT\tC\t99\tPASS\t.\tGT\t1/1")
    with gzip.open(vcf_path, "wt") as handle:
        handle.write("\n".join(lines) + "\n")

    import varcode.vcf as varcode_vcf

    read_calls: list[str] = []
    orig_iter = varcode_vcf.iter_vcf_records

    def spy_iter(path):
        read_calls.append(str(path))
        return orig_iter(path)

    monkeypatch.setattr(varcode_vcf, "iter_vcf_records", spy_iter)

    args = SimpleNamespace(
        germline_vcf=str(vcf_path),
        germline_window_bp=None,
        germline_overlap="keep",
        include_filtered=False,
        genome=grch38,
    )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        scoped, patient_normal = load_scoped_germline_contexts(args, [somatic])

    assert len(read_calls) == 1
    assert any("Limiting the germline baseline" in str(w.message) for w in caught)
    assert scoped.completeness is Completeness.SPARSE
    assert scoped.metadata["window_bp"] == 10000
    assert patient_normal.completeness is Completeness.COMPLETE
    assert patient_normal.metadata.get("exon_filtered") is True
    assert [(v.contig, v.start, v.alt) for v in scoped.variants] == [("1", 20000, "G")]
    assert ("15", 90970444, "C") in {
        (v.contig, v.start, v.alt) for v in patient_normal.variants
    }
    # Deep-intergenic rows (1:45000..54950) were skipped prior to Variant construction.
    assert len(patient_normal.variants) == 2

    # GermlineProteomeOverlay built from exon-filtered single-pass context is identical
    # to one built from the full unfiltered VCF.
    full_vc = varcode.load_vcf(str(vcf_path), genome=grch38)
    overlay_fast = GermlineProteomeOverlay.from_variants(patient_normal)
    overlay_full = GermlineProteomeOverlay.from_variants(full_vc)
    assert overlay_fast is not None and overlay_full is not None
    assert overlay_fast._entries == overlay_full._entries
    assert "GTVCHSPVS" in overlay_fast.kmers(9, 9)


def test_load_scoped_germline_contexts_window_all_keeps_intergenic_in_one_pass(
    monkeypatch, tmp_path
):
    genome = cached_release(93)
    somatic = Variant("1", 20000, "A", "C", genome=genome)
    vcf_path = tmp_path / "all.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n##reference=GRCh38\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t20000\t.\tA\tG\t.\tPASS\t.\n"
        "1\t50000\t.\tC\tT\t.\tPASS\t.\n"
    )
    import varcode.vcf as varcode_vcf

    read_calls: list[str] = []
    orig_iter = varcode_vcf.iter_vcf_records

    def spy_iter(path):
        read_calls.append(str(path))
        return orig_iter(path)

    monkeypatch.setattr(varcode_vcf, "iter_vcf_records", spy_iter)
    args = SimpleNamespace(
        germline_vcf=str(vcf_path),
        germline_window_bp="all",
        germline_overlap="keep",
        include_filtered=False,
        genome=genome,
    )
    scoped, patient_normal = load_scoped_germline_contexts(args, [somatic])
    assert len(read_calls) == 1
    assert scoped is patient_normal
    assert {v.alt for v in patient_normal.variants} == {"G", "T"}


def test_load_scoped_germline_contexts_rejects_invalid_window_and_overlap_errors(tmp_path):
    genome = cached_release(93)
    somatic = Variant("1", 20000, "A", "C", genome=genome)
    vcf_path = tmp_path / "overlap.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n##reference=GRCh38\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t20000\t.\tA\tC,G\t.\tPASS\t.\n"
        "1\t69511\t.\tG\tT\t.\tPASS\t.\n"
    )
    bad_args = SimpleNamespace(
        germline_vcf=str(vcf_path),
        germline_window_bp="-5",
        germline_overlap="keep",
        include_filtered=False,
        genome=genome,
    )
    with pytest.raises(ValueError, match="nonnegative integer or all"):
        load_scoped_germline_contexts(bad_args, [somatic])

    drop_args = SimpleNamespace(
        germline_vcf=str(vcf_path),
        germline_window_bp=10000,
        germline_overlap="drop",
        include_filtered=False,
        genome=genome,
    )
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        scoped, patient_normal = load_scoped_germline_contexts(drop_args, [somatic])
    drop_warnings = [w for w in caught if "Dropping" in str(w.message)]
    assert len(drop_warnings) == 1
    assert [v.alt for v in scoped.variants] == ["G"]
    assert {v.alt for v in patient_normal.variants} == {"G", "T"}
