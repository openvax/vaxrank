"""Regression tests for CompactKmerIndex: exactness, atomic cache, corruption rejection, GC (#697)."""

from concurrent.futures import ThreadPoolExecutor
import gc
import gzip
from unittest.mock import patch

import numpy as np
import pytest

from vaxrank.compact_kmer_index import COMPACT_INDEX_MAGIC, CompactKmerIndex
from vaxrank.reference_proteome import (
    clear_reference_proteome_caches,
    kmer_set_index_path,
    load_kmer_set_index,
)
from .test_reference_proteome import create_mock_genome, create_mock_transcript


def _naive_kmer_set(proteins, min_len, max_len):
    return {
        seq[j : j + k]
        for seq in proteins
        for k in range(min_len, max_len + 1)
        for j in range(len(seq) - k + 1)
    }


def test_compact_set_operators_preserve_exact_members():
    index = CompactKmerIndex.from_proteins(["ABCD"], 2, 2)
    other = {"AB", "ABCDE"}
    assert index & other == {"AB"}
    assert index | other == {"AB", "BC", "CD", "ABCDE"}
    assert index - other == {"BC", "CD"}
    assert other - index == {"ABCDE"}
    assert index ^ other == {"BC", "CD", "ABCDE"}


def test_compact_index_matches_naive_set_below_and_above_4mer_threshold():
    """#697: exact set equivalence for both small (linear) and large (4-mer indexed) proteomes."""
    # Small proteome (< 64 KB -> direct bytes scan)
    small_proteins = ["MASIINFEKLGG", "GILGFVFTL", "SHORT", "MASIINFEKLGG", "ACDEFGHIK*U"]
    small_compact = CompactKmerIndex.from_proteins(small_proteins, 8, 10)
    small_exact = _naive_kmer_set(small_proteins, 8, 10)
    assert small_compact == small_exact
    assert len(small_compact) == len(small_exact)
    assert set(small_compact) == small_exact
    for kmer in small_exact:
        assert kmer in small_compact
    assert "WWWWWWWW" not in small_compact
    assert "SIINFEK" not in small_compact  # length 7 < min_len 8
    assert "MASIINFEKLG" not in small_compact  # length 11 > max_len 10
    assert "ACDEFGHIK*U" not in small_compact  # length 11
    assert "CDEFGHIK*U" in small_compact  # length 10 with non-A-Z char '*'
    assert 12345 not in small_compact

    # Large proteome (> 64 KB -> triggers vectorized 4-mer bucket index)
    rng = np.random.default_rng(7)
    alphabet = list("ACDEFGHIKLMNPQRSTVWY")
    large_proteins = [
        "".join(rng.choice(alphabet, size=400))
        for _ in range(220)
    ]
    large_proteins.append("ZZZSIINFEKLA*UZZZ")
    large_compact = CompactKmerIndex.from_proteins(large_proteins, 8, 11)
    assert large_compact.haystack_bytes >= 65_536

    # Verify hits across lengths 8..11 and misses, exercising the 4-mer bucket path.
    sample_hits = [
        large_proteins[i][pos : pos + k]
        for i in range(0, 220, 10)
        for pos in (0, 100, 389)
        for k in (8, 9, 10, 11)
    ]
    for peptide in sample_hits:
        assert peptide in large_compact
    assert "SIINFEKLA*U" in large_compact
    assert "WWWWWWWW" not in large_compact
    assert "YYYYYYYYY" not in large_compact
    assert "CCCCCCCCC" not in large_compact

    # Check exact equivalence on a subset of random negatives against naive search.
    joined = "\x00".join(large_proteins)
    for _ in range(200):
        probe = "".join(rng.choice(alphabet, size=int(rng.integers(8, 12))))
        assert (probe in large_compact) == (probe in joined)


def test_atomic_save_load_and_corrupt_artifact_rejection(tmp_path):
    """#697: atomic publication with SHA-256 checksum; truncated/corrupt files are rejected."""
    proteins = ["MASIINFEKLGGAA", "GILGFVFTLWWPP"]
    index = CompactKmerIndex.from_proteins(proteins, 8, 10)
    target = tmp_path / "cache" / "sample.pkl.gz"
    index.save_atomic(target)

    raw_payload = gzip.decompress(target.read_bytes())
    assert raw_payload.startswith(COMPACT_INDEX_MAGIC)
    restored = CompactKmerIndex.from_bytes_payload(
        raw_payload, expected_min_len=8, expected_max_len=10
    )
    assert restored == index

    # Corrupt a payload byte -> SHA-256 mismatch
    bad_payload = raw_payload[:-1] + bytes([raw_payload[-1] ^ 0xFF])
    with pytest.raises(ValueError, match="SHA-256 digest mismatch"):
        CompactKmerIndex.from_bytes_payload(bad_payload)

    # Truncate payload -> incomplete artifact rejected
    with pytest.raises(ValueError, match="Incomplete compact k-mer index"):
        CompactKmerIndex.from_bytes_payload(raw_payload[:-3])

    # Length bounds mismatch rejected
    with pytest.raises(ValueError, match="min_len mismatch"):
        CompactKmerIndex.from_bytes_payload(raw_payload, expected_min_len=9)

    # Corrupt cache file on disk causes load_kmer_set_index to reject & atomically rebuild
    genome = create_mock_genome([create_mock_transcript("T1", "ACDEFGHIKLMN")])
    clear_reference_proteome_caches()
    with patch("vaxrank.reference_proteome.get_cache_dir", return_value=str(tmp_path)):
        cache_path = kmer_set_index_path(genome, 8, 8)
        with open(cache_path, "wb") as handle:
            handle.write(b"not a valid gzip or pickle")
        rebuilt = load_kmer_set_index(genome, 8, 8)
        assert "ACDEFGHI" in rebuilt
        # Disk file is now a valid VXKMER01 archive
        assert gzip.decompress(open(cache_path, "rb").read()).startswith(COMPACT_INDEX_MAGIC)


def test_concurrent_readers_and_writers_see_consistent_index(tmp_path):
    """#697: concurrent cache writers/readers produce valid intact artifacts."""
    genome = create_mock_genome([
        create_mock_transcript("T1", "ACDEFGHIKLMNPQRSTVWY"),
        create_mock_transcript("T2", "MASIINFEKLGILGFVFTL"),
    ])

    def worker(_):
        clear_reference_proteome_caches()
        idx = load_kmer_set_index(genome, 8, 9)
        assert "ACDEFGHI" in idx
        assert "SIINFEKL" in idx
        assert "WWWWWWWW" not in idx
        return idx

    with patch("vaxrank.reference_proteome.get_cache_dir", return_value=str(tmp_path)):
        with ThreadPoolExecutor(max_workers=6) as pool:
            results = list(pool.map(worker, range(6)))
    assert all(r == results[0] for r in results)
    # No lingering .part temp files left behind
    assert list(tmp_path.glob("*.part")) == []


def test_compact_index_has_zero_per_kmer_gc_objects():
    """#697: indexing 100k+ k-mers adds no per-k-mer GC-tracked Python objects."""
    rng = np.random.default_rng(11)
    alphabet = list("ACDEFGHIKLMNPQRSTVWY")
    proteins = ["".join(rng.choice(alphabet, size=400)) for _ in range(250)]

    # Exclude the one-time compiler import from per-index object counts.
    warmed = CompactKmerIndex(b"ABCD" * 16384, 8, 11)
    assert "ABCDABCD" in warmed
    gc.collect()
    before_objects = len(gc.get_objects())
    index = CompactKmerIndex.from_proteins(proteins, 8, 11)
    # Trigger 4-mer index build via a query (~390k distinct k-mers across 8..11)
    assert proteins[0][:9] in index
    gc.collect()
    after_objects = len(gc.get_objects())

    # A Python set[str] for ~390k k-mers would add hundreds of thousands of objects;
    # CompactKmerIndex adds only a handful of wrapper/array objects.
    assert after_objects - before_objects < 1_000


def test_mapped_reuse_compares_ordered_sequences_even_when_kmer_sets_match(tmp_path):
    directory = tmp_path / "mapped"
    original = CompactKmerIndex(b"ABCDE\x00FEDCB\x00ABCDE", 3, 5)
    replacement = CompactKmerIndex(b"FEDCB\x00ABCDE\x00ABCDE", 3, 5)
    assert set(original) == set(replacement)
    original.save_mmap_dir(directory)
    first = CompactKmerIndex.load_mmap_dir(directory)
    manifest = directory / "manifest.json"
    old_inode = manifest.stat().st_ino
    original.save_mmap_dir(directory)
    assert manifest.stat().st_ino == old_inode

    replacement.save_mmap_dir(directory)
    second = CompactKmerIndex.load_mmap_dir(directory, verify_checksum=True)
    assert second.matching_entry_indices("ABCDE") == {1, 2}
    assert second.entry_sequence_bytes(-1) == b"ABCDE"
    assert first.matching_entry_indices("ABCDE") == {0, 2}
    assert second.matching_entry_indices("CBAB") == set()
    assert "CBAB" not in second


def test_source_sequences_preserve_order_duplicates_and_set_bounds():
    proteins = ["MASIINFEKL", "SIINFEKM", "MASIINFEKL"]
    source = CompactKmerIndex.from_source_sequences(proteins)
    assert [source.entry_sequence(i) for i in range(source.num_entries())] == proteins
    assert source.matching_entry_indices("SIINFEKL") == {0, 2}
    bounded = CompactKmerIndex(source.sequences, 8, 9)
    assert "SIINFEK" not in bounded
    assert bounded.matching_entry_indices("SIINFEK") == {0, 1, 2}
    assert set(bounded) == _naive_kmer_set(proteins, 8, 9)
    assert "FEKLSIIN" not in bounded
    with pytest.raises(ValueError, match="NUL"):
        CompactKmerIndex.from_source_sequences(["A\x00B"])
