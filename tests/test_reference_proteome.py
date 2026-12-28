# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""
Tests for the ReferenceProteome set-based kmer index.
"""

import os
import pickle
import tempfile
from unittest.mock import MagicMock, patch

from pyensembl import EnsemblRelease, Genome
import pytest

from vaxrank.reference_proteome import (
    ReferenceProteome,
    build_kmer_set_index,
    extract_kmers,
    genome_protein_dict,
    load_kmer_set_index,
    kmer_set_index_path,
    get_cache_dir,
    DEFAULT_MIN_KMER_LENGTH,
    DEFAULT_MAX_KMER_LENGTH,
    clear_reference_proteome_caches,
    cta_source_gene_ids_for_genome,
    ensembl_dataset_cache_identity,
    oncoref_cta_source_gene_ids,
    resolve_reference_kmer_lengths,
    self_reference_matches,
)
from vaxrank.vaccine_antigen import (
    ANTIGEN_KIND_CTA,
    ATTESTATION_ADMITTED,
    AminoAcidInterval,
    TargetableMask,
    TumorSpecificityAttestation,
    VaccineAntigen,
)

from .common import eq_, ok_


# =============================================================================
# Mock Genome and Transcript for Testing
# =============================================================================

def create_mock_transcript(transcript_id, protein_sequence, is_protein_coding=True,
                           gene_id=None, biotype=None):
    """Create a mock transcript object"""
    transcript = MagicMock()
    transcript.id = transcript_id
    transcript.transcript_id = transcript_id
    transcript.protein_sequence = protein_sequence
    transcript.is_protein_coding = is_protein_coding
    transcript.biotype = biotype or ("protein_coding" if is_protein_coding else "nonsense_mediated_decay")
    transcript.gene_id = gene_id or f"GENE_{transcript_id}"
    transcript.gene_name = transcript.gene_id
    transcript.protein_id = f"PROTEIN_{transcript_id}"
    return transcript


def create_mock_genome(transcripts, species_name="test_species", release=100):
    """Create a mock genome object"""
    genome = MagicMock()
    genome.transcripts.return_value = transcripts
    genome.species = MagicMock()
    genome.species.latin_name = species_name
    genome.release = release
    return genome


# =============================================================================
# ReferenceProteome Basic Tests
# =============================================================================

def test_resolve_reference_kmer_lengths_precedence():
    assert resolve_reference_kmer_lengths(None, None, [11, 9, 10]) == (9, 11)
    assert resolve_reference_kmer_lengths(8, None, [9, 10]) == (8, 10)
    assert resolve_reference_kmer_lengths(None, 12, [9, 10]) == (9, 12)
    assert resolve_reference_kmer_lengths(8, 12, [9, 10]) == (8, 12)
    assert resolve_reference_kmer_lengths(None, None, None) == (
        DEFAULT_MIN_KMER_LENGTH,
        DEFAULT_MAX_KMER_LENGTH,
    )


def test_none_genome():
    """Test ReferenceProteome with None genome"""
    ref = ReferenceProteome(None)
    ok_(not ref.contains("ANYSEQ"))
    ok_(not ref.contains("MADEUP"))


def test_contains_basic():
    """Test basic contains functionality with mock genome"""
    # Create a simple protein: "ABCDEFGHIJKLMNOP"
    transcripts = [
        create_mock_transcript("T1", "ABCDEFGHIJKLMNOP"),
    ]
    genome = create_mock_genome(transcripts)

    with patch('vaxrank.reference_proteome.load_kmer_set_index') as mock_load:
        # Manually create the kmer set for this protein
        kmers = set()
        protein = "ABCDEFGHIJKLMNOP"
        for k in range(8, 16):
            for i in range(len(protein) - k + 1):
                kmers.add(protein[i:i+k])
        mock_load.return_value = kmers

        ref = ReferenceProteome(genome)

        # 8-mers that should exist
        ok_(ref.contains("ABCDEFGH"))
        ok_(ref.contains("BCDEFGHI"))
        ok_(ref.contains("IJKLMNOP"))

        # 9-mers that should exist
        ok_(ref.contains("ABCDEFGHI"))
        ok_(ref.contains("HIJKLMNOP"))

        # Should not exist (not in protein)
        ok_(not ref.contains("ZZZZZZZZ"))
        ok_(not ref.contains("QRSTUVWX"))


# =============================================================================
# build_kmer_set_index Tests
# =============================================================================

def test_build_kmer_set_single_protein():
    """Test building kmer index from single protein"""
    transcripts = [
        create_mock_transcript("T1", "ABCDEFGHIJKLMNOP"),
    ]
    genome = create_mock_genome(transcripts)

    kmers = build_kmer_set_index(genome, min_len=8, max_len=10)

    # Check some expected 8-mers
    ok_("ABCDEFGH" in kmers)
    ok_("BCDEFGHI" in kmers)
    ok_("IJKLMNOP" in kmers)

    # Check some expected 9-mers
    ok_("ABCDEFGHI" in kmers)
    ok_("HIJKLMNOP" in kmers)

    # Check some expected 10-mers
    ok_("ABCDEFGHIJ" in kmers)
    ok_("GHIJKLMNOP" in kmers)

    # 11-mers should NOT be included (max_len=10)
    ok_("ABCDEFGHIJK" not in kmers)


def test_build_kmer_set_multiple_proteins():
    """Test building kmer index from multiple proteins"""
    transcripts = [
        create_mock_transcript("T1", "AAAAAAAA"),  # Simple protein
        create_mock_transcript("T2", "BBBBBBBB"),  # Another simple protein
    ]
    genome = create_mock_genome(transcripts)

    kmers = build_kmer_set_index(genome, min_len=8, max_len=8)

    ok_("AAAAAAAA" in kmers)
    ok_("BBBBBBBB" in kmers)
    ok_("CCCCCCCC" not in kmers)


def test_build_kmer_set_includes_annotated_noncanonical_translations():
    """Biotype does not veto a sequence actually in the protein reference."""
    transcripts = [
        create_mock_transcript("T1", "ABCDEFGH", is_protein_coding=True),
        create_mock_transcript("T2", "ZZZZZZZZ", is_protein_coding=False),
    ]
    genome = create_mock_genome(transcripts)

    kmers = build_kmer_set_index(genome, min_len=8, max_len=8)

    ok_("ABCDEFGH" in kmers)
    ok_("ZZZZZZZZ" in kmers)


def test_build_kmer_set_skip_none_protein_sequence():
    """Test that transcripts with None protein sequence are skipped"""
    transcripts = [
        create_mock_transcript("T1", "ABCDEFGH"),
        create_mock_transcript("T2", None),  # No protein sequence
    ]
    genome = create_mock_genome(transcripts)

    kmers = build_kmer_set_index(genome, min_len=8, max_len=8)

    ok_("ABCDEFGH" in kmers)
    # Should not raise error, just skip the None protein


def test_build_kmer_set_short_protein():
    """Test handling protein shorter than min kmer length"""
    transcripts = [
        create_mock_transcript("T1", "ABCDE"),  # Only 5 aa, shorter than min_len=8
    ]
    genome = create_mock_genome(transcripts)

    kmers = build_kmer_set_index(genome, min_len=8, max_len=10)

    # Should be empty since protein is too short
    eq_(len(kmers), 0)


def test_build_kmer_set_custom_kmer_lengths():
    """Test building index with custom kmer length range"""
    transcripts = [
        create_mock_transcript("T1", "ABCDEFGHIJKLMNOPQRST"),  # 20 aa
    ]
    genome = create_mock_genome(transcripts)

    # Only 5-mers
    kmers = build_kmer_set_index(genome, min_len=5, max_len=5)

    ok_("ABCDE" in kmers)
    ok_("FGHIJ" in kmers)
    ok_("ABCDEF" not in kmers)  # 6-mer, not included


def test_build_kmer_set_overlapping_kmers():
    """Test that all overlapping kmers are captured"""
    transcripts = [
        create_mock_transcript("T1", "ABCDEFGHIJ"),  # 10 aa
    ]
    genome = create_mock_genome(transcripts)

    kmers = build_kmer_set_index(genome, min_len=8, max_len=8)

    # There should be 3 8-mers: positions 0-7, 1-8, 2-9
    ok_("ABCDEFGH" in kmers)
    ok_("BCDEFGHI" in kmers)
    ok_("CDEFGHIJ" in kmers)
    eq_(len(kmers), 3)


# =============================================================================
# load_kmer_set_index Tests
# =============================================================================

def test_load_kmer_set_builds_index_when_not_cached():
    """Test that index is built when cache doesn't exist"""
    transcripts = [
        create_mock_transcript("T1", "ABCDEFGHIJ"),
    ]
    genome = create_mock_genome(transcripts, species_name="test_species", release=100)

    with tempfile.TemporaryDirectory() as tmpdir:
        with patch('vaxrank.reference_proteome.get_cache_dir', return_value=tmpdir):
            kmers = load_kmer_set_index(genome, min_len=8, max_len=8)

            # Should contain expected kmers
            ok_("ABCDEFGH" in kmers)

            # Cache file should now exist (compressed)
            cache_path = kmer_set_index_path(genome, 8, 8)
            ok_(os.path.exists(cache_path))


def test_load_kmer_set_loads_from_cache_when_exists():
    """Test that index is loaded from disk cache when it exists"""
    with tempfile.TemporaryDirectory() as tmpdir:
        # Pre-create a cache file
        cached_kmers = {"CACHED01", "CACHED02"}
        genome = create_mock_genome([], species_name="test_species", release=100)
        with patch('vaxrank.reference_proteome.get_cache_dir', return_value=tmpdir):
            cache_path = kmer_set_index_path(genome, 8, 8).removesuffix(".gz")
        with open(cache_path, 'wb') as f:
            pickle.dump(cached_kmers, f)

        # Clear in-memory cache to test disk cache loading
        clear_reference_proteome_caches()

        with patch('vaxrank.reference_proteome.get_cache_dir', return_value=tmpdir):
            # Should load from disk cache, not build new index
            kmers = load_kmer_set_index(genome, min_len=8, max_len=8)

            ok_("CACHED01" in kmers)
            ok_("CACHED02" in kmers)


def test_load_kmer_set_force_reload_rebuilds_index():
    """Test that force_reload=True rebuilds index even if cached"""
    transcripts = [
        create_mock_transcript("T1", "NEWPROTEIN"),  # New protein
    ]
    genome = create_mock_genome(transcripts, species_name="test_species", release=100)

    with tempfile.TemporaryDirectory() as tmpdir:
        # Pre-create a cache file with different content
        cached_kmers = {"OLDKMERS"}
        with patch('vaxrank.reference_proteome.get_cache_dir', return_value=tmpdir):
            cache_path = kmer_set_index_path(genome, 8, 8).removesuffix(".gz")
        with open(cache_path, 'wb') as f:
            pickle.dump(cached_kmers, f)

        with patch('vaxrank.reference_proteome.get_cache_dir', return_value=tmpdir):
            # With force_reload, should rebuild from genome
            kmers = load_kmer_set_index(genome, min_len=8, max_len=8, force_reload=True)

            # Should have new kmers, not old cached ones
            ok_("OLDKMERS" not in kmers)
            ok_("NEWPROTE" in kmers)  # 8-mer from "NEWPROTEIN"


# =============================================================================
# kmer_set_index_path Tests
# =============================================================================

def test_kmer_set_index_path_format():
    """Test that path is formatted correctly"""
    genome = create_mock_genome([], species_name="homo_sapiens", release=104)

    with patch('vaxrank.reference_proteome.get_cache_dir', return_value="/cache"):
        path = kmer_set_index_path(genome, min_len=8, max_len=15)

        import hashlib
        digest = hashlib.sha256(b"").hexdigest()
        eq_(path, "/cache/content_annotated-protein-sequences-v2_identity-1_%s_kmer_set_8_15.pkl.gz" % digest)


def test_reference_cache_separates_content_with_same_species_release(tmp_path, monkeypatch):
    monkeypatch.setenv("VAXRANK_REF_PEPTIDES_DIR", str(tmp_path))
    first = create_mock_genome([create_mock_transcript("T1", "ACDEFGHIKL")])
    second = create_mock_genome([create_mock_transcript("T1", "LMNPQRSTVW")])
    assert kmer_set_index_path(first, 8, 8) != kmer_set_index_path(second, 8, 8)
    a = load_kmer_set_index(first, 8, 8)
    b = load_kmer_set_index(second, 8, 8)
    assert "ACDEFGHI" in a and "ACDEFGHI" not in b
    assert "LMNPQRST" in b and "LMNPQRST" not in a
    clear_reference_proteome_caches()
    assert load_kmer_set_index(first, 8, 8) == a
    assert load_kmer_set_index(second, 8, 8) == b


def test_legacy_species_only_cache_is_not_trusted(tmp_path, monkeypatch):
    monkeypatch.setenv("VAXRANK_REF_PEPTIDES_DIR", str(tmp_path))
    clear_reference_proteome_caches()
    genome = create_mock_genome([create_mock_transcript("T1", "ACDEFGHIKL")])
    with (tmp_path / "test_species_100_kmer_set_8_8.pkl").open("wb") as f:
        pickle.dump({"WRONGSEQ"}, f)
    assert "WRONGSEQ" not in load_kmer_set_index(genome, 8, 8)
    assert "ACDEFGHI" in load_kmer_set_index(genome, 8, 8)


def test_offline_pyensembl_genome_can_index_real_sid_reference(tmp_path, monkeypatch):
    from .osteosarc_helpers import load_osteosarc

    monkeypatch.setenv("VAXRANK_REF_PEPTIDES_DIR", str(tmp_path / "kmers"))
    variants, _, _ = load_osteosarc(tmp_path)
    genome = variants["DYNC1H1"].genome
    assert isinstance(genome, Genome)
    assert getattr(genome, "species", None) is None and not hasattr(genome, "release")
    reference = ReferenceProteome(genome, min_kmer_length=9, max_kmer_length=9)
    assert reference.contains("KRFHATVSF")
    assert not reference.contains("KRFHATISF")
    clear_reference_proteome_caches()
    reloaded = ReferenceProteome(genome, min_kmer_length=9, max_kmer_length=9)
    assert reloaded.contains("KRFHATVSF")
    assert not reloaded.contains("KRFHATISF")


def test_kmer_set_index_path_different_kmer_lengths():
    """Test that different kmer lengths produce different paths"""
    genome = create_mock_genome([], species_name="test", release=1)

    with patch('vaxrank.reference_proteome.get_cache_dir', return_value="/cache"):
        path1 = kmer_set_index_path(genome, min_len=8, max_len=15)
        path2 = kmer_set_index_path(genome, min_len=9, max_len=12)

        ok_(path1 != path2)
        ok_("8_15" in path1)
        ok_("9_12" in path2)


# =============================================================================
# ReferenceProteome.contains() Tests
# =============================================================================

def test_reference_proteome_contains_exact_kmer():
    """Test contains with exact kmer match"""
    with patch('vaxrank.reference_proteome.load_kmer_set_index') as mock_load:
        mock_load.return_value = {"PEPTIDE1", "PEPTIDE2", "PEPTIDE3"}

        genome = create_mock_genome([])
        ref = ReferenceProteome(genome)

        ok_(ref.contains("PEPTIDE1"))
        ok_(ref.contains("PEPTIDE2"))
        ok_(not ref.contains("NOTFOUND"))


def test_reference_proteome_contains_empty_string():
    """Test contains with empty string"""
    with patch('vaxrank.reference_proteome.load_kmer_set_index') as mock_load:
        mock_load.return_value = {"PEPTIDE1"}

        genome = create_mock_genome([])
        ref = ReferenceProteome(genome)

        ok_(not ref.contains(""))


def test_reference_proteome_contains_case_sensitive():
    """Test that contains is case-sensitive"""
    with patch('vaxrank.reference_proteome.load_kmer_set_index') as mock_load:
        mock_load.return_value = {"PEPTIDE1"}

        genome = create_mock_genome([])
        ref = ReferenceProteome(genome)

        ok_(ref.contains("PEPTIDE1"))
        ok_(not ref.contains("peptide1"))
        ok_(not ref.contains("Peptide1"))


# =============================================================================
# ReferenceProteome custom kmer lengths Tests
# =============================================================================

def test_reference_proteome_custom_min_max_kmer_length():
    """Test ReferenceProteome with custom min/max kmer lengths"""
    transcripts = [
        create_mock_transcript("T1", "ABCDEFGHIJKLMNOP"),
    ]
    genome = create_mock_genome(transcripts)

    with tempfile.TemporaryDirectory() as tmpdir:
        with patch('vaxrank.reference_proteome.get_cache_dir', return_value=tmpdir):
            # Only index 10-12 mers
            ref = ReferenceProteome(genome, min_kmer_length=10, max_kmer_length=12)

            # 10-mer should be found
            ok_(ref.contains("ABCDEFGHIJ"))

            # 8-mer should NOT be found (below min length)
            # Note: contains() just checks set membership, it doesn't validate length
            ok_(not ref.contains("ABCDEFGH"))


def test_reference_proteome_kmer_length_attributes():
    """Test that kmer length attributes are set correctly"""
    with patch('vaxrank.reference_proteome.load_kmer_set_index') as mock_load:
        mock_load.return_value = set()

        genome = create_mock_genome([])
        ref = ReferenceProteome(genome, min_kmer_length=9, max_kmer_length=14)

        eq_(ref.min_kmer_length, 9)
        eq_(ref.max_kmer_length, 14)


# =============================================================================
# Default values Tests
# =============================================================================

def test_default_kmer_lengths():
    """Test that default kmer lengths are correct"""
    eq_(DEFAULT_MIN_KMER_LENGTH, 8)
    eq_(DEFAULT_MAX_KMER_LENGTH, 15)


def test_default_kmer_lengths_used():
    """Test that defaults are used when not specified"""
    with patch('vaxrank.reference_proteome.load_kmer_set_index') as mock_load:
        mock_load.return_value = set()

        genome = create_mock_genome([])
        ref = ReferenceProteome(genome)

        eq_(ref.min_kmer_length, DEFAULT_MIN_KMER_LENGTH)
        eq_(ref.max_kmer_length, DEFAULT_MAX_KMER_LENGTH)


# =============================================================================
# Kmer set uniqueness Tests
# =============================================================================

def test_duplicate_kmers_deduplicated():
    """Test that duplicate kmers from multiple transcripts are deduplicated"""
    # Two transcripts with overlapping sequences
    transcripts = [
        create_mock_transcript("T1", "ABCDEFGH"),
        create_mock_transcript("T2", "ABCDEFGH"),  # Same protein
    ]
    genome = create_mock_genome(transcripts)

    kmers = build_kmer_set_index(genome, min_len=8, max_len=8)

    # Should only have one copy of the kmer
    eq_(len(kmers), 1)
    ok_("ABCDEFGH" in kmers)


def test_partial_overlap_both_captured():
    """Test that partially overlapping proteins both contribute kmers"""
    transcripts = [
        create_mock_transcript("T1", "ABCDEFGHIJ"),  # Ends with CDEFGHIJ
        create_mock_transcript("T2", "CDEFGHIJKL"),  # Starts with CDEFGHIJ, adds KL
    ]
    genome = create_mock_genome(transcripts)

    kmers = build_kmer_set_index(genome, min_len=8, max_len=8)

    # From T1
    ok_("ABCDEFGH" in kmers)
    # Shared
    ok_("CDEFGHIJ" in kmers)
    # From T2
    ok_("DEFGHIJK" in kmers)
    ok_("EFGHIJKL" in kmers)


# =============================================================================
# get_cache_dir Tests
# =============================================================================

def test_cache_dir_created():
    """Cache resolution is read-only by default, honors OPENVAX_DATA_CACHE, and creates only on create=True."""
    import datacache

    with tempfile.TemporaryDirectory() as tmpdir:
        platform_root = os.path.join(tmpdir, "platform")
        shared_root = os.path.join(tmpdir, "shared")

        with patch.dict(os.environ, {}, clear=False):
            os.environ.pop("VAXRANK_REF_PEPTIDES_DIR", None)
            os.environ.pop("OPENVAX_DATA_CACHE", None)
            cache_fn_attr = (
                "platform_cache_dir"
                if hasattr(datacache.common, "platform_cache_dir")
                else "_platform_cache_dir"
            )
            with patch.object(
                datacache.common,
                cache_fn_attr,
                side_effect=lambda name: os.path.join(platform_root, name),
            ):
                # Default is read-only and lands under shared openvax platform cache
                result = get_cache_dir()
                eq_(result, os.path.join(platform_root, "openvax", "vaxrank"))
                ok_(not os.path.exists(result))

                # Legacy platform dir stays put when populated
                legacy = os.path.join(platform_root, "vaxrank")
                os.makedirs(legacy, exist_ok=True)
                with open(os.path.join(legacy, "index.pkl.gz"), "wb") as handle:
                    handle.write(b"old")
                eq_(get_cache_dir(), legacy)

                # OPENVAX_DATA_CACHE takes precedence over platform/legacy
                os.environ["OPENVAX_DATA_CACHE"] = shared_root
                shared_target = os.path.join(shared_root, "vaxrank")
                eq_(get_cache_dir(), shared_target)
                ok_(not os.path.exists(shared_target))

                # create=True explicitly creates the directory
                eq_(get_cache_dir(create=True), shared_target)
                ok_(os.path.exists(shared_target))


# =============================================================================
# extract_kmers Tests
# =============================================================================

def test_extract_kmers_basic():
    seqs = ["ABCDEF"]
    kmers = extract_kmers(seqs, min_len=3, max_len=4)
    assert "ABC" in kmers
    assert "BCD" in kmers
    assert "ABCD" in kmers
    assert "CDEF" in kmers
    assert "AB" not in kmers  # too short
    assert "ABCDE" not in kmers  # too long


def test_extract_kmers_empty():
    assert extract_kmers([], min_len=8, max_len=10) == set()
    assert extract_kmers(["AB"], min_len=8, max_len=10) == set()


def test_extract_kmers_deduplicates():
    # Same kmer from two proteins
    seqs = ["ABCDEFGH", "XXABCDEFGHXX"]
    kmers = extract_kmers(seqs, min_len=8, max_len=8)
    assert "ABCDEFGH" in kmers


# =============================================================================
# genome_protein_dict Tests
# =============================================================================

def test_genome_protein_dict_basic():
    t1 = create_mock_transcript("T1", "ABCDEF", gene_id="G1")
    t2 = create_mock_transcript("T2", "GHIJKL", gene_id="G2")
    genome = create_mock_genome([t1, t2])
    proteins = genome_protein_dict(genome)
    assert proteins == {"T1": "ABCDEF", "T2": "GHIJKL"}


def test_genome_protein_dict_excludes_gene_ids():
    t1 = create_mock_transcript("T1", "ABCDEF", gene_id="G1")
    t2 = create_mock_transcript("T2", "GHIJKL", gene_id="G2")
    t3 = create_mock_transcript("T3", "MNOPQR", gene_id="G1")
    genome = create_mock_genome([t1, t2, t3])
    proteins = genome_protein_dict(genome, exclude_gene_ids={"G1"})
    assert "T1" not in proteins
    assert "T3" not in proteins
    assert proteins == {"T2": "GHIJKL"}


def test_genome_protein_dict_includes_annotated_noncanonical_translations():
    t1 = create_mock_transcript("T1", "ABCDEF", gene_id="G1")
    t2 = create_mock_transcript("T2", "GHIJKL", gene_id="G2", is_protein_coding=False)
    genome = create_mock_genome([t1, t2])
    proteins = genome_protein_dict(genome)
    assert "T1" in proteins
    assert proteins["T2"] == "GHIJKL"


def test_genome_protein_dict_exclude_unknown_gene_id():
    """Excluding a gene ID not in the genome should be a harmless no-op."""
    t1 = create_mock_transcript("T1", "ABCDEF", gene_id="G1")
    genome = create_mock_genome([t1])

    proteins = genome_protein_dict(genome, exclude_gene_ids={"NONEXISTENT"})
    assert "T1" in proteins


def test_genome_protein_dict_normalizes_versioned_gene_ids():
    t1 = create_mock_transcript("T1", "ABCDEF", gene_id="G1.7")
    genome = create_mock_genome([t1])

    proteins = genome_protein_dict(genome, exclude_gene_ids={"G1"})

    assert proteins == {}


# =============================================================================
# ReferenceProteome.from_sequences Tests
# =============================================================================

def test_from_sequences_basic():
    proteins = {"P1": "ABCDEFGHIJ", "P2": "KLMNOPQRST"}
    ref = ReferenceProteome.from_sequences(proteins, min_kmer_length=8, max_kmer_length=10)
    assert ref.contains("ABCDEFGH")    # 8-mer
    assert ref.contains("ABCDEFGHIJ")  # 10-mer
    assert ref.contains("KLMNOPQR")    # 8-mer from P2
    assert not ref.contains("ZZZZZ")   # not in proteome


def test_from_sequences_empty():
    ref = ReferenceProteome.from_sequences({})
    assert not ref.contains("ANYTHING")


def test_from_sequences_derives_kmer_lengths_from_epitopes():
    proteins = {"P1": "ABCDEFGHIJKLMNOP"}
    ref = ReferenceProteome.from_sequences(proteins, epitope_lengths=[9, 10, 11])
    assert ref.min_kmer_length == 9
    assert ref.max_kmer_length == 11
    assert ref.contains("ABCDEFGHI")     # 9-mer: yes
    assert ref.contains("ABCDEFGHIJK")   # 11-mer: yes
    assert not ref.contains("ABCDEFGH")  # 8-mer: not indexed


def test_from_sequences_explicit_overrides_epitope_lengths():
    proteins = {"P1": "ABCDEFGHIJKLMNOP"}
    ref = ReferenceProteome.from_sequences(
        proteins, min_kmer_length=8, max_kmer_length=8, epitope_lengths=[9, 10, 11])
    assert ref.min_kmer_length == 8
    assert ref.max_kmer_length == 8
    assert ref.contains("ABCDEFGH")       # 8-mer: yes
    assert not ref.contains("ABCDEFGHI")  # 9-mer: not indexed


def test_from_sequences_defaults_when_no_epitope_lengths():
    proteins = {"P1": "ABCDEFGHIJKLMNOP"}
    ref = ReferenceProteome.from_sequences(proteins)
    assert ref.min_kmer_length == DEFAULT_MIN_KMER_LENGTH
    assert ref.max_kmer_length == DEFAULT_MAX_KMER_LENGTH


# =============================================================================
# ReferenceProteome.from_genome Tests
# =============================================================================

def test_from_genome_basic():
    t1 = create_mock_transcript("T1", "ABCDEFGHIJ", gene_id="G1")
    genome = create_mock_genome([t1])
    ref = ReferenceProteome.from_genome(genome, min_kmer_length=8, max_kmer_length=8)
    assert ref.contains("ABCDEFGH")
    assert ref.genome is genome


def test_from_genome_with_exclude_gene_ids():
    t1 = create_mock_transcript("T1", "ABCDEFGHIJ", gene_id="G1")
    t2 = create_mock_transcript("T2", "KLMNOPQRST", gene_id="G2")
    genome = create_mock_genome([t1, t2])
    ref = ReferenceProteome.from_genome(
        genome, exclude_gene_ids={"G1"}, min_kmer_length=8, max_kmer_length=8)
    assert not ref.contains("ABCDEFGH")  # G1 excluded
    assert ref.contains("KLMNOPQR")      # G2 still there


def test_from_genome_with_exclude_cta_genes():
    prame_gene_id = "ENSG00000185686"
    t1 = create_mock_transcript("T1", "ABCDEFGHIJ", gene_id=prame_gene_id)
    t2 = create_mock_transcript("T2", "KLMNOPQRST", gene_id="ENSG00000099999")
    genome = create_mock_genome([t1, t2], species_name="Homo sapiens")
    with patch(
            "oncoref.cta_annotation_gene_ids",
            return_value=frozenset({prame_gene_id})):
        ref = ReferenceProteome.from_genome(
            genome, exclude_cta_genes=True,
            min_kmer_length=8, max_kmer_length=8)

    assert not ref.contains("ABCDEFGH")  # CTA gene excluded
    assert ref.contains("KLMNOPQR")
    assert ref.excluded_gene_ids == frozenset({prame_gene_id})


def test_oncoref_cta_source_universe_includes_prame():
    """PRAME must never re-enter the negative self source set."""
    assert "ENSG00000185686" in oncoref_cta_source_gene_ids()


def test_cta_source_exclusion_is_human_only():
    genome = create_mock_genome([], species_name="Mus musculus")
    with patch("oncoref.cta_annotation_gene_ids") as load_ctas:
        with pytest.raises(ValueError, match='require a human reference'):
            cta_source_gene_ids_for_genome(genome)
    load_ctas.assert_not_called()


def test_cta_shared_sequence_remains_self_through_non_cta_gene():
    """Removing a CTA source gene must not remove a shared non-CTA peptide."""
    prame_gene_id = "ENSG00000185686"
    shared = "ACDEFGHIKL"
    cta = create_mock_transcript("CTA_TX", shared, gene_id=prame_gene_id)
    non_cta = create_mock_transcript("SELF_TX", shared, gene_id="ENSG_NON_CTA")
    genome = create_mock_genome(
        [cta, non_cta], species_name="Homo sapiens", release=111)
    with patch(
            "oncoref.cta_annotation_gene_ids",
            return_value=frozenset({prame_gene_id})):
        ref = ReferenceProteome.from_genome(
            genome, exclude_cta_genes=True,
            min_kmer_length=8, max_kmer_length=8)

    assert ref.contains("ACDEFGHI")


def test_self_reference_matches_preserve_retained_source_provenance():
    prame_gene_id = "ENSG00000185686"
    prame = create_mock_transcript(
        "PRAME_TX", "ACDEFGHIKL", gene_id=prame_gene_id
    )
    retained_1 = create_mock_transcript(
        "SELF_TX_1", "MACDEFGHIV", gene_id="ENSG_SELF_1"
    )
    retained_2 = create_mock_transcript(
        "SELF_TX_2", "ACDEFGHIMN", gene_id="ENSG_SELF_2"
    )
    genome = create_mock_genome(
        [prame, retained_2, retained_1],
        species_name="Homo sapiens",
        release=114,
    )
    antigen = VaccineAntigen(
        kind=ANTIGEN_KIND_CTA,
        amino_acids=prame.protein_sequence,
        targetable_mask=TargetableMask((AminoAcidInterval(0, 10),)),
        tumor_specificity=TumorSpecificityAttestation(
            status=ATTESTATION_ADMITTED,
            evidence_kind="test",
            evidence_source="test fixture",
        ),
        self_reference_excluded_gene_ids=(prame_gene_id,),
        gene_id=prame_gene_id,
    )

    matches = self_reference_matches(
        ["ACDEFGHI", "CDEFGHIK"], antigen, genome
    )

    shared = matches["ACDEFGHI"]
    assert shared.occurs
    assert shared.source_provenance_complete
    assert shared.genome_release == "114"
    assert [source.gene_id for source in shared.sources] == [
        "ENSG_SELF_1",
        "ENSG_SELF_2",
    ]
    assert [source.transcript_id for source in shared.sources] == [
        "SELF_TX_1",
        "SELF_TX_2",
    ]
    assert [source.protein_id for source in shared.sources] == [
        "PROTEIN_SELF_TX_1",
        "PROTEIN_SELF_TX_2",
    ]
    assert all(source.gene_id != prame_gene_id for source in shared.sources)
    assert {source.species for source in shared.sources} == {"Homo sapiens"}
    assert type(shared).from_json(shared.to_json()) == shared

    prame_only = matches["CDEFGHIK"]
    assert not prame_only.occurs
    assert prame_only.source_provenance_complete
    assert prame_only.sources == ()
    assert prame_only.excluded_gene_ids == (prame_gene_id,)


def test_self_reference_matches_without_genome_are_explicitly_incomplete():
    antigen = VaccineAntigen(
        kind=ANTIGEN_KIND_CTA,
        amino_acids="ACDEFGHIKL",
        targetable_mask=TargetableMask((AminoAcidInterval(0, 10),)),
        tumor_specificity=TumorSpecificityAttestation(
            status=ATTESTATION_ADMITTED,
            evidence_kind="test",
            evidence_source="test fixture",
        ),
    )

    match = self_reference_matches(["ACDEFGHI"], antigen, None)["ACDEFGHI"]

    assert not match.occurs
    assert not match.source_provenance_complete
    assert match.sources == ()


def test_ensembl_source_snapshot_cache_tracks_resolved_source_files(tmp_path):
    clear_reference_proteome_caches()
    gtf_path = tmp_path / "test.gtf"
    protein_path = tmp_path / "test.fa"
    gtf_path.write_text("annotation-v1")
    protein_path.write_text("protein-v1")
    genome = Genome(
        reference_name="test-reference",
        annotation_name="test-annotation",
        annotation_version="1",
        gtf_path_or_url=str(gtf_path),
        protein_fasta_paths_or_urls=[str(protein_path)],
    )
    first_transcript = create_mock_transcript(
        "T1", "ACDEFGHIKL", gene_id="G1"
    )
    genome.transcripts = MagicMock(return_value=[first_transcript])
    antigen = VaccineAntigen(
        kind=ANTIGEN_KIND_CTA,
        amino_acids="ACDEFGHIKL",
        targetable_mask=TargetableMask((AminoAcidInterval(0, 10),)),
        tumor_specificity=TumorSpecificityAttestation(
            status=ATTESTATION_ADMITTED,
            evidence_kind="test",
            evidence_source="test fixture",
        ),
    )

    first = self_reference_matches(["ACDEFGHI"], antigen, genome)
    repeated = self_reference_matches(["ACDEFGHI"], antigen, genome)
    first_identity = ensembl_dataset_cache_identity(genome)

    assert first == repeated
    assert first["ACDEFGHI"].occurs
    assert genome.transcripts.call_count == 1
    assert len(first_identity) == 64
    assert ensembl_dataset_cache_identity(genome) == first_identity

    protein_path.write_text("protein-v2-with-different-size")
    genome.transcripts.return_value = [
        create_mock_transcript("T2", "LMNPQRSTVW", gene_id="G2")
    ]
    changed = self_reference_matches(["LMNPQRST"], antigen, genome)

    assert changed["LMNPQRST"].occurs
    assert changed["LMNPQRST"].sources[0].gene_id == "G2"
    assert genome.transcripts.call_count == 2
    assert ensembl_dataset_cache_identity(genome) != first_identity


def test_ensembl_dataset_identity_depends_on_content_not_install_path(tmp_path):
    identities = []
    for directory_name in ("first", "second"):
        directory = tmp_path / directory_name
        directory.mkdir()
        gtf_path = directory / "test.gtf"
        protein_path = directory / "test.fa"
        gtf_path.write_text("same-annotation")
        protein_path.write_text("same-proteins")
        genome = Genome(
            reference_name="test-reference",
            annotation_name="test-annotation",
            annotation_version="1",
            gtf_path_or_url=str(gtf_path),
            protein_fasta_paths_or_urls=[str(protein_path)],
        )
        identities.append(ensembl_dataset_cache_identity(genome))

    assert identities[0] == identities[1]
    assert ensembl_dataset_cache_identity(object()) is None


def _standard_release_with_local_sources(directory, release=93, with_dna=False):
    """Real subclass/remote definitions, resolved to tiny offline file inputs."""
    directory.mkdir()
    dna_path = directory / "genome.fa" if with_dna else None
    genome = EnsemblRelease(release, genome_fasta=str(dna_path) if dna_path else None)
    files = [directory / name for name in ("annotation.gtf", "cdna.fa", "ncrna.fa", "protein.fa")]
    if dna_path is not None:
        files.insert(0, dna_path)
    for path in files:
        path.write_text("original-" + path.name)
    genome.required_local_files = MagicMock(return_value=[str(p) for p in files])
    assert "gtf_path_or_url" not in genome.to_dict()
    return genome, files


def test_standard_ensembl_release_identity_is_content_based_and_release_specific(tmp_path):
    first, _ = _standard_release_with_local_sources(tmp_path / "first")
    relocated, _ = _standard_release_with_local_sources(tmp_path / "relocated")
    other_release, _ = _standard_release_with_local_sources(tmp_path / "other", release=92)
    identity = ensembl_dataset_cache_identity(first)
    assert identity is not None
    assert len(identity) == 64
    assert ensembl_dataset_cache_identity(relocated) == identity
    assert ensembl_dataset_cache_identity(other_release) != identity


@pytest.mark.parametrize("file_index", range(4))
def test_standard_ensembl_release_identity_tracks_every_required_file(tmp_path, file_index):
    genome, files = _standard_release_with_local_sources(tmp_path / "reference")
    original = ensembl_dataset_cache_identity(genome)
    assert original is not None
    files[file_index].write_text("changed-source-content")
    assert ensembl_dataset_cache_identity(genome) != original


def test_standard_ensembl_release_missing_file_does_not_claim_identity(tmp_path):
    genome, files = _standard_release_with_local_sources(tmp_path / "reference")
    assert ensembl_dataset_cache_identity(genome) is not None
    files[-1].unlink()
    assert ensembl_dataset_cache_identity(genome) is None


def test_standard_ensembl_release_reuses_source_snapshot(tmp_path):
    clear_reference_proteome_caches()
    genome, files = _standard_release_with_local_sources(tmp_path / "reference")
    genome.transcripts = MagicMock(return_value=[create_mock_transcript("T1", "ACDEFGHIKL", gene_id="G1")])
    antigen = VaccineAntigen(
        kind="mutation", amino_acids="ACDEFGHIKL",
        targetable_mask=TargetableMask((AminoAcidInterval(0, 1),)),
        tumor_specificity=TumorSpecificityAttestation(
            status=ATTESTATION_ADMITTED, evidence_kind="test", evidence_source="offline fixture"))
    first = self_reference_matches(["ACDEFGHI"], antigen, genome)
    assert self_reference_matches(["ACDEFGHI"], antigen, genome) == first
    assert genome.transcripts.call_count == 1
    files[-1].write_text("changed-protein-file")
    genome.transcripts.return_value = [create_mock_transcript("T2", "LMNPQRSTVW", gene_id="G2")]
    changed = self_reference_matches(["LMNPQRST"], antigen, genome)
    assert changed["LMNPQRST"].sources[0].gene_id == "G2"
    assert genome.transcripts.call_count == 2


def test_filtered_reference_proteome_is_cached_per_genome_and_policy():
    clear_reference_proteome_caches()
    t1 = create_mock_transcript("T1", "ABCDEFGHIJ", gene_id="G1")
    t2 = create_mock_transcript("T2", "KLMNOPQRST", gene_id="G2")
    genome = create_mock_genome([t1, t2], release=112)
    with patch(
            "vaxrank.reference_proteome.extract_kmers",
            wraps=extract_kmers) as extract:
        first = ReferenceProteome.from_genome(
            genome, exclude_gene_ids={"G1"},
            min_kmer_length=8, max_kmer_length=8)
        second = ReferenceProteome.from_genome(
            genome, exclude_gene_ids={"G1"},
            min_kmer_length=8, max_kmer_length=8)

    assert not first.contains("ABCDEFGH")
    assert second.contains("KLMNOPQR")
    assert extract.call_count == 1

    clear_reference_proteome_caches()
    with patch(
            "vaxrank.reference_proteome.extract_kmers",
            wraps=extract_kmers) as extract_after_clear:
        ReferenceProteome.from_genome(
            genome, exclude_gene_ids={"G1"},
            min_kmer_length=8, max_kmer_length=8)
    assert extract_after_clear.call_count == 1


def test_filtered_cache_is_keyed_by_protein_content_and_policy():
    clear_reference_proteome_caches()
    first = create_mock_genome([
        create_mock_transcript("T1", "ACDEFGHIKL", gene_id="G1")
    ], release=113)
    second = create_mock_genome([
        create_mock_transcript("T2", "LMNPQRSTVW", gene_id="G2")
    ], release=113)
    equivalent = create_mock_genome([
        create_mock_transcript("T1", "ACDEFGHIKL", gene_id="G1")
    ], release=999)

    with patch(
            "vaxrank.reference_proteome.extract_kmers",
            wraps=extract_kmers) as extract:
        first_ref = ReferenceProteome.from_genome(
            first, exclude_gene_ids={"IGNORED"},
            min_kmer_length=8, max_kmer_length=8)
        second_ref = ReferenceProteome.from_genome(
            second, exclude_gene_ids={"IGNORED"},
            min_kmer_length=8, max_kmer_length=8)
        equivalent_ref = ReferenceProteome.from_genome(
            equivalent, exclude_gene_ids={"IGNORED"},
            min_kmer_length=8, max_kmer_length=8)

    assert first_ref.contains("ACDEFGHI")
    assert not first_ref.contains("LMNPQRST")
    assert second_ref.contains("LMNPQRST")
    assert not second_ref.contains("ACDEFGHI")
    assert equivalent_ref.contains("ACDEFGHI")
    assert extract.call_count == 2


def test_from_genome_with_exclude_fasta(tmp_path):
    fasta_path = tmp_path / "exclude.fasta"
    fasta_path.write_text(">EXCLUDE1 description\nABCDE\n; FASTA comment\n\nFGHIJ\n")

    t1 = create_mock_transcript("T1", "ABCDEFGHIJ", gene_id="G1")
    t2 = create_mock_transcript("T2", "KLMNOPQRST", gene_id="G2")
    genome = create_mock_genome([t1, t2])

    ref = ReferenceProteome.from_genome(
        genome, exclude_fasta=str(fasta_path),
        min_kmer_length=8, max_kmer_length=8)
    assert not ref.contains("ABCDEFGH")  # excluded via FASTA
    assert ref.contains("KLMNOPQR")


def test_fasta_reader_retains_identifier_and_duplicate_semantics(tmp_path):
    from vaxrank.reference_proteome import _read_fasta

    fasta_path = tmp_path / 'proteins.fasta'
    fasta_path.write_text(
        '; file comment\n>first description\nACDE\nFGHI\n\n'
        '>second\nKLMN\n; sequence comment\nPQRS\n'
        '>first replacement\nTVWY\n')
    assert _read_fasta(fasta_path) == {'first': 'TVWY', 'second': 'KLMNPQRS'}
    fasta_path.write_text('')
    assert _read_fasta(fasta_path) == {}


def test_from_genome_with_epitope_lengths():
    t1 = create_mock_transcript("T1", "ABCDEFGHIJKLMNOP", gene_id="G1")
    genome = create_mock_genome([t1])
    ref = ReferenceProteome.from_genome(genome, epitope_lengths=[9, 10])
    assert ref.min_kmer_length == 9
    assert ref.max_kmer_length == 10


def test_from_genome_combined_exclusions(tmp_path):
    """Test gene ID exclusion + FASTA exclusion together."""
    fasta_path = tmp_path / "exclude.fasta"
    fasta_path.write_text(">FASTA_EXCLUDE\nKLMNOPQRST\n")

    t1 = create_mock_transcript("T1", "ABCDEFGHIJ", gene_id="G1")
    t2 = create_mock_transcript("T2", "KLMNOPQRST", gene_id="G2")
    t3 = create_mock_transcript("T3", "UVWXYZABCD", gene_id="G3")
    genome = create_mock_genome([t1, t2, t3])
    ref = ReferenceProteome.from_genome(
        genome,
        exclude_gene_ids={"G1"},
        exclude_fasta=str(fasta_path),
        min_kmer_length=8, max_kmer_length=8)

    assert not ref.contains("ABCDEFGH")  # excluded by gene ID
    assert not ref.contains("KLMNOPQR")  # excluded by FASTA
    assert ref.contains("UVWXYZAB")      # kept


# =============================================================================
# Backwards compatibility
# =============================================================================

def test_old_init_still_works():
    """The old ReferenceProteome(genome) constructor still works."""
    ref = ReferenceProteome(None)
    assert not ref.contains("ANYTHING")
    assert ref.min_kmer_length == DEFAULT_MIN_KMER_LENGTH
    assert ref.max_kmer_length == DEFAULT_MAX_KMER_LENGTH


def test_reference_identity_handles_optional_genome_fasta(tmp_path):
    first, files = _standard_release_with_local_sources(tmp_path / "first", with_dna=True)
    relocated, _ = _standard_release_with_local_sources(tmp_path / "relocated", with_dna=True)
    identity = ensembl_dataset_cache_identity(first)
    assert identity is not None
    assert identity == ensembl_dataset_cache_identity(relocated)
    files[0].write_text("changed-genome-content")
    assert identity != ensembl_dataset_cache_identity(first)
    files[0].unlink()
    assert ensembl_dataset_cache_identity(first) is None


def test_from_genome_caches_by_dataset_identity_without_rescanning_transcripts(tmp_path):
    """#783: repeated ReferenceProteome.from_genome calls must not rescan transcripts."""
    clear_reference_proteome_caches()
    genome, files = _standard_release_with_local_sources(tmp_path / "reference")
    genome.transcripts = MagicMock(return_value=[
        create_mock_transcript("T1", "ACDEFGHIKL", gene_id="ENSG00000185686"),
        create_mock_transcript("T2", "LMNPQRSTVW", gene_id="ENSG00000099999"),
    ])

    first = ReferenceProteome.from_genome(
        genome, exclude_gene_ids={"ENSG00000185686"},
        min_kmer_length=8, max_kmer_length=8)
    second = ReferenceProteome.from_genome(
        genome, exclude_gene_ids={"ENSG00000185686"},
        min_kmer_length=8, max_kmer_length=8)

    assert not first.contains("ACDEFGHI")
    assert second.contains("LMNPQRST")
    assert genome.transcripts.call_count == 1

    # Modifying the underlying protein file invalidates the identity cache.
    files[-1].write_text("changed-protein-content-v2")
    genome.transcripts.return_value = [
        create_mock_transcript("T3", "QRSTVWYACD", gene_id="ENSG00000099999"),
    ]
    refreshed = ReferenceProteome.from_genome(
        genome, exclude_gene_ids={"ENSG00000185686"},
        min_kmer_length=8, max_kmer_length=8)
    assert refreshed.contains("QRSTVWYA")
    assert not refreshed.contains("LMNPQRST")
    assert genome.transcripts.call_count == 2


def test_germline_proteome_overlay_and_cache_isolation_colo829_prc1():
    """#1011: GermlineProteomeOverlay extends ReferenceProteome and self_reference_matches
    without mutating shared Ensembl reference caches, and honors gene exclusions."""
    from pyensembl import EnsemblRelease
    import varcode
    from vaxrank.reference_proteome import GermlineProteomeOverlay, self_reference_matches
    from vaxrank.vaccine_antigen import (
        ATTESTATION_ADMITTED,
        AminoAcidInterval,
        TargetableMask,
        TumorSpecificityAttestation,
        VaccineAntigen,
    )

    grch38 = EnsemblRelease(93)
    germ = varcode.Variant("15", 90970444, "T", "C", genome=grch38)  # PRC1 p.Y511C
    germline_peptide = "GTVCHSPVS"  # carries germline C511 (reference has Y511)
    somatic_neoepitope = "PIFEGTVCH"  # carries somatic E507 + germline C511

    ref_plain = ReferenceProteome(grch38, min_kmer_length=9, max_kmer_length=9)
    assert not ref_plain.contains(germline_peptide)

    overlay = GermlineProteomeOverlay.from_variants([germ])
    ref_with_germ = ReferenceProteome(
        grch38, min_kmer_length=9, max_kmer_length=9, germline_variants=overlay
    )
    assert ref_with_germ.contains(germline_peptide)
    assert not ref_with_germ.contains(somatic_neoepitope)

    # Shared Ensembl reference cache must remain untouched for germline-free callers.
    ref_plain_again = ReferenceProteome(grch38, min_kmer_length=9, max_kmer_length=9)
    assert not ref_plain_again.contains(germline_peptide)

    # Excluding PRC1 excludes its germline-translated peptides as well (CTA parity).
    prc1_gene_id = germ.transcripts[0].gene_id
    ref_excl = ReferenceProteome.from_genome(
        grch38,
        exclude_gene_ids={prc1_gene_id},
        min_kmer_length=9,
        max_kmer_length=9,
        germline_variants=overlay,
    )
    assert not ref_excl.contains(germline_peptide)

    antigen = VaccineAntigen(
        kind="mutation",
        amino_acids="NATANSSIRPIFEGTVCHSPVSRLP",
        targetable_mask=TargetableMask((AminoAcidInterval(12, 13),)),
        tumor_specificity=TumorSpecificityAttestation(
            status=ATTESTATION_ADMITTED,
            evidence_kind="somatic_variant",
            evidence_source="test",
            patient_specific=True,
            rationale_code="somatic",
        ),
        gene_name="PRC1",
        gene_id=prc1_gene_id,
        source_identifier="PRC1_G507E",
    )
    matches = self_reference_matches(
        [germline_peptide, somatic_neoepitope], antigen, grch38, germline_variants=overlay
    )
    assert matches[germline_peptide].occurs is True
    assert any(
        s.gene_id == prc1_gene_id and s.reference_entry == f"germline:{germ.short_description}"
        for s in matches[germline_peptide].sources
    )
    assert matches[somatic_neoepitope].occurs is False


def test_predict_epitopes_germline_cis_flank_and_trans_collision_colo829_prc1(tmp_path):
    """#1011: predict_epitopes marks both cis-germline flanking peptides and
    trans-germline exact-self collisions as occurs_in_reference=True."""
    from mhctools import RandomBindingPredictor
    from pyensembl import EnsemblRelease
    import varcode
    from vaxrank.epitope_config import EpitopeConfig
    from vaxrank.epitope_logic import predict_epitopes
    from vaxrank.mutant_protein_fragment import MutantProteinFragment
    from vaxrank.vaccine_antigen import (
        ATTESTATION_ADMITTED,
        AminoAcidInterval,
        TargetableMask,
        TumorSpecificityAttestation,
        VaccineAntigen,
    )

    grch38 = EnsemblRelease(93)
    somatic = varcode.Variant("15", 90970456, "C", "T", genome=grch38)  # PRC1 p.G507E
    hom_vcf = tmp_path / "prc1_hom.vcf"
    hom_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\n"
        "chr15\t90970444\t.\tT\tC\t.\tPASS\t.\tGT\t1/1\n",
        encoding="utf-8",
    )
    hom_germline = varcode.load_vcf(str(hom_vcf), genome=grch38)
    germ_var = hom_germline[0]

    predictor = RandomBindingPredictor(alleles=["HLA-A*01:01"], default_peptide_lengths=[9])
    ep_cfg = EpitopeConfig(min_epitope_score=1e-100, binding_affinity_cutoff=1e9)

    # 1) Cis-germline PRC1 fragment: somatic neoepitope stays non-self, flanking germline peptide is self.
    frag = MutantProteinFragment.from_variant_dna(somatic, 25, germline=hom_germline)
    assert frag is not None and "GTVCHSPVS" in frag.amino_acids and "PIFEGTVCH" in frag.amino_acids
    eps_with = {
        ep.sequence: ep
        for ep in predict_epitopes(
            predictor, protein_fragment=frag, epitope_config=ep_cfg,
            genome=grch38, germline_variants=hom_germline,
        )
    }
    assert eps_with["PIFEGTVCH"].overlaps_mutation is True
    assert eps_with["PIFEGTVCH"].occurs_in_reference is False
    assert eps_with["GTVCHSPVS"].overlaps_mutation is False
    assert eps_with["GTVCHSPVS"].occurs_in_reference is True
    assert eps_with["GTVCHSPVS"].occurs_in_non_CTA_reference is True
    assert eps_with["GTVCHSPVS"].self_reference_match.occurs is True
    assert any(
        s.reference_entry == f"germline:{germ_var.short_description}"
        for s in eps_with["GTVCHSPVS"].self_reference_match.sources
    )

    # 2) Trans-germline collision: somatic neoepitope in another gene matching germline PRC1 C511.
    other_antigen = VaccineAntigen(
        kind="mutation",
        amino_acids="AAAAAGTVCHSPVSAAAAA",
        targetable_mask=TargetableMask((AminoAcidInterval(8, 9),)),
        tumor_specificity=TumorSpecificityAttestation(
            status=ATTESTATION_ADMITTED,
            evidence_kind="somatic_variant",
            evidence_source="test",
            patient_specific=True,
            rationale_code="somatic",
        ),
        gene_name="TP53",
        gene_id="ENSG00000141510",
        source_identifier="TP53_trans_collision",
    )
    trans_no_germ = {
        ep.sequence: ep
        for ep in predict_epitopes(
            predictor, antigen=other_antigen, epitope_config=ep_cfg, genome=grch38,
        )
    }
    assert trans_no_germ["GTVCHSPVS"].occurs_in_reference is False

    trans_with_germ = {
        ep.sequence: ep
        for ep in predict_epitopes(
            predictor, antigen=other_antigen, epitope_config=ep_cfg,
            genome=grch38, germline_variants=hom_germline,
        )
    }
    assert trans_with_germ["GTVCHSPVS"].occurs_in_reference is True
    assert trans_with_germ["GTVCHSPVS"].occurs_in_non_CTA_reference is True
    assert trans_with_germ["GTVCHSPVS"].self_reference_match.occurs is True


def test_ensembl93_alt_haplotype_cta_aliases_do_not_leak_into_non_cta_reference():
    """pirl-unc/oncoref#875/#876: alt-contig CTA gene IDs on Ensembl 93 resolve
    as verified aliases to their canonical gene IDs and are excluded alongside
    the primary assembly locus in CTA-excluded self-reference screening."""
    from oncoref.gene_identity import resolve_gene_identity
    from pyensembl import EnsemblRelease

    grch38 = EnsemblRelease(93)

    expected_aliases = {
        "ENSG00000282841": "ENSG00000212710",  # CTAGE1 alt-contig copy
        "ENSG00000285123": "ENSG00000271321",  # CTAGE6 alt-contig copy
        "ENSG00000276913": "ENSG00000275489",  # C17orf98 / SPMAP1 alt-contig copy
        "ENSG00000275013": "ENSG00000185686",  # PRAME alt-contig copy
        "ENSG00000276804": "ENSG00000167634",  # NLRP7 alt-contig copy
        "ENSG00000232106": "ENSG00000204296",  # C6orf10 / TSBP1 alt-contig copy
        "ENSG00000275368": "ENSG00000184786",  # TCTE3 / DYNLT2 alt-contig copy
    }
    for alt_id, canonical_id in expected_aliases.items():
        identity = resolve_gene_identity(alt_id, genome=grch38)
        assert identity.verified is True
        assert identity.status == "alias"
        assert identity.canonical_gene_id == canonical_id

    cta_selection_ids = cta_source_gene_ids_for_genome(grch38)
    for symbol in ("CTAGE1", "CTAGE6", "C17orf98", "PRAME"):
        gene_ids = set(grch38.gene_ids_of_gene_name(symbol))
        assert len(gene_ids) >= 2
        assert gene_ids <= cta_selection_ids

    legacy_ids = cta_source_gene_ids_for_genome(grch38, selection_policy="legacy")
    for symbol in ("NLRP7", "C6orf10", "TCTE3"):
        gene_ids = set(grch38.gene_ids_of_gene_name(symbol))
        assert len(gene_ids) >= 2
        assert gene_ids <= legacy_ids


def test_bounded_cache_evicts_least_recently_used():
    from vaxrank.reference_proteome import BoundedCache

    with pytest.raises(ValueError, match="maxsize"):
        BoundedCache(maxsize=0)

    cache: BoundedCache[str, int] = BoundedCache(maxsize=2)
    cache["a"] = 1
    cache["b"] = 2
    assert cache.get("a") == 1  # Refresh "a" so "b" is LRU.
    cache["c"] = 3
    assert list(cache.keys()) == ["a", "c"]
    assert cache.get("b") is None
    assert cache["a"] == 1
    cache["d"] = 4
    assert list(cache.keys()) == ["a", "d"]
