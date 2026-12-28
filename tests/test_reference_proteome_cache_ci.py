"""Tests for format/data-keyed reference-proteome CI caching and verification (#1361)."""

import json
from pathlib import Path

import pytest
import yaml

from vaxrank import reference_proteome as ref_mod
from vaxrank.cli import data_cli
from vaxrank.reference_proteome import (
    SOURCE_FILE_DIGESTS_FILENAME,
    clear_reference_proteome_caches,
    prebake_reference_proteome,
    prune_unreferenced_proteome_caches,
    reference_proteome_cache_fingerprint,
    source_proteome_cache_dir,
    verify_reference_proteome_cache,
)

from .test_reference_proteome import (
    _standard_release_with_local_sources,
    create_mock_genome,
    create_mock_transcript,
)

ROOT = Path(__file__).resolve().parent.parent
TESTS_WORKFLOW = ROOT / ".github" / "workflows" / "tests.yml"


def test_reference_proteome_cache_fingerprint_order_independent_and_input_driven(
    tmp_path, monkeypatch
):
    """Cache fingerprint reflects format constants and genome data inputs, independent of order."""
    monkeypatch.setenv("VAXRANK_REF_PEPTIDES_DIR", str(tmp_path / "cache"))
    clear_reference_proteome_caches()

    genome_a, files_a = _standard_release_with_local_sources(tmp_path / "ref_a", release=93)
    genome_b, _ = _standard_release_with_local_sources(tmp_path / "ref_b", release=75)

    fp_ab = reference_proteome_cache_fingerprint([genome_a, genome_b], include_cta=False)
    fp_ba = reference_proteome_cache_fingerprint([genome_b, genome_a], include_cta=False)
    assert fp_ab["digest"] == fp_ba["digest"]
    assert fp_ab["short_digest"] == fp_ab["digest"][:24]
    assert len(fp_ab["payload"]["genomes"]) == 2

    # Different genome set changes the fingerprint.
    fp_a_only = reference_proteome_cache_fingerprint([genome_a], include_cta=False)
    assert fp_a_only["digest"] != fp_ab["digest"]

    # Mutating a local Ensembl input file invalidates the fingerprint.
    files_a[-1].write_text("updated-protein.fa", encoding="utf-8")
    clear_reference_proteome_caches()
    fp_mutated = reference_proteome_cache_fingerprint([genome_a, genome_b], include_cta=False)
    assert fp_mutated["digest"] != fp_ab["digest"]

    # Format constant change invalidates the fingerprint.
    monkeypatch.setattr(ref_mod, "SOURCE_PROTEOME_MMAP_FORMAT", "vaxrank.source_proteome_mmap.v99")
    fp_bumped = reference_proteome_cache_fingerprint([genome_a, genome_b], include_cta=False)
    assert fp_bumped["digest"] != fp_ab["digest"]

    # Empty or non-concrete genomes fail loudly.
    with pytest.raises(ValueError, match="at least one genome"):
        reference_proteome_cache_fingerprint([], include_cta=False)

    mock_genome = create_mock_genome([create_mock_transcript("T1", "MASIINFEKL")])
    with pytest.raises(ValueError, match="concrete unmodified"):
        reference_proteome_cache_fingerprint([mock_genome], include_cta=False)


def test_verify_and_prebake_reference_proteome_checksum_reuse_and_recovery(
    tmp_path, monkeypatch
):
    """prebake verifies SHA-256 checksums, reuses clean caches, and rebuilds corrupt ones."""
    cache_dir = tmp_path / "cache"
    monkeypatch.setenv("VAXRANK_REF_PEPTIDES_DIR", str(cache_dir))
    clear_reference_proteome_caches()

    genome, _ = _standard_release_with_local_sources(tmp_path / "ref")

    # Missing cache fails verification loudly.
    with pytest.raises(ValueError, match="Missing source-proteome cache directory"):
        verify_reference_proteome_cache(genome, include_cta=False, verify_checksum=True)

    # Cold prebake builds and checksum-verifies.
    cold = prebake_reference_proteome(genome, include_cta=False, verify_checksum=True)
    assert cold["rebuilt"] is True
    assert cold["source_rebuilt"] is True
    assert cold["cta_rebuilt"] is False
    assert cold["checksum_verified"] is True
    assert cold["n_entries"] > 0

    verified = verify_reference_proteome_cache(genome, include_cta=False, verify_checksum=True)
    assert verified["n_entries"] == cold["n_entries"]
    assert verified["haystack_bytes"] == cold["haystack_bytes"]
    assert verified["checksum_verified"] is True

    # Warm prebake reuses verified cache without reading Ensembl SQLite/FASTA.
    clear_reference_proteome_caches()
    monkeypatch.setattr(
        ref_mod,
        "read_annotated_protein_records",
        lambda *_a, **_kw: pytest.fail("Warm verified cache should not rebuild source proteome"),
    )
    warm = prebake_reference_proteome(genome, include_cta=False, verify_checksum=True)
    assert warm["rebuilt"] is False
    assert warm["source_rebuilt"] is False
    assert warm["cta_rebuilt"] is False
    assert warm["checksum_verified"] is True

    # Bit-flip corruption in haystack.bin is caught by verify_checksum=True and cleanly rebuilt.
    monkeypatch.undo()
    monkeypatch.setenv("VAXRANK_REF_PEPTIDES_DIR", str(cache_dir))
    source_dir = source_proteome_cache_dir(genome)
    assert source_dir is not None
    hay_path = source_dir / "index" / "haystack.bin"
    raw = hay_path.read_bytes()
    hay_path.write_bytes(raw[:-1] + bytes([raw[-1] ^ 0xFF]))

    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        verify_reference_proteome_cache(genome, include_cta=False, verify_checksum=True)

    clear_reference_proteome_caches()
    recovered = prebake_reference_proteome(genome, include_cta=False, verify_checksum=True)
    assert recovered["rebuilt"] is True
    assert recovered["source_rebuilt"] is True
    assert recovered["checksum_verified"] is True
    verify_reference_proteome_cache(genome, include_cta=False, verify_checksum=True)


def test_prebake_reuses_valid_source_proteome_when_only_cta_cache_changes(
    tmp_path, monkeypatch
):
    """A stale or missing CTA cache rebuilds only the CTA file without rebuilding mmap index."""
    cache_dir = tmp_path / "cache"
    monkeypatch.setenv("VAXRANK_REF_PEPTIDES_DIR", str(cache_dir))
    clear_reference_proteome_caches()

    genome, _ = _standard_release_with_local_sources(tmp_path / "ref")

    # Prebake source proteome + CTA cache for this local human genome.
    initial = prebake_reference_proteome(genome, include_cta=True, verify_checksum=True)
    assert initial["source_rebuilt"] is True
    assert initial["cta_rebuilt"] is True
    cta_path = initial["cta_cache_path"]
    assert cta_path is not None and Path(cta_path).is_file()

    # Delete only the CTA cache file; source proteome stays intact.
    Path(cta_path).unlink()
    with pytest.raises(ValueError, match="Missing or invalid CTA gene-ID cache"):
        verify_reference_proteome_cache(genome, include_cta=True, verify_checksum=True)
    verify_reference_proteome_cache(genome, include_cta=False, verify_checksum=True)

    clear_reference_proteome_caches()
    monkeypatch.setattr(
        ref_mod,
        "read_annotated_protein_records",
        lambda *_a, **_kw: pytest.fail("CTA-only refresh must reuse verified mmap source proteome"),
    )
    refreshed = prebake_reference_proteome(genome, include_cta=True, verify_checksum=True)
    assert refreshed["source_rebuilt"] is False
    assert refreshed["cta_rebuilt"] is True
    assert refreshed["rebuilt"] is True
    assert refreshed["cta_cache_path"] == cta_path
    assert Path(cta_path).is_file()


def test_prune_unreferenced_proteome_caches_removes_stale_and_preserves_kept(tmp_path):
    """Pruning drops obsolete proteome/CTA/kmer files without touching kept or unrelated entries."""
    cache_dir = tmp_path / "cache"
    keep_dir = cache_dir / "source_proteome_v1_keep"
    stale_dir = cache_dir / "source_proteome_v1_stale"
    tmp_leftover = cache_dir / ".tmp-source-proteome-abc"
    unrelated_dir = cache_dir / "datacache_store"
    for directory in (keep_dir, stale_dir, tmp_leftover, unrelated_dir):
        directory.mkdir(parents=True)
        (directory / "marker.txt").write_text("x", encoding="utf-8")

    keep_cta = cache_dir / "cta_genes_v1_keep.json"
    stale_cta = cache_dir / "cta_genes_v1_stale.json"
    legacy_pkl = cache_dir / "content_legacy_kmer_set_8_11.pkl.gz"
    part_file = cache_dir / ".tmp-cta-genes-123.part"
    digests_file = cache_dir / SOURCE_FILE_DIGESTS_FILENAME
    unrelated_file = cache_dir / "README.txt"
    for file_path in (keep_cta, stale_cta, legacy_pkl, part_file, digests_file, unrelated_file):
        file_path.write_text("ok", encoding="utf-8")

    removed = prune_unreferenced_proteome_caches(
        [keep_dir],
        [keep_cta],
        cache_dir=cache_dir,
    )
    removed_names = {Path(p).name for p in removed}
    assert removed_names == {
        "source_proteome_v1_stale",
        ".tmp-source-proteome-abc",
        "cta_genes_v1_stale.json",
        "content_legacy_kmer_set_8_11.pkl.gz",
        ".tmp-cta-genes-123.part",
    }
    assert keep_dir.is_dir()
    assert keep_cta.is_file()
    assert digests_file.is_file()
    assert unrelated_dir.is_dir()
    assert unrelated_file.is_file()


def test_tests_workflow_refproteome_cache_uses_format_and_data_key_before_pytest():
    """CI workflow keys refproteome cache by format/data inputs and saves verified cache pre-pytest."""
    workflow = yaml.safe_load(TESTS_WORKFLOW.read_text(encoding="utf-8"))
    steps = workflow["jobs"]["build"]["steps"]
    names = [step.get("name") for step in steps]

    key_idx = names.index("Compute reference proteome cache key")
    restore_idx = names.index("Restore vaxrank reference proteome index")
    verify_idx = names.index("Verify and prebake vaxrank reference proteome index")
    save_idx = names.index("Save vaxrank reference proteome index")
    pytest_idx = names.index("Test with pytest")

    assert key_idx < restore_idx < verify_idx < save_idx < pytest_idx

    restore_step = steps[restore_idx]
    assert "hashFiles(" not in restore_step["with"]["key"]
    assert restore_step["with"]["key"] == "${{ steps.refproteome-key.outputs.key }}"

    save_step = steps[save_idx]
    assert "matrix.python-version == '3.12'" in save_step["if"]
    assert "steps.refproteome-cache.outputs.cache-hit != 'true'" in save_step["if"]

    pytest_step = steps[pytest_idx]
    assert "--durations=30" in pytest_step["run"]


def test_data_cli_prebake_verify_reports_build_then_reuse(tmp_path, monkeypatch, capsys):
    """vaxrank data prebake --verify reports rebuilt=True on cold build and False on warm reuse."""
    cache_dir = tmp_path / "cache"
    monkeypatch.setenv("VAXRANK_REF_PEPTIDES_DIR", str(cache_dir))
    clear_reference_proteome_caches()

    genome, _ = _standard_release_with_local_sources(tmp_path / "ref", release=93)
    monkeypatch.setattr(data_cli, "_resolve_prebake_genome", lambda _args: genome)

    assert data_cli.run(["prebake", "--genome", "GRCh38", "--no-cta", "--verify", "--json"]) == 0
    cold = json.loads(capsys.readouterr().out)
    assert cold["rebuilt"] is True
    assert cold["checksum_verified"] is True

    clear_reference_proteome_caches()
    assert data_cli.run(["prebake", "--genome", "GRCh38", "--no-cta", "--verify", "--json"]) == 0
    warm = json.loads(capsys.readouterr().out)
    assert warm["rebuilt"] is False
    assert warm["checksum_verified"] is True

