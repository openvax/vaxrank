"""Regression tests for proteome indexing, mmap persistence, score-first filtering, CTA caching, and bulk-RNA early skip."""

import json
import os
import pickle
import subprocess
import sys
from types import SimpleNamespace
from unittest.mock import MagicMock

import mhctools.cli
from mhctools import BindingPrediction, BindingPredictionCollection, RandomBindingPredictor
from mhctools.base_predictor import BasePredictor
from mhctools.pred import PeptideResult, Prediction
import numpy as np
import pandas as pd
import pytest
from topiary import TopiaryPredictor

from vaxrank.allele_validation import validate_prediction_frame
from vaxrank.cli import entry_point, make_vaxrank_arg_parser, run_vaxrank_from_parsed_args
from vaxrank.cli.discoverability import resolve_command_line
from vaxrank.compact_kmer_index import CompactKmerIndex
from vaxrank.core_logic import (
    build_protein_fragments_for_variant,
    create_vaccine_peptides_dict,
    resolve_proxy_expression_filter,
)
from vaxrank.epitope_config import EpitopeConfig
from vaxrank.epitope_logic import predict_epitopes
from vaxrank.junction_swap import junction_kmers, optimize_linkers
from vaxrank.mutant_protein_fragment import MutantProteinFragment
from vaxrank.proxy_expression import OncoRefProxyExpressionLookup, PatientBulkExpressionLookup
from vaxrank.reference_proteome import (
    DiskProteinSourceSnapshot,
    GermlineProteomeOverlay,
    ReferenceProteome,
    SnapshotKmerIndex,
    clear_reference_proteome_caches,
    cta_source_gene_ids_for_genome,
    genome_protein_dict,
    load_source_proteome_cache,
    prebake_reference_proteome,
    read_annotated_protein_records,
    source_proteome_cache_dir,
)
from vaxrank.vaccine_config import (
    PROXY_EXPRESSION_COMBINED_SCORE_EXPR,
    SOURCE_AGNOSTIC_COMBINED_SCORE_EXPR,
    VaccineConfig,
)
from .test_reference_proteome import (
    _standard_release_with_local_sources,
    create_mock_genome,
    create_mock_transcript,
)


def test_compact_kmer_index_packed_uint64_sort_matches_naive():
    """Packed uint64 4-mer bucket sort produces exact membership on >64 KB haystacks."""
    rng = np.random.default_rng(19)
    alphabet = list("ACDEFGHIKLMNPQRSTVWY")
    proteins = ["".join(rng.choice(alphabet, size=350)) for _ in range(250)]
    index = CompactKmerIndex.from_proteins(proteins, 8, 11)
    assert index.haystack_bytes >= 65_536

    for seq in proteins[::25]:
        for k in (8, 9, 10, 11):
            assert seq[:k] in index
            assert seq[-k:] in index

    joined = "\x00".join(proteins)
    for _ in range(200):
        probe = "".join(rng.choice(alphabet, size=int(rng.integers(8, 12))))
        assert (probe in index) == (probe in joined)


def test_snapshot_kmer_index_exact_equivalence_with_shared_and_excluded_genes():
    """SnapshotKmerIndex matches CompactKmerIndex for unfiltered and gene-excluded views."""
    genome = create_mock_genome([
        create_mock_transcript("T_CTA_ONLY", "MAAAAAALLLK", gene_id="G_CTA"),
        create_mock_transcript("T_SHARED_CTA", "MCCCCCLLLLK", gene_id="G_CTA"),
        create_mock_transcript("T_SHARED_KEEP", "MCCCCCLLLLK", gene_id="G_KEEP"),
        create_mock_transcript("T_KEEP_ONLY", "MDDDDDLLLLK", gene_id="G_KEEP"),
    ])
    from vaxrank.reference_proteome import _protein_source_index, _protein_source_snapshot

    snapshot = _protein_source_snapshot(genome)
    source_index = _protein_source_index(genome, snapshot)

    full = SnapshotKmerIndex(snapshot, source_index, 8, 10)
    filtered = SnapshotKmerIndex(snapshot, source_index, 8, 10, frozenset({"G_CTA"}))

    assert "MAAAAAAL" in full
    assert "MAAAAAAL" not in filtered
    # Shared peptide encoded by both CTA and non-CTA gene must survive CTA exclusion.
    assert "MCCCCCLL" in full
    assert "MCCCCCLL" in filtered
    assert "MDDDDDLL" in filtered
    # Length bounds enforced.
    assert "MDDDDDL" not in filtered
    assert "MDDDDDLLLLK" not in filtered
    assert set(filtered) == set(CompactKmerIndex.from_proteins(
        genome_protein_dict(genome, exclude_gene_ids={"G_CTA"}).values(), 8, 10
    ))


def test_read_annotated_protein_records_respects_instance_transcripts_override(tmp_path):
    """Overriding genome.transcripts on a concrete Genome bypasses the bulk SQLite path."""
    clear_reference_proteome_caches()
    genome, _ = _standard_release_with_local_sources(tmp_path / "ref")
    genome.transcripts = MagicMock(return_value=[
        create_mock_transcript("T_CUSTOM", "ACDEFGHIKL", gene_id="G_CUSTOM"),
    ])
    records = read_annotated_protein_records(genome)
    assert len(records) == 1
    assert records[0][0] == "T_CUSTOM"
    assert records[0][5] == "ACDEFGHIKL"
    assert genome.transcripts.call_count == 1


def test_cta_source_gene_ids_cached_for_concrete_genome():
    """Repeated CTA source lookups reuse the dataset-identity cache until cleared."""
    from pyensembl import EnsemblRelease

    clear_reference_proteome_caches()
    genome = EnsemblRelease(93)
    first = cta_source_gene_ids_for_genome(genome)
    second = cta_source_gene_ids_for_genome(genome)
    assert first is second
    assert len(first) > 0
    clear_reference_proteome_caches()
    reloaded = cta_source_gene_ids_for_genome(genome)
    assert reloaded == first


def test_germline_overlay_indexed_matching_sources():
    """Indexed GermlineProteomeOverlay.matching_sources matches exact germline windows."""
    from pyensembl import EnsemblRelease
    import varcode

    grch38 = EnsemblRelease(93)
    germ = varcode.Variant("15", 90970444, "T", "C", genome=grch38)
    overlay = GermlineProteomeOverlay.from_variants([germ])
    assert overlay is not None
    matches = overlay.matching_sources(["GTVCHSPVS", "ZZZZZZZZZ"])
    assert "GTVCHSPVS" in matches
    assert "ZZZZZZZZZ" not in matches
    prc1_gene = germ.transcripts[0].gene_id
    assert overlay.matching_sources(["GTVCHSPVS"], exclude_gene_ids=frozenset({prc1_gene})) == {}


def test_optimize_linkers_batches_all_junctions_and_candidates_into_one_call():
    """optimize_linkers must evaluate all unique chimeric k-mers in a single predictor call."""

    class CountingPredictor(BasePredictor):
        def __init__(self, rank_table):
            super().__init__(alleles=["HLA-A*02:01"])
            self.rank_table = rank_table
            self.call_count = 0

        def kind_support(self):
            return {"pMHC_presentation": {"mhc_dependence": "single_allele"}}

        def predict(self, peptides, n_flanks=None, c_flanks=None):
            self.call_count += 1
            return [
                PeptideResult((
                    Prediction(
                        kind="pMHC_presentation",
                        score=0.1,
                        peptide=kmer,
                        allele="HLA-A*02:01",
                        percentile_rank=self.rank_table.get(kmer, 99.0),
                    ),
                ))
                for kmer in peptides
            ]

    antigens = ["KLQGHSAPVL", "DVIVNCDESLLAS", "MFGTRQWPLKV"]
    bad_j0 = junction_kmers(antigens[0], "GGGGSGGGGS", antigens[1], (9,))[0]
    bad_j1 = junction_kmers(antigens[1], "AAA", antigens[2], (9,))[0]
    predictor = CountingPredictor({bad_j0: 0.05, bad_j1: 0.05})

    result = optimize_linkers(
        antigens,
        alleles=["HLA-A*02:01"],
        predictor=predictor,
        candidate_names=("(G4S)2", "AAA", "G3S"),
        k_lengths=(9,),
        default_linker_name="(G4S)2",
    )
    assert predictor.call_count == 1
    assert result.linker_names()[0] != "(G4S)2"
    assert result.linker_names()[1] != "AAA"
    assert result.strong_burden == 0
    assert result.default_strong_burden == 1
    assert len(result.prediction_metadata["requests"]) == 2 * 3


def test_cli_forwards_num_workers_to_run_isovar(monkeypatch):
    """--num-workers > 1 on the vaxrank CLI must be forwarded to isovar.run_isovar."""
    monkeypatch.setattr(entry_point, "variant_collection_from_args", lambda args: [])
    monkeypatch.setattr(entry_point, "filter_unannotatable_variants", lambda v: v)
    monkeypatch.setattr(entry_point, "alignment_file_from_args", lambda args: None)
    monkeypatch.setattr(entry_point, "read_collector_from_args", lambda args: None)
    monkeypatch.setattr(
        mhctools.cli, "predictors_from_args", lambda args: [RandomBindingPredictor(["A0201"])]
    )
    monkeypatch.setattr(entry_point, "run_vaxrank", lambda **kwargs: kwargs)

    captured = {}

    def fake_run_isovar(**kwargs):
        captured.clear()
        captured.update(kwargs)
        return []

    monkeypatch.setattr(entry_point, "run_isovar", fake_run_isovar)

    base = ["--vcf", "unused.vcf", "--bam", "unused.bam", "--mhc-predictor", "random", "--mhc-alleles", "HLA-A*02:01"]
    args_serial = make_vaxrank_arg_parser().parse_args(base)
    run_vaxrank_from_parsed_args(args_serial)
    assert "num_workers" not in captured

    args_parallel = make_vaxrank_arg_parser().parse_args([*base, "--num-workers", "8"])
    run_vaxrank_from_parsed_args(args_parallel)
    assert captured["num_workers"] == 8

    # Isovar's --num-workers must stay isolated from mhctools's predictor worker option (mhctools#947).
    from vaxrank.prediction_policy import mhc_predictor_args

    mhc_ns = mhc_predictor_args(args_parallel)
    assert getattr(mhc_ns, "num_workers", None) is None
    if hasattr(args_parallel, "mhc_num_workers"):
        args_mhc_workers = make_vaxrank_arg_parser().parse_args(
            [*base, "--num-workers", "8", "--mhc-num-workers", "4"]
        )
        assert args_mhc_workers.num_workers == 8
        assert args_mhc_workers.mhc_num_workers == 4
        assert mhc_predictor_args(args_mhc_workers).num_workers == 4
    _ = ReferenceProteome(None)


def test_compact_kmer_index_parallel_build_tail_filter_and_bool():
    """26-way parallel 4-mer index build matches serial build bit-for-bit,
    tail-byte bucket filtering stays exact, and bool() never triggers __len__."""
    rng = np.random.default_rng(123)
    alphabet = list("ACDEFGHIKLMNPQRSTVWY")
    # Build >1 MB haystack (triggers parallel 26-way path) plus repeated 4-mer prefix
    # to guarantee buckets with >32 entries exercising the vectorized tail-byte filter.
    proteins = ["".join(rng.choice(alphabet, size=500)) for _ in range(2100)]
    for i in range(60):
        proteins.append(f"AAAA{alphabet[i % 20]}DEFG{alphabet[(i * 3) % 20]}")
    # Include a near-end-of-haystack entry to exercise the max_start bounds guard.
    proteins.append("AAAATESTEND")

    idx = CompactKmerIndex.from_proteins(proteins, 8, 11)
    assert idx.haystack_bytes >= 1_000_000

    # bool() must not materialize __len__
    assert bool(idx) is True
    assert idx._cached_len is None
    assert bool(CompactKmerIndex.from_proteins(["SHORT"], 8, 11)) is False
    assert bool(CompactKmerIndex(b"", 8, 11)) is False

    # Parallel and serial 4-mer builds must be bit-for-bit identical
    arr = idx._haystack_view()
    off_par, pos_par = idx._build_4mer_index_parallel(arr, np.uint32)
    off_ser, pos_ser = idx._build_4mer_index_serial(arr, np.uint32)
    assert np.array_equal(off_par, off_ser)
    assert np.array_equal(pos_par, pos_ser)

    # Exercise vectorized tail-byte filter on dense "AAAA" bucket (>32 entries)
    for i in (0, 17, 59):
        hit = f"AAAA{alphabet[i % 20]}DEFG{alphabet[(i * 3) % 20]}"
        assert hit in idx
        assert idx.matching_entry_indices(hit)
    assert "AAAATESTEND" in idx
    assert "AAAATESTEND"[:9] in idx
    assert "AAAAZZZZZZ" not in idx
    assert idx.matching_entry_indices("AAAAZZZZZZ") == set()


def test_compact_kmer_index_mmap_persistence_and_corruption_rejection(tmp_path):
    """Mmap directory persistence round-trips cleanly and rejects truncated/corrupt files."""
    rng = np.random.default_rng(31)
    alphabet = list("ACDEFGHIKLMNPQRSTVWY")
    proteins = ["".join(rng.choice(alphabet, size=350)) for _ in range(250)]
    proteins.append("MASIINFEKLZZZ")
    original = CompactKmerIndex.from_proteins(proteins, 8, 11)
    assert original.haystack_bytes >= 65_536

    mmap_dir = tmp_path / "kmer_mmap"
    original.save_mmap_dir(mmap_dir)
    restored = CompactKmerIndex.load_mmap_dir(
        mmap_dir, expected_min_len=8, expected_max_len=11, verify_checksum=True
    )
    assert restored == original
    assert restored._offsets is not None
    assert restored._positions is not None
    assert restored._entry_starts is not None
    assert "SIINFEKL" in restored
    assert "WWWWWWWW" not in restored
    assert restored.matching_entry_indices("SIINFEKL") == original.matching_entry_indices("SIINFEKL")
    assert pickle.loads(pickle.dumps(restored)) == original

    # Small (<64 KB) index without 4-mer arrays also round-trips cleanly
    small = CompactKmerIndex.from_proteins(["MASIINFEKL", "GILGFVFTL"], 8, 9)
    small_dir = tmp_path / "small_mmap"
    small.save_mmap_dir(small_dir)
    small_restored = CompactKmerIndex.load_mmap_dir(
        small_dir, expected_min_len=8, expected_max_len=9, verify_checksum=True
    )
    assert small_restored == small
    assert set(small_restored) == set(small)

    # Corruption detection
    with pytest.raises(ValueError, match="min_len mismatch"):
        CompactKmerIndex.load_mmap_dir(mmap_dir, expected_min_len=9)

    hay_path = mmap_dir / "haystack.bin"
    orig_bytes = hay_path.read_bytes()
    hay_path.write_bytes(orig_bytes[:-1] + bytes([orig_bytes[-1] ^ 0xFF]))
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        CompactKmerIndex.load_mmap_dir(mmap_dir, verify_checksum=True)
    hay_path.write_bytes(orig_bytes[:-4])
    with pytest.raises(ValueError, match="Truncated or missing mmap haystack"):
        CompactKmerIndex.load_mmap_dir(mmap_dir)


def test_source_proteome_mmap_disk_cache_prebake_and_corruption_recovery(
    tmp_path, monkeypatch, capsys
):
    """Concrete Genome persists DiskProteinSourceSnapshot to VAXRANK_REF_PEPTIDES_DIR,
    reloads via mmap without re-reading SQLite/FASTA, and integrates with vaxrank data."""
    from vaxrank import reference_proteome as ref_mod

    cache_dir = tmp_path / "vaxrank_cache"
    monkeypatch.setenv("VAXRANK_REF_PEPTIDES_DIR", str(cache_dir))
    clear_reference_proteome_caches()

    genome, _ = _standard_release_with_local_sources(tmp_path / "ref")
    summary = prebake_reference_proteome(genome, include_cta=False)
    assert summary["n_entries"] > 0
    cache_path = source_proteome_cache_dir(genome)
    assert cache_path is not None and cache_path.is_dir()

    # Clear in-memory caches and verify reload hits disk mmap without SQLite/FASTA read.
    clear_reference_proteome_caches()
    monkeypatch.setattr(
        ref_mod,
        "read_annotated_protein_records",
        lambda *_a, **_kw: pytest.fail("Should have loaded from mmap disk cache"),
    )
    snap = ref_mod._protein_source_snapshot(genome)
    assert isinstance(snap, DiskProteinSourceSnapshot)
    assert bool(snap) is True
    assert len(snap) == summary["n_entries"]
    idx = ref_mod._protein_source_index(genome, snap)
    assert idx is snap.source_index
    # SnapshotKmerIndex.__bool__ stays fast
    ski = SnapshotKmerIndex(snap, idx, 8, 11)
    assert bool(ski) is True
    first_seq, first_sources = snap[0]
    assert first_seq
    assert first_sources == snap.sources_at(0)

    # Corrupt snapshot_manifest.json -> rejected and cleanly rebuilt when reader is restored
    monkeypatch.undo()
    monkeypatch.setenv("VAXRANK_REF_PEPTIDES_DIR", str(cache_dir))
    (cache_path / "snapshot_manifest.json").write_text("{corrupt", encoding="utf-8")
    with pytest.raises(ValueError, match="Corrupt source-proteome manifest"):
        load_source_proteome_cache(cache_path)
    clear_reference_proteome_caches()
    rebuilt = ref_mod._protein_source_snapshot(genome)
    assert isinstance(rebuilt, DiskProteinSourceSnapshot)
    assert len(rebuilt) == summary["n_entries"]

    # vaxrank data status and prune recognize mmap source proteome directories
    handled, _ = resolve_command_line(["data", "status", "--json"])
    assert handled is True
    status = json.loads(capsys.readouterr().out)
    assert any(item.get("kind") == "source_proteome_mmap" for item in status["kmer_indexes"])

    handled, _ = resolve_command_line(["data", "prune", "--kmer-indexes", "--yes", "--json"])
    assert handled is True
    pruned = json.loads(capsys.readouterr().out)
    assert any(str(cache_path) == p for p in pruned["removed_kmer_indexes"])
    assert not cache_path.exists()


def test_cta_gene_ids_disk_cache_skips_oncoref_import_in_fresh_process(tmp_path, monkeypatch):
    """Warm CTA disk cache + mmap source proteome avoid importing oncoref and matplotlib."""
    from pyensembl import EnsemblRelease

    cache_dir = tmp_path / "warm_cache"
    monkeypatch.setenv("VAXRANK_REF_PEPTIDES_DIR", str(cache_dir))
    clear_reference_proteome_caches()

    genome = EnsemblRelease(93)
    expected_cta_ids = cta_source_gene_ids_for_genome(genome)
    assert len(expected_cta_ids) > 0
    prebake_reference_proteome(genome, include_cta=True)

    probe = (
        "import json, sys\n"
        "from pyensembl import EnsemblRelease\n"
        "from vaxrank.reference_proteome import (\n"
        "    ReferenceProteome, cta_source_gene_ids_for_genome,\n"
        ")\n"
        "g = EnsemblRelease(93)\n"
        "ids = cta_source_gene_ids_for_genome(g)\n"
        "ref = ReferenceProteome.from_genome(g, exclude_cta_genes=True, min_kmer_length=8, max_kmer_length=11)\n"
        "print(json.dumps({\n"
        "    'n_ids': len(ids),\n"
        "    'has_oncoref': 'oncoref' in sys.modules,\n"
        "    'has_matplotlib': 'matplotlib' in sys.modules,\n"
        "    'contains_hit': ref.contains('SIINFEKL'),\n"
        "}))\n"
    )
    env = os.environ.copy()
    env["VAXRANK_REF_PEPTIDES_DIR"] = str(cache_dir)
    proc = subprocess.run(
        [sys.executable, "-c", probe],
        env=env,
        capture_output=True,
        text=True,
        check=True,
        timeout=60,
    )
    payload = json.loads(proc.stdout.strip().splitlines()[-1])
    assert payload["n_ids"] == len(expected_cta_ids)
    assert payload["has_oncoref"] is False
    assert payload["has_matplotlib"] is False


def test_score_first_filtering_skips_proteome_and_wt_lookups_for_non_binders(monkeypatch):
    """Non-binders below min_epitope_score must not trigger self-proteome scans or WT calls."""
    import varcode
    from pyensembl import EnsemblRelease
    from vaxrank import epitope_logic

    genome = EnsemblRelease(75)
    variant = varcode.Variant("7", 140453136, "A", "T", genome)  # BRAF V600E
    fragment = MutantProteinFragment.from_variant_dna(variant, protein_sequence_length=25)
    assert fragment is not None

    # Find one mutant-overlapping 9-mer to make the sole strong binder.
    mut_start = fragment.mutant_amino_acid_start_offset
    strong_pep = fragment.amino_acids[max(0, mut_start - 4) : max(0, mut_start - 4) + 9]
    assert len(strong_pep) == 9

    class SelectivePredictor(BasePredictor):
        def __init__(self, strong_peptides):
            super().__init__(alleles=["HLA-A*02:01"], default_peptide_lengths=[9])
            self.strong_peptides = set(strong_peptides)

        def predict_peptides(self, peptides):
            preds = []
            for pep in peptides:
                ic50 = 20.0 if pep in self.strong_peptides else 45000.0
                preds.append(
                    BindingPrediction(
                        allele="HLA-A*02:01",
                        peptide=pep,
                        score=max(0.0, 1.0 - ic50 / 50000.0),
                        affinity=ic50,
                        percentile_rank=0.1 if ic50 < 100 else 50.0,
                        prediction_method_name="selective_test",
                    )
                )
            return BindingPredictionCollection(preds)

    class SpyTopiary(TopiaryPredictor):
        def __init__(self, model):
            super().__init__(models=[model])
            self.wt_peptides_queried: list[str] = []

        def predict_from_named_peptides(self, name_to_peptide_dict, *args, **kwargs):
            self.wt_peptides_queried.extend(name_to_peptide_dict.values())
            return super().predict_from_named_peptides(name_to_peptide_dict, *args, **kwargs)

    queried_self_peptides: list[list[str]] = []
    real_self_matches = epitope_logic.self_reference_matches

    def spy_self_matches(peptides, antigen, g=None, **kwargs):
        plist = list(peptides)
        queried_self_peptides.append(plist)
        return real_self_matches(plist, antigen, g, **kwargs)

    monkeypatch.setattr(epitope_logic, "self_reference_matches", spy_self_matches)

    cfg = EpitopeConfig(binding_affinity_cutoff=5000.0, min_epitope_score=0.01)

    # 1. Exactly 1 binder -> only that 1 peptide hits self_reference_matches and WT prediction
    spy_one = SpyTopiary(SelectivePredictor({strong_pep}))
    eps = predict_epitopes(spy_one, protein_fragment=fragment, epitope_config=cfg, genome=genome)
    assert len(eps) == 1
    assert eps[0].sequence == strong_pep
    assert queried_self_peptides == [[strong_pep]]
    assert len(spy_one.wt_peptides_queried) == 1
    assert eps[0].wt is not None

    # 2. Zero binders -> zero self_reference_matches calls and zero WT predictions
    queried_self_peptides.clear()
    spy_zero = SpyTopiary(SelectivePredictor(set()))
    eps_zero = predict_epitopes(spy_zero, protein_fragment=fragment, epitope_config=cfg, genome=genome)
    assert eps_zero == []
    assert queried_self_peptides == []
    assert spy_zero.wt_peptides_queried == []


def test_validate_prediction_frame_preserves_exact_row_number_and_peptide_on_error():
    """Fast deduplicated validate_prediction_frame reports exact first failing row metadata."""
    n = 500
    df = pd.DataFrame({
        "kind": ["pMHC_affinity"] * n,
        "allele": ["HLA-A*02:01"] * n,
        "prediction_method_name": ["mhcflurry"] * n,
        "variant": [f"chr1:{i} A>T" for i in range(n)],
        "peptide": [f"SIINFEK{i:02d}" for i in range(n)],
    })
    validate_prediction_frame(df, "unit_test")

    # Inject an invalid allele at index 321 -> normalized row 323
    df.loc[321, "allele"] = "NOT_A_REAL_ALLELE_ZZZ"
    with pytest.raises(
        ValueError,
        match=r"unit_test, normalized row 323, variant 'chr1:321 A>T', peptide 'SIINFEK321'",
    ):
        validate_prediction_frame(df, "unit_test")

    # Allele-free immunogenicity rows with NaN/blank alleles pass cleanly
    df_free = pd.DataFrame({
        "kind": ["immunogenicity", "immunogenicity"],
        "allele": ["", float("nan")],
        "prediction_method_name": ["calis", "calis"],
        "variant": ["v1", "v2"],
        "peptide": ["SIINFEKL", "GILGFVFTL"],
    })
    validate_prediction_frame(df_free, "allele_free_test")


def test_unexpressed_bulk_rna_dna_only_loci_skipped_before_mhc_prediction(tmp_path):
    """0-RNA-read DNA-only loci with 0.0 bulk-RNA TPM are skipped before MHC prediction,
    while expressed DNA-only loci, RNA-backed loci, and explicit overrides are preserved."""
    import isovar
    import varcode
    from pathlib import Path

    b16_dir = Path(__file__).resolve().parent / "data" / "b16.f10"
    variants = varcode.load_vcf(str(b16_dir / "b16.vcf"))
    bam_path = str(b16_dir / "b16.combined.bam")
    isovar_results = list(isovar.run_isovar(variants=variants, alignment_file=bam_path))

    # Build a patient bulk-RNA table with ONLY Wdr13 expressed (64 TPM); Phip is 0.0 TPM
    # and all other genes are absent (0.0 TPM).
    bulk_tsv = tmp_path / "bulk_tpm.tsv"
    bulk_tsv.write_text(
        "gene_symbol\ttpm\n"
        "Wdr13\t64.0\n"
        "Phip\t0.0\n",
        encoding="utf-8",
    )
    bulk_lookup = PatientBulkExpressionLookup(bulk_tsv)
    assert resolve_proxy_expression_filter(
        bulk_lookup, VaccineConfig(combined_score_expr=PROXY_EXPRESSION_COMBINED_SCORE_EXPR)
    ) == (True, 0.0, True)
    assert resolve_proxy_expression_filter(
        bulk_lookup,
        VaccineConfig(
            combined_score_expr=PROXY_EXPRESSION_COMBINED_SCORE_EXPR,
            min_proxy_expression_tpm=0.0,
        ),
    ) == (False, 0.0, False)
    assert resolve_proxy_expression_filter(
        bulk_lookup,
        VaccineConfig(combined_score_expr=SOURCE_AGNOSTIC_COMBINED_SCORE_EXPR),
    ) == (False, 0.0, False)
    cohort_lookup = OncoRefProxyExpressionLookup("SKCM")
    assert resolve_proxy_expression_filter(
        cohort_lookup, VaccineConfig(combined_score_expr=PROXY_EXPRESSION_COMBINED_SCORE_EXPR)
    ) == (False, 0.0, False)
    assert resolve_proxy_expression_filter(
        cohort_lookup,
        VaccineConfig(
            combined_score_expr=PROXY_EXPRESSION_COMBINED_SCORE_EXPR,
            min_proxy_expression_tpm=1.0,
        ),
    ) == (True, 1.0, False)

    # Pure DNA-only isovar_results (no RNA reads)
    dna_only_results = [
        SimpleNamespace(
            variant=v,
            passes_all_filters=False,
            predicted_effect=v.effects().top_priority_effect(),
            read_evidence=None,
            num_alt_reads=0,
            num_total_reads=0,
        )
        for v in variants
    ]

    class SequenceSpyPredictor(TopiaryPredictor):
        def __init__(self):
            super().__init__(
                models=[RandomBindingPredictor(alleles=["H2-Kb"], default_peptide_lengths=[9])]
            )
            self.predicted_sequences: list[str] = []

        def predict_from_named_sequences(self, name_to_sequence_dict, *args, **kwargs):
            self.predicted_sequences.extend(name_to_sequence_dict.values())
            return super().predict_from_named_sequences(name_to_sequence_dict, *args, **kwargs)

    # 1. Default bulk-RNA filter skips 0-TPM loci BEFORE MHC prediction
    spy_filtered = SequenceSpyPredictor()
    filtered_frags: list[MutantProteinFragment] = []
    create_vaccine_peptides_dict(
        isovar_results=dna_only_results,
        mhc_predictor=spy_filtered,
        vaccine_config=VaccineConfig(combined_score_expr=PROXY_EXPRESSION_COMBINED_SCORE_EXPR),
        allow_dna_only_fallback=True,
        proxy_expression_lookup=bulk_lookup,
        retained_protein_fragments=filtered_frags,
    )
    assert filtered_frags
    assert all(f.gene_name == "Wdr13" for f in filtered_frags)
    assert len(spy_filtered.predicted_sequences) == len({f.amino_acids for f in filtered_frags})

    # 2. Explicit min_proxy_expression_tpm=0.0 retains 0-TPM DNA-only loci
    spy_all = SequenceSpyPredictor()
    all_frags: list[MutantProteinFragment] = []
    create_vaccine_peptides_dict(
        isovar_results=dna_only_results,
        mhc_predictor=spy_all,
        vaccine_config=VaccineConfig(
            combined_score_expr=PROXY_EXPRESSION_COMBINED_SCORE_EXPR,
            min_proxy_expression_tpm=0.0,
        ),
        allow_dna_only_fallback=True,
        proxy_expression_lookup=bulk_lookup,
        retained_protein_fragments=all_frags,
    )
    assert len(all_frags) > len(filtered_frags)
    assert len(spy_all.predicted_sequences) > len(spy_filtered.predicted_sequences)

    # 3. RNA-backed variants are NEVER dropped even when their bulk gene TPM is 0.0
    rna_passing = [r for r in isovar_results if r.passes_all_filters]
    assert rna_passing
    zero_bulk_tsv = tmp_path / "all_zero.tsv"
    zero_bulk_tsv.write_text("gene_symbol\ttpm\nWdr13\t0.0\nPhip\t0.0\n", encoding="utf-8")
    zero_bulk = PatientBulkExpressionLookup(zero_bulk_tsv)
    for r in rna_passing:
        frags = build_protein_fragments_for_variant(
            r,
            vaccine_config=VaccineConfig(combined_score_expr=PROXY_EXPRESSION_COMBINED_SCORE_EXPR),
            allow_dna_only_fallback=True,
            proxy_expression_lookup=zero_bulk,
        )
        assert frags, f"RNA-backed variant {r.variant} must never be dropped by bulk-RNA filter"


def test_batched_vectorized_scoring_matches_serial_with_self_and_cta_peptides():
    """Vectorized batched scoring in predict_epitopes_batch matches serial predict_epitopes
    exactly across binders, non-binders, self-proteome hits, and CTA hits."""
    from pyensembl import EnsemblRelease
    from vaxrank.epitope_logic import EpitopePredictionRequest, predict_epitopes_batch
    from vaxrank.vaccine_antigen import (
        AminoAcidInterval,
        TargetableMask,
        TumorSpecificityAttestation,
        VaccineAntigen,
    )

    genome = EnsemblRelease(93)
    att = TumorSpecificityAttestation(
        status="admitted",
        evidence_kind="somatic",
        evidence_source="test",
        rationale_code="test",
    )
    # Include a canonical PRAME CTA 9-mer (SLLQHLIGL), a generic human self-free
    # sequence, and an all-weak-binder sequence.
    ant_cta_hit = VaccineAntigen(
        kind="mutation",
        amino_acids="QQQASLLQHLIGLQQQA",
        targetable_mask=TargetableMask((AminoAcidInterval(4, 13),)),
        tumor_specificity=att,
        source_identifier="CTA_HIT",
        gene_name="PRAME_SYNTH",
    )
    ant_novel = VaccineAntigen(
        kind="mutation",
        amino_acids="WWWWWWWWWWQYMWWWWW",
        targetable_mask=TargetableMask((AminoAcidInterval(5, 14),)),
        tumor_specificity=att,
        source_identifier="NOVEL_HIT",
        gene_name="NOVEL_SYNTH",
    )
    ant_weak = VaccineAntigen(
        kind="mutation",
        amino_acids="CCCCCCCCCCCCCCCCCC",
        targetable_mask=TargetableMask((AminoAcidInterval(5, 10),)),
        tumor_specificity=att,
        source_identifier="WEAK_ONLY",
        gene_name="WEAK_SYNTH",
    )

    class MixedPredictor(BasePredictor):
        def __init__(self):
            super().__init__(
                alleles=["HLA-A*02:01", "HLA-B*07:02"], default_peptide_lengths=[9]
            )

        def predict_peptides(self, peptides):
            preds = []
            for pep in peptides:
                for al in self.alleles:
                    strong = pep in ("SLLQHLIGL", "WWWWWWQYM") and al == "HLA-A*02:01"
                    ic50 = 35.0 if strong else 45000.0
                    preds.append(
                        BindingPrediction(
                            allele=al,
                            peptide=pep,
                            score=max(0.0, 1.0 - ic50 / 50000.0),
                            affinity=ic50,
                            percentile_rank=0.2 if strong else 60.0,
                            prediction_method_name="mixed_test",
                        )
                    )
            return BindingPredictionCollection(preds)

    pred = TopiaryPredictor(models=[MixedPredictor()])
    cfg = EpitopeConfig(binding_affinity_cutoff=5000.0, min_epitope_score=0.01)
    requests = [
        EpitopePredictionRequest(antigen=ant_cta_hit, genome=genome),
        EpitopePredictionRequest(antigen=ant_novel, genome=genome),
        EpitopePredictionRequest(antigen=ant_weak, genome=genome),
    ]
    batch_res = predict_epitopes_batch(pred, requests, epitope_config=cfg)
    serial_res = [
        predict_epitopes(pred, antigen=req.antigen, genome=req.genome, epitope_config=cfg)
        for req in requests
    ]

    assert len(batch_res[0]) == 1
    assert batch_res[0][0].sequence == "SLLQHLIGL"
    assert batch_res[0][0].occurs_in_reference is True
    assert batch_res[0][0].occurs_in_non_CTA_reference is False
    assert len(batch_res[1]) == 1
    assert batch_res[1][0].occurs_in_reference is False
    assert batch_res[1][0].occurs_in_non_CTA_reference is False
    assert batch_res[2] == []

    for b_eps, s_eps in zip(batch_res, serial_res):
        assert len(b_eps) == len(s_eps)
        for b_ep, s_ep in zip(b_eps, s_eps):
            assert b_ep.sequence == s_ep.sequence
            assert b_ep.offset == s_ep.offset
            assert b_ep.occurs_in_reference == s_ep.occurs_in_reference
            assert b_ep.occurs_in_non_CTA_reference == s_ep.occurs_in_non_CTA_reference
            assert b_ep.per_allele_scores == s_ep.per_allele_scores
            assert b_ep.self_reference_match == s_ep.self_reference_match
