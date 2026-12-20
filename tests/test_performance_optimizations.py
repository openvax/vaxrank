"""Regression tests for proteome indexing, CTA caching, batched linker swap, and Isovar workers."""

from unittest.mock import MagicMock

import mhctools.cli
from mhctools import RandomBindingPredictor
from mhctools.base_predictor import BasePredictor
from mhctools.pred import PeptideResult, Prediction
import numpy as np

from vaxrank.cli import entry_point, make_vaxrank_arg_parser, run_vaxrank_from_parsed_args
from vaxrank.compact_kmer_index import CompactKmerIndex
from vaxrank.junction_swap import junction_kmers, optimize_linkers
from vaxrank.reference_proteome import (
    GermlineProteomeOverlay,
    ReferenceProteome,
    SnapshotKmerIndex,
    clear_reference_proteome_caches,
    cta_source_gene_ids_for_genome,
    genome_protein_dict,
    read_annotated_protein_records,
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
    _ = ReferenceProteome(None)
