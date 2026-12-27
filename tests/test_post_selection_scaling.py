"""Regression tests for post-selection scaling, deduplication, and indexed self-matching."""

from dataclasses import replace
from types import SimpleNamespace

import pandas as pd
import pytest
from mhctools.pred import Prediction
from pyensembl import EnsemblRelease, Genome
from topiary import TopiaryResult, combine_sources, rank_candidates
from varcode import Variant

from vaxrank.antigen_input import AntigenDataset
from vaxrank.candidate_epitope import CandidateEpitope, Peptide
from vaxrank.compact_kmer_index import CompactKmerIndex
from vaxrank.construct_replay import initialize_construct_replay, record_products, restore_products
from vaxrank.epitope_config import EpitopeConfig
from vaxrank.epitope_dataset import EpitopeDataset
from vaxrank.epitope_dsl import epitopes_to_topiary_df, genotype_lookup, result_with_kind_support
from vaxrank.epitope_io import ALLELE_CREDIT_COLUMN, annotate_credited_alleles
from vaxrank.allele_evidence import AlleleAttribution
from vaxrank.input_coverage import ranking_coverage
from vaxrank.input_scope import InputProvenance, InputScope
from vaxrank.mutant_protein_fragment import MutantProteinFragment
from vaxrank.peptide import PeptideConstructConfig, assemble_peptide_constructs
from vaxrank.reference_proteome import clear_reference_proteome_caches, self_reference_matches
from vaxrank.vaccine_antigen import (
    AminoAcidInterval,
    TargetableMask,
    TumorSpecificityAttestation,
    VaccineAntigen,
)
from vaxrank.vaccine_config import VaccineConfig
from vaxrank.vaccine_peptide import VaccinePeptide


def _make_pred(peptide, allele="HLA-A*02:01", value=50.0):
    return Prediction(
        kind="pMHC_affinity",
        peptide=peptide,
        allele=allele,
        predictor_name="mhcflurry",
        predictor_version="2.1.1",
        value=value,
        score=0.5,
        percentile_rank=1.0,
    )


def _make_antigen(seq="MAAAAAKGGGGGG", gene_id="ENSG00000100001", gene_name="GENE1", excluded=()):
    return VaccineAntigen(
        kind="mutation",
        amino_acids=seq,
        targetable_mask=TargetableMask(
            intervals=(AminoAcidInterval(start=0, end=len(seq)),),
        ),
        tumor_specificity=TumorSpecificityAttestation(
            status="admitted",
            evidence_kind="somatic",
            evidence_source="test",
            rationale_code="test",
        ),
        gene_id=gene_id,
        gene_name=gene_name,
        source_identifier=gene_name,
        self_reference_excluded_gene_ids=tuple(excluded),
    )


def test_batch_mutations_and_add_mutations_preserve_tuple_contract():
    """Batched mutation additions match sequential add_mutation and stay tuple-backed."""
    variant = Variant("1", 100, "A", "T", genome=EnsemblRelease(110))
    prov = InputProvenance(
        input_id="vcf_bam:batch-test",
        source_format="vcf_bam",
        path="test.vcf",
        content_sha256="0" * 64,
        scope=InputScope(patient_id="P1", reference_assembly="GRCh38", mhc_alleles=("HLA-A*02:01",)),
    )
    pairs = []
    for idx in range(10):
        seq = f"AA{'ACDEFGHIKL'[idx]}SIINFEKLKK"
        frag = MutantProteinFragment(
            variant=variant,
            gene_name=f"G{idx}",
            amino_acids=seq,
            mutant_amino_acid_start_offset=2,
            mutant_amino_acid_end_offset=3,
            supporting_reference_transcripts=[],
            n_overlapping_reads=0,
            n_alt_reads=0,
            n_ref_reads=0,
            n_alt_reads_supporting_protein_sequence=0,
        )
        ep = CandidateEpitope(
            sequence=seq[2:10],
            source_sequence=seq,
            offset=2,
            source_name=f"G{idx}",
            predictions=(_make_pred(seq[2:10]),),
            patient_alleles=("HLA-A*02:01",),
        )
        pairs.append((frag, [ep]))

    seq_ds = EpitopeDataset.from_predictions(())
    seq_ds.provenance = (prov,)
    for frag, eps in pairs:
        seq_ds.add_mutation(frag, eps)

    batch_ds = EpitopeDataset.from_predictions(())
    batch_ds.provenance = (prov,)
    batch_ds.add_mutations(pairs)

    assert isinstance(batch_ds.epitopes, tuple)
    assert batch_ds.epitopes == seq_ds.epitopes
    assert batch_ds.antigens == seq_ds.antigens
    assert batch_ds.mutation_fragments == seq_ds.mutation_fragments

    # Nested batch_mutations and exception safety flush partial additions cleanly.
    nested_ds = EpitopeDataset.from_predictions(())
    nested_ds.provenance = (prov,)
    with pytest.raises(RuntimeError, match="boom"):
        with nested_ds.batch_mutations():
            with nested_ds.batch_mutations():
                nested_ds.add_mutation(*pairs[0])
            nested_ds.add_mutation(*pairs[1])
            raise RuntimeError("boom")
    assert len(nested_ds.epitopes) == 2
    assert isinstance(nested_ds.epitopes, tuple)


def test_genotype_lookup_fast_tuple_for_uniform_and_callable_for_heterogeneous():
    """Uniform genotypes covering the frame return a flat tuple; heterogeneous or partial frames stay per-peptide."""
    alleles = ("HLA-A*01:01", "HLA-A*02:01")
    ep1 = CandidateEpitope(
        sequence="SIINFEKL",
        source_sequence="AASIINFEKLAA",
        offset=2,
        prediction_id="p1",
        predictions=(_make_pred("SIINFEKL", "HLA-A*01:01"), _make_pred("SIINFEKL", "HLA-A*02:01")),
        patient_alleles=alleles,
    )
    ep2 = CandidateEpitope(
        sequence="GILGFVFTL",
        source_sequence="AAGILGFVFTLAA",
        offset=2,
        prediction_id="p2",
        predictions=(_make_pred("GILGFVFTL", "HLA-A*01:01"), _make_pred("GILGFVFTL", "HLA-A*02:01")),
        patient_alleles=alleles,
    )
    group_cols = ["prediction_id", "peptide", "peptide_offset", "allele"]
    df = epitopes_to_topiary_df([ep1, ep2])

    # Uniform genotype covering every row in df -> flat tuple (Topiary vectorized cross-join path)
    declared = genotype_lookup([ep1, ep2], group_cols, df=df)
    assert declared == alleles

    # Extra row in df whose identity is absent from epitopes -> must NOT inherit genotype
    extra_row = pd.DataFrame([{
        **df.iloc[0].to_dict(),
        "prediction_id": "unknown-source",
        "peptide": "AAAAAAAA",
    }])
    df_with_unknown = pd.concat([df, extra_row], ignore_index=True)
    declared_unknown = genotype_lookup([ep1, ep2], group_cols, df=df_with_unknown)
    assert callable(declared_unknown)
    assert declared_unknown({"prediction_id": "unknown-source", "peptide": "AAAAAAAA", "peptide_offset": 2}) == ()
    assert declared_unknown({"prediction_id": "p1", "peptide": "SIINFEKL", "peptide_offset": 2}) == alleles

    # Heterogeneous per-peptide genotypes (LENS) -> per-peptide callable
    ep2_subset = replace(
        ep2,
        predictions=(_make_pred("GILGFVFTL", "HLA-A*02:01"),),
        patient_alleles=("HLA-A*02:01",),
    )
    df_het = epitopes_to_topiary_df([ep1, ep2_subset])
    declared_het = genotype_lookup([ep1, ep2_subset], group_cols, df=df_het)
    assert callable(declared_het)
    assert declared_het({"prediction_id": "p1", "peptide": "SIINFEKL", "peptide_offset": 2}) == alleles
    assert declared_het({"prediction_id": "p2", "peptide": "GILGFVFTL", "peptide_offset": 2}) == ("HLA-A*02:01",)


def test_sliced_isolates_prediction_dicts_without_deepcopying_leaves():
    """Peptide.sliced and CandidateEpitope.sliced isolate dict levels while sharing immutable Prediction leaves."""
    pred = _make_pred("SIINFEKL")
    pep = Peptide(
        sequence="SIINFEKL",
        source_sequence="AAAASIINFEKLGGGG",
        offset=4,
        predictions=(pred,),
    )
    ep = CandidateEpitope(
        sequence="SIINFEKL",
        source_sequence="AAAASIINFEKLGGGG",
        offset=4,
        predictions=(pred,),
        per_allele_scores={"HLA-A*02:01": 0.8},
    )

    sliced_pep = pep.sliced(2, 14)
    sliced_ep = ep.sliced(2, 14)
    assert sliced_pep is not None and sliced_ep is not None
    assert sliced_pep.offset == 2 and sliced_ep.offset == 2

    # Immutable Prediction leaves are preserved by identity (no deepcopy on leaves)
    assert sliced_pep.predictions_flat()[0] is pep.predictions_flat()[0]
    assert sliced_ep.predictions_flat()[0] is ep.predictions_flat()[0]

    # Mutating any dict level of predictions on the slice does not leak back
    sliced_ep.predictions["pMHC_affinity"]["mhcflurry"]["2.1.1"] = ()
    sliced_ep.predictions["pMHC_affinity"]["extra"] = {}
    sliced_ep.predictions["extra_kind"] = {}
    assert ep.predictions["pMHC_affinity"]["mhcflurry"]["2.1.1"] == (pred,)
    assert "extra" not in ep.predictions["pMHC_affinity"]
    assert "extra_kind" not in ep.predictions


def test_ranking_coverage_and_antigen_dataset_deduplicate_to_native_json(monkeypatch):
    """Shared VaccineAntigen instances are serialized once per unique object, not once per epitope."""
    import vaxrank.antigen_input as antigen_input_mod
    import vaxrank.input_coverage as input_coverage_mod
    from vaxrank.external_input import ExternalRankingResult
    from vaxrank.external_report import ExternalReport
    from vaxrank.native_serialization import to_native_json as real_to_native_json

    a1 = _make_antigen("MAAAAAKGGGGGG", gene_id="ENSG00000100001", gene_name="GENE1")
    a2 = _make_antigen("MCCCCCKTTTTTT", gene_id="ENSG00000100002", gene_name="GENE2")
    prov = InputProvenance(
        input_id="antigens:dedup-test",
        source_format="antigens",
        path="antigens.json",
        content_sha256="0" * 64,
        scope=InputScope(patient_id="P1", reference_assembly="GRCh38", mhc_alleles=("HLA-A*02:01",)),
    )
    epitopes = []
    antigens_map = {}
    for idx in range(100):
        antigen = a1 if idx < 50 else a2
        pid = f"obs-{idx}"
        ep = CandidateEpitope(
            sequence=antigen.amino_acids[1:9],
            source_sequence=antigen.amino_acids,
            offset=1,
            prediction_id=pid,
            predictions=(_make_pred(antigen.amino_acids[1:9]),),
            patient_alleles=("HLA-A*02:01",),
            input_provenance=prov,
        )
        epitopes.append(ep)
        antigens_map[pid] = antigen

    ds = EpitopeDataset.from_predictions(epitopes, antigens=antigens_map)
    ds.provenance = (prov,)

    calls = []

    def spy_to_native_json(obj):
        calls.append(id(obj))
        return real_to_native_json(obj)

    monkeypatch.setattr(antigen_input_mod, "to_native_json", spy_to_native_json)
    monkeypatch.setattr(input_coverage_mod, "to_native_json", spy_to_native_json)

    ad = AntigenDataset.from_epitope_dataset(ds)
    assert len(ad.antigens) == 2
    assert len(calls) == 2

    calls.clear()
    rep = ExternalReport("antigens", "antigens.json", report_df=ds.report_frame(),
                         epitopes=ds.epitopes, dataset=ds, input_provenance=prov)
    cov = ranking_coverage(
        ds, [rep], [ExternalRankingResult(entries=(), excluded_sources=())], []
    )
    assert len(cov["sources"]) == 2
    # 2 unique antigens in AntigenDataset.from_epitope_dataset + 2 in ranking_coverage
    assert len(calls) == 4


def test_select_representatives_matches_topiary_for_unique_and_duplicate_candidates():
    """Vectorized select_representatives matches topiary.rank_candidates across unique, tie, and conflicting duplicates."""
    # Two unique candidates + one duplicated peptide-allele candidate across two sources.
    e_unique_1 = CandidateEpitope(
        sequence="SIINFEKL", source_sequence="AASIINFEKLAA", offset=2, prediction_id="u1",
        predictions=(_make_pred("SIINFEKL", "HLA-A*02:01", 20.0),),
        patient_alleles=("HLA-A*02:01",), per_allele_scores={"HLA-A*02:01": 0.9},
    )
    e_unique_2 = CandidateEpitope(
        sequence="GILGFVFTL", source_sequence="AAGILGFVFTLAA", offset=2, prediction_id="u2",
        predictions=(_make_pred("GILGFVFTL", "HLA-A*02:01", 80.0),),
        patient_alleles=("HLA-A*02:01",), per_allele_scores={"HLA-A*02:01": 0.4},
    )
    e_dup_a = CandidateEpitope(
        sequence="NLVPMVATV", source_sequence="AANLVPMVATVAA", offset=2, prediction_id="d1",
        predictions=(_make_pred("NLVPMVATV", "HLA-A*02:01", 40.0),),
        patient_alleles=("HLA-A*02:01",), per_allele_scores={"HLA-A*02:01": 0.7},
    )
    e_dup_b = CandidateEpitope(
        sequence="NLVPMVATV", source_sequence="BBNLVPMVATVBB", offset=2, prediction_id="d2",
        predictions=(_make_pred("NLVPMVATV", "HLA-A*02:01", 200.0),),
        patient_alleles=("HLA-A*02:01",), per_allele_scores={"HLA-A*02:01": 0.3},
    )
    df1 = epitopes_to_topiary_df([e_unique_1, e_unique_2, e_dup_a])
    df2 = epitopes_to_topiary_df([e_dup_b])
    combined = combine_sources(
        {"src1": result_with_kind_support(df1), "src2": result_with_kind_support(df2)},
        sample_name="P1",
    )
    ids = dict(combined.df[["prediction_id", "source_observation_id"]].drop_duplicates().itertuples(index=False, name=None))
    epitopes = tuple(
        replace(e, prediction_id=ids[e.prediction_id])
        for e in (e_unique_1, e_unique_2, e_dup_a, e_dup_b)
    )

    # Conflicting duplicate scores with duplicates='error' must raise via Topiary.
    ds_err = EpitopeDataset(result=combined, epitopes=epitopes)
    with pytest.raises(ValueError, match="conflicting scores"):
        ds_err.select_representatives(duplicates="error")

    # Compare duplicates='best' and duplicates='worst' directly against topiary.rank_candidates.
    for policy in ("best", "worst"):
        ds = EpitopeDataset(result=combined, epitopes=epitopes)
        selected = ds.select_representatives(duplicates=policy)

        ref_frame = combined.long_df.loc[combined.long_df.source_observation_id.notna()].copy()
        scores = {
            (e.prediction_group_source, allele): score
            for e in epitopes for allele, score in e.per_allele_scores.items()
        }
        ref_frame["vaxrank_selection_score"] = [
            scores.get((obs_id, allele))
            for obs_id, allele in zip(ref_frame["source_observation_id"], ref_frame["candidate_allele"])
        ]
        ref_ranked = rank_candidates(
            TopiaryResult(ref_frame, metadata=combined.metadata),
            "vaxrank_selection_score",
            duplicates=policy,
        )
        expected_reps = [
            {
                "source_observation_id": row.source_observation_id,
                "candidate_id": row.candidate_id,
                "candidate_allele": row.candidate_allele,
                "candidate_observations": row.candidate_observations,
                "prediction_id": row.source_observation_id,
            }
            for row in ref_ranked.itertuples()
        ]
        assert ds.selection["representatives"] == expected_reps
        assert selected == {(r["prediction_id"], r["candidate_allele"]) for r in expected_reps}


def test_indexed_self_reference_matches_equals_brute_force_and_respects_boundaries(tmp_path):
    """Indexed CompactKmerIndex.matching_entry_indices & self_reference_matches match brute-force on all edge cases."""
    clear_reference_proteome_caches()
    # Build >70 KB of protein sequences to trigger CompactKmerIndex's 4-mer NumPy bucket path.
    proteins = [
        ("ENSG00000000001", "CTA1", "M" + "ACDEFGHIKL" * 10 + "SIINFEKL" + "QRSTVWY" * 10),
        ("ENSG00000000002", "NONCTA", "M" + "WWWWWWWWWW" + "SIINFEKL" + "U*X" + "PPPPPPPPP"),
        ("ENSG00000000003", "TAIL", "M" + "GGGGGGGGGG" + "ACDE"),
        ("ENSG00000000004", "HEAD", "FGHK" + "MMMMMMMMMM"),
    ]
    # Pad with distinct filler proteins so total haystack > 65_536 bytes.
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    for idx in range(120):
        c1, c2, c3 = alphabet[idx % 20], alphabet[(idx // 20) % 20], alphabet[(idx * 7) % 20]
        seq = "M" + (c1 + c2 + c3 + "VYLQ" + c2) * 80
        proteins.append((f"ENSG0000001{idx:04d}", f"PAD{idx}", seq))

    haystack = b"\x00".join(seq.encode("utf-8") for _, _, seq in proteins)
    assert len(haystack) > 65_536
    index = CompactKmerIndex(haystack, min_len=1, max_len=1 << 30)

    queries = [
        "SIINFEKL",       # matches both CTA1 and NONCTA
        "FEKLU*X",        # non-standard residues (*, U, X) -> fallback scan
        "ACD",            # < 4 aa -> fallback scan
        "ACDEFGHK",       # spans boundary between TAIL and HEAD -> must NOT match!
        "WWWWWWWW",       # hit in NONCTA
        "YYYYYYYY",       # miss
        "",               # empty -> must NOT match
        proteins[10][2][5:14],  # hit inside filler protein
    ]
    for query in queries:
        expected = {i for i, (_, _, seq) in enumerate(proteins) if query and query in seq}
        assert index.matching_entry_indices(query) == expected

    # Verify self_reference_matches with a real local Genome + CTA gene exclusion.
    gtf_lines, cdna_lines, prot_lines = [], [], []
    for i, (gene_id, gene_name, seq) in enumerate(proteins[:4]):
        start = 1001 + i * 2000
        end = start + len(seq) * 3 + 2
        tid = f"ENST{i:011d}"
        pid = f"ENSP{i:011d}"
        attrs = (
            f'gene_id "{gene_id}"; gene_name "{gene_name}"; transcript_id "{tid}"; '
            f'transcript_name "{gene_name}-201"; exon_number "1"; exon_id "E{i}"; '
            f'protein_id "{pid}"; gene_biotype "protein_coding"; transcript_biotype "protein_coding";'
        )
        for feat in ("gene", "transcript", "exon"):
            gtf_lines.append(f"1\ttest\t{feat}\t{start}\t{end}\t.\t+\t.\t{attrs}\n")
        gtf_lines.append(f"1\ttest\tCDS\t{start}\t{end - 3}\t.\t+\t0\t{attrs}\n")
        cdna_lines.append(f">{tid}\n" + "ATG" + "GCT" * (len(seq) - 1) + "TAA\n")
        prot_lines.append(f">{pid} transcript:{tid}\n{seq}\n")
    gtf = tmp_path / "self_ref.gtf"
    cdna = tmp_path / "self_cdna.fa"
    prot = tmp_path / "self_prot.fa"
    gtf.write_text("".join(gtf_lines))
    cdna.write_text("".join(cdna_lines))
    prot.write_text("".join(prot_lines))
    genome = Genome(
        reference_name="self-idx-ref",
        annotation_name="test",
        annotation_version=1,
        gtf_path_or_url=str(gtf),
        transcript_fasta_paths_or_urls=[str(cdna)],
        protein_fasta_paths_or_urls=[str(prot)],
        cache_directory_path=str(tmp_path / "self_cache"),
    )
    genome.index()

    # Excluding ENSG00000000001 (CTA1) must still report ENSG00000000002 (NONCTA) for SIINFEKL
    antigen = _make_antigen(excluded=("ENSG00000000001",))
    matches = self_reference_matches(["SIINFEKL", "ACDEFGHK", "WWWWWWWW", "YYYYYYYY"], antigen, genome)
    assert matches["SIINFEKL"].occurs is True
    assert {s.gene_id for s in matches["SIINFEKL"].sources} == {"ENSG00000000002"}
    assert matches["WWWWWWWW"].occurs is True
    assert {s.gene_id for s in matches["WWWWWWWW"].sources} == {"ENSG00000000002"}
    assert matches["ACDEFGHK"].occurs is False
    assert matches["YYYYYYYY"].occurs is False


def test_annotate_credited_alleles_and_record_products_replay(tmp_path):
    """Column-zipped annotate_credited_alleles and pre-indexed record_products preserve exact semantics."""
    ep = CandidateEpitope(
        sequence="SIINFEKL",
        source_sequence="AASIINFEKLGG",
        offset=2,
        prediction_id="p1",
        predictions=(_make_pred("SIINFEKL", "HLA-A*02:01"), _make_pred("SIINFEKL", "HLA-B*07:02")),
        patient_alleles=("HLA-A*02:01", "HLA-B*07:02"),
        per_allele_scores={"HLA-A*02:01": 0.9, "HLA-B*07:02": 0.1},
        allele_attributions=(
            AlleleAttribution(
                allele="HLA-A*02:01",
                source="selected",
                rank_kind="pMHC_affinity",
                rank_predictor="mhcflurry",
                rank_value=50.0,
                rank_position=1,
            ),
        ),
    )
    report_df = pd.DataFrame([
        {"Prediction identity": "p1", "Mutant peptide sequence": "SIINFEKL", "Peptide offset": 2, "Allele": "HLA-A*02:01"},
        {"Prediction identity": "p1", "Mutant peptide sequence": "SIINFEKL", "Peptide offset": 2, "Allele": "HLA-B*07:02"},
    ])
    annotated = annotate_credited_alleles(report_df, [ep])
    assert annotated[ALLELE_CREDIT_COLUMN].iloc[0] == ep.allele_attributions[0].reason()
    assert annotated[ALLELE_CREDIT_COLUMN].iloc[1] == "no"

    # Pre-indexed record_products matches restore_products replay cleanly
    antigen = _make_antigen("MAAAAASIINFEKLGGGGGG", gene_name="GENE1")
    ep_for_vp = CandidateEpitope(
        sequence="SIINFEKL",
        source_sequence=antigen.amino_acids,
        offset=6,
        prediction_id="p1",
        predictions=(_make_pred("SIINFEKL", "HLA-A*02:01"),),
        patient_alleles=("HLA-A*02:01",),
        per_allele_scores={"HLA-A*02:01": 0.9},
        overlaps_targetable=True,
    )
    vp = VaccinePeptide(antigen=antigen, epitopes=[ep_for_vp])
    ranked = [(antigen, [vp])]
    ds = EpitopeDataset.from_predictions([ep_for_vp], config=EpitopeConfig())
    args = SimpleNamespace(output_epitopes=str(tmp_path / "out.tsv"), output_dir=str(tmp_path))
    state = initialize_construct_replay(args, ds, VaccineConfig())
    p_cfg = PeptideConstructConfig()
    products = assemble_peptide_constructs(ranked, p_cfg)
    record_products(args, ranked, "peptide", p_cfg, products, state=state)
    restored = restore_products(args, ranked, "peptide", p_cfg, state=state)
    assert restored == products


def test_prepare_direct_report_preserves_shared_mutation_fragment_identity(tmp_path, monkeypatch):
    """Updating dna_vaf in prepare_direct_report preserves one shared MutantProteinFragment per variant."""
    import varcode.cli
    from varcode import VariantCollection
    from vaxrank.direct_input import prepare_direct_report

    v1 = Variant("1", 100, "A", "T", genome=EnsemblRelease(110))
    v2 = Variant("1", 200, "C", "G", genome=EnsemblRelease(110))
    f1 = MutantProteinFragment(
        variant=v1, gene_name="G1", amino_acids="AASIINFEKLKK",
        mutant_amino_acid_start_offset=2, mutant_amino_acid_end_offset=3,
        supporting_reference_transcripts=[], n_overlapping_reads=0,
        n_alt_reads=0, n_ref_reads=0, n_alt_reads_supporting_protein_sequence=0,
    )
    f2 = MutantProteinFragment(
        variant=v2, gene_name="G2", amino_acids="AAGILGFVFTLKK",
        mutant_amino_acid_start_offset=2, mutant_amino_acid_end_offset=3,
        supporting_reference_transcripts=[], n_overlapping_reads=0,
        n_alt_reads=0, n_ref_reads=0, n_alt_reads_supporting_protein_sequence=0,
    )
    vcf = tmp_path / "direct.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

    def fake_run(args, *, epitope_dataset, epitope_config_override, loaded_variants=None):
        with epitope_dataset.batch_mutations():
            epitope_dataset.add_mutation(f1, [
                CandidateEpitope(sequence=f1.amino_acids[i:i + 8], source_sequence=f1.amino_acids,
                                 offset=i, source_name="G1",
                                 predictions=(_make_pred(f1.amino_acids[i:i + 8]),),
                                 patient_alleles=("HLA-A*02:01",))
                for i in range(4)
            ])
            epitope_dataset.add_mutation(f2, [
                CandidateEpitope(sequence=f2.amino_acids[i:i + 8], source_sequence=f2.amino_acids,
                                 offset=i, source_name="G2",
                                 predictions=(_make_pred(f2.amino_acids[i:i + 8]),),
                                 patient_alleles=("HLA-A*02:01",))
                for i in range(4)
            ])
        return SimpleNamespace(
            isovar_results=[SimpleNamespace(variant=v1), SimpleNamespace(variant=v2)],
            variant_properties=lambda **kwargs: [
                {"is_coding_nonsynonymous": True, "rna_support": False, "dna_vaf": 0.4},
                {"is_coding_nonsynonymous": True, "rna_support": False, "dna_vaf": 0.6},
            ],
        )

    monkeypatch.setattr(varcode.cli, "variant_collection_from_args", lambda args: VariantCollection([v1, v2]))
    monkeypatch.setattr("vaxrank.vaf.extract_dna_vaf_by_variant", lambda vs, **kw: {v1: 0.4, v2: 0.6})

    args = SimpleNamespace(
        vcf=[str(vcf)], maf=None, variant=None, json_variants=None, bam=None,
        germline_vcf=None, input_manifest=None, output_patient_id="P1",
        mhc_alleles="HLA-A*02:01", mhc_alleles_file=None,
        combine_cis_snvs=False, reference_context=None, tumor_sample_name=None,
    )
    report = prepare_direct_report(args, [], EpitopeConfig(), direct_runner=fake_run)
    assert len(report.dataset.mutation_fragments) == 8
    # 8 epitopes across 2 variants must still share only 2 MutantProteinFragment instances!
    assert len({id(frag) for frag in report.dataset.mutation_fragments.values()}) == 2
    assert {frag.dna_vaf for frag in report.dataset.mutation_fragments.values()} == {0.4, 0.6}


def test_single_pass_native_serialization_matches_serializable_and_rejects_metadata_dicts():
    """Fast Prediction/CandidateEpitope serialization matches to_serializable_repr, decodes serializable 2.0 enums/mappings, and rejects malformed/unallowlisted payloads."""
    from collections import OrderedDict
    import json
    import os
    from serializable.helpers import to_serializable_repr
    from varcode import ProteinCompleteness
    from vaxrank.native_serialization import (
        _native_serializable_classes,
        from_native_json,
        to_native_json,
        to_native_repr,
        validate_native_repr,
    )

    ep = CandidateEpitope(
        sequence="SIINFEKL",
        source_sequence="AASIINFEKLGG",
        offset=2,
        prediction_id="p1",
        predictions=(_make_pred("SIINFEKL", "HLA-A*02:01", 25.0),),
        patient_alleles=("HLA-A*02:01",),
        per_allele_scores={"HLA-A*02:01": 0.9},
    )
    assert to_native_repr(ep) == to_serializable_repr(ep)
    assert from_native_json(to_native_json(ep), CandidateEpitope) == ep

    from vaxrank.mrna import RNAConstruct
    from vaxrank.peptide import PeptideConstruct

    shared_alts = [{"sequence": f"PEPTIDE{i}", "score": float(i)} for i in range(12)]
    peptide_construct = PeptideConstruct(
        name="p1",
        sequence="SIINFEKL",
        antigen_names=["PRAME"],
        components={"mode": "slp", "window_selection": {"alternatives": shared_alts}},
        manufacturability={"cterm_7mer_gravy_score": 0.1},
    )
    rna_construct = RNAConstruct(
        name="r1",
        antigen_names=["PRAME"],
        sequence="AUGUAA",
        components={"window_selection": {"alternatives": shared_alts}},
        cds_aa="M",
        cds_nt="AUGUAA",
    )
    assert to_native_repr(peptide_construct) == to_serializable_repr(peptide_construct)
    assert to_native_repr(rna_construct) == to_serializable_repr(rna_construct)
    assert from_native_json(to_native_json(peptide_construct), PeptideConstruct) == peptide_construct
    assert from_native_json(to_native_json(rna_construct), RNAConstruct) == rna_construct
    # Shared alternatives preserve identity across constructs within one to_native_repr call.
    pair_repr = to_native_repr([peptide_construct, rna_construct])
    assert (
        pair_repr[0]["components"]["window_selection"]["alternatives"]
        is pair_repr[1]["components"]["window_selection"]["alternatives"]
    )

    # Serializable 2.0 escaped dicts, OrderedDicts, and Varcode ProteinCompleteness enums round-trip cleanly.
    wire_v2 = {
        "plain": {
            "__class__": {"__module__": "builtins", "__name__": "dict"},
            "__value__": [["__module__", "os"], ["__name__", "system"]],
        },
        "ordered": {
            "__class__": {"__module__": "collections", "__name__": "OrderedDict"},
            "__value__": [["__class__", "custom"]],
        },
        "completeness": {
            "__class__": {
                "__module__": ProteinCompleteness.__module__,
                "__name__": ProteinCompleteness.__name__,
            },
            "__member__": "START_TO_STOP",
        },
    }
    restored_wire = from_native_json(json.dumps(wire_v2), dict)
    assert restored_wire == {
        "plain": {"__module__": "os", "__name__": "system"},
        "ordered": OrderedDict([("__class__", "custom")]),
        "completeness": ProteinCompleteness.START_TO_STOP,
    }
    assert type(restored_wire["ordered"]) is OrderedDict
    assert restored_wire["completeness"] is ProteinCompleteness.START_TO_STOP

    # Live ProteinCompleteness round-trip through to_native_json / from_native_json.
    assert (
        from_native_json(to_native_json(ProteinCompleteness.START_TO_STOP), ProteinCompleteness)
        is ProteinCompleteness.START_TO_STOP
    )

    # Invalid enum members and malformed mapping entries fail during both validation and decoding.
    registry = _native_serializable_classes()
    bad_enum = {
        "__class__": {
            "__module__": ProteinCompleteness.__module__,
            "__name__": ProteinCompleteness.__name__,
        },
        "__member__": "NOT_A_MEMBER",
    }
    with pytest.raises(ValueError, match="Invalid native serialized enum member"):
        validate_native_repr(bad_enum, registry)
    with pytest.raises(ValueError, match="has no member named"):
        from_native_json(json.dumps(bad_enum), ProteinCompleteness)

    bad_mapping = {
        "__class__": {"__module__": "builtins", "__name__": "dict"},
        "__value__": [["only_key"]],
    }
    with pytest.raises(ValueError, match="Malformed native serialized mapping item"):
        validate_native_repr(bad_mapping, registry)
    with pytest.raises(ValueError, match="Expected \\[key, value\\] pair"):
        from_native_json(json.dumps(bad_mapping), dict)

    # Raw unescaped metadata dicts and unallowlisted callables remain rejected.
    with pytest.raises(ValueError, match="not permitted"):
        to_native_json({"bad": {"__module__": "os", "__name__": "system"}})
    with pytest.raises(ValueError, match="not permitted"):
        from_native_json(json.dumps({"bad": {"__module__": "os", "__name__": "system"}}), dict)
    with pytest.raises(ValueError, match="not permitted"):
        to_native_json({"bad": os.system})
