"""Regression tests for multi-reading-frame RNA (#1107) and multi-isoform DNA fallback (#1112)."""

from __future__ import annotations

from types import SimpleNamespace

from mhctools import BindingPrediction, BindingPredictionCollection, RandomBindingPredictor
from pyensembl import EnsemblRelease, Genome
from varcode import Variant

from vaxrank.core_logic import (
    build_protein_fragments_for_variant,
    create_vaccine_peptides_dict,
    run_vaxrank,
    select_vaccine_peptides_across_fragments,
    select_vaccine_peptides_by_reading_frame,
    vaccine_peptides_for_variant,
)
from vaxrank.epitope_config import EpitopeConfig
from vaxrank.epitope_dataset import EpitopeDataset, dataset_ranking_result
from vaxrank.external_input import ExternalConstructOptions
from vaxrank.external_report import ExternalReport
from vaxrank.input_coverage import report_source_key
from vaxrank.input_scope import InputProvenance, InputScope
from vaxrank.mutant_protein_fragment import (
    MutantProteinFragment,
    reading_frame_key,
    reading_frame_label,
    resolve_effect_for_protein_sequence,
)
from vaxrank.vaccine_config import VaccineConfig


class _TargetedClassIPredictor(RandomBindingPredictor):
    """Deterministic predictor giving strong binding only to specified peptides."""

    mhc_class = "I"

    def __init__(
        self,
        alleles,
        strong_peptides,
        *,
        weak_peptides=(),
        default_peptide_lengths=(9, 10, 12),
    ):
        super().__init__(
            alleles=list(alleles),
            default_peptide_lengths=list(default_peptide_lengths),
        )
        self.min_peptide_length = 8
        self.max_peptide_length = 15
        self._strong = set(strong_peptides)
        self._weak = set(weak_peptides)

    def predict_peptides(self, peptides):
        preds = []
        for p in peptides:
            if p in self._strong:
                score, affinity, rank = 0.95, 15.0, 0.15
            elif p in self._weak:
                score, affinity, rank = 0.20, 350.0, 1.5
            else:
                score, affinity, rank = 0.001, 15000.0, 60.0
            for allele in self.alleles:
                preds.append(
                    BindingPrediction(
                        allele=allele,
                        peptide=p,
                        score=score,
                        affinity=affinity,
                        percentile_rank=rank,
                        prediction_method_name="targeted_stub",
                    )
                )
        return BindingPredictionCollection(preds)


def _make_protein_seq(
    amino_acids: str,
    start: int,
    end: int,
    *,
    gene_name: str,
    transcripts,
    supporting_reads: int,
    supporting_fragments: int | None = None,
):
    frags = supporting_reads if supporting_fragments is None else supporting_fragments
    return SimpleNamespace(
        amino_acids=amino_acids,
        contains_mutation=True,
        mutation_start_idx=start,
        mutation_end_idx=end,
        ends_with_stop_codon=False,
        frameshift=True,
        gene_name=gene_name,
        transcripts=list(transcripts),
        num_supporting_reads=supporting_reads,
        num_supporting_fragments=frags,
    )


def _cdkn2a_dual_frame_setup():
    """Build real GRCh38 (Ensembl 93) CDKN2A p.A68fs variant with p14ARF (#1) + p16INK4a (#2)."""
    grch38 = EnsemblRelease(93)
    variant = Variant("9", 21971155, "CG", "", genome=grch38)
    tx_p14 = grch38.transcript_by_id("ENST00000579755")
    tx_p16 = grch38.transcript_by_id("ENST00000304494")
    eff_p14 = variant.effect_on_transcript(tx_p14)
    eff_p16 = variant.effect_on_transcript(tx_p16)

    p14_prot = eff_p14.mutant_protein_sequence
    p14_start = eff_p14.aa_mutation_start_offset
    p14_seq = _make_protein_seq(
        p14_prot[max(0, p14_start - 12):p14_start + 37],
        min(12, p14_start),
        len(p14_prot[max(0, p14_start - 12):p14_start + 37]),
        gene_name="CDKN2A",
        transcripts=[tx_p14],
        supporting_reads=500,
    )
    p16_aa = "VMMMGSARVAELLLLHGGAQLRRPRHSHPTRARRCPGGLPGH"
    assert "AELLLLHGGAQL" in p16_aa
    assert p16_aa in eff_p16.mutant_protein_sequence
    p16_seq = _make_protein_seq(
        p16_aa,
        9,
        len(p16_aa),
        gene_name="CDKN2A",
        transcripts=[tx_p16],
        supporting_reads=320,
    )
    isovar_result = SimpleNamespace(
        variant=variant,
        passes_all_filters=True,
        predicted_effect=eff_p14,
        top_protein_sequence=p14_seq,
        sorted_protein_sequences=[p14_seq, p16_seq],
        distinct_reading_frame_protein_sequences=[p14_seq, p16_seq],
        num_total_reads=1000,
        num_alt_reads=820,
        num_ref_reads=180,
        num_total_fragments=1000,
        num_alt_fragments=820,
        num_ref_fragments=180,
    )
    return grch38, variant, isovar_result, p14_seq, p16_seq, eff_p14, eff_p16


def test_cdkn2a_dual_reading_frame_rna_recovers_p16ink4a_in_single_batched_and_dataset_paths():
    """Score both CDKN2A p14ARF (#1) and p16INK4a (#2) reading frames from Isovar (#1107)."""
    grch38, variant, cdkn2a_result, p14_seq, p16_seq, eff_p14, eff_p16 = _cdkn2a_dual_frame_setup()

    # 1. Frame-matched Varcode effect resolution on p16INK4a vs p14ARF
    assert resolve_effect_for_protein_sequence(cdkn2a_result, p14_seq).transcript.id == eff_p14.transcript.id
    resolved_p16 = resolve_effect_for_protein_sequence(cdkn2a_result, p16_seq)
    assert resolved_p16.transcript.id == eff_p16.transcript.id
    assert resolved_p16.short_description == "p.A68fs"

    frag_p16 = MutantProteinFragment.from_isovar_result(cdkn2a_result, protein_sequence=p16_seq)
    assert frag_p16 is not None
    assert frag_p16.annotated_effect.transcript.id == eff_p16.transcript.id
    assert "AELLLLHGGAQL" in frag_p16.amino_acids

    # 2. build_protein_fragments_for_variant returns BOTH reading frames
    fragments = build_protein_fragments_for_variant(cdkn2a_result)
    assert len(fragments) == 2
    assert {f.annotated_effect.transcript.id for f in fragments} == {
        eff_p14.transcript.id,
        eff_p16.transcript.id,
    }
    assert any("AELLLLHGGAQL" in f.amino_acids for f in fragments)

    # Give p14ARF a weaker passing epitope so BOTH frames enter EpitopeDataset
    # and compete in dataset_ranking_result, while p16INK4a carries AELLLLHGGAQL.
    p14_weak_10mer = p14_seq.amino_acids[p14_seq.mutation_start_idx:p14_seq.mutation_start_idx + 10]
    predictor = _TargetedClassIPredictor(
        alleles=["HLA-B*40:02"],
        strong_peptides={"AELLLLHGGAQL"},
        weak_peptides={p14_weak_10mer},
        default_peptide_lengths=(10, 12),
    )
    ep_cfg = EpitopeConfig(binding_affinity_cutoff=500.0, min_epitope_score=0.05)
    vc = VaccineConfig(preferred_peptide_length=25, min_peptide_length=15)

    # 3. Single-variant path: BOTH distinct reading frames survive (#1377),
    #    ordered with stronger p16INK4a first and p14ARF second, disambiguated
    #    by Ensembl transcript name (:CDKN2A-201 / :CDKN2A-214).
    retained_single: list[MutantProteinFragment] = []
    vps_single = vaccine_peptides_for_variant(
        isovar_result=cdkn2a_result,
        mhc_predictor=predictor,
        epitope_config=ep_cfg,
        vaccine_config=vc,
        retained_protein_fragments=retained_single,
    )
    assert len(vps_single) == 2
    assert "AELLLLHGGAQL" in vps_single[0].amino_acids
    assert vps_single[0].antigen.source_identifier == f"{variant.short_description}:CDKN2A-201"
    assert p14_weak_10mer in vps_single[1].amino_acids
    assert vps_single[1].antigen.source_identifier == f"{variant.short_description}:CDKN2A-214"
    assert len(retained_single) == 2

    # 4. Batched multi-variant path matches single-variant path
    other_var = Variant("15", 90970456, "C", "T", genome=grch38)
    other_eff = other_var.effects().top_priority_effect()
    other_res = SimpleNamespace(
        variant=other_var,
        passes_all_filters=False,
        predicted_effect=other_eff,
        top_protein_sequence=None,
        sorted_protein_sequences=[],
        distinct_reading_frame_protein_sequences=[],
        num_total_reads=0,
        num_alt_reads=0,
        num_ref_reads=0,
    )
    retained_batched: list[MutantProteinFragment] = []
    vp_dict = create_vaccine_peptides_dict(
        isovar_results=[cdkn2a_result, other_res],
        mhc_predictor=predictor,
        epitope_config=ep_cfg,
        vaccine_config=vc,
        retained_protein_fragments=retained_batched,
    )
    assert variant in vp_dict
    assert len(vp_dict[variant]) == 2
    assert "AELLLLHGGAQL" in vp_dict[variant][0].amino_acids
    assert p14_weak_10mer in vp_dict[variant][1].amino_acids
    assert len(retained_batched) == 2

    # 5. Deferred EpitopeDataset + dataset_ranking_result path records BOTH frames
    #    and emits two independent ranked entries while counting 1 somatic variant (#1377).
    prov = InputProvenance(
        input_id="direct:test",
        source_format="vcf_bam",
        path="test.vcf",
        scope=InputScope(mhc_alleles=("HLA-B*40:02",)),
        content_sha256="0" * 64,
    )
    dataset = EpitopeDataset.from_predictions((), config=ep_cfg)
    dataset.provenance = (prov,)
    create_vaccine_peptides_dict(
        isovar_results=[cdkn2a_result, other_res],
        mhc_predictor=predictor,
        epitope_config=ep_cfg,
        vaccine_config=vc,
        epitope_dataset=dataset,
        defer_window_selection=True,
    )
    distinct_frag_seqs = {f.amino_acids for f in dataset.mutation_fragments.values()}
    assert len(distinct_frag_seqs) == 2
    assert any("AELLLLHGGAQL" in seq for seq in distinct_frag_seqs)

    report = ExternalReport(
        "vcf_bam",
        "test.vcf",
        epitopes=dataset.epitopes,
        dataset=dataset,
        input_provenance=prov,
    )
    ranking = dataset_ranking_result(
        report,
        dataset.epitopes,
        genome=grch38,
        options=ExternalConstructOptions(
            vaccine_config=vc,
            vaccine_peptide_length=25,
            require_target_epitopes_in_variant=True,
        ),
    )
    assert len(ranking.ranked) == 2
    first_source, first_vps = ranking.ranked[0]
    second_source, second_vps = ranking.ranked[1]
    assert first_source == variant
    assert second_source == variant
    assert "AELLLLHGGAQL" in first_vps[0].amino_acids
    assert first_vps[0].antigen.source_identifier == f"{variant.short_description}:CDKN2A-201"
    assert p14_weak_10mer in second_vps[0].amino_acids
    assert second_vps[0].antigen.source_identifier == f"{variant.short_description}:CDKN2A-214"
    assert ranking.input_summary.num_somatic_variants == 1


def test_cdkn2a_dual_frame_min_flank_extension_uses_frame_matched_effect():
    """--min-flank-aa extends each reading frame from its own annotated effect (#1107)."""
    _grch38, _variant, cdkn2a_result, p14_seq, _p16_seq, _eff_p14, eff_p16 = _cdkn2a_dual_frame_setup()

    # Give p16INK4a a short truncated N-flank (5 aa upstream of p.A68fs, full mutant tail)
    p16_mut_prot = eff_p16.mutant_protein_sequence
    p16_mut_start = eff_p16.aa_mutation_start_offset
    truncated_seq = p16_mut_prot[p16_mut_start - 5:]
    truncated_p16 = _make_protein_seq(
        truncated_seq,
        5,
        len(truncated_seq),
        gene_name="CDKN2A",
        transcripts=[eff_p16.transcript],
        supporting_reads=320,
    )
    cdkn2a_result.sorted_protein_sequences = [p14_seq, truncated_p16]
    cdkn2a_result.distinct_reading_frame_protein_sequences = [p14_seq, truncated_p16]

    fragments = build_protein_fragments_for_variant(cdkn2a_result, min_flank_aa=12)
    p16_frags = [f for f in fragments if f.annotated_effect.transcript.id == eff_p16.transcript.id]
    assert len(p16_frags) == 1
    assert p16_frags[0].mutant_amino_acid_start_offset == 12
    assert p16_frags[0].amino_acids == p16_mut_prot[p16_mut_start - 12:]
    assert "SARVAELLLLHGGAQL" in p16_frags[0].amino_acids


def test_cdkn2a_dna_only_fallback_scores_both_p14arf_and_p16ink4a():
    """DNA-only fallback scores both p14ARF and p16INK4a even though p14ARF is longer (#1112)."""
    grch38 = EnsemblRelease(93)
    variant = Variant("9", 21971155, "CG", "", genome=grch38)
    tx_p14 = grch38.transcript_by_id("ENST00000579755")
    eff_p14 = variant.effect_on_transcript(tx_p14)

    dna_frags = MutantProteinFragment.from_variant_dna_all(variant, 35)
    assert len(dna_frags) >= 2
    assert any("AELLLLHGGAQL" in f.amino_acids for f in dna_frags)

    # Even when IsovarResult.predicted_effect points only at the longer p14ARF isoform,
    # DNA-only fallback enumerates all distinct coding isoforms and recovers p16INK4a.
    empty_isovar = SimpleNamespace(
        variant=variant,
        passes_all_filters=False,
        predicted_effect=eff_p14,
        read_evidence=None,
        num_total_reads=0,
        num_alt_reads=0,
        num_ref_reads=0,
    )
    predictor = _TargetedClassIPredictor(
        alleles=["HLA-B*40:02"],
        strong_peptides={"AELLLLHGGAQL"},
        default_peptide_lengths=(10, 12),
    )
    res = run_vaxrank(
        isovar_results=[empty_isovar],
        mhc_predictor=predictor,
        vaccine_peptide_length=25,
        epitope_config=EpitopeConfig(binding_affinity_cutoff=500.0, min_epitope_score=0.05),
        vaccine_config=VaccineConfig(preferred_peptide_length=25, min_peptide_length=15),
        reference_fallback="always",
    )
    assert res.ranked_vaccine_peptides
    assert "AELLLLHGGAQL" in res.ranked_vaccine_peptides[0][1][0].amino_acids


def _build_multi_isoform_adar_like_genome(tmp_path):
    """Build a compact offline 3-isoform genome mirroring HCC1395 ADAR (#1112).

    - ``t_canon``: unambiguous internal-exon substitution producing ``...AERMGFTVVT...``
    - ``t_alt``: alternate normal-splicing isoform splicing right after the SNV into ``...AERMGFTVL...``
    - ``t_splice_boundary``: minor isoform whose exon ends at the SNV base (generating
      a speculative exon-skipping FrameShift alongside normal splicing).
    """
    # Shared 5' prefix coding for: M L R V L I G E N E K A E R M G F T E (19 aa, 57 nt)
    # Codon 19 (positions 1055..1057) is GAA (E) -> mutating 1056 A>T gives GTA (V)!
    prefix_codons = [
        "ATG", "CTG", "CGC", "GTG", "CTG", "ATC", "GGC", "GAG", "AAC", "GAG",
        "AAG", "GCG", "GAG", "CGC", "ATG", "GGC", "TTC", "ACC", "GAA",
    ]
    # Canonical 3' suffix: V T P V T G A S L R R T M L L L S * (17 aa + stop, 54 nt)
    canon_suffix = [
        "GTG", "ACC", "CCG", "GTG", "ACC", "GGC", "GCG", "AGC", "CTG", "CGC",
        "CGC", "ACC", "ATG", "CTG", "CTG", "CTG", "AGC", "TAA",
    ]
    # Alternate normal-splicing 3' suffix: L P L T G S T F H D Q I A M L S H * (17 aa + stop, 54 nt)
    alt_suffix = [
        "CTG", "CCG", "CTG", "ACC", "GGC", "AGC", "ACC", "TTC", "CAC", "GAC",
        "CAG", "ATC", "GCG", "ATG", "CTG", "AGC", "CAC", "TAA",
    ]
    # Exon layout on contig 1 (+ strand):
    # - t_canon: single continuous exon 1001..1111 (111 nt) -> internal-exon SNV at 1056!
    # - t_alt:   exon 1: 1001..1057 (57 nt, ends at 1057, 1 bp after SNV -> normal splicing + splice boundary),
    #            exon 2: 2001..2054 (54 nt, alt_suffix),
    #            exon 3: 3001..3021 (21 nt, extra tail so exon-skipping exon 1/2 stays coding or frameshifts).
    # Wait: make t_alt have exon 1: 1001..1060? No, 1056 is codon 19 base 2 (GAA -> GTA),
    # so putting exon 1 end at 1057 puts 1056 at -2 from 5' splice donor (triggers Varcode splice uncertainty
    # on t_splice_boundary), while putting exon 1 end at 1063 (2 codons downstream) on t_alt keeps t_alt
    # unambiguous internal-exon normal splicing with a different C-terminal suffix!
    canon_cdna = "".join(prefix_codons + canon_suffix)
    # t_alt shares prefix_codons + first 2 codons (6 nt) then splices to alt_suffix
    alt_prefix_extra = ["CTG", "CCG"]  # L P -> yields AERMGFTVLP... (distinct from AERMGFTVVT!)
    alt_cdna = "".join(prefix_codons + alt_prefix_extra + alt_suffix[2:])

    # t_splice_boundary: 3 exons where exon 2 ends right at 1057 (making 1056 a splice-donor position!)
    # Exon 1: 1001..1024 (24 nt, 8 codons)
    # Exon 2: 1025..1057 (33 nt, 11 codons, ends at 1057 -> 1056 is 2nd-to-last base of exon 2!)
    # Exon 3: 2001..2054 (54 nt, alt_suffix -> skipping exon 2 is in-frame or out-of-frame; make exon 2 length 32 nt?
    # Keep exon 1 = 1001..1025 (25 nt), exon 2 = 1026..1057 (32 nt, NOT divisible by 3 -> skipping exon 2 is FrameShift!)
    splice_cdna = "".join(prefix_codons + alt_suffix)

    base_gene = 'gene_id "g_adar"; gene_name "ADAR"; gene_biotype "protein_coding";'
    t_canon_attr = f'{base_gene} transcript_id "t_canon"; transcript_name "ADAR-canon"; protein_id "p_canon"; transcript_biotype "protein_coding";'
    t_alt_attr = f'{base_gene} transcript_id "t_alt"; transcript_name "ADAR-alt"; protein_id "p_alt"; transcript_biotype "protein_coding";'
    t_sp_attr = f'{base_gene} transcript_id "t_splice"; transcript_name "ADAR-splice"; protein_id "p_splice"; transcript_biotype "protein_coding";'

    lines = [
        f"1\ttest\tgene\t1001\t2054\t.\t+\t.\t{base_gene}\n",
        # t_canon: 1 exon 1001..1111 (111 nt)
        f"1\ttest\ttranscript\t1001\t1111\t.\t+\t.\t{t_canon_attr}\n",
        f'1\ttest\texon\t1001\t1111\t.\t+\t.\t{t_canon_attr} exon_number "1"; exon_id "ec1";\n',
        f"1\ttest\tCDS\t1001\t1108\t.\t+\t0\t{t_canon_attr}\n",
        f"1\ttest\tstart_codon\t1001\t1003\t.\t+\t0\t{t_canon_attr}\n",
        f"1\ttest\tstop_codon\t1109\t1111\t.\t+\t0\t{t_canon_attr}\n",
        # t_alt: exon 1 1001..1063 (63 nt), exon 2 2007..2054 (48 nt) -> 111 nt total, internal-exon SNV at 1056
        f"1\ttest\ttranscript\t1001\t2054\t.\t+\t.\t{t_alt_attr}\n",
        f'1\ttest\texon\t1001\t1063\t.\t+\t.\t{t_alt_attr} exon_number "1"; exon_id "ea1";\n',
        f"1\ttest\tCDS\t1001\t1063\t.\t+\t0\t{t_alt_attr}\n",
        f'1\ttest\texon\t2007\t2054\t.\t+\t.\t{t_alt_attr} exon_number "2"; exon_id "ea2";\n',
        f"1\ttest\tCDS\t2007\t2051\t.\t+\t0\t{t_alt_attr}\n",
        f"1\ttest\tstart_codon\t1001\t1003\t.\t+\t0\t{t_alt_attr}\n",
        f"1\ttest\tstop_codon\t2052\t2054\t.\t+\t0\t{t_alt_attr}\n",
        # t_splice: exon 1 1001..1025 (25 nt), exon 2 1026..1057 (32 nt, ends at 1057), exon 3 2001..2054 (54 nt)
        f"1\ttest\ttranscript\t1001\t2054\t.\t+\t.\t{t_sp_attr}\n",
        f'1\ttest\texon\t1001\t1025\t.\t+\t.\t{t_sp_attr} exon_number "1"; exon_id "es1";\n',
        f"1\ttest\tCDS\t1001\t1025\t.\t+\t0\t{t_sp_attr}\n",
        f'1\ttest\texon\t1026\t1057\t.\t+\t.\t{t_sp_attr} exon_number "2"; exon_id "es2";\n',
        f"1\ttest\tCDS\t1026\t1057\t.\t+\t2\t{t_sp_attr}\n",
        f'1\ttest\texon\t2001\t2054\t.\t+\t.\t{t_sp_attr} exon_number "3"; exon_id "es3";\n',
        f"1\ttest\tCDS\t2001\t2051\t.\t+\t0\t{t_sp_attr}\n",
        f"1\ttest\tstart_codon\t1001\t1003\t.\t+\t0\t{t_sp_attr}\n",
        f"1\ttest\tstop_codon\t2052\t2054\t.\t+\t0\t{t_sp_attr}\n",
    ]
    gtf = tmp_path / "adar_multi.gtf"
    gtf.write_text("".join(lines))

    def _translate(seq):
        from Bio.Seq import Seq

        return str(Seq(seq).translate(to_stop=True))

    cdna = tmp_path / "adar_multi.cdna.fa"
    pep = tmp_path / "adar_multi.pep.fa"
    cdna.write_text(
        f">t_canon\n{canon_cdna}\n"
        f">t_alt\n{alt_cdna}\n"
        f">t_splice\n{splice_cdna}\n"
    )
    pep.write_text(
        f">p_canon transcript:t_canon\n{_translate(canon_cdna)}\n"
        f">p_alt transcript:t_alt\n{_translate(alt_cdna)}\n"
        f">p_splice transcript:t_splice\n{_translate(splice_cdna)}\n"
    )
    genome = Genome(
        reference_name="adar-multi-test",
        annotation_name="test",
        annotation_version=1,
        gtf_path_or_url=str(gtf),
        transcript_fasta_paths_or_urls=[str(cdna)],
        protein_fasta_paths_or_urls=[str(pep)],
        cache_directory_path=str(tmp_path / "cache"),
    )
    genome.index()
    return genome


def test_multi_isoform_dna_fallback_recovers_canonical_over_speculative_splice_and_alt(tmp_path):
    """DNA-only fallback excludes speculative splice frameshifts when canonical coding exists (#1112)."""
    genome = _build_multi_isoform_adar_like_genome(tmp_path)
    variant = Variant("1", 1056, "A", "T", genome=genome)

    # Confirm the fixture reproduces the exact ADAR failure mode: Varcode's single
    # top_priority_effect picks a splice-boundary FrameShift on t_splice!
    top_eff = variant.effects().top_priority_effect()
    assert top_eff.transcript.id == "t_splice"
    assert any(
        type(c.effect).__name__ == "FrameShift"
        for c in (getattr(top_eff, "candidates", ()) or ())
    )

    # from_variant_dna_all excludes the speculative exon_skip FrameShift because
    # canonical internal-exon coding isoforms exist, and returns BOTH normal-splicing
    # isoform windows (AERMGFTVVT and AERMGFTVLP).
    frags = MutantProteinFragment.from_variant_dna_all(variant, 35)
    seqs = [f.amino_acids for f in frags]
    assert len(frags) == 2
    assert any("AERMGFTVVT" in s for s in seqs)
    assert any("AERMGFTVLP" in s for s in seqs)
    assert all(type(f.predicted_effect()).__name__ == "Substitution" for f in frags)

    empty_isovar = SimpleNamespace(
        variant=variant,
        passes_all_filters=False,
        predicted_effect=top_eff,
        read_evidence=None,
        num_total_reads=0,
        num_alt_reads=0,
        num_ref_reads=0,
    )
    ep_cfg = EpitopeConfig(binding_affinity_cutoff=500.0, min_epitope_score=0.05)
    vc = VaccineConfig(preferred_peptide_length=25, min_peptide_length=15)

    # 1. When canonical AERMGFTVVT carries the HLA-B*45:01 epitope, canonical wins
    pred_canon = _TargetedClassIPredictor(
        alleles=["HLA-B*45:01"],
        strong_peptides={"AERMGFTVVT"},
        default_peptide_lengths=(10,),
    )
    res_canon = run_vaxrank(
        isovar_results=[empty_isovar],
        mhc_predictor=pred_canon,
        vaccine_peptide_length=25,
        epitope_config=ep_cfg,
        vaccine_config=vc,
        reference_fallback="always",
    )
    assert res_canon.ranked_vaccine_peptides
    assert "AERMGFTVVT" in res_canon.ranked_vaccine_peptides[0][1][0].amino_acids

    # 2. When the alternate normal-splicing isoform carries the stronger epitope, it wins
    pred_alt = _TargetedClassIPredictor(
        alleles=["HLA-B*45:01"],
        strong_peptides={"AERMGFTVLP"},
        default_peptide_lengths=(10,),
    )
    res_alt = run_vaxrank(
        isovar_results=[empty_isovar],
        mhc_predictor=pred_alt,
        vaccine_peptide_length=25,
        epitope_config=ep_cfg,
        vaccine_config=vc,
        reference_fallback="always",
    )
    assert res_alt.ranked_vaccine_peptides
    assert "AERMGFTVLP" in res_alt.ranked_vaccine_peptides[0][1][0].amino_acids


def test_select_vaccine_peptides_across_fragments_handles_negative_scores():
    """Sign-safe score-fraction threshold keeps -1.0 above -10.0 (never dividing by negative best)."""
    from vaxrank.candidate_epitope import CandidateEpitope
    from vaxrank.ranking import SOURCE_AGNOSTIC_RANKING_RULES
    from vaxrank.vaccine_antigen import (
        AminoAcidInterval,
        TargetableMask,
        TumorSpecificityAttestation,
        VaccineAntigen,
    )
    from vaxrank.vaccine_peptide import VaccinePeptide

    def _make_vp(seq, *, epitope_score, combined_expr):
        antigen = VaccineAntigen(
            kind="mutation",
            amino_acids=seq,
            targetable_mask=TargetableMask((AminoAcidInterval(0, len(seq)),)),
            tumor_specificity=TumorSpecificityAttestation(
                status="admitted",
                evidence_kind="synthetic_fixture",
                evidence_source="test",
                patient_specific=True,
            ),
            gene_name="GENE1",
            gene_id="ENSG00000000001",
            transcript_ids=("ENST00000000001",),
            protein_ids=("ENSP00000000001",),
            species="homo_sapiens",
            source_identifier=f"cand-{seq}",
        )
        ep = CandidateEpitope(
            sequence=seq[:9],
            source_sequence=seq,
            offset=0,
            occurs_in_reference=False,
            overlaps_targetable=True,
            per_allele_scores={"HLA-A*02:01": epitope_score},
        )
        return VaccinePeptide(
            antigen=antigen,
            epitopes=[ep],
            combined_score_expr=combined_expr,
            ranking_rules=SOURCE_AGNOSTIC_RANKING_RULES,
        )

    # Give the worse combined_score (-10.0) a BETTER lexicographic_sort_key
    # (epitope_score 1.0 vs 0.5) so an inverted ratio (-10.0 / -1.0 = 10.0 >= 0.99)
    # would wrongly pick it.
    best = _make_vp("SIINFEKLAAAAAAA", epitope_score=0.5, combined_expr="-1.0")
    worst = _make_vp("GILGFVFTLAAAAAA", epitope_score=1.0, combined_expr="-10.0")
    assert best.combined_score == -1.0
    assert worst.combined_score == -10.0
    assert worst.lexicographic_sort_key() < best.lexicographic_sort_key()

    chosen = select_vaccine_peptides_across_fragments(
        [[worst], [best]],
        max_vaccine_peptides_per_variant=1,
    )
    assert [vp.amino_acids for vp in chosen] == ["SIINFEKLAAAAAAA"]

    chosen_multi = select_vaccine_peptides_across_fragments(
        [[worst], [best]],
        max_vaccine_peptides_per_variant=2,
    )
    assert [vp.amino_acids for vp in chosen_multi] == ["SIINFEKLAAAAAAA"]


def test_resolve_effect_for_protein_sequence_forwards_germline_context():
    """Non-top reading frames receive germline context when resolving frame-matched effects."""
    calls = []

    class _Tx:
        def __init__(self, tid):
            self.id = tid

    class _Var:
        def effect_on_transcript(self, tx, germline=None):
            calls.append((tx.id, germline))
            return SimpleNamespace(transcript=tx, short_description=f"eff:{tx.id}")

    tx1, tx2 = _Tx("T1"), _Tx("T2")
    res = SimpleNamespace(
        variant=_Var(),
        predicted_effect=SimpleNamespace(transcript=tx1, mutant_protein_sequence="AAAAA"),
    )
    prot2 = SimpleNamespace(amino_acids="BBBBB", transcripts=[tx2])
    from varcode import GermlineContext

    grch38 = EnsemblRelease(93)
    gc = GermlineContext.from_variants([Variant("15", 90970444, "T", "C", genome=grch38)])
    resolved = resolve_effect_for_protein_sequence(res, prot2, germline=gc)
    assert resolved.transcript.id == "T2"
    assert calls == [("T2", gc)]


def test_transparent_method_wrappers_preserve_ordered_results(tmp_path, monkeypatch):
    """Transparent tracing wrappers must never change fragment or ranking results (#1168)."""
    import functools
    import vaxrank.core_logic as core_logic
    import vaxrank.reference_proteome as ref_mod

    genome = _build_multi_isoform_adar_like_genome(tmp_path)
    variant = Variant("1", 1056, "A", "T", genome=genome)
    top_eff = variant.effects().top_priority_effect()
    empty_isovar = SimpleNamespace(
        variant=variant,
        passes_all_filters=False,
        predicted_effect=top_eff,
        read_evidence=None,
        num_total_reads=0,
        num_alt_reads=0,
        num_ref_reads=0,
    )

    baseline_frags = core_logic.build_protein_fragments_for_variant(
        empty_isovar, reference_fallback="always"
    )
    assert len(baseline_frags) == 2

    orig_dna = MutantProteinFragment.from_variant_dna.__func__
    orig_dna_all = MutantProteinFragment.from_variant_dna_all.__func__

    @functools.wraps(orig_dna)
    def traced_dna(cls, *args, **kwargs):
        return orig_dna(cls, *args, **kwargs)

    @functools.wraps(orig_dna_all)
    def traced_dna_all(cls, *args, **kwargs):
        return orig_dna_all(cls, *args, **kwargs)

    monkeypatch.setattr(MutantProteinFragment, "from_variant_dna", classmethod(traced_dna))
    traced_frags = core_logic.build_protein_fragments_for_variant(
        empty_isovar, reference_fallback="always"
    )
    assert [f.amino_acids for f in traced_frags] == [f.amino_acids for f in baseline_frags]

    monkeypatch.setattr(
        MutantProteinFragment, "from_variant_dna_all", classmethod(traced_dna_all)
    )
    traced_all_frags = core_logic.build_protein_fragments_for_variant(
        empty_isovar, reference_fallback="always"
    )
    assert [f.amino_acids for f in traced_all_frags] == [f.amino_acids for f in baseline_frags]

    # Verify transparent wrappers on batching and reference-index hooks keep
    # identical ordered vaccine peptides across multi-variant runs.
    ep_cfg = EpitopeConfig(binding_affinity_cutoff=500.0, min_epitope_score=0.05)
    vc = VaccineConfig(preferred_peptide_length=25, min_peptide_length=15)
    pred = _TargetedClassIPredictor(
        alleles=["HLA-B*45:01"],
        strong_peptides={"AERMGFTVVT"},
        default_peptide_lengths=(10,),
    )
    v2 = Variant("1", 1056, "A", "G", genome=genome)
    isovar_list = [
        empty_isovar,
        SimpleNamespace(
            variant=v2,
            passes_all_filters=False,
            predicted_effect=v2.effects().top_priority_effect(),
            read_evidence=None,
            num_total_reads=0,
            num_alt_reads=0,
            num_ref_reads=0,
        ),
    ]
    baseline_run = run_vaxrank(
        isovar_results=isovar_list,
        mhc_predictor=pred,
        vaccine_peptide_length=25,
        epitope_config=ep_cfg,
        vaccine_config=vc,
        reference_fallback="always",
    )

    orig_vp_for_var = core_logic.vaccine_peptides_for_variant
    orig_pred_ep = core_logic.predict_epitopes
    orig_load_kmer = ref_mod.load_kmer_set_index
    orig_extract = ref_mod.extract_kmers

    @functools.wraps(orig_vp_for_var)
    def traced_vp_for_var(*args, **kwargs):
        return orig_vp_for_var(*args, **kwargs)

    @functools.wraps(orig_pred_ep)
    def traced_pred_ep(*args, **kwargs):
        return orig_pred_ep(*args, **kwargs)

    @functools.wraps(orig_load_kmer)
    def traced_load_kmer(*args, **kwargs):
        return orig_load_kmer(*args, **kwargs)

    @functools.wraps(orig_extract)
    def traced_extract(*args, **kwargs):
        return orig_extract(*args, **kwargs)

    monkeypatch.setattr(core_logic, "vaccine_peptides_for_variant", traced_vp_for_var)
    monkeypatch.setattr(core_logic, "predict_epitopes", traced_pred_ep)
    monkeypatch.setattr(ref_mod, "load_kmer_set_index", traced_load_kmer)
    monkeypatch.setattr(ref_mod, "extract_kmers", traced_extract)

    traced_run = run_vaxrank(
        isovar_results=isovar_list,
        mhc_predictor=pred,
        vaccine_peptide_length=25,
        epitope_config=ep_cfg,
        vaccine_config=vc,
        reference_fallback="always",
    )
    assert [
        (v.short_description, [p.amino_acids for p in ps])
        for v, ps in traced_run.ranked_vaccine_peptides
    ] == [
        (v.short_description, [p.amino_acids for p in ps])
        for v, ps in baseline_run.ranked_vaccine_peptides
    ]


def test_reading_frame_key_and_label_distinguish_cdkn2a_frames_and_collapse_same_frame_adar(
    tmp_path,
):
    """Genomic CDS frame separates CDKN2A p16INK4a/p14ARF while collapsing same-frame ADAR isoforms (#1377)."""
    grch38 = EnsemblRelease(93)
    cdkn2a_var = Variant("9", 21971155, "CG", "", genome=grch38)

    tx_p16 = grch38.transcript_by_id("ENST00000304494")
    tx_p14 = grch38.transcript_by_id("ENST00000579755")
    dna_frags = MutantProteinFragment.from_variant_dna_all(cdkn2a_var, 35)
    frame_keys = {reading_frame_key(f) for f in dna_frags}
    assert frame_keys == {("9", "-", 0), ("9", "-", 1)}

    p16_frag = next(
        f for f in dna_frags
        if any(t.id == tx_p16.id for t in f.supporting_reference_transcripts)
    )
    p14_frag = next(
        f for f in dna_frags
        if any(t.id == tx_p14.id for t in f.supporting_reference_transcripts)
    )
    assert reading_frame_key(p16_frag) == ("9", "-", 0)
    assert reading_frame_key(p14_frag) == ("9", "-", 1)
    assert reading_frame_label(p16_frag) == "CDKN2A-201"
    assert reading_frame_label(p14_frag) == "CDKN2A-214"

    # Every coding transcript overlapping CDKN2A chr9:21971155 maps to one of the two frames.
    all_tx_frames = {
        reading_frame_key(
            SimpleNamespace(
                variant=cdkn2a_var,
                annotated_effect=SimpleNamespace(transcript=tx),
                supporting_reference_transcripts=[tx],
            )
        )
        for tx in cdkn2a_var.transcripts
        if tx.is_protein_coding and tx.complete
    }
    assert all_tx_frames == {("9", "-", 0), ("9", "-", 1)}

    # Same-frame ADAR splice isoforms share one reading_frame_key and keep single-winner selection.
    adar_genome = _build_multi_isoform_adar_like_genome(tmp_path)
    adar_var = Variant("1", 1056, "A", "T", genome=adar_genome)
    adar_frags = MutantProteinFragment.from_variant_dna_all(adar_var, 35)
    assert len(adar_frags) == 2
    assert len({reading_frame_key(f) for f in adar_frags}) == 1

    # Even when BOTH same-frame ADAR isoforms carry passing epitopes, only one winner survives
    # and its source_identifier remains the unmodified variant short_description.
    empty_adar = SimpleNamespace(
        variant=adar_var,
        passes_all_filters=False,
        predicted_effect=adar_var.effects().top_priority_effect(),
        read_evidence=None,
        num_total_reads=0,
        num_alt_reads=0,
        num_ref_reads=0,
    )
    pred_both_adar = _TargetedClassIPredictor(
        alleles=["HLA-B*45:01"],
        strong_peptides={"AERMGFTVVT"},
        weak_peptides={"AERMGFTVLP"},
        default_peptide_lengths=(10,),
    )
    res_adar = run_vaxrank(
        isovar_results=[empty_adar],
        mhc_predictor=pred_both_adar,
        vaccine_peptide_length=25,
        epitope_config=EpitopeConfig(binding_affinity_cutoff=500.0, min_epitope_score=0.05),
        vaccine_config=VaccineConfig(
            preferred_peptide_length=25,
            min_peptide_length=15,
            max_vaccine_peptides_per_variant=1,
            max_windows_per_antigen_source=None,
        ),
        reference_fallback="always",
    )
    assert len(res_adar.ranked_vaccine_peptides) == 1
    adar_vp = res_adar.ranked_vaccine_peptides[0][1][0]
    assert "AERMGFTVVT" in adar_vp.amino_acids
    assert adar_vp.antigen.source_identifier == adar_var.short_description
    assert report_source_key(adar_var, adar_vp.antigen) == report_source_key(adar_var)


def test_cdkn2a_dual_frame_retains_p16ink4a_when_p14arf_outscores_end_to_end(tmp_path):
    """p14ARF outscoring p16INK4a retains BOTH reading frames through ranking, reports, constructs, and replay (#1377)."""
    import csv

    from vaxrank.assembly_antigens import antigens_for_assembly
    from vaxrank.cli.entry_point import main as cli_main
    from vaxrank.mrna import RNAConstructConfig, assemble_mrna_constructs
    from vaxrank.peptide import PeptideConstructConfig, assemble_peptide_constructs
    from vaxrank.report import TemplateDataCreator, make_csv_report
    from vaxrank.report_grouping import group_report_evidence
    from vaxrank.report_selection import attach_selection_decisions
    from vaxrank.tumor_board import build_tumor_board_dossier
    from vaxrank.vaccine_library import gene_names_from_antigen_names

    grch38, variant, cdkn2a_result, p14_seq, _p16_seq, _eff_p14, _eff_p16 = _cdkn2a_dual_frame_setup()

    # Reproduce the exact COLO829 r16 asymmetry: p14ARF (500 reads) carries MULTIPLE strong
    # binders so it outscores p16INK4a (320 reads, single strong binder AELLLLHGGAQL).
    p14_strong_1 = p14_seq.amino_acids[p14_seq.mutation_start_idx:p14_seq.mutation_start_idx + 10]
    p14_strong_2 = p14_seq.amino_acids[p14_seq.mutation_start_idx + 1:p14_seq.mutation_start_idx + 11]
    assert p14_strong_1 != p14_strong_2

    class _AlleleSpecificPredictor(RandomBindingPredictor):
        mhc_class = "I"

        def __init__(self):
            super().__init__(
                alleles=["HLA-C*03:04", "HLA-B*40:02"],
                default_peptide_lengths=[10, 12],
            )
            self.min_peptide_length = 8
            self.max_peptide_length = 15

        def predict_peptides(self, peptides):
            preds = []
            for p in peptides:
                for allele in self.alleles:
                    if allele == "HLA-C*03:04" and p in {p14_strong_1, p14_strong_2}:
                        score, affinity, rank = 0.96, 12.0, 0.1
                    elif allele == "HLA-B*40:02" and p == "AELLLLHGGAQL":
                        score, affinity, rank = 0.90, 22.0, 0.2
                    else:
                        score, affinity, rank = 0.001, 15000.0, 60.0
                    preds.append(
                        BindingPrediction(
                            allele=allele,
                            peptide=p,
                            score=score,
                            affinity=affinity,
                            percentile_rank=rank,
                            prediction_method_name="targeted_stub",
                        )
                    )
            return BindingPredictionCollection(preds)

    predictor = _AlleleSpecificPredictor()
    ep_cfg = EpitopeConfig(binding_affinity_cutoff=500.0, min_epitope_score=0.05)

    # Check BOTH openvax-v1 mode (max_windows_per_antigen_source=None, limit=1)
    # and default source-window mode (max_windows_per_antigen_source=3, limit=1).
    for source_window_limit in (None, 3):
        vc = VaccineConfig(
            preferred_peptide_length=25,
            min_peptide_length=15,
            max_vaccine_peptides_per_variant=1,
            max_windows_per_antigen_source=source_window_limit,
        )
        res = run_vaxrank(
            isovar_results=[cdkn2a_result],
            mhc_predictor=predictor,
            vaccine_peptide_length=25,
            epitope_config=ep_cfg,
            vaccine_config=vc,
        )
        ranked = res.ranked_vaccine_peptides
        assert len(ranked) == 2
        p14_entry, p16_entry = ranked[0], ranked[1]
        assert p14_entry[0] == variant
        assert p16_entry[0] == variant
        p14_vp = p14_entry[1][0]
        p16_vp = p16_entry[1][0]
        assert p14_vp.combined_score > p16_vp.combined_score
        assert p14_strong_1 in p14_vp.amino_acids
        assert "AELLLLHGGAQL" in p16_vp.amino_acids
        assert p14_vp.antigen.source_identifier == f"{variant.short_description}:CDKN2A-214"
        assert p16_vp.antigen.source_identifier == f"{variant.short_description}:CDKN2A-201"
        assert report_source_key(variant, p14_vp.antigen) != report_source_key(variant, p16_vp.antigen)

        # Assembly emits BOTH reading frames into SLP and mRNA under candidates_per_slot=1
        pep_opts = PeptideConstructConfig(candidates_per_slot=1, max_constructs=10)
        assembled_antigens = antigens_for_assembly(ranked, pep_opts, "peptide")
        assert len(assembled_antigens) == 2
        names = [a.name for a in assembled_antigens]
        assert len(set(names)) == 2
        assert any("_CDKN2A-214" in name for name in names)
        assert any("_CDKN2A-201" in name for name in names)
        assert all(" " not in name and "(" not in name for name in names)
        assert gene_names_from_antigen_names(names) == ["CDKN2A"]

        slps = assemble_peptide_constructs(ranked, options=pep_opts)
        assert len(slps) == 2
        assert any("AELLLLHGGAQL" in c.sequence for c in slps)

        mrna_constructs = assemble_mrna_constructs(
            ranked,
            options=RNAConstructConfig(
                candidates_per_slot=1,
                antigens_per_construct=5,
                optimize_linkers=False,
            ),
        )
        assert mrna_constructs
        assert any("AELLLLHGGAQL" in c.cds_aa for c in mrna_constructs)

    # Verify ranked.csv, report grouping/selection, tumor board dossier, and native replay
    vc_v1 = VaccineConfig(
        preferred_peptide_length=25,
        min_peptide_length=15,
        max_vaccine_peptides_per_variant=1,
        max_windows_per_antigen_source=None,
    )
    res_v1 = run_vaxrank(
        isovar_results=[cdkn2a_result],
        mhc_predictor=predictor,
        vaccine_peptide_length=25,
        epitope_config=ep_cfg,
        vaccine_config=vc_v1,
    )
    ranked_v1 = res_v1.ranked_vaccine_peptides

    csv_path = tmp_path / "ranked.csv"
    make_csv_report(ranked_v1, csv_report_path=str(csv_path))
    with open(csv_path, newline="") as fh:
        csv_rows = list(csv.DictReader(fh))
    assert len(csv_rows) == 2
    assert [r["source_identifier"] for r in csv_rows] == [
        f"{variant.short_description}:CDKN2A-214",
        f"{variant.short_description}:CDKN2A-201",
    ]
    assert any("AELLLLHGGAQL" in r["amino_acids"] for r in csv_rows)

    slps_v1 = assemble_peptide_constructs(
        ranked_v1, options=PeptideConstructConfig(candidates_per_slot=1, max_constructs=10)
    )
    from vaxrank.patient_info import PatientInfo

    creator = TemplateDataCreator(
        ranked_variants_with_vaccine_peptides=ranked_v1,
        patient_info=PatientInfo(
            patient_id="COLO829",
            vcf_paths=[],
            bam_path="",
            mhc_alleles=["HLA-C*03:04", "HLA-B*40:02"],
            num_somatic_variants=1,
            num_coding_effect_variants=1,
            num_variants_with_rna_support=1,
            num_variants_with_vaccine_peptides=1,
        ),
        final_review="",
        reviewers="",
        args_for_report={"manufacturability": False, "wt_epitopes": False},
        input_json_file="",
        products={"peptide": slps_v1},
    )
    data = creator.compute_template_data()
    assert len(data["ranked_candidates"]) == 2
    assert len({r["source_key"] for r in data["ranked_candidates"]}) == 2
    assert [r["identifier"] for r in data["ranked_candidates"]] == [
        f"{variant.short_description}:CDKN2A-214",
        f"{variant.short_description}:CDKN2A-201",
    ]
    group_report_evidence(data)
    attach_selection_decisions(data, {}, ranked_v1, {"peptide": slps_v1})
    assert [r["source_id"] for r in data["ranked_candidates"]] == ["S1", "S2"]

    dossier = build_tumor_board_dossier(
        ranked_v1,
        patient_id="COLO829",
        mhc_alleles=["HLA-C*03:04", "HLA-B*40:02"],
        products={"peptide": slps_v1},
    )
    assert [c["candidate_id"] for c in dossier["candidates"]] == [
        f"{variant.short_description}:CDKN2A-214",
        f"{variant.short_description}:CDKN2A-201",
    ]

    # Native EpitopeDataset save -> CLI --external-input replay preserves BOTH frames
    prov = InputProvenance(
        input_id="direct:colo829",
        source_format="vcf_bam",
        path="colo829.vcf",
        scope=InputScope(mhc_alleles=("HLA-C*03:04", "HLA-B*40:02")),
        content_sha256="1" * 64,
    )
    dataset = EpitopeDataset.from_predictions((), config=ep_cfg)
    dataset.provenance = (prov,)
    create_vaccine_peptides_dict(
        isovar_results=[cdkn2a_result],
        mhc_predictor=predictor,
        epitope_config=ep_cfg,
        vaccine_config=vc_v1,
        epitope_dataset=dataset,
        defer_window_selection=True,
    )
    saved_dataset = EpitopeDataset.from_predictions(
        dataset.epitopes,
        config=ep_cfg,
        antigens=dataset.antigens,
        mutation_fragments=dataset.mutation_fragments,
    )
    native_path = tmp_path / "neoepitopes.csv.gz"
    saved_dataset.save(str(native_path))

    replay_dir = tmp_path / "replay"
    cli_main([
        "--external-input", str(native_path),
        "--max-vaccine-peptides-per-variant", "1",
        "--vaccine-peptide-length", "25",
        "--vaccine-type", "peptide", "mrna",
        "--mrna-no-optimize-linkers",
        "--output-dir", str(replay_dir),
        "--no-output-epitopes",
        "--no-processing-aware-annotation",
        "--ensembl-release", "93",
        "--genome", "GRCh38",
    ])
    replay_csv = replay_dir / "ranked_candidates.csv"
    with open(replay_csv, newline="") as fh:
        replay_rows = list(csv.DictReader(fh))
    assert len(replay_rows) == 2
    assert [r["source_identifier"] for r in replay_rows] == [
        f"{variant.short_description}:CDKN2A-214",
        f"{variant.short_description}:CDKN2A-201",
    ]
    assert any("AELLLLHGGAQL" in r["amino_acids"] for r in replay_rows)
    slp_text = (replay_dir / "peptide" / "vaccine.fasta").read_text()
    assert "CDKN2A-214" in slp_text
    assert "CDKN2A-201" in slp_text
    assert "AELLLLHGGAQL" in slp_text
    mrna_manifest = (replay_dir / "mrna" / "manifest.json").read_text()
    assert "CDKN2A-214" in mrna_manifest
    assert "CDKN2A-201" in mrna_manifest
    assert "AELLLLHGGAQL" in mrna_manifest


def test_select_vaccine_peptides_by_reading_frame_preserves_single_frame_identifiers():
    """Single-frame variants keep untouched source_identifier with no transcript suffix (#1377)."""
    grch38 = EnsemblRelease(93)
    variant = Variant("9", 21971155, "CG", "", genome=grch38)
    _grch38, _var, cdkn2a_result, _p14_seq, p16_seq, _eff_p14, _eff_p16 = _cdkn2a_dual_frame_setup()

    # Only p16INK4a has a passing epitope; p14ARF produces none -> single surviving frame.
    predictor = _TargetedClassIPredictor(
        alleles=["HLA-B*40:02"],
        strong_peptides={"AELLLLHGGAQL"},
        default_peptide_lengths=(10, 12),
    )
    ep_cfg = EpitopeConfig(binding_affinity_cutoff=500.0, min_epitope_score=0.05)
    vc = VaccineConfig(preferred_peptide_length=25, min_peptide_length=15)
    vps = vaccine_peptides_for_variant(
        isovar_result=cdkn2a_result,
        mhc_predictor=predictor,
        epitope_config=ep_cfg,
        vaccine_config=vc,
    )
    assert len(vps) == 1
    assert "AELLLLHGGAQL" in vps[0].amino_acids
    assert vps[0].antigen.source_identifier == variant.short_description
    assert select_vaccine_peptides_by_reading_frame([vps]) == [vps]
