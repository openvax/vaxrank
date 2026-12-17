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

"""Regression tests for split cis-somatic MNV phasing/dedup and wildtype_peptide_at (#1010)."""

from __future__ import annotations

from argparse import Namespace
import logging
from types import SimpleNamespace

import pytest
import varcode
from mhctools import RandomBindingPredictor
from pyensembl import EnsemblRelease

from vaxrank.cis_phasing import (
    _refine_germline_effect_for_rna_result,
    reconcile_cis_somatic_isovar_results,
    top_collapsed_effect_for_variant,
    warn_if_focal_patient_background_with_cis_somatic,
)
from vaxrank.cli.entry_point import _dna_only_isovar_results, maybe_combine_cis_snvs
from vaxrank.core_logic import run_vaxrank
from vaxrank.epitope_config import EpitopeConfig
from vaxrank.mutant_protein_fragment import MutantProteinFragment
from vaxrank.native_serialization import from_native_json, to_native_json
from vaxrank.vaccine_config import VaccineConfig


@pytest.fixture(scope="module")
def grch38():
    return EnsemblRelease(93)


class _AlwaysCisSource:
    source = "test_molecular_phasing"

    def __init__(self, variants):
        self._variants = tuple(variants)
        self._set = set(self._variants)

    def has_evidence(self, variant):
        return variant in self._set

    def partners_in_cis(self, variant):
        if variant not in self._set:
            return ()
        return tuple(v for v in self._variants if v != variant)


def _fake_rna_isovar_result(
    variant,
    *,
    gene_name,
    amino_acids,
    mut_start,
    mut_end,
    transcripts,
    predicted_effect,
    co_somatic=(),
    germline_in_rna=(),
    alt_reads=20,
    supporting_fragments=15,
):
    top_protein_sequence = SimpleNamespace(
        gene_name=gene_name,
        amino_acids=amino_acids,
        mutation_start_idx=mut_start,
        mutation_end_idx=mut_end,
        num_supporting_reads=alt_reads,
        num_supporting_fragments=supporting_fragments,
        transcripts=list(transcripts),
    )
    return SimpleNamespace(
        variant=variant,
        passes_all_filters=True,
        predicted_effect=predicted_effect,
        top_protein_sequence=top_protein_sequence,
        num_total_reads=alt_reads + 10,
        num_alt_reads=alt_reads,
        num_ref_reads=10,
        num_total_fragments=supporting_fragments + 8,
        num_alt_fragments=supporting_fragments,
        num_ref_fragments=8,
        co_somatic_variants_in_top_protein_sequence=list(co_somatic),
        germline_variants_in_top_protein_sequence=list(germline_in_rna),
    )


# ---------------------------------------------------------------------------
# 1. RNA-backed split cis-somatic MNV deduplication & haplotype refinement
# ---------------------------------------------------------------------------

@pytest.mark.parametrize(
    "gene,coords,expected_desc,ghost_descs",
    [
        (
            "PTBP3",
            [("9", 112297849, "G", "A"), ("9", 112297850, "G", "A")],
            "p.P43F",
            {"p.P43L", "p.P43S"},
        ),
        (
            "KATNA1",
            [("6", 149603275, "G", "A"), ("6", 149603276, "G", "A")],
            "p.P241L",
            {"p.P241S"},
        ),
    ],
)
def test_rna_split_cis_mnv_deduplicates_and_refines_effect(
    grch38, gene, coords, expected_desc, ghost_descs
):
    """COLO829 PTBP3 and KATNA1 split MNV VCF lines must predict/rank once with joint effect."""
    from varcode import MolecularPhaseResolver

    variants = [varcode.Variant(c, p, r, a, genome=grch38) for c, p, r, a in coords]
    v1, v2 = variants

    # Build the true cis-phased peptide sequence that Isovar RNA assembly emits
    resolver = MolecularPhaseResolver(_AlwaysCisSource(variants))
    joint_effects = varcode.VariantCollection(variants).effects(
        phase_resolver=resolver,
        collapse_cis=True,
    )
    joint_effect = top_collapsed_effect_for_variant(v1, joint_effects)
    assert joint_effect is not None
    assert joint_effect.short_description == expected_desc

    tx = joint_effect.transcript
    mut_pos = joint_effect.aa_mutation_start_offset
    win_start = max(0, mut_pos - 12)
    phased_aa = joint_effect.mutant_protein_sequence[win_start:win_start + 25]
    local_mut = mut_pos - win_start

    # Simulate two split IsovarResults carrying unphased single-SNV predicted_effect
    # labels (as produced before isovar#760 or by callers without post-phasing).
    unphased_e1 = v1.effect_on_transcript(tx)
    unphased_e2 = v2.effect_on_transcript(tx)
    r1 = _fake_rna_isovar_result(
        v1,
        gene_name=gene,
        amino_acids=phased_aa,
        mut_start=local_mut,
        mut_end=local_mut + 1,
        transcripts=[tx],
        predicted_effect=unphased_e1,
        co_somatic=[v2],
        alt_reads=25,
        supporting_fragments=20,
    )
    r2 = _fake_rna_isovar_result(
        v2,
        gene_name=gene,
        amino_acids=phased_aa,
        mut_start=local_mut,
        mut_end=local_mut + 1,
        transcripts=[tx],
        predicted_effect=unphased_e2,
        co_somatic=[v1],
        alt_reads=22,
        supporting_fragments=18,
    )

    predictor = RandomBindingPredictor(
        alleles=["HLA-A*02:01", "HLA-A*01:01", "HLA-B*07:02"],
        default_peptide_lengths=[9],
    )
    results = run_vaxrank(
        isovar_results=[r1, r2],
        mhc_predictor=predictor,
        vaccine_peptide_length=25,
        vaccine_config=VaccineConfig(padding_around_mutation=0),
        epitope_config=EpitopeConfig(min_epitope_score=1e-100),
    )

    # Deduplicated: only ONE ranked variant / fragment, never two!
    assert len(results.retained_protein_fragments) == 1
    assert len(results.ranked_vaccine_peptides) == 1
    frag = results.retained_protein_fragments[0]
    assert frag.predicted_effect().short_description == expected_desc
    assert frag.predicted_effect().short_description not in ghost_descs
    assert v2 in frag.co_somatic_variants or v1 in frag.co_somatic_variants
    assert {frag.variant, *frag.co_somatic_variants} == {v1, v2}

    # Native & serializable JSON round-trip retain co_somatic_variants and phased effect
    for restored in (
        MutantProteinFragment.from_json(frag.to_json()),
        from_native_json(to_native_json(frag), MutantProteinFragment),
    ):
        assert restored.co_somatic_variants == frag.co_somatic_variants
        assert restored.predicted_effect().short_description == expected_desc


# ---------------------------------------------------------------------------
# 2. DNA-only / DNA-fallback: unphased same-codon fail-closed vs phased MNV
# ---------------------------------------------------------------------------

def test_dna_only_unphased_same_codon_snvs_fail_closed_with_warning(grch38, caplog):
    """Unphased split MNVs on DNA-only path must not silently emit single-SNV ghost peptides."""
    ptbp3_1 = varcode.Variant("9", 112297849, "G", "A", genome=grch38)
    ptbp3_2 = varcode.Variant("9", 112297850, "G", "A", genome=grch38)
    # Include an unrelated singleton coding variant (COLO829 PRC1 G507E)
    prc1 = varcode.Variant("15", 90970456, "C", "T", genome=grch38)

    dna_results = _dna_only_isovar_results([ptbp3_1, ptbp3_2, prc1])
    predictor = RandomBindingPredictor(
        alleles=["HLA-A*02:01", "HLA-A*01:01", "HLA-B*07:02"],
        default_peptide_lengths=[9],
    )
    with caplog.at_level(logging.WARNING, logger="vaxrank.cis_phasing"):
        res = run_vaxrank(
            isovar_results=dna_results,
            mhc_predictor=predictor,
            vaccine_peptide_length=25,
            vaccine_config=VaccineConfig(padding_around_mutation=0),
            epitope_config=EpitopeConfig(min_epitope_score=1e-100),
            allow_dna_only_fallback=True,
        )

    # Unphased PTBP3 SNVs are withheld (no ghost p.P43L / p.P43S), while PRC1 succeeds
    retained_variants = [f.variant for f in res.retained_protein_fragments]
    assert retained_variants == [prc1]
    assert any("unphased same-codon somatic SNVs" in rec.message and "PTBP3" in rec.message
               for rec in caplog.records)


def test_dna_only_with_phase_resolver_emits_single_phased_mnv(grch38):
    """With established phase (phase_resolver), DNA-only emits one phased MNV (PTBP3 p.P43F)."""
    from varcode import MolecularPhaseResolver

    ptbp3_1 = varcode.Variant("9", 112297849, "G", "A", genome=grch38)
    ptbp3_2 = varcode.Variant("9", 112297850, "G", "A", genome=grch38)
    resolver = MolecularPhaseResolver(_AlwaysCisSource([ptbp3_1, ptbp3_2]))

    dna_results = _dna_only_isovar_results([ptbp3_1, ptbp3_2], phase_resolver=resolver)
    assert len(dna_results) == 2
    for dna_res in dna_results:
        assert dna_res.predicted_effect is not None
        assert dna_res.predicted_effect.short_description == "p.P43F"
        assert set(dna_res.predicted_effect.variants) == {ptbp3_1, ptbp3_2}

    # Untrimmed equivalent Variant instance for non-first cis member also hits
    # top_priority_effect_per_variant(include_haplotype_members=True).
    ptbp3_2_untrimmed = varcode.Variant("9", 112297850, "GA", "AA", genome=grch38)
    dna_results_untrimmed = _dna_only_isovar_results(
        [ptbp3_1, ptbp3_2_untrimmed],
        phase_resolver=MolecularPhaseResolver(_AlwaysCisSource([ptbp3_1, ptbp3_2_untrimmed])),
    )
    assert len(dna_results_untrimmed) == 2
    assert dna_results_untrimmed[1].predicted_effect.short_description == "p.P43F"
    predictor = RandomBindingPredictor(
        alleles=["HLA-A*02:01", "HLA-A*01:01", "HLA-B*07:02"],
        default_peptide_lengths=[9],
    )
    res = run_vaxrank(
        isovar_results=dna_results,
        mhc_predictor=predictor,
        vaccine_peptide_length=25,
        vaccine_config=VaccineConfig(padding_around_mutation=0),
        epitope_config=EpitopeConfig(min_epitope_score=1e-100),
        allow_dna_only_fallback=True,
    )

    assert len(res.retained_protein_fragments) == 1
    frag = res.retained_protein_fragments[0]
    assert frag.predicted_effect().short_description == "p.P43F"
    assert {frag.variant, *frag.co_somatic_variants} == {ptbp3_1, ptbp3_2}


def test_dna_only_unphased_same_codon_snv_and_indel_fail_closed(grch38, caplog):
    """Unphased SNV + indel in the same codon must fail closed on DNA-only path."""
    snv = varcode.Variant("9", 112297850, "G", "A", genome=grch38)
    indel = varcode.Variant("9", 112297849, "G", "", genome=grch38)
    prc1 = varcode.Variant("15", 90970456, "C", "T", genome=grch38)

    dna_results = _dna_only_isovar_results([snv, indel, prc1])
    predictor = RandomBindingPredictor(
        alleles=["HLA-A*02:01", "HLA-A*01:01", "HLA-B*07:02"],
        default_peptide_lengths=[9],
    )
    with caplog.at_level(logging.WARNING, logger="vaxrank.cis_phasing"):
        res = run_vaxrank(
            isovar_results=dna_results,
            mhc_predictor=predictor,
            vaccine_peptide_length=25,
            vaccine_config=VaccineConfig(padding_around_mutation=0),
            epitope_config=EpitopeConfig(min_epitope_score=1e-100),
            allow_dna_only_fallback=True,
        )

    assert [f.variant for f in res.retained_protein_fragments] == [prc1]
    assert any(
        "unphased same-codon somatic variants" in rec.message and "PTBP3" in rec.message
        for rec in caplog.records
    )


def test_dna_only_unphased_same_codon_indels_and_multicodon_del_fail_closed(grch38, caplog):
    """Unphased same-codon indels and multi-codon deletions overlapping an SNV fail closed."""
    ins = varcode.Variant("9", 112297849, "", "A", genome=grch38)
    del1 = varcode.Variant("9", 112297848, "A", "", genome=grch38)
    prc1 = varcode.Variant("15", 90970456, "C", "T", genome=grch38)

    predictor = RandomBindingPredictor(
        alleles=["HLA-A*02:01", "HLA-A*01:01", "HLA-B*07:02"],
        default_peptide_lengths=[9],
    )
    with caplog.at_level(logging.WARNING, logger="vaxrank.cis_phasing"):
        res_indels = run_vaxrank(
            isovar_results=_dna_only_isovar_results([ins, del1, prc1]),
            mhc_predictor=predictor,
            vaccine_peptide_length=25,
            vaccine_config=VaccineConfig(padding_around_mutation=0),
            epitope_config=EpitopeConfig(min_epitope_score=1e-100),
            allow_dna_only_fallback=True,
        )
    assert [f.variant for f in res_indels.retained_protein_fragments] == [prc1]
    assert any("unphased same-codon somatic variants" in rec.message for rec in caplog.records)

    # 6-bp in-frame deletion spanning codons 43-44 + SNV in the second deleted codon (codon 44)
    caplog.clear()
    del6 = varcode.Variant("9", 112297845, "AGAAGG", "", genome=grch38)
    snv_second_codon = varcode.Variant("9", 112297846, "G", "A", genome=grch38)
    with caplog.at_level(logging.WARNING, logger="vaxrank.cis_phasing"):
        res_del6 = run_vaxrank(
            isovar_results=_dna_only_isovar_results([del6, snv_second_codon, prc1]),
            mhc_predictor=predictor,
            vaccine_peptide_length=25,
            vaccine_config=VaccineConfig(padding_around_mutation=0),
            epitope_config=EpitopeConfig(min_epitope_score=1e-100),
            allow_dna_only_fallback=True,
        )
    assert [f.variant for f in res_del6.retained_protein_fragments] == [prc1]
    assert any("unphased same-codon somatic variants" in rec.message for rec in caplog.records)


def test_dna_only_phased_same_codon_snv_and_indel_succeeds_and_distant_fs_not_flagged(grch38):
    """Phased SNV+indel emits one haplotype; distant frameshift + SNV are not falsely dropped."""
    from varcode import MolecularPhaseResolver

    snv = varcode.Variant("9", 112297850, "G", "A", genome=grch38)
    del1 = varcode.Variant("9", 112297848, "A", "", genome=grch38)
    resolver = MolecularPhaseResolver(_AlwaysCisSource([snv, del1]))
    predictor = RandomBindingPredictor(
        alleles=["HLA-A*02:01", "HLA-A*01:01", "HLA-B*07:02"],
        default_peptide_lengths=[9],
    )

    res_phased = run_vaxrank(
        isovar_results=_dna_only_isovar_results([snv, del1], phase_resolver=resolver),
        mhc_predictor=predictor,
        vaccine_peptide_length=25,
        vaccine_config=VaccineConfig(padding_around_mutation=0),
        epitope_config=EpitopeConfig(min_epitope_score=1e-100),
        allow_dna_only_fallback=True,
    )
    assert len(res_phased.retained_protein_fragments) == 1
    frag = res_phased.retained_protein_fragments[0]
    assert {frag.variant, *frag.co_somatic_variants} == {snv, del1}

    # Distant frameshift + SNV 6 codons apart in the same exon/transcript (PTBP3-207 p.P43fs + p.T37I)
    # must both survive without being falsely flagged as same-codon unphased.
    fs = varcode.Variant("9", 112297849, "G", "", genome=grch38)
    distant_snv = varcode.Variant("9", 112297867, "G", "A", genome=grch38)
    res_distant = run_vaxrank(
        isovar_results=_dna_only_isovar_results([fs, distant_snv]),
        mhc_predictor=predictor,
        vaccine_peptide_length=25,
        vaccine_config=VaccineConfig(padding_around_mutation=0),
        epitope_config=EpitopeConfig(min_epitope_score=1e-100),
        allow_dna_only_fallback=True,
    )
    assert {f.variant for f in res_distant.retained_protein_fragments} == {fs, distant_snv}


def test_combine_cis_snvs_site_only_vcf_error_is_actionable(tmp_path):
    vcf = tmp_path / "site_only.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "9\t112297849\t.\tG\tA\t.\tPASS\t.\n"
        "9\t112297850\t.\tG\tA\t.\tPASS\t.\n",
        encoding="utf-8",
    )
    vc = varcode.load_vcf(str(vcf), genome="GRCh38:93")
    with pytest.raises(ValueError, match="site-only VCF"):
        maybe_combine_cis_snvs(vc, Namespace(combine_cis_snvs=True, tumor_sample_name=None))


# ---------------------------------------------------------------------------
# 3. wildtype_peptide_at() under upstream/downstream cis edits (COLO829 PRC1)
# ---------------------------------------------------------------------------

def test_wildtype_peptide_at_handles_upstream_cis_edit_and_rejects_shifted_start(grch38):
    """Upstream cis-germline or cis-somatic edits must not silently drop WT comparators."""
    # COLO829 PRC1 p.G507E (chr15:90970456 C>T) with an upstream cis substitution 4 aa N-terminal
    somatic = varcode.Variant("15", 90970456, "C", "T", genome=grch38)
    effect = somatic.effects().top_priority_effect()
    tx = effect.transcript
    ref_prot = effect.original_protein_sequence
    mut_pos = effect.aa_mutation_start_offset
    win_start = mut_pos - 12

    # Build a 25-aa RNA-assembled sequence containing both the focal G507E and an
    # upstream cis edit 4 aa before G507E (index 8 in the 25-aa fragment).
    base_mut = list(effect.mutant_protein_sequence[win_start:win_start + 25])
    upstream_idx = 8
    orig_upstream_aa = base_mut[upstream_idx]
    base_mut[upstream_idx] = "W" if orig_upstream_aa != "W" else "Y"
    rna_aa_with_upstream_cis = "".join(base_mut)

    frag = MutantProteinFragment(
        variant=somatic,
        annotated_effect=effect,
        gene_name="PRC1",
        amino_acids=rna_aa_with_upstream_cis,
        mutant_amino_acid_start_offset=12,
        mutant_amino_acid_end_offset=13,
        supporting_reference_transcripts=[tx],
        n_overlapping_reads=30,
        n_alt_reads=20,
        n_ref_reads=10,
        n_alt_reads_supporting_protein_sequence=18,
    )
    # Window spanning both the upstream cis edit (idx 8) and the focal mutation (idx 12)
    wt = frag.wildtype_peptide_at(6, 9)
    assert wt == ref_prot[win_start + 6:win_start + 15]

    # A shifted/wrong start offset must STILL fail closed and return None!
    shifted = MutantProteinFragment(
        variant=somatic,
        annotated_effect=effect,
        gene_name="PRC1",
        amino_acids=rna_aa_with_upstream_cis,
        mutant_amino_acid_start_offset=12,
        mutant_amino_acid_end_offset=13,
        supporting_reference_transcripts=[tx],
        n_overlapping_reads=30,
        n_alt_reads=20,
        n_ref_reads=10,
        n_alt_reads_supporting_protein_sequence=18,
        protein_start_offset=win_start + 3,
    )
    assert shifted.wildtype_peptide_at(6, 9) is None


def test_rna_path_reannotates_germline_for_prc1_wt_comparator(grch38, tmp_path):
    """When germline_variants are supplied, RNA-backed PRC1 emits patient normal C511 as WT."""
    somatic = varcode.Variant("15", 90970456, "C", "T", genome=grch38)
    germline_vcf = tmp_path / "prc1_hom.vcf"
    germline_vcf.write_text(
        "##fileformat=VCFv4.2\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\n"
        "chr15\t90970444\t.\tT\tC\t.\tPASS\t.\tGT\t1/1\n",
        encoding="utf-8",
    )
    hom_germline = varcode.load_vcf(str(germline_vcf), genome=grch38)
    unphased_eff = somatic.effects().top_priority_effect()
    tx = unphased_eff.transcript
    mut_pos = unphased_eff.aa_mutation_start_offset
    win_start = mut_pos - 12

    # Assembled RNA carries both somatic G507E and cis-germline Y511C ("FEGTVCHSP")
    germline_eff = somatic.effects(germline=varcode.GermlineContext.from_variants(hom_germline)).top_priority_effect()
    rna_aa = germline_eff.mutant_protein_sequence[win_start:win_start + 25]
    assert "FEGTVCHSP" in rna_aa

    rna_res = _fake_rna_isovar_result(
        somatic,
        gene_name="PRC1",
        amino_acids=rna_aa,
        mut_start=12,
        mut_end=13,
        transcripts=[tx],
        predicted_effect=unphased_eff,
        germline_in_rna=list(hom_germline),
    )
    reconciled = reconcile_cis_somatic_isovar_results(
        [rna_res],
        germline_context=varcode.GermlineContext.from_variants(hom_germline),
    )
    assert id(rna_res) in reconciled.effect_overrides
    frag = MutantProteinFragment.from_isovar_result(
        rna_res, annotated_effect=reconciled.effect_overrides[id(rna_res)]
    )
    # WT comparator has patient germline C511 ("IFGGTVCHS"), not reference Y511 ("IFGGTVYHS")
    wt = frag.wildtype_peptide_at(10, 9)
    assert wt == "IFGGTVCHS"


# ---------------------------------------------------------------------------
# 4. Warning for patient_background_baseline='focal' with cis co-somatic MNVs
# ---------------------------------------------------------------------------

def test_warns_when_focal_patient_background_used_with_cis_co_somatic(grch38, caplog):
    v1 = varcode.Variant("9", 112297849, "G", "A", genome=grch38)
    v2 = varcode.Variant("9", 112297850, "G", "A", genome=grch38)
    stub = SimpleNamespace(
        variant=v1,
        predicted_effect=None,
        co_somatic_variants_in_top_protein_sequence=[v2],
    )
    focal_cfg = EpitopeConfig(
        comparison_reference="patient_background",
        patient_background_baseline="focal",
    )
    with caplog.at_level(logging.WARNING, logger="vaxrank.cis_phasing"):
        warn_if_focal_patient_background_with_cis_somatic([stub], focal_cfg)
    assert any("supplied_somatic_haplotype" in rec.message for rec in caplog.records)

    caplog.clear()
    hap_cfg = EpitopeConfig(
        comparison_reference="patient_background",
        patient_background_baseline="supplied_somatic_haplotype",
    )
    with caplog.at_level(logging.WARNING, logger="vaxrank.cis_phasing"):
        warn_if_focal_patient_background_with_cis_somatic([stub], hap_cfg)
    assert not caplog.records


def test_top_collapsed_effect_fails_closed_on_unresolved_cis_haplotype(grch38):
    """Unresolved/Failure joint cis haplotypes must absorb single-SNV ghost effects."""
    from varcode.effects import Unresolved

    v1 = varcode.Variant("9", 112297849, "G", "A", genome=grch38)
    v2 = varcode.Variant("9", 112297850, "G", "A", genome=grch38)
    tx = grch38.transcript_by_id("ENST00000458258")
    ghost1 = v1.effect_on_transcript(tx)
    ghost2 = v2.effect_on_transcript(tx)
    unresolved = Unresolved(v1, tx, mechanism="unsupported_haplotype", reason="test")
    unresolved.variants = (v1, v2)

    effects = varcode.EffectCollection([ghost1, ghost2, unresolved])
    for v in (v1, v2):
        selected = top_collapsed_effect_for_variant(v, effects, transcript_whitelist={tx.id})
        assert isinstance(selected, Unresolved)
        assert set(selected.variants) == {v1, v2}

    # Distinct equivalent Variant instance (including untrimmed allele form) for
    # the non-first cis member resolves via Varcode 14.5.0's effects_for_variant().
    v2_copy = varcode.Variant("9", 112297850, "GA", "AA", genome=grch38)
    selected_copy = top_collapsed_effect_for_variant(v2_copy, effects, transcript_whitelist={tx.id})
    assert isinstance(selected_copy, Unresolved)
    assert set(selected_copy.variants) == {v1, v2}


def test_rna_germline_refinement_preserves_unphased_het_ambiguity_and_resolves_cis(grch38):
    """_refine_germline_effect_for_rna_result uses effect.refine() without unwrapping ambiguous candidates."""
    somatic = varcode.Variant("15", 90970456, "C", "T", genome=grch38)
    het_germline = varcode.Variant("15", 90970444, "T", "C", genome=grch38)
    gc = varcode.GermlineContext.from_variants([het_germline])
    tx = grch38.transcript_by_id("ENST00000394249")
    plain_eff = somatic.effect_on_transcript(tx)

    # 1. When RNA has NOT established phase with the het germline SNP (germline_in_rna empty),
    # short RNA amino_acids matches both cis and trans upstream/around G507E — refinement must
    # keep both candidates and phase provenance rather than arbitrarily unwrapping candidate 0.
    unphased_res = _fake_rna_isovar_result(
        somatic,
        gene_name="PRC1",
        amino_acids="IRPIFEGT",
        mut_start=5,
        mut_end=6,
        transcripts=[tx],
        predicted_effect=plain_eff,
        germline_in_rna=(),
    )
    refined_unphased = _refine_germline_effect_for_rna_result(unphased_res, gc)
    assert refined_unphased is not None
    cands = getattr(refined_unphased, "candidates", ()) or ()
    assert len(cands) == 2

    # 2. When RNA proves the het germline SNP is in cis, effect.refine() resolves to the single cis outcome.
    cis_res = _fake_rna_isovar_result(
        somatic,
        gene_name="PRC1",
        amino_acids="IRPIFEGTVCHSPV",
        mut_start=5,
        mut_end=6,
        transcripts=[tx],
        predicted_effect=plain_eff,
        germline_in_rna=[het_germline],
    )
    refined_cis = _refine_germline_effect_for_rna_result(cis_res, gc)
    assert refined_cis is not None
    assert "FEGTVCHSP" in refined_cis.mutant_protein_sequence
    assert "FGGTVCHSP" in refined_cis.original_protein_sequence
