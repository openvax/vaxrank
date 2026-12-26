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

"""Regression tests for PR 9: mRNA CDS optimization (harmonize_rca, cuda:N,
bare restriction site string, partial constraint relaxation), TopiaryPredictor
in junction_swap, fixed-order junction_optimization forwarding, improvement
tolerance & metadata integrity, segmented poly(A)/U->T/start_codon, peptide
pool containment, and linker repeat cap / resolve_vaccine_types iterables.

Issues covered: #1275, #1276, #1277, #1278, #1279, #1280, #1281, #1282,
#1283, #1284.
"""

from __future__ import annotations

import csv
from types import SimpleNamespace

from mhctools import RandomBindingPredictor
import pytest
from topiary import TopiaryPredictor

from vaxrank.candidate_epitope import CandidateEpitope
from vaxrank.junction_swap import (
    MRNAJunctionOptimizationPolicy,
    junction_rank_kind,
    optimize_antigen_order_and_linkers,
    optimize_linkers,
)
from vaxrank.modalities import resolve_vaccine_types
from vaxrank.mrna import (
    RNAConstructConfig,
    assemble_mrna_constructs,
    build_poly_a,
    write_mrna_outputs,
)
from vaxrank.mrna_cds import (
    MRNACDSOptimizationPolicy,
    optimize_cds_dna,
)
from vaxrank.peptide_pools import _extract_construct_epitopes
from vaxrank.vaccine_antigen import (
    ATTESTATION_ADMITTED,
    AminoAcidInterval,
    TargetableMask,
    TumorSpecificityAttestation,
    VaccineAntigen,
)
from vaxrank.vaccine_library import get_linker
from vaxrank.vaccine_peptide import VaccinePeptide


# ---------------------------------------------------------------------------
# #1275, #1279, #1282, #1283: mRNA CDS optimization fixes
# ---------------------------------------------------------------------------


def test_mrna_cds_harmonize_rca_cuda_index_and_bare_restriction_site():
    # #1283: indexed CUDA device accepted
    pol_cuda = MRNACDSOptimizationPolicy(codonfm_device="cuda:0")
    assert pol_cuda.codonfm_device == "cuda:0"
    with pytest.raises(ValueError, match="codonfm_device"):
        MRNACDSOptimizationPolicy(codonfm_device="cuda:abc")

    # #1279: bare string restriction site must NOT split into individual bases
    pol_site = MRNACDSOptimizationPolicy(avoid_restriction_sites="GAATTC")
    assert pol_site.avoid_restriction_sites == ("GAATTC",)

    # #1275: harmonize_rca must succeed without DnaChisel original_species crash
    dna = optimize_cds_dna(
        "MAAAAKSYKL",
        species="h_sapiens",
        method="harmonize_rca",
        policy=MRNACDSOptimizationPolicy(),
    )
    assert len(dna) == 30


def test_mrna_cds_partial_constraint_relaxation_keeps_satisfiable_gc_hard():
    # Frozen segment contains EcoRI site GAATTC (EF), making AvoidPattern("GAATTC")
    # unsatisfiable on that segment, while a reasonable GC constraint [0.35, 0.70]
    # remains completely satisfiable and must stay enforced!
    aa = "M" + "AAALLLVVVGGG" + "EF" + "AAALLLVVVGGG"
    frozen = [(13, 15, "GAATTC")]
    pol = MRNACDSOptimizationPolicy(
        gc_min=0.35,
        gc_max=0.70,
        gc_window_nt=len(aa) * 3,
        avoid_restriction_sites=("EcoRI",),
    )
    dna = optimize_cds_dna(
        aa,
        species="h_sapiens",
        frozen_segments=frozen,
        policy=pol,
    )
    assert dna[13 * 3:15 * 3] == "GAATTC"
    gc = (dna.count("G") + dna.count("C")) / len(dna)
    assert 0.35 <= gc <= 0.70


# ---------------------------------------------------------------------------
# #1276: _extract_construct_epitopes filters to epitopes contained in construct.sequence
# ---------------------------------------------------------------------------


def test_extract_construct_epitopes_requires_containment_in_construct_sequence():
    ep1 = CandidateEpitope(
        sequence="SIINFEKL",
        source_sequence="AAAASIINFEKLGGGQWEASDLYC",
        offset=4,
        overlaps_mutation=True,
        overlaps_targetable=True,
        per_allele_scores={"HLA-A*02:01": 0.9},
    )
    ep2 = CandidateEpitope(
        sequence="QWEASDLYC",
        source_sequence="AAAASIINFEKLGGGQWEASDLYC",
        offset=15,
        overlaps_mutation=True,
        overlaps_targetable=True,
        per_allele_scores={"HLA-B*07:02": 0.5},
    )
    vp = SimpleNamespace(amino_acids="AAAASIINFEKLGGGQWEASDLYC", epitopes=[ep1, ep2])
    construct = SimpleNamespace(
        sequence="SIINFEKL",
        antigens=[
            {
                "aa": "SIINFEKL",
                "sources": [{"candidate_sequence": "AAAASIINFEKLGGGQWEASDLYC"}],
            }
        ],
    )
    extracted = _extract_construct_epitopes(construct, {vp.amino_acids: [vp]})
    assert [e.sequence for e in extracted] == ["SIINFEKL"]


# ---------------------------------------------------------------------------
# #1277, #1278, #1280: TopiaryPredictor in junction_swap, fixed-order policy, metadata
# ---------------------------------------------------------------------------


def test_junction_swap_works_with_topiary_predictor_and_fixed_order_policy():
    base_pred = RandomBindingPredictor(alleles=["HLA-A*02:01"])
    topiary_pred = TopiaryPredictor(models=[base_pred])

    # #1277: TopiaryPredictor.kind_support is a dict property, not a method
    assert junction_rank_kind(topiary_pred) == "pMHC_affinity"

    res = optimize_linkers(
        antigen_aas=["AAAASIINFEKLAAA", "CCCQWEASDLYCCCC"],
        alleles=["HLA-A*02:01"],
        predictor=topiary_pred,
        candidate_names=("G3S", "AAA"),
        k_lengths=(8, 9),
        default_linker_name="G3S",
    )
    assert len(res.chosen_linker_per_junction) == 1

    # #1278: fixed-order optimize_linkers forwards cleavage_scorer & policy
    calls = []

    def _cleavage_scorer(left_aa, linker_aa, right_aa):
        calls.append(linker_aa)
        return 0.0 if linker_aa == "AAA" else 1.0

    pol = MRNAJunctionOptimizationPolicy(
        optimize_order=False,
        cleavage_penalty_weight=100.0,
        strong_burden_weight=0.0,
        mild_burden_weight=0.0,
        linker_length_penalty=0.0,
        include_mitd_boundary=False,
    )
    res_fixed = optimize_linkers(
        antigen_aas=["AAAASIINFEKLAAA", "CCCQWEASDLYCCCC"],
        alleles=["HLA-A*02:01"],
        predictor=topiary_pred,
        candidate_names=("G3S", "AAA"),
        k_lengths=(8, 9),
        mitd_aa="MITDSEQAAAA",
        default_linker_name="G3S",
        policy=pol,
        cleavage_scorer=_cleavage_scorer,
    )
    assert calls, "cleavage_scorer was ignored in fixed-order mode"
    assert res_fixed.reordered is False
    # include_mitd_boundary=False -> only 1 inter-antigen junction, not 2
    assert len(res_fixed.chosen_linker_per_junction) == 1
    assert res_fixed.chosen_linker_per_junction[0].name == "AAA"

    # Also test optimize_antigen_order_and_linkers with TopiaryPredictor directly
    res_joint = optimize_antigen_order_and_linkers(
        antigen_aas=["AAAASIINFEKLAAA", "CCCQWEASDLYCCCC"],
        alleles=["HLA-A*02:01"],
        predictor=topiary_pred,
        candidate_names=("G3S", "AAA"),
        k_lengths=(8, 9),
        default_linker_name="G3S",
    )
    assert len(res_joint.antigen_order) == 2


# ---------------------------------------------------------------------------
# #1281: Segmented poly(A) length_nt, poly_a_length=0, U->T, synthesized start_codon
# ---------------------------------------------------------------------------


def test_mrna_segmented_poly_a_u_to_t_and_synthesized_start_codon(tmp_path):
    # poly_a_length=0 with segmented=True must return empty string (no orphan linker)
    cfg_zero = RNAConstructConfig(poly_a_length=0, poly_a_segmented=True)
    assert build_poly_a(cfg_zero) == ""

    # U -> T normalization in segmented poly(A) linker
    cfg_seg = RNAConstructConfig(
        poly_a_length=40,
        poly_a_segmented=True,
        poly_a_first_segment=10,
        poly_a_segment_linker="GCAUAUGACU",
        signal_peptide=None,
        include_mitd=False,
        codon_species="h_sapiens",
    )
    tail = build_poly_a(cfg_seg)
    assert "U" not in tail
    assert tail == "A" * 10 + "GCATATGACT" + "A" * 30
    assert len(tail) == 50

    # Assemble construct with no signal peptide & non-M-starting antigen -> synthesized start_codon
    antigen = VaccineAntigen(
        kind="mutation",
        amino_acids="AAAASIINFEKLAAA",
        targetable_mask=TargetableMask((AminoAcidInterval(4, 12),)),
        tumor_specificity=TumorSpecificityAttestation(
            status=ATTESTATION_ADMITTED,
            evidence_kind="test",
            evidence_source="fixture",
        ),
        source_identifier="ag1",
        gene_name="G1",
    )
    ep = CandidateEpitope(
        sequence="SIINFEKL",
        source_sequence="AAAASIINFEKLAAA",
        offset=4,
        overlaps_mutation=True,
        overlaps_targetable=True,
        per_allele_scores={"HLA-A*02:01": 0.9},
        patient_alleles=("HLA-A*02:01",),
    )
    vp = VaccinePeptide(antigen=antigen, epitopes=[ep])
    constructs = assemble_mrna_constructs([(antigen, [vp])], options=cfg_seg)
    assert len(constructs) == 1
    c = constructs[0]
    assert c.elements["poly_a"]["length_nt"] == 50
    assert c.elements["poly_a"]["adenosine_count"] == 40
    assert c.elements["start_codon"] is not None
    assert c.elements["start_codon"]["aa"] == "M"
    assert c.elements["start_codon"]["length_nt"] == 3
    assert "U" not in c.full_nt

    out_dir = tmp_path / "out"
    csv_file = out_dir / "mrna-sequence-parts.csv"
    write_mrna_outputs(constructs, str(out_dir), csv_path=str(csv_file))
    with open(csv_file, newline="") as fh:
        rows = list(csv.DictReader(fh))
    kinds = [r["element_kind"] for r in rows]
    assert "start_codon" in kinds
    pa_row = next(r for r in rows if r["element_kind"] == "poly_a")
    assert int(pa_row["length_nt"]) == 50


# ---------------------------------------------------------------------------
# #1284: Nested linker repeat cap & resolve_vaccine_types general iterables
# ---------------------------------------------------------------------------


def test_linker_nested_repeat_cap_and_resolve_vaccine_types_iterables():
    with pytest.raises(ValueError, match="repeat|length|exceeds"):
        get_linker("G4SX100X100")
    with pytest.raises(ValueError, match="repeat|length|exceeds"):
        get_linker("((G4S)20)20")
    # Valid single repeat still works
    assert len(get_linker("(G4S)3").amino_acids) == 15

    # resolve_vaccine_types validates dict_keys and generators instead of ignoring them
    assert resolve_vaccine_types({"peptide": True}.keys()) == ["peptide"]
    assert resolve_vaccine_types(m for m in ("mrna", "peptide")) == ["mrna", "peptide"]
    with pytest.raises(ValueError, match="Unknown vaccine type"):
        resolve_vaccine_types({"bogus_modality": True}.keys())
    with pytest.raises(ValueError, match="Unknown vaccine type"):
        resolve_vaccine_types(m for m in ("bogus_modality",))
