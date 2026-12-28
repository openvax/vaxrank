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

"""Regression tests for PR 7: External, fusion, Isovar, CTA, and proteome ingestion.

Issues covered: #1232, #1234, #1236, #1237, #1238, #1239, #1240, #1241,
#1242, #1243, #1244, #1245, #1246, #1247.
"""

from __future__ import annotations

import json
from types import SimpleNamespace

from mhctools import Prediction
import pandas as pd
import pytest
from topiary import ProteinFragment
from varcode import StructuralVariant, Variant

from vaxrank.antigen_origin import AntigenOrigin, GenomicEndpoint, JunctionOrigin
from vaxrank.candidate_epitope import CandidateEpitope
from vaxrank.epitope_io import pvacseq_genomic_coordinates
from vaxrank.external_input import (
    ExternalConstructOptions,
    ExternalVariantEntry,
    lens_source_antigen_vaccine_entry,
    parse_pvacseq_variant,
    pvacseq_genomic_variant,
)
from vaxrank.external_prediction import ExternalPredictionKey
from vaxrank.external_report import ExternalRecord
from vaxrank.external_rescoring import _fresh_report_frame, external_input_specs
from vaxrank.fusion_input import (
    FusionAdmissionPolicy,
    antigens_from_fusions,
    evaluate_antigen_admission,
    load_fusion_input,
    separate_target_antigens,
)
from vaxrank.input_scope import InputScope, report_declarations
from vaxrank.isovar_antigens import antigens_from_fragments
from vaxrank.isovar_input import nc_orf_antigens_from_isovar_results
from vaxrank.mutant_protein_fragment import _preserves_downstream_alignment
from vaxrank.proteome import _fragment_source, _same_variant, _variant_fields
from vaxrank.vaccine_antigen import (
    ATTESTATION_ADMITTED,
    ATTESTATION_HELD_OUT,
    AminoAcidInterval,
    SOURCE_PROTEIN_PARTIAL,
    SelfReferenceMatch,
    SelfReferenceSource,
    TargetableMask,
    TumorSpecificityAttestation,
    TumorSpecificityEvidence,
    VaccineAntigen,
)


# ---------------------------------------------------------------------------
# #1232: proteome._fragment_source & _same_variant SV disambiguation
# ---------------------------------------------------------------------------


def test_proteome_fragment_source_and_sv_same_variant():
    flanked = SimpleNamespace(
        sequence_source="isovar_assembly_with_reference_flank",
        dna_effect_selection=None,
    )
    rna_confirmed = SimpleNamespace(
        sequence_source="predicted_effect_rna_alt_confirmed",
        dna_effect_selection=None,
    )
    assert _fragment_source(flanked) == ("reference_cds", "rna_assembly", "isovar")
    assert _fragment_source(rna_confirmed) == ("reference_cds", "dna_prediction", "varcode")

    sv_del = StructuralVariant(
        contig="1",
        start=500,
        sv_type="DEL",
        end=900,
        genome="GRCh38",
        normalize_contig_names=False,
    )
    sv_dup = StructuralVariant(
        contig="1",
        start=500,
        sv_type="DUP",
        end=1200,
        genome="GRCh38",
        normalize_contig_names=False,
    )
    recorded = _variant_fields(sv_del)
    assert _same_variant(recorded, sv_del) is True
    assert _same_variant(recorded, sv_dup) is False


# ---------------------------------------------------------------------------
# #1234: pVACseq deletion ('-') & blank Start coordinate parsing
# ---------------------------------------------------------------------------


def test_pvacseq_deletion_and_blank_start_coordinate_parsing(tmp_path):
    tsv = tmp_path / "all_epitopes.tsv"
    tsv.write_text(
        "\t".join(["Chromosome", "Start", "Stop", "Reference", "Variant", "Index"]) + "\n"
        + "\t".join(["chr1", "200000", "200001", "AT", "-", "G1.ENST1.del.10"]) + "\n"
        + "\t".join(["chr2", "300000", "300000", "-", "CG", "G2.ENST2.ins.20"]) + "\n"
        + "\t".join(["chr3", "", "", "A", "T", "G3.ENST3.unanchored.1"]) + "\n"
        + "\t".join(["chr4", "400000", "400000", "G", "C", "G4.ENST4.missense.30"]) + "\n",
        encoding="utf-8",
    )
    coords = pvacseq_genomic_coordinates(tsv)
    assert coords["G1.ENST1.del.10"] == "chr1-200000-AT--"
    assert coords["G2.ENST2.ins.20"] == "chr2-300000---CG"
    assert coords["G4.ENST4.missense.30"] == "chr4-400000-G-C"
    assert "G3.ENST3.unanchored.1" not in coords

    v_del = parse_pvacseq_variant(coords["G1.ENST1.del.10"])
    assert v_del is not None
    assert (v_del.contig, v_del.start, v_del.ref, v_del.alt) == ("1", 200000, "AT", "")

    v_ins = parse_pvacseq_variant(coords["G2.ENST2.ins.20"])
    assert v_ins is not None
    assert (v_ins.contig, v_ins.start, v_ins.ref, v_ins.alt) == ("2", 300000, "", "CG")

    # 5-part aggregate deletion and float-formatted Start also parse cleanly
    v_del5 = parse_pvacseq_variant("chr1-200000-200001-AT--")
    assert v_del5 is not None and v_del5.ref == "AT" and v_del5.alt == ""
    v_float = pvacseq_genomic_variant(
        "G1",
        [{"Chromosome": "chr4", "Start": 400000.0, "Reference": "G", "Variant": "C"}],
    )
    assert v_float is not None and v_float.start == 400000


# ---------------------------------------------------------------------------
# #1236: CLI --fusions does not force Path(path).stem as sample_id
# ---------------------------------------------------------------------------


def test_cli_fusions_input_specs_preserves_embedded_isovar_sample_id(tmp_path):
    args = SimpleNamespace(
        fusions=[str(tmp_path / "run1.json")],
        output_patient_id="P1",
        min_fusion_reads=None,
        fusion_padding=None,
        host_reference=None,
    )
    specs = external_input_specs(args)
    assert len(specs) == 1
    fmt, _path, declarations = specs[0]
    assert fmt == "fusions"
    assert "sample_id" not in declarations


# ---------------------------------------------------------------------------
# #1237 & #1245: Arriba trailing '?'/X clamping & strict include_frameshifts/None assembly
# ---------------------------------------------------------------------------


def test_arriba_trailing_unknown_residue_and_strict_fusion_options(tmp_path):
    arriba_tsv = tmp_path / "arriba_fusions.tsv"
    arriba_tsv.write_text(
        "\t".join([
            "#gene1", "gene2", "breakpoint1", "breakpoint2", "reading_frame",
            "confidence", "split_reads1", "split_reads2", "discordant_mates",
            "peptide_sequence",
        ]) + "\n"
        + "\t".join([
            "BCR", "ABL1", "chr22:23632600", "chr9:133729451", "out-of-frame",
            "high", "10", "5", "4", "MAAAA|GGGG?",
        ]) + "\n",
        encoding="utf-8",
    )
    # #1237: out-of-frame trailing '?' (-> 'X' inside target interval) trims cleanly & marks partial
    ds = antigens_from_fusions(arriba_tsv, sample_name="S1")
    assert len(ds.antigens) == 1
    ag = next(iter(ds.antigens.values()))
    assert ag.amino_acids == "MAAAAGGGG"
    assert ag.source_protein_completeness == SOURCE_PROTEIN_PARTIAL
    assert ag.targetable_mask.intervals == (AminoAcidInterval(5, 9),)

    # #1245: include_frameshifts='false' must parse as False, not True
    ds_no_fs = load_fusion_input(
        arriba_tsv,
        options={"include_frameshifts": "false"},
        genome=SimpleNamespace(reference_name=None, species=None),
    )
    assert ds_no_fs.antigens == {}
    assert ds_no_fs.scope.reference_assembly is None


# ---------------------------------------------------------------------------
# #1238: separate_target_antigens preserves strict FusionEvidencePolicy holds
# ---------------------------------------------------------------------------


def test_separate_target_antigens_preserves_strict_policy_hold_on_junction():
    ev = TumorSpecificityEvidence(
        evidence_kind="rna_fusion_junction",
        evidence_source="arriba",
        subject_id="f1",
        sample_id="S1",
        patient_specific=True,
        passed=True,
        numeric_value=2.0,
        unit="supporting_reads",
    )
    origin = AntigenOrigin(
        rna_product="fusion",
        junctions=(
            JunctionOrigin(
                left=GenomicEndpoint("22", 23632600, "+"),
                right=GenomicEndpoint("9", 133729451, "+"),
                protein_intervals=((5, 5),),
            ),
        ),
    )
    antigen = VaccineAntigen(
        kind="fusion",
        amino_acids="AAAAAGGGGGCCCCCDDDDD",
        targetable_mask=TargetableMask((AminoAcidInterval(5, 5), AminoAcidInterval(15, 16))),
        tumor_specificity=TumorSpecificityAttestation(
            status=ATTESTATION_HELD_OUT,
            evidence_kind="rna_fusion_junction",
            evidence_source="arriba",
            patient_specific=True,
            rationale_code="pending",
            requires_review=True,
            evidence_records=(ev,),
        ),
        origin=origin,
    )
    strict_policy = FusionAdmissionPolicy(min_supporting_reads=10)
    evaluated = evaluate_antigen_admission(antigen, policy=strict_policy)
    assert evaluated.tumor_specificity.status == ATTESTATION_HELD_OUT
    assert "insufficient_rna_fusion_reads" in evaluated.tumor_specificity.rationale_code
    assert "unattested_non_junction_target" in evaluated.tumor_specificity.rationale_code

    # Even without re-passing policy, junction must stay held out (not silently promoted!)
    separated = separate_target_antigens(evaluated)
    assert separated[(5, 5)].tumor_specificity.status == ATTESTATION_HELD_OUT
    assert "insufficient_rna_fusion_reads" in separated[(5, 5)].tumor_specificity.rationale_code

    # With explicit policy passed, still held out
    separated_with_policy = separate_target_antigens(evaluated, policy=strict_policy)
    assert separated_with_policy[(5, 5)].tumor_specificity.status == ATTESTATION_HELD_OUT


# ---------------------------------------------------------------------------
# #1239: antigens_from_fragments inspects per-fragment reference_name on Mapping inputs
# ---------------------------------------------------------------------------


def test_antigens_from_fragments_reconciles_per_fragment_reference_on_mapping():
    frag = ProteinFragment(
        fragment_id="frag1",
        source_type="variant",
        sequence="AAAASIINFEKLAAA",
        gene="TP53",
        sample_name="S1",
        target_intervals=[(4, 12)],
        annotations={"reference_name": "GRCh37", "isovar_candidate_id": "frag1"},
    )
    mapping_doc = {"schema": "isovar.protein_hypotheses.v2", "sample_id": "S1"}
    with pytest.raises(ValueError, match="reference assemblies disagree"):
        antigens_from_fragments(
            [frag],
            source_result=mapping_doc,
            source_family="variant_orfs",
            scope=InputScope(sample_id="S1", reference_assembly="GRCh38"),
        )

    # An anonymous local-FASTA digest (reference-sha256-<hex>) must not conflict
    # with a declared named assembly, while mismatched host_reference_sha256 still fails.
    digest_a = "1" * 64
    digest_b = "2" * 64
    digest_frag = ProteinFragment(
        fragment_id="frag_digest",
        source_type="variant",
        sequence="AAAASIINFEKLAAA",
        gene="TP53",
        sample_name="S1",
        target_intervals=[(4, 12)],
        annotations={"reference_name": f"reference-sha256-{digest_a}", "isovar_candidate_id": "frag_digest"},
    )
    ds = antigens_from_fragments(
        [digest_frag],
        source_result=mapping_doc,
        source_family="variant_orfs",
        scope=InputScope(sample_id="S1", reference_assembly="GRCh38"),
    )
    assert ds.scope.reference_assembly == "GRCh38"
    with pytest.raises(ValueError, match="reference assemblies disagree"):
        antigens_from_fragments(
            [digest_frag],
            source_result=mapping_doc,
            source_family="variant_orfs",
            scope=InputScope(sample_id="S1", host_reference_sha256=digest_b),
        )


# ---------------------------------------------------------------------------
# #1241: lens_source_antigen_vaccine_entry syncs occurs_in_reference flags
# ---------------------------------------------------------------------------


def test_lens_source_antigen_vaccine_entry_syncs_reference_flags(monkeypatch):
    import vaxrank.external_input as ext_mod

    self_match = SelfReferenceMatch(
        peptide="SIINFEKL",
        occurs=True,
        antigen_kind="fusion",
        sources=(SelfReferenceSource(gene_id="ENSG00000141510", gene_name="TP53"),),
        source_provenance_complete=True,
    )
    monkeypatch.setattr(
        ext_mod,
        "_lens_self_reference_matches",
        lambda epitopes, antigen, genome: {"SIINFEKL": self_match},
    )
    key = ExternalPredictionKey(
        input_id="lens1",
        source_format="lens",
        antigen_source="FUSION",
        variant_id="BCR--ABL1",
        peptide="SIINFEKL",
        source_sequence="AAAASIINFEKLAAA",
        offset=4,
    )
    rec = ExternalRecord(
        key=key,
        row={
            "fusion_id": "BCR--ABL1",
            "fusion_left_gene": "BCR",
            "fusion_right_gene": "ABL1",
        },
    )
    ep = CandidateEpitope(
        sequence="SIINFEKL",
        source_sequence="AAAASIINFEKLAAA",
        offset=4,
        predictions=(
            Prediction(
                kind="pMHC_affinity",
                predictor_name="mhcflurry",
                predictor_version="2.1.1",
                allele="HLA-A*02:01",
                peptide="SIINFEKL",
                value=20.0,
                score=0.9,
                percentile_rank=0.2,
            ),
        ),
        occurs_in_reference=False,
        occurs_in_non_CTA_reference=False,
        per_allele_scores={"HLA-A*02:01": 0.9},
        patient_alleles=("HLA-A*02:01",),
    )
    selection = SimpleNamespace(representative=rec, epitopes=[ep])
    entry = lens_source_antigen_vaccine_entry(
        ExternalVariantEntry(),
        selection,
        genome=None,
        options=ExternalConstructOptions(),
    )
    assert entry.vaccine_peptide is not None
    out_ep = entry.vaccine_peptide.epitopes[0]
    assert out_ep.occurs_in_reference is True
    assert out_ep.occurs_in_non_CTA_reference is True
    assert out_ep.self_reference_match == self_match


# ---------------------------------------------------------------------------
# #1243: nc_orf_antigens_from_isovar_results scopes candidate_attestations per variant
# ---------------------------------------------------------------------------


def test_nc_orf_antigens_from_isovar_results_scopes_multi_variant_attestations(monkeypatch):
    import topiary

    frag1 = ProteinFragment(
        fragment_id="cand_v1",
        source_type="variant:ncorf_rna_assembled",
        sequence="AAAASIINFEKLAAA",
        gene="G1",
        sample_name="S1",
        target_intervals=[(4, 12)],
        annotations={"isovar_candidate_id": "cand_v1", "isovar_kind": "ncorf"},
    )
    frag2 = ProteinFragment(
        fragment_id="cand_v2",
        source_type="variant:ncorf_rna_assembled",
        sequence="CCCSSIINFEKLCCC",
        gene="G2",
        sample_name="S1",
        target_intervals=[(4, 12)],
        annotations={"isovar_candidate_id": "cand_v2", "isovar_kind": "ncorf"},
    )
    res1 = SimpleNamespace(nc_orf_result=None, nc_orf_protein_candidates=[frag1])
    res2 = SimpleNamespace(nc_orf_result=None, nc_orf_protein_candidates=[frag2])
    monkeypatch.setattr(
        topiary,
        "nc_orf_fragments_from_isovar_result",
        lambda r: list(r.nc_orf_protein_candidates),
    )
    att_v1 = TumorSpecificityAttestation(
        status=ATTESTATION_ADMITTED,
        evidence_kind="somatic_nc_orf",
        evidence_source="test",
        patient_specific=True,
        evidence_records=(
            TumorSpecificityEvidence(
                evidence_kind="somatic_nc_orf",
                evidence_source="test",
                evidence_version="1",
                subject_id="cand_v1",
                sample_id="S1",
                patient_specific=True,
                passed=True,
            ),
        ),
    )
    att_v2 = TumorSpecificityAttestation(
        status=ATTESTATION_ADMITTED,
        evidence_kind="somatic_nc_orf",
        evidence_source="test",
        patient_specific=True,
        evidence_records=(
            TumorSpecificityEvidence(
                evidence_kind="somatic_nc_orf",
                evidence_source="test",
                evidence_version="1",
                subject_id="cand_v2",
                sample_id="S1",
                patient_specific=True,
                passed=True,
            ),
        ),
    )
    ds = nc_orf_antigens_from_isovar_results(
        [res1, res2],
        scope=InputScope(sample_id="S1"),
        candidate_attestations={"cand_v1": att_v1, "cand_v2": att_v2},
    )
    assert set(ds.antigens) == {"cand_v1", "cand_v2"}
    assert ds.antigens["cand_v1"].tumor_specificity.evidence_kind == "somatic_nc_orf"
    assert ds.antigens["cand_v2"].tumor_specificity.evidence_kind == "somatic_nc_orf"

    with pytest.raises(ValueError, match="unknown Isovar candidates"):
        nc_orf_antigens_from_isovar_results(
            [res1, res2],
            scope=InputScope(sample_id="S1"),
            candidate_attestations={"cand_v1": att_v1, "nonexistent": att_v2},
        )


# ---------------------------------------------------------------------------
# #1244: _preserves_downstream_alignment rejects equal-length fusions/SVs & balanced multi-indels
# ---------------------------------------------------------------------------


def test_preserves_downstream_alignment_rejects_fusions_svs_and_balanced_multi_indels():
    class GeneFusion:
        original_protein_sequence = "MAAAABBBBB"
        mutant_protein_sequence = "MAAAACCCCC"

    assert _preserves_downstream_alignment(GeneFusion()) is False

    # Balanced multi-indel: +3bp insertion + -3bp deletion -> same protein length, shifted alignment
    ins = Variant("1", 100, "A", "ATTT", normalize_contig_names=False)
    dele = Variant("1", 120, "CGGG", "C", normalize_contig_names=False)
    balanced_compound = SimpleNamespace(
        variants=(ins, dele),
        original_protein_sequence="MAAAABBBBBCCCCC",
        mutant_protein_sequence="MAAAAXBBBBCCCCC",
    )
    assert _preserves_downstream_alignment(balanced_compound) is False

    # True length-preserving substitution still passes
    snv = Variant("1", 100, "A", "T", normalize_contig_names=False)
    sub_effect = SimpleNamespace(
        variant=snv,
        aa_ref="A",
        aa_alt="V",
        original_protein_sequence="MAAAABBBBB",
        mutant_protein_sequence="MAAVABBBBB",
    )
    assert _preserves_downstream_alignment(sub_effect) is True


# ---------------------------------------------------------------------------
# #1246: _fresh_report_frame emits display rows for allele-free-only predictors
# ---------------------------------------------------------------------------


def test_fresh_report_frame_handles_allele_free_only_predictors():
    report_df = pd.DataFrame([
        dict(
            **{
                "Prediction identity": "pid1",
                "Allele": "",
                "Peptide offset": 4,
                "Source sequence name": "src1",
                "Gene name": "TP53",
                "Genomic variant": "chr17-7577120-C-T",
            }
        )
    ])
    report = SimpleNamespace(report_df=report_df, input_provenance=None)
    ep = CandidateEpitope(
        sequence="SIINFEKL",
        source_sequence="AAAASIINFEKLAAA",
        offset=4,
        predictions=(
            Prediction(
                kind="immunogenicity",
                predictor_name="calis",
                predictor_version="1.0",
                allele="",
                peptide="SIINFEKL",
                value=None,
                score=0.8,
            ),
        ),
        prediction_id="pid1",
        patient_alleles=(),
    )
    frame = _fresh_report_frame(report, [ep])
    assert len(frame) == 1
    assert frame.iloc[0]["Allele"] == ""
    assert frame.iloc[0]["calis[1.0] immunogenicity score"] == pytest.approx(0.8)


# ---------------------------------------------------------------------------
# #1247: report_declarations ignores NaN/None in origin_descriptor
# ---------------------------------------------------------------------------


def test_report_declarations_ignores_nan_origin_descriptor():
    df = pd.DataFrame([
        {"origin_descriptor": float("nan")},
        {"origin_descriptor": None},
        {"origin_descriptor": "Hsap38.chr1.100"},
    ])
    scope, decls = report_declarations("test.tsv", "lens", frame=df)
    assert scope.reference_assembly == "GRCh38"
    assert decls["origin_descriptor"] == {"Hsap38.": "GRCh38"}
    assert json.dumps(decls)
