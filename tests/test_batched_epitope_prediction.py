"""Tests for batched MHC prediction across variants (#1055)."""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any

import isovar
import pytest
import varcode
from mhctools import BindingPrediction, BindingPredictionCollection, RandomBindingPredictor
from mhctools.base_predictor import BasePredictor
from topiary import TopiaryPredictor

from vaxrank import (
    EpitopeConfig,
    EpitopePredictionRequest,
    predict_epitopes,
    predict_epitopes_batch,
)
from vaxrank.core_logic import (
    create_vaccine_peptides_dict,
    vaccine_peptides_for_variant,
)
from vaxrank.mutant_protein_fragment import MutantProteinFragment
from vaxrank.vaccine_antigen import (
    AminoAcidInterval,
    TargetableMask,
    TumorSpecificityAttestation,
    VaccineAntigen,
)

DATA_DIR = Path(__file__).resolve().parent / "data"


class DeterministicTestPredictor(BasePredictor):
    """Order-invariant deterministic MHC predictor (mirrors NetMHCpan/MHCflurry semantics)."""

    def __init__(self, alleles, default_peptide_lengths=(8, 9)):
        super().__init__(
            alleles=alleles,
            default_peptide_lengths=list(default_peptide_lengths),
        )

    def predict_peptides(self, peptides):
        results = []
        for peptide in peptides:
            for allele in self.alleles:
                digest = int(
                    hashlib.sha256(f"{allele}:{peptide}".encode("utf-8")).hexdigest()[:8],
                    16,
                )
                ic50 = 10.0 + (digest % 8000)
                rank = round((digest % 1000) / 100.0, 2)
                results.append(
                    BindingPrediction(
                        allele=allele,
                        peptide=peptide,
                        score=max(0.0, 1.0 - ic50 / 50000.0),
                        affinity=ic50,
                        percentile_rank=rank,
                        prediction_method_name="deterministic_test",
                    )
                )
        return BindingPredictionCollection(results)


class CountingTopiaryPredictor(TopiaryPredictor):
    """Real TopiaryPredictor subclass that records batch call counts and sizes."""

    def __init__(self, models):
        super().__init__(models=models)
        self.named_sequence_calls: list[dict[str, str]] = []
        self.named_peptide_calls: list[dict[str, str]] = []

    def predict_from_named_sequences(self, name_to_sequence_dict, *args, **kwargs):
        self.named_sequence_calls.append(dict(name_to_sequence_dict))
        return super().predict_from_named_sequences(
            name_to_sequence_dict, *args, **kwargs
        )

    def predict_from_named_peptides(self, name_to_peptide_dict, *args, **kwargs):
        self.named_peptide_calls.append(dict(name_to_peptide_dict))
        return super().predict_from_named_peptides(
            name_to_peptide_dict, *args, **kwargs
        )


def _somatic_attestation() -> TumorSpecificityAttestation:
    return TumorSpecificityAttestation(
        status="admitted",
        evidence_kind="somatic_variant",
        evidence_source="test",
        patient_specific=True,
        rationale_code="somatic_mutation",
    )


def _snapshot_epitope(ep) -> dict[str, Any]:
    return {
        "sequence": ep.sequence,
        "offset": ep.offset,
        "source_sequence": ep.source_sequence,
        "overlaps_mutation": ep.overlaps_mutation,
        "occurs_in_reference": ep.occurs_in_reference,
        "occurs_in_non_CTA_reference": ep.occurs_in_non_CTA_reference,
        "per_allele_scores": dict(ep.per_allele_scores),
        "mutant_preds": sorted(
            (p.allele, p.kind, p.peptide, p.value, p.score, p.percentile_rank)
            for p in ep.predictions_flat()
        ),
        "wt_preds": sorted(
            (p.allele, p.kind, p.peptide, p.value, p.score, p.percentile_rank)
            for p in (ep.wt.predictions_flat() if ep.wt is not None else ())
        ),
    }


def _snapshot_vaccine_peptides(vps) -> list[dict[str, Any]]:
    return [
        {
            "amino_acids": vp.mutant_protein_fragment.amino_acids,
            "combined_score": round(vp.combined_score, 12),
            "target_epitope_score": round(vp.target_epitope_score, 12),
            "expression_score": round(float(vp.expression_score), 12),
            "epitopes": [_snapshot_epitope(ep) for ep in vp.epitopes],
        }
        for vp in vps
    ]


def test_create_vaccine_peptides_dict_batches_mutant_and_wt_calls_with_exact_parity():
    """Real B16-F10 cohort: batched prediction uses 1 mutant + 1 WT call with exact parity."""
    vcf_path = DATA_DIR / "b16.f10" / "b16.vcf"
    bam_path = DATA_DIR / "b16.f10" / "b16.combined.bam"
    variants = varcode.load_vcf(str(vcf_path))
    isovar_results = list(
        isovar.run_isovar(
            variants=variants,
            alignment_file=str(bam_path),
        )
    )
    passing = [r for r in isovar_results if r.passes_all_filters]
    assert len(passing) >= 2

    alleles = ["H2-Kb", "H2-Db"]
    batched_predictor = CountingTopiaryPredictor(
        models=[DeterministicTestPredictor(alleles=alleles, default_peptide_lengths=[8, 9])]
    )
    serial_predictor = CountingTopiaryPredictor(
        models=[DeterministicTestPredictor(alleles=alleles, default_peptide_lengths=[8, 9])]
    )

    batched_dict = create_vaccine_peptides_dict(
        isovar_results=isovar_results,
        mhc_predictor=batched_predictor,
        vaccine_peptide_length=25,
    )

    serial_dict = {}
    for res in isovar_results:
        vps = vaccine_peptides_for_variant(
            isovar_result=res,
            mhc_predictor=serial_predictor,
            vaccine_peptide_length=25,
        )
        if vps and any(vp.contains_target_epitopes() for vp in vps):
            serial_dict[res.variant] = vps

    # Batched path executes 1 mutant call and 1 WT call total, vs >=2 each serially.
    assert len(batched_predictor.named_sequence_calls) == 1
    assert len(batched_predictor.named_sequence_calls[0]) == len(passing)
    assert len(batched_predictor.named_peptide_calls) == 1
    assert len(serial_predictor.named_sequence_calls) == len(passing)
    assert len(serial_predictor.named_peptide_calls) >= 2

    # Exact parity on selected variants, windows, scores, and WT comparators.
    assert set(batched_dict.keys()) == set(serial_dict.keys())
    assert len(batched_dict) >= 2
    for variant in serial_dict:
        assert _snapshot_vaccine_peptides(batched_dict[variant]) == _snapshot_vaccine_peptides(
            serial_dict[variant]
        )


def test_predict_epitopes_batch_deduplicates_sequences_and_preserves_distinct_source_names():
    """Duplicate amino-acid sequences are predicted once while retaining each antigen's identity."""
    seq = "MKLSTVAAALLVLLGCQAKSIINFEKLAA"
    antigen_a = VaccineAntigen(
        kind="mutation",
        amino_acids=seq,
        targetable_mask=TargetableMask(
            intervals=(AminoAcidInterval(start=19, end=27),),
        ),
        source_identifier="GENE_A:p.A20S",
        gene_name="GENE_A",
        tumor_specificity=_somatic_attestation(),
    )
    antigen_b = VaccineAntigen(
        kind="mutation",
        amino_acids=seq,
        targetable_mask=TargetableMask(
            intervals=(AminoAcidInterval(start=19, end=27),),
        ),
        source_identifier="GENE_B:p.A20S",
        gene_name="GENE_B",
        tumor_specificity=_somatic_attestation(),
    )

    predictor = CountingTopiaryPredictor(
        models=[DeterministicTestPredictor(alleles=["HLA-A*02:01"], default_peptide_lengths=[9])]
    )
    batch_out = predict_epitopes_batch(
        mhc_predictor=predictor,
        requests=[
            EpitopePredictionRequest(antigen=antigen_a),
            EpitopePredictionRequest(antigen=antigen_b),
        ],
    )
    assert len(predictor.named_sequence_calls) == 1
    assert len(predictor.named_sequence_calls[0]) == 1

    single_a = predict_epitopes(mhc_predictor=predictor, antigen=antigen_a)
    single_b = predict_epitopes(mhc_predictor=predictor, antigen=antigen_b)
    assert [_snapshot_epitope(e) for e in batch_out[0]] == [_snapshot_epitope(e) for e in single_a]
    assert [_snapshot_epitope(e) for e in batch_out[1]] == [_snapshot_epitope(e) for e in single_b]


def test_predict_epitopes_batch_isolates_failing_antigen_on_batch_error():
    """If the batched mutant call fails, per-antigen isolation still returns healthy antigens."""
    good_seq = "MKLSTVAAALLVLLGCQAKSIINFEKLAA"
    bad_seq = "ACDEFGHIKLMNPQRSTVWYACDE"

    class FailingBatchPredictor(TopiaryPredictor):
        def __init__(self):
            super().__init__(
                models=[
                    DeterministicTestPredictor(alleles=["HLA-A*02:01"], default_peptide_lengths=[9])
                ]
            )
            self.calls = 0

        def predict_from_named_sequences(self, name_to_sequence_dict, *args, **kwargs):
            self.calls += 1
            if any(seq == bad_seq for seq in name_to_sequence_dict.values()):
                raise RuntimeError("synthetic predictor failure on bad sequence")
            return super().predict_from_named_sequences(
                name_to_sequence_dict, *args, **kwargs
            )

    good_antigen = VaccineAntigen(
        kind="mutation",
        amino_acids=good_seq,
        targetable_mask=TargetableMask(
            intervals=(AminoAcidInterval(start=10, end=11),),
        ),
        source_identifier="GOOD",
        gene_name="GOOD",
        tumor_specificity=_somatic_attestation(),
    )
    bad_antigen = VaccineAntigen(
        kind="mutation",
        amino_acids=bad_seq,
        targetable_mask=TargetableMask(
            intervals=(AminoAcidInterval(start=5, end=6),),
        ),
        source_identifier="BAD",
        gene_name="BAD",
        tumor_specificity=_somatic_attestation(),
    )

    predictor = FailingBatchPredictor()
    good_out, bad_out = predict_epitopes_batch(
        mhc_predictor=predictor,
        requests=[
            EpitopePredictionRequest(antigen=good_antigen),
            EpitopePredictionRequest(antigen=bad_antigen),
        ],
    )
    assert len(good_out) > 0
    assert bad_out == []
    # 1 failed batch call + 2 isolated calls
    assert predictor.calls == 3


def test_predict_epitopes_batch_isolates_wt_batch_failure():
    """If the batched WT call fails, per-antigen WT fallback preserves healthy WT comparators."""
    vcf_path = DATA_DIR / "b16.f10" / "b16.vcf"
    bam_path = DATA_DIR / "b16.f10" / "b16.combined.bam"
    variants = varcode.load_vcf(str(vcf_path))
    isovar_results = [
        r
        for r in isovar.run_isovar(variants=variants, alignment_file=str(bam_path))
        if r.passes_all_filters
    ]
    frags = [
        frag
        for r in isovar_results
        if (frag := MutantProteinFragment.from_isovar_result(r)) is not None
    ]
    # Pick two fragments that actually carry position-aligned WT 9-mers
    # (skipping frameshifts such as Klf6 rescued in isovar>=2.39.3).
    wt_frags = [
        frag
        for frag in frags
        if any(
            frag.wildtype_peptide_at(off, 9) is not None
            for off in range(max(0, len(frag.amino_acids) - 8))
        )
    ]
    assert len(wt_frags) >= 2
    frag_ok, frag_fail = wt_frags[0], wt_frags[1]
    fail_wt_peptides = {
        wt
        for off in range(len(frag_fail.amino_acids) - 8)
        if (wt := frag_fail.wildtype_peptide_at(off, 9)) is not None
    }
    assert fail_wt_peptides

    class FailingWtPredictor(TopiaryPredictor):
        def __init__(self):
            super().__init__(
                models=[
                    DeterministicTestPredictor(
                        alleles=["H2-Kb", "H2-Db"], default_peptide_lengths=[9]
                    )
                ]
            )
            self.wt_calls = 0

        def predict_from_named_peptides(self, name_to_peptide_dict, *args, **kwargs):
            self.wt_calls += 1
            if any(pep in fail_wt_peptides for pep in name_to_peptide_dict.values()):
                raise RuntimeError("synthetic WT failure")
            return super().predict_from_named_peptides(
                name_to_peptide_dict, *args, **kwargs
            )

    predictor = FailingWtPredictor()
    ok_eps, fail_eps = predict_epitopes_batch(
        mhc_predictor=predictor,
        requests=[
            EpitopePredictionRequest(protein_fragment=frag_ok, genome=frag_ok.variant.genome),
            EpitopePredictionRequest(protein_fragment=frag_fail, genome=frag_fail.variant.genome),
        ],
        epitope_config=EpitopeConfig(
            binding_affinity_cutoff=50000.0,
            min_epitope_score=0.0,
        ),
    )
    assert any(ep.wt is not None for ep in ok_eps if ep.overlaps_mutation)
    assert len(fail_eps) > 0
    assert all(ep.wt is None for ep in fail_eps if ep.overlaps_mutation)
    # 1 failed batch WT call + 2 isolated WT calls
    assert predictor.wt_calls == 3


def test_predict_epitopes_batch_reraises_when_ms_evidence_configured():
    """Fail-loud MS evidence contract is preserved on batched predictor failure."""

    class AlwaysFailPredictor(TopiaryPredictor):
        def __init__(self):
            super().__init__(
                models=[
                    RandomBindingPredictor(alleles=["HLA-A*02:01"], default_peptide_lengths=[9])
                ]
            )

        def predict_from_named_sequences(self, name_to_sequence_dict, *args, **kwargs):
            raise RuntimeError("predictor crashed")

    seq = "MKLSTVAAALLVLLGCQAKSIINFEKLAA"
    antigen = VaccineAntigen(
        kind="mutation",
        amino_acids=seq,
        targetable_mask=TargetableMask(
            intervals=(AminoAcidInterval(start=10, end=11),),
        ),
        source_identifier="MS_TEST",
        gene_name="MS_TEST",
        tumor_specificity=_somatic_attestation(),
    )
    with pytest.raises(RuntimeError, match="predictor crashed"):
        predict_epitopes_batch(
            mhc_predictor=AlwaysFailPredictor(),
            requests=[
                EpitopePredictionRequest(antigen=antigen),
                EpitopePredictionRequest(antigen=antigen),
            ],
            epitope_config=EpitopeConfig(ms_evidence={}),
        )


def test_long_antigen_windowed_prediction_preserves_targetable_epitopes_and_offsets():
    """Regression for #1331: long SV/fusion antigens slice WT flanks outside targetable_mask cleanly."""
    from vaxrank.epitope_logic import prediction_window_for_antigen

    aa_unit = "ACDEFGHIKLMNPQRSTVWY"
    sv_seq = aa_unit * 50  # 1,000 aa, targetable only in last 24 aa [950, 974)
    sv_antigen = VaccineAntigen(
        kind="SV",
        amino_acids=sv_seq,
        targetable_mask=TargetableMask((AminoAcidInterval(950, 974),)),
        source_identifier="DEL(22:33363263-33442412)",
        gene_name="LARGE1",
        tumor_specificity=_somatic_attestation(),
    )
    fusion_seq = aa_unit * 60  # 1,200 aa, zero-width fusion junction at 599
    fusion_antigen = VaccineAntigen.from_fusion_sequence(
        amino_acids=fusion_seq,
        junction_offset=599,
        tumor_specificity=_somatic_attestation(),
        gene_name="APC--HEATR5B",
        source_identifier="fusion:APC--HEATR5B",
    )
    cta_antigen = VaccineAntigen(
        kind="CTA",
        amino_acids=sv_seq,
        targetable_mask=TargetableMask((AminoAcidInterval(0, len(sv_seq)),)),
        source_identifier="PRAME",
        gene_name="PRAME",
        tumor_specificity=_somatic_attestation(),
    )

    assert prediction_window_for_antigen(sv_antigen) == (905, 1000)
    assert prediction_window_for_antigen(fusion_antigen) == (554, 644)
    assert prediction_window_for_antigen(cta_antigen) is None

    seen_seq_lens: list[int] = []

    class RecordingPredictor(TopiaryPredictor):
        def predict_from_fragments(self, fragments, *args, **kwargs):
            seen_seq_lens.extend(len(f.sequence) for f in fragments)
            return super().predict_from_fragments(fragments, *args, **kwargs)

    model = DeterministicTestPredictor(alleles=["HLA-A*02:01"], default_peptide_lengths=(8, 9))
    pred = RecordingPredictor(models=[model])
    cfg = EpitopeConfig(min_epitope_score=0.0)

    sv_eps, fusion_eps = predict_epitopes_batch(
        mhc_predictor=pred,
        requests=[
            EpitopePredictionRequest(antigen=sv_antigen),
            EpitopePredictionRequest(antigen=fusion_antigen),
        ],
        epitope_config=cfg,
    )
    assert seen_seq_lens == [95, 90]
    assert sv_eps and fusion_eps
    for ep in sv_eps:
        assert ep.source_sequence == sv_seq
        assert sv_seq[ep.offset : ep.offset + len(ep.sequence)] == ep.sequence
    for ep in fusion_eps:
        assert ep.source_sequence == fusion_seq
        assert fusion_seq[ep.offset : ep.offset + len(ep.sequence)] == ep.sequence

    sv_target = {(e.sequence, e.offset, e.per_allele_scores["HLA-A*02:01"]) for e in sv_eps if e.overlaps_targetable}
    fus_target = {(e.sequence, e.offset, e.per_allele_scores["HLA-A*02:01"]) for e in fusion_eps if e.overlaps_targetable}
    assert sv_target
    assert fus_target
    assert all(off < 599 < off + len(seq) for seq, off, _ in fus_target)

    # Single-antigen predict_epitopes matches batched targetable epitopes bit-for-bit.
    sv_single = predict_epitopes(mhc_predictor=pred, antigen=sv_antigen, epitope_config=cfg)
    assert {
        (e.sequence, e.offset, e.per_allele_scores["HLA-A*02:01"])
        for e in sv_single
        if e.overlaps_targetable
    } == sv_target
