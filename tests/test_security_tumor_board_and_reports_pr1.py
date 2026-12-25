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

"""Regression tests for PR 1 security, tumor board hard gates, and report fixes
(#1286, #1287, #1288, #1290, #1293, #1294, #1300)."""

from __future__ import annotations

import io
import json
import re
from dataclasses import dataclass
from types import SimpleNamespace

import pytest
from mhctools.pred import Prediction

from vaxrank.candidate_epitope import CandidateEpitope
from vaxrank.compare import render_comparison_html
from vaxrank.mhc_allele_status import (
    MHCAlleleStatus,
    MHCAlleleStatusBundle,
    apply_mhc_allele_status_to_ranked,
)
from vaxrank.report import JINJA_ENVIRONMENT, TemplateDataCreator, render_report
from vaxrank.report_display import epitope_display, marked_sequence, model_inventory
from vaxrank.tumor_board import (
    OVERRIDES_SCHEMA,
    TumorBoardDecision,
    TumorBoardOverrides,
    TumorBoardPolicy,
    TumorBoardValidationError,
    build_tumor_board_dossier,
    overrides_from_dict,
    validate_and_apply_overrides,
)
from vaxrank.vaccine_peptide import VaccinePeptide


@dataclass(frozen=True)
class _Source:
    short_description: str
    gene_names: tuple[str, ...]
    contig: str = "17"
    original_start: int = 7675088
    original_ref: str = "C"
    original_alt: str = "T"


def _make_vp(
    gene: str,
    seq: str,
    epitopes: list[CandidateEpitope],
    *,
    n_alt_reads: int = 20,
    combined_score_expr: str = "sqrt(max(n_alt_reads, 1)) * target_epitope_score",
) -> VaccinePeptide:
    fragment = SimpleNamespace(
        amino_acids=seq,
        gene_name=gene,
        mutant_amino_acid_start_offset=2,
        mutant_amino_acid_end_offset=3,
        n_alt_reads=n_alt_reads,
        n_ref_reads=10,
        n_overlapping_reads=n_alt_reads + 10,
        n_alt_reads_supporting_protein_sequence=n_alt_reads,
        supporting_reference_transcripts=(),
        proxy_expression_tpm=None,
        proxy_expression_cancer_code="",
    )
    return VaccinePeptide(
        mutant_protein_fragment=fragment,
        epitopes=epitopes,
        combined_score_expr=combined_score_expr,
    )


def test_html_report_and_comparison_escape_xss_while_preserving_markup_and_json():
    """HTML templates autoescape untrusted fields while preserving Markup and dossier JSON (#1286)."""
    xss = '<script>alert("xss")</script>'
    close_script = '</script><img src=x onerror=alert(1)>'

    buf = io.StringIO()
    render_report(
        {
            "patient_info": {"Patient ID": xss, "Notes": close_script},
            "patient_summary": {"Patient ID": xss, "Highlight": marked_sequence("SIINFEKL", [(0, 4)])},
            "args": [("--output-dir", xss)],
            "package_versions": {"vaxrank": "3.160.2"},
            "variants": [],
            "products": [],
            "prediction_models": [],
            "source_directory": [],
            "interactive_review_html": True,
            "tumor_board_dossier": {
                "dossier_sha256": "a" * 64,
                "candidate_count": 1,
                "candidates": [
                    {
                        "candidate_id": close_script,
                        "rank": 1,
                        "gene_name": xss,
                        "amino_acids": "SIINFEKLAAAAAAAAA",
                        "combined_score": 1.0,
                        "default_recommendation": "Accept",
                        "hard_gate_failures": [],
                        "review_flags": [],
                        "transcriptomic_integrity": {"n_rna_alt_reads": 10, "is_dna_only_proxy": False},
                        "construct_and_manufacturability": {"max_7mer_gravy": 0.1},
                    }
                ],
            },
        },
        buf,
        "templates/template.html",
    )
    html = buf.getvalue()
    assert xss not in html
    assert close_script not in html
    assert "&lt;script&gt;alert(&#34;xss&#34;)&lt;/script&gt;" in html
    # Marked sequence Markup still renders real <span> tags without double-escaping.
    assert '<span class="mutant">SIIN</span>FEKL' in html
    # Embedded dossier JSON stays parseable and cannot break out of <script>.
    match = re.search(
        r'<script type="application/json" id="vaxrank-tumor-board-dossier">(.*?)</script>',
        html,
        re.DOTALL,
    )
    assert match is not None
    parsed = json.loads(match.group(1))
    assert parsed["candidates"][0]["candidate_id"] == close_script
    assert parsed["candidates"][0]["gene_name"] == xss

    # Plain-text reports stay unescaped.
    txt_buf = io.StringIO()
    render_report(
        {
            "patient_info": {"Patient ID": "A&B <1>"},
            "args": [],
            "package_versions": {},
            "variants": [],
            "products": [],
            "prediction_models": [],
            "source_directory": [],
        },
        txt_buf,
        "templates/template.txt",
    )
    assert "Patient ID: A&B <1>" in txt_buf.getvalue()

    # Comparison HTML also autoescapes untrusted strings (including un-piped fields like c.change).
    comparison = {
        "run_a": {"label": xss, "ranked_count": 1, "ranking_basis": "score", "path": close_script},
        "run_b": {"label": close_script, "ranked_count": 1, "ranking_basis": "score", "path": xss},
        "policies_differ": False,
        "primary_top_k": 10,
        "policy": {"rank_shift_highlight_threshold": 3},
        "rank_preservation": {
            "comparable": True,
            "shared_target_count": 1,
            "total_unique_targets": 1,
            "only_in_a_count": 0,
            "only_in_b_count": 0,
            "spearman_rho": 1.0,
            "kendall_tau_b": 1.0,
            "top_k": {},
        },
        "gained_in_top_k": [],
        "lost_from_top_k": [],
        "notable_rank_movers": [],
        "shifted_window_targets": [],
        "construct_diffs": {"peptide": {"available": False}, "mrna": {"available": False}},
        "longitudinal_selection": {
            "policy_a": "all",
            "policy_b": "latest",
            "matched_inputs_and_design": True,
            "modalities": {
                "peptide": [{"sequence": "SIINFEKL", "change": xss, "decisions_a": [], "decisions_b": []}]
            },
        },
    }
    comp_html = render_comparison_html(comparison)
    assert xss not in comp_html
    assert close_script not in comp_html
    assert "&lt;script&gt;" in comp_html


@pytest.mark.parametrize(
    "pred_kwargs,allele",
    [
        # IC50-only affinity prediction (score=None, percentile_rank=None)
        (dict(kind="pMHC_affinity", value=50.0, score=None, percentile_rank=None), "HLA-A*02:01"),
        # Weak binder with percentile_rank > 2.0 and positive score
        (dict(kind="pMHC_presentation", value=None, score=0.35, percentile_rank=3.5), "HLA-A*02:01"),
        # Weak binder with percentile_rank > 2.0 and value-only (score=None)
        (
            dict(
                kind="pMHC_presentation",
                value=0.08,
                score=None,
                percentile_rank=3.5,
                measurement_context={"estimate_type": "ml_predicted", "unit": "probability", "transform": "linear"},
            ),
            "HLA-A*02:01",
        ),
        # Class II weak binder (NetMHCIIpan weak-binder range <= 10%, even with high IC50)
        (dict(kind="pMHC_affinity", value=6000.0, score=None, percentile_rank=7.5), "HLA-DRB1*01:01"),
    ],
)
def test_all_restricting_mhc_lost_catches_ic50_only_and_weak_binders(pred_kwargs, allele):
    """Hard MHC-loss gate fires for IC50-only and weak-rank binders on lost alleles (#1287)."""
    seq = "WYRSTVQPMLKIHGFEDCAWQRSTV"
    ep = CandidateEpitope(
        sequence=seq[:9],
        source_sequence=seq,
        offset=0,
        overlaps_mutation=True,
        overlaps_targetable=True,
        occurs_in_reference=False,
        per_allele_scores={allele: 1.5},
        predictions=(
            Prediction(peptide=seq[:9], allele=allele, **pred_kwargs),
            # Clear non-binder on retained allele must not suppress the hard gate.
            Prediction(
                peptide=seq[:9],
                allele="HLA-B*07:02",
                kind="pMHC_affinity",
                value=40000.0,
                percentile_rank=65.0,
                score=0.002,
            ),
        ),
    )
    vp = _make_vp("LOSTGENE", seq, [ep])
    ranked = [(_Source("LOSTGENE_p.A1V", ("LOSTGENE",)), [vp])]
    bundle = MHCAlleleStatusBundle(
        alleles=(
            MHCAlleleStatus(allele=allele, dna_loh=True, dna_copy_number=0.0),
            MHCAlleleStatus(allele="HLA-B*07:02", status="retained"),
        )
    )
    masked_ranked, mhc_audit = apply_mhc_allele_status_to_ranked(ranked, bundle)
    dossier = build_tumor_board_dossier(
        masked_ranked,
        patient_id="PT-1287",
        mhc_alleles=[allele, "HLA-B*07:02"],
        mhc_allele_status=mhc_audit,
    )
    cand = dossier["candidates"][0]
    assert cand["tumor_evolution_and_mhc"]["all_restricting_mhc_lost_or_silenced"] is True
    assert cand["default_recommendation"] == "Reject"
    assert any(g["gate"] == "all_restricting_mhc_lost_or_silenced" for g in cand["hard_gate_failures"])


def test_tumor_board_hard_gates_enforce_override_policy_nan_score_and_secondary_windows():
    """Enforce stricter override policy, NaN target_epitope_score, and secondary windows (#1288)."""
    seq1 = "EVVRHCPHHERCSDSDGLAPPQHLI"
    seq2_self_only = "MNPQRSTVWYACDEFGHIKLMNPQR"

    # 1. Stricter policy supplied to validate_and_apply_overrides cannot be bypassed
    ep_weak = CandidateEpitope(
        sequence=seq1[:9],
        source_sequence=seq1,
        offset=0,
        overlaps_mutation=True,
        overlaps_targetable=True,
        occurs_in_reference=False,
        per_allele_scores={"HLA-B*07:02": 0.4},
        predictions=(
            Prediction(
                peptide=seq1[:9],
                allele="HLA-B*07:02",
                kind="pMHC_affinity",
                value=150.0,
                percentile_rank=0.8,
                score=0.4,
            ),
        ),
    )
    vp_weak = _make_vp("TP53", seq1, [ep_weak])
    ranked = [(_Source("TP53_p.R175H", ("TP53",)), [vp_weak])]

    loose_dossier = build_tumor_board_dossier(
        ranked,
        patient_id="PT-POLICY",
        mhc_alleles=["HLA-B*07:02"],
        policy=TumorBoardPolicy(min_retained_mhc_score=0.0),
    )
    assert loose_dossier["candidates"][0]["hard_gate_failures"] == []

    accept_overrides = TumorBoardOverrides(
        dossier_sha256=loose_dossier["dossier_sha256"],
        reviewer_id="clinician-1",
        decisions=(
            TumorBoardDecision(
                candidate_id="TP53_p.R175H",
                decision="Accept",
                cited_evidence_keys=("immunogenicity_and_geometry.target_epitope_count",),
                rationale="Trying to accept below stricter policy score floor.",
            ),
        ),
    )
    strict_policy = TumorBoardPolicy(min_retained_mhc_score=1.0)
    with pytest.raises(TumorBoardValidationError, match="below_min_retained_mhc_score"):
        validate_and_apply_overrides(ranked, loose_dossier, accept_overrides, policy=strict_policy)

    # Omitting the candidate under stricter policy auto-rejects it.
    empty_overrides = TumorBoardOverrides(
        dossier_sha256=loose_dossier["dossier_sha256"],
        reviewer_id="clinician-1",
        decisions=(),
    )
    filtered, audit = validate_and_apply_overrides(
        ranked, loose_dossier, empty_overrides, policy=strict_policy
    )
    assert filtered == []
    assert audit["auto_rejected_hard_gate_ids"] == ["TP53_p.R175H"]

    # 2. NaN target_epitope_score must trigger below_min_retained_mhc_score
    ep_nan = CandidateEpitope(
        sequence=seq1[:9],
        source_sequence=seq1,
        offset=0,
        overlaps_mutation=True,
        overlaps_targetable=True,
        occurs_in_reference=False,
        per_allele_scores={"HLA-B*07:02": float("nan")},
        predictions=(
            Prediction(
                peptide=seq1[:9],
                allele="HLA-B*07:02",
                kind="pMHC_affinity",
                value=50.0,
                percentile_rank=0.4,
                score=0.8,
            ),
        ),
    )
    vp_nan = _make_vp("NANSCORE", seq1, [ep_nan])
    nan_dossier = build_tumor_board_dossier(
        [(_Source("NANSCORE_p.G1D", ("NANSCORE",)), [vp_nan])],
        patient_id="PT-NAN",
        mhc_alleles=["HLA-B*07:02"],
        policy=TumorBoardPolicy(min_retained_mhc_score=0.1),
    )
    nan_cand = nan_dossier["candidates"][0]
    assert nan_cand["default_recommendation"] == "Reject"
    assert any(g["gate"] == "below_min_retained_mhc_score" for g in nan_cand["hard_gate_failures"])

    # 3. Secondary windows failing hard gates are flagged in dossier and stripped on apply
    ep_self_only = CandidateEpitope(
        sequence=seq2_self_only[:9],
        source_sequence=seq2_self_only,
        offset=0,
        overlaps_mutation=False,
        overlaps_targetable=False,
        occurs_in_reference=True,
        per_allele_scores={"HLA-B*07:02": 2.0},
        predictions=(
            Prediction(
                peptide=seq2_self_only[:9],
                allele="HLA-B*07:02",
                kind="pMHC_affinity",
                value=30.0,
                percentile_rank=0.3,
                score=2.0,
            ),
        ),
    )
    vp_bad_secondary = _make_vp("TP53", seq2_self_only, [ep_self_only])
    multi_win_ranked = [(_Source("TP53_p.R175H", ("TP53",)), [vp_weak, vp_bad_secondary])]
    multi_dossier = build_tumor_board_dossier(
        multi_win_ranked,
        patient_id="PT-MULTIWIN",
        mhc_alleles=["HLA-B*07:02"],
    )
    sec_failures = multi_dossier["candidates"][0]["secondary_window_hard_gate_failures"]
    assert len(sec_failures) == 1
    assert sec_failures[0]["window_index"] == 1
    assert sec_failures[0]["hard_gate_failures"][0]["gate"] == "exact_unsafe_self_only"

    multi_overrides = TumorBoardOverrides(
        dossier_sha256=multi_dossier["dossier_sha256"],
        reviewer_id="clinician-1",
        decisions=(),
    )
    kept_multi, multi_audit = validate_and_apply_overrides(
        multi_win_ranked, multi_dossier, multi_overrides
    )
    assert len(kept_multi) == 1
    assert [vp.amino_acids for vp in kept_multi[0][1]] == [seq1]
    assert len(multi_audit["filtered_secondary_windows"]) == 1
    assert multi_audit["filtered_secondary_windows"][0]["amino_acids"] == seq2_self_only


def test_clonality_caveats_render_in_html_and_ascii_reports():
    """Clonality row caveats render in both HTML and ASCII templates (#1290)."""
    clonality_summary = {
        "mode": "annotate",
        "precedence_rule": "direct_dna_ccf",
        "direct_dna_provenance": None,
        "issues": [],
        "rows": [
            {
                "antigen_id": "TP53_p.R175H",
                "status": "uncertain",
                "effective_clonality": 0.45,
                "ci_lower": 0.10,
                "ci_upper": 0.85,
                "source": "direct_dna",
                "alt_reads": 8,
                "depth": 40,
                "purity": "0.50 (facets)",
                "cn_segment": "",
                "specimen": "T1",
                "precedence": "direct_dna_ccf",
                "caveats": ["low_depth_ci", "diploid_fallback"],
            }
        ],
    }
    base_data = {
        "patient_info": {"Patient ID": "PT-CLON"},
        "clonality_summary": clonality_summary,
        "args": [],
        "package_versions": {},
        "variants": [],
        "products": [],
        "prediction_models": [],
        "source_directory": [],
    }
    html_buf = io.StringIO()
    render_report(base_data, html_buf, "templates/template.html")
    assert "caveats: low_depth_ci, diploid_fallback" in html_buf.getvalue()

    txt_buf = io.StringIO()
    render_report(base_data, txt_buf, "templates/template.txt")
    assert "caveats=low_depth_ci, diploid_fallback" in txt_buf.getvalue()


def test_epitope_data_handles_none_presentation_and_processing_scores():
    """TemplateDataCreator.epitope_data handles Prediction(score=None) cleanly (#1293)."""
    pred_aff = Prediction(
        peptide="SIINFEKL",
        allele="HLA-A*02:01",
        kind="pMHC_affinity",
        predictor_name="mhcflurry",
        predictor_version="2.1.1",
        value=40.0,
        score=0.9,
        percentile_rank=0.5,
    )
    pred_pres_none = Prediction(
        peptide="SIINFEKL",
        allele="HLA-A*02:01",
        kind="pMHC_presentation",
        predictor_name="mhcflurry",
        predictor_version="2.1.1",
        value=0.08,
        score=None,
        percentile_rank=0.6,
        measurement_context={"estimate_type": "ml_predicted", "unit": "probability", "transform": "linear"},
    )
    pred_proc_none = Prediction(
        peptide="SIINFEKL",
        allele="",
        kind="antigen_processing",
        predictor_name="mhcflurry",
        predictor_version="2.1.1",
        value=0.7,
        score=None,
        percentile_rank=None,
        measurement_context={"estimate_type": "ml_predicted", "unit": "probability", "transform": "linear"},
    )
    ep = CandidateEpitope(
        sequence="SIINFEKL",
        source_sequence="AAAASIINFEKLAAA",
        offset=4,
        overlaps_mutation=True,
        overlaps_targetable=True,
        occurs_in_reference=False,
        per_allele_scores={"HLA-A*02:01": 0.9},
        predictions=(pred_aff, pred_pres_none, pred_proc_none),
    )
    creator = TemplateDataCreator(
        ranked_variants_with_vaccine_peptides=[],
        patient_info=SimpleNamespace(to_dict=lambda: {}, mhc_alleles=["HLA-A*02:01"]),
        final_review="",
        reviewers="",
        input_json_file="",
        args_for_report={"manufacturability": False, "wt_epitopes": False},
    )
    row = creator.epitope_data(
        ep,
        pred_aff,
        include_additional_prediction_axes=True,
    )
    assert row["Presentation score"] == "—"
    assert row["Presentation %ile"] == "0.600"
    assert row["Integrated processing score"] == "—"


def test_report_display_handles_none_predictor_name_and_version():
    """epitope_display and model_inventory tolerate None predictor_name/predictor_version (#1294)."""
    pred_missing_meta = Prediction(
        peptide="SIINFEKL",
        allele="HLA-A*02:01",
        kind="pMHC_affinity",
        predictor_name=None,
        predictor_version=None,
        value=50.0,
        score=0.8,
        percentile_rank=0.4,
    )
    pred_named = Prediction(
        peptide="SIINFEKL",
        allele="HLA-B*07:02",
        kind="pMHC_affinity",
        predictor_name="netmhcpan",
        predictor_version="4.1",
        value=80.0,
        score=0.7,
        percentile_rank=0.8,
    )
    ep = CandidateEpitope(
        sequence="SIINFEKL",
        source_sequence="AAAASIINFEKLAAA",
        offset=4,
        overlaps_mutation=True,
        overlaps_targetable=True,
        occurs_in_reference=False,
        per_allele_scores={"HLA-A*02:01": 0.8},
        predictions=(pred_missing_meta, pred_named),
    )
    vp = _make_vp("TP53", "AAAASIINFEKLAAA", [ep])

    disp = epitope_display(ep, vp.antigen, {"Sequence": "SIINFEKL"}, pred_missing_meta)
    assert disp["presentation_label"] == "Presentation"

    inv = model_inventory([(_Source("TP53_p.R175H", ("TP53",)), [vp])], {}, False)
    assert any(r["name"] == "Unnamed predictor" and r["version"] == "" for r in inv)
    assert any(r["name"] == "netmhcpan" and r["version"] == "4.1" for r in inv)


@pytest.mark.parametrize(
    "payload",
    [
        ["not", "a", "dict"],
        {"schema": OVERRIDES_SCHEMA, "reviewer_id": "r1", "decisions": ["not-a-dict"]},
        {
            "schema": OVERRIDES_SCHEMA,
            "reviewer_id": "r1",
            "decisions": [
                {
                    "candidate_id": "C1",
                    "decision": "Accept",
                    "cited_evidence_keys": 123,
                }
            ],
        },
        {
            "schema": OVERRIDES_SCHEMA,
            "reviewer_id": "r1",
            "decisions": [
                {
                    "candidate_id": "C1",
                    "decision": "Accept",
                    "cited_evidence_keys": "genomic_telemetry.normal_alt_vaf",
                }
            ],
        },
        {"schema": 123, "reviewer_id": "r1", "decisions": []},
        {"schema": OVERRIDES_SCHEMA, "reviewer_id": 999, "decisions": []},
    ],
)
def test_overrides_from_dict_raises_validation_error_on_malformed_json(payload):
    """overrides_from_dict raises TumorBoardValidationError on malformed inputs (#1300)."""
    with pytest.raises(TumorBoardValidationError):
        overrides_from_dict(payload)


def test_jinja_environment_enables_html_autoescape():
    """JINJA_ENVIRONMENT autoescapes HTML templates and leaves text templates unescaped (#1286)."""
    assert callable(JINJA_ENVIRONMENT.autoescape)
    assert JINJA_ENVIRONMENT.autoescape("templates/template.html") is True
    assert JINJA_ENVIRONMENT.autoescape("templates/template.txt") is False
