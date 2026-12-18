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

"""Regression tests for DNA-only CLI mode (#907), compact dna_effect_selection (#908),
and OncoRef whole-gene cohort proxy expression (including 5' upstream gene selection
for complex / structural variants).
"""

import math
from types import SimpleNamespace

import pytest
import varcode
from mhctools import RandomBindingPredictor
from vaxrank.epitope_config import EpitopeConfig

from vaxrank.cli import entry_point
from vaxrank.cli.arg_parser import parse_vaxrank_args
from vaxrank.cli.vaccine_config_args import vaccine_config_from_args
from vaxrank.core_logic import vaccine_peptides_for_variant
from vaxrank.mutant_protein_fragment import MutantProteinFragment
from vaxrank.native_serialization import from_native_json, to_native_json
from vaxrank.proxy_expression import (
    OncoRefProxyExpressionLookup,
    resolve_proxy_expression_gene,
    validate_human_host_for_proxy_expression,
)
from vaxrank.report import TemplateDataCreator
from vaxrank.vaccine_config import (
    PROXY_EXPRESSION_COMBINED_SCORE_EXPR,
    SOURCE_AGNOSTIC_COMBINED_SCORE_EXPR,
    VaccineConfig,
)


def _walk_keys(obj):
    if isinstance(obj, dict):
        for key, value in obj.items():
            yield key, value
            yield from _walk_keys(value)
    elif isinstance(obj, list):
        for item in obj:
            yield from _walk_keys(item)


# ---------------------------------------------------------------------------
# #908: Compact dna_effect_selection (no per-base genomic_positions bloat)
# ---------------------------------------------------------------------------

def test_dna_effect_selection_compacts_genomic_positions(human_genome_grch37):
    variant = varcode.Variant("7", 140453136, "A", "T", human_genome_grch37)  # BRAF V600E
    # Pass explicit effects (mirroring vaccine_peptides_for_variant) so
    # annotated_effect is also populated and validated through to_native_json.
    fragment = MutantProteinFragment.from_variant_dna(
        variant,
        protein_sequence_length=35,
        effects=[variant.effects().top_priority_effect()],
    )
    assert fragment is not None
    selection = fragment.dna_effect_selection
    assert selection is not None

    keys = {k for k, _ in _walk_keys(selection)}
    assert "genomic_positions" not in keys

    native_payload = to_native_json(fragment)
    assert '"genomic_positions"' not in native_payload

    # Exact deterministic round-trip matching still works after both JSON codecs
    for restored in (
        MutantProteinFragment.from_json(fragment.to_json()),
        from_native_json(native_payload, MutantProteinFragment),
    ):
        assert restored.dna_effect_selection == selection
        eff = restored.predicted_effect()
        assert eff is not None
        assert eff.short_description == "p.V600E"

    # Splice outcomes under default varcode.dna AND direct predict_transcript_model_effect
    # both use Varcode paired candidate_provenance with compact signed
    # coordinate runs (genomic_position_runs) rather than per-base arrays (#1006).
    splice_variant = varcode.Variant("7", 117171168, "G", "T", human_genome_grch37)
    splice_fragment = MutantProteinFragment.from_variant_dna(
        splice_variant,
        protein_sequence_length=35,
        effects=[splice_variant.effects().top_priority_effect()],
    )
    assert splice_fragment is not None
    splice_keys = {k for k, _ in _walk_keys(splice_fragment.dna_effect_selection)}
    assert "genomic_positions" not in splice_keys
    assert "genomic_position_runs" in splice_keys
    assert "exon_runs" in splice_keys
    splice_native = to_native_json(splice_fragment)
    assert '"genomic_positions"' not in splice_native
    assert '"genomic_position_runs"' in splice_native
    # Native JSON round-trip remains compact and preserves exact effect matching.
    assert len(splice_native) < 600_000
    assert from_native_json(splice_native, MutantProteinFragment).predicted_effect() is not None

    braf_tx = variant.effects().top_priority_effect().transcript
    tm_fragment = MutantProteinFragment.from_variant_dna(
        variant,
        protein_sequence_length=35,
        effects=[varcode.predict_transcript_model_effect([variant], braf_tx)],
    )
    assert tm_fragment is not None
    tm_path = tm_fragment.dna_effect_selection["candidate_path"]
    assert tm_path and "outcomes" in tm_path[-1]
    assert tm_path[-1]["outcomes"][0]["baseline"]["protein_sequence"]
    assert tm_path[-1]["outcomes"][0]["mutant"]["protein_sequence"]
    tm_keys = {k for k, _ in _walk_keys(tm_fragment.dna_effect_selection)}
    assert "genomic_positions" not in tm_keys
    assert "genomic_position_runs" in tm_keys
    assert "exon_runs" in tm_keys
    tm_native = to_native_json(tm_fragment)
    assert '"genomic_positions"' not in tm_native
    assert '"genomic_position_runs"' in tm_native

    # Long transcript (TTN, >100 kb cDNA) stays compact under predict_transcript_model_effect
    # without per-base genomic_positions bloat (#908, #1006).
    ttn_tx = human_genome_grch37.transcript_by_id("ENST00000589042")
    ttn_cds_start = ttn_tx.start_codon_positions[0]
    ttn_ref = ttn_tx.sequence[min(ttn_tx.start_codon_spliced_offsets)]
    # Pick a missense substitution inside TTN coding exon on minus strand
    ttn_exon = ttn_tx.exons[1]
    ttn_pos = (ttn_exon.start + ttn_exon.end) // 2
    from varcode import Variant as VarcodeVariant
    # Find a coding substitution near the middle of exon 2
    ttn_variant = None
    for alt in ("A", "C", "G", "T"):
        for ref_base in ("A", "C", "G", "T"):
            if alt == ref_base:
                continue
            cand = VarcodeVariant(ttn_tx.contig, ttn_pos, ref_base, alt, human_genome_grch37)
            try:
                eff = cand.effect_on_transcript(ttn_tx)
            except Exception:
                continue
            if getattr(eff, "modifies_protein_sequence", False) and getattr(eff, "mutant_protein_sequence", None):
                ttn_variant = cand
                break
        if ttn_variant is not None:
            break
    assert ttn_variant is not None, f"Could not construct TTN coding variant near {ttn_cds_start}/{ttn_ref}"
    ttn_eff = varcode.predict_transcript_model_effect([ttn_variant], ttn_tx)
    ttn_fragment = MutantProteinFragment.from_variant_dna(
        ttn_variant,
        protein_sequence_length=35,
        effects=[ttn_eff],
    )
    assert ttn_fragment is not None
    ttn_keys = {k for k, _ in _walk_keys(ttn_fragment.dna_effect_selection)}
    assert "genomic_positions" not in ttn_keys
    assert "genomic_position_runs" in ttn_keys
    ttn_native = to_native_json(ttn_fragment)
    assert '"genomic_positions"' not in ttn_native
    assert '"genomic_position_runs"' in ttn_native
    # Compare compact candidate_provenance against explicit per-base genomic_positions
    # export to verify signed runs eliminate the multi-MB coordinate bloat on TTN.
    import json
    from varcode import candidate_provenance, iter_candidate_paths
    ttn_candidate = next(path[-1] for _, path in iter_candidate_paths(ttn_eff) if path)
    compact_prov = json.dumps(candidate_provenance(ttn_candidate))
    expanded_prov = json.dumps(
        candidate_provenance(ttn_candidate, include_genomic_positions=True)
    )
    assert len(compact_prov) * 3 < len(expanded_prov)
    restored_ttn = from_native_json(ttn_native, MutantProteinFragment)
    assert restored_ttn.dna_effect_selection == ttn_fragment.dna_effect_selection
    assert restored_ttn.predicted_effect() is not None


# ---------------------------------------------------------------------------
# #907: DNA-only CLI without --bam + clean default combined_score_expr
# ---------------------------------------------------------------------------

def test_dna_only_without_bam_requires_opt_in(tmp_path, capsys):
    vcf = tmp_path / "one.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "7\t140453136\t.\tA\tT\t.\tPASS\t.\n"
    )
    with pytest.raises(SystemExit) as exc:
        entry_point.main([
            "--vcf", str(vcf),
            "--genome", "GRCh37",
            "--ensembl-release", "75",
            "--mhc-predictor", "random",
            "--mhc-alleles", "HLA-A*02:01",
            "--output-csv", str(tmp_path / "out.csv"),
            "--log-path", str(tmp_path / "vaxrank.log"),
        ])
    assert exc.value.code == 1
    err = capsys.readouterr().err
    assert "No --bam file supplied" in err
    assert "--reference-fallback always" in err


def test_proxy_expression_rejects_bam_combination(tmp_path, capsys):
    vcf = tmp_path / "one.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
    bam = tmp_path / "fake.bam"
    bam.write_bytes(b"")
    with pytest.raises(SystemExit) as exc:
        entry_point.main([
            "--vcf", str(vcf),
            "--bam", str(bam),
            "--cancer-type", "SKCM",
            "--mhc-predictor", "random",
            "--mhc-alleles", "HLA-A*02:01",
            "--output-csv", str(tmp_path / "out.csv"),
            "--log-path", str(tmp_path / "vaxrank.log"),
        ])
    assert exc.value.code == 1
    assert "cannot be combined with --bam" in capsys.readouterr().err


def test_dna_only_cli_default_combined_score_expr_resolution():
    # Pure DNA-only without proxy -> target_epitope_score
    args_dna = parse_vaxrank_args([
        "--vcf", "somatic.vcf",
        "--reference-fallback", "always",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--output-csv", "out.csv",
    ])
    assert args_dna.bam is None
    assert vaccine_config_from_args(args_dna).combined_score_expr == SOURCE_AGNOSTIC_COMBINED_SCORE_EXPR

    # DNA-only with OncoRef proxy -> sqrt(proxy_expression_tpm) * target_epitope_score
    args_proxy = parse_vaxrank_args([
        "--vcf", "somatic.vcf",
        "--cancer-type", "melanoma",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--output-csv", "out.csv",
    ])
    assert vaccine_config_from_args(args_proxy).combined_score_expr == PROXY_EXPRESSION_COMBINED_SCORE_EXPR

    # Explicit user override still wins
    args_override = parse_vaxrank_args([
        "--vcf", "somatic.vcf",
        "--cancer-type", "melanoma",
        "--set", "vaccine_peptides.combined_score_expr=log1p(proxy_expression_tpm) * target_epitope_score",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--output-csv", "out.csv",
    ])
    assert (
        vaccine_config_from_args(args_override).combined_score_expr
        == "log1p(proxy_expression_tpm) * target_epitope_score"
    )


def test_dna_only_cli_runs_without_bam_and_scores_nonzero(tmp_path):
    vcf = tmp_path / "braf.vcf"
    vcf.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "7\t140453136\t.\tA\tT\t.\tPASS\t.\n"
    )
    out_csv = tmp_path / "ranked.csv"
    out_html = tmp_path / "report.html"
    entry_point.main([
        "--vcf", str(vcf),
        "--genome", "GRCh37",
        "--ensembl-release", "75",
        "--reference-fallback", "always",
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01,HLA-A*01:01,HLA-B*07:02,HLA-B*08:01",
        "--mhc-peptide-lengths", "8,9",
        "--set", "epitopes.affinity_cutoff=50000.0",
        "--set", "epitopes.min_score=0.0",
        "--no-processing-aware-annotation",
        "--output-csv", str(out_csv),
        "--output-html-report", str(out_html),
        "--log-path", str(tmp_path / "vaxrank.log"),
    ])
    import pandas as pd

    df = pd.read_csv(out_csv)
    assert not df.empty
    assert (df["combined_score"] > 0).any()
    assert math.isclose(df.iloc[0]["combined_score"], df.iloc[0]["target_epitope_score"], rel_tol=1e-6)
    html = out_html.read_text()
    assert "DNA-only" in html


# ---------------------------------------------------------------------------
# OncoRef whole-gene cohort proxy expression & 5' upstream complex variants
# ---------------------------------------------------------------------------

def test_oncoref_proxy_expression_lookup_and_guards(monkeypatch):
    import oncoref
    import pandas as pd

    lookup = OncoRefProxyExpressionLookup("melanoma")
    from topiary.rna import CohortProxyExpressionLookup
    assert isinstance(lookup, CohortProxyExpressionLookup)
    assert lookup.cancer_code == "SKCM"
    sf3b1 = lookup.lookup(gene_id="ENSG00000115524.12", gene_name="SF3B1")
    gria1 = lookup.lookup(gene_name="GRIA1")
    assert sf3b1 is not None and sf3b1.tpm > 50.0
    assert sf3b1.provenance == "approximated"
    assert sf3b1.source == "oncoref_cohort_proxy"
    assert gria1 is not None and gria1.tpm < 0.5

    with pytest.raises(ValueError, match="Unknown cancer type"):
        OncoRefProxyExpressionLookup("NOT_A_REAL_CANCER_TYPE")

    monkeypatch.setattr(
        oncoref,
        "cancer_reference_expression",
        lambda code: pd.DataFrame(),
    )
    with pytest.raises(ValueError, match="no whole-gene reference expression"):
        OncoRefProxyExpressionLookup("SKCM")

    validate_human_host_for_proxy_expression(9606, "SKCM")
    with pytest.raises(ValueError, match="human OncoRef"):
        validate_human_host_for_proxy_expression(10090, "SKCM")


def test_proxy_expression_weights_dna_only_and_preserves_provenance(human_genome_grch37):
    lookup = OncoRefProxyExpressionLookup("melanoma")
    variant = varcode.Variant("7", 140453136, "A", "T", human_genome_grch37)  # BRAF V600E
    isovar_result = SimpleNamespace(
        variant=variant,
        passes_all_filters=False,
        predicted_effect=variant.effects().top_priority_effect(),
    )
    predictor = RandomBindingPredictor(
        alleles=["HLA-A*02:01", "HLA-A*01:01", "HLA-B*07:02"],
        default_peptide_lengths=[8, 9],
    )
    ec = EpitopeConfig(binding_affinity_cutoff=50000.0, min_epitope_score=0.0)
    vc = VaccineConfig(combined_score_expr=PROXY_EXPRESSION_COMBINED_SCORE_EXPR)

    peptides = vaccine_peptides_for_variant(
        isovar_result=isovar_result,
        mhc_predictor=predictor,
        epitope_config=ec,
        vaccine_config=vc,
        allow_dna_only_fallback=True,
        proxy_expression_lookup=lookup,
    )
    assert peptides
    vp = peptides[0]
    frag = vp.mutant_protein_fragment
    # Strictly preserves zero patient RNA reads while attaching cohort proxy expression
    assert frag.n_alt_reads == 0
    assert frag.rna_evidence_method == ""
    assert frag.proxy_expression_cancer_code == "SKCM"
    assert frag.proxy_expression_tpm is not None and frag.proxy_expression_tpm > 1.0
    assert math.isclose(
        vp.combined_score,
        math.sqrt(frag.proxy_expression_tpm) * vp.target_epitope_score,
        rel_tol=1e-6,
    )

    # Report renders explicit cohort proxy badge (never patient RNA)
    from vaxrank.patient_info import PatientInfo
    patient = PatientInfo(
        patient_id="P1",
        vcf_paths=["braf.vcf"],
        bam_path="",
        mhc_alleles=["HLA-A*02:01"],
        num_somatic_variants=1,
        num_coding_effect_variants=1,
        num_variants_with_rna_support=0,
        num_variants_with_vaccine_peptides=1,
    )
    tdata = TemplateDataCreator(
        ranked_variants_with_vaccine_peptides=[(variant, peptides)],
        patient_info=patient,
        final_review="",
        reviewers="",
        args_for_report={
            "vcf": ["braf.vcf"],
            "bam": None,
            "allow_dna_only_fallback": True,
            "proxy_expression_cancer_type": "melanoma",
            "_proxy_expression_summary": {
                "cancer_code": "SKCM",
                "source_label": lookup.source_label,
            },
            "vaccine_type": ["peptide"],
            "manufacturability": False,
            "wt_epitopes": True,
        },
        input_json_file=None,
        candidate_details=True,
    ).compute_template_data()
    ranking_row = tdata["ranked_candidates"][0]
    assert "Proxy SKCM:" in ranking_row["rna_summary"]
    assert "OncoRef" in ranking_row["rna_summary"]
    variant_meta = tdata["variants"][0]["variant_data"]
    assert "Cohort proxy expression (not patient RNA)" in variant_meta
    assert "SKCM:" in variant_meta["Cohort proxy expression (not patient RNA)"]


def test_complex_fusion_uses_five_prime_upstream_gene_expression(human_genome_grch37, monkeypatch):
    """For a gene fusion anchored on the 3' mate, cohort proxy expression must
    resolve the 5' (upstream-of-breakpoint) promoter gene rather than the 3' partner."""
    from varcode import MutantTranscript, ReferenceSegment, StructuralVariant
    from varcode.effects import GeneFusion

    # Anchor the SV on TP53 (3' partner), with CFTR as the 5' upstream promoter gene
    five_prime_tx = human_genome_grch37.transcript_by_id("ENST00000003084")  # CFTR
    three_prime_tx = human_genome_grch37.transcript_by_id("ENST00000269305")  # TP53
    variant = StructuralVariant(
        "17", 7577121, "BND", mate_contig="7", mate_start=117171168,
        genome=human_genome_grch37,
    )
    five_cds0 = min(five_prime_tx.start_codon_spliced_offsets)
    three_cds0 = min(three_prime_tx.start_codon_spliced_offsets)
    left_end = five_cds0 + 3 * 40
    right_start = three_cds0 + 3 * 50
    ins_nt = "TGGCAG" * 5
    fusion_protein = (
        five_prime_tx.protein_sequence[:40]
        + "WQWQWQWQWQ"
        + three_prime_tx.protein_sequence[50:]
    )
    model = MutantTranscript(
        reference_transcript=three_prime_tx,
        reference_segments=(
            ReferenceSegment(source=five_prime_tx, start=0, end=left_end, strand="+", label="5prime"),
            ReferenceSegment(source="novel_insertion", start=0, end=len(ins_nt), strand="+", label="junction_insertion"),
            ReferenceSegment(source=three_prime_tx, start=right_start, end=len(three_prime_tx.sequence), strand="+", label="3prime"),
        ),
        cdna_sequence=five_prime_tx.sequence[:left_end] + ins_nt + three_prime_tx.sequence[right_start:],
        mutant_protein_sequence=fusion_protein,
        annotator_name="synthetic-fusion-test",
        evidence={"protein_completeness": "start_to_stop"},
    )
    fusion_effect = GeneFusion(
        variant,
        transcript=three_prime_tx,
        partner_transcript=five_prime_tx,
        mutant_transcript=model,
        five_prime_transcript=five_prime_tx,
        three_prime_transcript=three_prime_tx,
    )
    monkeypatch.setattr(StructuralVariant, "effects", lambda self: [fusion_effect])

    fragment = MutantProteinFragment.from_variant_dna(variant, protein_sequence_length=35)
    assert fragment is not None
    # Fragment's primary gene_name comes from the anchored 3' transcript (TP53),
    # while proxy expression MUST resolve the 5' upstream-of-breakpoint gene (CFTR).
    assert fragment.gene_name == "TP53"
    gene_id, gene_name, is_upstream_complex = resolve_proxy_expression_gene(fragment)
    assert is_upstream_complex is True
    assert gene_name == "CFTR"
    assert gene_id == five_prime_tx.gene_id

    # Verify core_logic attaches the 5' upstream gene's proxy TPM and provenance
    fake_lookup = SimpleNamespace(
        cancer_code="SKCM",
        source_label="OncoRef · Synthetic",
        lookup=lambda *, gene_id=None, gene_name=None: (
            SimpleNamespace(tpm=42.5, q1_tpm=20.0, q3_tpm=60.0, cancer_code="SKCM")
            if gene_name == "CFTR"
            else SimpleNamespace(tpm=0.1, q1_tpm=0.0, q3_tpm=0.2, cancer_code="SKCM")
        ),
    )
    isovar_result = SimpleNamespace(
        variant=variant,
        passes_all_filters=False,
        predicted_effect=fusion_effect,
    )
    predictor = RandomBindingPredictor(
        alleles=["HLA-A*02:01", "HLA-A*01:01", "HLA-B*07:02"],
        default_peptide_lengths=[8, 9],
    )
    ec = EpitopeConfig(binding_affinity_cutoff=50000.0, min_epitope_score=0.0)
    peptides = vaccine_peptides_for_variant(
        isovar_result=isovar_result,
        mhc_predictor=predictor,
        epitope_config=ec,
        vaccine_config=VaccineConfig(combined_score_expr=PROXY_EXPRESSION_COMBINED_SCORE_EXPR),
        allow_dna_only_fallback=True,
        proxy_expression_lookup=fake_lookup,
    )
    assert peptides
    frag = peptides[0].mutant_protein_fragment
    assert frag.proxy_expression_gene_name == "CFTR"
    assert math.isclose(frag.proxy_expression_tpm, 42.5)
    assert "5' upstream gene CFTR" in frag.proxy_expression_source
    # Confirm JSON round-trip preserves proxy_expression_gene_name
    restored = from_native_json(to_native_json(frag), MutantProteinFragment)
    assert restored.proxy_expression_gene_name == "CFTR"
    assert math.isclose(restored.proxy_expression_tpm, 42.5)


def test_multi_segment_complex_variant_uses_first_upstream_segment(human_genome_grch37):
    """When five_prime_transcript is absent on a multi-segment MutantTranscript,
    resolve_proxy_expression_gene picks the first (5'-most) reference segment."""
    from varcode.mutant_transcript import MutantTranscript, ReferenceSegment

    upstream_tx = human_genome_grch37.transcript_by_id("ENST00000003084")  # CFTR
    downstream_tx = human_genome_grch37.transcript_by_id("ENST00000269305")  # TP53
    model = MutantTranscript(
        reference_transcript=downstream_tx,
        reference_segments=(
            ReferenceSegment(source=upstream_tx, start=0, end=300, strand="+", label="5prime"),
            ReferenceSegment(source=downstream_tx, start=200, end=600, strand="+", label="3prime"),
        ),
    )
    fake_effect = SimpleNamespace(transcript=downstream_tx, mutant_transcript=model)
    fake_fragment = SimpleNamespace(
        gene_name="TP53",
        supporting_reference_transcripts=[downstream_tx, upstream_tx],
        dna_effect_selection={"transcript_id": downstream_tx.id, "partner_transcript_id": upstream_tx.id},
        variant=SimpleNamespace(genome=human_genome_grch37),
        predicted_effect=lambda: fake_effect,
    )
    gene_id, gene_name, is_upstream_complex = resolve_proxy_expression_gene(fake_fragment)
    assert is_upstream_complex is True
    assert gene_name == "CFTR"
    assert gene_id == upstream_tx.gene_id


def test_patient_bulk_expression_lookup_cross_species_and_validation(tmp_path):
    """#529: PatientBulkExpressionLookup loads TSV/CSV gene-level TPM across
    species (human/mouse/canine), strips Ensembl versions, and fails loudly on
    malformed or missing tables."""
    from vaxrank.proxy_expression import (
        PATIENT_BULK_RNA_CODE,
        PatientBulkExpressionLookup,
    )

    tsv = tmp_path / "patient_salmon.tsv"
    tsv.write_text(
        "ensembl_gene_id\tgene_symbol\ttpm\n"
        "ENSG00000141510.17\tTP53\t42.5\n"
        "ENSMUSG00000059552.12\tTrp53\t18.0\n"
        "ENSCAFG00000012345.3\tBRAF\t7.25\n",
        encoding="utf-8",
    )
    lookup = PatientBulkExpressionLookup(tsv)
    assert lookup.cancer_code == PATIENT_BULK_RNA_CODE
    assert "Patient bulk RNA" in lookup.source_label

    tp53 = lookup.lookup(gene_id="ENSG00000141510")
    assert tp53 is not None and tp53.tpm == pytest.approx(42.5)
    mouse_tp53 = lookup.lookup(gene_id="ENSMUSG00000059552")
    assert mouse_tp53 is not None and mouse_tp53.tpm == pytest.approx(18.0)
    dog_braf = lookup.lookup(gene_id="ENSCAFG00000012345.9")
    assert dog_braf is not None and dog_braf.tpm == pytest.approx(7.25)
    by_sym = lookup.lookup(gene_name="braf")
    assert by_sym is not None and by_sym.tpm == pytest.approx(7.25)
    assert lookup.lookup(gene_id="ENSG00000999999", gene_name="NOPE") is None

    # Explicit column overrides work on custom-named linear TPM headers.
    custom_csv = tmp_path / "custom.csv"
    custom_csv.write_text("feature,abund\nKRAS,31.0\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Could not detect"):
        PatientBulkExpressionLookup(custom_csv)
    custom_lookup = PatientBulkExpressionLookup(
        custom_csv, id_column="feature", value_column="abund"
    )
    kras = custom_lookup.lookup(gene_name="KRAS")
    assert kras is not None and kras.tpm == pytest.approx(31.0)
    assert kras.normalization == "TPM"

    empty_tsv = tmp_path / "empty.tsv"
    empty_tsv.write_text("gene_id\ttpm\n", encoding="utf-8")
    with pytest.raises(ValueError, match="contains no rows"):
        PatientBulkExpressionLookup(empty_tsv)

    with pytest.raises(FileNotFoundError):
        PatientBulkExpressionLookup(tmp_path / "missing.tsv")


def test_patient_bulk_expression_rejects_non_tpm_units_issue_1067(tmp_path):
    """#1067: Never misreport estimated counts, FPKM, RPKM, CPM, log-TPM, or
    untyped generic expression columns as linear TPM."""
    from vaxrank.proxy_expression import (
        PatientBulkExpressionLookup,
        classify_non_tpm_expression_unit,
    )

    assert classify_non_tpm_expression_unit("tpm") is None
    assert classify_non_tpm_expression_unit("TPM_unstranded") is None
    assert classify_non_tpm_expression_unit("tumor_rna_tpm") is None
    assert classify_non_tpm_expression_unit("est_counts") == "counts"
    assert classify_non_tpm_expression_unit("NumReads") == "counts"
    assert classify_non_tpm_expression_unit("expected_count") == "counts"
    assert classify_non_tpm_expression_unit("fpkm") == "FPKM"
    assert classify_non_tpm_expression_unit("fpkm_unstranded") == "FPKM"
    assert classify_non_tpm_expression_unit("RPKM") == "RPKM"
    assert classify_non_tpm_expression_unit("cpm") == "CPM"
    assert classify_non_tpm_expression_unit("log2_tpm") == "log-transformed expression"
    assert classify_non_tpm_expression_unit("log2TPM") == "log-transformed expression"

    # 1) Count-only file is rejected by auto-detection AND by explicit override.
    counts_only = tmp_path / "counts_only.csv"
    counts_only.write_text("symbol,est_counts\nTEST,3456\n", encoding="utf-8")
    with pytest.raises(ValueError, match="est_counts.*counts"):
        PatientBulkExpressionLookup(counts_only)
    with pytest.raises(ValueError, match="est_counts.*counts"):
        PatientBulkExpressionLookup(counts_only, value_column="est_counts")

    # 2) FPKM-only file is rejected by auto-detection AND by explicit override.
    fpkm_only = tmp_path / "fpkm_only.tsv"
    fpkm_only.write_text("gene_symbol\tfpkm\nTEST\t125.4\n", encoding="utf-8")
    with pytest.raises(ValueError, match="fpkm.*fpkm"):
        PatientBulkExpressionLookup(fpkm_only)
    with pytest.raises(ValueError, match="fpkm.*fpkm"):
        PatientBulkExpressionLookup(fpkm_only, value_column="fpkm")


def test_patient_bulk_expression_rolls_up_kallisto_and_salmon_transcripts(tmp_path):
    """Kallisto abundance.tsv and Salmon quant.sf transcript TPM tables roll up
    additively to gene-level TPM (both GENCODE pipe headers and plain Ensembl
    ENST* IDs mapped via genome), and fail loudly when plain ENST* lacks genome."""
    from vaxrank.proxy_expression import (
        PatientBulkExpressionLookup,
        rollup_transcript_tpm_to_gene,
    )

    # 1. Plain Ensembl transcript IDs (Salmon quant.sf format)
    quant_sf = tmp_path / "quant.sf"
    quant_sf.write_text(
        "Name\tLength\tEffectiveLength\tTPM\tNumReads\n"
        "ENST00000269305.9\t2579\t2400\t12.5\t400\n"
        "ENST00000413465.6\t1900\t1700\t7.5\t180\n"
        "ENST00000288602.11\t2478\t2300\t31.25\t900\n",
        encoding="utf-8",
    )
    # Without genome, plain ENST* must fail loudly instead of silently returning 0 lookups
    with pytest.raises(ValueError, match="Failed to map 3 transcript target.*mass=51.25"):
        PatientBulkExpressionLookup(quant_sf)

    tx_map = {
        "ENST00000269305": SimpleNamespace(gene_id="ENSG00000141510", gene_name="TP53"),
        "ENST00000413465": SimpleNamespace(gene_id="ENSG00000141510", gene_name="TP53"),
        "ENST00000288602": SimpleNamespace(gene_id="ENSG00000157764", gene_name="BRAF"),
    }
    stub_genome = SimpleNamespace(transcript_by_id=lambda tid: tx_map[tid])
    lookup = PatientBulkExpressionLookup(quant_sf, genome=stub_genome)
    assert lookup.rolled_up_from_transcripts is True
    tp53 = lookup.lookup(gene_id="ENSG00000141510")
    assert tp53 is not None and tp53.tpm == pytest.approx(20.0)
    braf = lookup.lookup(gene_name="BRAF")
    assert braf is not None and braf.tpm == pytest.approx(31.25)

    # 2. GENCODE pipe-delimited Kallisto abundance.tsv (self-contained, no genome needed)
    abundance = tmp_path / "abundance.tsv"
    abundance.write_text(
        "target_id\tlength\teff_length\test_counts\ttpm\n"
        "ENST00000269305.9|ENSG00000141510.17|OTTHUMG|OTTHUMT|TP53-201|TP53|2579|protein_coding|\t2579\t2400\t400\t11.0\n"
        "ENST00000413465.6|ENSG00000141510.17|OTTHUMG|OTTHUMT|TP53-202|TP53|1900|protein_coding|\t1900\t1700\t150\t4.0\n",
        encoding="utf-8",
    )
    out_gene = rollup_transcript_tpm_to_gene(abundance, tmp_path / "gene_tpm.tsv")
    gene_lookup = PatientBulkExpressionLookup(out_gene)
    assert gene_lookup.rolled_up_from_transcripts is False
    tp53_rolled = gene_lookup.lookup(gene_name="TP53")
    assert tp53_rolled is not None and tp53_rolled.tpm == pytest.approx(15.0)


def test_transcript_rollup_and_gene_lookup_regressions_1074_to_1078(tmp_path):
    """Regressions for #1074, #1075, #1076, #1077, and #1078."""
    from vaxrank.proxy_expression import (
        PatientBulkExpressionLookup,
        rollup_transcript_tpm_to_gene,
    )

    # #1074: Table with both target_id and gene_id sums isoforms (12 + 30 = 42),
    # never max(12, 30) and never emits ENST* into gene_id.
    tx_with_gene = tmp_path / "tx_with_gene.tsv"
    tx_with_gene.write_text(
        "target_id\tgene_id\ttpm\n"
        "ENST00000123456\tENSG00000123456\t12\n"
        "ENST00000123457\tENSG00000123456\t30\n",
        encoding="utf-8",
    )
    for col in (None, "target_id"):
        out = rollup_transcript_tpm_to_gene(tx_with_gene, tmp_path / f"out_{col}.tsv", id_column=col)
        rolled = PatientBulkExpressionLookup(out)
        assert rolled.iter_gene_rows() == [("ENSG00000123456", "", pytest.approx(42.0))]
    direct_lookup = PatientBulkExpressionLookup(tx_with_gene)
    g1074 = direct_lookup.lookup(gene_id="ENSG00000123456")
    assert g1074 is not None and g1074.tpm == pytest.approx(42.0)

    # #1075: GENCODE _PAR_Y transcript & gene suffixes are preserved and all 100 TPM accounted for;
    # unmapped/unsupported targets fail loudly with dropped-TPM diagnostics.
    par_y_tx = tmp_path / "par_y_tx.tsv"
    par_y_tx.write_text(
        "target_id\ttpm\n"
        "ENST00000123456.1|ENSG00000123456.1|-|-|S-201|S|123|\t10\n"
        "ENST00000123457.1_PAR_Y|ENSG00000123457.1_PAR_Y|-|-|Y-201|Y|123|\t90\n",
        encoding="utf-8",
    )
    par_y_out = rollup_transcript_tpm_to_gene(par_y_tx, tmp_path / "par_y_out.tsv")
    par_y_lookup = PatientBulkExpressionLookup(par_y_out)
    s_rec = par_y_lookup.lookup(gene_id="ENSG00000123456.1")
    y_rec = par_y_lookup.lookup(gene_id="ENSG00000123457.1_PAR_Y")
    assert s_rec is not None and s_rec.tpm == pytest.approx(10.0)
    assert y_rec is not None and y_rec.tpm == pytest.approx(90.0)

    partial_unmapped = tmp_path / "partial_unmapped.tsv"
    partial_unmapped.write_text(
        "target_id\ttpm\n"
        "ENST00000123456.1|ENSG00000123456.1|-|-|S-201|S|123|\t10\n"
        "CUSTOM_UNMAPPED_TX\t90\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Failed to map 1 transcript target.*mass=90"):
        rollup_transcript_tpm_to_gene(partial_unmapped, tmp_path / "dropped.tsv")

    # #1076: Unmapped custom targets in rollup_transcript_tpm_to_gene fail loudly
    # rather than fabricating gene IDs and symbols.
    custom_tx = tmp_path / "custom_tx.tsv"
    custom_tx.write_text("target_id\ttpm\nTX001\t11\nTX002\t21\n", encoding="utf-8")
    out_1076 = tmp_path / "out_1076.tsv"
    with pytest.raises(ValueError, match="Failed to map 2 transcript target.*mass=32"):
        rollup_transcript_tpm_to_gene(custom_tx, out_1076)
    assert not out_1076.exists()

    # #1077: Gene-level lookup preserves _PAR_Y suffix (strips only numeric .N version).
    par_y_gene = tmp_path / "par_y_gene.tsv"
    par_y_gene.write_text(
        "gene_id\ttpm\n"
        "ENSG00000123456.1\t2\n"
        "ENSG00000123456.1_PAR_Y\t80\n",
        encoding="utf-8",
    )
    gene_1077 = PatientBulkExpressionLookup(par_y_gene)
    assert gene_1077.iter_gene_rows() == [
        ("ENSG00000123456", "", pytest.approx(2.0)),
        ("ENSG00000123456_PAR_Y", "", pytest.approx(80.0)),
    ]
    x_copy = gene_1077.lookup(gene_id="ENSG00000123456.1")
    y_copy = gene_1077.lookup(gene_id="ENSG00000123456.1_PAR_Y")
    assert x_copy is not None and x_copy.tpm == pytest.approx(2.0)
    assert y_copy is not None and y_copy.tpm == pytest.approx(80.0)

    # #1078: Exact header spelling wins; case-colliding auto-detection or CI match raises ValueError.
    case_collide = tmp_path / "case_collide.tsv"
    case_collide.write_text("gene_id\tTPM\ttpm\nA\t10\t90\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Ambiguous.*TPM.*tpm"):
        PatientBulkExpressionLookup(case_collide)
    with pytest.raises(ValueError, match="Ambiguous.*TPM.*tpm"):
        PatientBulkExpressionLookup(case_collide, value_column="Tpm")
    upper_lookup = PatientBulkExpressionLookup(case_collide, value_column="TPM")
    lower_lookup = PatientBulkExpressionLookup(case_collide, value_column="tpm")
    assert upper_lookup.lookup(gene_name="A") is not None
    assert upper_lookup.lookup(gene_name="A").tpm == pytest.approx(10.0)
    assert lower_lookup.lookup(gene_name="A") is not None
    assert lower_lookup.lookup(gene_name="A").tpm == pytest.approx(90.0)


def test_patient_bulk_expression_blank_primary_id_and_numeric_id_preservation_1068_1069(tmp_path):
    """Regressions for #1068 (blank primary gene_id with valid companion symbol)
    and #1069 (CSV numeric type inference mutating '0012' -> '12' or '1' -> '1.0')."""
    from vaxrank.proxy_expression import PatientBulkExpressionLookup

    # #1068: Blank primary gene_id must still index the companion gene symbol
    mixed = tmp_path / "mixed.csv"
    mixed.write_text("gene_id,symbol,TPM\nENSG00000000001,ONE,10\n,TWO,20\n", encoding="utf-8")
    lookup_1068 = PatientBulkExpressionLookup(mixed)
    one = lookup_1068.lookup(gene_name="ONE")
    two = lookup_1068.lookup(gene_name="TWO")
    assert one is not None and one.tpm == pytest.approx(10.0)
    assert two is not None and two.tpm == pytest.approx(20.0)
    assert ("", "TWO", pytest.approx(20.0)) in lookup_1068.iter_gene_rows()

    # #1069a: Leading zeros in raw numeric gene IDs must not collapse '0012' onto '12'
    leading_zeros = tmp_path / "leading_zeros.csv"
    leading_zeros.write_text("gene_id,TPM\n0012,4\n12,28\n", encoding="utf-8")
    lookup_lz = PatientBulkExpressionLookup(leading_zeros)
    r_0012 = lookup_lz.lookup(gene_id="0012")
    r_12 = lookup_lz.lookup(gene_id="12")
    assert r_0012 is not None and r_0012.tpm == pytest.approx(4.0)
    assert r_12 is not None and r_12.tpm == pytest.approx(28.0)

    # #1069b: Numeric gene IDs alongside a blank row must stay '1'/'2' (never '1.0'/'2.0')
    mixed_num = tmp_path / "mixed_num.csv"
    mixed_num.write_text("gene_id,symbol,tpm\n1,ONE,4\n2,TWO,20\n,THREE,6\n", encoding="utf-8")
    lookup_mn = PatientBulkExpressionLookup(mixed_num)
    g1 = lookup_mn.lookup(gene_id="1")
    g2 = lookup_mn.lookup(gene_id="2")
    g3 = lookup_mn.lookup(gene_name="THREE")
    assert g1 is not None and g1.tpm == pytest.approx(4.0)
    assert g2 is not None and g2.tpm == pytest.approx(20.0)
    assert g3 is not None and g3.tpm == pytest.approx(6.0)
    assert lookup_mn.lookup(gene_id="1.0") is None

    # 3) Generic untyped 'expression' column is not auto-accepted as TPM.
    generic_expr = tmp_path / "generic_expression.csv"
    generic_expr.write_text("symbol,expression\nTEST,99.0\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Could not detect an expression value column"):
        PatientBulkExpressionLookup(generic_expr)

    # 4) File with BOTH counts/FPKM and TPM selects the TPM column cleanly.
    kallisto_tsv = tmp_path / "kallisto_gene.tsv"
    kallisto_tsv.write_text(
        "gene_symbol\test_counts\tfpkm\ttpm\n"
        "TEST\t3456.0\t120.5\t42.25\n",
        encoding="utf-8",
    )
    lookup = PatientBulkExpressionLookup(kallisto_tsv)
    assert lookup.value_column == "tpm"
    entry = lookup.lookup(gene_name="TEST")
    assert entry is not None
    assert entry.tpm == pytest.approx(42.25)
    assert entry.normalization == "TPM"

    # STAR-style tpm_unstranded alongside raw counts and fpkm_unstranded.
    star_tsv = tmp_path / "star_gene.tsv"
    star_tsv.write_text(
        "gene_id\tunstranded\ttpm_unstranded\tfpkm_unstranded\n"
        "ENSG00000141510.17\t8000\t19.75\t15.2\n",
        encoding="utf-8",
    )
    star_lookup = PatientBulkExpressionLookup(star_tsv)
    assert star_lookup.value_column == "tpm_unstranded"
    star_entry = star_lookup.lookup(gene_id="ENSG00000141510")
    assert star_entry is not None
    assert star_entry.tpm == pytest.approx(19.75)
    assert star_entry.normalization == "TPM"

    # 5) Explicit column override accepts custom linear TPM names and rejects non-TPM names.
    multi_csv = tmp_path / "multi_custom.csv"
    multi_csv.write_text(
        "gene_symbol,NumReads,log2_tpm,patient_rna_tpm\n"
        "TEST,5000,5.4,41.0\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="NumReads.*counts"):
        PatientBulkExpressionLookup(multi_csv, value_column="NumReads")
    with pytest.raises(ValueError, match="log2_tpm.*log_expression"):
        PatientBulkExpressionLookup(multi_csv, value_column="log2_tpm")
    ok_override = PatientBulkExpressionLookup(multi_csv, value_column="patient_rna_tpm")
    assert ok_override.value_column == "patient_rna_tpm"
    ok_entry = ok_override.lookup(gene_name="TEST")
    assert ok_entry is not None and ok_entry.tpm == pytest.approx(41.0)
    assert ok_entry.normalization == "TPM"


def test_patient_bulk_expression_topiary_formats_gzip_ntpm_and_hygiene(tmp_path):
    """Topiary 6.1.0 delegation supports RSEM isoforms, piscem, gzipped tables,
    nTPM normalization, negative-TPM filtering, and literal NA token cleanup."""
    import gzip
    from vaxrank.proxy_expression import (
        PatientBulkExpressionLookup,
        rollup_transcript_tpm_to_gene,
    )

    # 1. RSEM isoforms.results additive roll-up via topiary.rna.load_gene_expression
    rsem_iso = tmp_path / "sample.isoforms.results"
    rsem_iso.write_text(
        "transcript_id\tgene_id\tlength\teffective_length\texpected_count\tTPM\tFPKM\tIsoPct\n"
        "ENST00000269305.9\tENSG00000141510.17\t2579\t2400\t400\t14.5\t10.0\t60.0\n"
        "ENST00000413465.6\tENSG00000141510.17\t1900\t1700\t180\t5.5\t3.0\t40.0\n",
        encoding="utf-8",
    )
    rsem_lookup = PatientBulkExpressionLookup(rsem_iso)
    assert rsem_lookup.rolled_up_from_transcripts is True
    assert rsem_lookup.source_format == "rsem_transcript"
    tp53 = rsem_lookup.lookup(gene_id="ENSG00000141510")
    assert tp53 is not None and tp53.tpm == pytest.approx(20.0)

    # 2. Gzipped table + nTPM normalization + negative value filtering + literal NA symbol cleanup
    gz_path = tmp_path / "patient_ntpm.tsv.gz"
    with gzip.open(gz_path, "wt", encoding="utf-8") as handle:
        handle.write(
            "gene_id\tgene_symbol\tnTPM\n"
            "ENSG00000141510.17\tNA\t25.0\n"
            "ENSG00000157764.14\tBRAF\t-4.0\n"
        )
    gz_lookup = PatientBulkExpressionLookup(gz_path)
    assert gz_lookup.normalization == "nTPM"
    tp53_gz = gz_lookup.lookup(gene_id="ENSG00000141510")
    assert tp53_gz is not None and tp53_gz.tpm == pytest.approx(25.0)
    assert gz_lookup.lookup(gene_name="NA") is None
    assert gz_lookup.lookup(gene_id="ENSG00000157764") is None

    # 3. rollup_transcript_tpm_to_gene rejects a plain gene-level table loudly
    gene_only = tmp_path / "gene_only.tsv"
    gene_only.write_text("gene_id\ttpm\nENSG00000141510\t15.0\n", encoding="utf-8")
    with pytest.raises(ValueError, match="requires a transcript-level"):
        rollup_transcript_tpm_to_gene(gene_only, tmp_path / "should_not_exist.tsv")


def test_effective_expression_dsl_combines_rna_reads_and_dna_only_bulk_tpm():
    """#529: sqrt(effective_expression) * target_epitope_score uses n_rna_alt
    for RNA-backed loci and falls back to proxy_expression_tpm on 0-read DNA-only loci."""
    from vaxrank.combined_score_dsl import evaluate_combined_score
    from vaxrank.vaccine_config import MIXED_EXPRESSION_COMBINED_SCORE_EXPR

    rna_backed_vp = SimpleNamespace(
        target_epitope_score=2.0,
        self_epitope_score=0.0,
        expression_score=3.0,
        mutant_protein_fragment=SimpleNamespace(
            n_alt_reads=9,
            n_rna_alt=9,
            n_ref_reads=10,
            n_overlapping_reads=19,
            n_other_reads=0,
            n_alt_reads_supporting_protein_sequence=9,
            mutant_amino_acid_start_offset=10,
            mutant_amino_acid_end_offset=11,
            proxy_expression_tpm=None,
        ),
    )
    assert evaluate_combined_score(
        MIXED_EXPRESSION_COMBINED_SCORE_EXPR, rna_backed_vp
    ) == pytest.approx(6.0)

    dna_only_with_bulk_vp = SimpleNamespace(
        target_epitope_score=2.0,
        self_epitope_score=0.0,
        expression_score=0.0,
        mutant_protein_fragment=SimpleNamespace(
            n_alt_reads=0,
            n_rna_alt=0,
            n_ref_reads=0,
            n_overlapping_reads=0,
            n_other_reads=0,
            n_alt_reads_supporting_protein_sequence=0,
            mutant_amino_acid_start_offset=10,
            mutant_amino_acid_end_offset=11,
            proxy_expression_tpm=25.0,
        ),
    )
    assert evaluate_combined_score(
        MIXED_EXPRESSION_COMBINED_SCORE_EXPR, dna_only_with_bulk_vp
    ) == pytest.approx(10.0)

    dna_only_zero_vp = SimpleNamespace(
        target_epitope_score=2.0,
        self_epitope_score=0.0,
        expression_score=0.0,
        mutant_protein_fragment=SimpleNamespace(
            n_alt_reads=0,
            n_rna_alt=0,
            n_ref_reads=0,
            n_overlapping_reads=0,
            n_other_reads=0,
            n_alt_reads_supporting_protein_sequence=0,
            mutant_amino_acid_start_offset=10,
            mutant_amino_acid_end_offset=11,
            proxy_expression_tpm=0.0,
        ),
    )
    assert evaluate_combined_score(
        MIXED_EXPRESSION_COMBINED_SCORE_EXPR, dna_only_zero_vp
    ) == pytest.approx(0.0)


def test_gene_expression_table_cli_validation_and_dna_only_run(tmp_path):
    """#529 end-to-end: CLI validation rules and DNA-only + mixed bulk-RNA
    fallback runs on B16 mouse variants (cross-species ENSMUSG support)."""
    import json
    import random
    from pathlib import Path
    from vaxrank.cli.arg_parser import check_args, parse_vaxrank_args
    from vaxrank.cli.entry_point import main

    random.seed(0)

    b16_dir = Path(__file__).parent / "data" / "b16.f10"
    b16_vcf = str(b16_dir / "b16.vcf")
    b16_bam = str(b16_dir / "b16.combined.bam")
    bulk_tsv = tmp_path / "b16_bulk_tpm.tsv"
    bulk_tsv.write_text(
        "gene_symbol\ttpm\n"
        "Wdr13\t64.0\n"
        "Phip\t16.0\n"
        "Tmem132a\t9.0\n",
        encoding="utf-8",
    )

    dummy_csv = str(tmp_path / "dummy.csv")
    # Patient TPM determines the scoring policy even with a cancer label.
    from vaxrank.vaccine_config import MIXED_EXPRESSION_COMBINED_SCORE_EXPR
    for extra in ([], ["--bam", b16_bam]):
        args = parse_vaxrank_args([
            "--vcf", b16_vcf, *extra,
            "--mhc-predictor", "random", "--mhc-alleles", "H2-Kb",
            "--gene-expression", str(bulk_tsv), "--cancer-type", "melanoma",
            "--output-csv", dummy_csv,
        ])
        check_args(args)
        assert args.reference_fallback == "always"
        assert args.cancer_type == "SKCM"
        expected = MIXED_EXPRESSION_COMBINED_SCORE_EXPR if extra else PROXY_EXPRESSION_COMBINED_SCORE_EXPR
        assert vaccine_config_from_args(args).combined_score_expr == expected

    with pytest.raises(ValueError, match="--reference-fallback never"):
        check_args(parse_vaxrank_args([
            "--vcf", b16_vcf, "--bam", b16_bam,
            "--mhc-predictor", "random", "--mhc-alleles", "H2-Kb",
            "--gene-expression", str(bulk_tsv), "--reference-fallback", "never",
            "--output-csv", dummy_csv,
        ]))

    # Validation: column override requires --gene-expression
    with pytest.raises(ValueError, match="require --gene-expression"):
        check_args(parse_vaxrank_args([
            "--vcf", b16_vcf,
            "--reference-fallback", "always",
            "--mhc-predictor", "random",
            "--mhc-alleles", "H2-Kb",
            "--gene-expression-value-column", "tpm",
            "--output-csv", dummy_csv,
        ]))

    # End-to-end DNA-only run on mouse B16 (non-human host works cleanly!)
    out_txt = tmp_path / "b16_bulk_dna_only.txt"
    out_dossier = tmp_path / "b16_bulk_dna_only.json"
    main([
        "--vcf", b16_vcf,
        "--genome", "GRCm38",
        "--mhc-predictor", "random",
        "--mhc-alleles", "H2-Kb,H2-Db",
        "--mhc-peptide-lengths", "9",
        "--min-epitope-score", "1e-100",
        "--gene-expression", str(bulk_tsv),
        "--cancer-type", "melanoma",
        "--output-ascii-report", str(out_txt),
        "--output-tumor-board-dossier", str(out_dossier),
        "--no-output-epitopes",
    ])
    report_text = out_txt.read_text(encoding="utf-8")
    assert "SKCM" in report_text
    assert "Patient bulk RNA (b16_bulk_tpm.tsv)" in report_text
    assert "not patient RNA" not in report_text
    dossier = json.loads(out_dossier.read_text(encoding="utf-8"))
    assert dossier["cancer_type"] == "SKCM"
    assert dossier["cancer_lineage"] == "Melanoma"
    assert dossier["candidates"]
    by_gene = {c["gene_name"]: c for c in dossier["candidates"]}
    assert any(
        c["transcriptomic_integrity"]["proxy_expression_cancer_code"] == "patient_bulk_rna"
        and c["transcriptomic_integrity"]["n_rna_alt_reads"] == 0
        and c["combined_score"] > 0
        for c in by_gene.values()
    )
    assert any(
        "patient bulk-RNA gene TPM" in f["detail"]
        for c in by_gene.values()
        for f in c["review_flags"]
    )

    # Patient TPM enables fallback even when the cancer label is supplied.
    out_mixed = tmp_path / "b16_mixed.json"
    main([
        "--vcf", b16_vcf,
        "--bam", b16_bam,
        "--genome", "GRCm38",
        "--cancer-type", "SKCM",
        "--mhc-predictor", "random",
        "--mhc-alleles", "H2-Kb,H2-Db",
        "--mhc-peptide-lengths", "9",
        "--min-epitope-score", "1e-100",
        "--gene-expression", str(bulk_tsv),
        "--output-tumor-board-dossier", str(out_mixed),
        "--no-output-epitopes",
    ])
    mixed_dossier = json.loads(out_mixed.read_text(encoding="utf-8"))
    assert mixed_dossier["cancer_type"] == "SKCM"
    assert mixed_dossier["candidates"]
    # RNA-backed candidates keep their real alt read counts and are NOT tagged as proxy
    assert any(
        (c["transcriptomic_integrity"]["n_rna_alt_reads"] or 0) > 0
        and c["transcriptomic_integrity"]["is_dna_only_proxy"] is False
        for c in mixed_dossier["candidates"]
    )
