"""Tests for curated oncovirus antigen catalog and ligand_source classification (#258)."""

from pathlib import Path
import re

import pytest

from vaxrank import VaccineAntigen
from vaxrank.oncovirus import (
    LigandSourceClassification,
    OncovirusCatalog,
    OncovirusMatch,
    OncovirusProtein,
    bundled_oncovirus_fasta_path,
    bundled_oncovirus_metadata,
    ligand_source,
    load_oncovirus_catalog,
    parse_viral_fasta,
)
from vaxrank.cli.arg_parser import parse_vaxrank_args
from vaxrank.cli.entry_point import validate_input_paths
from vaxrank.native_serialization import from_native_json, to_native_json
from vaxrank.vaccine_antigen import (
    ANTIGEN_KIND_CTA,
    ANTIGEN_KIND_MUTATION,
    AminoAcidInterval,
    SelfReferenceMatch,
    SelfReferenceSource,
    TargetableMask,
    TumorSpecificityAttestation,
)

from .test_reference_proteome import create_mock_genome, create_mock_transcript


def test_bundled_oncovirus_catalog_integrity_and_provenance():
    """Bundled FASTA matches its SHA-256 provenance JSON and covers all four oncoviruses."""
    meta = bundled_oncovirus_metadata()
    fasta_path = bundled_oncovirus_fasta_path()
    assert fasta_path.is_file()
    catalog = load_oncovirus_catalog()
    assert isinstance(catalog, OncovirusCatalog)
    assert catalog.fasta_sha256 == meta["fasta_sha256"]
    assert set(catalog.viruses()) == {"HPV16", "HPV18", "EBV", "HBV", "MCPyV"}
    assert len(catalog.proteins) == 12

    by_id = {p.record_id: p for p in catalog.proteins}
    assert set(by_id) == {
        "HPV16_E6", "HPV16_E7",
        "HPV18_E6", "HPV18_E7",
        "EBV_LMP1", "EBV_LMP2A", "EBV_EBNA1",
        "HBV_LargeS", "HBV_X", "HBV_Core",
        "MCPyV_LT", "MCPyV_sT",
    }
    for prot in catalog.proteins:
        assert prot.accession
        assert prot.organism
        assert prot.taxon_id is not None
        # Clean machine-parsed FASTA identifiers: no spaces or parens.
        assert re.match(r"^[A-Za-z0-9_.:|-]+$", prot.record_id)
        assert from_native_json(to_native_json(prot), OncovirusProtein) == prot


@pytest.mark.parametrize("peptide, virus, protein, accession", [
    ("YMLDLQPETT", "HPV16", "E7", "P03129"),  # Canonical HPV16 E7 HLA-A*02:01 epitope
    ("TLGIVCPI", "HPV16", "E7", "P03129"),    # Canonical HPV16 E7 HLA-A*02:01 epitope
    ("RAHYNIVTF", "HPV16", "E7", "P03129"),   # Canonical HPV16 E7 H2-Db epitope
    ("CLGGLLTMV", "EBV", "LMP2A", "P13285"),  # Canonical EBV LMP2A HLA-A*02:01 epitope
    ("FLPSDFFPSV", "HBV", "Core", "P03146"),  # Canonical HBV Core HLA-A*02:01 epitope
    ("KLLEIAPNC", "MCPyV", "LT", "D6QWE7"),   # Canonical MCPyV LT HLA-A*02:01 epitope
    ("EWWRSGGFSF", "MCPyV", "LT", "D6QWE7"),  # Canonical MCPyV LT HLA-A*24:02 epitope
])
def test_canonical_oncovirus_epitopes_classify_as_viral(peptide, virus, protein, accession):
    """Canonical therapeutic cancer vaccine epitopes match their primary-source viral proteins."""
    result = ligand_source(peptide)
    assert isinstance(result, LigandSourceClassification)
    assert result.source == "viral"
    assert result.target_class == "on_target_viral"
    assert result.is_on_target is True
    assert result.virus == virus
    assert result.protein == protein
    assert result.also_matches_host_self is False
    assert any(
        m.virus == virus and m.protein == protein and m.accession == accession
        for m in result.viral_matches
    )
    assert from_native_json(to_native_json(result), LigandSourceClassification) == result


def test_batch_match_peptides_agrees_with_single_match():
    """Aho-Corasick batch matching matches single-peptide lookup exactly."""
    catalog = load_oncovirus_catalog()
    queries = ["YMLDLQPETT", "CLGGLLTMV", "FLPSDFFPSV", "SIINFEKLA", "YMLDLQPETT"]
    batch = catalog.match_peptides(queries)
    assert set(batch) == {"YMLDLQPETT", "CLGGLLTMV", "FLPSDFFPSV", "SIINFEKLA"}
    for pep, matches in batch.items():
        assert matches == catalog.match_peptide(pep)
    assert batch["SIINFEKLA"] == ()
    assert catalog.contains("YMLDLQPETT") is True
    assert catalog.contains("SIINFEKLA") is False


def test_viral_match_preserves_host_self_overlap_without_hiding_it():
    """Viral matches that also occur in a non-CTA host protein preserve host self provenance."""
    peptide = "YMLDLQPETT"
    host_source = SelfReferenceSource(
        gene_id="ENSG00000100000",
        gene_name="HOSTGENE",
        transcript_id="ENST00000100000",
        protein_id="ENSP00000100000",
        species="homo_sapiens",
    )
    self_match = SelfReferenceMatch(
        peptide=peptide,
        occurs=True,
        antigen_kind="viral",
        sources=(host_source,),
        source_provenance_complete=True,
        genome_release="114",
    )
    classified = ligand_source(
        peptide,
        self_reference_match=self_match,
        cta_gene_ids=(),
    )
    assert classified.source == "viral"
    assert classified.target_class == "on_target_viral"
    assert classified.virus == "HPV16"
    assert classified.protein == "E7"
    assert classified.also_matches_host_self is True
    assert classified.non_cta_self_matches == (host_source,)


def test_ligand_source_distinguishes_cta_wildtype_self_and_mutant():
    """Non-viral peptides classify into cta, wildtype_self_proteome, mutant, or unmatched."""
    ny_eso = "SLLMWITQC"
    self_pep = "DTGLKQALA"
    mutant_pep = "KRFHATISF"
    genome = create_mock_genome([
        create_mock_transcript("ENST_CTAG1B", "MMM" + ny_eso + "AAA", gene_id="ENSG00000184033"),
        create_mock_transcript("ENST_DYNC1H1", "MMM" + self_pep + "AAA", gene_id="ENSG00000197102"),
    ])

    cta_res = ligand_source(
        ny_eso,
        genome=genome,
        cta_gene_ids=("ENSG00000184033",),
        cta_tiers={"ENSG00000184033": "TESTIS_HIGH"},
    )
    assert cta_res.source == "cta"
    assert cta_res.target_class == "on_target_cta"
    assert cta_res.cta_gene_ids == ("ENSG00000184033",)
    assert cta_res.cta_tiers == ("TESTIS_HIGH",)
    assert cta_res.also_matches_host_self is False

    self_res = ligand_source(
        self_pep,
        genome=genome,
        cta_gene_ids=("ENSG00000184033",),
    )
    assert self_res.source == "wildtype_self_proteome"
    assert self_res.target_class == "off_target_wildtype_self"
    assert self_res.is_on_target is False
    assert self_res.also_matches_host_self is True
    assert [s.gene_id for s in self_res.non_cta_self_matches] == ["ENSG00000197102"]

    mut_antigen = VaccineAntigen(
        kind=ANTIGEN_KIND_MUTATION,
        amino_acids=mutant_pep,
        targetable_mask=TargetableMask((AminoAcidInterval(6, 7),)),
        tumor_specificity=TumorSpecificityAttestation(
            status="admitted",
            evidence_kind="somatic_variant",
            evidence_source="test",
            patient_specific=True,
        ),
        source_identifier="DYNC1H1-test",
    )
    mut_res = ligand_source(mutant_pep, genome=genome, antigen=mut_antigen)
    assert mut_res.source == "mutant"
    assert mut_res.target_class == "on_target_mutant"
    assert mut_res.is_on_target is True

    cta_antigen = VaccineAntigen(
        kind=ANTIGEN_KIND_CTA,
        amino_acids="GVYDGREHTV",  # Canonical MAGE-A4 HLA-A*02:01 epitope
        targetable_mask=TargetableMask((AminoAcidInterval(0, 10),)),
        tumor_specificity=TumorSpecificityAttestation(
            status="admitted",
            evidence_kind="cta_expression",
            evidence_source="test",
            patient_specific=True,
        ),
        gene_id="ENSG00000147381",
        source_identifier="MAGEA4-test",
    )
    cta_from_ag = ligand_source("GVYDGREHTV", antigen=cta_antigen)
    assert cta_from_ag.source == "cta"
    assert cta_from_ag.cta_gene_ids == ("ENSG00000147381",)

    assert ligand_source("SIINFEKLA").source == "unmatched"


def test_custom_viral_fasta_override_and_uniprot_headers(tmp_path):
    """Trial-specific viral FASTA overrides the bundled catalog and supports UniProt headers."""
    # SiHa HPV16 E7 carries somatic/strain substitution L28F (QPETTDLYCYEQLNDS -> QPETTDLYCYEQFNDS).
    bundled_e7 = next(p for p in load_oncovirus_catalog().proteins if p.record_id == "HPV16_E7")
    siha_e7_seq = bundled_e7.sequence[:27] + "F" + bundled_e7.sequence[28:]
    l28f_epitope = siha_e7_seq[23:32]
    assert l28f_epitope not in bundled_e7.sequence

    custom_fasta = tmp_path / "trial_viral.fa"
    custom_fasta.write_text(
        ">sp|CUSTOM01|E7_HPV16SIHA HPV16 SiHa E7 L28F strain\n"
        f"{siha_e7_seq}\n",
        encoding="utf-8",
    )

    assert ligand_source(l28f_epitope).source == "unmatched"
    overridden = ligand_source(l28f_epitope, viral_fasta=custom_fasta)
    assert overridden.source == "viral"
    assert overridden.virus == "HPV16SIHA"
    assert overridden.protein == "E7"
    assert overridden.viral_matches[0].accession == "CUSTOM01"
    # Replacing the default catalog does not leak bundled EBV entries unless include_bundled=True.
    assert ligand_source("CLGGLLTMV", viral_fasta=custom_fasta).source == "unmatched"
    combined = load_oncovirus_catalog(custom_fasta, include_bundled=True)
    assert ligand_source("CLGGLLTMV", viral_catalog=combined).source == "viral"
    assert ligand_source(l28f_epitope, viral_catalog=combined).source == "viral"


def test_parse_viral_fasta_fails_early_and_loudly(tmp_path):
    """Missing, empty, duplicate-ID, or invalid-sequence viral FASTAs raise immediately."""
    with pytest.raises(FileNotFoundError):
        parse_viral_fasta(tmp_path / "missing.fa")

    empty = tmp_path / "empty.fa"
    empty.write_text("", encoding="utf-8")
    with pytest.raises(ValueError, match="no protein records"):
        parse_viral_fasta(empty)

    dup = tmp_path / "dup.fa"
    dup.write_text(">HPV16_E7\nMHGDTPTLH\n>HPV16_E7\nMHGDTPTLH\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Duplicate viral antigen record_id"):
        parse_viral_fasta(dup)

    bad_seq = tmp_path / "bad_seq.fa"
    bad_seq.write_text(">HPV16_E7\nMHGDT123*\n", encoding="utf-8")
    with pytest.raises(ValueError, match="non-canonical amino acids"):
        parse_viral_fasta(bad_seq)

    with pytest.raises(ValueError, match="not both"):
        ligand_source("YMLDLQPETT", viral_catalog=load_oncovirus_catalog(), viral_fasta=dup)


def test_viral_antigens_fasta_cli_flag_and_validation(tmp_path):
    """--viral-antigens-fasta is wired into both vaxrank and vaxrank audit with early validation."""
    from vaxrank.cli import audit_cli
    from vaxrank.construct_audit import save_construct_sequences
    from .test_construct_audit import jlf_construct

    valid_fa = tmp_path / "viral.fa"
    valid_fa.write_text(">HPV16_E7 virus=HPV16 protein=E7\nMHGDTPTLHEYMLDLQPETT\n", encoding="utf-8")

    args = parse_vaxrank_args([
        "--vcf", str(tmp_path / "dummy.vcf"),
        "--bam", str(tmp_path / "dummy.bam"),
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--viral-antigens-fasta", str(valid_fa),
    ])
    assert args.viral_antigens_fasta == str(valid_fa)

    # Create dummy vcf/bam so validate_input_paths reaches viral_antigens_fasta validation.
    (tmp_path / "dummy.vcf").write_text("", encoding="utf-8")
    (tmp_path / "dummy.bam").write_bytes(b"")
    validate_input_paths(args)

    # Missing file fails early naming the flag.
    args_missing = parse_vaxrank_args([
        "--vcf", str(tmp_path / "dummy.vcf"),
        "--bam", str(tmp_path / "dummy.bam"),
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--viral-antigens-fasta", str(tmp_path / "missing.fa"),
    ])
    with pytest.raises(ValueError, match="--viral-antigens-fasta: no such file"):
        validate_input_paths(args_missing)

    # Empty FASTA fails during validate_input_paths.
    empty_fa = tmp_path / "empty.fa"
    empty_fa.write_text("", encoding="utf-8")
    args_empty = parse_vaxrank_args([
        "--vcf", str(tmp_path / "dummy.vcf"),
        "--bam", str(tmp_path / "dummy.bam"),
        "--mhc-predictor", "random",
        "--mhc-alleles", "HLA-A*02:01",
        "--viral-antigens-fasta", str(empty_fa),
    ])
    with pytest.raises(ValueError, match="no protein records"):
        validate_input_paths(args_empty)

    # Also accepted and validated by vaxrank audit.
    constructs_path = tmp_path / "constructs.json"
    save_construct_sequences([jlf_construct()], constructs_path)
    out_json = tmp_path / "audit.json"
    rc = audit_cli.run([
        str(constructs_path),
        "--output-json", str(out_json),
        "--viral-antigens-fasta", str(valid_fa),
    ])
    assert rc == 0
    assert out_json.is_file()
    with pytest.raises(ValueError, match="no protein records"):
        audit_cli.run([
            str(constructs_path),
            "--output-json", str(tmp_path / "bad.json"),
            "--viral-antigens-fasta", str(empty_fa),
        ])

    # Confirm OncovirusMatch roundtrips cleanly.
    match = OncovirusMatch(
        peptide="YMLDLQPETT",
        record_id="HPV16_E7",
        virus="HPV16",
        protein="E7",
        accession="P03129",
        offset=10,
    )
    assert from_native_json(to_native_json(match), OncovirusMatch) == match
    assert Path(bundled_oncovirus_fasta_path()).name == "oncovirus_antigens.fa"


def test_viral_antigens_fasta_changes_reported_source_in_both_clis(tmp_path):
    """--viral-antigens-fasta demonstrably changes reported ligand source in audit and main CLI (#1171)."""
    import json
    from vaxrank.cli import audit_cli
    from vaxrank.cli.entry_point import run_cli
    from vaxrank.construct_audit import save_construct_sequences
    from vaxrank.construct_sequence import ConstructEvidence, ConstructSequence
    from vaxrank.epitope_dataset import EpitopeDataset

    # SiHa HPV16 E7 strain substitution L28F is absent from the bundled canonical HPV16 E7.
    bundled_e7 = next(p for p in load_oncovirus_catalog().proteins if p.record_id == "HPV16_E7")
    siha_e7_seq = bundled_e7.sequence[:27] + "F" + bundled_e7.sequence[28:]
    l28f_epitope = siha_e7_seq[23:32]
    l28f_window = siha_e7_seq[16:36]
    assert l28f_epitope not in bundled_e7.sequence

    custom_fasta = tmp_path / "siha_e7.fa"
    custom_fasta.write_text(
        ">sp|CUSTOM01|E7_HPV16SIHA HPV16 SiHa E7 L28F strain\n"
        f"{siha_e7_seq}\n",
        encoding="utf-8",
    )

    # 1. vaxrank audit CLI: custom FASTA changes reported source from unmatched -> viral
    construct = ConstructSequence(
        name="siha_e7_slp",
        sequence=l28f_window,
        modality="peptide",
        evidence=ConstructEvidence("test", "documented", "SiHa E7 L28F test construct"),
        mapping_status="unresolved",
        mapping_reason="synthetic_siha_e7_slp",
    )
    constructs_path = tmp_path / "constructs.json"
    save_construct_sequences([construct], constructs_path)

    default_audit_json = tmp_path / "default_audit.json"
    custom_audit_json = tmp_path / "custom_audit.json"
    custom_audit_html = tmp_path / "custom_audit.html"
    assert audit_cli.run([str(constructs_path), "-o", str(default_audit_json)]) == 0
    assert audit_cli.run([
        str(constructs_path),
        "-o", str(custom_audit_json),
        "--output-html", str(custom_audit_html),
        "--viral-antigens-fasta", str(custom_fasta),
    ]) == 0
    assert default_audit_json.read_bytes() != custom_audit_json.read_bytes()

    (default_audit,) = from_native_json(default_audit_json.read_text(), list)
    (custom_audit,) = from_native_json(custom_audit_json.read_text(), list)
    assert default_audit.oncovirus_catalog_source == load_oncovirus_catalog().source
    assert default_audit.ligand_source_classifications[0].source == "unmatched"
    assert custom_audit.oncovirus_catalog_source == f"user_viral_fasta:{custom_fasta.name}"
    assert custom_audit.ligand_source_classifications[0].source == "viral"
    assert custom_audit.ligand_source_classifications[0].virus == "HPV16SIHA"
    assert custom_audit.ligand_source_classifications[0].protein == "E7"
    assert "HPV16SIHA" in custom_audit_html.read_text()

    # 2. Main vaxrank CLI: custom FASTA changes reported viral classification across outputs
    lens_tsv = tmp_path / "siha_lens.tsv"
    lens_tsv.write_text(
        "allele\tpeptide\tnetmhcpan_4.1b.score_el\tnetmhcpan_4.1b.perc_rank_el\t"
        "netmhcpan_4.1b.score_ba\tnetmhcpan_4.1b.perc_rank_ba\tnetmhcpan_4.1b.aff_nm\t"
        "mhcflurry_2.1.1.aff\tmhcflurry_2.1.1.aff_perc\tmhcflurry_2.1.1.pres_score\t"
        "mhcflurry_2.1.1.pres_perc\tantigen_source\tmut_aa_pos\tvariant_coords\t"
        "gene_name\ttpm\tpep_context\tsnv_ref_allele\tsnv_alt_allele\t"
        "indel_ref_allele\tindel_alt_allele\n"
        f"HLA-A02:01\t{l28f_epitope}\t0.92\t0.3\t0.85\t0.5\t45.0\t"
        f"55.0\t0.4\t0.9\t0.2\tSNV\t28\tchr17:7675088:C:T\t"
        f"E7\t50.0\t{l28f_window}\tC\t[T]\t\t\n",
        encoding="utf-8",
    )

    out_default = tmp_path / "run_default"
    out_custom = tmp_path / "run_custom"
    dossier_default = tmp_path / "dossier_default.json"
    dossier_custom = tmp_path / "dossier_custom.json"
    json_default = tmp_path / "ranked_default.json"
    json_custom = tmp_path / "ranked_custom.json"

    run_cli([
        "--external-input", str(lens_tsv),
        "--output-dir", str(out_default),
        "--vaccine-type", "peptide",
        "--output-json-file", str(json_default),
        "--output-tumor-board-dossier", str(dossier_default),
        "--no-processing-aware-annotation",
        "--log-path", str(tmp_path / "run_default.log"),
    ])
    run_cli([
        "--external-input", str(lens_tsv),
        "--viral-antigens-fasta", str(custom_fasta),
        "--output-dir", str(out_custom),
        "--vaccine-type", "peptide",
        "--output-json-file", str(json_custom),
        "--output-tumor-board-dossier", str(dossier_custom),
        "--no-processing-aware-annotation",
        "--log-path", str(tmp_path / "run_custom.log"),
    ])

    ds_default = EpitopeDataset.load(out_default / "candidate_predictions.parquet")
    ds_custom = EpitopeDataset.load(out_custom / "candidate_predictions.parquet")
    cls_default = ds_default.selection["oncovirus_classification"]
    cls_custom = ds_custom.selection["oncovirus_classification"]
    assert cls_default["viral_ligand_count"] == 0
    assert cls_default["ligands"][l28f_epitope]["source"] != "viral"
    assert cls_custom["catalog_source"] == f"user_viral_fasta:{custom_fasta.name}"
    assert cls_custom["viral_ligand_count"] == 1
    assert cls_custom["ligands"][l28f_epitope]["source"] == "viral"
    assert cls_custom["ligands"][l28f_epitope]["virus"] == "HPV16SIHA"
    assert cls_custom["ligands"][l28f_epitope]["protein"] == "E7"

    d_def = json.loads(dossier_default.read_text())
    d_cus = json.loads(dossier_custom.read_text())
    assert d_def["candidates"][0]["immunogenicity_and_geometry"]["top_epitopes"][0]["ligand_source"] != "viral"
    assert d_cus["candidates"][0]["immunogenicity_and_geometry"]["top_epitopes"][0]["ligand_source"] == "viral"
    assert d_cus["candidates"][0]["immunogenicity_and_geometry"]["top_epitopes"][0]["viral_source"] == "HPV16SIHA:E7"
    assert "HPV16SIHA E7" in (out_custom / "run_summary.txt").read_text()
    assert json.loads(json_custom.read_text())["selection"]["oncovirus_classification"]["viral_ligand_count"] == 1


def test_classify_ranked_ligands_respects_occurs_in_non_CTA_reference():
    """classify_ranked_ligands must read CandidateEpitope.occurs_in_non_CTA_reference (#1308)."""
    from types import SimpleNamespace
    from vaxrank.candidate_epitope import CandidateEpitope
    from vaxrank.oncovirus import classify_ranked_ligands

    cta_antigen = VaccineAntigen(
        kind=ANTIGEN_KIND_CTA,
        amino_acids="SLLQHLIGL",
        targetable_mask=TargetableMask((AminoAcidInterval(0, 9),)),
        tumor_specificity=TumorSpecificityAttestation(
            status="admitted",
            evidence_kind="cta_expression",
            evidence_source="test",
            patient_specific=True,
        ),
        gene_id="ENSG00000185686",
        source_identifier="PRAME-test",
    )
    cta_only_ep = CandidateEpitope(
        sequence="SLLQHLIGL",
        source_sequence="SLLQHLIGL",
        source_name="PRAME",
        offset=0,
        occurs_in_reference=True,
        occurs_in_non_CTA_reference=False,
    )
    non_cta_self_ep = CandidateEpitope(
        sequence="GILGFVFTL",
        source_sequence="GILGFVFTL",
        source_name="SELF",
        offset=0,
        occurs_in_reference=True,
        occurs_in_non_CTA_reference=True,
    )
    viral_cta_only_ep = CandidateEpitope(
        sequence="YMLDLQPETT",
        source_sequence="YMLDLQPETT",
        source_name="HPV16_E7",
        offset=0,
        occurs_in_reference=True,
        occurs_in_non_CTA_reference=False,
    )

    ranked = [
        (cta_antigen, [SimpleNamespace(antigen=cta_antigen, epitopes=[cta_only_ep, non_cta_self_ep, viral_cta_only_ep])]),
    ]
    result = classify_ranked_ligands(ranked)
    ligands = result["ligands"]

    assert ligands["SLLQHLIGL"]["source"] == "cta"
    assert ligands["SLLQHLIGL"]["target_class"] == "on_target_cta"
    assert ligands["SLLQHLIGL"]["also_matches_host_self"] is False

    assert ligands["GILGFVFTL"]["source"] == "wildtype_self_proteome"
    assert ligands["GILGFVFTL"]["target_class"] == "off_target_wildtype_self"
    assert ligands["GILGFVFTL"]["also_matches_host_self"] is True

    assert ligands["YMLDLQPETT"]["source"] == "viral"
    assert ligands["YMLDLQPETT"]["also_matches_host_self"] is False
    assert result["counts_by_source"] == {
        "cta": 1,
        "wildtype_self_proteome": 1,
        "viral": 1,
    }

