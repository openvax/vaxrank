"""Tests for curated oncovirus antigen catalog and ligand_source classification (#258)."""

from pathlib import Path
import re

import pytest

from vaxrank import (
    LigandSourceClassification,
    OncovirusCatalog,
    OncovirusMatch,
    OncovirusProtein,
    VaccineAntigen,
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
