"""Regression tests for #1345 (explicit LOH schema, report naming, YAML) and #1346 (TSV/metadata compaction)."""

from dataclasses import dataclass
import json
from types import SimpleNamespace
import yaml
import pandas as pd

from mhctools.pred import Prediction
from topiary import read_tsv

from vaxrank.candidate_epitope import CandidateEpitope
from vaxrank.epitope_dataset import (
    CONSTANT_COLUMNS_FIELD,
    SHARED_SELECTION_GRAPHS_FIELD,
    EpitopeDataset,
    read_table,
)
from vaxrank.input_scope import InputProvenance, InputScope, provenance_columns
from vaxrank.native_serialization import from_native_json, to_native_json
from vaxrank.report import make_csv_report, new_columns
from vaxrank.tumor_board import (
    build_tumor_board_report,
    load_tumor_board_overrides,
    write_tumor_board_report,
)
from vaxrank.vaccine_antigen import SelfReferenceMatch
from vaxrank.vaccine_peptide import VaccinePeptide


@dataclass(frozen=True)
class _FakeSource:
    short_description: str
    gene_names: tuple[str, ...]
    contig: str = "7"
    original_start: int = 140753336
    original_ref: str = "A"
    original_alt: str = "T"


def test_constant_provenance_columns_and_shared_selection_graphs_roundtrip(tmp_path):
    """Constant provenance columns lift out of TSV rows and shared source_graphs deduplicate (#1346)."""
    scope = InputScope(
        patient_id="P1",
        sample_id="S1",
        reference_assembly="GRCh38",
        annotation="ensembl:115",
        mhc_alleles=("HLA-A*01:01", "HLA-B*08:01"),
    )
    prov = InputProvenance(
        input_id="vcf_bam:abc",
        source_format="vcf_bam",
        path="/long/path/to/inputs/" + ("x" * 200),
        scope=scope,
        content_sha256="a" * 64,
    )
    mc = {
        "estimate_type": "ml_predicted",
        "status": "available",
        "unit": "nM",
        "transform": "linear",
    }
    self_match = SelfReferenceMatch(
        peptide="SIINFEKL", occurs=False, antigen_kind="mutation"
    )
    epitopes = [
        CandidateEpitope(
            sequence=f"SIINFEK{ch}",
            source_sequence="AAASIINFEKLBBB",
            offset=i,
            prediction_id=f"pred:{i}",
            predictions=(
                Prediction(
                    kind="pMHC_affinity",
                    peptide=f"SIINFEK{ch}",
                    allele="HLA-A*01:01",
                    predictor_name="mhcflurry",
                    predictor_version="2.5.45",
                    value=50.0,
                    score=0.9,
                    percentile_rank=0.2,
                    measurement_context=mc,
                ),
            ),
            per_allele_scores={"HLA-A*01:01": 0.9},
            patient_alleles=("HLA-A*01:01",),
            input_provenance=prov,
            self_reference_match=self_match,
        )
        for i, ch in enumerate("ABCDEF")
    ]
    dataset = EpitopeDataset.from_predictions(epitopes)
    pcols = provenance_columns(prov)
    for col, val in pcols.items():
        dataset.result.df[col] = val
    big_graph = to_native_json({"payload": "G" * 4000})
    dataset.selection["construct_assembly"] = {
        "peptide": {"products": to_native_json([]), "source_graph": big_graph},
        "mrna": {"products": to_native_json([]), "source_graph": big_graph},
    }

    path = tmp_path / "compact.tsv.gz"
    dataset.save(path)

    raw_table = read_tsv(path)
    meta = raw_table.extra["vaxrank_epitope_dataset"]
    assert CONSTANT_COLUMNS_FIELD in meta
    assert "input_provenance_json" in meta[CONSTANT_COLUMNS_FIELD]
    assert "input_provenance_json" not in raw_table.df.columns
    assert SHARED_SELECTION_GRAPHS_FIELD in meta
    assert len(meta[SHARED_SELECTION_GRAPHS_FIELD]) == 1

    # read_table and EpitopeDataset.load transparently restore all lifted columns in order.
    restored_table = read_table(path)
    assert "input_provenance_json" in restored_table.df.columns
    assert (restored_table.df["input_provenance_json"] == pcols["input_provenance_json"]).all()

    loaded = EpitopeDataset.load(path)
    assert list(loaded.epitopes) == epitopes
    assert loaded.selection["construct_assembly"]["peptide"]["source_graph"] == big_graph
    assert loaded.selection["construct_assembly"]["mrna"]["source_graph"] == big_graph
    assert list(loaded.result.df.columns[: len(dataset.result.df.columns)]) == list(
        dataset.result.df.columns
    )
    # Measurement context cells must round-trip and never alias across rows.
    assert (
        loaded.result.df.iloc[0]["measurement_context"]
        == dataset.result.df.iloc[0]["measurement_context"]
    )
    for k, v in mc.items():
        assert loaded.result.df.iloc[0]["measurement_context"][k] == v
    loaded.result.df.iloc[0]["measurement_context"]["status"] = "mutated"
    assert loaded.result.df.iloc[1]["measurement_context"]["status"] == "available"


def test_tumor_board_report_explicit_loh_masking_yaml_and_ranked_csv_alleles(tmp_path):
    """Explicit masked/mask_reason/active_mhc_alleles fields and YAML report output (#1345)."""
    seq = "AAAAAAAAASIINFEKLAAAAAAAA"
    source = _FakeSource(
        short_description="chr7 g.140753336A>T",
        gene_names=("BRAF",),
    )
    fragment = SimpleNamespace(
        amino_acids=seq,
        gene_name="BRAF",
        mutant_amino_acid_start_offset=9,
        mutant_amino_acid_end_offset=10,
        n_alt_reads=20,
        n_ref_reads=10,
        n_overlapping_reads=30,
        n_alt_reads_supporting_protein_sequence=20,
        supporting_reference_transcripts=(),
    )
    ep_active = CandidateEpitope(
        sequence="SIINFEKL",
        source_sequence=seq,
        offset=9,
        overlaps_mutation=True,
        overlaps_targetable=True,
        predictions=(
            Prediction(
                kind="pMHC_affinity",
                peptide="SIINFEKL",
                allele="HLA-A*01:01",
                predictor_name="mhcflurry",
                predictor_version="2.5.45",
                value=35.0,
                score=0.92,
                percentile_rank=0.1,
            ),
        ),
        per_allele_scores={"HLA-A*01:01": 0.92},
        patient_alleles=("HLA-A*01:01", "HLA-B*08:01"),
    )
    ep_masked = CandidateEpitope(
        sequence="IINFEKLA",
        source_sequence=seq,
        offset=10,
        overlaps_mutation=True,
        overlaps_targetable=True,
        predictions=(
            Prediction(
                kind="pMHC_affinity",
                peptide="IINFEKLA",
                allele="HLA-B*08:01",
                predictor_name="mhcflurry",
                predictor_version="2.5.45",
                value=40.0,
                score=0.0,
                percentile_rank=0.2,
            ),
        ),
        per_allele_scores={"HLA-B*08:01": 0.0},
        patient_alleles=("HLA-A*01:01", "HLA-B*08:01"),
    )
    vp = VaccinePeptide(
        mutant_protein_fragment=fragment,
        epitopes=[ep_active, ep_masked],
        combined_score_expr="sqrt(max(n_alt_reads, 1)) * target_epitope_score",
    )
    mhc_status = {
        "schema": "vaxrank.mhc_allele_status_audit.v1",
        "masked_alleles": ["HLA-B*08:01"],
        "alleles": [
            {
                "allele": "HLA-B*08:01",
                "effective_status": "lost",
                "dna_status": "lost",
                "rna_status": "unknown",
                "loss_mechanism": "dna_loh",
                "badge": "MHC-LOH",
                "masked": True,
                "caveats": [],
            }
        ],
    }

    report = build_tumor_board_report(
        [(source, [vp])],
        patient_id="COLO829",
        mhc_alleles=["HLA-A*01:01", "HLA-B*08:01"],
        mhc_allele_status=mhc_status,
    )
    cand = report["candidates"][0]
    mhc_layer = cand["tumor_evolution_and_mhc"]
    assert mhc_layer["active_mhc_alleles"] == ["HLA-A*01:01"]
    assert mhc_layer["masked_mhc_alleles"] == ["HLA-B*08:01"]

    by_seq = {e["sequence"]: e for e in cand["immunogenicity_and_geometry"]["top_epitopes"]}
    assert by_seq["SIINFEKL"]["masked"] is False
    assert by_seq["SIINFEKL"]["mask_reason"] is None
    assert by_seq["SIINFEKL"]["active_alleles"] == ["HLA-A*01:01"]
    assert by_seq["IINFEKLA"]["masked"] is True
    assert by_seq["IINFEKLA"]["mask_reason"] == "dna_loh"
    assert by_seq["IINFEKLA"]["masked_alleles"] == ["HLA-B*08:01"]

    # YAML report round-trip
    yaml_path = tmp_path / "tumor_board_report.yaml"
    write_tumor_board_report(report, yaml_path)
    parsed_yaml = yaml.safe_load(yaml_path.read_text(encoding="utf-8"))
    assert parsed_yaml["patient_id"] == "COLO829"
    assert parsed_yaml["candidates"][0]["tumor_evolution_and_mhc"]["active_mhc_alleles"] == [
        "HLA-A*01:01"
    ]

    # YAML overrides bundle loading
    ov_path = tmp_path / "overrides.yaml"
    ov_path.write_text(
        yaml.safe_dump(
            {
                "schema": "vaxrank.tumor_board_overrides.v1",
                "dossier_sha256": report["dossier_sha256"],
                "reviewer_id": "itb-reviewer",
                "reviewer_kind": "human",
                "decisions": [
                    {
                        "candidate_id": cand["candidate_id"],
                        "decision": "Accept",
                        "rationale": "Active HLA-A*01:01 binder retained after LOH.",
                        "cited_evidence_keys": ["tumor_evolution_and_mhc.active_mhc_alleles"],
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    loaded_ov = load_tumor_board_overrides(ov_path)
    assert loaded_ov.reviewer_id == "itb-reviewer"
    assert len(loaded_ov.decisions) == 1

    # ranked.csv includes explicit active_mhc_alleles and masked_mhc_alleles columns
    assert "active_mhc_alleles" in new_columns()
    assert "masked_mhc_alleles" in new_columns()
    csv_path = tmp_path / "ranked.csv"
    make_csv_report(
        [(source, [vp])],
        csv_report_path=str(csv_path),
        mhc_allele_status=mhc_status,
    )
    ranked_df = pd.read_csv(csv_path)
    assert ranked_df.loc[0, "active_mhc_alleles"] == "HLA-A*01:01"
    assert ranked_df.loc[0, "masked_mhc_alleles"] == "HLA-B*08:01"


def test_native_serialization_supports_serializable_2_escaped_dict_and_enum():
    """serializable 2.0.0 escaped dicts and Enum encodings decode cleanly."""
    from varcode.protein_completeness import ProteinCompleteness

    encoded_enum = json.dumps(
        {
            "__class__": {
                "__module__": "varcode.protein_completeness",
                "__name__": "ProteinCompleteness",
            },
            "__member__": "START_TO_STOP",
        }
    )
    assert from_native_json(encoded_enum, ProteinCompleteness) is ProteinCompleteness.START_TO_STOP

    escaped_dict = json.dumps(
        {
            "__class__": {"__module__": "builtins", "__name__": "dict"},
            "__value__": [["__class__", "literal_value"], ["k", 123]],
        }
    )
    assert from_native_json(escaped_dict, dict) == {"__class__": "literal_value", "k": 123}


def test_multi_source_dictionary_encoded_columns_and_per_input_selection_graph_dedup(tmp_path):
    """Multi-source datasets (nuniq == 2) dictionary-encode heavy TSV columns and share repeated graph inputs."""
    from vaxrank.epitope_dataset import SHARED_TABLE_COLUMNS_FIELD

    scope = InputScope(
        patient_id="P1",
        sample_id="S1",
        reference_assembly="GRCh38",
        annotation="ensembl:115",
        mhc_alleles=("HLA-A*01:01",),
    )
    prov_a = InputProvenance(
        input_id="vcf_bam:a",
        source_format="vcf_bam",
        path="/work/coding.vcf.gz; " + ("a" * 100),
        scope=scope,
        content_sha256="a" * 64,
    )
    prov_b = InputProvenance(
        input_id="fusions:b",
        source_format="fusions",
        path="/work/fusions.tsv; " + ("b" * 100),
        scope=scope,
        content_sha256="b" * 64,
    )
    mc_aff = {"estimate_type": "ml_predicted", "status": "available", "unit": "nM", "transform": "linear"}
    mc_proc = {"estimate_type": "ml_predicted", "status": "available", "unit": None, "transform": None}
    self_match = SelfReferenceMatch(peptide="SIINFEKL", occurs=False, antigen_kind="mutation")
    epitopes = [
        CandidateEpitope(
            sequence=f"SIINFEK{ch}",
            source_sequence="AAASIINFEKLBBB",
            offset=i,
            prediction_id=f"pred:{i}",
            predictions=(
                Prediction(
                    kind="pMHC_affinity",
                    peptide=f"SIINFEK{ch}",
                    allele="HLA-A*01:01",
                    predictor_name="mhcflurry",
                    predictor_version="2.5.45",
                    value=50.0,
                    score=0.9,
                    percentile_rank=0.2,
                    measurement_context=mc_aff,
                ),
                Prediction(
                    kind="antigen_processing",
                    peptide=f"SIINFEK{ch}",
                    allele="",
                    predictor_name="mhcflurry",
                    predictor_version="2.5.45",
                    score=0.7,
                    measurement_context=mc_proc,
                ),
            ),
            per_allele_scores={"HLA-A*01:01": 0.9},
            patient_alleles=("HLA-A*01:01",),
            input_provenance=prov_a if i < 3 else prov_b,
            self_reference_match=self_match,
        )
        for i, ch in enumerate("ABCDEF")
    ]
    dataset = EpitopeDataset.from_predictions(epitopes)
    pcols_a = provenance_columns(prov_a)
    pcols_b = provenance_columns(prov_b)
    n_rows = len(dataset.result.df)
    half = n_rows // 2
    for col in pcols_a:
        dataset.result.df[col] = [pcols_a[col]] * half + [pcols_b[col]] * (n_rows - half)

    # Distinct peptide vs mrna source_graphs sharing heavy `inputs` entries
    shared_input = {"antigen": "AG1", "payload": "Z" * 3000}
    pep_graph = to_native_json({"assembly_decisions": ["pep"], "inputs": [shared_input], "products": ["p1"]})
    mrna_graph = to_native_json({"assembly_decisions": ["mrna"], "inputs": [shared_input], "products": ["m1"]})
    dataset.selection["construct_assembly"] = {
        "peptide": {"products": to_native_json([]), "source_graph": pep_graph},
        "mrna": {"products": to_native_json([]), "source_graph": mrna_graph},
    }

    path = tmp_path / "multi.tsv.gz"
    dataset.save(path)

    raw_table = read_tsv(path)
    meta = raw_table.extra["vaxrank_epitope_dataset"]
    assert SHARED_TABLE_COLUMNS_FIELD in meta
    assert "input_provenance_json" in meta[SHARED_TABLE_COLUMNS_FIELD]
    assert "measurement_context" in meta[SHARED_TABLE_COLUMNS_FIELD]
    assert len(meta[SHARED_TABLE_COLUMNS_FIELD]["input_provenance_json"]) == 2
    assert set(raw_table.df["input_provenance_json"].tolist()) == {0, 1}
    assert SHARED_SELECTION_GRAPHS_FIELD in meta
    assert len(meta[SHARED_SELECTION_GRAPHS_FIELD]) == 1

    loaded = EpitopeDataset.load(path)
    assert list(loaded.epitopes) == epitopes
    assert loaded.result.df["input_provenance_json"].tolist() == dataset.result.df["input_provenance_json"].tolist()
    assert json.loads(loaded.selection["construct_assembly"]["peptide"]["source_graph"]) == json.loads(pep_graph)
    assert json.loads(loaded.selection["construct_assembly"]["mrna"]["source_graph"]) == json.loads(mrna_graph)
    # Restored dict cells must not alias across rows.
    loaded.result.df.iloc[0]["measurement_context"]["status"] = "mutated"
    assert loaded.result.df.iloc[2]["measurement_context"]["status"] == "available"
