"""Regression tests for #1345 (explicit LOH schema, report naming, YAML) and #1346 (TSV/metadata compaction)."""

from dataclasses import dataclass
import json
from types import SimpleNamespace
import yaml
import pandas as pd

from mhctools.pred import Prediction
from topiary import read_parquet, read_tsv

from vaxrank.candidate_epitope import CandidateEpitope
from vaxrank.epitope_dataset import (
    EpitopeDataset,
    read_table,
)
from vaxrank.legacy_epitope_tsv import (
    CONSTANT_COLUMN_ORDER_FIELD,
    CONSTANT_COLUMNS_FIELD,
    SHARED_TABLE_COLUMNS_FIELD,
    restore_legacy_v1_table_columns,
)
from vaxrank.text_io import DATASET_METADATA_V2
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

    for ext, raw_reader in ((".parquet", read_parquet), (".tsv.gz", read_tsv)):
        path = tmp_path / f"compact{ext}"
        dataset.save(path)

        raw_table = raw_reader(path)
        assert DATASET_METADATA_V2 in raw_table.extra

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
    """Multi-source v2 datasets compact provenance & selection graphs across Parquet and TSV."""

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

    for ext, raw_reader in ((".parquet", read_parquet), (".tsv.gz", read_tsv)):
        path = tmp_path / f"multi{ext}"
        dataset.save(path)

        raw_table = raw_reader(path)
        assert DATASET_METADATA_V2 in raw_table.extra
        # Zstd-compressed v2 envelope keeps repeated provenance + selection graphs tiny.
        assert len(raw_table.extra[DATASET_METADATA_V2]) < len(pep_graph) + len(mrna_graph)

        loaded = EpitopeDataset.load(path)
        assert list(loaded.epitopes) == epitopes
        assert loaded.result.df["input_provenance_json"].tolist() == dataset.result.df["input_provenance_json"].tolist()
        assert json.loads(loaded.selection["construct_assembly"]["peptide"]["source_graph"]) == json.loads(pep_graph)
        assert json.loads(loaded.selection["construct_assembly"]["mrna"]["source_graph"]) == json.loads(mrna_graph)
        # Restored dict cells must not alias across rows.
        loaded.result.df.iloc[0]["measurement_context"]["status"] = "mutated"
        assert loaded.result.df.iloc[2]["measurement_context"]["status"] == "available"


def test_restore_constant_and_shared_columns_emits_no_fragmentation_warning(tmp_path):
    """Restoring 100+ legacy v1 constant/shared columns emits no PerformanceWarning (#1364)."""
    import warnings
    from vaxrank.text_io import DATASET_METADATA
    from topiary import TopiaryResult

    n_rows = 4
    base_data: dict[str, object] = {
        "peptide": [f"SIINFEK{c}" for c in "ABCD"],
        "allele": ["HLA-A*02:01"] * n_rows,
        "kind": ["pMHC_affinity"] * n_rows,
        "value": [10.0, 20.0, 30.0, 40.0],
    }
    shared_cols_meta: dict[str, list[object]] = {}
    for idx in range(110):
        col = f"shared_col_{idx:03d}"
        base_data[col] = [0, 1, 0, 1]
        shared_cols_meta[col] = [f"val_a_{idx}", f"val_b_{idx}"]
    constant_cols_meta: dict[str, object] = {}
    for idx in range(140):
        col = f"const_col_{idx:03d}"
        if idx % 4 == 0:
            constant_cols_meta[col] = None
        elif idx % 4 == 1:
            constant_cols_meta[col] = f"constant_{idx}"
        elif idx % 4 == 2:
            constant_cols_meta[col] = {"k": idx, "status": "ok"}
        else:
            constant_cols_meta[col] = idx

    expected_order = list(base_data.keys()) + list(constant_cols_meta.keys())
    result = TopiaryResult(pd.DataFrame(base_data))
    result.extra = {
        DATASET_METADATA: {
            CONSTANT_COLUMNS_FIELD: constant_cols_meta,
            SHARED_TABLE_COLUMNS_FIELD: shared_cols_meta,
            CONSTANT_COLUMN_ORDER_FIELD: expected_order,
        }
    }

    with warnings.catch_warnings():
        warnings.simplefilter("error", pd.errors.PerformanceWarning)
        restore_legacy_v1_table_columns(result)

    assert list(result.df.columns) == expected_order
    assert result.df["const_col_000"].isna().all()
    assert result.df["const_col_001"].tolist() == ["constant_1"] * n_rows
    assert result.df["const_col_002"].iloc[0] == {"k": 2, "status": "ok"}
    result.df["const_col_002"].iloc[0]["status"] = "changed"
    assert result.df["const_col_002"].iloc[1]["status"] == "ok"
    assert result.df["const_col_003"].tolist() == [3] * n_rows
    assert result.df["shared_col_109"].tolist() == [
        "val_a_109", "val_b_109", "val_a_109", "val_b_109"
    ]


def test_write_tumor_board_report_yaml_handles_ordereddict_and_replay(tmp_path):
    """YAML tumor board emission normalizes OrderedDict/tuple/NumPy values across primary and replay runs (#1366)."""
    from collections import OrderedDict
    from enum import StrEnum
    import numpy as np
    from vaxrank.cli.entry_point import run_cli

    class _Status(StrEnum):
        READY = "ready"

    raw_report = OrderedDict([
        ("schema", "vaxrank.tumor_board_dossier.v1"),
        ("patient_id", "COLO829_UNC_LOH"),
        ("purity_evidence", OrderedDict([
            ("value", np.float64(1.0)),
            ("source", "cli:--tumor-purity"),
            ("modality", "dna"),
            ("ci", None),
            ("flags", ("calibrated", _Status.READY)),
            ("count", np.int64(3)),
            ("ok", np.bool_(True)),
            ("missing", np.float64(float("nan"))),
        ])),
    ])
    yaml_path = tmp_path / "direct.yaml"
    write_tumor_board_report(raw_report, yaml_path)
    loaded_yaml = yaml.safe_load(yaml_path.read_text(encoding="utf-8"))
    assert loaded_yaml["purity_evidence"] == {
        "value": 1.0,
        "source": "cli:--tumor-purity",
        "modality": "dna",
        "ci": None,
        "flags": ["calibrated", "ready"],
        "count": 3,
        "ok": True,
        "missing": None,
    }

    # End-to-end 2-step primary -> --external-input replay with --mhc-loh-alleles
    # and YAML tumor board report (#1366).
    seq = "AAAAAAAAASIINFEKLAAAAAAAA"
    lens_tsv = tmp_path / "patient.lens.tsv"
    lens_tsv.write_text(
        "allele\tpeptide\tnetmhcpan_4.1b.score_el\tnetmhcpan_4.1b.perc_rank_el\t"
        "netmhcpan_4.1b.score_ba\tnetmhcpan_4.1b.perc_rank_ba\tnetmhcpan_4.1b.aff_nm\t"
        "mhcflurry_2.1.1.aff\tmhcflurry_2.1.1.aff_perc\tmhcflurry_2.1.1.pres_score\t"
        "mhcflurry_2.1.1.pres_perc\tantigen_source\tmut_aa_pos\tvariant_coords\t"
        "gene_name\ttpm\tpep_context\tsnv_ref_allele\tsnv_alt_allele\t"
        "indel_ref_allele\tindel_alt_allele\n"
        f"HLA-A01:01\tSIINFEKL\t0.92\t0.3\t0.85\t0.5\t35.0\t"
        f"40.0\t0.4\t0.9\t0.2\tSNV\t10\tchr7:140753336:A:T\t"
        f"BRAF\t50.0\t{seq}\tA\t[T]\t\t\n"
        f"HLA-B08:01\tSIINFEKL\t0.88\t0.4\t0.80\t0.6\t45.0\t"
        f"50.0\t0.5\t0.85\t0.3\tSNV\t10\tchr7:140753336:A:T\t"
        f"BRAF\t50.0\t{seq}\tA\t[T]\t\t\n",
        encoding="utf-8",
    )
    saved_path = tmp_path / "all-five" / "epitopes.tsv.gz"
    primary_yaml = tmp_path / "all-five" / "tumor_board_report.yaml"
    run_cli([
        "--external-input", str(lens_tsv),
        "--output-patient-id", "COLO829",
        "--output-epitopes", str(saved_path),
        "--output-tumor-board-report", str(primary_yaml),
        "--tumor-purity", "1.0",
        "--no-processing-aware-annotation",
        "--force-overwrite",
        "--log-path", str(tmp_path / "primary.log"),
    ])
    assert yaml.safe_load(primary_yaml.read_text(encoding="utf-8"))["candidates"]

    # Confirm step 1 saved clonality + purity metadata that deserializes with
    # OrderedDict containers when replayed from epitopes.tsv.gz.
    ds = EpitopeDataset.load(saved_path)
    assert ds.selection.get("clonality")

    replay_yaml = tmp_path / "unc-loh" / "tumor_board_report.yaml"
    replay_csv = tmp_path / "unc-loh" / "ranked.csv"
    run_cli([
        "--external-input", str(saved_path),
        "--external-policy", "keep",
        "--mhc-loh-alleles", "HLA-B*08:01",
        "--output-patient-id", "COLO829_UNC_LOH",
        "--output-csv", str(replay_csv),
        "--output-tumor-board-report", str(replay_yaml),
        "--no-output-epitopes",
        "--no-processing-aware-annotation",
        "--force-overwrite",
        "--log-path", str(tmp_path / "replay.log"),
    ])
    replayed = yaml.safe_load(replay_yaml.read_text(encoding="utf-8"))
    assert replayed["patient_id"] == "COLO829_UNC_LOH"
    assert replayed["mhc_allele_status"]["masked_alleles"] == ["HLA-B*08:01"]
    assert replayed["candidates"]
    assert replayed["candidates"][0]["tumor_evolution_and_mhc"]["active_mhc_alleles"] == [
        "HLA-A*01:01"
    ]


def test_window_source_summary_and_native_decode_preserve_shared_alternatives():
    """Sliced antigens share one source summary dict and decoded archives keep alternatives shared."""
    from vaxrank.native_serialization import WindowAuditArchive, from_native_repr, to_native_repr
    from vaxrank.vaccine_antigen import (
        AminoAcidInterval,
        TargetableMask,
        TumorSpecificityAttestation,
        VaccineAntigen,
    )
    from vaxrank.window_selection import _antigen_source_summary

    antigen = VaccineAntigen(
        kind="CTA",
        amino_acids="M" + "ACDEFGHIKLMNPQRSTVWY" * 4,
        targetable_mask=TargetableMask((AminoAcidInterval(0, 81),)),
        tumor_specificity=TumorSpecificityAttestation(
            status="admitted",
            evidence_kind="cta_expression",
            evidence_source="OncoRef",
        ),
        gene_name="PRAME",
        gene_id="ENSG00000185686",
        transcript_ids=("ENST00000398743",),
        protein_ids=("ENSP00000381726",),
        species="Homo sapiens",
        source_identifier="patient-001:ENSG00000185686",
        source_metadata=(("canonical_gene_id", "ENSG00000185686"), ("tier", "1")),
    )
    slice_a = antigen.sliced(0, 25)
    slice_b = antigen.sliced(5, 30)
    assert slice_a.source_metadata is not slice_b.source_metadata
    cache = {}
    summary_a = _antigen_source_summary(slice_a, cache)
    summary_b = _antigen_source_summary(slice_b, cache)
    assert summary_a is summary_b

    alternatives = [
        {
            "sequence": antigen.amino_acids[i:i + 15],
            "parent_window": {"sequence": antigen.amino_acids, "start": i, "end": i + 15},
            "source": summary_a,
            "combined_score": float(100 - i),
        }
        for i in range(12)
    ]
    payload = {
        "selected_regions": [
            {"window_selection": {"alternatives": alternatives}},
            {"window_selection": {"alternatives": alternatives}},
        ]
    }
    compacted = WindowAuditArchive.compact_copy(to_native_repr(payload))
    decoded = from_native_repr(compacted, dict)
    alts_0 = decoded["selected_regions"][0]["window_selection"]["alternatives"]
    alts_1 = decoded["selected_regions"][1]["window_selection"]["alternatives"]
    assert alts_0 is alts_1
    assert alts_0[0]["source"] is alts_0[1]["source"]


