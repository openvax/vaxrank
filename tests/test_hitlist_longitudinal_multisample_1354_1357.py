"""Regression tests for #1354-#1357 (Hitlist cache integrity, longitudinal library/interval scoping, multi-sample preflight)."""

from dataclasses import replace
import os
from pathlib import Path
from types import SimpleNamespace

import pyarrow.parquet as pq
import pytest

from vaxrank.cli.arg_parser import parse_vaxrank_args
from vaxrank.cli.entry_point import rna_sample_runs
from vaxrank.longitudinal_support import build_longitudinal_support_view
from vaxrank.ms_lookup import capture_package, verified_evidence_store, verified_package
from vaxrank.rna_support import applicable_rna_support, slice_rna_support

from .test_shared_sequence_rna import (
    OriginalPathMatch,
    RNAFeatureEvidence,
    VaccinePeptide,
    _antigen,
    _measurement,
)


# -- #1354: Hitlist cache binds verification to consumed parquet artifacts --


def test_capture_package_rejects_truncated_or_replaced_observations_on_warm_cache(
    tmp_path, monkeypatch
):
    """Warm verified_package cache must reject truncated or same-schema replaced observations (#1354)."""
    import json
    import pandas as pd
    import pyarrow as pa
    import hitlist.mhc_evidence as mhc_evidence
    from vaxrank.file_digest import file_sha256

    pkg = tmp_path / "pkg"
    native_dir = pkg / "native"
    native_dir.mkdir(parents=True)
    obs_path = native_dir / "observations.parquet"
    orig_table = pa.Table.from_pandas(
        pd.DataFrame(
            [
                {
                    "peptide": "SIINFEKL",
                    "mhc_species": "Homo sapiens",
                    "allele": "HLA-A*02:01",
                    "eligible": True,
                }
            ]
        ),
        preserve_index=False,
    )
    pq.write_table(orig_table, obs_path)
    orig_sha = file_sha256(obs_path)
    manifest = {
        "schema_version": 2,
        "files": {"native/observations.parquet": orig_sha},
    }
    (pkg / "manifest.json").write_text(json.dumps(manifest, sort_keys=True), encoding="utf-8")

    def strict_verify(directory):
        loaded = json.loads((Path(directory) / "manifest.json").read_text(encoding="utf-8"))
        for rel, expected in loaded["files"].items():
            if file_sha256(Path(directory) / rel) != expected:
                raise ValueError(f"MHC package artifact mismatch: {rel}")
        return loaded

    monkeypatch.setattr(mhc_evidence, "verify_mhc_evidence_package", strict_verify)
    verified_package.cache_clear()

    first = capture_package(pkg, ["SIINFEKL"], ["HLA-A*02:01"])
    assert first["source_contract"] == "verified_hitlist_mhc_package"
    assert len(first["species_observations"]["Homo sapiens"]["rows"]) == 1

    original_bytes = obs_path.read_bytes()

    # 1. Truncate observations.parquet to 0 rows without changing manifest.json (warm cache).
    pq.write_table(orig_table.slice(0, 0), obs_path)
    with pytest.raises(ValueError, match="MHC package artifact mismatch"):
        capture_package(pkg, ["SIINFEKL"], ["HLA-A*02:01"])
    # Cold cache raises the identical verification error.
    verified_package.cache_clear()
    with pytest.raises(ValueError, match="MHC package artifact mismatch"):
        capture_package(pkg, ["SIINFEKL"], ["HLA-A*02:01"])

    # Restore and re-warm cache.
    obs_path.write_bytes(original_bytes)
    verified_package.cache_clear()
    warm = capture_package(pkg, ["SIINFEKL"], ["HLA-A*02:01"])
    assert len(warm["species_observations"]["Homo sapiens"]["rows"]) == 1

    # 2. Same-schema replacement with a different peptide on warm cache.
    replaced_rows = [dict(row, peptide="AAAAAAAA") for row in orig_table.to_pylist()]
    pq.write_table(pa.Table.from_pylist(replaced_rows, schema=orig_table.schema), obs_path)
    with pytest.raises(ValueError, match="MHC package artifact mismatch"):
        capture_package(pkg, ["SIINFEKL"], ["HLA-A*02:01"])


def test_evidence_store_warm_cache_rejects_modified_parquet_artifact(tmp_path, monkeypatch):
    """Warm verified_evidence_store cache must reject truncated or replaced bound parquet files (#1354)."""
    import json
    import pandas as pd
    import pyarrow as pa
    import hitlist.evidence_store as evidence_store
    from vaxrank.file_digest import file_sha256

    store_dir = tmp_path / "store"
    typed_dir = store_dir / "typed"
    typed_dir.mkdir(parents=True)
    obs_path = typed_dir / "mhc_observations.parquet"
    orig_table = pa.Table.from_pandas(
        pd.DataFrame(
            [
                {
                    "observation_id": "o1",
                    "peptide_sequence": "SIINFEKL",
                    "mhc_species": "Homo sapiens",
                    "peptide_mhc_restriction": "HLA-A*02:01",
                    "restriction_evidence": "monoallelic",
                }
            ]
        ),
        preserve_index=False,
    )
    pq.write_table(orig_table, obs_path)
    orig_sha = file_sha256(obs_path)
    manifest = {
        "schema_version": 6,
        "package_family": "supporting",
        "files": {"typed/mhc_observations.parquet": orig_sha},
    }
    (store_dir / "manifest.json").write_text(json.dumps(manifest, sort_keys=True), encoding="utf-8")

    class _ParquetBackedStore:
        def __init__(self, directory, manifest_data):
            self.directory = Path(directory)
            self.manifest = manifest_data
            self.bindings = {
                "mhc_positive_ms": (
                    SimpleNamespace(materialized_artifact="typed/mhc_observations.parquet"),
                    (),
                    {},
                )
            }

        def query(self, evidence_type, *, where=None, limit=None):
            assert evidence_type == "mhc_positive_ms"
            return pq.read_table(self.directory / "typed/mhc_observations.parquet").to_pandas()

    def strict_open(directory):
        loaded = json.loads((Path(directory) / "manifest.json").read_text(encoding="utf-8"))
        for rel, expected in loaded["files"].items():
            if file_sha256(Path(directory) / rel) != expected:
                raise ValueError(f"EvidenceStore artifact mismatch: {rel}")
        return _ParquetBackedStore(directory, loaded)

    monkeypatch.setattr(evidence_store.EvidenceStore, "open", staticmethod(strict_open))
    verified_evidence_store.cache_clear()

    first = capture_package(store_dir, ["SIINFEKL"], ["HLA-A*02:01"])
    assert first["source_contract"] == "verified_hitlist_evidence_store"
    assert len(first["species_observations"]["Homo sapiens"]["rows"]) == 1

    original_bytes = obs_path.read_bytes()

    # 1. Truncate bound parquet artifact on warm cache -> rejected identically to cold cache.
    pq.write_table(orig_table.slice(0, 0), obs_path)
    with pytest.raises(ValueError, match="EvidenceStore artifact mismatch"):
        capture_package(store_dir, ["SIINFEKL"], ["HLA-A*02:01"])

    # 2. Restore, re-warm, then same-schema replacement -> rejected on warm cache.
    obs_path.write_bytes(original_bytes)
    verified_evidence_store.cache_clear()
    assert len(capture_package(store_dir, ["SIINFEKL"], ["HLA-A*02:01"])["species_observations"]["Homo sapiens"]["rows"]) == 1
    replaced_rows = [dict(row, peptide_sequence="AAAAAAAA") for row in orig_table.to_pylist()]
    pq.write_table(pa.Table.from_pylist(replaced_rows, schema=orig_table.schema), obs_path)
    with pytest.raises(ValueError, match="EvidenceStore artifact mismatch"):
        capture_package(store_dir, ["SIINFEKL"], ["HLA-A*02:01"])


# -- #1355: longitudinal library join matches both (sample_id, library_id) --


def test_longitudinal_support_matches_both_sample_and_library_scope():
    """Evidence scoped to (S, L1) must never copy counts or qualification to (S, L2) (#1355)."""
    m1 = _measurement(
        "feature-l1",
        [OriginalPathMatch(("RG", "q1", 0), "p1", 80, 160)],
        sample="S",
        library="L1",
    )
    a1 = _antigen("G", "GENE1", "T", "PEPTIDE", (RNAFeatureEvidence(m1, "window", (0, 7)),))
    vp1 = VaccinePeptide(antigen=replace(a1, kind="fusion"))
    items = [
        dict(scope=dict(sample_id="S", library_id=lib, timepoint=tp), input_id=lib, source_format="test")
        for lib, tp in [("L1", "T0"), ("L2", "T1")]
    ]
    patient = SimpleNamespace(input_coverage=dict(original_inputs=items))
    view = build_longitudinal_support_view([("source", [vp1])], patient_info=patient)
    assert view is not None
    row = view["rows"][0]
    by_lib = {cell["library_key"]: cell for cell in row["cells"]}

    assert by_lib["S:L1"]["state"] == "exact_window"
    assert by_lib["S:L1"]["qualified"] is True
    assert "1 reads, 1 fragments" in by_lib["S:L1"]["summary"]
    assert by_lib["S:L2"]["state"] == "unmeasured"
    assert by_lib["S:L2"]["qualified"] is False
    assert row["latest_timepoint_state"] != "qualified"

    # Distinct nonzero counts in L1 vs L2 remain strictly isolated per library.
    m2 = _measurement(
        "feature-l2",
        [
            OriginalPathMatch(("RG", "q2", 0), "p2", 80, 160),
            OriginalPathMatch(("RG", "q3", 0), "p2", 80, 160),
        ],
        sample="S",
        library="L2",
    )
    a_both = _antigen(
        "G",
        "GENE1",
        "T",
        "PEPTIDE",
        (
            RNAFeatureEvidence(m1, "window", (0, 7)),
            RNAFeatureEvidence(m2, "window", (0, 7)),
        ),
    )
    vp_both = VaccinePeptide(antigen=replace(a_both, kind="fusion"))
    view_both = build_longitudinal_support_view([("source", [vp_both])], patient_info=patient)
    assert view_both is not None
    cells_both = {cell["library_key"]: cell for cell in view_both["rows"][0]["cells"]}
    assert cells_both["S:L1"]["summary"] == "1 reads, 1 fragments (exact window)"
    assert cells_both["S:L2"]["summary"] == "2 reads, 2 fragments (exact window)"


# -- #1356: longitudinal support uses interval-aware applicable_rna_support -


def test_longitudinal_support_excludes_partial_subinterval_and_keeps_full_or_rebased():
    """Subinterval [1, 4) on a 7-aa window is not exact window evidence; full and rebased windows are (#1356)."""
    m = _measurement(
        "feature-sub",
        [OriginalPathMatch(("RG", "q1", 0), "p1", 80, 160)],
        sample="S",
        library="L1",
    )
    items = [dict(scope=dict(sample_id="S", library_id="L1", timepoint="T0"), input_id="L1", source_format="test")]
    patient = SimpleNamespace(input_coverage=dict(original_inputs=items))

    # 1. Partial subinterval [1, 4) on a 7-aa candidate -> unmeasured (matches applicable_rna_support == ()).
    a_partial = _antigen("G", "GENE1", "T", "PEPTIDE", (RNAFeatureEvidence(m, "window", (1, 4)),))
    vp_partial = VaccinePeptide(antigen=replace(a_partial, kind="fusion"))
    assert applicable_rna_support(vp_partial.antigen) == ()
    view_partial = build_longitudinal_support_view([("source", [vp_partial])], patient_info=patient)
    assert view_partial is not None
    cell_partial = view_partial["rows"][0]["cells"][0]
    assert cell_partial["state"] == "unmeasured"
    assert cell_partial["qualified"] is False
    assert "exact window" not in cell_partial["summary"]

    # 2. Full window [0, 7) -> exact_window & qualified.
    a_full = _antigen("G", "GENE1", "T", "PEPTIDE", (RNAFeatureEvidence(m, "window", (0, 7)),))
    vp_full = VaccinePeptide(antigen=replace(a_full, kind="fusion"))
    view_full = build_longitudinal_support_view([("source", [vp_full])], patient_info=patient)
    assert view_full is not None
    cell_full = view_full["rows"][0]["cells"][0]
    assert cell_full["state"] == "exact_window"
    assert cell_full["qualified"] is True
    assert "1 reads, 1 fragments (exact window)" in cell_full["summary"]

    # 3. Rebased full window via slice_rna_support from [2, 9) -> [0, 7) -> exact_window & qualified.
    rebased = slice_rna_support((RNAFeatureEvidence(m, "window", (2, 9)),), 2, 9)
    a_rebased = _antigen("G", "GENE1", "T", "PEPTIDE", rebased)
    vp_rebased = VaccinePeptide(antigen=replace(a_rebased, kind="fusion"))
    view_rebased = build_longitudinal_support_view([("source", [vp_rebased])], patient_info=patient)
    assert view_rebased is not None
    cell_rebased = view_rebased["rows"][0]["cells"][0]
    assert cell_rebased["state"] == "exact_window"
    assert cell_rebased["qualified"] is True


# -- #1357: multi-sample CLI preflight rejects cross-sample output -> input -


def test_rna_sample_runs_rejects_cross_sample_output_overwriting_next_input(tmp_path):
    """Cross-sample preflight must reject output paths colliding with any other sample's input (#1357)."""
    (tmp_path / "results").mkdir()
    for name in ("data.vcf", "S.bam", "S_out.bam", "S.json", "S_out.json"):
        (tmp_path / name).touch()

    base_flags = [
        "--vcf", str(tmp_path / "data.vcf"),
        "--bam", str(tmp_path / "S.bam"),
        "--bam", str(tmp_path / "S_out.bam"),
        "--rna-multiple-samples",
        "--mhc-predictor", "random",
        "--mhc-alleles", "H2-Kb",
        "--output-dir", str(tmp_path / "results"),
        "--mhc-allele-status", str(tmp_path / "{sample_id}.json"),
    ]

    # Direct cross-sample collision: S writes S_out.json, which is S_out's --mhc-allele-status input.
    colliding = parse_vaxrank_args(
        base_flags + ["--output-json-file", str(tmp_path / "{sample_id}_out.json")]
    )
    with pytest.raises(ValueError, match="must not overwrite input"):
        rna_sample_runs(colliding)

    # Symlink alias collision: S writes alias_S.json -> S_out.json.
    alias = tmp_path / "alias_S.json"
    os.symlink(tmp_path / "S_out.json", alias)
    aliased = parse_vaxrank_args(
        base_flags + ["--output-json-file", str(tmp_path / "alias_{sample_id}.json")]
    )
    with pytest.raises(ValueError, match="must not overwrite input"):
        rna_sample_runs(aliased)

    # Hardlink alias collision: S writes hard_S.json linked to S_out.json.
    hard_alias = tmp_path / "hard_S.json"
    os.link(tmp_path / "S_out.json", hard_alias)
    hard_aliased = parse_vaxrank_args(
        base_flags + ["--output-json-file", str(tmp_path / "hard_{sample_id}.json")]
    )
    with pytest.raises(ValueError, match="must not overwrite input"):
        rna_sample_runs(hard_aliased)

    # Distinct-path control succeeds cleanly.
    distinct = parse_vaxrank_args(
        base_flags + ["--output-json-file", str(tmp_path / "ranked_{sample_id}.json")]
    )
    runs = rna_sample_runs(distinct)
    assert [r.rna_sample_id for r in runs] == ["S", "S_out"]
    assert Path(runs[0].output_json_file).resolve() != Path(runs[1].mhc_allele_status).resolve()
