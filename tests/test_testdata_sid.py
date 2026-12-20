"""The reviewed read allowlist, exact records from openvax-v3, and offline builds."""

from collections import Counter
import gzip
import json
import os
from pathlib import Path
import shutil
import socket
import stat
import time

import osteosarc
from osteosarc import ReadSubset, check_fixtures, digest
from osteosarc.cohort_bundle import record_digest, select_records
from osteosarc.shared import published
from packaging.requirements import Requirement
import pysam
import pytest

from vaxrank.testdata.sid import (
    READS, build_sid_test_data, recipe_directory, sid_test_data, sid_reads, sid_variants)


ROOT = Path(__file__).resolve().parents[1]
RECIPE = recipe_directory()


@pytest.mark.shared_read_cache
def test_test_data_has_only_the_explicit_required_read_records(tmp_path):
    root = sid_test_data()
    provenance = json.loads((root / "provenance.json").read_text())
    runtime = next(Requirement(line) for line in (ROOT / "requirements.txt").read_text().splitlines()
                   if line.startswith("osteosarc"))
    assert provenance["osteosarc_version"] == osteosarc.__version__
    assert runtime.specifier.contains(provenance["osteosarc_version"])
    assert provenance["reads"] == dict(bundle=READS, manifest_sha256=published(READS)["manifest_sha256"])
    plan = json.loads(gzip.decompress((RECIPE / "selection.json.gz").read_bytes()))
    assert provenance["snapshot_id"] == plan["snapshot_id"]
    assert provenance["corrections"] is False
    assert provenance["recipe_files"] == {p.relative_to(RECIPE).as_posix(): digest(p)
                                           for p in RECIPE.rglob("*") if p.is_file()}
    assert len(provenance["sources"]) == 19
    assert all(s["identity"]["url"] == url for url, s in provenance["sources"].items())
    assert len(provenance["cohorts"]) == len(plan["cohorts"]) == 67
    assert sum(len(c["records"]) for c in plan["cohorts"]) == 1840
    built = {c["member"]: c for c in provenance["cohorts"]}
    assert set(built) == {"vaxrank/" + c["path"] for c in plan["cohorts"]}
    read_files = {c["path"] for c in built.values()}
    read_files |= {c["path"] + ".bai" for c in built.values() if c["format"] == "bam"}
    observed_files = {p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file()
                      and p.name.endswith((".bam", ".bai", ".cram", ".crai", ".sam", ".sam.gz",
                                           ".fastq", ".fastq.gz", ".fq", ".fq.gz", ".input.json.gz"))}
    assert observed_files == read_files
    for cohort in plan["cohorts"]:
        local = built["vaxrank/" + cohort["path"]]
        path = root / local["path"]
        if cohort["format"] == "bam":
            with sid_reads(cohort["path"]).open() as bam:
                assert bam.check_index()
                actual = [record_digest(r) for r in bam]
        elif cohort["format"] == "sam.gz":
            sam = tmp_path / "input.sam"
            sam.write_bytes(gzip.decompress(path.read_bytes()))
            with pysam.AlignmentFile(sam) as reads:
                actual = [record_digest(r, text_only=True) for r in reads]
        else:
            data = json.loads(gzip.decompress(path.read_bytes()))
            names = sorted({r["sam"].split("\t")[2] for r in data["original_records"]})
            header = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": n, "LN": 300000000} for n in names]})
            actual = [record_digest(pysam.AlignedSegment.fromstring(r["sam"], header), text_only=True)
                      for r in data["original_records"]]
        assert actual == cohort["records"], cohort["path"]
    # Only indexed-retrieval smoke cases were reduced to one template. The
    # full reviewed context/ranking cohorts remain separately selected.
    shared = json.loads((root / "osteosarc/vaxrank-retrieval-v1/manifest.json").read_text())
    assert len(shared["cases"]) == 49 and shared["original_vaccine_loci"] == 44
    for case in shared["cases"]:
        with sid_reads("osteosarc/vaxrank-retrieval-v1/" + case["bam"]).open() as bam:
            assert len({(r.get_tag("RG") if r.has_tag("RG") else "", r.query_name) for r in bam}) == 1


@pytest.mark.shared_read_cache
def test_build_is_offline_once_the_reads_are_cached(tmp_path, monkeypatch):
    sid_test_data()  # downloads openvax-v3 into the osteosarc cache if needed
    def forbidden(*args, **kwargs):
        raise AssertionError("Network access while building Sid test data")
    monkeypatch.setattr(socket.socket, "connect", forbidden)
    monkeypatch.setattr(socket, "create_connection", forbidden)
    root = build_sid_test_data(tmp_path)
    files = sorted(p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file())
    assert files == sorted(p.relative_to(sid_test_data()).as_posix()
                           for p in sid_test_data().rglob("*") if p.is_file())
    for name in files:
        if name != "provenance.json":
            assert digest(root / name) == digest(sid_test_data() / name), name
    variant, = sid_variants(["MAP2-chr2-209694768"])
    assert variant.allele == ("chr2", 209694768, "CCTGGGCTACTGTGTGTTCAATA", "C")


@pytest.mark.shared_read_cache
def test_materialized_support_files_have_fresh_timestamps(tmp_path, monkeypatch):
    """Old checkout dates must not expire a newly created temporary fixture."""
    import vaxrank.testdata.sid as sid

    recipe = tmp_path / 'recipe'
    shutil.copytree(recipe_directory(), recipe)
    names = ('report_expectations/assembled_antigens.json',
             'osteosarc/protein_reference/protein_reference_manifest.json')
    old = time.time() - 7 * 24 * 60 * 60
    expected = {}
    for name in names:
        source = recipe / 'support' / name
        expected[name] = (source.read_bytes(), stat.S_IMODE(source.stat().st_mode))
        os.utime(source, (old, old))
    monkeypatch.setattr(sid, 'recipe_directory', lambda: recipe)
    destination = tmp_path / 'materialized'
    destination.mkdir()
    # Allow filesystem timestamp rounding without accepting the source age.
    created_after = time.time() - 1
    build_sid_test_data(destination)
    for name in names:
        target = destination / name
        metadata = target.stat()
        assert metadata.st_atime >= created_after
        assert metadata.st_mtime >= created_after
        if hasattr(metadata, 'st_birthtime'):
            assert metadata.st_birthtime >= created_after
        assert (target.read_bytes(), stat.S_IMODE(metadata.st_mode)) == expected[name]


@pytest.mark.shared_read_cache
def test_packaged_cohorts_are_their_openvax_v3_members(monkeypatch):
    """Every built cohort holds exactly its bundle member's records.

    ``check_fixtures`` verifies openvax-v3 in full -- each file's digest and
    size, every pinned record, the BAM indexes -- and then compares each
    cohort against its member as a multiset of SAM text, so a selection that
    dropped, added or duplicated a record fails here. The rest of the suite
    checks our copies against our own recipe; this is the only test that asks
    the bundle whether the recipe still describes it (openvax/vaxrank#522).
    """
    root = sid_test_data()  # downloads openvax-v3 into the osteosarc cache if needed
    def forbidden(*args, **kwargs):
        raise AssertionError("Network access while checking cohorts against openvax-v3")
    monkeypatch.setattr(socket.socket, "connect", forbidden)
    monkeypatch.setattr(socket, "create_connection", forbidden)
    cohorts = json.loads((root / "provenance.json").read_text())["cohorts"]
    # A fusion's SAM lines sit inside its JSON document, not in a read file.
    fixtures = {
        cohort["member"]: (
            {"json": cohort["path"], "pointer": "/original_records"}
            if cohort["format"] == "fusion" else cohort["path"])
        for cohort in cohorts
    }
    assert len(fixtures) == len(cohorts)
    assert check_fixtures(READS, fixtures, root=root) == {}


def test_build_refuses_a_nonempty_destination(tmp_path):
    (tmp_path / "existing").write_text("keep")
    with pytest.raises(ValueError, match="must be empty"):
        build_sid_test_data(tmp_path)
    assert [p.name for p in tmp_path.iterdir()] == ["existing"]


def test_wrong_parent_manifest_fails_before_materializing(tmp_path, monkeypatch):
    import vaxrank.testdata.sid as sid

    monkeypatch.setattr(sid, "published", lambda name: {"manifest_sha256": "a" * 64})
    with pytest.raises(ValueError, match="does not match the published"):
        build_sid_test_data(tmp_path)
    assert not list(tmp_path.iterdir())


def test_exact_selection_preserves_duplicates_and_float_bits(tmp_path):
    header = pysam.AlignmentHeader.from_dict({"HD": {"SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1000}]})
    a = pysam.AlignedSegment.fromstring("selected\t0\tchr1\t11\t60\t4M\t*\t0\t0\tACGT\tIIII", header)
    a.set_tag("rq", 0.123456789, value_type="f")
    b = pysam.AlignedSegment.fromstring("unneeded\t0\tchr1\t12\t60\t4M\t*\t0\t0\tACGT\tIIII", header)
    path = tmp_path / "source.bam"
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        bam.write(a)
        bam.write(a)
        bam.write(b)
    pysam.index(str(path))
    subset = ReadSubset(path, Path(str(path) + ".bai"), {})
    key = record_digest(a)
    cohort = dict(path="selected.bam", format="bam", records=[key, key])
    chosen = select_records(subset, cohort)
    assert Counter(record_digest(r) for r in chosen) == Counter({key: 2})
    # SAM rounds the tag, so a text round trip must not pass a native BAM pin.
    rounded = pysam.AlignedSegment.fromstring(a.to_string(), header)
    assert rounded.to_string() == a.to_string()
    assert record_digest(rounded) != key
    for wanted in ([key], [key, key, key], [record_digest(rounded)]):
        with pytest.raises(ValueError, match="multiplicity changed"):
            select_records(subset, dict(cohort, records=wanted))
