"""Inspect actual distributions and build installed Sid test data offline."""

import gzip
import os
from pathlib import Path, PurePosixPath
import shutil
import subprocess
import sys
import tarfile
import zipfile

import osteosarc
import pytest


ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.shared_read_cache
def test_distributions_include_sid_recipe_and_only_pinned_canine_reads(tmp_path):
    # Build current tracked sources in isolation: ignored build/lib files from
    # earlier releases must not leak into this wheel or mutate the checkout.
    source_root = tmp_path / 'source'
    tracked = subprocess.check_output(
        ['git', 'ls-files', '-z'], cwd=ROOT).decode().split('\0')
    for name in filter(None, tracked):
        path = ROOT / name
        if path.is_file():
            destination = source_root / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(path, destination)
    # Call the PEP 517 backend named by pyproject.toml directly: it needs no
    # `build` package in the test environment and no isolated-environment
    # network access. One hook per interpreter, as a PEP 517 front end does:
    # setuptools leaves distutils command state behind, so a build_wheel call
    # after build_sdist in the same process ignores its output directory.
    for hook in ("build_sdist", "build_wheel"):
        result = subprocess.run([
            sys.executable, "-c",
            "import sys\n"
            "from setuptools import build_meta\n"
            "getattr(build_meta, sys.argv[1])(sys.argv[2])\n",
            hook, str(tmp_path)], cwd=source_root, capture_output=True, text=True)
        assert result.returncode == 0, result.stdout + result.stderr
    sdist_path, = tmp_path.glob("vaxrank-*.tar.gz")
    wheel_path, = tmp_path.glob("vaxrank-*.whl")
    with tarfile.open(sdist_path, "r:gz") as source:
        sdist = {str(PurePosixPath(*PurePosixPath(m.name).parts[1:])): source.extractfile(m).read()
                 for m in source if m.isfile()}
    with zipfile.ZipFile(wheel_path) as source:
        wheel = {name: source.read(name) for name in source.namelist()}
    assert {name for name in wheel if name.endswith('.py')} == {
        path.relative_to(source_root).as_posix()
        for path in (source_root / 'vaxrank').rglob('*.py')}
    assert not any(name.startswith("tests/") for name in sdist)
    assert {"LICENSE", "MANIFEST.in", "pyproject.toml", "requirements.txt", "TEST_DATA.md",
            "vaxrank/testdata/sid.py", "examples/osteosarc_test_data/pin_catalog.py",
            "examples/build_cta_host_reference.py", "examples/wlos0001_tp53/README.md",
            "examples/wlos0001_tp53/run.py"} <= set(sdist)
    assert sdist['examples/build_cta_host_reference.py'] == (
        ROOT / 'examples/build_cta_host_reference.py').read_bytes()
    canine_reads = {
        "examples/wlos0001_tp53/data/wlos0001-tp53.bam",
        "examples/wlos0001_tp53/data/wlos0001-tp53.bam.bai",
    }
    for name in canine_reads:
        assert sdist[name] == (ROOT / name).read_bytes()
        assert name not in wheel
    recipe = ROOT / "vaxrank/testdata/sid-recipe"
    shipped = {p.relative_to(ROOT).as_posix(): p.read_bytes() for p in recipe.rglob("*") if p.is_file()}
    assert shipped
    for name, data in shipped.items():
        assert sdist[name] == wheel[name] == data, name
    for payload in (sdist, wheel):
        for name, data in payload.items():
            if name.endswith((".bam", ".bai", ".cram", ".fastq", ".fastq.gz", ".sam", ".sam.gz", ".zip")):
                if name in canine_reads:
                    assert payload is sdist
                    continue
                # The recipe's fixture SAM headers contain no read records.
                assert name.startswith("vaxrank/testdata/sid-recipe/headers/"), name
                assert all(line.startswith(b"@") for line in gzip.decompress(data).splitlines())
    installed = tmp_path / "installed"
    installed.mkdir()
    with zipfile.ZipFile(wheel_path) as source:
        source.extractall(installed)
    # Import from the extracted wheel outside the checkout with every network
    # connection forbidden: only the cached openvax-v3 reads are available.
    reads = Path(osteosarc.fetch_bundle("openvax-v3"))
    cache = reads.parents[2]
    assert reads.is_relative_to(cache / "osteosarc" / "bundles")
    env = dict(os.environ, PYTHONPATH=str(installed) + os.pathsep + os.environ.get("PYTHONPATH", ""),
               OPENVAX_DATA_CACHE=str(tmp_path / "empty-cache"), OSTEOSARC_CACHE=str(cache))
    script = '''
import json, socket
from pathlib import Path
socket.socket.connect = lambda *a, **k: (_ for _ in ()).throw(AssertionError("network"))
import vaxrank
from vaxrank.testdata.sid import sid_test_data, sid_reads
assert Path(vaxrank.__file__).is_relative_to(Path.cwd() / "installed")
root = sid_test_data()
audit = sorted((root / "osteosarc/construct_audit/rna").glob("*.bam"))
assert len(audit) == 9
for path in audit:
    with sid_reads(path.relative_to(root).as_posix()).open() as bam:
        assert bam.check_index() and bam.count() > 0
m = json.loads((root / "osteosarc/vaxrank-retrieval-v1/manifest.json").read_text())
assert len(m["cases"]) == 49
for case in m["cases"]:
    with sid_reads("osteosarc/vaxrank-retrieval-v1/" + case["bam"]).open() as bam:
        assert bam.check_index() and sum(1 for _ in bam) == case["selected_record_count"]
'''
    result = subprocess.run([sys.executable, "-c", script], cwd=tmp_path, env=env,
                            text=True, capture_output=True)
    assert result.returncode == 0, result.stdout + result.stderr
    assert not (tmp_path / "empty-cache").exists()
