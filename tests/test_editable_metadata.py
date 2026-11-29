"""Regression tests for stale source egg-info detection and reconciliation (#760)."""

import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
SCRIPT_PATH = ROOT / "scripts" / "check_editable_metadata.py"


def _load_module():
    spec = importlib.util.spec_from_file_location("check_editable_metadata", SCRIPT_PATH)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def _make_checkout(tmp_path: Path, *, version: str = "3.48.1", reqs: str = "numpy>=2.0.0,<3.0.0\npandas>=3.0.0,<4.0.0\n"):
    repo = tmp_path / "repo"
    (repo / "demo_pkg").mkdir(parents=True)
    (repo / "demo_pkg" / "__init__.py").write_text(f'__version__ = "{version}"\n', encoding="utf-8")
    (repo / "demo_pkg" / "version.py").write_text(f'__version__ = "{version}"\n', encoding="utf-8")
    (repo / "requirements.txt").write_text(reqs, encoding="utf-8")
    return repo


def _write_egg_info(repo: Path, *, name: str = "demo_pkg", version: str = "3.47.26", reqs: list[str] | None = None):
    egg = repo / f"{name}.egg-info"
    egg.mkdir(parents=True, exist_ok=True)
    (egg / "PKG-INFO").write_text(
        f"Metadata-Version: 2.1\nName: {name}\nVersion: {version}\n",
        encoding="utf-8",
    )
    if reqs is not None:
        (egg / "requires.txt").write_text("\n".join(reqs) + "\n", encoding="utf-8")
    (egg / "top_level.txt").write_text(f"{name}\n", encoding="utf-8")
    return egg


def _write_dist_info(site_packages: Path, *, name: str = "demo_pkg", version: str = "3.48.1", reqs: list[str] | None = None):
    dist = site_packages / f"{name}-{version}.dist-info"
    dist.mkdir(parents=True, exist_ok=True)
    lines = [
        "Metadata-Version: 2.1",
        f"Name: {name}",
        f"Version: {version}",
    ]
    for req in reqs or ():
        lines.append(f"Requires-Dist: {req}")
    (dist / "METADATA").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return dist


def test_stale_source_egg_info_shadowing_current_dist_info_is_detected_and_reconciled(tmp_path):
    """#760: old source egg-info shadowing a fresh editable .dist-info."""
    mod = _load_module()
    repo = _make_checkout(tmp_path, version="3.48.1")
    site_packages = tmp_path / "site-packages"
    site_packages.mkdir()

    egg = _write_egg_info(repo, version="3.47.26", reqs=["numpy>=1.0.0"])
    dist = _write_dist_info(
        site_packages,
        version="3.48.1",
        reqs=["numpy>=2.0.0,<3.0.0", "pandas>=3.0.0,<4.0.0"],
    )
    search_path = [str(repo), str(site_packages)]

    # Before reconciliation, importlib.metadata sees the stale egg-info first.
    seen_before = mod.visible_distributions("demo_pkg", search_path=search_path)
    assert [d.version for d in seen_before] == ["3.47.26", "3.48.1"]

    # Check-only fails fast and names the stale egg-info.
    with pytest.raises(RuntimeError, match="stale source metadata.*3.47.26.*3.48.1"):
        mod.check_and_reconcile(
            repo,
            package="demo_pkg",
            reconcile=False,
            verify_install=False,
            search_path=search_path,
            check_runtime_import=False,
        )
    assert egg.exists()

    # Reconcile removes only the generated stale egg-info and verifies the fresh dist-info.
    messages = mod.check_and_reconcile(
        repo,
        package="demo_pkg",
        reconcile=True,
        verify_install=True,
        search_path=search_path,
        check_runtime_import=False,
    )
    assert not egg.exists()
    assert dist.exists()
    seen_after = mod.visible_distributions("demo_pkg", search_path=search_path)
    assert [d.version for d in seen_after] == ["3.48.1"]
    assert any("Removed stale source metadata" in msg for msg in messages)
    assert any("Verified demo_pkg 3.48.1" in msg for msg in messages)


def test_reconcile_refuses_to_delete_tracked_or_user_authored_files(tmp_path):
    """Never delete git-tracked metadata or unexpected user files inside *.egg-info."""
    mod = _load_module()

    # Case 1: unexpected user file inside egg-info
    repo_user = _make_checkout(tmp_path / "user_case", version="3.48.1")
    egg_user = _write_egg_info(repo_user, version="3.47.26")
    user_note = egg_user / "my_notes.txt"
    user_note.write_text("do not delete\n", encoding="utf-8")
    with pytest.raises(RuntimeError, match="unexpected files.*my_notes.txt"):
        mod.check_and_reconcile(
            repo_user,
            package="demo_pkg",
            reconcile=True,
            search_path=[str(repo_user)],
            check_runtime_import=False,
        )
    assert user_note.exists()

    # Case 2: git-tracked file inside egg-info
    repo_git = _make_checkout(tmp_path / "git_case", version="3.48.1")
    subprocess.run(["git", "init"], cwd=repo_git, check=True, capture_output=True)
    egg_git = _write_egg_info(repo_git, version="3.47.26")
    subprocess.run(
        ["git", "add", "-f", "demo_pkg.egg-info/PKG-INFO"],
        cwd=repo_git,
        check=True,
        capture_output=True,
    )
    with pytest.raises(RuntimeError, match="git-tracked files"):
        mod.check_and_reconcile(
            repo_git,
            package="demo_pkg",
            reconcile=True,
            search_path=[str(repo_git)],
            check_runtime_import=False,
        )
    assert (egg_git / "PKG-INFO").exists()


def test_verify_install_catches_requirements_drift(tmp_path):
    mod = _load_module()
    repo = _make_checkout(tmp_path, version="3.48.1")
    site_packages = tmp_path / "site-packages"
    site_packages.mkdir()
    _write_dist_info(
        site_packages,
        version="3.48.1",
        reqs=["numpy>=2.0.0,<3.0.0", "pandas>=2.0.0,<3.0.0"],
    )
    with pytest.raises(RuntimeError, match="requirements disagree with requirements.txt"):
        mod.check_and_reconcile(
            repo,
            package="demo_pkg",
            reconcile=False,
            verify_install=True,
            search_path=[str(repo), str(site_packages)],
            check_runtime_import=False,
        )


def test_real_repo_requirements_parse_and_cli_roundtrip(tmp_path):
    mod = _load_module()
    reqs = mod.parse_requirements_file(ROOT / "requirements.txt")
    assert any(r.startswith("varcode") for r in reqs)
    assert any(r.startswith("pdfkit") for r in reqs)
    assert mod.read_source_version(ROOT, package="vaxrank")

    # Clean checkout in tmp_path passes preflight check via CLI entrypoint.
    repo = _make_checkout(tmp_path, version="3.48.1")
    proc = subprocess.run(
        [sys.executable, str(SCRIPT_PATH), "--repo-root", str(repo), "--package", "demo_pkg"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stderr
