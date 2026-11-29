#!/usr/bin/env python3
"""Detect and reconcile stale source-root egg-info metadata (#760).

An editable upgrade (e.g. ``pip install -e .`` or ``uv pip install -e .``) can
install a fresh ``.dist-info`` in site-packages while leaving an older ignored
source-root ``vaxrank.egg-info`` visible on ``sys.path`` (via ``cwd``). Because
``importlib.metadata`` scans ``sys.path`` in order, the stale source-root
``egg-info`` shadows the installed ``.dist-info`` and reports a stale package
version and stale ``Requires-Dist`` metadata.

This helper:
- Detects any stale or shadowing source-root ``<package>.egg-info`` directory.
- With ``--reconcile``, removes ONLY an untracked, build-generated
  ``<package>.egg-info`` directory (refusing to delete tracked files or any
  directory containing unexpected/user-authored files).
- With ``--verify-install``, verifies that runtime ``<package>.__version__``,
  visible ``importlib.metadata.distribution(<package>).version``, distribution
  visibility (no duplicate/shadowed metadata), and runtime ``Requires-Dist``
  all match the checkout's ``version.py`` and ``requirements.txt``.
"""

from __future__ import annotations

import argparse
import importlib
import importlib.metadata as importlib_metadata
import re
import shutil
import subprocess
import sys
from pathlib import Path

from packaging.requirements import Requirement

_KNOWN_EGG_INFO_FILES = frozenset({
    "PKG-INFO",
    "SOURCES.txt",
    "dependency_links.txt",
    "entry_points.txt",
    "namespace_packages.txt",
    "native_libs.txt",
    "not-zip-safe",
    "requires.txt",
    "top_level.txt",
    "zip-safe",
})


def normalize_dist_name(name: str) -> str:
    return re.sub(r"[-_.]+", "-", name).lower()


def read_source_version(repo_root: Path, package: str = "vaxrank") -> str:
    version_file = repo_root / package / "version.py"
    text = version_file.read_text(encoding="utf-8")
    match = re.search(r'__version__\s*=\s*["\']([^"\']+)["\']', text)
    if not match:
        raise ValueError(f"Could not parse __version__ from {version_file}")
    return match.group(1)


def parse_requirements_file(path: Path) -> set[str]:
    requirements: set[str] = set()
    if not path.exists():
        return requirements
    for raw_line in path.read_text(encoding="utf-8").splitlines():
        line = raw_line.split("#", 1)[0].strip()
        if not line:
            continue
        requirements.add(_canonical_requirement(line))
    return requirements


def _canonical_requirement(spec: str) -> str:
    req = Requirement(spec)
    req.name = normalize_dist_name(req.name)
    return str(req)


def _distribution_runtime_requirements(dist: importlib_metadata.Distribution) -> set[str]:
    requirements: set[str] = set()
    for raw in dist.requires or ():
        req = Requirement(raw)
        if req.marker is not None and "extra" in str(req.marker):
            continue
        req.name = normalize_dist_name(req.name)
        requirements.add(str(req))
    return requirements


def _egg_info_version(egg_info_dir: Path) -> str | None:
    pkg_info = egg_info_dir / "PKG-INFO"
    if not pkg_info.is_file():
        return None
    for line in pkg_info.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("Version:"):
            return line.split(":", 1)[1].strip()
    return None


def find_source_egg_info_dirs(repo_root: Path, package: str = "vaxrank") -> list[Path]:
    target = normalize_dist_name(package)
    matches: list[Path] = []
    if not repo_root.is_dir():
        return matches
    for entry in sorted(repo_root.iterdir()):
        if not entry.name.endswith(".egg-info"):
            continue
        stem = entry.name[: -len(".egg-info")]
        if normalize_dist_name(stem) == target:
            matches.append(entry)
    return matches


def visible_distributions(
    package: str = "vaxrank",
    search_path: list[str] | None = None,
) -> list[importlib_metadata.Distribution]:
    target = normalize_dist_name(package)
    kwargs = {"path": search_path} if search_path is not None else {}
    found: list[importlib_metadata.Distribution] = []
    for dist in importlib_metadata.distributions(**kwargs):
        dist_name = dist.metadata.get("Name") if dist.metadata else None
        if dist_name and normalize_dist_name(dist_name) == target:
            found.append(dist)
    return found


def _dist_location(dist: importlib_metadata.Distribution) -> Path | None:
    path = getattr(dist, "_path", None)
    if path is None:
        return None
    try:
        return Path(path).resolve()
    except OSError:
        return Path(path)


def _has_tracked_git_files(repo_root: Path, target: Path) -> bool:
    if not (repo_root / ".git").exists():
        return False
    try:
        rel = str(target.relative_to(repo_root))
    except ValueError:
        return True
    proc = subprocess.run(
        ["git", "-C", str(repo_root), "ls-files", "--", rel],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        return True
    return bool(proc.stdout.strip())


def _safe_remove_generated_egg_info(repo_root: Path, egg_info_dir: Path) -> None:
    if egg_info_dir.is_symlink() or not egg_info_dir.is_dir():
        raise RuntimeError(
            f"Refusing to remove {egg_info_dir}: expected a generated egg-info directory."
        )
    if _has_tracked_git_files(repo_root, egg_info_dir):
        raise RuntimeError(
            f"Refusing to remove {egg_info_dir}: contains git-tracked files."
        )
    unexpected = []
    for child in sorted(egg_info_dir.iterdir()):
        if child.is_symlink() or child.is_dir() or child.name not in _KNOWN_EGG_INFO_FILES:
            unexpected.append(child.name)
    if unexpected:
        raise RuntimeError(
            f"Refusing to remove {egg_info_dir}: contains unexpected files {unexpected}."
        )
    shutil.rmtree(egg_info_dir)


def _is_stale_or_shadowing_egg_info(
    egg_info_dir: Path,
    source_version: str,
    expected_reqs: set[str],
    visible: list[importlib_metadata.Distribution],
) -> tuple[bool, str]:
    resolved_egg = egg_info_dir.resolve()
    egg_version = _egg_info_version(egg_info_dir)
    if egg_version != source_version:
        return (
            True,
            f"stale source metadata {egg_info_dir} declares version {egg_version!r} "
            f"(source is {source_version!r})",
        )
    other_dists = [d for d in visible if _dist_location(d) != resolved_egg]
    if other_dists:
        other_desc = ", ".join(
            f"{d.version} ({_dist_location(d)})" for d in other_dists
        )
        return (
            True,
            f"source-root {egg_info_dir} shadows installed distribution(s): {other_desc}",
        )
    if expected_reqs:
        matching = [d for d in visible if _dist_location(d) == resolved_egg]
        if matching:
            actual_reqs = _distribution_runtime_requirements(matching[0])
            if actual_reqs != expected_reqs:
                return (
                    True,
                    f"source-root {egg_info_dir} requirements drift from requirements.txt",
                )
    return False, ""


def check_and_reconcile(
    repo_root: Path,
    *,
    package: str = "vaxrank",
    reconcile: bool = False,
    verify_install: bool = False,
    search_path: list[str] | None = None,
    check_runtime_import: bool = True,
) -> list[str]:
    """Check (and optionally reconcile) editable package metadata.

    Returns a list of human-readable status messages describing any actions
    taken or checks verified. Raises ``RuntimeError`` on unresolvable issues.
    """
    repo_root = repo_root.resolve()
    source_version = read_source_version(repo_root, package=package)
    expected_reqs = parse_requirements_file(repo_root / "requirements.txt")
    effective_path = (
        list(search_path)
        if search_path is not None
        else [str(repo_root), *[p for p in sys.path if p != str(repo_root)]]
    )

    actions: list[str] = []
    visible = visible_distributions(package, search_path=effective_path)
    egg_dirs = find_source_egg_info_dirs(repo_root, package=package)
    problems: list[str] = []

    for egg_dir in egg_dirs:
        stale, reason = _is_stale_or_shadowing_egg_info(
            egg_dir, source_version, expected_reqs, visible
        )
        if not stale:
            continue
        if reconcile:
            _safe_remove_generated_egg_info(repo_root, egg_dir)
            actions.append(f"Removed {reason}")
        else:
            problems.append(
                f"{reason}. Run `./develop.sh` or "
                f"`python3 scripts/check_editable_metadata.py --reconcile` to clean it."
            )

    if problems:
        raise RuntimeError("\n".join(problems))

    visible = visible_distributions(package, search_path=effective_path)

    # Even without a source-root egg-info, catch multiple conflicting visible
    # distributions on sys.path.
    distinct_versions = sorted({d.version for d in visible})
    if len(distinct_versions) > 1:
        locations = ", ".join(f"{d.version} at {_dist_location(d)}" for d in visible)
        raise RuntimeError(
            f"Multiple conflicting {package!r} distributions are visible on sys.path: {locations}"
        )

    if verify_install:
        if not visible:
            raise RuntimeError(
                f"No installed distribution found for {package!r}; run `./develop.sh`."
            )
        selected = visible[0]
        if selected.version != source_version:
            raise RuntimeError(
                f"Visible {package!r} distribution metadata is {selected.version!r} "
                f"(at {_dist_location(selected)}), expected source version {source_version!r}."
            )
        if len(visible) > 1:
            locations = ", ".join(f"{d.version} at {_dist_location(d)}" for d in visible)
            raise RuntimeError(
                f"Expected one visible {package!r} distribution, found {len(visible)}: {locations}"
            )
        if expected_reqs:
            actual_reqs = _distribution_runtime_requirements(selected)
            missing = sorted(expected_reqs - actual_reqs)
            extra = sorted(actual_reqs - expected_reqs)
            if missing or extra:
                details = []
                if missing:
                    details.append(f"missing={missing}")
                if extra:
                    details.append(f"extra={extra}")
                raise RuntimeError(
                    f"Installed {package!r} metadata requirements disagree with requirements.txt "
                    f"({'; '.join(details)})."
                )
        if check_runtime_import:
            mod = importlib.import_module(package)
            runtime_version = getattr(mod, "__version__", None)
            if runtime_version != source_version:
                raise RuntimeError(
                    f"Runtime {package}.__version__ is {runtime_version!r} "
                    f"(from {getattr(mod, '__file__', '?')}), expected {source_version!r}."
                )
        actions.append(
            f"Verified {package} {source_version} metadata and {len(expected_reqs)} "
            f"runtime requirement(s) ({_dist_location(selected)})."
        )

    return actions


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Detect and reconcile stale source-root egg-info metadata."
    )
    parser.add_argument(
        "--repo-root",
        type=Path,
        default=Path(__file__).resolve().parent.parent,
        help="Checkout root directory (default: repository root).",
    )
    parser.add_argument(
        "--package",
        default="vaxrank",
        help="Distribution/package name to verify (default: vaxrank).",
    )
    parser.add_argument(
        "--reconcile",
        action="store_true",
        help="Remove stale/shadowing untracked source-root *.egg-info directories.",
    )
    parser.add_argument(
        "--verify-install",
        action="store_true",
        help="Assert runtime version, single visible distribution version, and requirements.txt parity.",
    )
    args = parser.parse_args(argv)
    try:
        messages = check_and_reconcile(
            args.repo_root,
            package=args.package,
            reconcile=args.reconcile,
            verify_install=args.verify_install,
        )
    except (RuntimeError, ValueError) as error:
        print(f"Editable metadata check failed:\n{error}", file=sys.stderr)
        return 1
    for message in messages:
        print(message)
    return 0


if __name__ == "__main__":
    sys.exit(main())
