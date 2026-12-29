#!/usr/bin/env python3
"""Select a deterministic, balanced subset of pytest files for one CI shard.

Uses Longest-Processing-Time-first (LPT) bin packing over test-file sizes so
each CI shard imports and collects only its own fraction of ``tests/``, keeping
module-scoped fixtures warm while balancing total wall-clock runtime.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import sys


# Keep pdfkit backend smoke tests on shard 1 so only shard 1 installs wkhtmltopdf.
PINNED_SHARD_ONE_FILES = frozenset({"test_shell_script.py"})


def parse_shard_spec(spec: str) -> tuple[int, int]:
    """Parse a 1-based ``<index>/<total>`` shard specification."""
    cleaned = spec.strip()
    parts = cleaned.split("/")
    if len(parts) != 2 or not all(part.isdigit() for part in parts):
        raise ValueError(
            f"Invalid shard spec {spec!r}; expected '<index>/<total>' (1-based)"
        )
    shard_index, shard_total = int(parts[0]), int(parts[1])
    if shard_total < 1 or not 1 <= shard_index <= shard_total:
        raise ValueError(
            f"Invalid shard spec {spec!r}; expected 1 <= index <= total"
        )
    return shard_index, shard_total


def select_shard_files(
    tests_dir: Path,
    shard_index: int,
    shard_total: int,
) -> list[str]:
    """Partition ``tests/test_*.py`` across ``shard_total`` balanced shards."""
    if shard_total < 1 or not 1 <= shard_index <= shard_total:
        raise ValueError(
            f"Invalid shard {shard_index}/{shard_total}; expected 1 <= index <= total"
        )
    root = Path(tests_dir)
    files = sorted(root.rglob("test_*.py"))
    if shard_total == 1:
        return [str(path) for path in files]

    bins: list[list[Path]] = [[] for _ in range(shard_total)]
    loads = [0 for _ in range(shard_total)]

    pinned = [path for path in files if path.name in PINNED_SHARD_ONE_FILES]
    unpinned = [path for path in files if path.name not in PINNED_SHARD_ONE_FILES]

    for path in pinned:
        bins[0].append(path)
        loads[0] += path.stat().st_size

    # Deterministic LPT packing by file size (tie-broken by path).
    unpinned.sort(key=lambda path: (-path.stat().st_size, str(path)))
    for path in unpinned:
        target = min(range(shard_total), key=lambda idx: (loads[idx], idx))
        bins[target].append(path)
        loads[target] += path.stat().st_size

    return sorted(str(path) for path in bins[shard_index - 1])


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("shard", help="1-based shard spec like 1/3.")
    parser.add_argument(
        "--tests-dir",
        default="tests",
        help="Path to the tests directory (default: tests).",
    )
    args = parser.parse_args(argv)
    try:
        shard_index, shard_total = parse_shard_spec(args.shard)
        selected = select_shard_files(Path(args.tests_dir), shard_index, shard_total)
    except ValueError as error:
        print(f"Shard selection failed: {error}", file=sys.stderr)
        return 2
    for path in selected:
        print(path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
