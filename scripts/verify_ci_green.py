"""Verify that GitHub Actions CI passed for HEAD or its exact-tree merged PR.

Used by ``./deploy.sh --ci-verified`` so publishing an already-green release
commit does not wait on local cross-repo pytest locks or spend ~20 minutes
re-running the full suite serially after GitHub Actions already tested all
supported Python versions on the identical Git tree.
"""

from __future__ import annotations

import argparse
from collections.abc import Callable, Iterable, Mapping, Sequence
import itertools
import json
from pathlib import Path
import re
import subprocess
import sys
from typing import Any

import yaml


class CIGateError(RuntimeError):
    """Raised when GitHub CI verification fails or cannot be confirmed."""


def parse_github_slug(remote_url: str) -> str:
    """Extract ``owner/repo`` from a GitHub HTTPS or SSH remote URL."""
    cleaned = remote_url.strip()
    patterns = (
        r"^git@github\.com:(?P<slug>[^/\s]+/[^/\s]+?)(?:\.git)?$",
        r"^(?:https?|ssh)://(?:[^@\s]+@)?github\.com/(?P<slug>[^/\s]+/[^/\s]+?)(?:\.git)?/?$",
    )
    for pattern in patterns:
        match = re.match(pattern, cleaned)
        if match:
            return match.group("slug")
    raise CIGateError(
        f"Cannot verify GitHub CI for non-GitHub remote URL: {remote_url!r}"
    )


def _job_matrix_check_names(job_id: str, job: Mapping[str, Any]) -> tuple[str, ...]:
    """Expand a workflow job into the exact GitHub check-run names it produces."""
    base_name = str(job.get("name") or job_id)
    strategy = job.get("strategy")
    matrix = strategy.get("matrix") if isinstance(strategy, Mapping) else None
    if not isinstance(matrix, Mapping):
        return (base_name,)
    axes: list[list[Any]] = []
    for key, values in matrix.items():
        if key in ("include", "exclude"):
            continue
        if not isinstance(values, list) or not values:
            raise CIGateError(f"Empty matrix axis {key!r} in job {job_id!r}")
        axes.append(values)
    if not axes:
        return (base_name,)
    return tuple(
        f"{base_name} ({', '.join(str(item) for item in combo)})"
        for combo in itertools.product(*axes)
    )


def _job_runs_on_pull_request(job: Mapping[str, Any]) -> bool:
    condition = str(job.get("if") or "")
    return "github.event_name != 'pull_request'" not in condition and (
        'github.event_name != "pull_request"' not in condition
    )


def required_test_check_names(
    repo_root: Path,
    *,
    pull_request: bool = False,
) -> tuple[str, ...]:
    """Read required check-run names from ``.github/workflows/tests.yml``."""
    workflow_path = Path(repo_root) / ".github" / "workflows" / "tests.yml"
    if not workflow_path.is_file():
        raise CIGateError(f"Missing CI workflow file: {workflow_path}")
    workflow = yaml.safe_load(workflow_path.read_text(encoding="utf-8"))
    jobs = workflow.get("jobs") if isinstance(workflow, Mapping) else None
    if not isinstance(jobs, Mapping) or not jobs:
        raise CIGateError(f"Missing jobs mapping in {workflow_path}")
    names: list[str] = []
    for job_id, job in jobs.items():
        if not isinstance(job, Mapping):
            continue
        if pull_request and not _job_runs_on_pull_request(job):
            continue
        names.extend(_job_matrix_check_names(str(job_id), job))
    if not names:
        raise CIGateError(f"No required checks resolved from {workflow_path}")
    return tuple(names)


def evaluate_check_runs(
    check_runs: Iterable[Mapping[str, Any]],
    required_names: Sequence[str],
) -> tuple[bool, list[str]]:
    """Check whether the latest run of every required check succeeded."""
    latest_by_name: dict[str, Mapping[str, Any]] = {}
    for run in check_runs:
        name = run.get("name")
        if not isinstance(name, str):
            continue
        run_id = int(run.get("id", 0))
        prev = latest_by_name.get(name)
        if prev is None or run_id >= int(prev.get("id", 0)):
            latest_by_name[name] = run

    failures: list[str] = []
    for name in required_names:
        run = latest_by_name.get(name)
        if run is None:
            failures.append(f"{name}: missing")
            continue
        status = run.get("status")
        conclusion = run.get("conclusion")
        if status != "completed":
            failures.append(f"{name}: status={status}")
        elif conclusion != "success":
            failures.append(f"{name}: conclusion={conclusion}")
    return (not failures, failures)


def decode_json_stream(raw: str) -> list[Any]:
    """Decode one or more concatenated JSON values (as emitted by ``gh api --paginate``)."""
    decoder = json.JSONDecoder()
    values: list[Any] = []
    idx = 0
    length = len(raw)
    while idx < length:
        while idx < length and raw[idx].isspace():
            idx += 1
        if idx >= length:
            break
        obj, idx = decoder.raw_decode(raw, idx)
        values.append(obj)
    return values


def gh_api_get(
    endpoint: str,
    *,
    paginated_key: str | None = None,
    timeout_seconds: float = 30.0,
) -> Any:
    """Query the GitHub REST API through the authenticated ``gh`` CLI."""
    cmd = ["gh", "api"]
    if paginated_key is not None:
        cmd.append("--paginate")
    cmd.append(endpoint)
    try:
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=timeout_seconds,
            check=False,
        )
    except FileNotFoundError as exc:
        raise CIGateError(
            "gh CLI is required for --ci-verified deploys; install/authenticate gh "
            "or run ./deploy.sh without --ci-verified."
        ) from exc
    except subprocess.TimeoutExpired as exc:
        raise CIGateError(f"gh api timed out querying {endpoint}") from exc
    if result.returncode != 0:
        detail = result.stderr.strip() or result.stdout.strip() or f"exit {result.returncode}"
        raise CIGateError(f"gh api failed for {endpoint}: {detail}")
    if paginated_key is not None:
        merged: list[Any] = []
        for page in decode_json_stream(result.stdout):
            if isinstance(page, Mapping):
                items = page.get(paginated_key, [])
                if isinstance(items, list):
                    merged.extend(items)
        return merged
    return json.loads(result.stdout)


def run_git(repo_root: Path, *args: str) -> str:
    """Run a read-only git command inside ``repo_root`` and return stripped stdout."""
    result = subprocess.run(
        ["git", "-C", str(repo_root), *args],
        capture_output=True,
        text=True,
        check=False,
    )
    if result.returncode != 0:
        detail = result.stderr.strip() or result.stdout.strip()
        raise CIGateError(f"git {' '.join(args)} failed: {detail}")
    return result.stdout.strip()


def verify_head_ci_green(
    repo_root: Path,
    *,
    head: str = "HEAD",
    remote: str = "origin",
    api_get: Callable[..., Any] = gh_api_get,
) -> str:
    """Verify all required GitHub CI checks passed on ``head`` or its exact-tree merged PR.

    Parameters
    ----------
    repo_root : Path
        Root of the local git checkout.
    head : str, optional
        Git revision to verify (defaults to ``"HEAD"``).
    remote : str, optional
        Git remote name pointing at GitHub (defaults to ``"origin"``).
    api_get : callable, optional
        REST query function matching ``gh_api_get`` (injectable for tests).

    Returns
    -------
    str
        Human-readable summary of the verified commit or merged PR and checks.
    """
    repo_path = Path(repo_root)
    head_sha = run_git(repo_path, "rev-parse", f"{head}^{{commit}}")
    head_tree = run_git(repo_path, "rev-parse", f"{head_sha}^{{tree}}")
    slug = parse_github_slug(run_git(repo_path, "remote", "get-url", remote))
    test_checks = required_test_check_names(repo_path, pull_request=False)
    pr_test_checks = required_test_check_names(repo_path, pull_request=True)

    head_runs = api_get(
        f"repos/{slug}/commits/{head_sha}/check-runs?per_page=100",
        paginated_key="check_runs",
    )
    head_ok, head_failures = evaluate_check_runs(head_runs, test_checks)
    if head_ok:
        return (
            f"Verified GitHub CI green on HEAD {head_sha[:12]} "
            f"(tree {head_tree[:12]}): {', '.join(test_checks)}"
        )

    pulls = api_get(f"repos/{slug}/commits/{head_sha}/pulls")
    pr_notes: list[str] = []
    if isinstance(pulls, list):
        for pr in pulls:
            if not isinstance(pr, Mapping) or not pr.get("merged_at"):
                continue
            pr_num = pr.get("number")
            pr_head = pr.get("head")
            pr_head_sha = pr_head.get("sha") if isinstance(pr_head, Mapping) else None
            if not isinstance(pr_head_sha, str) or not pr_head_sha:
                continue
            pr_commit = api_get(f"repos/{slug}/git/commits/{pr_head_sha}")
            pr_tree = (
                pr_commit.get("tree", {}).get("sha")
                if isinstance(pr_commit, Mapping) and isinstance(pr_commit.get("tree"), Mapping)
                else None
            )
            if pr_tree != head_tree:
                pr_notes.append(
                    f"PR #{pr_num} ({pr_head_sha[:12]}) tree "
                    f"{(pr_tree or 'missing')[:12]} != HEAD tree {head_tree[:12]}"
                )
                continue
            pr_required = ("Release version", *pr_test_checks)
            pr_runs = api_get(
                f"repos/{slug}/commits/{pr_head_sha}/check-runs?per_page=100",
                paginated_key="check_runs",
            )
            pr_ok, pr_failures = evaluate_check_runs(pr_runs, pr_required)
            if pr_ok:
                return (
                    f"Verified GitHub CI green on merged PR #{pr_num} "
                    f"({pr_head_sha[:12]}, exact tree match {head_tree[:12]}): "
                    f"{', '.join(pr_required)}"
                )
            pr_notes.append(f"PR #{pr_num} ({pr_head_sha[:12]}): {', '.join(pr_failures)}")

    detail_parts = [f"HEAD {head_sha[:12]}: {', '.join(head_failures)}"]
    if pr_notes:
        detail_parts.append("; ".join(pr_notes))
    else:
        detail_parts.append("no merged PR with matching tree SHA found")
    raise CIGateError(
        "Refusing --ci-verified deploy because GitHub CI is not green for "
        f"{slug}@{head_sha[:12]} ({' | '.join(detail_parts)})."
    )


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", default=".", help="Path to git repository root.")
    parser.add_argument("--head", default="HEAD", help="Git commit to verify.")
    parser.add_argument("--remote", default="origin", help="GitHub remote name.")
    args = parser.parse_args(argv)
    try:
        summary = verify_head_ci_green(
            Path(args.repo_root),
            head=args.head,
            remote=args.remote,
        )
    except CIGateError as error:
        print(f"CI verification failed: {error}", file=sys.stderr)
        return 1
    print(summary, flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
