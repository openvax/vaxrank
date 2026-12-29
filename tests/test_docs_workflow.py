"""Regression checks for documentation CI validation and Pages deployment."""

from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent
DOCS_WORKFLOW = ROOT / ".github" / "workflows" / "docs.yml"
TESTS_WORKFLOW = ROOT / ".github" / "workflows" / "tests.yml"


def _load_workflow(path):
    workflow = yaml.safe_load(path.read_text(encoding="utf-8"))
    # PyYAML 1.1 parses bare `on:` as boolean True.
    triggers = workflow.get("on", workflow.get(True))
    return workflow, triggers


def test_docs_workflow_deploys_only_on_main_pushes():
    """Docs Pages workflow deploys on main/master pushes without spawning extra PR jobs."""
    workflow, triggers = _load_workflow(DOCS_WORKFLOW)
    assert set(triggers) == {"push"}
    assert triggers["push"]["branches"] == ["main", "master"]

    deploy_job = workflow["jobs"]["deploy"]
    assert deploy_job["needs"] == "build"
    assert deploy_job["if"] == "github.ref == 'refs/heads/main'"


def test_tests_workflow_validates_strict_docs_build_on_prs():
    """PRs validate strict mkdocs builds on build shard 1/2 while full matrix runs on main."""
    workflow, _ = _load_workflow(TESTS_WORKFLOW)
    assert set(workflow["jobs"]) == {"build", "python-matrix"}
    assert "pull_request" in workflow["jobs"]["python-matrix"]["if"]
    build_steps = workflow["jobs"]["build"]["steps"]
    docs_step = next(step for step in build_steps if step.get("name") == "Build documentation")
    assert "mkdocs build --strict" in docs_step["run"]
    assert "scripts/prepare_docs.py" in docs_step["run"]
