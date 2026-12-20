"""Regression checks for documentation CI triggers and cancellation (#748, #1136)."""

from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent
DOCS_WORKFLOW = ROOT / ".github" / "workflows" / "docs.yml"


def _load_docs_workflow():
    workflow = yaml.safe_load(DOCS_WORKFLOW.read_text(encoding="utf-8"))
    # PyYAML 1.1 parses bare `on:` as boolean True.
    triggers = workflow.get("on", workflow.get(True))
    return workflow, triggers


def test_docs_workflow_triggers_on_retarget_and_ready_for_review():
    """#748: retargeting a stacked PR to main/master or marking ready must run Docs."""
    workflow, triggers = _load_docs_workflow()
    pr_trigger = triggers["pull_request"]
    assert pr_trigger["branches"] == ["main", "master"]
    assert set(pr_trigger["types"]) == {
        "opened",
        "synchronize",
        "reopened",
        "edited",
        "ready_for_review",
    }

    build_if = workflow["jobs"]["build"]["if"]
    assert "github.event_name != 'pull_request'" in build_if
    assert "github.event.pull_request.state == 'open'" in build_if

    deploy_job = workflow["jobs"]["deploy"]
    assert deploy_job["needs"] == "build"
    assert deploy_job["if"] == "github.ref == 'refs/heads/main'"


def test_skipped_pr_edits_cannot_cancel_an_eligible_docs_build():
    """A description edit starts a workflow but must never claim the PR's build slot."""
    workflow, _ = _load_docs_workflow()
    assert "concurrency" not in workflow
    build = workflow["jobs"]["build"]
    assert "github.event.action != 'edited' || github.event.changes.base != null" in build["if"]
    concurrency = build["concurrency"]
    assert concurrency["group"] == "${{ github.workflow }}-${{ github.event.pull_request.number || github.run_id }}"
    assert concurrency["cancel-in-progress"] == "${{ github.event_name == 'pull_request' }}"
