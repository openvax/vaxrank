# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest


@pytest.fixture(autouse=True)
def isolate_pytest_options(monkeypatch):
    """Each nested test.sh invocation controls its own worker settings."""
    for name in ("PYTEST_ADDOPTS", "TEST_SH_AUTO_WORKERS", "PER_WORKER_GB", "TEST_SH_MAX", "TEST_SH_MIN"):
        monkeypatch.delenv(name, raising=False)


def _write_fake_python(path):
    path.write_text(
        "#!" + sys.executable + "\n"
        "import json, os, sys\n"
        "if sys.argv[1:] == ['-c', 'import sys; print(sys.executable)']:\n"
        "    print(os.path.abspath(sys.argv[0]))\n"
        "    sys.exit(0)\n"
        "with open(os.environ['PYTHON_LOG'], 'a', encoding='utf-8') as log:\n"
        "    log.write(json.dumps(sys.argv[1:]) + '\\n')\n",
        encoding="utf-8",
    )
    path.chmod(0o755)


def test_deploy_rejects_non_release_branch():
    repo_root = Path(__file__).resolve().parents[1]
    env = os.environ.copy()
    env["VAXRANK_DEPLOY_BRANCH"] = "yaml-config"
    result = subprocess.run(
        ["bash", "deploy.sh", "--dry-run"],
        cwd=repo_root,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 1
    assert "only allowed from main or master" in result.stderr


@pytest.mark.parametrize(
    ("script", "extra_args", "expected_calls"),
    [
        (
            "lint.sh",
            [],
            [
                ["-m", "ruff", "check", "vaxrank", "tests", "release_deploy.py", "release_upload.py",
                 "check_release_version.py", "scripts/verify_ci_green.py", "examples/osteosarc_read_corpus"],
                ["-m", "ty", "check", "--python", "{python}", "--error-on-warning"],
            ],
        ),
        ("test.sh", ["-q"], [["-m", "pytest", "tests", "-q"]]),
    ],
)
def test_quality_scripts_use_the_configured_python(
        tmp_path, script, extra_args, expected_calls):
    repo_root = Path(__file__).resolve().parents[1]
    fake_python = tmp_path / "release-python"
    log_path = tmp_path / "python-args"
    _write_fake_python(fake_python)
    env = os.environ.copy()
    env.update(PYTHON=str(fake_python), PYTHON_LOG=str(log_path))

    subprocess.run(
        ["bash", script, *extra_args],
        cwd=repo_root,
        env=env,
        check=True,
    )

    calls = [json.loads(line) for line in log_path.read_text(encoding="utf-8").splitlines()]
    expected = [
        [arg.format(python=str(fake_python.resolve())) for arg in call]
        for call in expected_calls
    ]
    assert calls == expected


def test_quality_scripts_prefer_the_active_environment_over_local_venv(
        tmp_path):
    repo_root = Path(__file__).resolve().parents[1]
    active_venv = tmp_path / "active-venv"
    fake_python = active_venv / "bin" / "python"
    fake_python.parent.mkdir(parents=True)
    log_path = tmp_path / "python-args"
    _write_fake_python(fake_python)
    env = os.environ.copy()
    env.pop("PYTHON", None)
    env.update(VIRTUAL_ENV=str(active_venv), PYTHON_LOG=str(log_path))

    subprocess.run(
        ["bash", "lint.sh"],
        cwd=repo_root,
        env=env,
        check=True,
    )

    calls = [json.loads(line) for line in log_path.read_text(encoding="utf-8").splitlines()]
    assert calls[0][:3] == ["-m", "ruff", "check"]
    assert calls[1] == ["-m", "ty", "check", "--python", str(fake_python.resolve()), "--error-on-warning"]


@pytest.mark.parametrize("arguments,valid", [
    (["--dry-run"], True),
    (["--dry-run", "1.0.0"], True),
    (["v1.0.0", "--dry-run"], True),
    (["--dry-run", "1.0.1"], False),
    (["--dry-run", "v1.0.1"], False),
    (["1.0.1"], False),
    (["v1.0.1"], False),
])
def test_deploy_version_arguments_never_mutate_git(tmp_path, arguments, valid):
    """Exercise real version reads and local/remote refs without package services."""
    repo_root = Path(__file__).resolve().parents[1]
    repo = tmp_path / "checkout"
    repo.mkdir()
    remote = tmp_path / "origin.git"

    def git(*args):
        return subprocess.run(
            ["git", *args], cwd=repo, check=True, capture_output=True,
            text=True).stdout

    git("init", "-b", "main")
    git("init", "--bare", str(remote))
    git("config", "user.name", "Deploy Test")
    git("config", "user.email", "deploy-test@example.invalid")
    for filename in ("deploy.sh", "lint.sh", "test.sh"):
        shutil.copy2(repo_root / filename, repo / filename)
    (repo / "scripts").mkdir()
    shutil.copy2(
        repo_root / "scripts" / "check_editable_metadata.py",
        repo / "scripts" / "check_editable_metadata.py",
    )
    (repo / "vaxrank").mkdir()
    version_path = repo / "vaxrank/version.py"
    version_path.write_text('__version__ = "1.0.0"\n', encoding="utf-8")
    git("add", ".")
    git("commit", "--no-gpg-sign", "-m", "Initial release")
    git("remote", "add", "origin", str(remote))
    git("push", "-u", "origin", "main")
    before = (version_path.read_bytes(), git("show-ref"), git("ls-remote", "origin"))

    fake_python = tmp_path / "release-python"
    python_log = tmp_path / "python-log"
    fake_python.write_text(
        "#!" + sys.executable + "\n"
        "import os, sys\n"
        "if sys.argv[1:] == ['-']:\n"
        "    os.execv(sys.executable, [sys.executable, '-'])\n"
        "if sys.argv[1:] == ['-c', 'import sys; print(sys.executable)']:\n"
        "    print(os.path.abspath(sys.argv[0]))\n"
        "    sys.exit(0)\n"
        "with open(os.environ['PYTHON_LOG'], 'a') as log:\n"
        "    log.write(' '.join(sys.argv[1:]) + '\\n')\n"
        "if sys.argv[1:2] in (['release_deploy.py'], ['scripts/check_editable_metadata.py']):\n"
        "    sys.exit(0)\n"
        "if sys.argv[1:3] not in (['-m', 'pip'], ['-m', 'build'], "
        "['-m', 'ruff'], ['-m', 'ty'], ['-m', 'pytest']):\n"
        "    sys.exit('Unexpected package publication command')\n",
        encoding="utf-8")
    fake_python.chmod(0o755)
    env = dict(os.environ, PYTHON=str(fake_python), PYTHON_LOG=str(python_log))
    env.pop("VAXRANK_DEPLOY_BRANCH", None)
    result = subprocess.run(
        ["bash", "deploy.sh", *arguments], cwd=repo, env=env,
        capture_output=True, text=True, check=False)

    assert (version_path.read_bytes(), git("show-ref"), git("ls-remote", "origin")) == before
    assert git("status", "--porcelain") == ""
    if valid:
        assert result.returncode == 0, result.stderr
        commands = python_log.read_text().splitlines()
        assert any(
            command.startswith("scripts/check_editable_metadata.py --repo-root ")
            for command in commands
        )
        assert "release_deploy.py --project vaxrank --version 1.0.0 --dry-run" in commands
        assert any(command.startswith("-m ruff check") for command in commands)
        assert any(command.startswith("-m ty check") for command in commands)
        assert any(command.startswith("-m pytest tests") for command in commands)
    else:
        assert result.returncode == 1, result.stderr
        assert "does not match vaxrank/version.py (1.0.0)" in result.stderr
        assert "Bump the version in a PR" in result.stderr
        assert not python_log.exists()


@pytest.mark.parametrize("status", [0, 1])
@pytest.mark.parametrize("explicit_root", [False, True])
def test_test_script_owns_only_its_automatic_temp_root(tmp_path, status, explicit_root):
    fake_python = tmp_path / "python"
    fake_python.write_text(
        '#!/bin/sh\n'
        'printf "%s" "$PYTEST_DEBUG_TEMPROOT" > "$PYTHON_LOG"\n'
        'touch "$PYTEST_DEBUG_TEMPROOT/evidence"\n'
        'exit "$TEST_STATUS"\n')
    fake_python.chmod(0o755)
    env = os.environ.copy()
    env.pop("PYTEST_DEBUG_TEMPROOT", None)
    env.update(PYTHON=str(fake_python), PYTHON_LOG=str(tmp_path / "root"),
               TMPDIR=str(tmp_path), TEST_STATUS=str(status))
    if explicit_root:
        supplied = tmp_path / "supplied"
        supplied.mkdir()
        env["PYTEST_DEBUG_TEMPROOT"] = str(supplied)
    result = subprocess.run(
        ["bash", "test.sh"], cwd=Path(__file__).resolve().parents[1],
        env=env, capture_output=True, text=True)
    root = Path((tmp_path / "root").read_text())
    assert result.returncode == status
    assert (root / "evidence").exists() == (explicit_root or status != 0)
    if explicit_root:
        assert root == supplied
    else:
        assert root.parent == tmp_path
        assert root.name.startswith("vaxrank-pytest.")


@pytest.mark.parametrize("bad_args", [
    ["-n", "auto"],
    ["-nauto"],
    ["--numprocesses=logical"],
    ["-n", "99"],
])
def test_test_script_refuses_unsafe_xdist_worker_overrides(tmp_path, bad_args):
    repo_root = Path(__file__).resolve().parents[1]
    env = dict(os.environ, TEST_SH_MAX="1", TEST_SH_MIN="1", TEST_SH_ALLOW_CONCURRENT="1")
    result = subprocess.run(
        ["bash", "test.sh", *bad_args],
        cwd=repo_root,
        env=env,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 64
    assert "refusing -n" in result.stderr


@pytest.mark.parametrize("via_environment", [False, True])
def test_test_script_disables_worker_restarts_for_safe_xdist_run(tmp_path, via_environment):
    repo_root = Path(__file__).resolve().parents[1]
    fake_python = tmp_path / "release-python"
    log_path = tmp_path / "python-args"
    _write_fake_python(fake_python)
    env = dict(
        os.environ,
        PYTHON=str(fake_python),
        PYTHON_LOG=str(log_path),
        TEST_SH_MAX="2",
        TEST_SH_MIN="1",
        TEST_SH_ALLOW_CONCURRENT="1",
    )
    worker_args = ["-n", "1"]
    if via_environment:
        env["PYTEST_ADDOPTS"] = " ".join(worker_args)
        worker_args = []
    subprocess.run(
        ["bash", "test.sh", *worker_args, "-q"],
        cwd=repo_root,
        env=env,
        check=True,
    )
    calls = [json.loads(line) for line in log_path.read_text(encoding="utf-8").splitlines()]
    assert calls == [["-m", "pytest", "tests", "--max-worker-restart=0", *worker_args, "-q"]]


def test_deploy_ci_verified_runs_verify_ci_green_and_skips_local_pytest(tmp_path):
    """./deploy.sh --ci-verified runs lint + verify_ci_green.py instead of re-running local ./test.sh."""
    repo_root = Path(__file__).resolve().parents[1]
    repo = tmp_path / "checkout"
    repo.mkdir()
    remote = tmp_path / "origin.git"

    def git(*args):
        return subprocess.run(
            ["git", *args], cwd=repo, check=True, capture_output=True, text=True
        ).stdout

    git("init", "-b", "main")
    git("init", "--bare", str(remote))
    git("config", "user.name", "Deploy Test")
    git("config", "user.email", "deploy-test@example.invalid")
    for filename in ("deploy.sh", "lint.sh", "test.sh"):
        shutil.copy2(repo_root / filename, repo / filename)
    (repo / "scripts").mkdir()
    for script_name in ("check_editable_metadata.py", "verify_ci_green.py"):
        shutil.copy2(repo_root / "scripts" / script_name, repo / "scripts" / script_name)
    (repo / "vaxrank").mkdir()
    (repo / "vaxrank/version.py").write_text('__version__ = "1.0.0"\n', encoding="utf-8")
    git("add", ".")
    git("commit", "--no-gpg-sign", "-m", "Initial release")
    git("remote", "add", "origin", str(remote))
    git("push", "-u", "origin", "main")

    fake_python = tmp_path / "release-python"
    python_log = tmp_path / "python-log"
    fake_python.write_text(
        "#!" + sys.executable + "\n"
        "import os, sys\n"
        "if sys.argv[1:] == ['-']:\n"
        "    os.execv(sys.executable, [sys.executable, '-'])\n"
        "if sys.argv[1:] == ['-c', 'import sys; print(sys.executable)']:\n"
        "    print(os.path.abspath(sys.argv[0]))\n"
        "    sys.exit(0)\n"
        "with open(os.environ['PYTHON_LOG'], 'a') as log:\n"
        "    log.write(' '.join(sys.argv[1:]) + '\\n')\n"
        "if sys.argv[1:2] in (['release_deploy.py'], ['scripts/check_editable_metadata.py'], "
        "['scripts/verify_ci_green.py']):\n"
        "    sys.exit(0)\n"
        "if sys.argv[1:3] not in (['-m', 'pip'], ['-m', 'ruff'], ['-m', 'ty']):\n"
        "    sys.exit('Unexpected command: ' + ' '.join(sys.argv[1:]))\n",
        encoding="utf-8",
    )
    fake_python.chmod(0o755)
    env = dict(os.environ, PYTHON=str(fake_python), PYTHON_LOG=str(python_log))
    env.pop("VAXRANK_DEPLOY_BRANCH", None)
    result = subprocess.run(
        ["bash", "deploy.sh", "--dry-run", "--ci-verified"],
        cwd=repo,
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    commands = python_log.read_text(encoding="utf-8").splitlines()
    assert any(c.startswith("scripts/verify_ci_green.py --repo-root ") for c in commands)
    assert not any(c.startswith("-m pytest") for c in commands)
    assert "release_deploy.py --project vaxrank --version 1.0.0 --dry-run" in commands


def test_test_script_lock_timeout_reports_holder_and_exits_75(tmp_path):
    """OPENVAX_TEST_LOCK_TIMEOUT fails fast with holder metadata instead of blocking forever."""
    import fcntl

    repo_root = Path(__file__).resolve().parents[1]
    lock_file = tmp_path / "openvax-test.lock"
    lock_file.write_text("pid=99999 repo=topiary started=23:04:59\n", encoding="utf-8")
    fake_python = tmp_path / "release-python"
    _write_fake_python(fake_python)
    env = os.environ.copy()
    for key in ("CI", "GITHUB_ACTIONS", "OPENVAX_TEST_LOCK_OWNER"):
        env.pop(key, None)
    env.update(
        PYTHON=str(fake_python),
        PYTHON_LOG=str(tmp_path / "log"),
        OPENVAX_TEST_LOCK_FILE=str(lock_file),
        OPENVAX_TEST_LOCK_TIMEOUT="0.2",
        TEST_SH_ALLOW_CONCURRENT="0",
    )
    # The memory and CPU budget must be sampled only after obtaining the lock.
    probe = tmp_path / "getconf"
    probe.write_text('#!/bin/sh\nif [ "$1" = "_NPROCESSORS_ONLN" ]; then touch "$PROBED"; fi\necho 4\n')
    probe.chmod(0o755)
    env["PROBED"] = str(tmp_path / "probed")
    env["PATH"] = str(tmp_path) + os.pathsep + env["PATH"]
    with open(lock_file, "r+", encoding="utf-8") as handle:
        fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        result = subprocess.run(
            ["bash", "test.sh"],
            cwd=repo_root,
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
    assert not Path(env["PROBED"]).exists()
    assert result.returncode == 75
    assert "pid=99999 repo=topiary started=23:04:59" in result.stderr
    assert "--ci-verified" in result.stderr


def test_test_script_prunes_stale_temp_roots_keeping_latest(tmp_path):
    """test.sh prunes older vaxrank-pytest.* leftovers while preserving newest N and unrelated dirs."""
    repo_root = Path(__file__).resolve().parents[1]
    stale_1 = tmp_path / "vaxrank-pytest.old001"
    stale_2 = tmp_path / "vaxrank-pytest.old002"
    stale_3 = tmp_path / "vaxrank-pytest.old003"
    unrelated = tmp_path / "other-temp-dir"
    for idx, folder in enumerate((stale_1, stale_2, stale_3, unrelated), start=1):
        folder.mkdir()
        (folder / "marker").write_text("x", encoding="utf-8")
        os.utime(folder, (1_700_000_000 + idx * 10, 1_700_000_000 + idx * 10))

    fake_python = tmp_path / "release-python"
    _write_fake_python(fake_python)
    env = os.environ.copy()
    for key in ("CI", "GITHUB_ACTIONS", "OPENVAX_TEST_LOCK_OWNER", "PYTEST_DEBUG_TEMPROOT"):
        env.pop(key, None)
    env.update(
        PYTHON=str(fake_python),
        PYTHON_LOG=str(tmp_path / "log"),
        TMPDIR=str(tmp_path),
        OPENVAX_TEST_LOCK_FILE=str(tmp_path / "prune.lock"),
        TEST_SH_ALLOW_CONCURRENT="0",
        VAXRANK_KEEP_FAILED_TEMPROOTS="1",
    )
    subprocess.run(["bash", "test.sh"], cwd=repo_root, env=env, check=True)
    assert not stale_1.exists()
    assert not stale_2.exists()
    assert stale_3.exists()
    assert unrelated.exists()


def test_verify_ci_green_checks_direct_head_and_exact_tree_merged_pr(tmp_path):
    """verify_head_ci_green accepts direct green HEAD or exact-tree merged PR and rejects mismatches."""
    import importlib.util

    repo_root = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location(
        "verify_ci_green", repo_root / "scripts" / "verify_ci_green.py"
    )
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    assert mod.parse_github_slug("git@github.com:openvax/vaxrank.git") == "openvax/vaxrank"
    assert mod.parse_github_slug("https://github.com/openvax/vaxrank.git") == "openvax/vaxrank"
    with pytest.raises(mod.CIGateError):
        mod.parse_github_slug("/tmp/local-bare-repo.git")

    repo = tmp_path / "repo"
    repo.mkdir()
    (repo / ".github" / "workflows").mkdir(parents=True)
    shutil.copy2(
        repo_root / ".github" / "workflows" / "tests.yml",
        repo / ".github" / "workflows" / "tests.yml",
    )

    def git(*args):
        return subprocess.run(
            ["git", *args], cwd=repo, check=True, capture_output=True, text=True
        ).stdout.strip()

    git("init", "-b", "main")
    git("config", "user.name", "CI Test")
    git("config", "user.email", "ci-test@example.invalid")
    git("remote", "add", "origin", "git@github.com:openvax/vaxrank.git")
    git("add", ".")
    git("commit", "--no-gpg-sign", "-m", "Commit")
    head_sha = git("rev-parse", "HEAD")
    head_tree = git("rev-parse", "HEAD^{tree}")
    required = mod.required_test_check_names(repo)
    assert required == (
        "build (3.12, 1/3)",
        "build (3.12, 2/3)",
        "build (3.12, 3/3)",
        "python-matrix (3.11)",
        "python-matrix (3.13)",
        "python-matrix (3.14)",
    )
    pr_required = mod.required_test_check_names(repo, pull_request=True)
    assert pr_required == ("build (3.12, 1/3)", "build (3.12, 2/3)", "build (3.12, 3/3)")

    # 1. Direct HEAD green (including newer rerun superseding an earlier failure).
    direct_runs = [
        {"id": 1, "name": "build (3.12, 1/3)", "status": "completed", "conclusion": "failure"},
        {"id": 2, "name": "build (3.12, 1/3)", "status": "completed", "conclusion": "success"},
        {"id": 3, "name": "build (3.12, 2/3)", "status": "completed", "conclusion": "success"},
        {"id": 4, "name": "build (3.12, 3/3)", "status": "completed", "conclusion": "success"},
        {"id": 5, "name": "python-matrix (3.11)", "status": "completed", "conclusion": "success"},
        {"id": 6, "name": "python-matrix (3.13)", "status": "completed", "conclusion": "success"},
        {"id": 7, "name": "python-matrix (3.14)", "status": "completed", "conclusion": "success"},
    ]
    summary = mod.verify_head_ci_green(repo, api_get=lambda ep, **_kw: direct_runs)
    assert f"HEAD {head_sha[:12]}" in summary

    # 2. HEAD push still pending, but squash-merged PR has bit-for-bit identical tree & PR shards green.
    pr_sha = "a" * 40
    pr_runs = [
        {"id": 10, "name": "Release version", "status": "completed", "conclusion": "success"},
        {"id": 11, "name": "build (3.12, 1/3)", "status": "completed", "conclusion": "success"},
        {"id": 12, "name": "build (3.12, 2/3)", "status": "completed", "conclusion": "success"},
        {"id": 13, "name": "build (3.12, 3/3)", "status": "completed", "conclusion": "success"},
    ]

    def api_pr_match(ep, **_kw):
        if f"/commits/{head_sha}/check-runs" in ep:
            return [{"id": 1, "name": "build (3.12, 1/3)", "status": "in_progress", "conclusion": None}]
        if f"/commits/{head_sha}/pulls" in ep:
            return [{"number": 1367, "merged_at": "2026-12-28T03:00:00Z", "head": {"sha": pr_sha}}]
        if f"/git/commits/{pr_sha}" in ep:
            return {"tree": {"sha": head_tree}}
        if f"/commits/{pr_sha}/check-runs" in ep:
            return pr_runs
        raise AssertionError(f"Unexpected endpoint {ep}")

    pr_summary = mod.verify_head_ci_green(repo, api_get=api_pr_match)
    assert "merged PR #1367" in pr_summary
    assert head_tree[:12] in pr_summary

    # 3. Tree mismatch between PR head and HEAD must fail loudly.
    def api_tree_mismatch(ep, **_kw):
        if f"/git/commits/{pr_sha}" in ep:
            return {"tree": {"sha": "f" * 40}}
        return api_pr_match(ep, **_kw)

    with pytest.raises(mod.CIGateError, match="tree .* != HEAD tree"):
        mod.verify_head_ci_green(repo, api_get=api_tree_mismatch)

    # 4. Missing or failed check on both HEAD and PR must fail loudly.
    def api_missing_shard(ep, **_kw):
        if f"/commits/{pr_sha}/check-runs" in ep:
            return [r for r in pr_runs if r["name"] != "build (3.12, 3/3)"]
        return api_pr_match(ep, **_kw)

    with pytest.raises(mod.CIGateError, match=r"build \(3\.12, 3/3\): missing"):
        mod.verify_head_ci_green(repo, api_get=api_missing_shard)


@pytest.mark.parametrize("max_workers,expect_xdist", [(1, False), (2, True)])
def test_test_script_auto_workers_respects_memory_and_max_cap(
    tmp_path, max_workers, expect_xdist
):
    """TEST_SH_AUTO_WORKERS=1 enables bounded xdist only when cap/memory allow >1 worker."""
    repo_root = Path(__file__).resolve().parents[1]
    fake_python = tmp_path / "release-python"
    log_path = tmp_path / "python-args"
    _write_fake_python(fake_python)
    env = dict(
        os.environ,
        PYTHON=str(fake_python),
        PYTHON_LOG=str(log_path),
        PER_WORKER_GB="0.1",
        RAM_RESERVE_GB="0",
        TEST_SH_MIN="1",
        TEST_SH_MAX=str(max_workers),
        TEST_SH_AUTO_WORKERS="1",
        TEST_SH_ALLOW_CONCURRENT="1",
    )
    subprocess.run(["bash", "test.sh", "-q"], cwd=repo_root, env=env, check=True)
    calls = [json.loads(line) for line in log_path.read_text(encoding="utf-8").splitlines()]
    assert len(calls) == 1
    if expect_xdist and os.cpu_count() and os.cpu_count() >= 4:
        assert calls[0] == [
            "-m", "pytest", "tests", "-n", "2", "--dist", "loadscope",
            "--max-worker-restart=0", "-q",
        ]
    else:
        assert calls[0] == ["-m", "pytest", "tests", "-q"]


def test_publish_workflow_uses_oidc_trusted_publishing_and_ci_verification():
    """publish.yml requires the protected pypi environment, OIDC token, and CI verification."""
    import yaml

    repo_root = Path(__file__).resolve().parents[1]
    workflow = yaml.safe_load(
        (repo_root / ".github" / "workflows" / "publish.yml").read_text(encoding="utf-8")
    )
    job = workflow["jobs"]["publish"]
    assert job["if"] == "github.ref == 'refs/heads/main'"
    assert job["environment"]["name"] == "pypi"
    assert job["permissions"]["id-token"] == "write"
    steps = job["steps"]
    assert any("scripts/verify_ci_green.py" in str(step.get("run", "")) for step in steps)
    assert any(
        str(step.get("uses", "")).startswith("pypa/gh-action-pypi-publish@")
        for step in steps
    )


def test_select_test_shard_partitions_all_test_files_and_pins_shell_script(tmp_path):
    """select_test_shard.py partitions every test_*.py file disjointly and pins test_shell_script.py to shard 1."""
    import importlib.util

    repo_root = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location(
        "select_test_shard", repo_root / "scripts" / "select_test_shard.py"
    )
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    shards = [set(mod.select_shard_files(repo_root / "tests", idx, 3)) for idx in (1, 2, 3)]
    all_files = {str(p) for p in (repo_root / "tests").rglob("test_*.py")}
    assert shards[0].isdisjoint(shards[1])
    assert shards[0].isdisjoint(shards[2])
    assert shards[1].isdisjoint(shards[2])
    assert shards[0] | shards[1] | shards[2] == all_files
    assert all(len(s) > 0 for s in shards)
    assert str(repo_root / "tests" / "test_shell_script.py") in shards[0]

    with pytest.raises(ValueError, match="Invalid shard spec"):
        mod.parse_shard_spec("4/3")




