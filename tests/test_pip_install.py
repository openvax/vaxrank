"""Execute CI retries with a controlled pip process and unchanged constraints."""

import json
import os
from pathlib import Path
import subprocess
import sys

import pytest
import yaml


ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def pip_process(tmp_path):
    python = tmp_path / "selected python"
    log = tmp_path / "calls.jsonl"
    python.write_text(
        "#!" + sys.executable + "\n"
        "import json, os, sys\n"
        "from pathlib import Path\n"
        "p = Path(os.environ['INSTALL_LOG'])\n"
        "calls = [json.loads(line) for line in p.read_text().splitlines()] if p.exists() else []\n"
        "attempt = len(calls)\n"
        "with p.open('a') as f: f.write(json.dumps(sys.argv[1:]) + '\\n')\n"
        "target = os.environ.get('FAIL_REQUIREMENT')\n"
        "if target:\n"
        "    sys.exit(17 if target in sys.argv[1:] and not any(target in call for call in calls) else 0)\n"
        "sys.exit(int(os.environ['FAIL_STATUS']) if attempt < int(os.environ['FAIL_COUNT']) else 0)\n")
    python.chmod(0o755)
    # Record backoff instead of spending 20 + 40 seconds in each offline regression.
    sleep = tmp_path / "sleep"
    sleep.write_text('#!/bin/sh\nprintf "%s\\n" "$1" >> "$SLEEP_LOG"\n')
    sleep.chmod(0o755)
    env = dict(os.environ, PYTHON=str(python), INSTALL_LOG=str(log),
               SLEEP_LOG=str(tmp_path / "sleeps"), FAIL_COUNT="0", FAIL_STATUS="17",
               PIP_INSTALL_ATTEMPTS="3", PIP_INSTALL_RETRY_DELAY="20",
               PIP_INSTALL_USE_UV="0",
               PATH=str(tmp_path) + os.pathsep + os.environ["PATH"])
    return env, log


@pytest.mark.parametrize("failures", [0, 1, 2, 3, 4])
def test_install_retries_with_identical_requirements(pip_process, failures):
    env, log = pip_process
    env["FAIL_COUNT"] = str(failures)
    args = ["-r", "requirements with spaces.txt", ".", "msgspec==0.18.6", "topiary>=5.94.4,<6"]
    result = subprocess.run(["bash", str(ROOT / "scripts/pip_install.sh"), *args],
                            env=env, capture_output=True, text=True)
    calls = [json.loads(line) for line in log.read_text().splitlines()]
    assert len(calls) == min(failures + 1, 3)
    assert calls[0] == ["-m", "pip", "install", *args]
    assert all(call == ["-m", "pip", "install", "--no-cache-dir", *args] for call in calls[1:])
    sleeps = Path(env["SLEEP_LOG"])
    assert (sleeps.read_text().splitlines() if sleeps.exists() else []) == ["20", "40"][:len(calls) - 1]
    assert result.returncode == (0 if failures < 3 else 17)


@pytest.mark.parametrize("status", [126, 127, 130, 143])
def test_install_does_not_retry_interrupts_or_bad_interpreters(pip_process, status):
    env, log = pip_process
    env.update(FAIL_COUNT="3", FAIL_STATUS=str(status))
    result = subprocess.run(["bash", str(ROOT / "scripts/pip_install.sh"), "."], env=env)
    assert result.returncode == status
    assert len(log.read_text().splitlines()) == 1
    assert not Path(env["SLEEP_LOG"]).exists()


@pytest.mark.parametrize("name,value", [("PIP_INSTALL_ATTEMPTS", "0"),
                                       ("PIP_INSTALL_RETRY_DELAY", "-1"),
                                       ("PIP_INSTALL_ATTEMPTS", "oops")])
def test_invalid_retry_configuration_fails_before_install(pip_process, name, value):
    env, log = pip_process
    env[name] = value
    result = subprocess.run(["bash", str(ROOT / "scripts/pip_install.sh"), "."], env=env)
    assert result.returncode == 2 and not log.exists()


def test_install_retries_via_uv_when_enabled(tmp_path, pip_process):
    """PIP_INSTALL_USE_UV=1 routes retries through uv pip install with --no-cache on retry."""
    env, log = pip_process
    fake_uv = tmp_path / "uv"
    fake_uv.write_text(
        "#!" + sys.executable + "\n"
        "import json, os, sys\n"
        "from pathlib import Path\n"
        "p = Path(os.environ['INSTALL_LOG'])\n"
        "calls = [json.loads(line) for line in p.read_text().splitlines()] if p.exists() else []\n"
        "attempt = len(calls)\n"
        "with p.open('a') as f: f.write(json.dumps(sys.argv[1:]) + '\\n')\n"
        "sys.exit(int(os.environ['FAIL_STATUS']) if attempt < int(os.environ['FAIL_COUNT']) else 0)\n"
    )
    fake_uv.chmod(0o755)
    env.update(PIP_INSTALL_USE_UV="1", UV_BIN=str(fake_uv), FAIL_COUNT="1")
    result = subprocess.run(
        ["bash", str(ROOT / "scripts/pip_install.sh"), ".", "topiary>=6.54.0,<7"],
        env=env,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    calls = [json.loads(line) for line in log.read_text().splitlines()]
    assert calls == [
        ["pip", "install", "--system", "--python", env["PYTHON"], ".", "topiary>=6.54.0,<7"],
        ["pip", "install", "--system", "--python", env["PYTHON"], "--no-cache", ".", "topiary>=6.54.0,<7"],
    ]


@pytest.mark.parametrize(
    ("job_name", "python_version"),
    [("build", "3.12"), ("python-matrix", "3.11"), ("python-matrix", "3.13")],
)
def test_workflow_routes_dependency_installs_through_retry_script(
    tmp_path, pip_process, job_name, python_version
):
    env, log = pip_process
    workflow = yaml.safe_load((ROOT / ".github/workflows/tests.yml").read_text())
    steps = workflow["jobs"][job_name]["steps"]
    command = next(step["run"] for step in steps if step.get("name") == "Install dependencies")
    command = command.replace("${{ matrix.python-version }}", python_version)
    env["FAIL_REQUIREMENT"] = "."
    env["PIP_INSTALL_USE_UV"] = "0"
    (tmp_path / "python").symlink_to(env["PYTHON"])
    result = subprocess.run(["bash", "-eo", "pipefail", "-c", command],
                            cwd=ROOT, env=env, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    calls = [json.loads(line) for line in log.read_text().splitlines()]
    installs = [call for call in calls if call[:3] == ["-m", "pip", "install"]]
    cpu_torch = [
        "-m", "pip", "install",
        "--extra-index-url", "https://download.pytorch.org/whl/cpu",
        "torch>=2.0.0",
    ]
    pkg_reqs = (
        [".", "topiary>=6.54.0,<7", "hitlist==2.151.0", "msgspec==0.18.6"]
        if python_version == "3.11"
        else [".", "topiary>=6.54.0,<7"]
    )
    expected = [
        ["-m", "pip", "install", "setuptools>=77.0.3", "pytest", "pytest-cov",
         "pytest-xdist", "ruff", "ty>=1.1,<2", "pandas-stubs>=3,<4"],
        cpu_torch,
        ["-m", "pip", "install", *pkg_reqs],
        ["-m", "pip", "install", "--no-cache-dir", *pkg_reqs],
    ]
    assert installs == expected
    assert ["-m", "pip", "check"] in calls
