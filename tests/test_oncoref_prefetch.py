"""Tests for CI OncoRef data prefetching, cache verification, and non-JSON CDN error handling (#1005)."""

from __future__ import annotations

import importlib.util
from pathlib import Path
import urllib.error

import pytest
import yaml


ROOT = Path(__file__).resolve().parents[1]
PREFETCH_SCRIPT = ROOT / "scripts" / "prefetch_oncoref_data.py"
WORKFLOW_PATH = ROOT / ".github" / "workflows" / "tests.yml"

VARNISH_XHTML_ERROR = (
    '<?xml version="1.0" encoding="utf-8"?>\n'
    "<!DOCTYPE html PUBLIC \"-//W3C//DTD XHTML 1.0 Strict//EN\" "
    "\"http://www.w3.org/TR/xhtml1/DTD/xhtml1-strict.dtd\">\n"
    "<html><head><title>503 Backend fetch failed</title></head>"
    "<body><h1>Error 503 Backend fetch failed</h1><p>Guru Meditation</p></body></html>"
)


def _load_prefetch_module():
    spec = importlib.util.spec_from_file_location("prefetch_oncoref_data", PREFETCH_SCRIPT)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def test_oncoref_rejects_varnish_xhtml_manifest_without_accepting_malformed_data(monkeypatch):
    """A non-JSON CDN error page must always be rejected by OncoRef's manifest validation."""
    from oncoref import data_bundle

    source = data_bundle.RELEASE_SOURCES[0]
    monkeypatch.setattr(data_bundle, "_read_url_text", lambda url: VARNISH_XHTML_ERROR)
    with pytest.raises(data_bundle.BundleIntegrityError, match="is not valid JSON"):
        data_bundle._fetch_release_manifest(source)


def test_prefetch_reuses_verified_local_cache_without_network(monkeypatch):
    from oncoref import data_bundle

    prefetch = _load_prefetch_module()
    expected = {
        "data_version": data_bundle.DATA_VERSION,
        "source_matrix_version": data_bundle.SOURCE_MATRIX_VERSION,
        "cache_dir": "/tmp/verified-cache",
    }
    monkeypatch.setattr(data_bundle, "verify_local", lambda: expected)

    def _forbid_fetch():
        raise AssertionError("ensure_local must not run when verify_local already passes")

    monkeypatch.setattr(data_bundle, "ensure_local", _forbid_fetch)
    assert prefetch.prefetch_oncoref_bundle(attempts=3, delay_seconds=0) == expected


def test_prefetch_retries_transient_non_json_cdn_error_and_verifies(monkeypatch):
    """A transient Varnish XHTML response triggers retry, then passes strict verify_local."""
    from oncoref import data_bundle

    prefetch = _load_prefetch_module()
    source = data_bundle.RELEASE_SOURCES[0]
    expected = {
        "data_version": data_bundle.DATA_VERSION,
        "source_matrix_version": data_bundle.SOURCE_MATRIX_VERSION,
        "cache_dir": "/tmp/fetched-cache",
    }

    verify_calls = 0
    ensure_calls = 0
    sleeps: list[float] = []

    def _fake_verify():
        nonlocal verify_calls
        verify_calls += 1
        if verify_calls == 1:
            raise FileNotFoundError("cache cold")
        return expected

    def _fake_ensure():
        nonlocal ensure_calls
        ensure_calls += 1
        if ensure_calls == 1:
            # Exercise real OncoRef manifest JSON validation on a Varnish XHTML response.
            monkeypatch.setattr(data_bundle, "_read_url_text", lambda url: VARNISH_XHTML_ERROR)
            data_bundle._fetch_release_manifest(source)
        return Path("/tmp/fetched-cache")

    monkeypatch.setattr(data_bundle, "verify_local", _fake_verify)
    monkeypatch.setattr(data_bundle, "ensure_local", _fake_ensure)

    result = prefetch.prefetch_oncoref_bundle(
        attempts=3,
        delay_seconds=5.0,
        sleep=sleeps.append,
    )
    assert result == expected
    assert ensure_calls == 2
    assert verify_calls == 2
    assert sleeps == [5.0]


def test_prefetch_fails_closed_on_persistent_non_json_cdn_error(monkeypatch):
    """Persistent malformed non-JSON responses must fail after bounded retries."""
    from oncoref import data_bundle

    prefetch = _load_prefetch_module()
    source = data_bundle.RELEASE_SOURCES[0]
    sleeps: list[float] = []

    monkeypatch.setattr(
        data_bundle,
        "verify_local",
        lambda: (_ for _ in ()).throw(FileNotFoundError("cache cold")),
    )
    monkeypatch.setattr(data_bundle, "_read_url_text", lambda url: VARNISH_XHTML_ERROR)
    monkeypatch.setattr(
        data_bundle,
        "ensure_local",
        lambda: data_bundle._fetch_release_manifest(source),
    )

    with pytest.raises(data_bundle.BundleIntegrityError, match="is not valid JSON"):
        prefetch.prefetch_oncoref_bundle(
            attempts=3,
            delay_seconds=4.0,
            sleep=sleeps.append,
        )
    assert sleeps == [4.0, 8.0]


def test_prefetch_does_not_retry_real_integrity_or_404_errors(monkeypatch):
    """Checksum/version mismatches and 404s are contract failures, not transient retries."""
    from oncoref import data_bundle

    prefetch = _load_prefetch_module()
    sleeps: list[float] = []

    monkeypatch.setattr(
        data_bundle,
        "verify_local",
        lambda: (_ for _ in ()).throw(FileNotFoundError("cache cold")),
    )

    for error in (
        data_bundle.BundleIntegrityError("tarball sha256 mismatch"),
        urllib.error.HTTPError("https://example.invalid", 404, "Not Found", {}, None),
    ):
        calls = 0

        def _fail(err=error):
            nonlocal calls
            calls += 1
            raise err

        monkeypatch.setattr(data_bundle, "ensure_local", _fail)
        with pytest.raises(type(error)):
            prefetch.prefetch_oncoref_bundle(attempts=3, delay_seconds=1.0, sleep=sleeps.append)
        assert calls == 1
        assert sleeps == []


def test_ci_workflow_caches_and_prefetches_oncoref_before_pytest():
    workflow = yaml.safe_load(WORKFLOW_PATH.read_text(encoding="utf-8"))
    build_job = workflow["jobs"]["build"]
    assert build_job["env"]["ONCOREF_CACHE_DIR"] == "${{ github.workspace }}/.ci-cache/oncoref"

    steps = build_job["steps"]
    names = [step.get("name", "") for step in steps]
    restore_idx = names.index("Restore OncoRef data bundle")
    prefetch_idx = names.index("Prefetch and verify OncoRef data bundle")
    pytest_idx = names.index("Test with pytest")
    save_idx = names.index("Save OncoRef data bundle")

    assert restore_idx < prefetch_idx < pytest_idx < save_idx
    assert steps[restore_idx]["with"]["path"] == ".ci-cache/oncoref"
    assert "scripts/prefetch_oncoref_data.py" in steps[prefetch_idx]["run"]
    assert steps[save_idx]["with"]["path"] == ".ci-cache/oncoref"
