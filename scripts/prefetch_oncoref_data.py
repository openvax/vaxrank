#!/usr/bin/env python3
"""Prefetch and integrity-verify the pinned OncoRef data bundle before pytest (#1005).

Reuses a verified local cache without network access when present. When fetching
on a cache miss, retries bounded transient network/CDN failures (including
non-JSON CDN error pages such as Varnish XHTML 503 responses) while never
accepting malformed manifests or relaxing SHA-256/checksum verification.
"""

from __future__ import annotations

import json
import os
import sys
import time
import urllib.error

import requests


_RETRYABLE_HTTP_STATUSES = frozenset({408, 429, 500, 502, 503, 504})


def is_transient_oncoref_error(exc: BaseException) -> bool:
    """Return True only for transient transport/CDN failures, never real integrity mismatches."""
    from oncoref.data_bundle import BundleIntegrityError

    if isinstance(exc, BundleIntegrityError):
        cause = getattr(exc, "__cause__", None)
        if isinstance(cause, json.JSONDecodeError):
            return True
        return "is not valid json" in str(exc).lower()
    if isinstance(exc, urllib.error.HTTPError):
        return exc.code in _RETRYABLE_HTTP_STATUSES
    if isinstance(exc, urllib.error.URLError):
        return True
    if isinstance(exc, requests.HTTPError):
        response = getattr(exc, "response", None)
        return response is None or response.status_code in _RETRYABLE_HTTP_STATUSES
    if isinstance(exc, requests.RequestException):
        return True
    if isinstance(exc, (TimeoutError, ConnectionError)):
        return True
    return False


def prefetch_oncoref_bundle(
    *,
    attempts: int = 3,
    delay_seconds: float = 10.0,
    sleep=time.sleep,
) -> dict:
    """Ensure the pinned OncoRef data bundle is present and verified locally."""
    from oncoref import data_bundle

    if not isinstance(attempts, int) or attempts < 1:
        raise ValueError(f"attempts must be a positive integer, got {attempts!r}")
    if delay_seconds < 0:
        raise ValueError(f"delay_seconds must be non-negative, got {delay_seconds!r}")

    try:
        return data_bundle.verify_local()
    except (FileNotFoundError, RuntimeError):
        pass

    for attempt in range(1, attempts + 1):
        try:
            data_bundle.ensure_local()
            return data_bundle.verify_local()
        except Exception as exc:
            if attempt >= attempts or not is_transient_oncoref_error(exc):
                raise
            pause = attempt * delay_seconds
            print(
                f"OncoRef data prefetch failed on attempt {attempt}/{attempts} "
                f"({type(exc).__name__}: {exc}); retrying in {pause:g}s",
                file=sys.stderr,
            )
            sleep(pause)

    raise AssertionError("unreachable")  # pragma: no cover


def main() -> int:
    raw_attempts = os.environ.get("ONCOREF_PREFETCH_ATTEMPTS", "3")
    raw_delay = os.environ.get("ONCOREF_PREFETCH_RETRY_DELAY", "10")
    try:
        attempts = int(raw_attempts)
        delay_seconds = float(raw_delay)
    except ValueError as exc:
        print(f"Invalid prefetch retry configuration: {exc}", file=sys.stderr)
        return 2
    snap = prefetch_oncoref_bundle(attempts=attempts, delay_seconds=delay_seconds)
    print(
        f"Verified OncoRef data bundle v{snap['data_version']} "
        f"(source_matrix={snap['source_matrix_version']}) at {snap['cache_dir']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
