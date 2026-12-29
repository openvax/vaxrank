#!/usr/bin/env bash
# Adapted from openvax/topiary scripts/pip_install.sh (#427).
# Retry CI dependency resolution without relaxing any supplied requirement.
set -uo pipefail

attempts="${PIP_INSTALL_ATTEMPTS:-3}"
delay="${PIP_INSTALL_RETRY_DELAY:-20}"
python="${PYTHON:-python}"
use_uv="${PIP_INSTALL_USE_UV:-0}"
uv_bin="${UV_BIN:-uv}"
if [[ ! "$attempts" =~ ^[1-9][0-9]*$ || ! "$delay" =~ ^(0|[1-9][0-9]*)$ ]]; then
    echo "PIP_INSTALL_ATTEMPTS must be positive and PIP_INSTALL_RETRY_DELAY nonnegative integers." >&2
    exit 2
fi

for (( attempt = 1; attempt <= attempts; attempt++ )); do
    if [[ "$use_uv" == "1" ]] && command -v "$uv_bin" >/dev/null 2>&1; then
        uv_args=(pip install --system --python "$python")
        if (( attempt > 1 )); then
            uv_args+=(--no-cache)
        fi
        if "$uv_bin" "${uv_args[@]}" "$@"; then
            exit 0
        else
            status=$?
        fi
    else
        install_args=(-m pip install)
        if (( attempt > 1 )); then
            install_args+=(--no-cache-dir)
        fi
        if "$python" "${install_args[@]}" "$@"; then
            exit 0
        else
            status=$?
        fi
    fi
    # Do not retry an interrupted command or a missing/nonexecutable interpreter.
    if (( status == 126 || status == 127 || status >= 128 )); then
        exit "$status"
    fi
    if (( attempt < attempts )); then
        pause=$(( attempt * delay ))
        echo "pip install failed (attempt ${attempt}/${attempts}); retrying in ${pause}s without package cache" >&2
        sleep "$pause" || exit $?
    fi
done
echo "pip install failed after ${attempts} attempts" >&2
exit "$status"
