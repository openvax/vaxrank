#!/usr/bin/env bash
# Run the vaxrank test suite with memory/CPU-aware xdist guardrails and
# machine-wide local serialization across OpenVax repos.
#
# Defaults to serial pytest (preserving predictable RAM usage and CI/deploy
# invocation). When the caller requests xdist (-n K), enforces safe bounds:
#   - Rejects -n auto / -n logical / -n K > WORKERS (exit 64).
#   - Adds --max-worker-restart=0 under xdist to stop crash-respawn storms.
#   - Serializes concurrent local ./test.sh runs across OpenVax checkouts via
#     an OS-managed flock (/tmp/openvax-pytest-<uid>.lock; skipped in CI).
#   - Pins BLAS/OpenMP/Accelerate/loky threads to 1 per worker.
#
# Tunables (env vars):
#   PER_WORKER_GB            per-worker memory budget in GB (default: 8.0)
#   RAM_RESERVE_GB           RAM reserved for OS/apps in GB (default: 4 locally, 0 in CI)
#   TEST_SH_MIN              floor on workers (default: 1)
#   TEST_SH_MAX              hard ceiling on workers (default: unset)
#   TEST_SH_AUTO_WORKERS     set to 1 to automatically pass -n WORKERS --dist loadscope when WORKERS > 1 and caller omitted -n
#   TEST_SH_ALLOW_CONCURRENT set to 1 to skip the machine-wide local test lock
#   OPENVAX_TEST_LOCK_FILE   override lock file path
#   OPENVAX_TEST_LOCK_TIMEOUT optional seconds to wait for local lock before exiting 75
#   VAXRANK_KEEP_FAILED_TEMPROOTS number of prior failed vaxrank-pytest.* dirs to keep (default: 1)

set -eo pipefail

# Apple Silicon Homebrew + macOS SIP combine to strip dyld's search
# path when bash runs this script, so WeasyPrint can't find Pango.
# Re-export here so direct `./test.sh` runs work the same as
# deploy-driven ones.
if [[ "$(uname)" == "Darwin" && -d /opt/homebrew/lib \
      && ":${DYLD_FALLBACK_LIBRARY_PATH:-}:" != *":/opt/homebrew/lib:"* ]]; then
  export DYLD_FALLBACK_LIBRARY_PATH="/opt/homebrew/lib${DYLD_FALLBACK_LIBRARY_PATH:+:$DYLD_FALLBACK_LIBRARY_PATH}"
fi

if [[ -z "${PYTHON:-}" ]]; then
  if [[ -n "${VIRTUAL_ENV:-}" && -x "${VIRTUAL_ENV}/bin/python" ]]; then
    PYTHON="${VIRTUAL_ENV}/bin/python"
  elif [[ -x ".venv/bin/python" ]]; then
    PYTHON=".venv/bin/python"
  else
    PYTHON="python3"
  fi
fi

PER_WORKER_GB="${PER_WORKER_GB:-8.0}"
if [[ -n "${CI:-}" || -n "${GITHUB_ACTIONS:-}" ]]; then
  RAM_RESERVE_GB="${RAM_RESERVE_GB:-0}"
else
  RAM_RESERVE_GB="${RAM_RESERVE_GB:-4}"
fi
TEST_SH_MIN="${TEST_SH_MIN:-1}"
TEST_SH_MAX="${TEST_SH_MAX:-0}"
TEST_SH_AUTO_WORKERS="${TEST_SH_AUTO_WORKERS:-0}"
TEST_SH_ALLOW_CONCURRENT="${TEST_SH_ALLOW_CONCURRENT:-0}"
OPENVAX_TEST_LOCK_FILE="${OPENVAX_TEST_LOCK_FILE:-/tmp/openvax-pytest-${UID:-$(id -u)}.lock}"
OPENVAX_TEST_LOCK_TIMEOUT="${OPENVAX_TEST_LOCK_TIMEOUT:-}"
VAXRANK_KEEP_FAILED_TEMPROOTS="${VAXRANK_KEEP_FAILED_TEMPROOTS:-1}"

log() { printf '[test.sh] %s\n' "$*" >&2; }

# Pin BLAS/OpenMP/Accelerate/loky threads to 1 per worker to prevent N×K CPU oversubscription.
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
export MKL_NUM_THREADS="${MKL_NUM_THREADS:-1}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
export VECLIB_MAXIMUM_THREADS="${VECLIB_MAXIMUM_THREADS:-1}"
export NUMEXPR_NUM_THREADS="${NUMEXPR_NUM_THREADS:-1}"
export POLARS_MAX_THREADS="${POLARS_MAX_THREADS:-1}"
export RAYON_NUM_THREADS="${RAYON_NUM_THREADS:-1}"
export LOKY_MAX_CPU_COUNT="${LOKY_MAX_CPU_COUNT:-1}"

case "$(uname -s)" in
  Darwin) OS=macos ;;
  Linux)  OS=linux ;;
  *)      OS=unknown ;;
esac

cpu_count() {
  local n=""
  if command -v getconf >/dev/null 2>&1; then
    n=$(getconf _NPROCESSORS_ONLN 2>/dev/null || true)
  fi
  if [[ -z "$n" && "$OS" == "macos" ]]; then
    n=$(sysctl -n hw.logicalcpu 2>/dev/null || true)
  fi
  if [[ -z "$n" && -r /proc/cpuinfo ]]; then
    n=$(grep -c '^processor' /proc/cpuinfo 2>/dev/null || true)
  fi
  if [[ -z "$n" || "$n" -lt 1 ]]; then n=1; fi
  echo "$n"
}

cpu_cap() {
  local c="$1"
  if   (( c <= 1 )); then echo 1
  elif (( c <= 3 )); then echo $(( c - 1 ))
  else                    echo $(( c - 2 ))
  fi
}

mac_available_bytes() {
  local mp=""
  if command -v memory_pressure >/dev/null 2>&1; then
    mp=$(memory_pressure -Q 2>/dev/null | awk '
      /The system has [0-9]+/ { total = $4 }
      /System-wide memory free percentage:/ {
        gsub(/%/, "", $NF); pct = $NF
      }
      END {
        if (total > 0 && pct != "") printf "%.0f\n", total * pct / 100.0
      }
    ' || true)
    if [[ "$mp" =~ ^[0-9]+$ ]] && (( mp > 0 )); then
      echo "$mp"
      return 0
    fi
  fi
  local page_size=""
  page_size=$(getconf PAGESIZE 2>/dev/null || true)
  if [[ -z "$page_size" ]]; then
    page_size=$(sysctl -n hw.pagesize 2>/dev/null || true)
  fi
  [[ "$page_size" =~ ^[0-9]+$ ]] && (( page_size > 0 )) || return 1
  vm_stat 2>/dev/null | awk -v ps="$page_size" '
    /Pages free/        { gsub(/\./, "", $3); free = $3; found=1 }
    /Pages speculative/ { gsub(/\./, "", $3); spec = $3 }
    /Pages purgeable/   { gsub(/\./, "", $3); purg = $3 }
    /Pages inactive/    { gsub(/\./, "", $3); inact = $3 }
    END { if (!found) exit 1; printf "%.0f\n", (free + spec + purg + 0.5 * inact) * ps }
  '
}

linux_available_bytes() {
  [[ -r /proc/meminfo ]] || return 1
  awk '
    /^MemAvailable:/ { print $2 * 1024; found=1; exit }
    END              { if (!found) exit 1 }
  ' /proc/meminfo
}

available_bytes() {
  case "$OS" in
    macos) mac_available_bytes ;;
    linux) linux_available_bytes ;;
    *)     return 1 ;;
  esac
}

# Acquire machine-wide local serialization lock unless in CI, opted out, or nested.
acquire_local_lock() {
  if [[ -n "${CI:-}" || -n "${GITHUB_ACTIONS:-}" || "$TEST_SH_ALLOW_CONCURRENT" == "1" ]]; then
    return 0
  fi
  if [[ -n "${OPENVAX_TEST_LOCK_OWNER:-}" ]] && kill -0 "${OPENVAX_TEST_LOCK_OWNER}" 2>/dev/null; then
    return 0
  fi
  local lock_py=""
  if command -v python3 >/dev/null 2>&1; then
    lock_py="python3"
  else
    return 0
  fi
  exec 9>>"$OPENVAX_TEST_LOCK_FILE"
  local lock_status=0
  "$lock_py" -c '
import errno, fcntl, os, sys, time
lock_path, repo, owner, timeout_raw = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
fd = 9
timeout = None
if timeout_raw:
    try:
        timeout = float(timeout_raw)
    except ValueError:
        sys.stderr.write(f"[test.sh] invalid OPENVAX_TEST_LOCK_TIMEOUT={timeout_raw!r}\n")
        sys.exit(64)
    if timeout < 0:
        sys.stderr.write(f"[test.sh] invalid OPENVAX_TEST_LOCK_TIMEOUT={timeout_raw!r}\n")
        sys.exit(64)
start = time.monotonic()
last_log = None
while True:
    try:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        break
    except BlockingIOError:
        elapsed = time.monotonic() - start
        try:
            with open(lock_path, "r", errors="replace") as f:
                holder = f.read().strip() or "unknown"
        except OSError:
            holder = "unknown"
        if timeout is not None and elapsed >= timeout:
            sys.stderr.write(
                f"[test.sh] timed out after {int(elapsed)}s waiting for local test lock "
                f"({holder}). Re-run with TEST_SH_ALLOW_CONCURRENT=1 or use "
                f"./deploy.sh --ci-verified when GitHub CI is already green.\n"
            )
            sys.stderr.flush()
            sys.exit(75)
        if last_log is None or (elapsed - last_log) >= 60.0:
            if last_log is None:
                sys.stderr.write(f"[test.sh] waiting for active local test run ({holder})...\n")
            else:
                sys.stderr.write(
                    f"[test.sh] still waiting ({int(elapsed)}s) for active local test run ({holder})...\n"
                )
            sys.stderr.flush()
            last_log = elapsed
        sleep_for = 1.0
        if timeout is not None:
            sleep_for = min(sleep_for, max(0.05, timeout - elapsed))
        time.sleep(sleep_for)
    except OSError as exc:
        if exc.errno in (errno.ENOLCK, errno.EOPNOTSUPP):
            sys.exit(0)
        raise
os.ftruncate(fd, 0)
os.lseek(fd, 0, os.SEEK_SET)
now = time.strftime("%H:%M:%S")
os.write(fd, f"pid={owner} repo={repo} started={now}\n".encode())
' "$OPENVAX_TEST_LOCK_FILE" "vaxrank" "$$" "$OPENVAX_TEST_LOCK_TIMEOUT" || lock_status=$?
  if (( lock_status != 0 )); then
    exit "$lock_status"
  fi
  export OPENVAX_TEST_LOCK_OWNER="$$"
}

acquire_local_lock

# Memory and load may have changed while waiting for another suite.
CPUS=$(cpu_count)
if [[ -n "${CI:-}" || -n "${GITHUB_ACTIONS:-}" ]]; then
    CPU_CAP=$CPUS
else
    CPU_CAP=$(cpu_cap "$CPUS")
fi

avail=""
if avail=$(available_bytes 2>/dev/null) && [[ -n "$avail" ]]; then
  MEM_CAP=$(awk -v b="$avail" -v g="$PER_WORKER_GB" -v r="$RAM_RESERVE_GB" 'BEGIN {
    usable = b / 1024^3 - r
    n = int(usable / g)
    if (n < 1) n = 1
    print n
  }')
else
  MEM_CAP=1
fi

if (( CPU_CAP < MEM_CAP )); then WORKERS=$CPU_CAP; else WORKERS=$MEM_CAP; fi
if (( TEST_SH_MAX > 0 && WORKERS > TEST_SH_MAX )); then WORKERS=$TEST_SH_MAX; fi
if (( WORKERS < TEST_SH_MIN )); then WORKERS=$TEST_SH_MIN; fi

# Guard against unsafe caller -n / --numprocesses overrides (-n auto, -n N > WORKERS).
CALLER_N=""
check_n_arg() {
  local val="$1"
  if [[ "$val" =~ ^[0-9]+$ ]]; then
    if (( val > WORKERS )); then
      log "refusing -n ${val}: exceeds safe cap workers=${WORKERS} (omit -n for serial or pass -n 0..${WORKERS})"
      exit 64
    fi
    CALLER_N="$val"
  else
    log "refusing -n ${val}: exceeds safe cap workers=${WORKERS} (omit -n for serial or pass -n 0..${WORKERS})"
    exit 64
  fi
}

parse_args=("$@")
if [[ -n "${PYTEST_ADDOPTS:-}" ]]; then
  # shellcheck disable=SC2206
  parse_args+=(${PYTEST_ADDOPTS})
fi
i=0
while (( i < ${#parse_args[@]} )); do
  arg="${parse_args[$i]}"
  case "$arg" in
    -n|--numprocesses)
      i=$(( i + 1 ))
      if (( i < ${#parse_args[@]} )); then
        check_n_arg "${parse_args[$i]}"
      fi
      ;;
    -n*)
      check_n_arg "${arg#-n}"
      ;;
    --numprocesses=*)
      check_n_arg "${arg#--numprocesses=}"
      ;;
  esac
  i=$(( i + 1 ))
done

EXTRA_FLAGS=()
if [[ -z "$CALLER_N" && "$TEST_SH_AUTO_WORKERS" == "1" && "$WORKERS" -gt 1 ]]; then
  CALLER_N="$WORKERS"
  EXTRA_FLAGS+=(-n "$WORKERS")
  case " $* ${PYTEST_ADDOPTS:-} " in
    *" --dist"*|*" --dist="*) ;;
    *) EXTRA_FLAGS+=(--dist loadscope) ;;
  esac
fi
if [[ -n "$CALLER_N" && "$CALLER_N" != "0" ]]; then
  case " $* ${PYTEST_ADDOPTS:-} " in
    *" --max-worker-restart"*) ;;
    *) EXTRA_FLAGS+=(--max-worker-restart=0) ;;
  esac
fi

# Prune stale vaxrank-pytest.* directories left by prior failed/interrupted runs
# when this process owns the local lock, preventing multi-GB temp accumulation.
prune_stale_temproots() {
  local base_dir="$1"
  local keep_count="$2"
  local current_root="$3"
  if [[ -n "${CI:-}" || -n "${GITHUB_ACTIONS:-}" || "$TEST_SH_ALLOW_CONCURRENT" == "1" ]]; then
    return 0
  fi
  if ! [[ "$keep_count" =~ ^[0-9]+$ ]]; then
    return 0
  fi
  local prune_py=""
  if command -v python3 >/dev/null 2>&1; then
    prune_py="python3"
  else
    return 0
  fi
  "$prune_py" -c '
import os, shutil, sys
from pathlib import Path

base = Path(sys.argv[1])
keep = int(sys.argv[2])
current = Path(sys.argv[3]).resolve()
candidates = []
try:
    entries = list(base.iterdir())
except OSError:
    sys.exit(0)
for entry in entries:
    if not entry.name.startswith("vaxrank-pytest."):
        continue
    try:
        if entry.is_symlink() or not entry.is_dir():
            continue
        if entry.resolve() == current:
            continue
        candidates.append((entry.stat().st_mtime, entry))
    except OSError:
        continue
candidates.sort(key=lambda pair: pair[0], reverse=True)
for _, stale in candidates[keep:]:
    shutil.rmtree(stale, ignore_errors=True)
' "$base_dir" "$keep_count" "$current_root" 2>/dev/null || true
}

# Isolate this run from pytest cleanup in sibling repositories. A caller's
# explicit root is preserved, including when nested tests invoke this script.
own_temproot=0
if [[ -z "${PYTEST_DEBUG_TEMPROOT:-}" ]]; then
  PYTEST_DEBUG_TEMPROOT="$(mktemp -d "${TMPDIR:-/tmp}/vaxrank-pytest.XXXXXX")"
  export PYTEST_DEBUG_TEMPROOT
  own_temproot=1
  prune_stale_temproots "${TMPDIR:-/tmp}" "$VAXRANK_KEEP_FAILED_TEMPROOTS" "$PYTEST_DEBUG_TEMPROOT"
  cleanup_interrupted_temproot() {
    rm -rf -- "${PYTEST_DEBUG_TEMPROOT}"
  }
  trap 'cleanup_interrupted_temproot; exit 130' INT
  trap 'cleanup_interrupted_temproot; exit 143' TERM
fi

has_explicit_target=0
for arg in "$@"; do
  case "$arg" in
    -*) ;;
    *)
      if [[ -e "$arg" || "$arg" == *"::"* ]]; then
        has_explicit_target=1
        break
      fi
      ;;
  esac
done

status=0
if (( has_explicit_target )); then
  "${PYTHON}" -m pytest "${EXTRA_FLAGS[@]}" "$@" || status=$?
else
  "${PYTHON}" -m pytest tests "${EXTRA_FLAGS[@]}" "$@" || status=$?
fi
if (( own_temproot )); then
  trap - INT TERM
  if (( status == 0 )); then
    rm -rf -- "${PYTEST_DEBUG_TEMPROOT}"
  else
    echo "Kept pytest temp root: ${PYTEST_DEBUG_TEMPROOT}" >&2
  fi
fi
exit "$status"
