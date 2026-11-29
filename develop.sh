set -e

ROOT_DIR="$(cd "$(dirname "$0")" && pwd)"
PYTHON="${PYTHON:-python3}"

# Remove any stale untracked source-root vaxrank.egg-info before refreshing
# editable metadata so importlib.metadata cannot be shadowed (#760).
"$PYTHON" "$ROOT_DIR/scripts/check_editable_metadata.py" --repo-root "$ROOT_DIR" --reconcile

if command -v uv >/dev/null 2>&1; then
  uv pip install --python "$PYTHON" -e "$ROOT_DIR"
else
  "$PYTHON" -m pip install -e "$ROOT_DIR"
fi
# Prefer local sources when running dev/test commands from this shell.
export PYTHONPATH="${ROOT_DIR}${PYTHONPATH:+:$PYTHONPATH}"

# Reconcile any newly left-behind source egg-info and verify runtime version,
# visible distribution version, and requirements.txt parity (#760).
"$PYTHON" "$ROOT_DIR/scripts/check_editable_metadata.py" \
  --repo-root "$ROOT_DIR" --reconcile --verify-install
