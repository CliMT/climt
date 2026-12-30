#!/usr/bin/env bash
# Run the three-planet aquaplanet suite (6 SOCRATES runs, then 6 CORK runs)
# serially in the macOS background QoS lane.
#
# Usage (from repo or worktree root):
#   examples/aquaplanet/run_all.sh [socrates|cork|all]
#
# Environment overrides:
#   OUT       output directory (default: <main-repo-root>/debug_data/aquaplanet)
#   DAYS      override simulated days for every run (default: Planet.days = 730)
#   THREADS   NUMBA_NUM_THREADS / OMP_NUM_THREADS (default: 6)
#   PY        python executable (default: climt-dev env python)
#
# A run that fails does not stop the queue: the next run starts, the failure is
# recorded in queue.status, and the script exits non-zero at the end. A failed
# run's store keeps the days it completed; rerunning the script continues each
# run from its newest checkpoint (finished runs do nothing).
set -euo pipefail

BATCH="${1:-all}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORKTREE_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
if [ "$(basename "$(dirname "$WORKTREE_ROOT")")" = ".worktrees" ]; then
  MAIN_ROOT="$(cd "$WORKTREE_ROOT/../.." && pwd)"
else
  MAIN_ROOT="$WORKTREE_ROOT"
fi

OUT="${OUT:-$MAIN_ROOT/debug_data/aquaplanet}"
THREADS="${THREADS:-6}"
if [ -z "${PY:-}" ]; then
  CONDA_BASE="$(conda info --base 2>/dev/null || echo "$HOME/miniconda3")"
  PY="$CONDA_BASE/envs/climt-dev/bin/python"
fi

mkdir -p "$OUT"
export PYTHONPATH="$WORKTREE_ROOT${PYTHONPATH:+:$PYTHONPATH}"
export NUMBA_NUM_THREADS="$THREADS"
export OMP_NUM_THREADS="$THREADS"

STATUS_FILE="$OUT/queue.status"
FAILED=()

run_one() {
  local planet="$1"
  local mode="$2"
  local radiation="$3"
  local suffix=""
  if [ "$radiation" = "cork" ]; then
    suffix="_cork"
  fi
  local label="${planet}_${mode}${suffix}"
  local logfile="$OUT/${label}.log"
  local extra_args=()
  if [ -n "${DAYS:-}" ]; then
    extra_args+=(--days "$DAYS")
  fi

  echo "$label started $(date '+%F %T')" | tee -a "$STATUS_FILE"
  local rc=0
  if command -v taskpolicy >/dev/null 2>&1; then
    taskpolicy -c background "$PY" -u "$WORKTREE_ROOT/examples/aquaplanet/run.py" \
      --planet "$planet" --mode "$mode" --radiation "$radiation" --out "$OUT" \
      ${extra_args[@]+"${extra_args[@]}"} > "$logfile" 2>&1 || rc=$?
  else
    "$PY" -u "$WORKTREE_ROOT/examples/aquaplanet/run.py" \
      --planet "$planet" --mode "$mode" --radiation "$radiation" --out "$OUT" \
      ${extra_args[@]+"${extra_args[@]}"} > "$logfile" 2>&1 || rc=$?
  fi
  echo "$label exit $rc $(date '+%F %T')" | tee -a "$STATUS_FILE"
  if [ "$rc" -ne 0 ]; then
    FAILED+=("$label")
  fi
}

run_batch() {
  local radiation="$1"
  # Fast columns first, then GCMs ordered fastest to slowest.
  run_one titan column "$radiation"
  run_one trappist1e column "$radiation"
  run_one earth column "$radiation"
  run_one titan gcm "$radiation"
  run_one earth gcm "$radiation"
  run_one trappist1e gcm "$radiation"
}

case "$BATCH" in
  socrates)
    run_batch socrates
    ;;
  cork)
    run_batch cork
    ;;
  all)
    run_batch socrates
    run_batch cork
    ;;
  *)
    echo "Usage: $0 [socrates|cork|all]" >&2
    exit 2
    ;;
esac

if [ "${#FAILED[@]}" -gt 0 ]; then
  echo "failed: ${FAILED[*]}" | tee -a "$STATUS_FILE"
  exit 1
fi
