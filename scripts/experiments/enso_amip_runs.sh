#!/bin/bash
# Perpetual-ENSO AMIP runs for climt-paper-tasks #58: one scenario per call.
#
#   scripts/experiments/enso_amip_runs.sh control
#   scripts/experiments/enso_amip_runs.sh elnino  path/to/elnino_sst.nc
#   scripts/experiments/enso_amip_runs.sh lanina  path/to/lanina_sst.nc
#
# 128x64 (T42, ~2.8 deg), 10-minute step (the script default; 192x96 needs a 5-minute
# step and blows up on day 1 at 10 minutes). Frozen atmosphere of the ocean ladder:
# SimCloud + Huang condensation, qcl_val 0.070, spectral topography, prescribed SST.
# Daily means over 0-45N 40-110E on the lowest 12 levels go to daily_box.nc
# (analysis: scripts/experiments/dse_trial_*.py, NW box 25-31N 68-78E, 600-900 hPa).
#
# 1. spin-up: 365 days from a cold start, in $OUT/<scenario>/spinup (discarded)
# 2. main:    40 years from the spin-up's final state, in $OUT/<scenario>/main
# Re-running the same command resumes whichever step is unfinished (--restart).
#
# Environment: CLIMT=repo checkout on feature/ocean-ladder (default: this repo),
#   PY=python of an env with climt + climt-fortran (default: python on PATH),
#   FORTRAN=folder holding the built climt-fortran package, if it isn't installed,
#   THREADS (default 4), OUT (default runs/enso under the repo), YEARS (default 40).
set -euo pipefail

SCENARIO=${1:?usage: $0 control|elnino|lanina [SST_FILE]}
SST=${2:-}
CLIMT=${CLIMT:-$(cd "$(dirname "$0")/../.." && pwd)}
PY=${PY:-python}
THREADS=${THREADS:-4}
OUT=${OUT:-$CLIMT/runs/enso}
YEARS=${YEARS:-40}

case $SCENARIO in
  control) [ -z "$SST" ] || { echo "control uses the climatological SST; give no file"; exit 1; } ;;
  elnino|lanina) [ -f "$SST" ] || { echo "$SCENARIO needs its composite SST file"; exit 1; } ;;
  *) echo "scenario must be control, elnino or lanina"; exit 1 ;;
esac

export OMP_NUM_THREADS=$THREADS NUMBA_NUM_THREADS=$THREADS
export PYTHONPATH=$CLIMT${FORTRAN:+:$FORTRAN}${PYTHONPATH:+:$PYTHONPATH}
COMMON=(--nx 128 --ny 64 --topography spectral --ocean data --clouds simcloud
        --condensation huang --qcl-val 0.070 --daily-box 0 45 40 110 --box-levels 12)
[ -n "$SST" ] && COMMON+=(--sst "$SST")
RUN="$CLIMT/examples/simcloud_test/amip_runs.py"
D=$OUT/$SCENARIO
mkdir -p "$D/spinup" "$D/main"

# days already run in a folder: the last "day N:" line of its log (--restart advances
# --days MORE days, so a resumed step asks only for what is left)
done_days() { grep -o '^ *day *[0-9]*:' "$1/run.log" 2>/dev/null | tail -1 | tr -dc 0-9 || true; }

step() {  # step DIR TOTAL_DAYS [START_ARGS...]
  local dir=$1 total=$2; shift 2
  local done; done=$(done_days "$dir"); done=${done:-0}
  local left=$((total - done))
  [ "$left" -gt 0 ] || return 0
  local start=("$@")
  [ -f "$dir/latest_state.nc" ] && [ "$done" -gt 0 ] && start=(--restart)
  echo "$SCENARIO $(basename "$dir"): day $done of $total, starting $(date '+%F %T')" >> "$D/status"
  local rc=0
  $PY -u "$RUN" "${COMMON[@]}" --days "$left" ${start[@]+"${start[@]}"} --out-dir "$dir" >> "$dir/run.log" 2>&1 || rc=$?
  echo "$SCENARIO $(basename "$dir"): exit $rc $(date '+%F %T')" >> "$D/status"
  return $rc
}

step "$D/spinup" 365
step "$D/main" $((YEARS * 365)) --start-from "$D/spinup/latest_state.nc"
