#!/usr/bin/env bash
# Cloud-scheme screening runs for the ocean-ladder atmosphere: 90 days each, the same start state,
# serially; then score them with cloud_scheme_screen.py. Run from the climt checkout root.
#
#   START=path/to/start_bolton_spinup_q0070_2001-07-09.nc  OUT=debug_data/ocean_ladder \
#   FORTRAN=path/to/climt/fortran  THREADS=4  scripts/experiments/cloud_scheme_screen_runs.sh [NAME ...]
#
# NAME is any of: bolton huang sundqvist grundner (default: all four). START is the
# paper-tasks release asset (2001-07-09, SimCloud + bolton, qcl_val 0.070, ~1.4 yr from cold start).
# Needs gfs_dynamical_core >= 0.3.1 (tracer advection fix): with older versions the Sundqvist and
# Grundner condensate is never advected and the runs are invalid.
set -euo pipefail
: "${START:?set START to the start-state file}"
OUT=${OUT:-debug_data/ocean_ladder}
THREADS=${THREADS:-4}
PY=${PY:-python}
export PYTHONPATH="$PWD${FORTRAN:+:$FORTRAN}${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=$THREADS NUMBA_NUM_THREADS=$THREADS

args_for() {
  case $1 in
    bolton)    echo "--clouds simcloud --condensation bolton --qcl-val 0.070" ;;
    huang)     echo "--clouds simcloud --condensation huang --qcl-val 0.070" ;;
    sundqvist) echo "--clouds sundqvist" ;;
    grundner)  echo "--clouds grundner" ;;
    *) echo "unknown scheme $1" >&2; exit 2 ;;
  esac
}

names=("$@"); [ ${#names[@]} -eq 0 ] && names=(bolton huang sundqvist grundner)
for name in "${names[@]}"; do
  dir="$OUT/screen_$name"; mkdir -p "$dir"
  echo "screen_$name started $(date '+%F %T')" | tee -a "$OUT/queue.status"
  # shellcheck disable=SC2046
  "$PY" -u examples/simcloud_test/amip_runs.py --nx 96 --ny 48 --topography spectral --ocean data \
    --days 90 --snapshot-hours 18 --start-from "$START" --out-dir "$dir" $(args_for "$name") \
    > "$dir/run.log" 2>&1 && status=0 || status=$?
  echo "screen_$name exit $status $(date '+%F %T')" | tee -a "$OUT/queue.status"
done
echo "score: $PY scripts/experiments/cloud_scheme_screen.py $OUT/screen_bolton $OUT/screen_huang $OUT/screen_sundqvist $OUT/screen_grundner --ceres-dir CERES --goccp-dir GOCCP --json $OUT/screen.json"
