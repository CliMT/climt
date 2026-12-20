#!/bin/bash
# Task 9 (unified spectral builder): the SOCRATES refit with all-isotopologue
# HITRAN lines. Serial: the Step 1 variant (earth_ga9_lw, every gas at
# isotopologue 1) first, then the 7 shipped SOCRATES recipes in the plan's chain
# order. Each writes ./spectral_build/<stem>/ and logs to its build.out; start
# and exit lines go to ./spectral_build/task9_builds.status; a failed build is
# recorded and the chain moves on. Efficiency cores, 6 threads.
#
# usage (from anywhere): scripts/experiments/socrates_spectral/run_task9_builds.sh [--dry-run]
DRY=0
[ "$1" = "--dry-run" ] && DRY=1
REPO="$(cd "$(dirname "$0")/../../.." && pwd)"
cd "$REPO" || exit 1
export SOCRATES_SRC=/Users/joymonteiro/github/other_libs/socrates_2511
export SPECTRAL_REF_DIR="$REPO/debug_data/socrates_spectral/reference/spectral_files_THAI"
D=spectral_build
STATUS=$D/task9_builds.status
RECIPES="scripts/experiments/socrates_spectral/recipes/earth_ga9_lw_iso1.toml"
for r in trappist1e_lw17 earth_ga9_lw earth_ga9_sw mars_sw42 trappist1e_sw42 mars_lw17; do  # earth_ga9_lw_iso also ran here; retired 21 Dec 2026
  RECIPES="$RECIPES scripts/spectral/recipes/socrates/$r.toml"
done
run() {
  if [ $DRY = 1 ]; then echo "$*"; else eval "$*"; fi
}
[ $DRY = 1 ] || { mkdir -p $D; echo "chain started $(date '+%F %T') pid $$" >> $STATUS; }
for recipe in $RECIPES; do
  stem=$(basename "$recipe" .toml)
  [ $DRY = 1 ] || { mkdir -p $D/$stem; echo "$stem started $(date '+%F %T')" >> $STATUS; }
  run "NUMBA_NUM_THREADS=6 OMP_NUM_THREADS=6 taskpolicy -c background env PYTHONPATH=$REPO" \
      "conda run --no-capture-output -n climt-dev" \
      "python -m scripts.spectral build $recipe --out $D/$stem" \
      "> $D/$stem/build.out 2>&1"
  rc=$?
  [ $DRY = 1 ] || echo "$stem exit $rc $(date '+%F %T')" >> $STATUS
done
[ $DRY = 1 ] || echo "chain finished $(date '+%F %T')" >> $STATUS
