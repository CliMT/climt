#!/usr/bin/env bash
# Run the six SOCRATES Phase 3 table builds in sequence (linepyline env).
# Log: debug_data/socrates_phase3/builds.log, one STATUS line per job.
set -u
cd "$(dirname "$0")/../../.."
LPL=${LPL:-/Users/joymonteiro/miniconda3/envs/linepyline/bin/python}
LOG=debug_data/socrates_phase3/builds.log
mkdir -p debug_data/socrates_phase3
echo "=== start $(date) pid $$" >> "$LOG"
for job in "trappist1e_hab1 lw" "trappist1e_hab2 lw" "mars lw" \
           "trappist1e_hab2 sw" "trappist1e_hab1 sw" "mars sw"; do
    set -- $job
    t0=$(date +%s)
    if "$LPL" scripts/experiments/socrates_phase3/build_tables.py --planet "$1" --kind "$2" >> "$LOG" 2>&1; then
        echo "STATUS $1 $2 OK $(( $(date +%s) - t0 )) s" >> "$LOG"
    else
        echo "STATUS $1 $2 FAILED $(( $(date +%s) - t0 )) s" >> "$LOG"
    fi
done
echo "=== end $(date)" >> "$LOG"
