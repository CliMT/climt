#!/bin/sh
export PYTHONPATH=/Users/joymonteiro/github/climt/.worktrees/ysu-moisture NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1
nice -n 10 /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -W ignore scm.py "$@" --avg 20 --dt 15 2>&1 | tail -n 1
