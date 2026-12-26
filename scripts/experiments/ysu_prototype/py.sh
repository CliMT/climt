#!/bin/sh
export PYTHONPATH=/Users/joymonteiro/github/climt/.worktrees/ysu-moisture NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1
exec nice -n 10 /Users/joymonteiro/miniconda3/envs/climt-dev/bin/python -W ignore "$@"
