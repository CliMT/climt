#!/bin/bash
# Iteratively compile until every source compiles (resolves module order).
FLAGS="-O2 -fPIC -fopenmp -cpp"
pending=$(ls *.f90 *.F90)
for pass in $(seq 1 25); do
  failed=""
  for f in $pending; do
    if gfortran $FLAGS -c $f -o ${f%.*}.o > /dev/null 2>err_${f%.*}.txt; then rm -f err_${f%.*}.txt; else failed="$failed $f"; fi
  done
  n=$(echo $failed | wc -w)
  echo "pass $pass: $n failed"
  [ -z "$failed" ] && break
  [ "$failed" == "$pending" ] && break
  pending=$failed
done
echo "remaining: $failed"
