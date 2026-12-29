#!/bin/bash
# Build libsocharness (SOCRATES RUNES + soc_harness.f90) into harness/build/.
# Sources: $SOCRATES_SRC (default /Users/joymonteiro/github/other_libs/socrates_2511).
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
SOCRATES_SRC="${SOCRATES_SRC:-/Users/joymonteiro/github/other_libs/socrates_2511}"
FC="${FC:-gfortran}"
FLAGS="-O2 -fPIC -fopenmp -cpp"
BUILD="$HERE/build"
SRC="$BUILD/src"
rm -rf "$BUILD"; mkdir -p "$SRC"
for d in modules_core radiance_core interface_core; do
  cp "$SOCRATES_SRC/src/$d"/*.[fF]90 "$SRC"/
done
cp "$HERE/soc_harness.f90" "$SRC"/
cd "$SRC"
# Iteratively compile until every source compiles (resolves module order).
pending=$(ls *.f90 *.F90 | grep -v '^soc_harness.f90$')
failed=""
for pass in $(seq 1 30); do
  failed=""
  for f in $pending; do
    if $FC $FLAGS -c "$f" -o "${f%.*}.o" >/dev/null 2>"err_${f%.*}.txt"; then
      rm -f "err_${f%.*}.txt"
    else
      failed="$failed $f"
    fi
  done
  echo "pass $pass: $(echo $failed | wc -w) failed"
  [ -z "$failed" ] && break
  [ "$(echo $failed)" == "$(echo $pending)" ] && break
  pending=$failed
done
if [ -n "$failed" ]; then
  # -undefined dynamic_lookup (Darwin) would link without them and abort at call time.
  echo "remaining (see $SRC/err_*.txt):$failed" >&2
  exit 1
fi
$FC $FLAGS -c soc_harness.f90 -o soc_harness.o || exit 1
if [ "$(uname)" == "Darwin" ]; then
  export SDKROOT="$(xcrun --show-sdk-path)"
  LIB="$BUILD/libsocharness.dylib"
  $FC -shared -fopenmp -o "$LIB" *.o -undefined dynamic_lookup || exit 1
else
  LIB="$BUILD/libsocharness.so"
  $FC -shared -fopenmp -o "$LIB" *.o || exit 1
fi
echo "built $LIB"
