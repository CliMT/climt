#!/usr/bin/env bash
# Build and test climt-fortran's macOS (Apple silicon) wheels from the committed
# state of this checkout: scripts/build_fortran_mac_wheels.sh OUTPUT_DIR
#
# Needs, in an environment on PATH: pip install cibuildwheel==4.4.0
# and Homebrew gcc, and every Python below from python.org (cibuildwheel names
# the installer that is missing).
set -euo pipefail

mkdir -p "$1"
out=$(cd "$1" && pwd)
repo=$(cd "$(dirname "$0")/.." && pwd)
source=$(mktemp -d)
trap 'rm -rf "$source"' EXIT
git -C "$repo" archive HEAD fortran LICENSE | tar xf - -C "$source"

export CIBW_BUILD="cp311-* cp312-* cp313-* cp314-* cp315-*"
export CIBW_ARCHS_MACOS=arm64
# delocate copies Homebrew's libgfortran, libgomp and libquadmath into the wheel.
# They are built for a macOS version of their own, 15.0 for gcc 15.2, and the
# wheel cannot support an older one: delocate stops if they need a newer one.
export CIBW_ENVIRONMENT="CLIMT_ARCH=Darwin MACOSX_DEPLOYMENT_TARGET=15.0 SDKROOT=$(xcrun --show-sdk-path)"
export CIBW_TEST_REQUIRES=pytest
export CIBW_TEST_COMMAND="CLIMT_REQUIRE_FORTRAN=1 pytest {package}/tests -k 'not stub_wheel'"

cd "$source"
cibuildwheel --platform macos fortran --output-dir "$out"
ls -l "$out"
