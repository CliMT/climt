#!/bin/bash
# Build and test the macOS (arm64) wheels of climt-fortran on your own Mac.
#
#   fortran/build_mac_wheels.sh [commit or tag]      (default: HEAD)
#
# The sources are taken from the commit, not from the working tree, so neither
# uncommitted changes nor old build products reach a wheel. The wheels go to
# dist/mac-<version>/. Attach them to the draft GitHub release before you
# publish it: release_climt_fortran.yml builds everything else and refuses to
# publish without them (see climt_release_checks.txt).
#
# Needed once:
#   - Homebrew gcc, pinned with `brew pin gcc`. delocate copies its libgfortran,
#     libgomp and libquadmath into the wheel, and they must be built for a macOS
#     no newer than MACOSX_DEPLOYMENT_TARGET below. A gcc installed under a
#     newer macOS is not, and the build then stops with a DelocationError.
#     Raising the target instead drops every user below that macOS.
#   - CPython 3.11 and 3.12 from the python.org installers
#   - cibuildwheel 3.3.1; CIBUILDWHEEL gives its path if it is not on PATH
set -euo pipefail

ref=${1:-HEAD}
cibuildwheel=${CIBUILDWHEEL:-cibuildwheel}
root=$(git -C "$(dirname "$0")" rev-parse --show-toplevel)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT

git -C "$root" archive "$ref" fortran | tar -x -C "$work"
version=$(sed -n 's/^ *version="\(.*\)",$/\1/p' "$work/fortran/setup.py")
out="$root/dist/mac-$version"
if compgen -G "$out/*.whl" > /dev/null; then
    echo "$out already holds wheels; move them away first" >&2
    exit 1
fi

export CIBW_BUILD="cp311-* cp312-*"
export CIBW_ARCHS_MACOS="arm64"
export CIBW_ENVIRONMENT="CLIMT_ARCH=Darwin MACOSX_DEPLOYMENT_TARGET=15.0"
export CIBW_TEST_REQUIRES="pytest"
export CIBW_TEST_COMMAND="CLIMT_REQUIRE_FORTRAN=1 pytest {package}/tests -k 'not stub_wheel'"
cd "$work"
"$cibuildwheel" fortran --platform macos --output-dir "$out"

echo "Wheels of climt-fortran $version from $(git -C "$root" rev-parse --short "$ref"):"
ls "$out"/*.whl
