#!/usr/bin/env bash
# Check that moving the line-by-line code leaves the spectral builder's output
# unchanged. Builds one SOCRATES band and one small CORK table:
#
#   scripts/lbl/check_builder_identity.sh baseline   # before the change
#   scripts/lbl/check_builder_identity.sh compare    # after it; exit 0 if identical
#
# The SOCRATES files are compared byte for byte. The CORK table is compared as a
# dataset, without the global attributes in DROPPED (the output directory and the
# path of the code). Needs SOCRATES_SRC and, for the first run, the network
# or a filled HITRAN cache; later runs read the cache only.
set -euo pipefail
cd "$(dirname "$0")/../.."
: "${SOCRATES_SRC:?point SOCRATES_SRC at a SOCRATES source tree}"
PYTHON="${PYTHON:-python}"
export PYTHONPATH="$PWD"
ROOT=spectral_build
case "${1:-}" in
  baseline) out=$ROOT/identity_baseline ;;
  compare)  out=$ROOT/identity_after; export CLIMT_HITRAN_OFFLINE=1
            [ -d $ROOT/identity_baseline ] || { echo "run '$0 baseline' first"; exit 2; } ;;
  *) echo "usage: $0 baseline|compare"; exit 2 ;;
esac
rm -rf "$out"; mkdir -p "$out"
time "$PYTHON" -m scripts.spectral build scripts/spectral/recipes/socrates/earth_ga9_lw.toml \
    --bands 2 --out "$out/socrates" > "$out/socrates.log"
time "$PYTHON" -m scripts.spectral build scripts/spectral/recipes/cork/mars_lw_g2.toml \
    --out "$out/cork" > "$out/cork.log"
[ "$1" = compare ] || { find "$out" -type f; exit 0; }

"$PYTHON" - "$ROOT/identity_baseline" "$out" <<'PY'
import filecmp, sys
from pathlib import Path
import xarray as xr

DROPPED = ("build_command", "kappa_engine")
a, b = map(Path, sys.argv[1:])
bad = []
spectral = sorted(p.name for p in (a / "socrates").glob("sp_*") if p.suffix != ".json")
assert spectral, "the baseline has no spectral file"
for name in spectral:
    if not filecmp.cmp(a / "socrates" / name, b / "socrates" / name, shallow=False):
        bad.append(name)
tables = sorted(p.name for p in (a / "cork").glob("*.nc"))
assert tables, "the baseline has no CORK table"
for name in tables:
    with xr.open_dataset(a / "cork" / name) as x, xr.open_dataset(b / "cork" / name) as y:
        x.attrs = {k: v for k, v in x.attrs.items() if k not in DROPPED}
        y.attrs = {k: v for k, v in y.attrs.items() if k not in DROPPED}
        if not x.identical(y):
            bad.append(name)
            print({k: (x.attrs.get(k), y.attrs.get(k)) for k in {**x.attrs, **y.attrs}
                   if str(x.attrs.get(k)) != str(y.attrs.get(k))})
print("identical:", ", ".join(n for n in spectral + tables if n not in bad))
if bad:
    sys.exit("differ: " + ", ".join(bad))
PY
