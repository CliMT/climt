"""Fetched HITRANonline lines (isotopologue 1) against linepyline's netCDF lines.

Ran at commit e58c8bd9; needs a checkout from before Task 7 (which removed source="linepyline") to rerun.

For each SOCRATES recipe and each line gas, take the band with the most
linepyline lines of that gas and compare: line counts, the fraction of
linepyline lines matched by a fetched line within 1e-6 cm-1, the maximum
relative differences of S296, gamma_air, gamma_self, n_air and elower among
matched lines, and the unmatched lines' summed intensity as a fraction of the
band total (each side). Writes debug_data/spectral/check_fetched_lines.json.

Run in the linepyline env, single thread:
  SOCRATES_SRC=/path/to/socrates_2511 \
  SPECTRAL_REF_DIR=$PWD/debug_data/socrates_spectral/reference/spectral_files_THAI \
  NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 taskpolicy -c background \
    conda run -n linepyline python scripts/experiments/spectral/check_fetched_lines.py
"""
from __future__ import annotations

import glob
import json
import os
import sys

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, ROOT)

from scripts.spectral import recipe as recipe_mod  # noqa: E402
from scripts.spectral.data import hitran  # noqa: E402
from scripts.spectral.data.lines import load_lines  # noqa: E402

TOL_NU = 1e-6  # cm-1
PARAMS = ("S296", "gamma_air", "gamma_self", "n_air", "elower")
# Expected bounds. S296: .par %10.3E -> half a unit in the 4th significant
# digit, relative <= 5e-4 (1e-3 given in the plan). The others are fixed-point
# fields, so the rounding bound is absolute: half the last digit.
#   gamma_air F5.4 -> 5e-5 cm-1/atm, gamma_self F5.3 -> 5e-4, n_air F4.2 -> 5e-3,
#   elower F10.4 -> 5e-5 cm-1.
REL_BOUND = {"S296": 1e-3}
ABS_BOUND = {"gamma_air": 5e-5, "gamma_self": 5e-4, "n_air": 5e-3, "elower": 5e-5}
MIN_MATCHED = 0.999
MAX_UNMATCHED_INTENSITY = 1e-4
OUT = os.path.join(ROOT, "debug_data", "spectral", "check_fetched_lines.json")


def band_cm1(rec, band):
    lo_m, hi_m = rec.bands_m[band - 1]  # (long, short) wavelength in m
    return 1.0 / (100.0 * lo_m), 1.0 / (100.0 * hi_m)


def canonical(lines):
    """Sort by (nu, elower, S296, gamma_air): lines sharing a centre then pair up in order."""
    order = np.lexsort((lines.gamma_air, lines.S296, lines.elower, lines.nu))
    return type(lines)(*(a[order] for a in lines))


def match(a_nu, b_nu):
    """Index into b for each a, and whether it is within TOL_NU.

    Lines can share a centre (blends, hyperfine copies), so nearest-centre
    matching would pair them arbitrarily. The k-th line of a run of centres
    within TOL_NU in a is paired with the k-th such line in b (both sides in
    canonical order).
    """
    if len(b_nu) == 0:
        return np.zeros(len(a_nu), int), np.zeros(len(a_nu), bool)
    i = np.arange(len(a_nu))
    rank = i - np.searchsorted(a_nu, a_nu - TOL_NU, "left")
    j = np.searchsorted(b_nu, a_nu - TOL_NU, "left") + rank
    ok = j < len(b_nu)
    j = np.minimum(j, len(b_nu) - 1)
    ok &= np.abs(b_nu[j] - a_nu) <= TOL_NU
    return j, ok


def compare(ref, new):
    ref, new = canonical(ref), canonical(new)
    jr, okr = match(ref.nu, new.nu)
    jn, okn = match(new.nu, ref.nu)
    ir = np.nonzero(okr)[0]
    m = jr[ir]
    out = {
        "n_linepyline": int(len(ref.nu)), "n_fetched": int(len(new.nu)),
        "n_matched": int(okr.sum()),
        "matched_fraction_linepyline": float(okr.mean()) if len(ref.nu) else None,
        "matched_fraction_fetched": float(okn.mean()) if len(new.nu) else None,
        "duplicate_matches": int(len(m) - len(np.unique(m))),
        "unmatched_intensity_fraction_linepyline": float(ref.S296[~okr].sum() / ref.S296.sum()),
        "unmatched_intensity_fraction_fetched": float(new.S296[~okn].sum() / new.S296.sum()),
        "max_rel_diff": {}, "max_abs_diff": {},
    }
    for p in PARAMS:
        a, b = getattr(ref, p)[ir], getattr(new, p)[m]
        d = np.abs(a - b)
        scale = np.maximum(np.abs(a), np.abs(b))
        rel = np.divide(d, scale, out=np.zeros_like(d), where=scale > 0)
        out["max_rel_diff"][p] = float(rel.max()) if len(d) else None
        out["max_abs_diff"][p] = float(d.max()) if len(d) else None
    fails = []
    if min(out["matched_fraction_linepyline"], out["matched_fraction_fetched"]) < MIN_MATCHED:
        fails.append("matched_fraction")
    if max(out["unmatched_intensity_fraction_linepyline"],
           out["unmatched_intensity_fraction_fetched"]) > MAX_UNMATCHED_INTENSITY:
        fails.append("unmatched_intensity")
    for p, bnd in REL_BOUND.items():
        if out["max_rel_diff"][p] > bnd:
            fails.append(p)
    for p, bnd in ABS_BOUND.items():
        if out["max_abs_diff"][p] > bnd * (1 + 1e-9) + 1e-12:
            fails.append(p)
    out["fails"] = fails
    out["pass"] = not fails
    return out


def main():
    rows = []
    paths = sorted(glob.glob(os.path.join(ROOT, "scripts", "spectral", "recipes", "socrates", "*.toml")))
    for path in paths:
        rec = recipe_mod.load(path)
        for gas, lg in rec.lines.items():
            counts = {}
            for b in lg.bands:
                lo, hi = band_cm1(rec, b)
                counts[b] = len(load_lines(gas, lo, hi, source="linepyline").nu)
            band = max(counts, key=lambda b: (counts[b], -b))
            lo, hi = band_cm1(rec, band)
            ref = load_lines(gas, lo, hi, source="linepyline")
            iso_lpl = sorted({int(i) for i in ref.iso_id})
            keep = ref.iso_id == 1
            ref = type(ref)(*(a[keep] for a in ref))
            new = load_lines(gas, lo, hi, source="hitran", isotopologues=[1])
            fp = hitran.fetch_lines(gas, lo, hi, isotopologues=[1])
            row = {"recipe": os.path.basename(path), "gas": gas, "band": band,
                   "nu_min": lo, "nu_max": hi, "linepyline_isotopologues": iso_lpl,
                   "fetched": hitran.provenance(fp), **compare(ref, new)}
            rows.append(row)
            print(f"{row['recipe']:24s} {gas:4s} b{band:<3d} lpl={row['n_linepyline']:7d} "
                  f"fetch={row['n_fetched']:7d} mf={row['matched_fraction_linepyline']:.6f}/"
                  f"{row['matched_fraction_fetched']:.6f} uI={row['unmatched_intensity_fraction_linepyline']:.2e}/"
                  f"{row['unmatched_intensity_fraction_fetched']:.2e} "
                  f"rel={ {k: f'{v:.1e}' for k, v in row['max_rel_diff'].items()} } "
                  f"abs={ {k: f'{v:.1e}' for k, v in row['max_abs_diff'].items()} } "
                  f"{'PASS' if row['pass'] else 'FAIL ' + ','.join(row['fails'])}", flush=True)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as fh:
        json.dump({"tol_nu_cm1": TOL_NU, "rel_bounds": REL_BOUND, "abs_bounds": ABS_BOUND,
                   "min_matched_fraction": MIN_MATCHED,
                   "max_unmatched_intensity_fraction": MAX_UNMATCHED_INTENSITY,
                   "rows": rows}, fh, indent=1, default=str)
    n_pass = sum(r["pass"] for r in rows)
    print(f"{n_pass}/{len(rows)} rows pass; wrote {OUT}")


if __name__ == "__main__":
    main()
