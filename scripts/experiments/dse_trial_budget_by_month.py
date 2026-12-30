"""dse_trial: the surface-to-600 hPa budget and the surface links, month by month (Mar-Jun).

Reuses dse_trial_dse_budget.py (same H, terms, anomalies). For each month m, over the
days of m in 2006 and 2007 (~60 days; anomalies still from the 31-day running mean):
  build-up share  cov(dH'/dt, X')/var(dH'/dt);  maintenance cov(H', X')/sd(H') (W m-2)
  r(T2m', SH'), r(SW'(t-1), T2m'(t)), r(T2m', DSE/cp 600-900 hPa'), mean SH, mean Ts-T1,
  mean soil moisture.
With ~60 autocorrelated days per month, differences in r below ~0.2 are noise.

Usage: python scripts/experiments/dse_trial_budget_by_month.py [RUN_DIR]
"""
import contextlib
import io
import json
import runpy
import sys

import numpy as np

with contextlib.redirect_stdout(io.StringIO()):
    g = runpy.run_path("scripts/experiments/dse_trial_dse_budget.py")
bm, anom, weights, BOXES, terms = g["bm"], g["anom"], g["weights"], g["BOXES"], g["terms"]
H, dHdt, dse69, time = g["H"], g["dHdt"], g["dse69"], g["time"]
d, OUT = g["d"], g["OUT"]
v = lambda n: d[n].values.astype(float)
T2, Ts, SW, SM = v("air_temperature_at_2m"), v("surface_temperature"), v("surface_sw_down"), \
    v("lwe_thickness_of_soil_moisture_content")
T1 = v("air_temperature")[:, 0]
ORDER = ["SH", "LW", "SW", "CONV", "RES"]


def stats(sel):
    def c(a, b):
        k = sel & np.isfinite(a) & np.isfinite(b)
        return float(np.cov(a[k], b[k])[0, 1])

    def r(a, b):
        k = sel & np.isfinite(a) & np.isfinite(b)
        return float(np.corrcoef(a[k], b[k])[0, 1])
    return c, r


res = {}
for name, box in BOXES.items():
    w = weights(box)
    Ha, dHa = anom(bm(H, w)), anom(bm(dHdt, w))
    Xa = {k: anom(bm(terms[k], w)) for k in ORDER}
    t2a, swa, sa = anom(bm(T2, w)), anom(bm(SW, w)), anom(bm(dse69, w))
    sh = bm(terms["SH"], w)
    G = bm(Ts, w) - bm(T1, w)
    sm = bm(SM, w)
    res[name] = {}
    for m, mon in [(3, "Mar"), (4, "Apr"), (5, "May"), (6, "Jun")]:
        sel = (time.month == m) & (time.year >= 2006)
        c, r = stats(sel)
        sdH = np.sqrt(c(Ha, Ha))
        res[name][mon] = {
            "build-up share": {k: round(c(dHa, Xa[k]) / c(dHa, dHa), 2) for k in ORDER},
            "maintenance (W/m2)": {k: round(c(Ha, Xa[k]) / sdH, 1) for k in ORDER},
            "r(T2m', SH')": round(r(t2a, Xa["SH"]), 2),
            "r(SW'(t-1), T2m')": round(r(np.roll(swa, 1), t2a), 2),
            "r(T2m', DSE600-900')": round(r(t2a, sa), 2),
            "mean SH (W/m2)": round(float(np.nanmean(sh[sel])), 1),
            "mean Ts-T1 (K)": round(float(np.nanmean(G[sel])), 2),
            "mean soil moisture (mm)": round(float(np.nanmean(sm[sel])) * 1000, 1),
        }

(OUT / "dse_trial_budget_by_month.json").write_text(json.dumps(res, indent=1))
for name, out in res.items():
    print(name)
    for mon, o in out.items():
        b, mt = o["build-up share"], o["maintenance (W/m2)"]
        rs = [o[k] for k in ("r(T2m', SH')", "r(SW'(t-1), T2m')", "r(T2m', DSE600-900')")]
        print(f"  {mon}: build-up SH {b['SH']:+.2f} RES {b['RES']:+.2f} CONV {b['CONV']:+.2f} | "
              f"maint SH {mt['SH']:+.1f} LW {mt['LW']:+.1f} CONV {mt['CONV']:+.1f} RES {mt['RES']:+.1f} | "
              f"r(T2m',SH') {rs[0]:+.2f} r(SW-1,T2m) {rs[1]:+.2f} r(T2m,DSE) {rs[2]:+.2f} | "
              f"SH {o['mean SH (W/m2)']} Ts-T1 {o['mean Ts-T1 (K)']} soil {o['mean soil moisture (mm)']}")
