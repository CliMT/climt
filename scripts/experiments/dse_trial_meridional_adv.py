"""Sign of meridional temperature advection while lower-tropospheric DSE anomalies build (dse_trial).

The model levels follow the terrain, so gradients along them are wrong next to the
Himalaya. Here T, u and v are interpolated (linear in ln p) in each column onto
fixed pressure levels 950, 925, ..., 600 hPa. Gradients are taken on those surfaces,
and only where both neighbours are above ground.
  MADV = sum_p cp (-v dT/dy) dp/g,  ZADV = sum_p cp (-u dT/dx) dp/g   (W m-2)
summed over the pressure levels above ground in each cell, from the surface to 600 hPa.
Split of MADV with bars = 31-day running mean and primes = departures from it:
  -v dT/dy = -vbar dTbar/dy  - v' dTbar/dy  - vbar dT'/dy  - v' dT'/dy
Diagnostics, against H' (the surface-to-sigma 0.6 enthalpy of dse_trial_dse_budget.py):
  build-up share cov(dH'/dt, X')/var(dH'/dt) (bookkeeping, not causation),
  maintenance cov(H', X')/sd(H') in W m-2,
  lagged r(X'(t-k), H'(t)), k > 0: X leads.

Usage: python scripts/experiments/dse_trial_meridional_adv.py [RUN_DIR]
"""

import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

CP, RD, G, A_E = 1004.64, 287.04, 9.80665, 6.371e6
RUN = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("debug_data/ocean_ladder/dse_trial")
OUT = RUN / "analysis"
BOXES = {"NW": (25, 31, 68, 78), "CI": (20, 25, 75, 82),
         "IGP": (24, 29, 78, 88), "SE": (13, 18, 78, 85)}
PLEV = np.arange(950e2, 599e2, -25e2)

d = xr.open_dataset(RUN / "daily_box.nc")
geo = xr.open_dataset(RUN / "amip_geography.nc")
blat = d.box_latitude.values[:, 0]
blon = d.box_longitude.values[0]
x, _ = np.polynomial.legendre.leggauss(geo.sizes["lat"])
glat = np.degrees(np.arcsin(x))[::-1]
ii = [int(np.argmin(abs(glat - la))) for la in blat]
jj = [int(round(lo / (360 / geo.sizes["lon"]))) for lo in blon]
land = (geo.area_type.values[np.ix_(ii, jj)] == "land").astype(float)
dlat, dlon = abs(np.diff(blat)).mean(), np.diff(blon).mean()


def overlap(c, h, a0, a1):
    return np.clip(np.minimum(c + h / 2, a1) - np.maximum(c - h / 2, a0), 0, None) / h


def weights(box):
    la0, la1, lo0, lo1 = box
    w = (overlap(blat, dlat, la0, la1)[:, None] * overlap(blon, dlon, lo0, lo1)[None, :]
         * np.cos(np.radians(blat))[:, None] * land)
    return w / w.sum()


v_ = lambda n: d[n].values.astype(float)
T, u, v, p, ps = (v_(n) for n in ["air_temperature", "eastward_wind", "northward_wind",
                                  "air_pressure", "surface_air_pressure"])
lnp = np.log(p)


def to_p(f, P):
    """f on model levels -> pressure P (linear in ln p); NaN below the lowest level."""
    k = (p > P).sum(1)                                        # levels below P
    k = np.clip(k, 1, p.shape[1] - 1)[:, None]
    lo, hi = np.take_along_axis(lnp, k - 1, 1)[:, 0], np.take_along_axis(lnp, k, 1)[:, 0]
    flo, fhi = np.take_along_axis(f, k - 1, 1)[:, 0], np.take_along_axis(f, k, 1)[:, 0]
    a = (np.log(P) - lo) / (hi - lo)
    out = flo + a * (fhi - flo)
    out[p[:, 0] < P] = np.nan                                 # P below the lowest model level
    return out


Tp = np.stack([to_p(T, P) for P in PLEV], 1)                 # (time, plev, lat, lon)
up = np.stack([to_p(u, P) for P in PLEV], 1)
vp = np.stack([to_p(v, P) for P in PLEV], 1)
# layer thickness of each pressure level: 25 hPa, the bottom one cut at the surface
pe = np.r_[PLEV[0] + 12.5e2, PLEV - 12.5e2]
dpp = (np.minimum(ps[:, None], pe[None, :-1, None, None]) - pe[None, 1:, None, None]).clip(0)
dpp = np.where(np.isfinite(Tp), dpp, 0.0)

phr, lmr = np.radians(blat), np.radians(blon)


def ddy(f):  # centred, NaN if a neighbour is underground (np.gradient propagates NaN)
    return np.gradient(f, phr, axis=2) / A_E


def ddx(f):
    return np.gradient(f, lmr, axis=3) / (A_E * np.cos(phr)[None, None, :, None])


run = lambda a: xr.DataArray(a).rolling(dim_0=31, center=True).mean().values
time = d.time.to_index()
season = (time.month >= 3) & (time.month <= 6) & (time.year >= 2006)
# keep, in each cell, only the pressure levels where the cell and its neighbours are above
# ground on every day of the season; the column then starts at the lowest such level
ok = (np.isfinite(ddy(Tp)) & np.isfinite(ddx(Tp)))[season].all(0)    # (plev, lat, lon)
dpp = np.where(ok[None], dpp, 0.0)
p_bottom = np.where(ok.any(0), PLEV[np.argmax(ok, axis=0)], np.nan)  # lowest kept level, Pa
Tbar, vbar = run(Tp), run(vp)
Tpr, vpr = Tp - Tbar, vp - vbar
col = lambda adv: np.nansum(CP * np.where(dpp > 0, adv, 0.0) * dpp / G, axis=1)
parts = {
    "MADV": col(-vp * ddy(Tp)),
    "ZADV": col(-up * ddx(Tp)),
    "-vbar dTbar/dy": col(-vbar * ddy(Tbar)),
    "-v' dTbar/dy": col(-vpr * ddy(Tbar)),
    "-vbar dT'/dy": col(-vbar * ddy(Tpr)),
    "-v' dT'/dy": col(-vpr * ddy(Tpr)),
}
badcell = ~ok.any(0)

# H from dse_trial_dse_budget.py (sigma column to level 12)
sig = np.nanmean(p / ps[:, None], axis=0)
sige = np.concatenate([np.ones_like(sig[:1]), 0.5 * (sig[1:] + sig[:-1]), (1.5 * sig[-1] - 0.5 * sig[-2])[None]], 0)
H = (CP * T * ps[:, None] * (sige[:-1] - sige[1:])[None] / G).sum(1)
dHdt = np.full_like(H, np.nan)
dHdt[1:-1] = (H[2:] - H[:-2]) / (2 * 86400)

anom = lambda a: a - run(a)


def bm(f, w):
    ww = w * ~badcell
    out = np.nansum(f * ww, axis=(1, 2)) / ww.sum()
    out[~np.isfinite(f).any((1, 2))] = np.nan
    return out


def c(a, b):
    k = season & np.isfinite(a) & np.isfinite(b)
    return float(np.cov(a[k], b[k])[0, 1])


def r(a, b):
    k = season & np.isfinite(a) & np.isfinite(b)
    return float(np.corrcoef(a[k], b[k])[0, 1])


res, lags = {}, {}
for name, box in BOXES.items():
    w = weights(box)
    Ha, dHa = anom(bm(H, w)), anom(bm(dHdt, w))
    sdH = np.sqrt(c(Ha, Ha))
    vbox = bm(np.nanmean(np.where(dpp > 0, vp, np.nan), 1), w)
    dTdy_box = bm(np.nanmean(np.where(dpp > 0, ddy(Tp), np.nan), 1), w) * 1e6  # K per 1000 km
    out = {"cells used (weight > 0)": int(((w * ~badcell) > 0).sum()),
           "cells in box": int((w > 0).sum()),
           "lowest kept level, weighted mean (hPa)": round(float(np.nansum(np.nan_to_num(p_bottom) * w * ~badcell) / (w * ~badcell).sum() / 100)),
           "season mean v (m/s)": round(float(np.nanmean(vbox[season])), 2),
           "season mean dT/dy (K per 1000 km)": round(float(np.nanmean(dTdy_box[season])), 2)}
    for k_, f in parts.items():
        X = bm(f, w)
        Xa = anom(X)
        out[k_] = {"season mean (W/m2)": round(float(np.nanmean(X[season])), 1),
                   "sd' (W/m2)": round(float(np.sqrt(c(Xa, Xa))), 1),
                   "build-up share": round(c(dHa, Xa) / c(dHa, dHa), 2),
                   "maintenance (W/m2)": round(c(Ha, Xa) / sdH, 1),
                   "r(X', dH'/dt)": round(r(Xa, dHa), 2)}
        if k_ in ("MADV", "ZADV", "-v' dTbar/dy"):
            lags.setdefault(name, {})[k_] = [round(r(np.roll(Xa, k), Ha), 2) for k in range(-4, 5)]
    res[name] = out

(OUT / "dse_trial_meridional_adv.json").write_text(json.dumps({"tests": res, "lags": lags}, indent=1))

fig, axs = plt.subplots(1, 4, figsize=(14, 3.2), sharey=True, constrained_layout=True)
for ax, (name, L) in zip(axs, lags.items()):
    for k_, vals in L.items():
        ax.plot(range(-4, 5), vals, "o-", label=k_)
    ax.axhline(0, color="k", lw=0.5)
    ax.axvline(0, color="k", lw=0.5)
    ax.set_title(name)
    ax.set_xlabel("lag (days, >0: advection leads H')")
axs[0].set_ylabel("r(X'(t - lag), H'(t))")
axs[0].legend(fontsize=7)
fig.suptitle("dse_trial: advection on pressure surfaces vs surface-600 hPa enthalpy anomaly, MAM-JJ 2006+2007")
fig.savefig(OUT / "dse_trial_meridional_adv_lags.png", dpi=130)

for name, out in res.items():
    print(name)
    for k_, val in out.items():
        print(f"  {k_:34s} {val}")
    for k_, vals in lags[name].items():
        print(f"  lag -4..4 {k_:20s} {vals}")
