"""How tightly do T2m and Ts follow lower-tropospheric DSE in the dse_trial run?

climt-paper-tasks #58 (perpetual-ENSO design). Picks the box and layer for the
ENSO runs. For each of four South Asian boxes and three layers it correlates
the box-mean anomaly of T2m (and Ts) with the box-mean anomaly of DSE/cp, and
does the same for the day-to-day changes.

Definitions (all box means are cos(lat) x land fraction x box-overlap weighted):
  DSE/cp = T + Phi/cp, Phi integrated hydrostatically from the surface:
      Phi_1 = Phi_s + R Tv_1 ln(ps/p_1),
      Phi_{k+1} = Phi_k + R (Tv_k + Tv_{k+1})/2 ln(p_k/p_{k+1}),  Tv = T(1+0.608q).
  Layer mean = Delta-p weighted mean over the levels whose p lies in the layer.
  Anomaly x' = x - (31-day centred running mean of x)   (removes the seasonal cycle)
  Daily change dx(t) = x(t) - x(t-1)
  Season: 1 Mar - 28 Jun of 2006 and 2007 (the run ends 28 Jun 2007).

Usage: python scripts/experiments/dse_trial_analysis.py [RUN_DIR]
"""

import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

CP, RD, G = 1004.64, 287.04, 9.80665

RUN = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(
    "debug_data/ocean_ladder/dse_trial")
OUT = RUN / "analysis"
OUT.mkdir(exist_ok=True)

BOXES = {  # lat0, lat1, lon0, lon1
    "NW (Hardik) 25-31N 68-78E": (25, 31, 68, 78),
    "Central India 20-25N 75-82E": (20, 25, 75, 82),
    "Indo-Gangetic 24-29N 78-88E": (24, 29, 78, 88),
    "SE coast 13-18N 78-85E": (13, 18, 78, 85),
}
LAYERS = {"lowest level": None, "900-980 hPa": (900e2, 980e2),
          "600-900 hPa": (600e2, 900e2)}

d = xr.open_dataset(RUN / "daily_box.nc")
geo = xr.open_dataset(RUN / "amip_geography.nc")
blat = d.box_latitude.values[:, 0]
blon = d.box_longitude.values[0]

# map the box onto the geography grid (rows north->south, lon = 3.75 * j)
x, _ = np.polynomial.legendre.leggauss(geo.sizes["lat"])
glat = np.degrees(np.arcsin(x))[::-1]
ii = [int(np.argmin(abs(glat - la))) for la in blat]
jj = [int(round(lo / (360 / geo.sizes["lon"]))) for lo in blon]
land = (geo.area_type.values[np.ix_(ii, jj)] == "land").astype(float)
phis = geo.surface_geopotential.values[np.ix_(ii, jj)]

# cell edges for overlap fractions
dlat = abs(np.diff(blat)).mean()
dlon = np.diff(blon).mean()


def overlap(c, h, a0, a1):
    return np.clip(np.minimum(c + h / 2, a1) - np.maximum(c - h / 2, a0), 0, None) / h


def weights(box):
    la0, la1, lo0, lo1 = box
    w = (overlap(blat, dlat, la0, la1)[:, None] * overlap(blon, dlon, lo0, lo1)[None, :]
         * np.cos(np.radians(blat))[:, None] * land)
    return w / w.sum()


# geopotential and DSE/cp on levels (time, level, lat, lon)
T = d.air_temperature.values.astype(float)
q = d.specific_humidity.values.astype(float)
p = d.air_pressure.values.astype(float)
ps = d.surface_air_pressure.values.astype(float)
Tv = T * (1 + 0.608 * q)
phi = np.empty_like(T)
phi[:, 0] = phis + RD * Tv[:, 0] * np.log(ps / p[:, 0])
for k in range(1, T.shape[1]):
    phi[:, k] = phi[:, k - 1] + RD * 0.5 * (Tv[:, k - 1] + Tv[:, k]) * np.log(p[:, k - 1] / p[:, k])
s = T + phi / CP  # DSE / cp, K

# Delta-p of each level from midpoints between levels (surface below level 1)
pe = np.concatenate([ps[:, None], 0.5 * (p[:, 1:] + p[:, :-1]), (1.5 * p[:, -1] - 0.5 * p[:, -2])[:, None]], 1)
dp = pe[:, :-1] - pe[:, 1:]


def layer_field(layer):
    if layer is None:
        return s[:, 0]
    lo, hi = layer
    m = (p >= lo) & (p <= hi)
    w = dp * m
    with np.errstate(invalid="ignore"):
        return (s * w).sum(1) / w.sum(1)


time = d.time.to_index()
season = (time.month >= 3) & (time.month <= 6) & (time.year >= 2006)


def boxmean(f, w):
    ok = np.isfinite(f).all(0)  # cells where the layer exists every day
    ww = w * ok
    return np.nansum(f * ww, axis=(1, 2)) / ww.sum()


def anom(x):
    return x - xr.DataArray(x).rolling(dim_0=31, center=True).mean().values


def stats(a, b):
    m = np.isfinite(a) & np.isfinite(b)
    a, b = a[m], b[m]
    r = np.corrcoef(a, b)[0, 1]
    slope = np.polyfit(b, a, 1)[0]
    return dict(r=round(float(r), 3), r2=round(float(r * r), 3),
                slope_K_per_K=round(float(slope), 3), n=int(m.sum()),
                std_target_K=round(float(a.std()), 2), std_dse_K=round(float(b.std()), 2))


targets = {"T2m": d.air_temperature_at_2m.values.astype(float),
           "Ts": d.surface_temperature.values.astype(float)}
extras = {"SW down": d.surface_sw_down.values.astype(float),
          "SH up": d.surface_upward_sensible_heat_flux.values.astype(float)}

results = {}
layer_series = {L: layer_field(v) for L, v in LAYERS.items()}
for bname, box in BOXES.items():
    w = weights(box)
    res = {"n_cells_weighted": int((w > 0).sum())}
    for tname, tf in targets.items():
        t = boxmean(tf, w)
        for lname, lf in layer_series.items():
            sl = boxmean(lf, w)
            ta, sa = anom(t), anom(sl)
            res[f"{tname} anom vs {lname}"] = stats(ta[season], sa[season])
            dt, ds = np.r_[np.nan, np.diff(t)], np.r_[np.nan, np.diff(sl)]
            res[f"{tname} daily change vs {lname}"] = stats(dt[season], ds[season])
    t2a = anom(boxmean(targets["T2m"], w))
    for ename, ef in extras.items():
        ea = anom(boxmean(ef, w))
        m = season & np.isfinite(t2a) & np.isfinite(ea)
        res[f"T2m anom vs {ename} anom (r)"] = round(float(np.corrcoef(t2a[m], ea[m])[0, 1]), 3)
    results[bname] = res

(OUT / "dse_trial_correlations.json").write_text(json.dumps(results, indent=1))

# figure: r for each box x layer, four panels (T2m/Ts x anomaly/daily change)
fig, axs = plt.subplots(2, 2, figsize=(10, 6.5), constrained_layout=True)
for ax, (tname, kind) in zip(axs.flat, [("T2m", "anom"), ("T2m", "daily change"),
                                         ("Ts", "anom"), ("Ts", "daily change")]):
    M = np.array([[results[b][f"{tname} {kind} vs {L}"]["r"] for L in LAYERS] for b in BOXES])
    im = ax.imshow(M, vmin=0, vmax=1, cmap="viridis")
    for (i, j), v in np.ndenumerate(M):
        ax.text(j, i, f"{v:.2f}", ha="center", va="center", color="w" if v < 0.6 else "k")
    ax.set_xticks(range(len(LAYERS)), [L.replace(" ", "\n", 1) for L in LAYERS], fontsize=8)
    ax.set_yticks(range(len(BOXES)), [b.rsplit(" ", 2)[0] for b in BOXES], fontsize=8)
    ax.set_title(f"r({tname} {kind}, DSE/cp {kind})", fontsize=10)
fig.colorbar(im, ax=axs, shrink=0.6, label="correlation")
fig.suptitle("dse_trial, 1 Mar-28 Jun 2006 + 2007, box means over land")
fig.savefig(OUT / "dse_trial_correlations.png", dpi=130)

# time series for the NW box, 600-900 hPa, 2006 season
w = weights(BOXES["NW (Hardik) 25-31N 68-78E"])
fig, ax = plt.subplots(figsize=(10, 3.5), constrained_layout=True)
sel = (time.year == 2006) & season
for name, f, kw in [("T2m", targets["T2m"], {}), ("Ts", targets["Ts"], {"alpha": 0.6})]:
    ax.plot(time[sel], anom(boxmean(f, w))[sel], label=f"{name}'", **kw)
for L in ["900-980 hPa", "600-900 hPa"]:
    ax.plot(time[sel], anom(boxmean(layer_series[L], w))[sel], "--", label=f"DSE/cp' {L}")
ax.axhline(0, color="k", lw=0.5)
ax.set_ylabel("anomaly (K)")
ax.legend(fontsize=8, ncol=4)
ax.set_title("NW box, MAM-JJ 2006: anomalies from a 31-day running mean")
fig.savefig(OUT / "dse_trial_nw_timeseries.png", dpi=130)

for b, r in results.items():
    print(b, f"(cells {r['n_cells_weighted']})")
    for k, v in r.items():
        if isinstance(v, dict):
            print(f"  {k:40s} r={v['r']:.2f} slope={v['slope_K_per_K']:.2f} "
                  f"sd={v['std_target_K']}/{v['std_dse_K']} K n={v['n']}")
        elif k != "n_cells_weighted":
            print(f"  {k:40s} r={v:.2f}")
