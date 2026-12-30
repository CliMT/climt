"""Variance of daily T2m over the dse_trial box, March-May (MAM) 2006 and 2007.

Two panels:
  raw:     var over MAM days of the daily-mean T2m (includes the spring warming trend)
  anomaly: var over MAM days of T2m' = T2m - (31-day centred running mean of T2m)
Each year's variance is taken separately and the two years averaged, so the
difference between the two years' mean T2m does not count as variance.

Usage: python scripts/experiments/dse_trial_t2m_variance.py [RUN_DIR]
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from matplotlib.patches import Rectangle

RUN = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("debug_data/ocean_ladder/dse_trial")
OUT = RUN / "analysis"
OUT.mkdir(exist_ok=True)

BOXES = {"NW": (25, 31, 68, 78), "CI": (20, 25, 75, 82),
         "IGP": (24, 29, 78, 88), "SE": (13, 18, 78, 85)}

d = xr.open_dataset(RUN / "daily_box.nc")
geo = xr.open_dataset(RUN / "amip_geography.nc")
lat = d.box_latitude.values[:, 0]
lon = d.box_longitude.values[0]
x, _ = np.polynomial.legendre.leggauss(geo.sizes["lat"])
glat = np.degrees(np.arcsin(x))[::-1]
ii = [int(np.argmin(abs(glat - la))) for la in lat]
jj = [int(round(lo / (360 / geo.sizes["lon"]))) for lo in lon]
sea = geo.area_type.values[np.ix_(ii, jj)] == "sea"

t2 = d.air_temperature_at_2m.astype(float)
anom = t2 - t2.rolling(time=31, center=True).mean()
mam = t2.time.dt.month.isin([3, 4, 5]) & (t2.time.dt.year >= 2006)


def var_mam(f):
    f = f.sel(time=mam)
    return f.groupby("time.year").var("time").mean("year").values


fields = {"raw daily T2m": var_mam(t2), "daily T2m anomaly (minus 31-day running mean)": var_mam(anom)}

# cell edges for pcolormesh
late = np.r_[lat[0] + (lat[0] - lat[1]) / 2, (lat[1:] + lat[:-1]) / 2, lat[-1] - (lat[-2] - lat[-1]) / 2]
dl = np.diff(lon).mean()
lone = np.r_[lon - dl / 2, lon[-1] + dl / 2]

fig, axs = plt.subplots(1, 2, figsize=(12, 4.8), constrained_layout=True)
for ax, (name, v) in zip(axs, fields.items()):
    pm = ax.pcolormesh(lone, late, v, cmap="magma_r", vmin=0, vmax=np.nanpercentile(v, 98))
    ax.contour(lon, lat, sea.astype(float), [0.5], colors="0.3", linewidths=0.8)
    for b, (a0, a1, b0, b1) in BOXES.items():
        ax.add_patch(Rectangle((b0, a0), b1 - b0, a1 - a0, fill=False, ec="c", lw=1.3))
        ax.text(b0 + 0.3, a1 - 1.3, b, color="c", fontsize=8, weight="bold")
    ax.set_title(f"variance of {name}", fontsize=10)
    ax.set_xlabel("longitude (°E)")
    ax.set_ylabel("latitude (°N)")
    ax.set_aspect("equal")
    fig.colorbar(pm, ax=ax, shrink=0.8, label="K²")
fig.suptitle("dse_trial, T2m variance over March-May days, mean of 2006 and 2007 (grey: coastline)")
fig.savefig(OUT / "dse_trial_t2m_variance_mam.png", dpi=130)

for name, v in fields.items():
    print(name)
    for b, (a0, a1, b0, b1) in BOXES.items():
        m = (lat[:, None] > a0) & (lat[:, None] < a1) & (lon[None] > b0) & (lon[None] < b1) & ~sea
        print(f"  {b:4s} cells {m.sum()}: mean var {np.nanmean(v[m]):.2f} K^2 (sd {np.sqrt(np.nanmean(v[m])):.2f} K)")
