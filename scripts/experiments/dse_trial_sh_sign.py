"""Why does sensible heat fall when T2m rises in dse_trial?  (paper-tasks #58)

The model's sensible heat flux is the bulk formula with a constant coefficient
(climt/_core/surface_fluxes.py):
    SH = rho cp C |V1| (Ts - T1),  C = 0.0011,  rho = p1/(Rd T1)
with T1, V1 the lowest-level temperature and wind. T2m is interpolated between
Ts and T1 (Monin-Obukhov, SurfaceLayerDiagnostics).

Two candidate reasons for r(T2m', SH') < 0:
  (a) temperature difference: air warmed from above or by advection raises T1
      more than Ts, so Ts - T1 and SH fall while T2m rises;
  (b) wind: windy days are cool (ventilated) and have larger |V1|, so SH rises
      while T2m falls.
Surface-forced warming (more sunshine) raises Ts first and gives r > 0.

Tests (box means over land, anomalies = minus 31-day running mean, 1 Mar-28 Jun 2006+2007):
  1. bulk check: SH from the formula with daily means vs the saved daily SH.
  2. split (identity, linearised about the seasonal mean, overbars = 31-day running mean):
       SH' ~ rho cp C [ |V1|bar (Ts - T1)' + (Ts - T1)bar |V1|' ]
     so cov(T2m', SH') splits into a temperature-difference part and a wind part.
  3. lead-lag correlations of SH' and SW' with T2m'.
  4. two drivers (regression, not a counterfactual): T2m', (Ts - T1)' and SH' each
     regressed on SW down' (surface forcing) and lowest-level horizontal temperature
     advection' -(u dT/dx + v dT/dy) (atmospheric forcing).

Usage: python scripts/experiments/dse_trial_sh_sign.py [RUN_DIR]
"""

import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

CP, RD, C, A = 1004.64, 287.04, 0.0011, 6.371e6
RUN = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("debug_data/ocean_ladder/dse_trial")
OUT = RUN / "analysis"
OUT.mkdir(exist_ok=True)
BOXES = {"NW": (25, 31, 68, 78), "CI": (20, 25, 75, 82),
         "IGP": (24, 29, 78, 88), "SE": (13, 18, 78, 85)}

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


v = lambda n: d[n].values.astype(float)
T1, u1, v1, p1 = (v(n)[:, 0] for n in ["air_temperature", "eastward_wind", "northward_wind", "air_pressure"])
Ts, T2, SH, SW = v("surface_temperature"), v("air_temperature_at_2m"), v(
    "surface_upward_sensible_heat_flux"), v("surface_sw_down")
LH = v("surface_upward_latent_heat_flux")
spd = np.hypot(u1, v1)
rho = p1 / (RD * T1)
SH_rec = rho * CP * C * spd * (Ts - T1)

# lowest-level horizontal temperature advection, centred differences on the box grid
phi, lam = np.radians(blat), np.radians(blon)
dTdy = np.gradient(T1, phi, axis=1) / A
dTdx = np.gradient(T1, lam, axis=2) / (A * np.cos(phi)[None, :, None])
ADV = -(u1 * dTdx + v1 * dTdy) * 86400  # K/day

time = d.time.to_index()
season = (time.month >= 3) & (time.month <= 6) & (time.year >= 2006)
run = lambda s: xr.DataArray(s).rolling(dim_0=31, center=True).mean().values
anom = lambda s: s - run(s)
bm = lambda f, w: np.nansum(f * w, axis=(1, 2))


def r(a, b):
    m = season & np.isfinite(a) & np.isfinite(b)
    return float(np.corrcoef(a[m], b[m])[0, 1])


def cov(a, b):
    m = season & np.isfinite(a) & np.isfinite(b)
    return float(np.cov(a[m], b[m])[0, 1])


def regress(y, xs):
    m = season & np.isfinite(y) & np.all([np.isfinite(x) for x in xs], 0)
    X = np.column_stack([(x[m] - x[m].mean()) / x[m].std() for x in xs])
    yy = (y[m] - y[m].mean()) / y[m].std()
    beta, *_ = np.linalg.lstsq(X, yy, rcond=None)
    r2 = 1 - np.var(yy - X @ beta) / np.var(yy)
    return [round(float(b), 2) for b in beta], round(float(r2), 2)


res, lagdata = {}, {}
for name, box in BOXES.items():
    w = weights(box)
    # advection on the box edge rows/cols uses one-sided differences; fine for interior boxes
    S = {k: bm(f, w) for k, f in dict(T2=T2, Ts=Ts, T1=T1, SH=SH, SHrec=SH_rec, SW=SW, LH=LH,
                                           spd=spd, rho=rho, ADV=ADV).items()}
    G = S["Ts"] - S["T1"]
    an = {k: anom(s) for k, s in S.items()}
    an["G"] = anom(G)
    k_bar = run(S["rho"]) * CP * C
    # linearised split of SH' (box-mean |V1| and Ts-T1; the bulk check says how well that holds)
    sh_temp = k_bar * run(S["spd"]) * an["G"]
    sh_wind = k_bar * run(G) * an["spd"]
    out = {
        "1 bulk check: r(SH, SH from formula with daily means)": round(r(S["SH"], S["SHrec"]), 3),
        "1 bulk check: r(SH', SHrec')": round(r(an["SH"], an["SHrec"]), 3),
        "mean SH (W/m2)": round(float(np.nanmean(S["SH"][season])), 1),
        "mean Ts-T1 (K)": round(float(np.nanmean(G[season])), 2),
        "mean |V1| (m/s)": round(float(np.nanmean(S["spd"][season])), 2),
        "r(T2m', SH')": round(r(an["T2"], an["SH"]), 2),
        "2 cov(T2m', SH') total (K W/m2)": round(cov(an["T2"], an["SH"]), 2),
        "2 cov(T2m', temperature-difference part)": round(cov(an["T2"], sh_temp), 2),
        "2 cov(T2m', wind part)": round(cov(an["T2"], sh_wind), 2),
        "2 r(SH', temperature-difference part)": round(r(an["SH"], sh_temp), 2),
        "2 r(SH', wind part)": round(r(an["SH"], sh_wind), 2),
        "r(T2m', Ts'-T1')": round(r(an["T2"], an["G"]), 2),
        "r(T2m', |V1|')": round(r(an["T2"], an["spd"]), 2),
        "slope Ts' on T1' (K/K)": round(cov(an["Ts"], an["T1"]) / cov(an["T1"], an["T1"]), 2),
        "r(SW', LH')": round(r(an["SW"], an["LH"]), 2),
        "r(SW', SH')": round(r(an["SW"], an["SH"]), 2),
        "r(SW', ADV')": round(r(an["SW"], an["ADV"]), 2),
    }
    for yname, y in [("T2m'", an["T2"]), ("(Ts-T1)'", an["G"]), ("SH'", an["SH"])]:
        beta, r2 = regress(y, [an["SW"], an["ADV"]])
        out[f"4 {yname} ~ SW' + ADV' : std betas, r2"] = [beta, r2]
    res[name] = out
    lags = range(-4, 5)
    lagdata[name] = {
        "SH": [r(np.roll(an["SH"], k), an["T2"]) for k in lags],  # k>0: SH leads T2m by k days
        "SW": [r(np.roll(an["SW"], k), an["T2"]) for k in lags],
        "ADV": [r(np.roll(an["ADV"], k), an["T2"]) for k in lags],
    }

(OUT / "dse_trial_sh_sign.json").write_text(json.dumps({"tests": res, "lags": lagdata}, indent=1))

fig, axs = plt.subplots(1, 4, figsize=(14, 3.2), sharey=True, constrained_layout=True)
for ax, (name, L) in zip(axs, lagdata.items()):
    for k, lab in [("SH", "SH'"), ("SW", "SW down'"), ("ADV", "T advection'")]:
        ax.plot(list(range(-4, 5)), L[k], "o-", label=lab)
    ax.axhline(0, color="k", lw=0.5)
    ax.axvline(0, color="k", lw=0.5)
    ax.set_title(name)
    ax.set_xlabel("lag (days, >0: driver leads T2m')")
axs[0].set_ylabel("r(driver'(t - lag), T2m'(t))")
axs[0].legend(fontsize=8)
fig.suptitle("dse_trial, MAM-JJ 2006+2007, box means over land")
fig.savefig(OUT / "dse_trial_sh_sign_lags.png", dpi=130)

for name, out in res.items():
    print(name)
    for k, val in out.items():
        print(f"  {k:52s} {val}")
    print("  lags -4..4  SH:", np.round(lagdata[name]["SH"], 2))
    print("              SW:", np.round(lagdata[name]["SW"], 2))
    print("             ADV:", np.round(lagdata[name]["ADV"], 2))
