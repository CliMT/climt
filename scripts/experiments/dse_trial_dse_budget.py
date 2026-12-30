"""What builds lower-tropospheric DSE anomalies in dse_trial?  (paper-tasks #58)

Budget of the enthalpy of the column from the surface to the top of the 12th
model level (sigma ~ 0.6, i.e. ~600 hPa over the plains), per unit area:
    H = sum_k cp T_k dp_k / g,   dp_k = ps * (sigma thickness of level k)
    dH/dt = SH + LW + SW + CONV + RES
  SH   surface sensible heat flux (the boundary layer diffuses it upward and
       conserves it, provided its top stays below sigma ~0.6)
  LW, SW, CONV = sum_k cp Q_k dp_k / g of the saved temperature tendencies
  RES  everything else: horizontal and vertical advection, adiabatic warming by
       subsidence, large-scale condensation heating, boundary-layer flux through
       the top, and the error of using daily means. Closed by construction.
DSE/cp of the 600-900 hPa layer differs from H mainly by the geopotential of the
levels, which the T anomalies below set; r(H', DSE') is printed as a check.

Anomaly x' = x - 31-day centred running mean; season 1 Mar - 28 Jun 2006 + 2007.
Two bookkeeping identities (they say where the anomaly energy goes, not what causes what):
  maintenance  cov(H', X') / sd(H')   in W m-2; sums to cov(H', dH'/dt)/sd(H') ~ 0.
               > 0: X adds energy where H' is already high (sustains anomalies)
               < 0: X damps them
  build-up     cov(dH'/dt, X') / var(dH'/dt); sums to 1: the share of the
               day-to-day change of H' that X carries.

Usage: python scripts/experiments/dse_trial_dse_budget.py [RUN_DIR]
"""

import json
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

CP, RD, G = 1004.64, 287.04, 9.80665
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
phis = geo.surface_geopotential.values[np.ix_(ii, jj)]
dlat, dlon = abs(np.diff(blat)).mean(), np.diff(blon).mean()


def overlap(c, h, a0, a1):
    return np.clip(np.minimum(c + h / 2, a1) - np.maximum(c - h / 2, a0), 0, None) / h


def weights(box):
    la0, la1, lo0, lo1 = box
    w = (overlap(blat, dlat, la0, la1)[:, None] * overlap(blon, dlon, lo0, lo1)[None, :]
         * np.cos(np.radians(blat))[:, None] * land)
    return w / w.sum()


v = lambda n: d[n].values.astype(float)
T, q, p, ps = v("air_temperature"), v("specific_humidity"), v("air_pressure"), v("surface_air_pressure")
omega = v("lagrangian_tendency_of_air_pressure")
Q = {k: v(f"air_temperature_tendency_from_{n}") / 86400 for k, n in
     [("LW", "longwave"), ("SW", "shortwave"), ("CONV", "convection")]}
SH = v("surface_upward_sensible_heat_flux")

# sigma of each level from the time-mean p/ps, interfaces at midpoints, bottom 1
sig = np.nanmean(p / ps[:, None], axis=0)                 # (lev, lat, lon)
sige = np.concatenate([np.ones_like(sig[:1]), 0.5 * (sig[1:] + sig[:-1]),
                       (1.5 * sig[-1] - 0.5 * sig[-2])[None]], 0)
dsig = sige[:-1] - sige[1:]
dp = ps[:, None] * dsig[None]                             # (time, lev, lat, lon)

H = (CP * T * dp / G).sum(1)
terms = {k: (CP * q_ * dp / G).sum(1) for k, q_ in Q.items()}
terms["SH"] = SH
dHdt = np.full_like(H, np.nan)
dHdt[1:-1] = (H[2:] - H[:-2]) / (2 * 86400)
terms["RES"] = dHdt - sum(terms.values())
omega_mean = (omega * dp).sum(1) / dp.sum(1)              # mass-weighted layer omega

# resolved parts of RES from daily means (pressure-coordinate form; sigma ~ p surfaces over plains):
#   VERT = sum cp omega (kappa T/p - dT/dp) dp/g     vertical advection + adiabatic compression
#   HADV = sum cp (-u dT/dx - v dT/dy) dp/g           horizontal advection along model levels
# what is left of RES is transient (sub-daily) eddies, condensation, the boundary-layer flux
# through the top, the sigma-vs-p error over slopes, and the error of daily means.
KAPPA = RD / CP
dTdp = np.gradient(T, axis=1) / np.gradient(p, axis=1)
VERT = (CP * omega * (KAPPA * T / p - dTdp) * dp / G).sum(1)
A_E = 6.371e6
u, vv = v("eastward_wind"), v("northward_wind")
phr, lmr = np.radians(blat), np.radians(blon)
dTdy = np.gradient(T, phr, axis=2) / A_E
dTdx = np.gradient(T, lmr, axis=3) / (A_E * np.cos(phr)[None, None, :, None])
HADV = (CP * -(u * dTdx + vv * dTdy) * dp / G).sum(1)
terms_extra = {"VERT": VERT, "HADV": HADV}

# DSE/cp of 600-900 hPa, as in dse_trial_analysis.py (for the check)
Tv = T * (1 + 0.608 * q)
phi = np.empty_like(T)
phi[:, 0] = phis + RD * Tv[:, 0] * np.log(ps / p[:, 0])
for k in range(1, T.shape[1]):
    phi[:, k] = phi[:, k - 1] + RD * 0.5 * (Tv[:, k - 1] + Tv[:, k]) * np.log(p[:, k - 1] / p[:, k])
s = T + phi / CP
m = (p >= 600e2) & (p <= 900e2)
with np.errstate(invalid="ignore"):
    dse69 = (s * dp * m).sum(1) / (dp * m).sum(1)

time = d.time.to_index()
season = (time.month >= 3) & (time.month <= 6) & (time.year >= 2006)
run = lambda x_: xr.DataArray(x_).rolling(dim_0=31, center=True).mean().values
anom = lambda x_: x_ - run(x_)


def bm(f, w):
    ok = np.isfinite(f[1:-1]).all(0)       # cells valid on every day (the ends of dH/dt are NaN)
    ww = w * ok
    out = np.nansum(f * ww, axis=(1, 2)) / ww.sum()
    out[~np.isfinite(f).any((1, 2))] = np.nan
    return out


def c(a, b):
    k = season & np.isfinite(a) & np.isfinite(b)
    return float(np.cov(a[k], b[k])[0, 1])


def r(a, b):
    k = season & np.isfinite(a) & np.isfinite(b)
    return float(np.corrcoef(a[k], b[k])[0, 1])


ORDER = ["SH", "LW", "SW", "CONV", "RES"]
res = {}
for name, box in BOXES.items():
    w = weights(box)
    Hb, dHb = bm(H, w), bm(dHdt, w)
    Ha, dHa = anom(Hb), anom(dHb)
    X = {k: bm(terms[k], w) for k in ORDER}
    Xa = {k: anom(x_) for k, x_ in X.items()}
    sdH = np.sqrt(c(Ha, Ha))
    out = {
        "check r(H', DSE/cp 600-900 hPa')": round(r(Ha, anom(bm(dse69, w))), 2),
        "check r(H', T2m')": round(r(Ha, anom(bm(v("air_temperature_at_2m"), w))), 2),
        "sd(H') (MJ/m2)": round(sdH / 1e6, 2),
        "sd(H')/(cp * column mass) (K)": round(sdH / (CP * np.nanmean(bm(dp.sum(1), w)) / G), 2),
        "season-mean terms (W/m2)": {k: round(float(np.nanmean(X[k][season])), 1) for k in ORDER},
        "maintenance cov(H',X')/sd(H') (W/m2)": {k: round(c(Ha, Xa[k]) / sdH, 1) for k in ORDER},
        "maintenance check: cov(H', dH'/dt)/sd(H')": round(c(Ha, dHa) / sdH, 2),
        "build-up share cov(dH'/dt,X')/var(dH'/dt)": {k: round(c(dHa, Xa[k]) / c(dHa, dHa), 2) for k in ORDER},
        "sd of each term' (W/m2)": {k: round(float(np.sqrt(c(Xa[k], Xa[k]))), 1) for k in ORDER},
        "r(RES', -omega')": round(r(Xa["RES"], -anom(bm(omega_mean, w))), 2),
        "r(H', -omega')": round(r(Ha, -anom(bm(omega_mean, w))), 2),
        "r(SH', RES')": round(r(Xa["SH"], Xa["RES"]), 2),
    }
    E = {k: anom(bm(f, w)) for k, f in terms_extra.items()}
    E["REST"] = Xa["RES"] - E["VERT"] - E["HADV"]
    out["RES split: sd (W/m2)"] = {k: round(float(np.sqrt(c(e, e))), 1) for k, e in E.items()}
    out["RES split: r(RES', part')"] = {k: round(r(Xa["RES"], e), 2) for k, e in E.items()}
    out["RES split: maintenance cov(H',part')/sd(H')"] = {k: round(c(Ha, e) / sdH, 1) for k, e in E.items()}
    out["RES split: build-up share"] = {k: round(c(dHa, e) / c(dHa, dHa), 2) for k, e in E.items()}
    res[name] = out

(OUT / "dse_trial_dse_budget.json").write_text(json.dumps(res, indent=1))

fig, axs = plt.subplots(1, 2, figsize=(11, 3.6), constrained_layout=True)
xs = np.arange(len(ORDER))
for i, (name, out) in enumerate(res.items()):
    for ax, key in zip(axs, ["maintenance cov(H',X')/sd(H') (W/m2)",
                             "build-up share cov(dH'/dt,X')/var(dH'/dt)"]):
        ax.bar(xs + (i - 1.5) * 0.2, [out[key][k] for k in ORDER], 0.2, label=name)
for ax, t in zip(axs, ["maintenance: cov(H', X')/sd(H')  (W m$^{-2}$)\n>0 sustains, <0 damps",
                       "build-up: share of var(dH'/dt) carried by X'\n(sums to 1)"]):
    ax.set_xticks(xs, ["sensible", "LW", "SW", "convection", "residual\n(dynamics + cond.)"], fontsize=8)
    ax.axhline(0, color="k", lw=0.5)
    ax.set_title(t, fontsize=9)
axs[0].legend(fontsize=8)
fig.suptitle("dse_trial: energy budget of the surface-to-600 hPa column, MAM-JJ 2006+2007, land")
fig.savefig(OUT / "dse_trial_dse_budget.png", dpi=130)

for name, out in res.items():
    print(name)
    for k, val in out.items():
        print(f"  {k:46s} {val}")
