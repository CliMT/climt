"""Task 8 step 2: load a built spectral file and its reference file in the
SOCRATES harness on one column of the planet and print TOA up, surface down
and net fluxes and the heating-rate difference.

usage (repository root on PYTHONPATH, efficiency cores):
    python scripts/experiments/socrates_spectral/check_built.py <recipe stem> <built file>
Same column, gas_overlap (k_eqv_scl) and r_gas on both sides; gases the
builder leaves out (N2O, SO2, CFCs) are zero in both.
"""
import sys

import numpy as np

from scripts.spectral.socrates.harness import harness

REF = {
    "earth_ga9_lw": ("lw", "/Users/joymonteiro/github/other_libs/socrates_2511/data/spectra/ga9/sp_lw_ga9", "earth"),
    "earth_ga9_sw": ("sw", "/Users/joymonteiro/github/other_libs/socrates_2511/data/spectra/ga9/sp_sw_ga9", "earth"),
    "mars_sw42": ("sw", "/Users/joymonteiro/github/other_libs/socrates_2511/data/spectra/mars_dsa/sp_sw_42_dsa_mars_sun_so2", "mars"),
    "mars_lw17": ("lw", "debug_data/socrates_spectral/reference/spectral_files_THAI/dsa_mars/sp_lw_17_dsa_mars", "mars"),
    "trappist1e_sw42": ("sw", "debug_data/socrates_spectral/reference/spectral_files_THAI/trappist_1e/sp_sw_42_trappist1e", "trappist"),
    "trappist1e_lw17": ("lw", "debug_data/socrates_spectral/reference/spectral_files_THAI/trappist_1e/sp_lw_17_trappist1e", "trappist"),
}


def column(kind):
    if kind == "mars":                     # Mwet of choose_gas_order.py
        p = np.concatenate([[1e-3], np.geomspace(1e-2, 610.0, 60)])
        t = np.clip(210 * (p / 610) ** (188.9 / 840 * 0.5), 140, 250)
        pl = 0.5 * (p[1:] + p[:-1])
        return p, t, {"co2": 1.0, "h2o": np.clip(2e-4 * (pl / 610) ** 2, 1e-7, None)}, 188.9, 590.0
    p = np.concatenate([[1.0], np.geomspace(10, 1e5, 60)])
    t = np.clip(288 * (p / 1e5) ** (287 / 1004 * 0.6), 180, 300)
    pl = 0.5 * (p[1:] + p[:-1])
    h2o = np.clip(1e-2 * (pl / 1e5) ** 3, 3e-6, None)
    if kind == "trappist":                 # Hab1
        return p, t, {"co2": 400e-6 * 44 / 28, "n2": 1.0, "h2o": h2o}, 296.8, 900.0
    o3 = 1e-5 * np.exp(-((np.log(pl) - np.log(1e3)) ** 2) / 2.0)
    return p, t, {"co2": 6.07e-4, "h2o": h2o, "o3": o3, "ch4": 1.0e-6, "o2": 0.231}, 287.05, 1361.0


stem, built = sys.argv[1], sys.argv[2]
src, ref, kind = REF[stem]
p, t, gas, r, s0 = column(kind)
kw = dict(solar_irrad=s0, cos_zen=0.5, albedo=0.1) if src == "sw" else {}
res = {n: harness.column_fluxes(src, f, p, t, gas, r_gas=r, gas_overlap="k_eqv_scl", **kw)
       for n, f in (("ours", built), ("ref", ref))}
cp = 840.0 if r < 200 else 1004.0
hr = {n: 9.80665 / cp * np.diff(x["flux_down"] - x["flux_up"]) / np.diff(p) * 86400
      for n, x in res.items()}
print(f"{stem} ({src}, column {kind}, r_gas {r}, k_eqv_scl): gases {sorted(gas)}")
for n, x in res.items():
    print(f"  {n:4s} TOA up {x['flux_up'][0]:9.3f}  surface down {x['flux_down'][-1]:9.3f}  "
          f"surface net {x['flux_down'][-1] - x['flux_up'][-1]:9.3f} W m-2  finite {np.all(np.isfinite(x['flux_up']))}")
d = hr["ours"] - hr["ref"]
print(f"  heating rate ours-ref: max |d| {np.abs(d).max():.3f} K/day at p = {0.5 * (p[1:] + p[:-1])[np.abs(d).argmax()]:.3g} Pa, RMS {np.sqrt((d ** 2).mean()):.3f} K/day")
