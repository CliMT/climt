import sys, ctypes, json, numpy as np
import os
_HERE = os.path.dirname(os.path.abspath(__file__))
_HARNESS_DIR = os.path.join(_HERE, "..", "..", "..", "socrates_spectral", "harness")
# Library built from soc_harness_overlap.f90 (adds h_set_overlap); see README.md
_LIB = os.environ["SOC_HARNESS_OVERLAP_LIB"]
# git archive pr211 climt/_lib/socrates/spectral_files_THAI | tar -x -C <dir>
_REF = os.environ.get("SOCRATES_REF_DIR", os.path.join(_HERE, "..", "..", "..", "..", "debug_data", "socrates_spectral", "reference", "climt", "_lib", "socrates", "spectral_files_THAI"))
sys.path.insert(0, _HARNESS_DIR)
import harness as H
H.lib(_LIB)
path, src, case, ovl, out = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
H.lib().h_set_overlap(ctypes.c_int(ovl))

def column(case):
    if case.startswith("M"):                       # Mars, 610 Pa CO2
        p = np.concatenate([[1e-3], np.geomspace(1e-2, 610.0, 60)])
        t = np.clip(210 * (p / 610) ** (188.9 / 840 * 0.5), 140, 250)
        pl = 0.5 * (p[1:] + p[:-1])
        gas = {"co2": 1.0}
        if case == "Mwet":
            gas["h2o"] = np.clip(2e-4 * (pl / 610) ** 2, 1e-7, None)
        return p, t, gas, 188.9
    p = np.concatenate([[1.0], np.geomspace(10, 1e5, 60)])
    t = np.clip(288 * (p / 1e5) ** (287 / 1004 * 0.6), 180, 300)
    pl = 0.5 * (p[1:] + p[:-1])
    h2o = np.clip(1e-2 * (pl / 1e5) ** 3, 3e-6, None)
    co2_trace = 400e-6 * 44 / 28
    gas, R = {"Ben1": ({"co2": co2_trace, "n2": 1.0}, 296.8), "Ben2": ({"co2": 1.0}, 188.9),
              "Hab1": ({"co2": co2_trace, "n2": 1.0, "h2o": h2o}, 296.8),
              "Hab2": ({"co2": 1.0, "h2o": h2o}, 188.9)}[case]
    return p, t, gas, R

p, t, gas, R = column(case)
kw = dict(r_gas=R) if src == "lw" else dict(r_gas=R, solar_irrad=900.0, cos_zen=0.5, albedo=0.1)
r = H.column_fluxes(src, path, p, t, gas, **kw)
cp = 840.0 if R < 200 else 1004.0
json.dump({"p": p.tolist(), "cp": cp, "up": r["flux_up_band"][0].tolist(), "down": r["flux_down_band"][0].tolist()} if r["flux_up_band"].ndim == 3 else
          {"p": p.tolist(), "cp": cp, "up": r["flux_up_band"].tolist(), "down": r["flux_down_band"].tolist()}, open(out, "w"))
