import sys, ctypes, numpy as np, json
import os
_HERE = os.path.dirname(os.path.abspath(__file__))
_HARNESS_DIR = os.path.join(_HERE, "..", "..", "..", "spectral", "socrates", "harness")
# Library built from soc_harness_overlap.f90 (adds h_set_overlap); see README.md
_LIB = os.environ["SOC_HARNESS_OVERLAP_LIB"]
# git archive pr211 climt/_lib/socrates/spectral_files_THAI | tar -x -C <dir>
_REF = os.environ.get("SOCRATES_REF_DIR", os.path.join(_HERE, "..", "..", "..", "..", "debug_data", "socrates_spectral", "reference", "climt", "_lib", "socrates", "spectral_files_THAI"))
sys.path.insert(0, _HARNESS_DIR)
import harness as H
H.lib(_LIB)
src, case, ovl = sys.argv[1], sys.argv[2], int(sys.argv[3])
H.lib().h_set_overlap(ctypes.c_int(ovl))
T1 = os.path.join(_REF, "trappist_1e")
p = np.concatenate([[1.0], np.geomspace(10, 1e5, 60)])
t = np.clip(288 * (p / 1e5) ** (287 / 1004 * 0.6), 180, 300)
pl = 0.5 * (p[1:] + p[:-1])
if case == "Ben2":   gas, R = {"co2": 1.0}, 188.9
elif case == "Ben1": gas, R = {"co2": 400e-6 * 44 / 28, "n2": 1.0}, 296.8
elif case == "Hab1": gas, R = {"co2": 400e-6 * 44 / 28, "n2": 1.0, "h2o": np.clip(1e-2 * (pl / 1e5) ** 3, 3e-6, None)}, 296.8
f = f"{T1}/sp_lw_17_trappist1e" if src == "lw" else f"{T1}/sp_sw_42_trappist1e"
kw = dict(r_gas=R) if src == "lw" else dict(r_gas=R, solar_irrad=900.0, cos_zen=0.5, albedo=0.1)
r = H.column_fluxes(src, f, p, t, gas, **kw)
net = r["flux_down"] - r["flux_up"]
hr = 9.80665 / (1004 if R > 200 else 840) * np.diff(net) / np.diff(p) * 86400
print(json.dumps({"src": src, "case": case, "ovl": ovl, "toa_up": float(r["flux_up"][0]),
  "sfc_down": float(r["flux_down"][-1]), "toa_net": float(net[0]), "sfc_net": float(net[-1]), "hr": hr.tolist()}))
