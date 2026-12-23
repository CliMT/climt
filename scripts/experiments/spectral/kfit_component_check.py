"""The Earth CORK LW tables through climt's own component, against line-by-line (climt-dev).

Fills a 1x1 climt state from the frozen column the line-by-line reference used
(``columns_<case>.npz``: p_int, p_mid, T_mid, T_s, q, CO2, bottom-up) and calls
``CorkLongwaveRadiation(optics="correlated_k", table=...)``. This checks the
harness's R4 rung (earth_kfit_ladder.py) with the real runtime: its layer
temperatures, interface interpolation, table Planck fraction and k rules.

    PYTHONPATH=$PWD python scripts/experiments/spectral/kfit_component_check.py \
        --table fixed=spectral_build/kfit_fixed/earth_low_res_lw.nc
"""
import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from earth_kfit_ladder import LBL_DIR, OUT  # noqa: E402

from climt import get_default_state, get_grid  # noqa: E402
from climt._components.cork import CorkLongwaveRadiation  # noqa: E402

# line-by-line broadband reference (lbl_<case>.npz, new recipe): OLR, surface down
LBL = {"earth_rce": (253.78, 210.48), "earth_mls": (291.11, 344.01)}


# line-by-line instantaneous TOA forcing of 2x CO2 (kfit_screen's reference)
LBL_F2X = {"earth_rce": 5.51, "earth_mls": 3.32}


def run(case, table, co2_factor=1.0):
    c = np.load(Path(LBL_DIR) / f"columns_{case}.npz")
    nz = c["p_mid"].size
    comp = CorkLongwaveRadiation(optics="correlated_k", table=str(table))
    grid = get_grid(nx=1, ny=1, nz=nz, p_surf_in_Pa=float(c["ps"]))
    state = get_default_state([comp], grid_state=grid)
    state["air_pressure"].values[:, 0, 0] = c["p_mid"]
    state["air_pressure_on_interface_levels"].values[:, 0, 0] = c["p_int"]
    state["air_temperature"].values[:, 0, 0] = c["T_mid"]
    state["surface_temperature"].values[:] = float(c["Ts"])
    state["specific_humidity"].values[:, 0, 0] = c["q"]
    if "mole_fraction_of_carbon_dioxide_in_air" in state:
        state["mole_fraction_of_carbon_dioxide_in_air"].values[:, 0, 0] = c["co2_vmr"] * co2_factor
    if "surface_longwave_emissivity" in state:
        state["surface_longwave_emissivity"].values[:] = 1.0
    _, diag = comp(state)
    up = np.asarray(diag["upwelling_longwave_flux_in_air"].values).reshape(-1)
    dn = np.asarray(diag["downwelling_longwave_flux_in_air"].values).reshape(-1)
    return float(up[-1]), float(dn[0])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", action="append", required=True, help="LABEL=PATH")
    a = ap.parse_args()
    rows = []
    for case, (olr0, sdn0) in LBL.items():
        for spec in a.table:
            lab, path = spec.split("=", 1)
            olr, sdn = run(case, path)
            f2x = olr - run(case, path, 2.0)[0]
            rows.append((case, lab, olr, olr - olr0, sdn, sdn - sdn0, f2x, f2x - LBL_F2X[case]))
            print(f"{case:10s} {lab:8s} OLR {olr:7.2f} ({olr - olr0:+.2f})   "
                  f"surface down {sdn:7.2f} ({sdn - sdn0:+.2f})   "
                  f"F2x {f2x:.2f} ({f2x - LBL_F2X[case]:+.2f})", flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "component_check.csv", "w") as f:
        f.write("case,table,olr,d_olr,sfc_dn,d_sfc_dn,f2x,d_f2x\n")
        for r in rows:
            f.write("%s,%s,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f\n" % r)


if __name__ == "__main__":
    main()
