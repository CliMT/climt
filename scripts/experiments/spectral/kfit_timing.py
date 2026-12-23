"""Wall time per CorkLongwaveRadiation call for Earth tables (climt-dev).

One 30-level column (the moist RCE column), the real component. Run twice:
with numba, and with ``NUMBA_DISABLE_JIT=1``, which runs the same kernels as
plain Python loops, as on Pyodide (no numba there; ``common.njit`` is the
identity). For a table with ``k_interpolation = "log"`` it also times the same
table forced to the linear rule, which isolates the ln-k exp/log cost. With a
cloud optics file after the table (``LABEL=TABLE,CLOUDS``) it also times
CorkCloudOptics on the same column (a liquid and an ice cloud) and the
radiation call with those clouds in the state. ``--ncol`` times that many
identical columns in one call.

    PYTHONPATH=$PWD python scripts/experiments/spectral/kfit_timing.py --table old=... --table fixed=...
    NUMBA_DISABLE_JIT=1 PYTHONPATH=$PWD python scripts/experiments/spectral/kfit_timing.py ...
"""
import argparse
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from earth_kfit_ladder import LBL_DIR, OUT  # noqa: E402

from climt import get_default_state, get_grid  # noqa: E402
from climt._components.cork import CorkLongwaveRadiation  # noqa: E402
from climt._components.cloud_optics.component import CorkCloudOptics  # noqa: E402

JIT = os.environ.get("NUMBA_DISABLE_JIT", "0") != "1"


def build(table, case="earth_rce", clouds=None, ncol=1):
    c = np.load(Path(LBL_DIR) / f"columns_{case}.npz")
    comp = CorkLongwaveRadiation(optics="correlated_k", table=str(table))
    comps = [comp] + ([CorkCloudOptics(table=clouds)] if clouds else [])
    grid = get_grid(nx=ncol, ny=1, nz=c["p_mid"].size, p_surf_in_Pa=float(c["ps"]))
    state = get_default_state(comps, grid_state=grid)
    state["air_pressure"].values[:] = c["p_mid"][:, None, None]
    state["air_pressure_on_interface_levels"].values[:] = c["p_int"][:, None, None]
    state["air_temperature"].values[:] = c["T_mid"][:, None, None]
    state["surface_temperature"].values[:] = float(c["Ts"])
    state["specific_humidity"].values[:] = c["q"][:, None, None]
    if "mole_fraction_of_carbon_dioxide_in_air" in state:
        state["mole_fraction_of_carbon_dioxide_in_air"].values[:] = 376e-6
    # minor gases (tables that store them): ozone keeps init_ozone's profile
    for name, x in (("mole_fraction_of_methane_in_air", 1.79e-6),
                    ("mole_fraction_of_nitrous_oxide_in_air", 3.2e-7)):
        if name in state:
            state[name].values[:] = x
    if clouds:
        p = c["p_mid"]
        low = (p > 8e4) & (p < 9e4)
        high = (p > 2e4) & (p < 3e4)
        cf = state["cloud_area_fraction_in_atmosphere_layer"].values
        cf[low | high] = 0.5
        state["mass_content_of_cloud_liquid_water_in_atmosphere_layer"].values[low] = 0.01
        state["mass_content_of_cloud_ice_in_atmosphere_layer"].values[high] = 0.002
        state["cloud_water_droplet_radius"].values[:] = 10.0
        state["cloud_ice_particle_size"].values[:] = 30.0
        state.update(comps[1](state))
    return comps, state


def per_call(comp, state, n):
    comp(state)                      # warm-up (compiles under numba)
    t0 = time.perf_counter()
    for _ in range(n):
        comp(state)
    return (time.perf_counter() - t0) / n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", action="append", required=True, metavar="LABEL=PATH")
    ap.add_argument("-n", type=int, default=None)
    ap.add_argument("--ncol", type=int, default=1)
    ap.add_argument("--tag", default="", help="suffix of the output CSV's name")
    a = ap.parse_args()
    n = a.n or (200 if JIT else 3)
    rows = []
    for spec in a.table:
        lab, rest = spec.split("=", 1)
        path, _, clouds = rest.partition(",")
        comps, state = build(path, clouds=clouds or None, ncol=a.ncol)
        comp = comps[0]
        k = comp._table["k_coefficients"]
        nb, ng = k.shape[1], k.shape[2]
        rule = str(comp._table.get("k_interpolation", "linear"))
        t = per_call(comp, state, n)
        rows.append((lab + (" (cloudy)" if clouds else ""), nb, ng, nb * ng, t, rule))
        if clouds:
            rows.append((lab + " CorkCloudOptics", nb, ng, nb * ng, per_call(comps[1], state, n), "-"))
        if rule == "log":
            comp._table["k_interpolation"] = np.array("linear")
            rows.append((lab + " (forced linear)", nb, ng, nb * ng, per_call(comp, state, n), "linear"))
    mode = "numba" if JIT else "no numba (Pyodide-like)"
    print(f"{mode}, {a.ncol} column(s) x 30 levels, {n} calls")
    for r in rows:
        print(f"{r[0]:34s} {r[1]:3d} bands x {r[2]} g = {r[3]:4d}   {r[4] * 1e3:9.2f} ms/call   ({r[5]})")
    OUT.mkdir(parents=True, exist_ok=True)
    tag = ("numba" if JIT else "nojit") + (f"_ncol{a.ncol}" if a.ncol > 1 else "") \
        + (f"_{a.tag}" if a.tag else "")
    with open(OUT / f"timing_{tag}.csv", "w") as f:
        f.write("table,nband,ngpt,nband_x_ngpt,s_per_call,k_interpolation\n")
        for r in rows:
            f.write("%s,%d,%d,%d,%.6g,%s\n" % r)


if __name__ == "__main__":
    main()
