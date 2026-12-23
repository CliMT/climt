"""Wall time per CorkLongwaveRadiation call for Earth tables (climt-dev).

One 30-level column (the moist RCE column), the real component. Run twice:
with numba, and with ``NUMBA_DISABLE_JIT=1``, which runs the same kernels as
plain Python loops, as on Pyodide (no numba there; ``common.njit`` is the
identity). For a table with ``k_interpolation = "log"`` it also times the same
table forced to the linear rule, which isolates the ln-k exp/log cost.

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

JIT = os.environ.get("NUMBA_DISABLE_JIT", "0") != "1"


def build(table, case="earth_rce"):
    c = np.load(Path(LBL_DIR) / f"columns_{case}.npz")
    comp = CorkLongwaveRadiation(optics="correlated_k", table=str(table))
    grid = get_grid(nx=1, ny=1, nz=c["p_mid"].size, p_surf_in_Pa=float(c["ps"]))
    state = get_default_state([comp], grid_state=grid)
    state["air_pressure"].values[:, 0, 0] = c["p_mid"]
    state["air_pressure_on_interface_levels"].values[:, 0, 0] = c["p_int"]
    state["air_temperature"].values[:, 0, 0] = c["T_mid"]
    state["surface_temperature"].values[:] = float(c["Ts"])
    state["specific_humidity"].values[:, 0, 0] = c["q"]
    if "mole_fraction_of_carbon_dioxide_in_air" in state:
        state["mole_fraction_of_carbon_dioxide_in_air"].values[:] = 376e-6
    return comp, state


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
    a = ap.parse_args()
    n = a.n or (200 if JIT else 3)
    rows = []
    for spec in a.table:
        lab, path = spec.split("=", 1)
        comp, state = build(path)
        k = comp._table["k_coefficients"]
        nb, ng = k.shape[1], k.shape[2]
        t = per_call(comp, state, n)
        rows.append((lab, nb, ng, nb * ng, t, str(comp._table.get("k_interpolation", "linear"))))
        if str(comp._table.get("k_interpolation", "linear")) == "log":
            comp._table["k_interpolation"] = np.array("linear")
            rows.append((lab + " (forced linear)", nb, ng, nb * ng, per_call(comp, state, n), "linear"))
    mode = "numba" if JIT else "no numba (Pyodide-like)"
    print(f"{mode}, 1 column x 30 levels, {n} calls")
    for r in rows:
        print(f"{r[0]:28s} {r[1]:3d} bands x {r[2]} g = {r[3]:4d}   {r[4] * 1e3:9.2f} ms/call   ({r[5]})")
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / f"timing_{'numba' if JIT else 'nojit'}.csv", "w") as f:
        f.write("table,nband,ngpt,nband_x_ngpt,s_per_call,k_interpolation\n")
        for r in rows:
            f.write("%s,%d,%d,%d,%.6g,%s\n" % r)


if __name__ == "__main__":
    main()
