"""What does a gas stored apart cost at run time? For the table optimizer's cost model
(scripts/spectral/optimize/cost.py), with the overlap CORK uses (climt-dev).

Tables are cut from a real table with separate gases: 10 or 20 of the bands that store a gas
(repeated), every g-point count from 2 to 8, taken evenly from the table's own, and for each
gas the k of the bands that store it. So k rises with g as in a real table, which the sort's
time depends on, but the fluxes mean nothing. Each cut table is run through
CorkLongwaveRadiation on the moist RCE column with its gases and without them, in turn, and the
gases' cost is the difference of the smallest times: another job on the machine then slows both
alike, and most often only some repeats.

    PYTHONPATH=$PWD NUMBA_NUM_THREADS=1 python .../optimizer_gas_cost.py TABLE.nc --ncol 128 --repeats 100
    NUMBA_DISABLE_JIT=1 PYTHONPATH=$PWD python .../optimizer_gas_cost.py TABLE.nc --ncol 1 --repeats 200
    PYTHONPATH=$PWD python .../optimizer_gas_cost.py --log OUTPUT_OF_A_RUN

The second runs the kernels as Python loops, as Pyodide does. TABLE must hold three gases. The
third times nothing: it reads the times from a saved output and prints the fits, and the error
of the optimizer's own ``cost.milliseconds``, again.
"""
import argparse
import os
import re
import tempfile
import time
from pathlib import Path

import numpy as np

from climt import get_default_state, get_grid
from climt._components.cork import CorkLongwaveRadiation
from climt._components.cork.optics.correlated_k import load_k_table
from climt._components.cork.optics.minor_gases import band_mask, minor_gas_names
from scripts.spectral.optimize.cost import milliseconds

COLUMN = Path(__file__).resolve().parents[3] / "debug_data/spectral/task10/columns_earth_rce.npz"
JIT = os.environ.get("NUMBA_DISABLE_JIT", "0") != "1"
AMOUNT = {"mole_fraction_of_carbon_dioxide_in_air": 376e-6,
          "mole_fraction_of_methane_in_air": 1.79e-6,
          "mole_fraction_of_nitrous_oxide_in_air": 3.2e-7}
G_POINTS = (2, 3, 4, 5, 6, 8)
MINOR = ("minor_k_coefficients", "minor_gas_band_mask", "minor_gas_names")


def cut(t, bands, ng, gases):
    """``t`` with those bands (of its own, repeated), ``ng`` g-points and the first
    ``gases`` separate gases, each in every band, with the k of its own bands."""
    g = np.linspace(0, t["k_coefficients"].shape[2] - 1, ng).round().astype(int)
    o = dict(t)
    for name in ("planck_fraction", "gpoint_weights"):
        o[name] = t[name][bands][:, g]
    o["gpoint_weights"] = np.full((len(bands), ng), 1.0 / ng)
    o["band_wavenumber_limits"] = t["band_wavenumber_limits"][bands]
    o["k_coefficients"] = np.ascontiguousarray(t["k_coefficients"][:, bands][:, :, g])
    if "continuum_kappa" in t:
        o["continuum_kappa"] = np.ascontiguousarray(t["continuum_kappa"][bands])
    for name in MINOR:
        o.pop(name)
    if gases:
        own = [np.resize(np.flatnonzero(m), len(bands)) for m in band_mask(t)[:gases]]
        o["minor_k_coefficients"] = np.stack(
            [k[b][:, g] for k, b in zip(t["minor_k_coefficients"], own)])
        o["minor_gas_band_mask"] = np.ones((gases, len(bands)), np.int8)
        o["minor_gas_names"] = np.asarray(",".join(minor_gas_names(t)[:gases]))
    return o


def call(t, ncol, tmp):
    """A function that runs the table once on ``ncol`` columns."""
    path = os.path.join(tmp, "t.npz")
    np.savez(path, **t)
    c = np.load(COLUMN)
    comp = CorkLongwaveRadiation(optics="correlated_k", table=path)
    grid = get_grid(nx=ncol, ny=1, nz=c["p_mid"].size, p_surf_in_Pa=float(c["ps"]))
    state = get_default_state([comp], grid_state=grid)      # ozone keeps its default profile
    for n, v in (("air_pressure", "p_mid"), ("air_pressure_on_interface_levels", "p_int"),
                 ("air_temperature", "T_mid"), ("specific_humidity", "q")):
        state[n].values[:] = c[v][:, None, None]
    state["surface_temperature"].values[:] = float(c["Ts"])
    for n, x in AMOUNT.items():
        if n in state:
            state[n].values[:] = x
    return lambda: comp(state)


def smallest(calls, repeats):
    """Smallest time of each call, ms, the calls taking turns."""
    best = np.full(len(calls), np.inf)
    for f in calls:
        f()
    for _ in range(repeats):
        for i, f in enumerate(calls):
            t0 = time.perf_counter()
            f()
            best[i] = min(best[i], time.perf_counter() - t0)
    return best * 1e3


def fit(columns, y):
    """Least relative squares: (coefficients, largest relative error)."""
    A = np.array(columns, float).T
    co, *_ = np.linalg.lstsq(A / y[:, None], np.ones(len(y)), rcond=None)
    return co, np.abs(A @ co / y - 1).max()


def read_log(path):
    """(path of ``milliseconds``, columns, rows of times) of a saved output."""
    text = Path(path).read_text()
    kind, ncol = re.search(r"^(numba|Python loops), (\d+) column", text, re.M).groups()
    rows = [[float(x) for x in line.split()[:5]] for line in text.splitlines()
            if re.match(r" +\d+ +\d+ +\d+\.\d+ ", line)]
    return "numba" if kind == "numba" else "python", int(ncol), rows


def model_errors(rows, path):
    """Largest relative error of ``milliseconds`` against the measured time of a whole call,
    per number of gases."""
    out = {}
    for column, gases in ((2, 0), (3, 1), (4, 3)):
        errors = []
        for row in rows:
            nb, ng = int(row[0]), int(row[1])
            stored = np.ones((nb, nb + 1, gases), bool)
            layout = tuple((b, b + 1, 0) for b in range(nb))
            errors.append(milliseconds(layout, [ng], stored, path) / row[column] - 1)
        out[gases] = max(errors, key=abs)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("table", nargs="?")
    ap.add_argument("--log", help="a saved output to read the times from")
    ap.add_argument("--ncol", type=int, default=1)
    ap.add_argument("--repeats", type=int, default=40)
    ap.add_argument("--nbands", type=int, nargs="+", default=[10, 20])
    a = ap.parse_args()
    if (a.table is None) == (a.log is None):
        ap.error("give a table to time, or --log")
    if a.log:
        report(*read_log(a.log))
    else:
        report("numba" if JIT else "python", a.ncol, measure(a, ap))


def measure(a, ap):
    """Time the cut tables, printing as it goes: rows of (bands, g, ms with 0, 1, 3 gases)."""
    t = load_k_table(a.table)
    if not band_mask(t).any(axis=1).all() or len(minor_gas_names(t)) != 3:
        ap.error("the table must store three gases, each in some band")
    used = np.flatnonzero(band_mask(t).any(axis=0))
    print(f"{'numba' if JIT else 'Python loops'}, {a.ncol} column(s) x 30 levels, smallest of "
          f"{a.repeats}, ms per call. Gases {', '.join(minor_gas_names(t))}; bands used: "
          + ", ".join("%g-%g" % tuple(x) for x in t["band_wavenumber_limits"][used]))
    print("bands  g     none   1 gas  3 gases     ms per gas and band (1, 3)")
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        for nb in a.nbands:
            bands = np.resize(used, nb)
            for ng in G_POINTS:
                ms = smallest([call(cut(t, bands, ng, m), a.ncol, tmp) for m in (0, 1, 3)],
                              a.repeats)
                rows.append((nb, ng, *ms))
                print(f"{nb:5d} {ng:2d} {ms[0]:8.3f} {ms[1]:8.3f} {ms[2]:8.3f}     "
                      f"{(ms[1] - ms[0]) / nb:.4f}  {(ms[2] - ms[0]) / nb / 3:.4f}", flush=True)
    return rows


def report(path, ncol, rows):
    """The fits, and the error of the optimizer's formula where it applies."""
    nb, ng, none, one, all3 = np.array(rows).T
    co, err = fit([np.ones_like(nb), nb, nb * ng], none)
    print(f"without gases: {co[0]:.3f} + {co[1]:.4f} bands + {co[2]:.4f} g-points, largest error "
          f"{100 * err:.0f} %")
    gb = np.concatenate([nb, 3 * nb])           # gases x bands
    g = np.concatenate([ng, ng])
    extra, total = np.concatenate([one - none, all3 - none]), np.concatenate([one, all3])
    m = np.concatenate([np.ones_like(nb), 3 * np.ones_like(nb)])
    print("the gases' own ms, by the terms of the fit; its error over the gases' cost, and over "
          "the time of the call:")
    for label, terms in (
            ("g", [gb * g]), ("1, g", [gb, gb * g]), ("g, g2", [gb * g, gb * g ** 2]),
            ("g2", [gb * g ** 2]), ("1, g2", [gb, gb * g ** 2]), ("g, g3", [gb * g, gb * g ** 3]),
            ("1, g, g2", [gb, gb * g, gb * g ** 2]),
            ("gas, 1, g, g2", [m, gb, gb * g, gb * g ** 2])):
        co, err = fit(terms, extra)
        whole = np.abs((np.array(terms).T @ co - extra) / total).max()
        print(f"  {label:14s} {'  '.join(f'{c:9.5f}' for c in co):42s} {100 * err:4.0f} % "
              f"{100 * whole:4.0f} %")
    if ncol == {"python": 1, "numba": 128}[path]:
        print(f"cost.milliseconds, {path}, against the whole call, largest error: " + ", ".join(
            f"{100 * e:+.1f} % ({n} gases)" for n, e in model_errors(rows, path).items()))


if __name__ == "__main__":
    main()
