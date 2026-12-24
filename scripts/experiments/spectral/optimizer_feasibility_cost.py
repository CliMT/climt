"""What does a CORK longwave call cost? Wall time against bands, g-points, grid and
additive gases, for the table optimizer's cost model (climt-dev).

Tables are cut from the 17-band Earth table (bands and g-points dropped, so the
fluxes are meaningless but the work is that of a real table of that shape) and run
through CorkLongwaveRadiation on the moist RCE column. An additive gas is timed with
a prototype kernel: k_m(band, g, T, ln p) with ln-k blending, times the gas's own
amount, added to tau. With NUMBA_DISABLE_JIT=1 the same kernels run as Python loops,
which is what Pyodide runs.

    PYTHONPATH=$PWD NUMBA_NUM_THREADS=1 python .../optimizer_feasibility_cost.py [--ncol 1]
    NUMBA_DISABLE_JIT=1 PYTHONPATH=$PWD python .../optimizer_feasibility_cost.py
"""
import argparse
import os
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from earth_kfit_ladder import LBL_DIR  # noqa: E402
from climt import get_default_state, get_grid  # noqa: E402
from climt._components.cork import CorkLongwaveRadiation  # noqa: E402
from climt._components.cork.common import njit, prange  # noqa: E402
from climt._components.cork.optics.correlated_k import (  # noqa: E402
    _ck_bracket, _ck_tp_blend, load_k_table)

JIT = os.environ.get("NUMBA_DISABLE_JIT", "0") != "1"
TABLE = HERE.parents[3] / "earth-cork-kfit-a8856a" / "spectral_build" / "kfit_fixed" / "earth_low_res_lw.nc"


@njit(parallel=True)
def minor_tau(k, T_grid, p_grid_log, T, log_p, amount, tau):
    """tau += k_m(band, g; T, ln p) * amount_m for every additive gas m."""
    ngas, nb, ng = k.shape[:3]
    nlev, ncol = T.shape
    for i in prange(ncol):
        for l in range(nlev):
            iT, fT = _ck_bracket(T_grid, T[l, i])
            iP, fP = _ck_bracket(p_grid_log, log_p[l, i])
            for m in range(ngas):
                a = amount[m, l, i]
                for b in range(nb):
                    for g in range(ng):
                        tau[b, g, l, i] += a * _ck_tp_blend(
                            k[m, b, g, iT, iP], k[m, b, g, iT + 1, iP], k[m, b, g, iT, iP + 1],
                            k[m, b, g, iT + 1, iP + 1], fT, fP, True)


def cut(t, nb, ng, coarse=False):
    """The table with nb bands and ng g-points (repeated from its own if it has fewer)."""
    b = np.arange(nb) % t["k_coefficients"].shape[1]
    g = np.arange(ng) % t["k_coefficients"].shape[2]
    o = dict(t)
    k = t["k_coefficients"][:, b][:, :, g]
    o["planck_fraction"] = t["planck_fraction"][b][:, g]
    o["gpoint_weights"] = np.full((nb, ng), 1.0 / ng)
    o["band_wavenumber_limits"] = t["band_wavenumber_limits"][b]
    c = t["continuum_kappa"][b]
    if coarse:                                   # every second T, H2O and CO2 node: 8 x smaller
        k, c = k[:, :, :, ::2, :, ::2, ::2], c[:, ::2, :, ::2]
        o["planck_fraction"] = o["planck_fraction"][:, :, ::2]
        for n in ("temperature_grid", "h2o_vmr_grid", "co2_vmr_grid"):
            o[n] = t[n][::2]
    o["k_coefficients"], o["continuum_kappa"] = np.ascontiguousarray(k), np.ascontiguousarray(c)
    return o


def component(t, ncol, tmp):
    path = os.path.join(tmp, "t.npz")
    np.savez(path, **t)
    c = np.load(Path(LBL_DIR) / "columns_earth_rce.npz")
    comp = CorkLongwaveRadiation(optics="correlated_k", table=path)
    grid = get_grid(nx=ncol, ny=1, nz=c["p_mid"].size, p_surf_in_Pa=float(c["ps"]))
    st = get_default_state([comp], grid_state=grid)
    for n, v in (("air_pressure", "p_mid"), ("air_pressure_on_interface_levels", "p_int"),
                 ("air_temperature", "T_mid"), ("specific_humidity", "q")):
        st[n].values[:] = c[v][:, None, None]
    st["surface_temperature"].values[:] = float(c["Ts"])
    st["mole_fraction_of_carbon_dioxide_in_air"].values[:] = 376e-6
    return comp, st


def best(f, n):
    f()
    ts = []
    for _ in range(n):
        t0 = time.perf_counter()
        f()
        ts.append(time.perf_counter() - t0)
    return min(ts) * 1e3


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ncol", type=int, default=1)
    a = ap.parse_args()
    n = (200 if a.ncol == 1 else 8) if JIT else 3
    t = {k: (v.astype(v.dtype.newbyteorder("=")) if v.dtype.kind == "f" else v)
         for k, v in load_k_table(str(TABLE)).items()}
    shapes = [(5, 2), (5, 8), (10, 2), (10, 4), (10, 8), (20, 2), (20, 4), (17, 8), (28, 4), (34, 4)]
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        for nb, ng in shapes:
            comp, st = component(cut(t, nb, ng), a.ncol, tmp)
            rows.append((nb, ng, best(lambda: comp(st), n)))
        extra = {}
        o = cut(t, 10, 4, coarse=True)
        comp, st = component(o, a.ncol, tmp)
        extra["10 x 4, grid 8 x smaller"] = best(lambda: comp(st), n)
        o = cut(t, 10, 4)
        o["k_interpolation"] = np.array("linear")
        comp, st = component(o, a.ncol, tmp)
        extra["10 x 4, linear k in (T, ln p)"] = best(lambda: comp(st), n)
    c = np.load(Path(LBL_DIR) / "columns_earth_rce.npz")
    T = np.repeat(np.asarray(c["T_mid"], float)[:, None], a.ncol, 1)
    lp = np.repeat(np.log(np.maximum(np.asarray(c["p_mid"], float), 1.0))[:, None], a.ncol, 1)
    for m in (1, 3):
        for nb, ng in ((10, 4), (17, 8)):
            k = np.full((m, nb, ng, 7, 10), 1e-3, np.float32)
            tau, am = np.zeros((nb, ng) + T.shape), np.ones((m,) + T.shape)
            Tg, pg = np.linspace(100, 400, 7), np.log(np.logspace(0, 6, 10))
            extra[f"{m} additive gas(es), {nb} x {ng}"] = best(
                lambda: minor_tau(k, Tg, pg, T, lp, am, tau), n)
    print(f"{'numba' if JIT else 'Python loops'}, {a.ncol} column(s) x 30 levels, best of {n}, ms per call")
    A = np.array([[1, nb, nb * ng] for nb, ng, _ in rows], float)
    y = np.array([r[2] for r in rows])
    co, *_ = np.linalg.lstsq(A / y[:, None], np.ones(len(y)), rcond=None)
    c1, *_ = np.linalg.lstsq(A[:, [0, 2]] / y[:, None], np.ones(len(y)), rcond=None)
    for (nb, ng, ms), f in zip(rows, A @ co):
        print(f"  {nb:2d} bands x {ng} g = {nb * ng:3d}   {ms:8.3f}   fit {f:8.3f}")
    print(f"  fit: {co[0]:.4f} + {co[1]:.5f} * bands + {co[2]:.5f} * g-points "
          f"(largest error {np.max(np.abs(A @ co / y - 1)) * 100:.0f} %); without the band term "
          f"{c1[0]:.4f} + {c1[1]:.5f} * g-points ({np.max(np.abs(A[:, [0, 2]] @ c1 / y - 1)) * 100:.0f} %)")
    for k, v in extra.items():
        print(f"  {k:34s} {v:8.3f}")


if __name__ == "__main__":
    main()
