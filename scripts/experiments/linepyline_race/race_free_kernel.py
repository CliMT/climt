"""Proposed fix for linepyline's heavy_lifting race: give each thread its own nu block.

linepyline's kernel parallelises over LINES, and lines whose windows overlap
write the same kappa[k, j] from different threads. This version parallelises
over contiguous blocks of the OUTPUT grid instead. Each block loops, in
ascending order, over the lines whose window [i1, i2) intersects it and adds
only the intersecting part. Every kappa[k, j] is then written by one thread
and receives its line contributions in the same order as the serial loop, so
the result is bitwise identical to the serial kernel, with no extra memory.

Checks (linepyline env):
  * bitwise equality with linepyline's kernel run serially, at the repro
    settings (CO2 600-750, dnu=0.01, 1 level) and at the earth_low_res_lw
    build settings (10-3250, dnu=0.1, 8 levels, pseudovoigt);
  * wall time against linepyline's racy multi-threaded kernel.

    conda run -n linepyline python scripts/experiments/linepyline_race/race_free_kernel.py
"""
from __future__ import annotations

import time

import numba
import numba as nb
import numpy as np

import linepyline as lpl
from linepyline.heavy_lifting_numba import (
    lineshape_lorentz, lineshape_pseudovoigt, lineshape_voigt,
)


@nb.njit(fastmath=False, parallel=True)
def heavy_lifting_blocked(nu, nu_l, S, gamma, alpha, cutoff, line_shape,
                          remove_plinth, force_lines_to_grid):
    nu_min = nu[0]
    dnu = nu[1] - nu_min
    Ngrid = len(nu)
    Nwin = int(cutoff / dnu)
    Np, Nlines = S.shape
    kappa = np.zeros((Np, Ngrid), dtype=np.float64)

    # line windows, exactly as linepyline computes them
    w1 = np.empty(Nlines, dtype=np.int64)
    w2 = np.empty(Nlines, dtype=np.int64)
    for i in range(Nlines):
        i0 = int((nu_l[i] - nu_min) / dnu + 1)
        w1[i] = max(0, i0 - Nwin)
        w2[i] = min(Ngrid, i0 + Nwin)

    # output blocks of EQUAL WORK: work at grid point j ~ number of line
    # windows covering j (lines cluster in bands, so equal-width blocks are
    # badly unbalanced). The lineshape is only evaluated on each block's part
    # of a window, so small blocks add per-line overhead but no extra flops.
    nblocks = min(Ngrid, 4 * nb.get_num_threads())
    cover = np.zeros(Ngrid + 1, dtype=np.int64)
    for i in range(Nlines):
        cover[w1[i]] += 1
        cover[w2[i]] -= 1
    work = np.cumsum(np.cumsum(cover[:Ngrid]) + 1.0)
    targets = np.linspace(0.0, work[-1], nblocks + 1)
    edges = np.searchsorted(work, targets).astype(np.int64)
    edges[0] = 0
    edges[-1] = Ngrid

    for b in nb.prange(nblocks):
        b0 = edges[b]
        b1 = edges[b + 1]
        # nu_l sorted => w1, w2 non-decreasing => the lines touching this
        # block are a contiguous index range
        lo = np.searchsorted(w2, b0, side="right")
        hi = np.searchsorted(w1, b1, side="left")
        for i in range(lo, hi):
            i1 = max(w1[i], b0)
            i2 = min(w2[i], b1)
            if i2 <= i1:
                continue
            i0 = int((nu_l[i] - nu_min) / dnu + 1)
            nu_win = nu[i1:i2]
            if force_lines_to_grid:
                nu_center = i0 * dnu
            else:
                nu_center = nu_l[i]
            for k in range(Np):
                if line_shape == 'lorentz':
                    ls = lineshape_lorentz(nu_win - nu_center, gamma[k, i])
                if line_shape == 'pseudovoigt':
                    ls = lineshape_pseudovoigt(nu_win - nu_center, alpha[k, i], gamma[k, i])
                if line_shape == 'voigt':
                    ls = lineshape_voigt(nu_win - nu_center, alpha[k, i], gamma[k, i])
                if remove_plinth:
                    ls -= lineshape_lorentz(cutoff, gamma[k, i])
                kappa[k, i1:i2] += S[k, i] * ls
    return kappa


def run(rtm, kernel, nthreads, kw):
    rtm.heavy_lifting = kernel
    numba.set_num_threads(nthreads)
    t0 = time.time()
    k = np.atleast_2d(np.asarray(rtm.get_kappa_hitran(**kw)))
    return k, time.time() - t0


def main():
    nmax = numba.config.NUMBA_NUM_THREADS
    p8 = np.array([1.0, 10.0, 100.0, 1e3, 1e4, 1e5, 1e6, 1e7])
    cases = {
        "repro CO2 600-750 dnu=0.01 1 level": (None, dict(
            mol_name="CO2", nu_min=600., nu_max=750., dnu=0.01, p=1e5, T=250.)),
        "earth LW CO2 dnu=0.1 8 levels pseudovoigt": ("air", dict(
            mol_name="CO2", nu_min=10., nu_max=3250., dnu=0.1, p=p8,
            T=np.full(8, 230.), p_self=p8 * 376e-6, line_shape="pseudovoigt")),
        "earth LW H2O dnu=0.1 8 levels pseudovoigt": ("air", dict(
            mol_name="H2O", nu_min=10., nu_max=3250., dnu=0.1, p=p8,
            T=np.full(8, 290.), p_self=p8 * 1e-2, line_shape="pseudovoigt",
            remove_plinth=True)),
    }
    for label, (bg, kw) in cases.items():
        rtm = lpl.rtm(background_gas=bg)
        orig = rtm.heavy_lifting
        run(rtm, orig, nmax, kw)                         # compile
        run(rtm, heavy_lifting_blocked, nmax, kw)
        ser, t_ser = run(rtm, orig, 1, kw)
        racy, t_racy = run(rtm, orig, nmax, kw)
        blk, t_blk = run(rtm, heavy_lifting_blocked, nmax, kw)
        blk1, _ = run(rtm, heavy_lifting_blocked, 1, kw)
        print(f"\n{label}")
        print(f"  linepyline serial {t_ser:.2f} s | linepyline {nmax} threads "
              f"{t_racy:.2f} s | blocked {nmax} threads {t_blk:.2f} s")
        print(f"  linepyline {nmax} threads vs serial: max|d|/max k = "
              f"{np.abs(racy - ser).max() / ser.max():.2e}")
        print(f"  blocked {nmax} threads bitwise == linepyline serial: "
              f"{np.array_equal(blk, ser)}; blocked 1 thread bitwise == serial: "
              f"{np.array_equal(blk1, ser)}")
        rtm.heavy_lifting = orig


if __name__ == "__main__":
    main()
