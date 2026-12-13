"""Does linepyline's numba line-summing race reach the CORK table builds?

Both numba kernels in linepyline/heavy_lifting_numba.py run
``for i in nb.prange(Nlines): ... kappa[k, i1:i2] += S[k, i]*lineshape`` with
no synchronisation, so two threads whose line windows overlap can lose each
other's read-modify-write. This script measures that at the settings the
shipped tables were built with:

  * binning=True,  lorentz,     dnu=0.5, 15 p levels  (TRAPPIST-1e, Titan tables)
  * binning=False, pseudovoigt, dnu=0.1,  8 p levels  (earth_low_res_lw)

For each it compares several multi-threaded runs against a serial run of the
SAME kernel (numba.set_num_threads(1)), which is race-free and deterministic,
and reports the error in kappa(nu) and in the ngpt-point k-distribution that
the table actually stores.

Run in the linepyline env:
    conda run -n linepyline python scripts/experiments/linepyline_race/kernel_race.py
"""
from __future__ import annotations

import os
import sys
import time

import numba
import numpy as np

import linepyline as lpl

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO, "scripts"))
from cork_table_builder.k_distribution import kappa_to_k_coeffs  # noqa: E402

NTHREADS = numba.config.NUMBA_NUM_THREADS
NREP = 4


def kappa(rtm, nthreads, **kw):
    numba.set_num_threads(nthreads)
    k = rtm.get_kappa_hitran(**kw)
    if "p" not in k.dims:      # single level: linepyline squeezes p away
        return np.atleast_2d(k.values)
    return np.asarray(k.transpose("p", "nu").values)


def kappa_nu(rtm, **kw):
    """linepyline's own nu grid (linspace; differs from np.arange by a point)."""
    return rtm.get_nu_grid(kw["nu_min"], kw["nu_max"], kw["dnu"]).values


def report(label, runs, ref, nu, band_edges, ngpt, cutoff=25.0):
    band_edges = np.array(band_edges, dtype=float)
    band_edges[-1] = nu[-1] - cutoff   # drop the non-deterministic top edge
    kref, _ = kappa_to_k_coeffs(np.maximum(ref, 0.0), nu, band_edges, ngpt)
    # point-wise stats away from the top edge, where the binning kernel's
    # out-of-bounds read nu[Ngrid] makes even serial runs non-deterministic
    inner = nu < nu[-1] - cutoff
    print(f"\n--- {label}: {len(runs)} x {NTHREADS}-thread runs vs serial ---")
    for j, k in enumerate(runs):
        d = np.abs(k - ref)[:, inner]
        rel_pt = d / np.maximum(np.abs(ref[:, inner]), 1e-300)
        kk, _ = kappa_to_k_coeffs(np.maximum(k, 0.0), nu, band_edges, ngpt)
        rel_g = np.abs(kk - kref) / np.maximum(kref, 1e-300)
        bm = [(k[:, (nu >= lo) & (nu < hi)].mean(1) /
               ref[:, (nu >= lo) & (nu < hi)].mean(1) - 1)
              for lo, hi in zip(band_edges[:-1], band_edges[1:])]
        bm = np.array(bm)
        print(f" run {j}: max|dk|/max k = {d.max() / np.abs(ref[:, inner]).max():.2e}; "
              f"points with rel diff >1e-6: {(rel_pt > 1e-6).mean():.4f}; "
              f"max rel diff at a point: {rel_pt.max():.2f}")
        print(f"        band-mean kappa rel err: min {bm.min():+.2e} "
              f"max {bm.max():+.2e}")
        print(f"        k-coeff (stored in table) rel err: max {rel_g.max():.2e}, "
              f"median {np.median(rel_g):.2e}")
    det = np.array_equal(runs[0], runs[1])
    print(f" two {NTHREADS}-thread runs bitwise equal: {det}")


def case(rtm, label, mol, band_edges, dnu, line_shape, binning, p_grid, T,
         p_self, ngpt, remove_plinth=False):
    kw = dict(mol_name=mol, nu_min=float(band_edges[0]),
              nu_max=float(band_edges[-1]),
              dnu=dnu, p=p_grid, T=np.full(len(p_grid), T), p_self=p_self,
              line_shape=line_shape, binning=binning,
              remove_plinth=remove_plinth)
    kappa(rtm, NTHREADS, **kw)   # warm up / compile
    kappa(rtm, 1, **kw)
    t0 = time.time()
    ref = kappa(rtm, 1, **kw)
    t1 = time.time()
    ref2 = kappa(rtm, 1, **kw)
    runs = []
    t2 = time.time()
    for _ in range(NREP):
        runs.append(kappa(rtm, NTHREADS, **kw))
    t3 = time.time()
    nu = kappa_nu(rtm, **kw)
    print(f"\n=== {label}: {mol}, nu {nu[0]}-{nu[-1]} dnu={dnu}, {line_shape}, "
          f"binning={binning}, nP={len(p_grid)}, T={T}")
    print(f" serial {t1 - t0:.1f} s, {NTHREADS}-thread {(t3 - t2) / NREP:.1f} s per call;"
          f" two serial runs bitwise equal: {np.array_equal(ref, ref2)}")
    if not np.array_equal(ref, ref2):
        bad = np.where(np.any(ref != ref2, axis=0))[0]
        print(f"   serial-vs-serial differences confined to nu "
              f"{nu[bad].min():.1f}-{nu[bad].max():.1f} cm-1 ({bad.size} points)")
    report(label, runs, ref, nu, np.asarray(band_edges), ngpt)
    return nu, ref, runs


def main():
    out = os.path.join(REPO, "debug_data", "linepyline_race")
    os.makedirs(out, exist_ok=True)

    # (0) the parent session's repro, binning kernel: one pressure level
    rtm = lpl.rtm(background_gas=None)
    for binning in (False, True):
        kw = dict(mol_name="CO2", nu_min=600., nu_max=750., dnu=0.01,
                  p=1e5, T=250., binning=binning)
        kappa(rtm, NTHREADS, **kw)
        ref = np.atleast_2d(kappa(rtm, 1, **kw))
        rs = [np.atleast_2d(kappa(rtm, NTHREADS, **kw)) for _ in range(NREP)]
        print(f"[repro 600-750 dnu=0.01, 1 level, binning={binning}] "
              "max|run-serial|/max k:",
              [f"{np.abs(r - ref).max() / ref.max():.2e}" for r in rs])
        if binning:
            rnp = lpl.rtm(background_gas=None, use_numba=False)
            knp = np.atleast_2d(np.asarray(rnp.get_kappa_hitran(**kw)))
            print("   serial numba vs numpy binning kernel (same algorithm): "
                  f"max|d|/max k = {np.abs(knp - ref).max() / ref.max():.2e}")

    # (1) TRAPPIST-1e Hab2 LW build settings (pure CO2, binning, lorentz)
    p15 = np.logspace(0.0, 5.05, 15)
    lw4 = [10.0, 500.0, 1250.0, 2500.0, 3250.0]
    for T in (150.0, 250.0, 350.0):
        nu, ref, runs = case(rtm, "hab2_lw", "CO2", lw4, 0.5, "lorentz", True,
                             p15, T, p15 * 1.0, ngpt=2)
        if T == 250.0:
            np.savez_compressed(os.path.join(out, "hab2_lw_T250_kappa.npz"),
                                nu=nu, p=p15, serial=ref, parallel=np.stack(runs))

    # (2) earth_low_res_lw build settings (no binning, pseudovoigt, dnu=0.1)
    rtm_air = lpl.rtm(background_gas="air")
    p8 = np.array([1.0, 10.0, 100.0, 1e3, 1e4, 1e5, 1e6, 1e7])
    lw14 = [10.0, 250.0, 350.0, 500.0, 630.0, 700.0, 800.0, 980.0, 1080.0,
            1180.0, 1250.0, 1400.0, 1600.0, 1800.0, 3250.0]
    nu, ref, runs = case(rtm_air, "earth_lw CO2 376ppm", "CO2", lw14, 0.1,
                         "pseudovoigt", False, p8, 230.0, p8 * 376e-6, ngpt=8)
    np.savez_compressed(os.path.join(out, "earth_lw_co2_T230_kappa.npz"),
                        nu=nu, p=p8, serial=ref, parallel=np.stack(runs))
    case(rtm_air, "earth_lw H2O 1e-2", "H2O", lw14, 0.1, "pseudovoigt", False,
         p8, 290.0, p8 * 1e-2, ngpt=8, remove_plinth=True)


if __name__ == "__main__":
    main()
