"""Second defect in linepyline's binned kernel: edge lines get a garbage weight.

``heavy_lifting_with_binning`` (numba and numpy versions alike) does

    i0 = int((nu_l[i] - nu_min)/dnu) + 1
    if i0 < 0:  eps = 1
    if i0 > Ngrid: eps = 0
    else:          eps = (nu[i0] - nu_l[i])/dnu
    lineshape = eps*lineshapes_left + (1-eps)*lineshapes_right

The ``else`` belongs to the second ``if`` only, so
  * a line more than 2*dnu below nu_min (but within the cutoff) has i0 <= -1,
    nu[i0] wraps to the TOP of the grid, and eps ~ (nu_max - nu_l)/dnu, i.e.
    thousands: its tail enters kappa as ~eps*(left - right), a large
    derivative-like term of either sign;
  * a line in [nu_max, nu_max + dnu) has i0 == Ngrid and reads nu[Ngrid], one
    past the end (numba: uninitialised memory, so even serial runs differ;
    numpy would raise IndexError).

This script runs linepyline's kernel serially (so the race is out) and the same
kernel with only the eps line fixed,

    i0  = floor((nu_l - nu_min)/dnu) + 1
    eps = (nu_min + i0*dnu - nu_l)/dnu          (always in (0, 1])

and compares the ngpt=2 k-coefficients for each binned table family.

Run in the linepyline env:
    conda run -n linepyline python scripts/experiments/linepyline_race/edge_bug.py
"""
from __future__ import annotations

import os
import sys

import numba
import numba as nb
import numpy as np

import linepyline as lpl
from linepyline.heavy_lifting_numba import (
    lineshape_lorentz, lineshape_pseudovoigt, lineshape_voigt,
)

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO, "scripts"))
from cork_table_builder.k_distribution import kappa_to_k_coeffs  # noqa: E402


@nb.njit(fastmath=False)
def binning_fixed_eps(nu, nu_l, S, gamma, alpha, Nbins_gamma, Nbins_alpha,
                      cutoff, line_shape, remove_plinth):
    """linepyline's heavy_lifting_with_binning, serial, with the eps fix only."""
    nu_min = nu[0]
    dnu = nu[1] - nu_min
    gamma_min = gamma.min()
    alpha_min = alpha.min()
    Ngrid = len(nu)
    Np, Nlines = S.shape
    bg = np.linspace(gamma.min(), gamma.max() * 1.01, Nbins_gamma + 1)
    ba = np.linspace(alpha.min(), alpha.max() * 1.01, Nbins_alpha + 1)
    dgamma = bg[1] - bg[0]
    dalpha = ba[1] - ba[0]
    mg = (bg[1:] + bg[:-1]) / 2
    ma = (ba[1:] + ba[:-1]) / 2
    Nwin = int(cutoff / dnu)
    nu_win = np.arange(-Nwin, Nwin) * dnu
    right = np.zeros((Nbins_gamma, Nbins_alpha, len(nu_win)))
    for ig in range(Nbins_gamma):
        for ia in range(Nbins_alpha):
            if line_shape == 'lorentz':
                right[ig, ia] = lineshape_lorentz(nu_win, mg[ig])
            if line_shape == 'pseudovoigt':
                right[ig, ia] = lineshape_pseudovoigt(nu_win, ma[ia], mg[ig])
            if line_shape == 'voigt':
                right[ig, ia] = lineshape_voigt(nu_win, ma[ia], mg[ig])
            if remove_plinth:
                right[ig, ia] -= lineshape_lorentz(cutoff, mg[ig])
    left = right[:, :, ::-1]
    kappa = np.zeros((Np, Ngrid))
    for i in range(Nlines):
        i0 = int(np.floor((nu_l[i] - nu_min) / dnu)) + 1
        i1 = max(0, i0 - Nwin)
        i2 = min(Ngrid, i0 + Nwin)
        if i2 <= i1:
            continue
        eps = (nu_min + i0 * dnu - nu_l[i]) / dnu
        for k in range(Np):
            ig = int((gamma[k, i] - gamma_min) / dgamma)
            ia = int((alpha[k, i] - alpha_min) / dalpha)
            ls = eps * left[ig, ia] + (1 - eps) * right[ig, ia]
            n = i2 - i1
            if n < len(nu_win):
                if i1 == 0:
                    ls = ls[len(nu_win) - n:]
                if i2 == Ngrid:
                    ls = ls[:n]
            kappa[k, i1:i2] += S[k, i] * ls
    return kappa


def kcoef(rtm, kernel, mol, edges, p, T, p_self, line_shape="lorentz",
          remove_plinth=False):
    rtm.heavy_lifting_with_binning = kernel
    k = rtm.get_kappa_hitran(mol, float(edges[0]), float(edges[-1]), 0.5, p,
                             np.full(len(p), T), p_self=p_self,
                             line_shape=line_shape, binning=True,
                             remove_plinth=remove_plinth)
    nu = k.nu.values
    k = np.maximum(k.transpose("p", "nu").values, 0.0)
    kc, _ = kappa_to_k_coeffs(k, nu, np.asarray(edges, float), 2)
    return nu, k, kc


def main():
    numba.set_num_threads(1)          # take the race out
    LW = [10.0, 500.0, 1250.0, 2500.0, 3250.0]
    SW = [3250.0, 8000.0, 14000.0, 30000.0]
    p15 = np.logspace(0.0, 5.05, 15)
    p15t = np.logspace(-1.0, 5.2, 15)
    cases = [
        ("hab2 CO2", None, "CO2", 1.0, p15, 250.0),
        ("hab1 CO2", "N2", "CO2", 4e-4, p15, 250.0),
        ("hab1 H2O X=1e-2", "N2", "H2O", 1e-2, p15, 250.0),
        ("titan CH4", "N2", "CH4", 0.05, p15t, 100.0),
    ]
    for label, bg, mol, X, p, T in cases:
        rtm = lpl.rtm(background_gas=bg)
        orig = rtm.heavy_lifting_with_binning
        for kind, edges in (("LW", LW), ("SW", SW)):
            nu, ka, ca = kcoef(rtm, orig, mol, edges, p, T, p * X,
                               remove_plinth=(mol == "H2O"))
            _, kb, cb = kcoef(rtm, binning_fixed_eps, mol, edges, p, T, p * X,
                              remove_plinth=(mol == "H2O"))
            rel = np.abs(ca - cb) / np.maximum(cb, 1e-300)
            d = np.abs(ka - kb)
            bad = np.where(d.max(0) > 1e-6 * kb.max())[0]
            where = (f"{nu[bad].min():.0f}-{nu[bad].max():.0f}" if bad.size else "-")
            per_band = ", ".join(f"{rel[:, b].max():.1e}" for b in range(rel.shape[1]))
            print(f"{label:16s} {kind}: kappa differs at {bad.size} nu points ({where} cm-1); "
                  f"k-coeff max rel err per band [{per_band}]")
        rtm.heavy_lifting_with_binning = orig


if __name__ == "__main__":
    main()
