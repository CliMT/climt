"""Does CORK's 0.1 cm^-1 sampling set the heating of a thin top layer? (plan Task 10; climt-dev)

CORK's tables are fitted to κ sampled every ``dnu_cm1`` = 0.1 cm^-1. At 1 Pa
a CO2 line's Doppler half-width is about 4e-4 cm^-1 at 667 cm^-1 and 2e-3
cm^-1 at 3700 cm^-1, so the 0.1 cm^-1 grid rarely lands on a line centre and
the strongest values of κ (which set what a thin layer absorbs or emits) are
under-sampled. SOCRATES's k-terms are fitted at 0.001 cm^-1 (Task 9 refit).

The counterfactual: the same line-by-line calculation (``lbl_column.
LayerKappa``, the recipe's lines, cut-off and continuum) on the same column at
``dnu`` = 0.1 and at a fine ``dnu``, over a wavenumber range, and the heating
rate of every climt layer:

- LW: ``lbl_column.run`` (no scattering, D = 1.66) on climt's own
  interfaces, heating g/c_p dF_net/dp on climt's layers.
- SW: the direct beam only (no scattering, no reflection: at 1 Pa the
  absorbed sunlight is the direct beam's), F(z) = Σ_ν S(ν) Δν μ0 exp(−τ(ν, z)/μ0)
  on climt's own interfaces, with S(ν) the recipe's stellar spectrum
  scaled to its TOA irradiance and the column's flux adjustment, μ0 = cos 45°.

If the fine-grid heating of the top layer differs from the 0.1 cm^-1 one by
the CORK − SOCRATES top-layer difference, the sampling is the cause.

Usage:
    python scripts/experiments/spectral/top_layer_resolution.py lw --case mars \
        --recipe mars_lw_g8 --nu 500 850 --dnu 0.1 0.002
    python scripts/experiments/spectral/top_layer_resolution.py sw --case mars \
        --recipe mars_sw_g8 --nu 3500 3800 --dnu 0.1 0.002 [--flux-adjustment F]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "scripts" / "experiments" / "socrates_phase3"))
import lbl_column as L  # noqa: E402
from scripts.spectral.recipe import load  # noqa: E402

MARS_ORBIT_AU = 1.523679


def lw(case, recipe, nu, dnus):
    c = dict(np.load(L.OUT / f"columns_{case}.npz"))
    p_int = c["p_int"]                                     # bottom-up, climt's
    out = {}
    for d in dnus:
        # On climt's own interfaces, so the top layer (1-1.24 Pa on Mars) has
        # climt's mass: lbl_reference.py's interfaces start at p = 0, which
        # would put the mass above 1 Pa into it.
        path = L.run(case, recipe, nu_range=tuple(nu), dnu=d, interfaces="climt",
                     tag=f"res{d:g}_{nu[0]:g}-{nu[1]:g}_climt")
        lbl = dict(np.load(path))
        fnet = (lbl["lw_up"] - lbl["lw_dn"]).sum(axis=1) * d          # TOA first
        q = float(c["g"]) / float(c["cp"]) * np.diff(fnet) / np.diff(lbl["p_int_lbl"]) * 86400.0
        out[d] = q[::-1]                                              # bottom-up
    return out, c


def sw(case, recipe_stem, nu, dnus, flux_adjustment, mu0=np.cos(np.pi / 4)):
    recipe = L.apply_overrides(load(str(L.RECIPES / f"{recipe_stem}.toml")))
    c = dict(np.load(L.OUT / f"columns_{case}.npz"))
    p_int = c["p_int"][::-1]                               # TOA first, climt's
    p_mid = np.sort(c["p_mid"])
    T_mid = c["T_mid"][np.argsort(c["p_mid"])]
    q = c["q"][np.argsort(c["p_mid"])]
    c_sorted = dict(c, p_mid=p_mid, T_mid=T_mid, q=q,
                    co2_vmr=c["co2_vmr"][np.argsort(c["p_mid"])])
    vmrs = L.layer_vmrs(recipe, c_sorted, "cork")
    star = np.load(recipe.stellar_file)
    wn, irr = np.asarray(star["wavenumber"], float), np.asarray(star["irradiance"], float)
    o = np.argsort(wn)
    wn, irr = wn[o], irr[o]
    total = np.trapezoid(irr, wn)
    out = {}
    for d in dnus:
        n = int(round((nu[1] - nu[0]) / d)) + 1
        lk = L.LayerKappa(recipe, nu[0], d, n)
        S = np.interp(lk.nu, wn, irr) * recipe.toa_irradiance_W_m2 / total * flux_adjustment
        tau = np.zeros((p_mid.size + 1, n))
        for i in range(p_mid.size):
            tau[i + 1] = tau[i] + lk(float(T_mid[i]), float(p_mid[i]), vmrs[i]) \
                * (p_int[i + 1] - p_int[i]) / float(c["g"])
        F = (S[None, :] * d * mu0 * np.exp(-tau / mu0)).sum(axis=1)   # downward, TOA first
        heat = -float(c["g"]) / float(c["cp"]) * np.diff(F) / np.diff(p_int) * 86400.0
        out[d] = heat[::-1]                                # bottom-up
        print(f"dnu {d:g}: direct beam {F[0]:.4f} -> {F[-1]:.4f} W/m^2 over "
              f"{nu[0]:g}-{nu[1]:g} cm^-1", flush=True)
    return out, c


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("kind", choices=("lw", "sw"))
    ap.add_argument("--case", default="mars")
    ap.add_argument("--recipe")
    ap.add_argument("--nu", nargs=2, type=float, required=True)
    ap.add_argument("--dnu", nargs="+", type=float, default=[0.1, 0.002])
    ap.add_argument("--flux-adjustment", type=float, default=(1.0 / MARS_ORBIT_AU) ** 2)
    ap.add_argument("--layers", type=int, default=6)
    a = ap.parse_args()
    if a.kind == "lw":
        res, c = lw(a.case, a.recipe, a.nu, a.dnu)
    else:
        res, c = sw(a.case, a.recipe, a.nu, a.dnu, a.flux_adjustment)
    p_mid = c["p_mid"]
    print(f"{a.kind} heating (K/day), {a.nu[0]:g}-{a.nu[1]:g} cm^-1, top {a.layers} layers:")
    print("p_mid (Pa) " + " ".join(f"dnu {d:<8g}" for d in a.dnu))
    for i in range(len(p_mid) - 1, len(p_mid) - 1 - a.layers, -1):
        print(f"{p_mid[i]:9.3g} " + " ".join(f"{res[d][i]:12.3f}" for d in a.dnu))
    np.savez(L.OUT / f"top_layer_{a.kind}_{a.case}_{a.nu[0]:g}-{a.nu[1]:g}.npz",
             p_mid=p_mid, dnu=np.array(a.dnu), heating=np.array([res[d] for d in a.dnu]))
