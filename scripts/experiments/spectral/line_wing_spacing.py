"""Error of CORK's absorption from interpolating line wings (climt issue 299).

``lbl.absorption`` sums a line exactly in its core (0.5 cm^-1) and interpolates its
wing between every ``coarse_factor``-th wavenumber. At the 0.1 cm^-1 of the CORK
recipes, 20 steps are 2 cm^-1. This compares clear-sky longwave fluxes of one Earth
column with that, with closer points, and with the exact sum of all lines
(``brute=True``): absorption at every layer's own temperature and pressure, 10 to
3250 cm^-1, no scattering, D = 1.66. Needs the cached HITRAN lines, no network.

    python scripts/experiments/spectral/line_wing_spacing.py [--factors 20 5 2] [--sunlight]
"""
import argparse
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("CLIMT_HITRAN_OFFLINE", "1")
sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[3])]
import numpy as np  # noqa: E402

import lbl_column as L  # noqa: E402
from scripts.spectral.cork.build import line_settings  # noqa: E402
from scripts.spectral.data import continua, lbl  # noqa: E402
from scripts.spectral.data import lines as lines_mod  # noqa: E402
from scripts.spectral.data.kappa import load_line_list, mass_fractions, mtckd_k  # noqa: E402
from scripts.spectral.recipe import load  # noqa: E402

NU0, N, DNU = 10.0, 32401, 0.1
EDGES = [10.0, 250.0, 420.0, 500.0, 630.0, 700.0, 750.0, 800.0, 980.0, 1080.0, 1210.0, 1320.0, 1400.0, 2000.0, 3250.0]


def column(moist):
    """The cool radiative-convective column of task 10, or a tropical one (300 K, 80 % at the surface)."""
    c = L.load_column("earth_rce")
    p, pi = c["p_mid"], np.sort(c["p_int"])
    if not moist:
        return p, pi, c["T_mid"], np.maximum(c["q"], 3e-6), float(c["Ts"])
    T = np.maximum(300.0 * (p / 1.0132e5) ** 0.19, 200.0)
    return p, pi, T, np.maximum(0.018 * (p / 1.0132e5) ** 3, 3e-6), 300.0


def sunlight(factors):
    """Error of the sunlight that H2O and CO2 absorb, 2000 to 12850 cm^-1: direct beam, sun at 60 degrees,
    5772 K spectrum scaled to 1361 W m-2, no scattering."""
    settings = line_settings(load(str(L.RECIPES / "earth_lw.toml")), True)      # cut-offs as in the SW recipes
    edges = [2000.0, 3250.0, 7700.0, 12850.0]
    nu = edges[0] + DNU * np.arange(108500)
    sun = L.planck(nu, np.array([5772.0]))[0]
    sun = sun * np.pi * 1361.0 / (5.670374e-8 * 5772.0 ** 4) * 0.5 * DNU      # W m-2 per point, horizontal
    settings = {g: settings[g] for g in ("H2O", "CO2")}
    lists = {g: load_line_list(g, s, 2000.0, 12850.0) for g, s in settings.items()}
    for moist in (False, True):
        p, pi, T, q, _ = column(moist)
        tau = {f: np.zeros((p.size + 1, nu.size), np.float32) for f in [0, *factors]}
        for i in range(p.size):
            x = q[i] / (q[i] + (1 - q[i]) * 0.62185)
            vmr = {"H2O": x, "CO2": 4e-4}
            share = mass_fractions(vmr, "air")
            kc = share["H2O"] * mtckd_k(continua.mtckd_self_k(nu, T[i]), continua.mtckd_foreign_k(nu, p[i], T[i]),
                                        T[i], p[i], x)
            adjusted = {g: lines_mod.adjust_lines(lists[g], T[i], p[i], vmr[g]) for g in settings}
            for f in tau:
                k = kc.copy()
                for g, s in settings.items():
                    k += share[g] * np.maximum(lbl.absorption(
                        nu[0], DNU, nu.size, adjusted[g], s.cutoff_cm1, subtract_cutoff=s.subtract_cutoff, T=T[i],
                        chi_factor=s.chi_factor, **({"brute": True} if f == 0 else {"coarse_factor": f})), 0.0)
                tau[f][i + 1] = tau[f][i] + k * (pi[i + 1] - pi[i]) / 9.80665
        band = np.searchsorted(nu, edges[:-1])
        down = {f: np.array([np.add.reduceat(sun * np.exp(-2.0 * t), band) for t in t_all]) for f, t_all in tau.items()}
        absorbed = {f: d[0] - d[-1] for f, d in down.items()}
        print(f"\n{'moist' if moist else 'cool'} column: exact absorption of sunlight {absorbed[0].sum():.2f} W m-2")
        for f in factors:
            heat = 86400 * 9.80665 / 1004.64 * np.diff((down[0] - down[f]).sum(1)) / np.diff(pi)
            print(f"  factor {f:2d}: {(absorbed[f] - absorbed[0]).sum():+.3f} W m-2, bands "
                  f"{np.round(absorbed[f] - absorbed[0], 3)}; heating rate error max {np.abs(heat).max():.3f} K/day",
                  flush=True)


def main():
    a = argparse.ArgumentParser()
    a.add_argument("--factors", type=int, nargs="+", default=[20, 5, 2])
    a.add_argument("--sunlight", action="store_true", help="the shortwave error instead")
    args = a.parse_args()
    factors = args.factors
    if args.sunlight:
        return sunlight(factors)
    recipe = load(str(L.RECIPES / "earth_lw.toml"))
    settings = line_settings(recipe, True)
    nu = NU0 + DNU * np.arange(N)
    lists = {g: load_line_list(g, s, NU0, 3250.0) for g, s in settings.items()}
    for g, x in lists.items():
        print(g, x.nu.size, "lines", flush=True)
    seconds = {}
    for moist in (False, True):
        p, pi, T, q, Ts = column(moist)
        tau = {f: np.zeros((p.size + 1, N)) for f in [0, *factors]}
        rel = {(g, f): [] for g in settings for f in factors}
        for i in range(p.size):
            x = q[i] / (q[i] + (1 - q[i]) * 0.62185)
            vmr = {"H2O": x, "CO2": 4e-4}
            share = mass_fractions(vmr, "air")
            kc = mtckd_k(continua.mtckd_self_k(nu, T[i]), continua.mtckd_foreign_k(nu, p[i], T[i]), T[i], p[i], x)
            exact = {}
            for f in tau:           # 0, the exact sum, comes first
                k = share["H2O"] * kc
                for g, s in settings.items():
                    t0 = time.time()
                    kg = np.maximum(lbl.absorption(
                        NU0, DNU, N, lines_mod.adjust_lines(lists[g], T[i], p[i], vmr[g]), s.cutoff_cm1,
                        subtract_cutoff=s.subtract_cutoff, T=T[i], chi_factor=s.chi_factor,
                        **({"brute": True} if f == 0 else {"coarse_factor": f})), 0.0)
                    seconds.setdefault((g, f), []).append(time.time() - t0)
                    k = k + share[g] * kg
                    if f == 0:
                        exact[g] = kg
                    elif 1.5e4 < p[i] < 2.5e4:
                        ok = exact[g] > 0
                        rel[g, f].append(np.abs(kg[ok] / exact[g][ok] - 1))
                tau[f][i + 1] = tau[f][i] + k * (pi[i + 1] - pi[i]) / 9.80665
        flux = {f: L.two_stream(L.planck(nu, T), L.planck(nu, Ts)[0], t) for f, t in tau.items()}
        band = np.searchsorted(nu, EDGES[:-1])

        def by_band(y):
            return np.add.reduceat(y, band, axis=-1) * DNU
        up0, dn0 = flux[0]
        print(f"\n{'moist' if moist else 'cool'} column, surface {Ts:.0f} K: exact OLR {up0[0].sum() * DNU:.3f}, "
              f"surface down {dn0[-1].sum() * DNU:.3f} W m-2")
        for (g, f), r in rel.items():
            if r:
                r = np.concatenate(r)
                print(f"  k of {g} near 200 hPa, factor {f}: error median {np.median(r):.2%}, 99 % {np.percentile(r, 99):.1%}")
        for f in factors:
            up, dn = flux[f]
            net = by_band((up - dn) - (up0 - dn0))
            heat = 86400 * 9.80665 / 1004.64 * np.diff(net.sum(1)) / np.diff(pi)
            heat = np.abs(heat)
            print(f"  factor {f:2d}: OLR {net[0].sum():+.3f}, surface down {by_band(dn[-1] - dn0[-1]).sum():+.3f}, "
                  f"largest net flux error {np.abs(net.sum(1)).max():.3f} W m-2; heating rate error max "
                  f"{heat.max():.3f} K/day, below 1 hPa {heat[p > 100].max():.3f}, below 100 hPa {heat[p > 1e4].max():.4f}")
            print("    OLR by band      ", " ".join(f"{v:+.3f}" for v in net[0]))
            print("    surface by band  ", " ".join(f"{v:+.3f}" for v in by_band(dn[-1] - dn0[-1])), flush=True)
    print("\nseconds per call (median):", {k: round(float(np.median(v)), 2) for k, v in seconds.items()})


if __name__ == "__main__":
    main()
