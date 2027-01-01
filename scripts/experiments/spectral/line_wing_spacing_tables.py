"""Fluxes of one CORK table with closer wing points, against line-by-line (climt issue 299).

Samples the absorption of the TRAPPIST-1e Hab1 longwave recipes (1 bar of N2, 400 ppm CO2, water;
four bands) once for each ``coarse_factor``, fits the 2- and 8-point tables to it, and runs
``CorkLongwaveRadiation`` with them on the Hab1 column of SOCRATES Phase 3. The reference is the
two-stream sum over the exact absorption (``brute=True``) at each layer's own temperature and pressure,
on the column's own interfaces. Tables already in OUT_DIR are kept.
Cached HITRAN lines only; about 300 MB and a few minutes.

    python scripts/experiments/spectral/line_wing_spacing_tables.py OUT_DIR [--factors 20 2]
"""
import argparse
import dataclasses
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("CLIMT_HITRAN_OFFLINE", "1")
sys.path[:0] = [str(Path(__file__).resolve().parents[1] / "socrates_phase3"), str(Path(__file__).resolve().parents[3]),
                str(Path(__file__).resolve().parent)]
import numpy as np  # noqa: E402
import sympl  # noqa: E402

import lbl_column as L  # noqa: E402
from climt._components.cork import CorkLongwaveRadiation  # noqa: E402
from columns import planet_env, prepare_state  # noqa: E402
from scripts.spectral.cork import build as B  # noqa: E402
from scripts.spectral.data import kappa as K  # noqa: E402
from scripts.spectral.data import lbl  # noqa: E402

CASE = "trappist1e_hab1"
ABSORPTION = lbl.absorption


def with_factor(factor):
    """Make the builder's kernel calls use this ``coarse_factor``; 0 for the exact sum."""
    extra = {"brute": True} if factor == 0 else {"coarse_factor": factor}
    K.lbl.absorption = lambda *a, **k: ABSORPTION(*a, **{**k, **extra})


def column(table):
    with planet_env(CASE):
        component = CorkLongwaveRadiation(optics="correlated_k", table=str(table))
        state = prepare_state(CASE, component)
        _, diag = component(state)
        g = sympl.get_constant("gravitational_acceleration", "m/s^2")
        cp = sympl.get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K")
        ratio = L.molar_mass_ratio("h2o")
    one = {k: np.asarray(v.values).reshape(np.shape(v.values)[0], -1) for k, v in {**state, **diag}.items()
           if k in ("air_temperature", "air_pressure", "air_pressure_on_interface_levels", "specific_humidity",
                    "upwelling_longwave_flux_in_air_per_band", "downwelling_longwave_flux_in_air_per_band")}
    return {k: v[::-1] for k, v in one.items()}, float(np.ravel(state["surface_temperature"].values)[0]), g, cp, ratio


def reference(recipe, col, Ts, g, ratio):
    """Spectral fluxes (up, down) at the interfaces, top first, from the exact line sum."""
    nu = B.nu_grid(*B.sample_range(recipe), recipe.dnu_cm1)
    T, p, q, pi = (col[k][:, 0] for k in ("air_temperature", "air_pressure", "specific_humidity",
                                         "air_pressure_on_interface_levels"))
    x = q / (q + (1 - q) * ratio)
    tau = np.zeros((p.size + 1, nu.size))
    for i in range(p.size):
        one = dataclasses.replace(recipe, T_grid=T[i:i + 1], p_grid=p[i:i + 1], h2o_vmr_grid=x[i:i + 1],
                                  kappa_split_cm1=None)
        kappa = B.sample_kappa(one)[0]
        tau[i + 1] = tau[i] + kappa.reshape(-1) * (pi[i + 1] - pi[i]) / g
    return nu, L.two_stream(L.planck(nu, T), L.planck(nu, Ts)[0], tau)


def main():
    a = argparse.ArgumentParser()
    a.add_argument("out")
    a.add_argument("--factors", type=int, nargs="+", default=[20, 2])
    args = a.parse_args()
    recipes = {n: B.resolve_data(L.load(str(L.RECIPES / f"{CASE}_lw_g{n}.toml")))[0] for n in (2, 8)}
    tables = {("shipped", n): L.REPO / f"climt/_data/cork/correlated_k/{CASE}_lw_g{n}.nc" for n in (2, 8)}
    for factor in args.factors:
        for n in recipes:
            tables[factor, n] = Path(args.out) / f"{CASE}_lw_g{n}_factor{factor}.nc"
        if all(tables[factor, n].exists() for n in recipes):
            continue
        with_factor(factor)
        t0 = time.time()
        kappa, nu = B.sample_kappa(recipes[8])
        print(f"factor {factor}: absorption in {time.time() - t0:.0f} s, {kappa.nbytes / 1e9:.2f} GB", flush=True)
        for n, recipe in recipes.items():
            B.write_table_from_kappa(recipe, kappa, nu, recipe.band_edges, n, str(tables[factor, n]))
        del kappa
    col, Ts, g, cp, ratio = column(tables["shipped", 8])
    with_factor(0)
    nu, (up, dn) = reference(recipes[8], col, Ts, g, ratio)
    edges = recipes[8].band_edges
    pi, p = col["air_pressure_on_interface_levels"][:, 0], col["air_pressure"][:, 0]
    band = [(nu >= lo) & (nu < hi - 1e-6) for lo, hi in zip(edges[:-1], edges[1:])]
    up, dn = (np.stack([f[:, m].sum(1) * 0.1 for m in band], 1) for f in (up, dn))
    print(f"line-by-line: OLR {up[0].sum():.3f}, surface down {dn[-1].sum():.3f} W m-2; bands {edges}")
    for (which, n), table in sorted(tables.items(), key=lambda x: (x[0][1], str(x[0][0]))):
        c = column(table)[0]
        d = [c[f"{x}welling_longwave_flux_in_air_per_band"] - f for x, f in (("up", up), ("down", dn))]
        net = (d[0] - d[1]).sum(1)
        heat = np.abs(86400 * g / cp * np.diff(net) / np.diff(pi))
        print(f"g{n} {which!s:8}: OLR {d[0][0].sum():+.3f} {np.round(d[0][0], 3)}, surface down {d[1][-1].sum():+.3f} "
              f"{np.round(d[1][-1], 3)}, net flux error up to {np.abs(net).max():.3f} W m-2, heating below 100 hPa "
              f"up to {heat[p > 1e4].max():.3f} K/day")


if __name__ == "__main__":
    main()
