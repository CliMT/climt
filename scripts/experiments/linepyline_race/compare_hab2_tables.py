"""Shipped trappist1e_hab2_lw vs rebuilds with the numba kernel serial / parallel.

Tables compared (all LW, 4 bands, ngpt=2, built with the original flags
``--dnu 0.5 --line-shape lorentz --binning``):

  clean     REFERENCE: build_clean_table.py, i.e. linepyline's binned kernel run
            serially with only the edge-weight bug fixed (no race, no edge bug)
  serialN   NUMBA_NUM_THREADS=1 rebuilds: race-free, edge bug present
  parallelN rebuilds with the default 11 threads: race + edge bug
  shipped   climt/_data/cork/correlated_k/trappist1e_hab2_lw.nc (built
            2026-05-12 with the numba kernel, multi-threaded)
  nobin     CONTEXT: serial rebuild with today's generator defaults
            (no binning, pseudovoigt, dnu=0.1) -- the size of the binning
            approximation, against which the race is to be judged

Reports k-coefficient differences, then LW fluxes on fixed columns and a dry
radiative-convective equilibrium (CORK-LW + slab + SimplePhysics + dry
adjustment, prescribed absorbed SW at the surface) for each table.

Run in the climt env:
    conda run -n climt python scripts/experiments/linepyline_race/compare_hab2_tables.py
"""
from __future__ import annotations

import argparse
import glob
import os
from datetime import timedelta

import netCDF4
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
OUT = os.path.join(REPO, "debug_data", "linepyline_race")
SHIPPED = os.path.join(REPO, "climt", "_data", "cork", "correlated_k",
                       "trappist1e_hab2_lw.nc")


REF = "clean"


def tables():
    """clean (reference: serial + edge fix), serial*, parallel*, shipped."""
    t = {"clean": os.path.join(OUT, "trappist1e_hab2_lw_clean.nc")}
    for pat in ("serial*", "parallel*"):
        for f in sorted(glob.glob(os.path.join(OUT, f"trappist1e_hab2_lw_{pat}.nc"))):
            t[os.path.basename(f)[len("trappist1e_hab2_lw_"):-3]] = f
    t["shipped"] = SHIPPED
    nobin = os.path.join(OUT, "trappist1e_hab2_lw_nobin.nc")
    if os.path.exists(nobin):   # context: generator defaults, no binning
        t["nobin"] = nobin
    return t


def load(path):
    with netCDF4.Dataset(path) as d:
        # tables are float32 on disk: compare in float64 so a 1e-300 floor
        # does not underflow to 0
        return {k: np.array(v[:], dtype=np.float64) for k, v in d.variables.items()}


def compare_k(tabs):
    ref = load(tabs[REF])
    k0 = ref["k_coefficients"][0]          # (band, gpt, T, p)
    print(f"\n== k-coefficients vs {REF} rebuild (band, gpt, T=10, p=15) ==")
    for name, path in tabs.items():
        if name == REF:
            continue
        d = load(path)
        for v in ("planck_fraction", "gpoint_weights", "band_wavenumber_limits",
                  "temperature_grid", "pressure_grid_log"):
            if not np.allclose(d[v], ref[v], rtol=1e-12, atol=0):
                print(f"  {name}: {v} differs (max {np.abs(d[v] - ref[v]).max():.3e})")
        k = d["k_coefficients"][0]
        rel = np.abs(k - k0) / np.maximum(k0, 1e-300)
        print(f"  {name:10s} max rel err {rel.max():.2e}, median {np.median(rel):.2e}, "
              f"nodes >1e-6: {(rel > 1e-6).sum()}/{rel.size}, "
              f">1e-3: {(rel > 1e-3).sum()}, >1e-2: {(rel > 1e-2).sum()}")
        for b in range(k.shape[0]):
            print(f"      band {b}: max rel err {rel[b].max():.2e}")
        if rel.max() > 1e-3:
            ib, ig, iT, ip = np.unravel_index(rel.argmax(), rel.shape)
            print(f"      worst node: band {ib} gpt {ig} T={ref['temperature_grid'][iT]:.0f} K "
                  f"p={np.exp(ref['pressure_grid_log'][ip]):.3g} Pa: "
                  f"{k[ib, ig, iT, ip]:.4e} vs {k0[ib, ig, iT, ip]:.4e}")


def fixed_column_fluxes(tabs):
    """LW fluxes on the validation-test column (+ two more) for each table."""
    from climt import (get_default_state, get_grid,
                       load_atmospheric_properties, reset_atmospheric_properties)
    from climt._components.cork import CorkLongwaveRadiation

    nz = 30
    p = np.logspace(5, 2, nz)                      # surface -> top (climt order)
    profiles = {
        "validation (160-250 K)": (np.linspace(250, 160, nz), 260.0),
        "isothermal 250 K": (np.full(nz, 250.0), 250.0),
        "dry adiabat Ts=280": (np.maximum(280.0 * (p / 1e5) ** (188.9 / 850.0), 180.0), 280.0),
    }
    load_atmospheric_properties("trappist1e")
    try:
        print("\n== LW fluxes on fixed columns (W/m2, heating K/day) ==")
        res = {}
        for name, path in tabs.items():
            lw = CorkLongwaveRadiation(optics="correlated_k", table=path)
            st = get_default_state([lw], grid_state=get_grid(nz=nz))
            for pname, (T, Ts) in profiles.items():
                st["air_temperature"].values[:, 0, 0] = T
                st["air_pressure"].values[:, 0, 0] = p
                st["surface_temperature"].values[0, 0] = Ts
                pi = np.empty(nz + 1)
                pi[1:-1] = np.sqrt(p[:-1] * p[1:])
                pi[0] = 1e5
                pi[-1] = p[-1] ** 2 / pi[-2]
                st["air_pressure_on_interface_levels"].values[:, 0, 0] = pi
                _, diag = lw(st)
                up = diag["upwelling_longwave_flux_in_air"].values[:, 0, 0].copy()
                dn = diag["downwelling_longwave_flux_in_air"].values[:, 0, 0].copy()
                hr = diag["air_temperature_tendency_from_longwave"].values[:, 0, 0].copy()
                res[(name, pname)] = (up[-1], dn[0], hr)
        for pname in profiles:
            olr0, dsfc0, hr0 = res[(REF, pname)]
            print(f"  {pname}: {REF} OLR {olr0:.3f}, surface down {dsfc0:.3f}")
            for name in tabs:
                if name == REF:
                    continue
                olr, dsfc, hr = res[(name, pname)]
                print(f"    {name:10s} dOLR {olr - olr0:+.4f}  dDLR_sfc {dsfc - dsfc0:+.4f}  "
                      f"max|dHR| {np.abs(hr - hr0).max():.4f} K/day "
                      f"(max|HR| {np.abs(hr0).max():.2f})")
    finally:
        reset_atmospheric_properties()


def dry_rce(tabs, days, sw_flux=200.0, dt_hours=6.0, nz=30):
    from sympl import AdamsBashforth
    from climt import (SlabSurface, SimplePhysics, DryConvectiveAdjustment,
                       get_default_state, get_grid,
                       load_atmospheric_properties, reset_atmospheric_properties)
    from climt._components.cork import CorkLongwaveRadiation

    dt = timedelta(hours=dt_hours)
    nsteps = int(round(days * 24 / dt_hours))
    load_atmospheric_properties("trappist1e")
    try:
        cols = {}
        for name, path in tabs.items():
            lw = CorkLongwaveRadiation(optics="correlated_k", table=path)
            slab = SlabSurface()
            sp = SimplePhysics(boundary_layer=False,
                               use_external_surface_specific_humidity=True)
            dry = DryConvectiveAdjustment()
            st = get_default_state([lw, slab, sp, dry],
                                   grid_state=get_grid(nx=1, ny=1, nz=nz))
            st["downwelling_shortwave_flux_in_air"].values[:] = sw_flux
            st["ocean_mixed_layer_thickness"].values[:] = 2.0
            st["area_type"].values[:] = "sea"
            st["air_temperature"].values[:] = 230.0
            st["surface_temperature"].values[:] = 230.0
            st["specific_humidity"].values[:] = 0.0
            if "surface_specific_humidity" in st:
                st["surface_specific_humidity"].values[:] = 0.0
            cols[name] = dict(step=AdamsBashforth([lw, slab]), sp=sp, dry=dry, st=st)
        for _ in range(nsteps):
            for c in cols.values():
                st = c["st"]
                diag, st = c["step"](st, dt)
                st.update(diag)
                diag, new = c["sp"](st, dt)
                st.update(diag); st.update(new)
                if "surface_specific_humidity" in st:
                    st["surface_specific_humidity"].values[:] = 0.0
                diag, new = c["dry"](st, dt)
                st.update(diag); st.update(new)
                st["eastward_wind"].values[:] = 3.0
                c["st"] = st
        print(f"\n== dry RCE, {days:.0f} d at dt={dt_hours:g} h, SW={sw_flux:.0f} W/m2 "
              "absorbed at surface, trappist1e constants ==")
        s0 = cols[REF]["st"]
        T0 = s0["air_temperature"].values[:, 0, 0]
        Ts0 = float(s0["surface_temperature"].values[0, 0])
        olr0 = float(s0["upwelling_longwave_flux_in_air"].values[-1, 0, 0])
        print(f"  {REF}: Ts {Ts0:.3f} K, OLR {olr0:.3f} (imbalance {sw_flux - olr0:+.3f}), "
              f"T top {T0[-1]:.2f} K")
        save = {"p_hpa": s0["air_pressure"].values[:, 0, 0] / 100.0}
        for name, c in cols.items():
            st = c["st"]
            T = st["air_temperature"].values[:, 0, 0]
            save[f"{name}__T"] = T.copy()
            if name == REF:
                continue
            Ts = float(st["surface_temperature"].values[0, 0])
            olr = float(st["upwelling_longwave_flux_in_air"].values[-1, 0, 0])
            print(f"    {name:10s} dTs {Ts - Ts0:+.4f} K  dOLR {olr - olr0:+.4f}  "
                  f"max|dT| {np.abs(T - T0).max():.4f} K")
        np.savez(os.path.join(OUT, "hab2_dry_rce.npz"), **save)
    finally:
        reset_atmospheric_properties()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--days", type=float, default=1000.0)
    args = ap.parse_args()
    tabs = tables()
    print("tables:", {k: os.path.relpath(v, REPO) for k, v in tabs.items()})
    compare_k(tabs)
    fixed_column_fluxes(tabs)
    dry_rce(tabs, args.days)


if __name__ == "__main__":
    main()
