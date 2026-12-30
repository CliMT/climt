"""Shortwave check: does the binned-kernel edge bug matter in trappist1e_hab2_sw?

The edge bug (edge_bug.py) corrupts kappa within one cutoff (25 cm-1) of the
3250 cm-1 lower edge of SW band 0 (3250-8000 cm-1), a band that carries much
of an M dwarf's flux. The shipped SW table reproduces only with --dnu 1.0 (sw_variants check in
REPORT.md), so all rebuilds here use
--dnu 1.0 --line-shape lorentz --binning --ngpt 2:

  clean      serial + edge fix (reference)
  serial     NUMBA_NUM_THREADS=1, edge bug
  parallel1  11 threads, race + edge bug
  parallel2  as parallel1
  shipped    climt/_data/cork/correlated_k/trappist1e_hab2_sw.nc
  dnu0.5     CONTEXT: clean, but at dnu=0.5 (resolution sensitivity)

Run in the climt env:
    conda run -n climt python scripts/experiments/linepyline_race/compare_hab2_sw.py
"""
import os

import netCDF4
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
OUT = os.path.join(REPO, "debug_data", "linepyline_race")
TABS = {
    "clean": os.path.join(OUT, "trappist1e_hab2_sw_clean.nc"),
    "serial": os.path.join(OUT, "trappist1e_hab2_sw_serial.nc"),
    "parallel1": os.path.join(OUT, "trappist1e_hab2_sw_parallel1.nc"),
    "parallel2": os.path.join(OUT, "trappist1e_hab2_sw_parallel2.nc"),
    "shipped": os.path.join(REPO, "climt", "_data", "cork", "correlated_k",
                            "trappist1e_hab2_sw.nc"),
    # context: identical flags except dnu=0.5 (the generator default then)
    "dnu0.5": os.path.join(OUT, "trappist1e_hab2_sw_clean_dnu05.nc"),
}


def k_of(path):
    with netCDF4.Dataset(path) as d:
        return np.array(d["k_coefficients"][:], dtype=np.float64)[0]


def sw_column(path, T, Ts, zen=np.pi / 4, nz=30):
    from climt import get_default_state, get_grid
    from climt._components.cork import CorkShortwaveRadiation
    sw = CorkShortwaveRadiation(optics="correlated_k", table=path,
                                stellar_spectrum="trappist1")
    st = get_default_state([sw], grid_state=get_grid(nz=nz))
    st["solar_zenith_angle"].values[:] = zen
    st["air_temperature"].values[:, 0, 0] = T(st["air_pressure"].values[:, 0, 0])
    st["surface_temperature"].values[:] = Ts
    _, diag = sw(st)
    dn = diag["downwelling_shortwave_flux_in_air"].values[:, 0, 0]
    up = diag["upwelling_shortwave_flux_in_air"].values[:, 0, 0]
    hr = diag["air_temperature_tendency_from_shortwave"].values[:, 0, 0]
    absorbed_atm = (dn[-1] - up[-1]) - (dn[0] - up[0])
    return dn[0], absorbed_atm, hr.copy()


def main():
    from climt import load_atmospheric_properties, reset_atmospheric_properties
    k0 = k_of(TABS["clean"])
    print("== SW k-coefficients vs clean ==")
    for name, path in TABS.items():
        if name == "clean":
            continue
        rel = np.abs(k_of(path) - k0) / np.maximum(k0, 1e-300)
        print(f"  {name:10s} max rel err per band "
              f"{[f'{rel[b].max():.1e}' for b in range(rel.shape[0])]}, "
              f"nodes >1e-2: {(rel > 1e-2).sum()}/{rel.size}")
    profiles = {"isothermal 250 K": (lambda p: np.full_like(p, 250.0), 250.0),
                "adiabat Ts=280": (lambda p: np.maximum(280 * (p / 1e5) ** 0.222, 180.0), 280.0)}
    load_atmospheric_properties("trappist1e")
    try:
        print("\n== SW fluxes, zenith 45 deg, TRAPPIST-1 spectrum (W/m2, K/day) ==")
        for pname, (T, Ts) in profiles.items():
            s0, a0, h0 = sw_column(TABS["clean"], T, Ts)
            print(f"  {pname}: clean surface down {s0:.3f}, atmospheric absorption {a0:.3f}")
            for name, path in TABS.items():
                if name == "clean":
                    continue
                s, a, h = sw_column(path, T, Ts)
                print(f"    {name:10s} d(surface down) {s - s0:+.4f}  d(atm abs) {a - a0:+.4f}  "
                      f"max|dHR| {np.abs(h - h0).max():.4f} (max|HR| {np.abs(h0).max():.2f})")
    finally:
        reset_atmospheric_properties()


if __name__ == "__main__":
    main()
