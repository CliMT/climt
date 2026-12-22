"""Is a CORK-SOCRATES band gap the solvers' source temperature, not the spectroscopy? (Task 10; climt-dev)

CORK (and the line-by-line reference, ``lbl_column.py``) treat each layer as
isothermal at its mid-layer temperature. climt's SOCRATES wrapper gives
SOCRATES level temperatures from ``get_interface_values``: interpolated in
ln p between layers, the top level equal to the top layer, and the bottom
level equal to the surface temperature (``socrates/_base.py``). Where the
surface is warmer than the lowest layer (Mars D4 column: T_s = 220 K over a
lowest layer at 212 K), SOCRATES's lowest layer radiates from a source that
reaches 220 K at the ground, so its downward flux at the surface is larger
wherever the lowest layer is opaque (the 15 µm band centre).

The counterfactual: run SOCRATES with the bottom level set to the lowest
layer's temperature instead of the surface's (every other level unchanged),
and re-measure CORK − SOCRATES per band. If the gap goes, the cause is the
bottom-level temperature, which no line or k-term change can remove.

Usage: python scripts/experiments/spectral/soc_level_temperature_cf.py --planet mars
           [--soc reference|refit] [--table DIR/mars_lw_soc_g8.nc]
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
import compare_bands_task10 as cbt  # noqa: E402
import compare_bands as cb  # noqa: E402
import climt._components.socrates._base as sbase  # noqa: E402

_orig = sbase.get_interface_values


def _bottom_level_is_lowest_layer(t_layer, t_ground, p_layer, p_level):
    t = np.array(_orig(t_layer, t_ground, p_layer, p_level), copy=True)
    t[0] = np.asarray(t_layer)[0]        # climt order: index 0 is the surface level
    return t


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--planet", default="mars")
    ap.add_argument("--soc", choices=("reference", "refit"), default="reference")
    ap.add_argument("--table")
    a = ap.parse_args()
    out = cbt.LBL / f"bands_{a.soc}"
    cbt.setup(a.soc, str(REPO / "spectral_build" / "task10" / "phase3_tables"), out)
    soc = cbt.soc_file(a.planet, "lw", a.soc)
    table = Path(a.table) if a.table else cb.table(a.planet, "lw")
    cork = cb.run_cork_bands(a.planet, "lw", table)
    soc0 = cb.run_soc_bands(a.planet, "lw", soc)
    base = cb.band_differences(a.planet, "lw", table, soc, cork=cork, soc=soc0)
    sbase.get_interface_values = _bottom_level_is_lowest_layer
    try:
        soc1 = cb.run_soc_bands(a.planet, "lw", soc)
    finally:
        sbase.get_interface_values = _orig
    cf = cb.band_differences(a.planet, "lw", table, soc, cork=cork, soc=soc1)
    # Absolute heating (K/day) of the top layers in the band of largest |ΔQ|.
    _, perm = cb.st.cork_edges(soc)
    b = int(np.argmax(base.max_dQ.to_numpy()))
    qc = cb.band_heating(cork)[:, perm][:, b]
    qs = cb.band_heating(soc0)[:, b]
    pm = base.attrs["p_mid"]
    print(f"band {b + 1} heating (K/day), top layers: p_mid  CORK  SOCRATES")
    for i in range(len(pm) - 1, len(pm) - 6, -1):
        print(f"  {pm[i]:8.3g} Pa {qc[i]:9.2f} {qs[i]:9.2f}")
    print(f"{a.planet} LW, SOCRATES {soc.name} ({a.soc}); CORK {table.name}")
    print("band  nu_lo-nu_hi   dF_toa  dF_sfc | bottom level = lowest layer: dF_toa  dF_sfc")
    for i in range(len(base)):
        r, c = base.iloc[i], cf.iloc[i]
        print(f"{int(r.band):4d} {r.nu_lo:6.0f}-{r.nu_hi:<6.0f} {r.dF_toa:8.3f} {r.dF_sfc:7.3f} | "
              f"{c.dF_toa:30.3f} {c.dF_sfc:7.3f}")
    print(f"total {'':13s} {base.dF_toa.sum():8.3f} {base.dF_sfc.sum():7.3f} | "
          f"{cf.dF_toa.sum():30.3f} {cf.dF_sfc.sum():7.3f}")
