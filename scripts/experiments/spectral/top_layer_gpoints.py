"""Does CORK's top-layer cooling on Mars converge with the number of g-points? (Task 10; climt-dev)

Line by line, the Mars D4 column's top layer (1-1.24 Pa) cools by about
40 K/day in 570-750 cm^-1, and SOCRATES agrees; CORK g8 gives about 10. The
top layer is optically thick only at the centres of the strongest CO2 lines,
a fraction of the band far smaller than the last Gauss-Legendre weight of an
8-point quadrature (0.051), so the highest g-point's k (taken at g = 0.98)
stands for lines the layer sees as thin. If that is the cause, the cooling
must grow towards the line-by-line value as ngpt grows; if not, it stays.

The counterfactual: from the same kappa sample (the cache that
``phase3_tables_task10.py`` wrote) and the same writer, SOCRATES-edged Mars
LW tables at ngpt 8, 16, 32 (``--ngpt``), then CORK's band heating on the
column. Tables go to ``spectral_build/task10/phase3_tables/gpoints/``.

Usage: python scripts/experiments/spectral/top_layer_gpoints.py [--planet mars] [--kind lw|sw]
           [--ngpt 8 16 32]

``--kind sw`` does the same for the SW top layer (SW kappa cache needed).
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
import phase3_tables_task10 as p3t  # noqa: E402
import build_tables as bt  # noqa: E402
import compare_bands as cb  # noqa: E402

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--planet", default="mars")
    ap.add_argument("--kind", choices=("lw", "sw"), default="lw")
    ap.add_argument("--ngpt", nargs="*", type=int, default=[8, 16, 32])
    a = ap.parse_args()
    p3t.redirect(p3t.DEFAULT_OUT)
    out = p3t.DEFAULT_OUT / "gpoints"
    out.mkdir(parents=True, exist_ok=True)
    k = a.kind
    r, data_attrs = bt.gen.resolve_data(bt.recipe(a.planet, k))
    kappa, nu_grid = bt.get_kappa(a.planet, k, r=r)
    edges, flux, src = bt.soc_edges(a.planet, k)
    soc = bt.socrates_path(bt.st.PLANET_FILES[a.planet][k])
    _, perm = bt.st.cork_edges(soc)
    rows = {}
    for n in a.ngpt:
        path = out / f"{a.planet}_{k}_soc_g{n}.nc"
        if not path.exists():
            bt.gen.write_table_from_kappa(r, kappa, nu_grid, edges, n, str(path),
                                          solar_band_flux=flux,
                                          attrs={**data_attrs, "edges_source": src})
        res = cb.run_cork_bands(a.planet, k, path)
        rows[n] = cb.band_heating(res)[:, perm]          # SOCRATES band order, bottom-up
        p_int = res["p_int"]
    pm = np.sqrt(p_int[:-1] * p_int[1:])
    qs = cb.band_heating(cb.run_soc_bands(a.planet, k, soc))       # SOCRATES, same column
    b = int(np.argmax(np.abs(rows[a.ngpt[-1]] - rows[a.ngpt[0]])[-1]))
    lo, hi = bt.st.read_band_edges(soc)
    print(f"{a.planet} {k.upper()} SOCRATES band {b + 1} ({lo[b]:g}-{hi[b]:g} cm^-1): "
          "CORK heating (K/day), top layers, by ngpt; SOCRATES")
    print("p_mid (Pa) " + " ".join(f"{'g' + str(n):>9s}" for n in a.ngpt) + "  SOCRATES"
          + "   all bands: " + " ".join(f"{'g' + str(n):>9s}" for n in a.ngpt) + "  SOCRATES")
    for i in range(len(pm) - 1, len(pm) - 7, -1):
        print(f"{pm[i]:9.3g} " + " ".join(f"{rows[n][i, b]:9.2f}" for n in a.ngpt)
              + f" {qs[i, b]:9.2f}   {'':12s}" + " ".join(f"{rows[n][i].sum():9.2f}" for n in a.ngpt)
              + f" {qs[i].sum():9.2f}")
