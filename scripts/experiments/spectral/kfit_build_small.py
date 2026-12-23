"""Build several Earth LW candidate tables from one kappa sample (climt-dev).

The candidates (kfit_recipes/earth_lw_small*.toml) differ only in band edges, ngpt and g_split;
their lines, continuum and (T, p, X, CO2) grids are identical, so kappa is
sampled once (``cork.build.sample_decoupled`` of the first) and each table is
then fitted and written as ``python -m scripts.spectral build`` would write it.
The band-grey continuum is re-averaged per candidate's bands.

    NUMBA_NUM_THREADS=6 OMP_NUM_THREADS=6 taskpolicy -c background \\
        python scripts/experiments/spectral/kfit_build_small.py --out spectral_build/kfit_small \\
        scripts/experiments/spectral/kfit_recipes/earth_lw_small*.toml
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from scripts.spectral.cork import build as B  # noqa: E402
from scripts.spectral.data.kappa import kappa_grid  # noqa: E402
from scripts.spectral.recipe import load  # noqa: E402

SHARED = ("T_grid", "p_grid", "h2o_vmr_grid", "co2_vmr_grid", "dnu_cm1")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("recipes", nargs="+")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    recipes = [load(p) for p in a.recipes]
    r0 = recipes[0]
    for r in recipes[1:]:
        for k in SHARED:
            assert np.array_equal(np.asarray(getattr(r, k)), np.asarray(getattr(r0, k))), (r.name, k)
        assert r.lines == r0.lines and r.decouple_continuum and r0.decouple_continuum
    lo = min(float(r.band_edges[0]) for r in recipes)
    hi = max(float(r.band_edges[-1]) for r in recipes)
    for r in recipes:
        assert float(r.band_edges[0]) == lo and float(r.band_edges[-1]) == hi, r.name
    os.makedirs(a.out, exist_ok=True)
    threads = B.set_numba_threads(None)
    r0, data_attrs = B.resolve_data(r0)
    (kw,) = B.kappa_call_args(r0)
    nu = kw["nu_grid"]
    print(f"sampling kappa once: nT={len(r0.T_grid)} nP={len(r0.p_grid)} nX={len(r0.h2o_vmr_grid)} "
          f"nC={len(r0.co2_vmr_grid)} nNu={len(nu)}", flush=True)
    kappa, kappa_cont = kappa_grid(**kw)
    np.clip(kappa_cont, 0.0, None, out=kappa_cont)
    kappa = B.add_cia(r0, kappa, nu)
    for r in recipes:
        r, d_attrs = B.resolve_data(r)
        edges = r.band_edges
        nT, nP, nX = len(r.T_grid), len(r.p_grid), len(r.h2o_vmr_grid)
        cont = np.zeros((r.n_band, nT, nP, nX))
        for b in range(r.n_band):
            m = (nu >= edges[b]) & (nu < edges[b + 1])
            cont[b] = kappa_cont[:, :, :, m].mean(axis=-1)
        attrs = {**B.build_provenance(r, a.out, threads), **d_attrs}
        path = os.path.join(a.out, f"{r.name}.nc")
        B.write_table_from_kappa(r, kappa, nu, edges, r.ngpt, path, attrs=attrs, continuum_band=cont)
        print(f"wrote {path} ({os.path.getsize(path) / 1e6:.2f} MB)", flush=True)


if __name__ == "__main__":
    main()
