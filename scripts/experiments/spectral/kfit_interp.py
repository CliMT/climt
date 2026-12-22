"""Table k interpolation with a switch per axis (validation only; climt-dev).

``interp_k(table, T, p, x, c, rule)`` is climt's runtime lookup
(``correlated_k.interpolate_k`` and ``interpolate_continuum``) written as one
multilinear interpolation over the 4 axes (T, ln p, ln X_H2O, ln X_CO2), in
which each axis interpolates either k ("lin") or ln k ("log"). climt's rule is
``RUNTIME``: k bilinear in (T, ln p), then ln k in ln X, then ln k in ln X_CO2
(the continuum: ln k in all three). Since the axes nest in that order (T and p
innermost) a "lin" axis inside a "log" axis is done first, as in climt.
``--selftest`` checks ``RUNTIME`` against climt's functions on a column.
"""
from __future__ import annotations

import numpy as np

AXES = ("T", "p", "x", "c")
RUNTIME = dict(T="lin", p="lin", x="log", c="log")
FLOOR = 1e-40


def _bracket(grid, v):
    i = np.clip(np.searchsorted(grid, v) - 1, 0, len(grid) - 2)
    f = np.clip((v - grid[i]) / (grid[i + 1] - grid[i]), 0.0, 1.0)
    return i, f


def _coords(table, T, p, x, c):
    Tg = np.asarray(table["temperature_grid"], float)
    pg = np.asarray(table["pressure_grid_log"], float)
    xg = np.asarray(table["h2o_vmr_grid"], float)
    out = {"T": _bracket(Tg, T), "p": _bracket(pg, np.log(np.maximum(p, 1.0))),
           "x": _bracket(np.log(xg), np.log(np.clip(x, xg[0], xg[-1])))}
    if c is not None and "co2_vmr_grid" in table:
        cg = np.asarray(table["co2_vmr_grid"], float)
        out["c"] = _bracket(np.log(cg), np.log(np.clip(c, cg[0], cg[-1])))
    return out


def _interp(arr, idx, rule, axes):
    """arr: (..., *grid axes) for ``axes`` in order; returns (..., ncol)."""
    # Walk axes innermost (T) to outermost: reduce each in turn.
    ncol = len(idx["T"][0])
    out = np.empty(arr.shape[:-len(axes)] + (ncol,))
    lead = arr.ndim - len(axes)
    for j in range(ncol):
        sub = arr
        for a_i, a in enumerate(axes):
            i, f = idx[a][0][j], idx[a][1][j]
            sl = sub[(slice(None),) * lead + (slice(i, i + 2),)]
            # sub axes after lead: this axis is first now
            v0, v1 = np.take(sl, 0, axis=lead), np.take(sl, 1, axis=lead)
            if rule[a] == "log":
                # climt: ln-blend only if both > 0 (k axes: floor for CO2/continuum)
                ok = (v0 > 0) & (v1 > 0)
                with np.errstate(divide="ignore", invalid="ignore"):
                    lg = np.exp(np.log(np.where(ok, v0, 1.0)) * (1 - f)
                                + np.log(np.where(ok, v1, 1.0)) * f)
                sub = np.where(ok, lg, v0 * (1 - f) + v1 * f)
            else:
                sub = v0 * (1 - f) + v1 * f
        out[..., j] = sub
    return out


def interp_k(table, T, p, x, c=None, rule=None, cont_rule=None):
    """(k (ngas, nband, ngpt, ncol), continuum (nband, ncol) or None)."""
    rule = dict(RUNTIME, **(rule or {}))
    cont_rule = dict(T="log", p="log", x="log", **(cont_rule or {}))
    idx = _coords(table, T, p, x, c)
    k = np.asarray(table["k_coefficients"], float)
    axes = ("T", "p", "x", "c")[: k.ndim - 3]
    kk = _interp(k, idx, rule, axes)
    cont = None
    if "continuum_kappa" in table and np.asarray(table["continuum_kappa"]).ndim == 4:
        cc = np.asarray(table["continuum_kappa"], float)
        cont = _interp(np.maximum(cc, FLOOR), idx, cont_rule, ("T", "p", "x"))
    return kk, cont


def selftest(table_path):
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from climt._components.cork.optics.correlated_k import (
        interpolate_continuum, interpolate_k, load_k_table)
    import earth_kfit_ladder as L
    t = load_k_table(table_path)
    c = L.column("earth_rce")
    rec = L.lc.apply_overrides(L.load(str(L.lc.RECIPES / f"{L.RECIPE}.toml")))
    vm = L.lc.layer_vmrs(rec, c, "cork")
    x = np.array([v["H2O"] for v in vm])
    co2 = np.array([v["CO2"] for v in vm])
    ref = interpolate_k(t, c["T_mid"], c["p_mid"], h2o_vmr=x, co2_vmr=co2)
    refc = interpolate_continuum(t, c["T_mid"], c["p_mid"], x)
    mine, minec = interp_k(t, c["T_mid"], c["p_mid"], x, co2)
    e1 = np.max(np.abs(mine - ref) / np.maximum(np.abs(ref), 1e-30))
    e2 = np.max(np.abs(minec - refc) / np.maximum(np.abs(refc), 1e-30))
    print(f"selftest: max rel diff k {e1:.2e}, continuum {e2:.2e}")
    assert e1 < 1e-5 and e2 < 1e-5


if __name__ == "__main__":
    import sys
    selftest(sys.argv[1])
