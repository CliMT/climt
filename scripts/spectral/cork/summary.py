"""Summaries of CORK k-tables (``.nc``) for ``python -m scripts.spectral``.

- ``inspect(path)``: bands, g-points, the (T, p, VMR) grids and the source.
- ``compare(a, b)``: the largest relative k difference per band, for two
  tables on the same bands and grids.
"""
from __future__ import annotations

import numpy as np
from scipy.io import netcdf_file


def _read(path: str) -> dict:
    with netcdf_file(path, "r", mmap=False) as nc:
        out = {k: np.array(v[:]) for k, v in nc.variables.items()}
        out["_dims"] = dict(nc.dimensions)
        out["_attrs"] = {k: (v.decode() if isinstance(v, bytes) else v)
                         for k, v in nc._attributes.items()}
    return out


def _grid(label: str, x, unit: str) -> str:
    x = np.asarray(x, float)
    return f"{label}: {x.size} ({x.min():g}-{x.max():g} {unit})"


def inspect(path: str) -> str:
    t = _read(path)
    dims, attrs = t["_dims"], t["_attrs"]
    lim = t["band_wavenumber_limits"]
    kind = "sw" if "solar_source_per_gpoint" in t else "lw"
    lines = [path,
             f"CORK {kind} table; source: {attrs.get('source', '?')}",
             f"bands: {dims['band']}; g-points: {dims['gpoint']}; "
             f"k_coefficients {tuple(t['k_coefficients'].shape)}",
             _grid("temperature", t["temperature_grid"], "K"),
             _grid("pressure", np.exp(t["pressure_grid_log"]), "Pa")]
    for name in ("h2o_vmr_grid", "co2_vmr_grid"):
        if name in t:
            lines.append(_grid(name.replace("_grid", ""), t[name], "mol/mol"))
    extras = [n for n in ("continuum_kappa", "planck_fraction", "solar_source_per_gpoint",
                          "rayleigh_coefficient") if n in t]
    lines.append("also: " + (", ".join(extras) or "-"))
    lines.append(f"{'band':>4} {'cm-1':>15}")
    for i, (lo, hi) in enumerate(lim, 1):
        lines.append(f"{i:4d} {lo:7.1f}-{hi:<7.1f}")
    return "\n".join(lines)


def compare(a: str, b: str) -> str:
    ta, tb = _read(a), _read(b)
    out = [f"A: {a}", f"B: {b}"]
    for name in ("band_wavenumber_limits", "temperature_grid", "pressure_grid_log",
                 "h2o_vmr_grid", "co2_vmr_grid"):
        xa, xb = ta.get(name), tb.get(name)
        if (xa is None) != (xb is None) or (xa is not None and (
                xa.shape != xb.shape or not np.allclose(xa, xb, rtol=1e-6))):
            out.append(f"{name} differs: per-band comparison skipped")
            return "\n".join(out)
    ka = ta["k_coefficients"].astype(float)
    kb = tb["k_coefficients"].astype(float)
    if ka.shape != kb.shape:
        out.append(f"k_coefficients shapes differ ({ka.shape} vs {kb.shape}): "
                   "per-band comparison skipped")
        return "\n".join(out)
    out.append(f"{'band':>4} {'cm-1':>15}  max |k_B / k_A - 1| (where k_A > 0)")
    for i, (lo, hi) in enumerate(ta["band_wavenumber_limits"]):
        x, y = ka[:, i], kb[:, i]
        pos = x > 0.0
        rel = np.abs(y[pos] / x[pos] - 1.0).max() if pos.any() else 0.0
        out.append(f"{i + 1:4d} {lo:7.1f}-{hi:<7.1f}  {rel:.3e}")
    return "\n".join(out)
