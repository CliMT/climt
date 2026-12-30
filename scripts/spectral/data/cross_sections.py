"""Absorption cross-sections of a gas from HITRAN-format ``.xsc`` files (cm^2 per
molecule), such as the ozone and oxygen files SOCRATES ships."""
from __future__ import annotations

import re

import numpy as np

from .kappa import MOLAR_MASS_G

AVOGADRO = 6.02214076e23


def read_xsc(path):
    """[(nu0, nu1, T, sigma cm^2/molecule on a uniform grid)] of a HITRAN-format file."""
    out = []
    for line in open(path):
        if re.match(r"^ *\d\.\d+E", line):
            out[-1][4].extend(float(x) for x in line.split())
        else:
            h = line[20:]
            out.append([float(h[:10]), float(h[10:20]), int(h[20:27]), float(h[27:34]), []])
    return [(a, b, T, np.array(v[:n])) for a, b, n, T, v in out]


class CrossSection:
    """sigma(nu, T) from the .xsc blocks: linear in T within each spectral range.

    One-point blocks (the visible and the far UV of the ozone file: one cell
    each) are joined into one spectrum per temperature, those at 293-298 K as
    one; where only one temperature reaches, it is used alone."""

    def __init__(self, path):
        ranges, cells = {}, {}
        for a, b, T, s in read_xsc(path):
            if s.size == 1:
                part = "visible" if b < 35000.0 else "UV"
                cells.setdefault((part, 295.0 if T > 290.0 else T), []).append((0.5 * (a + b), s[0]))
            else:
                ranges.setdefault((a, b), []).append((T, np.linspace(a, b, s.size), s))
        for part in ("visible", "UV"):
            blocks = [(T, *np.array(sorted(v)).T) for (pt, T), v in cells.items() if pt == part]
            if blocks:
                ranges[(min(b[1][0] for b in blocks), max(b[1][-1] for b in blocks))] = blocks
        self.ranges = ranges

    def __call__(self, nu, T):
        out = np.zeros(nu.size)
        filled = np.zeros(nu.size, bool)
        for (a, b), blocks in sorted(self.ranges.items()):
            m = (nu >= a) & (nu <= b) & ~filled
            blocks = sorted(blocks, key=lambda x: x[0])
            Ts = np.array([bl[0] for bl in blocks])
            vals = np.array([np.interp(nu[m], x, s, left=np.nan, right=np.nan) for _, x, s in blocks])
            have = np.isfinite(vals)
            nearest = np.take_along_axis(
                vals, np.where(have, np.abs(Ts - T)[:, None], np.inf).argmin(0)[None], 0)[0]
            if len(Ts) == 1:
                out[m] = nearest
            else:
                i = int(np.clip(np.searchsorted(Ts, T) - 1, 0, len(Ts) - 2))
                f = np.clip((T - Ts[i]) / (Ts[i + 1] - Ts[i]), 0.0, 1.0)
                mix = (1 - f) * vals[i] + f * vals[i + 1]
                out[m] = np.where(np.isfinite(mix), mix, nearest)
            filled |= m
        return np.maximum(np.nan_to_num(out), 0.0)


def per_kg(gas):
    """cm^2 per molecule -> m^2 per kg of ``gas``."""
    return AVOGADRO / (MOLAR_MASS_G[gas] * 1e-3) * 1e-4
