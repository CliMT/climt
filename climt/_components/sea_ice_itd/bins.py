"""Thickness bins equally spaced in s = asinh(h / h0)."""
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class ThicknessBins:
    """Bin edges ``h0 * sinh(k * ds)``, k = 0..N (m)."""

    edges: np.ndarray
    h0: float
    ds: float

    @property
    def n(self):
        return self.edges.shape[0] - 1

    @property
    def widths(self):
        return np.diff(self.edges)

    @property
    def centres(self):
        return 0.5 * (self.edges[:-1] + self.edges[1:])

    def s(self, h):
        return np.arcsinh(np.asarray(h) / self.h0)

    def ds_dh(self, h):
        h = np.asarray(h)
        return 1.0 / np.sqrt(h**2 + self.h0**2)


def sinh_bins(n_bins=26, h0=0.04, ds=0.25):
    """Return ``ThicknessBins`` with edges ``h0 * sinh(k * ds)``, k = 0..n_bins."""
    edges = h0 * np.sinh(np.arange(n_bins + 1) * ds)
    return ThicknessBins(edges=edges, h0=float(h0), ds=float(ds))
