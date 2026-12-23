"""Overcast clouds: what they absorb, and where they lie in a column.

A cloud adds the optical depth k * path to each layer it covers: k the mass
absorption coefficient of its spectrum (m2 kg-1), path the condensate of the
layer (kg m-2). Line-by-line has k at each wavenumber. Correlated-k has the
band's mean k at every g-point, as CORK does at runtime; the mean is the one of
CORK's cloud optics tables (``band_average``).

A spectrum file is an ``.npz`` with ``wavenumber_cm1``, ascending, and
``mass_absorption_coefficient_m2_kg1``, linear in between.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ...cork_cloud_optics.build_table import band_average


@dataclass(frozen=True)
class Spectrum:
    wavenumber: np.ndarray      # cm-1, ascending
    absorption: np.ndarray      # m2 kg-1

    def at(self, nu) -> np.ndarray:
        return np.interp(nu, self.wavenumber, self.absorption)


def load_spectrum(path) -> Spectrum:
    names = ("wavenumber_cm1", "mass_absorption_coefficient_m2_kg1")
    with np.load(path) as f:
        missing = [n for n in names if n not in f.files]
        if missing:
            raise ValueError(f"cloud spectrum {path} has no {', '.join(missing)}")
        nu, k = (np.asarray(f[n], dtype=float) for n in names)
    if nu.ndim != 1 or nu.shape != k.shape or nu.size < 2:
        raise ValueError(f"cloud spectrum {path}: give one value of the absorption coefficient "
                         f"per wavenumber, got shapes {k.shape} and {nu.shape}")
    if not (np.all(np.isfinite(nu)) and np.all(np.isfinite(k))):
        raise ValueError(f"cloud spectrum {path} has values that are not finite")
    if not (nu[0] > 0 and np.all(np.diff(nu) > 0)):
        raise ValueError(f"cloud spectrum {path}: wavenumber_cm1 must be positive and ascending")
    if np.any(k < 0):
        raise ValueError(f"cloud spectrum {path}: the absorption coefficient must be 0 or more")
    return Spectrum(nu, k)


def _files(settings) -> list[Path]:
    """The spectrum files of all clouds, each once."""
    return list(dict.fromkeys(x.spectrum for cloud in settings.clouds for x in cloud.layers))


def load_spectra(settings, lo: float, hi: float) -> list[Spectrum]:
    """The spectra of ``settings.clouds``, each file once. Every one must cover
    ``lo`` to ``hi`` cm-1."""
    out = []
    for path in _files(settings):
        s = load_spectrum(path)
        if s.wavenumber[0] > lo or s.wavenumber[-1] < hi:
            raise ValueError(f"cloud spectrum {path} covers {s.wavenumber[0]:g} to "
                             f"{s.wavenumber[-1]:g} cm-1, but the bands run from {lo:g} to {hi:g}")
        out.append(s)
    return out


def cloud_paths(profile, settings) -> np.ndarray:
    """Condensate of each spectrum in each layer, kg m-2, (cloud, spectrum,
    layer), the spectra in the order of ``load_spectra``. A water path is spread
    by mass over the layers whose mid-pressure lies between its two pressures."""
    files = _files(settings)
    mass = np.diff(profile.p_int) / profile.gravity
    out = np.zeros((len(settings.clouds), len(files), mass.size))
    for c, cloud in enumerate(settings.clouds):
        for x in cloud.layers:
            covered = (profile.p_mid >= x.p_top_Pa) & (profile.p_mid <= x.p_bottom_Pa)
            if not covered.any():
                raise ValueError(f"cloud {cloud.name}, {x.p_top_Pa:g} to {x.p_bottom_Pa:g} Pa, "
                                 f"covers no layer of profile {profile.name}")
            out[c, files.index(x.spectrum), covered] += (
                x.water_path_kg_m2 * mass[covered] / mass[covered].sum())
    return out


class BandAbsorption:
    """Band-mean k of each spectrum, m2 kg-1, computed once per interval of the
    cells of ``edges_cm1``: call it with the first and the end cell."""

    def __init__(self, spectra, edges_cm1):
        self.spectra, self.edges, self.seen = spectra, np.asarray(edges_cm1, dtype=float), {}
        # As the scattering files are read: per unit of mass here, so volume
        # fraction and density are 1. The scattering is not used, but may not be 0.
        self.blocks = [{"volume_fraction": 1.0, "data": np.column_stack([
            0.01 / s.wavenumber, s.absorption, np.ones(s.wavenumber.size),
            np.zeros(s.wavenumber.size)])} for s in spectra]

    def __call__(self, first: int, end: int) -> np.ndarray:
        if (first, end) not in self.seen:
            band = self.edges[None, [first, end]]
            self.seen[first, end] = np.array([
                band_average(b, 1.0, band, "longwave")["absorption"][0] for b in self.blocks])
        return self.seen[first, end]


def band_absorption(settings, edges_cm1) -> BandAbsorption:
    """Of the spectra of the settings' clouds."""
    return BandAbsorption(load_spectra(settings, edges_cm1[0], edges_cm1[-1]), edges_cm1)
