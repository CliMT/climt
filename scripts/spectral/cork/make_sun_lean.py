"""Write ``climt/_data/cork/stellar_spectra/sun_lean.npz`` from SOCRATES's
``data/solar/lean_12``: the Lean solar spectrum recommended by SPARC/SOLARIS 2013,
mean of 2000-2011, at its own 3780 points (0.12-100 um), as irradiance per
wavenumber. ``sun.npz`` is an approximation to it with 26 points.

    PYTHONPATH=$PWD SOCRATES_SRC=<SOCRATES tree> python -m scripts.spectral.cork.make_sun_lean
"""
import numpy as np

from ..data.sources import read_solar_spectrum
from ..socrates.recipe import resolve_path

OUT = "climt/_data/cork/stellar_spectra/sun_lean.npz"


def main():
    sun = read_solar_spectrum(resolve_path("socrates:solar/lean_12"))
    lam = np.asarray(sun.wavelength_m)
    wavenumber = (0.01 / lam)[::-1]                                     # cm^-1
    irradiance = (np.asarray(sun.irradiance_per_m) * lam ** 2 * 100.0)[::-1]   # W m^-2 / cm^-1
    total = float(np.trapezoid(irradiance, wavenumber))
    np.savez_compressed(
        OUT, wavenumber=wavenumber, irradiance=irradiance, total_irradiance=total,
        source="Lean solar spectrum (SPARC/SOLARIS 2013), mean of 2000-2011; "
               "SOCRATES 25.11 data/solar/lean_12 (BSD licence)")
    print(f"wrote {OUT}: {wavenumber.size} points, {total:.2f} W m^-2")


if __name__ == "__main__":
    main()
