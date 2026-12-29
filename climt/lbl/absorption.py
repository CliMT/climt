"""Absorption by one gas on a wavenumber grid, at one pressure and temperature.

``absorption_coefficient`` and ``cross_section`` are the functions to start
from in a notebook. The three pieces they are made of, ``uniform_grid``,
``line_absorption`` and ``water_continuum``, are also the table builder's
(``scripts/spectral/data/kappa.py``).
"""
from typing import NamedTuple

import numpy as np

from . import continua, kernel
from . import lines as lines_mod

#: ``chi_factor`` left to the gas's own setting (None means no chi factor).
GAS_DEFAULT = "gas default"
#: Beyond a line's core its wing is interpolated between points this far apart
#: at most, cm-1. It has to stay well below the half-width of the core, 0.5.
WING_SPACING = 0.2


class GasSettings(NamedTuple):
    """How a gas's absorption is computed unless the caller says otherwise."""
    cutoff: float = 25.0             # cm-1: a line ends this far from its centre
    subtract_cutoff: bool = False    # take off each line's value at the cut-off
    chi_factor: str | None = None    # sub-Lorentzian wings, see kernel.CHI_FACTORS
    mtckd: bool = False              # add the MT_CKD continuum


#: MT_CKD counts what water's lines leave out: everything beyond 25 cm-1, and
#: the value at 25 cm-1 inside it. So those two settings belong together.
GAS_DEFAULTS = {
    "H2O": GasSettings(subtract_cutoff=True, mtckd=True),
    "CO2": GasSettings(cutoff=100.0, chi_factor="co2_perrin_hartmann_1989"),
}


def gas_settings(gas) -> GasSettings:
    return GAS_DEFAULTS.get(gas.upper(), GasSettings())


def molar_mass(gas) -> float:
    """Molar mass (kg mol-1) of the gas's main isotopologue, from hapi. It is the
    mass that "per kg of the gas" means in ``absorption_coefficient``."""
    name = gas.upper()
    if name not in lines_mod.HITRAN_MOLECULE_ID:
        raise ValueError(f"unknown HITRAN molecule {gas!r}")
    return lines_mod.import_hapi().molecularMass(lines_mod.HITRAN_MOLECULE_ID[name], 1) * 1e-3


def uniform_grid(nu_grid) -> tuple[float, float, int]:
    """(first point, spacing, number of points) of a uniform ascending grid."""
    nu = np.asarray(nu_grid, dtype=float)
    if nu.ndim != 1 or nu.size == 0:
        raise ValueError("nu_grid must be a non-empty 1-D array")
    n = nu.size
    if n == 1:
        return float(nu[0]), 1.0, 1
    dnu = (nu[-1] - nu[0]) / (n - 1)
    if not dnu > 0 or np.max(np.abs(nu - (nu[0] + dnu * np.arange(n)))) > 1e-6 * dnu:
        raise ValueError("nu_grid must be uniform and ascending (nu0 + i * dnu)")
    return float(nu[0]), float(dnu), n


def line_absorption(line_list, nu0, dnu, n, T, p, vmr, *, cutoff,
                    chi_factor=None, subtract_cutoff=False, coarse_factor=20):
    """Absorption by lines at nu0 + i dnu, m2 per kg of the gas, self-broadened
    by its mole fraction ``vmr``. Zero for a gas with no lines. Line wings are
    interpolated between every ``coarse_factor``-th point."""
    if line_list.nu.size == 0:
        return np.zeros(n)
    k = kernel.absorption(nu0, dnu, n, lines_mod.adjust_lines(line_list, T, p, vmr),
                          cutoff, chi_factor=chi_factor, subtract_cutoff=subtract_cutoff, T=T,
                          coarse_factor=coarse_factor)
    return np.maximum(k, 0.0, out=k)


def water_continuum(k_self, k_foreign, T, p, vmr):
    """MT_CKD continuum, m2 per kg of H2O, at the H2O mole fraction ``vmr``, from
    ``continua.mtckd_self_k`` at T and ``continua.mtckd_foreign_k`` at (p, T)."""
    rho = vmr * p / (continua.K_BOLTZ * T) * continua.M_H2O * 1e-3 / continua.N_A
    k = k_self * rho + k_foreign * (1.0 - vmr)
    return np.maximum(k, 0.0, out=k)


def load_gas_lines(gas, nu, *, cutoff=None, isotopologues=(1,), source="hitran"):
    """The lines of ``gas`` that reach into the grid ``nu``: those within the
    cut-off of it. The first call for a gas and range fetches them. A .par file
    as ``source`` must hold lines of the gas, if not in this range."""
    if cutoff is None:
        cutoff = gas_settings(gas).cutoff
    if isotopologues != "all":
        isotopologues = list(isotopologues)
    lines = lines_mod.load_lines(gas, max(0.0, float(nu[0]) - cutoff), float(nu[-1]) + cutoff,
                                 source, isotopologues=isotopologues)
    if source == "hitran":
        return lines
    if lines.nu.size == 0 and lines_mod.load_lines(gas, 0.0, np.inf, source).nu.size == 0:
        raise ValueError(f"no lines of {gas} in {source}")
    if isotopologues == "all":
        return lines
    wanted = np.isin(lines.iso_id, isotopologues)
    return lines_mod.LineList(*(a[wanted] for a in lines))


def _per_kg_of_main(lines):
    """``lines`` with intensities scaled so that ``lines.adjust_lines``, which
    divides each by its own isotopologue's mass, gives absorption per kg of a
    gas that weighs what its main isotopologue does."""
    if np.all(lines.iso_id == 1):
        return lines
    mass = lines_mod.import_hapi().molecularMass
    pairs, index = lines_mod.isotopologue_table(lines)
    ratio = np.array([mass(int(m), int(i)) / mass(int(m), 1) for m, i in pairs])
    return lines._replace(S296=lines.S296 * ratio[index])


def absorption_coefficient(gas, nu, p, T, vmr, *, isotopologues=(1,), cutoff=None,
                           chi_factor=GAS_DEFAULT, continuum=True, source="hitran",
                           lines=None):
    """Absorption coefficient of ``gas``, m2 per kg of the gas.

    At low pressure it can be off by 5 % in the gaps between lines, since the
    wings of lines are interpolated.

    Args:
        gas: a HITRAN molecule, such as "H2O" or "CO2".
        nu: wavenumbers, cm-1, evenly spaced and ascending.
        p, T: pressure (Pa) and temperature (K).
        vmr: mole fraction of the gas. It sets how much the gas's molecules
            broaden their own lines, and water's self continuum; the rest of the
            broadening is by air. k is per kg of the gas whatever its amount.
        isotopologues: HITRAN numbers, (1,) for the most abundant only, or "all".
        cutoff: distance from its centre at which a line ends, cm-1. Default
            25, and 100 for CO2.
        chi_factor: None for Voigt lines. By default CO2's far wings are weakened
            as measured (Perrin and Hartmann 1989) and other gases have Voigt lines.
        continuum: add MT_CKD 4.3 for H2O. It assumes the default cut-off.
        source: "hitran", or the path of a HITRAN .par file with lines of the gas.
        lines: a list from ``load_gas_lines``, to use instead of loading one.
    """
    settings = gas_settings(gas)
    nu = np.asarray(nu, dtype=float)
    nu0, dnu, n = uniform_grid(nu)
    if cutoff is None:
        cutoff = settings.cutoff
    if chi_factor == GAS_DEFAULT:
        chi_factor = settings.chi_factor
    if lines is None:
        lines = load_gas_lines(gas, nu, cutoff=cutoff, isotopologues=isotopologues,
                               source=source)
    k = line_absorption(_per_kg_of_main(lines), nu0, dnu, n, T, p, vmr, cutoff=cutoff,
                        chi_factor=chi_factor, subtract_cutoff=settings.subtract_cutoff,
                        coarse_factor=min(20, max(1, int(WING_SPACING / dnu + 1e-6))))
    if continuum and settings.mtckd:
        k += water_continuum(continua.mtckd_self_k(nu, T), continua.mtckd_foreign_k(nu, p, T),
                             T, p, vmr)
    return k


def cross_section(gas, nu, p, T, vmr, **kwargs):
    """Absorption cross-section, cm2 per molecule. Arguments as
    ``absorption_coefficient``."""
    return (absorption_coefficient(gas, nu, p, T, vmr, **kwargs)
            * molar_mass(gas) / lines_mod.N_AVOGADRO * 1e4)
