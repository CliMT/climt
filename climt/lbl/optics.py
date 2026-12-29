"""Optical depth of a column's layers, with the slow part kept between calls."""
import numpy as np
from sympl import get_constant

from . import cia_files, continua
from .absorption import (
    absorption_coefficient, load_gas_lines, molar_mass, uniform_grid, water_continuum)

#: Line absorption per kg is reused while the gas's mole fraction stays this
#: close to the one it was computed at. The fraction enters only through the
#: broadening of the gas's lines by itself. CO2 broadens its own by about 1.4
#: times as much as air, so 0.005 changes a width by 0.2 %. Water's are
#: broadened five times as much, so it is always recomputed.
SAME_BROADENING = 5e-3
SAME_BROADENING_WATER = 0.0


class ColumnOptics:
    """Optical depths of a column of air for a set of gases on one grid.

    Line absorption takes nearly all the time. It is kept, per kg of each gas,
    from the last call, and used again if pressure and temperature are the same
    and the gas's mole fraction is within ``SAME_BROADENING`` of the one it was
    computed at. So doubling CO2 only rescales its optical depth, while a new
    temperature, or for water a new humidity, computes the lines again. The
    water continuum and CIA are computed at every call.

    Args:
        gases: HITRAN molecules, such as ("H2O", "CO2"). Their lines are loaded here.
        nu: wavenumbers, cm-1, evenly spaced and ascending.
        isotopologues: (1,) for each gas's most abundant one, or "all".
        source: "hitran", or the path of a .par file with every gas's lines.
        cia: pairs of ``cia_files.CIA_FILES`` whose collision-induced absorption
            to add, such as ("CO2-CO2",).

    ``stats`` counts how often a gas's line absorption was computed and reused.
    """

    def __init__(self, gases, nu, *, isotopologues=(1,), source="hitran", cia=()):
        self.gases = tuple(dict.fromkeys(g.upper() for g in gases))     # each once
        self.nu = np.asarray(nu, dtype=float)
        uniform_grid(self.nu)
        self.stats = {"line_k_computed": 0, "line_k_reused": 0}
        self._cia = {pair: continua.load_cia(cia_files.cia_path(pair)) for pair in cia}
        self._lines = {g: load_gas_lines(g, self.nu, isotopologues=isotopologues, source=source)
                       for g in self.gases}
        self._kept = {}

    def _line_k(self, gas, p, T, vmr):
        """Line absorption per kg of ``gas``, (layers, wavenumbers)."""
        tolerance = SAME_BROADENING_WATER if gas == "H2O" else SAME_BROADENING
        if gas in self._kept:
            p0, T0, vmr0, k = self._kept[gas]
            if (np.array_equal(p, p0) and np.array_equal(T, T0)
                    and np.all(np.abs(vmr - vmr0) <= tolerance)):
                self.stats["line_k_reused"] += 1
                return k
            del self._kept[gas], k      # before the new one is made: they are large
        k = np.empty((p.size, self.nu.size))
        for i in range(p.size):
            k[i] = absorption_coefficient(gas, self.nu, p[i], T[i], vmr[i], continuum=False,
                                          lines=self._lines[gas])
        self._kept[gas] = (p.copy(), T.copy(), vmr.copy(), k)
        self.stats["line_k_computed"] += 1
        return k

    def optical_depth(self, p_layer, T_layer, dp, vmr, g, *, molar_mass_dry_air=None):
        """Vertical optical depth of each layer, (layers, wavenumbers).

        Args:
            p_layer, T_layer: pressure (Pa) and temperature (K) of the layers.
            dp: pressure thickness of the layers, Pa, positive.
            vmr: {gas: mole fraction in air, per layer}, for every gas and for
                both members of each CIA pair.
            g: gravitational acceleration, m s-2.
            molar_mass_dry_air: kg mol-1; by default the loaded planet's.
        """
        if molar_mass_dry_air is None:
            molar_mass_dry_air = get_constant("molar_mass_of_dry_air", "kg/mol")
        p = np.asarray(p_layer, dtype=float)
        T = np.asarray(T_layer, dtype=float)
        pairs = {pair: pair.split("-") for pair in self._cia}
        needed = {*self.gases, *(gas for pair in pairs.values() for gas in pair)}
        missing = sorted(needed - set(vmr))
        if missing:
            raise ValueError(f"no mole fraction given for {', '.join(missing)}")
        x = {gas: np.broadcast_to(np.asarray(vmr[gas], dtype=float), p.shape) for gas in needed}

        water = x["H2O"] if "H2O" in x else np.zeros(p.size)
        mass_air = (1.0 - water) * molar_mass_dry_air + water * molar_mass("H2O")
        moles = np.asarray(dp, dtype=float) / g / mass_air      # of air, mol m-2
        density = p / (continua.K_BOLTZ * continua.N_A * T)     # of air, mol m-3

        tau = np.zeros((p.size, self.nu.size))
        for gas in self.gases:
            k = self._line_k(gas, p, T, x[gas])
            column = x[gas] * molar_mass(gas) * moles
            for i in range(p.size):
                tau[i] += k[i] * column[i]
        if "H2O" in self.gases:
            column = water * molar_mass("H2O") * moles
            for i in range(p.size):
                tau[i] += column[i] * water_continuum(
                    continua.mtckd_self_k(self.nu, T[i]),
                    continua.mtckd_foreign_k(self.nu, p[i], T[i]), T[i], p[i], water[i])
        for pair, (a, b) in pairs.items():
            M_a, M_b = molar_mass(a), molar_mass(b)
            for i in range(p.size):
                k = continua.cia_k(self._cia[pair], self.nu, T[i], M_a * 1e3, M_b * 1e3)
                tau[i] += k * x[a][i] * density[i] * M_a * x[b][i] * moles[i] * M_b
        return tau
