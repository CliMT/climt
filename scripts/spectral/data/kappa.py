"""Mass absorption coefficient on a (T, p[, X_H2O[, X_CO2]], ν) grid, for CORK.

CORK fits its k-distributions to κ sampled on a uniform wavenumber grid at
every node of its (T, p[, X_H2O[, X_CO2]]) grid. ``kappa_grid`` computes it
with the line-by-line engine SOCRATES uses (``lines.load_lines`` ->
``lines.adjust_lines`` -> ``lbl.absorption``) and the MT_CKD H2O continuum
(``continua.mtckd_*``)::

    κ = Σ_g q_g · k_g(T, p, f_g)  +  q_H2O · k_MT_CKD(T, p, x_H2O)

- k_g is the line absorption of absorber g per kg of g: Voigt lines (or Voigt
  times the CO₂ χ factor), cut at the gas's cut-off, self-broadened by the
  fraction f_g = the gas's own VMR (its ``composition`` value, or the node
  value on the H2O or CO2 axis) and foreign-broadened with the HITRAN air
  widths by the rest, whatever the background gas. Negative round-off is set
  to 0, as the old sampler did.
- k_MT_CKD, per kg of H2O, is the self continuum at the H2O density plus the
  foreign continuum at the foreign-gas number density (1 − x_H2O)·p/(k_B T).
- q_g = x_g M_g / M_mix is g's mass fraction in the gas, at that node. M_mix
  is the VMR-weighted molar mass of the absorbers plus the background gas,
  which fills the rest (with no background gas, of the absorbers alone).
  Where the axes push the absorbers' VMRs past 1 in sum (Earth's grids put
  X_H2O = 1 beside X_CO2 up to 1e-2), the node has no background and its
  VMRs weight only in ratio: q_g = x_g M_g / Σ x M, so the mass fractions
  still sum to 1. (The old sampler let the background go negative there.)
  The broadening and MT_CKD use the VMRs as given. ``composition`` alone
  must sum to at most 1.

So κ is in m² per kg of the total gas, the units ``compute_ck_optical_depth``
multiplies by the column mass, and has the shape and units of the sampler it
replaces (``scripts/spectral/cork/kappa_sampling.py``, deleted in plan Task 8).

Line lists are loaded once per gas per call, over the grid widened by the
gas's cut-off (from 0 cm-1 at the lowest), from HITRANonline through the
cache of ``hitran.fetch_lines`` (all isotopologues unless the settings say
otherwise).
"""
from __future__ import annotations

import time
from typing import NamedTuple

import numpy as np

from climt._core.constants import CLIMT_CONSTANTS

from . import continua, lbl
from . import lines as lines_mod


#: Widest distance (cm-1) between the wavenumbers at which the wing of a line is
#: computed; ``lbl.absorption`` interpolates between them. Its own default is every
#: 20th point, made for SOCRATES's finer grids. At the recipes' 0.1 cm-1 that is
#: 2 cm-1, wider than the 0.5 cm-1 core it sums exactly, and the absorption between
#: lines came out too high (climt issue 299). ``climt.lbl`` has the same value.
WING_SPACING = 0.2


def wing_step(dnu: float) -> int:
    """``lbl.absorption``'s ``coarse_factor`` on a grid of spacing ``dnu`` (cm-1):
    at most 20 points, and at most ``WING_SPACING``."""
    return min(20, max(1, int(WING_SPACING / dnu + 1e-6)))


class LineSettings(NamedTuple):
    """How one absorber's lines are computed."""
    cutoff_cm1: float                 # lines are cut this far from their centre
    chi_factor: str | None = None     # None (Voigt) or "co2_perrin_hartmann_1989"
    subtract_cutoff: bool = False     # remove each line's value at the cut-off
    isotopologues: object = "all"     # "all" or a list of HITRAN local numbers
    sha256: str | None = None         # pinned sha256 of the fetched line file


# g mol-1. CH4's is the runtime's. The others in the first seven are the values
# CORK's sampler and CIA conversion have always used; the rest are SOCRATES's
# (socrates/recipe.py MOLAR_WEIGHT).
MOLAR_MASS_G = {
    "H2O": 18.015, "CO2": 44.01, "O3": 47.998, "CH4": CLIMT_CONSTANTS["molar_mass_of_methane"][0], "NH3": 17.031,
    "N2": 28.014, "air": 28.97,
    "N2O": 44.0128, "CO": 28.0106, "O2": 31.9988, "NO": 30.0061, "SO2": 64.0628,
    "NO2": 46.0055, "HNO3": 63.0129, "H2": 2.01588, "OCS": 60.0751,
}


def _uniform(nu_grid) -> tuple[float, float, int]:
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


def _molar_mass(gas: str) -> float:
    if gas not in MOLAR_MASS_G:
        raise ValueError(f"no molar mass for {gas!r}; known: {', '.join(MOLAR_MASS_G)}")
    return MOLAR_MASS_G[gas]


def mass_fractions(vmr: dict, background_gas: str | None) -> dict:
    """{gas: x_g M_g / M_mix} for the absorbers ``vmr``, with the background
    gas filling the rest. With no background gas, or VMRs summing past 1, the
    absorbers alone make the gas and their VMRs weight only in ratio."""
    total = sum(vmr.values())
    vm = {g: v * _molar_mass(g) for g, v in vmr.items()}
    m = sum(vm.values())
    if background_gas is None or total > 1.0:
        if not total > 0:
            raise ValueError("with no background gas the absorbers' VMRs must sum to > 0")
        m_mix = m
    else:
        m_mix = m + (1.0 - total) * _molar_mass(background_gas)
    return {g: x / m_mix for g, x in vm.items()}


def load_line_list(gas: str, s: LineSettings, nu_min: float, nu_max: float):
    """The lines of ``gas`` that reach into [nu_min, nu_max]."""
    return lines_mod.load_lines(
        gas, max(0.0, nu_min - s.cutoff_cm1), nu_max + s.cutoff_cm1, "hitran",
        isotopologues=s.isotopologues, sha256=s.sha256)


def line_k(line_list, s: LineSettings, nu0: float, dnu: float, n: int,
           T: float, p: float, f: float) -> np.ndarray:
    """Line absorption at nu0 + i dnu, m2 per kg of the gas, self-broadened by
    its VMR ``f``. Zero for a gas with no lines."""
    if line_list.nu.size == 0:
        return np.zeros(n)
    k = lbl.absorption(nu0, dnu, n, lines_mod.adjust_lines(line_list, T, p, f),
                       s.cutoff_cm1, chi_factor=s.chi_factor,
                       subtract_cutoff=s.subtract_cutoff, T=T, coarse_factor=wing_step(dnu))
    return np.maximum(k, 0.0, out=k)


def mtckd_k(k_self, k_foreign, T: float, p: float, x: float) -> np.ndarray:
    """MT_CKD H2O continuum, m2 per kg of H2O, at the H2O VMR ``x``, from
    ``continua.mtckd_self_k`` at T and ``continua.mtckd_foreign_k`` at (p, T)."""
    rho = x * p / (continua.K_BOLTZ * T) * continua.M_H2O * 1e-3 / continua.N_A
    k = k_self * rho + k_foreign * (1.0 - x)
    return np.maximum(k, 0.0, out=k)


def kappa_grid(*, composition: dict[str, float], background_gas: str | None,
               T_grid: np.ndarray, p_grid: np.ndarray, nu_grid: np.ndarray,
               lines: dict[str, LineSettings], h2o_vmr_grid: np.ndarray | None = None,
               co2_vmr_grid: np.ndarray | None = None, mtckd: bool = True,
               decouple_continuum: bool = False, dtype=np.float64):
    """κ(T, p[, X_H2O][, X_CO2], ν) in m² per kg of the total gas.

    Args:
        composition: {gas: VMR} of the absorbers at fixed VMR. H2O and CO2
            given by an axis do not appear here.
        background_gas: the gas filling the rest ("air", "N2", ...), or None.
        T_grid (K), p_grid (Pa): the (T, p) nodes.
        nu_grid: uniform wavenumbers, cm-1.
        lines: {gas: LineSettings} for every absorber, and only those.
        h2o_vmr_grid: H2O VMR nodes; adds an axis after p.
        co2_vmr_grid: CO2 VMR nodes; adds an axis after the H2O one (needs
            h2o_vmr_grid).
        mtckd: add the MT_CKD H2O continuum (when H2O is an absorber).
        decouple_continuum: return ``(kappa_lines, kappa_continuum)``: the
            lines (CIA is the caller's) and, apart, the MT_CKD continuum,
            which has no CO2 axis: it is evaluated with the CO2 axis absent
            from the mixture. Needs h2o_vmr_grid and mtckd. Without a CO2
            axis, kappa_lines + kappa_continuum is the coupled κ.
        dtype: of the returned arrays (float32 halves the memory of a large
            grid; each node is still computed in float64).

    Returns:
        (nT, nP[, nX[, nC]], nNu) ``dtype``, or the two arrays above.
    """
    T_grid = np.asarray(T_grid, dtype=float)
    p_grid = np.asarray(p_grid, dtype=float)
    nu = np.asarray(nu_grid, dtype=float)
    nu0, dnu, n = _uniform(nu)
    if co2_vmr_grid is not None and h2o_vmr_grid is None:
        raise ValueError("co2_vmr_grid requires h2o_vmr_grid (the CO2 axis follows the "
                         "H2O axis)")
    if decouple_continuum and (h2o_vmr_grid is None or not mtckd):
        raise ValueError("decouple_continuum needs h2o_vmr_grid and mtckd=True")
    comp = {str(g): float(v) for g, v in composition.items()}
    if sum(comp.values()) > 1.0 + 1e-12:
        raise ValueError(f"composition VMRs sum to {sum(comp.values()):g} > 1")
    for gas, grid in (("H2O", h2o_vmr_grid), ("CO2", co2_vmr_grid)):
        if grid is not None and gas in comp:
            raise ValueError(f"{gas} is in composition and has a VMR axis "
                             f"({gas.lower()}_vmr_grid); give it in one place")
    absorbers = list(comp) + (["H2O"] if h2o_vmr_grid is not None else []) \
        + (["CO2"] if co2_vmr_grid is not None else [])
    for g in absorbers:
        if g not in lines:
            raise ValueError(f"absorber {g} has no line settings (lines[{g!r}])")
        _molar_mass(g)
    for g in lines:
        if g not in absorbers:
            raise ValueError(f"lines[{g!r}]: {g} is not an absorber (composition, "
                             "h2o_vmr_grid, co2_vmr_grid)")
    if background_gas is not None:
        _molar_mass(background_gas)

    xs = None if h2o_vmr_grid is None else np.asarray(h2o_vmr_grid, dtype=float)
    cs = None if co2_vmr_grid is None else np.asarray(co2_vmr_grid, dtype=float)
    nT, nP = T_grid.size, p_grid.size
    nX = 1 if xs is None else xs.size
    nC = 1 if cs is None else cs.size

    # Each absorber's own VMR values (its self-broadening fractions) and, per
    # (X, C) node, which of them applies.
    own = {}
    for g in absorbers:
        if g == "H2O" and xs is not None:
            own[g] = (xs, lambda iX, iC: iX)
        elif g == "CO2" and cs is not None:
            own[g] = (cs, lambda iX, iC: iC)
        else:
            own[g] = (np.array([comp[g]]), lambda iX, iC: 0)

    def node_vmr(iX, iC, with_co2_axis=True):
        v = dict(comp)
        if xs is not None:
            v["H2O"] = float(xs[iX])
        if cs is not None and with_co2_axis:
            v["CO2"] = float(cs[iC])
        return v

    # Mass fractions q[g][iX, iC]; the decoupled continuum's without the CO2 axis.
    q = {g: np.empty((nX, nC)) for g in absorbers}
    q_cont = np.empty(nX)
    for iX in range(nX):
        for iC in range(nC):
            qn = mass_fractions(node_vmr(iX, iC), background_gas)
            for g in absorbers:
                q[g][iX, iC] = qn[g]
        if "H2O" in absorbers:
            q_cont[iX] = mass_fractions(node_vmr(iX, 0, with_co2_axis=False),
                                        background_gas)["H2O"]

    line_lists = {g: load_line_list(g, lines[g], nu0, nu[-1]) for g in absorbers}
    use_mtckd = mtckd and "H2O" in absorbers

    out = np.zeros((nT, nP, nX, nC, n), dtype=dtype)
    cont = np.zeros((nT, nP, nX, n), dtype=dtype) if decouple_continuum else None
    t0 = time.time()
    for iT, T in enumerate(T_grid):
        k_self = continua.mtckd_self_k(nu, T) if use_mtckd else None
        for iP, p in enumerate(p_grid):
            k = {g: [line_k(line_lists[g], lines[g], nu0, dnu, n, T, p, float(f))
                     for f in own[g][0]] for g in absorbers}
            k_c = None
            if use_mtckd:
                k_for = continua.mtckd_foreign_k(nu, p, T)
                k_c = [mtckd_k(k_self, k_for, T, p, f) for f in own["H2O"][0]]
            for iX in range(nX):
                for iC in range(nC):
                    acc = np.zeros(n)           # summed in float64, then stored
                    for g in absorbers:
                        kg = k[g][own[g][1](iX, iC)]
                        if g == "H2O" and k_c is not None and not decouple_continuum:
                            kg = kg + k_c[iX]
                        acc += q[g][iX, iC] * kg
                    out[iT, iP, iX, iC] = acc
            if decouple_continuum:
                for iX in range(nX):
                    cont[iT, iP, iX] = q_cont[iX] * k_c[iX]
        print(f"  kappa: T {iT + 1}/{nT} done, {time.time() - t0:.0f} s", flush=True)

    shape = (nT, nP) + ((nX,) if xs is not None else ()) + ((nC,) if cs is not None else ())
    out = out.reshape(shape + (n,))
    if decouple_continuum:
        return out, cont
    return out
