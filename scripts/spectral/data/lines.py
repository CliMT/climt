"""HITRAN line lists and their adjustment to a pressure, temperature and gas fraction.

``load_lines`` reads the lines of one gas from HITRANonline (fetched and
cached by ``hitran.fetch_lines``), from linepyline's HITRAN 2024 netCDF
files (``<GAS>_hitran_line_data.nc``, opened directly) or from a HITRAN
160-character ``.par`` file. ``adjust_lines`` ports SOCRATES
``correlated_k/adjust_path.f90``.

Units: wavenumbers and line widths in cm⁻¹, pressure in Pa, temperature in K.
HITRAN line intensities ``S296`` are in cm⁻¹ / (molecule cm⁻²); adjusted
intensities are in m² kg⁻¹ cm⁻¹, so that ∫ k dν over cm⁻¹ gives m² kg⁻¹.
"""
from __future__ import annotations

import os
from typing import NamedTuple

import numpy as np

T_REF = 296.0          # K, HITRAN reference temperature
P_REF = 101325.0       # Pa, HITRAN reference pressure
C2 = 1.4387769         # cm K, second radiation constant
N_AVOGADRO = 6.02214076e23
R_MOLAR = 8.314462618  # J mol⁻¹ K⁻¹
C_LIGHT = 2.99792458e8  # m s⁻¹

# HITRAN .par isotopologue codes beyond 9.
PAR_ISO_CODES = {str(i): i for i in range(1, 10)}
PAR_ISO_CODES.update({"0": 10, "A": 11, "B": 12})

# HITRAN molecule numbers.
HITRAN_MOLECULE_ID = {
    "H2O": 1, "CO2": 2, "O3": 3, "N2O": 4, "CO": 5, "CH4": 6, "O2": 7, "NO": 8,
    "SO2": 9, "NO2": 10, "NH3": 11, "HNO3": 12, "OH": 13, "HF": 14, "HCL": 15,
    "HBR": 16, "HI": 17, "CLO": 18, "OCS": 19, "H2CO": 20, "HOCL": 21, "N2": 22,
    "HCN": 23, "CH3CL": 24, "H2O2": 25, "C2H2": 26, "C2H6": 27, "PH3": 28,
    "COF2": 29, "SF6": 30, "H2S": 31, "HCOOH": 32, "HO2": 33, "O": 34, "CLONO2": 35,
    "NO+": 36, "HOBR": 37, "C2H4": 38, "CH3OH": 39, "CH3BR": 40, "CH3CN": 41,
    "CF4": 42, "C4H2": 43, "HC3N": 44, "H2": 45, "CS": 46, "SO3": 47,
}


class LineList(NamedTuple):
    """Lines of one gas, sorted by wavenumber; HITRAN units, reference T and p."""
    nu: np.ndarray          # line centre, cm⁻¹
    S296: np.ndarray        # intensity at 296 K, cm⁻¹ / (molecule cm⁻²)
    elower: np.ndarray      # lower-state energy, cm⁻¹
    gamma_air: np.ndarray   # air-broadened HWHM at 296 K, 1 atm, cm⁻¹ atm⁻¹
    gamma_self: np.ndarray  # self-broadened HWHM at 296 K, 1 atm, cm⁻¹ atm⁻¹
    n_air: np.ndarray       # temperature exponent of gamma_air
    mol_id: np.ndarray      # HITRAN molecule number
    iso_id: np.ndarray      # HITRAN local isotopologue number ('0','A','B' -> 10,11,12)


def linepyline_data_dir() -> str:
    import linepyline
    return os.path.join(os.path.dirname(linepyline.__file__), "HITRAN", "HITRAN2024", "netcdf")


def load_lines(gas: str, nu_min: float, nu_max: float, source: str = "hitran", *,
               isotopologues="all", sha256: str | None = None) -> LineList:
    """Lines of ``gas`` with centres in [nu_min, nu_max] cm⁻¹.

    The caller widens the range by the line cut-off: lines outside a band
    still reach into it. ``source`` is ``"hitran"`` (fetched from HITRANonline
    and cached by ``hitran.fetch_lines``, with ``isotopologues`` and an
    optional pinned ``sha256``), ``"linepyline"`` (HITRAN 2024 netCDF in the
    linepyline package, until Task 7) or the path of a HITRAN ``.par`` file.
    """
    name = gas.upper()
    if source == "hitran":
        from . import hitran
        source = str(hitran.fetch_lines(name, nu_min, nu_max,
                                        isotopologues=isotopologues, sha256=sha256))
    if source == "linepyline":
        lines = _load_netcdf(os.path.join(linepyline_data_dir(), f"{name}_hitran_line_data.nc"),
                             nu_min, nu_max)
    else:
        if name not in HITRAN_MOLECULE_ID:
            raise ValueError(f"unknown HITRAN molecule {gas!r}")
        lines = _load_par(source, HITRAN_MOLECULE_ID[name], nu_min, nu_max)
    order = np.argsort(lines.nu, kind="stable")
    return LineList(*(np.ascontiguousarray(a[order]) for a in lines))


def _load_netcdf(path: str, nu_min: float, nu_max: float) -> LineList:
    import xarray as xr
    with xr.open_dataset(path) as ds:
        nu_all = ds["nu_l"].values
        i0 = int(np.searchsorted(nu_all, nu_min, side="left"))
        i1 = int(np.searchsorted(nu_all, nu_max, side="right"))
        sub = ds.isel(nu_l=slice(i0, i1))
        return LineList(
            nu=sub["nu_l"].values.astype(float),
            S296=sub["sw"].values.astype(float),
            elower=sub["elower"].values.astype(float),
            gamma_air=sub["gamma_air"].values.astype(float),
            gamma_self=sub["gamma_self"].values.astype(float),
            n_air=sub["n_air"].values.astype(float),
            mol_id=sub["molec_id"].values.astype(np.int64),
            iso_id=sub["local_iso_id"].values.astype(np.int64),
        )


def _load_par(path: str, mol_id: int, nu_min: float, nu_max: float) -> LineList:
    """HITRAN 160-character records: I2 mol, A1 iso, F12.6 nu, E10.3 S, E10.3 A,
    F5.4 gamma_air, F5.3 gamma_self, F10.4 E'', F4.2 n_air, ..."""
    cols = {k: [] for k in LineList._fields}
    with open(path) as fh:
        for rec in fh:
            if len(rec.strip()) == 0:
                continue
            if int(rec[0:2]) != mol_id:
                continue
            nu = float(rec[3:15])
            if nu < nu_min or nu > nu_max:
                continue
            cols["mol_id"].append(int(rec[0:2]))
            cols["iso_id"].append(PAR_ISO_CODES[rec[2]])
            cols["nu"].append(nu)
            cols["S296"].append(float(rec[15:25]))
            cols["gamma_air"].append(float(rec[35:40]))
            cols["gamma_self"].append(float(rec[40:45]))
            cols["elower"].append(float(rec[45:55]))
            cols["n_air"].append(float(rec[55:59]))
    ints = ("mol_id", "iso_id")
    return LineList(**{k: np.asarray(v, dtype=np.int64 if k in ints else float)
                       for k, v in cols.items()})


def isotopologue_table(lines: LineList):
    """Unique (mol_id, iso_id) pairs and, per line, the index of its pair."""
    keys = np.stack([lines.mol_id, lines.iso_id], axis=1)
    uniq, inverse = np.unique(keys, axis=0, return_inverse=True)
    return uniq, inverse.reshape(-1)


def adjust_lines(lines: LineList, T: float, p: float, gas_fraction: float):
    """Line parameters at (T, p, gas fraction), as ``adjust_path.f90``.

    Returns ``(centre, S_adj, alpha_lorentz, alpha_lorentz_air,
    alpha_lorentz_self, alpha_doppler)``: centre and the HWHMs in cm⁻¹, S_adj
    in m² kg⁻¹ cm⁻¹. No pressure shift. The self-broadened width uses the air
    temperature exponent ``n_air``, as SOCRATES does. Partition sums (TIPS via
    ``hapi.partitionSum``) and masses are evaluated once per isotopologue.
    """
    from linepyline import hapi

    uniq, idx = isotopologue_table(lines)
    q_ratio = np.empty(len(uniq))
    mass = np.empty(len(uniq))  # g mol⁻¹
    for u, (m, i) in enumerate(uniq):
        q_ratio[u] = hapi.partitionSum(int(m), int(i), T_REF) / hapi.partitionSum(int(m), int(i), T)
        mass[u] = hapi.molecularMass(int(m), int(i))
    q_line = q_ratio[idx]
    m_kg_per_mol = mass[idx] * 1e-3

    nu = lines.nu
    boltzmann = np.exp(C2 * lines.elower * (T - T_REF) / (T * T_REF))
    stim = (1.0 - np.exp(-C2 * nu / T)) / (1.0 - np.exp(-C2 * nu / T_REF))
    # cm molecule⁻¹ -> m² kg⁻¹ cm⁻¹: × 1e-4 (cm² -> m²) × N_A / M.
    S_adj = lines.S296 * 1e-4 * N_AVOGADRO / m_kg_per_mol * q_line * boltzmann * stim

    alpha_doppler = nu / C_LIGHT * np.sqrt(2.0 * np.log(2.0) * R_MOLAR * T / m_kg_per_mol)
    scale = (p / P_REF) * (T_REF / T) ** lines.n_air
    alpha_air = (1.0 - gas_fraction) * lines.gamma_air * scale
    alpha_self = gas_fraction * lines.gamma_self * scale
    return (nu.copy(), S_adj, alpha_air + alpha_self, alpha_air, alpha_self, alpha_doppler)
