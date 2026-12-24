"""Atmospheric columns the optimizer judges tables on, and their gas states.

A profile file is an ``.npz`` holding one column of a climt state: each
quantity under its climt name, in the units of ``QUANTITIES``, in either
vertical order; plus ``gravity`` (m s-2), ``heat_capacity`` (J kg-1 K-1) and
``dry_air_molar_mass`` (g mol-1), which turns specific humidity into a volume
mixing ratio. ``save_profile`` writes one from a climt state.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from ..data.kappa import MOLAR_MASS_G

# climt's state name of each gas amount.
GAS_STATE_NAME = {
    "H2O": "specific_humidity",
    "CO2": "mole_fraction_of_carbon_dioxide_in_air",
    "O3": "mole_fraction_of_ozone_in_air",
    "CH4": "mole_fraction_of_methane_in_air",
    "N2O": "mole_fraction_of_nitrous_oxide_in_air",
    "O2": "mole_fraction_of_oxygen_in_air",
    "N2": "mole_fraction_of_nitrogen_in_air",
    "H2": "mole_fraction_of_hydrogen_in_air",
}
ZENITH = "zenith_angle"
ALBEDO = "surface_albedo_for_direct_shortwave"
REQUIRED = {"air_pressure": "Pa", "air_pressure_on_interface_levels": "Pa",
            "air_temperature": "degK", "surface_temperature": "degK"}
OPTIONAL = {**{n: "dimensionless" for n in GAS_STATE_NAME.values()},
            "specific_humidity": "kg/kg", ZENITH: "radians", ALBEDO: "dimensionless"}
QUANTITIES = {**REQUIRED, **OPTIONAL}
PARAMETERS = ("gravity", "heat_capacity", "dry_air_molar_mass")


@dataclass
class Profile:
    """One column, top of the atmosphere first."""
    name: str
    p_mid: np.ndarray               # Pa
    p_int: np.ndarray               # Pa, one more than p_mid
    T_mid: np.ndarray               # K
    T_surface: float                # K
    vmr: dict[str, np.ndarray]      # {gas: volume mixing ratio of each layer}
    gravity: float                  # m s-2
    heat_capacity: float            # J kg-1 K-1
    zenith_angle: float | None      # radians
    surface_albedo: float | None


def save_profile(path, state, gravity, heat_capacity, *, dry_air_molar_mass=28.97) -> None:
    """Write a one-column climt ``state`` as a profile file, converted to the
    units of ``QUANTITIES``. Gases, zenith angle and albedo are written if the
    state has them."""
    out = {}
    for name, units in QUANTITIES.items():
        if name in state:
            out[name] = np.asarray(state[name].to_units(units).values, dtype=float).ravel()
        elif name in REQUIRED:
            raise ValueError(f"the state has no {name}")
    _check_sizes(out, "the state")
    with open(path, "wb") as f:     # given a name, numpy would add a missing ".npz"
        np.savez(f, **out, gravity=float(gravity), heat_capacity=float(heat_capacity),
                 dry_air_molar_mass=float(dry_air_molar_mass))


def _check_sizes(data: dict, where: str) -> None:
    n = data["air_pressure"].size
    for name, v in data.items():
        if name == "air_pressure_on_interface_levels":
            sizes = (n + 1,)
        elif name in ("air_pressure", "air_temperature"):
            sizes = (n,)
        elif name in ("surface_temperature", ZENITH, ALBEDO):
            sizes = (1,)
        else:
            sizes = (1, n)          # a gas amount may be one number for the column
        if v.size not in sizes:
            raise ValueError(f"{where}: {name} has {v.size} values, expected "
                             f"{' or '.join(map(str, sizes))} (one column of {n} layers)")


def _check_values(data: dict, where: str) -> None:
    for name, v in data.items():
        if not np.all(np.isfinite(v)):
            raise ValueError(f"{where}: {name} has values that are not finite")
        if name in ("air_temperature", "surface_temperature") and np.any(v <= 0):
            raise ValueError(f"{where}: {name} must be above 0 K, got {v.min():g}")
        if name in PARAMETERS and np.any(v <= 0):
            raise ValueError(f"{where}: {name} must be above 0, got {v.min():g}")
        if name.startswith("air_pressure") and np.any(v < 0):
            raise ValueError(f"{where}: {name} must be at or above 0 Pa, got {v.min():g}")
        if name in GAS_STATE_NAME.values() and (np.any(v < 0) or np.any(v > 1)):
            raise ValueError(f"{where}: {name} must lie in 0 to 1, got {v.min():g} to "
                             f"{v.max():g}")


def _state_name(gas: str) -> str:
    if gas not in GAS_STATE_NAME:
        raise ValueError(f"{gas} has no climt state name here (known: "
                         f"{', '.join(GAS_STATE_NAME)})")
    return GAS_STATE_NAME[gas]


def load_profile(path, gases=()) -> Profile:
    """Read a profile file. ``gases``: the gases it must have; a missing one is
    an error naming its climt quantity."""
    path = Path(path)
    with np.load(path) as f:
        data = {k: np.asarray(f[k], dtype=float).ravel() for k in f.files}
    needed = [*REQUIRED, *PARAMETERS, *(_state_name(g) for g in gases)]
    missing = [k for k in needed if k not in data]
    if missing:
        raise ValueError(f"profile {path} has no {', '.join(missing)}")
    data = {k: v for k, v in data.items() if k in QUANTITIES or k in PARAMETERS}
    _check_values(data, f"profile {path}")
    par = {k: float(data.pop(k).item()) for k in PARAMETERS}
    _check_sizes(data, f"profile {path}")

    n = data["air_pressure"].size
    p_int = data["air_pressure_on_interface_levels"]
    down = slice(None) if p_int[-1] > p_int[0] else slice(None, None, -1)
    p_mid, p_int = data["air_pressure"][down], p_int[down]
    if not (np.all(np.diff(p_int) > 0) and np.all(p_int[:-1] <= p_mid)
            and np.all(p_mid <= p_int[1:])):
        raise ValueError(f"profile {path}: each air_pressure must lie between its two "
                         "air_pressure_on_interface_levels, both in the same order")
    vmr = {}
    for gas, name in GAS_STATE_NAME.items():
        if name in data:
            x = np.broadcast_to(data[name], n)[down].copy()
            if gas == "H2O":        # specific humidity to volume mixing ratio
                x = x / (x + (1.0 - x) * MOLAR_MASS_G[gas] / par["dry_air_molar_mass"])
            vmr[gas] = x

    def scalar(name):
        return float(data[name].item()) if name in data else None

    return Profile(name=path.stem, p_mid=p_mid, p_int=p_int, T_mid=data["air_temperature"][down],
                   T_surface=scalar("surface_temperature"), vmr=vmr, gravity=par["gravity"],
                   heat_capacity=par["heat_capacity"], zenith_angle=scalar(ZENITH),
                   surface_albedo=scalar(ALBEDO))


def gas_states(settings) -> dict[str, dict[str, float]]:
    """{label: {gas: multiplier of the profile's amount}}: the profile as it is
    ("base"), then one state per gas and multiplier."""
    out = {"base": {}}
    for gas, multipliers in settings.perturbations.items():
        for m in multipliers:
            out[f"no {gas}" if m == 0 else f"{m:g} x {gas}"] = {gas: m}
    return out


def state_names(settings) -> list[str]:
    """Every state a layout is judged in: the ``gas_states``, the base one first,
    then the base state under each of the settings' clouds."""
    return [*gas_states(settings), *(cloud.name for cloud in settings.clouds)]
