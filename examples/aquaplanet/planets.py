"""Planet table and shared physics/state builders for the three-planet aquaplanet suite.

Every planet (Earth, Titan, TRAPPIST-1e) is built from the exact same component
list and order; only the atmospheric profile, spectral files, insolation
geometry, slab liquid properties and initial state differ.
"""
from __future__ import annotations

from dataclasses import dataclass
from datetime import timedelta
import os

import numpy as np
from sympl import (
    TimeDifferencingWrapper,
    UpdateFrequencyWrapper,
    get_constant,
    set_constant,
)

import climt
from climt import (
    CodronOcean,
    CorkLongwaveRadiation,
    CorkShortwaveRadiation,
    CoupledSurface,
    DiagnosticAsTendency,
    EmanuelConvectionPython,
    HuangCondensation,
    SimCloud,
    SocratesLongwave,
    SocratesShortwave,
    StableBoundaryLayer,
    Surface,
    YSUBoundaryLayer,
    get_default_state,
    load_atmospheric_properties,
    reset_atmospheric_properties,
)
from climt._core.atmospheric_properties import get_active_condensible
from climt._core.condensibles import compute_qs, get_condensible_params

TITAN_SOCRATES_ENV = "TITAN_SOCRATES_DIR"
DEFAULT_TITAN_SOCRATES_DIR = os.path.expanduser(
    "~/github/other_libs/socrates_2511/examples/titan"
)

RADIATION = ("socrates", "cork")
CORK_RADIATION_NOTE = (
    "CORK clear-sky reference run: (1) Titan's titan_lw/titan_sw tables are "
    "premixed for 95% N2 + 5% CH4 with no methane axis, so changes in the "
    "methane tracer do not affect radiation; (2) TRAPPIST-1e's trappist1e_hab1 "
    "tables fix CO2 with no CO2 axis; (3) clear sky on every planet (SimCloud "
    "still writes cloud fraction, but CORK does not read cloud optics)."
)

# The boundary layers of one comparison. They share the drag and the mixing outside the
# convective layer, and none returns friction heat (StableBoundaryLayer cannot), so a run
# differs from the one before it in one thing: the K of the convective layer, the
# nonlocal terms, the cloud's buoyancy.
YSU_SWITCHES = {
    "ysu-local": dict(counter_gradient=False, entrainment=False),
    "ysu": dict(),
    "ysu-cloudy": dict(cloud_buoyancy=True),
}
BOUNDARY_LAYERS = ("louis", *YSU_SWITCHES)

RADIATION_INTERVAL = timedelta(hours=1)
OCEAN_INTERVAL = timedelta(hours=1)
SLAB_DEPTH_M = 50.0

# Huygens-like reference parameters for Titan's initial temperature profile.
_TITAN_T_SURF_REF = 93.7
_TITAN_P_SURF_REF = 1.467e5
_TITAN_T_TROPOPAUSE = 70.4
_TITAN_P_TROPOPAUSE = 115e2
_TITAN_T_STRAT_1HPA = 170.0

_ALBEDO_FIELDS = (
    "surface_albedo_for_direct_shortwave",
    "surface_albedo_for_diffuse_shortwave",
    "surface_albedo_for_direct_near_infrared",
    "surface_albedo_for_diffuse_near_infrared",
)


@dataclass(frozen=True)
class Planet:
    """Per-planet settings; gases and slab liquid properties come from the profile."""

    profile: str
    stellar_irradiance: float
    surface_pressure: float
    surface_albedo: float
    sw_file: str
    lw_file: str
    cork_sw_table: str
    cork_lw_table: str
    trace_gases: tuple[str, ...]
    cloud_overlap: str
    floor: float
    substellar: bool
    initial_surface_temperature: float
    timestep_minutes: float
    days: int


PLANETS: dict[str, Planet] = {
    "earth": Planet(
        profile="earth",
        stellar_irradiance=1361.0,
        surface_pressure=1.0e5,
        surface_albedo=0.06,
        sw_file="sp_sw_ga9",
        lw_file="sp_lw_ga9",
        cork_sw_table="earth_low_res_sw",
        cork_lw_table="earth_low_res_lw",
        trace_gases=(),
        cloud_overlap="maximum_random",
        floor=271.35,
        substellar=False,
        initial_surface_temperature=288.0,
        timestep_minutes=5.0,
        days=730,
    ),
    "titan": Planet(
        profile="titan",
        stellar_irradiance=14.9,
        surface_pressure=1.467e5,
        surface_albedo=0.15,
        sw_file="sp_sw_14_dsa_titan_sun",
        lw_file="sp_lw_10_dsa_titan",
        cork_sw_table="titan_sw",
        cork_lw_table="titan_lw",
        trace_gases=("h2",),
        cloud_overlap="clear_only",
        floor=80.0,
        substellar=False,
        initial_surface_temperature=93.65,
        timestep_minutes=30.0,
        days=730,
    ),
    "trappist1e": Planet(
        profile="trappist1e",
        stellar_irradiance=900.0,
        surface_pressure=1.0e5,
        surface_albedo=0.06,
        sw_file="sp_sw_42_trappist1e",
        lw_file="sp_lw_17_trappist1e",
        cork_sw_table="trappist1e_hab1_sw",
        cork_lw_table="trappist1e_hab1_lw",
        trace_gases=(),
        cloud_overlap="maximum_random",
        floor=271.35,
        substellar=True,
        initial_surface_temperature=280.0,
        timestep_minutes=15.0,
        days=730,
    ),
}

# Constants modified by activate() outside load_atmospheric_properties(); restored
# by deactivate() so switching planets or tearing down tests leaks nothing.
_saved_constants: dict[str, tuple[float, str]] | None = None


def _resolve_spectral_files(planet: Planet) -> tuple[str, str]:
    """Return (sw_file, lw_file) ready to pass to SOCRATES.

    Titan's DSA files are not yet in climt's download manifest and are loaded
    from $TITAN_SOCRATES_DIR (default ~/github/other_libs/socrates_2511/examples/titan).
    """
    if planet.profile != "titan":
        return planet.sw_file, planet.lw_file

    titan_dir = os.environ.get(TITAN_SOCRATES_ENV, DEFAULT_TITAN_SOCRATES_DIR)
    sw_path = os.path.join(titan_dir, planet.sw_file)
    lw_path = os.path.join(titan_dir, planet.lw_file)
    missing = [
        p for p in (sw_path, sw_path + "_k", lw_path, lw_path + "_k")
        if not os.path.isfile(p)
    ]
    if missing:
        raise FileNotFoundError(
            f"Titan SOCRATES spectral file(s) not found in {TITAN_SOCRATES_ENV}={titan_dir!r}: "
            f"{', '.join(missing)}. Set {TITAN_SOCRATES_ENV} to the directory containing "
            f"{planet.sw_file} and {planet.lw_file} (with their _k files)."
        )
    return sw_path, lw_path


def _check_radiation(radiation: str) -> None:
    if radiation not in RADIATION:
        raise ValueError(
            f"Unknown radiation scheme {radiation!r}; expected one of {RADIATION}"
        )


def check_boundary_layer(planet: Planet, radiation: str, boundary_layer: str) -> None:
    """Refuse an unknown boundary layer, and ``ysu-cloudy`` under clear-sky radiation.

    ``ysu-cloudy`` takes two things from the cloud: the buoyancy of condensation, and the
    cooling at the cloud's top, which it reads from the radiation. Clear-sky radiation
    makes no such cooling, so the run would show half of the closure under its full name.
    CORK is clear-sky here, and so is SOCRATES on Titan, whose files have no cloud optics.
    """
    if boundary_layer not in BOUNDARY_LAYERS:
        raise ValueError(
            f"Unknown boundary layer {boundary_layer!r}; expected one of {BOUNDARY_LAYERS}"
        )
    clear_sky = radiation == "cork" or planet.cloud_overlap == "clear_only"
    if boundary_layer == "ysu-cloudy" and clear_sky:
        raise ValueError(
            "boundary layer 'ysu-cloudy' needs radiation that sees the cloud: "
            f"{radiation!r} is clear-sky on {planet.profile}, so the cloud's top would not cool. "
            "Use 'ysu', or SOCRATES on earth or trappist1e."
        )


def _make_boundary_layer(boundary_layer: str):
    if boundary_layer == "louis":
        return StableBoundaryLayer()
    return YSUBoundaryLayer(friction_heating=False, **YSU_SWITCHES[boundary_layer])


def deactivate() -> None:
    """Restore the profile and constants active before the last activate()."""
    global _saved_constants
    if _saved_constants is None:
        return
    saved = _saved_constants
    _saved_constants = None
    reset_atmospheric_properties()
    for key, (val, units) in saved.items():
        set_constant(key, val, units)


def activate(name: str, radiation: str = "socrates") -> Planet:
    """Activate a planet's atmospheric profile and constants cleanly."""
    global _saved_constants
    if name not in PLANETS:
        raise ValueError(f"Unknown planet {name!r}; expected one of {tuple(PLANETS)}")
    _check_radiation(radiation)
    planet = PLANETS[name]
    # Validate spectral files before mutating global constants or building components.
    if radiation == "socrates":
        _resolve_spectral_files(planet)

    if _saved_constants is not None:
        deactivate()
    saved = {
        "stellar_irradiance": (
            float(get_constant("stellar_irradiance", "W m^-2")),
            "W m^-2",
        ),
        "reference_air_pressure": (
            float(get_constant("reference_air_pressure", "Pa")),
            "Pa",
        ),
    }
    load_atmospheric_properties(planet.profile)
    _saved_constants = saved
    set_constant("stellar_irradiance", planet.stellar_irradiance, "W m^-2")
    set_constant("reference_air_pressure", planet.surface_pressure, "Pa")
    return planet


def make_physics(planet: Planet, radiation: str = "socrates", boundary_layer: str = "louis") -> list:
    """Build the TendencyComponent list (identical types and order for every planet).

    ``boundary_layer`` is one of ``BOUNDARY_LAYERS``: ``louis`` (``StableBoundaryLayer``),
    or ``YSUBoundaryLayer`` with its nonlocal terms off (``ysu-local``), as published
    (``ysu``), or with the buoyancy of cloud (``ysu-cloudy``).
    """
    _check_radiation(radiation)
    check_boundary_layer(planet, radiation, boundary_layer)
    if radiation == "socrates":
        sw_file, lw_file = _resolve_spectral_files(planet)
        sw = SocratesShortwave(
            spectral_file=sw_file,
            trace_gases=planet.trace_gases,
            cloud_overlap_method=planet.cloud_overlap,
        )
        lw = SocratesLongwave(
            spectral_file=lw_file,
            trace_gases=planet.trace_gases,
            cloud_overlap_method=planet.cloud_overlap,
        )
    else:
        sw = CorkShortwaveRadiation(
            optics="correlated_k", table=planet.cork_sw_table
        )
        lw = CorkLongwaveRadiation(
            optics="correlated_k", table=planet.cork_lw_table
        )

    return [
        UpdateFrequencyWrapper(sw, RADIATION_INTERVAL),
        UpdateFrequencyWrapper(lw, RADIATION_INTERVAL),
        TimeDifferencingWrapper(HuangCondensation()),
        EmanuelConvectionPython(),
        DiagnosticAsTendency(SimCloud(use_omega=False)),
        TimeDifferencingWrapper(_make_boundary_layer(boundary_layer)),
    ]


def make_surface(planet: Planet) -> CoupledSurface:
    """Build the slab ocean coupled through CoupledSurface (identical for every planet).

    CodronOcean reads sea-water constants for water planets and the active
    condensible's liquid density and heat capacity for non-water planets
    (e.g. Titan's methane) directly from the constants registry.
    """
    ocean = CodronOcean(
        mixed_layer_depth=SLAB_DEPTH_M,
        ekman=False,
        gent_mcwilliams=False,
        diffusion=False,
        convective_adjustment=False,
        minimum_temperature=planet.floor,
    )
    return CoupledSurface([
        Surface(ocean, where="sea", fluxes="state", interval=OCEAN_INTERVAL)
    ])


def huygens_like_temperature(p, t_surf):
    """94 K surface, 70.4 K at 115 hPa, then linear in log p to 170 K at 1 hPa."""
    kappa = np.log(_TITAN_T_TROPOPAUSE / _TITAN_T_SURF_REF) / np.log(
        _TITAN_P_TROPOPAUSE / _TITAN_P_SURF_REF
    )
    trop = t_surf * (p / _TITAN_P_SURF_REF) ** kappa
    strat = _TITAN_T_TROPOPAUSE + (_TITAN_T_STRAT_1HPA - _TITAN_T_TROPOPAUSE) * (
        np.log(_TITAN_P_TROPOPAUSE / p) / np.log(_TITAN_P_TROPOPAUSE / 100.0)
    )
    return np.where(
        p > _TITAN_P_TROPOPAUSE,
        np.maximum(trop, _TITAN_T_TROPOPAUSE),
        np.minimum(strat, 180.0),
    )


def radiative_methane(state: dict) -> None:
    """Set the methane SOCRATES sees from the tracer: x = q / ((1 - q) M_CH4 / M_dry).

    No-op unless the active condensible is methane and the state carries the
    methane mole-fraction field.
    """
    if get_active_condensible() != "methane":
        return
    if "mole_fraction_of_methane_in_air" not in state:
        return
    ratio = (
        get_constant("molar_mass_of_methane", "g/mol")
        / get_constant("molar_mass_of_dry_air", "g/mol")
    )
    q = state["specific_humidity"].values
    state["mole_fraction_of_methane_in_air"].values[...] = q / ((1.0 - q) * ratio)


def set_instellation(state: dict, planet: Planet, mode: str) -> None:
    """Set solar zenith angle and Sun-distance factor (global mean S/4 in both modes)."""
    if mode == "column":
        state["solar_zenith_angle"].values[...] = np.radians(60.0)
        state["flux_adjustment_for_earth_sun_distance"].values[...] = 0.5
    elif mode == "gcm":
        lat_rad = np.radians(state["latitude"].values)
        if planet.substellar:
            lon_rad = np.radians(state["longitude"].values)
            cos_z = np.cos(lat_rad) * np.cos(lon_rad - np.pi)
            state["solar_zenith_angle"].values[...] = np.arccos(
                np.clip(cos_z, -1.0, 1.0)
            )
            state["flux_adjustment_for_earth_sun_distance"].values[...] = 1.0
        else:
            state["solar_zenith_angle"].values[...] = np.abs(lat_rad)
            state["flux_adjustment_for_earth_sun_distance"].values[...] = 1.0 / np.pi
    else:
        raise ValueError(f"mode must be 'column' or 'gcm', got {mode!r}")


def _initial_temperature(p, t_surf, planet: Planet):
    if get_active_condensible() == "methane":
        return huygens_like_temperature(p, t_surf)
    return np.maximum(t_surf * (p / planet.surface_pressure) ** 0.19, 200.0)


def make_state(
    planet: Planet,
    grid: dict,
    physics: list,
    surface: CoupledSurface,
    dycore=None,
    seed: int = 0,
) -> dict:
    """Build the initial state on any grid (column or GCM) with the same profile.

    ``seed`` is that of the random winds a GCM starts with.
    """
    state = get_default_state(
        [dycore] if dycore is not None else physics, grid_state=grid
    )
    for s in surface.surfaces:
        for name, field in get_default_state([s.model], grid_state=grid).items():
            state.setdefault(name, field)

    state["area_type"].values[...] = "sea"
    for name in _ALBEDO_FIELDS:
        if name in state:
            state[name].values[...] = planet.surface_albedo
    if "surface_longwave_emissivity" in state:
        state["surface_longwave_emissivity"].values[...] = 1.0

    t_s = planet.initial_surface_temperature
    state["surface_temperature"].values[...] = t_s
    if "deep_ocean_temperature" in state:
        state["deep_ocean_temperature"].values[...] = t_s

    p = state["air_pressure"].values
    T = _initial_temperature(p, state["surface_temperature"].values[None], planet)
    state["air_temperature"].values[...] = T

    cond = get_condensible_params()
    rd = get_constant("gas_constant_of_dry_air", "J/kg/K")
    shape = T.shape
    qs = compute_qs(
        T.reshape(shape[0], -1), p.reshape(shape[0], -1) / 100.0, cond, rd
    ).reshape(shape)
    q = np.minimum.accumulate(0.5 * qs, axis=0)
    # Slight upward decrease avoids identical adjacent-level tracer values in GFS's
    # van Leer vertical advection limiter.
    q *= (1.0 - 1.0e-6 * np.arange(shape[0]))[:, None, None]
    state["specific_humidity"].values[...] = q

    if dycore is not None:
        rng = np.random.default_rng(seed)
        state["eastward_wind"].values[...] = 0.5 * rng.standard_normal(
            state["eastward_wind"].shape
        )
        state["northward_wind"].values[...] = 0.0

    mode = "gcm" if dycore is not None else "column"
    set_instellation(state, planet, mode)
    radiative_methane(state)
    return state
