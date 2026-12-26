"""The fluxes ``YSUBoundaryLayer`` returns, given to climt-fv's dycore.

climt-fv takes from a process what it brings to the air, not a tendency, and
counts the mass and heat capacity of the vapour, which climt's own energy leaves
out. So the component's fluxes S, J and M of dry static energy, vapour and
momentum go in with the energy flux E = S + J (h_vapour - h_dry air) + u M.
"""
from datetime import timedelta

import numpy as np
import pytest
from sympl import set_constant

import climt

pytest.importorskip("climt_fv.diffusion")

from climt_fv.dycore.budgets import totals  # noqa: E402
from climt_fv.dycore.config import DycoreConfig  # noqa: E402
from climt_fv.dycore.energy import balanced_heights  # noqa: E402
from climt_fv.dycore.model import step  # noqa: E402
from climt_fv.dycore.sources import Sources  # noqa: E402
from climt_fv.dycore.state import Column, DycoreState  # noqa: E402
from climt_fv.dycore.thermo import enthalpies, pressure_temperature, sigma  # noqa: E402
from climt_fv.planet import Planet  # noqa: E402
from climt._components.ysu_boundary_layer.interface import (  # noqa: E402
    EASTWARD_FLUX,
    SENSIBLE_FLUX,
    VAPOUR_FLUX,
)

STEP = 900.0
SURFACE_TEMPERATURE = 290.0


def _dycore_column(wind):
    """``(config, planet, column, state)`` of climt-fv, one hydrostatic column with its
    top layer first: a moist layer 1 km deep under a weak inversion."""
    planet = Planet.earth()
    p_int = np.linspace(6e4, 1e5, 31)
    p = 0.5 * (p_int[1:] + p_int[:-1])
    z = planet.r_dry * 285.0 / planet.g0 * np.log(1e5 / p)
    T = 288.0 - planet.g0 / planet.cp_dry * np.minimum(z, 1000.0) - 5.5e-3 * np.maximum(z - 1000.0, 0.0)
    q = np.where(z < 1000.0, 8e-3, 3e-3)

    wind = wind * np.minimum(1.0, 0.6 + 0.4 * z / 1000.0)

    config = DycoreConfig((30, 1, 4), 1e5, hydrostatic=True)

    def layers(profile):
        return np.broadcast_to(profile[:, None, None], config.shape)

    column = Column(p_int[0], (np.diff(p_int) / (p_int[-1] - p_int[0]))[:, None, None])
    mass = layers(np.diff(p_int) / planet.g0)
    water = (mass * layers(q),)
    entropy = mass * sigma(layers(T), layers(p), mass, water, planet)
    heights = balanced_heights(mass, entropy, water, np.zeros(config.shape[1:]), planet, column)
    state = DycoreState(
        wind=(layers(wind),), mass=mass, entropy=entropy, water=water, z=heights, w=np.zeros(config.shape))
    return config, planet, column, state, T, q, wind, p, p_int


def _component_fluxes(planet, T, q, u, p, p_int):
    """``(diagnostics, new_state)`` of the component on the same column, level 0 at the ground."""
    for name, value, units in (
            ("gravitational_acceleration", planet.g0, "m s^-2"),
            ("gas_constant_of_dry_air", planet.r_dry, "J kg^-1 K^-1"),
            ("heat_capacity_of_dry_air_at_constant_pressure", planet.cp_dry, "J kg^-1 K^-1"),
            ("gas_constant_of_water_vapor", planet.r_vap, "J kg^-1 K^-1")):
        set_constant(name, value, units)

    def column(profile):
        return profile[::-1, None].copy()

    state = {
        "air_temperature": column(T), "specific_humidity": column(q), "eastward_wind": column(u),
        "northward_wind": np.zeros((30, 1)), "air_pressure": column(p),
        "air_pressure_on_interface_levels": column(p_int), "surface_air_pressure": np.array([1e5]),
        "surface_temperature": np.array([SURFACE_TEMPERATURE]), "surface_specific_humidity": np.array([0.012]),
        "surface_roughness_length": np.array([1e-3]),
        "surface_upward_sensible_heat_flux": np.array([20.0]), "surface_upward_latent_heat_flux": np.array([150.0])}
    return climt.YSUBoundaryLayer(surface_fluxes="external").array_call(state, timedelta(seconds=STEP))


def test_energy_closes_in_the_dycore():
    config, planet, column, state, T, q, wind, p, p_int = _dycore_column(10.0)
    diagnostics, new = _component_fluxes(planet, T, q, wind, p, p_int)
    assert diagnostics["boundary_layer_height"].item() > 500.0
    S, J, M = (sign * diagnostics[name][::-1, 0] for name, sign in (
        (SENSIBLE_FLUX, 1.0), (VAPOUR_FLUX, 1.0), (EASTWARD_FLUX, -1.0)))

    def on_interfaces(profile):
        return np.concatenate([[0.0], 0.5 * (profile[1:] + profile[:-1]), [0.0]])

    # Between layers vapour goes one way and as much dry air the other. At the ground,
    # where the wind is zero, vapour enters at the surface's temperature and adds mass.
    dry, vapour, _ = enthalpies(np.concatenate([[T[0]], 0.5 * (T[1:] + T[:-1]), [T[-1]]]), planet)
    energy = S + J * (vapour - dry) + on_interfaces(wind) * M
    supplied = S[-1] + J[-1] * enthalpies(SURFACE_TEMPERATURE, planet)[1]
    energy[-1] = supplied

    def arriving(flux):
        """What the flux through its faces brings to each layer."""
        return (flux[1:] - flux[:-1])[:, None, None] + 0.0 * state.mass

    evaporation = np.zeros(31)
    evaporation[-1] = J[-1]
    sources = Sources(arriving(evaporation), (arriving(J),), (arriving(M),), arriving(energy), 0.0 * state.mass)
    after, _ = step(state, config, planet, column, STEP, sources)

    before_total, after_total = (totals(s, config, planet, column) for s in (state, after))
    assert abs((after_total.energy - before_total.energy) / STEP - supplied) < 0.2
    assert (after_total.water[0] - before_total.water[0]) / STEP == pytest.approx(J[-1], rel=1e-10)

    # Each layer warms as in the component, but for the vapour's heat capacity.
    _, T_after = pressure_temperature(after.mass, after.entropy, after.water, after.z[:-1] - after.z[1:], planet)
    warming = (T_after[:, 0, 0] - T)[::-1], (new["air_temperature"][:, 0] - T[::-1])
    assert np.abs(warming[1]).max() > 0.1
    np.testing.assert_allclose(*warming, rtol=0, atol=5e-3)
