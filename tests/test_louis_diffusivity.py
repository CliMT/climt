"""The whole-array Louis diffusivity shared by the boundary layers."""
import subprocess
import sys
from datetime import timedelta

import numpy as np
import pytest
from climt_fv import air_column

from climt import LouisDrag, StableBoundaryLayer
from climt._components.stable_boundary_layer import component as component_module
from climt._components.stable_boundary_layer.diffusivity import (
    bulk_richardson_number,
    louis_diffusivities,
    stability_function,
    surface_c,
    virtual_potential_temperature,
)
from tests.jax_cases import PLANETS, planet, planet_column

TIMESTEP = timedelta(minutes=30)


def _state(planet_name):
    col = planet_column(planet_name)
    ncol = col["surface_air_pressure"].shape[0]
    col["surface_roughness_length"] = np.full((ncol,), 3.21e-5)
    return col


def _column(state, params, long_tail, xp=np):
    T, q, p = (state[name] for name in ("air_temperature", "specific_humidity", "air_pressure"))
    column = air_column(T, q, p, state["air_pressure_on_interface_levels"], state["surface_air_pressure"],
                        params.Rd, params.g, params.eps_v)
    return column, louis_diffusivities(
        T, q, state["eastward_wind"], state["northward_wind"], p, column.z, params, long_tail, xp)


@pytest.mark.parametrize("planet_name", PLANETS)
@pytest.mark.parametrize("long_tail", (True, False))
@pytest.mark.parametrize("unstable", (False, True))
def test_the_compiled_K_is_the_same(planet_name, long_tail, unstable):
    with planet(planet_name):
        component = StableBoundaryLayer(
            surface_fluxes=None,
            stable_function="long_tail" if long_tail else "louis1979",
        )
        state = _state(planet_name)
        params = component._params
        if unstable:
            # Heat the lowest levels, so that K also takes the Ri < 0 branch.
            state["air_temperature"][:8] += np.linspace(30.0, 0.0, 8)[:, None]
            theta_v = virtual_potential_temperature(
                state["air_temperature"], state["specific_humidity"],
                state["air_pressure"], params.P0, params.Rd / params.Cp,
                params.eps_v, np)
            difference = np.diff(theta_v, axis=0)
            assert (difference < 0).any(axis=0).all()
            assert (difference > 0).any(axis=0).all()
        column, expected = _column(state, params, long_tail)
        compiled = component_module._louis_diffusivities(
            *(state[name] for name in ("air_temperature", "specific_humidity", "eastward_wind", "northward_wind",
                                       "air_pressure")), column.z, params, long_tail)
    for K, other in zip(compiled, expected):
        np.testing.assert_allclose(K, other, rtol=1e-12)


@pytest.mark.parametrize("planet_name", PLANETS)
def test_interfaces_lie_between_layers_with_a_zero_pressure_top(planet_name):
    with planet(planet_name):
        params = StableBoundaryLayer()._params
        state = _state(planet_name)
        state["air_pressure_on_interface_levels"][-1] = 0.0
        col, _ = _column(state, params, True)

    assert col.z_interface.shape == state["air_pressure_on_interface_levels"].shape
    assert np.isfinite(col.z_interface).all()
    assert (col.z_interface[0] == 0.0).all()
    assert (np.diff(col.z_interface, axis=0) > 0).all()
    assert ((col.z > col.z_interface[:-1]) & (col.z < col.z_interface[1:])).all()
    # Linear in ln p between the two layer centres.
    p = state["air_pressure"]
    p_int = state["air_pressure_on_interface_levels"]
    for k in range(1, p.shape[0]):
        for i in range(p.shape[1]):
            np.testing.assert_allclose(
                col.z_interface[k, i],
                np.interp(-np.log(p_int[k, i]), -np.log(p[k - 1:k + 1, i]),
                          col.z[k - 1:k + 1, i]),
                rtol=1e-12)


@pytest.mark.parametrize("planet_name", PLANETS)
@pytest.mark.parametrize("stable_function", ("long_tail", "louis1979"))
def test_bulk_richardson_number_reproduces_the_louis_drag(planet_name, stable_function):
    with planet(planet_name):
        drag = LouisDrag(stable_function=stable_function)
        params = StableBoundaryLayer()._params
        state = _state(planet_name)
        expected = drag.array_call(state)
        z1, wind, Ri_B = bulk_richardson_number(
            state["air_temperature"][0], state["specific_humidity"][0],
            state["eastward_wind"][0], state["northward_wind"][0],
            state["air_pressure"][0], state["surface_air_pressure"],
            state["surface_temperature"], state["surface_specific_humidity"],
            params.Rd, params.Cp, params.g, params.eps_v, params.P0,
            params.gust, np,
        )

    z0 = state["surface_roughness_length"]
    a2 = (params.k / np.log(z1 / z0)) ** 2
    C_h = a2 * stability_function(
        Ri_B, surface_c(a2, z1, z0, params.b, params.c_star_h, np), params.b,
        stable_function == "long_tail", np) / params.R
    np.testing.assert_allclose(
        C_h, expected["surface_drag_coefficient_for_heat_in_air"], rtol=1e-12)
    np.testing.assert_allclose(
        wind, np.sqrt(state["eastward_wind"][0] ** 2
                      + state["northward_wind"][0] ** 2 + params.gust ** 2),
        rtol=1e-12)
    np.testing.assert_allclose(
        z1, params.Rd * (1.0 + params.eps_v * state["specific_humidity"][0])
        * state["air_temperature"][0]
        / params.g
        * np.log(state["surface_air_pressure"] / state["air_pressure"][0]),
        rtol=1e-12)


def test_import_does_not_import_jax():
    code = ("import sys; "
            "import climt._components.stable_boundary_layer.diffusivity; "
            "assert 'jax' not in sys.modules")
    subprocess.run([sys.executable, "-c", code], check=True)


@pytest.mark.jax
def test_jax_matches_numpy_and_has_finite_gradient_with_a_zero_pressure_top():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp

    with planet("earth"):
        params = StableBoundaryLayer()._params
        state = _state("earth")
    state["air_pressure_on_interface_levels"][-1] = 0.0
    state_jax = {name: jnp.asarray(value) for name, value in state.items()}

    expected = _column(state, params, True)
    got = _column(state_jax, params, True, jnp)
    for value, other in zip(jax.tree.leaves(got), jax.tree.leaves(expected), strict=True):
        np.testing.assert_allclose(np.asarray(value), other, rtol=1e-12)

    def loss(key, value):
        return sum(jnp.sum(field) for field in jax.tree.leaves(
            _column({**state_jax, key: value}, params, True, jnp)))

    for key in ("air_temperature", "air_pressure_on_interface_levels"):
        grad = jax.grad(lambda value: loss(key, value))(state_jax[key])
        assert np.isfinite(np.asarray(grad)).all(), key
