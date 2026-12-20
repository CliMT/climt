from datetime import timedelta

import numpy as np
import pytest

jax = pytest.importorskip("jax")
pytestmark = pytest.mark.jax
jax.config.update("jax_enable_x64", True)

import jax.numpy as jnp  # noqa: E402

from climt import HuangCondensation  # noqa: E402
from climt._components.simcloud.condensation import _huang_q_sat_and_slope  # noqa: E402
from climt._components.simcloud.condensation_jax import huang_q_sat_and_slope_jax  # noqa: E402
from tests.jax_cases import (  # noqa: E402
    PLANETS,
    directional_fd_check,
    planet,
    planet_column,
)

TIMESTEP = timedelta(minutes=15)


def _make_state(planet_name, as_jax, q_scale=3.0):
    col = planet_column(planet_name)
    xp = jnp if as_jax else np
    return {
        "air_temperature": xp.asarray(col["air_temperature"]),
        "specific_humidity": xp.asarray(col["specific_humidity"] * q_scale),
        "air_pressure": xp.asarray(col["air_pressure"]),
        "air_pressure_on_interface_levels": xp.asarray(
            col["air_pressure_on_interface_levels"]
        ),
    }


@pytest.mark.parametrize("planet_name", PLANETS)
def test_parity(planet_name):
    with planet(planet_name):
        comp = HuangCondensation()
        s_np = _make_state(planet_name, as_jax=False)
        s_jx = _make_state(planet_name, as_jax=True)

        diag_np, out_np = comp.array_call(s_np, TIMESTEP)
        diag_jx, out_jx = comp.array_call(s_jx, TIMESTEP)

        assert np.all(diag_np["precipitation_amount"] > 0.0)
        assert set(out_jx.keys()) == set(out_np.keys())
        assert set(diag_jx.keys()) == set(diag_np.keys())
        for key in out_np:
            np.testing.assert_allclose(
                np.asarray(out_jx[key]),
                out_np[key],
                rtol=1e-10,
                atol=1e-12,
                err_msg=f"{planet_name}: output {key!r}",
            )
        for key in diag_np:
            np.testing.assert_allclose(
                np.asarray(diag_jx[key]),
                diag_np[key],
                rtol=1e-10,
                atol=1e-12,
                err_msg=f"{planet_name}: diagnostic {key!r}",
            )


def test_q_sat_branches_match_numpy():
    cases = [
        ("earth", [150.0, 173.15, 240.0, 260.0, 280.0], [1.0, 1e3, 1e5]),
        ("titan", [70.0, 93.5, 120.0], [10.0, 1e4, 1.467e5]),
    ]
    for planet_name, temps, pressures in cases:
        with planet(planet_name):
            params = HuangCondensation()._params
            T_grid, p_grid = np.meshgrid(temps, pressures, indexing="ij")
            q_jx, dq_jx = huang_q_sat_and_slope_jax(
                jnp.asarray(T_grid), jnp.asarray(p_grid), params
            )
            q_np = np.empty_like(T_grid)
            dq_np = np.empty_like(T_grid)
            for i in range(T_grid.shape[0]):
                for j in range(T_grid.shape[1]):
                    q_np[i, j], dq_np[i, j] = _huang_q_sat_and_slope(
                        T_grid[i, j], p_grid[i, j], params
                    )
            np.testing.assert_allclose(np.asarray(q_jx), q_np, rtol=1e-12, atol=1e-15)
            np.testing.assert_allclose(np.asarray(dq_jx), dq_np, rtol=1e-12, atol=1e-15)

            grad_q = jax.grad(
                lambda T: jnp.sum(huang_q_sat_and_slope_jax(T, jnp.asarray(p_grid), params)[0])
            )(jnp.asarray(T_grid))
            assert np.all(np.isfinite(np.asarray(grad_q)))


@pytest.mark.parametrize("planet_name", PLANETS)
def test_gradient_matches_finite_difference(planet_name):
    with planet(planet_name):
        comp = HuangCondensation()
        s_jx = _make_state(planet_name, as_jax=True)

        def loss(T):
            _, out = comp.array_call({**s_jx, "air_temperature": T}, TIMESTEP)
            return jnp.sum(out["air_temperature"] ** 2)

        directional_fd_check(loss, s_jx["air_temperature"], h=1e-4, rtol=1e-5, seed=0)


@pytest.mark.parametrize("planet_name", PLANETS)
def test_jit_matches_eager(planet_name):
    with planet(planet_name):
        comp = HuangCondensation()
        s_jx = _make_state(planet_name, as_jax=True)
        eager_diag, eager_out = comp.array_call(s_jx, TIMESTEP)
        jitted_diag, jitted_out = jax.jit(lambda s: comp.array_call(s, TIMESTEP))(s_jx)

        for key in eager_out:
            np.testing.assert_allclose(
                np.asarray(jitted_out[key]),
                np.asarray(eager_out[key]),
                rtol=1e-12,
                atol=1e-14,
            )
        for key in eager_diag:
            np.testing.assert_allclose(
                np.asarray(jitted_diag[key]),
                np.asarray(eager_diag[key]),
                rtol=1e-12,
                atol=1e-14,
            )


@pytest.mark.parametrize("planet_name", PLANETS)
def test_column_keeps_lv_times_precipitation(planet_name):
    """Fusion heat released where ice forms is paid back where it melts, so
    the column gains exactly Lv times the precipitation, as on NumPy."""
    with planet(planet_name):
        comp = HuangCondensation()
        params = comp._params
        s_jx = _make_state(planet_name, as_jax=True)
        diag, out = comp.array_call(s_jx, TIMESTEP)
        T = np.asarray(s_jx["air_temperature"])
        dp = -np.diff(np.asarray(s_jx["air_pressure_on_interface_levels"]), axis=0)
        heating = np.sum(params.Cpd * (np.asarray(out["air_temperature"]) - T) * dp / params.g, axis=0)
        precip = np.asarray(diag["precipitation_amount"])
        np.testing.assert_allclose(heating, params.Lv * precip, rtol=1e-10, atol=1e-9)
