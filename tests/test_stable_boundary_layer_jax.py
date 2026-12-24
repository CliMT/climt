from datetime import timedelta

import numpy as np
import pytest

jax = pytest.importorskip("jax")
pytestmark = pytest.mark.jax
jax.config.update("jax_enable_x64", True)

import jax.numpy as jnp  # noqa: E402
from sympl import get_constant  # noqa: E402

from climt import StableBoundaryLayer  # noqa: E402
from climt._components.stable_boundary_layer.kernels_jax import (  # noqa: E402
    stable_boundary_layer_jax,
)
from tests.jax_cases import (  # noqa: E402
    PLANETS,
    directional_fd_check,
    planet,
    planet_column,
)

TIMESTEP = timedelta(minutes=30)


def _make_state(planet_name, surface_fluxes, as_jax):
    col = planet_column(planet_name)
    ncol = col["air_temperature"].shape[1]
    xp = jnp if as_jax else np
    state = {
        "air_temperature": xp.asarray(col["air_temperature"]),
        "specific_humidity": xp.asarray(col["specific_humidity"]),
        "air_pressure": xp.asarray(col["air_pressure"]),
        "air_pressure_on_interface_levels": xp.asarray(
            col["air_pressure_on_interface_levels"]
        ),
        "northward_wind": xp.asarray(col["northward_wind"]),
        "eastward_wind": xp.asarray(col["eastward_wind"]),
        "surface_air_pressure": xp.asarray(col["surface_air_pressure"]),
        "surface_temperature": xp.asarray(col["surface_temperature"]),
        "surface_specific_humidity": xp.asarray(col["surface_specific_humidity"]),
        "surface_roughness_length": xp.full((ncol,), 3.21e-5, dtype=np.float64),
    }
    if surface_fluxes == "external":
        state["surface_upward_sensible_heat_flux"] = xp.full(
            (ncol,), 20.0, dtype=np.float64
        )
        state["surface_upward_latent_heat_flux"] = xp.full(
            (ncol,), 50.0, dtype=np.float64
        )
    return state


@pytest.mark.parametrize("planet_name", PLANETS)
@pytest.mark.parametrize("surface_fluxes", ("bulk", "external", None))
@pytest.mark.parametrize("diffuse", ("dry_static_energy", "temperature"))
@pytest.mark.parametrize("stable_function", ("long_tail", "louis1979"))
def test_parity_all_options(planet_name, surface_fluxes, diffuse, stable_function):
    with planet(planet_name):
        comp = StableBoundaryLayer(
            surface_fluxes=surface_fluxes,
            diffuse=diffuse,
            stable_function=stable_function,
        )
        s_np = _make_state(planet_name, surface_fluxes, as_jax=False)
        s_jx = _make_state(planet_name, surface_fluxes, as_jax=True)

        diag_np, out_np = comp.array_call(s_np, TIMESTEP)
        diag_jx, out_jx = comp.array_call(s_jx, TIMESTEP)

        assert set(out_jx.keys()) == set(out_np.keys())
        assert set(diag_jx.keys()) == set(diag_np.keys())
        for key in out_np:
            np.testing.assert_allclose(
                np.asarray(out_jx[key]),
                out_np[key],
                rtol=1e-10,
                atol=1e-12,
                err_msg=f"{planet_name}/{surface_fluxes}/{diffuse}/{stable_function}: out {key!r}",
            )
        for key in diag_np:
            np.testing.assert_allclose(
                np.asarray(diag_jx[key]),
                diag_np[key],
                rtol=1e-10,
                atol=1e-12,
                err_msg=f"{planet_name}/{surface_fluxes}/{diffuse}/{stable_function}: diag {key!r}",
            )


@pytest.mark.parametrize("stable_function", ("long_tail", "louis1979"))
def test_neutral_calm_column_has_finite_gradient(stable_function):
    assert callable(stable_boundary_layer_jax)
    with planet("earth"):
        comp = StableBoundaryLayer(stable_function=stable_function)
        col = planet_column("earth", ncol=2)
        p = col["air_pressure"]
        ps = col["surface_air_pressure"]
        rd = get_constant("gas_constant_of_dry_air", "J kg^-1 K^-1")
        cp = get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1")
        Ts_ref = 288.0
        T = Ts_ref * np.power(p / ps[None, :], rd / cp)
        # Col 0: Ts == Ts_ref (exact Ri_B = 0 and interior Ri = 0);
        # Col 1: Ts == T[0, 1] (lowest-level temperature).
        Ts = np.array([Ts_ref, T[0, 1]], dtype=np.float64)

        s_jx = {
            "air_temperature": jnp.asarray(T),
            "specific_humidity": jnp.zeros_like(T),
            "air_pressure": jnp.asarray(p),
            "air_pressure_on_interface_levels": jnp.asarray(
                col["air_pressure_on_interface_levels"]
            ),
            "northward_wind": jnp.zeros_like(T),
            "eastward_wind": jnp.zeros_like(T),
            "surface_air_pressure": jnp.asarray(ps),
            "surface_temperature": jnp.asarray(Ts),
            "surface_specific_humidity": jnp.zeros_like(Ts),
            "surface_roughness_length": jnp.full((2,), 3.21e-5, dtype=jnp.float64),
        }

        def loss_for(key):
            def _loss(val):
                _, out = comp.array_call({**s_jx, key: val}, TIMESTEP)
                return jnp.sum(out["air_temperature"] ** 2)
            return _loss

        for key in ("air_temperature", "surface_temperature", "eastward_wind", "northward_wind"):
            grad = np.asarray(jax.grad(loss_for(key))(s_jx[key]))
            assert np.all(np.isfinite(grad)), f"{stable_function}: non-finite grad wrt {key}"


def test_sensible_flux_gradient_matches_finite_difference():
    with planet("trappist1e"):
        comp = StableBoundaryLayer(surface_fluxes="bulk")
        s_jx = _make_state("trappist1e", "bulk", as_jax=True)

        def loss(Ts):
            diag, _ = comp.array_call({**s_jx, "surface_temperature": Ts}, TIMESTEP)
            return jnp.sum(diag["surface_upward_sensible_heat_flux"])

        directional_fd_check(loss, s_jx["surface_temperature"], h=1e-3, rtol=1e-5, seed=0)


@pytest.mark.parametrize("planet_name", PLANETS)
def test_jit_matches_eager(planet_name):
    with planet(planet_name):
        comp = StableBoundaryLayer()
        s_jx = _make_state(planet_name, "bulk", as_jax=True)
        eager_diag, eager_out = comp.array_call(s_jx, TIMESTEP)
        jitted_diag, jitted_out = jax.jit(lambda s: comp.array_call(s, TIMESTEP))(s_jx)

        for key in eager_out:
            np.testing.assert_allclose(
                np.asarray(jitted_out[key]),
                np.asarray(eager_out[key]),
                rtol=1e-12,
                atol=1e-12,
            )
        for key in eager_diag:
            np.testing.assert_allclose(
                np.asarray(jitted_diag[key]),
                np.asarray(eager_diag[key]),
                rtol=1e-12,
                atol=1e-12,
            )


def test_registered_tracers_match_numpy(empty_tracer_registry):
    from sympl import register_tracer

    names = ("cloud_liquid_water_mixing_ratio", "dye_mixing_ratio")
    for name in names:
        register_tracer(name, "kg/kg")
    component = StableBoundaryLayer(surface_fluxes="external")
    outputs = []
    for as_jax in (False, True):
        state = _make_state("earth", "external", as_jax=as_jax)
        state[names[0]] = 0.1 * state["specific_humidity"]
        state[names[1]] = state["specific_humidity"][::-1]
        outputs.append(component.array_call(state, TIMESTEP)[1])
    for name in names:
        assert isinstance(outputs[1][name], jax.Array)
        np.testing.assert_allclose(np.asarray(outputs[1][name]), outputs[0][name], rtol=1e-10, atol=1e-15)
