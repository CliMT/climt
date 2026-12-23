"""JAX tests for SurfaceSpecificHumidity across Earth, TRAPPIST-1e, and Titan."""

import numpy as np
import pytest

jax = pytest.importorskip("jax")
pytestmark = pytest.mark.jax
jax.config.update("jax_enable_x64", True)

import jax.numpy as jnp  # noqa: E402

from climt import SurfaceSpecificHumidity  # noqa: E402
from climt._core.jax_support import JaxPrecisionError  # noqa: E402
from tests.jax_cases import PLANETS, planet, planet_column  # noqa: E402
from tests.test_jax_isolation import run  # noqa: E402


def _make_state(planet_name, as_jax):
    col = planet_column(planet_name)
    xp = jnp if as_jax else np
    return {
        "surface_temperature": xp.asarray(col["surface_temperature"]),
        "surface_air_pressure": xp.asarray(col["surface_air_pressure"]),
    }


@pytest.mark.parametrize("planet_name", PLANETS)
def test_parity(planet_name):
    with planet(planet_name):
        comp = SurfaceSpecificHumidity()
        s_np = _make_state(planet_name, as_jax=False)
        s_jx = _make_state(planet_name, as_jax=True)

        out_np = comp.array_call(s_np)
        out_jx = comp.array_call(s_jx)

        assert set(out_jx.keys()) == {"surface_specific_humidity"}
        assert isinstance(out_jx["surface_specific_humidity"], jax.Array)
        assert isinstance(out_np["surface_specific_humidity"], np.ndarray)
        np.testing.assert_allclose(
            np.asarray(out_jx["surface_specific_humidity"]),
            out_np["surface_specific_humidity"],
            rtol=1e-12,
            atol=0.0,
            err_msg=planet_name,
        )


@pytest.mark.parametrize("planet_name", PLANETS)
def test_jit_matches_eager(planet_name):
    with planet(planet_name):
        comp = SurfaceSpecificHumidity()
        s_jx = _make_state(planet_name, as_jax=True)

        eager = comp.array_call(s_jx)["surface_specific_humidity"]
        jitted = jax.jit(comp.array_call)(s_jx)["surface_specific_humidity"]

        np.testing.assert_allclose(
            np.asarray(jitted),
            np.asarray(eager),
            rtol=1e-12,
            atol=0.0,
            err_msg=planet_name,
        )


@pytest.mark.parametrize("planet_name", PLANETS)
def test_grad_matches_central_difference(planet_name):
    with planet(planet_name):
        comp = SurfaceSpecificHumidity()
        s_jx = _make_state(planet_name, as_jax=True)
        ts = s_jx["surface_temperature"]

        def loss(surface_temperature):
            out = comp.array_call({**s_jx, "surface_temperature": surface_temperature})
            return jnp.sum(out["surface_specific_humidity"])

        grad = jax.grad(loss)(ts)
        assert np.all(np.isfinite(np.asarray(grad)))

        h = 1e-6 * jnp.maximum(jnp.abs(ts), 1.0)
        fd = np.empty_like(np.asarray(ts))
        for i in range(ts.size):
            delta = jnp.zeros_like(ts).at[i].set(h[i])
            fd[i] = float((loss(ts + delta) - loss(ts - delta)) / (2.0 * h[i]))

        np.testing.assert_allclose(
            np.asarray(grad),
            fd,
            rtol=1e-6,
            atol=0.0,
            err_msg=planet_name,
        )


def test_mixed_inputs_and_string_area_type():
    comp = SurfaceSpecificHumidity()
    s_np = _make_state("earth", as_jax=False)
    expected = comp.array_call(s_np)["surface_specific_humidity"]

    mixed = {
        "surface_temperature": jnp.asarray(s_np["surface_temperature"]),
        "surface_air_pressure": s_np["surface_air_pressure"],
        "area_type": np.array(["sea", "land", "land_ice"]),
    }
    out = comp.array_call(mixed)
    assert isinstance(out["surface_specific_humidity"], jax.Array)
    np.testing.assert_allclose(
        np.asarray(out["surface_specific_humidity"]),
        expected,
        rtol=1e-12,
        atol=0.0,
    )


def test_branches_match_numpy_and_grad_finite():
    temps = np.array([150.0, 173.15, 240.0, 260.0, 290.0, 400.0])
    pressures = np.array([1.0e5, 1.0e5, 1.0e5, 1.0e5, 1.0e5, 10.0])
    for planet_name in PLANETS:
        with planet(planet_name):
            comp = SurfaceSpecificHumidity()
            s_np = {"surface_temperature": temps, "surface_air_pressure": pressures}
            s_jx = {
                "surface_temperature": jnp.asarray(temps),
                "surface_air_pressure": jnp.asarray(pressures),
            }
            out_np = comp.array_call(s_np)["surface_specific_humidity"]
            out_jx = comp.array_call(s_jx)["surface_specific_humidity"]
            np.testing.assert_allclose(
                np.asarray(out_jx),
                out_np,
                rtol=1e-12,
                atol=0.0,
                err_msg=planet_name,
            )
            grad = jax.grad(
                lambda ts: jnp.sum(
                    comp.array_call({**s_jx, "surface_temperature": ts})[
                        "surface_specific_humidity"
                    ]
                )
            )(s_jx["surface_temperature"])
            assert np.all(np.isfinite(np.asarray(grad)))


def test_x64_off_is_refused():
    code = (
        "import jax, jax.numpy as jnp, climt\n"
        "from climt._core.jax_support import JaxPrecisionError\n"
        "assert not jax.config.jax_enable_x64\n"
        "comp = climt.SurfaceSpecificHumidity()\n"
        "try:\n"
        "    comp.array_call({'surface_temperature': jnp.ones((3,)), "
        "'surface_air_pressure': jnp.ones((3,)) * 1e5})\n"
        "except JaxPrecisionError as error:\n"
        "    assert 'jax.config.update(\"jax_enable_x64\", True)' in str(error)\n"
        "else:\n"
        "    raise SystemExit('no error')\n"
    )
    result = run(code)
    assert result.returncode == 0, result.stderr


def test_float32_array_is_refused():
    comp = SurfaceSpecificHumidity()
    state = {
        "surface_temperature": jnp.ones((3,), dtype=jnp.float32) * 288.0,
        "surface_air_pressure": jnp.ones((3,), dtype=jnp.float32) * 1e5,
    }
    with pytest.raises(JaxPrecisionError, match="float32"):
        comp.array_call(state)
