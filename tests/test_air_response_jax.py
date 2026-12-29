"""numba and JAX StableBoundaryLayer report the same R and the same two increments."""
from datetime import timedelta

import numpy as np
import pytest

jax = pytest.importorskip("jax")
pytestmark = pytest.mark.jax
jax.config.update("jax_enable_x64", True)

import jax.numpy as jnp  # noqa: E402

import climt  # noqa: E402
from tests.jax_cases import PLANETS, planet, planet_column  # noqa: E402

NAME = 'air_response_resistance_to_surface_flux'
DT_NAME = 'air_temperature_response_to_surface_flux'
DQ_NAME = 'specific_humidity_response_to_surface_flux'
DT = timedelta(seconds=1200)


def test_stable_numba_and_jax_agree():
    for name in PLANETS:
        with planet(name):
            c = climt.StableBoundaryLayer(surface_fluxes='external',
                                          report_air_response=True)
            col = planet_column(name)
            ncol = col['air_temperature'].shape[1]
            raw = {
                k: np.asarray(col[k]) for k in (
                    'air_temperature', 'specific_humidity', 'air_pressure',
                    'air_pressure_on_interface_levels', 'northward_wind',
                    'eastward_wind', 'surface_air_pressure',
                    'surface_temperature', 'surface_specific_humidity')
            }
            raw['surface_roughness_length'] = np.full(ncol, 3.21e-5)
            raw['surface_upward_sensible_heat_flux'] = np.full(ncol, 20.0)
            raw['surface_upward_latent_heat_flux'] = np.full(ncol, 50.0)
            d_np, _ = c.array_call(raw, DT)
            d_jx, _ = c.array_call(
                {k: jnp.asarray(v) for k, v in raw.items()}, DT)
            assert np.all(d_np[NAME] > 0.0)
            assert np.all(d_np[DT_NAME] > 0.0) and np.all(d_np[DQ_NAME] > 0.0)
            for key in (NAME, DT_NAME, DQ_NAME):
                np.testing.assert_allclose(
                    np.asarray(d_jx[key]), d_np[key], rtol=1e-10, err_msg=name + key)
