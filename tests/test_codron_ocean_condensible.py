from datetime import timedelta

import numpy as np
import pytest

jax = pytest.importorskip("jax")
pytestmark = pytest.mark.jax
jax.config.update("jax_enable_x64", True)

from sympl import get_constant  # noqa: E402

from climt import CodronOcean  # noqa: E402
from climt._components.simcloud.condensation import (  # noqa: E402
    huang_condensation_params,
    huang_q_sat,
)
from climt._core.util import calculate_q_sat  # noqa: E402
from tests.jax_cases import planet  # noqa: E402
from tests.test_codron_ocean_jax import _raw_state, _to_jax  # noqa: E402

TIMESTEP = timedelta(hours=1)


def _sea_slab_state(ts_val, ps_val):
    ocean = CodronOcean(
        ekman=False,
        gent_mcwilliams=False,
        diffusion=False,
        convective_adjustment=False,
    )
    raw = _raw_state(ocean, mixed=False)
    raw["area_type"] = np.full(raw["latitude"].shape, "sea", dtype="S100")
    raw["surface_temperature"] = np.full(raw["latitude"].shape, ts_val, dtype=np.float64)
    raw["deep_ocean_temperature"] = np.full(raw["latitude"].shape, ts_val, dtype=np.float64)
    raw["surface_air_pressure"] = np.full(raw["latitude"].shape, ps_val, dtype=np.float64)
    raw["surface_net_downward_heat_flux"] = np.zeros_like(raw["surface_temperature"])
    return ocean, raw


def test_titan_surface_humidity_is_methane_saturation():
    with planet("titan"):
        ocean, raw = _sea_slab_state(93.5, 1.467e5)
        diagnostics, outputs = ocean.array_call(raw, TIMESTEP)
        q_sfc = diagnostics["surface_specific_humidity"]
        expected = huang_q_sat(
            outputs["surface_temperature"],
            raw["surface_air_pressure"],
            huang_condensation_params(),
        )
        np.testing.assert_allclose(q_sfc, expected, rtol=1e-12, atol=0.0)
        assert np.all(q_sfc > 0.01)


def test_earth_surface_humidity_is_huang():
    with planet("earth"):
        ocean, raw = _sea_slab_state(290.0, 101325.0)
        diagnostics, outputs = ocean.array_call(raw, TIMESTEP)
        q_sfc = diagnostics["surface_specific_humidity"]
        expected = huang_q_sat(
            outputs["surface_temperature"],
            raw["surface_air_pressure"],
            huang_condensation_params(),
        )
        np.testing.assert_allclose(q_sfc, expected, rtol=1e-12, atol=0.0)

        rd = get_constant("gas_constant_of_dry_air", "J/kg/degK")
        rv = get_constant("gas_constant_of_vapor_phase", "J/kg/degK")
        buck = calculate_q_sat(
            outputs["surface_temperature"], raw["surface_air_pressure"], rd, rv
        )
        rel_diff = np.abs(q_sfc - buck) / buck
        # calculate_q_sat uses (T - 273.0) + enhancement factor (~1.56% above Huang at 290 K).
        assert np.all(rel_diff < 0.02)


@pytest.mark.parametrize(
    "planet_name,ts_val,ps_val",
    [("earth", 290.0, 101325.0), ("titan", 93.5, 1.467e5)],
)
def test_jax_matches_numpy(planet_name, ts_val, ps_val):
    with planet(planet_name):
        ocean, raw = _sea_slab_state(ts_val, ps_val)
        diag_np, _ = ocean.array_call(raw, TIMESTEP)
        diag_jx, _ = ocean.array_call(_to_jax(raw), TIMESTEP)
        np.testing.assert_allclose(
            np.asarray(diag_jx["surface_specific_humidity"]),
            diag_np["surface_specific_humidity"],
            rtol=1e-12,
            atol=0.0,
        )
