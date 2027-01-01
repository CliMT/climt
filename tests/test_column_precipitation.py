"""Adams-Bashforth columns: the rain that reaches the ground is the water the air loses."""
from datetime import timedelta

import numpy as np
import pytest
import sympl

import climt
from climt import CoupledSurface, SecondBEST, Surface

CONVECTIVE = "convective_precipitation_rate"
STEP = 600.0
WEIGHTS = {1: (1.0,), 2: (1.5, -0.5), 3: (23 / 12, -4 / 3, 5 / 12), 4: (55 / 24, -59 / 24, 37 / 24, -3 / 8)}


@pytest.fixture(autouse=True)
def dataarray_backend():
    sympl.set_backend(sympl.DataArrayBackend())


def backend_ready(backend):
    if backend == "jax":
        jax = pytest.importorskip("jax")
        jax.config.update("jax_enable_x64", True)
    return backend


def land_column(backend, **kwargs):
    """Emanuel convection over warm wet land, whose soil keeps what does not run off."""
    convection, condensation = climt.EmanuelConvectionPython(), climt.HuangCondensation()
    boundary_layer = climt.StableBoundaryLayer(surface_fluxes="external")
    land = SecondBEST(drains=False)
    surface = CoupledSurface([Surface(land, "land", fluxes="model")])
    state = climt.get_default_state([boundary_layer, land, convection, condensation],
                                    grid_state=climt.get_grid(nx=1, ny=1, nz=25, n_soil_interface_levels=10))
    p = np.asarray(state["air_pressure"].values) / 1e5
    for name, value in {
            "area_type": "land", "soil_liquid_water_content": 0.3, "soil_temperature": 303.0,
            "surface_temperature": 303.0, "eastward_wind": 5.0,
            "air_temperature": np.maximum(300.0 * p ** 0.19, 200.0), "specific_humidity": 0.018 * p ** 3,
            "downwelling_shortwave_flux_in_air": 500.0, "upwelling_shortwave_flux_in_air": 80.0,
            "downwelling_longwave_flux_in_air": 400.0, "upwelling_longwave_flux_in_air": 460.0}.items():
        state[name].values[...] = value
    state.update(surface.prime(state, recompute=True))
    return climt.build_column_model(state, timestep=timedelta(seconds=STEP), tendency_components=[convection],
                                    steppers=[condensation, boundary_layer], surface=surface,
                                    backend=backend, **kwargs)


@pytest.mark.parametrize("backend", ["numba", "jax"])
@pytest.mark.parametrize("kwargs", [dict(time_stepping="euler"), dict(order=2), dict(order=3), dict(order=4)],
                         ids=["euler", "order 2", "order 3", "order 4"])
def test_water_of_soil_and_air_closes_in_every_step(backend, kwargs):
    """The soil's gain is the air's loss to 1e-6 kg m^-2 (round-off of Emanuel's own budget) in 72 steps with
    9 mm of rain. With the rain of the last call alone it was off by up to 0.35 kg m^-2 in a step."""
    model = land_column(backend_ready(backend), **kwargs)
    names = ["specific_humidity", "soil_liquid_water_content", "soil_ice_content", "evaporation_rate",
             "runoff_rate", "subsurface_runoff_rate", CONVECTIVE]
    before = {name: np.asarray(model.state[name]).reshape(1, -1) for name in names}
    after = model.run(72, outputs=names).arrays
    f = {name: np.concatenate([before[name], np.asarray(after[name]).reshape(72, -1)]) for name in names}
    layer_mass = -np.diff(np.asarray(model.state["air_pressure_on_interface_levels"]).ravel()) / 9.80665
    air = np.diff(f["specific_humidity"] @ layer_mass)
    soil = np.diff((f["soil_liquid_water_content"] + f["soil_ice_content"]).sum(axis=1)) * 2.0 / 9.0 * 1000.0
    ran_off = (f["runoff_rate"] + f["subsurface_runoff_rate"])[1:, 0] * 1000.0 * STEP
    # the boundary layer gives the air the evaporation of the step before
    under_way = np.diff(f["evaporation_rate"][:, 0]) * 1000.0 * STEP
    assert f[CONVECTIVE][1:].sum() / 86400.0 * STEP > 5.0
    np.testing.assert_allclose(air + soil + ran_off + under_way, 0.0, atol=1e-6)


class Shower(sympl.TendencyComponent):
    """Turns vapour into rain at a rate that is the wind, mm/day."""
    input_properties = {"eastward_wind": {"dims": ["mid_levels", "*"], "units": "m s^-1"}}
    tendency_properties = {"eastward_wind": {"units": "m s^-2"}}
    diagnostic_properties = {CONVECTIVE: {"dims": ["*"], "units": "mm day^-1"},
                             "count_of_calls": {"dims": ["*"], "units": "dimensionless"}}
    has_jax_kernel = True

    def array_call(self, state):
        wind = state["eastward_wind"]
        return {"eastward_wind": -2e-4 * wind}, {CONVECTIVE: wind[0], "count_of_calls": wind[1]}


@pytest.mark.parametrize("backend", ["numba", "jax"])
@pytest.mark.parametrize("order", [1, 2, 3, 4])
def test_rain_has_the_weights_of_the_tendencies(backend, order):
    """Also in the first steps, of lower order. Other diagnostics stay those of the step's own call."""
    component = Shower()
    state = climt.get_default_state([component], grid_state=climt.get_grid(nx=1, ny=1, nz=4))
    state["eastward_wind"].values[...] = 10.0
    model = climt.build_column_model(state, timestep=timedelta(seconds=STEP), tendency_components=[component],
                                     order=order, backend=backend_ready(backend))
    out = model.run(8, outputs=["eastward_wind", CONVECTIVE, "count_of_calls"]).arrays
    wind = np.concatenate([[10.0], np.asarray(out["eastward_wind"])[:, 0].ravel()])      # before each step
    for step in range(8):
        weights = WEIGHTS[min(order, step + 1)]
        expected = sum(w * wind[step - lag] for lag, w in enumerate(weights))
        np.testing.assert_allclose(np.asarray(out[CONVECTIVE])[step], expected, rtol=1e-13)
        np.testing.assert_array_equal(np.asarray(out["count_of_calls"])[step], wind[step])
    # so the rain is the water that left: here a fixed multiple of the change of the wind
    np.testing.assert_allclose(np.diff(wind), -2e-4 * STEP * np.asarray(out[CONVECTIVE]).ravel(), rtol=1e-12)


@pytest.mark.parametrize("backend", ["numba", "jax"])
def test_restart_is_bit_for_bit(backend):
    whole, first, second = (land_column(backend_ready(backend)) for _ in range(3))
    for model, steps in ((whole, 20), (first, 9)):
        model.run(steps, outputs=["surface_temperature"])
    second.restore(first.checkpoint())
    second.run(11, outputs=["surface_temperature"])
    for name, value in whole.state.items():
        np.testing.assert_array_equal(np.asarray(second.state[name]), np.asarray(value), err_msg=name)


def test_checkpoint_without_the_rain_of_earlier_steps_is_refused():
    model = land_column("numba")
    model.run(3, outputs=["surface_temperature"])
    checkpoint = model.checkpoint()
    for step in checkpoint["history"]:
        del step[CONVECTIVE]
    with pytest.raises(ValueError, match=CONVECTIVE):
        model.restore(checkpoint)
