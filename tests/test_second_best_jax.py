"""SecondBEST on JAX: the NumPy results, in ``build_column_model`` and in ``build_gcm``."""
from datetime import datetime, timedelta

import numpy as np
import pytest
import sympl

jax = pytest.importorskip("jax")
jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp  # noqa: E402

import climt  # noqa: E402
from climt import CoupledSurface, SecondBEST, Surface  # noqa: E402
from tests.test_second_best_water import (  # noqa: E402
    CONVECTIVE,
    GROUNDS,
    ICE,
    LIQUID,
    STRATIFORM,
    crossing,
    hard_states,
    humid_night,
    methane_state,
    raw_state,
    seconds,
)

pytestmark = pytest.mark.jax

STRINGS = ("area_type", "soil_type")
START = datetime(2000, 1, 1)


@pytest.fixture(autouse=True)
def dataarray_backend():
    previous = sympl.get_backend()
    sympl.set_backend(sympl.DataArrayBackend())
    yield
    sympl.set_backend(previous)


def split(state):
    return ({k: jnp.asarray(v) for k, v in state.items() if k not in STRINGS},
            {k: state[k] for k in STRINGS})


def jitted(component, state, dt):
    """``array_call`` under ``jax.jit``, with the types of the cells and of the soil static."""
    traced, static = split(state)
    return jax.jit(lambda s: component.array_call({**s, **static}, seconds(dt)))(traced)


def assert_same(component, state, dt):
    for expected, actual in zip(component.array_call(state, seconds(dt)), jitted(component, state, dt)):
        assert set(expected) == set(actual)
        for name, value in expected.items():
            assert isinstance(actual[name], jax.Array), name
            # what is near 0 is so by cancellation: a flux in the units of a flux, a rate in those of a rate
            size = {"W": 1e-10, "m s^-1": 1e-19, "m^3/m^3": 1e-15}.get(units(component, name), 0.0)
            np.testing.assert_allclose(np.asarray(actual[name]), value, rtol=1e-11, atol=size, err_msg=name)


def units(component, name):
    found = {**component.diagnostic_properties, **component.output_properties}[name]["units"]
    return "W" if found == "W m^-2" else found


@pytest.mark.parametrize("soil_water", ["prognostic", "fixed"])
@pytest.mark.parametrize("soil_type", ["clay", "sand"])
@pytest.mark.parametrize("frozen", [False, True])
def test_jax_equals_numpy(soil_water, soil_type, frozen):
    component = SecondBEST(soil_water=soil_water)
    state = hard_states(4)
    porosity = {"clay": 0.6, "sand": 0.33}[soil_type]
    share = np.random.default_rng(5).uniform(0, 1, state[ICE].shape) if frozen else 0.0
    if frozen:
        share[:, :3] = 1.0
    state["soil_type"][:] = soil_type
    state[LIQUID] = np.random.default_rng(6).uniform(0, 1, state[ICE].shape) * (1 - share) * porosity
    state[ICE] = share * porosity + 0 * state[ICE]
    state["soil_temperature"] += (268.0 if frozen else 295.0) - state["soil_temperature"].mean()
    for dt in (600.0, 3600.0):
        assert_same(component, state, dt)


@pytest.mark.parametrize("options", [{"implicit_surface_flux": False}, {"air_response": True}, {"drains": False}])
def test_jax_equals_numpy_with_every_option(options):
    state = hard_states(7)
    ncol = state["surface_temperature"].size
    rng = np.random.default_rng(8)
    state["air_response_resistance_to_surface_flux"] = rng.uniform(0, 50, ncol)
    state["air_temperature_response_to_surface_flux"] = rng.uniform(-1, 1, ncol)
    state["specific_humidity_response_to_surface_flux"] = rng.uniform(-1e-3, 1e-3, ncol)
    assert_same(SecondBEST(**options), state, 1800.0)


@pytest.mark.parametrize("ground", GROUNDS)
def test_jax_equals_numpy_with_dew(ground):
    for options in ({}, {"soil_water": "fixed"}, {"implicit_surface_flux": False}):
        assert_same(SecondBEST(**options), humid_night(**GROUNDS[ground]), 600.0)
    for night in (True, False):
        assert_same(SecondBEST(), crossing(night, **{LIQUID: 0.2}), 3600.0)


@pytest.mark.parametrize("ground", GROUNDS)
def test_gradients_are_finite_where_the_potential_evaporation_is_zero(ground):
    """Air exactly as moist as saturation at the ground, where the efficiency jumps."""
    from climt._core.saturation_jax import huang_q_sat_and_slope_jax
    from climt._core.saturation import saturation_params

    state = humid_night(**GROUNDS[ground])
    traced, static = split(state)
    saturated = huang_q_sat_and_slope_jax(traced["surface_temperature"], traced["surface_air_pressure"],
                                          saturation_params())[0]
    for options in ({}, {"soil_water": "fixed"}, {"implicit_surface_flux": False}):
        component = SecondBEST(**options)

        def end(humidity, liquid, skin):
            fields = {**traced, **static, "specific_humidity": humidity + 0 * traced["specific_humidity"],
                      LIQUID: liquid, "surface_temperature": skin}
            diagnostics, new = component.array_call(fields, seconds(600.0))
            return new["surface_temperature"].sum() + diagnostics["surface_upward_latent_heat_flux"].sum()

        for humidity in (saturated, saturated * (1 + 1e-15), saturated * (1 - 1e-15)):
            value, gradient = jax.value_and_grad(end, argnums=(0, 1, 2))(
                humidity, traced[LIQUID], traced["surface_temperature"])
            assert np.isfinite(value) and all(np.isfinite(part).all() for part in gradient)


def test_jax_equals_numpy_with_methane():
    climt.load_atmospheric_properties("titan")
    try:
        assert_same(SecondBEST(), methane_state(), 600.0)
    finally:
        climt.reset_atmospheric_properties()


@pytest.mark.parametrize("n", [1, 20])
def test_jax_equals_numpy_on_other_soil_grids(n):
    assert_same(SecondBEST(), hard_states(9, n=n), 600.0)


def test_mixed_grid_passes_other_cells_through():
    state = hard_states(2)
    sea = np.arange(60) % 5 == 0
    state["area_type"] = np.where(sea, "sea", "land")
    state["soil_type"] = np.where(sea, "", state["soil_type"])      # never read
    for name in set(state) - set(STRINGS):
        where = (sea,) if state[name].ndim == 1 or "flux_in_air" in name else (slice(None), sea)
        state[name][where] = np.nan
    component = SecondBEST()
    assert_same(component, state, 600.0)
    diagnostics, new = jitted(component, state, 600.0)
    for name, value in new.items():
        value = np.asarray(value)
        assert np.isnan(value[..., sea]).all() and np.isfinite(value[..., ~sea]).all(), name
    for name, value in diagnostics.items():
        value = np.asarray(value)
        assert np.isfinite(value[~sea]).all(), name
        own = name in ("evaporation_rate", "runoff_rate", "subsurface_runoff_rate", "surface_evaporation_efficiency",
                       "surface_upward_latent_heat_flux", "surface_upward_sensible_heat_flux")
        assert (value[sea] == 0).all() if own else np.isnan(value[sea]).all(), name


def test_a_grid_without_land_is_passed_through():
    state = raw_state(ncol=3)
    state["area_type"][:] = "sea"
    diagnostics, new = jitted(SecondBEST(), state, 600.0)
    for name, value in new.items():
        np.testing.assert_array_equal(np.asarray(value), state[name])
    assert float(jnp.abs(diagnostics["evaporation_rate"]).max()) == 0.0
    assert np.isnan(np.asarray(diagnostics["surface_roughness_length"])).all()


def test_list_member_without_a_kernel_is_named():
    class SnowyAlbedo(climt.BareSoilAlbedo):
        has_jax_kernel = False

    component = SecondBEST(diagnostics=[climt.SoilProperties(), climt.SurfaceLayerDrag(), SnowyAlbedo()])
    component.array_call(raw_state(), seconds(600))
    with pytest.raises(NotImplementedError, match="SecondBEST.*diagnostics.*SnowyAlbedo"):
        jitted(component, raw_state(), 600.0)


def test_another_array_call_does_not_inherit_the_claim_to_run_on_jax():
    for parent in (climt.SoilProperties, climt.BareSoilAlbedo):
        class Mine(parent):
            def array_call(self, state):
                return super().array_call(state)

        assert parent.has_jax_kernel and not Mine.has_jax_kernel


def test_gradient_of_temperature_to_initial_soil_water_is_finite():
    """A day with rain on wet, dry, full and frozen soil."""
    component = SecondBEST()
    state = hard_states(3)
    traced, static = split(state)

    def last_temperature(liquid):
        def step(s, _):
            _, new = component.array_call({**s, **static}, seconds(1800))
            return {**s, **new}, None
        final, _ = jax.lax.scan(step, {**traced, LIQUID: liquid}, None, length=48)
        return final["surface_temperature"].sum()

    gradient = np.asarray(jax.jit(jax.grad(last_temperature))(traced[LIQUID]))
    assert np.isfinite(gradient).all()
    assert (gradient[-1] < 0).any()                 # a wetter top layer evaporates more and stays cooler


# --- in the builders ------------------------------------------------------------------------------

def _column(rain=0.0, nx=1):
    """Warm land under a boundary layer that takes the flux of the surface, with fixed radiation and rain."""
    boundary_layer = climt.StableBoundaryLayer(surface_fluxes="external")
    land = SecondBEST()
    surface = CoupledSurface([Surface(land, "land", fluxes="model")])
    grid = climt.get_grid(nx=nx, ny=1, nz=12, n_soil_interface_levels=20)
    state = climt.get_default_state([boundary_layer, land], grid_state=grid)
    for name, value in {
            "area_type": "land", LIQUID: 0.35, "soil_temperature": 292.0, "surface_temperature": 292.0,
            "air_temperature": 290.0, "specific_humidity": 6e-3, "eastward_wind": 7.0,
            "downwelling_shortwave_flux_in_air": 400.0, "upwelling_shortwave_flux_in_air": 80.0,
            "downwelling_longwave_flux_in_air": 330.0, "upwelling_longwave_flux_in_air": 410.0,
            CONVECTIVE: rain, STRATIFORM: 1e-7}.items():
        state[name].values[...] = value
    state["time"] = START
    state.update(surface.prime(state, recompute=True))
    return state, [boundary_layer], surface


def _column_model(backend, rain=0.0):
    state, steppers, surface = _column(rain)
    return climt.build_column_model(state, timestep=timedelta(minutes=30), steppers=steppers, surface=surface,
                                    backend=backend)


def test_builds_in_a_column_model():
    """48 steps with 60 mm/day of convective rain, JAX against numba."""
    models = [_column_model(backend, rain=60.0) for backend in ("numba", "jax")]
    start = np.asarray(models[0].state[LIQUID]).copy()
    for model in models:
        model.run(48, outputs=["surface_temperature"])
    reference, compiled = (model.state for model in models)
    assert set(reference) - set(compiled) == set(STRINGS)          # static, not part of the traced state
    for name in compiled:
        value = reference[name]
        if name.startswith(("interface_residual", "surface_energy_closure")):       # round-off, not a result
            continue
        value = np.asarray(value)
        np.testing.assert_allclose(np.asarray(compiled[name]), value, rtol=1e-8,
                                   atol=1e-12 * np.nanmax(np.abs(value), initial=0.0), err_msg=name)
    assert np.asarray(compiled[LIQUID])[-1].max() > start[-1].max()                 # the rain arrived


def test_column_model_closes_water():
    """The state of the model holds the rates of every step: rain in, and what the reported rates take out."""
    model = _column_model("jax", rain=60.0)
    out = model.run(48, outputs=[LIQUID, ICE, "evaporation_rate", "runoff_rate", "subsurface_runoff_rate"])
    fields = {name: np.asarray(out.arrays[name]) for name in (LIQUID, ICE, "evaporation_rate", "runoff_rate",
                                                       "subsurface_runoff_rate")}
    store = (fields[LIQUID] + fields[ICE]).reshape(48, 20).sum(axis=1) * 2.0 / 19.0
    rain = 60.0e-3 / 86400.0 + 1e-7
    lost = sum(fields[name].reshape(48) for name in ("evaporation_rate", "runoff_rate", "subsurface_runoff_rate"))
    np.testing.assert_allclose(np.diff(store), (rain - lost[1:]) * 1800.0, rtol=0, atol=1e-12)


def test_restart_is_bit_for_bit():
    whole, first, second = (_column_model("jax", rain=20.0) for _ in range(3))
    whole.run(20, outputs=["surface_temperature"])
    first.run(9, outputs=["surface_temperature"])
    second.restore(first.checkpoint())
    second.run(11, outputs=["surface_temperature"])
    for name, value in whole.state.items():
        np.testing.assert_array_equal(np.asarray(second.state[name]), np.asarray(value), err_msg=name)


def test_builds_in_a_gcm():
    """31 x 16, land in half of the cells, four steps."""
    pytest.importorskip("gfs_dynamical_core.jax.pure_step")
    from gfs_dynamical_core.component_jax import GFSDynamicsJAX

    grid = climt.get_grid(nx=31, ny=16, nz=10, n_soil_interface_levels=8)
    boundary_layer, land = climt.StableBoundaryLayer(surface_fluxes="external"), SecondBEST()
    ocean = climt.CodronOcean(ekman=False, gent_mcwilliams=False, diffusion=False, convective_adjustment=False)
    surface = CoupledSurface([Surface(ocean, "sea"), Surface(land, "land", fluxes="model")])
    state = climt.get_default_state([GFSDynamicsJAX], grid_state=grid)
    for component in (boundary_layer, land, ocean):
        for name, field in climt.get_default_state([component], grid_state=grid).items():
            state.setdefault(name, field)
    state["area_type"].values[...] = "sea"
    state["area_type"].values[:, ::2] = "land"
    is_land = state["area_type"].values.astype(str) == "land"
    height = np.asarray(state["air_pressure"].values)
    state["air_temperature"].values[...] = np.maximum(288.0 * (height / 101325.0) ** 0.19, 200.0)
    state["specific_humidity"].values[...] = 0.008 * (height / 101325.0) ** 3
    state["eastward_wind"].values[...] = 5.0
    state["surface_temperature"].values[...] = 290.0
    state["soil_temperature"].values[...] = 290.0
    state["downwelling_shortwave_flux_in_air"].values[...] = 300.0
    state[STRATIFORM].values[...] = 1e-6
    state["time"] = START
    state.update(surface.prime(state, recompute=True))
    start = np.array(state[LIQUID].values)
    model = climt.build_gcm(state, timestep=timedelta(minutes=20), surface=surface, backend="jax",
                            tendency_components=[sympl.TimeDifferencingWrapper(boundary_layer)])
    model.run(4, outputs=["surface_temperature"])
    for name in ("air_temperature", "eastward_wind", "specific_humidity", "surface_temperature",
                 "surface_upward_latent_heat_flux", "evaporation_rate"):
        assert np.isfinite(np.asarray(model.state[name])).all(), name
    axis = model.specs[LIQUID].dims.index("soil_interface_levels")
    liquid = np.moveaxis(np.asarray(model.state[LIQUID]), axis, 0)
    before = np.moveaxis(start, list(climt.get_default_state([land], grid_state=grid)[LIQUID].dims).index(
        "soil_interface_levels"), 0)
    np.testing.assert_array_equal(liquid[:, ~is_land], before[:, ~is_land])
    assert (liquid[-1][is_land] > before[-1][is_land]).all()
    assert liquid[:, is_land].min() >= 0 and liquid[:, is_land].max() <= 0.6
    assert abs(float(model.state["interface_residual"])) < 1e-9
