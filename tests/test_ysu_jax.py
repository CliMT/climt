"""``climt.YSUBoundaryLayer`` on JAX arrays: equal to NumPy, differentiable, and
in the compiled column and GCM.

``tests/test_ysu_closure.py`` compares the closure alone.
"""
import functools
import pickle
from datetime import datetime

import numpy as np
import pytest
import sympl
from sympl import set_constant

jax = pytest.importorskip("jax")
jax.config.update("jax_enable_x64", True)

import jax.numpy as jnp  # noqa: E402

import climt  # noqa: E402
from climt._components.stable_boundary_layer.stability import StableBoundaryLayerParams  # noqa: E402
from climt._components.ysu_boundary_layer import closure as closure_module  # noqa: E402
from climt._components.ysu_boundary_layer import component as component_module  # noqa: E402
from climt._components.ysu_boundary_layer.interface import SENSIBLE_FLUX  # noqa: E402
from climt._components.ysu_boundary_layer.params import YSUParams  # noqa: E402
from climt._core.condensibles import get_condensible_constants  # noqa: E402
from climt._core.jax_support import JaxPrecisionError  # noqa: E402
from tests.jax_cases import PLANETS, planet  # noqa: E402
from tests.test_ysu_boundary_layer import (  # noqa: E402
    C_H,
    C_M,
    LATENT,
    SENSIBLE,
    STEP,
    _columns,
    _random_columns,
    _stable_columns,
)

pytestmark = [pytest.mark.jax, pytest.mark.usefixtures("empty_tracer_registry")]

MODES = ("bulk", "external", None)
START = datetime(2000, 1, 1)


def _to_jax(state):
    return {name: jnp.asarray(values) for name, values in state.items()}


def _component(mode):
    return climt.YSUBoundaryLayer(surface_fluxes=mode, report_air_response=mode == "external")


# ------------------------------------------------------------------ parity

@pytest.mark.parametrize("planet_name", PLANETS)
@pytest.mark.parametrize("mode", MODES)
def test_jax_is_numpy(planet_name, mode):
    """Every output, to 1e-12 of its value. The sensible heat flux is a difference of
    neighbouring temperatures near 300 K times c_p K / dz, so its round-off does not
    shrink with it: it gets 1e-9 W m^-2, of up to 600. The momentum fluxes are differences
    of neighbouring winds and get 1e-12 Pa, of up to 0.5: one bit in the starting winds and temperatures
    moves them by up to 2.5e-13, and some of GitHub's machines differ by 4e-14."""
    with planet(planet_name):
        component = _component(mode)
        for state in (_stable_columns(planet_name), _columns(planet_name)):
            expected = component.array_call(state, STEP)
            found = jax.jit(lambda state: component.array_call(state, STEP))(_to_jax(state))
            for found_part, expected_part in zip(found, expected):
                assert set(found_part) == set(expected_part)
                for name, values in expected_part.items():
                    assert isinstance(found_part[name], jax.Array)
                    atol = 1e-9 if name in (SENSIBLE_FLUX, SENSIBLE) else 1e-12 if "momentum_flux" in name else 1e-14
                    np.testing.assert_allclose(np.asarray(found_part[name]), values, rtol=1e-12, atol=atol, err_msg=name)


def test_a_registered_tracer_is_mixed_as_in_numpy():
    sympl.register_tracer("dye_mixing_ratio", "kg/kg")
    state = _columns()
    state["dye_mixing_ratio"] = state["specific_humidity"][::-1].copy()
    component = climt.YSUBoundaryLayer()
    _, expected = component.array_call(state, STEP)
    _, found = component.array_call(_to_jax(state), STEP)
    assert np.abs(expected["dye_mixing_ratio"] - state["dye_mixing_ratio"]).max() > 1e-6
    np.testing.assert_allclose(np.asarray(found["dye_mixing_ratio"]), expected["dye_mixing_ratio"], rtol=1e-12)


@pytest.mark.parametrize("diagnostics", (None, []))
def test_float32_is_refused(diagnostics):
    """Also without a drag component, which would refuse it by itself."""
    state = {**_columns(), C_M: np.full(4, 1e-3), C_H: np.full(4, 1e-3)}
    state = {name: jnp.asarray(values, dtype=jnp.float32) for name, values in state.items()}
    with pytest.raises(JaxPrecisionError):
        climt.YSUBoundaryLayer(diagnostics=diagnostics).array_call(state, STEP)


# -------------------------------------------------------------- parameters

def test_the_parameters_are_ysus_and_louis():
    component = climt.YSUBoundaryLayer(gustiness=2.0)
    louis = climt.StableBoundaryLayer(gustiness=2.0).jax_parameters()
    assert not set(YSUParams._fields) & set(StableBoundaryLayerParams._fields)      # one name, one meaning
    assert component.jax_parameters() == {**YSUParams()._asdict(), **louis}
    assert component.jax_constant_fields == climt.StableBoundaryLayer.jax_constant_fields
    with pytest.raises(ValueError, match="YSUBoundaryLayer does not declare 'nonsense'.*max_diffusivity.*lam"):
        component.with_jax_parameters({"nonsense": 1.0})


def _assert_same(found, expected):
    for found_part, expected_part in zip(found, expected):
        assert set(found_part) == set(expected_part)
        for name in expected_part:
            np.testing.assert_array_equal(found_part[name], expected_part[name], err_msg=name)


def test_new_parameters_make_a_new_component():
    state = _columns(wind=2.0)
    component = climt.YSUBoundaryLayer()
    before = component.array_call(state, STEP)
    _assert_same(component.with_jax_parameters(component.jax_parameters()).array_call(state, STEP), before)
    gusty = component.with_jax_parameters({"gust": 3.0, "max_diffusivity": 20.0})
    assert gusty.jax_parameters()["max_diffusivity"] == 20.0
    # gust is also the default drag's
    _assert_same(component.with_jax_parameters({"gust": 3.0}).array_call(state, STEP),
                 climt.YSUBoundaryLayer(gustiness=3.0).array_call(state, STEP))
    _assert_same(component.array_call(state, STEP), before)
    # a drag that the caller passed keeps its own
    given = climt.YSUBoundaryLayer(diagnostics=[climt.LouisDrag()]).with_jax_parameters({"gust": 3.0})
    np.testing.assert_array_equal(given.array_call(state, STEP)[0][C_H], before[0][C_H])


@pytest.mark.parametrize("values", (
    {"g": ("gravitational_acceleration", 5.0, "m s^-2")},
    {"Cp": ("heat_capacity_of_dry_air_at_constant_pressure", 1100.0, "J kg^-1 K^-1")},
    {"k": ("von_karman_constant", 0.35, "dimensionless")},
    {"Lv": ("latent_heat_of_vaporization_of_water", 2.2e6, "J kg^-1")},
    # eps_v = R_v / R_d - 1 follows from the other
    {"Rd": ("gas_constant_of_dry_air", 250.0, "J kg^-1 K^-1")},
), ids=lambda values: next(iter(values)))
def test_a_new_constant_reaches_every_part(values):
    """The scheme, Louis's K and the drag each hold a copy."""
    component = climt.YSUBoundaryLayer()
    (name, (constant, value, units)), = values.items()
    new = {name: value}
    if name == "Rd":
        new["eps_v"] = get_condensible_constants().Rv / value - 1.0
    state = _columns()
    found = component.with_jax_parameters(new).array_call(state, STEP)
    unchanged = component.array_call(state, STEP)
    assert any(np.any(part[name] != old[name]) for part, old in zip(found, unchanged) for name in part)
    previous = sympl.get_constant(constant, units)
    set_constant(constant, value, units)
    try:
        expected = climt.YSUBoundaryLayer().array_call(state, STEP)
    finally:
        set_constant(constant, previous, units)
    _assert_same(found, expected)


# --------------------------------------------------------------- gradients

def _one(state, column):
    return {name: values[..., column:column + 1] for name, values in state.items()}


def _calm():
    state = _one(_columns(), 1)
    return {**state, "eastward_wind": 0.0 * state["eastward_wind"], "northward_wind": 0.0 * state["northward_wind"]}


def _bone_dry():
    state = _one(_columns(latent=0.0), 1)
    return {**state, "specific_humidity": 0.0 * state["specific_humidity"],
            "surface_specific_humidity": 0.0 * state["surface_specific_humidity"]}


def _gale():
    """A gale over rough ground, under air whose virtual temperature hardly rises across the
    top of the layer: entrainment is as fast as the eddies."""
    state = _one(_columns(wind=40.0, jump=0.0, depth=150.0), 1)
    state["surface_roughness_length"][:] = 0.1
    state["air_temperature"][7:] -= 0.2
    return state


def _nearly_dry_layer():
    """Dry air in a layer below the top, which entrainment would empty in the step."""
    state = _one(_columns(sensible=300.0), 1)
    state["specific_humidity"][8] = 1e-5
    return state


#: Name, its raw state (40 layers, 1 column), and the surface-flux modes it is run in.
COLUMNS = {
    "convective": (lambda: _one(_columns(), 1), MODES),
    "stable": (lambda: _one(_columns(sensible=-20.0, latent=-5.0), 3), MODES),
    "calm": (_calm, MODES),
    "no surface flux": (lambda: _one(_columns(sensible=0.0, latent=0.0), 1), ("external", None)),
    "bone dry": (_bone_dry, MODES),
    "at the cap of the entrainment rate": (_gale, ("external",)),
    "limited by its vapour": (_nearly_dry_layer, ("external",)),
}


@functools.lru_cache(maxsize=None)
def _gradient_of_the_sum(mode):
    """d(sum(new T) + sum(new q)) in the state and the parameters, compiled once for all columns."""
    component = _component(mode)

    def loss(state, parameters):
        _, new = component.with_jax_parameters(parameters).array_call(state, STEP)
        return jnp.sum(new["air_temperature"]) + jnp.sum(new["specific_humidity"])

    return jax.jit(jax.grad(loss, argnums=(0, 1))), component.jax_parameters()


@pytest.mark.parametrize("column", COLUMNS)
def test_gradients_are_finite(column):
    make, modes = COLUMNS[column]
    for mode in modes:
        gradient, parameters = _gradient_of_the_sum(mode)
        in_state, in_parameters = gradient(_to_jax(make()), parameters)
        for name in ("air_temperature", "specific_humidity", "eastward_wind", "surface_temperature"):
            assert np.isfinite(in_state[name]).all(), (mode, name)
        assert set(in_parameters) == set(YSUParams._fields) | set(climt.StableBoundaryLayer().jax_parameters())
        for name, value in in_parameters.items():
            assert np.isfinite(value), (mode, name)
        assert np.abs(in_state["air_temperature"]).max() > 0.1


def test_gradients_are_finite_in_random_columns():
    """Each column's own gradient, since the loss is a sum over columns."""
    component = _component("external")

    def loss(state):
        _, new = component.array_call(state, STEP)
        return jnp.sum(new["air_temperature"]) + jnp.sum(new["specific_humidity"]) + jnp.sum(new["eastward_wind"])

    gradient = jax.jit(jax.grad(loss))(_to_jax(_random_columns(np.random.default_rng(3), 4000)))
    for name, values in gradient.items():
        assert np.isfinite(values).all(), name


def _branch(component, state):
    """Which alternatives the closure takes in a raw NumPy ``state``: what must not change
    between the two ends of a finite difference."""
    seen = {}

    def record(name, function):
        def call(*args, **kwargs):
            seen[name] = function(*args, **kwargs)
            if name == "closure":
                seen["free"] = args[9]
            return seen[name]
        return call

    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(component_module, "ysu_closure", record("closure", component_module.ysu_closure))
        for name in ("_convective_layer", "_entrainment_rate", "_limited_by_vapour"):
            patch.setattr(closure_module, name, record(name, getattr(closure_module, name)))
        component.array_call(state, STEP)
    layer, closure, params = seen["_convective_layer"], seen["closure"], component._params
    rate, limited = seen["_entrainment_rate"], seen["_limited_by_vapour"]
    largest = np.cbrt(layer.buoyant_cubed + params.entrainment_shear * layer.shear_cubed)
    return {
        "convective": layer.exists.tolist(), "layer above the top": layer.top.tolist(),
        "rate at its cap": np.isclose(rate, largest, rtol=1e-5).tolist(),       # 1/3 is 0.33333335 there
        "limited by vapour": (limited < rate).tolist(),
        "thermal at its limit": (layer.heat_excess == params.max_thermal_excess).tolist(),
        "K at its cap": [(K == params.max_diffusivity).tolist()
                         for K in (closure.K_heat, closure.K_scalar, closure.K_momentum)],
        "free air": (closure.K_heat == seen["free"]).tolist(),
    }


#: Weights of each layer and field in the loss, so that no change cancels in the sum.
_FIELDS = (("air_temperature", 1.0), ("specific_humidity", 1e3), ("eastward_wind", 1.0), ("northward_wind", 1.0))
_WEIGHTS = np.random.default_rng(0).uniform(-1.0, 1.0, (len(_FIELDS), 40, 1))


@functools.lru_cache(maxsize=None)
def _weighted_sum(mode="external"):
    """``(loss, gradient)`` of the component in the state and the parameters."""
    component = _component(mode)

    def loss(state, parameters):
        _, new = component.with_jax_parameters(parameters).array_call(state, STEP)
        return sum(scale * jnp.sum(weights * (new[name] - state[name]))
                   for (name, scale), weights in zip(_FIELDS, _WEIGHTS))

    return jax.jit(loss), jax.jit(jax.grad(loss, argnums=(0, 1)))


def _assert_slope(found, loss, state_and_parameters, x, step, rtol, atol=0.0, mode="external"):
    """``found`` is the slope at ``x`` of ``loss(*state_and_parameters(x))``, by a central
    difference that crosses no kink."""
    component, ends = _component(mode), []
    middle = _branch(component.with_jax_parameters(state_and_parameters(x)[1]), state_and_parameters(x)[0])
    for end in (x - step, x + step):
        state, parameters = state_and_parameters(end)
        assert _branch(component.with_jax_parameters(parameters), state) == middle
        ends.append(float(loss(_to_jax(state), parameters)))
    np.testing.assert_allclose(found, (ends[1] - ends[0]) / (2.0 * step), rtol=rtol, atol=atol)


def test_gradient_matches_finite_differences():
    state, parameters = COLUMNS["convective"][0](), _component("external").jax_parameters()

    def loss(state, parameters):
        _, new = _component("external").array_call(state, STEP)
        return jnp.sum(new["air_temperature"]) + jnp.sum(new["specific_humidity"])

    gradient = jax.grad(loss)(_to_jax(state), parameters)[SENSIBLE][0]
    assert gradient > 1e-3
    _assert_slope(gradient, jax.jit(loss), lambda flux: ({**state, SENSIBLE: np.array([flux])}, parameters),
                  x=100.0, step=0.1, rtol=1e-6)


#: What must act in each column, so that its gradient is the one that is tested.
ACTS = {
    "convective": {"convective": [True], "rate at its cap": [False], "limited by vapour": [False]},
    "stable": {"convective": [False]},
    "at the cap of the entrainment rate": {"convective": [True], "rate at its cap": [True]},
    "limited by its vapour": {"convective": [True], "limited by vapour": [True]},
}


@pytest.mark.parametrize("column", ACTS)
def test_gradients_match_finite_differences_in_every_branch(column):
    """In the humidity of the lowest layer, the heat flux, the surface temperature and
    every parameter. With K capped at 30 m^2 s^-1 the cap acts in the convective ones."""
    state = COLUMNS[column][0]()
    parameters = {**_component("external").jax_parameters(), "max_diffusivity": 30.0}
    branch = _branch(_component("external").with_jax_parameters(parameters), state)
    for what, expected in ACTS[column].items():
        assert branch[what] == expected, what
    loss, gradient = _weighted_sum()
    in_state, in_parameters = gradient(_to_jax(state), parameters)

    def with_humidity(q):
        humidity = state["specific_humidity"].copy()
        humidity[0] = q
        return {**state, "specific_humidity": humidity}, parameters

    q = state["specific_humidity"][0, 0]
    _assert_slope(in_state["specific_humidity"][0, 0], loss, with_humidity, q, 1e-5 * q, rtol=1e-5)
    for name in (SENSIBLE, LATENT, "surface_temperature"):
        x = state[name][0]
        _assert_slope(in_state[name][0], loss, lambda x: ({**state, name: np.array([x])}, parameters),
                      x, 1e-5 * abs(x), rtol=1e-5, atol=1e-9)
    for name, x in parameters.items():
        _assert_slope(in_parameters[name], loss, lambda x: (state, {**parameters, name: x}),
                      x, 1e-4 * x, rtol=1e-5, atol=1e-8 / x)
    if branch["convective"] == [True]:
        assert any(np.ravel(branch["K at its cap"]))
        assert abs(in_parameters["max_diffusivity"]) > 1e-6


def test_gradients_match_finite_differences_with_the_fluxes_of_the_bulk_formula():
    """In what acts through the implicit exchange with the ground, besides the closure: the
    surface temperature, Louis's ratio of the drag coefficients R, and the gustiness."""
    state = COLUMNS["convective"][0]()
    parameters = {**_component("bulk").jax_parameters(), "gust": 2.0}
    assert _branch(_component("bulk").with_jax_parameters(parameters), state)["convective"] == [True]
    loss, gradient = _weighted_sum("bulk")
    in_state, in_parameters = gradient(_to_jax(state), parameters)
    slopes = {"surface_temperature": in_state["surface_temperature"][0], "R": in_parameters["R"],
              "gust": in_parameters["gust"]}
    for name, found in slopes.items():
        def at(x):
            if name in state:
                return {**state, name: np.array([x])}, parameters
            return state, {**parameters, name: x}

        x = state[name][0] if name in state else parameters[name]
        assert abs(found * x) > 1e-3, name
        _assert_slope(found, loss, at, x, 1e-5 * x, rtol=1e-5, mode="bulk")


# ----------------------------------------------------- the compiled models

def _column_state(components, nz=20):
    state = climt.get_default_state(components, grid_state=climt.get_grid(nx=1, ny=1, nz=nz))
    sigma = state["air_pressure"].values / state["surface_air_pressure"].values[None]
    state["air_temperature"].values[:] = np.maximum(288.0 * sigma ** 0.19, 210.0)
    state["specific_humidity"].values[:] = 8e-3 * sigma ** 3
    state["eastward_wind"].values[:] = 5.0 + 10.0 * (1.0 - sigma)
    state["surface_temperature"].values[:] = 292.0
    state["surface_specific_humidity"].values[:] = 0.013
    state["time"] = START
    return state


def _column_model(backend, component=None):
    component = component or climt.YSUBoundaryLayer()
    return climt.build_column_model(_column_state([component]), timestep=STEP, steppers=[component], backend=backend)


def _assert_models_agree(found, expected):
    """Values to 1e-10; the fluxes between layers to 1e-8 of the largest."""
    assert set(found) == set(expected)
    for name, values in expected.items():
        values = np.asarray(values)
        if not np.issubdtype(values.dtype, np.floating):
            continue
        atol = 1e-12 if "due_to" not in name else 1e-8 * np.abs(values).max()
        np.testing.assert_allclose(np.asarray(found[name]), values, rtol=1e-10, atol=atol, err_msg=name)


def test_the_column_model_builder_runs_it():
    models = [_column_model(backend) for backend in ("jax", "numba")]
    before = np.array(models[1].state["air_temperature"])
    for model in models:
        model.run(10, outputs=["air_temperature"])
    assert np.abs(np.asarray(models[1].state["air_temperature"]) - before).max() > 0.5
    assert float(np.asarray(models[1].state["boundary_layer_height"]).squeeze()) > 200.0
    _assert_models_agree(models[0].state, models[1].state)
    assert set(models[0].params["YSUBoundaryLayer"]) == set(climt.YSUBoundaryLayer().jax_parameters())


def _gcm_state(component):
    from gfs_dynamical_core.component_jax import GFSDynamicsJAX

    grid = climt.get_grid(nx=31, ny=16, nz=10)
    state = climt.get_default_state([GFSDynamicsJAX], grid_state=grid)
    for name, value in climt.get_default_state([component], grid_state=grid).items():
        state.setdefault(name, value)
    sigma = state["air_pressure"].values / state["surface_air_pressure"].values[None]
    cos_lat = np.cos(np.deg2rad(state["latitude"].values))[None]
    state["air_temperature"].values[:] = np.maximum(285.0 * sigma ** 0.19, 210.0)
    state["specific_humidity"].values[:] = 6e-3 * sigma ** 3
    state["eastward_wind"].values[:] = 20.0 * cos_lat * (1.2 - sigma)
    state["surface_temperature"].values[:] = 270.0 + 25.0 * cos_lat[0]
    state["surface_specific_humidity"].values[:] = 8e-3
    state["time"] = START
    return state


def test_the_gcm_builder_runs_it():
    """Against the same dynamics with the component on NumPy arrays."""
    pytest.importorskip("gfs_dynamical_core.jax.pure_step")
    from gfs_dynamical_core.component_jax import GFSDynamicsJAX

    def wrapped():
        return sympl.TimeDifferencingWrapper(climt.YSUBoundaryLayer())

    state = _gcm_state(climt.YSUBoundaryLayer())
    model = climt.build_gcm(state, timestep=STEP, tendency_components=[wrapped()], backend="jax")
    dycore = GFSDynamicsJAX(tendency_component_list=[wrapped()])
    before = state["air_temperature"].values.copy()
    for _ in range(10):
        diagnostics, new = dycore(state, STEP)
        state.update(new)
        state.update(diagnostics)
        state["time"] += STEP
    model.run(10, outputs=["air_temperature"])
    assert model.time == state["time"]
    assert np.abs(state["air_temperature"].values - before).max() > 1.0
    _assert_models_agree(model.state, {
        name: state[name].to_units(model.specs[name].units).transpose(*model.specs[name].dims).values
        for name in model.state})


@pytest.mark.parametrize("builder", ("column", "gcm"))
def test_the_builders_refuse_the_fortran(builder):
    from climt._core import fortran
    if not fortran.fortran_status()["modules"].get("_ysu"):
        pytest.skip("climt_fortran._ysu is not installed")
    component = climt.YSUBoundaryLayerFortran()
    with pytest.raises((climt.CompileError, TypeError), match=r"YSUBoundaryLayer\b"):
        if builder == "column":
            _column_model("jax", component).run(1, outputs=["air_temperature"])
        else:
            pytest.importorskip("gfs_dynamical_core.jax.pure_step")
            climt.build_gcm(_gcm_state(component), timestep=STEP, backend="jax",
                            tendency_components=[sympl.TimeDifferencingWrapper(component)]
                            ).run(1, outputs=["air_temperature"])


@pytest.mark.parametrize("backend", ("jax", "numba"))
def test_restart_is_bit_for_bit(backend):
    """The component keeps nothing from one step to the next. ``tests/test_io_restart.py``
    restarts it through ``climt.io``."""
    unbroken, first, resumed = (_column_model(backend) for _ in range(3))
    unbroken.run(10, outputs=["air_temperature"])
    first.run(5, outputs=["air_temperature"])
    resumed.restore(pickle.loads(pickle.dumps(first.checkpoint())))
    resumed.run(5, outputs=["air_temperature"])
    assert resumed.time == unbroken.time
    for name in unbroken.state:
        np.testing.assert_array_equal(np.asarray(resumed.state[name]), np.asarray(unbroken.state[name]), err_msg=name)
