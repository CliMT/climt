"""JAX path of BucketHydrology against the NumPy path."""
from datetime import timedelta

import numpy as np
import pytest

from climt import BucketHydrology, SurfaceLayerDrag

jax = pytest.importorskip("jax")
import jax.numpy as jnp  # noqa: E402

jax.config.update("jax_enable_x64", True)

DT = timedelta(seconds=1800)
AREA = np.array(["land"] * 8 + ["sea", "land_ice"] * 2)
N = len(AREA)


def make_state(num_layers, seed=0, area=AREA):
    """Raw arrays: dry, wet and overflowing cells on land, plus sea and land ice."""
    rng = np.random.default_rng(seed)
    n = len(area)

    def u(lo, hi, shape=(n,)):
        return rng.uniform(lo, hi, shape)

    state = {
        "downwelling_longwave_flux_in_air": u(200, 400, (n, 3)),
        "downwelling_shortwave_flux_in_air": u(0, 800, (n, 3)),
        "upwelling_longwave_flux_in_air": u(250, 450, (n, 3)),
        "upwelling_shortwave_flux_in_air": u(0, 200, (n, 3)),
        "surface_temperature": u(260, 310),
        "surface_material_density": u(1000, 3000),
        "soil_layer_thickness": u(0.1, 1.0),
        "heat_capacity_of_soil": u(800, 2000),
        "lwe_thickness_of_soil_moisture_content": u(0.0, 0.15),
        "convective_precipitation_rate": u(0, 2e-7),
        "stratiform_precipitation_rate": u(0, 2e-7),
        "specific_humidity": u(0.001, 0.01, (2, n)),
        "surface_specific_humidity": u(0.01, 0.02),
        "air_temperature": u(260, 300, (2, n)),
        "air_pressure": u(8e4, 1e5, (2, n)),
        "northward_wind": u(-10, 10, (2, n)),
        "eastward_wind": u(-10, 10, (2, n)),
        "area_type": area.copy(),
    }
    w = state["lwe_thickness_of_soil_moisture_content"]
    w[0] = 0.0                       # dry
    w[1] = 0.15                      # full
    w[2] = 0.1499999                 # overflowing under heavy rain
    state["convective_precipitation_rate"][1:3] = 1e-5
    if num_layers == 2:
        state["deep_soil_moisture_content"] = u(0.0, 0.5)
        state["deep_soil_moisture_content"][2] = 0.5
        state["deep_soil_temperature"] = u(270, 300)
    return state


def to_jax(state):
    return {k: v if k == "area_type" else jnp.asarray(v) for k, v in state.items()}


def jitted_call(component, state):
    """array_call inside jax.jit, with area_type static."""
    area = state["area_type"]
    traced = {k: jnp.asarray(v) for k, v in state.items() if k != "area_type"}
    return jax.jit(lambda s: component.array_call({**s, "area_type": area}, DT))(traced)


OPTIONS = [
    dict(num_layers=1),
    dict(num_layers=2),
    dict(num_layers=2, moisture_diffusion_timescale=3600.0,
         deep_drainage_timescale=86400.0, deep_layer_thickness_ratio=5.0),
    dict(num_layers=1, diagnostics=[SurfaceLayerDrag()]),
]


@pytest.mark.parametrize("options", OPTIONS)
def test_bucket_jax_matches_numpy(options):
    component = BucketHydrology(**options)
    state = make_state(options["num_layers"])
    state["surface_air_pressure"] = np.full(N, 1.01e5)
    state["surface_roughness_length"] = np.full(N, 0.01)
    expected = component.array_call(state, DT)
    actual = jitted_call(component, state)
    for exp, act in zip(expected, actual):
        assert set(exp) == set(act)
        for name in exp:
            assert isinstance(act[name], jax.Array)
            np.testing.assert_allclose(
                np.asarray(act[name]), exp[name], rtol=1e-10, atol=0, err_msg=name)


@pytest.mark.parametrize("num_layers", [1, 2])
def test_bucket_jax_closes_water_and_heat(num_layers):
    component = BucketHydrology(num_layers=num_layers)
    state = make_state(num_layers)
    diags, new = jitted_call(component, state)
    dt = DT.total_seconds()
    land = AREA == "land"

    w0 = state["lwe_thickness_of_soil_moisture_content"]
    dw = np.asarray(new["lwe_thickness_of_soil_moisture_content"]) - w0
    source = np.asarray(diags["precipitation_rate"] - diags["evaporation_rate"]) * dt
    mass = (state["surface_material_density"] * state["soil_layer_thickness"]
            * state["heat_capacity_of_soil"])
    heat = mass * (np.asarray(new["surface_temperature"]) - state["surface_temperature"])
    if num_layers == 2:
        dw += (np.asarray(new["deep_soil_moisture_content"])
               - state["deep_soil_moisture_content"])
        source -= np.asarray(diags["runoff_rate"]) * dt
        heat += 10.0 * mass * (np.asarray(new["deep_soil_temperature"])
                               - state["deep_soil_temperature"])
        closed = land
        assert np.any(np.asarray(diags["runoff_rate"]) > 0)
    else:
        # One layer reports no runoff: water above soil_moisture_max is lost.
        closed = land & (w0 + source < 0.15) & (w0 < 0.15)
        assert closed.sum() >= 3
    np.testing.assert_allclose(dw[closed], source[closed], rtol=1e-10, atol=1e-16)

    net = (state["downwelling_shortwave_flux_in_air"][:, 0]
           + state["downwelling_longwave_flux_in_air"][:, 0]
           - state["upwelling_shortwave_flux_in_air"][:, 0]
           - state["upwelling_longwave_flux_in_air"][:, 0]
           - np.asarray(diags["surface_upward_sensible_heat_flux"])
           - np.asarray(diags["surface_upward_latent_heat_flux"]))
    np.testing.assert_allclose(heat[land], net[land] * dt, rtol=1e-10)


@pytest.mark.parametrize("backend", ["numpy", "jax"])
def test_one_layer_overflow_leak_is_pinned(backend):
    # Known leak: water above soil_moisture_max is discarded, not reported as runoff.
    component = BucketHydrology(num_layers=1)
    state = make_state(1)
    if backend == "numpy":
        diags, new = component.array_call(state, DT)
    else:
        diags, new = jitted_call(component, state)
    land = AREA == "land"
    filled = (state["lwe_thickness_of_soil_moisture_content"]
              + np.asarray(diags["precipitation_rate"] - diags["evaporation_rate"])
              * DT.total_seconds())[land]
    leak = filled - np.asarray(new["lwe_thickness_of_soil_moisture_content"])[land]
    np.testing.assert_allclose(leak, np.maximum(filled - 0.15, 0.0), rtol=0, atol=1e-15)
    assert np.any(leak > 1e-3)


@pytest.mark.parametrize("num_layers", [1, 2])
def test_no_land_cells_is_inert(num_layers):
    component = BucketHydrology(num_layers=num_layers)
    state = make_state(num_layers, area=np.array(["sea", "land_ice"] * 6))
    with pytest.warns(UserWarning, match="no column with area_type"):
        diags, new = jitted_call(component, state)
    for name, value in new.items():
        np.testing.assert_array_equal(np.asarray(value), state[name], err_msg=name)
    for name, value in diags.items():
        assert np.all(np.isfinite(np.asarray(value))), name


@pytest.mark.parametrize("num_layers", [1, 2])
@pytest.mark.parametrize("fraction", [0.0, 1.0])
def test_gradient_with_respect_to_soil_moisture_is_finite(num_layers, fraction):
    component = BucketHydrology(num_layers=num_layers)
    state = make_state(num_layers)
    area = state.pop("area_type")
    state["lwe_thickness_of_soil_moisture_content"][:] = 0.15 * fraction
    names = ["lwe_thickness_of_soil_moisture_content"]
    if num_layers == 2:
        state["deep_soil_moisture_content"][:] = 0.5 * fraction
        names.append("deep_soil_moisture_content")
    traced = to_jax(state)

    def total(moisture):
        diags, new = component.array_call(
            {**traced, **moisture, "area_type": area}, DT)
        return sum(jnp.sum(v) for v in list(diags.values()) + list(new.values()))

    grads = jax.grad(total)({name: traced[name] for name in names})
    for name, grad in grads.items():
        assert np.all(np.isfinite(np.asarray(grad))), name
        assert np.any(np.asarray(grad) != 0), name


def test_bucket_has_jax_kernel_and_refuses_numpy_only_diagnostics():
    from climt import ConstantDrag

    class NumpyOnlyDrag(ConstantDrag):
        def array_call(self, state):        # NumPy only: no flag of its own
            return super().array_call(state)

    assert ConstantDrag.has_jax_kernel
    assert not NumpyOnlyDrag.has_jax_kernel

    assert BucketHydrology.has_jax_kernel
    component = BucketHydrology(diagnostics=[NumpyOnlyDrag()])
    with pytest.raises(NotImplementedError, match="diagnostics"):
        jitted_call(component, make_state(1))
