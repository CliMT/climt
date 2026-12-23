"""JAX kernel of SimCloud: parity with the NumPy reference ``simcloud_core``,
gradients with respect to the traced numeric parameters, and component
dispatch."""
import os

import numpy as np
import pytest

jax = pytest.importorskip("jax")
pytestmark = pytest.mark.jax
jax.config.update("jax_enable_x64", True)

import jax.numpy as jnp  # noqa: E402
import xarray as xr  # noqa: E402

from climt import SimCloud  # noqa: E402
from climt._components.simcloud.component import (  # noqa: E402
    SimCloudParams, simcloud_core)
from climt._core.saturation import huang_q_sat  # noqa: E402

SMOKE_STATE = os.path.join(os.path.dirname(__file__), "data", "simcloud_smoke_state.nc")
OUTPUTS = ("cloud_fraction", "qcl", "qci", "liquid_fraction", "q_sat")
# Every SimCloudParams number the kernel uses (reff_liq and reff_ice are read
# by the component only).
KERNEL_NUMBERS = ("linear_a_surf", "linear_a_top", "linear_power", "p_ref",
                  "qv_surface", "qv_surface_lowcloud", "freezedry_power",
                  "park_a", "park_b", "T_min", "T_max", "qcl_val")
# Weights of liquid and ice in the gradient-test loss. They differ, so T_min
# and T_max also act through the phase split.
LIQUID_WEIGHT, ICE_WEIGHT = 1.0, 0.4


def random_columns(n=500, nz=24, seed=0):
    """``n`` seeded random columns, level 0 lowest. About half have a
    temperature jump of 2-12 K low down (marine inversions), relative
    humidity is 0.3-1.1, omega has either sign and 70 % are ocean."""
    params = SimCloud().params
    rng = np.random.default_rng(seed)
    ps = rng.uniform(9.6e4, 1.03e5, n)
    sigma = np.linspace(1.0, 0.002, nz + 1)[:, None]
    p_int = sigma * ps
    p = 0.5 * (p_int[:-1] + p_int[1:])
    t_surface = rng.uniform(240.0, 305.0, n)
    temperature = np.maximum(t_surface * (p / ps) ** 0.19, rng.uniform(195.0, 215.0, n))
    temperature = temperature + rng.normal(0.0, 1.0, temperature.shape)
    level = np.arange(nz)[:, None]
    k_jump = rng.integers(1, 5, n)
    jump = np.where(rng.random(n) < 0.5, rng.uniform(2.0, 12.0, n), 0.0)
    temperature = temperature + np.where(level >= k_jump, jump * np.exp(-(level - k_jump) / 3.0), 0.0)
    relative_humidity = rng.uniform(0.3, 1.1, temperature.shape)
    q = relative_humidity * huang_q_sat(temperature, p, params)
    omega = rng.normal(0.0, 0.1, temperature.shape)
    is_ocean = rng.random(n) < 0.7
    return dict(p=p, p_int=p_int, T=temperature, q=q, ps=ps, omega=omega, is_ocean=is_ocean)


def smoke_columns():
    """SimCloud's inputs from the end of a 32x16 AMIP smoke run, as columns."""
    with xr.open_dataset(SMOKE_STATE) as ds:
        def column(name):
            values = np.asarray(ds[name].values)
            return values.reshape(values.shape[0], -1) if values.ndim == 3 else values.ravel()
        return dict(p=column("air_pressure"), p_int=column("air_pressure_on_interface_levels"),
                    T=column("air_temperature"), q=column("specific_humidity"),
                    ps=column("surface_air_pressure"),
                    omega=column("lagrangian_tendency_of_air_pressure"),
                    is_ocean=column("area_type").astype(str) == "sea")


def reference(cols, params, use_omega=True):
    return simcloud_core(cols["p"], cols["p_int"], cols["T"], cols["q"], cols["ps"], params,
                         omega=cols["omega"] if use_omega else None, is_ocean=cols["is_ocean"])


def jax_kernel(cols, params, use_omega=True, **overrides):
    from climt._components.simcloud.kernels_jax import simcloud_jax, split_parameters
    constants, numbers = split_parameters(params)
    numbers = numbers._replace(**overrides)
    args = {k: (v if k == "is_ocean" else jnp.asarray(v)) for k, v in cols.items()}
    return simcloud_jax(args["p"], args["p_int"], args["T"], args["q"], args["ps"],
                        numbers, constants, omega=args["omega"] if use_omega else None,
                        is_ocean=args["is_ocean"])


def stratocumulus_columns(cols, params, use_omega=True):
    """Number of columns where marine stratocumulus raises the cloud fraction."""
    with_sc = reference(cols, params, use_omega)["cloud_fraction"]
    without = reference(cols, params._replace(do_add_stratocumulus=False), use_omega)["cloud_fraction"]
    return int(np.sum(np.any(with_sc > without, axis=0)))


def assert_parity(cols, params, use_omega=True):
    """Every output within 1e-12 of simcloud_core, relative where it exceeds 1.

    Only q_sat exceeds 1: near the model top (2.5 hPa in the smoke state)
    p - (1 - epsilon) e_s nearly cancels before its floor of 1 Pa binds, and
    q_sat of 100-700 "kg/kg" carries the round-off of e_s amplified ~100 times
    (2.6e-14 relative, 5e-12 absolute)."""
    expected = reference(cols, params, use_omega)
    got = jax_kernel(cols, params, use_omega)
    assert set(got) == set(expected)
    for name in OUTPUTS:
        assert isinstance(got[name], jax.Array), name
        error = np.abs(np.asarray(got[name]) - expected[name])
        bound = 1e-12 * np.maximum(1.0, np.abs(expected[name]))
        assert np.all(error <= bound), (name, np.max(error / bound))


def grid_mean_water_path(cols, params, **overrides):
    """Sum over cells of cloud_fraction * (w_l qcl + w_i qci) * dp / g, kg m^-2.

    The in-cloud qcl and qci depend on cloud fraction only through the gate
    cloud_fraction > 0; weighting by cloud fraction makes the loss continuous
    there."""
    out = jax_kernel(cols, params, **overrides)
    dp = jnp.abs(jnp.diff(jnp.asarray(cols["p_int"]), axis=0))
    water = LIQUID_WEIGHT * out["qcl"] + ICE_WEIGHT * out["qci"]
    return jnp.sum(out["cloud_fraction"] * water * dp / params.g)


# --- parity --------------------------------------------------------------------

@pytest.mark.parametrize("use_omega", [True, False])
@pytest.mark.parametrize("stratocumulus", [True, False])
def test_parity_random_columns(use_omega, stratocumulus):
    cols = random_columns()
    params = SimCloud().params._replace(do_add_stratocumulus=stratocumulus)
    assert np.any(cols["omega"] > 0) and np.any(cols["omega"] < 0)
    assert np.any(cols["is_ocean"]) and not np.all(cols["is_ocean"])
    if stratocumulus:
        assert stratocumulus_columns(cols, params, use_omega) > 20
    assert_parity(cols, params, use_omega)


def test_parity_saved_state():
    assert os.path.getsize(SMOKE_STATE) < 2_000_000
    cols = smoke_columns()
    assert cols["p"].shape == (28, 512)
    params = SimCloud().params
    assert stratocumulus_columns(cols, params) > 20
    assert_parity(cols, params)


@pytest.mark.parametrize("use_omega", [True, False])
def test_parity_titan_stratocumulus_inversion(use_omega):
    """Titan (is_water=False, T ~ 92 K) with a sharp low-level inversion exercises
    _romps_lcl without clamping surface air temperature to the 200 K water floor."""
    from climt import load_atmospheric_properties, reset_atmospheric_properties

    load_atmospheric_properties("titan")
    try:
        params = SimCloud().params
        assert not params.is_water
        nz, n = 12, 4
        ps = np.full(n, 1.467e5)
        sigma = np.linspace(1.0, 0.1, nz + 1)[:, None]
        p_int = sigma * ps
        p = 0.5 * (p_int[:-1] + p_int[1:])
        T = np.maximum(92.0 * (p / ps) ** 0.11, 70.0)
        level = np.arange(nz)[:, None]
        # Sharp low-level inversion well below 200 K that clears dth_dp * 100 < -0.05.
        T = T + np.where(level >= 2, 10.0 * np.exp(-(level - 2) / 3.0), 0.0)
        assert float(T[0].max()) < 100.0
        # High surface RH keeps zlcl below the 2750 m ELF scale height under Titan's
        # low gravity (1.352 m/s^2) while leaving low_cld strictly inside (0, 1).
        rh = np.where(level == 0, 0.95, 0.5)
        q = rh * huang_q_sat(T, p, params)
        omega = np.full(T.shape, 0.05)
        is_ocean = np.ones(n, dtype=bool)
        cols = dict(p=p, p_int=p_int, T=T, q=q, ps=ps, omega=omega, is_ocean=is_ocean)

        assert stratocumulus_columns(cols, params, use_omega) == n
        assert_parity(cols, params, use_omega)
    finally:
        reset_atmospheric_properties()


# --- gradients -------------------------------------------------------------------

# The loss is piecewise smooth (clips) and jumps where a column's level nearest
# 700 hPa changes with p_ref. With seed 0 the p_ref difference straddles such a
# jump and the T_min difference a cloud-fraction clip; seed 1 crosses neither.
GRADIENT_SEED = 1


@pytest.mark.parametrize("name", KERNEL_NUMBERS)
def test_grad_matches_finite_difference(name):
    cols = random_columns(seed=GRADIENT_SEED)
    params = SimCloud().params
    value = float(getattr(params, name))

    def loss(x):
        return grid_mean_water_path(cols, params, **{name: x})

    grad = float(jax.grad(loss)(value))
    h = 1e-5 * abs(value)
    fd = (float(loss(value + h)) - float(loss(value - h))) / (2 * h)
    assert grad != 0.0 and fd != 0.0, (grad, fd)
    assert abs(grad - fd) <= 1e-5 * abs(fd), (grad, fd, abs(grad - fd) / abs(fd))


@pytest.mark.parametrize("columns", [random_columns, smoke_columns])
def test_grad_is_finite(columns):
    """Finite gradients with respect to temperature, humidity and every number,
    including land columns, columns without an inversion and saturated air."""
    from climt._components.simcloud.kernels_jax import simcloud_jax, split_parameters
    cols = columns()
    params = SimCloud().params
    constants, numbers = split_parameters(params)
    p, p_int, ps, omega = (jnp.asarray(cols[k]) for k in ("p", "p_int", "ps", "omega"))
    dp = jnp.abs(jnp.diff(p_int, axis=0))

    def loss(temperature, q, numbers):
        out = simcloud_jax(p, p_int, temperature, q, ps, numbers, constants,
                           omega=omega, is_ocean=cols["is_ocean"])
        water = LIQUID_WEIGHT * out["qcl"] + ICE_WEIGHT * out["qci"]
        return jnp.sum(out["cloud_fraction"] * water * dp / params.g)

    q = np.array(cols["q"])
    q[0, ::7] = 2.0 * huang_q_sat(cols["T"][0, ::7], cols["p"][0, ::7], params)  # saturated surface air
    grads = jax.grad(loss, argnums=(0, 1, 2))(jnp.asarray(cols["T"]), jnp.asarray(q), numbers)
    for leaf in jax.tree_util.tree_leaves(grads):
        assert np.all(np.isfinite(np.asarray(leaf)))
    assert np.any(np.asarray(grads[0]) != 0.0) and np.any(np.asarray(grads[1]) != 0.0)


# --- parameters and component --------------------------------------------------------

def test_split_parameters():
    from climt._components.simcloud.kernels_jax import split_parameters
    params = SimCloud().params
    constants, numbers = split_parameters(params)
    hash(constants)
    assert set(numbers._fields) == set(KERNEL_NUMBERS) | {"reff_liq", "reff_ice"}
    assert set(constants._fields) | set(numbers._fields) == set(SimCloudParams._fields)
    assert constants.do_add_stratocumulus is True


def test_no_recompile_when_numbers_change():
    from climt._components.simcloud.kernels_jax import _simcloud
    cols = random_columns(n=20)
    params = SimCloud().params
    grid_mean_water_path(cols, params, qcl_val=0.18).block_until_ready()
    before = _simcloud._cache_size()
    grid_mean_water_path(cols, params, qcl_val=0.25, park_a=1.1).block_until_ready()
    assert _simcloud._cache_size() == before


@pytest.mark.parametrize("use_omega", [True, False])
def test_component_selects_jax(use_omega):
    assert SimCloud.has_jax_kernel
    # array_call sees what sympl's __call__ hands it: '*' dims flattened to columns.
    with xr.open_dataset(SMOKE_STATE) as ds:
        raw = {}
        for name in SimCloud.input_properties:
            values = np.asarray(ds[name].values)
            raw[name] = values.reshape(values.shape[0], -1) if values.ndim == 3 else values.ravel()
    simcloud = SimCloud(use_omega=use_omega)
    expected = simcloud.array_call(raw)
    got = simcloud.array_call({k: (v if k == "area_type" else jnp.asarray(v))
                               for k, v in raw.items()})
    assert set(got) == set(expected)
    for name in expected:
        assert isinstance(got[name], jax.Array), name
        np.testing.assert_allclose(np.asarray(got[name]), np.asarray(expected[name]),
                                   rtol=0, atol=1e-12, err_msg=name)
    assert np.any(np.asarray(got["cloud_area_fraction_in_atmosphere_layer"]) > 0)


def test_nan_column_propagates_like_reference():
    """A NaN temperature column gives NaN cloud fraction in the low-cloud levels, as in
    simcloud_core, rather than a finite low cloud."""
    params = SimCloud().params
    cols = random_columns(n=4)
    cols["T"] = cols["T"].copy()
    cols["T"][:, 1] = np.nan
    expected = reference(cols, params)["cloud_fraction"][:, 1]
    got = np.asarray(jax_kernel(cols, params)["cloud_fraction"])[:, 1]
    np.testing.assert_array_equal(np.isnan(got), np.isnan(expected))
    assert np.any(np.isnan(expected))
