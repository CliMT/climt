"""Tests for ``StableBoundaryLayer(surface_fluxes='coupled')``."""
from datetime import timedelta

import numpy as np
import pytest
from sympl import get_constant

import climt
from climt._components.simcloud.condensation import (
    huang_condensation_params,
    huang_q_sat,
)
from climt._core.initialization import default_values
from climt._core.surface_fluxes import (
    LATENT_FLUX_CORRECTION,
    LATENT_FLUX_DERIVATIVE,
    SENSIBLE_FLUX_CORRECTION,
    SENSIBLE_FLUX_DERIVATIVE,
)

DT = timedelta(seconds=1200)
H = 0.01  # K, finite-difference step matching DQSAT_STEP


def _constants():
    return (
        get_constant("gravitational_acceleration", "m s^-2"),
        get_constant(
            "heat_capacity_of_dry_air_at_constant_pressure", "J kg^-1 K^-1"
        ),
        climt._core.condensibles.get_condensible_constants().Lv,
    )


def _dp(state):
    p_int = np.asarray(state["air_pressure_on_interface_levels"])
    p_int = p_int.reshape(p_int.shape[0], -1)
    return p_int[:-1] - p_int[1:]


def _make_base_state(comp, air_T=280.0, q=0.004, u=8.0, v=2.0, Ts=295.0, beta=1.0):
    state = climt.get_default_state([comp], grid_state=climt.get_grid(nz=25))
    np.asarray(state["air_temperature"])[:] = air_T
    np.asarray(state["specific_humidity"])[:] = q
    np.asarray(state["eastward_wind"])[:] = u
    np.asarray(state["northward_wind"])[:] = v
    np.asarray(state["surface_temperature"])[:] = Ts
    sat_params = huang_condensation_params()
    ps = np.asarray(state["surface_air_pressure"], dtype=np.float64)
    ts = np.asarray(state["surface_temperature"], dtype=np.float64)
    np.asarray(state["surface_specific_humidity"])[:] = huang_q_sat(
        ts, ps, sat_params
    )
    if "surface_evaporation_efficiency" in state:
        np.asarray(state["surface_evaporation_efficiency"])[:] = beta
    if SENSIBLE_FLUX_CORRECTION in state:
        np.asarray(state[SENSIBLE_FLUX_CORRECTION])[:] = 0.0
    if LATENT_FLUX_CORRECTION in state:
        np.asarray(state[LATENT_FLUX_CORRECTION])[:] = 0.0
    return state


def _integral_diff(new, old, name):
    g = _constants()[0]
    diff = np.asarray(new[name]) - np.asarray(old[name])
    diff = diff.reshape(diff.shape[0], -1)
    return np.sum(diff * _dp(old), axis=0) / g


def _to_raw(state, input_names, backend):
    def _flatten(name, arr):
        arr = np.asarray(arr, dtype=np.float64)
        if arr.ndim == 3:
            return arr.reshape(arr.shape[0], -1)
        return arr.reshape(-1)

    if backend == "jax":
        jax = pytest.importorskip("jax")
        jax.config.update("jax_enable_x64", True)
        import jax.numpy as jnp

        return {
            name: jnp.asarray(_flatten(name, state[name]))
            for name in input_names
        }
    return {name: _flatten(name, state[name]).copy() for name in input_names}


def test_correction_quantities_registered():
    for name in (SENSIBLE_FLUX_CORRECTION, LATENT_FLUX_CORRECTION):
        assert name in default_values
        entry = default_values[name]
        assert entry["value"] == 0.0
        assert entry["units"] == "W m^-2"
        assert entry["domain"] == "surface"


def test_coupled_mode_properties_and_simple_bl_rejects_coupled():
    comp = climt.StableBoundaryLayer(surface_fluxes="coupled")
    for name in (
        "surface_evaporation_efficiency",
        SENSIBLE_FLUX_CORRECTION,
        LATENT_FLUX_CORRECTION,
    ):
        assert name in comp.input_properties
        assert name not in comp.diagnostic_properties
    for name in (
        "surface_upward_sensible_heat_flux",
        "surface_upward_latent_heat_flux",
        SENSIBLE_FLUX_DERIVATIVE,
        LATENT_FLUX_DERIVATIVE,
    ):
        assert name in comp.diagnostic_properties
    with pytest.raises(ValueError):
        climt.SimpleBoundaryLayer(surface_fluxes="coupled")


@pytest.mark.parametrize(
    "backend",
    ["numpy", pytest.param("jax", marks=pytest.mark.jax)],
)
@pytest.mark.parametrize("diffuse", ["dry_static_energy", "temperature"])
def test_coupled_reduces_to_bulk(backend, diffuse):
    bulk = climt.StableBoundaryLayer(surface_fluxes="bulk", diffuse=diffuse)
    coupled = climt.StableBoundaryLayer(surface_fluxes="coupled", diffuse=diffuse)
    state_coupled = _make_base_state(coupled, beta=1.0)
    state_bulk = _make_base_state(bulk)
    for k in bulk.input_properties:
        np.asarray(state_bulk[k])[:] = np.asarray(state_coupled[k])

    raw_bulk = _to_raw(state_bulk, bulk.input_properties, backend)
    raw_coupled = _to_raw(state_coupled, coupled.input_properties, backend)

    diag_bulk, new_bulk = bulk.array_call(raw_bulk, DT)
    diag_coupled, new_coupled = coupled.array_call(raw_coupled, DT)

    for key in new_bulk:
        np.testing.assert_array_equal(
            np.asarray(new_coupled[key]), np.asarray(new_bulk[key])
        )
    for key in diag_bulk:
        np.testing.assert_array_equal(
            np.asarray(diag_coupled[key]), np.asarray(diag_bulk[key])
        )


@pytest.mark.parametrize(
    "backend",
    ["numpy", pytest.param("jax", marks=pytest.mark.jax)],
)
@pytest.mark.parametrize("beta", [1.0, 0.4, 0.0])
@pytest.mark.parametrize("diffuse", ["dry_static_energy", "temperature"])
def test_coupled_derivative_matches_finite_difference(backend, beta, diffuse):
    # Hold drag coefficients fixed (diagnostics=[]) because LouisDrag varies
    # C_h with Ri(T_s), whereas the reported derivatives hold conductance fixed.
    comp = climt.StableBoundaryLayer(
        surface_fluxes="coupled", diffuse=diffuse, diagnostics=[]
    )
    state = _make_base_state(comp, beta=beta)
    np.asarray(state["surface_drag_coefficient_for_momentum_in_air"])[:] = 2e-3
    np.asarray(state["surface_drag_coefficient_for_heat_in_air"])[:] = 2.5e-3
    np.asarray(state[SENSIBLE_FLUX_CORRECTION])[:] = 7.0
    np.asarray(state[LATENT_FLUX_CORRECTION])[:] = -3.0

    raw = _to_raw(state, comp.input_properties, backend)
    diag, _ = comp.array_call(raw, DT)

    raw_plus = dict(raw)
    raw_minus = dict(raw)
    raw_plus["surface_temperature"] = raw["surface_temperature"] + H
    raw_minus["surface_temperature"] = raw["surface_temperature"] - H
    diag_plus, _ = comp.array_call(raw_plus, DT)
    diag_minus, _ = comp.array_call(raw_minus, DT)

    fd_sh = (
        np.asarray(diag_plus["surface_upward_sensible_heat_flux"])
        - np.asarray(diag_minus["surface_upward_sensible_heat_flux"])
    ) / (2.0 * H)
    fd_lh = (
        np.asarray(diag_plus["surface_upward_latent_heat_flux"])
        - np.asarray(diag_minus["surface_upward_latent_heat_flux"])
    ) / (2.0 * H)

    got_sh = np.asarray(diag[SENSIBLE_FLUX_DERIVATIVE])
    got_lh = np.asarray(diag[LATENT_FLUX_DERIVATIVE])
    np.testing.assert_allclose(got_sh, fd_sh, rtol=1e-6, atol=0.0)
    if beta == 0.0:
        np.testing.assert_array_equal(got_lh, 0.0)
        np.testing.assert_array_equal(fd_lh, 0.0)
    else:
        np.testing.assert_allclose(got_lh, fd_lh, rtol=1e-6, atol=0.0)


@pytest.mark.parametrize(
    "backend",
    ["numpy", pytest.param("jax", marks=pytest.mark.jax)],
)
@pytest.mark.parametrize("diffuse", ["dry_static_energy", "temperature"])
@pytest.mark.parametrize("ch", [2.5e-3, 0.0])
def test_coupled_applies_correction(backend, diffuse, ch):
    _, cp, lv = _constants()
    dt = DT.total_seconds()
    corr_sh = 10.0
    corr_lh = 25.0

    comp = climt.StableBoundaryLayer(
        surface_fluxes="coupled", diffuse=diffuse, diagnostics=[]
    )
    state = _make_base_state(comp, beta=0.6)
    np.asarray(state["surface_drag_coefficient_for_momentum_in_air"])[:] = 2e-3
    np.asarray(state["surface_drag_coefficient_for_heat_in_air"])[:] = ch
    np.asarray(state[SENSIBLE_FLUX_CORRECTION])[:] = corr_sh
    np.asarray(state[LATENT_FLUX_CORRECTION])[:] = corr_lh

    raw = _to_raw(state, comp.input_properties, backend)
    diag, new = comp.array_call(raw, DT)
    dh = cp * _integral_diff(new, raw, "air_temperature")[0]
    dm = lv * _integral_diff(new, raw, "specific_humidity")[0]
    f_sh = float(np.asarray(diag["surface_upward_sensible_heat_flux"]).ravel()[0])
    f_lh = float(np.asarray(diag["surface_upward_latent_heat_flux"]).ravel()[0])

    # Upward-positive convention: ΔH_atm - F_up_reported * dt == +correction * dt.
    # Tolerance reflects float64 round-off of subtracting ~280 K profiles
    # (280 * eps * cp * ps / g ~ 6e-7 J m^-2), matching test_stable_boundary_layer.py.
    assert dh - f_sh * dt == pytest.approx(corr_sh * dt, rel=1e-10, abs=1e-8)
    assert dm - f_lh * dt == pytest.approx(corr_lh * dt, rel=1e-10, abs=1e-8)
    if ch == 0.0:
        assert f_sh == 0.0
        assert f_lh == 0.0
        assert dh == pytest.approx(corr_sh * dt, rel=1e-10, abs=1e-8)
        assert dm == pytest.approx(corr_lh * dt, rel=1e-10, abs=1e-8)


@pytest.mark.jax
@pytest.mark.parametrize("diffuse", ["dry_static_energy", "temperature"])
@pytest.mark.parametrize("beta", [1.0, 0.4, 0.0])
def test_coupled_numba_jax_parity(diffuse, beta):
    comp = climt.StableBoundaryLayer(surface_fluxes="coupled", diffuse=diffuse)
    state = _make_base_state(comp, beta=beta)
    np.asarray(state[SENSIBLE_FLUX_CORRECTION])[:] = 12.5
    np.asarray(state[LATENT_FLUX_CORRECTION])[:] = -8.0

    raw_np = _to_raw(state, comp.input_properties, "numpy")
    raw_jx = _to_raw(state, comp.input_properties, "jax")

    diag_np, new_np = comp.array_call(raw_np, DT)
    diag_jx, new_jx = comp.array_call(raw_jx, DT)

    assert set(new_jx) == set(new_np)
    assert set(diag_jx) == set(diag_np)
    for key in new_np:
        np.testing.assert_allclose(
            np.asarray(new_jx[key]), new_np[key], rtol=1e-12, atol=1e-12
        )
    for key in diag_np:
        np.testing.assert_allclose(
            np.asarray(diag_jx[key]), diag_np[key], rtol=1e-12, atol=1e-12
        )


def test_coupled_sympl_call_wrapper():
    comp = climt.StableBoundaryLayer(surface_fluxes="coupled")
    state = _make_base_state(comp, beta=0.7)
    np.asarray(state[SENSIBLE_FLUX_CORRECTION])[:] = 5.0
    np.asarray(state[LATENT_FLUX_CORRECTION])[:] = 10.0
    diags, new = comp(state, timestep=DT)
    for name in (
        "surface_upward_sensible_heat_flux",
        "surface_upward_latent_heat_flux",
        SENSIBLE_FLUX_DERIVATIVE,
        LATENT_FLUX_DERIVATIVE,
    ):
        assert name in diags
        assert np.all(np.isfinite(np.asarray(diags[name])))
    for name in new:
        assert np.all(np.isfinite(np.asarray(new[name])))
