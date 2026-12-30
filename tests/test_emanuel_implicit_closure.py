"""``EmanuelConvectionPython(mass_flux_closure="implicit")``: the cloud-base mass flux is solved
with the instability that convection leaves at the end of the step."""
from datetime import timedelta

import numpy as np
import pytest
from sympl import register_tracer

from climt import EmanuelConvectionPython
from climt._components.emanuel import pure_python_v3
from climt._core.condensibles import compute_qs
from tests.jax_cases import emanuel_case
from tests.test_emanuel_detrainment import _make_convective_state

#: Emanuel's constants: damping, forcing (kg m^-2 s^-1 K^-1) and the step they were set for (s).
DAMP, FORCING, REFERENCE_STEP = 0.1, 0.01, 300.0
MASS_FLUX = "cloud_base_mass_flux"


def _raw_columns(warming=0.0):
    """Three convecting columns as array_call takes them, pressures in hPa. Their instability is
    23 to 33 K; warming the air above the lowest five levels brings it down."""
    state = _make_convective_state()
    raw = {name: np.array(state[name].values[:, 0], float) for name in (
        "air_temperature", "specific_humidity", "eastward_wind", "northward_wind",
        "air_pressure", "air_pressure_on_interface_levels")}
    raw["air_temperature"][5:] += warming
    raw["air_pressure"] /= 100.0
    raw["air_pressure_on_interface_levels"] /= 100.0
    raw[MASS_FLUX] = np.array([0.01, 0.03, 0.05])
    return raw


def _instability(raw, levels=None):
    """The closure's instability (K) of each column, and the levels ``(NK, ICB)`` of the lifted
    parcel and of cloud base it is taken at: the scheme's own choice unless given."""
    component = EmanuelConvectionPython()
    params, cond = component._params, component._cond
    T, q = raw["air_temperature"], raw["specific_humidity"]
    p, ph = raw["air_pressure"], raw["air_pressure_on_interface_levels"]
    qs = compute_qs(T, p, cond, params.RD)
    nlev, ncol = T.shape
    if levels is None:
        still = np.zeros(nlev)
        levels = [pure_python_v3._convect_functional_np(
            T[:, i], q[:, i], qs[:, i], still, still, p[:, i], ph[:, i], nlev, nlev - 3, 0,
            REFERENCE_STEP, 1.0, np.zeros((nlev, 0)), params, cond)[15:] for i in range(ncol)]
    return np.array([pure_python_v3._instability_at_np(
        T[:, i], q[:, i], qs[:, i], p[:, i], ph[:, i], *levels[i], nlev, params, cond)
        for i in range(ncol)]), levels


def _residual(closure, minutes):
    """Relative error of the backward-Euler step: the new mass flux against the one that the
    instability left at the end of the step gives."""
    raw = _raw_columns(warming=15.0)
    dt = minutes * 60.0
    tendencies, diagnostics = EmanuelConvectionPython(mass_flux_closure=closure).array_call(
        dict(raw), timedelta(minutes=minutes))
    _, levels = _instability(raw)
    after = {**raw, **{name: raw[name] + dt * tendencies[name]
                       for name in ("air_temperature", "specific_humidity")}}
    left, _ = _instability(after, levels)
    new = diagnostics[MASS_FLUX]
    expected = raw[MASS_FLUX] + dt / REFERENCE_STEP * (FORCING * left - DAMP * new)
    assert np.all(new > 0.0)
    return np.abs(expected - new) / new


def test_the_default_is_the_explicit_closure():
    raw = _raw_columns()
    default = EmanuelConvectionPython().array_call(dict(raw), timedelta(minutes=10))
    explicit = EmanuelConvectionPython(mass_flux_closure="explicit").array_call(
        dict(raw), timedelta(minutes=10))
    for ours, theirs in zip(default, explicit):
        for name in ours:
            np.testing.assert_array_equal(ours[name], theirs[name], err_msg=name)


def test_an_unknown_closure_is_an_error():
    with pytest.raises(ValueError, match="mass_flux_closure.*explicit.*implicit"):
        EmanuelConvectionPython(mass_flux_closure="semi-implicit")


@pytest.mark.parametrize("minutes", [1, 2])
def test_the_mass_flux_fits_the_instability_left_at_the_end_of_the_step(minutes):
    # The closure takes the instability to fall at a constant rate. These columns are far more
    # unstable than a climate's, so that holds for a couple of minutes only.
    assert np.all(_residual("implicit", minutes) < 0.01)
    assert np.all(_residual("explicit", minutes) > 0.3)


def test_a_short_step_gives_the_rate_equation():
    raw = _raw_columns()
    dt = 0.1
    _, diagnostics = EmanuelConvectionPython(mass_flux_closure="implicit").array_call(
        dict(raw), timedelta(seconds=dt))
    rate = (diagnostics[MASS_FLUX] - raw[MASS_FLUX]) / dt
    expected = (FORCING * _instability(raw)[0] - DAMP * raw[MASS_FLUX]) / REFERENCE_STEP
    np.testing.assert_allclose(rate, expected, rtol=1e-2)


def test_a_long_step_becomes_one_convective_adjustment():
    # Mass flux times step tends to a constant: the mass that removes the instability.
    component = EmanuelConvectionPython(mass_flux_closure="implicit")
    mass = [component.array_call(_raw_columns(), timedelta(days=days))[1][MASS_FLUX] * days
            for days in (10, 100)]
    assert np.all(mass[0] > 0.0)
    np.testing.assert_allclose(mass[0], mass[1], rtol=0.02)


def test_a_step_longer_than_the_damping_time_keeps_convection_going():
    # The explicit update takes away more than all of the old mass flux once the step passes
    # DELT0 / DAMP = 50 minutes. The implicit one keeps any column that is unstable convecting.
    raw = _raw_columns(warming=22.0)
    raw[MASS_FLUX] = np.full(3, 1.0)
    unstable = _instability(raw)[0] > 0.0
    assert unstable.any()
    flux = {closure: EmanuelConvectionPython(mass_flux_closure=closure).array_call(
        dict(raw), timedelta(minutes=60))[1][MASS_FLUX] for closure in ("explicit", "implicit")}
    assert np.all(flux["explicit"][unstable] == 0.0)
    assert np.all(flux["implicit"][unstable] > 0.0)


def test_a_stable_column_does_not_convect():
    _, state, _ = emanuel_case(profile="stable", as_jax=False)
    tendencies, diagnostics = EmanuelConvectionPython(mass_flux_closure="implicit").array_call(
        state, timedelta(minutes=30))
    assert np.all(diagnostics[MASS_FLUX] == 0.0)
    assert np.all(tendencies["air_temperature"] == 0.0)


@pytest.mark.parametrize("detrain", [False, True])
@pytest.mark.parametrize("minutes", [5, 30])
def test_water_enthalpy_and_tracers_are_conserved(empty_tracer_registry, minutes, detrain):
    register_tracer("dye_mixing_ratio", "kg/kg")
    component = EmanuelConvectionPython(mass_flux_closure="implicit", detrain_condensate=detrain)
    raw = _raw_columns()
    raw["dye_mixing_ratio"] = np.zeros_like(raw["air_pressure"])
    raw["dye_mixing_ratio"][:3] = 1.0
    tendencies, diagnostics = component.array_call(dict(raw), timedelta(minutes=minutes))
    ph, g = raw["air_pressure_on_interface_levels"], component._params.G
    mass = 100.0 * (ph[:-1] - ph[1:]) / g

    def column(x):
        return np.sum(x * mass, axis=0)

    dq = tendencies["specific_humidity"]
    ice = 0.0
    water = dq
    if detrain:
        ice = tendencies["cloud_ice_mixing_ratio"]
        water = dq + ice + tendencies["cloud_liquid_water_mixing_ratio"]
    rain = diagnostics["convective_precipitation_rate"] / 86400.0
    assert np.all(rain > 0.0)
    # Emanuel's scheme itself, whatever the closure, closes to 3e-11 kg m^-2 s^-1 here.
    np.testing.assert_allclose(column(water), -rain, rtol=1e-7)

    cond, cpd = component._cond, component._params.CPD
    T, q = raw["air_temperature"], raw["specific_humidity"]
    heat = (cpd * (1.0 - q) + cond.CPV * q) * tendencies["air_temperature"]
    latent = (cond.LV0 - (cond.CL - cond.CPV) * (T - cond.T_lv_ref)) * dq
    assert np.all(np.abs(column(heat + latent - component._lf * ice)) < 1e-10 * column(np.abs(heat)))

    dye = tendencies["dye_mixing_ratio"]
    assert np.all(np.abs(column(dye)) < 1e-12 * column(np.abs(dye)))
