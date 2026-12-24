"""Emanuel convection transports every tracer registered with ``sympl.register_tracer``."""
import copy
from datetime import timedelta

import numpy as np
import pytest
from sympl import DataArray, get_constant, register_tracer

import climt
from climt._components.emanuel import pure_python_v3
from climt._core.condensibles import compute_qs
from tests.test_emanuel_detrainment import _make_convective_state

DT = timedelta(minutes=15)
CLOUD = ("cloud_liquid_water_mixing_ratio", "cloud_ice_mixing_ratio")
#: One tracer climt knows and two it does not, one of them in other units.
UNITS = {CLOUD[0]: "kg/kg", "dye_mixing_ratio": "kg/kg", "dust_mixing_ratio": "g/kg"}
CONVECTION = [
    pytest.param(climt.EmanuelConvection, id="fortran", marks=pytest.mark.skipif(
        not climt.has_fortran_extensions(), reason="climt-fortran not available")),
    pytest.param(climt.EmanuelConvectionPython, id="python"),
]

pytestmark = pytest.mark.usefixtures("empty_tracer_registry")


def _register(names):
    for name in names:
        register_tracer(name, UNITS.get(name, "kg/kg"))


def _set_tracer(state, name, values):
    state[name] = DataArray(values, dims=state["air_pressure"].dims, attrs={"units": UNITS.get(name, "kg/kg")})


def _convect(component, state):
    """Run on a copy: the Fortran component updates the state's cloud_base_mass_flux in place."""
    return component(copy.deepcopy(state), DT)


def _values(array, state):
    return array.transpose(*state["air_pressure"].dims).values


def _column_mass(values, state):
    p = state["air_pressure_on_interface_levels"].values
    return np.sum(values * (p[:-1] - p[1:]), axis=0) / get_constant("gravitational_acceleration", "m s^-2")


@pytest.mark.parametrize("convection", CONVECTION)
@pytest.mark.parametrize("count", (1, 3))
def test_every_registered_tracer_is_transported_and_conserved(convection, count):
    names = tuple(UNITS)[:count]
    _register(names)
    component = convection()
    state = _make_convective_state()
    for i, name in enumerate(names):
        layer = np.zeros(state["air_pressure"].shape)
        layer[i] = 1.0 + i     # each tracer in one layer of its own
        _set_tracer(state, name, layer)
    tendencies, _ = component(state, DT)
    for name in names:
        assert tendencies[name].attrs["units"] == UNITS[name] + " s^-1"
        tendency = _values(tendencies[name], state)
        gained = _column_mass(np.abs(tendency), state)
        assert np.all(gained > 0.0), name
        assert np.all(np.abs(_column_mass(tendency, state)) < 1e-12 * gained), name


@pytest.mark.parametrize("convection", CONVECTION)
def test_a_tracer_is_transported_as_the_wind_is(convection):
    # The scheme carries wind and tracers in the same air, and then takes the
    # fraction 0.7 (the momentum transfer coefficient) of the wind's tendency away.
    _register(["dye_mixing_ratio"])
    component = convection()
    state = _make_convective_state()
    _set_tracer(state, "dye_mixing_ratio", state["eastward_wind"].values.copy())
    tendencies, _ = component(state, DT)
    wind = _values(tendencies["eastward_wind"], state)
    assert np.all(np.abs(wind).max(axis=0) > 1e-5)
    np.testing.assert_allclose(
        (1.0 - 0.7) * _values(tendencies["dye_mixing_ratio"], state), wind, rtol=1e-9, atol=1e-16)


@pytest.mark.parametrize("convection", CONVECTION)
def test_a_uniform_tracer_stays_uniform(convection):
    _register(["dye_mixing_ratio"])
    component = convection()
    state = _make_convective_state()
    _set_tracer(state, "dye_mixing_ratio", np.ones(state["air_pressure"].shape))
    tendencies, _ = component(state, DT)
    assert np.abs(tendencies["eastward_wind"].values).max() > 1e-5     # it convects
    assert np.abs(tendencies["dye_mixing_ratio"].values).max() < 1e-15


@pytest.mark.parametrize("convection", CONVECTION)
def test_tracers_do_not_change_the_other_outputs(convection):
    without = convection()
    state = _make_convective_state()
    tendencies, diagnostics = _convect(without, state)
    assert set(tendencies) == {"air_temperature", "specific_humidity", "northward_wind", "eastward_wind"}
    _register(UNITS)
    component = convection()
    for name in UNITS:
        _set_tracer(state, name, state["specific_humidity"].values.copy())
    tendencies_with, diagnostics_with = _convect(component, state)
    assert set(tendencies_with) == set(tendencies) | set(UNITS)
    for before, after in ((tendencies, tendencies_with), (diagnostics, diagnostics_with)):
        for name in before:
            np.testing.assert_array_equal(after[name].values, before[name].values, err_msg=name)


@pytest.mark.parametrize("convection", CONVECTION)
def test_cloud_water_is_both_detrained_and_transported(convection):
    # The tendency of a cloud tracer is the source that detrain_condensate=True
    # gives plus the transport of the cloud water already there.
    source, _ = convection(detrain_condensate=True)(_make_convective_state(), DT)
    _register(CLOUD)
    state = _make_convective_state()
    for name in CLOUD:
        _set_tracer(state, name, 0.1 * state["specific_humidity"].values)
    transport, _ = _convect(convection(), state)
    both, _ = _convect(convection(detrain_condensate=True), state)
    for name in CLOUD:
        assert np.abs(source[name].values).max() > 0.0
        assert np.abs(transport[name].values).max() > 0.0
        np.testing.assert_allclose(
            _values(both[name], state), _values(source[name], state) + _values(transport[name], state),
            rtol=1e-12, atol=1e-22)


@pytest.mark.parametrize("convection", CONVECTION)
def test_a_tracer_registered_too_late_is_an_error(convection):
    component = convection()
    state = _make_convective_state()
    _register(["dye_mixing_ratio"])
    with pytest.raises(RuntimeError, match="dye_mixing_ratio.*before"):
        component(state, DT)


@pytest.mark.parametrize("convection", CONVECTION)
def test_humidity_registered_as_a_tracer_is_transported_once(convection):
    # GFSDynamicalCore allows it: specific humidity is always its first tracer.
    state = _make_convective_state()
    expected, _ = _convect(convection(), state)
    register_tracer("specific_humidity", "kg/kg")
    tendencies, _ = _convect(convection(), state)
    np.testing.assert_array_equal(
        tendencies["specific_humidity"].values, expected["specific_humidity"].values)


def _kernel_case(steps_of_mass_flux=0.05):
    """Raw arrays (nlev, ncol), pressures in hPa, and two tracers, (nlev, 2, ncol)."""
    component = climt.EmanuelConvectionPython()
    state = _make_convective_state()
    raw = {name: np.ascontiguousarray(state[name].values[:, 0, :], dtype=np.float64) for name in (
        "air_temperature", "specific_humidity", "eastward_wind", "northward_wind",
        "air_pressure", "air_pressure_on_interface_levels")}
    raw["air_pressure"] /= 100.0
    raw["air_pressure_on_interface_levels"] /= 100.0
    q = raw["specific_humidity"]
    tracers = np.stack([0.1 * q, np.random.default_rng(0).uniform(size=q.shape)], axis=1)
    mass_flux = np.full(q.shape[1], steps_of_mass_flux)
    return component, raw, tracers, mass_flux


@pytest.mark.skipif(not climt.has_fortran_extensions(), reason="climt-fortran not available")
@pytest.mark.parametrize("detrain", (False, True))
def test_fortran_matches_numba(detrain):
    """The two kernels, given the same constants and saturation humidity."""
    from climt._core.fortran import load_extension

    fortran = load_extension("_emanuel_convection")
    component, raw, tracers, mass_flux = _kernel_case()
    t, q, u, v, p, ph = raw.values()
    nlev, ncol = t.shape
    par, cond = component._params, component._cond
    qs = compute_qs(t, p, cond, par.RD)
    expected = pure_python_v3._numpy_vectorized_convect(
        t, q, qs, u, v, p, ph, nlev, nlev - 3, 2, 900.0, mass_flux.copy(), tracers,
        component._per_column_params(ncol), cond, detrain_condensate=detrain)[-1]

    fortran.init_emanuel_convection(
        par.MINORIG, par.ELCRIT, par.TLCRIT, par.ENTP, par.SIGD, par.SIGS, par.OMTRAIN, par.OMTSNOW,
        par.COEFFR, par.COEFFS, par.CU, par.DTMAX, par.BETA, par.ALPHA, par.DAMP, par.CPD, cond.CPV,
        cond.CL, cond.RV, par.RD, cond.LV0, par.G, cond.ROWL, par.DELT0)
    scalars = [np.zeros(ncol) for _ in range(4)]
    tendencies = [np.zeros((ncol, nlev)) for _ in range(4)]
    dtracers = np.full((ncol, 2, nlev), np.nan)
    extra = dict(detrain_condensate=True, dql=np.zeros((ncol, nlev)), dqi=np.zeros((ncol, nlev))) if detrain else {}
    fortran.convect(
        nlev, ncol, nlev - 3, 2, 900.0, *(np.ascontiguousarray(x.T) for x in (t, q, qs, u, v, p, ph)),
        np.zeros(ncol, dtype=np.int32), *scalars, mass_flux.copy(), np.zeros(ncol), *tendencies,
        dtracers=dtracers, tracers=np.ascontiguousarray(tracers.transpose(2, 1, 0)), **extra)
    assert np.all(np.abs(expected).max(axis=0) > 0.0)
    actual = dtracers.transpose(2, 1, 0)
    # Fortran's single-precision literals leave differences of 3e-8, in the winds
    # too. Column 1 (dry_mid) has the difference in the lifted parcel that
    # test_emanuel_fortran_matches_numba_and_jax_with_detrain_on describes.
    for column, tolerance in ((0, 1e-6), (1, 2e-2), (2, 1e-6)):
        size = np.abs(expected[..., column]).max(axis=0)
        assert np.all(np.abs(actual - expected)[..., column].max(axis=0) < tolerance * size)


@pytest.mark.jax
@pytest.mark.parametrize("detrain", (False, True))
def test_jax_matches_numba(detrain):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    _register(CLOUD + ("dye_mixing_ratio",))
    _, raw, tracers, mass_flux = _kernel_case()
    component = climt.EmanuelConvectionPython(detrain_condensate=detrain)
    raw.update({"cloud_base_mass_flux": mass_flux, CLOUD[0]: tracers[:, 0], CLOUD[1]: 0.5 * tracers[:, 0],
                "dye_mixing_ratio": tracers[:, 1]})
    expected, _ = component.array_call(dict(raw), DT)
    tendencies, _ = component.array_call({k: jax.numpy.asarray(v) for k, v in raw.items()}, DT)
    assert set(tendencies) == set(expected)
    for name in CLOUD + ("dye_mixing_ratio",):
        assert isinstance(tendencies[name], jax.Array)
        assert np.all(np.abs(expected[name]).max(axis=0) > 0.0)
        np.testing.assert_allclose(np.asarray(tendencies[name]), expected[name], rtol=1e-9, atol=1e-16, err_msg=name)


@pytest.mark.jax
def test_jax_gradient_through_the_tracer_transport_is_finite():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    _register(["dye_mixing_ratio"])
    component, raw, tracers, mass_flux = _kernel_case()
    component = climt.EmanuelConvectionPython()
    state = {k: jax.numpy.asarray(v) for k, v in raw.items()}
    state["cloud_base_mass_flux"] = jax.numpy.asarray(mass_flux)

    def upper_gain(temperature, dye):
        tendencies, _ = component.array_call({**state, "air_temperature": temperature, "dye_mixing_ratio": dye}, DT)
        return tendencies["dye_mixing_ratio"][10:].sum()

    gradients = jax.grad(upper_gain, argnums=(0, 1))(state["air_temperature"], jax.numpy.asarray(tracers[:, 1]))
    for gradient in gradients:
        assert np.all(np.isfinite(gradient)) and np.abs(gradient).max() > 0.0
