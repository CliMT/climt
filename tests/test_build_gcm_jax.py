"""Tests for climt.build_gcm and JaxGCM."""

from datetime import datetime, timedelta

import numpy as np
import pytest
import sympl

jax = pytest.importorskip("jax")
pytest.importorskip("gfs_dynamical_core.jax.pure_step")
jax.config.update("jax_enable_x64", True)

import climt  # noqa: E402
from climt import CompileError, CoupledSurface, Surface  # noqa: E402
from gfs_dynamical_core.component_jax import GFSDynamicsJAX  # noqa: E402
from tests.column_demo_cases import (  # noqa: E402
    _SURFACE_PRESSURES,
    _SURFACE_TEMPERATURES,
    _unwrap_component,
    demo_components,
)
from tests.jax_cases import _PLANET_PROFILES, PLANETS, planet as planet_context  # noqa: E402

_FLOOR = {
    "earth": 271.2,
    "trappist1e": 271.2,
    "titan": 90.0,
}


@pytest.fixture(autouse=True)
def dataarray_backend():
    prev = sympl.get_backend()
    sympl.set_backend(sympl.DataArrayBackend())
    try:
        yield
    finally:
        sympl.set_backend(prev)


def _slab_ocean(planet):
    return climt.CodronOcean(
        ekman=False,
        gent_mcwilliams=False,
        diffusion=False,
        convective_adjustment=False,
        minimum_temperature=_FLOOR[planet],
    )


def _make_surface(planet, interval=timedelta(hours=1)):
    return CoupledSurface([
        Surface(_slab_ocean(planet), where="sea", fluxes="state", interval=interval),
    ])


def _gcm_state(planet, components, nx=79, ny=40, nz=25, with_ocean=False,
               start_time=datetime(2000, 1, 1, 0, 0)):
    cfg = _PLANET_PROFILES[planet]
    ps = _SURFACE_PRESSURES[planet]
    ts = _SURFACE_TEMPERATURES[planet]
    grid = climt.get_grid(nx=nx, ny=ny, nz=nz, p_surf_in_Pa=ps)

    physics_components = []
    for key in ("diagnostic_components", "tendency_components", "steppers"):
        physics_components.extend(_unwrap_component(c) for c in components.get(key, ()))
    state = climt.get_default_state([GFSDynamicsJAX], grid_state=grid)
    if physics_components:
        # sympl.combine_dims fails when mixing concrete (mid_levels, lat, lon)
        # with wildcard (*, mid_levels); build separately and fill missing keys.
        phys_state = climt.get_default_state(physics_components, grid_state=grid)
        for key, value in phys_state.items():
            if key not in state:
                state[key] = value
    state["time"] = start_time

    p = np.asarray(state["air_pressure"].to_units("Pa").values, dtype=np.float64)
    x = p / ps
    t_floor = 70.0 if planet == "titan" else 200.0
    state["air_temperature"].values[...] = np.maximum(ts * (x ** cfg["exp"]), t_floor)
    state["specific_humidity"].values[...] = cfg["q0"] * (x ** cfg["q_exp"])
    if "surface_temperature" in state:
        state["surface_temperature"].values[...] = ts
    if "area_type" in state:
        state["area_type"].values[...] = "sea"
    if "solar_zenith_angle" in state:
        state["solar_zenith_angle"].values[...] = np.deg2rad(60.0)
    if "flux_adjustment_for_earth_sun_distance" in state:
        state["flux_adjustment_for_earth_sun_distance"].values[...] = 0.5
    if "eastward_wind" in state:
        state["eastward_wind"].values[...] = 5.0
    if with_ocean:
        backend = sympl.get_backend()
        state["deep_ocean_temperature"] = backend.create_quantity(
            np.full((ny, nx), ts - 5.0, dtype=np.float64),
            name="deep_ocean_temperature",
            units="degK",
            dims=("lat", "lon"),
        )
    return state


@pytest.mark.jax
def test_one_gcm_step_matches_one_sympl_step():
    timestep = timedelta(minutes=30)
    with planet_context("earth"):
        gcm_components = demo_components("earth", cork=True, wrap_steppers=True)
        sympl_components = demo_components("earth", cork=True, wrap_steppers=True)
        gcm_state = _gcm_state("earth", gcm_components, nx=79, ny=40, nz=25)
        sympl_state = _gcm_state("earth", sympl_components, nx=79, ny=40, nz=25)

        gcm = climt.build_gcm(
            gcm_state,
            timestep=timestep,
            tendency_components=gcm_components["tendency_components"],
            backend="jax",
        )
        dycore = GFSDynamicsJAX(
            tendency_component_list=sympl_components["tendency_components"]
        )

        outs = tuple(gcm.state.keys())
        gcm.run(1, outputs=outs)
        sympl_diags, sympl_new = dycore(sympl_state, timestep)
        sympl_expected = dict(sympl_state)
        sympl_expected.update(sympl_new)
        sympl_expected.update(sympl_diags)
        sympl_expected["time"] = sympl_state["time"] + timestep

        assert gcm.time == sympl_expected["time"]
        assert gcm.step_index == 1
        assert "area_type" not in gcm.state
        # CORK SW JAX vs numba heating rates differ by ~2.8e-10 (matching
        # tests/test_column_model_jax.py:93, which uses atol=1e-9).
        cork_sw_heating = {
            "air_temperature_tendency_from_shortwave",
            "air_temperature_tendency_from_shortwave_per_band",
        }
        for name, value in gcm.state.items():
            assert isinstance(value, jax.Array), name
            spec = gcm.specs[name]
            ref = np.asarray(
                sympl_expected[name].to_units(spec.units).transpose(*spec.dims).values
            )
            atol = 1e-9 if name in cork_sw_heating else 1e-12
            np.testing.assert_allclose(
                np.asarray(value),
                ref,
                rtol=1e-10,
                atol=atol,
                err_msg=name,
            )


@pytest.mark.jax
@pytest.mark.parametrize("planet", PLANETS)
def test_one_day_with_the_slab_is_finite(planet):
    timestep = timedelta(minutes=30)
    with planet_context(planet):
        components = demo_components(planet, cork=True, wrap_steppers=True)
        state = _gcm_state(planet, components, nx=79, ny=40, nz=25, with_ocean=True)
        gcm = climt.build_gcm(
            state,
            timestep=timestep,
            tendency_components=components["tendency_components"],
            surface=_make_surface(planet, interval=timedelta(hours=1)),
            backend="jax",
        )
        res = gcm.run(
            48,
            outputs=["air_temperature", "surface_temperature", "specific_humidity"],
            output_every=6,
        )
        assert gcm.step_index == 48
        assert gcm.time == datetime(2000, 1, 2, 0, 0)
        assert len(res.times) == 8
        for name, value in gcm.state.items():
            arr = np.asarray(value)
            if np.issubdtype(arr.dtype, np.floating):
                assert np.all(np.isfinite(arr)), f"{planet}: non-finite values in {name}"
        ts = np.asarray(gcm.state["surface_temperature"])
        assert np.all(ts >= _FLOOR[planet]), f"{planet}: Ts min {ts.min()} < {_FLOOR[planet]}"
        for name, arr in res.arrays.items():
            assert np.all(np.isfinite(arr)), f"{planet}: non-finite record {name}"


@pytest.mark.jax
def test_run_function_starts_dynamics_from_the_given_state():
    """Without a carry, the dynamics start from the state passed in, not from the
    state the model was built with."""
    timestep = timedelta(minutes=30)
    with planet_context("earth"):
        components = demo_components("earth", cork=False, wrap_steppers=True)
        state = _gcm_state("earth", components, nx=31, ny=16)
        gcm = climt.build_gcm(
            state, timestep=timestep,
            tendency_components=components["tendency_components"], backend="jax",
        )
        gcm.run(2, outputs=["air_temperature"])
        # initial_carry() with no argument is the carry of the current state,
        # so f(gcm.state, p, gcm.initial_carry()) does not pair today's physics
        # with the dynamics of the day the model was built.
        for rebuilt in (gcm.initial_carry(gcm.state)["spec_state"],
                        gcm.initial_carry()["spec_state"]):
            for field in ("vorticity", "divergence", "temperature",
                          "log_surface_pressure", "tracers"):
                expected = np.asarray(getattr(gcm.carry["spec_state"], field))
                scale = max(float(np.max(np.abs(expected))), 1e-30)
                np.testing.assert_allclose(
                    np.asarray(getattr(rebuilt, field)), expected, rtol=0,
                    atol=1e-10 * scale, err_msg=field,
                )
        f = gcm.run_function(1, outputs=["eastward_wind", "air_temperature"])
        _, _, with_carry = f(gcm.state, gcm.params, gcm.carry)
        _, _, without = f(gcm.state, gcm.params)
        for name in ("eastward_wind", "air_temperature"):
            np.testing.assert_allclose(
                np.asarray(without[name]), np.asarray(with_carry[name]), rtol=1e-9, atol=1e-9
            )


@pytest.mark.jax
def test_two_runs_equal_one():
    timestep = timedelta(minutes=30)
    with planet_context("earth"):
        c1 = demo_components("earth", cork=True, wrap_steppers=True)
        c2 = demo_components("earth", cork=True, wrap_steppers=True)
        s1 = _gcm_state("earth", c1, nx=31, ny=16, nz=10, with_ocean=True)
        s2 = _gcm_state("earth", c2, nx=31, ny=16, nz=10, with_ocean=True)

        m1 = climt.build_gcm(
            s1,
            timestep=timestep,
            tendency_components=c1["tendency_components"],
            surface=_make_surface("earth", interval=timedelta(hours=1)),
            backend="jax",
        )
        m2 = climt.build_gcm(
            s2,
            timestep=timestep,
            tendency_components=c2["tendency_components"],
            surface=_make_surface("earth", interval=timedelta(hours=1)),
            backend="jax",
        )

        outs = ["air_temperature", "surface_temperature", "surface_air_pressure"]
        r1a = m1.run(2, outputs=outs)
        r1b = m1.run(2, outputs=outs)
        r2 = m2.run(4, outputs=outs)

        assert m1.time == m2.time
        assert m1.step_index == m2.step_index == 4
        for name in m1.state:
            np.testing.assert_allclose(
                np.asarray(m1.state[name]),
                np.asarray(m2.state[name]),
                rtol=0.0,
                atol=0.0,
                err_msg=name,
            )
        assert r1a.times + r1b.times == r2.times
        for name in outs:
            combined = np.concatenate([r1a.arrays[name], r1b.arrays[name]], axis=0)
            np.testing.assert_allclose(
                combined, r2.arrays[name], rtol=0.0, atol=0.0, err_msg=name
            )


@pytest.mark.jax
def test_steppers_refused():
    with planet_context("earth"):
        state = _gcm_state("earth", {}, nx=31, ny=16, nz=10)
        with pytest.raises(CompileError, match="TimeDifferencingWrapper"):
            climt.build_gcm(
                state,
                timestep=timedelta(minutes=30),
                steppers=[climt.HuangCondensation()],
            )


@pytest.mark.jax
def test_numba_backend_refused():
    with planet_context("earth"):
        state = _gcm_state("earth", {}, nx=31, ny=16, nz=10)
        with pytest.raises(CompileError, match="jax"):
            climt.build_gcm(
                state,
                timestep=timedelta(minutes=30),
                backend="numba",
            )


@pytest.mark.jax
def test_non_gl_grid_refused():
    with planet_context("earth"):
        state = _gcm_state("earth", {}, nx=80, ny=40, nz=25)
        with pytest.raises(CompileError, match=r"2 \* n_lat - 1|2\*n_lat-1"):
            climt.build_gcm(
                state,
                timestep=timedelta(minutes=30),
            )


@pytest.mark.jax
def test_unknown_dycore_kwarg_refused():
    with planet_context("earth"):
        state = _gcm_state("earth", {}, nx=31, ny=16, nz=10)
        with pytest.raises(CompileError, match="bogus_option"):
            climt.build_gcm(
                state,
                timestep=timedelta(minutes=30),
                dycore={"bogus_option": 1},
            )


@pytest.mark.jax
def test_dycore_kwargs_forwarded():
    with planet_context("earth"):
        state = _gcm_state("earth", {}, nx=31, ny=16, nz=10)
        gcm = climt.build_gcm(
            state,
            timestep=timedelta(minutes=30),
            dycore={
                "adiabatic": True,
                "zero_negative_moisture": False,
                "topography_filter_factor": 0.1,
                "number_of_damped_levels": 3,
                "damping_timescale": 86400.0,
            },
        )
        setup = gcm._gfs_setup
        assert setup.pdryini is None
        assert setup.gauss_weights is None
        assert setup.zero_negative_moisture is False
        dmp = np.asarray(setup.stepper_config.dmp_prof)
        assert np.any(dmp[-3:] > 0.0)


@pytest.mark.jax
@pytest.mark.parametrize("field,dims", [
    ("air_pressure", ["mid_levels", "lat", "lon"]),
    ("air_pressure_on_interface_levels", ["interface_levels", "lat", "lon"]),
])
def test_gfs_pressure_tendency_refused(field, dims):
    class PressureTendency(sympl.TendencyComponent):
        input_properties = {field: {"dims": dims, "units": "Pa"}}
        tendency_properties = {field: {"dims": dims, "units": "Pa s^-1"}}
        diagnostic_properties = {}

        def array_call(self, state):
            return {field: np.zeros_like(state[field])}, {}

    with planet_context("earth"):
        state = _gcm_state("earth", {}, nx=31, ny=16, nz=10)
        with pytest.raises(CompileError, match=f"PressureTendency.*{field}"):
            climt.build_gcm(
                state,
                timestep=timedelta(minutes=30),
                tendency_components=[PressureTendency()],
            )


@pytest.mark.jax
@pytest.mark.parametrize("field,dims", [
    ("air_pressure", ["mid_levels", "lat", "lon"]),
    ("air_pressure_on_interface_levels", ["interface_levels", "lat", "lon"]),
])
def test_gfs_pressure_diagnostic_refused(field, dims):
    class PressureDiagnostic(sympl.DiagnosticComponent):
        input_properties = {"surface_air_pressure": {"dims": ["lat", "lon"], "units": "Pa"}}
        diagnostic_properties = {field: {"dims": dims, "units": "Pa"}}

        def array_call(self, state):
            return {field: state["surface_air_pressure"]}

    with planet_context("earth"):
        state = _gcm_state("earth", {}, nx=31, ny=16, nz=10)
        with pytest.raises(CompileError, match=f"PressureDiagnostic.*{field}"):
            climt.build_gcm(
                state,
                timestep=timedelta(minutes=30),
                diagnostic_components=[PressureDiagnostic()],
            )


@pytest.mark.jax
def test_gfs_tendency_plans_use_tendency_units():
    from climt._core.compile import ArraySpec
    from climt._core.gcm_jax import _build_gfs_plans, _gfs_field_specs

    n_lev, n_lat, n_lon = 10, 16, 31
    tracer_names = ("specific_humidity", "passive_tracer")
    tracer_props = {
        "specific_humidity": {"units": "kg/kg", "dims": ["mid_levels", "lat", "lon"]},
        "passive_tracer": {"units": "", "dims": ["mid_levels", "lat", "lon"]},
    }
    gfs_specs = _gfs_field_specs(n_lev, n_lat, n_lon, tracer_names, tracer_props)
    specs = dict(gfs_specs)
    specs["eastward_wind"] = ArraySpec("m/s", ("mid_levels", "lat", "lon"), (n_lev, n_lat, n_lon))
    specs["passive_tracer"] = ArraySpec("", ("mid_levels", "lat", "lon"), (n_lev, n_lat, n_lon))

    backend = climt.UnytBackend()
    prev = sympl.get_backend()
    sympl.set_backend(backend)
    try:
        _, _, tend_plans = _build_gfs_plans(
            specs,
            gfs_specs,
            ("eastward_wind", "air_temperature", "specific_humidity", "passive_tracer"),
            tracer_names,
            backend,
        )
    finally:
        sympl.set_backend(prev)
    assert set(tend_plans) == {
        "eastward_wind",
        "air_temperature",
        "specific_humidity",
        "passive_tracer",
    }
    sample = np.full((n_lev, n_lat, n_lon), 2.0)
    np.testing.assert_allclose(tend_plans["passive_tracer"].apply(sample), sample)
    np.testing.assert_allclose(tend_plans["eastward_wind"].apply(sample), sample)


@pytest.mark.jax
@pytest.mark.parametrize("planet", ("trappist1e", "mars"))
def test_gcm_kepler_instellation_follows_time(planet):
    from climt._core.planet_time import seconds_since_epoch

    timestep = timedelta(minutes=30)
    start = datetime(2000, 6, 15, 3, 0)
    with planet_context(planet):
        kepler_gcm = climt.KeplerInstellation()
        kepler_ref = climt.KeplerInstellation()
        if planet == "mars":
            grid = climt.get_grid(nx=31, ny=16, nz=10, p_surf_in_Pa=610.0)
            state = climt.get_default_state([GFSDynamicsJAX], grid_state=grid)
            phys_state = climt.get_default_state([kepler_gcm], grid_state=grid)
            for key, value in phys_state.items():
                if key not in state:
                    state[key] = value
            state["time"] = start
            state["air_temperature"].values[...] = 210.0
            state["specific_humidity"].values[...] = 1e-4
        else:
            state = _gcm_state(
                planet,
                {"diagnostic_components": [kepler_gcm]},
                nx=31,
                ny=16,
                nz=10,
                start_time=start,
            )

        gcm = climt.build_gcm(
            state,
            timestep=timestep,
            diagnostic_components=[kepler_gcm],
            backend="jax",
        )
        res = gcm.run(3, outputs=["solar_zenith_angle"], output_every=1)

        sza_spec = gcm.specs["solar_zenith_angle"]
        lat_ref = np.asarray(
            state["latitude"].to_units("degrees_north").transpose(*sza_spec.dims).values,
            dtype=np.float64,
        )
        lon_ref = np.asarray(
            state["longitude"].to_units("degrees_east").transpose(*sza_spec.dims).values,
            dtype=np.float64,
        )
        for k in range(3):
            ref = kepler_ref.array_call({
                "latitude": lat_ref,
                "longitude": lon_ref,
                "time": start + k * timestep,
            })
            np.testing.assert_allclose(
                res.arrays["solar_zenith_angle"][k],
                ref["solar_zenith_angle"],
                rtol=1e-10,
                atol=1e-10,
                err_msg=f"{planet} step {k}",
            )
        if planet == "mars":
            assert not np.allclose(
                res.arrays["solar_zenith_angle"][0],
                res.arrays["solar_zenith_angle"][1],
            )
        else:
            # trappist1e is tidally locked with zero obliquity and eccentricity.
            np.testing.assert_allclose(
                res.arrays["solar_zenith_angle"][0],
                res.arrays["solar_zenith_angle"][1],
                rtol=0.0,
                atol=1e-12,
            )
        assert float(gcm._carry["time_seconds"]) == (
            seconds_since_epoch(start) + 3 * timestep.total_seconds()
        )


def test_old_gfs_dynamical_core_is_refused_by_name(monkeypatch):
    import gfs_dynamical_core

    monkeypatch.setattr(gfs_dynamical_core, "__version__", "0.3.5")
    with pytest.raises(ImportError, match=r"gfs_dynamical_core >= 0\.3\.6.*0\.3\.5"):
        climt.build_gcm({}, timestep=timedelta(minutes=30), backend="jax")


@pytest.mark.jax
@pytest.mark.parametrize("make_component", [
    lambda: sympl.TimeDifferencingWrapper(climt.StableBoundaryLayer(surface_fluxes=None)),
    lambda: climt.EmanuelConvectionPython(),
], ids=["boundary_layer", "convection"])
def test_a_registered_tracer_is_moved_in_the_compiled_gcm(empty_tracer_registry, make_component):
    timestep = timedelta(minutes=30)
    sympl.register_tracer("dye_mixing_ratio", "kg/kg")
    with planet_context("earth"):
        state = _gcm_state("earth", {"tendency_components": [make_component()]}, nx=47, ny=24, nz=20)
        state["dye_mixing_ratio"].values[...] = 0.0
        state["dye_mixing_ratio"].values[0] = 1e-3
        gcm = climt.build_gcm(state, timestep=timestep, tendency_components=[make_component()], backend="jax")
        gcm.run(1, outputs=("dye_mixing_ratio",))
        _, expected = GFSDynamicsJAX(tendency_component_list=[make_component()])(state, timestep)
    spec = gcm.specs["dye_mixing_ratio"]
    dye = np.asarray(gcm.state["dye_mixing_ratio"])
    assert dye.max() < 0.999e-3     # all of it started, at 1e-3, in the lowest layer
    np.testing.assert_allclose(
        dye, expected["dye_mixing_ratio"].to_units("kg/kg").transpose(*spec.dims).values, rtol=1e-10, atol=1e-15)
