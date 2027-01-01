"""Tests for build_column_model(..., backend='jax') and JaxColumnModel."""

from datetime import datetime, timedelta

import numpy as np
import pytest
import sympl

import climt
from climt import CompileError, CoupledSurface, Surface
from tests.column_demo_cases import demo_components, demo_state
from tests.jax_cases import PLANETS, planet as planet_context

jax = pytest.importorskip("jax")
jax.config.update("jax_enable_x64", True)

_FLOOR = {
    "earth": 271.2,
    "trappist1e": 271.2,
    "titan": 90.0,
}


@pytest.fixture(autouse=True)
def dataarray_backend():
    sympl.set_backend(sympl.DataArrayBackend())


def _slab_ocean(planet):
    return climt.CodronOcean(
        ekman=False,
        gent_mcwilliams=False,
        diffusion=False,
        convective_adjustment=False,
        minimum_temperature=_FLOOR[planet],
    )


_RAD_FLUXES = {
    "earth": {
        "downwelling_shortwave_flux_in_air": 250.0,
        "upwelling_shortwave_flux_in_air": 30.0,
        "downwelling_longwave_flux_in_air": 310.0,
        "upwelling_longwave_flux_in_air": 360.0,
    },
    "trappist1e": {
        "downwelling_shortwave_flux_in_air": 220.0,
        "upwelling_shortwave_flux_in_air": 25.0,
        "downwelling_longwave_flux_in_air": 290.0,
        "upwelling_longwave_flux_in_air": 350.0,
    },
    "titan": {
        "downwelling_shortwave_flux_in_air": 3.0,
        "upwelling_shortwave_flux_in_air": 0.5,
        "downwelling_longwave_flux_in_air": 3.0,
        "upwelling_longwave_flux_in_air": 4.0,
    },
}


def _ocean_state(planet, components, start_time=datetime(2000, 1, 1, 0, 0), with_rad=False):
    state = demo_state(planet, components)
    state["time"] = start_time
    ts = float(np.asarray(state["surface_temperature"].values).item())
    backend = sympl.get_backend()
    state["deep_ocean_temperature"] = backend.create_quantity(
        np.full((1, 1), ts - 5.0, dtype=np.float64),
        name="deep_ocean_temperature",
        units="degK",
        dims=("lat", "lon"),
    )
    if with_rad:
        n_int = state["air_pressure_on_interface_levels"].shape[0]
        for name, val in _RAD_FLUXES[planet].items():
            state[name] = backend.create_quantity(
                np.full((n_int, 1, 1), val, dtype=np.float64),
                name=name,
                units="W m^-2",
                dims=("interface_levels", "lat", "lon"),
            )
    return state


def _make_surface(planet, interval=timedelta(hours=1)):
    return CoupledSurface([
        Surface(_slab_ocean(planet), where="sea", fluxes="state", interval=interval),
    ])


# Float64 cancellation in rho_c * H * T / dt (~1.7e7 W m^-2) limits closure
# diagnostics to ~1e-9 W m^-2 (see tests/test_surface_coupler.py:511).
_CLOSURE_FIELDS = ("surface_energy_closure_sea", "ocean_mixed_layer_heat_convergence")
# Both closure fields are zero in a column with transports off, so only
# round-off is compared. One ulp of a 290 K mixed layer, as a heat flux over
# the 1 h step, is rho*c*h*ulp(T)/dt = 1025*3990*50*5.7e-14/3600 = 3.2e-9 W m^-2.
_ROUND_OFF_HEAT_FLUX_ATOL = 1e-8
# CORK SW uses atol=1e-9 for per-band heating rates (see tests/test_cork_sw_jax.py:115).
_CORK_SW_PER_BAND = ("air_temperature_tendency_from_shortwave_per_band",)


def _assert_models_match(jax_model, numba_model, rtol, atol=1e-12, field_atols=None):
    assert jax_model.time == numba_model.time
    assert jax_model.step_index == numba_model.step_index
    assert "area_type" not in jax_model.state
    field_atols = field_atols or {}
    for name, value in jax_model.state.items():
        assert isinstance(value, jax.Array), name
        if np.issubdtype(value.dtype, np.floating):
            assert value.dtype == np.float64, (name, value.dtype)
        else:
            assert value.dtype == numba_model.state[name].dtype, (
                name, value.dtype, numba_model.state[name].dtype
            )
        np.testing.assert_allclose(
            np.asarray(value),
            numba_model.state[name],
            rtol=rtol,
            atol=field_atols.get(name, atol),
            err_msg=name,
        )
    jax_sympl = jax_model.to_state()
    numba_sympl = numba_model.to_state()
    assert jax_sympl["time"] == numba_sympl["time"]
    assert set(jax_sympl) == set(numba_sympl)
    np.testing.assert_array_equal(jax_sympl["area_type"].values, numba_sympl["area_type"].values)


def _max_rel_diff(jax_model, numba_model):
    """Max |got - ref| / max(|ref|) over physical fields (excluding closure noise)."""
    worst = 0.0
    worst_name = None
    for name, value in jax_model.state.items():
        if name in _CLOSURE_FIELDS:
            continue
        got = np.asarray(value)
        ref = np.asarray(numba_model.state[name])
        scale = float(np.max(np.abs(ref)))
        if scale > 0.0:
            rel = float(np.max(np.abs(got - ref)) / scale)
            if rel > worst:
                worst = rel
                worst_name = name
    return worst, worst_name


@pytest.mark.jax
@pytest.mark.parametrize("planet", PLANETS)
def test_jax_column_matches_numba_without_cork(planet):
    # trappist1e without radiative forcing blows up at step 37 under dt=10 min
    # in the numba reference itself (AB3 + SurfaceSpecificHumidity + SBL drives
    # q negative); dt=5 min remains stable for 300 steps (25 h, 25 slab steps).
    timestep = timedelta(minutes=5) if planet == "trappist1e" else timedelta(minutes=10)
    with planet_context(planet):
        numba_components = demo_components(planet, cork=False)
        jax_components = demo_components(planet, cork=False)
        numba_state = _ocean_state(planet, numba_components, with_rad=True)
        jax_state = _ocean_state(planet, jax_components, with_rad=True)

        numba_model = climt.build_column_model(
            numba_state, timestep=timestep, surface=_make_surface(planet),
            backend="numba", **numba_components,
        )
        jax_model = climt.build_column_model(
            jax_state, timestep=timestep, surface=_make_surface(planet),
            backend="jax", **jax_components,
        )

        numba_model.run(300)
        res = jax_model.run(300, outputs=["surface_temperature", "air_temperature"], output_every=6)

        closure_atols = {name: 1e-9 for name in _CLOSURE_FIELDS}
        _assert_models_match(
            jax_model, numba_model, rtol=1e-10, atol=1e-12, field_atols=closure_atols
        )
        ds = res.to_xarray()
        assert ds["surface_temperature"].sizes["time"] == 50
        assert res.times[-1] == jax_model.time


@pytest.mark.jax
@pytest.mark.parametrize("planet", PLANETS)
def test_jax_column_matches_numba_with_cork(planet):
    timestep = timedelta(minutes=10)
    with planet_context(planet):
        numba_components = demo_components(planet, cork=True)
        jax_components = demo_components(planet, cork=True)
        numba_state = _ocean_state(planet, numba_components)
        jax_state = _ocean_state(planet, jax_components)

        numba_model = climt.build_column_model(
            numba_state, timestep=timestep, surface=_make_surface(planet),
            backend="numba", **numba_components,
        )
        jax_model = climt.build_column_model(
            jax_state, timestep=timestep, surface=_make_surface(planet),
            backend="jax", **jax_components,
        )

        field_atols = {name: 1e-9 for name in _CORK_SW_PER_BAND}
        field_atols.update({name: _ROUND_OFF_HEAT_FLUX_ATOL for name in _CLOSURE_FIELDS})
        drifts = {}
        for step in (100, 200, 300):
            numba_model.run(100)
            jax_model.run(100, outputs=["surface_temperature"], output_every=10)
            rel, field = _max_rel_diff(jax_model, numba_model)
            drifts[step] = (rel, field)
            _assert_models_match(
                jax_model, numba_model, rtol=1e-5, atol=1e-12, field_atols=field_atols
            )

        d100, f100 = drifts[100]
        d200, f200 = drifts[200]
        d300, f300 = drifts[300]
        print(
            f"CORK drift [{planet}]: "
            f"step 100={d100:.3e} ({f100}), "
            f"step 200={d200:.3e} ({f200}), "
            f"step 300={d300:.3e} ({f300})"
        )
        # Growth counts only above 1e-10, the tolerance of the test without CORK: below it, the ratio is one of
        # two round-off errors, and changes with the tables and the machine.
        if d300 > max(10.0 * d100, 1e-10):
            pytest.fail(
                f"CORK relative diff grew >10x for {planet}: "
                f"step 100={d100:.3e} ({f100}), "
                f"step 200={d200:.3e} ({f200}), "
                f"step 300={d300:.3e} ({f300})"
            )


@pytest.mark.jax
def test_two_runs_equal_one():
    timestep = timedelta(minutes=10)
    with planet_context("earth"):
        c1 = demo_components("earth", cork=True)
        c2 = demo_components("earth", cork=True)
        s1 = _ocean_state("earth", c1)
        s2 = _ocean_state("earth", c2)

        m1 = climt.build_column_model(
            s1, timestep=timestep, surface=_make_surface("earth"), backend="jax", **c1,
        )
        m2 = climt.build_column_model(
            s2, timestep=timestep, surface=_make_surface("earth"), backend="jax", **c2,
        )

        outs = ["air_temperature", "surface_temperature", "surface_energy_closure_sea"]
        r1a = m1.run(150, outputs=outs, output_every=6)
        r1b = m1.run(150, outputs=outs, output_every=6)
        r2 = m2.run(300, outputs=outs, output_every=6)

        assert m1.time == m2.time
        assert m1.step_index == m2.step_index == 300
        for name in m1.state:
            np.testing.assert_allclose(
                np.asarray(m1.state[name]), np.asarray(m2.state[name]),
                rtol=0.0, atol=0.0, err_msg=name,
            )
        assert r1a.times + r1b.times == r2.times
        for name in outs:
            combined = np.concatenate([r1a.arrays[name], r1b.arrays[name]], axis=0)
            np.testing.assert_allclose(
                combined, r2.arrays[name], rtol=0.0, atol=0.0, err_msg=name,
            )


@pytest.mark.jax
def test_start_between_surface_boundaries():
    timestep = timedelta(minutes=10)
    start = datetime(2000, 1, 1, 0, 20)
    # The closure fields are zero up to round-off here (see _CLOSURE_FIELDS).
    closure_atols = {name: _ROUND_OFF_HEAT_FLUX_ATOL for name in _CLOSURE_FIELDS}
    with planet_context("earth"):
        numba_components = demo_components("earth", cork=False)
        jax_components = demo_components("earth", cork=False)
        numba_state = _ocean_state("earth", numba_components, start_time=start, with_rad=True)
        jax_state = _ocean_state("earth", jax_components, start_time=start, with_rad=True)

        numba_model = climt.build_column_model(
            numba_state, timestep=timestep, surface=_make_surface("earth"),
            backend="numba", **numba_components,
        )
        jax_model = climt.build_column_model(
            jax_state, timestep=timestep, surface=_make_surface("earth"),
            backend="jax", **jax_components,
        )

        initial_ts = np.asarray(jax_model.state["surface_temperature"]).copy()
        numba_model.run(3)
        r_pre = jax_model.run(3, outputs=["surface_temperature", "interface_residual"])
        assert jax_model.time == datetime(2000, 1, 1, 0, 50)
        np.testing.assert_array_equal(np.asarray(jax_model.state["surface_temperature"]), initial_ts)
        assert np.all(np.isnan(r_pre.arrays["interface_residual"]))
        _assert_models_match(
            jax_model, numba_model, rtol=1e-10, atol=1e-12, field_atols=closure_atols
        )

        numba_model.run(1)
        r_hit = jax_model.run(1, outputs=["surface_temperature", "interface_residual"])
        assert jax_model.time == datetime(2000, 1, 1, 1, 0)
        assert not np.array_equal(np.asarray(jax_model.state["surface_temperature"]), initial_ts)
        assert np.all(np.isfinite(r_hit.arrays["interface_residual"]))
        _assert_models_match(
            jax_model, numba_model, rtol=1e-10, atol=1e-12, field_atols=closure_atols
        )

        numba_model.run(6)
        jax_model.run(6, outputs=["surface_temperature", "interface_residual"])
        assert jax_model.time == datetime(2000, 1, 1, 2, 0)
        _assert_models_match(
            jax_model, numba_model, rtol=1e-10, atol=1e-12, field_atols=closure_atols
        )


@pytest.mark.jax
def test_params_validation():
    timestep = timedelta(minutes=10)
    with planet_context("earth"):
        components = demo_components("earth", cork=False)
        state = _ocean_state("earth", components, with_rad=True)
        model = climt.build_column_model(
            state, timestep=timestep, surface=_make_surface("earth"),
            backend="jax", **components,
        )
        p = model.params
        assert set(p) == {
            "HuangCondensation",
            "EmanuelConvectionPython",
            "SimCloud",
            "StableBoundaryLayer",
            "CodronOcean",
        }

        with pytest.raises(ValueError, match="Nope"):
            model.run(10, params={**p, "Nope": {}}, outputs=["surface_temperature"])

        missing_label = {k: v for k, v in p.items() if k != "CodronOcean"}
        with pytest.raises(ValueError, match="CodronOcean"):
            model.run(10, params=missing_label, outputs=["surface_temperature"])

        label = "EmanuelConvectionPython"
        field = next(iter(p[label]))
        missing_field = {
            **p,
            label: {k: v for k, v in p[label].items() if k != field},
        }
        with pytest.raises(ValueError, match=f"{label}.*{field}|{field}.*{label}"):
            model.run(10, params=missing_field, outputs=["surface_temperature"])

        extra_field = {**p, label: {**p[label], "bogus_param": 1.0}}
        with pytest.raises(ValueError, match=f"{label}.*bogus_param|bogus_param.*{label}"):
            model.run(10, params=extra_field, outputs=["surface_temperature"])


@pytest.mark.jax
def test_outputs_required_and_checked():
    timestep = timedelta(minutes=10)
    with planet_context("earth"):
        components = demo_components("earth", cork=False)
        state = _ocean_state("earth", components, with_rad=True)
        model = climt.build_column_model(
            state, timestep=timestep, surface=_make_surface("earth"),
            backend="jax", **components,
        )
        with pytest.raises(ValueError, match="outputs"):
            model.run(10)

        with pytest.raises(CompileError, match="not_a_field"):
            model.run(10, outputs=["not_a_field"])

        with pytest.raises(CompileError, match="not_a_field"):
            model.run_function(10, outputs=["not_a_field"])


@pytest.mark.jax
def test_scenarios_refused_under_jax():
    timestep = timedelta(minutes=10)
    with planet_context("earth"):
        components = demo_components("earth", cork=False)
        state = _ocean_state("earth", components)
        scenarios = climt.Scenarios(2, inputs={"surface_temperature": [288.0, 292.0]})
        with pytest.raises(CompileError, match="jax\\.vmap"):
            climt.build_column_model(
                state, timestep=timestep, scenarios=scenarios,
                backend="jax", **components,
            )


@pytest.mark.jax
def test_unknown_backend_refused():
    timestep = timedelta(minutes=10)
    with planet_context("earth"):
        components = demo_components("earth", cork=False)
        state = _ocean_state("earth", components)
        with pytest.raises(CompileError, match="unknown_backend"):
            climt.build_column_model(
                state, timestep=timestep, backend="unknown_backend", **components,
            )


@pytest.mark.jax
def test_run_function_two_and_three_arg_and_vmap_and_grad():
    import jax.numpy as jnp

    timestep = timedelta(minutes=10)
    with planet_context("earth"):
        components = demo_components("earth", cork=False)
        state = _ocean_state("earth", components, with_rad=True)
        model = climt.build_column_model(
            state, timestep=timestep, surface=_make_surface("earth"),
            backend="jax", **components,
        )
        f = model.run_function(6, outputs=["surface_temperature"], output_every=2)
        s2, c2, r2 = f(model.state, model.params)
        s3, c3, r3 = f(model.state, model.params, model.initial_carry())
        np.testing.assert_allclose(np.asarray(s2["surface_temperature"]),
                                   np.asarray(s3["surface_temperature"]), rtol=0.0, atol=0.0)
        np.testing.assert_allclose(np.asarray(r2["surface_temperature"]),
                                   np.asarray(r3["surface_temperature"]), rtol=0.0, atol=0.0)
        assert int(c2["step_index"]) == int(c3["step_index"]) == 6
        assert r2["surface_temperature"].shape == (3, 1, 1)

        def loss(params):
            _, _, rec = f(model.state, params, model.initial_carry())
            return jnp.mean(rec["surface_temperature"])

        grad = jax.grad(loss)(model.params)
        assert np.isfinite(float(grad["CodronOcean"]["mixed_layer_depth"]))

        base_depth = model.params["CodronOcean"]["mixed_layer_depth"]
        depths = [0.5 * base_depth, base_depth, 2.0 * base_depth]
        param_sets = [
            {
                **model.params,
                "CodronOcean": {**model.params["CodronOcean"], "mixed_layer_depth": d},
            }
            for d in depths
        ]
        batched_params = jax.tree_util.tree_map(lambda *xs: jnp.stack(xs), *param_sets)
        carry0 = model.initial_carry()
        s_batched, c_batched, r_batched = jax.vmap(f, in_axes=(None, 0, None))(
            model.state, batched_params, carry0
        )
        assert s_batched["surface_temperature"].shape == (3, 1, 1)
        assert r_batched["surface_temperature"].shape == (3, 3, 1, 1)
        assert np.array_equal(np.asarray(c_batched["step_index"]), np.array([6, 6, 6]))

        singles = [f(model.state, p_i, carry0) for p_i in param_sets]
        for i, (si, _, ri) in enumerate(singles):
            np.testing.assert_allclose(
                np.asarray(s_batched["surface_temperature"][i]),
                np.asarray(si["surface_temperature"]),
                rtol=1e-12,
                atol=0.0,
            )
            np.testing.assert_allclose(
                np.asarray(r_batched["surface_temperature"][i]),
                np.asarray(ri["surface_temperature"]),
                rtol=1e-12,
                atol=0.0,
            )
        assert not np.allclose(
            np.asarray(s_batched["surface_temperature"][0]),
            np.asarray(s_batched["surface_temperature"][2]),
            rtol=0.0,
            atol=1e-12,
        )


@pytest.mark.jax
def test_non_float64_prescribed_and_empty_record_preserve_dtype():
    class IntFlagDiagnostic(sympl.DiagnosticComponent):
        input_properties = {
            "air_temperature": {"dims": ["mid_levels", "lat", "lon"], "units": "degK"},
            "flag_index": {"dims": ["lat", "lon"], "units": "dimensionless"},
        }
        diagnostic_properties = {
            "shifted_flag": {
                "dims": ["lat", "lon"], "units": "dimensionless", "dtype": np.int32,
            },
        }

        def array_call(self, s):
            return {"shifted_flag": s["flag_index"] + 1}

    timestep = timedelta(minutes=10)
    with planet_context("earth"):
        diag = IntFlagDiagnostic()
        backend = sympl.get_backend()
        state = {
            "time": datetime(2000, 1, 1, 0, 0),
            "air_temperature": backend.create_quantity(
                np.full((5, 1, 1), 280.0, dtype=np.float64),
                name="air_temperature", units="degK", dims=("mid_levels", "lat", "lon"),
            ),
            "flag_index": backend.create_quantity(
                np.array([[7]], dtype=np.int32),
                name="flag_index", units="dimensionless", dims=("lat", "lon"),
            ),
        }
        m_int = climt.build_column_model(
            state, timestep=timestep, diagnostic_components=[diag],
            prescribed=["flag_index"], backend="jax",
        )
        assert m_int._prescribed["flag_index"].dtype == np.int32
        res_int = m_int.run(4, outputs=["flag_index", "shifted_flag"], output_every=2)
        assert m_int.state["flag_index"].dtype == np.int32
        assert res_int.arrays["flag_index"].dtype == np.int32
        assert int(m_int.state["flag_index"].item()) == 7
        assert int(m_int.state["shifted_flag"].item()) == 8

        components = demo_components("earth", cork=False)
        demo_s = _ocean_state("earth", components, with_rad=True)
        m_demo = climt.build_column_model(
            demo_s, timestep=timestep, surface=_make_surface("earth"),
            backend="jax", **components,
        )
        res_empty = m_demo.run(
            2, outputs=["convective_state", "surface_temperature"], output_every=6
        )
        assert m_demo.step_index == 2
        assert res_empty.arrays["convective_state"].shape == (0, 1, 1)
        assert res_empty.arrays["convective_state"].dtype == np.int32
        assert res_empty.arrays["surface_temperature"].shape == (0, 1, 1)
        assert res_empty.arrays["surface_temperature"].dtype == np.float64


def _kepler_column_state(lat=20.0, lon=0.0, start_time=datetime(2000, 6, 15, 3, 0)):
    backend = sympl.get_backend()
    return {
        "time": start_time,
        "latitude": backend.create_quantity(
            np.array([[lat]], dtype=np.float64),
            name="latitude", units="degrees_north", dims=("lat", "lon"),
        ),
        "longitude": backend.create_quantity(
            np.array([[lon]], dtype=np.float64),
            name="longitude", units="degrees_east", dims=("lat", "lon"),
        ),
    }


@pytest.mark.jax
def test_kepler_instellation_matches_numba_column():
    timestep = timedelta(hours=1)
    start = datetime(2000, 6, 15, 18, 0)
    outs = ["solar_zenith_angle", "flux_adjustment_for_earth_sun_distance"]
    with planet_context("mars"):
        numba_model = climt.build_column_model(
            _kepler_column_state(lat=20.0, lon=0.0, start_time=start),
            timestep=timestep,
            diagnostic_components=[climt.KeplerInstellation()],
            backend="numba",
        )
        jax_model = climt.build_column_model(
            _kepler_column_state(lat=20.0, lon=0.0, start_time=start),
            timestep=timestep,
            diagnostic_components=[climt.KeplerInstellation()],
            backend="jax",
        )

        numba_res = numba_model.run(48, outputs=outs, output_every=1)
        jax_res = jax_model.run(48, outputs=outs, output_every=1)

        assert jax_model.time == numba_model.time
        for name in outs:
            np.testing.assert_allclose(
                jax_res.arrays[name],
                numba_res.arrays[name],
                rtol=1e-10,
                atol=1e-10,
                err_msg=name,
            )
        assert not np.allclose(
            jax_res.arrays["solar_zenith_angle"][0],
            jax_res.arrays["solar_zenith_angle"][6],
        )


@pytest.mark.jax
def test_periodic_kepler_instellation_sees_its_step_time():
    timestep = timedelta(hours=1)
    start = datetime(2000, 6, 15, 18, 0)
    outs = ["solar_zenith_angle", "flux_adjustment_for_earth_sun_distance"]
    with planet_context("mars"):
        numba_model = climt.build_column_model(
            _kepler_column_state(lat=20.0, lon=0.0, start_time=start),
            timestep=timestep,
            diagnostic_components=[
                sympl.UpdateFrequencyWrapper(climt.KeplerInstellation(), timedelta(hours=3)),
            ],
            backend="numba",
        )
        jax_model = climt.build_column_model(
            _kepler_column_state(lat=20.0, lon=0.0, start_time=start),
            timestep=timestep,
            diagnostic_components=[
                sympl.UpdateFrequencyWrapper(climt.KeplerInstellation(), timedelta(hours=3)),
            ],
            backend="jax",
        )

        numba_res = numba_model.run(12, outputs=outs, output_every=1)
        jax_res = jax_model.run(12, outputs=outs, output_every=1)

        for name in outs:
            np.testing.assert_allclose(
                jax_res.arrays[name],
                numba_res.arrays[name],
                rtol=1e-10,
                atol=1e-10,
                err_msg=name,
            )
        sza = jax_res.arrays["solar_zenith_angle"]
        for window_start in range(0, 12, 3):
            np.testing.assert_array_equal(sza[window_start + 1], sza[window_start])
            np.testing.assert_array_equal(sza[window_start + 2], sza[window_start])
        assert not np.allclose(sza[0], sza[3])


@pytest.mark.jax
def test_time_carry_two_runs_equal_one():
    from climt._core.planet_time import seconds_since_epoch

    timestep = timedelta(hours=1)
    start = datetime(2000, 6, 15, 18, 0)
    t0 = seconds_since_epoch(start)
    with planet_context("mars"):
        m1 = climt.build_column_model(
            _kepler_column_state(lat=20.0, lon=0.0, start_time=start),
            timestep=timestep,
            diagnostic_components=[climt.KeplerInstellation()],
            backend="jax",
        )
        m2 = climt.build_column_model(
            _kepler_column_state(lat=20.0, lon=0.0, start_time=start),
            timestep=timestep,
            diagnostic_components=[climt.KeplerInstellation()],
            backend="jax",
        )

        r1a = m1.run(24, outputs=["solar_zenith_angle"], output_every=1)
        assert float(m1._carry["time_seconds"]) == t0 + 24 * 3600
        assert float(m1.initial_carry()["time_seconds"]) == seconds_since_epoch(m1.time)
        r1b = m1.run(24, outputs=["solar_zenith_angle"], output_every=1)
        r2 = m2.run(48, outputs=["solar_zenith_angle"], output_every=1)

        combined = np.concatenate([r1a.arrays["solar_zenith_angle"], r1b.arrays["solar_zenith_angle"]], axis=0)
        np.testing.assert_allclose(combined, r2.arrays["solar_zenith_angle"], rtol=0.0, atol=0.0)
        assert float(m1._carry["time_seconds"]) == t0 + 48 * 3600
        assert float(m2._carry["time_seconds"]) == t0 + 48 * 3600


@pytest.mark.jax
def test_stepper_receives_start_of_step_time_and_run_physics_step_requires_time():
    import inspect
    from climt._core.column_model_jax import run_physics_step
    from climt._core.planet_time import seconds_since_epoch

    sig = inspect.signature(run_physics_step)
    time_param = sig.parameters["time"]
    assert time_param.kind is inspect.Parameter.KEYWORD_ONLY
    assert time_param.default is inspect.Parameter.empty

    class TimeRecordingStepper(sympl.Stepper):
        input_properties = {
            "air_temperature": {"dims": ["mid_levels", "lat", "lon"], "units": "degK"},
        }
        output_properties = {
            "air_temperature": {"dims": ["mid_levels", "lat", "lon"], "units": "degK"},
        }
        diagnostic_properties = {
            "stepper_time_seconds": {"dims": ["lat", "lon"], "units": "s"},
        }

        def array_call(self, s, timestep):
            return (
                {"stepper_time_seconds": s["time"] + 0.0 * s["air_temperature"][0]},
                {"air_temperature": s["air_temperature"]},
            )

    backend = sympl.get_backend()
    start = datetime(2000, 6, 15, 18, 0)
    timestep = timedelta(hours=1)
    state = {
        "time": start,
        "air_temperature": backend.create_quantity(
            np.full((5, 1, 1), 280.0, dtype=np.float64),
            name="air_temperature", units="degK", dims=("mid_levels", "lat", "lon"),
        ),
    }
    model = climt.build_column_model(
        state, timestep=timestep, steppers=[TimeRecordingStepper()], backend="jax"
    )
    res = model.run(4, outputs=["stepper_time_seconds"], output_every=1)
    t0 = seconds_since_epoch(start)
    expected = t0 + np.arange(4, dtype=np.float64) * 3600.0
    np.testing.assert_allclose(
        res.arrays["stepper_time_seconds"][:, 0, 0], expected, rtol=0.0, atol=0.0
    )
