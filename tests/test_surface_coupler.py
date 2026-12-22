"""Tests for climt._core.surface_coupling.SurfaceCoupler and ColumnModel surface=."""

import warnings
from datetime import datetime, timedelta

import numpy as np
import pytest
import sympl

import climt
from climt import CompileError, CoupledSurface, Surface
from climt._core.compile import CompiledComponent
from tests.column_demo_cases import demo_components, demo_state, sympl_loop
from tests.jax_cases import PLANETS, planet as planet_context

_FLOOR = {
    "earth": 271.2,
    "trappist1e": 271.2,
    "titan": 90.0,
}

_SURFACE_FLUX_SPECS = {
    "downwelling_shortwave_flux_in_air": (("interface_levels", "lat", "lon"), "W m^-2"),
    "upwelling_shortwave_flux_in_air": (("interface_levels", "lat", "lon"), "W m^-2"),
    "downwelling_longwave_flux_in_air": (("interface_levels", "lat", "lon"), "W m^-2"),
    "upwelling_longwave_flux_in_air": (("interface_levels", "lat", "lon"), "W m^-2"),
    "surface_upward_sensible_heat_flux": (("lat", "lon"), "W m^-2"),
    "surface_upward_latent_heat_flux": (("lat", "lon"), "W m^-2"),
    "surface_downward_eastward_stress": (("lat", "lon"), "N m^-2"),
    "surface_downward_northward_stress": (("lat", "lon"), "N m^-2"),
    "evaporation_rate": (("lat", "lon"), "m s^-1"),
}


@pytest.fixture(autouse=True)
def dataarray_backend():
    sympl.set_backend(sympl.DataArrayBackend())


def _slab_ocean(planet, minimum_temperature=None, prescribed_heat_convergence=False):
    floor = _FLOOR[planet] if minimum_temperature is None else minimum_temperature
    return climt.CodronOcean(
        ekman=False,
        gent_mcwilliams=False,
        diffusion=False,
        convective_adjustment=False,
        minimum_temperature=floor,
        prescribed_heat_convergence=prescribed_heat_convergence,
    )


def _ocean_state(planet, components=None, start_time=datetime(2000, 1, 1, 0, 0),
                 with_forcing=False, deep_offset=-5.0):
    if components is None:
        components = demo_components(planet)
    state = demo_state(planet, components)
    state["time"] = start_time
    ts = float(np.asarray(state["surface_temperature"].values).item())
    backend = sympl.get_backend()
    state["deep_ocean_temperature"] = backend.create_quantity(
        np.full((1, 1), ts + deep_offset, dtype=np.float64),
        name="deep_ocean_temperature",
        units="degK",
        dims=("lat", "lon"),
    )
    if with_forcing:
        n_int = state["air_pressure_on_interface_levels"].shape[0]
        for name, (dims, units) in _SURFACE_FLUX_SPECS.items():
            shape = (n_int, 1, 1) if "interface_levels" in dims else (1, 1)
            state[name] = backend.create_quantity(
                np.zeros(shape, dtype=np.float64),
                name=name,
                units=units,
                dims=dims,
            )
    return state


def _flux_perturbation(step):
    return {
        "downwelling_shortwave_flux_in_air": 250.0 + 40.0 * np.sin(0.5 * step),
        "upwelling_shortwave_flux_in_air": 30.0 + 5.0 * np.cos(0.3 * step),
        "downwelling_longwave_flux_in_air": 310.0 + 15.0 * np.sin(0.2 * step),
        "upwelling_longwave_flux_in_air": 360.0 + 20.0 * np.cos(0.4 * step),
        "surface_upward_sensible_heat_flux": 20.0 + 8.0 * np.sin(0.7 * step),
        "surface_upward_latent_heat_flux": 80.0 + 12.0 * np.cos(0.6 * step),
        "surface_downward_eastward_stress": 0.05 + 0.02 * np.sin(0.4 * step),
        "surface_downward_northward_stress": -0.02 + 0.01 * np.cos(0.3 * step),
        "evaporation_rate": 3e-8 + 1e-8 * np.sin(0.6 * step),
    }


def _apply_perturbation_sympl(state, values):
    for name, val in values.items():
        if "interface_levels" in state[name].dims:
            state[name].values[0, :, :] = val
        else:
            state[name].values[...] = val


def _apply_perturbation_raw(raw, specs, values):
    for name, val in values.items():
        if "interface_levels" in specs[name].dims:
            axis = specs[name].dims.index("interface_levels")
            arr = raw[name].copy()
            slc = [slice(None)] * arr.ndim
            slc[axis] = 0
            arr[tuple(slc)] = val
            raw[name] = arr
        else:
            raw[name] = np.full(specs[name].shape, val, dtype=np.float64)


def _extract_raw(state):
    from climt._core.compile import ArraySpec

    raw = {}
    specs = {}
    for name, value in state.items():
        if name == "time":
            continue
        dims = tuple(value.dims)
        units = value.attrs.get("units", "")
        arr = np.array(value.values)
        raw[name] = arr
        specs[name] = ArraySpec(units=units, dims=dims, shape=arr.shape)
    return raw, specs


def _assert_writes_match(raw_surface, writes, coupled_surface, out, rtol=1e-12, atol=1e-14):
    for name, quantity in out.items():
        assert name in writes, name
        spec = raw_surface.output_specs[name]
        expected = np.asarray(quantity.to_units(spec.units).transpose(*spec.dims).values)
        np.testing.assert_allclose(writes[name], expected, rtol=rtol, atol=atol, err_msg=name)

    expected_res = coupled_surface.interface_residual
    if expected_res is None:
        assert np.isnan(writes["interface_residual"])
    else:
        np.testing.assert_allclose(
            writes["interface_residual"], expected_res, rtol=rtol, atol=atol,
            err_msg="interface_residual",
        )

    expected_closure = coupled_surface.last_closure[raw_surface.surfaces[0].name]
    closure_field = raw_surface.surfaces[0].closure_field
    if expected_closure is None:
        assert np.isnan(writes[closure_field])
    else:
        np.testing.assert_allclose(
            writes[closure_field], expected_closure, rtol=rtol, atol=atol,
            err_msg=closure_field,
        )


def _assert_state_matches(model, expected, rtol=1e-10, atol=1e-12, skip=()):
    assert model.time == expected["time"]
    for name, array in model.state.items():
        if name in skip:
            continue
        spec = model.specs[name]
        value = expected[name]
        if spec.units and "units" in value.attrs:
            value = value.to_units(spec.units)
        value = np.asarray(value.transpose(*spec.dims).values)
        if np.issubdtype(value.dtype, np.number):
            np.testing.assert_allclose(array, value, rtol=rtol, atol=atol, err_msg=name)
        else:
            np.testing.assert_array_equal(array, value, err_msg=name)


@pytest.mark.parametrize("planet", PLANETS)
def test_surface_coupler_matches_coupled_surface(planet):
    from climt._core.surface_coupling import SurfaceCoupler

    dt = timedelta(minutes=10)
    interval = timedelta(hours=1)
    with planet_context(planet):
        ref_state = _ocean_state(planet, with_forcing=True)
        raw_init_state = _ocean_state(planet, with_forcing=True)

        ref_ocean = _slab_ocean(planet)
        raw_ocean = _slab_ocean(planet)
        ref_surface = CoupledSurface([
            Surface(ref_ocean, where="sea", fluxes="state", interval=interval),
        ])
        surface_for_raw = CoupledSurface([
            Surface(raw_ocean, where="sea", fluxes="state", interval=interval),
        ])

        ref_state.update(ref_surface.prime(ref_state))
        raw_surface = SurfaceCoupler.build(surface_for_raw, raw_init_state, dt.total_seconds())
        assert isinstance(raw_surface.surfaces[0].compiled_model, CompiledComponent)
        assert raw_surface.surfaces[0].compiled_model.component is raw_ocean
        assert raw_surface.surfaces[0].closure_field == "surface_energy_closure_sea"

        raw, specs = _extract_raw(raw_init_state)
        raw.update({k: v.copy() for k, v in raw_surface.primed.items()})
        carry = raw_surface.initial_carry()
        assert raw_surface.surfaces[0].first_boundary_step == 5

        for i in range(20):
            values = _flux_perturbation(i)
            _apply_perturbation_sympl(ref_state, values)
            _apply_perturbation_raw(raw, specs, values)

            ref_state["time"] += dt
            out = ref_surface(ref_state)
            ref_state.update(out)

            writes, carry = raw_surface.update(raw, carry, raw_surface.boundaries(i), step_index=i, xp=np)
            raw.update(writes)

            _assert_writes_match(raw_surface, writes, ref_surface, out)

        assert ref_surface.last_closure["sea"] is not None
        assert ref_surface.interface_residual is not None


def test_start_between_boundaries_steps_a_partial_first_window():
    from climt._core.surface_coupling import SurfaceCoupler

    dt = timedelta(minutes=10)
    interval = timedelta(hours=1)
    start = datetime(2000, 1, 1, 0, 20)
    with planet_context("earth"):
        ref_state = _ocean_state("earth", start_time=start, with_forcing=True)
        raw_init_state = _ocean_state("earth", start_time=start, with_forcing=True)

        ref_surface = CoupledSurface([
            Surface(_slab_ocean("earth"), where="sea", fluxes="state", interval=interval),
        ])
        surface_for_raw = CoupledSurface([
            Surface(_slab_ocean("earth"), where="sea", fluxes="state", interval=interval),
        ])

        ref_state.update(ref_surface.prime(ref_state))
        raw_surface = SurfaceCoupler.build(surface_for_raw, raw_init_state, dt.total_seconds())
        raw, specs = _extract_raw(raw_init_state)
        raw.update({k: v.copy() for k, v in raw_surface.primed.items()})
        carry = raw_surface.initial_carry()
        assert raw_surface.surfaces[0].first_boundary_step == 3

        initial_ts = raw["surface_temperature"].copy()
        for i in range(10):
            values = _flux_perturbation(i)
            _apply_perturbation_sympl(ref_state, values)
            _apply_perturbation_raw(raw, specs, values)

            ref_state["time"] += dt
            out = ref_surface(ref_state)
            ref_state.update(out)

            writes, carry = raw_surface.update(raw, carry, raw_surface.boundaries(i), step_index=i, xp=np)
            raw.update(writes)

            if i < 3:
                assert not raw_surface.boundaries(i)[0]
                np.testing.assert_array_equal(writes["surface_temperature"], initial_ts)
                assert np.isnan(writes["interface_residual"])
                assert np.isnan(writes[raw_surface.surfaces[0].closure_field])
            elif i == 3:
                assert raw_surface.boundaries(i)[0]
                assert ref_state["time"] == datetime(2000, 1, 1, 1, 0)
                assert not np.array_equal(writes["surface_temperature"], initial_ts)
                # Verify step used the mean of the 4 calls (0..3), not 6.
                rho_c = (
                    float(surface_for_raw._entries[0].model._params.sea_water_density)
                    * float(surface_for_raw._entries[0].model._params.sea_water_heat_capacity)
                )
                depth = float(surface_for_raw._entries[0].model._params.mixed_layer_depth)
                mean_net = np.mean([
                    _flux_perturbation(k)["downwelling_shortwave_flux_in_air"]
                    - _flux_perturbation(k)["upwelling_shortwave_flux_in_air"]
                    + _flux_perturbation(k)["downwelling_longwave_flux_in_air"]
                    - _flux_perturbation(k)["upwelling_longwave_flux_in_air"]
                    - _flux_perturbation(k)["surface_upward_sensible_heat_flux"]
                    - _flux_perturbation(k)["surface_upward_latent_heat_flux"]
                    for k in range(4)
                ])
                expected_ts = initial_ts + mean_net * interval.total_seconds() / (rho_c * depth)
                np.testing.assert_allclose(
                    writes["surface_temperature"], expected_ts, rtol=1e-12, atol=1e-14
                )
            elif i == 9:
                assert raw_surface.boundaries(i)[0]
                assert ref_state["time"] == datetime(2000, 1, 1, 2, 0)

            _assert_writes_match(raw_surface, writes, ref_surface, out)


@pytest.mark.parametrize("planet", PLANETS)
def test_numba_column_with_surface_matches_the_sympl_loop(planet):
    timestep = timedelta(minutes=10)
    interval = timedelta(hours=1)
    with planet_context(planet):
        components = demo_components(planet)
        state = _ocean_state(planet, components=components)
        ref_state = _ocean_state(planet, components=components)

        model_surface = CoupledSurface([
            Surface(_slab_ocean(planet), where="sea", fluxes="state", interval=interval),
        ])
        ref_surface = CoupledSurface([
            Surface(_slab_ocean(planet), where="sea", fluxes="state", interval=interval),
        ])
        ref_state.update(ref_surface.prime(ref_state))

        model = climt.build_column_model(
            state, timestep=timestep, surface=model_surface, **components
        )
        expected = sympl_loop(ref_state, components, timestep, 300, surface=ref_surface)
        model.run(300)

        skip = ("interface_residual", "surface_energy_closure_sea")
        _assert_state_matches(model, expected, rtol=1e-10, atol=1e-12, skip=skip)
        np.testing.assert_allclose(
            model.state["interface_residual"],
            ref_surface.interface_residual,
            rtol=1e-10,
            atol=1e-12,
        )
        np.testing.assert_allclose(
            model.state["surface_energy_closure_sea"],
            ref_surface.last_closure["sea"],
            rtol=1e-10,
            atol=1e-12,
        )


@pytest.mark.parametrize(
    "bad",
    ["bulk", "model", "partial mask", "over", "non-whole interval"],
)
def test_unsupported_surfaces_are_refused(bad):
    from climt._core.surface_coupling import SurfaceCoupler

    dt = 600.0
    with planet_context("earth"):
        state = _ocean_state("earth", with_forcing=True)
        ocean = _slab_ocean("earth")

        if bad == "bulk":
            surface = CoupledSurface([
                Surface(ocean, where="sea", fluxes="bulk", interval=timedelta(hours=1)),
            ])
            match = "bulk"
        elif bad == "model":
            class ModelFluxSurface(sympl.DiagnosticComponent):
                input_properties = {"surface_temperature": {"dims": ["*"], "units": "degK"}}
                diagnostic_properties = {
                    "surface_upward_sensible_heat_flux": {"dims": ["*"], "units": "W m^-2"},
                    "surface_upward_latent_heat_flux": {"dims": ["*"], "units": "W m^-2"},
                }

                def array_call(self, s):
                    z = np.zeros_like(s["surface_temperature"])
                    return {
                        "surface_upward_sensible_heat_flux": z,
                        "surface_upward_latent_heat_flux": z,
                    }

            surface = CoupledSurface([
                Surface(ModelFluxSurface(), where="sea", fluxes="model",
                        interval=timedelta(hours=1)),
            ])
            match = "model"
        elif bad == "partial mask":
            state["area_type"].values[...] = "land"
            surface = CoupledSurface([
                Surface(ocean, where="sea", fluxes="state", interval=timedelta(hours=1)),
            ])
            match = "partial mask|no surface"
        elif bad == "over":
            class UpperSurface(sympl.DiagnosticComponent):
                input_properties = {"surface_temperature": {"dims": ["*"], "units": "degK"}}
                diagnostic_properties = {
                    "heat_flux_into_surface_below": {"dims": ["*"], "units": "W m^-2"},
                }

                def array_call(self, s):
                    return {"heat_flux_into_surface_below": np.zeros_like(s["surface_temperature"])}

            surface = CoupledSurface([
                Surface(ocean, where="sea", fluxes="bulk", interval=timedelta(hours=1), name="sea"),
                Surface(UpperSurface(), where="sea", fluxes="state", interval=timedelta(hours=1),
                        over="sea", name="ice"),
            ])
            match = "over|one Surface"
        elif bad == "non-whole interval":
            dt = 45.0 * 60.0
            surface = CoupledSurface([
                Surface(ocean, where="sea", fluxes="state", interval=timedelta(hours=1)),
            ])
            match = "whole|1 h"
        else:
            raise AssertionError(bad)

        with pytest.raises(CompileError, match=match):
            SurfaceCoupler.build(surface, state, dt)


def test_prescribed_callable_is_refused_for_non_numpy_xp():
    from climt._core.surface_coupling import SurfaceCoupler

    with planet_context("earth"):
        state = _ocean_state("earth", with_forcing=True)
        ocean = _slab_ocean("earth", prescribed_heat_convergence=True)

        def q_flux(time, s=None):
            return np.zeros((1, 1), dtype=np.float64)

        q_flux.units = "W m^-2"
        surface = CoupledSurface([
            Surface(
                ocean,
                where="sea",
                fluxes="state",
                interval=timedelta(hours=1),
                prescribed={"ocean_heat_transport_convergence": q_flux},
            ),
        ])
        with pytest.raises(CompileError, match="ocean_heat_transport_convergence"):
            SurfaceCoupler.build(surface, state, 600.0, xp=object())


def test_prescribed_callable_midpoint_and_floor_closure_match_coupled_surface():
    from climt._core.surface_coupling import SurfaceCoupler

    dt = timedelta(minutes=10)
    interval = timedelta(hours=1)
    start = datetime(2000, 1, 1, 0, 0)
    seen_ref_times = []
    seen_raw_times = []

    def make_q_flux(seen):
        def q_flux(time, s=None):
            seen.append(time)
            return np.full((1, 1), -5000.0 - time.minute * 10.0, dtype=np.float64)

        q_flux.units = "W m^-2"
        return q_flux

    with planet_context("earth"):
        ref_state = _ocean_state("earth", start_time=start, with_forcing=True)
        raw_init_state = _ocean_state("earth", start_time=start, with_forcing=True)

        ref_surface = CoupledSurface([
            Surface(
                _slab_ocean("earth", minimum_temperature=289.99,
                            prescribed_heat_convergence=True),
                where="sea",
                fluxes="state",
                interval=interval,
                prescribed={"ocean_heat_transport_convergence": make_q_flux(seen_ref_times)},
            ),
        ])
        surface_for_raw = CoupledSurface([
            Surface(
                _slab_ocean("earth", minimum_temperature=289.99,
                            prescribed_heat_convergence=True),
                where="sea",
                fluxes="state",
                interval=interval,
                prescribed={"ocean_heat_transport_convergence": make_q_flux(seen_raw_times)},
            ),
        ])

        ref_state.update(ref_surface.prime(ref_state))
        raw_surface = SurfaceCoupler.build(surface_for_raw, raw_init_state, dt.total_seconds())
        raw, specs = _extract_raw(raw_init_state)
        raw.update({k: v.copy() for k, v in raw_surface.primed.items()})
        carry = raw_surface.initial_carry()

        for i in range(12):
            values = _flux_perturbation(i)
            _apply_perturbation_sympl(ref_state, values)
            _apply_perturbation_raw(raw, specs, values)

            ref_state["time"] += dt
            out = ref_surface(ref_state)
            ref_state.update(out)

            # Exercise the accumulate/boundary/step/keep decomposition directly.
            writes, carry = raw_surface.update(
                raw, carry, raw_surface.boundaries(i), step_index=i, xp=np)
            raw.update(writes)

            _assert_writes_match(raw_surface, writes, ref_surface, out)

        assert seen_raw_times == seen_ref_times == [
            datetime(2000, 1, 1, 0, 30),
            datetime(2000, 1, 1, 1, 30),
        ]
        assert float(raw["ocean_freezing_floor_heat_flux"].item()) > 0.0
        # Float64 cancellation in rho_c * H * T / dt (~1.7e7 W m^-2) limits closure to ~1e-9.
        assert abs(float(raw[raw_surface.surfaces[0].closure_field].item())) < 1e-9


def test_extra_specs_take_precedence_over_primed_state_specs():
    from climt._core.compile import ArraySpec
    from climt._core.surface_coupling import SurfaceCoupler

    class TransposedFluxDiagnostic(sympl.DiagnosticComponent):
        input_properties = {
            "air_temperature": {"dims": ["mid_levels", "lat", "lon"], "units": "degK"},
            "air_pressure_on_interface_levels": {
                "dims": ["interface_levels", "lat", "lon"], "units": "Pa"
            },
        }
        diagnostic_properties = {
            "downwelling_shortwave_flux_in_air": {
                "dims": ["interface_levels", "lat", "lon"], "units": "W m^-2"
            },
            "upwelling_shortwave_flux_in_air": {
                "dims": ["interface_levels", "lat", "lon"], "units": "W m^-2"
            },
            "downwelling_longwave_flux_in_air": {
                "dims": ["interface_levels", "lat", "lon"], "units": "W m^-2"
            },
            "upwelling_longwave_flux_in_air": {
                "dims": ["interface_levels", "lat", "lon"], "units": "W m^-2"
            },
            "surface_upward_sensible_heat_flux": {
                "dims": ["lon", "lat"], "units": "kW m^-2"
            },
            "surface_upward_latent_heat_flux": {
                "dims": ["lon", "lat"], "units": "kW m^-2"
            },
            "surface_downward_eastward_stress": {"dims": ["lat", "lon"], "units": "N m^-2"},
            "surface_downward_northward_stress": {"dims": ["lat", "lon"], "units": "N m^-2"},
        }

        def array_call(self, s):
            _, nlat, nlon = s["air_temperature"].shape
            nint = 6
            sw_down = np.zeros((nint, nlat, nlon), dtype=np.float64)
            sw_down[0, :, :] = 300.0
            sw_up = np.zeros((nint, nlat, nlon), dtype=np.float64)
            sw_up[0, :, :] = 30.0
            lw_down = np.zeros((nint, nlat, nlon), dtype=np.float64)
            lw_down[0, :, :] = 320.0
            lw_up = np.zeros((nint, nlat, nlon), dtype=np.float64)
            lw_up[0, :, :] = 390.0
            sh = np.array([[0.01, 0.02], [0.03, 0.04], [0.05, 0.06]], dtype=np.float64)
            lh = np.array([[0.05, 0.06], [0.07, 0.08], [0.09, 0.10]], dtype=np.float64)
            return {
                "downwelling_shortwave_flux_in_air": sw_down,
                "upwelling_shortwave_flux_in_air": sw_up,
                "downwelling_longwave_flux_in_air": lw_down,
                "upwelling_longwave_flux_in_air": lw_up,
                "surface_upward_sensible_heat_flux": sh,
                "surface_upward_latent_heat_flux": lh,
                "surface_downward_eastward_stress": np.full((nlat, nlon), 0.05),
                "surface_downward_northward_stress": np.full((nlat, nlon), -0.02),
            }

    dt = timedelta(minutes=10)
    interval = timedelta(hours=1)
    with planet_context("earth"):
        diag = TransposedFluxDiagnostic()
        grid = climt.get_grid(nx=3, ny=2, nz=5)
        state = climt.get_default_state([diag], grid_state=grid)
        state["time"] = datetime(2000, 1, 1, 0, 0)
        state["air_temperature"].values[...] = 288.0
        backend = sympl.get_backend()
        state["area_type"] = backend.create_quantity(
            np.full((2, 3), "sea", dtype="<U3"),
            name="area_type", units="dimensionless", dims=("lat", "lon"),
        )
        state["surface_temperature"] = backend.create_quantity(
            np.full((2, 3), 290.0, dtype=np.float64),
            name="surface_temperature", units="degK", dims=("lat", "lon"),
        )
        state["surface_specific_humidity"] = backend.create_quantity(
            np.zeros((2, 3), dtype=np.float64),
            name="surface_specific_humidity", units="kg/kg", dims=("lat", "lon"),
        )
        state["deep_ocean_temperature"] = backend.create_quantity(
            np.full((2, 3), 285.0, dtype=np.float64),
            name="deep_ocean_temperature", units="degK", dims=("lat", "lon"),
        )
        # Ensure fluxes are absent from initial state so surface.prime() synthesizes
        # them in ("lat", "lon") and "W m^-2" while diag writes ("lon", "lat") "kW m^-2".
        for flux_name in ("surface_upward_sensible_heat_flux", "surface_upward_latent_heat_flux"):
            state.pop(flux_name, None)

        components = {"diagnostic_components": [diag]}
        model_surface = CoupledSurface([
            Surface(_slab_ocean("earth"), where="sea", fluxes="state", interval=interval),
        ])
        ref_surface = CoupledSurface([
            Surface(_slab_ocean("earth"), where="sea", fluxes="state", interval=interval),
        ])
        ref_state = dict(state)
        ref_state.update(ref_surface.prime(ref_state))

        model = climt.build_column_model(
            state, timestep=dt, surface=model_surface, **components
        )
        assert model.specs["surface_upward_sensible_heat_flux"] == ArraySpec(
            "kW m^-2", ("lon", "lat"), (3, 2)
        )
        assert model.specs["surface_upward_latent_heat_flux"] == ArraySpec(
            "kW m^-2", ("lon", "lat"), (3, 2)
        )

        expected = sympl_loop(ref_state, components, dt, 12, surface=ref_surface)
        model.run(12)

        skip = ("interface_residual", "surface_energy_closure_sea")
        _assert_state_matches(model, expected, rtol=1e-12, atol=1e-14, skip=skip)
        np.testing.assert_allclose(
            model.state["interface_residual"],
            ref_surface.interface_residual,
            rtol=1e-12,
            atol=1e-14,
        )
        np.testing.assert_allclose(
            model.state["surface_energy_closure_sea"],
            ref_surface.last_closure["sea"],
            rtol=1e-12,
            atol=1e-14,
        )

        # Also exercise SurfaceCoupler.build directly with extra_specs overriding
        # surface_specific_humidity and surface_temperature in transposed dims/units.
        direct_state = dict(state)
        direct_state.update(diag(state))
        direct_ref_surface = CoupledSurface([
            Surface(_slab_ocean("earth"), where="sea", fluxes="state", interval=interval),
        ])
        direct_raw_surface = CoupledSurface([
            Surface(_slab_ocean("earth"), where="sea", fluxes="state", interval=interval),
        ])
        direct_ref_state = dict(direct_state)
        direct_ref_state.update(direct_ref_surface.prime(direct_ref_state))

        extra_specs = {
            "surface_temperature": ArraySpec("degC", ("lon", "lat"), (3, 2)),
            "surface_specific_humidity": ArraySpec("g/kg", ("lon", "lat"), (3, 2)),
            "surface_upward_sensible_heat_flux": ArraySpec("kW m^-2", ("lon", "lat"), (3, 2)),
            "surface_upward_latent_heat_flux": ArraySpec("kW m^-2", ("lon", "lat"), (3, 2)),
        }
        raw_surface = SurfaceCoupler.build(
            direct_raw_surface, direct_state, dt.total_seconds(), extra_specs=extra_specs
        )
        for field_name, expected_spec in extra_specs.items():
            assert raw_surface.output_specs[field_name] == expected_spec
        assert raw_surface.input_specs["surface_temperature"] == extra_specs["surface_temperature"]

        raw = {}
        for name, value in direct_state.items():
            if name == "time":
                continue
            if name in extra_specs:
                spec = extra_specs[name]
                raw[name] = np.array(
                    value.to_units(spec.units).transpose(*spec.dims).values, order="C"
                )
            else:
                raw[name] = np.array(value.values, order="C")
        carry = raw_surface.initial_carry()
        for i in range(6):
            direct_ref_state["time"] += dt
            out = direct_ref_surface(direct_ref_state)
            direct_ref_state.update(out)
            writes, carry = raw_surface.update(raw, carry, raw_surface.boundaries(i), step_index=i, xp=np)
            raw.update(writes)
            _assert_writes_match(raw_surface, writes, direct_ref_surface, out)


# --- several masked surfaces -----------------------------------------------------------

_NY, _NX = 3, 4
_WEST = np.zeros((_NY, _NX), dtype=bool)
_WEST[:, :2] = True
_WEST[0, 2] = True          # not a rectangle
_DT = timedelta(minutes=10)


class _FixedSkin(sympl.DiagnosticComponent):
    """A surface with a prescribed temperature that reads no state field."""

    input_properties = {"latitude": {"dims": ["*"], "units": "degrees_north"}}
    diagnostic_properties = {"surface_temperature": {"dims": ["*"], "units": "degK"}}

    def array_call(self, state):
        return {"surface_temperature": 300.0 + 0.01 * state["latitude"]}


def _grid_state(area_type=None, dtype="<U4"):
    grid = climt.get_grid(nx=_NX, ny=_NY, nz=5)
    state = climt.get_default_state(
        [climt.SurfaceSpecificHumidity(), _slab_ocean("earth")], grid_state=grid)
    state["time"] = datetime(2000, 1, 1)
    backend = sympl.get_backend()
    if area_type is None:
        area_type = np.full((_NY, _NX), "sea")
    state["area_type"] = backend.create_quantity(
        np.array(area_type, dtype=dtype), name="area_type", units="dimensionless",
        dims=("lat", "lon"))
    ramp = np.arange(_NY * _NX, dtype=np.float64).reshape(_NY, _NX)
    for name, value in (("surface_temperature", 285.0 + 0.5 * ramp),
                        ("deep_ocean_temperature", 280.0 + 0.3 * ramp)):
        state[name] = backend.create_quantity(value, name=name, units="degK",
                                              dims=("lat", "lon"))
    n_int = state["air_pressure_on_interface_levels"].shape[0]
    for name, (dims, units) in _SURFACE_FLUX_SPECS.items():
        shape = (n_int, _NY, _NX) if "interface_levels" in dims else (_NY, _NX)
        state[name] = backend.create_quantity(np.zeros(shape), name=name, units=units,
                                              dims=dims)
    _apply_perturbation_sympl(state, _varying(0))
    return state


def _varying(step):
    """``_flux_perturbation`` with a different value in every cell."""
    ramp = 1.0 + 0.02 * np.arange(_NY * _NX, dtype=np.float64).reshape(_NY, _NX)
    return {name: value * ramp for name, value in _flux_perturbation(step).items()}


def _split_surfaces(first=timedelta(hours=1), second=timedelta(hours=3)):
    return CoupledSurface([
        Surface(_slab_ocean("earth"), where=_WEST.copy(), fluxes="state", interval=first,
                name="west"),
        Surface(_slab_ocean("earth"), where=~_WEST, fluxes="state", interval=second,
                name="east"),
    ])


def _compare_with_multisurface(make_surfaces, make_state, n_steps=144, rtol=1e-12):
    from climt._core.surface_coupling import SurfaceCoupler

    reference = make_surfaces()
    ref_state = make_state()
    ref_state.update(reference.prime(ref_state))
    coupler = SurfaceCoupler.build(make_surfaces(), make_state(), _DT.total_seconds())
    raw, specs = _extract_raw(make_state())
    raw.update({k: v.copy() for k, v in coupler.primed.items()})
    carry = coupler.initial_carry()
    residuals = []
    for step in range(n_steps):
        values = _varying(step)
        _apply_perturbation_sympl(ref_state, values)
        _apply_perturbation_raw(raw, specs, values)
        ref_state["time"] += _DT
        out = reference(ref_state)
        ref_state.update(out)
        writes, carry = coupler.update(raw, carry, coupler.boundaries(step), step_index=step)
        raw.update(writes)
        for name, quantity in out.items():
            spec = coupler.output_specs[name]
            expected = np.asarray(quantity.to_units(spec.units).transpose(*spec.dims).values)
            np.testing.assert_allclose(writes[name], expected, rtol=rtol, atol=1e-14,
                                       err_msg="{} at step {}".format(name, step))
        expected = reference.interface_residual
        residuals.append(expected)
        if expected is None:
            assert np.isnan(writes["interface_residual"]), step
        else:
            np.testing.assert_allclose(writes["interface_residual"], expected, rtol=rtol,
                                       atol=1e-12, err_msg=str(step))
        for name, closure in reference.last_closure.items():
            got = writes["surface_energy_closure_" + name]
            if closure is None:
                assert np.isnan(got), (name, step)
            else:   # cancellation in rho c H T / dt limits the closure to ~1e-9 W m^-2
                np.testing.assert_allclose(got, closure, rtol=rtol, atol=1e-8,
                                           err_msg="{} at step {}".format(name, step))
    return coupler, raw, residuals


def test_two_masked_surfaces_match_multisurface():
    with planet_context("earth"):
        coupler, raw, residuals = _compare_with_multisurface(_split_surfaces, _grid_state)
        assert coupler.boundaries(5) == (True, False)
        assert coupler.boundaries(17) == (True, True)
        assert set(coupler.initial_carry()["surfaces"]) == {"west", "east"}
        assert residuals[16] is None and residuals[17] is not None
        # The two surfaces did step, differently, on their own cells.
        change = raw["surface_temperature"] - _grid_state()["surface_temperature"].values
        assert np.all(change != 0.0)


def test_interval_none_steps_every_call():
    with planet_context("earth"):
        coupler, _, residuals = _compare_with_multisurface(
            lambda: _split_surfaces(first=None), _grid_state, n_steps=36)
        assert coupler.boundaries(0) == (True, False)
        assert coupler.boundaries(7) == (True, False)
        assert residuals[17] is not None


def _sea_and_skin():
    return CoupledSurface([
        Surface(_slab_ocean("earth"), where="sea", fluxes="state",
                interval=timedelta(hours=1), name="sea"),
        Surface(_FixedSkin(), where="land", fluxes="state", interval=None, name="land"),
    ])


def _sea_land(dtype="<U4"):
    area = np.where(_WEST, "sea", "land")
    return _grid_state(area, dtype=dtype if dtype[1] == "U" else "S4")


def test_nan_off_cells_does_not_reach_residual():
    def state():
        out = _sea_land()
        for name in ("surface_temperature", "deep_ocean_temperature"):
            out[name].values[~_WEST] = np.nan
        return out

    with planet_context("earth"):
        _, raw, residuals = _compare_with_multisurface(_sea_and_skin, state, n_steps=18)
        assert np.isfinite(residuals[-1])
        assert np.isfinite(raw["interface_residual"])
        assert np.isfinite(raw["surface_energy_closure_sea"])
        assert np.all(np.isfinite(raw["surface_temperature"]))


def test_empty_mask_surface_is_inert():
    def surfaces():
        return CoupledSurface([
            Surface(_slab_ocean("earth"), where="sea", fluxes="state",
                    interval=timedelta(hours=1), name="sea"),
            Surface(_slab_ocean("earth"), where="land_ice", fluxes="state",
                    interval=timedelta(hours=1), name="ice"),
        ])

    with planet_context("earth"):
        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            coupler, raw, residuals = _compare_with_multisurface(
                surfaces, _grid_state, n_steps=18)
        assert len(coupler.boundaries(5)) == 2
        assert np.isfinite(residuals[-1])
        assert np.isnan(raw["surface_energy_closure_ice"])


def test_bytes_area_type_matches_str():
    with planet_context("earth"):
        _, raw_bytes, _ = _compare_with_multisurface(
            _sea_and_skin, lambda: _sea_land("|S4"), n_steps=18)
        _, raw_str, _ = _compare_with_multisurface(_sea_and_skin, _sea_land, n_steps=18)
        for name in ("surface_temperature", "deep_ocean_temperature", "interface_residual"):
            np.testing.assert_array_equal(raw_bytes[name], raw_str[name], err_msg=name)


@pytest.mark.jax
@pytest.mark.parametrize("first", [timedelta(hours=1), None])
def test_two_masked_surfaces_jax_matches_numpy(first):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)

    with planet_context("earth"):
        def build(backend):
            state = _grid_state()
            return climt.build_column_model(
                state, timestep=_DT, surface=_split_surfaces(first=first), backend=backend)

        numba_model, jax_model = build("numba"), build("jax")
        numba_model.run(40)
        jax_model.run(40, outputs=["surface_temperature"])
        for name, value in jax_model.state.items():
            np.testing.assert_allclose(
                np.asarray(value), numba_model.state[name], rtol=1e-10,
                atol=1e-8 if name.startswith("surface_energy_closure") else 1e-12,
                err_msg=name)
        assert np.isfinite(numba_model.state["interface_residual"])


def test_two_masked_surfaces_restart_between_boundaries():
    with planet_context("earth"):
        def build():
            return climt.build_column_model(
                _grid_state(), timestep=_DT, surface=_split_surfaces())

        whole, first, second = build(), build(), build()
        whole.run(40)
        first.run(20)       # both windows are open
        second.restore(first.checkpoint())
        second.run(20)
        for name, value in whole.state.items():
            np.testing.assert_array_equal(second.state[name], value, err_msg=name)


@pytest.mark.parametrize("option", ["over=", "implicit", "air_response", "bulk", "model"])
def test_unsupported_options_raise_by_name(option):
    from climt._core.surface_coupling import SurfaceCoupler

    hour = timedelta(hours=1)
    with planet_context("earth"):
        kwargs = {}
        if option == "over=":
            class Upper(_FixedSkin):
                diagnostic_properties = dict(
                    _FixedSkin.diagnostic_properties,
                    heat_flux_into_surface_below={"dims": ["*"], "units": "W m^-2"})

            surfaces = [
                Surface(_slab_ocean("earth"), where="sea", interval=hour, name="sea"),
                Surface(Upper(), where="sea", fluxes="state", interval=hour, over="sea",
                        name="ice"),
            ]
        elif option == "air_response":
            surfaces = [Surface(_slab_ocean("earth"), where="sea", fluxes="state",
                                interval=hour)]
            kwargs["air_response"] = True
        elif option == "model":
            class Model(_FixedSkin):
                diagnostic_properties = {
                    "surface_upward_sensible_heat_flux": {"dims": ["*"], "units": "W m^-2"},
                    "surface_upward_latent_heat_flux": {"dims": ["*"], "units": "W m^-2"},
                }

            surfaces = [Surface(Model(), where="sea", fluxes="model")]
        else:
            model = climt.SeaIce(implicit_surface_flux=True) if option == "implicit" else _slab_ocean("earth")
            surfaces = [Surface(model, where="sea", fluxes=option,
                                interval=None if option == "implicit" else hour)]
        with pytest.raises(CompileError, match=option):
            SurfaceCoupler.build(CoupledSurface(surfaces, **kwargs), _grid_state(), 600.0)
