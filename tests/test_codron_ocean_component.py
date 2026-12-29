"""CodronOcean: the sympl Stepper around the Codron (2012) ocean kernels."""
from datetime import timedelta

import numpy as np
import pytest
import sympl
from sympl import get_constant, set_constant

import climt
from climt import CodronOcean
from climt._components.codron_ocean.kernels import OceanParameters
from climt._core.saturation import huang_q_sat, saturation_params

HOUR = timedelta(hours=1)


@pytest.fixture(autouse=True, params=["xarray", "unyt"])
def backend(request):
    """Run every test under sympl's DataArray backend and climt's UnytBackend.

    Other test modules switch to UnytBackend at import, so a full-suite run
    may reach this module under either; the previous backend is restored.
    """
    previous = sympl.get_backend()
    sympl.set_backend(sympl.DataArrayBackend() if request.param == "xarray"
                      else climt.UnytBackend())
    yield request.param
    sympl.set_backend(previous)


def ocean_state(ocean, nx=16, ny=8):
    return climt.get_default_state([ocean], grid_state=climt.get_grid(nx=nx, ny=ny))


def set_values(state, name, value):
    state[name].values[:] = value


def test_default_state_has_ocean_fields(backend):
    state = ocean_state(CodronOcean())
    if backend == "unyt":
        assert isinstance(state["deep_ocean_temperature"], climt.UnytStateContainer)
    assert "deep_ocean_temperature" in state
    assert "surface_net_downward_heat_flux" in state
    assert state["deep_ocean_temperature"].dims == state["surface_temperature"].dims
    assert np.all(np.isfinite(state["deep_ocean_temperature"].values))
    assert np.all(np.isfinite(state["surface_net_downward_heat_flux"].values))


def test_constructor_defaults_are_case_7b():
    """Codron's Case 7b, with rho and c from the registry (density_of_sea_water,
    heat_capacity_of_sea_water) rather than Generic-PCM's 3994."""
    params = CodronOcean()._params
    assert params == OceanParameters()
    assert params.sea_water_density == get_constant("density_of_sea_water", "kg m^-3")
    assert params.sea_water_heat_capacity == get_constant("heat_capacity_of_sea_water",
                                                          "J kg^-1 K^-1")
    assert params == OceanParameters(
        mixed_layer_depth=50.0, deep_layer_depth=150.0,
        sea_water_density=params.sea_water_density,
        sea_water_heat_capacity=params.sea_water_heat_capacity, ekman_friction=1e-5,
        ekman=True, sverdrup=True,
        gent_mcwilliams=True, substep_seconds=3600.0, gm_diffusivity=2000.0,
        gm_max_slope=2e-3, gm_vertical_scale=500.0, gm_minimum_stratification=0.25,
        horizontal_diffusivity=8000.0, diffusivity_reference_depth=50.0, diffusion=True,
        convective_adjustment=True)


def test_runs_in_build_column_model():
    state = ocean_state(CodronOcean())
    set_values(state, "surface_temperature", 290.0)
    set_values(state, "deep_ocean_temperature", 290.0)
    set_values(state, "surface_net_downward_heat_flux", 100.0)
    ts0 = state["surface_temperature"].values.copy()
    model = climt.build_column_model(state, timestep=HOUR, steppers=[CodronOcean()])
    model.step()
    dts = model.state["surface_temperature"] - ts0
    params = OceanParameters()
    expected = 3600 * 100 / (params.sea_water_density * params.sea_water_heat_capacity * 50)
    # Ts ~ 290 K is stored to a spacing (one ulp) of 5.7e-14 K. Rounding to half
    # an ulp is ~1.6e-11 of the 1.76e-3 K change (1.4e-12 measured), so rtol 1e-12
    # can fail on round-off alone. Compare the change to an absolute 1e-12 K.
    np.testing.assert_allclose(dts, expected, rtol=0, atol=1e-12)
    np.testing.assert_array_equal(model.state["deep_ocean_temperature"], 290.0)


def test_refuses_scenarios():
    state = ocean_state(CodronOcean())
    with pytest.raises(climt.CompileError) as info:
        climt.build_column_model(state, timestep=HOUR, steppers=[CodronOcean()],
                                 scenarios=climt.Scenarios(2))
    assert "CodronOcean" in str(info.value)


def test_pure_slab_matches_slab_surface():
    slab = climt.SlabSurface()
    state = climt.get_default_state(
        [slab, CodronOcean()], grid_state=climt.get_grid(nx=16, ny=8, nz=10))
    set_values(state, "area_type", "sea")
    rng = np.random.default_rng(0)
    shape = state["surface_temperature"].shape
    set_values(state, "surface_temperature", 285.0 + 10 * rng.random(shape))
    for name, base in (("downwelling_shortwave_flux_in_air", 300.0),
                       ("upwelling_shortwave_flux_in_air", 20.0),
                       ("downwelling_longwave_flux_in_air", 350.0),
                       ("upwelling_longwave_flux_in_air", 400.0)):
        set_values(state, name, base + 50 * rng.random(state[name].shape))
    set_values(state, "surface_upward_sensible_heat_flux", 10 + 20 * rng.random(shape))
    set_values(state, "surface_upward_latent_heat_flux", 50 + 80 * rng.random(shape))

    def surface(name):
        return state[name].values[0]  # interface 0 is the surface

    flux = (surface("downwelling_shortwave_flux_in_air")
            - surface("upwelling_shortwave_flux_in_air")
            + surface("downwelling_longwave_flux_in_air")
            - surface("upwelling_longwave_flux_in_air")
            - state["surface_upward_sensible_heat_flux"].values
            - state["surface_upward_latent_heat_flux"].values)
    set_values(state, "surface_net_downward_heat_flux", flux)

    tendencies, _ = slab(state)
    # SlabSurface takes rho and c from the state; give the registry the same.
    set_constant("density_of_sea_water", float(state["surface_material_density"].values[0, 0]),
                 "kg m^-3")
    set_constant("heat_capacity_of_sea_water",
                 float(state["surface_thermal_capacity"].values[0, 0]), "J kg^-1 K^-1")
    ocean = CodronOcean(
        ekman=False, gent_mcwilliams=False, diffusion=False, convective_adjustment=False,
        mixed_layer_depth=float(state["ocean_mixed_layer_thickness"].values[0, 0]))
    _, new = ocean(state, HOUR)
    dts = new["surface_temperature"].values - state["surface_temperature"].values
    expected = 3600 * tendencies["surface_temperature"].transpose("lat", "lon").values
    # As in test_runs_in_build_column_model, round-off of Ts ~ 290 K limits the
    # change to an absolute, not relative, tolerance.
    np.testing.assert_allclose(dts, expected, rtol=0, atol=1e-12)
    assert np.abs(expected).max() > 1e-4  # the comparison is not trivially zero


def mixed_surface_state(ocean):
    """A state with land and sea-ice cells, winds, gradients and forcing."""
    state = ocean_state(ocean)
    area = np.full(state["area_type"].shape, "sea", dtype="S100")
    area[2:4, 3:7] = "land"
    area[0, :5] = "sea_ice"
    area[5, 10] = "land"
    state["area_type"].values[:] = area
    lat = state["latitude"].values
    lon = state["longitude"].values
    set_values(state, "surface_temperature", 300.0 - 0.3 * np.abs(lat) + np.cos(np.deg2rad(lon)))
    set_values(state, "deep_ocean_temperature", 285.0 - 0.1 * np.abs(lat))
    set_values(state, "surface_downward_eastward_stress", 0.1 * np.sin(np.deg2rad(3 * lat)))
    set_values(state, "surface_downward_northward_stress", 0.02 * np.cos(np.deg2rad(lon)))
    set_values(state, "surface_net_downward_heat_flux", 50.0 * np.cos(np.deg2rad(lat)) - 20.0)
    set_values(state, "surface_specific_humidity", 0.0123)
    return state, area


def test_non_sea_cells_untouched():
    ocean = CodronOcean()
    state, area = mixed_surface_state(ocean)
    diagnostics, new = ocean(state, timedelta(hours=6))
    not_sea = area != b"sea"
    for name, values in (("surface_temperature", new["surface_temperature"]),
                         ("deep_ocean_temperature", new["deep_ocean_temperature"]),
                         ("surface_specific_humidity",
                          diagnostics["surface_specific_humidity"])):
        values = values.transpose("lat", "lon").values
        assert np.all(np.isfinite(values)), name
        np.testing.assert_array_equal(values[not_sea], state[name].values[not_sea], err_msg=name)
    # The sea cells did change: the test exercises the transports.
    sea = ~not_sea
    assert np.all(new["surface_temperature"].values[sea]
                  != state["surface_temperature"].values[sea])
    for name in ("ocean_heat_convergence_from_ekman",
                 "ocean_heat_convergence_from_gent_mcwilliams",
                 "ocean_heat_convergence_from_diffusion", "ocean_upward_mass_flux"):
        values = diagnostics[name].values
        assert np.all(np.isfinite(values)), name
        np.testing.assert_array_equal(values[not_sea], 0.0, err_msg=name)


def test_surface_humidity_is_saturated_on_sea():
    ocean = CodronOcean()
    state, area = mixed_surface_state(ocean)
    diagnostics, new = ocean(state, HOUR)
    sea = area == b"sea"
    expected = huang_q_sat(new["surface_temperature"].values[sea],
                           state["surface_air_pressure"].values[sea],
                           saturation_params())
    q = diagnostics["surface_specific_humidity"].to_units("kg/kg").values
    np.testing.assert_allclose(q[sea], expected, rtol=1e-14, atol=0)


def test_grid_is_cached_and_rebuilt_when_area_type_changes():
    ocean = CodronOcean()
    state, _ = mixed_surface_state(ocean)
    cell = (6, 8)
    assert state["area_type"].values[cell] == b"sea"

    _, first = ocean(state, HOUR)
    grid = ocean._grid
    ocean(state, HOUR)
    assert ocean._grid is grid  # unchanged inputs reuse the cached grid
    assert first["surface_temperature"].values[cell] != state["surface_temperature"].values[cell]

    state["area_type"].values[cell] = b"land"
    diagnostics, second = ocean(state, HOUR)
    assert ocean._grid is not grid
    # Model order is north-first: ocean row nlat-1-6 holds model row 6.
    assert ocean._grid.sea[ocean._grid.sea.shape[0] - 1 - cell[0], cell[1]] == 0.0
    for name, new in (("surface_temperature", second), ("deep_ocean_temperature", second),
                      ("surface_specific_humidity", diagnostics)):
        assert new[name].values[cell] == state[name].values[cell], name
    neighbour = (6, 9)
    assert (second["surface_temperature"].values[neighbour]
            != state["surface_temperature"].values[neighbour])


def test_order_flip_matches_ocean_step_on_reversed_arrays():
    from climt._components.codron_ocean.geometry import build_ocean_grid
    from climt._components.codron_ocean.kernels import ocean_step
    ocean = CodronOcean()
    state = ocean_state(ocean)
    lat = state["latitude"].values
    assert lat[0, 0] > lat[-1, 0]  # north-first
    shape = lat.shape
    rng = np.random.default_rng(11)
    area = np.full(shape, "sea", dtype="S100")
    area[1:3, 2:6] = "land"
    area[5, 12] = "land"
    state["area_type"].values[:] = area
    td = 275 + 5 * rng.random(shape)
    ts = td + 0.5 + 10 * rng.random(shape)
    fields = {"surface_temperature": ts, "deep_ocean_temperature": td,
              "surface_downward_eastward_stress": 0.1 * rng.standard_normal(shape),
              "surface_downward_northward_stress": 0.1 * rng.standard_normal(shape),
              "surface_net_downward_heat_flux": 100 * rng.standard_normal(shape)}
    for name, value in fields.items():
        set_values(state, name, value)
    diagnostics, new = ocean(state, timedelta(hours=6))

    grid = build_ocean_grid(lat, state["longitude"].values, area.astype(str),
                            get_constant("planetary_radius", "m"),
                            get_constant("planetary_rotation_rate", "s^-1"))
    r = {k: v[::-1] for k, v in fields.items()}
    forcing = {"net_downward_heat_flux": r["surface_net_downward_heat_flux"],
               "tau_x": r["surface_downward_eastward_stress"],
               "tau_y": r["surface_downward_northward_stress"]}
    ts1, td1, d = ocean_step(r["surface_temperature"], r["deep_ocean_temperature"],
                             forcing, grid, OceanParameters(), 6 * 3600.0)
    expected = {"surface_temperature": (new, ts1), "deep_ocean_temperature": (new, td1),
                "ocean_heat_convergence_from_ekman": (diagnostics, d["ekman"]),
                "ocean_heat_convergence_from_gent_mcwilliams":
                    (diagnostics, d["gent_mcwilliams"]),
                "ocean_heat_convergence_from_diffusion": (diagnostics, d["diffusion"]),
                "ocean_upward_mass_flux": (diagnostics, d["upward_mass_flux"])}
    for name, (src, ref) in expected.items():
        got = src[name].transpose("lat", "lon").values
        assert np.abs(ref).max() > 0, name
        np.testing.assert_allclose(got, ref[::-1], rtol=1e-14, atol=0, err_msg=name)


def _big_state(ocean):
    return ocean_state(ocean, nx=256, ny=128)


def test_unstable_substep_raises():
    state = _big_state(CodronOcean())
    with pytest.raises(ValueError, match="CodronOcean.*256.*128"):
        CodronOcean()(state, HOUR)


def test_stable_substep_and_no_diffusion_do_not_raise():
    from climt._components.codron_ocean.kernels import conductances
    from climt_fv.layers import max_stable_dt
    ocean = CodronOcean()
    state = _big_state(ocean)
    from climt._components.codron_ocean.geometry import build_ocean_grid
    grid = build_ocean_grid(state["latitude"].values, state["longitude"].values,
                            np.asarray(state["area_type"].values).astype(str),
                            get_constant("planetary_radius", "m"),
                            get_constant("planetary_rotation_rate", "s^-1"))
    bound = max_stable_dt(grid.area, *conductances(grid, ocean._params))
    assert bound < 3600.0
    CodronOcean(substep_seconds=0.9 * bound)(state, HOUR)
    CodronOcean(diffusion=False)(state, HOUR)
