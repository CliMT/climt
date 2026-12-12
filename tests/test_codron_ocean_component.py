"""CodronOcean: the sympl Stepper around the Codron (2012) ocean kernels."""
from datetime import timedelta

import numpy as np
import pytest
import sympl
from sympl import get_constant

import climt
from climt import CodronOcean, calculate_q_sat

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


def test_runs_in_build_column_model():
    state = ocean_state(CodronOcean())
    set_values(state, "surface_temperature", 290.0)
    set_values(state, "deep_ocean_temperature", 290.0)
    set_values(state, "surface_net_downward_heat_flux", 100.0)
    ts0 = state["surface_temperature"].values.copy()
    model = climt.build_column_model(state, timestep=HOUR, steppers=[CodronOcean()])
    model.step()
    dts = model.state["surface_temperature"] - ts0
    expected = 3600 * 100 / (1026 * 3994 * 50)
    # Ts ~ 290 K is stored to a spacing of 5.7e-14 K, so the 1.8e-3 K change
    # carries round-off of up to ~2e-11 relative (1.4e-12 measured): rtol 1e-12
    # fails on round-off alone. Compare the change to an absolute 1e-12 K.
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
    ocean = CodronOcean(
        ekman=False, gent_mcwilliams=False, diffusion=False, convective_adjustment=False,
        sea_water_density=float(state["sea_water_density"].values[0, 0]),
        sea_water_heat_capacity=float(state["surface_thermal_capacity"].values[0, 0]),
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
    rd = get_constant("gas_constant_of_dry_air", "J/kg/degK")
    rv = get_constant("gas_constant_of_vapor_phase", "J/kg/degK")
    expected = calculate_q_sat(new["surface_temperature"].values[sea],
                               state["surface_air_pressure"].values[sea], rd, rv)
    q = diagnostics["surface_specific_humidity"].to_units("kg/kg").values
    np.testing.assert_allclose(q[sea], expected, rtol=1e-14, atol=0)
