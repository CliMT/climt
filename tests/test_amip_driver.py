"""The Earth driver's surface coupling (examples/simcloud_test/amip_runs.py), without its dycore."""
import importlib.util
import os
from datetime import timedelta

import numpy as np
import pytest
import sympl
from sympl import DataArray

from .test_coupled_surface import write_climatology
from .test_surfaces import ALBEDOS, add_land_ice, advance, earth_state, sst_dataset, values

pytest.importorskip("gfs_dynamical_core")


@pytest.fixture(scope="module")
def driver():
    path = os.path.join(os.path.dirname(__file__), "..", "examples", "simcloud_test", "amip_runs.py")
    spec = importlib.util.spec_from_file_location("amip_runs", path)
    module = importlib.util.module_from_spec(spec)
    environment = dict(os.environ)        # the driver sets the thread-count variables
    try:
        spec.loader.exec_module(module)
    finally:
        os.environ.clear()
        os.environ.update(environment)
    return module


@pytest.fixture(autouse=True)
def dataarray_backend():
    sympl.set_backend(sympl.DataArrayBackend())


@pytest.mark.parametrize("radiation", ["rrtmg", "grey"])
@pytest.mark.parametrize("ocean", ["data", "slab", "slab-fixed", "codron"])
def test_surface_steps_for_every_ocean(driver, ocean, radiation, tmp_path):
    state, sea, land, ice = earth_state()
    if radiation == "rrtmg":        # its default state has the albedos
        add_land_ice(state)
    heat_convergence = None
    if ocean == "slab-fixed":
        heat_convergence = write_climatology(
            tmp_path / "q.nc", state, np.zeros((12,) + sea.shape), name="ocean_mixed_layer_heat_convergence")
    surface = driver.build_surface(driver.build_ocean(ocean, sst_dataset(), heat_convergence), radiation)
    assert [s.name for s in surface.surfaces] == ["sea", "land", "land_ice"]
    assert surface.surfaces[0].interval == (None if ocean == "data" else timedelta(hours=1))
    state.update(surface.prime(state, recompute=True))     # fills the land-ice fields
    for step in range(1, 7):
        before = values(state["surface_temperature"]).copy()
        advance(state, surface)
        assert surface.state_on_boundary() == (ocean == "data" or step == 6)
    for cells in (land, ice):
        assert np.any(values(state["surface_temperature"])[cells] != before[cells])
    checks = driver.surface_budget_checks(surface)
    assert set(checks) == {"interface residual"} | (set() if ocean == "data" else {"sea closure"})
    assert checks["interface residual"] < 1e-12
    assert all((name in state) == (radiation == "rrtmg") for name in ALBEDOS)


def test_start_file_from_the_old_coupling(driver):
    """Its land_ice_thickness is LandMask's (lat, lon) map; LandIceSurface needs its columns'."""
    state, _, _, ice = earth_state()
    surface = driver.build_surface(driver.build_ocean("data", sst_dataset()))
    land_ice = surface.surfaces[2].model
    state.update(land_ice.initial_fields(state))
    assert driver.fields_from_old_coupling(state, surface) == []
    state["land_ice_thickness"] = DataArray(np.where(ice, 3000.0, 0.0), dims=("lat", "lon"),
                                            attrs={"units": "m"})
    assert driver.fields_from_old_coupling(state, surface) == ["land_ice_thickness"]
    del state["land_ice_thickness"]
    assert driver.fields_from_old_coupling(state, surface) == ["land_ice_thickness"]
    state.update(surface.prime(state, recompute=True))
    assert driver.fields_from_old_coupling(state, surface) == []
    np.testing.assert_array_equal(values(state["land_ice_thickness"]), np.full(ice.sum(), 100.0))


def test_start_file_without_a_roughness_length(driver):
    """A state saved with SimpleBoundaryLayer; StableBoundaryLayer reads the field."""
    state, _, _, _ = earth_state()
    state.pop("surface_roughness_length", None)
    assert driver.add_roughness_length(state)
    field = state["surface_roughness_length"]
    assert field.dims == state["surface_temperature"].dims and field.attrs["units"] == "m"
    np.testing.assert_array_equal(field.values, 3.21e-5)
    field.values[...] = 0.1
    assert not driver.add_roughness_length(state)
    np.testing.assert_array_equal(state["surface_roughness_length"].values, 0.1)


def test_loaded_state_drops_the_old_net_heat_flux(driver, tmp_path):
    """The one-surface coupling left its mean forcing in the state. Nothing updates it now, so
    a run started from such a file would save the same values in every checkpoint."""
    state, sea, _, _ = earth_state()
    assert "surface_net_downward_heat_flux" in state
    path = str(tmp_path / "latest_state.nc")
    driver.save_checkpoint(state, 3, path)
    loaded, day = driver.load_checkpoint(path)
    assert day == 3 and loaded["time"] == state["time"]
    saved = {name for name, field in state.items() if isinstance(field, DataArray)}
    assert saved - set(loaded) == {"surface_net_downward_heat_flux"}


def add_daily_inputs(state, shape):
    """The fields daily_fields reads that earth_state lacks, all zero."""
    n_levels = state["air_temperature"].sizes["mid_levels"]
    for name in ("downwelling_shortwave_flux_in_air", "upwelling_shortwave_flux_in_air",
                 "downwelling_longwave_flux_in_air", "upwelling_longwave_flux_in_air"):
        state[name] = DataArray(np.zeros((n_levels + 1,) + shape), dims=("interface_levels", "lat", "lon"),
                                attrs={"units": "W m^-2"})
    for name, units in (("surface_upward_sensible_heat_flux", "W m^-2"),
                        ("surface_upward_latent_heat_flux", "W m^-2"),
                        ("convective_precipitation_rate", "mm day^-1"),
                        ("stratiform_precipitation_rate", "mm day^-1"),
                        ("land_ice_ground_heat_flux", "W m^-2")):
        state[name] = DataArray(np.zeros(shape), dims=("lat", "lon"), attrs={"units": units})
    state["lagrangian_tendency_of_air_pressure"] = DataArray(
        np.zeros(state["air_temperature"].shape), dims=state["air_temperature"].dims, attrs={"units": "Pa s^-1"})


@pytest.mark.parametrize("carried", [False, True], ids=["simcloud", "sundqvist"])
def test_daily_water_paths_are_grid_means(driver, carried):
    """1 g/kg in every layer, in cloud covering 1e-3 of the box. The in-cloud paths the state
    carries for RRTMG are 1000 times the grid mean, which is what daily_means.nc must hold."""
    state, sea, _, _ = earth_state()
    add_daily_inputs(state, sea.shape)
    air = state["air_temperature"]
    p_int = state["air_pressure_on_interface_levels"].to_units("Pa").values
    layer_mass = (p_int[:-1] - p_int[1:]) / driver.GRAVITY
    cover, mixing_ratio = 1e-3, 1e-3

    def put(name, array, units):
        state[name] = DataArray(array, dims=air.dims, attrs={"units": units})
    # Sundqvist's in-cloud path is divided by an earlier step's cover, here ten times smaller
    path_cover = cover / 10 if carried else cover
    put("cloud_area_fraction_in_atmosphere_layer", np.full(air.shape, cover), "dimensionless")
    for condensate, share in (("liquid_water", 1.0), ("ice", 0.5)):
        put(f"mass_content_of_cloud_{condensate}_in_atmosphere_layer",
            share * mixing_ratio * layer_mass / path_cover, "kg m^-2")
        if carried:
            put(f"cloud_{condensate}_mixing_ratio", np.full(air.shape, share * mixing_ratio), "kg/kg")
    fields = driver.daily_fields(state, np.zeros(sea.shape))
    expected = mixing_ratio * layer_mass.sum(axis=0)
    np.testing.assert_allclose(fields["liquid_water_path"][0], expected, rtol=1e-12)
    np.testing.assert_allclose(fields["ice_water_path"][0], 0.5 * expected, rtol=1e-12)


def test_cloud_screen_runs_name_their_condensation():
    """The two SimCloud runs differ only in the condensation scheme, so neither may leave it to
    the driver's default (which changed from bolton to huang on 20 Dec 2026)."""
    script = os.path.join(os.path.dirname(__file__), "..", "scripts", "experiments", "cloud_scheme_screen_runs.sh")
    with open(script) as f:
        lines = [line.split() for line in f if "--clouds simcloud" in line]
    assert len(lines) == 2
    for words in lines:
        assert words[words.index("--condensation") + 1] == words[0].rstrip(")")


def test_daily_net_heat_flux_is_the_sum_of_its_components(driver):
    """Positive into the surface, from the surface interface. The values are powers of two,
    so one wrong sign or missing component changes the sum."""
    state, sea, _, _ = earth_state()
    interfaces = ("downwelling_shortwave_flux_in_air", "upwelling_shortwave_flux_in_air",
                  "downwelling_longwave_flux_in_air", "upwelling_longwave_flux_in_air")
    n_levels = state["air_temperature"].sizes["mid_levels"]
    for k, name in enumerate(interfaces):       # index 0 is the surface
        profile = np.full(n_levels + 1, 1000.0)
        profile[0] = 2.0 ** k
        state[name] = DataArray(profile[:, None, None] * np.ones(sea.shape),
                                dims=("interface_levels", "lat", "lon"), attrs={"units": "W m^-2"})
    for name, value, units in (("surface_upward_sensible_heat_flux", 16.0, "W m^-2"),
                               ("surface_upward_latent_heat_flux", 32.0, "W m^-2"),
                               ("convective_precipitation_rate", 0.0, "mm day^-1"),
                               ("stratiform_precipitation_rate", 0.0, "mm day^-1"),
                               ("land_ice_ground_heat_flux", 0.0, "W m^-2")):
        state[name] = DataArray(np.full(sea.shape, value), dims=("lat", "lon"), attrs={"units": units})
    state["lagrangian_tendency_of_air_pressure"] = DataArray(
        np.zeros(state["air_temperature"].shape), dims=state["air_temperature"].dims, attrs={"units": "Pa s^-1"})
    fields = driver.daily_fields(state, np.zeros(sea.shape), driver.OCEAN_DAILY_FIELDS)
    net, units = fields["surface_net_downward_heat_flux"]
    assert units == "W m-2"
    np.testing.assert_array_equal(net, 1.0 - 2.0 + 4.0 - 8.0 - 16.0 - 32.0)
    assert "surface_net_downward_heat_flux" not in driver.daily_fields(state, np.zeros(sea.shape))


@pytest.mark.parametrize("ocean", ["slab", "codron"])
def test_heat_sink_cools_the_ocean_by_its_own_amount(driver, ocean, tmp_path):
    """--heat-convergence FILE with the slab and Codron oceans: over one ocean step the mixed layer
    loses the sink's heat and nothing else changes; a file of zeros changes nothing at all."""
    def step(monthly):
        state, sea, _, _ = earth_state()
        path = None
        if monthly is not None:
            path = write_climatology(tmp_path / "q.nc", state, np.broadcast_to(monthly, (12,) + sea.shape),
                                     name="ocean_mixed_layer_heat_convergence")
        surface = driver.build_surface(driver.build_ocean(ocean, sst_dataset(), path), "grey")
        state.update(surface.prime(state, recompute=True))
        for _ in range(6):
            advance(state, surface)
        assert driver.surface_budget_checks(surface)["sea closure"] < 1e-8
        return sea, values(state["surface_temperature"]).copy(), values(state["ocean_mixed_layer_heat_convergence"]).copy()

    sea, without, transport = step(None)
    _, zero, _ = step(0.0)
    _, cooled, reported = step(-24.0)
    np.testing.assert_array_equal(zero, without)
    heat_capacity = (sympl.get_constant("density_of_sea_water", "kg m^-3")
                     * sympl.get_constant("heat_capacity_of_sea_water", "J kg^-1 K^-1") * 50.0)
    np.testing.assert_allclose((cooled - without)[sea], -24.0 * 3600.0 / heat_capacity, rtol=1e-6)
    np.testing.assert_array_equal(cooled[~sea], without[~sea])
    # the ocean's reported convergence includes the sink, so a slab forced with it needs no second one
    np.testing.assert_allclose((reported - transport)[sea], -24.0, atol=1e-6)


def test_heat_convergence_needs_an_ocean_that_can_take_it(driver):
    for ocean, given, message in (("data", True, "data"), ("slab-fixed", False, "required")):
        with pytest.raises(ValueError, match=message):
            driver.check_heat_convergence(ocean, "q.nc" if given else None)
    for ocean, given in (("data", False), ("slab", False), ("slab", True), ("codron", False),
                         ("codron", True), ("slab-fixed", True)):
        driver.check_heat_convergence(ocean, "q.nc" if given else None)
