"""Offline Newton tuning of SimCloud's qcl_val (scripts/experiments/tune_simcloud_offline.py),
on the radiation states a 1-day 32x16 smoke run of the Earth driver saves with
--save-radiation-states (examples/simcloud_test/amip_runs.py)."""
import importlib.util
import os
import subprocess
import sys

import numpy as np
import pytest

pytest.importorskip("gfs_dynamical_core")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DRIVER = os.path.join(ROOT, "examples", "simcloud_test", "amip_runs.py")
SCRIPT = os.path.join(ROOT, "scripts", "experiments", "tune_simcloud_offline.py")


@pytest.fixture(autouse=True)
def dataarray_backend():
    """The script works on sympl DataArrays; other test files leave sympl's backend set to unyt."""
    import sympl
    saved = sympl.get_backend()
    sympl.set_backend(sympl.DataArrayBackend())
    yield
    sympl.set_backend(saved)


@pytest.fixture(scope="module")
def tuning():
    spec = importlib.util.spec_from_file_location("tune_simcloud_offline", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    environment = dict(os.environ)        # the driver it imports sets the thread-count variables
    try:
        spec.loader.exec_module(module)
    finally:
        os.environ.clear()
        os.environ.update(environment)
    return module


@pytest.fixture(scope="module")
def states(tmp_path_factory):
    """A 1-day data-ocean smoke run sampling at 12-hourly steps from day 1: on model day 1 the
    sample hours are (12 k + 1) mod 24, so 01:00 and 13:00."""
    out = tmp_path_factory.mktemp("amip_smoke")
    states_dir = out / "radiation_states"
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join(p for p in (ROOT, env.get("PYTHONPATH")) if p)
    result = subprocess.run(
        [sys.executable, DRIVER, "--smoke-test", "--ocean", "data", "--out-dir", str(out),
         "--save-radiation-states", str(states_dir), "--save-every-hours", "12", "--save-start-day", "0"],
        env=env, capture_output=True, text=True, timeout=900)
    assert result.returncode == 0, result.stdout[-3000:] + result.stderr[-3000:]
    return str(states_dir)


@pytest.fixture(scope="module")
def mask(tuning, states):
    """Every sea cell. The tuning region (sea within 45 degrees, target_mask) has no
    cloud at the smoke run's two day-1 samples once the dycore stops filtering the
    topography a second time (topography_filter_factor=None), so its CRE is 0 for any
    seed or qcl_val. These tests check the machinery, not the region."""
    geography = tuning.saved_geography(states)
    return np.asarray(geography["area_type"]).astype(str) == "sea"


@pytest.fixture(scope="module")
def run_qcl(tuning, states):
    return tuning.run_attributes(states)["qcl_val"]


@pytest.mark.slow
def test_smoke_run_saves_two_samples(tuning, states):
    import netCDF4
    files = tuning.sample_files(states)
    assert [os.path.basename(f) for f in files] == ["radiation_states_2000-01.nc"]
    with netCDF4.Dataset(files[0]) as nc:
        assert list(nc["sample_index"][:]) == [0, 1]
        times = netCDF4.num2date(nc["time"][:], nc["time"].units)
        assert [(t.day, t.hour, t.minute) for t in times] == [(1, 1, 0), (1, 13, 0)]
        assert nc.seed_base == 0
        for group in ("simcloud_inputs", "radiation_inputs"):
            numeric = [v for v in nc[group].variables.values() if v.dtype != str]
            assert numeric and all(v.dtype == np.float64 for v in numeric)
        assert "lagrangian_tendency_of_air_pressure" in nc["simcloud_inputs"].variables
        assert "mole_fraction_of_cfc11_in_air" in nc["radiation_inputs"].variables     # longwave-only input
        assert "solar_zenith_angle" in nc["radiation_inputs"].variables                      # shortwave-only input


@pytest.mark.slow
def test_identical_seeds_identical_fluxes(tuning, states, mask, run_qcl):
    first = tuning.offline_cre(states, run_qcl, mask)
    assert tuning.offline_cre(states, run_qcl, mask) == first
    # and the seed is what pins them: another seed draws other McICA subcolumns
    assert tuning.offline_cre(states, run_qcl, mask, seed_base=1000) != first


@pytest.mark.slow
def test_offline_reproduces_run(tuning, states, mask, run_qcl):
    offline = tuning.offline_cre(states, run_qcl, mask)
    run = tuning.run_cre(states, mask)
    assert offline < 0.0
    np.testing.assert_allclose(offline, run, rtol=0.0, atol=1e-6)


@pytest.mark.slow
def test_cre_monotone_in_qcl(tuning, states, mask, run_qcl):
    """More condensate, brighter clouds: the net CRE gets more negative."""
    cre = [tuning.offline_cre(states, factor * run_qcl, mask) for factor in (0.5, 1.0, 2.0)]
    assert cre[0] > cre[1] > cre[2], cre


# ---- SimCloud's critical humidity (linear_a_surf, linear_a_top, linear_power) --------

# SimCloud's own defaults, which runs before 23 December 2026 used.
SIMCLOUD_DEFAULTS = {"linear_a_surf": 36.0, "linear_a_top": 13.0, "linear_power": 12.0}


@pytest.fixture(scope="module")
def fitting(tuning):
    """scripts/experiments/fit_simcloud_cloud_amounts.py, on the same tuning module."""
    pytest.importorskip("zarr")
    path = os.path.join(ROOT, "scripts", "experiments", "fit_simcloud_cloud_amounts.py")
    spec = importlib.util.spec_from_file_location("fit_simcloud_cloud_amounts", path)
    module = importlib.util.module_from_spec(spec)
    environment = dict(os.environ)
    try:
        spec.loader.exec_module(module)
    finally:
        os.environ.clear()
        os.environ.update(environment)
    return module


def test_build_simcloud_critical_humidity(tuning, monkeypatch):
    driver = tuning.amip_runs
    assert driver.critical_humidity_of(driver.build_simcloud()) == driver.FROZEN_CRITICAL_HUMIDITY
    monkeypatch.setattr(driver, "SIMCLOUD_CRITICAL_HUMIDITY", {"linear_a_surf": 5.0})
    assert driver.critical_humidity_of(driver.build_simcloud(0.05)) == {**SIMCLOUD_DEFAULTS, "linear_a_surf": 5.0}
    assert driver.build_simcloud(0.05).qcl_val == 0.05
    # an explicit dict replaces the module's
    assert driver.critical_humidity_of(driver.build_simcloud(0.05, {"linear_power": 3.0})) == {
        **SIMCLOUD_DEFAULTS, "linear_power": 3.0}


@pytest.mark.parametrize("argv, expected", [
    ([], {}),
    (["--linear-a-surf", "4", "--linear-power", "0.5"], {"linear_a_surf": 4.0, "linear_power": 0.5}),
    (["--linear-a-top", "1"], None),
    (["--linear-power", "0"], None),
    (["--linear-a-surf", "nan"], None)])
def test_critical_humidity_options(tuning, argv, expected):
    import argparse
    parser = argparse.ArgumentParser()
    tuning.amip_runs.add_critical_humidity_options(parser, "x")
    args = parser.parse_args(argv)
    if expected is None:
        with pytest.raises(SystemExit):
            tuning.amip_runs.critical_humidity_options(parser, args)
    else:
        assert tuning.amip_runs.critical_humidity_options(parser, args) == expected


def test_states_without_critical_humidity_used_the_defaults(tuning):
    assert tuning.run_critical_humidity({"qcl_val": 0.07}) == SIMCLOUD_DEFAULTS
    assert tuning.run_critical_humidity({"linear_a_surf": 5.0}) == {**SIMCLOUD_DEFAULTS, "linear_a_surf": 5.0}


@pytest.mark.slow
def test_saved_states_record_the_critical_humidity(tuning, states):
    attributes = tuning.run_attributes(states)
    frozen = tuning.amip_runs.FROZEN_CRITICAL_HUMIDITY
    assert {name: attributes[name] for name in frozen} == frozen


@pytest.mark.slow
def test_offline_cre_uses_the_critical_humidity(tuning, states, mask, run_qcl):
    """The run's own values change nothing; a lower critical humidity makes more, brighter cloud."""
    same = tuning.offline_cre(states, run_qcl, mask)
    frozen = tuning.amip_runs.FROZEN_CRITICAL_HUMIDITY
    assert tuning.offline_cre(states, run_qcl, mask, critical_humidity=frozen) == same
    lower = {"linear_a_surf": 1.5, "linear_a_top": 4.0}
    assert tuning.offline_cre(states, run_qcl, mask, critical_humidity=lower) < same


@pytest.mark.slow
def test_fit_recovers_known_critical_humidity(tuning, fitting, states, run_qcl):
    """With the amounts SimCloud makes at other values as the 'observations', the fit finds them."""
    inputs, times = fitting.load_samples(states)
    assert len(inputs) == len(times) == 2
    # The first day is too dry aloft to say anything about linear_a_top: give the air
    # relative humidities of 0.6 to 1 at every level.
    rng = np.random.default_rng(0)
    params = tuning.amip_runs.SimCloud().params
    for state in inputs:
        saturation = fitting.screen.huang_q_sat(state["air_temperature"].values, state["air_pressure"].values, params)
        state["specific_humidity"] = state["specific_humidity"].copy(
            data=rng.uniform(0.6, 1.0, saturation.shape) * saturation)
    latitude = np.asarray(tuning.saved_geography(states)["latitude"], dtype=np.float64)
    truth = {"linear_a_surf": 6.0, "linear_a_top": 4.0, "linear_power": 12.0}
    target = fitting.cloud_amounts(inputs, run_qcl, truth)
    assert all(np.all((amount >= 0) & (amount <= 1)) for amount in target.values())
    before = fitting.screen.score(fitting.screen.amount_rmse(
        fitting.cloud_amounts(inputs, run_qcl, SIMCLOUD_DEFAULTS), target, latitude))
    found, score, _ = fitting.fit(inputs, run_qcl, SIMCLOUD_DEFAULTS, target, latitude,
                                  names=("linear_a_surf", "linear_a_top"))
    assert before > 0.01 and score < 0.02 * before
    assert found["linear_power"] == 12.0
    np.testing.assert_allclose([found["linear_a_surf"], found["linear_a_top"]], [6.0, 4.0], rtol=0.05)


def test_at_bounds(fitting):
    low, high = fitting.BOUNDS["linear_a_surf"]
    assert fitting.at_bounds({**SIMCLOUD_DEFAULTS, "linear_a_surf": low}) == ["linear_a_surf"]
    assert fitting.at_bounds({**SIMCLOUD_DEFAULTS, "linear_a_surf": high}) == ["linear_a_surf"]
    assert fitting.at_bounds(SIMCLOUD_DEFAULTS) == []


def test_map_correlation(fitting):
    latitude = np.broadcast_to(np.array([[-30.0], [0.0], [30.0]]), (3, 4))
    a = np.random.default_rng(0).uniform(size=(3, 4))
    everywhere = np.ones((3, 4), dtype=bool)
    assert fitting.map_correlation(a, 0.1 + 0.5 * a, latitude, everywhere) == pytest.approx(1.0)
    assert fitting.map_correlation(a, 1.0 - a, latitude, everywhere) == pytest.approx(-1.0)
    assert np.isnan(fitting.map_correlation(a, np.full((3, 4), 0.5), latitude, everywhere))


@pytest.mark.parametrize("carried", [False, True], ids=["simcloud", "sundqvist"])
def test_screen_reads_snapshots(tuning, fitting, tmp_path, carried):
    """The supersaturated share is judged with SimCloud's own saturation: of two tropical
    columns at 300 hPa, one at 1.2 and one at 0.8 of it, half the area counts. The condensate
    is the grid mean: in-cloud path times cover (SimCloud), or the condensate the run carries."""
    import netCDF4
    p = np.broadcast_to(np.array([900e2, 500e2, 300e2])[:, None, None], (3, 1, 2))
    temperature = np.broadcast_to(np.array([290.0, 265.0, 230.0])[:, None, None], (3, 1, 2))
    q = np.array([1.2, 0.8]) * fitting.screen.huang_q_sat(temperature, p, tuning.amip_runs.SimCloud().params)
    fields = {"air_pressure": p, "air_temperature": temperature, "specific_humidity": q,
              "cloud_area_fraction_in_atmosphere_layer": np.full((3, 1, 2), 0.3),
              "mass_content_of_cloud_liquid_water_in_atmosphere_layer": np.full((3, 1, 2), 1e-3),
              "mass_content_of_cloud_ice_in_atmosphere_layer": np.zeros((3, 1, 2))}
    if carried:
        fields["cloud_liquid_water_mixing_ratio"] = np.full((3, 1, 2), 1e-4)
        fields["cloud_ice_mixing_ratio"] = np.full((3, 1, 2), 5e-5)
    hybrid_a, hybrid_b, surface_pressure = np.array([0.0, 0.0, 0.0, 100.0]), np.array([1.0, 0.7, 0.4, 0.0]), 1e5
    path = tmp_path / "snapshots.nc"
    with netCDF4.Dataset(path, "w") as nc:
        for name, size in (("time", 2), ("level", 3), ("lat", 1), ("lon", 2)):
            nc.createDimension(name, size)
        nc.createVariable("time", "f8", ("time",))[:] = [24.0, 48.0]
        for name, field in fields.items():
            nc.createVariable(name, "f8", ("time", "level", "lat", "lon"))[:] = np.stack([field, field])
        nc.createVariable("surface_air_pressure", "f8", ("time", "lat", "lon"))[:] = surface_pressure
    bands, share, condensate, n = fitting.screen.snapshot_diagnostics(
        str(path), 0, 5, np.zeros((1, 2)), 1.0, hybrid_a, hybrid_b)
    assert n == 2 and share == pytest.approx(0.5)
    air_mass = (surface_pressure - 100.0) / tuning.amip_runs.GRAVITY
    assert condensate == pytest.approx(1.5e-4 * air_mass if carried else 3 * 1e-3 * 0.3)
    for amount in bands.values():
        np.testing.assert_allclose(amount, 0.3, rtol=1e-7)


def test_lidar_amounts(fitting):
    """Three levels at 900, 500 and 300 hPa (level 0 the lowest): opaque high cloud hides what is
    below it, thin high cloud does not."""
    p = np.array([900e2, 500e2, 300e2])[:, None, None]
    cover = np.array([0.5, 0.4, 0.2])[:, None, None]
    none, thick = np.zeros((3, 1, 1)), np.full((3, 1, 1), 0.5)
    thin = fitting.screen.lidar_amounts(cover, none, none, p)
    np.testing.assert_allclose([thin[b].item() for b in ("high", "mid", "low")], [0.2, 0.4, 0.5], rtol=1e-7)
    hidden = fitting.screen.lidar_amounts(cover, thick, none, p)
    # above 680 hPa two adjacent layers, 0.2 and 0.4, overlap maximally: 0.4
    np.testing.assert_allclose([hidden[b].item() for b in ("high", "mid", "low")],
                               [0.2, 0.4 * 0.8, 0.5 * 0.6], rtol=1e-7)
    with pytest.raises(ValueError, match="pressure"):
        fitting.screen.lidar_amounts(cover[::-1], none, none, p[::-1])


def test_newton_step_algebra(tuning):
    assert tuning.newton_step(0.1, -20.0, -50.0, -22.0) == pytest.approx(0.1 + (-22.0 + 20.0) / (-50.0), rel=1e-15)
    assert tuning.newton_step(0.1, -20.0, -50.0, -22.0) == pytest.approx(0.14, rel=1e-15)


def test_area_average_onto_a_coarser_grid(tuning):
    """2-degree cells onto a Gaussian 16x32 grid (north to south, as GFS): a constant stays
    constant, and smooth fields keep their exact cell means to the 2-degree discretisation,
    including the cell at longitude 0 that straddles the source grid's 360/0 seam."""
    src_lat = np.arange(-89.0, 90.0, 2.0)
    src_lon = np.arange(1.0, 360.0, 2.0)
    lat = np.degrees(np.arcsin(np.polynomial.legendre.leggauss(16)[0]))[::-1]
    lon = np.arange(32) * 360.0 / 32
    np.testing.assert_allclose(tuning.area_average_onto(np.full((90, 180), 3.0), src_lat, src_lon, lat, lon), 3.0)

    # area mean of sin(lat) over a band [a, b]: integral of sin cos / integral of cos = (sin a + sin b) / 2
    lower, upper = tuning.cell_edges(lat, -90.0, 90.0)
    expected = 0.5 * (np.sin(np.radians(lower)) + np.sin(np.radians(upper)))
    field = np.sin(np.radians(src_lat))[:, None] * np.ones((1, 180))
    np.testing.assert_allclose(tuning.area_average_onto(field, src_lat, src_lon, lat, lon),
                               expected[:, None] * np.ones((1, 32)), atol=1e-3)

    # mean of cos(lon) over [a, b] = (sin b - sin a) / (b - a)
    west, east = tuning.cell_edges(lon, lon[0] - 180.0 / 32, lon[-1] + 180.0 / 32)
    expected = (np.sin(np.radians(east)) - np.sin(np.radians(west))) / np.radians(east - west)
    field = np.ones((90, 1)) * np.cos(np.radians(src_lon))[None, :]
    np.testing.assert_allclose(tuning.area_average_onto(field, src_lat, src_lon, lat, lon),
                               np.ones((16, 1)) * expected[None, :], atol=1e-3)


@pytest.mark.slow
def test_ceres_target(tuning, states, mask):
    if not os.path.isdir(tuning.DEFAULT_CERES_DIR):
        pytest.skip("CERES EBAF climatology not on this machine")
    geography = tuning.saved_geography(states)
    lat, lon = geography["latitude"], geography["longitude"]
    target = tuning.ceres_target(mask, lat, lon)
    assert -40.0 < target < -5.0
    # over the whole globe the conservative average keeps CERES's own global mean (to grid-area rounding)
    ceres = tuning.load_ceres_climatology(tuning.DEFAULT_CERES_DIR)
    days = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], dtype=float)
    annual = np.tensordot(days / days.sum(), ceres["cre_net_mon"], axes=(0, 0))
    weights = np.cos(np.radians(ceres["lat"]))[:, None] * np.ones((1, ceres["lon"].size))
    native = float((annual * weights).sum() / weights.sum())
    assert tuning.ceres_target(np.ones_like(mask), lat, lon) == pytest.approx(native, abs=0.3)


def test_sample_times_day_two_hours(tuning):
    """Model day 2 at every_hours = 6: (h - 2) mod 6 = 0, so hours 2, 8, 14 and 20."""
    from datetime import datetime, timedelta
    origin = datetime(1990, 1, 1)
    day2 = origin + timedelta(days=1)
    times = tuning.amip_runs.sample_times(origin, day2, day2 + timedelta(days=1), 6)
    assert [t.hour for t in times] == [2, 8, 14, 20]
    assert all(t.date() == day2.date() for t in times)


def test_default_window_starts_at_model_month_two(tuning):
    from datetime import datetime
    amip_runs = tuning.amip_runs
    assert amip_runs.default_window_start(datetime(1990, 3, 17, 6)) == datetime(1990, 4, 1)
    assert amip_runs.default_window_start(datetime(1990, 12, 5)) == datetime(1991, 1, 1)
    assert amip_runs.window_end(datetime(1991, 1, 1)) == datetime(1992, 1, 1)
    assert amip_runs.window_end(datetime(1992, 2, 29)) == datetime(1993, 2, 28)


def test_sample_index_stable_across_restart(tuning):
    """A restart rebuilds the schedule from the run's origin, not the restart time, so the
    sample at a given time keeps its index (and so its RRTMG seed)."""
    from datetime import datetime, timedelta
    amip_runs = tuning.amip_runs
    origin = datetime(1990, 12, 5)
    start = amip_runs.default_window_start(origin)
    end = amip_runs.window_end(start)
    first = {t: i for i, t in enumerate(amip_runs.sample_times(origin, start, end, 6))}
    # the same construction as RadiationStateSaver.start, done again in a later process
    again = {t: i for i, t in enumerate(amip_runs.sample_times(origin, start, end, 6))}
    assert first == again
    restart = start + timedelta(days=40, hours=3)
    later = [t for t in first if t >= restart]
    assert later and [first[t] for t in later] == list(range(first[later[0]], len(first)))
