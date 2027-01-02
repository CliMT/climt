"""scripts/experiments/ocean_ladder_amip_qflux.py on a synthetic AMIP run folder."""
import datetime
import importlib.util
import os
import sys

import netCDF4
import numpy as np
import pytest
import xarray as xr

from climt import MonthlyClimatology

from .test_ocean_ladder_heat_convergence import NX, NY, _gaussian_lat
from .test_ocean_ladder_heat_sink import NET, amip_run

SCRIPTS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts", "experiments")
VARIABLE = "ocean_mixed_layer_heat_convergence"
# mid-month SST values: a seasonal cycle, warmer towards the last row
MID = (290.0 + 3.0 * np.sin(2 * np.pi * (np.arange(12) + 0.5) / 12.0)[:, None, None]
       + np.linspace(0, 2, NY)[None, :, None] * np.ones((1, 1, NX)))


@pytest.fixture
def script(monkeypatch):
    monkeypatch.syspath_prepend(SCRIPTS)
    spec = importlib.util.spec_from_file_location(
        "ocean_ladder_amip_qflux", os.path.join(SCRIPTS, "ocean_ladder_amip_qflux.py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    yield module
    for name in ("ocean_ladder_heat_convergence", "ocean_ladder_heat_sink"):
        sys.modules.pop(name, None)


def run_with_sst(script, tmp_path, ocean="data", offset=0.0):
    """The heat-sink test's two-year run, with its SST set to the curve of MID (plus offset) at noon."""
    run = amip_run(tmp_path, ocean=ocean)
    with netCDF4.Dataset(run / "daily_means.nc", "a") as nc:
        noon = np.arange(730) % 365 + 0.5
        nc["surface_temperature"][:] = script.sst_curve(MID, noon) + offset
    return run


def run_script(script, tmp_path, monkeypatch, *extra, **run_options):
    monkeypatch.setattr(script, "mid_month_sst", lambda path, lat, lon: MID)
    out = tmp_path / "qflux.nc"
    q = script.main(["--run", str(run_with_sst(script, tmp_path, **run_options)), "--years", "1", "2",
                     "--out", str(out), "--sst", "unused.nc", *extra])
    return q, out


def test_qflux_closes_the_slab_on_the_observed_sst(script, tmp_path, monkeypatch, capsys):
    q, out = run_script(script, tmp_path, monkeypatch, "--check")
    c = script.slab_heat_capacity()
    assert c == pytest.approx(1026.0 * 3991.87 * 50.0, rel=1e-3)
    t = script.sst_curve(MID, script.MONTH_STARTS)
    np.testing.assert_allclose(t[12], t[0])                           # the year closes
    flux = np.full((12, NY, NX), NET)
    flux[:, 0] -= 100.0
    flux[:, 1] += 4.0
    expected = c * np.diff(t, axis=0) / (script.MONTH_DAYS * 86400.0)[:, None, None] - flux
    np.testing.assert_allclose(q[:, 1:], expected[:, 1:], rtol=1e-12)
    assert np.all(q[:, 0, :2] == 0.0)                    # land
    np.testing.assert_allclose(q[:, 0, 2:], expected[:, 0, 2:], rtol=1e-12)

    printed = capsys.readouterr().out
    sst_error = float(printed.split("over sea = ")[1].split()[0])
    assert sst_error < 1e-3
    check = float(printed.split("at the month boundaries = ")[1].split()[0])
    assert check < 1e-9
    with xr.open_dataset(out) as ds:
        np.testing.assert_allclose(ds[VARIABLE].values, q)
        assert ds.attrs["description"].startswith("AMIP-diagnosed q-flux")


def test_the_file_gives_the_slab_q_as_its_monthly_mean(script, tmp_path, monkeypatch):
    q, out = run_script(script, tmp_path, monkeypatch)
    clim = MonthlyClimatology(str(out), VARIABLE, "ocean_heat_transport_convergence", "W m^-2")
    july = [clim(datetime.datetime(2003, 7, 1) + datetime.timedelta(hours=h)) for h in range(31 * 24)]
    np.testing.assert_allclose(np.mean(july, axis=0)[1:], q[6, 1:], rtol=1e-3)


def test_a_wrong_sst_file_stops_the_script(script, tmp_path, monkeypatch):
    with pytest.raises(SystemExit, match="--sst"):
        run_script(script, tmp_path, monkeypatch, offset=0.2)


def test_the_run_must_have_observed_sst(script, tmp_path, monkeypatch):
    with pytest.raises(SystemExit, match="data"):
        run_script(script, tmp_path, monkeypatch, ocean="slab")


def test_the_curve_is_dataocean_s(script, tmp_path):
    lat, lon = _gaussian_lat(), np.arange(NX) * 360.0 / NX
    months = 285.0 + 5.0 * np.cos(2 * np.pi * (np.arange(12) + 0.5) / 12.0)
    src = tmp_path / "sst.nc"
    xr.Dataset({"tos": (("time", "lat", "lon"), np.broadcast_to(months[:, None, None], (12, 5, 8)).copy())},
               coords={"lat": np.linspace(-89, 89, 5), "lon": np.arange(8) * 45.0}).to_netcdf(src, engine="scipy")
    mid = script.mid_month_sst(str(src), lat, lon)
    assert mid.shape == (12, NY, NX)
    from climt import DataOcean
    from climt._components.data_ocean._sst_interpolation import interp_time
    ocean = DataOcean(sst_dataset=str(src), compute_fluxes=False)
    may = interp_time(ocean._mid, datetime.datetime(2001, 5, 1))      # 1 May = day 120 = MONTH_STARTS[4]
    np.testing.assert_allclose(script.sst_curve(mid, [script.MONTH_STARTS[4]])[0], may.mean(), rtol=1e-12)


def test_the_curve_s_monthly_means_count_leap_days_as_dataocean_does(script):
    from climt._components.data_ocean._sst_interpolation import interp_time
    for year in (2001, 2004):
        start = datetime.datetime(year, 5, 1)
        may = np.mean([interp_time(MID, start + datetime.timedelta(minutes=30 + 60 * h)) for h in range(31 * 24)], 0)
        np.testing.assert_allclose(script.curve_monthly_means(MID, [year])[4], may, rtol=0, atol=1e-10)
    # the leap year's May is one day later in the cycle
    assert np.max(np.abs(script.curve_monthly_means(MID, [2004]) - script.curve_monthly_means(MID, [2001]))) > 1e-3
