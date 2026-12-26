"""scripts/experiments/ocean_ladder_heat_convergence.py on a synthetic run folder."""
import datetime
import importlib.util
import json
import os

import netCDF4
import numpy as np
import pytest
import xarray as xr

from climt import MonthlyClimatology

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _script():
    path = os.path.join(REPO, "scripts", "experiments", "ocean_ladder_heat_convergence.py")
    spec = importlib.util.spec_from_file_location("ocean_ladder_heat_convergence", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


NY, NX = 4, 6


def _gaussian_lat():
    nodes, _ = np.polynomial.legendre.leggauss(NY)
    return np.degrees(np.arcsin(nodes))[::-1]    # north to south, like GFS


def _value(day, year_index):
    """Daily field: a month signal, a year offset (so the year choice matters), land NaN."""
    return 10.0 * day.month + 1000.0 * year_index


def _run_dir(tmp_path, start_year=2001, n_years=3, partial_last=False):
    run = tmp_path / "run"
    run.mkdir()
    lat = _gaussian_lat()
    lon = np.arange(NX) * 360.0 / NX
    xr.Dataset({"latitude": (("checkpoint", "lat", "lon"), np.repeat(lat[None, :, None], NX, 2)),
                "longitude": (("checkpoint", "lat", "lon"), np.repeat(lon[None, None, :], NY, 1))}
               ).to_netcdf(run / "latest_state.nc")
    area_type = np.full((NY, NX), "sea", dtype=object)
    area_type[0, :2] = "land"
    xr.Dataset({"area_type": (("lat", "lon"), area_type.astype(str))}).to_netcdf(run / "amip_geography.nc")

    nc = netCDF4.Dataset(run / "daily_means.nc", "w")
    nc.createDimension("time", None)
    nc.createDimension("lat", NY)
    nc.createDimension("lon", NX)
    nc.createVariable("time", "f8", ("time",)).units = "days since 2000-01-01 00:00:00"
    nc.createVariable("n_steps", "i4", ("time",))
    var = nc.createVariable("ocean_mixed_layer_heat_convergence", "f4", ("time", "lat", "lon"),
                            fill_value=np.float32(np.nan))
    var.units = "W m^-2"
    day = datetime.datetime(start_year, 1, 1)
    end = datetime.datetime(start_year + n_years, 1, 1) - datetime.timedelta(days=40 if partial_last else 0)
    i = 0
    while day < end:
        field = np.full((NY, NX), _value(day, day.year - start_year))
        field[0, :2] = np.nan
        nc["time"][i] = netCDF4.date2num(day, nc["time"].units)
        nc["n_steps"][i] = 144
        var[i] = field
        day += datetime.timedelta(days=1)
        i += 1
    nc.close()
    return run


def test_climatology_over_chosen_years(tmp_path):
    script = _script()
    run = _run_dir(tmp_path)
    out = tmp_path / "q.nc"
    mean = script.main(["--run", str(run), "--years", "2", "3", "--out", str(out)])

    with xr.open_dataset(out) as ds:
        q = ds["ocean_mixed_layer_heat_convergence"].values
        assert ds["ocean_mixed_layer_heat_convergence"].dims == ("month", "lat", "lon")
        np.testing.assert_allclose(ds["lat"].values, _gaussian_lat())
    # years 2 and 3 have offsets 1000 and 2000: mean 1500
    expected = 10.0 * np.arange(1, 13) + 1500.0
    np.testing.assert_allclose(q[:, 1, 3], expected, rtol=1e-6)
    assert np.all(np.isnan(q[:, 0, :2]))
    annual = np.sum(script.MONTH_DAYS * expected) / 365.0
    assert mean == pytest.approx(annual, rel=1e-6)

    clim = MonthlyClimatology(str(out), "ocean_mixed_layer_heat_convergence",
                              "ocean_heat_transport_convergence", "W m^-2")
    assert clim.latitude.shape == (NY,)


def test_a_prescribed_sink_is_reported_apart_from_the_deep_uptake(tmp_path, capsys):
    """The convergence of a run with --heat-convergence includes it: it stays in the file, and the
    printed deep uptake leaves it out."""
    script = _script()
    run = _run_dir(tmp_path)
    sink = tmp_path / "sink.nc"
    field = np.full((12, NY, NX), -24.0)
    lat = _gaussian_lat()
    script.write(sink, field, lat, np.arange(NX) * 60.0, "W m^-2", str(run), 1, 1)
    (run / "run_config.json").write_text(json.dumps({"ocean": "codron", "heat_convergence": str(sink)}))
    mean = script.main(["--run", str(run), "--years", "2", "3", "--out", str(tmp_path / "q.nc")])
    printed = capsys.readouterr().out
    assert "prescribed heat convergence of that run = -24.0000" in printed
    assert "the rest = {:.4f}".format(mean + 24.0) in printed


def test_incomplete_year_refused(tmp_path):
    run = _run_dir(tmp_path, partial_last=True)
    with pytest.raises(SystemExit, match="model year 3"):
        _script().main(["--run", str(run), "--years", "2", "3", "--out", str(tmp_path / "q.nc")])


def test_gaussian_weights_sum_to_two_per_longitude():
    w = _script().cell_weights(_gaussian_lat(), NX)
    np.testing.assert_allclose(w.sum(axis=0), 2.0)
