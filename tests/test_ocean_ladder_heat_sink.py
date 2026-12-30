"""scripts/experiments/ocean_ladder_heat_sink.py on a synthetic AMIP run folder."""
import datetime
import importlib.util
import json
import os
import sys

import netCDF4
import numpy as np
import pytest
import xarray as xr

from climt import MonthlyClimatology

from .test_ocean_ladder_heat_convergence import NX, NY, _gaussian_lat

SCRIPTS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts", "experiments")
VARIABLE = "ocean_mixed_layer_heat_convergence"
# net = SW down - SW up + LW down - LW up - sensible - latent
PARTS = {"surface_sw_down": 200.0, "surface_sw_up": 12.0, "surface_lw_down": 350.0,
         "surface_lw_up": 420.0, "sensible_heat_flux": 10.0, "latent_heat_flux": 80.0}
NET = 28.0


@pytest.fixture
def script(monkeypatch):
    monkeypatch.syspath_prepend(SCRIPTS)
    spec = importlib.util.spec_from_file_location(
        "ocean_ladder_heat_sink", os.path.join(SCRIPTS, "ocean_ladder_heat_sink.py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    yield module
    sys.modules.pop("ocean_ladder_heat_convergence", None)


def amip_run(tmp_path, ocean="data"):
    """Two years. Row 0: two land cells, the rest at freezing in January only, losing heat;
    row 1 gains NET + 4 W m-2 and the other rows NET."""
    run = tmp_path / "amip"
    run.mkdir()
    lat, lon = _gaussian_lat(), np.arange(NX) * 360.0 / NX
    xr.Dataset({"latitude": (("checkpoint", "lat", "lon"), np.repeat(lat[None, :, None], NX, 2)),
                "longitude": (("checkpoint", "lat", "lon"), np.repeat(lon[None, None, :], NY, 1))}
               ).to_netcdf(run / "latest_state.nc")
    area_type = np.full((NY, NX), "sea", dtype=object)
    area_type[0, :2] = "land"
    xr.Dataset({"area_type": (("lat", "lon"), area_type.astype(str))}).to_netcdf(run / "amip_geography.nc")
    (run / "run_config.json").write_text(json.dumps({"ocean": ocean, "heat_convergence": None}))

    days = [datetime.datetime(2001, 1, 1) + datetime.timedelta(days=i) for i in range(730)]
    january = np.array([d.month == 1 for d in days])
    ts = np.full((730, NY, NX), 290.0)
    ts[january, 0] = 271.35
    with netCDF4.Dataset(run / "daily_means.nc", "w") as nc:
        for name, size in (("time", None), ("lat", NY), ("lon", NX)):
            nc.createDimension(name, size)
        nc.createVariable("time", "f8", ("time",)).units = "days since 2000-01-01 00:00:00"
        nc.createVariable("n_steps", "i4", ("time",))
        nc["time"][:] = netCDF4.date2num(days, nc["time"].units)
        nc["n_steps"][:] = 144
        for name, value in PARTS.items():
            field = np.full((730, NY, NX), value)
            if name == "surface_sw_down":
                field[:, 0] -= 100.0
                field[:, 1] += 4.0
            nc.createVariable(name, "f8", ("time", "lat", "lon")).units = "W m^-2"
            nc[name][:] = field
        nc.createVariable("surface_temperature", "f8", ("time", "lat", "lon")).units = "K"
        nc["surface_temperature"][:] = ts
    return run


def test_sink_is_the_mean_gain_of_the_sea_that_never_freezes(script, tmp_path):
    out = tmp_path / "sink.nc"
    sink = script.main(["--run", str(amip_run(tmp_path)), "--years", "1", "2", "--out", str(out)])

    weights = np.polynomial.legendre.leggauss(NY)[1]
    expected = NET + 4.0 * weights[1] / weights[1:].sum()
    assert sink == pytest.approx(expected, rel=1e-12)
    with xr.open_dataset(out) as ds:
        q = ds[VARIABLE].values
        assert ds.attrs["heat_sink"] == pytest.approx(expected)
    # the same in every month and ice-free cell; nothing where the sea freezes in one month, or on land
    np.testing.assert_allclose(q[:, 1:], -expected)
    assert np.all(q[:, 0] == 0.0)

    clim = MonthlyClimatology(str(out), VARIABLE, "ocean_heat_transport_convergence", "W m^-2")
    np.testing.assert_allclose(clim(datetime.datetime(2003, 7, 9))[1:], -expected)


def test_the_run_must_have_observed_sst(script, tmp_path):
    with pytest.raises(SystemExit, match="data"):
        script.main(["--run", str(amip_run(tmp_path, ocean="slab")), "--years", "1", "2",
                     "--out", str(tmp_path / "sink.nc")])
