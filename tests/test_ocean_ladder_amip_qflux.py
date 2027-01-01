"""scripts/experiments/ocean_ladder_amip_qflux.py on a synthetic AMIP run folder."""
import datetime
import importlib.util
import os
import sys

import numpy as np
import pytest
import xarray as xr

from climt import MonthlyClimatology

from .test_ocean_ladder_heat_convergence import NX, NY, _gaussian_lat
from .test_ocean_ladder_heat_sink import NET, amip_run

SCRIPTS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts", "experiments")
VARIABLE = "ocean_mixed_layer_heat_convergence"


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


def sst_curve(script):
    """(13, lat, lon) SST at the month boundaries: a seasonal cycle that closes after a year."""
    phase = 2 * np.pi * script.MONTH_STARTS / 365.0
    return 290.0 + 3.0 * np.sin(phase)[:, None, None] + np.linspace(0, 2, NY)[None, :, None] * np.ones((1, 1, NX))


def run_script(script, tmp_path, monkeypatch, *extra):
    monkeypatch.setattr(script, "boundary_sst", lambda path, lat, lon: sst_curve(script))
    out = tmp_path / "qflux.nc"
    q = script.main(["--run", str(amip_run(tmp_path)), "--years", "1", "2", "--out", str(out),
                     "--sst", "unused.nc", *extra])
    return q, out


def test_qflux_closes_the_slab_on_the_observed_sst(script, tmp_path, monkeypatch, capsys):
    q, out = run_script(script, tmp_path, monkeypatch, "--check")
    c = script.slab_heat_capacity()
    assert c == pytest.approx(1026.0 * 3991.87 * 50.0, rel=1e-3)
    t = sst_curve(script)
    flux = np.full((12, NY, NX), NET)
    flux[:, 0] -= 100.0
    flux[:, 1] += 4.0
    expected = c * np.diff(t, axis=0) / (script.MONTH_DAYS * 86400.0)[:, None, None] - flux
    np.testing.assert_allclose(q[:, 1:], expected[:, 1:], rtol=1e-12)
    assert np.all(q[:, 0, :2] == 0.0)                    # land
    np.testing.assert_allclose(q[:, 0, 2:], expected[:, 0, 2:], rtol=1e-12)

    printed = capsys.readouterr().out
    assert "Q + F = " in printed
    check = float(printed.split("max |T - T_obs| at the month boundaries = ")[1].split()[0])
    assert check < 1e-9
    with xr.open_dataset(out) as ds:
        np.testing.assert_allclose(ds[VARIABLE].values, q)


def test_the_file_gives_the_slab_q_as_its_monthly_mean(script, tmp_path, monkeypatch):
    q, out = run_script(script, tmp_path, monkeypatch)
    clim = MonthlyClimatology(str(out), VARIABLE, "ocean_heat_transport_convergence", "W m^-2")
    july = [clim(datetime.datetime(2003, 7, 1) + datetime.timedelta(hours=h)) for h in range(31 * 24)]
    np.testing.assert_allclose(np.mean(july, axis=0)[1:], q[6, 1:], rtol=1e-3)


def test_boundary_sst_is_dataocean_s_curve(script, tmp_path):
    lat, lon = _gaussian_lat(), np.arange(NX) * 360.0 / NX
    months = 285.0 + 5.0 * np.cos(2 * np.pi * (np.arange(12) + 0.5) / 12.0)
    src = tmp_path / "sst.nc"
    xr.Dataset({"tos": (("time", "lat", "lon"), np.broadcast_to(months[:, None, None], (12, 5, 8)).copy())},
               coords={"lat": np.linspace(-89, 89, 5), "lon": np.arange(8) * 45.0}).to_netcdf(src, engine="scipy")
    t = script.boundary_sst(str(src), lat, lon)
    assert t.shape == (13, NY, NX)
    np.testing.assert_allclose(t[12], t[0])                           # the year closes
    from climt import DataOcean
    from climt._components.data_ocean._sst_interpolation import interp_time
    ocean = DataOcean(sst_dataset=str(src), compute_fluxes=False)
    may = interp_time(ocean._mid, datetime.datetime(2001, 5, 1))      # 1 May = day 120 = MONTH_STARTS[4]
    np.testing.assert_allclose(t[4], may.mean(), rtol=1e-12)
