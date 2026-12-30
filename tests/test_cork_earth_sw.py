"""The Earth shortwave tables and their cloud optics, through the components.

Accuracy against line-by-line needs the SOCRATES data and is measured by
``scripts/experiments/spectral/sw_table_check.py``.
"""
from pathlib import Path

import numpy as np
import pytest

import climt
from climt._components.cork.optics import minor_gases as mg
from climt._components.cork.optics.correlated_k import load_k_table

GASES = {"CO2": 4e-4, "O3": 5e-7, "O2": 0.2095, "CH4": 1.8e-6}
LIQUID = "mass_content_of_cloud_liquid_water_in_atmosphere_layer"
CLOUDS = "earth_default_cloud_optics"
TABLES = {"earth_sw": 6, "earth_low_res_sw": 3}        # g-points per band


def _state(clouds=CLOUDS, liquid=0.0, table="earth_sw"):
    optics = climt.CorkCloudOptics(table=clouds)
    lw = climt.CorkLongwaveRadiation(optics="correlated_k", table="earth_lw")
    sw = climt.CorkShortwaveRadiation(optics="correlated_k", table=table)
    s = climt.get_default_state([optics, lw, sw], grid_state=climt.get_grid(nx=1, ny=1, nz=30))
    p = s["air_pressure"].values[:, 0, 0]
    s["air_temperature"].values[:, 0, 0] = np.maximum(288.0 * (p / 1e5) ** 0.19, 210.0)
    s["specific_humidity"].values[:, 0, 0] = 0.008 * (p / 1e5) ** 3 + 3e-6
    s["surface_albedo_for_direct_shortwave"].values[:] = 0.15
    s["solar_zenith_angle"].values[:] = 0.0
    for gas, x in GASES.items():
        s[mg.MINOR_GAS_STATE_NAME[gas]].values[:] = x
    k = int(np.argmin(abs(p - 8.5e4)))
    s["cloud_area_fraction_in_atmosphere_layer"].values[k] = float(liquid > 0)
    s[LIQUID].values[k] = liquid
    s.update(optics(s))
    return sw, s


def _absorbed(sw, s):
    d = sw(s)[1]
    net = (d["downwelling_shortwave_flux_in_air"] - d["upwelling_shortwave_flux_in_air"]).values[:, 0, 0]
    return net[-1] - net[0]


@pytest.mark.parametrize("table", TABLES)
def test_sunlight_and_bands(table):
    t = load_k_table(table)
    assert t["k_coefficients"].shape[1:3] == (7, TABLES[table])
    np.testing.assert_allclose(np.sum(t["solar_source_per_gpoint"] * t["gpoint_weights"]), 1361.0, rtol=1e-3)
    clouds = np.load(Path(climt.__file__).parent / f"_data/cork/cloud_optics/{CLOUDS}.npz")
    np.testing.assert_array_equal(clouds["shortwave_band_wavenumber_limits"], t["band_wavenumber_limits"])


@pytest.mark.parametrize("gas, low, high", [
    ("CO2", 3.0, 10.0), ("O3", 15.0, 60.0), ("O2", 4.0, 10.0), ("CH4", 0.5, 4.0)])
@pytest.mark.parametrize("table", TABLES)
def test_each_gas_absorbs(table, gas, low, high):
    sw, s = _state(table=table)
    with_gas = _absorbed(sw, s)
    s[mg.MINOR_GAS_STATE_NAME[gas]].values[:] = 0.0
    assert low < with_gas - _absorbed(sw, s) < high


def test_default_table():
    from climt._components.cork.sw.component import DEFAULT_TABLE
    default = climt.CorkShortwaveRadiation(optics="correlated_k")
    np.testing.assert_array_equal(default._table["k_coefficients"], load_k_table(DEFAULT_TABLE)["k_coefficients"])


@pytest.mark.parametrize("table", TABLES)
def test_doubling_co2(table):
    """Line-by-line, doubled CO2 adds 1.0-1.4 W m^-2 to the absorption of three columns (zenith
    cosine 0.5; sw_table_check.py). earth_sw added 2.1-2.4 while CO2 was joined to water by
    resort-and-rebin on its 6 g-points."""
    sw, s = _state(table=table)
    s["solar_zenith_angle"].values[:] = np.arccos(0.5)
    now = _absorbed(sw, s)
    s[mg.MINOR_GAS_STATE_NAME["CO2"]].values[:] *= 2.0
    assert 0.8 < _absorbed(sw, s) - now < 1.6


def test_liquid_cloud_uses_the_thick_average(tmp_path):
    """The thin average of the droplets' albedo over 3250-7700 cm^-1 absorbs
    30-40 W m^-2 too much in a 60 g m^-2 cloud with the sun overhead."""
    path = Path(climt.__file__).parent / f"_data/cork/cloud_optics/{CLOUDS}.npz"
    table = dict(np.load(path))
    for phase in ("liquid", "ice"):
        name = f"{phase}_shortwave_single_scattering_albedo"
        table[name] = table.pop(f"{name}_thin")
    np.savez(tmp_path / "thin.npz", **table)
    thick = _absorbed(*_state(liquid=0.06))
    thin = _absorbed(*_state(clouds=str(tmp_path / "thin.npz"), liquid=0.06))
    assert 25.0 < thin - thick < 40.0


@pytest.mark.parametrize("table", TABLES)
@pytest.mark.parametrize("liquid", [0.0, 0.06])
def test_jax_matches_numpy(liquid, table):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    from climt._core.util import numpy_version_of
    sw, s = _state(liquid=liquid, table=table)
    ref = sw(s)[1]
    raw = numpy_version_of(s)
    _, out = sw.array_call({prop.get("alias", name): jnp.asarray(raw[name])
                            for name, prop in sw.input_properties.items()})
    for w in ("up", "down"):
        name = f"{w}welling_shortwave_flux_in_air"
        np.testing.assert_allclose(np.asarray(out[name]).reshape(-1), ref[name].values.reshape(-1),
                                   rtol=1e-9, atol=1e-9)
