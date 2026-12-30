"""LineByLineLongwaveRadiation: a state in, spectra, fluxes and heating rates out."""
import sys

import numpy as np
import pytest

pytest.importorskip("hapi")

import climt  # noqa: E402
from climt import LineByLineLongwaveRadiation, get_default_state, get_grid  # noqa: E402
from climt.lbl import mls_state, planck  # noqa: E402
from tests.lbl.conftest import synthetic_hitran, synthetic_mtckd  # noqa: E402,F401

pytestmark = pytest.mark.usefixtures("synthetic_hitran", "synthetic_mtckd")

COARSE = dict(nu_min=500.0, nu_max=900.0, resolution=0.1, output_bin_width=2.0)
OLR = "outgoing_longwave_radiation_lbl"
UP = "upwelling_longwave_flux_in_air_lbl"
DOWN = "downwelling_longwave_flux_in_air_lbl"
RATE = "longwave_heating_rate_lbl"
UP_NU = "upwelling_longwave_spectral_flux_in_air"
DOWN_NU = "downwelling_longwave_spectral_flux_in_air"
RATE_NU = "longwave_spectral_heating_rate"
OLR_NU = "outgoing_longwave_spectral_flux"
T_NU = "toa_brightness_temperature_spectrum"


def component(**kwargs):
    return LineByLineLongwaveRadiation(**{**COARSE, **kwargs})


def values(diagnostics, name):
    return diagnostics[name].values


@pytest.fixture
def mls():
    comp = component()
    return comp, comp(mls_state(comp, n_layers=20))


def test_shapes_units_and_coordinate(mls):
    comp, d = mls
    assert set(d) == set(comp.diagnostic_properties)
    assert d[UP_NU].dims[0] == "interface_levels" and d[UP_NU].dims[-1] == "longwave_wavenumber"
    assert d[UP_NU].sizes["longwave_wavenumber"] == 200 and d[UP_NU].sizes["interface_levels"] == 21
    assert d[UP_NU].attrs["units"] == "W m^-2 cm"
    np.testing.assert_allclose(d[OLR_NU].coords["longwave_wavenumber"], np.arange(501.0, 900.0, 2.0))
    np.testing.assert_allclose(comp.wavenumber, np.arange(501.0, 900.0, 2.0))
    np.testing.assert_allclose(comp.wavenumber_edges, np.arange(500.0, 901.0, 2.0))
    assert comp.native_wavenumber is None
    assert all(np.isfinite(v.values).all() for v in d.values())


def test_dry_default_state_runs():
    comp = component()
    state = get_default_state([comp])
    assert np.all(values(state, "specific_humidity") == 0.0)
    assert all(np.isfinite(v.values).all() for v in comp(state).values())


def test_binned_spectra_integrate_to_the_broadband(mls):
    _, d = mls
    for spectral, broadband in ((UP_NU, UP), (DOWN_NU, DOWN), (RATE_NU, RATE), (OLR_NU, OLR)):
        np.testing.assert_allclose(values(d, spectral).sum(axis=-1) * 2.0, values(d, broadband),
                                   rtol=1e-9, atol=1e-12, err_msg=spectral)


def test_olr_is_the_top_of_the_upwelling_flux(mls):
    _, d = mls
    np.testing.assert_array_equal(values(d, OLR_NU), values(d, UP_NU)[-1])
    np.testing.assert_array_equal(values(d, OLR), values(d, UP)[-1])


def test_heating_is_the_flux_convergence(mls):
    # the column's heating is what enters at the top minus what enters at the ground
    comp, d = mls
    p = values(mls_state(comp, n_layers=20), "air_pressure_on_interface_levels")
    cp = climt.get_constant_checked("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/degK")
    g = climt.get_constant_checked("gravitational_acceleration", "m/s^2")
    heat = (values(d, RATE) / 86400.0 * cp * (p[:-1] - p[1:]) / g).sum(axis=0)
    net = values(d, UP) - values(d, DOWN)
    np.testing.assert_allclose(heat, net[0] - net[-1], rtol=1e-9)


def test_brightness_temperature_inverts_the_spectrum(mls):
    comp, d = mls
    np.testing.assert_allclose(np.pi * planck(comp.wavenumber, values(d, T_NU)), values(d, OLR_NU))


def test_columns_are_independent():
    comp = component()
    state = get_default_state([comp], grid_state=get_grid(nx=3, ny=2, nz=8))
    rng = np.random.default_rng(1)
    shape = state["surface_temperature"].shape
    state["surface_temperature"].values[:] = 280.0 + 20.0 * rng.random(shape)
    state["air_temperature"].values[:] = 230.0 + 50.0 * rng.random((8,) + shape)
    state["specific_humidity"].values[:] = 0.01 * rng.random((8,) + shape)
    together = comp(state)
    one = {k: v if not hasattr(v, "dims") or "lat" not in v.dims else v.isel(lat=[1], lon=[2])
           for k, v in state.items()}
    alone = comp(one)
    assert together[UP_NU].shape == (9, 2, 3, 200)
    for name, value in alone.items():
        np.testing.assert_allclose(together[name].isel(lat=[1], lon=[2]).values, value.values,
                                   rtol=1e-12, err_msg=name)


def test_water_vapour_mass_is_specific_humidity_times_air_mass(monkeypatch):
    comp = component(gases=("H2O",))
    state = mls_state(comp, n_layers=5)
    seen = {}
    real = comp._optics.optical_depth

    def record(p, T, dp, vmr, g, **kw):
        seen.update(vmr=vmr, **kw)
        return real(p, T, dp, vmr, g, **kw)
    monkeypatch.setattr(comp._optics, "optical_depth", record)
    comp(state)
    x, M_dry = seen["vmr"]["H2O"], seen["molar_mass_dry_air"]
    M_w = climt.lbl.molar_mass("H2O")
    q = x * M_w / (x * M_w + (1 - x) * M_dry)
    np.testing.assert_allclose(q, values(state, "specific_humidity")[:, 0, 0], rtol=1e-12)


def test_changing_co2_reuses_the_lines():
    comp = component()
    state = mls_state(comp, n_layers=10)
    comp(state)
    state["mole_fraction_of_carbon_dioxide_in_air"].values[:] *= 2.0
    d = comp(state)
    assert comp._optics.stats == {"line_k_computed": 5, "line_k_reused": 5}
    fresh = component()(state)
    np.testing.assert_allclose(values(d, OLR), values(fresh, OLR), rtol=1e-3)


def test_runs_beside_cork():
    cork = climt.CorkLongwaveRadiation(optics="correlated_k")
    comp = component()
    state = mls_state([cork, comp], n_layers=10)
    _, from_cork = cork(state)
    ours = comp(state)
    assert not set(from_cork) & set(ours)
    assert not set(ours) & set(comp.input_properties)
    state.update(from_cork)
    state.update(ours)
    cork(state)                         # both still find their inputs


@pytest.mark.parametrize("kwargs, match", [
    (dict(resolution=0.01, output_bin_width=0.015), "output_bin_width"),
    (dict(nu_min=500.0, nu_max=900.5), "output_bin_width"),
    (dict(nu_min=900.0, nu_max=500.0), "nu_min"),
    (dict(native_range=(5.0, 520.0)), "native_range"),
    (dict(native_range=(880.0, 1000.0)), "native_range"),
    (dict(native_range=(700.0, 600.0)), "native_range"),
    (dict(gases=("H2O", "SO2")), "SO2"),
])
def test_bad_arguments_are_refused_when_built(kwargs, match):
    with pytest.raises(ValueError, match=match):
        component(**kwargs)


def test_native_range_adds_the_fine_grid():
    comp = component(native_range=(660.0, 680.0))
    d = comp(mls_state(comp, n_layers=5))
    fine = d["upwelling_longwave_spectral_flux_in_air_native"]
    assert fine.shape[-1] == comp.native_wavenumber.size == 200
    assert fine.dims[-1] == "longwave_wavenumber_native"
    np.testing.assert_allclose(comp.native_wavenumber, 660.05 + 0.1 * np.arange(200))
    bins = (comp.wavenumber > 660.0) & (comp.wavenumber < 680.0)
    np.testing.assert_allclose(fine.values.sum(axis=-1) * 0.1,
                               d[UP_NU].values[..., bins].sum(axis=-1) * 2.0)
    assert "downwelling_longwave_spectral_flux_in_air_native" in d


def test_cia_reads_both_gases_from_the_state(monkeypatch, tmp_path):
    from climt.lbl import cia_files
    header = f"{'N2-N2':>20}{500.0:10.3f}{900.0:10.3f}{2:7d}{250.0:7.1f}{1e-44:10.3E}"
    (tmp_path / "x.cia").write_text(header + "\n  500.0 1.0E-44\n  900.0 1.0E-44\n")
    monkeypatch.setattr(cia_files, "cia_path", lambda pair, offline=None: tmp_path / "x.cia")
    comp = component(gases=("CO2",), cia=("N2-N2",))
    assert "mole_fraction_of_nitrogen_in_air" in comp.input_properties
    assert "specific_humidity" not in comp.input_properties
    state = mls_state(comp, n_layers=5)
    state["mole_fraction_of_nitrogen_in_air"].values[:] = 0.0
    without = values(comp(state), OLR)
    state["mole_fraction_of_nitrogen_in_air"].values[:] = 0.78
    assert values(comp(state), OLR) < without


def test_without_the_extra_only_building_it_fails(monkeypatch):
    for name in [m for m in sys.modules if m == "climt.lbl" or m.startswith("climt.lbl.")]:
        monkeypatch.delitem(sys.modules, name)
    monkeypatch.delattr(climt, "lbl", raising=False)
    monkeypatch.setitem(sys.modules, "hapi", None)
    with pytest.raises(ImportError, match=r"pip install climt\[lbl\]"):
        component()


def test_mls_state_holds_the_profile():
    comp = component()
    state = mls_state(comp, n_layers=30, co2=560e-6)
    assert values(state, "air_temperature").shape[0] == 30
    assert np.all(values(state, "surface_temperature") == 294.0)
    T = values(state, "air_temperature")[:, 0, 0]
    p = values(state, "air_pressure")[:, 0, 0]
    assert T[0] == pytest.approx(293.0, abs=1.5) and T[np.argmin(abs(p - 1.3e4))] < 220.0
    assert np.all(values(state, "mole_fraction_of_carbon_dioxide_in_air") == 560e-6)


def test_a_gas_named_twice_counts_once():
    once, twice = component(gases=("CO2",)), component(gases=("CO2", "co2"))
    olr = [values(c(mls_state(c, n_layers=5)), OLR) for c in (once, twice)]
    np.testing.assert_array_equal(*olr)


def test_compile_component_refuses_the_wavenumber_dimension():
    comp = component()
    with pytest.raises(climt.CompileError, match="longwave_wavenumber"):
        climt.compile_component(comp, mls_state(comp, n_layers=20))
