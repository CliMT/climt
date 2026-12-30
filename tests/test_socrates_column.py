import math

import numpy as np
import pytest
from sympl import DiagnosticComponent, get_constant

from climt import (
    get_default_state,
    load_atmospheric_properties,
    reset_atmospheric_properties,
)
from climt._components.socrates._column import (
    band_albedos,
    cloud_inputs,
    layer_mass,
    moist_density,
)
from climt._components.socrates._gases import GASES, gas_mass_fractions


def test_gas_table_covers_all_runes_gases():
    expected_ids = set(range(1, 68)) - {38}
    assert set(GASES.keys()) == expected_ids
    assert len(GASES) == 66

    state_gases = {g.socrates_name: g for g in GASES.values() if g.state_gas}
    assert set(state_gases.keys()) == {
        "h2o",
        "co2",
        "o3",
        "ch4",
        "n2o",
        "o2",
        "cfc11",
        "cfc12",
        "hcfc22",
        "n2",
        "ar",
    }
    assert state_gases["h2o"].state_name == "specific_humidity"
    assert state_gases["hcfc22"].state_name == "mole_fraction_of_cfc22_in_air"
    assert GASES[9].socrates_name == "so2"
    assert GASES[9].state_name == "mole_fraction_of_so2_in_air"
    assert GASES[9].state_gas is False


def test_every_socrates_gas_already_in_climt_has_one_state_name():
    """A SOCRATES gas that climt's default state already holds is read under
    that name: no second name for the same quantity."""
    from climt._core.initialization import default_values

    assert GASES[23].socrates_name == "h2"
    assert GASES[23].state_name == "mole_fraction_of_hydrogen_in_air"
    assert GASES[23].state_name in default_values
    assert GASES[23].state_gas is False  # still read only when requested
    assert "mole_fraction_of_h2_in_air" not in {gas.state_name for gas in GASES.values()}


def test_co2_mass_fraction_on_earth():
    co2_vmr = np.full((3, 2), 4e-4)
    w = gas_mass_fractions(
        {"mole_fraction_of_carbon_dioxide_in_air": co2_vmr},
        [2],
        (),
        q=0.0,
        molar_mass_dry=28.97,
        num_gas_ids=75,
    )
    assert w.shape == (75, 3, 2)
    assert w[1] == pytest.approx(4e-4 * 44.01 / 28.97, rel=1e-4)  # index = id - 1
    assert np.all(w[0] == 0.0)


def test_water_is_specific_humidity_unchanged():
    q = np.array([[0.015, 0.008], [0.002, 0.001]])
    w = gas_mass_fractions({}, [1], (), q=q, molar_mass_dry=28.97, num_gas_ids=75)
    assert w.shape == (75, 2, 2)
    np.testing.assert_allclose(w[0], q)


def test_moist_factor_applies_to_other_gases():
    q = np.full((2, 1), 0.01)
    co2_vmr = np.full((2, 1), 4e-4)
    w = gas_mass_fractions(
        {"mole_fraction_of_carbon_dioxide_in_air": co2_vmr},
        [1, 2],
        (),
        q=q,
        molar_mass_dry=28.97,
        num_gas_ids=75,
    )
    np.testing.assert_allclose(w[0], q)
    assert w[1] == pytest.approx(4e-4 * 44.01 / 28.97 * 0.99, rel=1e-4)


def test_pure_co2_with_earth_molar_mass_raises():
    co2_vmr = np.ones((2, 1))
    with pytest.raises(ValueError) as exc_info:
        gas_mass_fractions(
            {"mole_fraction_of_carbon_dioxide_in_air": co2_vmr},
            [2],
            (),
            q=0.0,
            molar_mass_dry=28.97,
            num_gas_ids=75,
        )
    msg = str(exc_info.value)
    assert "co2" in msg.lower()
    assert "1.519" in msg or "1.52" in msg
    assert "load_atmospheric_properties" in msg


def test_pure_co2_with_hab2_profile_is_one():
    load_atmospheric_properties("trappist1e_hab2")
    try:
        m_dry = get_constant("molar_mass_of_dry_air", "g/mol")
        r_dry = get_constant("gas_constant_of_dry_air", "J/kg/K")
        cp_dry = get_constant(
            "heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K"
        )
        assert m_dry == pytest.approx(44.01)
        assert r_dry == pytest.approx(188.92)
        assert 840.0 <= cp_dry <= 860.0

        co2_vmr = np.ones((2, 1))
        w = gas_mass_fractions(
            {"mole_fraction_of_carbon_dioxide_in_air": co2_vmr},
            [2],
            (),
            q=0.0,
            molar_mass_dry=m_dry,
            num_gas_ids=75,
        )
        np.testing.assert_allclose(w[1], 1.0)
    finally:
        reset_atmospheric_properties()


def test_trace_gas_zero_unless_requested():
    state = {"mole_fraction_of_so2_in_air": np.full((2, 1), 1e-6)}
    w_absent = gas_mass_fractions(
        state, [9], (), q=0.0, molar_mass_dry=28.97, num_gas_ids=75
    )
    np.testing.assert_allclose(w_absent[8], 0.0)

    w_present = gas_mass_fractions(
        state, [9], ("so2",), q=0.0, molar_mass_dry=28.97, num_gas_ids=75
    )
    expected = 1e-6 * GASES[9].molar_mass / 28.97
    assert w_present[8] == pytest.approx(expected, rel=1e-6)


def test_layer_mass_and_density():
    p_bottom_up = np.array([[1000e2], [900e2]])
    p_top_down = np.array([[900e2], [1000e2]])
    m_bu = layer_mass(p_bottom_up, 9.80665)
    m_td = layer_mass(p_top_down, 9.80665)
    assert m_bu.shape == (1, 1)
    assert m_bu[0, 0] == pytest.approx(1019.7, rel=1e-4)
    np.testing.assert_allclose(m_td, m_bu)

    rho_dry = moist_density(
        np.array([[1e5]]), np.array([[288.0]]), np.array([[0.0]]), 287.058, 461.5
    )
    assert rho_dry[0, 0] == pytest.approx(1.2096, rel=1e-4)

    rho_moist = moist_density(
        np.array([[1e5]]), np.array([[288.0]]), np.array([[0.02]]), 287.058, 461.5
    )
    assert rho_moist[0, 0] < rho_dry[0, 0]


def test_cloud_inputs_gridbox_mean_and_metres():
    cf = np.full((2, 1), 0.5)
    lwp = np.full((2, 1), 0.1)
    iwp = np.zeros((2, 1))
    r_liq_um = np.full((2, 1), 10.0)
    d_ice_um = np.full((2, 1), 20.0)
    mass = np.full((2, 1), 1000.0)

    out = cloud_inputs(cf, lwp, iwp, r_liq_um, d_ice_um, mass)
    np.testing.assert_allclose(out["liq_mmr"], 5e-5)
    np.testing.assert_allclose(out["ice_mmr"], 0.0)
    np.testing.assert_allclose(out["liq_dim"], 1e-5)
    expected_ice_dim = 20.0 * (9.0 / (4.0 * math.sqrt(3.0))) * 1.0315 * 1e-6
    np.testing.assert_allclose(out["ice_dim"], expected_ice_dim)


def test_cloud_fractions_split_by_phase():
    cf = np.array([[0.6], [0.4]])
    lwp = np.array([[0.05], [0.0]])
    iwp = np.array([[0.05], [0.0]])
    r_liq_um = np.full((2, 1), 10.0)
    d_ice_um = np.full((2, 1), 20.0)
    mass = np.full((2, 1), 1000.0)

    out = cloud_inputs(cf, lwp, iwp, r_liq_um, d_ice_um, mass)
    assert out["liq_frac"][0, 0] == pytest.approx(0.3)
    assert out["ice_frac"][0, 0] == pytest.approx(0.3)
    assert out["liq_frac"][1, 0] == 0.0
    assert out["ice_frac"][1, 0] == 0.0
    assert not np.any(np.isnan(out["liq_frac"]))
    assert not np.any(np.isnan(out["ice_frac"]))


def test_band_albedos_split_at_0p7_um():
    wl_short = np.array([0.2e-6, 0.5e-6, 0.7e-6])
    wl_long = np.array([0.7e-6, 0.9e-6, 2.0e-6])
    # Centres: 0.45e-6 (< 0.7e-6 -> vis), 0.7e-6 (== 0.7e-6 -> nir), 1.35e-6 (> 0.7e-6 -> nir)
    vis = np.array([0.1, 0.3])
    nir = np.array([0.2, 0.4])

    alb = band_albedos(wl_short, wl_long, vis, nir)
    assert alb.shape == (3, 2)
    np.testing.assert_allclose(alb[0], vis)
    np.testing.assert_allclose(alb[1], nir)
    np.testing.assert_allclose(alb[2], nir)


def test_default_state_has_nitrogen_and_argon():
    class _NitrogenArgonConsumer(DiagnosticComponent):
        input_properties = {
            "mole_fraction_of_nitrogen_in_air": {
                "dims": ["mid_levels", "*"],
                "units": "dimensionless",
            },
            "mole_fraction_of_argon_in_air": {
                "dims": ["mid_levels", "*"],
                "units": "dimensionless",
            },
        }
        diagnostic_properties = {}

        def array_call(self, state):
            return {}

    state = get_default_state([_NitrogenArgonConsumer()])
    n2 = state["mole_fraction_of_nitrogen_in_air"]
    ar = state["mole_fraction_of_argon_in_air"]
    assert n2.attrs["units"] == "dimensionless"
    assert ar.attrs["units"] == "dimensionless"
    assert tuple(n2.dims) == ("mid_levels", "lat", "lon")
    assert tuple(ar.dims) == ("mid_levels", "lat", "lon")
    np.testing.assert_allclose(n2.values, 0.78084)
    np.testing.assert_allclose(ar.values, 0.00934)
