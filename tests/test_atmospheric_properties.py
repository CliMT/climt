import pytest
import numpy as np

from tests.profile_text import complete


def test_load_earth_profile():
    """load_atmospheric_properties('earth') sets Earth constants."""
    from climt import load_atmospheric_properties
    from sympl import get_constant

    load_atmospheric_properties("earth")
    g = get_constant("gravitational_acceleration", "m/s^2")
    assert abs(g - 9.80665) < 1e-3


def test_load_mars_profile():
    """load_atmospheric_properties('mars') sets Mars constants."""
    from climt import load_atmospheric_properties
    from sympl import get_constant

    load_atmospheric_properties("mars")
    g = get_constant("gravitational_acceleration", "m/s^2")
    assert abs(g - 3.721) < 0.01
    cp = get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K")
    assert abs(cp - 735.0) < 10.0


def test_reset_restores_previous():
    """reset_atmospheric_properties restores prior constants."""
    from climt import load_atmospheric_properties, reset_atmospheric_properties
    from sympl import get_constant

    load_atmospheric_properties("earth")
    g_earth = get_constant("gravitational_acceleration", "m/s^2")

    load_atmospheric_properties("mars")
    g_mars = get_constant("gravitational_acceleration", "m/s^2")
    assert abs(g_mars - 3.721) < 0.01

    reset_atmospheric_properties()
    g_restored = get_constant("gravitational_acceleration", "m/s^2")
    assert abs(g_restored - g_earth) < 1e-6


def test_load_custom_toml(tmp_path):
    """load_atmospheric_properties with a file path loads custom TOML."""
    from climt import load_atmospheric_properties
    from sympl import get_constant

    toml_content = """
[planetary]
gravitational_acceleration = { value = 24.79, units = "m/s^2" }

[bulk_atmosphere]
molar_mass_of_dry_air = { value = 2.2, units = "g/mol" }
"""
    p = tmp_path / "jupiter.toml"
    p.write_text(complete(toml_content))

    load_atmospheric_properties(str(p))
    g = get_constant("gravitational_acceleration", "m/s^2")
    assert abs(g - 24.79) < 0.01


def test_load_nonexistent_profile_raises():
    """Unknown profile name raises FileNotFoundError."""
    from climt import load_atmospheric_properties

    with pytest.raises(FileNotFoundError):
        load_atmospheric_properties("nonexistent_planet_xyz")


def test_load_titan_profile():
    from climt import load_atmospheric_properties, reset_atmospheric_properties
    from sympl import get_constant
    try:
        load_atmospheric_properties("titan")
        g = get_constant("gravitational_acceleration", "m/s^2")
        assert abs(g - 1.352) < 0.01
        m = get_constant("molar_mass_of_dry_air", "g/mol")
        assert 26.0 < m < 29.0   # ~N2/CH4 mixture
    finally:
        reset_atmospheric_properties()


def test_load_trappist1e_profile():
    from climt import load_atmospheric_properties, reset_atmospheric_properties
    from sympl import get_constant
    try:
        load_atmospheric_properties("trappist1e")
        g = get_constant("gravitational_acceleration", "m/s^2")
        assert 7.0 < g < 10.0
    finally:
        reset_atmospheric_properties()


def test_get_active_condensible_default():
    """get_active_condensible() returns 'water' before any profile is loaded."""
    from climt._core.atmospheric_properties import get_active_condensible

    assert get_active_condensible() == "water"


def test_reset_restores_condensible():
    """reset_atmospheric_properties() restores condensible to 'water'."""
    from climt import load_atmospheric_properties, reset_atmospheric_properties
    from climt._core.atmospheric_properties import get_active_condensible

    load_atmospheric_properties("earth")
    try:
        load_atmospheric_properties("titan")
        assert get_active_condensible() == "methane"
        reset_atmospheric_properties()
        assert get_active_condensible() == "water"
    finally:
        reset_atmospheric_properties()


def test_nested_load_restores_previous_condensible():
    """reset after a nested load restores the prior condensible species, not always h2o."""
    from climt import load_atmospheric_properties, reset_atmospheric_properties
    from climt._core.atmospheric_properties import get_active_condensible

    load_atmospheric_properties("titan")
    try:
        assert get_active_condensible() == "methane"
        load_atmospheric_properties("mars")
        assert get_active_condensible() == "carbon_dioxide"
        reset_atmospheric_properties()
        assert get_active_condensible() == "methane"  # should restore titan, not water
    finally:
        reset_atmospheric_properties()


def test_default_state_gases_follow_the_profile():
    from climt import (
        SocratesLongwave,
        SocratesShortwave,
        get_default_state,
        load_atmospheric_properties,
        reset_atmospheric_properties,
    )

    load_atmospheric_properties("trappist1e")
    try:
        state = get_default_state([SocratesLongwave(spectral_file="sp_lw_17_trappist1e")])
        assert np.all(state["mole_fraction_of_carbon_dioxide_in_air"].values == 4.0e-4)
        assert np.all(state["mole_fraction_of_nitrogen_in_air"].values == 0.9996)
        # sp_lw_17_trappist1e has no O2 bands; verify O2 override with a component that reads O2.
        state_o2 = get_default_state([SocratesShortwave(spectral_file="sp_sw_ga9")])
        assert np.all(state_o2["mole_fraction_of_oxygen_in_air"].values == 0.0)
    finally:
        reset_atmospheric_properties()


def test_reset_restores_gas_defaults():
    from climt import (
        SocratesLongwave,
        get_default_state,
        load_atmospheric_properties,
        reset_atmospheric_properties,
    )
    from climt._core.atmospheric_properties import active_composition

    load_atmospheric_properties("titan")
    reset_atmospheric_properties()
    # sp_lw_17_trappist1e requests N2 and CO2; sp_lw_ga9 does not request N2.
    state = get_default_state([SocratesLongwave(spectral_file="sp_lw_17_trappist1e")])
    assert np.all(state["mole_fraction_of_nitrogen_in_air"].values == 0.78084)
    assert np.all(state["mole_fraction_of_carbon_dioxide_in_air"].values == 330e-6)
    assert active_composition() == {}


def test_composition_is_not_a_sympl_constant():
    from sympl import get_constant
    from climt import load_atmospheric_properties, reset_atmospheric_properties

    load_atmospheric_properties("titan")
    try:
        with pytest.raises((KeyError, ValueError)):
            get_constant("mole_fraction_of_hydrogen_in_air", "dimensionless")
    finally:
        reset_atmospheric_properties()


def test_unknown_composition_key_is_refused(tmp_path):
    from pathlib import Path
    from climt import load_atmospheric_properties
    from climt._core.atmospheric_properties import _BUILTIN_DIR

    titan_text = Path(_BUILTIN_DIR, "titan.toml").read_text().split("[composition]")[0]
    typo_path = tmp_path / "titan_typo.toml"
    typo_path.write_text(
        titan_text + "\n[composition]\nmole_fraction_of_h2_in_air = 1.0e-3\n"
    )
    with pytest.raises(ValueError, match="mole_fraction_of_h2_in_air"):
        load_atmospheric_properties(str(typo_path))


def test_earth_default_state_unchanged():
    from climt import SocratesLongwave, get_default_state
    from climt._core.initialization import default_values

    state = get_default_state([SocratesLongwave(spectral_file="sp_lw_ga9")])
    for name, value in state.items():
        if name.startswith("mole_fraction_of_") and name in default_values:
            assert np.all(value.values == default_values[name]["value"])
