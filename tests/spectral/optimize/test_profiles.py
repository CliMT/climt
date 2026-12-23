import dataclasses

import numpy as np
import pytest

from scripts.spectral.optimize.profiles import (gas_states, load_profile, save_profile,
                                                state_names)
from scripts.spectral.optimize.settings import Cloud, OptimizeSettings


def test_profile_round_trip_and_order(tmp_path, one_column_state):   # state is surface first
    save_profile(tmp_path / "a.npz", one_column_state, 9.80665, 1004.64)
    p = load_profile(tmp_path / "a.npz")
    assert np.all(np.diff(p.p_mid) > 0) and p.p_int.size == p.p_mid.size + 1
    q = one_column_state["specific_humidity"].values.ravel()[::-1]
    np.testing.assert_allclose(p.vmr["H2O"], q / (q + (1 - q) * 18.015 / 28.97))
    for name, got in (("air_pressure", p.p_mid), ("air_pressure_on_interface_levels", p.p_int),
                      ("air_temperature", p.T_mid),
                      ("mole_fraction_of_ozone_in_air", p.vmr["O3"])):
        np.testing.assert_array_equal(got, one_column_state[name].values.ravel()[::-1])
    assert (p.name, p.gravity, p.heat_capacity) == ("a", 9.80665, 1004.64)
    assert p.T_surface == one_column_state["surface_temperature"].values.item()


def test_order_does_not_depend_on_the_state(tmp_path, one_column_state):
    flipped = {k: v.isel({d: slice(None, None, -1) for d in v.dims if d.endswith("_levels")})
               if hasattr(v, "dims") else v for k, v in one_column_state.items()}
    save_profile(tmp_path / "a.npz", one_column_state, 9.80665, 1004.64)
    save_profile(tmp_path / "b.npz", flipped, 9.80665, 1004.64)
    a, b = load_profile(tmp_path / "a.npz"), load_profile(tmp_path / "b.npz")
    np.testing.assert_array_equal(a.p_int, b.p_int)
    np.testing.assert_array_equal(a.T_mid, b.T_mid)
    np.testing.assert_array_equal(a.vmr["H2O"], b.vmr["H2O"])


def test_dry_air_molar_mass_sets_the_water_amount(tmp_path, one_column_state):
    save_profile(tmp_path / "a.npz", one_column_state, 3.7, 850.0, dry_air_molar_mass=44.01)
    q = one_column_state["specific_humidity"].values.ravel()[::-1]
    np.testing.assert_allclose(load_profile(tmp_path / "a.npz").vmr["H2O"],
                               q / (q + (1 - q) * 18.015 / 44.01))


def test_units_are_converted(tmp_path, one_column_state):
    T = one_column_state["air_temperature"].values.ravel()[::-1].copy()
    one_column_state["air_temperature"].values[:] -= 273.15
    one_column_state["air_temperature"].attrs["units"] = "degC"
    save_profile(tmp_path / "a.npz", one_column_state, 9.80665, 1004.64)
    np.testing.assert_allclose(load_profile(tmp_path / "a.npz").T_mid, T)


def test_missing_gas_in_profile_is_an_error(tmp_path, one_column_state):
    del one_column_state["mole_fraction_of_ozone_in_air"]
    save_profile(tmp_path / "a.npz", one_column_state, 9.80665, 1004.64)
    assert "O3" not in load_profile(tmp_path / "a.npz").vmr
    with pytest.raises(ValueError, match="mole_fraction_of_ozone_in_air"):
        load_profile(tmp_path / "a.npz", gases=("H2O", "O3"))


def test_gas_without_a_climt_name_is_an_error(tmp_path, one_column_state):
    save_profile(tmp_path / "a.npz", one_column_state, 9.80665, 1004.64)
    with pytest.raises(ValueError, match="SO2"):
        load_profile(tmp_path / "a.npz", gases=("SO2",))


def test_dry_column_has_no_water(tmp_path, one_column_state):
    one_column_state["specific_humidity"].values[:] = 0.0
    save_profile(tmp_path / "a.npz", one_column_state, 9.80665, 1004.64)
    assert np.all(load_profile(tmp_path / "a.npz").vmr["H2O"] == 0.0)


def test_sun_and_albedo_are_optional(tmp_path, one_column_state):
    zen = one_column_state["surface_temperature"].copy()
    zen.values[:] = 60.0
    zen.attrs["units"] = "degrees"
    alb = zen.copy()
    alb.values[:] = 0.2
    alb.attrs["units"] = "dimensionless"
    for k in ("zenith_angle", "surface_albedo_for_direct_shortwave"):
        one_column_state.pop(k, None)
    save_profile(tmp_path / "a.npz", one_column_state, 9.80665, 1004.64)
    p = load_profile(tmp_path / "a.npz")
    assert p.zenith_angle is None and p.surface_albedo is None
    one_column_state.update(zenith_angle=zen, surface_albedo_for_direct_shortwave=alb)
    save_profile(tmp_path / "b.npz", one_column_state, 9.80665, 1004.64)
    p = load_profile(tmp_path / "b.npz")
    assert p.zenith_angle == pytest.approx(np.pi / 3) and p.surface_albedo == 0.2


def test_missing_quantity_and_second_column_are_errors(tmp_path, one_column_state):
    T = one_column_state.pop("air_temperature")
    with pytest.raises(ValueError, match="air_temperature"):
        save_profile(tmp_path / "a.npz", one_column_state, 9.80665, 1004.64)
    import xarray as xr
    dim = next(d for d in T.dims if d != "mid_levels")
    one_column_state["air_temperature"] = type(T)(xr.concat([T, T], dim=dim), attrs=T.attrs)
    with pytest.raises(ValueError, match="air_temperature.*one column"):
        save_profile(tmp_path / "a.npz", one_column_state, 9.80665, 1004.64)


def test_gas_states(earth5_recipe):
    earth5_recipe.raw["optimize"]["perturbations"] = {"O3": [0.0], "CO2": [2, 0.5], "N2O": []}
    assert gas_states(OptimizeSettings.from_recipe(earth5_recipe)) == {
        "base": {}, "2 x H2O": {"H2O": 2.0}, "2 x CO2": {"CO2": 2.0}, "0.5 x CO2": {"CO2": 0.5},
        "no O3": {"O3": 0.0}, "2 x CH4": {"CH4": 2.0}}


def test_clouds_come_after_the_gas_states(earth5_recipe):
    s = OptimizeSettings.from_recipe(earth5_recipe)
    assert state_names(s) == list(gas_states(s))
    s = dataclasses.replace(s, clouds=(Cloud("low", ()), Cloud("deep", ())))
    assert state_names(s) == [*gas_states(s), "low", "deep"]


def _saved(tmp_path, state, **changes):
    """A profile file with some of its arrays replaced after saving."""
    path = tmp_path / "bad.npz"
    save_profile(path, state, 9.80665, 1004.64)
    with np.load(path) as f:
        data = dict(f)
    for name, value in changes.items():
        data[name] = np.array(data[name], dtype=float)
        data[name].flat[-1] = value
    np.savez(path, **data)
    return path


@pytest.mark.parametrize("name, value", [
    ("air_temperature", np.nan), ("air_pressure", np.inf), ("gravity", np.nan),
    ("air_temperature", 0.0), ("surface_temperature", -5.0),
    ("specific_humidity", -1e-9), ("specific_humidity", np.nan),
    ("mole_fraction_of_ozone_in_air", 1.5),
    ("gravity", 0.0), ("heat_capacity", 0.0), ("dry_air_molar_mass", 0.0),
])
def test_impossible_values_are_errors(tmp_path, one_column_state, name, value):
    path = _saved(tmp_path, one_column_state, **{name: value})
    with pytest.raises(ValueError, match=rf"bad\.npz.*{name}"):
        load_profile(path)


@pytest.mark.parametrize("name", ["air_pressure", "air_pressure_on_interface_levels"])
def test_negative_pressure_is_an_error(tmp_path, one_column_state, name):
    path = _saved(tmp_path, one_column_state, **{name: -1.0})      # last value: the top
    with pytest.raises(ValueError, match=rf"{name} must be at or above 0 Pa"):
        load_profile(path)


def test_top_interface_at_zero_pressure_is_allowed(tmp_path, one_column_state):
    path = _saved(tmp_path, one_column_state, air_pressure_on_interface_levels=0.0)
    assert load_profile(path).p_int[0] == 0.0


def test_gas_amounts_of_zero_and_one_are_allowed(tmp_path, one_column_state):
    one_column_state["specific_humidity"].values[:] = 1.0
    one_column_state["mole_fraction_of_ozone_in_air"].values[:] = 0.0
    save_profile(tmp_path / "a.npz", one_column_state, 9.80665, 1004.64)
    p = load_profile(tmp_path / "a.npz")
    assert np.all(p.vmr["H2O"] == 1.0) and np.all(p.vmr["O3"] == 0.0)


def test_saved_at_exactly_the_given_path(tmp_path, one_column_state):
    save_profile(tmp_path / "column.profile", one_column_state, 9.80665, 1004.64)
    assert [f.name for f in tmp_path.iterdir()] == ["column.profile"]
    assert load_profile(tmp_path / "column.profile").name == "column"
