from datetime import timedelta
import warnings

import numpy as np
import pytest
from sympl import DataArray, DiagnosticComponent, get_constant

from climt import (
    BareSoilAlbedo,
    SecondBEST,
    SoilProperties,
    get_default_state,
    get_grid,
)
from climt._components.soil_properties import SOIL_TYPES
from climt._core.atmospheric_properties import load_atmospheric_properties
from climt._core.surface_fluxes import (
    lowest_level_air_density,
    lowest_level_wind_speed,
)

_SOIL_FIELD_UNITS = {
    "soil_porosity": "dimensionless",
    "soil_water_retention_exponent": "dimensionless",
    "soil_hydraulic_conductivity_at_saturation": "m s^-1",
    "soil_suction_at_saturation": "Pa",
    "thermal_conductivity_of_soil": "W m^-1 K^-1",
    "density_of_soil": "kg m^-3",
}


def _add_soil_fields(state, soil_type="clay", suction_units="Pa", suction_scale=1.0):
    ref = state["surface_temperature"]
    for name, units in _SOIL_FIELD_UNITS.items():
        value = SOIL_TYPES[soil_type][name]
        if name == "soil_suction_at_saturation":
            value = value * suction_scale
            units = suction_units
        state[name] = DataArray(
            np.full(ref.shape, value, dtype=np.float64),
            dims=ref.dims,
            coords=ref.coords,
            attrs={"units": units},
        )


def _add_drag_fields(state, value):
    ref = state["surface_temperature"]
    for name in (
        "surface_drag_coefficient_for_heat_in_air",
        "surface_drag_coefficient_for_momentum_in_air",
    ):
        state[name] = DataArray(
            np.full(ref.shape, value, dtype=np.float64),
            dims=ref.dims,
            coords=ref.coords,
            attrs={"units": "dimensionless"},
        )


def test_soil_grid_present():
    grid = get_grid(nx=4, ny=2, nz=10, n_soil_interface_levels=4)
    assert "height_on_soil_interface_levels" in grid
    assert grid["height_on_soil_interface_levels"].shape[0] == 4


def test_second_best_uses_its_list_drag():
    """Review Focus 1: state drag fields are ignored when the list supplies drag."""
    comp = SecondBEST()
    grid = get_grid(nx=2, ny=1, nz=10, n_soil_interface_levels=4)
    state_clean = get_default_state([comp], grid_state=grid)
    state_clean["area_type"].values[:] = "land"
    state_clean["eastward_wind"].values[:] = 5.0
    state_clean["surface_temperature"].values[:] = 295.0

    diag_ref, out_ref = comp(state_clean, timedelta(seconds=600))

    state_dirty = {k: (v.copy(deep=True) if hasattr(v, "copy") else v)
                   for k, v in state_clean.items()}
    _add_drag_fields(state_dirty, 0.5)
    diag_dirty, out_dirty = comp(state_dirty, timedelta(seconds=600))

    assert diag_dirty["surface_drag_coefficient_for_heat_in_air"].values.max() < 0.1
    for name in (
        "surface_drag_coefficient_for_heat_in_air",
        "surface_drag_coefficient_for_momentum_in_air",
        "surface_upward_sensible_heat_flux",
        "surface_upward_latent_heat_flux",
        "evaporation_rate",
    ):
        np.testing.assert_allclose(
            diag_dirty[name].values, diag_ref[name].values, rtol=1e-14, atol=0.0
        )
    np.testing.assert_allclose(
        out_dirty["surface_temperature"].values,
        out_ref["surface_temperature"].values,
        rtol=1e-14,
        atol=0.0,
    )


def test_second_best_empty_list_reads_state():
    """Review Focus 3: diagnostics=[] reads drag and soil fields from state."""
    comp = SecondBEST(diagnostics=[], implicit_surface_flux=False)
    grid = get_grid(nx=1, ny=1, nz=10, n_soil_interface_levels=4)
    state = get_default_state([SecondBEST()], grid_state=grid)
    state["area_type"].values[:] = "land"
    state["eastward_wind"].values[:] = 4.0
    state["northward_wind"].values[:] = 3.0
    state["surface_temperature"].values[:] = 295.0
    _add_soil_fields(state, soil_type="clay")
    _add_drag_fields(state, 0.002)

    diag, _ = comp(state, timedelta(seconds=600))

    assert set(diag.keys()) == {
        "surface_upward_sensible_heat_flux",
        "surface_upward_latent_heat_flux",
        "evaporation_rate",
        "surface_evaporation_efficiency",
        "runoff_rate",
        "subsurface_runoff_rate",
    }
    cp = get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/degK")
    t1 = float(state["air_temperature"].to_units("degK").values[0, 0, 0])
    p1 = float(state["air_pressure"].to_units("Pa").values[0, 0, 0])
    u1 = float(state["eastward_wind"].to_units("m s^-1").values[0, 0, 0])
    v1 = float(state["northward_wind"].to_units("m s^-1").values[0, 0, 0])
    ts = float(state["surface_temperature"].to_units("degK").values[0, 0])
    rho = lowest_level_air_density(p1, t1)
    wind = lowest_level_wind_speed(v1, u1)
    expected_shf = rho * cp * wind * 0.002 * (ts - t1)
    np.testing.assert_allclose(
        diag["surface_upward_sensible_heat_flux"].values.item(0),
        expected_shf,
        rtol=1e-12,
    )


def test_second_best_passes_through_non_land_columns_unchanged():
    """Decision 1: SecondBEST owns area_type == 'land' only, not 'sea' or 'land_ice'."""
    comp = SecondBEST()
    state = get_default_state([comp], grid_state=get_grid(
        nx=3, ny=1, nz=10, n_soil_interface_levels=4))
    state["area_type"].values[0, 0] = "land"
    state["area_type"].values[0, 1] = "sea"
    state["area_type"].values[0, 2] = "land_ice"

    state["surface_temperature"].values[0, 1] = 290.0
    state["soil_temperature"].values[:, 0, 1] = 295.0
    state["surface_temperature"].values[0, 2] = 260.0
    state["soil_temperature"].values[:, 0, 2] = 255.0
    land_T_before = float(state["surface_temperature"].values[0, 0])

    diag, new = comp(state, timedelta(seconds=100))

    # Sea and land_ice: prognostics pass through unchanged, own diagnostics stay 0, the list's are NaN.
    assert np.isclose(new["surface_temperature"].values[0, 1], 290.0)
    assert np.allclose(new["soil_temperature"].values[:, 0, 1], 295.0)
    assert np.isclose(new["surface_temperature"].values[0, 2], 260.0)
    assert np.allclose(new["soil_temperature"].values[:, 0, 2], 255.0)
    own = ("surface_upward_sensible_heat_flux", "surface_upward_latent_heat_flux",
           "evaporation_rate", "surface_evaporation_efficiency", "runoff_rate",
           "subsurface_runoff_rate")
    for name, arr in diag.items():
        for col in (1, 2):
            if name in own:
                assert arr.values[0, col] == 0.0, name
            else:
                assert np.isnan(arr.values[0, col]), name

    # Land column: stepped and diagnostics populated.
    assert not np.isclose(new["surface_temperature"].values[0, 0], land_T_before)
    assert diag["soil_porosity"].values[0, 0] == 0.6


def test_second_best_nan_off_land():
    """Review Focus 2: NaN in soil fields on sea/land_ice cells never leaks or warns."""
    comp = SecondBEST()
    grid = get_grid(nx=3, ny=1, nz=10, n_soil_interface_levels=4)
    state = get_default_state([comp], grid_state=grid)
    state["area_type"].values[0, 0] = "land"
    state["area_type"].values[0, 1] = "sea"
    state["area_type"].values[0, 2] = "land_ice"
    state["eastward_wind"].values[:] = 5.0
    state["surface_temperature"].values[0, 0] = 292.0

    # Pure-land reference for column 0.
    pure_land = get_default_state([comp], grid_state=get_grid(
        nx=1, ny=1, nz=10, n_soil_interface_levels=4))
    pure_land["area_type"].values[:] = "land"
    pure_land["eastward_wind"].values[:] = 5.0
    pure_land["surface_temperature"].values[:] = 292.0
    ref_diag, ref_out = comp(pure_land, timedelta(seconds=600))

    # Inject NaNs on non-land columns in soil and surface fields.
    for name in (
        "soil_temperature",
        "soil_liquid_water_content",
        "soil_ice_content",
    ):
        state[name].values[:, 0, 1:] = np.nan
    state["heat_capacity_of_soil"].values[0, 1:] = np.nan
    state["surface_temperature"].values[0, 1:] = np.nan

    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        diag, out = comp(state, timedelta(seconds=600))

    for name, arr in diag.items():
        vals = arr.values
        if name in ("surface_upward_sensible_heat_flux",
                    "surface_upward_latent_heat_flux", "evaporation_rate",
                    "surface_evaporation_efficiency", "runoff_rate",
                    "subsurface_runoff_rate"):
            assert np.all(np.isfinite(vals)), name
            assert np.all(vals[0, 1:] == 0.0), name
        else:
            # The list's quantities are NaN off land (not 0), finite on land.
            assert np.isfinite(vals[0, 0]), name
            assert np.all(np.isnan(vals[0, 1:])), name
        np.testing.assert_allclose(
            vals[0, 0], ref_diag[name].values[0, 0], rtol=1e-14, atol=0.0
        )
    np.testing.assert_allclose(
        out["surface_temperature"].values[0, 0],
        ref_out["surface_temperature"].values[0, 0],
        rtol=1e-14,
        atol=0.0,
    )

    # Also check with diagnostics=[] where soil and drag fields come from state.
    comp_empty = SecondBEST(diagnostics=[])
    state_empty = get_default_state([SecondBEST()], grid_state=grid)
    state_empty["area_type"].values[0, 0] = "land"
    state_empty["area_type"].values[0, 1] = "sea"
    state_empty["area_type"].values[0, 2] = "land_ice"
    _add_soil_fields(state_empty, soil_type="clay")
    _add_drag_fields(state_empty, 0.002)
    for name in list(_SOIL_FIELD_UNITS) + [
        "surface_drag_coefficient_for_heat_in_air",
        "surface_drag_coefficient_for_momentum_in_air",
        "heat_capacity_of_soil",
    ]:
        state_empty[name].values[0, 1:] = np.nan
    for name in ("soil_temperature", "soil_liquid_water_content", "soil_ice_content"):
        state_empty[name].values[:, 0, 1:] = np.nan

    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        diag_empty, _ = comp_empty(state_empty, timedelta(seconds=600))

    for name, arr in diag_empty.items():
        assert np.all(np.isfinite(arr.values)), name
        assert np.all(arr.values[0, 1:] == 0.0), name


def test_second_best_soil_units():
    """Suction passed in kPa produces identical outputs to Pa (non-vacuously)."""
    comp = SecondBEST(diagnostics=[])
    grid = get_grid(nx=1, ny=1, nz=10, n_soil_interface_levels=4)
    state_pa = get_default_state([SecondBEST()], grid_state=grid)
    state_pa["area_type"].values[:] = "land"
    state_pa["eastward_wind"].values[:] = 5.0
    state_pa["surface_temperature"].values[:] = 295.0
    state_pa["specific_humidity"].values[:] = 0.002
    # Clay porosity is 0.6; 0.40 liquid puts beta strictly inside (0, 1) (~0.51)
    # so the latent heat flux is sensitive to soil_suction_at_saturation.
    state_pa["soil_liquid_water_content"].values[-1] = 0.40
    _add_soil_fields(state_pa, soil_type="clay", suction_units="Pa", suction_scale=1.0)
    _add_drag_fields(state_pa, 0.003)

    state_kpa = {k: (v.copy(deep=True) if hasattr(v, "copy") else v)
                 for k, v in state_pa.items()}
    _add_soil_fields(state_kpa, soil_type="clay", suction_units="kPa", suction_scale=1e-3)

    state_bad_pa = {k: (v.copy(deep=True) if hasattr(v, "copy") else v)
                    for k, v in state_pa.items()}
    _add_soil_fields(state_bad_pa, soil_type="clay", suction_units="Pa", suction_scale=1e-3)

    diag_pa, out_pa = comp(state_pa, timedelta(seconds=600))
    diag_kpa, out_kpa = comp(state_kpa, timedelta(seconds=600))
    diag_bad_pa, _ = comp(state_bad_pa, timedelta(seconds=600))

    # Guard against vacuous passing if beta clipped at 0 or 1: the 1000x smaller
    # numeric value still labelled "Pa" must give a genuinely different latent flux.
    lhf_pa = float(diag_pa["surface_upward_latent_heat_flux"].values.item(0))
    lhf_bad_pa = float(diag_bad_pa["surface_upward_latent_heat_flux"].values.item(0))
    assert lhf_pa > 0.0
    assert abs(lhf_bad_pa - lhf_pa) > 0.5 * lhf_pa

    for name in diag_pa:
        np.testing.assert_allclose(
            diag_kpa[name].values, diag_pa[name].values, rtol=1e-12, atol=0.0
        )
    for name in out_pa:
        np.testing.assert_allclose(
            out_kpa[name].values, out_pa[name].values, rtol=1e-12, atol=0.0
        )


def test_second_best_dry_and_frozen_top():
    """Dry and frozen top layers yield beta in [0, 1] and finite fluxes."""
    from climt._components.second_best.kernels import evaporation_efficiency

    rho_w = get_constant("density_of_liquid_water", "kg/m^3")
    Lv = get_constant("latent_heat_of_vaporization", "J/kg")
    Lf = get_constant("latent_heat_of_fusion", "J/kg")
    g = get_constant("gravitational_acceleration", "m/s^2")
    clay = SOIL_TYPES["clay"]
    K_H0 = rho_w * clay["soil_hydraulic_conductivity_at_saturation"]
    psi_0 = -clay["soil_suction_at_saturation"] / (rho_w * g)

    for w_lu, w_fu, e_p in (
        (0.0, 0.0, 1e-4),
        (0.0, 1.0, 1e-4),
        (0.0, 1.0, -1e-4),
        (0.3, 0.5, 0.0),
        (0.3, 0.5, 1e-5),
    ):
        beta = evaporation_efficiency(
            w_lu, w_fu, e_p,
            clay["soil_porosity"],
            clay["soil_water_retention_exponent"],
            K_H0, psi_0, 600.0, rho_w, Lv, Lf,
        )
        assert np.isfinite(beta) and 0.0 <= beta <= 1.0

    comp = SecondBEST()
    for w_liq, w_ice, ts in ((0.0, 0.0, 295.0), (0.0, clay["soil_porosity"], 260.0)):
        state = get_default_state([comp], grid_state=get_grid(
            nx=1, ny=1, nz=10, n_soil_interface_levels=4))
        state["area_type"].values[:] = "land"
        state["eastward_wind"].values[:] = 5.0
        state["surface_temperature"].values[:] = ts
        state["soil_temperature"].values[:] = ts
        state["soil_liquid_water_content"].values[-1] = w_liq
        state["soil_ice_content"].values[-1] = w_ice
        diag, out = comp(state, timedelta(seconds=600))
        for name in diag:
            assert np.all(np.isfinite(diag[name].values)), name
        for name in out:
            assert np.all(np.isfinite(out[name].values)), name


def test_second_best_calm_air():
    """Zero wind uses minimum_wind_speed and produces finite fluxes."""
    comp = SecondBEST(minimum_wind_speed=1.0)
    grid = get_grid(nx=1, ny=1, nz=10, n_soil_interface_levels=4)
    state_calm = get_default_state([comp], grid_state=grid)
    state_calm["area_type"].values[:] = "land"
    state_calm["eastward_wind"].values[:] = 0.0
    state_calm["northward_wind"].values[:] = 0.0
    state_calm["surface_temperature"].values[:] = 295.0

    state_floor = {k: (v.copy(deep=True) if hasattr(v, "copy") else v)
                   for k, v in state_calm.items()}
    state_floor["eastward_wind"].values[:] = 1.0

    diag_calm, out_calm = comp(state_calm, timedelta(seconds=600))
    diag_floor, out_floor = comp(state_floor, timedelta(seconds=600))

    for name in diag_calm:
        assert np.all(np.isfinite(diag_calm[name].values)), name
        np.testing.assert_allclose(
            diag_calm[name].values, diag_floor[name].values, rtol=1e-14, atol=0.0
        )
    for name in out_calm:
        assert np.all(np.isfinite(out_calm[name].values)), name
        np.testing.assert_allclose(
            out_calm[name].values, out_floor[name].values, rtol=1e-14, atol=0.0
        )


def test_second_best_sand():
    """soil_type = 'sand' changes the fluxes and exposes soil_porosity == 0.33."""
    comp = SecondBEST()
    grid = get_grid(nx=1, ny=1, nz=10, n_soil_interface_levels=4)
    state_clay = get_default_state([comp], grid_state=grid)
    state_clay["area_type"].values[:] = "land"
    state_clay["soil_type"].values[:] = "clay"
    state_clay["eastward_wind"].values[:] = 5.0
    state_clay["surface_temperature"].values[:] = 295.0

    state_sand = {k: (v.copy(deep=True) if hasattr(v, "copy") else v)
                  for k, v in state_clay.items()}
    state_sand["soil_type"].values[:] = "sand"

    diag_clay, _ = comp(state_clay, timedelta(seconds=600))
    diag_sand, _ = comp(state_sand, timedelta(seconds=600))

    assert np.isclose(diag_clay["soil_porosity"].values.item(0), 0.6)
    assert np.isclose(diag_sand["soil_porosity"].values.item(0), 0.33)
    assert not np.isclose(
        diag_sand["surface_upward_latent_heat_flux"].values.item(0),
        diag_clay["surface_upward_latent_heat_flux"].values.item(0),
    )


def test_second_best_reaches_reasonable_state():
    comp = SecondBEST()
    state = get_default_state([comp], grid_state=get_grid(
        nx=2, ny=1, nz=10, n_soil_interface_levels=4))
    state["area_type"].values[:] = "land"
    state["downwelling_shortwave_flux_in_air"].values[:] = 300.0
    state["downwelling_longwave_flux_in_air"].values[:] = 300.0
    state["upwelling_shortwave_flux_in_air"].values[:] = 60.0
    state["upwelling_longwave_flux_in_air"].values[:] = 350.0
    for _ in range(50):
        diag, new = comp(state, timedelta(seconds=600))
        state.update(new)
        state.update(diag)
    T = state["surface_temperature"].values
    assert np.all(np.isfinite(T))
    assert np.all((T > 200.0) & (T < 350.0))


def test_extending_second_best_swap_example():
    """Swap a DiagnosticComponent in diagnostics= — a constant-drag component."""
    class ConstantDrag(DiagnosticComponent):
        input_properties = {"area_type": {"dims": ["*"], "units": "dimensionless"}}
        diagnostic_properties = {
            "surface_drag_coefficient_for_momentum_in_air": {
                "dims": ["*"], "units": "dimensionless"},
            "surface_drag_coefficient_for_heat_in_air": {
                "dims": ["*"], "units": "dimensionless"},
        }

        def array_call(self, state):
            shape = state["area_type"].shape
            return {
                "surface_drag_coefficient_for_momentum_in_air": np.full(shape, 0.002),
                "surface_drag_coefficient_for_heat_in_air": np.full(shape, 0.002),
            }

    comp = SecondBEST(diagnostics=[SoilProperties(), ConstantDrag(), BareSoilAlbedo()])
    state = get_default_state([comp], grid_state=get_grid(
        nx=1, ny=1, nz=10, n_soil_interface_levels=4))
    state["area_type"].values[:] = "land"
    diag, _ = comp(state, timedelta(seconds=100))
    assert np.isclose(diag["surface_drag_coefficient_for_heat_in_air"].values[0], 0.002)


def test_surface_layer_reference_height_uses_lowest_model_level():
    def _land_state_for_drag():
        comp = SecondBEST()
        state = get_default_state([comp], grid_state=get_grid(
            nx=1, ny=1, nz=10, n_soil_interface_levels=4))
        state["area_type"].values[:] = "land"
        state["eastward_wind"].values[:] = 5.0
        state["surface_temperature"].values[:] = 290.0
        return comp, state

    comp, state = _land_state_for_drag()
    p_lowest = float(state["air_pressure"].values[0, 0, 0])

    state["surface_air_pressure"].values[:] = p_lowest + 200.0
    d_thin, _ = comp(state, timedelta(seconds=1))
    cdn_thin = d_thin["surface_drag_coefficient_for_momentum_in_air"].values.item(0)

    comp2, state2 = _land_state_for_drag()
    state2["surface_air_pressure"].values[:] = p_lowest + 3000.0
    d_thick, _ = comp2(state2, timedelta(seconds=1))
    cdn_thick = d_thick["surface_drag_coefficient_for_momentum_in_air"].values.item(0)

    assert cdn_thick < cdn_thin
    assert 1e-3 < cdn_thin < 6e-3


def test_second_best_no_screen_level_diagnostics():
    """Decision 6: SecondBEST stops writing 2 m and 10 m diagnostics."""
    diags = SecondBEST().diagnostic_properties
    for name in (
        "air_temperature_at_2m",
        "specific_humidity_at_2m",
        "eastward_wind_at_10m",
        "northward_wind_at_10m",
    ):
        assert name not in diags


def test_second_best_refuses_non_liquid_condensible():
    """SecondBEST melts ice to liquid and must refuse a condensible with no liquid phase."""
    load_atmospheric_properties("mars")
    try:
        with pytest.raises(ValueError, match="no liquid"):
            SecondBEST()
    finally:
        load_atmospheric_properties("earth")


# --- ported from test_best_processes.py ---


def test_subsurface_freezing_creates_ice_and_warms_toward_freezing():
    from climt._components.second_best.kernels import _best_subsurface_step

    n = 6
    T = np.full(n, 270.0)
    X_w = np.full(n, 0.2)
    X_i = np.zeros(n)
    freezing = get_constant("freezing_temperature_of_liquid_phase", "degK")
    Lf = get_constant("latent_heat_of_fusion", "J/kg")
    rho_w = get_constant("density_of_liquid_water", "kg/m^3")

    T_new, X_w_new, X_i_new, _ = _best_subsurface_step(
        T, X_w, X_i, -20.0, 600.0, 0.1, 2.0, 2.0e6, freezing, Lf, rho_w, 0.0, T[-1]
    )
    assert np.all(X_i_new >= 0.0)
    assert X_i_new.sum() > 0.0
    assert X_w_new.sum() < X_w.sum()
    assert np.all(T_new <= freezing + 1e-6)
    assert not np.any(np.isnan(T_new))


def test_subsurface_conserves_total_water_mass():
    from climt._components.second_best.kernels import _best_subsurface_step

    n = 8
    T = np.full(n, 268.0)
    X_w = np.full(n, 0.15)
    X_i = np.full(n, 0.05)
    freezing = get_constant("freezing_temperature_of_liquid_phase", "degK")
    Lf = get_constant("latent_heat_of_fusion", "J/kg")
    rho_w = get_constant("density_of_liquid_water", "kg/m^3")

    total0 = X_w.sum() + X_i.sum()
    _, X_w_new, X_i_new, _ = _best_subsurface_step(
        T, X_w, X_i, -10.0, 300.0, 0.1, 2.0, 2.0e6, freezing, Lf, rho_w, 0.0, T[-1]
    )
    total1 = X_w_new.sum() + X_i_new.sum()
    assert np.isclose(total0, total1, atol=1e-9)


def _random_soil(n, columns):
    """The arguments of ``_best_subsurface_step``: freezing, thawing and warm soil, dry and wet."""
    rng = np.random.default_rng(3)
    T = rng.uniform(262.0, 300.0, (n, columns))
    ice = rng.uniform(0.0, 0.2, T.shape) * (rng.random(T.shape) < 0.5)
    return (T, rng.uniform(0.0, 0.4, T.shape), ice, rng.uniform(-300.0, 300.0, columns), 1800.0,
            rng.uniform(0.05, 0.5, columns), rng.uniform(0.3, 3.0, columns), rng.uniform(1e6, 4e6, columns),
            273.15, 3.34e5, 1000.0, np.where(np.arange(columns) % 2, 20.0, 0.0), T[-1] + 1.0)


def test_soil_columns_do_not_see_each_other():
    from climt._components.second_best.kernels import _best_subsurface_step

    soil = _random_soil(8, 5)
    together = _best_subsurface_step(*soil)
    for k in range(5):
        alone = _best_subsurface_step(*(x[..., k] if np.ndim(x) else x for x in soil))
        for one, all_columns in zip(alone, together):
            np.testing.assert_allclose(one, all_columns[..., k], rtol=1e-13)


@pytest.mark.parametrize("n", (1, 2, 8))
def test_soil_heat_changes_by_the_applied_flux(n):
    """J m^-2 of heat less the fusion heat of the ice: only the flux at the surface changes it."""
    from climt._components.second_best.kernels import _best_subsurface_step

    soil = _random_soil(n, 40)
    T, _, ice, _, dt, dz, _, cv, _, fusion, rho_w, *_ = soil
    T_new, _, ice_new, applied = _best_subsurface_step(*soil)
    gain = np.sum((cv * (T_new - T) - fusion * rho_w * (ice_new - ice)) * dz, axis=0)
    np.testing.assert_allclose(gain / dt, applied, rtol=0, atol=1e-7)


@pytest.mark.jax
def test_soil_step_on_jax_arrays():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    from climt._components.second_best.kernels import _best_subsurface_step

    soil = _random_soil(8, 40)
    on_jax = _best_subsurface_step(*(jax.numpy.asarray(x) if np.ndim(x) else x for x in soil))
    for ours, theirs in zip(on_jax, _best_subsurface_step(*soil)):
        assert isinstance(ours, jax.Array)
        np.testing.assert_allclose(ours, theirs, rtol=1e-12, atol=1e-12)


def test_evaporation_is_a_liquid_water_rate():
    """m s^-1 of liquid water: latent heat flux / (Lv rho_w)."""
    comp = SecondBEST()
    state = get_default_state([comp], grid_state=get_grid(
        nx=1, ny=1, nz=10, n_soil_interface_levels=4))
    state["area_type"].values[:] = "land"
    state["eastward_wind"].values[:] = 5.0
    state["surface_temperature"].values[:] = 300.0
    state["soil_temperature"].values[:] = 300.0
    state["specific_humidity"].values[:] = 0.005

    diag, _ = comp(state, timedelta(seconds=600))
    Lv = get_constant("latent_heat_of_vaporization", "J/kg")
    rho_w = get_constant("density_of_liquid_water", "kg/m^3")
    lhf = diag["surface_upward_latent_heat_flux"].values.item(0)
    evap = diag["evaporation_rate"].values.item(0)
    assert lhf > 0.0
    np.testing.assert_allclose(evap, lhf / (Lv * rho_w), rtol=1e-14)


def test_latent_flux_zero_when_no_humidity_gradient():
    from climt._components.simcloud.component import SimCloud
    from climt._core.saturation import huang_q_sat

    comp = SecondBEST(diagnostics=[], implicit_surface_flux=False)
    state = get_default_state([SecondBEST()], grid_state=get_grid(
        nx=1, ny=1, nz=10, n_soil_interface_levels=4))
    state["area_type"].values[:] = "land"
    _add_soil_fields(state, soil_type="clay")
    _add_drag_fields(state, 0.003)
    ts = float(state["surface_temperature"].values.item(0))
    ps = float(state["surface_air_pressure"].to_units("Pa").values[0, 0])
    state["specific_humidity"].values[:] = huang_q_sat(ts, ps, SimCloud().params)

    diag, _ = comp(state, timedelta(seconds=100))
    assert np.isclose(diag["surface_upward_latent_heat_flux"].values.item(0), 0.0)


def test_second_best_q_sat_is_huang_at_surface_pressure():
    """Latent flux uses huang_q_sat at surface_air_pressure, not Bolton at p[0]."""
    from climt._components.simcloud.component import SimCloud
    from climt._core.saturation import huang_q_sat

    comp = SecondBEST(diagnostics=[], implicit_surface_flux=False)
    state = get_default_state([SecondBEST()], grid_state=get_grid(
        nx=1, ny=1, nz=10, n_soil_interface_levels=4))
    state["area_type"].values[:] = "land"
    state["eastward_wind"].values[:] = 5.0
    state["northward_wind"].values[:] = 0.0
    state["surface_temperature"].values[:] = 295.0
    state["air_temperature"].values[0] = 285.0
    state["air_pressure"].values[0] = 95000.0
    state["surface_air_pressure"].values[:] = 101325.0
    state["specific_humidity"].values[:] = 0.002
    _add_soil_fields(state, soil_type="sand")
    _add_drag_fields(state, 0.003)
    # Saturated sand over a 10 s step gives evaporation efficiency beta == 1.
    state["soil_liquid_water_content"].values[-1] = SOIL_TYPES["sand"]["soil_porosity"]
    state["soil_ice_content"].values[:] = 0.0

    diag, _ = comp(state, timedelta(seconds=10))
    lhf = float(diag["surface_upward_latent_heat_flux"].values.item(0))

    Rd = get_constant("gas_constant_of_dry_air", "J kg^-1 K^-1")
    Lv = get_constant("latent_heat_of_vaporization", "J/kg")
    t1 = float(state["air_temperature"].to_units("degK").values[0, 0, 0])
    p1 = float(state["air_pressure"].to_units("Pa").values[0, 0, 0])
    ps = float(state["surface_air_pressure"].to_units("Pa").values[0, 0])
    ts = float(state["surface_temperature"].to_units("degK").values[0, 0])
    q1 = float(state["specific_humidity"].to_units("kg/kg").values[0, 0, 0])
    rho = p1 / (Rd * t1)
    q_sat = float(huang_q_sat(ts, ps, SimCloud().params))
    expected_lhf = Lv * rho * 0.003 * 5.0 * (q_sat - q1)
    np.testing.assert_allclose(lhf, expected_lhf, rtol=1e-12, atol=0.0)


def test_second_best_reports_evaporation_efficiency():
    """SecondBEST reports surface_evaporation_efficiency on land cells and 0 elsewhere."""
    from climt._components.second_best.kernels import evaporation_efficiency
    from climt._components.simcloud.component import SimCloud
    from climt._core.saturation import huang_q_sat
    from climt._core.surface_fluxes import bulk_conductance

    comp = SecondBEST()
    state = get_default_state([comp], grid_state=get_grid(
        nx=3, ny=1, nz=10, n_soil_interface_levels=4))
    state["area_type"].values[0, 0] = "land"
    state["area_type"].values[0, 1] = "sea"
    state["area_type"].values[0, 2] = "land_ice"
    state["eastward_wind"].values[:] = 5.0
    state["surface_temperature"].values[:] = 295.0
    state["specific_humidity"].values[:] = 0.002
    state["soil_liquid_water_content"].values[-1, 0, 0] = 0.40

    dt = timedelta(seconds=600)
    diag, _ = comp(state, dt)

    eff = diag["surface_evaporation_efficiency"]
    assert eff.attrs["units"] == "dimensionless"
    assert eff.values[0, 1] == 0.0
    assert eff.values[0, 2] == 0.0

    clay = SOIL_TYPES["clay"]
    g = float(get_constant("gravitational_acceleration", "m/s^2"))
    Lv = float(get_constant("latent_heat_of_vaporization", "J/kg"))
    Lf = float(get_constant("latent_heat_of_fusion", "J/kg"))
    rho_w = float(get_constant("density_of_liquid_water", "kg/m^3"))
    t_air = float(state["air_temperature"].to_units("degK").values[0, 0, 0])
    p_air = float(state["air_pressure"].to_units("Pa").values[0, 0, 0])
    p_surf = float(state["surface_air_pressure"].to_units("Pa").values[0, 0])
    q_air = float(state["specific_humidity"].to_units("kg/kg").values[0, 0, 0])
    rho = lowest_level_air_density(p_air, t_air)
    c_dh = float(diag["surface_drag_coefficient_for_heat_in_air"].values[0, 0])
    q_sat = huang_q_sat(295.0, p_surf, SimCloud().params)
    pot_evap = bulk_conductance(rho, c_dh, 5.0) * (q_sat - q_air)
    expected = evaporation_efficiency(
        0.40 / clay["soil_porosity"],
        0.0,
        pot_evap,
        clay["soil_porosity"],
        clay["soil_water_retention_exponent"],
        rho_w * clay["soil_hydraulic_conductivity_at_saturation"],
        -clay["soil_suction_at_saturation"] / (rho_w * g),
        dt.total_seconds(),
        rho_w,
        Lv,
        Lf,
    )
    assert 0.0 < expected < 1.0
    np.testing.assert_allclose(eff.values[0, 0], expected, rtol=1e-14, atol=0.0)


def _mixed_state(comp, soil_type_sea="clay", extra=()):
    grid = get_grid(nx=2, ny=1, nz=10, n_soil_interface_levels=4)
    state = get_default_state([comp, *extra], grid_state=grid)
    state["area_type"].values[0, 0] = "land"
    state["area_type"].values[0, 1] = "sea"
    state["eastward_wind"].values[:] = 5.0
    state["surface_temperature"].values[0, 0] = 292.0
    state["soil_type"].values[0, 1] = soil_type_sea
    return state


def test_second_best_list_outputs_are_nan_off_land():
    """Roughness, albedo, drag and soil fields are not invented for sea cells."""
    comp = SecondBEST()
    diag, _ = comp(_mixed_state(comp), timedelta(seconds=600))
    land_only = [
        name for name in comp.diagnostic_properties
        if name not in ("surface_upward_sensible_heat_flux",
                        "surface_upward_latent_heat_flux", "evaporation_rate",
                        "surface_evaporation_efficiency", "runoff_rate",
                        "subsurface_runoff_rate")
    ]
    assert "surface_roughness_length" in land_only
    for name in land_only:
        assert np.isfinite(diag[name].values[0, 0]), name
        assert np.isnan(diag[name].values[0, 1]), name
    # The model's own fluxes keep their documented zero off land.
    for name in ("surface_upward_sensible_heat_flux",
                 "surface_upward_latent_heat_flux", "evaporation_rate"):
        assert diag[name].values[0, 1] == 0.0


def test_sea_is_not_given_zero_roughness_in_a_plain_loop():
    """A boundary layer after SecondBEST on land+sea must not see z0 = 0 over sea."""
    from climt import StableBoundaryLayer

    second = SecondBEST()
    sbl = StableBoundaryLayer()
    state = _mixed_state(second, extra=[sbl])
    diag, new_state = second(state, timedelta(seconds=600))
    state.update(new_state)
    state.update(diag)
    z0 = state["surface_roughness_length"].values
    assert not np.any(z0[np.isfinite(z0)] == 0.0)
    assert np.isnan(z0[0, 1])
    # Misuse fails loudly: the sea cell's drag is NaN, not C_h = 10 and 2.6 kW m^-2.
    sbl_diag, _ = sbl(state, timedelta(seconds=600))
    assert np.isfinite(sbl_diag["surface_upward_sensible_heat_flux"].values[0, 0])
    assert np.isnan(sbl_diag["surface_upward_sensible_heat_flux"].values[0, 1])


def test_second_best_unknown_soil_type_off_land_is_ignored():
    comp = SecondBEST()
    ref_state = _mixed_state(comp)
    ref_diag, ref_out = comp(ref_state, timedelta(seconds=600))
    state = _mixed_state(comp, soil_type_sea="")
    diag, out = comp(state, timedelta(seconds=600))
    for name, arr in diag.items():
        np.testing.assert_array_equal(arr.values[0, 0], ref_diag[name].values[0, 0])
        assert np.isfinite(arr.values[0, 0]), name
    np.testing.assert_array_equal(
        out["surface_temperature"].values[0, 0],
        ref_out["surface_temperature"].values[0, 0])


@pytest.mark.parametrize("flux", (-300.0, -20.0, 0.0, 20.0))
@pytest.mark.parametrize("ice", (0.0, 0.1))
def test_subsurface_step_keeps_its_energy(flux, ice):
    """The soil changes by the heat that enters it, on both sides of freezing."""
    from climt._components.second_best.kernels import _best_subsurface_step

    cv, dz, dt, Tf, Lf, rho_w = 2.0e6, 0.1, 600.0, 273.15, 3.34e5, 1000.0
    T = np.linspace(271.0, 290.0, 6)
    X_w, X_i = np.full(6, 0.2), np.full(6, ice)
    T_new, _, X_i_new, applied = _best_subsurface_step(
        T, X_w, X_i, flux, dt, dz, 1.5, cv, Tf, Lf, rho_w, 0.0, T[-1])

    def energy(T, X_i):
        return dz * np.sum(cv * T - rho_w * Lf * X_i)

    assert (energy(T_new, X_i_new) - energy(T, X_i)) / dt == pytest.approx(applied, abs=1e-6)


def test_no_ice_above_freezing_and_no_water_below():
    """The latent heat alone holds a layer at freezing while it has both."""
    from climt._components.second_best.kernels import _best_subsurface_step

    Tf = 273.15
    rng = np.random.default_rng(0)
    for _ in range(500):
        T = rng.uniform(262.0, 300.0, 8)
        T_new, water, ice, _ = _best_subsurface_step(
            T, rng.uniform(0.0, 0.4, 8), rng.uniform(0.0, 0.2, 8), rng.uniform(-300.0, 300.0), 600.0,
            rng.uniform(0.05, 0.5), rng.uniform(0.3, 2.5), rng.uniform(1e6, 3e6), Tf, 3.34e5, 1000.0)
        assert np.all(ice[T_new > Tf + 1e-6] < 1e-9)
        assert np.all(water[T_new < Tf - 1e-6] < 1e-9)
