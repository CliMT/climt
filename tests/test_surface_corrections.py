"""Implicit surfaces take the boundary layer's flux from the state and report the correction.

The correction is applied minus given, upward positive, for the sensible and latent flux
separately: ``derivative * (T_solve - T_old)``, with T_solve the top temperature the flux was
solved at (before any phase adjustment). The boundary layer adds it to the air.
"""
import copy
from datetime import timedelta

import numpy as np
import pytest
import sympl

import climt
from climt import (BucketHydrology, CodronOcean, CoupledSurface, DataOcean, LandIce,
                   LandIceSurface, SeaIce, SecondBEST, Surface, ThicknessDistributionSeaIce,
                   get_default_state, get_grid)
from climt._core.surface_fluxes import (LATENT_FLUX_CORRECTION, LATENT_FLUX_DERIVATIVE,
                                        SENSIBLE_FLUX_CORRECTION, SENSIBLE_FLUX_DERIVATIVE)

from .test_surfaces import (SH, LH, RAD, TURBULENT, add_land_ice, advance, earth_state,
                            slab, sst_dataset, values, _container)

CORRECTIONS = (SENSIBLE_FLUX_CORRECTION, LATENT_FLUX_CORRECTION)
D_SH, D_LH = 20.0, 12.0


@pytest.fixture(autouse=True)
def dataarray_backend():
    sympl.set_backend(sympl.DataArrayBackend())


def _full(state, name, value, units):
    ref = state["surface_temperature"]
    state[name] = _container(np.full(ref.shape, value), list(ref.dims), units)


def _give_derivatives(state, sensible=D_SH, latent=D_LH):
    _full(state, SENSIBLE_FLUX_DERIVATIVE, sensible, "W m^-2 K^-1")
    _full(state, LATENT_FLUX_DERIVATIVE, latent, "W m^-2 K^-1")


# --- SeaIce and LandIce ---------------------------------------------------------------------


def _sea_ice_pair(**kwargs):
    """A sea-ice cell and a sea cell, the latter with NaN derivatives."""
    ice = SeaIce(implicit_surface_flux=True, **kwargs)
    state = get_default_state([ice], grid_state=get_grid(nx=2, ny=1, nz=10))
    state["area_type"].values[:] = np.array([["sea_ice", "sea"]]).reshape(
        state["area_type"].values.shape)
    state["sea_ice_thickness"].values[:] = 1.0
    state["surface_snow_thickness"].values[:] = 0.0
    state["snow_and_ice_temperature"].values[:] = 260.0
    state["downwelling_longwave_flux_in_air"].values[:] = 200.0
    state["upwelling_longwave_flux_in_air"].values[:] = 300.0
    state[SENSIBLE_FLUX_DERIVATIVE].values[...] = [D_SH, np.nan]
    state[LATENT_FLUX_DERIVATIVE].values[...] = [D_LH, np.nan]
    return ice, state


def _land_ice_pair():
    ice = LandIce(implicit_surface_flux=True)
    state = get_default_state([ice], grid_state=get_grid(nx=2, ny=1, nz=10))
    state["area_type"].values[:] = np.array([["land_ice", "sea"]]).reshape(
        state["area_type"].values.shape)
    state["land_ice_thickness"].values[:] = 2.0
    state["surface_snow_thickness"].values[:] = 0.0
    state["snow_and_ice_temperature"].values[:] = 255.0
    state["soil_surface_temperature"].values[:] = 258.0
    state["downwelling_longwave_flux_in_air"].values[:] = 150.0
    state["upwelling_longwave_flux_in_air"].values[:] = 250.0
    state[SENSIBLE_FLUX_DERIVATIVE].values[...] = [D_SH, np.nan]
    state[LATENT_FLUX_DERIVATIVE].values[...] = [D_LH, np.nan]
    return ice, state


@pytest.mark.parametrize("make", [_sea_ice_pair, _land_ice_pair])
def test_correction_is_applied_minus_given(make):
    """Two cells: the ice cell reports d (T_solve - T_old) for each derivative, the other
    cell (NaN derivatives) reports a finite 0."""
    ice, state = make()
    top_before = state["snow_and_ice_temperature"].values[-1].reshape(-1)[0]
    diagnostics, new = ice(state, timedelta(seconds=3600))
    change = new["snow_and_ice_temperature"].values[-1].reshape(-1)[0] - top_before
    assert abs(change) > 1e-3        # the skin moved: the check means something
    sensible = diagnostics[SENSIBLE_FLUX_CORRECTION].values.reshape(-1)
    latent = diagnostics[LATENT_FLUX_CORRECTION].values.reshape(-1)
    np.testing.assert_allclose(sensible[0], D_SH * change, rtol=1e-12)
    np.testing.assert_allclose(latent[0], D_LH * change, rtol=1e-12)
    assert sensible[1] == 0.0 and latent[1] == 0.0


def test_default_modes_report_no_correction():
    for component in (SeaIce(), LandIce(), SecondBEST(), LandIceSurface(),
                      ThicknessDistributionSeaIce()):
        assert not set(CORRECTIONS) & set(component.diagnostic_properties)
    for component in (SeaIce(), LandIce(), ThicknessDistributionSeaIce()):
        assert SENSIBLE_FLUX_DERIVATIVE not in component.input_properties


def test_correction_melting_skin():
    """SeaIce on the melting point under a large downward flux: the flux was solved at
    T_melt (Dirichlet), the correction is d (T_melt - T_old), and the column energy closes:
    what the surface applied, F_given - correction, is conducted into the ice or melts it."""
    ice, state = _sea_ice_pair()
    melt = sympl.get_constant("freezing_temperature_of_liquid_phase", "degK")
    t_old = melt - 9e-6            # inside the melting tolerance: stepped as melting
    state["snow_and_ice_temperature"].values[:] = 260.0
    state["snow_and_ice_temperature"].values[-1].reshape(-1)[0] = t_old
    state["downwelling_shortwave_flux_in_air"].values[:] = 800.0
    state["downwelling_longwave_flux_in_air"].values[:] = 400.0
    state["sea_ice_thickness"].values[...] = 2.0
    dt = 3600.0
    diagnostics, new = ice(state, timedelta(seconds=dt))
    sensible = diagnostics[SENSIBLE_FLUX_CORRECTION].values.reshape(-1)[0]
    latent = diagnostics[LATENT_FLUX_CORRECTION].values.reshape(-1)[0]
    np.testing.assert_allclose(sensible, D_SH * (melt - t_old), rtol=1e-9)
    np.testing.assert_allclose(latent, D_LH * (melt - t_old), rtol=1e-9)
    assert new["snow_and_ice_temperature"].values[-1].reshape(-1)[0] == melt

    # Energy: downward flux applied = given - (corrections, upward positive).
    given = sum(sign * state[name].values.reshape(state[name].shape[0], -1)[0, 0]
                for sign, name in ((1, "downwelling_shortwave_flux_in_air"),
                                   (1, "downwelling_longwave_flux_in_air"),
                                   (-1, "upwelling_shortwave_flux_in_air"),
                                   (-1, "upwelling_longwave_flux_in_air")))
    applied = given - sensible - latent
    rho_ice = sympl.get_constant("density_of_solid_phase_as_ice", "kg m^-3")
    lf = sympl.get_constant("latent_heat_of_fusion", "J kg^-1")
    conducted = diagnostics["surface_downward_heat_flux_in_sea_ice"].values.reshape(-1)[0]
    basal = diagnostics["heat_flux_into_sea_water_due_to_sea_ice"].values.reshape(-1)[0]
    thickness_change = new["sea_ice_thickness"].values.reshape(-1)[0] - 2.0
    melted = -(thickness_change + basal * dt / (rho_ice * lf))   # m of ice melted at the top
    assert melted > 0
    np.testing.assert_allclose(melted * rho_ice * lf, (applied - conducted) * dt, rtol=1e-9)


# --- SecondBEST -----------------------------------------------------------------------------


def _second_best_state(component):
    grid = get_grid(nx=2, ny=1, nz=10, n_soil_interface_levels=4)
    state = get_default_state([component], grid_state=grid)
    state["area_type"].values[:] = np.array([["land", "sea"]]).reshape(
        state["area_type"].values.shape)
    state["eastward_wind"].values[:] = 5.0
    state["surface_temperature"].values[:] = 295.0
    state["soil_temperature"].values[:] = 292.0
    state["soil_ice_content"].values[:] = 0.0
    state["downwelling_shortwave_flux_in_air"].values[:] = 300.0
    state["downwelling_longwave_flux_in_air"].values[:] = 350.0
    state["upwelling_longwave_flux_in_air"].values[:] = 400.0
    state["surface_upward_sensible_heat_flux"].values[:] = [[20.0, 0.0]]
    state["surface_upward_latent_heat_flux"].values[:] = [[40.0, 0.0]]
    state[SENSIBLE_FLUX_DERIVATIVE].values[...] = [[D_SH, np.nan]]
    state[LATENT_FLUX_DERIVATIVE].values[...] = [[D_LH, np.nan]]
    return state


def test_second_best_state_mode_reports_corrections():
    component = SecondBEST(surface_fluxes="state")
    assert not any(type(d).__name__ == "SurfaceLayerDrag" for d in component._diagnostics)
    assert SENSIBLE_FLUX_CORRECTION in component.diagnostic_properties
    assert "surface_evaporation_efficiency" in component.diagnostic_properties
    # the fluxes and evaporation are the state's: not reported under their input names
    for name in TURBULENT + ("evaporation_rate",):
        assert name not in component.diagnostic_properties
    state = _second_best_state(component)
    t_old = state["surface_temperature"].values[0, 0]
    diagnostics, new = component(state, timedelta(seconds=1800))
    # warm unfrozen soil: no freeze/melt adjustment, so the new skin is T_solve
    change = new["surface_temperature"].values[0, 0] - t_old
    assert abs(change) > 1e-3
    np.testing.assert_allclose(diagnostics[SENSIBLE_FLUX_CORRECTION].values[0, 0],
                               D_SH * change, rtol=1e-9)
    np.testing.assert_allclose(diagnostics[LATENT_FLUX_CORRECTION].values[0, 0],
                               D_LH * change, rtol=1e-9)
    assert diagnostics[SENSIBLE_FLUX_CORRECTION].values[0, 1] == 0.0
    assert diagnostics[LATENT_FLUX_CORRECTION].values[0, 1] == 0.0
    assert 0.0 <= diagnostics["surface_evaporation_efficiency"].values[0, 0] <= 1.0


def test_second_best_state_mode_zero_derivative_zero_correction():
    component = SecondBEST(surface_fluxes="state")
    state = _second_best_state(component)
    state[SENSIBLE_FLUX_DERIVATIVE].values[...] = 0.0
    state[LATENT_FLUX_DERIVATIVE].values[...] = 0.0
    diagnostics, _ = component(state, timedelta(seconds=1800))
    assert np.all(diagnostics[SENSIBLE_FLUX_CORRECTION].values == 0.0)
    assert np.all(diagnostics[LATENT_FLUX_CORRECTION].values == 0.0)


def test_second_best_surface_fluxes_validated():
    with pytest.raises(ValueError, match="surface_fluxes"):
        SecondBEST(surface_fluxes="coupled")
    assert "surface_upward_sensible_heat_flux" in SecondBEST().diagnostic_properties


# --- LandIceSurface -------------------------------------------------------------------------


def test_land_ice_surface_state_mode():
    state, sea, land, ice = earth_state()
    add_land_ice(state)
    _give_derivatives(state)
    state["eastward_wind"].values[...] = 10.0
    for name in TURBULENT:
        state[name].values[...] = 3.0
    model = LandIceSurface(implicit_fluxes="state")
    top = np.array(state["land_ice_column_temperature"].values[-1], copy=True)
    diagnostics, new = model(state, timedelta(minutes=10))
    change = values(new["surface_temperature"])[ice] - values(state["surface_temperature"])[ice]
    assert np.all(np.abs(change) > 1e-6)
    # applied minus given: d (T_solve - T_old) with T_old the old top of the column
    change = new["land_ice_column_temperature"].values[-1] - top
    np.testing.assert_allclose(values(diagnostics[SENSIBLE_FLUX_CORRECTION])[ice],
                               D_SH * change, rtol=1e-9)
    np.testing.assert_allclose(values(diagnostics[LATENT_FLUX_CORRECTION])[ice],
                               D_LH * change, rtol=1e-9)
    assert np.all(values(diagnostics[SENSIBLE_FLUX_CORRECTION])[~ice] == 0.0)
    assert np.all(values(diagnostics[LATENT_FLUX_CORRECTION])[~ice] == 0.0)
    for name in TURBULENT + ("evaporation_rate",):
        assert name not in diagnostics        # the state's, not reported under their names


def test_land_ice_surface_implicit_fluxes_validated():
    with pytest.raises(ValueError, match="implicit_fluxes"):
        LandIceSurface(implicit_fluxes="coupled")
    # state mode takes the fluxes: it may be a fluxes="state" surface, not "model"
    Surface(LandIceSurface(implicit_fluxes="state"), "land_ice", fluxes="state")


# --- SeaIceITD ------------------------------------------------------------------------------


def _itd():
    pytest.importorskip("climt_fv")
    from . import test_sea_ice_itd_component as module
    return module


def test_sea_ice_itd_implicit_surface_flux():
    module = _itd()
    state = module._state()
    state[SENSIBLE_FLUX_DERIVATIVE] = module._h([14.0, 14.0, 14.0, 14.0], "W m^-2 K^-1")
    state[LATENT_FLUX_DERIVATIVE] = module._h([6.0, 6.0, 6.0, 6.0], "W m^-2 K^-1")
    ice = ThicknessDistributionSeaIce(implicit_surface_flux=True)
    diagnostics, new = ice(state, module.DT)
    t_ref = values(state["surface_temperature"]).reshape(4)
    t_solve = values(new["surface_temperature"]).reshape(4)
    sea = module.SEA
    assert abs(t_solve - t_ref)[0] > 1e-3      # the ice cell moved (open sea sits at T_ref)
    for name, d in ((SENSIBLE_FLUX_CORRECTION, 14.0), (LATENT_FLUX_CORRECTION, 6.0)):
        got = values(diagnostics[name]).reshape(4)
        np.testing.assert_allclose(got[sea], d * (t_solve - t_ref)[sea], rtol=1e-12)
        assert np.all(got[~sea] == 0.0)
    # the energy budget closes with the turbulent corrections given to the atmosphere
    residual = values(diagnostics[module.RESIDUAL]).reshape(4)
    assert np.all(np.abs(residual) < 1e-6)
    # and only the longwave part of D (T_ref - T_solve) is charged to the ocean
    closure = values(diagnostics["sea_ice_closure_heat_flux"]).reshape(4)
    longwave = 4.0 * module.SIGMA * t_ref ** 3 * (t_ref - t_solve)
    np.testing.assert_allclose(closure[sea], longwave[sea], rtol=1e-12)


# --- CoupledSurface -------------------------------------------------------------------------


def _earth_with_stale_corrections():
    state, sea, land, ice = earth_state()
    add_land_ice(state)
    _give_derivatives(state)
    for name in CORRECTIONS:
        _full(state, name, 99.0, "W m^-2")
    state["eastward_wind"].values[...] = 10.0
    return state, sea, land, ice


@pytest.mark.parametrize("ocean", ["codron", "data"])
def test_no_correction_from_explicit_surfaces(ocean):
    """Cells owned by an explicit surface (CodronOcean, DataOcean, BucketHydrology) get 0,
    not the stale value an earlier step left in the state; the implicit ice reports its own."""
    state, sea, land, ice = _earth_with_stale_corrections()
    ocean_surface = (Surface(slab(), "sea") if ocean == "codron"
                     else Surface(DataOcean(sst_dataset(), compute_fluxes=False), "sea"))
    surface = CoupledSurface([
        ocean_surface,
        Surface(BucketHydrology(), "land", fluxes="model"),
        Surface(LandIceSurface(implicit_fluxes="state"), "land_ice", fluxes="state"),
    ])
    state.update(surface.prime(state, recompute=True))
    out = advance(state, surface)
    for name, d in zip(CORRECTIONS, (D_SH, D_LH)):
        got = values(out[name])
        assert np.all(got[sea] == 0.0) and np.all(got[land] == 0.0), name
        assert np.all(np.isfinite(got[ice])) and np.all(got[ice] != 99.0), name
        assert np.all(got[ice] != 0.0), name


def test_stacked_only_top_reports():
    """Ice over an ocean on the same cells: the ocean under it reports no correction and does
    not zero the ice's."""
    module = _itd()
    state = module._stack_state()
    state[SENSIBLE_FLUX_DERIVATIVE] = module._h([14.0] * 4, "W m^-2 K^-1")
    state[LATENT_FLUX_DERIVATIVE] = module._h([6.0] * 4, "W m^-2 K^-1")
    for name in CORRECTIONS:
        state[name] = module._h([99.0] * 4, "W m^-2")
    ice = ThicknessDistributionSeaIce(implicit_surface_flux=True)
    surface = CoupledSurface([
        Surface(module._slab(), "sea", interval=module.HOUR, name="ocean"),
        Surface(ice, "sea", over="ocean", fluxes="state"),
        Surface(BucketHydrology(), "land", fluxes="model"),
        Surface(LandIceSurface(), "land_ice"),
    ])
    state.update(surface.prime(state, recompute=True))
    old = values(state["surface_temperature"]).reshape(4).copy()
    out = advance(state, surface)
    sea = module.SEA
    t_new = values(out["surface_temperature"]).reshape(4)
    got = values(out[SENSIBLE_FLUX_CORRECTION]).reshape(4)
    np.testing.assert_allclose(got[sea], 14.0 * (t_new - old)[sea], rtol=1e-9)
    assert np.all(got[~sea] == 0.0)


def test_second_best_state_mode_with_explicit_flux_refused():
    with pytest.raises(ValueError, match="implicit_surface_flux"):
        SecondBEST(surface_fluxes="state", implicit_surface_flux=False)


def test_second_best_correction_is_before_freeze_adjustment():
    """Cold wet soil freezes after the diffusion solve (latent heat pulls the top node to
    Tf). The correction is d (T_diff - T0), with T_diff the solve's top temperature, found
    here by the same kernel on a soil that cannot freeze; it differs from d (T_new - T0)."""
    from climt._components.second_best.kernels import _best_subsurface_step
    component = SecondBEST(surface_fluxes="state")
    state = _second_best_state(component)
    tf = sympl.get_constant("freezing_temperature_of_liquid_phase", "degK")
    state["surface_temperature"].values[...] = 270.0
    state["soil_temperature"].values[...] = 270.0
    state["soil_liquid_water_content"].values[...] = 0.2
    state["soil_ice_content"].values[...] = 0.0
    dt = 1800.0
    diagnostics, new = component(state, timedelta(seconds=dt))
    sensible = diagnostics[SENSIBLE_FLUX_CORRECTION].values[0, 0]
    latent = diagnostics[LATENT_FLUX_CORRECTION].values[0, 0]
    t_new = new["surface_temperature"].values[0, 0]
    assert t_new == pytest.approx(tf)             # the freeze adjustment held it at Tf

    def column(name):
        return np.asarray(state[name].values, dtype=float).reshape(
            state[name].shape[0], -1)[:, 0]
    kappa = diagnostics["thermal_conductivity_of_soil"].values[0, 0]
    cv = (diagnostics["density_of_soil"].values[0, 0]
          * state["heat_capacity_of_soil"].values.reshape(-1)[0])
    z = column("height_on_soil_interface_levels")
    dz = abs(z[1] - z[0])
    net = (300.0 + 350.0 - 400.0 - 20.0 - 40.0)
    lf = sympl.get_constant("latent_heat_of_fusion", "J kg^-1")
    rho_w = sympl.get_constant("density_of_liquid_water", "kg m^-3")
    zeros = np.zeros_like(column("soil_temperature"))
    t_diff, _, _, applied = _best_subsurface_step(
        column("soil_temperature"), zeros, zeros, net, dt, dz, kappa, cv, tf, lf, rho_w,
        D_SH + D_LH, 270.0)
    t_diff_top = t_diff[-1]
    assert abs(t_diff_top - tf) > 1e-2
    np.testing.assert_allclose(sensible, D_SH * (t_diff_top - 270.0), rtol=1e-9)
    np.testing.assert_allclose(latent, D_LH * (t_diff_top - 270.0), rtol=1e-9)
    assert abs(sensible - D_SH * (t_new - 270.0)) > 1e-3
    # top-node energy: applied - conducted = cv dz dT / dt, with the applied flux net - corrections
    np.testing.assert_allclose(applied, net - sensible - latent, rtol=1e-9)
