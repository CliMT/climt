"""Implicit surfaces take the boundary layer's flux from the state and report the correction.

The correction is applied minus given, upward positive, for the sensible and latent flux
separately: ``derivative * (T_solve - T_old)``, with T_solve the top temperature the flux was
solved at (before any phase adjustment). ``CoupledSurface`` adds it to the given flux
(``fluxes="implicit"``), so the air gets what the surface applied.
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


def test_stacked_only_top_reports():
    """Ice over an ocean on the same cells, ``fluxes="implicit"``: the ocean under it reports no
    correction and does not zero the ice's, and the flux returned is the given flux plus the
    correction, with the interface closed (a stale correction in the state is ignored)."""
    from .test_air_response_surfaces import _linearised
    module = _itd()
    state = module._stack_state()
    for name in CORRECTIONS:
        state[name] = module._h([99.0] * 4, "W m^-2")
    ice = ThicknessDistributionSeaIce(implicit_surface_flux=True)
    surface = CoupledSurface([
        Surface(module._slab(), "sea", interval=module.HOUR, name="ocean"),
        Surface(ice, "sea", over="ocean", fluxes="implicit"),
        Surface(BucketHydrology(), "land", fluxes="model"),
        Surface(LandIceSurface(), "land_ice"),
    ])
    state.update(surface.prime(state, recompute=True))
    old = values(state["surface_temperature"]).reshape(4).copy()
    before = copy.deepcopy(state)
    out = advance(state, surface)
    sea = module.SEA
    t_new = values(out["surface_temperature"]).reshape(4)
    assert abs((t_new - old)[sea]).max() > 1e-3          # the ice skin moved
    given, d_sensible, d_latent = _linearised(before, None, old.reshape(values(
        before["surface_temperature"]).shape), 0.0)
    for name, correction, key, slope in ((SH, SENSIBLE_FLUX_CORRECTION, "sensible_heat_flux",
                                          d_sensible),
                                         (LH, LATENT_FLUX_CORRECTION, "latent_heat_flux",
                                          d_latent)):
        got = values(out[correction]).reshape(4)
        np.testing.assert_allclose(got[sea], (slope.reshape(4) * (t_new - old))[sea], rtol=1e-9)
        assert np.all(got[~sea] == 0.0)
        np.testing.assert_allclose(values(out[name]).reshape(4)[sea],
                                   (given[key].reshape(4) + got)[sea], rtol=1e-9)
    # the ocean steps once an hour: after its window closes (6 steps of 10 min) every surface
    # has stepped and the interface residual is defined
    for _ in range(5):
        advance(state, surface)
    assert surface.interface_residual is not None
    assert abs(surface.interface_residual) < 1e-6


def test_given_flux_surfaces_are_refused_unless_implicit():
    """A surface that reports the two corrections (``implicit_surface_flux=True``) is accepted
    only as ``fluxes="implicit"``: in ``"bulk"`` and ``"state"`` nothing reads the correction, so
    the ice would apply a different flux from the one the air was given."""
    models = [SeaIce(implicit_surface_flux=True), LandIce(implicit_surface_flux=True)]
    try:
        import climt_fv  # noqa: F401
        models.append(ThicknessDistributionSeaIce(implicit_surface_flux=True))
    except ImportError:
        pass
    for model in models:
        for fluxes in ("bulk", "state"):
            with pytest.raises(ValueError, match="implicit"):
                Surface(model, "sea_ice", fluxes=fluxes)
        Surface(model, "sea_ice", fluxes="implicit")
