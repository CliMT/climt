"""Implicit skin of the snow/ice columns (LandIce, SeaIce): ``implicit_surface_flux=True``.

The turbulent fluxes given are taken at the old top temperature T0 and applied as
``F - beta (T_top_new - T0)``. The column must then be exactly the one the explicit
model gives when handed that applied flux, so nothing is lost between surface and
atmosphere, also while melting (flux taken at T_melt).
"""
from datetime import timedelta

import numpy as np
import pytest
import sympl
from sympl import get_constant

from climt import LandIce, SeaIce, get_default_state, get_grid

D_SH = "surface_upward_sensible_heat_flux_derivative"
D_LH = "surface_upward_latent_heat_flux_derivative"
SH = "surface_upward_sensible_heat_flux"
DT = timedelta(minutes=10)


@pytest.fixture(autouse=True)
def dataarray_backend():
    """Other test files leave sympl's backend on unyt."""
    saved = sympl.get_backend()
    sympl.set_backend(sympl.DataArrayBackend())
    yield
    sympl.set_backend(saved)


def _state(kind, implicit, top, thickness=2.0):
    model = (LandIce if kind == "land_ice" else SeaIce)(implicit_surface_flux=implicit)
    state = get_default_state([model], grid_state=get_grid(nx=1, ny=1, nz=10))
    state["area_type"].values[:] = kind
    state["land_ice_thickness" if kind == "land_ice" else "sea_ice_thickness"].values[:] = thickness
    state["surface_snow_thickness"].values[:] = 0.0
    temperature = state["snow_and_ice_temperature"]
    temperature.values[:] = 255.0
    temperature.values[-1] = top
    if kind == "land_ice":
        state["soil_surface_temperature"].values[:] = 255.0
    state["downwelling_longwave_flux_in_air"].values[:] = 200.0
    state["upwelling_longwave_flux_in_air"].values[:] = 200.0
    return model, state


def _thickness_name(kind):
    return "land_ice_thickness" if kind == "land_ice" else "sea_ice_thickness"


@pytest.mark.parametrize("kind", ["land_ice", "sea_ice"])
def test_zero_derivative_is_the_explicit_model_bit_for_bit(kind):
    explicit, state = _state(kind, False, 258.0)
    implicit, state_i = _state(kind, True, 258.0)
    for s in (state, state_i):
        s[SH].values[:] = -150.0
    for name in (D_SH, D_LH):
        state_i[name] = state_i[SH].copy()
        state_i[name].values[:] = 0.0
        state_i[name].attrs["units"] = "W m^-2 K^-1"
    _, a = explicit(state, DT)
    _, b = implicit(state_i, DT)
    np.testing.assert_array_equal(a["snow_and_ice_temperature"].values,
                                  b["snow_and_ice_temperature"].values)


@pytest.mark.parametrize("kind", ["land_ice", "sea_ice"])
@pytest.mark.parametrize("top, flux, expect_melt", [(258.0, -150.0, False),
                                                    (273.15, -2000.0, True)])
def test_applied_flux_reproduces_the_column(kind, top, flux, expect_melt):
    """SH = flux at T0 (negative: warm air heats the ice), d_sh + d_lh = 60 W m^-2 K^-1."""
    d_sh, d_lh = 25.0, 35.0
    beta = d_sh + d_lh
    implicit, state = _state(kind, True, top)
    state[SH].values[:] = flux
    for name, value in ((D_SH, d_sh), (D_LH, d_lh)):
        state[name] = state[SH].copy()
        state[name].values[:] = value
        state[name].attrs["units"] = "W m^-2 K^-1"
    _, new = implicit(state, DT)
    t0 = top
    t1 = float(new["snow_and_ice_temperature"].values[-1].ravel()[0])
    melting = t0 >= get_constant("freezing_temperature_of_liquid_phase", "degK") - 1e-5
    assert melting == expect_melt
    if expect_melt:
        melted = float(new[_thickness_name(kind)].values.ravel()[0])
        assert melted < 2.0          # it did melt, so the melt flux is exercised
    applied = flux + beta * (t1 - t0)       # upward sensible flux at the new top (T_melt if melting)

    explicit, replay = _state(kind, False, top)
    replay[SH].values[:] = applied
    _, again = explicit(replay, DT)
    np.testing.assert_allclose(again["snow_and_ice_temperature"].values,
                               new["snow_and_ice_temperature"].values, rtol=0, atol=1e-8)
    np.testing.assert_allclose(again[_thickness_name(kind)].values,
                               new[_thickness_name(kind)].values, rtol=0, atol=1e-12)
