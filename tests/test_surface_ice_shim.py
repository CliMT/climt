import warnings
from datetime import timedelta

import numpy as np
import pytest
from sympl import get_constant

from climt import IceSheet, LandIce, SeaIce, get_default_state, get_grid


def test_icesheet_warns_and_dispatches():
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        ice = IceSheet()
        assert any(issubclass(x.category, DeprecationWarning) for x in w)
    state = get_default_state([ice], grid_state=get_grid(nx=2, ny=1, nz=10))
    # get_default_state returns arrays shaped (lat, lon) = (1, 2) here, not
    # a flat length-2 array, so columns are indexed as [0, 0] / [0, 1].
    state["area_type"].values[0, 0] = "sea_ice"
    state["area_type"].values[0, 1] = "land_ice"
    state["sea_ice_thickness"].values[0, 0] = 1.0
    state["land_ice_thickness"].values[0, 1] = 2.0
    diag, new = ice(state, timedelta(seconds=600))
    assert not np.any(np.isnan(new["snow_and_ice_temperature"].values))


NEAR_INFRARED = ("surface_albedo_for_direct_near_infrared",
                 "surface_albedo_for_diffuse_near_infrared")


@pytest.mark.parametrize("snow, melting", [(0.5, False), (0.0, False), (0.0, True)],
                         ids=["snow", "bare", "melting"])
@pytest.mark.parametrize("make, area_type, thickness, bare_ice", [
    (SeaIce, "sea_ice", "sea_ice_thickness", 0.5),
    (LandIce, "land_ice", "land_ice_thickness", 0.6),
    (IceSheet, "sea_ice", "sea_ice_thickness", 0.5),
    (IceSheet, "land_ice", "land_ice_thickness", 0.6),
], ids=["SeaIce", "LandIce", "IceSheet-sea", "IceSheet-land"])
def test_near_infrared_albedo_follows_the_surface(make, area_type, thickness, bare_ice,
                                                  snow, melting):
    """Radiation with a near-infrared band must see the ice, not the default albedo."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        ice = make()
    state = get_default_state([ice], grid_state=get_grid(nx=2, ny=1, nz=10))
    state["area_type"].values[:] = area_type
    state[thickness].values[:] = 1.0
    state["surface_snow_thickness"].values[:] = snow
    if melting:
        state["snow_and_ice_temperature"].values[:] = get_constant(
            "freezing_temperature_of_liquid_phase", "degK")
        state["downwelling_shortwave_flux_in_air"].values[:] = 2000.0
    diagnostics, _ = ice(state, timedelta(seconds=600))
    expected = 0.2 if melting else (0.8 if snow else bare_ice)
    for name in ("surface_albedo_for_direct_shortwave",
                 "surface_albedo_for_diffuse_shortwave") + NEAR_INFRARED:
        np.testing.assert_array_equal(diagnostics[name].values, expected, err_msg=name)
