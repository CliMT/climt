import numpy as np
import pytest
from pytest import approx

from climt._components.sea_ice_itd.bins import sinh_bins
from climt._components.sea_ice_itd.ocean_coupling import (
    Frazil, basal_heat_flux, form_frazil)
from climt._components.sea_ice_itd.params import SeaIceParameters

P = SeaIceParameters()
TF = P.freezing_temperature


def _flux(t1, tx, params=P, interval=3600.0):
    return basal_heat_flux(np.array([t1]), np.array([tx]), np.array([0.0]),
                           params, interval)


RHO_C = P.sea_water_density * P.sea_water_heat_capacity


def _basal(excess, u_star, params=P):
    """c_h rho_w c_w u* (T1 - T_f), from the parameters."""
    return params.ice_ocean_heat_transfer * RHO_C * u_star * excess


def test_basal_flux_formula():
    # 115.24 W m-2 with the registry's rho_w = 1026, c_w = 3991.87 (115.30 with 3994).
    u_star = np.sqrt(0.1 / P.sea_water_density)
    assert _flux(TF + 0.5, 0.1)[0] == approx(_basal(0.5, u_star), rel=1e-12)
    assert _flux(TF + 0.5, 0.1)[0] == approx(115.24, rel=1e-4)


def test_basal_flux_floor_and_freezing():
    floor = _basal(0.5, P.minimum_friction_velocity)
    assert _flux(TF + 0.5, 0.0)[0] == approx(floor, rel=1e-12)
    assert _flux(TF, 0.1)[0] == 0.0
    assert _flux(TF - 1.0, 0.1)[0] == 0.0


def test_basal_flux_cap():
    p = SeaIceParameters(mixed_layer_depth=0.01)
    assert _flux(TF + 0.5, 0.1, p)[0] == approx(RHO_C * 0.01 * 0.5 / 3600, rel=1e-12)


def test_basal_cap_over_ocean_window():
    p = SeaIceParameters(mixed_layer_depth=0.01)
    total = sum(_flux(TF + 0.5, 1.0, p, 86400.0)[0] * 3600 for _ in range(24))
    budget = RHO_C * 0.01 * 0.5
    assert total == approx(budget, rel=1e-12)
    assert total <= budget * (1 + 1e-12)


def _ice(A=0.3):
    bins = sinh_bins()
    area = np.zeros((1, bins.n))
    volume = np.zeros((1, bins.n))
    area[0, 10] = 1.0 - A
    volume[0, 10] = (1.0 - A) * bins.centres[10]
    return bins, np.array([A]), area, volume


def test_frazil_energy_exact():
    bins, A, area, volume = _ice()
    f = form_frazil(A, area, volume, np.array([TF - 0.1]),
                    np.array([TF - 0.05]), bins, P)
    rho_w, c_w = P.sea_water_density, P.sea_water_heat_capacity
    assert f.heat[0] == approx(rho_w * c_w * (50 * 0.1 + 150 * 0.05))
    assert (P.ice_density * P.latent_heat_of_fusion
            * (f.volume.sum() - volume.sum())) == approx(f.heat[0], rel=1e-13)
    assert f.t1[0] == TF and f.t2[0] == TF


def test_frazil_new_area_at_h_new():
    bins = sinh_bins()
    area = np.zeros((1, bins.n))
    volume = np.zeros((1, bins.n))
    f = form_frazil(np.array([1.0]), area, volume, np.array([TF - 0.1]),
                    np.array([TF + 1.0]), bins, P)
    assert bins.edges[6] <= 0.10 < bins.edges[7]
    # rho_w c_w H1 (T_f - T1) / (rho_i L_f h_new): 0.66974 with the registry's constants
    # (0.66898 with 917 kg m-3, 3.34e5 J kg-1 and c_w = 3994).
    new_area = RHO_C * P.mixed_layer_depth * 0.1 / (
        P.ice_density * P.latent_heat_of_fusion * P.frazil_thickness)
    assert f.area[0, 6] == approx(new_area, rel=1e-12)
    assert f.area[0, 6] == approx(0.66974, rel=1e-4)
    assert f.volume[0, 6] == approx(f.area[0, 6] * 0.10, rel=1e-12)
    assert f.open_water[0] == approx(1.0 - new_area, rel=1e-12)
    assert f.area.sum() - f.area[0, 6] == 0.0
    assert f.t2[0] == TF + 1.0


def test_frazil_open_water_used_up():
    bins, A, area, volume = _ice(A=0.01)
    # a vanished bin below the real ice is not "non-empty"
    area[0, 3] = 1e-6
    area[0, 10] -= 1e-6
    f = form_frazil(A, area, volume, np.array([TF - 0.1]),
                    np.array([TF + 1.0]), bins, P)
    assert f.open_water[0] == approx(0.0, abs=1e-15)
    assert f.area[0, 6] == approx(0.01, rel=1e-12)
    assert f.volume[0, 6] == approx(0.001, rel=1e-12)
    assert f.volume[0, 10] > volume[0, 10]
    assert f.volume[0, 3] == 0.0
    assert f.open_water[0] + f.area.sum() == approx(1.0, abs=1e-12)


def test_no_frazil_above_freezing():
    bins, A, area, volume = _ice()
    a0, v0 = area.copy(), volume.copy()
    t1, t2 = np.array([TF + 0.2]), np.array([TF])
    f = form_frazil(A, area, volume, t1, t2, bins, P)
    assert isinstance(f, Frazil)
    np.testing.assert_array_equal(f.area, a0)
    np.testing.assert_array_equal(f.volume, v0)
    np.testing.assert_array_equal(f.open_water, A)
    np.testing.assert_array_equal(f.t1, t1)
    np.testing.assert_array_equal(f.t2, t2)
    assert f.heat[0] == 0.0
    np.testing.assert_array_equal(area, a0)
