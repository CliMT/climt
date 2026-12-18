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


def test_basal_flux_formula():
    assert _flux(TF + 0.5, 0.1)[0] == approx(115.30, rel=1e-4)


def test_basal_flux_floor_and_freezing():
    assert _flux(TF + 0.5, 0.0)[0] == approx(5.84, rel=1e-3)
    assert _flux(TF, 0.1)[0] == 0.0
    assert _flux(TF - 1.0, 0.1)[0] == 0.0


def test_basal_flux_cap():
    p = SeaIceParameters(mixed_layer_depth=0.01)
    assert _flux(TF + 0.5, 0.1, p)[0] == approx(
        1026 * 3994 * 0.01 * 0.5 / 3600, rel=1e-12)
    assert _flux(TF + 0.5, 0.1, p)[0] == approx(5.692, rel=1e-3)


def test_basal_cap_over_ocean_window():
    p = SeaIceParameters(mixed_layer_depth=0.01)
    total = sum(_flux(TF + 0.5, 1.0, p, 86400.0)[0] * 3600 for _ in range(24))
    budget = 1026 * 3994 * 0.01 * 0.5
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
    assert f.area[0, 6] == approx(0.66898, rel=1e-4)
    assert f.volume[0, 6] == approx(f.area[0, 6] * 0.10, rel=1e-12)
    assert f.open_water[0] == approx(0.33102, rel=1e-4)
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
