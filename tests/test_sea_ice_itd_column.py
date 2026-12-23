import numpy as np
import pytest

pytest.importorskip("climt_fv")

from climt._components.sea_ice_itd.bins import sinh_bins
from climt._components.sea_ice_itd.column import (
    ColumnForcing, IceState, step_columns)
from climt._components.sea_ice_itd.params import SeaIceParameters
from climt._components.sea_ice_itd.surface_coupling import net_downward_fluxes

P = SeaIceParameters()
B = sinh_bins()
N = B.n
TF = P.freezing_temperature
RHO_LF = P.liquid_water_density * P.latent_heat_of_fusion


def _forcing(ncol, **kw):
    base = dict(sw_down=200.0, sw_up=60.0, lw_down=250.0, lw_up=300.0, sensible=5.0,
                latent=5.0, surface_temperature=265.0, sea_surface_temperature=TF,
                air_temperature=263.0, air_pressure=1e5, surface_pressure=1.01e5,
                wind_speed=5.0, snowfall_liquid=0.0, snowfall_frozen=0.0, tau_x=0.05,
                tau_y=0.0, flux_derivative=15.0)
    base.update(kw)
    return ColumnForcing(**{k: np.broadcast_to(np.asarray(v, float), (ncol,)).copy()
                            for k, v in base.items()})


def _state(open_water, area, volume, snow):
    return IceState(np.asarray(open_water, float), np.asarray(area, float),
                    np.asarray(volume, float), np.asarray(snow, float),
                    np.full(np.shape(area), TF))


def _one_bin(ncol, h, frac=1.0, snow=0.0):
    k = int(np.searchsorted(B.edges, h, side="right") - 1)
    a = np.zeros((ncol, N))
    a[:, k] = frac
    return _state(np.full(ncol, 1.0 - frac), a, a * h, np.full(ncol, snow * frac))


def _energy(ice):
    return -P.latent_heat_of_fusion * (P.ice_density * ice.volume.sum(1)
                                       + P.snow_density * ice.snow_volume)


def _residual_check(ice, f, new, out, dt):
    fbar = net_downward_fluxes(f.sw_down, f.sw_up, f.lw_down, f.lw_up, f.sensible, f.latent)[0]
    expect = fbar - RHO_LF * f.snowfall_frozen - (_energy(new) - _energy(ice)) / dt - out.heat_to_ocean
    np.testing.assert_allclose(out.energy_residual, expect, atol=1e-9)


def test_energy_closes_every_step():
    rng = np.random.default_rng(0)
    ncol, dt = 200, 600.0
    a = rng.uniform(0, 1, (ncol, N)) * (rng.uniform(size=(ncol, N)) < 0.3)
    total = rng.uniform(0, 1, ncol)
    a = a / np.maximum(a.sum(1, keepdims=True), 1e-30) * total[:, None]
    ow = 1.0 - a.sum(1)
    h = B.centres[None, :] * rng.uniform(0.8, 1.2, (ncol, N))
    ice = _state(ow, a, a * h, rng.uniform(0, 0.2, ncol) * (1 - ow))
    t_ref = rng.uniform(250, 273, ncol)
    for _ in range(50):
        f = _forcing(ncol, sw_down=rng.uniform(0, 400, ncol), lw_down=rng.uniform(150, 320, ncol),
                     surface_temperature=t_ref,
                     sea_surface_temperature=TF + rng.uniform(0, 2, ncol),
                     snowfall_liquid=rng.uniform(0, 1e-7, ncol) * (rng.uniform(size=ncol) < 0.5),
                     snowfall_frozen=rng.uniform(0, 1e-7, ncol) * (rng.uniform(size=ncol) < 0.5),
                     tau_x=rng.uniform(0, 0.3, ncol), flux_derivative=rng.uniform(5, 25, ncol))
        new, out = step_columns(ice, f, B, P, dt, 3600.0)
        assert np.abs(out.energy_residual).max() <= 1e-6
        _residual_check(ice, f, new, out, dt)
        np.testing.assert_allclose(new.open_water + new.area.sum(1), 1.0, atol=1e-12)
        assert all(np.isfinite(x).all() for x in out)
        ice, t_ref = new, out.surface_temperature


def test_ice_free_columns_match_open_ocean():
    ncol = 4
    ice = _state(np.ones(ncol), np.zeros((ncol, N)), np.zeros((ncol, N)), np.zeros(ncol))
    f = _forcing(ncol, sea_surface_temperature=np.array([272.0, 275.0, 280.0, 290.0]))
    fbar = net_downward_fluxes(f.sw_down, f.sw_up, f.lw_down, f.lw_up, f.sensible, f.latent)[0]
    new, out = step_columns(ice, f, B, P, 600.0, 3600.0)
    np.testing.assert_allclose(out.heat_to_ocean, fbar, atol=1e-9)
    # with T_ref = T1 as well
    f = f._replace(surface_temperature=f.sea_surface_temperature)
    new, out = step_columns(ice, f, B, P, 600.0, 3600.0)
    np.testing.assert_allclose(out.heat_to_ocean, fbar, atol=1e-9)
    np.testing.assert_array_equal(out.surface_temperature, f.sea_surface_temperature)
    assert (out.albedo_visible == 0.07).all() and (out.albedo_near_infrared == 0.07).all()
    s = 1e-7
    new, out = step_columns(ice, f._replace(snowfall_frozen=np.full(ncol, s)), B, P, 600.0, 3600.0)
    np.testing.assert_allclose(out.heat_to_ocean, fbar - RHO_LF * s, atol=1e-9)
    assert (new.area == 0).all() and (new.snow_volume == 0).all()


def test_closure_telescopes():
    # sum of closures = D (T_ref0 - T̄_last): spin up first so T_ref0 is the model's own
    ice = _one_bin(1, 1.0, frac=0.7)
    t_ref = np.array([265.0])
    for i in range(200):
        if i == 100:
            closures = []
        f = _forcing(1, surface_temperature=t_ref, sea_surface_temperature=TF + 0.2)
        ice, out = step_columns(ice, f, B, P, 3600.0, 3600.0)
        if i >= 100:
            closures.append(out.closure_heat[0])
        t_ref = out.surface_temperature
    assert abs(np.mean(closures)) < 0.01


def test_cold_column_grows_ice():
    ice = _one_bin(3, 1.0, snow=0.02)
    t_ref = np.full(3, 255.0)
    v0, s0 = ice.volume.sum(1), ice.snow_volume
    for _ in range(48):
        f = _forcing(3, sw_down=0.0, sw_up=0.0, lw_down=150.0, lw_up=250.0,
                     surface_temperature=t_ref, snowfall_liquid=2e-8, snowfall_frozen=1e-8)
        ice, out = step_columns(ice, f, B, P, 3600.0, 3600.0)
        assert np.abs(out.energy_residual).max() <= 1e-6
        t_ref = out.surface_temperature
    assert (ice.volume.sum(1) > v0).all() and (ice.snow_volume > s0).all()


def test_mechanics_opens_water_without_changing_volume():
    ice = _one_bin(2, 2.0)
    assert (ice.open_water == 0).all()
    for _ in range(24):
        # T_ref chosen so the bin's surface balance is zero: no net heat
        f = _forcing(2, sw_down=0.0, sw_up=0.0, lw_down=300.0, lw_up=300.0, sensible=0.0,
                     latent=0.0, surface_temperature=TF, sea_surface_temperature=TF,
                     tau_x=0.0)
        new, out = step_columns(ice, f, B, P, 3600.0, 3600.0)
        # Thermodynamic change: basal growth minus surface melt, minus bins the
        # thermodynamics melted whole (spread below minimum_area), whose latent heat
        # came from the ocean (heat_to_ocean; open water and basal flux are zero here).
        rli = P.ice_density * P.latent_heat_of_fusion
        thermo = (out.basal_heat - out.surface_melt_heat + out.heat_to_ocean
                  + out.closure_heat) * 3600.0 / rli
        np.testing.assert_allclose(new.volume.sum(1), ice.volume.sum(1) + thermo, rtol=1e-13)
        ice = new
    assert (ice.open_water > 0).all()


def test_degenerate_states_stay_finite():
    ncol = 6
    a = np.zeros((ncol, N))
    v = np.zeros((ncol, N))
    ow = np.ones(ncol)
    snow = np.zeros(ncol)
    a[0, 0] = 1e-14; v[0, 0] = 1e-17; ow[0] = 1 - 1e-14          # tiny area
    a[1, 3] = 0.5; v[1, 3] = 1e-9; ow[1] = 0.5                      # melts out (vanished bin)
    v[2, 4] = 0.05                                                  # volume on zero area
    a[3, :] = 1.0 / N; v[3, :] = B.centres / N; ow[3] = 0.0; snow[3] = 0.5   # full cover, deep snow
    a[4, N - 1] = 1.0; v[4, N - 1] = 30.0; ow[4] = 0.0              # very thick
    a[5, 2] = 0.3; v[5, 2] = 0.03; ow[5] = 0.7; snow[5] = 0.01      # snow, will melt out
    ice = _state(ow, a, v, snow)
    f = _forcing(ncol, sw_down=400.0, sw_up=20.0, lw_down=330.0, surface_temperature=273.0,
                 sea_surface_temperature=TF + 2.0, tau_x=0.3, snowfall_frozen=1e-8)
    for _ in range(5):
        new, out = step_columns(ice, f, B, P, 3600.0, 3600.0)
        for x in list(out) + list(new):
            assert np.isfinite(x).all()
        assert np.abs(out.energy_residual).max() <= 1e-6
        _residual_check(ice, f, new, out, 3600.0)
        np.testing.assert_allclose(new.open_water + new.area.sum(1), 1.0, atol=1e-12)
        ice = new
    assert ice.area[1].sum() == 0 and ice.area[2].sum() == 0


def test_mechanical_growth_rate_removes_volume_and_counts_its_heat():
    # Literal (TW17) mechanics: a thinning rate removes volume without its latent heat. Thin
    # ice is thinned to nothing within the step (the loss is capped at the bin's volume), thick
    # ice loses a * rate * dt. The removed volume's latent heat is reported and closes G1.
    ncol, dt = 3, 86400.0
    ice = _one_bin(ncol, 2.0, frac=0.9, snow=0.1)
    a = ice.area.copy()
    v = ice.volume.copy()
    a[1] = 0.0; v[1] = 0.0
    a[1, 1] = 0.9; v[1, 1] = 0.9 * 0.005                 # 5 mm: thinned out in a day
    ice = ice._replace(area=a, volume=v)
    f = _forcing(ncol, sw_down=0.0, sw_up=0.0, lw_down=200.0, lw_up=250.0)
    rate = np.full((ncol, N), -1e-7)
    rate[1] = -1e-5                                      # 0.86 m per day
    rate[2] = 0.0
    plain, plain_out = step_columns(ice, f, B, P, dt, 3600.0)
    new, out = step_columns(ice, f, B, P, dt, 3600.0, mechanical_growth_rate=rate)
    rli = P.ice_density * P.latent_heat_of_fusion
    removed = plain.volume.sum(1) - new.volume.sum(1)
    np.testing.assert_allclose(removed[0], 0.9 * 1e-7 * dt, rtol=1e-9)
    assert new.volume[1].sum() == 0.0 and new.area[1].sum() == 0.0   # capped: all of it
    np.testing.assert_allclose(removed[1], plain.volume[1].sum(), rtol=1e-12)
    np.testing.assert_allclose(new.volume[2], plain.volume[2], rtol=1e-12, atol=1e-15)
    np.testing.assert_allclose(out.mechanical_volume_loss_heat, rli * removed / dt, rtol=1e-9,
                               atol=1e-9)
    np.testing.assert_array_equal(plain_out.mechanical_volume_loss_heat, 0.0)
    # Not charged to the ocean (column 1's snow, left without ice, melts with ocean heat).
    np.testing.assert_array_equal(out.heat_to_ocean[[0, 2]], plain_out.heat_to_ocean[[0, 2]])
    assert np.abs(out.energy_residual).max() <= 1e-6
    fbar = net_downward_fluxes(f.sw_down, f.sw_up, f.lw_down, f.lw_up, f.sensible, f.latent)[0]
    expect = (fbar - RHO_LF * f.snowfall_frozen + out.mechanical_volume_loss_heat
              - (_energy(new) - _energy(ice)) / dt - out.heat_to_ocean)
    np.testing.assert_allclose(out.energy_residual, expect, atol=1e-9)
    with pytest.raises(ValueError, match="mechanical_growth_rate"):
        step_columns(ice, f, B, P, dt, 3600.0, mechanical_growth_rate=-rate + 1e-9)
