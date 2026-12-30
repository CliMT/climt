"""GrundnerCloudCover: the equation of Grundner et al. (2024, JAMES), Eqs. 6, 10, 11."""
import numpy as np
import pytest

from climt import GrundnerCloudCover, get_default_state, get_grid
from climt._components.grundner_cloud_cover import (
    DYAMOND_COEFFICIENTS as C,
    grundner_cloud_cover,
    grundner_relative_humidity,
    grundner_terms,
    height_of_mid_levels,
    vertical_derivative,
)


def test_eq11_constants_match_the_paper():
    """The paper quotes c1 = RHm - a2/a4 = 0.317 and c2 = a5/(2 a4) = 1.623e-4 K^-2."""
    np.testing.assert_allclose(C['rh_mean'] - C['a2'] / C['a4'], 0.317, atol=5e-4)
    np.testing.assert_allclose(C['a5'] / (2 * C['a4']), 1.623e-4, rtol=1e-3)


def test_i1_is_a1_at_the_training_means():
    I1, _, _ = grundner_terms(C['rh_mean'], C['t_mean'], 0.0, 0.0, 0.0)
    np.testing.assert_allclose(I1, C['a1'], rtol=1e-14)


def test_i1_by_hand():
    rh, T = 0.9, 280.0
    drh, dT = rh - C['rh_mean'], T - C['t_mean']
    expected = (C['a1'] + C['a2'] * drh + C['a3'] * dT + C['a4'] / 2 * drh ** 2
                + C['a5'] / 2 * dT ** 2 * drh)
    I1, _, _ = grundner_terms(rh, T, 0.0, 0.0, 0.0)
    np.testing.assert_allclose(I1, expected, rtol=1e-14)


def test_i2_peaks_at_minus_a7_with_the_value_the_paper_gives():
    """Sec. 6.2: I2 has a local maximum of about 0.8 at dRH/dz = -a7 = -2 /km.
    In SI units this is 0.5 (a6 a7)^3, a check that a6 is in m and a7 in 1/m."""
    gradients = np.linspace(-4e-3, 0.0, 4001)
    _, I2, _ = grundner_terms(C['rh_mean'], C['t_mean'], gradients, 0.0, 0.0)
    np.testing.assert_allclose(gradients[np.argmax(I2)], -C['a7'], atol=2e-6)
    np.testing.assert_allclose(I2.max(), 0.5 * (C['a6'] * C['a7']) ** 3, rtol=1e-6)
    np.testing.assert_allclose(I2.max(), 0.80, atol=0.01)


def test_i3_by_hand_with_mg_per_kg_thresholds():
    """a8 = 1.1573 mg/kg and a9 = 0.3073 mg/kg: 1 mg/kg of each gives
    I3 = -1 / (1/1.1573 + 1/0.3073 + 1.06)."""
    _, _, I3 = grundner_terms(C['rh_mean'], C['t_mean'], 0.0, 1e-6, 1e-6)
    np.testing.assert_allclose(I3, -1.0 / (1 / 1.1573 + 1 / 0.3073 + 1.06), rtol=1e-12)


def test_no_condensate_means_no_cloud():
    """PC2, enforced by Eq. 6 even where f > 0 (moist, with a large I2)."""
    cover = grundner_cloud_cover(np.array([1.2]), np.array([250.0]), np.array([-2e-3]),
                                 np.array([0.0]), np.array([0.0]))
    assert cover[0] == 0.0


def test_cover_is_a_fraction_and_is_monotone_in_rh_and_condensate():
    rh = np.linspace(0.0, 1.3, 131)[:, None, None]
    T = np.linspace(200.0, 310.0, 23)[None, :, None]
    q = np.array([1e-7, 1e-6, 1e-5, 1e-4])[None, None, :]
    cover = grundner_cloud_cover(rh, T, 0.0, q, q)
    assert cover.min() >= 0.0 and cover.max() <= 1.0
    assert np.all(np.diff(cover, axis=0) >= -1e-14)   # PC3 (holds through Eq. 11)
    assert np.all(np.diff(cover, axis=2) >= -1e-14)   # PC4, PC5
    assert cover.max() == 1.0 and cover.min() == 0.0


def test_eq11_stops_cover_rising_as_rh_falls():
    """Without Eq. 11, I1 is a parabola in RH with its minimum at c1 (T = Tm);
    below c1 it would rise again as RH falls. With it, I1 is flat there."""
    rh = np.array([0.0, 0.1, 0.2, 0.3])
    I1, _, _ = grundner_terms(rh, C['t_mean'], 0.0, 0.0, 0.0)
    np.testing.assert_allclose(I1, I1[0], rtol=1e-14)


def test_relative_humidity_is_eq1():
    """Eq. 1 is e/e_s(liquid) with e = p q / 0.622 and e_s from the Bolton form
    611.2 exp(17.67 (T - 273.15) / (T - 29.65)) Pa, to the 0.00263 rounding."""
    T, p, q = 290.0, 9e4, 0.01
    es = 611.2 * np.exp(17.67 * (T - 273.15) / (T - 29.65))
    np.testing.assert_allclose(grundner_relative_humidity(T, p, q), p * q / 0.622 / es, rtol=2e-3)


def test_vertical_derivative_is_exact_for_a_quadratic_on_an_uneven_grid():
    z = np.cumsum(np.array([30.0, 80.0, 150.0, 300.0, 400.0, 700.0, 900.0]))[:, None]
    f = 0.3 + 2e-4 * z - 1e-8 * z ** 2
    np.testing.assert_allclose(vertical_derivative(f, z)[1:-1], (2e-4 - 2e-8 * z)[1:-1], rtol=1e-10)


def test_height_increases_and_matches_an_isothermal_atmosphere():
    """For T = 250 K and q = 0, z = (R_d T / g) ln(p_s / p)."""
    state = get_default_state([], grid_state=get_grid(nx=1, ny=1, nz=20))
    p = state['air_pressure'].values.reshape(20, 1)
    p_int = state['air_pressure_on_interface_levels'].values.reshape(21, 1)
    T = np.full_like(p, 250.0)
    z = height_of_mid_levels(T, np.zeros_like(p), p, p_int, 287.0, 9.8)
    np.testing.assert_allclose(z, 287.0 * 250.0 / 9.8 * np.log(p_int[0] / p), rtol=1e-12)


def test_component_runs_on_a_default_state():
    component = GrundnerCloudCover()
    state = get_default_state([component], grid_state=get_grid(nx=4, ny=3, nz=20))
    q_liquid = state['cloud_liquid_water_mixing_ratio'].values
    q_liquid[3:8] = 2e-5
    T = state['air_temperature'].values
    p = state['air_pressure'].values
    # RH = 0.95 everywhere (Eq. 1 inverted); the default state is dry, and dry
    # air with a little liquid correctly gets no cloud.
    state['specific_humidity'].values[:] = 0.95 / grundner_relative_humidity(T, p, 1.0)
    cover = component(state)['cloud_area_fraction_in_atmosphere_layer'].values
    assert cover.min() >= 0.0 and cover.max() <= 1.0
    assert np.all(cover[:3] == 0.0) and np.all(cover[8:] == 0.0)
    assert cover[3:8].max() > 0.0


def test_coefficients_can_be_overridden_and_typos_are_caught():
    assert GrundnerCloudCover(coefficients={'a6': 292.4}).coefficients['a6'] == 292.4
    with pytest.raises(ValueError):
        GrundnerCloudCover(coefficients={'a10': 1.0})



def test_cold_start_zero_condensate_does_not_warn_but_persistent_zero_warns_once():
    """Call 1 with all-zero condensate (cold start) emits no warning;
    call 2 with all-zero condensate emits UserWarning mentioning no component producing condensate;
    call 3 with all-zero condensate emits no second warning."""
    import warnings

    component = GrundnerCloudCover()
    state = get_default_state([component], grid_state=get_grid(nx=2, ny=1, nz=10))
    state['cloud_liquid_water_mixing_ratio'].values[:] = 0.0
    state['cloud_ice_mixing_ratio'].values[:] = 0.0

    # Call 1 (cold start): no warning
    with warnings.catch_warnings(record=True) as w1:
        warnings.simplefilter('always')
        component(state)
    assert len(w1) == 0

    # Call 2 (persistent zero): warns once with UserWarning
    with pytest.warns(UserWarning, match='producing'):
        component(state)

    # Call 3 (still zero): no second warning
    with warnings.catch_warnings(record=True) as w3:
        warnings.simplefilter('always')
        component(state)
    assert len(w3) == 0


def test_nonzero_condensate_resets_consecutive_zero_counter():
    """Zero on call 1, nonzero on call 2, zero on call 3 does not warn on call 3."""
    import warnings

    component = GrundnerCloudCover()
    state = get_default_state([component], grid_state=get_grid(nx=2, ny=1, nz=10))
    state['cloud_liquid_water_mixing_ratio'].values[:] = 0.0
    state['cloud_ice_mixing_ratio'].values[:] = 0.0

    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter('always')
        component(state)  # call 1: zero
        state['cloud_liquid_water_mixing_ratio'].values[4] = 1e-4
        component(state)  # call 2: nonzero (resets counter)
        state['cloud_liquid_water_mixing_ratio'].values[:] = 0.0
        component(state)  # call 3: single zero after nonzero (must not warn)
    assert len(w) == 0


def test_grundner_pairs_with_sundqvist_and_in_cloud_water_path():
    """SundqvistCondensation(output_cloud_fraction=False) + GrundnerCloudCover() + InCloudWaterPath()
    have disjoint diagnostic keys and produce valid nonzero cover and RRTMG water paths."""
    from datetime import timedelta
    import climt

    sund = climt.SundqvistCondensation(output_cloud_fraction=False)
    grund = climt.GrundnerCloudCover()
    icwp = climt.InCloudWaterPath()

    # Diagnostic keys are strictly disjoint across all three components
    k_s = set(sund.diagnostic_properties.keys())
    k_g = set(grund.diagnostic_properties.keys())
    k_i = set(icwp.diagnostic_properties.keys())
    assert k_s.isdisjoint(k_g)
    assert k_s.isdisjoint(k_i)
    assert k_g.isdisjoint(k_i)

    state = get_default_state([sund, grund, icwp], grid_state=get_grid(nx=2, ny=1, nz=15))
    T = state['air_temperature'].values
    p = state['air_pressure'].values
    # Supersaturated mid-troposphere so Sundqvist produces condensate immediately
    state['specific_humidity'].values[:] = 1.05 / grundner_relative_humidity(T, p, 1.0)

    diag_s, new_s = sund(state, timedelta(seconds=600))
    state.update(new_s)
    state.update(diag_s)
    assert np.max(state['cloud_liquid_water_mixing_ratio'].values + state['cloud_ice_mixing_ratio'].values) > 0.0

    diag_g = grund(state)
    state.update(diag_g)
    cf = state['cloud_area_fraction_in_atmosphere_layer'].values
    assert cf.max() > 0.0 and cf.min() >= 0.0 and cf.max() <= 1.0

    diag_i = icwp(state)
    lwp = diag_i['mass_content_of_cloud_liquid_water_in_atmosphere_layer'].values
    iwp = diag_i['mass_content_of_cloud_ice_in_atmosphere_layer'].values
    assert np.all(np.isfinite(lwp)) and np.all(np.isfinite(iwp))
    assert np.max(lwp + iwp) > 0.0
