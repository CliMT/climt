import numpy as np
from sympl import get_constant

import climt


def _make_state(qc, qi, cf, p_int=None):
    """Build a single-column climt state with specified cloud fields."""
    nlev = len(qc)
    grid = climt.get_grid(nx=1, ny=1, nz=nlev)
    state = climt.get_default_state([climt.InCloudWaterPath()], grid_state=grid)
    state["cloud_liquid_water_mixing_ratio"].values[:, 0, 0] = qc
    state["cloud_ice_mixing_ratio"].values[:, 0, 0] = qi
    state["cloud_area_fraction_in_atmosphere_layer"].values[:, 0, 0] = cf
    if p_int is not None:
        state["air_pressure_on_interface_levels"].values[:, 0, 0] = p_int
    return state


def test_in_cloud_water_path_divides_by_cloud_fraction_above_floor():
    """Where b >= min_cloud_fraction, LWP = (q_c / b) * dp / g and IWP = (q_i / b) * dp / g;
    particle sizes match reff_liq and reff_ice."""
    p_int = np.array([100000.0, 90000.0, 70000.0, 40000.0])
    qc = np.array([2.0e-4, 5.0e-5, 0.0])
    qi = np.array([0.0, 1.0e-4, 3.0e-5])
    cf = np.array([0.5, 0.25, 0.1])

    comp = climt.InCloudWaterPath(min_cloud_fraction=1e-4, reff_liq=12.5, reff_ice=30.0)
    state = _make_state(qc, qi, cf, p_int=p_int)
    diag = comp(state)

    g = float(get_constant("gravitational_acceleration", "m/s^2"))
    dp = np.abs(np.diff(p_int))
    expected_lwp = (qc / cf) * dp / g
    expected_iwp = (qi / cf) * dp / g

    np.testing.assert_allclose(
        diag["mass_content_of_cloud_liquid_water_in_atmosphere_layer"].values[:, 0, 0],
        expected_lwp,
        rtol=1e-12,
        atol=1e-15,
    )
    np.testing.assert_allclose(
        diag["mass_content_of_cloud_ice_in_atmosphere_layer"].values[:, 0, 0],
        expected_iwp,
        rtol=1e-12,
        atol=1e-15,
    )
    np.testing.assert_allclose(
        diag["cloud_water_droplet_radius"].values[:, 0, 0],
        np.full(3, 12.5),
        rtol=1e-12,
    )
    np.testing.assert_allclose(
        diag["cloud_ice_particle_size"].values[:, 0, 0],
        np.full(3, 30.0),
        rtol=1e-12,
    )
    np.testing.assert_allclose(
        diag["radiatively_ignored_condensate_path"].values[0, 0],
        0.0,
        atol=1e-15,
    )


def test_in_cloud_water_path_zeros_below_floor_and_reports_ignored_column_mass():
    """Where b < min_cloud_fraction, LWP == IWP == 0 and radiatively_ignored_condensate_path
    equals sum((q_c + q_i) * dp / g) over those layers."""
    p_int = np.array([100000.0, 90000.0, 75000.0, 50000.0])
    qc = np.array([1.0e-4, 2.0e-4, 3.0e-5])
    qi = np.array([5.0e-5, 0.0, 4.0e-5])
    cf = np.array([0.0, 0.5, 5.0e-5])  # levels 0 and 2 are below 1e-4 floor

    comp = climt.InCloudWaterPath(min_cloud_fraction=1e-4)
    state = _make_state(qc, qi, cf, p_int=p_int)
    diag = comp(state)

    g = float(get_constant("gravitational_acceleration", "m/s^2"))
    dp = np.abs(np.diff(p_int))

    lwp = diag["mass_content_of_cloud_liquid_water_in_atmosphere_layer"].values[:, 0, 0]
    iwp = diag["mass_content_of_cloud_ice_in_atmosphere_layer"].values[:, 0, 0]
    assert lwp[0] == 0.0 and iwp[0] == 0.0
    assert lwp[2] == 0.0 and iwp[2] == 0.0
    np.testing.assert_allclose(lwp[1], (qc[1] / cf[1]) * dp[1] / g, rtol=1e-12)
    assert iwp[1] == 0.0

    expected_ignored = ((qc[0] + qi[0]) * dp[0] + (qc[2] + qi[2]) * dp[2]) / g
    np.testing.assert_allclose(
        diag["radiatively_ignored_condensate_path"].values[0, 0],
        expected_ignored,
        rtol=1e-12,
        atol=1e-15,
    )


def test_in_cloud_water_path_clamps_negative_condensate_safely():
    """Negative q_c / q_i (spectral Gibbs ringing) produce 0 LWP/IWP and 0 ignored mass, no NaNs."""
    p_int = np.array([100000.0, 85000.0, 65000.0, 40000.0])
    qc = np.array([-1.0e-5, -2.0e-5, -5.0e-6])
    qi = np.array([-3.0e-5, -4.0e-5, -1.0e-6])
    cf = np.array([0.4, 5.0e-5, 0.0])

    comp = climt.InCloudWaterPath()
    state = _make_state(qc, qi, cf, p_int=p_int)
    diag = comp(state)

    lwp = diag["mass_content_of_cloud_liquid_water_in_atmosphere_layer"].values
    iwp = diag["mass_content_of_cloud_ice_in_atmosphere_layer"].values
    ignored = diag["radiatively_ignored_condensate_path"].values

    assert np.all(np.isfinite(lwp)) and np.all(lwp == 0.0)
    assert np.all(np.isfinite(iwp)) and np.all(iwp == 0.0)
    assert np.all(np.isfinite(ignored)) and np.all(ignored == 0.0)


def test_in_cloud_water_path_is_exported_and_listed():
    assert hasattr(climt, "InCloudWaterPath")
    names = {c.name for c in climt.list_components()}
    assert "InCloudWaterPath" in names
