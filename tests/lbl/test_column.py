"""The column solver: Schwarzschild's equation, source linear in optical depth.
Level 0 is the surface."""
import numpy as np
import pytest
from scipy.special import expn

pytest.importorskip("hapi")

from climt.lbl import planck  # noqa: E402
from climt.lbl.column import heating_rate, longwave_fluxes  # noqa: E402

NU = np.linspace(50.0, 2500.0, 400)
T_LEVELS = np.linspace(288.0, 210.0, 31)


def _tau(total, n_layers=30):
    return np.full((n_layers, NU.size), total / n_layers)


def test_isothermal_column_emits_as_a_black_body():
    tau = 10.0 ** np.random.default_rng(0).uniform(-6, 3, (30, NU.size))
    up, down = longwave_fluxes(NU, tau, np.full(31, 260.0), 260.0)
    np.testing.assert_allclose(up, np.broadcast_to(np.pi * planck(NU, 260.0), up.shape), rtol=1e-9)
    assert np.all(down <= up * (1 + 1e-9))


def test_transparent_column():
    up, down = longwave_fluxes(NU, np.zeros((30, NU.size)), T_LEVELS, 290.0)
    np.testing.assert_allclose(up[-1], np.pi * planck(NU, 290.0), rtol=1e-12)
    assert np.all(down == 0.0)


def test_nothing_comes_in_at_the_top():
    up, down = longwave_fluxes(NU, _tau(3.0), T_LEVELS, 288.0)
    assert np.all(down[-1] == 0.0) and np.all(down[0] > 0.0)


def test_opaque_top_layer_emits_at_its_top_temperature():
    tau = np.zeros((30, NU.size))
    tau[-1] = 1e5
    up, _ = longwave_fluxes(NU, tau, T_LEVELS, 288.0)
    np.testing.assert_allclose(up[-1], np.pi * planck(NU, T_LEVELS[-1]), rtol=1e-3)


def test_surface_flux_seen_through_the_column_is_exact():
    # Cold absorbing air over a warm surface: pi B(Ts) 2 E3(tau) at the top.
    up, _ = longwave_fluxes(NU, _tau(0.7), np.full(31, 1.0), 288.0, n_angles=16)
    np.testing.assert_allclose(up[-1], np.pi * planck(NU, 288.0) * 2 * expn(3, 0.7), rtol=1e-6)


def test_four_angles_are_enough():
    for total in (0.1, 1.0, 10.0):
        few, _ = longwave_fluxes(NU, _tau(total), T_LEVELS, 288.0)
        many, _ = longwave_fluxes(NU, _tau(total), T_LEVELS, 288.0, n_angles=32)
        np.testing.assert_allclose(few[-1], many[-1], rtol=1e-3)


def test_source_linear_in_tau_is_exact_for_any_layering():
    # B linear in tau: the layers' number does not matter
    nu = np.array([700.0])
    B0, B1 = planck(700.0, 288.0), planck(700.0, 220.0)
    from climt.lbl import brightness_temperature
    olr = []
    for n in (1, 10, 80):
        T = brightness_temperature(700.0, np.linspace(B0, B1, n + 1))
        up, _ = longwave_fluxes(nu, np.full((n, 1), 4.0 / n), T, 288.0)
        olr.append(up[-1, 0])
    assert olr[1] == pytest.approx(olr[0], rel=1e-10)
    assert olr[2] == pytest.approx(olr[0], rel=1e-10)


def test_no_jump_where_thin_layers_switch_formula():
    up = [longwave_fluxes(np.array([700.0]), np.full((1, 1), x), np.array([288.0, 220.0]), 300.0,
                          diffusivity=1.0)[0][-1, 0] for x in (0.999999e-4, 1.000001e-4)]
    assert up[0] == pytest.approx(up[1], rel=1e-9)


def test_diffusivity_close_to_quadrature():
    one, _ = longwave_fluxes(NU, _tau(1.0), T_LEVELS, 288.0, diffusivity=1.66)
    many, _ = longwave_fluxes(NU, _tau(1.0), T_LEVELS, 288.0, n_angles=8)
    assert one[-1].sum() == pytest.approx(many[-1].sum(), rel=0.02)


def test_grey_surface_reflects_what_it_does_not_emit():
    up, down = longwave_fluxes(NU, _tau(2.0), T_LEVELS, 288.0, emissivity=0.9)
    np.testing.assert_allclose(up[0], 0.9 * np.pi * planck(NU, 288.0) + 0.1 * down[0], rtol=1e-12)


def test_shapes_are_checked():
    with pytest.raises(ValueError, match="T_interface"):
        longwave_fluxes(NU, _tau(1.0), T_LEVELS[:-1], 288.0)
    with pytest.raises(ValueError, match="tau"):
        longwave_fluxes(NU, _tau(1.0)[:, 1:], T_LEVELS, 288.0)


def test_heating_rate_sign_and_units():
    # 10 W m-2 more leaves the top of a 100 hPa layer than enters below: it cools
    p = np.array([1e5, 9e4])
    rate = heating_rate(np.array([50.0, 60.0]), p, 9.8, 1004.0)
    assert rate == pytest.approx([-9.8 / 1004.0 * 10.0 / 1e4 * 86400.0])
    spectral = heating_rate(np.array([[50.0, 1.0], [60.0, 1.0]]), p, 9.8, 1004.0)
    assert spectral.shape == (1, 2)
    assert spectral[0] == pytest.approx([rate[0], 0.0])
