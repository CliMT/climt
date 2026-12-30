import numpy as np
import pytest

pytest.importorskip("hapi")

from sympl import get_constant  # noqa: E402
from climt.lbl import brightness_temperature, planck  # noqa: E402


def test_planck_integrates_to_sigma_T4():
    nu = np.arange(0.05, 20000.0, 0.1)
    sigma = get_constant("stefan_boltzmann_constant", "W/m^2/K^4")
    assert np.pi * planck(nu, 288.0).sum() * 0.1 == pytest.approx(sigma * 288.0**4, rel=1e-5)


def test_planck_at_a_textbook_point():
    # 2 h c^2 nu^3 / (exp(1.4388 nu / T) - 1) with 2 h c^2 = 1.191043e-8 W m-2 sr-1 (cm-1)-4
    expected = 1.191043e-8 * 667.0**3 / np.expm1(1.438777 * 667.0 / 250.0)
    assert planck(667.0, 250.0) == pytest.approx(expected, rel=1e-5)


def test_planck_is_zero_at_zero_wavenumber():
    assert planck(np.array([0.0, 1.0]), 250.0)[0] == 0.0


def test_brightness_temperature_inverts_planck():
    nu = np.linspace(100.0, 2500.0, 50)
    T = np.array([[190.0], [250.0], [310.0]])
    np.testing.assert_allclose(brightness_temperature(nu, planck(nu, T)),
                               np.broadcast_to(T, (3, 50)), rtol=1e-10)


def test_no_radiance_is_zero_kelvin():
    assert brightness_temperature(700.0, 0.0) == 0.0
