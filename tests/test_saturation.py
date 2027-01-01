import os

import numpy as np

import climt
from climt import load_atmospheric_properties, reset_atmospheric_properties
from climt._core.saturation import (
    SaturationParams,
    huang_dlnes_ice,
    huang_dlnes_liquid,
    huang_es_ice,
    huang_es_liquid,
    huang_q_sat,
    huang_q_sat_and_slope,
    saturation_params,
)

CLIMT_DIR = os.path.join(os.path.dirname(__file__), os.pardir, "climt")


def test_array_matches_scalar_function():
    params = saturation_params()
    T = np.linspace(150.0, 310.0, 5)[:, None] * np.ones((1, 4))
    p = np.ones((5, 1)) * np.geomspace(10.0, 1.1e5, 4)[None, :]
    got = huang_q_sat(T, p, params)
    assert got.shape == (5, 4)
    expected = np.empty_like(got)
    for i in range(5):
        for j in range(4):
            expected[i, j] = huang_q_sat_and_slope(T[i, j], p[i, j], params)[0]
    np.testing.assert_allclose(got, expected, rtol=1e-14, atol=0.0)


def test_slope_matches_finite_difference():
    params = saturation_params()
    for T in (200.0, 250.0, 300.0):       # ice, the ramp, liquid
        q_hi = huang_q_sat_and_slope(T + 1e-4, 8.0e4, params)[0]
        q_lo = huang_q_sat_and_slope(T - 1e-4, 8.0e4, params)[0]
        slope = huang_q_sat_and_slope(T, 8.0e4, params)[1]
        np.testing.assert_allclose(slope, (q_hi - q_lo) / 2e-4, rtol=1e-6)


def test_slopes_of_the_fits_match_finite_differences():
    h = 5e-3
    for curve, slope in ((huang_es_liquid, huang_dlnes_liquid), (huang_es_ice, huang_dlnes_ice)):
        for tc in (-95.0, -40.0, 0.0, 60.0):
            measured = np.log(curve(tc + h) / curve(tc - h)) / (2 * h)
            np.testing.assert_allclose(slope(tc), measured, rtol=0, atol=1e-7)


def test_components_use_the_same_params():
    params = saturation_params()
    for component_params in (climt.SimCloud().params, climt.HuangCondensation()._params):
        for name in SaturationParams._fields:
            assert getattr(component_params, name) == getattr(params, name), name


def test_follows_titan():
    load_atmospheric_properties("titan")
    try:
        params = saturation_params()
        assert params.is_water is False
        assert huang_q_sat(93.5, 1.467e5, params) > 0.01
    finally:
        reset_atmospheric_properties()


def test_huang_fits_are_written_only_in_core():
    """The fit constants appear in climt/_core/saturation*.py and nowhere else."""
    found = []
    for root, _, files in os.walk(CLIMT_DIR):
        for name in files:
            if not name.endswith(".py"):
                continue
            path = os.path.join(root, name)
            with open(path) as f:
                if "4924.99" in f.read():
                    found.append(os.path.relpath(path, CLIMT_DIR))
    assert sorted(found) == [os.path.join("_core", "saturation.py"),
                             os.path.join("_core", "saturation_jax.py")]
