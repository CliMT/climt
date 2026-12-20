import numpy as np

import climt
from climt import load_atmospheric_properties, reset_atmospheric_properties
from climt._components.simcloud.condensation import (
    _huang_q_sat_and_slope,
    huang_condensation_params,
    huang_q_sat,
)


def test_matches_scalar_function():
    params = huang_condensation_params()
    T = np.linspace(150.0, 310.0, 5)[:, None] * np.ones((1, 4))
    p = np.ones((5, 1)) * np.geomspace(10.0, 1.1e5, 4)[None, :]
    got = huang_q_sat(T, p, params)
    assert got.shape == (5, 4)
    expected = np.empty_like(got)
    for i in range(5):
        for j in range(4):
            expected[i, j] = _huang_q_sat_and_slope(T[i, j], p[i, j], params)[0]
    np.testing.assert_array_equal(got, expected)


def test_params_are_the_components():
    assert huang_condensation_params() == climt.HuangCondensation()._params


def test_follows_titan():
    load_atmospheric_properties("titan")
    try:
        params = huang_condensation_params()
        assert params.is_water is False
        assert huang_q_sat(93.5, 1.467e5, params) > 0.01
    finally:
        reset_atmospheric_properties()
