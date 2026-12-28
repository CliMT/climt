"""The step of heat through snow and ice: its budget, its accuracy, and NumPy against JAX."""
import numpy as np
import pytest

from climt._core.ice_column import ice_step, read_ice_constants, step_snow_and_ice

T_MELT, DT = 273.15, 1800.0
RHO_C, KAPPA = 917.0 * 2106.0, 2.22


def random_columns(n=10, ncol=500, seed=0):
    """Ice of 5 cm to 5 m, half of it under snow; every third top is at the melting point."""
    rng = np.random.default_rng(seed)
    T = rng.uniform(230.0, 273.0, (n, ncol))
    T[-1, ::3] = T_MELT
    snow = np.arange(n - 1)[:, None] >= rng.integers(2, n, ncol) - (n - 2) * rng.integers(0, 2, ncol) // 2
    return dict(T=T, dz=rng.uniform(0.05, 5.0, ncol) / (n - 1), rho_c=np.where(snow, 330.0 * 2106.0, RHO_C),
                kappa=np.where(snow, 0.31, KAPPA), flux=rng.uniform(-300.0, 600.0, ncol),
                coefficient=rng.uniform(0.0, 40.0, ncol) * rng.integers(0, 2, ncol))


BASES = {"held": dict(base_temperature=np.linspace(250.0, 272.0, 500)),
         "given a flux": dict(base_flux=np.linspace(-30.0, 30.0, 500))}


def heat(T, dz, rho_c):
    """J m^-2; the levels are the centres of volumes, the first and the last with half of one."""
    return np.sum(0.5 * dz * rho_c * (T[:-1] + T[1:]), axis=0)


@pytest.mark.parametrize("base", BASES)
def test_the_heat_of_the_column_changes_by_what_crosses_its_ends(base):
    c = random_columns()
    out = ice_step(**c, T_melt=T_MELT, dt=DT, **BASES[base])
    stored = (heat(out.T, c["dz"], c["rho_c"]) - heat(c["T"], c["dz"], c["rho_c"])) / DT
    np.testing.assert_allclose(stored, out.base_flux + out.applied - out.melt_flux, rtol=0, atol=1e-8)
    np.testing.assert_allclose(out.applied, c["flux"] - c["coefficient"] * (out.T[-1] - c["T"][-1]), rtol=0, atol=1e-8)
    melting = out.melt_flux > 0
    assert 20 < melting.sum() < 200 and np.all(out.T[-1][melting] == T_MELT)
    assert np.all(out.T[-1] <= T_MELT) and np.any(melting & (c["T"][-1] < T_MELT))
    # some tops at the melting point freeze again
    assert np.sum((c["T"][-1] == T_MELT) & ~melting) > 20


def test_a_skin_just_below_melting_does_not_overshoot():
    """300 W m^-2 for half an hour on snow 0.5 K below melting; it once ended 57 K above."""
    layers = np.ones((9, 1))
    out = ice_step(np.full((10, 1), T_MELT - 0.5), 0.3 / 9, 100.0 * 2108.0 * layers, 0.2 * layers, 300.0, 0.0, T_MELT, DT,
                   base_temperature=T_MELT - 0.5)
    assert out.T[-1, 0] == T_MELT and 250.0 < out.melt_flux[0] < 300.0


def skin_after_a_day(levels, coefficient=0.0):
    """1 m of ice at 260 K on a base at 260 K, with 20 W m^-2 into it that falls by ``coefficient`` per K."""
    T = np.full((levels, 1), 260.0)
    layers = np.ones((levels - 1, 1))
    for _ in range(48):
        T = ice_step(T, 1.0 / (levels - 1), RHO_C * layers, KAPPA * layers, 20.0 - coefficient * (T[-1] - 260.0),
                     coefficient, T_MELT, DT, base_temperature=260.0).T
    return T[-1, 0]


def test_ten_levels_give_the_skin_of_four_hundred():
    """The solver before climt-fv was 1.5 K off here, and 2.1 K with its wrong spacing."""
    assert abs(skin_after_a_day(10) - skin_after_a_day(400)) < 0.1
    assert abs(skin_after_a_day(10, 15.0) - skin_after_a_day(400, 15.0)) < 0.01


def test_an_implicit_skin_does_not_overshoot_in_thin_ice():
    """1 mm of ice under a flux of 60 W m^-2 K^-1 towards air at 265 K, by steps of half an hour."""
    T = np.full((10, 1), 250.0)
    layers, tops = np.ones((9, 1)), []
    for _ in range(20):
        T = ice_step(T, 1e-3 / 9, RHO_C * layers, KAPPA * layers, 60.0 * (265.0 - T[-1]), 60.0, T_MELT, DT,
                     base_temperature=250.0).T
        tops.append(T[-1, 0])
    assert np.all(np.isfinite(T)) and np.all(np.diff(tops) > -1e-9) and 250.0 < tops[-1] < 265.0


def test_two_levels_are_refused():
    with pytest.raises(ValueError, match="at least 3 levels, got 2"):
        ice_step(np.full((2, 1), 260.0), 0.5, np.ones((1, 1)), np.ones((1, 1)), 0.0, 0.0, T_MELT, DT,
                 base_temperature=260.0)


def test_melting_takes_the_snow_first_and_then_the_ice():
    c = read_ice_constants()
    T = np.full((10, 2), c.T_melt)
    ice, snow = np.array([1.0, 1.0]), np.array([0.2, 0.001])
    out = step_snow_and_ice(np.array([True, True]), T, ice, snow, np.array([400.0, 400.0]), 0.0, c, DT,
                            base_temperature=np.full(2, c.T_melt))
    np.testing.assert_allclose((snow - out.snow + out.ice_melt) * out.rho_top * c.fusion, 400.0 * DT, rtol=1e-12)
    assert out.ice_melt[0] == 0.0 and out.snow[0] > 0.0
    assert out.ice_melt[1] > 0.0 and out.snow[1] == 0.0


@pytest.mark.parametrize("base", BASES)
def test_jax_gives_the_same(base):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    c = random_columns()
    expected = ice_step(**c, T_melt=T_MELT, dt=DT, **BASES[base])
    actual = jax.jit(lambda c, b: ice_step(**c, T_melt=T_MELT, dt=DT, **b))(c, BASES[base])
    for name, one, other in zip(expected._fields, expected, actual):
        assert isinstance(other, jax.Array)
        np.testing.assert_allclose(other, one, rtol=1e-11, atol=1e-8, err_msg=name)
