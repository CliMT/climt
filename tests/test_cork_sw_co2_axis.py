"""A CORK shortwave table whose main k has a CO2 axis beside its H2O axis."""
import numpy as np
import pytest

from climt._components.cork.optics.correlated_k import load_k_table

CO2 = "mole_fraction_of_carbon_dioxide_in_air"
BASE = "trappist1e_hab1_sw_g2"          # a table with an H2O axis and no CO2 axis
GRID = np.array([1e-5, 1e-4, 1e-3, 1e-2])


def _table(path, slope):
    """``BASE`` with k repeated along a CO2 axis and scaled by (X / 1e-4)^slope."""
    t = dict(load_k_table(BASE))
    t["k_coefficients"] = np.asarray(t["k_coefficients"], float)[..., None] * (GRID / 1e-4) ** slope
    t["co2_vmr_grid"] = GRID
    np.savez(path, **t)
    return str(path)


def _run(table, co2=None, as_jax=False):
    from climt import CorkShortwaveRadiation, get_default_state, get_grid
    comp = CorkShortwaveRadiation(optics="correlated_k", table=table)
    state = get_default_state([comp], grid_state=get_grid(nx=3, ny=1, nz=20))
    state["solar_zenith_angle"].values[:] = [[0.0, 0.8, 1.3]]
    state["specific_humidity"].values[:] = 1e-3
    if co2 is not None:
        state[CO2].values[:] = co2
    names = [f"{d}welling_shortwave_flux_in_air" for d in ("up", "down")]
    if as_jax:
        import jax.numpy as jnp
        from climt._core.util import numpy_version_of
        raw = numpy_version_of(state)
        _, diag = comp.array_call({prop.get("alias", name): jnp.asarray(raw[name])
                                   for name, prop in comp.input_properties.items()})
        return [np.asarray(diag[n]).reshape(21, 3) for n in names]
    return [comp(state)[1][n].values.reshape(21, 3) for n in names]


def test_asks_for_co2_only_with_the_axis(tmp_path):
    from climt import CorkShortwaveRadiation
    with_axis = CorkShortwaveRadiation(optics="correlated_k", table=_table(tmp_path / "t.npz", 0.0))
    assert with_axis.input_properties[CO2]["units"] == "mole/mole"
    without = CorkShortwaveRadiation(optics="correlated_k", table=BASE)
    assert CO2 not in without.input_properties


def test_a_flat_axis_gives_the_fluxes_of_the_table_without(tmp_path):
    for a, b in zip(_run(_table(tmp_path / "t.npz", 0.0), 3e-4), _run(BASE)):
        np.testing.assert_allclose(a, b, rtol=1e-12)


def test_k_follows_the_co2_amount(tmp_path):
    """k as X^0.5 is linear in (ln X, ln k), so doubled CO2 is k times sqrt 2 exactly."""
    t = dict(load_k_table(BASE))
    t["k_coefficients"] = np.asarray(t["k_coefficients"], float) * np.sqrt(6.0)
    np.savez(tmp_path / "scaled.npz", **t)
    for a, b in zip(_run(_table(tmp_path / "t.npz", 0.5), 6e-4), _run(str(tmp_path / "scaled.npz"))):
        np.testing.assert_allclose(a, b, rtol=1e-10)


def test_jax_matches_numpy(tmp_path):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    path = _table(tmp_path / "t.npz", 0.5)
    for a, b in zip(_run(path, 6e-4, as_jax=True), _run(path, 6e-4)):
        np.testing.assert_allclose(a, b, rtol=1e-9, atol=1e-9)
