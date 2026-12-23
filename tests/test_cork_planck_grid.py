"""A LW table may give its Planck fraction its own temperature grid
(``planck_temperature_grid``), apart from the k nodes. Tables without it read
the Planck fraction on ``temperature_grid``, exactly as before."""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

T_GRID = np.array([150.0, 210.0, 270.0, 330.0])
P_GRID = np.array([1e2, 1e3, 1e4, 1e5])
PLANCK_T = np.arange(150.0, 331.0, 10.0)
EDGES = np.array([10.0, 600.0, 1200.0, 3250.0])


def _table(tmp_path, planck_T=None):
    from scripts.spectral.cork.netcdf_writer import write_lw_table
    from scripts.spectral.cork.planck_fraction import build_uniform_planck_fraction
    from climt._components.cork.optics.correlated_k import load_k_table
    nband, ngpt = len(EDGES) - 1, 2
    Tp = T_GRID if planck_T is None else planck_T
    k = np.full((1, nband, ngpt, len(T_GRID), len(P_GRID), 2, 2), 1e-4)
    path = tmp_path / ("fine.nc" if planck_T is not None else "plain.nc")
    write_lw_table(
        str(path), k_coefficients=k, gpoint_weights=np.full((nband, ngpt), 0.5),
        T_grid=T_GRID, log_p_grid=np.log(P_GRID), band_edges=EDGES,
        planck_fraction=build_uniform_planck_fraction(EDGES, ngpt, Tp), planck_T_grid=planck_T,
        h2o_vmr_grid=np.array([1e-6, 1e-1]), co2_vmr_grid=np.array([1e-4, 1e-2]),
        attrs={"k_interpolation": "log"})
    return str(path), load_k_table(str(path))


def test_grid_read_or_defaulted(tmp_path):
    from climt._components.cork.optics.correlated_k import planck_temperature_grid
    _, plain = _table(tmp_path)
    _, fine = _table(tmp_path, PLANCK_T)
    assert "planck_temperature_grid" not in plain
    np.testing.assert_array_equal(planck_temperature_grid(plain), T_GRID)
    np.testing.assert_array_equal(planck_temperature_grid(fine), PLANCK_T)
    assert fine["planck_fraction"].shape == (3, 2, PLANCK_T.size)


def _sources(table, T, Ts):
    from climt._components.cork.lw.kernels import planck_sources_kernel
    from climt._components.cork.optics.correlated_k import planck_temperature_grid
    pf = np.ascontiguousarray(table["planck_fraction"])
    nb, ng = pf.shape[:2]
    src = np.zeros((nb, ng, T.shape[0], T.shape[1]))
    ssrc = np.zeros((nb, ng, T.shape[1]))
    planck_sources_kernel(pf, planck_temperature_grid(table), T, Ts, 5.670374419e-8,
                          nb, ng, False, ng, nb, src, ssrc)
    return src, ssrc


def test_fine_grid_matches_exact_band_planck(tmp_path):
    """Between the coarse k nodes the fine Planck axis follows the exact band
    fraction; the coarse one (60 K steps) does not."""
    from scripts.spectral.cork.planck_fraction import build_uniform_planck_fraction
    T = np.array([[185.0], [245.0], [302.0]])
    Ts = np.array([302.0])
    exact = build_uniform_planck_fraction(EDGES, 2, T[:, 0])[:, 0, :]        # (nband, nlev)
    sigT4 = 5.670374419e-8 * T[:, 0] ** 4
    _, plain = _table(tmp_path)
    _, fine = _table(tmp_path, PLANCK_T)
    err_plain = np.abs(_sources(plain, T, Ts)[0][:, 0, :, 0] / sigT4 - exact).max()
    err_fine = np.abs(_sources(fine, T, Ts)[0][:, 0, :, 0] / sigT4 - exact).max()
    assert err_fine < 0.2 * err_plain
    assert err_fine < 2e-3


@pytest.mark.parametrize("fine", [False, True])
def test_component_runs(tmp_path, fine):
    from climt import get_default_state, get_grid
    from climt._components.cork import CorkLongwaveRadiation
    path, _ = _table(tmp_path, PLANCK_T if fine else None)
    comp = CorkLongwaveRadiation(optics="correlated_k", table=path)
    state = get_default_state([comp], grid_state=get_grid(nx=1, ny=1, nz=10))
    _, diag = comp(state)
    olr = np.asarray(diag["upwelling_longwave_flux_in_air"].values)
    assert np.all(np.isfinite(olr)) and olr.max() > 0


@pytest.mark.jax
@pytest.mark.parametrize("fine", [False, True])
def test_jax_matches_numba(tmp_path, fine):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    from climt._components.cork.lw.kernels_jax import build_cork_lw_table, planck_sources_jax
    _, table = _table(tmp_path, PLANCK_T if fine else None)
    jt = build_cork_lw_table(table)
    np.testing.assert_array_equal(np.asarray(jt.planck_T_grid), PLANCK_T if fine else T_GRID)
    T = np.array([[185.0, 231.0], [245.0, 260.0], [302.0, 318.0]])
    Ts = np.array([302.0, 320.0])
    src, ssrc = _sources(table, T, Ts)
    jsrc, jssrc = planck_sources_jax(jt.planck_frac, jt.planck_T_grid, jnp.asarray(T),
                                     jnp.asarray(Ts), 5.670374419e-8)
    np.testing.assert_allclose(np.asarray(jsrc), src, rtol=1e-6)
    np.testing.assert_allclose(np.asarray(jssrc), ssrc, rtol=1e-6)
