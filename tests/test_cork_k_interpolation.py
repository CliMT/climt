"""The table attribute ``k_interpolation`` selects how k is interpolated in
(T, ln p): linear in k (no attribute: every table built before Dec 2026) or
ln k ("log"). Linear-in-k over decade-spaced pressure nodes overestimates a
convex k ∝ p by 1.74x at mid-decade; ln k is exact for k ∝ p^a exp(bT)."""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

T_GRID = np.array([200.0, 260.0, 320.0])
P_GRID = np.array([1e2, 1e3, 1e4, 1e5])


def _k_power_law(a=1.0, b=0.01, nX=3, nC=3):
    """k = p^a exp(b T) (times 1 + iX + iC, so the X and C axes are not flat)."""
    T, P = np.meshgrid(T_GRID, P_GRID, indexing="ij")
    base = P ** a * np.exp(b * T) * 1e-6
    k = np.empty((1, 2, 2, len(T_GRID), len(P_GRID), nX, nC))
    for iX in range(nX):
        for iC in range(nC):
            k[0, :, :, :, :, iX, iC] = base * (1 + iX + iC)
    return k


def _table(tmp_path, k, rule=None):
    from scripts.spectral.cork.netcdf_writer import write_lw_table
    from climt._components.cork.optics.correlated_k import load_k_table
    ngas, nband, ngpt, nT, nP, nX, nC = k.shape
    write_lw_table(
        str(tmp_path / "t.nc"), k_coefficients=k,
        gpoint_weights=np.full((nband, ngpt), 0.5), T_grid=T_GRID,
        log_p_grid=np.log(P_GRID), band_edges=np.linspace(10.0, 3250.0, nband + 1),
        planck_fraction=np.full((nband, ngpt, nT), 1.0 / ngpt),
        h2o_vmr_grid=np.array([1e-6, 1e-3, 1e-1]), co2_vmr_grid=np.array([1e-4, 1e-3, 1e-2]),
        attrs=None if rule is None else {"k_interpolation": rule})
    return load_k_table(str(tmp_path / "t.nc"))


def test_attribute_read_and_checked(tmp_path):
    from climt._components.cork.optics.correlated_k import k_log_tp
    assert not k_log_tp(_table(tmp_path, _k_power_law()))
    assert k_log_tp(_table(tmp_path, _k_power_law(), "log"))
    assert not k_log_tp(_table(tmp_path, _k_power_law(), "linear"))
    with pytest.raises(ValueError, match="k_interpolation"):
        k_log_tp({"k_interpolation": np.array("cubic")})


@pytest.mark.parametrize("rule", [None, "log"])
def test_power_law_between_nodes(tmp_path, rule):
    """Mid-decade in p, mid-way in T: ln k recovers p^a exp(bT); linear in k
    overestimates it (by (1 + 10)/(2 √10) = 1.74 in p alone)."""
    from climt._components.cork.optics.correlated_k import interpolate_k
    k = _k_power_law()
    t = _table(tmp_path, k, rule)
    T, p = np.array([230.0]), np.array([10 ** 3.5])
    out = interpolate_k(t, T, p, h2o_vmr=np.array([1e-3]), co2_vmr=np.array([1e-3]))
    exact = p[0] * np.exp(0.01 * T[0]) * 1e-6 * (1 + 1 + 1)
    ratio = out[0, 0, 0, 0] / exact
    if rule == "log":
        assert ratio == pytest.approx(1.0, rel=1e-5)
    else:
        assert ratio > 1.7


@pytest.mark.parametrize("rule", [None, "log"])
def test_kernel_matches_interpolate_k(tmp_path, rule):
    """The compiled 7-D kernel and the Python lookup follow the same rule."""
    from climt._components.cork.optics.correlated_k import (
        compute_ck_optical_depth, interpolate_k)
    rng = np.random.RandomState(1)
    k = _k_power_law() * rng.uniform(0.5, 2.0, size=_k_power_law().shape)
    t = _table(tmp_path, k, rule)
    nlev = 7
    T = rng.uniform(205.0, 315.0, nlev)
    p = np.exp(rng.uniform(np.log(2e2), np.log(8e4), nlev))
    x = np.exp(rng.uniform(np.log(1e-5), np.log(5e-2), nlev))
    c = np.exp(rng.uniform(np.log(2e-4), np.log(5e-3), nlev))
    tau = compute_ck_optical_depth(t, T[:, None], p[:, None], np.ones((1, nlev, 1)),
                                   h2o_vmr=x[:, None], co2_vmr=c[:, None])
    ki = interpolate_k(t, T, p, h2o_vmr=x, co2_vmr=c)
    np.testing.assert_allclose(tau[..., 0], ki[0], rtol=1e-12)


@pytest.mark.jax
@pytest.mark.parametrize("rule", [None, "log"])
def test_jax_matches_numba(tmp_path, rule):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    from climt._components.cork.optics.correlated_k import (
        _CO2_INTERP_LOGK, compute_ck_optical_depth, k_log_tp)
    from climt._components.cork.optics.correlated_k_jax import compute_tau_jax
    rng = np.random.RandomState(2)
    k = _k_power_law() * rng.uniform(0.5, 2.0, size=_k_power_law().shape)
    t = _table(tmp_path, k, rule)
    nlev, ncol = 5, 3
    T = rng.uniform(205.0, 315.0, (nlev, ncol))
    p = np.exp(rng.uniform(np.log(2e2), np.log(8e4), (nlev, ncol)))
    x = np.exp(rng.uniform(np.log(1e-5), np.log(5e-2), (nlev, ncol)))
    c = np.exp(rng.uniform(np.log(2e-4), np.log(5e-3), (nlev, ncol)))
    gas = np.ones((1, nlev, ncol))
    tau_nb = compute_ck_optical_depth(t, T, p, gas, h2o_vmr=x, co2_vmr=c)
    xg = np.asarray(t["h2o_vmr_grid"], float)
    cg = np.asarray(t["co2_vmr_grid"], float)
    tau_jx = compute_tau_jax(
        jnp.asarray(T), jnp.log(jnp.asarray(p)),
        jnp.log(jnp.asarray(np.clip(x, xg[0], xg[-1]))),
        jnp.log(jnp.asarray(np.clip(c, cg[0], cg[-1]))), jnp.asarray(gas),
        jnp.asarray(np.asarray(t["k_coefficients"], float)),
        jnp.asarray(np.asarray(t["temperature_grid"], float)),
        jnp.asarray(np.asarray(t["pressure_grid_log"], float)),
        jnp.log(jnp.asarray(xg)), jnp.log(jnp.asarray(cg)),
        False, jnp.zeros((2, 1, 1, 1)), bool(_CO2_INTERP_LOGK), k_log_tp(t))
    np.testing.assert_allclose(np.asarray(tau_jx), tau_nb, rtol=1e-10)


def test_recipe_key_written_as_attribute(tmp_path):
    """cork.k_interpolation is validated and reaches the table's attributes."""
    from scripts.spectral.cork.recipe import CorkRecipe
    from scripts.spectral.recipe import read
    path = os.path.join(os.path.dirname(__file__), "..", "scripts", "experiments", "spectral",
                        "kfit_recipes", "earth_high_res_lw.toml")
    raw = read(path)
    raw["cork"] = dict(raw["cork"], k_interpolation="cubic")
    with pytest.raises(ValueError, match="k_interpolation"):
        CorkRecipe.from_dict(raw, path)
    raw["cork"]["k_interpolation"] = "log"
    assert CorkRecipe.from_dict(raw, path).k_interpolation == "log"
