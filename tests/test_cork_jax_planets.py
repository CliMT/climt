import numpy as np
import pytest

jax = pytest.importorskip("jax")
pytestmark = pytest.mark.jax
jax.config.update("jax_enable_x64", True)

import jax.numpy as jnp  # noqa: E402
from sympl import get_constant  # noqa: E402

from climt import CorkLongwaveRadiation  # noqa: E402
from climt._components.cork.common import molar_mass_ratio  # noqa: E402
from climt._components.cork.optics.correlated_k import (  # noqa: E402
    _CO2_INTERP_LOGK,
    k_log_tp,
    compute_ck_optical_depth,
    load_k_table,
)
from climt._components.cork.optics.correlated_k_jax import compute_tau_jax  # noqa: E402
from tests.jax_cases import (  # noqa: E402
    CORK_TABLES,
    PLANETS,
    directional_fd_check,
    planet,
    planet_column,
)

ALL_TABLES = [
    (p, tbl)
    for p in PLANETS
    for tbl in CORK_TABLES[p]
]


def _h2o_vmr_from_q(q):
    ratio = molar_mass_ratio("h2o")
    return q / np.maximum(q + (1.0 - q) * ratio, 1e-30)


def _optics_inputs(table, col, h2o_vmr=None):
    k = np.asarray(table["k_coefficients"], dtype=np.float64)
    g = get_constant("gravitational_acceleration", "m/s^2")
    p = col["air_pressure"]
    p_int = col["air_pressure_on_interface_levels"]
    T = col["air_temperature"]
    dp = np.abs(p_int[1:] - p_int[:-1])
    gas_amounts = (dp / g)[None, :, :]

    if h2o_vmr is None:
        h2o_vmr = _h2o_vmr_from_q(col["specific_humidity"])
    co2_vmr = np.full_like(T, 4e-4)

    log_p = np.log(np.maximum(p, 1.0))
    if k.ndim >= 6:
        x_grid = np.asarray(table["h2o_vmr_grid"], dtype=np.float64)
        log_x_grid = np.log(np.maximum(x_grid, 1e-30))
        x_clamped = np.clip(h2o_vmr, float(x_grid[0]), float(x_grid[-1]))
        log_x = np.log(np.maximum(x_clamped, 1e-30))
    else:
        log_x_grid = np.zeros(2, dtype=np.float64)
        log_x = np.zeros_like(T)

    if k.ndim == 7:
        c_grid = np.asarray(table["co2_vmr_grid"], dtype=np.float64)
        log_c_grid = np.log(np.maximum(c_grid, 1e-30))
        c_clamped = np.clip(co2_vmr, float(c_grid[0]), float(c_grid[-1]))
        log_c = np.log(np.maximum(c_clamped, 1e-30))
    else:
        log_c_grid = np.zeros(2, dtype=np.float64)
        log_c = np.zeros_like(T)

    has_cont = (
        k.ndim >= 6
        and "continuum_kappa" in table
        and np.asarray(table["continuum_kappa"]).ndim == 4
    )
    if has_cont:
        log_cont = np.log(np.maximum(np.asarray(table["continuum_kappa"], dtype=np.float64), 1e-40))
    else:
        log_cont = np.zeros((k.shape[1], 1, 1, 1), dtype=np.float64)

    return dict(
        T=T,
        p=p,
        gas_amounts=gas_amounts,
        h2o_vmr=h2o_vmr if k.ndim >= 6 else None,
        co2_vmr=co2_vmr if k.ndim == 7 else None,
        jax_kwargs=dict(
            T=jnp.asarray(T),
            log_p=jnp.asarray(log_p),
            log_x=jnp.asarray(log_x),
            log_c=jnp.asarray(log_c),
            gas_amounts=jnp.asarray(gas_amounts),
            k=jnp.asarray(k),
            T_grid=jnp.asarray(table["temperature_grid"], dtype=np.float64),
            p_grid_log=jnp.asarray(table["pressure_grid_log"], dtype=np.float64),
            log_x_grid=jnp.asarray(log_x_grid),
            log_c_grid=jnp.asarray(log_c_grid),
            has_cont=bool(has_cont),
            log_cont=jnp.asarray(log_cont),
            co2_logk=bool(_CO2_INTERP_LOGK),
            log_tp=k_log_tp(table),
            ndim=int(k.ndim),
        ),
    )


@pytest.mark.parametrize("planet_name,table_name", ALL_TABLES, ids=[t for _, t in ALL_TABLES])
def test_optics_parity(planet_name, table_name):
    with planet(planet_name):
        table = load_k_table(table_name)
        col = planet_column(planet_name)
        inp = _optics_inputs(table, col)
        tau_np = compute_ck_optical_depth(
            table,
            inp["T"],
            inp["p"],
            inp["gas_amounts"],
            h2o_vmr=inp["h2o_vmr"],
            co2_vmr=inp["co2_vmr"],
        )
        tau_jx = compute_tau_jax(**inp["jax_kwargs"])
        np.testing.assert_allclose(np.asarray(tau_jx), tau_np, rtol=1e-10, atol=1e-12)


def test_out_of_range_state_clamps_like_numpy():
    with planet("trappist1e"):
        table = load_k_table("trappist1e_hab1_lw")
        col = planet_column("trappist1e")
        col["air_temperature"] = col["air_temperature"].copy()
        col["air_temperature"][-1, :] = 50.0
        h2o_vmr = _h2o_vmr_from_q(col["specific_humidity"]).copy()
        h2o_vmr[0, :] = 0.5
        inp = _optics_inputs(table, col, h2o_vmr=h2o_vmr)
        tau_np = compute_ck_optical_depth(
            table,
            inp["T"],
            inp["p"],
            inp["gas_amounts"],
            h2o_vmr=inp["h2o_vmr"],
            co2_vmr=inp["co2_vmr"],
        )
        tau_jx = compute_tau_jax(**inp["jax_kwargs"])
        np.testing.assert_allclose(np.asarray(tau_jx), tau_np, rtol=1e-10, atol=1e-12)


def test_out_of_range_array_call_clamps_like_numpy():
    with planet("trappist1e"):
        comp, s_np = _make_lw_state("trappist1e", as_jax=False)
        s_np["T"] = s_np["T"].copy()
        s_np["T"][-1, :] = 50.0
        s_np["h2o"] = s_np["h2o"].copy()
        s_np["h2o"][0, :] = 0.5
        s_jx = {k: jnp.asarray(v) for k, v in s_np.items()}

        tend_np, diag_np = comp.array_call(s_np)
        tend_jx, diag_jx = comp.array_call(s_jx)
        np.testing.assert_allclose(np.asarray(tend_jx["T"]), tend_np["T"], rtol=1e-6, atol=1e-9)
        for key in diag_np:
            np.testing.assert_allclose(
                np.asarray(diag_jx[key]), diag_np[key], rtol=1e-6, atol=1e-6, err_msg=key
            )


def _make_lw_state(planet_name, as_jax):
    comp = CorkLongwaveRadiation(optics="correlated_k", table=CORK_TABLES[planet_name][0])
    col = planet_column(planet_name)
    nlev, ncol = col["air_temperature"].shape
    nband = comp.num_longwave_bands
    xp = jnp if as_jax else np

    state = {
        "T": xp.asarray(col["air_temperature"]),
        "p": xp.asarray(col["air_pressure"]),
        "p_int": xp.asarray(col["air_pressure_on_interface_levels"]),
        "T_surf": xp.asarray(col["surface_temperature"]),
        "emissivity": xp.ones((nband, ncol), dtype=np.float64),
        "tau_cloud_lw": xp.zeros((nlev, ncol, nband), dtype=np.float64),
    }
    if comp._premixed_bg:
        state["h2o"] = xp.asarray(col["specific_humidity"])
        if comp._has_co2_axis:
            state["co2"] = xp.full((nlev, ncol), 4e-4, dtype=np.float64)
    return comp, state


@pytest.mark.parametrize("planet_name", PLANETS)
def test_lw_array_call_parity(planet_name):
    with planet(planet_name):
        comp, s_np = _make_lw_state(planet_name, as_jax=False)
        _, s_jx = _make_lw_state(planet_name, as_jax=True)
        tend_np, diag_np = comp.array_call(s_np)
        tend_jx, diag_jx = comp.array_call(s_jx)

        np.testing.assert_allclose(
            np.asarray(tend_jx["T"]), tend_np["T"], rtol=1e-6, atol=1e-9
        )
        assert set(diag_jx.keys()) == set(diag_np.keys())
        for key in diag_np:
            np.testing.assert_allclose(
                np.asarray(diag_jx[key]),
                diag_np[key],
                rtol=1e-6,
                atol=1e-6,
                err_msg=f"{planet_name}: diagnostic {key!r}",
            )


def test_lw_gradient_on_titan():
    with planet("titan"):
        comp, s_jx = _make_lw_state("titan", as_jax=True)

        def loss(T):
            tend, _ = comp.array_call({**s_jx, "T": T})
            return jnp.sum(tend["T"] ** 2)

        directional_fd_check(loss, s_jx["T"], h=1e-4, rtol=1e-5, seed=0)


@pytest.mark.parametrize("planet_name", PLANETS)
def test_lw_jit_matches_eager(planet_name):
    with planet(planet_name):
        comp, s_jx = _make_lw_state(planet_name, as_jax=True)
        eager_tend, eager_diag = comp.array_call(s_jx)
        jitted_tend, jitted_diag = jax.jit(comp.array_call)(s_jx)
        np.testing.assert_allclose(
            np.asarray(jitted_tend["T"]), np.asarray(eager_tend["T"]), rtol=1e-12, atol=1e-14
        )
        for key in eager_diag:
            np.testing.assert_allclose(
                np.asarray(jitted_diag[key]),
                np.asarray(eager_diag[key]),
                rtol=1e-12,
                atol=1e-12,
                err_msg=f"{planet_name} jit diagnostic {key!r}",
            )
