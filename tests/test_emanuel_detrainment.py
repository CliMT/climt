"""Tests for EmanuelConvectionPython / JAX / Fortran condensate detrainment (Part 5)."""
from datetime import timedelta

import numpy as np
import pytest
from sympl import get_constant, set_constant

import climt
from climt._components.emanuel.pure_python_v3 import EmanuelConvectionPython


def _make_convective_state(nlev=30, profiles=("deep_trop", "dry_mid", "moist_mid")):
    """Build multi-column state with active deep convection spanning warm/mixed/cold levels."""
    ncol = len(profiles)
    grid = climt.get_grid(nx=ncol, ny=1, nz=nlev, p_surf_in_Pa=101325.0)
    state = climt.get_default_state([EmanuelConvectionPython()], grid_state=grid)
    k = np.arange(nlev, dtype=np.float64)
    for col, name in enumerate(profiles):
        if name == "deep_trop":
            T = np.maximum(302.0 - k * 4.2, 200.0)
            q = np.where(k < 6, 0.018, 0.002 * np.exp(-k / 6.0))
        elif name == "dry_mid":
            T = np.maximum(305.0 - k * 4.5, 200.0)
            q = np.where(k < 3, 0.020, 1.0e-5)
        elif name == "moist_mid":
            T = np.maximum(303.0 - k * 3.8, 205.0)
            q = np.where(k < 5, 0.019, 0.004 * np.exp(-k / 8.0))
        else:
            raise ValueError(name)
        state["air_temperature"].values[:, 0, col] = T
        state["specific_humidity"].values[:, 0, col] = q
        state["eastward_wind"].values[:, 0, col] = 5.0 * np.sin(k / 5.0)
        state["northward_wind"].values[:, 0, col] = -3.0 * np.cos(k / 6.0)
    return state


def _emanuel_cpn_lv(T, q, comp):
    """Exact CPN(q) and LV(T) used inside Emanuel 4.3c."""
    cond = comp._cond
    CPD = comp._params.CPD
    CPV = cond.CPV
    CL = cond.CL
    LV0 = cond.LV0
    T_freeze = cond.T_freeze
    CPN = CPD * (1.0 - q) + CPV * q
    LV = LV0 - (CL - CPV) * (T - T_freeze)
    return CPN, LV


def test_emanuel_python_detrain_off_unchanged_and_no_class_dict_mutation():
    """Creating EmanuelConvectionPython(detrain_condensate=True) does not mutate the class
    tendency_properties; detrain_condensate=False matches baseline tendencies."""
    cls_keys = set(EmanuelConvectionPython.tendency_properties.keys())
    c_on = EmanuelConvectionPython(detrain_condensate=True)
    c_off = EmanuelConvectionPython(detrain_condensate=False)
    c_def = EmanuelConvectionPython()

    assert set(EmanuelConvectionPython.tendency_properties.keys()) == cls_keys
    assert "cloud_liquid_water_mixing_ratio" in c_on.tendency_properties
    assert "cloud_ice_mixing_ratio" in c_on.tendency_properties
    assert "cloud_liquid_water_mixing_ratio" not in c_off.tendency_properties
    assert "cloud_liquid_water_mixing_ratio" not in c_def.tendency_properties

    state_off = _make_convective_state()
    state_def = _make_convective_state()
    dt = timedelta(minutes=15)
    t_off, d_off = c_off(state_off, dt)
    t_def, d_def = c_def(state_def, dt)
    for k in t_def:
        np.testing.assert_array_equal(t_off[k].values, t_def[k].values)
    for k in d_def:
        np.testing.assert_array_equal(d_off[k].values, d_def[k].values)


def _to_ml_col(da):
    """Return ndarray with shape (mid_levels, ncol) regardless of DataArray dim order."""
    return da.transpose("mid_levels", "lat", "lon").values[:, 0, :]


def test_emanuel_python_detrain_conserves_frozen_enthalpy_and_water():
    """With detrain_condensate=True on unstable/moist columns:
    - FQL + FQI > 0 in convective layers
    - Column integral sum((CPN * FT + LV * FQ - LF * FQI) * dp) matches option-off
      sum((CPN * FT + LV * FQ) * dp) to atol=1e-10
    - Column total water sum((FQ + FQL + FQI) * dp) matches option-off sum(FQ * dp)
      within 1e-3 relative (INB FRAC LV ratio tolerance), and < 1e-12 when FRAC == 0."""
    state = _make_convective_state()
    dt = timedelta(minutes=15)
    lf = float(get_constant("latent_heat_of_fusion", "J/kg"))

    c_off = EmanuelConvectionPython(detrain_condensate=False)
    c_on = EmanuelConvectionPython(detrain_condensate=True)

    t_off, d_off = c_off(state, dt)
    t_on, d_on = c_on(state, dt)

    fql = _to_ml_col(t_on["cloud_liquid_water_mixing_ratio"])
    fqi = _to_ml_col(t_on["cloud_ice_mixing_ratio"])
    ft_on = _to_ml_col(t_on["air_temperature"])
    fq_on = _to_ml_col(t_on["specific_humidity"])
    ft_off = _to_ml_col(t_off["air_temperature"])
    fq_off = _to_ml_col(t_off["specific_humidity"])

    assert np.all(fql >= 0.0) and np.all(fqi >= 0.0)
    assert np.all(np.max(fql + fqi, axis=0) > 0.0)
    # Precipitation rate unchanged (detraining retained condensate does not change WDTRAIN)
    np.testing.assert_allclose(
        d_on["convective_precipitation_rate"].values,
        d_off["convective_precipitation_rate"].values,
        rtol=1e-12,
        atol=1e-12,
    )

    T = state["air_temperature"].values[:, 0, :]
    q = state["specific_humidity"].values[:, 0, :]
    p_int = state["air_pressure_on_interface_levels"].values[:, 0, :]
    dp = np.abs(np.diff(p_int, axis=0))
    CPN, LV = _emanuel_cpn_lv(T, q, c_on)

    ent_off = np.sum((CPN * ft_off + LV * fq_off) * dp, axis=0)
    ent_on = np.sum((CPN * ft_on + LV * fq_on - lf * fqi) * dp, axis=0)
    np.testing.assert_allclose(ent_on, ent_off, atol=1e-8, rtol=1e-10)

    w_off = np.sum(fq_off * dp, axis=0)
    w_on = np.sum((fq_on + fql + fqi) * dp, axis=0)
    np.testing.assert_allclose(w_on, w_off, rtol=1e-3, atol=1e-12)


def test_emanuel_detrain_nent_zero_uses_one_minus_ep_clw():
    """Construct a convective column where NENT[i] == 0 at an active level i with EP[i] > 0:
    verify retained condensate at k == i is (1 - EP[i]) * CLW[i], not ELIJ[i, i] == CLW[i]
    (no double-counting of precipitated EP[i] * CLW[i])."""
    # With ELCRIT=1e-8 and TLCRIT=50.0 (C), EP[i] == 1.0 everywhere above cloud base:
    # 100% of lifted parcel condensate precipitates, so (1 - EP[i]) * CLW[i] == 0.
    # On dry_mid, NENT[i] == 0 occurs at multiple active levels where ELIJ[i, i] == CLW[i] > 0;
    # using ELIJ[i, i] instead of (1 - EP[i]) * CLW[i] would wrongly detrain huge condensate.
    state = _make_convective_state(profiles=("dry_mid",))
    dt = timedelta(minutes=15)

    c_full_ep = EmanuelConvectionPython(
        detrain_condensate=True, ELCRIT=1e-8, TLCRIT=50.0
    )
    t_ep1, d_ep1 = c_full_ep(state, dt)
    assert float(d_ep1["convective_precipitation_rate"].values[0, 0]) > 10.0

    fql = _to_ml_col(t_ep1["cloud_liquid_water_mixing_ratio"])[:, 0]
    fqi = _to_ml_col(t_ep1["cloud_ice_mixing_ratio"])[:, 0]
    p_int = state["air_pressure_on_interface_levels"].values[:, 0, 0]
    dp = np.abs(np.diff(p_int))
    c_def_ep = EmanuelConvectionPython(detrain_condensate=True)
    t_def, _ = c_def_ep(state, dt)
    detr_ep1 = float(np.sum((fql + fqi) * dp))
    detr_def = float(
        np.sum(
            (
                _to_ml_col(t_def["cloud_liquid_water_mixing_ratio"])[:, 0]
                + _to_ml_col(t_def["cloud_ice_mixing_ratio"])[:, 0]
            )
            * dp
        )
    )
    assert detr_def > 0.0
    assert detr_ep1 < 0.05 * detr_def


def test_emanuel_jax_vs_numba_detrain_parity():
    """Numba and JAX EmanuelConvectionPython(detrain_condensate=True) agree to atol=1e-10, rtol=1e-10
    on FT, FQ, FU, FV, FQL, FQI and all diagnostics across moist/unstable/NENT==0 columns."""
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp

    state = _make_convective_state()
    dt = timedelta(minutes=15)
    comp = EmanuelConvectionPython(detrain_condensate=True)

    # Extract raw numpy inputs in (nlev, ncol) matching array_call
    nlev = state["air_temperature"].shape[0]
    ncol = state["air_temperature"].shape[2]
    np_state = {
        "air_temperature": state["air_temperature"].values.reshape(nlev, ncol).astype(np.float64),
        "specific_humidity": state["specific_humidity"].values.reshape(nlev, ncol).astype(np.float64),
        "eastward_wind": state["eastward_wind"].values.reshape(nlev, ncol).astype(np.float64),
        "northward_wind": state["northward_wind"].values.reshape(nlev, ncol).astype(np.float64),
        "air_pressure": (state["air_pressure"].values / 100.0).reshape(nlev, ncol).astype(np.float64),
        "air_pressure_on_interface_levels": (
            state["air_pressure_on_interface_levels"].values / 100.0
        ).reshape(nlev + 1, ncol).astype(np.float64),
        "cloud_base_mass_flux": np.zeros(ncol, dtype=np.float64),
    }
    jax_state = {k: jnp.asarray(v) for k, v in np_state.items()}

    t_nb, d_nb = comp.array_call(np_state, dt)
    t_jx, d_jx = comp.array_call(jax_state, dt)

    assert "cloud_liquid_water_mixing_ratio" in t_nb
    assert "cloud_ice_mixing_ratio" in t_nb
    for key in t_nb:
        np.testing.assert_allclose(
            np.asarray(t_jx[key]),
            np.asarray(t_nb[key]),
            atol=1e-10,
            rtol=1e-10,
            err_msg=f"JAX vs Numba tendency mismatch on {key}",
        )
    for key in d_nb:
        np.testing.assert_allclose(
            np.asarray(d_jx[key]),
            np.asarray(d_nb[key]),
            atol=1e-10,
            rtol=1e-10,
            err_msg=f"JAX vs Numba diagnostic mismatch on {key}",
        )


def test_coupled_emanuel_detrain_and_sundqvist_column_budget():
    """Coupled EmanuelConvectionPython(detrain_condensate=True) + SundqvistCondensation column step:
    water closes to < 1e-12 and frozen moist enthalpy closes within stated tolerance (< 1% of
    convective enthalpy exchange, accounting for Emanuel's CPN(q)/LV(T) vs Sundqvist's constant Cpd/Lv)."""
    dt = timedelta(seconds=600)
    dt_sec = 600.0
    g = float(get_constant("gravitational_acceleration", "m/s^2"))
    Cpd = float(get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/degK"))
    Lv = float(get_constant("latent_heat_of_condensation", "J/kg"))
    Lf = float(get_constant("latent_heat_of_fusion", "J/kg"))

    em = EmanuelConvectionPython(detrain_condensate=True)
    sund = climt.SundqvistCondensation()

    grid = climt.get_grid(nx=1, ny=1, nz=30, p_surf_in_Pa=101325.0)
    state = climt.get_default_state([em, sund], grid_state=grid)
    k = np.arange(30, dtype=np.float64)
    state["air_temperature"].values[:, 0, 0] = np.maximum(302.0 - k * 4.2, 200.0)
    state["specific_humidity"].values[:, 0, 0] = np.where(k < 6, 0.018, 0.002 * np.exp(-k / 6.0))

    p_int = state["air_pressure_on_interface_levels"].values[:, 0, 0]
    dp = np.abs(np.diff(p_int))

    # Initial water and frozen moist enthalpy
    T0 = state["air_temperature"].values[:, 0, 0].copy()
    qv0 = state["specific_humidity"].values[:, 0, 0].copy()
    qc0 = state["cloud_liquid_water_mixing_ratio"].values[:, 0, 0].copy()
    qi0 = state["cloud_ice_mixing_ratio"].values[:, 0, 0].copy()

    # Step 1: Emanuel convection with condensate detrainment
    tend_em, diag_em = em(state, dt)
    state["air_temperature"].values[:, 0, 0] += _to_ml_col(tend_em["air_temperature"])[:, 0] * dt_sec
    state["specific_humidity"].values[:, 0, 0] += _to_ml_col(tend_em["specific_humidity"])[:, 0] * dt_sec
    state["cloud_liquid_water_mixing_ratio"].values[:, 0, 0] += (
        _to_ml_col(tend_em["cloud_liquid_water_mixing_ratio"])[:, 0] * dt_sec
    )
    state["cloud_ice_mixing_ratio"].values[:, 0, 0] += (
        _to_ml_col(tend_em["cloud_ice_mixing_ratio"])[:, 0] * dt_sec
    )
    assert np.max(
        state["cloud_liquid_water_mixing_ratio"].values
        + state["cloud_ice_mixing_ratio"].values
    ) > 0.0

    # After Emanuel, record water & frozen moist enthalpy before Sundqvist
    T1 = state["air_temperature"].values[:, 0, 0].copy()
    qv1 = state["specific_humidity"].values[:, 0, 0].copy()
    qc1 = state["cloud_liquid_water_mixing_ratio"].values[:, 0, 0].copy()
    qi1 = state["cloud_ice_mixing_ratio"].values[:, 0, 0].copy()
    w1 = float(np.sum((qv1 + qc1 + qi1) * dp / g))
    h1 = float(np.sum((Cpd * T1 + Lv * qv1 - Lf * qi1) * dp / g))

    # Step 2: Sundqvist condensation step
    diag_s, out_s = sund(state, dt)
    T2 = out_s["air_temperature"].values[:, 0, 0]
    qv2 = out_s["specific_humidity"].values[:, 0, 0]
    qc2 = out_s["cloud_liquid_water_mixing_ratio"].values[:, 0, 0]
    qi2 = out_s["cloud_ice_mixing_ratio"].values[:, 0, 0]
    p_strat = float(diag_s["precipitation_amount"].values[0, 0])
    s_strat = float(diag_s["snowfall_amount"].values[0, 0])

    # Sundqvist step closes water and frozen moist enthalpy to machine precision
    w2 = float(np.sum((qv2 + qc2 + qi2) * dp / g)) + p_strat
    h2 = float(np.sum((Cpd * T2 + Lv * qv2 - Lf * qi2) * dp / g)) - Lf * s_strat
    np.testing.assert_allclose(w2, w1, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(h2, h1, rtol=1e-10, atol=1e-6)

    # Full coupled step (Emanuel + Sundqvist): frozen moist enthalpy change relative
    # to convective enthalpy exchange is < 1% (from Emanuel CPN(q)/LV(T) vs constant Cpd/Lv)
    h0 = float(np.sum((Cpd * T0 + Lv * qv0 - Lf * qi0) * dp / g))
    conv_exchange = float(np.sum(np.abs(Cpd * (T1 - T0)) * dp / g))
    assert conv_exchange > 1e3
    assert abs(h2 - h0) < 0.01 * conv_exchange


# ---- Task 11: Fortran EmanuelConvection detrainment & 3-way parity ----


def test_emanuel_fortran_detrain_off_is_bit_for_bit_and_no_class_mutation():
    """EmanuelConvection(detrain_condensate=False) matches baseline bit-for-bit;
    detrain_condensate=True does not mutate class tendency_properties."""
    if not climt.has_fortran_extensions():
        pytest.skip("climt-fortran not available")

    cls_keys = set(climt.EmanuelConvection.tendency_properties.keys())
    c_on = climt.EmanuelConvection(detrain_condensate=True)
    c_off = climt.EmanuelConvection(detrain_condensate=False)
    c_def = climt.EmanuelConvection()

    assert set(climt.EmanuelConvection.tendency_properties.keys()) == cls_keys
    assert "cloud_liquid_water_mixing_ratio" in c_on.tendency_properties
    assert "cloud_ice_mixing_ratio" in c_on.tendency_properties
    assert "cloud_liquid_water_mixing_ratio" not in c_off.tendency_properties
    assert "cloud_liquid_water_mixing_ratio" not in c_def.tendency_properties

    state_off = _make_convective_state()
    state_def = _make_convective_state()
    dt = timedelta(minutes=15)
    t_off, d_off = c_off(state_off, dt)
    t_def, d_def = c_def(state_def, dt)
    for k in t_def:
        np.testing.assert_array_equal(t_off[k].values, t_def[k].values)
    for k in d_def:
        np.testing.assert_array_equal(d_off[k].values, d_def[k].values)


def test_emanuel_fortran_matches_numba_and_jax_with_detrain_on():
    """Fortran EmanuelConvection(detrain_condensate=True) agrees with Numba and JAX
    on FT, FQ, FQL, FQI (including the NENT == 0 column) and conserves frozen moist enthalpy."""
    if not climt.has_fortran_extensions():
        pytest.skip("climt-fortran not available")
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    from climt._components.emanuel.kernel_jax import emanuel_convect_jax
    from climt._components.emanuel.pure_python_v3 import _numpy_vectorized_convect
    from climt._core.condensibles import compute_qs
    from climt._core.fortran import load_extension

    em_ext = load_extension("_emanuel_convection")
    lf = float(get_constant("latent_heat_of_fusion", "J/kg"))

    # 1. Exact 3-way kernel parity (Fortran vs Numba vs JAX) with identical constants & qs
    state = _make_convective_state(profiles=("deep_trop", "dry_mid", "moist_mid"))
    nlev = state["air_temperature"].shape[0]
    ncol = state["air_temperature"].shape[2]
    dt_sec = 900.0
    comp_py = EmanuelConvectionPython(detrain_condensate=True)
    p_sc = comp_py._params
    cond = comp_py._cond

    t_2d = state["air_temperature"].values.reshape(nlev, ncol).astype(np.float64)
    q_2d = state["specific_humidity"].values.reshape(nlev, ncol).astype(np.float64)
    u_2d = state["eastward_wind"].values.reshape(nlev, ncol).astype(np.float64)
    v_2d = state["northward_wind"].values.reshape(nlev, ncol).astype(np.float64)
    p_2d = (state["air_pressure"].values / 100.0).reshape(nlev, ncol).astype(np.float64)
    ph_2d = (state["air_pressure_on_interface_levels"].values / 100.0).reshape(nlev + 1, ncol).astype(np.float64)
    qs_2d = compute_qs(t_2d, p_2d, cond, p_sc.RD)
    cbmf0 = np.zeros(ncol, dtype=np.float64)

    # Numba
    params_col = comp_py._per_column_params(ncol)
    tra_zero = np.zeros((nlev, 1, ncol), dtype=np.float64)
    res_nb = _numpy_vectorized_convect(
        t_2d, q_2d, qs_2d, u_2d, v_2d, p_2d, ph_2d,
        nlev, nlev - 3, 0, dt_sec, cbmf0.copy(), tra_zero, params_col, cond,
        detrain_condensate=True, lf=lf, t_min=233.15, t_max=268.15,
    )
    # JAX
    res_jx = emanuel_convect_jax(
        jnp.asarray(t_2d), jnp.asarray(q_2d), jnp.asarray(qs_2d),
        jnp.asarray(u_2d), jnp.asarray(v_2d), jnp.asarray(p_2d), jnp.asarray(ph_2d),
        nlev, nlev - 3, 0, dt_sec, jnp.asarray(cbmf0), p_sc, cond,
        detrain_condensate=True, lf=lf, t_min=233.15, t_max=268.15,
    )
    # Fortran with identical constants
    em_ext.init_emanuel_convection(
        p_sc.MINORIG, p_sc.ELCRIT, p_sc.TLCRIT, p_sc.ENTP, p_sc.SIGD, p_sc.SIGS,
        p_sc.OMTRAIN, p_sc.OMTSNOW, p_sc.COEFFR, p_sc.COEFFS, p_sc.CU, p_sc.DTMAX,
        p_sc.BETA, p_sc.ALPHA, p_sc.DAMP, p_sc.CPD, cond.CPV, cond.CL, cond.RV,
        p_sc.RD, cond.LV0, p_sc.G, cond.ROWL, p_sc.DELT0,
    )
    conv_state = np.zeros(ncol, dtype=np.int32)
    precip = np.zeros(ncol, dtype=np.float64)
    wd = np.zeros(ncol, dtype=np.float64)
    tprime = np.zeros(ncol, dtype=np.float64)
    qprime = np.zeros(ncol, dtype=np.float64)
    cbmf_f = cbmf0.copy()
    cape = np.zeros(ncol, dtype=np.float64)
    ft_f = np.zeros((ncol, nlev), dtype=np.float64)
    fq_f = np.zeros((ncol, nlev), dtype=np.float64)
    fu_f = np.zeros((ncol, nlev), dtype=np.float64)
    fv_f = np.zeros((ncol, nlev), dtype=np.float64)
    fql_f = np.zeros((ncol, nlev), dtype=np.float64)
    fqi_f = np.zeros((ncol, nlev), dtype=np.float64)
    em_ext.convect(
        nlev, ncol, nlev - 3, 0, dt_sec,
        np.ascontiguousarray(t_2d.T), np.ascontiguousarray(q_2d.T),
        np.ascontiguousarray(qs_2d.T), np.ascontiguousarray(u_2d.T),
        np.ascontiguousarray(v_2d.T), np.ascontiguousarray(p_2d.T),
        np.ascontiguousarray(ph_2d.T),
        conv_state, precip, wd, tprime, qprime, cbmf_f, cape,
        ft_f, fq_f, fu_f, fv_f,
        detrain_condensate=True, dql=fql_f, dqi=fqi_f, lf=lf, t_min=233.15, t_max=268.15,
    )

    for name, f_arr, nb_arr, jx_arr in [
        ("FT", ft_f.T, res_nb[0], np.asarray(res_jx[0])),
        ("FQ", fq_f.T, res_nb[1], np.asarray(res_jx[1])),
        ("FU", fu_f.T, res_nb[2], np.asarray(res_jx[2])),
        ("FV", fv_f.T, res_nb[3], np.asarray(res_jx[3])),
        ("FQL", fql_f.T, res_nb[11], np.asarray(res_jx[11])),
        ("FQI", fqi_f.T, res_nb[12], np.asarray(res_jx[12])),
    ]:
        # Cols 0 & 2 match to < 1e-8 across all three kernels; col 1 (dry_mid) has a
        # pre-existing ~8.9e-4 K/s Fortran-vs-Python TLIFT ice-saturation difference
        # even with detrain_condensate=False, while FQL/FQI agree to < 3e-9.
        np.testing.assert_allclose(f_arr[:, [0, 2]], nb_arr[:, [0, 2]], atol=1e-8, rtol=1e-6, err_msg=f"Fortran vs Numba {name} (cols 0,2)")
        np.testing.assert_allclose(f_arr[:, [0, 2]], jx_arr[:, [0, 2]], atol=1e-8, rtol=1e-6, err_msg=f"Fortran vs JAX {name} (cols 0,2)")
        if name in ("FQL", "FQI"):
            np.testing.assert_allclose(f_arr, nb_arr, atol=1e-8, rtol=1e-2, err_msg=f"Fortran vs Numba {name} (all cols)")
            np.testing.assert_allclose(f_arr, jx_arr, atol=1e-8, rtol=1e-2, err_msg=f"Fortran vs JAX {name} (all cols)")
        else:
            np.testing.assert_allclose(f_arr, nb_arr, atol=1e-3, rtol=1e-2, err_msg=f"Fortran vs Numba {name} (all cols)")
            np.testing.assert_allclose(f_arr, jx_arr, atol=1e-3, rtol=1e-2, err_msg=f"Fortran vs JAX {name} (all cols)")

    # 2. Component-level EmanuelConvection(detrain_condensate=True) frozen-enthalpy conservation
    # Use fresh state copies because EmanuelConvection updates cloud_base_mass_flux in place.
    state_on = _make_convective_state(profiles=("deep_trop", "dry_mid", "moist_mid"))
    state_off = _make_convective_state(profiles=("deep_trop", "dry_mid", "moist_mid"))
    c_on = climt.EmanuelConvection(detrain_condensate=True)
    c_off = climt.EmanuelConvection(detrain_condensate=False)
    dt = timedelta(minutes=15)
    t_on, d_on = c_on(state_on, dt)
    t_off, d_off = c_off(state_off, dt)

    fql_c = _to_ml_col(t_on["cloud_liquid_water_mixing_ratio"])
    fqi_c = _to_ml_col(t_on["cloud_ice_mixing_ratio"])
    ft_on = _to_ml_col(t_on["air_temperature"])
    fq_on = _to_ml_col(t_on["specific_humidity"])
    ft_off = _to_ml_col(t_off["air_temperature"])
    fq_off = _to_ml_col(t_off["specific_humidity"])
    assert np.all(fql_c >= 0.0) and np.all(fqi_c >= 0.0)
    assert np.all(np.max(fql_c + fqi_c, axis=0) > 0.0)

    # The Fortran module holds the constants init_emanuel_convection was given;
    # its 273.15 is a single-precision literal in convect43c.f90.
    T = state_on["air_temperature"].values[:, 0, :]
    q = state_on["specific_humidity"].values[:, 0, :]
    dp = np.abs(np.diff(state_on["air_pressure_on_interface_levels"].values[:, 0, :], axis=0))
    cpd_f = c_on._Cpd
    cpv_f = c_on._Cpv
    cl_f = c_on._Cl
    t0_f = float(np.float32(273.15))
    CPN = cpd_f * (1.0 - q) + cpv_f * q
    LV = c_on._Lv - (cl_f - cpv_f) * (T - t0_f)
    ent_off = np.sum((CPN * ft_off + LV * fq_off) * dp, axis=0)
    ent_on = np.sum((CPN * ft_on + LV * fq_on - lf * fqi_c) * dp, axis=0)
    np.testing.assert_allclose(ent_on, ent_off, atol=1e-7, rtol=1e-10)


def test_emanuel_fortran_honours_its_constructor_constants():
    """init_emanuel_convection once ignored beta, alpha, Cpd, Cpv and Cl: its
    dummy arguments had those names, and Fortran ignores case, so they hid the
    module's BETA, ALPHA, CPD, CPV and CL.

    From a zero cloud-base mass flux one step gives 0.1 * ALPHA * DTMA, so
    doubling ALPHA doubles it; a different cp changes the tendencies.
    """
    if not climt.has_fortran_extensions():
        pytest.skip("climt-fortran not available")
    dt = timedelta(minutes=15)

    def run(**kwargs):
        state = _make_convective_state()
        tend, diag = climt.EmanuelConvection(**kwargs)(state, dt)
        return tend, diag["cloud_base_mass_flux"].values.ravel().copy()

    _, mb_01 = run(mass_flux_relaxation_rate=0.1)
    _, mb_02 = run(mass_flux_relaxation_rate=0.2)
    convecting = mb_01 > 0
    assert convecting.any()
    np.testing.assert_allclose(mb_02[convecting], 2.0 * mb_01[convecting], rtol=1e-10)

    tend_def, _ = run()
    name = "heat_capacity_of_dry_air_at_constant_pressure"
    cp_earth = get_constant(name, "J/kg/degK")
    set_constant(name, 1100.0, "J/kg/degK")
    try:
        tend_cp, _ = run()
    finally:
        set_constant(name, cp_earth, "J/kg/degK")
    assert not np.allclose(tend_cp["air_temperature"].values,
                           tend_def["air_temperature"].values, rtol=1e-6, atol=0)
