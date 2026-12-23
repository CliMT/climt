"""Minor gases (O3, CH4, N2O) stored apart in a CORK LW table, at runtime amounts."""
import numpy as np
import pytest

from climt._components.cork.optics import minor_gases as mg
from climt._components.cork.optics.correlated_k import load_k_table

GASES = ("O3", "CH4", "N2O")


def _with_minor(table, bands=None, scale=1.0):
    """The shipped Earth table plus synthetic minor gases: k ~ the main k
    reordered (another order of g: not correlated with it), per kg of gas."""
    t = dict(table)
    k = np.asarray(table["k_coefficients"], dtype=np.float64)[0, :, :, :, :, 3, 2]
    nb = k.shape[0]
    mk = np.stack([np.roll(k, s, axis=1) * scale * f for s, f in ((1, 5e2), (2, 3e3), (3, 1e3))])
    mask = np.zeros((3, nb), dtype=np.int8)
    for ig, b in enumerate(bands if bands is not None else [range(nb)] * 3):
        mask[ig, list(b)] = 1
    mk = mk * mask[:, :, None, None, None]
    t["minor_k_coefficients"] = mk.astype(np.float32)
    t["minor_gas_band_mask"] = mask
    t["minor_gas_names"] = np.asarray(",".join(GASES))
    return t


@pytest.fixture(scope="module")
def table_paths(tmp_path_factory):
    base = load_k_table("earth_low_res_lw")
    d = tmp_path_factory.mktemp("minor")
    paths = {}
    for name, t in (("all", _with_minor(base)),
                    ("some", _with_minor(base, bands=[[8], [10, 11], [3, 10]]))):
        p = d / f"{name}.npz"
        np.savez(p, **t)
        paths[name] = str(p)
    return paths


def _run(table, amounts, nlev=20, ncol=3, as_jax=False):
    from climt import get_default_state, get_grid
    from climt._components.cork import CorkLongwaveRadiation
    comp = CorkLongwaveRadiation(optics="correlated_k", table=table)
    state = get_default_state([comp], grid_state=get_grid(nx=ncol, ny=1, nz=nlev))
    for gas, a in amounts.items():
        name = mg.MINOR_GAS_STATE_NAME[gas]
        state[name].values[:] = a
    if as_jax:
        import jax.numpy as jnp
        from climt._core.util import numpy_version_of
        raw = {k: v for k, v in numpy_version_of(state).items()}
        s = {}
        for qname, prop in comp.input_properties.items():
            alias = prop.get("alias", qname)
            s[alias] = jnp.asarray(raw[qname])
        tend, diag = comp.array_call(s)
        return np.asarray(diag["upwelling_longwave_flux_in_air"]), np.asarray(tend["T"])
    _, diag = comp(state)
    return diag["upwelling_longwave_flux_in_air"].values, diag["air_temperature_tendency_from_longwave"].values


def test_rorr_without_the_gas_is_the_main_optical_depth():
    rng = np.random.default_rng(1)
    w = np.array([0.3, 0.45, 0.2, 0.05])
    main = np.sort(rng.lognormal(0, 2, (4, 7, 5)), axis=0)
    out = mg.overlap_rorr(np, main, np.zeros_like(main), w)
    np.testing.assert_allclose(out, main, rtol=1e-12)


def test_rorr_of_a_grey_gas_adds_it_to_every_g_point():
    rng = np.random.default_rng(2)
    w = np.array([0.45, 0.45, 0.1])
    main = np.sort(rng.lognormal(0, 2, (3, 6)), axis=0)
    out = mg.overlap_rorr(np, main, np.full_like(main, 0.7), w)
    np.testing.assert_allclose(out, main + 0.7, rtol=1e-12)


def test_rorr_keeps_the_band_mean_optical_depth():
    """Random overlap keeps Σ w τ: each sum's weight lands in exactly one place."""
    rng = np.random.default_rng(3)
    w = np.array([0.2, 0.5, 0.3])
    main = np.sort(rng.lognormal(0, 1, (3, 8)), axis=0)
    gas = np.sort(rng.lognormal(0, 1, (3, 8)), axis=0)
    out = mg.overlap_rorr(np, main, gas, w)
    np.testing.assert_allclose((w[:, None] * out).sum(0),
                               (w[:, None] * main).sum(0) + (w[:, None] * gas).sum(0), rtol=1e-12)
    assert np.all(np.diff(out, axis=0) >= 0)


def test_old_tables_ask_for_no_minor_gas():
    from climt._components.cork import CorkLongwaveRadiation
    comp = CorkLongwaveRadiation(optics="correlated_k", table="earth_low_res_lw")
    assert not any(n in comp.input_properties for n in mg.MINOR_GAS_STATE_NAME.values())


def test_table_with_gases_asks_for_them(table_paths):
    from climt._components.cork import CorkLongwaveRadiation
    comp = CorkLongwaveRadiation(optics="correlated_k", table=table_paths["all"])
    for gas in GASES:
        assert comp.input_properties[mg.MINOR_GAS_STATE_NAME[gas]]["units"] == "mole/mole"


@pytest.mark.parametrize("which", ["all", "some"])
def test_zero_amounts_give_the_fluxes_of_the_table_without(table_paths, which):
    up0, q0 = _run("earth_low_res_lw", {})
    up, q = _run(table_paths[which], {g: 0.0 for g in GASES})
    np.testing.assert_array_equal(up, up0)
    np.testing.assert_array_equal(q, q0)


@pytest.mark.parametrize("gas", GASES)
def test_more_gas_lowers_the_olr(table_paths, gas):
    base = {"O3": 3e-7, "CH4": 1.8e-6, "N2O": 3.2e-7}
    up1, _ = _run(table_paths["all"], base)
    up2, _ = _run(table_paths["all"], {**base, gas: 2 * base[gas]})
    up0, _ = _run(table_paths["all"], {**base, gas: 0.0})
    assert np.all(up2[-1] < up1[-1]) and np.all(up1[-1] < up0[-1])


def test_masked_bands_are_untouched(table_paths):
    """A gas stored in some bands changes only those bands' fluxes."""
    from climt import get_default_state, get_grid
    from climt._components.cork import CorkLongwaveRadiation
    amounts = {"O3": 3e-7, "CH4": 1.8e-6, "N2O": 3.2e-7}
    out = {}
    for name, table in (("none", "earth_low_res_lw"), ("some", table_paths["some"])):
        comp = CorkLongwaveRadiation(optics="correlated_k", table=table)
        state = get_default_state([comp], grid_state=get_grid(nx=2, ny=1, nz=20))
        for gas, a in amounts.items():
            if mg.MINOR_GAS_STATE_NAME[gas] in state:
                state[mg.MINOR_GAS_STATE_NAME[gas]].values[:] = a
        out[name] = comp(state)[1]["upwelling_longwave_flux_in_air_per_band"].values
    changed = np.abs(out["some"] - out["none"]).max(axis=(0, 1, 2)) > 1e-9
    assert set(np.flatnonzero(changed)) == {3, 8, 10, 11}


def test_jax_matches_numpy(table_paths):
    pytest.importorskip("jax")
    import jax
    jax.config.update("jax_enable_x64", True)
    amounts = {"O3": 3e-7, "CH4": 1.8e-6, "N2O": 3.2e-7}
    up_np, q_np = _run(table_paths["all"], amounts)
    up_jx, q_jx = _run(table_paths["all"], amounts, as_jax=True)
    np.testing.assert_allclose(up_jx.reshape(up_np.shape), up_np, rtol=1e-9, atol=1e-9)
    np.testing.assert_allclose(q_jx.reshape(q_np.shape) * 86400.0, q_np, rtol=1e-9, atol=1e-12)


def test_jax_gradient_through_a_minor_gas(table_paths):
    pytest.importorskip("jax")
    import jax
    import jax.numpy as jnp
    jax.config.update("jax_enable_x64", True)
    from climt._components.cork.optics.minor_gases import overlap_rorr
    w = np.array([0.45, 0.45, 0.1])
    main = jnp.array([[0.1, 0.2], [1.0, 2.0], [10.0, 30.0]])

    def f(a):
        out = overlap_rorr(jnp, main, a * jnp.array([[0.0, 0.1], [0.5, 0.3], [3.0, 1.0]]), w)
        return jnp.sum(jnp.exp(-out) * jnp.asarray(w)[:, None])

    g = jax.grad(f)(1.0)
    assert np.isfinite(g) and g < 0


def test_recipe_minor_gases_parse_and_refuse(tmp_path):
    from scripts.spectral.recipe import load
    base = '''format = "cork"
kind = "lw"
name = "t"
[bands]
edges_cm1 = [10.0, 500.0, 980.0, 1080.0, 1400.0]
[lines.H2O]
cutoff_cm1 = 25.0
[lines.CO2]
cutoff_cm1 = 100.0
{extra_lines}
[cork]
ngpt = 2
dnu_cm1 = 0.1
background_gas = "air"
composition = {{}}
T_grid_K = [200.0, 300.0]
p_grid_Pa = [100.0, 1.0e5]
h2o_vmr_grid = [1e-6, 1e-2]
co2_vmr_grid = [1e-4, 1e-3]
minor_gases = {minor}
'''
    o3 = "[lines.O3]\ncutoff_cm1 = 100.0"

    def write(minor, extra_lines=o3):
        p = tmp_path / "r.toml"
        p.write_text(base.format(minor=minor, extra_lines=extra_lines))
        return str(p)

    r = load(write("{O3 = [[500.0, 1400.0]]}"))
    assert r.minor_gases == {"O3": [1, 2, 3]} and list(r.lines) == ["H2O", "CO2"]
    assert list(r.minor_lines) == ["O3"]
    with pytest.raises(ValueError, match="band edge"):
        load(write("{O3 = [[600.0, 1080.0]]}"))
    with pytest.raises(ValueError, match="runtime takes only"):
        load(write("{CO = [[500.0, 980.0]]}", "[lines.CO]\ncutoff_cm1 = 25.0"))
    with pytest.raises(ValueError, match=r"no \[lines.O3\]"):
        load(write("{O3 = [[500.0, 980.0]]}", ""))

    dry = base.replace("h2o_vmr_grid = [1e-6, 1e-2]\nco2_vmr_grid = [1e-4, 1e-3]\n", "").replace(
        "[lines.H2O]\ncutoff_cm1 = 25.0\n[lines.CO2]\ncutoff_cm1 = 100.0\n", "")
    p = tmp_path / "dry.toml"
    p.write_text(dry.format(minor="{O3 = [[500.0, 980.0]]}", extra_lines=o3))
    r = load(str(p))
    assert r.minor_gases == {"O3": [1]} and r.lines == {} and r.h2o_vmr_grid is None
    p.write_text(dry.replace('"air"', '"none"').format(minor="{O3 = [[500.0, 980.0]]}",
                                                       extra_lines=o3))
    with pytest.raises(ValueError, match="no air: give background_gas or composition"):
        load(str(p))


def test_append_minor_gases_round_trip(tmp_path):
    pytest.importorskip("scipy")
    from scripts.spectral.cork.netcdf_writer import append_minor_gases, write_lw_table
    nb, ng, nT, nP, nX, nC = 2, 3, 2, 3, 2, 2
    rng = np.random.default_rng(0)
    src = tmp_path / "src.nc"
    write_lw_table(str(src), k_coefficients=rng.random((1, nb, ng, nT, nP, nX, nC)),
                   gpoint_weights=np.full((nb, ng), 1 / 3), T_grid=[200.0, 300.0],
                   log_p_grid=np.log([1e2, 1e4, 1e5]), band_edges=[10.0, 500.0, 1000.0],
                   planck_fraction=np.full((nb, ng, nT), 0.5), h2o_vmr_grid=[1e-6, 1e-2],
                   co2_vmr_grid=[1e-4, 1e-3], attrs={"k_interpolation": "log"})
    k = rng.random((2, nb, ng, nT, nP))
    mask = np.array([[1, 0], [1, 1]], dtype=np.int8)
    out = tmp_path / "out.nc"
    append_minor_gases(str(src), str(out), (["O3", "CH4"], k * mask[:, :, None, None, None], mask))
    a, b = load_k_table(str(src)), load_k_table(str(out))
    for name in a:
        np.testing.assert_array_equal(np.asarray(a[name]), np.asarray(b[name]))
    assert mg.minor_gas_names(b) == ["O3", "CH4"]
    np.testing.assert_array_equal(mg.band_mask(b), mask.astype(bool))
    np.testing.assert_allclose(b["minor_k_coefficients"], k * mask[:, :, None, None, None], rtol=1e-6)


def test_numba_kernel_matches_the_array_rule():
    rng = np.random.default_rng(4)
    for w in (np.array([0.45, 0.45, 0.1]), np.polynomial.legendre.leggauss(8)[1] / 2):
        n = w.size
        main = rng.lognormal(0, 2, (2, n, 50))         # not sorted in g: as in real layers
        gas = rng.lognormal(-1, 2, (3, n, 50))
        gas[0, :, :5] = 0.0
        pairs = [0, 1, 1]                               # band of each (gas, band) pair
        ref = [main[0], main[1]]
        for p, b in enumerate(pairs):
            ref[b] = mg.overlap_rorr(np, ref[b], gas[p], w)
        out = main.copy()
        ws = np.stack([w, w])
        mg._overlap_rorr_kernel(out, gas, np.array(pairs), ws,
                                np.concatenate((np.zeros((2, 1)), np.cumsum(ws, 1)), 1))
        np.testing.assert_allclose(out, np.stack(ref), rtol=1e-12, atol=1e-14)
