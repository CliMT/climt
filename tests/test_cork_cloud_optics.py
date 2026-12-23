"""Cloud optics for CORK, from SOCRATES's scattering data."""

import importlib.util
import os
import pathlib
import re

import numpy as np
import pytest
import sympl

import climt
from tests.release_tables import needs_release_table

REPO = pathlib.Path(__file__).resolve().parents[1]
SOCRATES = os.environ.get("SOCRATES_SRC", "")

CF = "cloud_area_fraction_in_atmosphere_layer"
LWP = "mass_content_of_cloud_liquid_water_in_atmosphere_layer"
IWP = "mass_content_of_cloud_ice_in_atmosphere_layer"
R_LIQ = "cloud_water_droplet_radius"
D_ICE = "cloud_ice_particle_size"
TAU_LW = "longwave_optical_thickness_due_to_cloud"
TAU_SW = "shortwave_optical_thickness_due_to_cloud"
SSA = "single_scattering_albedo_due_to_cloud"
G = "cloud_asymmetry_parameter"


def builder():
    spec = importlib.util.spec_from_file_location(
        "build_cloud_table", REPO / "scripts/cork_cloud_optics/build_table.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


LOWER = "longwave_band_lower_wavenumber"
UPPER = "longwave_band_upper_wavenumber"


def arrays(cf=1.0, lwp=0.1, iwp=0.0, r=10.0, d=25.0, shape=(1, 1)):
    values = {CF: cf, LWP: lwp, IWP: iwp, R_LIQ: r, D_ICE: d}
    out = {name: np.full(shape, value, dtype=float)
           for name, value in values.items()}
    return {**out, **unknown_bands(shape[1:])}


def unknown_bands(columns, nband=14):
    """The radiation's band edges as the default state has them without one."""
    return {name: np.full((nband,) + tuple(columns), np.nan)
            for name in (LOWER, UPPER)}


def optics(**kwargs):
    component = climt.CorkCloudOptics(table="earth_default_cloud_optics")
    return component.array_call(arrays(**kwargs))


def visible_band():
    """Index of the 14000-30000 cm-1 band."""
    return 2


def test_clear_sky_gives_zero_optical_depth():
    out = optics(cf=0.0, lwp=0.1, iwp=0.02)
    np.testing.assert_array_equal(out[TAU_SW], 0.0)
    np.testing.assert_array_equal(out[TAU_LW], 0.0)


def test_overcast_gives_in_cloud_optical_depth():
    from climt._components.cork.optics.correlated_k import load_k_table

    table = np.load(
        REPO / "climt/_data/cork/cloud_optics/earth_default_cloud_optics.npz")
    r = 9e-6  # a table radius
    i = np.argmin(abs(table["droplet_radius"] - r))
    out = optics(cf=1.0, lwp=0.1, r=9.0)
    np.testing.assert_allclose(
        out[TAU_SW][0, 0],
        0.1 * table["liquid_shortwave_mass_extinction_coefficient"][:, i],
        rtol=1e-12)
    np.testing.assert_allclose(
        out[TAU_LW][0, 0],
        0.1 * table["liquid_longwave_mass_absorption_coefficient"][:, i],
        rtol=1e-12)
    np.testing.assert_allclose(
        out[SSA][0, 0],
        table["liquid_shortwave_single_scattering_albedo"][:, i], rtol=1e-12)
    for region in ("shortwave", "longwave"):
        np.testing.assert_array_equal(
            table[f"{region}_band_wavenumber_limits"],
            load_k_table(f"earth_low_res_{region[0]}w")[
                "band_wavenumber_limits"])


def test_partial_cloud_overlap():
    full, half = optics(cf=1.0), optics(cf=0.5)
    np.testing.assert_allclose(half[TAU_SW], full[TAU_SW] * 0.5 ** 1.5,
                               rtol=1e-12)
    emissivity = 1.0 - np.exp(-1.66 * full[TAU_LW])
    np.testing.assert_allclose(1.0 - np.exp(-1.66 * half[TAU_LW]),
                               0.5 * emissivity, rtol=1e-12)


def test_visible_optical_depth_is_geometric_limit():
    tau = optics(lwp=0.1, r=10.0)[TAU_SW][0, 0, visible_band()]
    assert abs(tau / (3 * 0.1 / (2 * 1000.0 * 10e-6)) - 1.0) < 0.1


def test_ice_size_conversion():
    from climt._components.socrates._column import _ICE_SIZE_TO_DE

    table = np.load(
        REPO / "climt/_data/cork/cloud_optics/earth_default_cloud_optics.npz")
    de = table["ice_dimension_shortwave"]
    d_ice = de[5] / (_ICE_SIZE_TO_DE * 1e-6)
    out = optics(lwp=0.0, iwp=0.02, d=d_ice)
    np.testing.assert_allclose(
        out[TAU_SW][0, 0],
        0.02 * table["ice_shortwave_mass_extinction_coefficient"][:, 5],
        rtol=1e-12)


def test_sizes_are_clipped_to_the_table():
    np.testing.assert_array_equal(optics(r=0.1)[TAU_SW],
                                  optics(r=1.5)[TAU_SW])
    np.testing.assert_array_equal(optics(r=500.0)[TAU_LW],
                                  optics(r=50.0)[TAU_LW])


def test_bounds():
    component = climt.CorkCloudOptics(table="earth_default_cloud_optics")
    n = 60
    state = arrays(cf=0.7, lwp=0.05, iwp=0.05, shape=(n, 1))
    state[R_LIQ] = np.linspace(0.5, 80.0, n)[:, None]
    state[D_ICE] = np.linspace(1.0, 400.0, n)[:, None]
    for lwp, iwp in ((0.05, 0.0), (0.0, 0.05), (0.05, 0.05), (0.0, 0.0)):
        state[LWP][:] = lwp
        state[IWP][:] = iwp
        out = component.array_call(state)
        assert np.all(out[TAU_SW] >= 0) and np.all(out[TAU_LW] >= 0)
        assert np.all((out[SSA] >= 0) & (out[SSA] <= 1))
        assert np.all((out[G] >= 0) & (out[G] < 1))
    assert out[TAU_SW].shape == (n, 1, 3)
    assert out[TAU_LW].shape == (n, 1, 14)


def test_other_bands_and_overlap_raise():
    with pytest.raises(ValueError, match="band"):
        climt.CorkCloudOptics(shortwave=[[100.0, 200.0]])
    with pytest.raises(ValueError, match="band"):
        climt.CorkCloudOptics(longwave=[[100.0, 200.0]])
    with pytest.raises(ValueError, match="overlap"):
        climt.CorkCloudOptics(overlap="random")


def test_jax_matches_numpy():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp

    component = climt.CorkCloudOptics(table="earth_default_cloud_optics")
    rng = np.random.default_rng(0)
    state = {name: value * rng.random(value.shape)
             for name, value in arrays(shape=(5, 3), lwp=0.3, iwp=0.1,
                                       r=40.0, d=150.0).items()}
    state[CF][0] = 0.0
    state[CF][1] = 1.0
    state[LWP][2] = state[IWP][2] = 0.0
    expected = component.array_call(state)
    got = component.array_call(
        {name: jnp.asarray(value) for name, value in state.items()})
    for name in expected:
        assert isinstance(got[name], jax.Array)
        np.testing.assert_allclose(got[name], expected[name], rtol=1e-12,
                                   atol=0)


@pytest.mark.parametrize("cf", [0.0, 1.0])
@pytest.mark.parametrize("water", [0.0, 0.1, 100.0])
def test_gradient_finite_at_zero_and_full_cloud(cf, water):
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp

    component = climt.CorkCloudOptics(table="earth_default_cloud_optics")
    names = [CF, LWP, IWP, R_LIQ, D_ICE]
    state = arrays(cf=cf, lwp=water, iwp=water)
    values = [jnp.asarray(state[name]) for name in names]

    for output in (TAU_SW, TAU_LW, SSA, G):
        grads = jax.grad(
            lambda *v: component.array_call(
                {**state, **dict(zip(names, v))})[output].sum(),
            argnums=range(5))(*values)
        assert all(np.all(np.isfinite(g)) for g in grads), output


def column_fluxes(cloud_levels=None, lwp=0.0, iwp=0.0):
    components = [
        climt.CorkCloudOptics(table="earth_default_cloud_optics"),
        climt.CorkLongwaveRadiation(optics="correlated_k",
                                    table="earth_low_res_lw"),
        climt.CorkShortwaveRadiation(optics="correlated_k",
                                     table="earth_low_res_sw")]
    state = climt.get_default_state(
        components, grid_state=climt.get_grid(nx=1, ny=1, nz=30))
    p = state["air_pressure"].values[:, 0, 0]
    temperature = np.maximum(288.0 * (p / 1e5) ** 0.19, 210.0)
    state["air_temperature"].values[:, 0, 0] = temperature
    state["surface_temperature"].values[:] = 288.0
    state["specific_humidity"].values[:, 0, 0] = 0.008 * (p / 1e5) ** 3 + 3e-6
    if cloud_levels is not None:
        k = np.argmin(abs(p - cloud_levels))
        state[CF].values[k] = 1.0
        state[LWP].values[k] = lwp
        state[IWP].values[k] = iwp
    state.update(components[0](state))
    lw = components[1](state)[1]
    sw = components[2](state)[1]
    return (float(lw["upwelling_longwave_flux_in_air"][-1].values.item()),
            float(sw["upwelling_shortwave_flux_in_air"][-1].values.item()))


def test_low_cloud_raises_albedo_high_cloud_lowers_olr():
    olr, reflected = column_fluxes()
    low_olr, low_reflected = column_fluxes(8.5e4, lwp=0.1)
    high_olr, high_reflected = column_fluxes(2.5e4, iwp=0.02)
    assert low_reflected > reflected + 100.0
    assert high_olr < olr - 20.0
    assert olr - low_olr < olr - high_olr


# --- GA9 -----------------------------------------------------------------

def ga9_blocks(path, block_type, particle_type):
    """Return (band wavenumber limits, {band: fit parameters}) of a GA9 file."""
    text = open(path).read()
    sections = text.split("*BLOCK:")
    limits, fits = [], {}
    for section in sections:
        head = section.split("\n", 1)[0]
        if re.match(r"\s*TYPE =\s*1:", head):
            for line in section.split("\n"):
                fields = line.split()
                if len(fields) == 3 and fields[0].isdigit():
                    low, high = float(fields[1]), float(fields[2])
                    limits.append([0.01 / high, 0.01 / low])
        if (re.match(rf"\s*TYPE =\s*{block_type}:", head)
                and re.search(rf"Type number of [a-z ]+=\s*{particle_type}\n",
                              section)):
            for part in re.split(r"Band =", section)[1:]:
                numbers = part.split("*END")[0].split()
                fits[int(numbers[0]) - 1] = np.array(
                    [float(x) for x in numbers[3:]])
    return np.array(limits), fits


def pade_2(p, r):
    """SOCRATES droplet scheme 5 (opt_prop_pade_2_mod.F90)."""
    k = ((p[0] + r * (p[1] + r * p[2]))
         / (1 + r * (p[3] + r * (p[4] + r * p[5]))))
    coalbedo = ((p[6] + r * (p[7] + r * p[8]))
                / (1 + r * (p[9] + r * p[10])))
    g = ((p[11] + r * (p[12] + r * p[13]))
         / (1 + r * (p[14] + r * p[15])))
    return k, 1 - coalbedo, g


def fu_phf(p, d):
    """SOCRATES ice scheme 12 (opt_prop_fu_phf_mod.F90)."""
    x = p[3] / d
    k = (p[2] * x + p[1]) * x + p[0]
    x = d / p[8]
    coalbedo = p[4] + x * (p[5] + x * (p[6] + x * p[7]))
    x = d / p[13]
    g = p[9] + x * (p[10] + x * (p[11] + x * p[12]))
    return k, 1 - coalbedo, g


def ga9_differences(phase, region):
    """|ours - GA9| against size: relative k (absorption in the longwave),
    absolute ssa and g; arrays (nband, nsize) and the sizes."""
    build = builder()
    fit_file = os.path.join(
        SOCRATES, "data", "spectra", "ga9", f"sp_{region[0]}w_ga9")
    block_type, particle, scheme = ((10, 5, pade_2) if phase == "liquid"
                                    else (12, 8, fu_phf))
    limits, fits = ga9_blocks(fit_file, block_type, particle)
    name = build.SOURCE_FILES[(phase, region)]
    blocks = build.read_scattering_file(
        os.path.join(SOCRATES, "data", "cloud", name))
    sizes, table = build.size_table(blocks, phase, limits, region)
    if phase == "liquid":
        keep = (sizes >= 3e-6) & (sizes <= 30e-6)
    else:
        keep = (sizes >= 1e-5) & (sizes <= 1.7e-4)
    sizes = sizes[keep]
    table = {key: value[:, keep] for key, value in table.items()}
    fit = [scheme(fits[band], sizes) for band in range(len(limits))]
    k, ssa, g = (np.array([f[i] for f in fit]) for i in range(3))
    # GA9 matches the thick average, not the thin one, in these bands.
    thick = [i for i in GA9_THICK_BANDS.get((phase, region), ())]
    if region == "longwave":
        absorption = table["absorption"].copy()
        absorption[thick] = (table["extinction"]
                             * (1 - table["ssa_thick"]))[thick]
        return sizes, {"k": abs(absorption / (k * (1 - ssa)) - 1)}
    ours = table["ssa"].copy()
    ours[thick] = table["ssa_thick"][thick]
    return sizes, {"k": abs(table["extinction"] / k - 1),
                   "ssa": abs(ours - ssa),
                   "g": abs(table["asymmetry"] - g)}


# Zero-based GA9 bands: 1.19-10 um (shortwave); 800-1200 and 1500-2995 cm-1
# (longwave).
GA9_THICK_BANDS = {("liquid", "shortwave"): (4, 5),
                   ("liquid", "longwave"): (4, 8)}
# Largest differences found: relative for k (mass extinction; absorption in
# the longwave), absolute for ssa and g. Droplets 3-30 um, ice DE 10-170 um.
# The GA9 ice fits lie up to 11 % below the monochromatic data they stand for
# at DE near 70 um, whatever the average. In the 1-400 cm-1 band GA9's ice
# absorption is half the data's for small crystals. Anomalous diffraction with
# SOCRATES's refract_ice (Warren) gives 46, 37, 24, 19 m2 kg-1 at DE 13, 22,
# 48, 71 um; the data give 59, 45, 24, 17 and the GA9 fit 29, 24, 16, 13.
# Extinction agrees (1.03x at 13 um), so GA9's absorption share is low. Thin or
# thick averaging (thick: still 1.76x), density and size bins do not explain
# it; why is not established. At DE 32 um and 5 g m-2 the band emissivity is
# 0.25 with the data and 0.15 with GA9.
GA9_BOUNDS = {
    ("liquid", "shortwave"): {"k": 0.035, "ssa": 0.03, "g": 0.021},
    ("liquid", "longwave"): {"k": 0.11},
    ("ice", "shortwave"): {"k": 0.12, "ssa": 0.045, "g": 0.025},
    ("ice", "longwave"): {"k": 0.17},
}
FAR_INFRARED_ICE_BOUND = 1.1


@pytest.mark.skipif(
    not os.path.isdir(os.path.join(SOCRATES, "data", "cloud")),
    reason="set SOCRATES_SRC to a SOCRATES 2511 source tree")
@pytest.mark.parametrize("phase", ["liquid", "ice"])
@pytest.mark.parametrize("region", ["shortwave", "longwave"])
def test_builder_reproduces_ga9_fits(phase, region):
    sizes, differences = ga9_differences(phase, region)
    if (phase, region) == ("ice", "longwave"):
        assert differences["k"][0].max() < FAR_INFRARED_ICE_BOUND
        differences["k"] = differences["k"][1:]
    for key, value in differences.items():
        assert value.max() < GA9_BOUNDS[(phase, region)][key], key


@pytest.mark.skipif(
    not os.path.isdir(os.path.join(SOCRATES, "data", "cloud")),
    reason="set SOCRATES_SRC to a SOCRATES 2511 source tree")
@pytest.mark.parametrize("stem, options", [
    ("earth_default_cloud_optics", {}),
    ("earth_sw_cloud_optics", {"shortwave_table": "earth_sw", "spectrum": "sun_lean",
                               "average": "thick"})])
def test_shipped_table_is_the_builder_output(stem, options):
    build = builder()
    variables, _ = build.build_table(SOCRATES, **options)
    table = np.load(REPO / f"climt/_data/cork/cloud_optics/{stem}.npz")
    assert set(table.files) == set(variables)
    for name, (_, value) in variables.items():
        np.testing.assert_allclose(table[name], value, rtol=1e-10)


@pytest.mark.skipif(
    not os.path.isdir(os.path.join(SOCRATES, "data", "cloud")),
    reason="set SOCRATES_SRC to a SOCRATES 2511 source tree")
def test_ice_file_dimension_is_three_halves_volume_over_area():
    build = builder()
    for block in build.read_all(SOCRATES)[("ice", "shortwave")]:
        np.testing.assert_allclose(
            1.5 * block["volume_fraction"] / block["projected_area"],
            block["size"], rtol=1e-4)


# --- band layouts ----------------------------------------------------------


@pytest.mark.parametrize("stem", ["earth_default_cloud_optics",
                                  "earth_high_res_cloud_optics",
                                  "earth_sw_cloud_optics"])
def test_netcdf_tables_match_npz(stem):
    netcdf_file = pytest.importorskip("scipy.io").netcdf_file
    directory = REPO / "climt/_data/cork/cloud_optics"
    table = np.load(directory / f"{stem}.npz")
    with netcdf_file(directory / f"{stem}.nc", "r", mmap=False) as nc:
        assert set(nc.variables) == set(table.files)
        for name in table.files:
            np.testing.assert_array_equal(nc.variables[name][:], table[name])


def test_radiation_reports_its_bands_and_default_state_has_them():
    from climt._components.cork.optics.correlated_k import load_k_table

    limits = load_k_table("earth_low_res_lw")["band_wavenumber_limits"]
    radiation = climt.CorkLongwaveRadiation(optics="correlated_k",
                                            table="earth_low_res_lw")
    state = climt.get_default_state(
        [climt.CorkCloudOptics(table="earth_default_cloud_optics"), radiation],
        grid_state=climt.get_grid(nx=2, ny=1, nz=30))
    def columns(field):
        assert field.dims[0] == "num_longwave_bands"
        return field.values.reshape(field.shape[0], -1)

    for fields in (state, radiation(state)[1]):
        np.testing.assert_array_equal(columns(fields[LOWER]),
                                      np.repeat(limits[:, :1], 2, axis=1))
        np.testing.assert_array_equal(columns(fields[UPPER]),
                                      np.repeat(limits[:, 1:], 2, axis=1))
    alone = climt.get_default_state(
        [climt.CorkCloudOptics(table="earth_default_cloud_optics")], grid_state=climt.get_grid(nx=1, ny=1, nz=30))
    assert np.isnan(alone[LOWER].values).all()


def test_high_res_table_differs_only_in_longwave_bands():
    low = climt.CorkCloudOptics(table="earth_default_cloud_optics").array_call(arrays(lwp=0.05, iwp=0.01))
    high = climt.CorkCloudOptics(
        table="earth_high_res_cloud_optics").array_call(
            arrays(lwp=0.05, iwp=0.01))
    assert high[TAU_LW].shape[-1] == 18 and low[TAU_LW].shape[-1] == 14
    for name in (TAU_SW, SSA, G):
        np.testing.assert_array_equal(high[name], low[name])


def test_table_by_path_and_unknown_name(tmp_path):
    directory = REPO / "climt/_data/cork/cloud_optics"
    for suffix in (".npz", ".nc"):
        by_path = climt.CorkCloudOptics(
            table=str(directory / f"earth_high_res_cloud_optics{suffix}"))
        np.testing.assert_array_equal(
            by_path.array_call(arrays())[TAU_LW],
            climt.CorkCloudOptics(table="earth_high_res_cloud_optics")
            .array_call(arrays())[TAU_LW])
    with pytest.raises(ValueError, match="earth_high_res_cloud_optics"):
        climt.CorkCloudOptics(table="no_such_table")


def column_state(cloud_optics, table="earth_low_res_lw"):
    components = [cloud_optics,
                  climt.CorkLongwaveRadiation(optics="correlated_k",
                                              table=table)]
    state = climt.get_default_state(
        components, grid_state=climt.get_grid(nx=1, ny=1, nz=30))
    state[CF].values[20] = 1.0
    state[LWP].values[20] = 0.05
    return components, state


def test_other_band_count_raises():
    (clouds, _), state = column_state(
        climt.CorkCloudOptics(table="earth_high_res_cloud_optics"))
    with pytest.raises(ValueError, match="radiation reports the bands"):
        clouds(state)


def test_equal_count_other_edges_raise(tmp_path):
    directory = REPO / "climt/_data/cork/cloud_optics"
    table = dict(np.load(directory / "earth_default_cloud_optics.npz"))
    limits = table["longwave_band_wavenumber_limits"].copy()
    limits[3, 1] += 20.0
    limits[4, 0] += 20.0
    table["longwave_band_wavenumber_limits"] = limits
    shifted = tmp_path / "shifted.npz"
    np.savez(shifted, **table)
    (clouds, _), state = column_state(climt.CorkCloudOptics(table=str(shifted)))
    with pytest.raises(ValueError, match="radiation reports the bands"):
        clouds(state)


def test_matching_bands_run_and_lower_olr():
    (clouds, radiation), state = column_state(climt.CorkCloudOptics(table="earth_default_cloud_optics"))
    def olr():
        return float(radiation(state)[1][
            "upwelling_longwave_flux_in_air"][-1].values.item())

    clear = olr()
    state.update(clouds(state))
    assert olr() < clear - 1.0


def test_jit_skips_the_check_and_runs():
    jax = pytest.importorskip("jax")
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp

    component = climt.CorkCloudOptics(table="earth_default_cloud_optics")
    state = {k: jnp.asarray(v) for k, v in arrays(shape=(3, 2)).items()}
    state[LOWER] = jnp.zeros((14, 2))      # wrong, but traced under jit
    out = jax.jit(component.array_call)(state)
    assert np.all(np.isfinite(out[TAU_LW]))
    with pytest.raises(ValueError, match="radiation reports the bands"):
        component.array_call(state)


@pytest.mark.parametrize("cloud_kwargs, table, name", [
    ({}, None, "earth_lw"),
    pytest.param({"table": "earth_high_res_cloud_optics"}, "earth_high_res_lw",
                 "earth_high_res_lw", marks=needs_release_table("earth_high_res_lw"))])
def test_shipped_pairs_match(cloud_kwargs, table, name):
    """The default cloud optics fit the default longwave table, and the
    high-resolution ones the high-resolution table."""
    from climt._components.cork.optics.correlated_k import load_k_table

    (clouds, radiation), state = column_state(
        climt.CorkCloudOptics(**cloud_kwargs), table=table)
    np.testing.assert_array_equal(
        radiation.longwave_band_wavenumber_limits,
        load_k_table(name)["band_wavenumber_limits"])
    for gas in ("ozone", "methane", "nitrous_oxide"):
        assert f"mole_fraction_of_{gas}_in_air" in radiation.input_properties
    clear = radiation(state)[1]["upwelling_longwave_flux_in_air"].values[-1]
    state.update(clouds(state))
    cloudy = radiation(state)[1]["upwelling_longwave_flux_in_air"].values[-1]
    assert (cloudy < clear - 1.0).all()
