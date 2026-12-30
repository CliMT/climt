"""Pure-Python SOCRATES spectral-file text tools (SOCRATES Phase 3, Task 3)."""
from __future__ import annotations

import filecmp
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "scripts", "experiments", "socrates_phase3"))
sys.path.insert(0, os.path.join(HERE, ".."))
import spectral_text as st  # noqa: E402


def _resolve(name):
    from climt._components.socrates._spectral_files import resolve
    try:
        return resolve(name)
    except Exception as exc:  # not cached / no network
        pytest.skip(f"SOCRATES spectral file {name} unavailable: {exc}")


ALL = [(planet, kind, files[kind])
       for planet, files in st.PLANET_FILES.items() for kind in ("lw", "sw")]
IDS = [f"{p}-{k}" for p, k, _ in ALL]


@pytest.mark.parametrize("planet,kind,name", ALL, ids=IDS)
def test_edges_match_component(planet, kind, name):
    from climt import SocratesLongwave, SocratesShortwave
    path = _resolve(name)
    cls = SocratesLongwave if kind == "lw" else SocratesShortwave
    comp = cls(spectral_file=name, cloud_overlap_method="clear_only")
    nu_lo, nu_hi = st.read_band_edges(path)
    np.testing.assert_allclose(nu_lo, 1.0 / (100.0 * np.asarray(comp._wavelength_long)), rtol=1e-6)
    np.testing.assert_allclose(nu_hi, 1.0 / (100.0 * np.asarray(comp._wavelength_short)), rtol=1e-6)


@pytest.mark.parametrize("planet", list(st.PLANET_FILES))
def test_sw_order_descending(planet):
    path = _resolve(st.PLANET_FILES[planet]["sw"])
    nu_lo, _ = st.read_band_edges(path)
    assert nu_lo[0] > nu_lo[-1]
    edges, perm = st.cork_edges(path)
    assert np.all(np.diff(edges) > 0)
    assert sorted(perm) == list(range(len(nu_lo)))
    # cork band perm[i] spans SOCRATES band i
    np.testing.assert_allclose(edges[perm], nu_lo, rtol=1e-12)


@pytest.mark.parametrize("planet", list(st.PLANET_FILES))
def test_lw_floor(planet):
    path = _resolve(st.PLANET_FILES[planet]["lw"])
    edges, perm = st.cork_edges(path)
    assert edges[0] == 10.0
    assert np.all(np.diff(edges) > 0)
    assert sorted(perm) == list(range(len(edges) - 1))


@pytest.mark.parametrize("planet", list(st.PLANET_FILES))
def test_solar_fractions_sum_to_one(planet):
    path = _resolve(st.PLANET_FILES[planet]["sw"])
    f = st.read_solar_fractions(path)
    nu_lo, _ = st.read_band_edges(path)
    assert f.shape == nu_lo.shape
    assert f.sum() == pytest.approx(1.0, abs=1e-4)


def test_toa_band_flux_mapping(tmp_path):
    """Review Focus 1: CORK band perm[i] carries SOCRATES band i's flux."""
    import sympl
    from scripts.spectral.cork import build as gen
    from scripts.spectral.recipe import load
    from climt import SocratesShortwave, get_default_state, get_grid
    from climt._components.cork import CorkShortwaveRadiation

    name = st.PLANET_FILES["trappist1e_hab1"]["sw"]
    path = _resolve(name)
    edges, perm = st.cork_edges(path)
    fractions = st.read_solar_fractions(path)
    n = len(fractions)
    flux = np.empty(n)
    flux[perm] = fractions * 878.0

    recipe = load(os.path.join(HERE, "..", "scripts", "spectral", "recipes", "cork",
                               "trappist1e_hab1_sw.toml"))
    dnu = 5.0
    nu = np.arange(edges[0], edges[-1] + dnu / 2, dnu)
    shape = (len(recipe.T_grid), len(recipe.p_grid), len(recipe.h2o_vmr_grid), len(nu))
    kappa = np.full(shape, 1e-12)  # transparent
    table = tmp_path / "hab1_sw_soc_diag.nc"
    gen.write_table_from_kappa(recipe, kappa, nu, edges, 2, str(table),
                               solar_band_flux=flux)

    from climt._core import initialization as _init
    prev = _init._num_shortwave_bands
    orig = sympl.get_constant("stellar_irradiance", "W/m^2")
    try:
        sympl.set_constant("stellar_irradiance", 878.0, "W/m^2")
        grid = get_grid(nx=1, ny=1, nz=30)
        sw_s = SocratesShortwave(spectral_file=name, cloud_overlap_method="clear_only",
                                 band_fluxes=True)
        st_s = get_default_state([sw_s], grid_state=grid)
        st_s["solar_zenith_angle"].values[:] = np.pi / 4
        _, d_s = sw_s(st_s)
        sw_c = CorkShortwaveRadiation(optics="correlated_k", table=str(table))
        st_c = get_default_state([sw_c], grid_state=grid)
        st_c["solar_zenith_angle"].values[:] = np.pi / 4
        _, d_c = sw_c(st_c)
    finally:
        sympl.set_constant("stellar_irradiance", orig, "W/m^2")
        _init._num_shortwave_bands = prev

    key = "downwelling_shortwave_flux_in_air_per_band"
    toa_s = np.asarray(d_s[key].values)[-1].reshape(-1)
    toa_c = np.asarray(d_c[key].values)[-1].reshape(-1)
    assert toa_s.shape == toa_c.shape == (n,)
    mask = toa_s > 1e-6 * toa_s.max()
    np.testing.assert_allclose(toa_c[perm][mask], toa_s[mask], rtol=1e-3)


def test_copy_without_nothing_is_identical(tmp_path):
    src = _resolve(st.PLANET_FILES["trappist1e_hab2"]["lw"])
    dst = st.copy_without_blocks(src, tmp_path / "copy", set(), {})
    assert filecmp.cmp(src, dst, shallow=False)
    assert filecmp.cmp(str(src) + "_k", str(dst) + "_k", shallow=False)


def test_copy_without_blocks_drops_and_edits(tmp_path):
    src = _resolve(st.PLANET_FILES["trappist1e_hab2"]["lw"])
    dst = st.copy_without_blocks(src, tmp_path / "nc", {18, 19},
                                 {"Total number of generalised continua": 0})
    text = open(dst).read()
    assert "TYPE =   18" not in text and "TYPE =   19" not in text
    assert st.read_header_count(dst, "Total number of generalised continua") == 0
    assert st.block_types(dst) == [t for t in st.block_types(src) if t not in (18, 19)]


def test_copy_with_zero_rayleigh(tmp_path):
    src = _resolve(st.PLANET_FILES["trappist1e_hab1"]["sw"])
    dst = st.copy_with_zero_rayleigh(src, tmp_path / "nr")
    assert np.all(st.read_rayleigh(dst) == 0.0)
    assert np.any(st.read_rayleigh(src) > 0.0)
    assert st.block_types(dst) == st.block_types(src)
