"""Continuum- and Rayleigh-free SOCRATES spectral copies (SOCRATES Phase 3, Task 5)."""
from __future__ import annotations

import os
import subprocess
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = os.path.join(HERE, "..", "scripts", "experiments", "socrates_phase3")
sys.path.insert(0, SCRIPTS)
import counterfactual_files as cf  # noqa: E402
import spectral_text as st  # noqa: E402

PLANETS = list(st.PLANET_FILES)


def _available(planet):
    from climt._components.socrates._spectral_files import resolve
    try:
        for name in st.PLANET_FILES[planet].values():
            resolve(name)
    except Exception as exc:
        pytest.skip(f"SOCRATES files for {planet} unavailable: {exc}")


@pytest.fixture(scope="module")
def copies(tmp_path_factory):
    out = tmp_path_factory.mktemp("spectral_cf")
    res = {}
    for planet in PLANETS:
        try:
            res[planet] = cf.make_counterfactuals(planet, out)
        except FileNotFoundError:
            pass
    return res


def _copy_params():
    return [(p, c, k) for p in PLANETS
            for c, kinds in (("no_continuum", ("lw", "sw")), ("no_rayleigh", ("sw",)))
            for k in kinds]


@pytest.mark.parametrize("planet,cf_name,kind", _copy_params())
def test_counterfactual_files_parse_in_subprocess(copies, planet, cf_name, kind):
    """Review Focus 4: a bad file must not abort this process, so run it in a child."""
    from climt._core.fortran import load_extension
    # conftest turns FortranUnavailableError into a skip only in this process.
    if load_extension("_socrates") is None:
        pytest.skip("the SOCRATES Fortran extension is not built")
    _available(planet)
    path = copies[planet][cf_name][kind]
    env = {**os.environ, "PYTHONPATH": os.path.join(HERE, "..")}
    r = subprocess.run([sys.executable, os.path.join(SCRIPTS, "check_file_runs.py"),
                        str(path), kind, "--planet", planet],
                       capture_output=True, text=True, env=env, timeout=600)
    assert r.returncode == 0, r.stderr[-2000:]


def _toa_up(diag, kind, per_band=False):
    key = f"upwelling_{'longwave' if kind == 'lw' else 'shortwave'}_flux_in_air"
    if per_band:
        key += "_per_band"
    v = np.asarray(diag[key].values)
    return v[-1].reshape(-1) if per_band else float(v.reshape(v.shape[0], -1)[-1, 0])


def test_no_continuum_changes_fluxes(copies):
    from columns import run_socrates
    _available("trappist1e_hab2")
    _, d0 = run_socrates("trappist1e_hab2", "lw")
    _, d1 = run_socrates("trappist1e_hab2", "lw", copies["trappist1e_hab2"]["no_continuum"]["lw"])
    assert abs(_toa_up(d1, "lw") - _toa_up(d0, "lw")) > 0.1


def test_no_continuum_band_without_continuum_unchanged(copies):
    from columns import run_socrates
    for planet in PLANETS:
        for kind in ("lw", "sw"):
            src = cf.socrates_path(st.PLANET_FILES[planet][kind])
            if not src.exists():
                continue
            counts = cf.continuum_counts(src)
            free = np.flatnonzero(counts == 0)
            if free.size:
                _, d0 = run_socrates(planet, kind, band_fluxes=True)
                _, d1 = run_socrates(planet, kind, copies[planet]["no_continuum"][kind],
                                     band_fluxes=True)
                f0, f1 = _toa_up(d0, kind, True), _toa_up(d1, kind, True)
                np.testing.assert_allclose(f1[free], f0[free], rtol=1e-6, atol=1e-12)
                return
    pytest.skip("every band of every file has generalised-continuum terms")


@pytest.mark.parametrize("planet", PLANETS)
def test_no_rayleigh_reduces_reflection(copies, planet):
    from columns import run_socrates
    _available(planet)
    _, d0 = run_socrates(planet, "sw")
    _, d1 = run_socrates(planet, "sw", copies[planet]["no_rayleigh"]["sw"])
    assert _toa_up(d1, "sw") < _toa_up(d0, "sw")
