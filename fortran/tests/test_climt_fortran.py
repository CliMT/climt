import importlib
import importlib.metadata
import glob
import os
import subprocess
import sys
import zipfile
from pathlib import Path

import pytest

import climt_fortran

try:
    import tomllib  # Python 3.11+
except ModuleNotFoundError:
    try:
        import tomli as tomllib  # fallback for 3.10
    except ModuleNotFoundError:
        tomllib = None

PROJECT = Path(__file__).resolve().parent.parent

EXPECTED = ("_emanuel_convection", "_rrtmg_lw", "_rrtmg_sw", "_socrates", "_ysu")
REQUIRED = os.environ.get("CLIMT_REQUIRE_FORTRAN") == "1"
ENTRY_POINTS = {
    "_emanuel_convection": ("init_emanuel_convection", "convect"),
    "_rrtmg_lw": ("set_constants", "initialise_rrtm_radiation", "rrtm_calculate_longwave_fluxes"),
    "_rrtmg_sw": ("set_constants", "initialise_rrtm_radiation", "rrtm_calculate_shortwave_fluxes"),
    "_socrates": ("load_spectrum", "load_mcica", "free_spectrum", "spectrum_info",
                  "longwave", "shortwave", "set_num_threads", "get_max_threads"),
    "_ysu": ("run_ysu",),
}


def test_metadata():
    assert climt_fortran.INTERFACE_VERSION == 2
    assert climt_fortran.MODULES == EXPECTED
    assert climt_fortran.__version__ == importlib.metadata.version("climt-fortran")


def test_available_reports_every_module_without_importing():
    result = climt_fortran.available()
    assert tuple(sorted(result)) == EXPECTED
    assert all(isinstance(v, bool) for v in result.values())
    if REQUIRED:
        assert all(result.values()), result


@pytest.mark.parametrize("name", EXPECTED)
def test_extension_exposes_the_functions_climt_calls(name):
    if not climt_fortran.available()[name]:
        if REQUIRED:
            pytest.fail(name + " is not built")
        pytest.skip("stub install")
    module = importlib.import_module("climt_fortran." + name)
    for function in ENTRY_POINTS[name]:
        assert callable(getattr(module, function))


@pytest.fixture(scope="module")
def stub_wheel_names(tmp_path_factory):
    """The file names in a stub wheel built from this source tree."""
    out = tmp_path_factory.mktemp("stub_wheel")
    env = dict(os.environ, CLIMT_FORTRAN_STUB="1")
    subprocess.run([sys.executable, "-m", "pip", "wheel", str(PROJECT), "--no-deps", "-w", str(out)],
                   env=env, check=True)
    wheels = glob.glob(str(out / "climt_fortran-*-py3-none-any.whl"))
    assert len(wheels) == 1
    return zipfile.ZipFile(wheels[0]).namelist()


def test_stub_wheel_has_no_binaries(stub_wheel_names):
    names = stub_wheel_names
    assert "climt_fortran/__init__.py" in names
    assert not [n for n in names if n.endswith((".so", ".pyd", ".pyx", ".c", ".a", ".f90", ".F90"))]


def test_stub_wheel_has_wrappers_but_no_cffi_modules(stub_wheel_names):
    names = stub_wheel_names
    for name in EXPECTED:
        assert "climt_fortran/" + name + ".py" in names
    assert not [n for n in names if "_cffi." in n and not n.endswith(".py")]


def test_no_cython_in_build_requirements():
    if tomllib is None:
        pytest.skip("needs tomllib (Python 3.11+) or tomli")
    with open(PROJECT / "pyproject.toml", "rb") as pyproject:
        requires = tomllib.load(pyproject)["build-system"]["requires"]
    assert not [r for r in requires if r.lower().startswith("cython")]
    assert any(r.startswith("cffi") for r in requires)
    assert not list((PROJECT / "climt_fortran").glob("*.pyx"))
