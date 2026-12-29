from pathlib import Path

import pytest

yaml = pytest.importorskip("yaml")
ROOT = Path(__file__).resolve().parent.parent
WORKFLOWS = ROOT / ".github" / "workflows"


def load(name):
    return yaml.safe_load((WORKFLOWS / name).read_text())


def text(name):
    return (WORKFLOWS / name).read_text()


def test_ci_runs_both_modes():
    matrix = load("python-package.yml")["jobs"]["build"]["strategy"]["matrix"]
    assert matrix["mode"] == ["full", "pure"]
    assert matrix["python-version"] == ["3.11", "3.12"]


def test_core_release_never_compiles():
    body = text("release_climt.yml")
    assert "cibuildwheel" not in body and "qemu" not in body.lower()
    assert "startsWith(github.event.release.tag_name, 'v')" in body
    assert "python -m build" in body


def test_fortran_release_publishes_only_complete_sets():
    workflow = load("release_climt_fortran.yml")
    assert set(workflow["jobs"]["publish"]["needs"]) == {"build_wheels", "build_stub_and_sdist"}
    body = text("release_climt_fortran.yml")
    assert "startsWith(github.event.release.tag_name, 'fortran-v')" in body
    assert "CLIMT_FORTRAN_STUB" in body and "CLIMT_REQUIRE_FORTRAN=1" in body
    assert "cp311-* cp312-*" in body
    assert "https://pypi.org/p/climt-fortran" in body


def test_mac_wheels_come_from_the_release_not_from_a_runner():
    """The macOS wheels are built by build_mac_wheels.sh and attached to the
    draft release; publish must fail when one is missing."""
    workflow = load("release_climt_fortran.yml")
    assert workflow["jobs"]["build_wheels"]["strategy"]["matrix"]["os"] == ["ubuntu-latest"]
    publish = workflow["jobs"]["publish"]
    assert publish["permissions"]["contents"] == "read"
    steps = publish["steps"]
    fetch = next(i for i, step in enumerate(steps) if "gh release download" in step.get("run", ""))
    upload = next(i for i, step in enumerate(steps) if "pypi-publish" in step.get("uses", ""))
    assert fetch < upload
    script = (ROOT / "fortran" / "build_mac_wheels.sh").read_text()
    for python in ("cp311", "cp312"):
        assert python in steps[fetch]["run"] and python in script
    assert "CLIMT_REQUIRE_FORTRAN=1" in script


def test_tox_has_both_kinds_of_environment():
    tox = (ROOT / "tox.ini").read_text()
    for name in ("py311", "py312", "py311-pure", "py312-pure"):
        assert name in tox
    assert "py310" not in tox
    assert "setup.py" not in tox
