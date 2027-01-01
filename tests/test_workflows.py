from pathlib import Path

import pytest

yaml = pytest.importorskip("yaml")
ROOT = Path(__file__).resolve().parent.parent
WORKFLOWS = ROOT / ".github" / "workflows"


#: Every Python that gets a climt-fortran wheel, and that CI tests climt on.
PYTHONS = ["3.11", "3.12", "3.13", "3.14", "3.15"]


def load(name):
    return yaml.safe_load((WORKFLOWS / name).read_text())


def text(name):
    return (WORKFLOWS / name).read_text()


def test_ci_runs_both_modes():
    matrix = load("python-package.yml")["jobs"]["build"]["strategy"]["matrix"]
    assert matrix["mode"] == ["full", "pure"]
    assert matrix["python-version"] == ["3.11", "3.12"]
    # the newer Pythons on Linux only, with the compiled extensions
    assert matrix["include"] == [
        {"os": "ubuntu-latest", "python-version": version, "mode": "full"}
        for version in PYTHONS[2:]]


def test_core_release_never_compiles():
    body = text("release_climt.yml")
    assert "cibuildwheel" not in body and "qemu" not in body.lower()
    assert "startsWith(github.event.release.tag_name, 'v')" in body
    assert "python -m build" in body


def test_fortran_release_publishes_only_complete_sets():
    workflow = load("release_climt_fortran.yml")
    assert set(workflow["jobs"]["publish"]["needs"]) == {
        "build_wheels", "collect_mac_wheels", "build_stub_and_sdist"}
    body = text("release_climt_fortran.yml")
    assert "startsWith(github.event.release.tag_name, 'fortran-v')" in body
    assert "CLIMT_FORTRAN_STUB" in body and "CLIMT_REQUIRE_FORTRAN=1" in body
    assert {job["runs-on"] for job in workflow["jobs"].values()} == {"ubuntu-latest"}
    wheels = workflow["jobs"]["build_wheels"]
    assert wheels["env"]["CIBW_BUILD"].split() == [
        "cp{}-*".format(version.replace(".", "")) for version in PYTHONS]
    assert not any("CIBW_BUILD" in step.get("env", {}) for step in wheels["steps"])
    assert "https://pypi.org/p/climt-fortran" in body


def test_mac_wheels_are_built_by_a_maintainer_for_every_python():
    script = (ROOT / "scripts" / "build_fortran_mac_wheels.sh").read_text()
    assert [line for line in script.splitlines() if "CIBW_BUILD=" in line] == [
        'export CIBW_BUILD="{}"'.format(
            " ".join("cp{}-*".format(version.replace(".", "")) for version in PYTHONS))]
    assert "MACOSX_DEPLOYMENT_TARGET=15.0" in script and "CLIMT_REQUIRE_FORTRAN=1" in script
    collect = load("release_climt_fortran.yml")["jobs"]["collect_mac_wheels"]
    assert collect["env"]["PYTHON_TAGS"].split() == [
        "cp" + version.replace(".", "") for version in PYTHONS]


def test_the_release_and_a_maintainer_use_one_cibuildwheel():
    pin = "cibuildwheel==4.4.0"
    assert pin in text("release_climt_fortran.yml")
    assert pin in (ROOT / "scripts" / "build_fortran_mac_wheels.sh").read_text()


def test_tox_has_both_kinds_of_environment():
    tox = (ROOT / "tox.ini").read_text()
    for name in ("py311", "py312", "py311-pure", "py312-pure"):
        assert name in tox
    assert "py310" not in tox
    assert "setup.py" not in tox
