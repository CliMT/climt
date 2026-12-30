"""Default grid-scale condensation scheme in examples/simcloud_test/amip_runs.py."""
import importlib.util
import os

import pytest

import climt

pytest.importorskip("gfs_dynamical_core")


@pytest.fixture(scope="module")
def driver():
    path = os.path.join(
        os.path.dirname(__file__), "..", "examples", "simcloud_test", "amip_runs.py"
    )
    spec = importlib.util.spec_from_file_location("amip_runs_condensation", path)
    module = importlib.util.module_from_spec(spec)
    environment = dict(os.environ)
    try:
        spec.loader.exec_module(module)
    finally:
        os.environ.clear()
        os.environ.update(environment)
    return module


def test_default_condensation_is_huang(driver):
    assert isinstance(
        driver.condensation_component("simcloud", None), climt.HuangCondensation
    )
    assert isinstance(
        driver.condensation_component("simcloud", "huang"), climt.HuangCondensation
    )


def test_bolton_condensation_kept_for_old_runs(driver):
    assert isinstance(
        driver.condensation_component("simcloud", "bolton"), climt.GridScaleCondensation
    )


def test_sundqvist_clouds_use_sundqvist_condensation(driver):
    assert isinstance(
        driver.condensation_component("sundqvist", None), climt.SundqvistCondensation
    )
