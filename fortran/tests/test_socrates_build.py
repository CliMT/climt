"""The vendored SOCRATES subset builds and reproduces SOCRATES's own known-good output."""

import filecmp
import os
import shutil
import subprocess
import sys

import numpy as np
import pytest
from numpy.testing import assert_allclose

HERE = os.path.dirname(os.path.abspath(__file__))
SOCRATES_DIR = os.path.join(HERE, "..", "_lib", "socrates")
FIXTURES = os.path.join(HERE, "fixtures", "socrates")

pytestmark = pytest.mark.skipif(
    shutil.which(os.environ.get("FC", "gfortran")) is None, reason="no Fortran compiler"
)


def _build_env():
    env = dict(os.environ)
    if sys.platform == "darwin" and "SDKROOT" not in env and shutil.which("xcrun"):
        env["SDKROOT"] = subprocess.run(
            ["xcrun", "--show-sdk-path"], capture_output=True, text=True, check=True
        ).stdout.strip()
    return env


def _float_rows(text):
    """Rows of the driver output that are three numbers (the flux/heating tables)."""
    rows = []
    for line in text.splitlines():
        parts = line.split()
        if len(parts) != 3:
            continue
        try:
            rows.append([float(p) for p in parts])
        except ValueError:
            continue
    return np.array(rows)


def test_vendored_sources_match_release():
    release = os.environ.get("SOCRATES_RELEASE_DIR")
    if not release or not os.path.isdir(release):
        pytest.skip("SOCRATES_RELEASE_DIR unset or absent")
    ours_root = os.path.join(SOCRATES_DIR, "src")
    checked = 0
    for dirpath, _, filenames in os.walk(ours_root):
        for name in filenames:
            ours = os.path.join(dirpath, name)
            rel = os.path.relpath(ours, ours_root)
            theirs = os.path.join(release, "src", rel)
            assert os.path.isfile(theirs), rel
            assert filecmp.cmp(ours, theirs, shallow=False), rel
            checked += 1
    assert checked > 0


def test_runes_driver_reproduces_known_good_output(tmp_path):
    subprocess.run(["make", "-C", SOCRATES_DIR, "runes_driver"], check=True, env=_build_env(),
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    for name in os.listdir(FIXTURES):
        if name.startswith(("sp_lw_ga9", "sp_sw_ga9")):
            shutil.copy(os.path.join(FIXTURES, name), tmp_path)
    driver = os.path.join(SOCRATES_DIR, "test", "runes_driver")
    out = subprocess.run([driver], cwd=tmp_path, capture_output=True, text=True, check=True).stdout
    with open(os.path.join(SOCRATES_DIR, "test", "gfortran_8_1_0.txt")) as f:
        known_good = _float_rows(f.read())
    ours = _float_rows(out)
    assert known_good.shape[0] > 100
    assert ours.shape == known_good.shape
    assert_allclose(ours, known_good, rtol=1e-6, atol=1e-6)
