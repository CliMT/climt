"""A wheel carries the licences of the Fortran it holds the object code of."""
import os
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

import pytest

pytest.importorskip("setuptools")

FORTRAN = Path(__file__).resolve().parent.parent
LICENCES = ("_lib/ysu/LICENSE", "_lib/ysu/LICENSE-APACHE-2.0", "_lib/socrates/COPYRIGHT.txt")


def test_a_wheel_carries_the_licences_of_its_fortran(tmp_path):
    # The stub has the metadata of the compiled wheel and needs no compiler. setup.py
    # is run directly, on a copy: no build environment has to be downloaded, and
    # nothing is written into the checkout.
    source = tmp_path / "fortran"
    shutil.copytree(FORTRAN, source, ignore=shutil.ignore_patterns(
        "build", "dist", "tests", "*.egg-info", "__pycache__", "*.so", "*.pyd", "*.o", "*.a", "*.mod"))
    subprocess.run([sys.executable, "setup.py", "-q", "bdist_wheel", "--dist-dir", str(tmp_path / "dist")],
                   cwd=source, env=dict(os.environ, CLIMT_FORTRAN_STUB="1"), check=True)
    wheel, = (tmp_path / "dist").glob("climt_fortran-*.whl")
    with zipfile.ZipFile(wheel) as archive:
        # setuptools keeps the directories of a licence file since 77, only its name before.
        carried = {Path(name).name: archive.read(name) for name in archive.namelist() if ".dist-info/" in name}
    for path in LICENCES:
        assert carried.get(Path(path).name) == (FORTRAN / path).read_bytes(), path
