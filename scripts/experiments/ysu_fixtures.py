"""Write fortran/tests/fixtures/ysu.npz, the recorded YSU columns.

Usage: python scripts/experiments/ysu_fixtures.py JUNE_DIR OFF_DIR

JUNE_DIR holds, for each case, ``<case>_inputs/`` and ``<case>/`` (``.bin``
files with a ``manifest.txt``): the outputs of the June driver of branch
``ysu-pbl-python-port``, with cloud-top mixing on. OFF_DIR holds the same, from
the same driver with that switch off. Neither comes from climt_fortran. In a
scratch directory ``$S`` outside the repository (the driver is the June one,
so nothing here is built from the sources under ``fortran/``)::

    mkdir -p $S/june $S/drv $S/off
    git archive ysu-pbl-python-port tests/ysu_fixtures | tar -x -C $S/june
    git archive ysu-pbl-python-port climt/_components/ysu/_capi | tar -x -C $S/drv
    cd $S/drv/climt/_components/ysu/_capi
    sed -i '' 's/ysu_topdown_pblmix = 1/ysu_topdown_pblmix = 0/' ysuvdif_instr.F90
    export SDKROOT=$(xcrun --show-sdk-path)    # macOS
    make
    for c in unstable stable cloudy ocean multitracer; do
        mkdir -p $S/off/$c $S/off/${c}_inputs
    done
    ./ysu_driver $S/off

Then JUNE_DIR is ``$S/june/tests/ysu_fixtures`` and OFF_DIR is ``$S/off``. With
the ``sed`` line left out the same commands reproduce JUNE_DIR.

Keys of the file: ``<case>/in/<name>``, ``<case>/out/<name>`` (mixing on) and
``<case>/off/<name>`` (mixing off), with the Fortran's names and array shapes
``(ncol, nlev[, ntracer])``; ``.T`` gives climt's ``([ntracer,] nlev, ncol)``.
"""

import sys
from pathlib import Path

import numpy as np

CASES = ("unstable", "stable", "cloudy", "ocean", "multitracer")
TARGET = Path(__file__).resolve().parents[2] / "fortran" / "tests" / "fixtures" / "ysu.npz"


def load(directory):
    """The arrays listed in ``directory``'s manifest, by name."""
    arrays = {}
    for line in (directory / "manifest.txt").read_text().splitlines():
        name, kind, _, *shape = line.split()
        data = np.fromfile(directory / (name + ".bin"), dtype=kind)
        arrays[name] = data.reshape([int(n) for n in shape], order="F")
    return arrays


def main(june, off):
    stored = {}
    for case in CASES:
        inputs = load(june / (case + "_inputs"))
        off_inputs = load(off / (case + "_inputs"))
        if inputs.keys() != off_inputs.keys() or not all(
                np.array_equal(inputs[k], off_inputs[k]) for k in inputs):
            raise ValueError("%s: the two directories hold different inputs" % case)
        for kind, arrays in (("in", inputs), ("out", load(june / case)), ("off", load(off / case))):
            for name, array in arrays.items():
                stored["%s/%s/%s" % (case, kind, name)] = array
    np.savez_compressed(TARGET, **stored)
    print("wrote %d arrays to %s" % (len(stored), TARGET))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(Path(sys.argv[1]), Path(sys.argv[2]))
