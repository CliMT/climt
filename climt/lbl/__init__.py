"""Line-by-line absorption: HITRAN lines, a Voigt kernel, MT_CKD and CIA continua.

Optional: ``pip install climt[lbl]``. ``import climt`` does not load it. The
spectral table builders in ``scripts/spectral/`` use the same code.

- ``hitran``, ``lines``: fetch and cache HITRAN lines, and bring them to a
  temperature, pressure and gas fraction. The cache is ``~/.cache/climt/hitran``
  (``CLIMT_HITRAN_DIR``); ``CLIMT_HITRAN_OFFLINE=1`` forbids fetching.
- ``kernel``: the sum over lines.
- ``continua``, ``mtckd``: the water vapour continuum, collision-induced
  absorption and cross-sections.

``CITATIONS`` lists what to cite.
"""
import sys

try:
    import numba  # noqa: F401
    from .lines import import_hapi
    import_hapi()
except ImportError as err:
    if sys.platform == "emscripten":
        raise ImportError("climt.lbl needs numba, which the browser (Pyodide) does not "
                          "have; run it in a local or hosted Python instead") from err
    raise ImportError("climt.lbl needs numba and hitran-api (hapi): "
                      "pip install climt[lbl]") from err

from . import continua, hitran, kernel, lines, mtckd  # noqa: E402

CITATIONS = hitran.CITATIONS + mtckd.CITATIONS + kernel.CITATIONS

__all__ = ["CITATIONS", "continua", "hitran", "kernel", "lines", "mtckd"]
