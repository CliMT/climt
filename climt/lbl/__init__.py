"""Line-by-line absorption: HITRAN lines, a Voigt kernel, MT_CKD and CIA continua.

Optional: ``pip install climt[lbl]``. ``import climt`` does not load it. The
spectral table builders in ``scripts/spectral/`` use the same code.

- ``hitran``, ``lines``: fetch and cache HITRAN lines, and bring them to a
  temperature, pressure and gas fraction. The cache is ``~/.cache/climt/hitran``
  (``CLIMT_HITRAN_DIR``); ``CLIMT_HITRAN_OFFLINE=1`` forbids fetching.
- ``kernel``: the sum over lines.
- ``continua``, ``mtckd``: the water vapour continuum, collision-induced
  absorption and cross-sections.

- ``absorption_coefficient``, ``cross_section``: one gas at one pressure and
  temperature. ``planck``, ``brightness_temperature``: black bodies.
- ``ColumnOptics``: optical depths of a column's layers.
- ``longwave_fluxes``, ``heating_rate``: a column, from its optical depths.
- ``mls_state``: a climt state to try ``climt.LineByLineLongwaveRadiation`` on.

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

from . import cia_files, continua, hitran, kernel, lines, mtckd  # noqa: E402
from .absorption import (  # noqa: E402
    absorption_coefficient, cross_section, load_gas_lines, molar_mass)
from .column import heating_rate, longwave_fluxes  # noqa: E402
from .optics import ColumnOptics  # noqa: E402
from .planck import brightness_temperature, planck  # noqa: E402
from .profiles import mls_state  # noqa: E402

CITATIONS = hitran.CITATIONS + mtckd.CITATIONS + kernel.CITATIONS + cia_files.CITATIONS

__all__ = [
    "CITATIONS", "ColumnOptics", "absorption_coefficient",
    "brightness_temperature", "cia_files", "continua",
    "cross_section", "heating_rate", "hitran", "kernel", "lines", "load_gas_lines",
    "longwave_fluxes", "mls_state", "molar_mass", "mtckd", "planck",
]
