"""Run generate_cork_tables_linepyline.py with a race-free, edge-fixed binned kernel.

Patches linepyline.rtm so that ``heavy_lifting_with_binning`` is
``edge_bug.binning_fixed_eps`` (serial, eps computed from the line position
instead of nu[i0]); everything else in the build is unchanged. linepyline
itself is not modified.

    conda run -n linepyline python scripts/experiments/linepyline_race/build_clean_table.py \
        --scenario trappist1e_hab2 --kind lw --dnu 0.5 --line-shape lorentz \
        --binning --output debug_data/linepyline_race/trappist1e_hab2_lw_clean.nc
"""
import os
import runpy
import sys

import linepyline

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from edge_bug import binning_fixed_eps  # noqa: E402

_orig_init = linepyline.rtm.__init__


def _init(self, *a, **k):
    _orig_init(self, *a, **k)
    self.heavy_lifting_with_binning = binning_fixed_eps


linepyline.rtm.__init__ = _init
gen = os.path.join(HERE, "..", "..", "generate_cork_tables_linepyline.py")
sys.argv = [gen] + sys.argv[1:]
runpy.run_path(gen, run_name="__main__")
