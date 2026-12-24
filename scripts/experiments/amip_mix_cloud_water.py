"""amip_runs.py with the boundary layer also mixing the cloud water and ice Sundqvist carries.

Test of 24 Dec 2026: without it, cloud water collects in the lowest model layer (12 g/kg by day
19), since what condenses there leaves only by rain, evaporation and the wind. Takes the options of
examples/simcloud_test/amip_runs.py (use --clouds sundqvist or grundner)::

    PYTHONPATH=$PWD python scripts/experiments/amip_mix_cloud_water.py --clouds sundqvist ...
"""
import functools
from pathlib import Path
import runpy

import climt

# amip_runs.py imports the name from climt when it starts
climt.StableBoundaryLayer = functools.partial(
    climt.StableBoundaryLayer,
    mixed_tracers=("cloud_liquid_water_mixing_ratio", "cloud_ice_mixing_ratio"))

if __name__ == "__main__":
    runpy.run_path(str(Path(__file__).resolve().parents[2] / "examples" / "simcloud_test" / "amip_runs.py"),
                   run_name="__main__")
