"""Short cloudy JAX AMIP runs with different CORK tables, and their comparison.

``driver``: the tables ``examples/amip/physics.py`` names (earth_low_res_sw, earth_low_res_lw and
the default cloud optics). ``defaults``: the components' defaults, so earth_lw in place of
earth_low_res_lw, with O3, CH4 and N2O in the longwave too. ``accurate``: earth_sw and earth_lw.
``before``: the driver's tables as they were until 24 Dec 2026, with water alone in the
shortwave; run it on commit 9e405654, where it is called ``shipped``, and give ``compare`` its path.

Everything else is the driver's: the same cold start on 1 January, observed SST, qcl_val. The runs
are far shorter than the model's spin-up (the humidity drifts for ~90 days), so read the
difference between them, not either one against observations.

    PYTHONPATH=$PWD python scripts/experiments/amip_cork_tables.py run driver --days 60
    PYTHONPATH=$PWD python scripts/experiments/amip_cork_tables.py compare \\
        before=<that checkout>/debug_data/amip_cork_tables/shipped driver defaults --first-day 31
"""
import argparse
from pathlib import Path
import sys

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
OUT = REPO / "debug_data" / "amip_cork_tables"
TABLES = {"driver": {}, "defaults": dict(lw="earth_lw"), "accurate": dict(sw="earth_sw", lw="earth_lw")}


def run(name, days, resume=False):
    from examples.amip import physics, run as amip
    physics.SW_TABLE = TABLES[name].get("sw", physics.SW_TABLE)
    physics.LW_TABLE = TABLES[name].get("lw", physics.LW_TABLE)
    amip.run(days / 365, out=str(OUT / name), resume=resume)


def compare(specs, first_day):
    """Each spec is NAME or NAME=DIRECTORY; the first is the one the others are compared with."""
    from climt.io import open_run
    from examples.amip.run import GLOBAL_MEANS
    paths = {n: Path(d) if d else OUT / n for n, _, d in (s.partition("=") for s in specs)}
    runs = {n: open_run(d / "amip_nz28")[GLOBAL_MEANS] for n, d in paths.items()}
    first, *others = runs
    last = min(ds.sizes["time"] for ds in runs.values())
    print(f"global means of days {first_day}-{last}; +- is the standard deviation of the daily "
          "difference")
    print(f"{'':44s}{first:>10s}" + "".join(f"{f'{n} - {first}':>24s}" for n in others))
    for v in runs[first].data_vars:
        x = {k: ds[v].isel(time=slice(first_day - 1, last)) for k, ds in runs.items()}
        if x[first].ndim != 1:
            continue
        x = {k: np.asarray(a) for k, a in x.items()}
        line = f"{v:44s}{x[first].mean():10.4g}"
        for k in others:
            d = x[k] - x[first]
            line += f"{d.mean():+15.3g} +- {d.std():<5.2g}"
        print(line)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    s = p.add_subparsers(dest="part", required=True)
    r = s.add_parser("run")
    r.add_argument("name", choices=TABLES)
    r.add_argument("--days", type=int, default=60)
    r.add_argument("--resume", action="store_true")
    c = s.add_parser("compare")
    c.add_argument("runs", nargs="+", metavar="NAME[=DIRECTORY]")
    c.add_argument("--first-day", type=int, default=31)
    a = p.parse_args()
    run(a.name, a.days, a.resume) if a.part == "run" else compare(a.runs, a.first_day)
