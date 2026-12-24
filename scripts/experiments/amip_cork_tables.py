"""Short cloudy JAX AMIP runs with three sets of CORK tables, and their comparison.

``shipped``: the tables ``examples/amip/run.py`` names (earth_low_res_sw, earth_low_res_lw and
the default cloud optics). ``new``: earth_sw, earth_lw and earth_sw_cloud_optics, with O3, CH4,
N2O and O2. ``old_clouds``: shipped, with the cloud optics as they were before 2245c42c, which
absorbed too much sunlight. Everything else is the driver's: the same cold start on 1 January, observed SST,
qcl_val. The runs are far shorter than the model's spin-up (the humidity drifts for ~90 days),
so read the difference between them, not either one against observations.

The tables have changed since: the runs of 24 Dec 2026 used those of commit 9e405654, before
earth_sw had a CO2 axis and became the default. Check that commit out to repeat them.

    PYTHONPATH=$PWD python scripts/experiments/amip_cork_tables.py run shipped --days 60
    (and the same for new and old_clouds)
    PYTHONPATH=$PWD python scripts/experiments/amip_cork_tables.py compare --first-day 31
"""
import argparse
import functools
from pathlib import Path
import subprocess
import sys

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
OUT = REPO / "debug_data" / "amip_cork_tables"
OLD_CLOUDS = OUT / "earth_default_cloud_optics_before_2245c42c.npz"
TABLES = {"shipped": {},
          "new": dict(sw="earth_sw", lw="earth_lw", cloud="earth_sw_cloud_optics"),
          "old_clouds": dict(cloud=str(OLD_CLOUDS))}


def write_old_clouds():
    OUT.mkdir(parents=True, exist_ok=True)
    OLD_CLOUDS.write_bytes(subprocess.run(
        ["git", "show", "2245c42c^:climt/_data/cork/cloud_optics/earth_default_cloud_optics.npz"],
        cwd=REPO, check=True, capture_output=True).stdout)


def run(name, days, resume=False):
    import climt
    from examples.amip import physics, run as amip
    tables = TABLES[name]
    if name == "old_clouds":
        write_old_clouds()
    physics.SW_TABLE = tables.get("sw", physics.SW_TABLE)
    physics.LW_TABLE = tables.get("lw", physics.LW_TABLE)
    if "cloud" in tables:
        climt.CorkCloudOptics = functools.partial(climt.CorkCloudOptics, table=tables["cloud"])
    amip.run(days / 365, out=str(OUT / name), resume=resume)


def compare(first_day):
    from climt.io import open_run
    from examples.amip.run import GLOBAL_MEANS
    runs = {n: open_run(OUT / n / "amip_nz28")[GLOBAL_MEANS] for n in TABLES}
    last = min(ds.sizes["time"] for ds in runs.values())
    print(f"global means of days {first_day}-{last}; +- is the standard deviation of the daily "
          "difference")
    print(f"{'':44s}{'shipped':>10s}{'new - shipped':>20s}{'old_clouds - shipped':>24s}")
    for v in runs["shipped"].data_vars:
        x = {k: ds[v].isel(time=slice(first_day - 1, last)) for k, ds in runs.items()}
        if x["shipped"].ndim != 1:
            continue
        x = {k: np.asarray(a) for k, a in x.items()}
        line = f"{v:44s}{x['shipped'].mean():10.4g}"
        for k, w in (("new", 11), ("old_clouds", 15)):
            d = x[k] - x["shipped"]
            line += f"{d.mean():+{w}.3g} +- {d.std():.2g}"
        print(line)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    s = p.add_subparsers(dest="part", required=True)
    r = s.add_parser("run")
    r.add_argument("name", choices=TABLES)
    r.add_argument("--days", type=int, default=60)
    r.add_argument("--resume", action="store_true")
    s.add_parser("compare").add_argument("--first-day", type=int, default=31)
    a = p.parse_args()
    run(a.name, a.days, a.resume) if a.part == "run" else compare(a.first_day)
