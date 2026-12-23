"""One-off: write tests/spectral/data/tips_fixture.json, the TIPS partition sums
and molecular masses from hapi for every isotopologue of every gas with lines
in the shipped SOCRATES recipes. The committed fixture came from linepyline's
copy of hapi; PyPI hapi (hitran-api 1.3.0.0, the same TIPS and ISO code) is
used now. Run in the ``climt-dev`` env:

    python -m scripts.spectral.tools.make_tips_fixture
"""
import json
import tomllib
from pathlib import Path

import hapi

from scripts.spectral.data.lines import HITRAN_MOLECULE_ID

REPO = Path(__file__).resolve().parents[3]
TEMPS = [100.0, 200.0, 296.0, 400.0]


def main():
    gases = set()
    for f in sorted((REPO / "scripts/spectral/recipes/socrates").glob("*.toml")):
        gases |= set(tomllib.loads(f.read_text()).get("lines", {}))
    mols = sorted(HITRAN_MOLECULE_ID[g.upper()] for g in gases)
    rows = []
    for (m, i) in sorted(hapi.ISO):
        if m not in mols:
            continue
        rows.append({"molecule": m, "isotopologue": i,
                     "molecularMass": hapi.molecularMass(m, i),
                     "partitionSum": {repr(T): hapi.partitionSum(m, i, T) for T in TEMPS}})
    out = {"hapi_version": str(getattr(hapi, "HAPI_VERSION", "?")),
           "gases": sorted(gases), "temperatures_K": TEMPS, "isotopologues": rows}
    path = REPO / "tests/spectral/data/tips_fixture.json"
    path.write_text(json.dumps(out, indent=1) + "\n")
    print(f"wrote {len(rows)} isotopologues to {path}")


if __name__ == "__main__":
    main()
