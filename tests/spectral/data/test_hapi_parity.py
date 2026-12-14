"""PyPI hapi gives linepyline's hapi TIPS partition sums and masses (both
HAPI 1.3.0.0). The fixture comes from scripts/spectral/tools/make_tips_fixture.py."""
import json
from pathlib import Path

import pytest

hapi = pytest.importorskip("hapi")

FIXTURE = Path(__file__).with_name("tips_fixture.json")


def test_partition_sums_match_linepyline():
    fx = json.loads(FIXTURE.read_text())
    assert {"H2O", "CO2", "O3", "CH4", "O2"} <= set(fx["gases"])
    assert len(fx["isotopologues"]) > 0
    for row in fx["isotopologues"]:
        m, i = row["molecule"], row["isotopologue"]
        assert hapi.molecularMass(m, i) == pytest.approx(row["molecularMass"], rel=1e-12)
        for T, q in row["partitionSum"].items():
            assert hapi.partitionSum(m, i, float(T)) == pytest.approx(q, rel=1e-12), (m, i, T)
