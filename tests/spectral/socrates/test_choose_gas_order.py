"""choose_gas_order.py on the Task 1 harness reproduces the 2026-12-13 gas
order found with the prototype overlap harness (changes.json)."""
import importlib.util
from pathlib import Path
import json
import sys

import pytest

from tests.spectral.conftest import REPO, need

GAS_ORDER = REPO / "scripts/experiments/socrates_spectral/gas_order"


def _module():
    spec = importlib.util.spec_from_file_location("choose_gas_order",
                                                  GAS_ORDER / "choose_gas_order.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.socrates_harness
def test_trappist_lw_gas_order(ref_files, tmp_path):
    """Giri's TRAPPIST-1e LW with H2O first in every band (his original
    order): bands 6-9 and 17 change to CO2-first, all others stay
    (changes.json tr_lw, gas index 2 = CO2). Takes a few minutes: every
    harness call reads the 17-band _k file."""
    mod = _module()
    sys.path.insert(0, str(GAS_ORDER))
    from reorder_block4 import write_reordered
    h2o_first = str(tmp_path / "sp_lw_17_h2o_first")
    write_reordered(need(ref_files["trappist_lw"]), h2o_first,
                    lambda b, idx: sorted(idx))           # 1 = H2O, 2 = CO2
    changes, table = mod.choose(h2o_first, "lw", mod.COLUMNS["earthlike"])
    expected = json.loads(Path(GAS_ORDER / "changes.json").read_text())["tr_lw"]
    assert sorted(changes) == sorted(int(b) for b in expected) == [6, 7, 8, 9, 17]
    assert all(order == ["CO2", "H2O"] for order in changes.values())
    assert set(table) == set(range(1, 18))
