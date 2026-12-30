"""Print the SOCRATES-vs-CORK broadband numbers that tests/test_socrates_vs_cork.py
asserts on, for the shipped default tables (climt-dev). Used to set CASES (Task 8).
"""
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tests"))
import test_socrates_vs_cork as t  # noqa: E402

for case in (sys.argv[1:] or list(t.CASES)):
    m = t._measure(case)
    print(f"[{case}]")
    for key in ("olr", "sw_abs_atm", "sw_abs_tot"):
        c, s = m[key]
        print(f"  {key:11s} CORK {c:8.2f}  SOCRATES {s:8.2f}  |d| {abs(c - s):7.2f} W/m^2")
    for key in ("col_lw_q", "col_sw_q", "max_lw_q", "max_sw_q"):
        at = f"  at p = {m['p_' + key]:.3g} Pa" if key.startswith("max") else ""
        print(f"  {key:11s} {m[key]:8.3f} K/day{at}")
