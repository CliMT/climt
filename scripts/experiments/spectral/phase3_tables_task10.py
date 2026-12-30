"""Phase 3's experiment tables from the new recipes, into a separate directory (Task 10; climt-dev).

Runs ``scripts/experiments/socrates_phase3/build_tables.py`` unchanged except
for its three output directories, which it holds as module globals:

    SHIPPED_DIR, TABLE_DIR -> <out>            (default spectral_build/task10/phase3_tables)
    KAPPA_DIR              -> <out>/kappa      (float32 kappa memmaps, reused across variants)

so nothing under ``climt/_data`` or ``scripts/experiments/socrates_phase3/tables``
is touched. From one kappa sample per (planet, kind), on the recipe
``<planet>_<kind>_g8.toml``, it writes the shipped-edge g2/g8 (and SW g32, LW
g4) tables and the SOCRATES-edge ``_soc_g2/_soc_g8`` tables; ``--variant
soc_g32`` and ``--variant nocont`` as build_tables.py. The shipped-edge g8
written here is compared with the builder CLI's table (``--check-against``):
same kappa calls and the same writer, so the k-coefficients must agree, which
is what makes this script's g32 table "the g32 table of the new recipe".

Usage: python scripts/experiments/spectral/phase3_tables_task10.py [--out DIR]
           [build_tables.py arguments ...]
       python scripts/experiments/spectral/phase3_tables_task10.py --check-against \
           spectral_build/task10 [--out DIR]
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "scripts" / "experiments" / "socrates_phase3"))
import build_tables as bt  # noqa: E402

DEFAULT_OUT = REPO / "spectral_build" / "task10" / "phase3_tables"


def redirect(out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    bt.SHIPPED_DIR = out
    bt.TABLE_DIR = out
    bt.KAPPA_DIR = out / "kappa"


def check_against(cli_dir: Path, out: Path) -> int:
    import xarray as xr
    bad = 0
    for p in sorted(out.glob("*_g[28].nc")):
        if "_soc_" in p.name:
            continue
        q = cli_dir / p.stem / p.name
        if not q.exists():
            print(f"{p.name}: no CLI table at {q}")
            continue
        with xr.open_dataset(p) as a, xr.open_dataset(q) as b:
            ka, kb = a["k_coefficients"].values, b["k_coefficients"].values
            rel = float(np.max(np.abs(ka - kb)) / np.max(np.abs(kb)))
            same = all(np.array_equal(a[v].values, b[v].values) for v in b.data_vars
                       if v in a.data_vars)
        print(f"{p.name}: max |Δk|/max k = {rel:.2e}; all variables equal: {same}")
        bad += rel > 1e-6
    return bad


if __name__ == "__main__":
    argv = sys.argv[1:]
    out = DEFAULT_OUT
    if "--out" in argv:
        i = argv.index("--out")
        out = Path(argv[i + 1]).resolve()
        del argv[i:i + 2]
    if "--check-against" in argv:
        i = argv.index("--check-against")
        sys.exit(check_against(Path(argv[i + 1]).resolve(), out))
    redirect(out)
    sys.argv = [bt.__file__] + argv
    bt.main()
