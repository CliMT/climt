"""Run a Modelling Tour page's pyodide cells in order and print their output
(climt-dev). Used to diff what a page prints before and after a table change.

    python run_page_cells.py PATH_TO_CLIMT_DOCS/docs/modelling-tour/03-radiating-level.qmd [first last]
"""
import os
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

page = Path(sys.argv[1]).resolve()
cells = re.findall(r"```\{pyodide\}\n(.*?)```", page.read_text(), flags=re.DOTALL)
lo, hi = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (0, len(cells) - 1)
os.chdir(page.parent)
ns = {"__name__": "__main__"}
for i in range(lo, hi + 1):
    print(f"===== cell {i}", flush=True)
    exec(compile(cells[i], f"{page.name}[cell {i}]", "exec"), ns)
    plt.close("all")
