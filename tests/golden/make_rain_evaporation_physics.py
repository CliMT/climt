"""Save what scripts/experiments/rain_evaporation_physics.py gives, as it was before its formulas moved into climt.

    python tests/golden/make_rain_evaporation_physics.py        (from the repository, at commit 9e0b8bfe)"""
import contextlib
import io
import sys

import numpy as np

sys.path.insert(0, "scripts/experiments")
import rain_evaporation_physics as s  # noqa: E402

out = {}
text = io.StringIO()
with contextlib.redirect_stdout(text):
    s.main()
out["printed"] = np.array(text.getvalue())
for name, P in (("earth", s.derived(s.EARTH)), ("titan", s.derived(s.TITAN))):
    for k in ("rho_a", "Rv", "D", "es", "qs", "F_k", "F_d", "l_cap", "Sc"):
        out[f"{name}_{k}"] = P[k]
    r = np.geomspace(1e-5, 1.1 * np.pi * P["l_cap"], 40)
    v = np.array([s.v_terminal(x, P) for x in r])
    out[f"{name}_radius"], out[f"{name}_speed"] = r, v
    out[f"{name}_axis"] = np.array([s.axis_ratio(x, P) for x in r])
    out[f"{name}_ventilation"] = np.array([s.ventilation(x, y, P) for x, y in zip(r, v)])
    for flux in (.1, 10., 100.):
        for k, value in s.bulk(P, 8e6, flux / 3600).items():
            out[f"{name}_{flux:g}_{k}"] = value
np.savez_compressed("tests/golden/rain_evaporation_physics.npz", **out)
