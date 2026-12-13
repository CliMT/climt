"""Why is the race large in the repro and tiny at table-build settings?

Picture: numba splits ``prange(Nlines)`` into one contiguous chunk of line
indices per thread. HITRAN lines are sorted by wavenumber, so at any instant
thread t works near line s_t + n and thread t+1 near s_{t+1} + n (all lines
cost the same). Their writes can only overlap if those two lines are within
2*cutoff = 50 cm-1. So collisions need chunks that span < 50 cm-1 in
wavenumber: always true for 150 cm-1 split 11 ways, rare for 3240 cm-1.

Test: keep dnu = 0.01 and one level (the repro), change only the range
(600-750 vs 10-3250), and print each case's chunk spans and race size.

    conda run -n linepyline python scripts/experiments/linepyline_race/race_mechanism.py
"""
import numba
import numpy as np

import linepyline as lpl

N = numba.config.NUMBA_NUM_THREADS
rtm = lpl.rtm(background_gas=None)
for lo, hi in ((600.0, 750.0), (10.0, 3250.0)):
    nl = rtm.line_data["CO2"].sel(nu_l=slice(lo - 25, hi + 25)).nu_l.values
    b = np.linspace(0, len(nl), N + 1).astype(int)
    span = nl[np.minimum(b[1:], len(nl) - 1)] - nl[b[:-1]]
    kw = dict(mol_name="CO2", nu_min=lo, nu_max=hi, dnu=0.01, p=1e5, T=250.)
    numba.set_num_threads(1)
    ref = np.asarray(rtm.get_kappa_hitran(**kw))
    numba.set_num_threads(N)
    err = [np.abs(np.asarray(rtm.get_kappa_hitran(**kw)) - ref).max() / ref.max()
           for _ in range(4)]
    print(f"{lo:.0f}-{hi:.0f} cm-1, {len(nl)} lines, {N} chunks: span per chunk "
          f"min {span.min():.1f} median {np.median(span):.1f} cm-1; chunks < 50 cm-1: "
          f"{(span < 50).sum()}; max|run-serial|/max k over 4 runs: "
          + ", ".join(f"{e:.1e}" for e in err))
