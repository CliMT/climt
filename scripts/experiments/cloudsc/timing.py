"""Time of a step of CloudSC with 30 layers, on random columns.

    python scripts/experiments/cloudsc/timing.py
"""
import time
from datetime import timedelta

import jax
import numpy as np

from climt import CloudSC
from make_reference import columns_for_climt        # beside this file


def seconds_per_step(component, state, times):
    taken = []
    for _ in range(times):
        start = time.perf_counter()
        jax.block_until_ready(component.array_call(state, timedelta(seconds=600)))
        taken.append(time.perf_counter() - start)
    return np.median(taken)


if __name__ == "__main__":
    jax.config.update("jax_enable_x64", True)
    print("| Columns | NumPy, ms | JAX, ms | First call of JAX, s |\n|---|---|---|---|")
    for columns in (1, 2048):
        state = columns_for_climt(columns, levels=30)
        on_jax = {name: x if name == "area_type" else jax.numpy.asarray(x) for name, x in state.items()}
        first = seconds_per_step(CloudSC(), on_jax, 1)
        print(f"| {columns} | {1e3 * seconds_per_step(CloudSC(), state, 7):.0f} | "
              f"{1e3 * seconds_per_step(CloudSC(), on_jax, 30):.1f} | {first:.1f} |")
