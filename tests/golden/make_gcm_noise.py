"""Write ``gcm_noise.npz``: 6 steps of the JAX GCM without noise and with SPPT, before ``VorticityNoise``.

    PYTHONPATH=$PWD python -m tests.golden.make_gcm_noise        (at climt 4bb46850)

The Earth slab aquaplanet of ``test_build_gcm_sppt.py``. The file says which machine and versions made it; only
those give the same bits. It is not overwritten: do not write it again to make a refactor of the noise pass. A change
of the physics or of the dynamical core does need a new file.
"""
from pathlib import Path
import platform

import numpy as np

FILE = Path(__file__).resolve().parent / "gcm_noise.npz"
COMMIT = "climt 4bb46850"
FIELDS = ("air_temperature", "eastward_wind", "northward_wind", "specific_humidity",
          "surface_air_pressure", "surface_temperature")


def made_with():
    """What the bits of a run depend on."""
    import jax
    import jaxlib

    return "{} jax {} jaxlib {} numpy {}".format(
        platform.machine(), jax.__version__, jaxlib.__version__, np.__version__)


def run(stochastic):
    """The fields after 6 steps, and SPPT's pattern if there is one."""
    from tests.test_build_gcm_sppt import _build

    model = _build(stochastic)
    model.run(6, outputs=["surface_temperature"])
    out = {name: np.asarray(model.state[name]) for name in FIELDS}
    noise = model.carry["stochastic"]
    if noise is not None:
        out["pattern"] = np.asarray(noise.get("sppt", noise)["pattern"])
    return out


def main():
    import jax
    import sympl

    jax.config.update("jax_enable_x64", True)
    sympl.set_backend(sympl.DataArrayBackend())
    from climt import SPPT

    if FILE.exists():
        raise SystemExit("{} exists".format(FILE))
    arrays = {"{}/{}".format(case, name): value
              for case, stochastic in (("none", None), ("sppt", SPPT(seed=1)))
              for name, value in run(stochastic).items()}
    np.savez_compressed(FILE, commit=COMMIT, made_with=made_with(), **arrays)


if __name__ == "__main__":
    main()
