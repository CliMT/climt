"""Standard atmospheres to try the line-by-line code on."""
from pathlib import Path

import numpy as np

_DATA = Path(__file__).resolve().parents[1] / "_data" / "lbl"


def mls():
    """The mid-latitude summer atmosphere of McClatchey et al. (1972).

    A dictionary, surface first: ``p`` (Pa), ``T`` (K), ``q`` (specific
    humidity), ``o3_vmr`` (mole fraction), and ``T_surface`` and ``p_surface``.
    Made by ``scripts/lbl/make_mls_profile.py``.
    """
    with np.load(_DATA / "mls.npz") as f:
        out = {name: f[name] for name in ("p", "T", "q", "o3_vmr")}
        return {**out, "T_surface": float(f["T_surface"]), "p_surface": float(f["p_surface"])}


def mls_state(components, n_layers=50, co2=400e-6, ch4=1.8e-6, n2o=0.32e-6):
    """A climt state of one column with the mid-latitude summer atmosphere, for a
    component or a list of them.

    Temperature, humidity and ozone are interpolated in ln p to ``n_layers``
    layers of climt's default grid. ``co2``, ``ch4`` and ``n2o`` are mole
    fractions, the same at every height.
    """
    from .. import get_default_state, get_grid
    if not isinstance(components, (list, tuple)):
        components = [components]
    d = mls()
    state = get_default_state(list(components),
                              grid_state=get_grid(nz=n_layers, p_surf_in_Pa=d["p_surface"]))
    p = state["air_pressure"].values
    profiles = {"air_temperature": d["T"], "specific_humidity": d["q"],
                "mole_fraction_of_ozone_in_air": d["o3_vmr"]}
    for name, profile in profiles.items():
        if name in state:
            state[name].values[:] = np.interp(np.log(p), np.log(d["p"][::-1]), profile[::-1])
    constants = {"surface_temperature": d["T_surface"],
                 "mole_fraction_of_carbon_dioxide_in_air": co2,
                 "mole_fraction_of_methane_in_air": ch4,
                 "mole_fraction_of_nitrous_oxide_in_air": n2o}
    for name, value in constants.items():
        if name in state:
            state[name].values[...] = value
    return state
