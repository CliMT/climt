"""ctypes wrapper around the validation-only SOCRATES RUNES harness.

Build the library with ``build_harness.sh``; it lands in ``harness/build/``.
``SOC_HARNESS_LIB`` overrides the library path.
"""
import ctypes
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_LIB = None
GASES = ("h2o", "co2", "o3", "n2o", "ch4", "o2", "n2", "ar")


def default_lib_path():
    env = os.environ.get("SOC_HARNESS_LIB")
    if env:
        return env
    ext = "dylib" if sys.platform == "darwin" else "so"
    return os.path.join(_HERE, "build", f"libsocharness.{ext}")


def lib(path=None):
    global _LIB
    if _LIB is None:
        _LIB = ctypes.CDLL(path or default_lib_path())
    return _LIB


def overlap_codes():
    """Map gas_overlap names to the rad_pcf constants compiled into the library."""
    a, b, c = ctypes.c_int(), ctypes.c_int(), ctypes.c_int()
    lib().h_overlap_codes(ctypes.byref(a), ctypes.byref(b), ctypes.byref(c))
    return {"k_eqv_scl": a.value, "random": b.value,
            "random_resort_rebin": c.value}


_LOADED = {}  # source -> _file_key of the file currently in that slot


def _file_key(path):
    """Path and modification times of a spectral file and its _k file: a file
    rebuilt in place gets a new key, so it is read again."""
    k = path + "_k"
    return (os.path.abspath(path), os.path.getmtime(path),
            os.path.getmtime(k) if os.path.exists(k) else None)


def set_spectrum(source, path):
    """Read ``path`` into the SW or LW slot (always reads)."""
    _LOADED.pop(source, None)          # slot contents unknown if the read fails
    key = _file_key(path)              # before the read: a rebuild during it must not be missed
    b = os.fsencode(path)
    lib().h_set_spectrum(ctypes.byref(ctypes.c_int(1 if source == "sw" else 2)),
                         ctypes.c_char_p(b), ctypes.byref(ctypes.c_int(len(b))))
    _LOADED[source] = key


def n_bands(path):
    with open(path) as f:
        for line in f:
            if "Number of spectral bands" in line:
                return int(line.split("=")[1])
    raise ValueError(f"no band count in {path}")


def _p(a):
    return a.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


def _load(source, path):
    """Read ``path`` into the source's slot unless it is already there.
    Reading Giri's TRAPPIST LW file takes ~0.5-1 s against ~10 ms for a
    k_eqv_scl column, so repeated calls (the radiative-equilibrium Jacobian)
    must not re-read it."""
    if _LOADED.get(source) != _file_key(path):
        set_spectrum(source, path)


def column_fluxes(source, spectral_file, p_level, t_level, gases_mmr, *, r_gas,
                  t_ground=None, cos_zen=1.0, solar_irrad=1361.0, albedo=0.0,
                  rayleigh=True, g=9.80665, gas_overlap="k_eqv_scl", t_layer=None):
    """Clear-sky fluxes for one column, levels ordered top (index 0) to bottom.

    p_level in Pa, t_level in K. r_gas (J kg-1 K-1) sets the layer density,
    which scales continuum/CIA optical depth. gases_mmr: name -> per-layer
    mass mixing ratio (or scalar), names in GASES. gas_overlap in
    {"k_eqv_scl", "random", "random_resort_rebin"}; random_resort_rebin
    does not rebin here (the harness leaves n_esft_red unset), so it is
    random overlap with resorting only. t_layer (K) overrides
    the layer temperatures, which default to the mean of the bounding levels.
    The file is read only when it differs from the one last loaded for
    ``source`` (path and modification times).
    Returns flux_up, flux_down (levels) and flux_up_band, flux_down_band
    (levels x bands) in W m-2.
    """
    unknown = set(gases_mmr) - set(GASES)
    if unknown:
        raise ValueError(f"unknown gases {sorted(unknown)}")
    codes = overlap_codes()
    if gas_overlap not in codes:
        raise ValueError(f"gas_overlap must be one of {sorted(codes)}")
    _load(source, spectral_file)
    nb = n_bands(spectral_file)
    p_level = np.asarray(p_level, float)
    t_level = np.asarray(t_level, float)
    nl = len(p_level) - 1
    p_layer = 0.5 * (p_level[1:] + p_level[:-1])
    t_layer = (0.5 * (t_level[1:] + t_level[:-1]) if t_layer is None
               else np.asarray(t_layer, float))
    mass = (p_level[1:] - p_level[:-1]) / g
    density = p_layer / (r_gas * t_layer)

    def f2(a):
        return np.asfortranarray(
            np.broadcast_to(np.asarray(a, float), (nl,)).reshape(1, nl))

    gas = {k: f2(gases_mmr.get(k, 0.0)) for k in GASES}
    arr = dict(p_layer=f2(p_layer), t_layer=f2(t_layer), mass=f2(mass),
               density=f2(density))
    tlev = np.asfortranarray(t_level.reshape(1, nl + 1))
    tg = np.array([t_level[-1] if t_ground is None else t_ground], float)
    cz = np.array([cos_zen], float)
    si = np.array([solar_irrad], float)
    al = np.array([albedo], float)
    fu = np.zeros((1, nl + 1), order="F")
    fd = np.zeros((1, nl + 1), order="F")
    fub = np.zeros((1, nl + 1, nb), order="F")
    fdb = np.zeros((1, nl + 1, nb), order="F")

    def i(v):
        return ctypes.byref(ctypes.c_int(v))

    lib().h_runes(i(1 if source == "sw" else 2), i(1), i(nl), i(nb),
                  _p(arr["p_layer"]), _p(arr["t_layer"]), _p(tlev), _p(arr["mass"]),
                  _p(arr["density"]), _p(tg),
                  *[_p(gas[k]) for k in GASES],
                  _p(cz), _p(si), _p(al), i(1 if rayleigh else 0),
                  i(codes[gas_overlap]),
                  _p(fu), _p(fd), _p(fub), _p(fdb))
    return dict(flux_up=fu[0].copy(), flux_down=fd[0].copy(),
                flux_up_band=fub[0].copy(), flux_down_band=fdb[0].copy(),
                p_level=p_level, t_level=t_level)
