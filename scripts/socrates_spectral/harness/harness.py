"""ctypes wrapper around the validation-only SOCRATES RUNES harness."""
import ctypes
import os

import numpy as np

_LIB = None


def lib(path=None):
    global _LIB
    if _LIB is None:
        path = path or os.environ.get(
            "SOC_HARNESS_LIB",
            os.path.join(os.path.dirname(__file__), "runes", "libsocharness.dylib"))
        _LIB = ctypes.CDLL(path)
    return _LIB


def set_spectrum(source, path):
    b = path.encode()
    lib().h_set_spectrum(ctypes.byref(ctypes.c_int(1 if source == "sw" else 2)),
                         ctypes.c_char_p(b), ctypes.byref(ctypes.c_int(len(b))))


def n_bands(path):
    with open(path) as f:
        for line in f:
            if "Number of spectral bands" in line:
                return int(line.split("=")[1])
    raise ValueError(path)


def _p(a):
    return a.ctypes.data_as(ctypes.POINTER(ctypes.c_double))


def column_fluxes(source, spectral_file, p_level, t_level, gases_mmr,
                  t_ground=None, cos_zen=1.0, solar_irrad=1361.0, albedo=0.0,
                  rayleigh=True, g=9.80665, r_gas=287.05):
    """Clear-sky fluxes for one column, levels ordered top (index 0) to bottom.

    gases_mmr: dict name -> per-layer mass mixing ratio (or scalar),
    names in {h2o, co2, o3, n2o, ch4, o2, n2}.
    Returns dict with flux_up, flux_down (levels), and band-resolved versions.
    """
    set_spectrum(source, spectral_file)
    nb = n_bands(spectral_file)
    p_level = np.asarray(p_level, float)
    t_level = np.asarray(t_level, float)
    nl = len(p_level) - 1
    p_layer = 0.5 * (p_level[1:] + p_level[:-1])
    t_layer = 0.5 * (t_level[1:] + t_level[:-1])
    mass = (p_level[1:] - p_level[:-1]) / g
    density = p_layer / (r_gas * t_layer)

    def f2(a):
        return np.asfortranarray(np.broadcast_to(np.asarray(a, float), (nl,)).reshape(1, nl))

    gas = {k: f2(gases_mmr.get(k, 0.0)) for k in
           ("h2o", "co2", "o3", "n2o", "ch4", "o2", "n2")}
    arr = dict(p_layer=f2(p_layer), t_layer=f2(t_layer), mass=f2(mass), density=f2(density))
    tlev = np.asfortranarray(t_level.reshape(1, nl + 1))
    tg = np.array([t_level[-1] if t_ground is None else t_ground], float)
    cz = np.array([cos_zen], float)
    si = np.array([solar_irrad], float)
    al = np.array([albedo], float)
    fu = np.zeros((1, nl + 1), order="F")
    fd = np.zeros((1, nl + 1), order="F")
    fub = np.zeros((1, nl + 1, nb), order="F")
    fdb = np.zeros((1, nl + 1, nb), order="F")
    I = lambda v: ctypes.byref(ctypes.c_int(v))
    lib().h_runes(I(1 if source == "sw" else 2), I(1), I(nl), I(nb),
                  _p(arr["p_layer"]), _p(arr["t_layer"]), _p(tlev), _p(arr["mass"]),
                  _p(arr["density"]), _p(tg),
                  _p(gas["h2o"]), _p(gas["co2"]), _p(gas["o3"]), _p(gas["n2o"]),
                  _p(gas["ch4"]), _p(gas["o2"]), _p(gas["n2"]),
                  _p(cz), _p(si), _p(al), I(1 if rayleigh else 0),
                  _p(fu), _p(fd), _p(fub), _p(fdb))
    return dict(flux_up=fu[0].copy(), flux_down=fd[0].copy(),
                flux_up_band=fub[0].copy(), flux_down_band=fdb[0].copy(),
                p_level=p_level, t_level=t_level)
