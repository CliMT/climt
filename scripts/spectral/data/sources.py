"""Source-function blocks of a SOCRATES spectral file.

Block 6 (Planck table), block 2 (normalised stellar flux per band) and block 3
(Rayleigh scattering), plus the Planck and stellar weight functions used by the
correlated-k fit. Every routine is a port of the SOCRATES Fortran under
``SOCRATES_SRC/src`` (socrates_2511); the line numbers cited are in those files.

Units: band limits come in as ``(lo, hi)`` in cm-1 (``bands.wavelength_to_cm1``)
and are turned back into wavelengths in m, as SOCRATES works in wavelength.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numba
import numpy as np

from ..socrates.specfile import PlanckTable

# rad_ccf.F90 (modules_core) constants, as SOCRATES uses them.
H_PLANCK = 6.626176e-34
C_LIGHT = 2.9979245e+08
K_BOLTZMANN = 1.380662e-23
PI = 3.14159265358979323846
N_AVOGADRO = 6.022045e+23
R_GAS = 8.3143
RHO_N = 2.79e-02
RHO_AIR_STP = 1.293125
MOL_WEIGHT_AIR = 28.966e-03
ASTRONOMICAL_UNIT = 149597870700.0
SOLAR_T_EFFECTIVE = 5.785e+03      # def_solarspec.f90:29 default
SOLAR_RADIUS = 6.957e+08           # def_solarspec.f90:31 default

# refract_re_ccf.f90:104-106
P_STP = 101325.0
T_STP = 273.15


def _bands_m(bands_cm1, bands_m=None):
    """(wavelength_short, wavelength_long) in m.

    From ``bands_m`` (rows of the two limits in m, any order, as in the file)
    when given, else from ``(lo, hi)`` cm-1. Pass ``bands_m`` to reproduce
    SOCRATES exactly: the cm-1 round trip (8-figure rounding in
    ``wavelength_to_cm1``) moves limits by ~4e-9 relative, which can flip
    NINT in calc_planck_tbl.f and change a table value by ~4e-6.
    """
    if bands_m is not None:
        b = np.atleast_2d(np.asarray(bands_m, dtype=float))
        return b.min(axis=1), b.max(axis=1)
    b = np.atleast_2d(np.asarray(bands_cm1, dtype=float))
    return 1.0 / (b[:, 1] * 100.0), 1.0 / (b[:, 0] * 100.0)


# --------------------------------------------------------------------------
# Block 6: Planck table
# --------------------------------------------------------------------------

@numba.njit(cache=True)
def _calc_planck_tbl(wl_short, wl_long, theta, alpha, q):
    """Port of calc_planck_tbl.f (CALC_PLANCK_TBL), with SIMPSONS_RULE
    (simpsons_rule.f) inlined.

    For each theta: u from 1/(alpha theta wl_long) to 1/(alpha theta wl_short)
    with N_POINT = NINT((u_max-u_min)/1e-4)+1 points, Simpson's rule on
    u^3 exp(-u)/(1-exp(-u)), times q theta^4. Points with u > 760 have an
    integrand that underflows to exactly 0 in double precision, so they are
    skipped; the Simpson weights keep their original index parity.
    """
    out = np.empty(theta.size)
    d_u = 1e-4
    for j in range(theta.size):
        u_min = 1.0 / (alpha * theta[j] * wl_long)
        u_max = 1.0 / (alpha * theta[j] * wl_short)
        # Fortran NINT: round half away from zero (values here are >= 0).
        n_point = int(math.floor((u_max - u_min) / d_u + 0.5)) + 1
        d_u_use = (u_max - u_min) / (n_point - 1)
        n = n_point - 1
        s = 0.0
        for i in range(n + 1):
            u = u_min + d_u_use * i
            if u > 760.0:
                break
            e = math.exp(-u)
            f = u ** 3 * e / (1.0 - e)
            if i == 0 or i == n:
                s += f
            elif i % 2 == 0:
                s += 2.0 * f
            else:
                s += 4.0 * f
        out[j] = s * d_u_use / 3.0 * q * theta[j] ** 4
    return out


def planck_table(bands_cm1, exclusions=None, t_min=1.0, t_max=500.0, n=500,
                 bands_m=None):
    """Band-integrated Planck table (block 6, table form).

    Port of make_block_6_1.f with the table answer ``t``: t_ref = sqrt(t_min
    t_max) (line 204), theta on a log10-uniform grid of ``n`` points from
    t_min/t_ref to t_max/t_ref (lines 197-220), alpha = k t_ref/(h c),
    q = 2 pi h alpha^4 c^2 (lines 210-211). For each band the table of each
    excluded band is subtracted (lines 236-249).

    ``exclusions[i]`` lists the 1-based indices of bands excluded from band
    i + 1 (``SpectralFile.exclusions`` convention). Values are in W m-2.
    ``bands_m`` (file band limits in m) overrides ``bands_cm1``; see _bands_m.
    """
    wl_s, wl_l = _bands_m(bands_cm1, bands_m)
    n_band = wl_s.size
    t_ref = math.sqrt(t_min * t_max)
    lo, hi = t_min / t_ref, t_max / t_ref
    n_deg_fit = n - 1
    d_log_theta = (math.log10(hi) - math.log10(lo)) / n_deg_fit
    theta = 10.0 ** (math.log10(lo) + d_log_theta * np.arange(n))
    alpha = K_BOLTZMANN * t_ref / (H_PLANCK * C_LIGHT)
    q = 2.0 * PI * H_PLANCK * alpha ** 4 * C_LIGHT ** 2
    raw = np.array([_calc_planck_tbl(wl_s[i], wl_l[i], theta, alpha, q)
                    for i in range(n_band)])
    values = raw.copy()
    for i, exc in enumerate(exclusions or [[] for _ in range(n_band)]):
        for j in exc:
            values[i] -= raw[j - 1]
    return PlanckTable(t_ref=t_ref, theta=theta, values=values)


def planck_weight(nu, T):
    """Planck radiance per unit wavenumber, planck_90.f90 (correlated_k).

    ``nu`` in cm-1; returns 2 h c^2 nu^3 / (exp(h c nu / k T) - 1) with nu in
    m-1 (W m-2 sr-1 (m-1)-1).
    """
    nu_m = np.asarray(nu, dtype=float) * 100.0
    b = np.exp(-(H_PLANCK * C_LIGHT * nu_m / (K_BOLTZMANN * T)))
    return 2.0 * H_PLANCK * C_LIGHT ** 2 * b * nu_m ** 3 / (1.0 - b)


# --------------------------------------------------------------------------
# Stellar spectrum
# --------------------------------------------------------------------------

@dataclass
class SolarSpectrum:
    """A stellar spectrum as read by read_solar_spectrum.f90.

    ``irradiance_per_m`` is F_lambda at 1 AU in W m-3. ``t_eff``/``radius_m``
    are None when the file does not give them; SOCRATES then uses the solar
    defaults (def_solarspec.f90:29-31). ``bin_bounds_m[n, 2]`` is set for
    ``*BEGIN_BINNED_DATA`` files, where ``wavelength_m`` is the bin centre.
    """
    wavelength_m: np.ndarray
    irradiance_per_m: np.ndarray
    t_eff: float | None = None
    radius_m: float | None = None
    bin_bounds_m: np.ndarray | None = None

    @property
    def t_eff_used(self) -> float:
        return SOLAR_T_EFFECTIVE if self.t_eff is None else self.t_eff

    @property
    def radius_used(self) -> float:
        return SOLAR_RADIUS if self.radius_m is None else self.radius_m


def _planck_lambda(t, lam):
    """planck.f: 2 h c^2 / (lambda^5 (exp(hc/(k lambda T)) - 1)), lines 42-44."""
    e = np.exp(-(H_PLANCK * C_LIGHT / K_BOLTZMANN) / (lam * t))
    return 2.0 * H_PLANCK * C_LIGHT ** 2 * e / (lam ** 5 * (1.0 - e))


def _first_float(line):
    return float(line.split()[0].replace("D", "E").replace("d", "e"))


def read_solar_spectrum(path) -> SolarSpectrum:
    """Port of read_solar_spectrum.f90 (lines 62-167).

    Reads ``*BEGIN_DATA`` (wavelength, irradiance) or ``*BEGIN_BINNED_DATA``
    (wl_lo, wl_hi, irradiance), with the optional ``*SCALE_DATA``,
    ``*SCALE_PHOTON_DATA``, ``*SCALE_SURF_TO_AU``, ``*SCALE_TO_TEMPERATURE``,
    ``*RADIUS`` and ``*TEMPERATURE`` headers. Rows with zero wavelength are
    dropped.
    """
    with open(path) as f:
        lines = f.read().splitlines()
    scale_wv, scale_irr = 1.0, 1.0
    photon = surf_to_au = scale_to_temp = False
    radius = t_eff = None
    rows, binned = [], False
    it = iter(lines)
    for line in it:
        if line.startswith("*BEGIN_DATA") or line.startswith("*BEGIN_BINNED_DATA"):
            binned = line.startswith("*BEGIN_BINNED_DATA")
            for d in it:
                if d.startswith("*END"):
                    break
                if d.strip():
                    rows.append([float(x.replace("D", "E")) for x in d.split()[:3 if binned else 2]])
            break
        if line.startswith("*SCALE_DATA") or line.startswith("*SCALE_PHOTON_DATA"):
            scale_wv, scale_irr = (float(x) for x in next(it).split()[:2])
            photon = line.startswith("*SCALE_PHOTON_DATA")
        elif line.startswith("*SCALE_SURF_TO_AU"):
            surf_to_au = True
        elif line.startswith("*SCALE_TO_TEMPERATURE"):
            scale_to_temp = True
        elif line.startswith("*RADIUS"):
            radius = _first_float(next(it))
        elif line.startswith("*TEMPERATURE"):
            t_eff = _first_float(next(it))
    if not rows:
        raise ValueError(f"no solar data read from {path}")
    a = np.array(rows, dtype=float)
    if binned:
        bounds = a[:, :2] * scale_wv
        wl = bounds.sum(axis=1) / 2.0
        irr = a[:, 2] * scale_irr
    else:
        bounds = None
        wl = a[:, 0] * scale_wv
        irr = a[:, 1] * scale_irr
    if photon:
        irr = irr * H_PLANCK * C_LIGHT / wl
    r_used = SOLAR_RADIUS if radius is None else radius
    if surf_to_au:
        irr = irr * r_used ** 2 / ASTRONOMICAL_UNIT ** 2
    if scale_to_temp and radius is not None and t_eff is not None:
        irr = irr * _planck_lambda(t_eff, wl[-1]) * PI * radius ** 2 / (
            irr[-1] * ASTRONOMICAL_UNIT ** 2)
    keep = wl != 0.0
    return SolarSpectrum(wavelength_m=wl[keep], irradiance_per_m=irr[keep],
                         t_eff=t_eff, radius_m=radius,
                         bin_bounds_m=None if bounds is None else bounds[keep])


def _solar_intensity(lam, sol):
    """solar_intensity.f90 (lines 47-64), vectorised: F_lambda at ``lam`` (m)
    by linear interpolation, 0 short of the data, Planck tail beyond it.
    point_bracket.f: i_short = last index with wl <= lam."""
    lam = np.atleast_1d(np.asarray(lam, dtype=float))
    wl, irr = sol.wavelength_m, sol.irradiance_per_m
    n = wl.size
    idx = np.searchsorted(wl, lam, side="right")   # i_long (0-based)
    out = np.zeros_like(lam)
    tail = idx >= n
    out[tail] = _planck_lambda(sol.t_eff_used, lam[tail]) * (
        sol.radius_used / ASTRONOMICAL_UNIT) ** 2
    mid = (idx > 0) & ~tail
    i_s, i_l = idx[mid] - 1, idx[mid]
    frac = (lam[mid] - wl[i_s]) / (wl[i_l] - wl[i_s])
    out[mid] = frac * irr[i_l] + (1.0 - frac) * irr[i_s]
    return out


def stellar_weight(nu, spectrum: SolarSpectrum):
    """Stellar irradiance per unit wavenumber, solar_intensity_90.f90 (74-108).

    ``nu`` in cm-1. F_lambda interpolated linearly in lambda times lambda^2
    (W m-2 (m-1)-1); 0 short of the data; beyond it (R_star/1 AU)^2 B_nu(T_eff)
    with B_nu from planck_90.f90 (no factor pi, as in the Fortran, line 93).
    """
    nu = np.asarray(nu, dtype=float)
    nu_m = nu * 100.0
    lam = 1.0 / nu_m
    wl = spectrum.wavelength_m
    n = wl.size
    idx = np.searchsorted(wl, lam, side="right")
    out = np.zeros_like(lam)
    tail = idx >= n
    out[tail] = planck_weight(nu[tail], spectrum.t_eff_used) * (
        spectrum.radius_used / ASTRONOMICAL_UNIT) ** 2
    mid = (idx > 0) & ~tail
    out[mid] = _solar_intensity(lam[mid], spectrum) * lam[mid] ** 2
    return out


def _rayleigh_jeans_tail(sol, lam):
    """rayleigh_jeans_tail.f90 lines 34-38: irradiance beyond ``lam``."""
    return (2.0 * C_LIGHT * K_BOLTZMANN * sol.t_eff_used / (3.0 * lam ** 3)
            * (sol.radius_used / ASTRONOMICAL_UNIT) ** 2)


def _trapezoid(x, y):
    """trapezoid.f lines 43-47."""
    x, y = np.asarray(x), np.asarray(y)
    return 0.5 * float(np.sum((x[1:] - x[:-1]) * (y[1:] + y[:-1])))


def solar_fractions(bands_cm1, exclusions, spectrum: SolarSpectrum,
                    enhance: bool = True, bands_m=None):
    """Normalised stellar flux per band (block 2), port of make_block_2_1.f90.

    Total = data integral + Rayleigh-Jeans tail (lines 97-115). With
    ``enhance``, the band with the shortest lower limit takes the flux short of
    it, and the band with the longest upper limit the flux (and tail) beyond it
    (lines 120-144, 251-260). Excluded bands are subtracted (lines 263-270).
    No instrument filter.
    """
    sol = spectrum
    wl_s, wl_l = _bands_m(bands_cm1, bands_m)
    n_band = wl_s.size
    binned = sol.bin_bounds_m is not None
    wl, irr = sol.wavelength_m, sol.irradiance_per_m
    if not binned:
        total = _trapezoid(wl, irr)
        sol_begin, sol_end = wl[0], wl[-1]
    else:
        bb = sol.bin_bounds_m
        bandsize = np.abs(bb[:, 1] - bb[:, 0])
        total = float(np.sum(bandsize * irr))
        sol_begin, sol_end = bb[0, 0], bb[-1, 1]
    irradiance_tail = float(_rayleigh_jeans_tail(sol, sol_end))
    total += irradiance_tail

    i_first = i_last = None
    if enhance:
        i_first, i_last = 0, n_band - 1
        for i in range(n_band):
            if wl_s[i] < wl_s[i_first]:
                i_first = i
            if wl_l[i] > wl_l[i_last]:
                i_last = i

    frac = np.zeros(n_band)
    for i in range(n_band):
        begin, end = wl_s[i], wl_l[i]
        if enhance and i == i_first:
            begin = min(sol_begin, begin)
        if enhance and i == i_last:
            end = max(sol_end, end)
        if begin > sol_end:
            frac[i] = (_rayleigh_jeans_tail(sol, begin)
                       - _rayleigh_jeans_tail(sol, end)) / total
            continue
        if end > sol_end:
            tail_band = irradiance_tail - _rayleigh_jeans_tail(sol, end)
            end = sol_end
        else:
            tail_band = 0.0
        if not binned:
            # inner_bracket.f lines 55-64: first wl > begin, last wl < end.
            i_short = np.searchsorted(wl, begin, side="right")
            i_long = np.searchsorted(wl, end, side="left") - 1
            x = np.concatenate([[begin], wl[i_short:i_long + 1], [end]])
            y = np.concatenate([_solar_intensity(begin, sol),
                                irr[i_short:i_long + 1],
                                _solar_intensity(end, sol)])
            frac[i] = (_trapezoid(x, y) + tail_band) / total
        else:
            # lines 184-209
            n = wl.size
            i_short = next((k for k in range(n) if begin < bb[k, 1]), n)
            i_long = next((k for k in range(n - 1, -1, -1) if end > bb[k, 0]), -1)
            s = 0.0
            for j in range(i_short, i_long + 1):
                if i_short == i_long:
                    bw = end - begin
                elif j == i_short:
                    bw = bb[j, 1] - begin
                elif j == i_long:
                    bw = end - bb[j, 0]
                else:
                    bw = bandsize[j]
                s += bw * irr[j]
            frac[i] = (s + tail_band) / total

    if enhance:
        if wl_l[i_last] > wl[-1]:
            irradiance_tail = float(_rayleigh_jeans_tail(sol, wl_l[i_last]))
        frac[i_last] += irradiance_tail / total

    for i, exc in enumerate(exclusions or []):
        for j in exc:
            frac[i] -= frac[j - 1]
    return frac


# --------------------------------------------------------------------------
# Block 3: Rayleigh scattering
# --------------------------------------------------------------------------

def rayleigh_scatter_air(lam):
    """rayleigh_scatter_air.f lines 39-59: Edlen dry-air mass scattering
    coefficient at STP (m2 kg-1), 0 below 0.175 um."""
    lam = np.asarray(lam, dtype=float)
    lm2_lim = 1.0 / np.maximum(lam, 0.175e-6) ** 2
    m1 = (6.78606e-05 + 3.11180e+10 / (1.46e+14 - lm2_lim)
          + 2.69425e+08 / (4.1e+13 - lm2_lim))
    lm2 = 1.0 / (lam * lam)
    k = ((8.0 * PI ** 3 / 3.0) * (((m1 + 2.0) * m1 * lm2) ** 2 / N_AVOGADRO)
         * ((6.0 + 3.0 * RHO_N) / (6.0 - 7.0 * RHO_N))
         * (MOL_WEIGHT_AIR / RHO_AIR_STP ** 2))
    return np.where(lam < 0.1750001e-6, 0.0, k)


# gas_list_pcf.F90: identifier, molar_weight (303-378), depolarization_factor
# (449-490), rayleigh_cutoff (493-508) for the gases SOCRATES has refractive
# indices for (refract_re_ccf.f90) and the other low-numbered gases (n - 1 = 0).
_GAS = {
    #        id  molar_weight  depol   cutoff (m)
    "h2o": (1, 18.0153, 0.0, 175.0e-09),
    "co2": (2, 44.0100, 0.0922, 167.1e-09),
    "o3": (3, 47.9982, 0.0, 0.0),
    "n2o": (4, 44.0128, 0.1197, 0.0),
    "co": (5, 28.0106, 0.08, 0.0),
    "ch4": (6, 16.0430, 0.0, 0.0),
    "o2": (7, 31.9988, 0.06, 175.0e-09),
    "no": (8, 30.0061, 0.0218, 0.0),
    "so2": (9, 64.0628, 0.0, 0.0),
    "no2": (10, 46.0055, 0.0, 0.0),
    "nh3": (11, 17.0306, 0.0, 0.0),
    "hno3": (12, 63.0129, 0.0, 0.0),
    "n2": (13, 28.0134, 0.0305, 79.8e-09),
    "h2": (23, 2.01588, 0.0221, 0.0),
    "he": (24, 4.002602, 0.025, 0.0),
    "ar": (37, 39.948, 0.0006, 0.0),
}

# refract_re_ccf.f90 lines 20-68: (wavelength_min, wavelength_max, p, T).
_REFRACT_PARAM = {
    "n2": (0.4679e-06, 2.0587e-06, 101325.0, 273.15),
    "o2": (0.4000e-06, 1.8000e-06, 101325.0, 293.15),
    "h2o": (0.3500e-06, 1.2000e-06, 1333.0, 293.15),
    "ar": (0.1404e-06, 0.5677e-06, 101325.0, 273.15),
    "co2": (0.1807e-06, 1.6945e-06, 101325.0, 273.15),
    "ch4": (0.5290e-06, 0.6585e-06, 101325.0, 293.15),
    "h2": (0.1680e-06, 1.6945e-06, 101325.0, 273.15),
    "he": (0.2753e-06, 0.5462e-06, 101325.0, 273.15),
}


def _refract_re_m1_gas(gas, lam):
    """refract_re_ccf.f90 refract_re_m1_gas: (n - 1) at the reference p, T."""
    w = lam * 1.0e6
    w2 = w ** (-2)
    if gas == "n2":
        return 6.8552e-05 + 3.243157e-02 / (144.0 - w2)
    if gas == "o2":
        return 1.181494e-04 + 9.708931e-03 / (75.4 - w2)
    if gas == "h2o":
        return 1.022e-08 * (295.235 + 2.6422 * w2 - 0.032380 * w ** (-4)
                            + 0.004028 * w ** (-6))
    if gas == "ar":
        return (2.50141e-03 / (91.012 - w2) + 5.00283e-04 / (87.892 - w2)
                + 5.22343e-02 / (214.02 - w2))
    if gas == "co2":
        return (6.99100e-02 / (166.175 - w2) + 1.44720e-03 / (79.609 - w2)
                + 6.42941e-05 / (56.3064 - w2) + 5.21306e-05 / (46.0196 - w2)
                + 1.46847e-06 / (0.0584738 - w2))
    if gas == "ch4":
        return 0.00042607 + 6.1396687e-06 / w ** 2
    if gas == "h2":
        return 0.0148956 / (180.7 - w2) + 0.0049037 / (92.0 - w2)
    if gas == "he":
        return 0.014755297 / (426.2974 - w2)
    return np.zeros_like(lam)


def _refract_re_m1(gas, lam):
    """refract_re_ccf.f90 refract_re_m1: clamp lambda to the fit range, scale
    to STP (n - 1 proportional to density)."""
    lam = np.asarray(lam, dtype=float)
    if gas not in _REFRACT_PARAM:
        return np.zeros_like(lam)
    wmin, wmax, p, t = _REFRACT_PARAM[gas]
    m1 = _refract_re_m1_gas(gas, np.clip(lam, wmin, wmax))
    return m1 * P_STP * t / (p * T_STP)


def rayleigh_scatter(gas, lam):
    """rayleigh_scatter.f90 lines 32-47: STP mass scattering coefficient of
    one gas (m2 kg-1)."""
    gas = gas.lower()
    if gas not in _GAS:
        raise KeyError(f"no SOCRATES Rayleigh data for gas {gas!r}")
    _, mw, depol, cutoff = _GAS[gas]
    lam = np.asarray(lam, dtype=float)
    rho_stp = P_STP * mw * 1.0e-03 / (R_GAS * T_STP)
    m1 = _refract_re_m1(gas, lam)
    k = ((8.0 * PI ** 3 / 3.0) * (((m1 + 2.0) * m1 / lam ** 2) ** 2 / N_AVOGADRO)
         * ((6.0 + 3.0 * depol) / (6.0 - 7.0 * depol))
         * (mw * 1.0e-03 / rho_stp ** 2))
    return np.where(lam < cutoff + 0.1e-12, 0.0, k)


def _rayleigh_band_mean(bands_cm1, spectrum, fn, bands_m=None):
    """make_block_3_1.f90 lines 68-127/131-151: per band, the stellar-weighted
    trapezoid mean of ``fn(lambda)`` over the band edges plus the spectrum
    points inside (point_bracket: first wl > short, last wl <= long).
    As in the Fortran, band exclusions play no part in block 3."""
    wl_s, wl_l = _bands_m(bands_cm1, bands_m)
    wl, irr = spectrum.wavelength_m, spectrum.irradiance_per_m
    out = []
    for s, l in zip(wl_s, wl_l):
        i_begin = np.searchsorted(wl, s, side="right")
        i_end = np.searchsorted(wl, l, side="right") - 1
        x = np.concatenate([[s], wl[i_begin:i_end + 1], [l]])
        w = np.concatenate([_solar_intensity(s, spectrum), irr[i_begin:i_end + 1],
                            _solar_intensity(l, spectrum)])
        den = max(_trapezoid(x, w), np.finfo(float).tiny)
        out.append(_trapezoid(x, w * fn(x)) / den)
    return np.array(out)


def rayleigh_air(bands_cm1, exclusions, spectrum: SolarSpectrum, bands_m=None):
    """Block 3 subtype 0 (ip_rayleigh_total): dry air, rayleigh_scatter_air.

    ``exclusions`` is accepted for a uniform interface but unused: SOCRATES's
    make_block_3_1.f90 does not subtract excluded bands from block 3.
    """
    return _rayleigh_band_mean(bands_cm1, spectrum, rayleigh_scatter_air, bands_m)


def rayleigh_per_gas(bands_cm1, exclusions, spectrum: SolarSpectrum, gases,
                     bands_m=None):
    """Block 3 subtype 1 (ip_rayleigh_custom): ``[n_band, n_gas]`` STP mass
    scattering coefficients per gas (rayleigh_scatter.f90), stellar-weighted.
    ``exclusions`` unused, as in make_block_3_1.f90."""
    cols = [_rayleigh_band_mean(bands_cm1, spectrum,
                                lambda x, g=g: rayleigh_scatter(g, x), bands_m)
            for g in gases]
    return np.stack(cols, axis=1)
