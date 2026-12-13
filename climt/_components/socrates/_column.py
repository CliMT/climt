"""Column-level physical and geometric unit conversions for SOCRATES."""
from __future__ import annotations

import math

import numpy as np

_MICRON_TO_METRE = 1.0e-6
_VIS_NIR_SPLIT_M = 0.7e-6

# SOCRATES ice type 8 (scheme 12: ip_ice_agg_de / ip_ice_fu_phf in rad_pcf.F90
# and opt_prop_fu_phf_mod.F90) expects the effective dimension
#   D_e = (3/2) * (volume / projected area)
# in metres (valid range 7.0e-6 to 1.7e-4 m in ga9).
# socrates_set_cld_dim.F90 (lines 374-375, 404-408) converts Fu (1996)
# generalised effective size D_ge = (2*sqrt(3)/3) * (volume / projected area)
# to D_e via:
#   dge2de = (3/2) * (3 / (2*sqrt(3))) = 9 / (4*sqrt(3)) ~= 1.2990381
# In climt / RRTMG (default cloud_ice_properties="ebert_curry_two"),
# cloud_ice_particle_size is the Ebert & Curry (1992) effective radius r_ec
# in micrometres, related to Fu's D_ge in rrtmg_lw_cldprop.f90 (line 61) and
# rrtmg_sw_cldprop.f90 (line 86) by D_ge = 1.0315 * r_ec.
# Combining these gives D_e = dge2de * 1.0315 * r_ec ~= 1.3399578 * r_ec.
_DGE_TO_DE = 9.0 / (4.0 * math.sqrt(3.0))
_REC_TO_DGE = 1.0315
_ICE_SIZE_TO_DE = _DGE_TO_DE * _REC_TO_DGE


def layer_mass(p_interface: np.ndarray, g: float) -> np.ndarray:
    """Return positive layer column mass ``|dp| / g`` in kg m^-2.

    Works identically for bottom-up (surface first) and top-down interface
    pressure arrays with pressure along axis 0.
    """
    p_int = np.asarray(p_interface, dtype=np.float64)
    return np.abs(np.diff(p_int, axis=0)) / float(g)


def moist_density(
    p: np.ndarray,
    T: np.ndarray,
    q: np.ndarray,
    R_dry: float,
    R_vapour: float,
) -> np.ndarray:
    """Return moist-air density ``p / (R_dry * T * (1 + (R_v/R_dry - 1) * q))`` in kg m^-3."""
    p_arr = np.asarray(p, dtype=np.float64)
    t_arr = np.asarray(T, dtype=np.float64)
    q_arr = np.asarray(q, dtype=np.float64)
    r_d = float(R_dry)
    r_v = float(R_vapour)
    virtual_temp = t_arr * (1.0 + (r_v / r_d - 1.0) * q_arr)
    return p_arr / (r_d * virtual_temp)


def cloud_inputs(
    cloud_frac: np.ndarray,
    lwp_in_cloud: np.ndarray,
    iwp_in_cloud: np.ndarray,
    r_liq_um: np.ndarray,
    d_ice_um: np.ndarray,
    mass: np.ndarray,
) -> dict[str, np.ndarray]:
    """Convert climt/RRTMG cloud state arrays to SOCRATES RUNES inputs.

    climt stores in-cloud liquid/ice water paths (kg m^-2) and particle sizes
    in micrometres, whereas SOCRATES RUNES (with ``ip_cloud_combine_ice_water``)
    expects gridbox-mean mass mixing ratios (kg kg^-1), separate phase cloud
    fractions summing to ``cloud_frac``, and characteristic dimensions in
    metres:

    - ``liq_mmr = cloud_frac * lwp_in_cloud / mass``
    - ``ice_mmr = cloud_frac * iwp_in_cloud / mass``
    - ``liq_frac = cloud_frac * lwp_in_cloud / (lwp_in_cloud + iwp_in_cloud)``
      (0 where both water paths are 0)
    - ``ice_frac = cloud_frac * iwp_in_cloud / (lwp_in_cloud + iwp_in_cloud)``
      (0 where both water paths are 0)
    - ``liq_dim = r_liq_um * 1e-6`` (liquid droplet effective radius in m)
    - ``ice_dim``: SOCRATES ice type 8 (scheme 12, ``ip_ice_agg_de`` /
      ``ip_ice_fu_phf`` in ``rad_pcf.F90`` and ``opt_prop_fu_phf_mod.F90``)
      expects effective dimension ``D_e = (3/2) * volume / projected_area`` in
      metres. In ``climt``, ``cloud_ice_particle_size`` follows RRTMG's
      default ``ebert_curry_two`` effective radius ``r_ec`` in micrometres,
      which maps to Fu (1996) ``D_ge = 1.0315 * r_ec`` (``rrtmg_lw_cldprop.f90``
      line 61) and from ``D_ge`` to ``D_e`` via
      ``dge2de = 9 / (4 * sqrt(3))`` (``socrates_set_cld_dim.F90`` lines
      374-375, 404-408), giving ``ice_dim = d_ice_um * 1.0315 * 9/(4*sqrt(3)) * 1e-6``.
    """
    cf = np.asarray(cloud_frac, dtype=np.float64)
    lwp = np.asarray(lwp_in_cloud, dtype=np.float64)
    iwp = np.asarray(iwp_in_cloud, dtype=np.float64)
    r_liq = np.asarray(r_liq_um, dtype=np.float64)
    d_ice = np.asarray(d_ice_um, dtype=np.float64)
    layer_m = np.asarray(mass, dtype=np.float64)

    liq_mmr = cf * lwp / layer_m
    ice_mmr = cf * iwp / layer_m

    total_wp = lwp + iwp
    cf_b, lwp_b, iwp_b, total_b = np.broadcast_arrays(cf, lwp, iwp, total_wp)
    positive_wp = total_b > 0.0
    liq_frac = np.divide(
        cf_b * lwp_b,
        total_b,
        out=np.zeros(total_b.shape, dtype=np.float64),
        where=positive_wp,
    )
    ice_frac = np.divide(
        cf_b * iwp_b,
        total_b,
        out=np.zeros(total_b.shape, dtype=np.float64),
        where=positive_wp,
    )

    return {
        "liq_mmr": liq_mmr,
        "ice_mmr": ice_mmr,
        "liq_frac": liq_frac,
        "ice_frac": ice_frac,
        "liq_dim": r_liq * _MICRON_TO_METRE,
        "ice_dim": d_ice * (_ICE_SIZE_TO_DE * _MICRON_TO_METRE),
    }


def band_albedos(
    wavelength_short: np.ndarray,
    wavelength_long: np.ndarray,
    vis: np.ndarray,
    nir: np.ndarray,
) -> np.ndarray:
    """Map visible and near-IR albedos onto SOCRATES bands by band centre.

    Bands with centre ``0.5 * (wavelength_short + wavelength_long) < 0.7e-6`` m
    receive ``vis``; all other bands receive ``nir``. Returns shape
    ``(n_band, n_profile)``.
    """
    wl_short = np.asarray(wavelength_short, dtype=np.float64)
    wl_long = np.asarray(wavelength_long, dtype=np.float64)
    vis_arr = np.atleast_1d(np.asarray(vis, dtype=np.float64))
    nir_arr = np.atleast_1d(np.asarray(nir, dtype=np.float64))
    vis_arr, nir_arr = np.broadcast_arrays(vis_arr, nir_arr)

    band_centre = 0.5 * (wl_short + wl_long)
    is_vis = band_centre < _VIS_NIR_SPLIT_M
    return np.where(is_vis[:, np.newaxis], vis_arr[np.newaxis, :], nir_arr[np.newaxis, :])
