"""Surface fluxes, albedos and the split of shortwave over open water and ice bins."""
import numpy as np


def net_downward_fluxes(sw_down, sw_up, lw_down, lw_up, sensible, latent):
    """Net downward surface flux and net shortwave (W m-2)."""
    shortwave = sw_down - sw_up
    return shortwave + lw_down - lw_up - sensible - latent, shortwave


def split_shortwave(shortwave, fractions, albedo):
    """Absorbed shortwave per surface, S_k = S (1 - a_k)/(1 - mean albedo).

    ``fractions`` and ``albedo`` are (ncol, K), column 0 open water; Σ f S_k = S.
    """
    mean = (fractions * albedo).sum(-1, keepdims=True)
    return np.asarray(shortwave)[..., None] * (1.0 - albedo) / (1.0 - mean)


def bin_albedos(thickness, snow_depth, params):
    """Visible and near-infrared albedo of each ice bin."""
    h = np.asarray(thickness)
    if params.albedo_scheme == "tmw23":
        bare = 0.5 * (0.07 + 0.68) + 0.5 * (0.07 - 0.68) * np.tanh(-h / 0.67)
        bare_vis, bare_nir = bare, bare
    elif params.albedo_scheme == "b26":
        decay = np.exp(-h / params.ice_albedo_thickness_scale)
        ow = params.open_water_albedo
        bare_vis = params.bare_ice_albedo_visible - (params.bare_ice_albedo_visible - ow) * decay
        bare_nir = (params.bare_ice_albedo_near_infrared
                    - (params.bare_ice_albedo_near_infrared - ow) * decay)
    else:
        raise ValueError(f"unknown albedo_scheme {params.albedo_scheme!r}")
    cover = np.minimum(1.0, np.asarray(snow_depth) / params.snow_cover_depth)
    visible = (1 - cover) * bare_vis + cover * params.snow_albedo_visible
    near_infrared = (1 - cover) * bare_nir + cover * params.snow_albedo_near_infrared
    return visible, near_infrared


def broadband_albedo(visible, near_infrared, params):
    return params.visible_fraction * visible + (1 - params.visible_fraction) * near_infrared
