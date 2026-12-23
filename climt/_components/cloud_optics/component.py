"""Cloud optical properties for the CORK radiation scheme."""

import importlib_resources
import numpy as np
from sympl import DiagnosticComponent

from ..._core.jax_support import is_jax_array, require_x64
from ..cork.lw.kernels import DIFFUSIVITY_FACTOR
from ..socrates._column import _ICE_SIZE_TO_DE

_MICRON = 1.0e-6

_CF = "cloud_area_fraction_in_atmosphere_layer"
_LWP = "mass_content_of_cloud_liquid_water_in_atmosphere_layer"
_IWP = "mass_content_of_cloud_ice_in_atmosphere_layer"
_R_LIQ = "cloud_water_droplet_radius"
_D_ICE = "cloud_ice_particle_size"


def _load_table():
    path = importlib_resources.files(
        "climt._data.cork.cloud_optics").joinpath("earth_cloud_optics.npz")
    with importlib_resources.as_file(path) as f:
        with np.load(f) as data:
            return {name: np.array(data[name]) for name in data.files}


def _interpolate(xp, size, sizes, values):
    """(nband,) + size.shape -> size.shape + (nband,), linear in 1/size and
    held constant outside the table."""
    x = 1.0 / xp.clip(size, sizes[0], sizes[-1])
    nodes = 1.0 / sizes[::-1]
    return xp.stack(
        [xp.interp(x, nodes, band[::-1]) for band in values], axis=-1)


class CorkCloudOptics(DiagnosticComponent):
    """
    Cloud optical properties for ``CorkLongwaveRadiation`` and
    ``CorkShortwaveRadiation`` from the cloud fields of ``SimCloud``.

    The properties are band averages of SOCRATES 25.11's monochromatic
    single-scattering data (Mie droplets, ``type5``; ice aggregates,
    ``type8``; BSD licence, shipped with the table), built by
    ``scripts/cork_cloud_optics/build_table.py``. The averages are optically
    thin: extinction weighted by the solar spectrum (shortwave) or a 250 K
    Planck function (longwave), single-scattering albedo by the extinction,
    asymmetry by the scattering. In the wide 3250-8000 cm^-1 band a thick
    average would give an albedo higher by 0.02-0.08. The longwave has
    absorption only, as CORK's longwave solver has.

    Water paths are in-cloud. The droplet size is the effective radius,
    clipped to 1.5-50 um. ``cloud_ice_particle_size`` is the Ebert and Curry
    (1992) effective radius r; the data's effective dimension is
    DE = 3/2 volume / projected area = 1.33996 r. DE is clipped to the range
    of the table (about 8-300 um in the shortwave, 14-300 um in the
    longwave).

    CORK has no cloud overlap, so the cloud fraction f scales the in-cloud
    optical depth tau: tau f^1.5 in the shortwave (an approximation to random
    overlap), and in the longwave the optical depth whose emissivity is f
    times the in-cloud one, -ln(1 - f (1 - exp(-D tau))) / D with CORK's
    diffusivity factor D.

    Runs on JAX when any input is a ``jax.Array`` (64-bit required).
    """

    has_jax_kernel = True

    input_properties = {
        _CF: {"dims": ["mid_levels", "*"], "units": "dimensionless"},
        _LWP: {"dims": ["mid_levels", "*"], "units": "kg m^-2"},
        _IWP: {"dims": ["mid_levels", "*"], "units": "kg m^-2"},
        _R_LIQ: {"dims": ["mid_levels", "*"], "units": "micrometer"},
        _D_ICE: {"dims": ["mid_levels", "*"], "units": "micrometer"},
    }

    diagnostic_properties = {
        "longwave_optical_thickness_due_to_cloud": {
            "dims": ["mid_levels", "*", "num_longwave_bands"],
            "units": "dimensionless",
        },
        "shortwave_optical_thickness_due_to_cloud": {
            "dims": ["mid_levels", "*", "num_shortwave_bands"],
            "units": "dimensionless",
        },
        "single_scattering_albedo_due_to_cloud": {
            "dims": ["mid_levels", "*", "num_shortwave_bands"],
            "units": "dimensionless",
        },
        "cloud_asymmetry_parameter": {
            "dims": ["mid_levels", "*", "num_shortwave_bands"],
            "units": "dimensionless",
        },
    }

    def __init__(self, shortwave=None, longwave=None, overlap="scaled",
                 diffusivity_factor=DIFFUSIVITY_FACTOR, **kwargs):
        """
        Args:
            shortwave: (nband, 2) band edges in cm^-1. ``None`` means those of
                the Earth CORK table; other bands than those raise
                ``ValueError``, as the optics table has no others.
            longwave: the same for the longwave.
            overlap: ``"scaled"``, the only scheme (see the class docstring).
            diffusivity_factor: D of the longwave overlap scaling. It takes
                the same default as ``CorkLongwaveRadiation``; a non-default
                value must be passed to both.
        """
        if overlap != "scaled":
            raise ValueError(
                f"Unknown overlap {overlap!r}; the only one is 'scaled'.")
        self._diffusivity = diffusivity_factor
        self._table = _load_table()
        for region, bands in (("shortwave", shortwave),
                              ("longwave", longwave)):
            have = self._table[f"{region}_band_wavenumber_limits"]
            if bands is not None and not (
                    np.shape(bands) == have.shape
                    and np.allclose(bands, have)):
                raise ValueError(
                    f"The cloud optics table has only the {region} band edges "
                    f"{have.tolist()} cm^-1.")
        super().__init__(**kwargs)

    def array_call(self, state):
        arrays = [state[name] for name in self.input_properties]
        if any(is_jax_array(array) for array in arrays):
            require_x64(*arrays)
            import jax.numpy as xp
        else:
            xp = np
        fraction, lwp, iwp, r_liq, r_ice = (xp.asarray(a) for a in arrays)
        fraction = xp.clip(fraction, 0.0, 1.0)
        table = self._table

        def liquid(name):
            return _interpolate(
                xp, r_liq * _MICRON, table["droplet_radius"],
                table[f"liquid_{name}"])

        def ice(region, name):
            return _interpolate(
                xp, r_ice * (_ICE_SIZE_TO_DE * _MICRON),
                table[f"ice_dimension_{region}"],
                table[f"ice_{region}_{name}"])

        fraction = fraction[..., None]
        lwp, iwp = lwp[..., None], iwp[..., None]

        # Shortwave: extinction adds, ssa weights by extinction, g by
        # scattering.
        tau_liq = lwp * liquid("shortwave_mass_extinction_coefficient")
        tau_ice = iwp * ice("shortwave", "mass_extinction_coefficient")
        scat_liq = tau_liq * liquid("shortwave_single_scattering_albedo")
        scat_ice = tau_ice * ice("shortwave", "single_scattering_albedo")
        tau = tau_liq + tau_ice
        scat = scat_liq + scat_ice
        ssa = scat / xp.where(tau > 0.0, tau, 1.0)
        g = (scat_liq * liquid("shortwave_asymmetry")
             + scat_ice * ice("shortwave", "asymmetry")
             ) / xp.where(scat > 0.0, scat, 1.0)

        # Longwave: f times the in-cloud emissivity, written so that it stays
        # accurate for thin clouds (log1p) and overcast thick ones (log).
        d_tau = self._diffusivity * (
            lwp * liquid("longwave_mass_absorption_coefficient")
            + iwp * ice("longwave", "mass_absorption_coefficient"))
        thin = d_tau < 1.0
        small = xp.log1p(fraction * xp.expm1(-xp.where(thin, d_tau, 0.0)))
        large = xp.log(xp.maximum(
            (1.0 - fraction) + fraction * xp.exp(-d_tau),
            np.finfo(float).tiny))
        tau_lw = -xp.where(thin, small, large) / self._diffusivity

        return {
            "longwave_optical_thickness_due_to_cloud": tau_lw,
            "shortwave_optical_thickness_due_to_cloud": tau * fraction ** 1.5,
            "single_scattering_albedo_due_to_cloud": ssa,
            "cloud_asymmetry_parameter": g,
        }
