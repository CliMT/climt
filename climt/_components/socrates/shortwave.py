"""SOCRATES 25.11 shortwave radiation TendencyComponent."""
from __future__ import annotations

import numpy as np
from sympl import get_constant

from ..._core import ensure_contiguous_state
from ..._core.fortran import load_extension
from ..._core.initialization import set_num_shortwave_bands
from ._base import _DEFAULT_DECORR_PA, _SocratesRadiationBase
from ._column import band_albedos

_socrates = load_extension("_socrates")


class SocratesShortwave(_SocratesRadiationBase):
    """SOCRATES 25.11 two-stream shortwave radiation component.

    Gases listed by the spectral file are converted to moist-air mass
    fractions (``l_mixing_ratio = .false.``), using ``molar_mass_of_dry_air``
    from the registry (Earth's 28.970 g mol^-1 unless a profile sets another).
    Note that SOCRATES internally hard-codes dry-air molar mass
    (0.028966 kg mol^-1 in ``rad_ccf.F90``) in its self-broadening gas
    fraction and H2O foreign-continuum scaling.

    Visible and near-infrared surface albedos are mapped onto each spectral
    band according to whether its band centre ``0.5 * (wavelength_short +
    wavelength_long)`` lies below 0.7 micrometres (visible) or at/above
    0.7 micrometres (near-IR).

    Cloud water paths (in-cloud kg m^-2) and particle sizes (micrometres)
    following climt/RRTMG conventions are converted internally to gridbox-mean
    mass mixing ratios (kg kg^-1), phase-split cloud fractions, and metres
    (liquid droplet effective radius; ice effective dimension ``D_e`` for
    SOCRATES ice type 8). SOCRATES treats mixed-phase layers as separate liquid
    and ice sub-parts (``ip_cloud_combine_ice_water``).

    Non-packaged spectral files (e.g. TRAPPIST-1e, Mars) are fetched on demand
    into ``$CLIMT_SOCRATES_DATA_DIR`` (or ``$XDG_CACHE_HOME/climt/socrates``,
    else ``~/.cache/climt/socrates``).
    """

    #: Public name -> attribute holding the per-call value (see Scenarios).
    grouped_parameters = {"stellar_irradiance": "_solar_const"}

    def __init__(
        self,
        spectral_file="sp_sw_ga9",
        mcica_file=None,
        cloud_overlap_method="maximum_random",
        mcica=False,
        seed=None,
        trace_gases=(),
        band_fluxes=False,
        cloud_vertical_decorr=_DEFAULT_DECORR_PA,
        **kwargs,
    ):
        extra_inputs = {
            "solar_zenith_angle": {"dims": ["*"], "units": "radians"},
            "surface_albedo_for_direct_shortwave": {
                "dims": ["*"],
                "units": "dimensionless",
            },
            "surface_albedo_for_direct_near_infrared": {
                "dims": ["*"],
                "units": "dimensionless",
            },
            "surface_albedo_for_diffuse_near_infrared": {
                "dims": ["*"],
                "units": "dimensionless",
            },
            "surface_albedo_for_diffuse_shortwave": {
                "dims": ["*"],
                "units": "dimensionless",
            },
            "flux_adjustment_for_earth_sun_distance": {
                "dims": [],
                "units": "dimensionless",
            },
        }
        diagnostics = {
            "upwelling_shortwave_flux_in_air": {
                "dims": ["interface_levels", "*"],
                "units": "W m^-2",
            },
            "downwelling_shortwave_flux_in_air": {
                "dims": ["interface_levels", "*"],
                "units": "W m^-2",
            },
            "upwelling_shortwave_flux_in_air_assuming_clear_sky": {
                "dims": ["interface_levels", "*"],
                "units": "W m^-2",
            },
            "downwelling_shortwave_flux_in_air_assuming_clear_sky": {
                "dims": ["interface_levels", "*"],
                "units": "W m^-2",
            },
            "air_temperature_tendency_from_shortwave_assuming_clear_sky": {
                "dims": ["mid_levels", "*"],
                "units": "degK day^-1",
            },
            "air_temperature_tendency_from_shortwave": {
                "dims": ["mid_levels", "*"],
                "units": "degK day^-1",
            },
        }
        if band_fluxes:
            diagnostics["upwelling_shortwave_flux_in_air_per_band"] = {
                "dims": ["interface_levels", "*", "num_shortwave_bands"],
                "units": "W m^-2",
            }
            diagnostics["downwelling_shortwave_flux_in_air_per_band"] = {
                "dims": ["interface_levels", "*", "num_shortwave_bands"],
                "units": "W m^-2",
            }

        self._init_socrates(
            ext=_socrates,
            component_name="SocratesShortwave",
            alternative="CorkShortwaveRadiation",
            is_sw=True,
            spectral_file=spectral_file,
            mcica_file=mcica_file,
            cloud_overlap_method=cloud_overlap_method,
            mcica=mcica,
            seed=seed,
            trace_gases=trace_gases,
            band_fluxes=band_fluxes,
            cloud_vertical_decorr=cloud_vertical_decorr,
            extra_inputs=extra_inputs,
            diagnostic_properties=diagnostics,
            **kwargs,
        )
        self._solar_const = float(get_constant("stellar_irradiance", "W/m^2"))
        set_num_shortwave_bands(self._n_band)

    @property
    def num_shortwave_bands(self) -> int:
        return self._n_band

    @ensure_contiguous_state
    def array_call(self, state):
        n_layer, n_profile, common_kwargs, _ = self._prepare_common_inputs(state)

        cos_z = np.cos(np.asarray(state["solar_zenith_angle"], dtype=np.float64)).reshape(
            n_profile
        )
        cos_zenith_angle = np.where(cos_z > 1e-12, cos_z, 0.0)

        flux_adj = float(
            np.asarray(
                state["flux_adjustment_for_earth_sun_distance"], dtype=np.float64
            ).item()
        )
        solar_irrad = np.full(
            n_profile, self._solar_const * flux_adj, dtype=np.float64
        )

        albedo_dir = np.ascontiguousarray(
            band_albedos(
                self._wavelength_short,
                self._wavelength_long,
                np.asarray(
                    state["surface_albedo_for_direct_shortwave"], dtype=np.float64
                ).reshape(n_profile),
                np.asarray(
                    state["surface_albedo_for_direct_near_infrared"], dtype=np.float64
                ).reshape(n_profile),
            ),
            dtype=np.float64,
        )
        albedo_diff = np.ascontiguousarray(
            band_albedos(
                self._wavelength_short,
                self._wavelength_long,
                np.asarray(
                    state["surface_albedo_for_diffuse_shortwave"], dtype=np.float64
                ).reshape(n_profile),
                np.asarray(
                    state["surface_albedo_for_diffuse_near_infrared"], dtype=np.float64
                ).reshape(n_profile),
            ),
            dtype=np.float64,
        )

        flux_up = np.empty((n_layer + 1, n_profile), dtype=np.float64)
        flux_down = np.empty((n_layer + 1, n_profile), dtype=np.float64)
        flux_direct = np.empty((n_layer + 1, n_profile), dtype=np.float64)
        heating_rate = np.empty((n_layer, n_profile), dtype=np.float64)
        flux_up_clear = np.empty((n_layer + 1, n_profile), dtype=np.float64)
        flux_down_clear = np.empty((n_layer + 1, n_profile), dtype=np.float64)
        heating_rate_clear = np.empty((n_layer, n_profile), dtype=np.float64)

        band_kwargs = {}
        if self._band_fluxes:
            flux_up_band = np.empty(
                (self._n_band, n_layer + 1, n_profile), dtype=np.float64
            )
            flux_down_band = np.empty(
                (self._n_band, n_layer + 1, n_profile), dtype=np.float64
            )
            flux_direct_band = np.empty(
                (self._n_band, n_layer + 1, n_profile), dtype=np.float64
            )
            band_kwargs = {
                "flux_up_band": flux_up_band,
                "flux_down_band": flux_down_band,
                "flux_direct_band": flux_direct_band,
            }

        self._ext.shortwave(
            self._handle,
            cos_zenith_angle=cos_zenith_angle,
            solar_irrad=solar_irrad,
            albedo_dir=albedo_dir,
            albedo_diff=albedo_diff,
            flux_up=flux_up,
            flux_down=flux_down,
            flux_direct=flux_direct,
            heating_rate=heating_rate,
            flux_up_clear=flux_up_clear,
            flux_down_clear=flux_down_clear,
            heating_rate_clear=heating_rate_clear,
            **common_kwargs,
            **band_kwargs,
        )

        tendencies = {"air_temperature": heating_rate}
        diagnostics = {
            "upwelling_shortwave_flux_in_air": flux_up,
            "downwelling_shortwave_flux_in_air": flux_down,
            "upwelling_shortwave_flux_in_air_assuming_clear_sky": flux_up_clear,
            "downwelling_shortwave_flux_in_air_assuming_clear_sky": flux_down_clear,
            "air_temperature_tendency_from_shortwave": heating_rate * self._secs_per_day,
            "air_temperature_tendency_from_shortwave_assuming_clear_sky": (
                heating_rate_clear * self._secs_per_day
            ),
        }
        if self._band_fluxes:
            diagnostics["upwelling_shortwave_flux_in_air_per_band"] = (
                np.ascontiguousarray(np.moveaxis(flux_up_band, 0, -1))
            )
            diagnostics["downwelling_shortwave_flux_in_air_per_band"] = (
                np.ascontiguousarray(np.moveaxis(flux_down_band, 0, -1))
            )

        return tendencies, diagnostics
