"""SOCRATES 25.11 longwave radiation TendencyComponent."""
from __future__ import annotations

import numpy as np

from ..._core import ensure_contiguous_state
from ..._core.fortran import load_extension
from ..._core.initialization import set_num_longwave_bands
from ._base import _DEFAULT_DECORR_PA, _SocratesRadiationBase

_socrates = load_extension("_socrates")


class SocratesLongwave(_SocratesRadiationBase):
    """SOCRATES 25.11 two-stream longwave radiation component.

    Gases listed by the spectral file are converted to moist-air mass
    fractions (``l_mixing_ratio = .false.``), using ``molar_mass_of_dry_air``
    from the registry (Earth's 28.970 g mol^-1 unless a profile sets another).
    Note that SOCRATES internally hard-codes dry-air molar mass
    (0.028966 kg mol^-1 in ``rad_ccf.F90``) in its self-broadening gas
    fraction and H2O foreign-continuum scaling.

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

    def __init__(
        self,
        spectral_file="sp_lw_ga9",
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
            "surface_longwave_emissivity": {
                "dims": ["num_longwave_bands", "*"],
                "units": "dimensionless",
            }
        }
        diagnostics = {
            "upwelling_longwave_flux_in_air": {
                "dims": ["interface_levels", "*"],
                "units": "W m^-2",
            },
            "downwelling_longwave_flux_in_air": {
                "dims": ["interface_levels", "*"],
                "units": "W m^-2",
            },
            "upwelling_longwave_flux_in_air_assuming_clear_sky": {
                "dims": ["interface_levels", "*"],
                "units": "W m^-2",
            },
            "downwelling_longwave_flux_in_air_assuming_clear_sky": {
                "dims": ["interface_levels", "*"],
                "units": "W m^-2",
            },
            "air_temperature_tendency_from_longwave_assuming_clear_sky": {
                "dims": ["mid_levels", "*"],
                "units": "degK day^-1",
            },
            "air_temperature_tendency_from_longwave": {
                "dims": ["mid_levels", "*"],
                "units": "degK day^-1",
            },
        }
        if band_fluxes:
            diagnostics["upwelling_longwave_flux_in_air_per_band"] = {
                "dims": ["interface_levels", "*", "num_longwave_bands"],
                "units": "W m^-2",
            }
            diagnostics["downwelling_longwave_flux_in_air_per_band"] = {
                "dims": ["interface_levels", "*", "num_longwave_bands"],
                "units": "W m^-2",
            }

        self._init_socrates(
            ext=_socrates,
            component_name="SocratesLongwave",
            alternative="CorkLongwaveRadiation",
            is_sw=False,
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
        set_num_longwave_bands(self._n_band)

    @property
    def num_longwave_bands(self) -> int:
        return self._n_band

    @ensure_contiguous_state
    def array_call(self, state):
        n_layer, n_profile, common_kwargs, t_ground = self._prepare_common_inputs(state)

        emissivity = np.asarray(
            state["surface_longwave_emissivity"], dtype=np.float64
        )
        surface_albedo = np.ascontiguousarray(1.0 - emissivity, dtype=np.float64)

        flux_up = np.empty((n_layer + 1, n_profile), dtype=np.float64)
        flux_down = np.empty((n_layer + 1, n_profile), dtype=np.float64)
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
            band_kwargs = {
                "flux_up_band": flux_up_band,
                "flux_down_band": flux_down_band,
            }

        self._ext.longwave(
            self._handle,
            t_ground=t_ground,
            surface_albedo=surface_albedo,
            flux_up=flux_up,
            flux_down=flux_down,
            heating_rate=heating_rate,
            flux_up_clear=flux_up_clear,
            flux_down_clear=flux_down_clear,
            heating_rate_clear=heating_rate_clear,
            **common_kwargs,
            **band_kwargs,
        )

        tendencies = {"air_temperature": heating_rate}
        diagnostics = {
            "upwelling_longwave_flux_in_air": flux_up,
            "downwelling_longwave_flux_in_air": flux_down,
            "upwelling_longwave_flux_in_air_assuming_clear_sky": flux_up_clear,
            "downwelling_longwave_flux_in_air_assuming_clear_sky": flux_down_clear,
            "air_temperature_tendency_from_longwave": heating_rate * self._secs_per_day,
            "air_temperature_tendency_from_longwave_assuming_clear_sky": (
                heating_rate_clear * self._secs_per_day
            ),
        }
        if self._band_fluxes:
            diagnostics["upwelling_longwave_flux_in_air_per_band"] = np.ascontiguousarray(
                np.moveaxis(flux_up_band, 0, -1)
            )
            diagnostics["downwelling_longwave_flux_in_air_per_band"] = (
                np.ascontiguousarray(np.moveaxis(flux_down_band, 0, -1))
            )

        return tendencies, diagnostics
