"""Shared base implementation for SocratesLongwave and SocratesShortwave."""
from __future__ import annotations

import logging
import math
import os
import sys

import numpy as np
from sympl import TendencyComponent, get_constant

from ..._core import get_interface_values
from ..._core.fortran import unavailable_error
from ._column import cloud_inputs, layer_mass, moist_density
from ._gases import GASES, gas_mass_fractions
from ._manifest import default_mcica_file
from ._spectral_files import resolve

_GAS_BY_SOCRATES_NAME = {gas.socrates_name: gas for gas in GASES.values()}

_CLOUD_INPUT_PROPERTIES = {
    "cloud_area_fraction_in_atmosphere_layer": {
        "dims": ["mid_levels", "*"],
        "units": "dimensionless",
    },
    "mass_content_of_cloud_ice_in_atmosphere_layer": {
        "dims": ["mid_levels", "*"],
        "units": "kg m^-2",
    },
    "mass_content_of_cloud_liquid_water_in_atmosphere_layer": {
        "dims": ["mid_levels", "*"],
        "units": "kg m^-2",
    },
    "cloud_ice_particle_size": {
        "dims": ["mid_levels", "*"],
        "units": "micrometer",
    },
    "cloud_water_droplet_radius": {
        "dims": ["mid_levels", "*"],
        "units": "micrometer",
    },
}

_BASE_INPUT_PROPERTIES = {
    "air_pressure": {"dims": ["mid_levels", "*"], "units": "Pa"},
    "air_pressure_on_interface_levels": {
        "dims": ["interface_levels", "*"],
        "units": "Pa",
    },
    "air_temperature": {"dims": ["mid_levels", "*"], "units": "degK"},
    "surface_temperature": {"dims": ["*"], "units": "degK"},
    "specific_humidity": {"dims": ["mid_levels", "*"], "units": "kg/kg"},
}

_DEFAULT_WATER_TYPE = 5
_DEFAULT_ICE_TYPE = 8
_DEFAULT_DECORR_PA = 20000.0


class _SpectrumResource:
    """Refcounted owner of a SOCRATES spectrum handle across shallow copies."""

    def __init__(self, handle: int, freer) -> None:
        self.handle = handle
        self._freer = freer
        self._is_finalizing = sys.is_finalizing

    def close(self) -> None:
        handle = self.handle
        if handle <= 0:
            return
        self.handle = 0
        is_finalizing = self._is_finalizing
        if is_finalizing is not None and is_finalizing():
            return
        freer = self._freer
        if freer is not None:
            try:
                freer(handle)
            except Exception:
                pass

    def __del__(self) -> None:
        self.close()


class _SocratesRadiationBase(TendencyComponent):
    """Common setup, handle lifecycle, and column preparation for SOCRATES."""

    def _init_socrates(
        self,
        *,
        ext,
        component_name: str,
        alternative: str,
        is_sw: bool,
        spectral_file,
        mcica_file,
        cloud_overlap_method: str,
        mcica: bool,
        seed: int | None,
        trace_gases,
        band_fluxes: bool,
        cloud_vertical_decorr: float,
        extra_inputs: dict,
        diagnostic_properties: dict,
        **kwargs,
    ) -> None:
        self._resource = None
        if ext is None:
            raise unavailable_error(component_name, alternative)

        if not isinstance(cloud_overlap_method, str):
            raise ValueError(
                f"cloud_overlap_method must be a string, got {type(cloud_overlap_method).__name__}"
            )
        method = cloud_overlap_method.lower()
        overlap_map = {
            "clear_only": None,
            "random": ext.OVERLAP_RANDOM,
            "maximum_random": ext.OVERLAP_MAX_RANDOM,
            "exponential_random": ext.OVERLAP_EXPONENTIAL_RANDOM,
        }
        if method not in overlap_map:
            raise ValueError(
                f"Unknown cloud_overlap_method {cloud_overlap_method!r}; "
                f"expected one of {tuple(overlap_map)}"
            )

        if seed is not None:
            if isinstance(seed, bool) or not isinstance(seed, (int, np.integer)):
                raise TypeError(
                    f"seed must be an integer or None, got {type(seed).__name__}"
                )
            seed_int = int(seed)
            # Upstream socrates_cloud_gen takes abs(seed), which overflows for INT32_MIN.
            if not -(2**31) < seed_int < 2**31:
                raise OverflowError(
                    f"seed {seed_int} must satisfy -2**31 < seed < 2**31"
                )
            self._seed: int | None = seed_int
        else:
            self._seed = None

        decorr = float(cloud_vertical_decorr)
        if not math.isfinite(decorr):
            raise ValueError(
                f"cloud_vertical_decorr must be finite, got {cloud_vertical_decorr!r}"
            )
        if method == "exponential_random" and decorr <= 0.0:
            raise ValueError(
                "cloud_vertical_decorr must be > 0 when cloud_overlap_method='exponential_random'"
            )

        trace_tuple = tuple(trace_gases)
        for gas_name in trace_tuple:
            if gas_name not in _GAS_BY_SOCRATES_NAME:
                raise ValueError(
                    f"Unknown SOCRATES trace gas {gas_name!r}; expected a RUNES gas name"
                )

        if mcica_file is None:
            mcica_file = default_mcica_file(os.fspath(spectral_file))
        if mcica and mcica_file is None:
            raise ValueError(
                f"mcica=True requires mcica_file because {spectral_file!r} has no "
                "default McICA file"
            )
        if mcica and method == "clear_only":
            logging.info(
                "cloud_overlap_method == 'clear_only'. "
                "This overrides all other cloud properties; there are no clouds."
            )

        spec_path = resolve(spectral_file)
        handle = ext.load_spectrum(str(spec_path))
        self._resource = _SpectrumResource(handle, ext.free_spectrum)

        if mcica:
            mcica_path = resolve(mcica_file)
            ext.load_mcica(str(mcica_path), handle, is_sw=is_sw)

        info = ext.spectrum_info(handle)
        self._ext = ext
        self._n_band = info.n_band
        self._wavelength_short = info.wavelength_short
        self._wavelength_long = info.wavelength_long
        self._gas_ids = info.gas_ids
        self._trace_gases = trace_tuple
        self._band_fluxes = bool(band_fluxes)
        self._mcica = bool(mcica)
        self._clear_only = method == "clear_only"
        self._cloud_vertical_decorr = decorr

        if self._clear_only:
            self._cloud_options = np.array(
                [
                    ext.CLOUD_OFF,
                    ext.OVERLAP_MAX_RANDOM,
                    ext.INHOM_HOMOGENEOUS,
                    _DEFAULT_WATER_TYPE,
                    _DEFAULT_ICE_TYPE,
                ],
                dtype=np.int32,
            )
        else:
            inhom = ext.INHOM_MCICA if self._mcica else ext.INHOM_HOMOGENEOUS
            self._cloud_options = np.array(
                [
                    ext.CLOUD_COMBINE_ICE_WATER,
                    overlap_map[method],
                    inhom,
                    _DEFAULT_WATER_TYPE,
                    _DEFAULT_ICE_TYPE,
                ],
                dtype=np.int32,
            )

        self._g = float(get_constant("gravitational_acceleration", "m/s^2"))
        self._cp = float(
            get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K")
        )
        self._R_dry = float(get_constant("gas_constant_of_dry_air", "J/kg/K"))
        self._R_vapour = float(get_constant("gas_constant_of_water_vapor", "J/kg/K"))
        self._secs_per_day = float(get_constant("seconds_per_day", "dimensionless"))
        try:
            self._molar_mass_dry = float(get_constant("molar_mass_of_dry_air", "g/mol"))
        except KeyError:
            r_univ = float(get_constant("universal_gas_constant", "J/mol/K"))
            self._molar_mass_dry = (
                28.970
                if abs(self._R_dry - 287.0) < 1e-6
                else (r_univ / self._R_dry) * 1000.0
            )

        inputs = {k: dict(v) for k, v in _BASE_INPUT_PROPERTIES.items()}
        trace_set = set(trace_tuple)
        present_trace = set()
        for gid in self._gas_ids:
            gas = GASES[gid]
            if gas.socrates_id == 1:
                continue
            if gas.state_gas or gas.socrates_name in trace_set:
                inputs[gas.state_name] = {
                    "dims": ["mid_levels", "*"],
                    "units": "dimensionless",
                }
                if not gas.state_gas:
                    present_trace.add(gas.socrates_name)
        missing_trace = trace_set - present_trace
        if missing_trace:
            logging.warning(
                "Requested trace_gases %s not present in spectral file %r",
                sorted(missing_trace),
                os.fspath(spectral_file),
            )

        inputs.update({k: dict(v) for k, v in extra_inputs.items()})
        if not self._clear_only:
            inputs.update({k: dict(v) for k, v in _CLOUD_INPUT_PROPERTIES.items()})

        self._input_properties = inputs
        self._tendency_properties = {
            "air_temperature": {"dims": ["mid_levels", "*"], "units": "degK s^-1"}
        }
        self._diagnostic_properties = diagnostic_properties

        super().__init__(**kwargs)

    @property
    def input_properties(self) -> dict:
        return self._input_properties

    @property
    def tendency_properties(self) -> dict:
        return self._tendency_properties

    @property
    def diagnostic_properties(self) -> dict:
        return self._diagnostic_properties

    @property
    def _handle(self) -> int:
        res = getattr(self, "_resource", None)
        return res.handle if res is not None else 0

    def _prepare_common_inputs(self, state: dict) -> tuple[int, int, dict, np.ndarray]:
        p_layer = np.asarray(state["air_pressure"], dtype=np.float64)
        p_level = np.asarray(state["air_pressure_on_interface_levels"], dtype=np.float64)
        t_layer = np.asarray(state["air_temperature"], dtype=np.float64)
        n_layer, n_profile = p_layer.shape
        t_ground = np.asarray(state["surface_temperature"], dtype=np.float64).reshape(
            n_profile
        )
        t_level = get_interface_values(t_layer, t_ground, p_layer, p_level)
        q = np.asarray(state["specific_humidity"], dtype=np.float64)

        mass = layer_mass(p_level, self._g)
        density = moist_density(p_layer, t_layer, q, self._R_dry, self._R_vapour)
        cp = np.full((n_layer, n_profile), self._cp, dtype=np.float64)
        gas_mmr = gas_mass_fractions(
            state,
            self._gas_ids,
            self._trace_gases,
            q,
            self._molar_mass_dry,
            self._ext.NUM_GAS_IDS,
        )

        if self._clear_only:
            zeros = np.zeros((n_layer, n_profile), dtype=np.float64)
            clouds = {
                "cloud_frac": zeros,
                "liq_frac": zeros,
                "ice_frac": zeros,
                "liq_mmr": zeros,
                "ice_mmr": zeros,
                "liq_dim": zeros,
                "ice_dim": zeros,
            }
        else:
            cloud_frac = np.asarray(
                state["cloud_area_fraction_in_atmosphere_layer"], dtype=np.float64
            )
            lwp = np.asarray(
                state["mass_content_of_cloud_liquid_water_in_atmosphere_layer"],
                dtype=np.float64,
            )
            iwp = np.asarray(
                state["mass_content_of_cloud_ice_in_atmosphere_layer"], dtype=np.float64
            )
            r_liq = np.asarray(state["cloud_water_droplet_radius"], dtype=np.float64)
            d_ice = np.asarray(state["cloud_ice_particle_size"], dtype=np.float64)
            converted = cloud_inputs(cloud_frac, lwp, iwp, r_liq, d_ice, mass)
            clouds = {"cloud_frac": cloud_frac, **converted}

        if self._mcica:
            if self._seed is None:
                rand_seed = np.random.randint(
                    1, 2**31 - 1, size=n_profile, dtype=np.int32
                )
            else:
                rand_seed = np.full(n_profile, self._seed, dtype=np.int32)
        else:
            rand_seed = np.ones(n_profile, dtype=np.int32)

        kwargs = {
            "p_layer": p_layer,
            "t_layer": t_layer,
            "p_level": p_level,
            "t_level": t_level,
            "mass": mass,
            "density": density,
            "cp": cp,
            "gas_mmr": gas_mmr,
            "cloud_options": self._cloud_options,
            "cloud_vertical_decorr": self._cloud_vertical_decorr,
            "rand_seed": rand_seed,
            **clouds,
        }
        return n_layer, n_profile, kwargs, t_ground
