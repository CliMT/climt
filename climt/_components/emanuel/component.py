# -*- coding: utf-8 -*-
import inspect

import numpy as np
from sympl import (
    ImplicitTendencyComponent,
    get_constant,
    initialize_numpy_arrays_with_properties,
)

from ..._core import bolton_q_sat, ensure_contiguous_state

from ..._core.atmospheric_properties import get_active_condensible
from .pure_python_v3 import emanuel_condensible_params, emanuel_fall_speeds, emanuel_tracer_properties
from ..._core.fortran import load_extension, unavailable_error
from ..._core.tracers import check_no_later_tracers

_emanuel_convection = load_extension("_emanuel_convection")
_FORTRAN_AVAILABLE = _emanuel_convection is not None


class EmanuelConvection(ImplicitTendencyComponent):
    """
    The Emanuel convection scheme from `[Emanuel and Zivkovic-Rothman]`_

    .. _[Emanuel and Zivkovic-Rothman]:
            http://journals.ametsoc.org/doi/abs/10.1175/1520-0469(1999)056%3C1766%3ADAEOAC%3E2.0.CO%3B2

    The diagnostic ``atmosphere_convective_available_potential_energy`` is the
    positive area of the parcel the scheme lifts, from cloud base up. The parcel
    keeps its condensate, so this is usually less than pseudoadiabatic CAPE. It is zero
    where the scheme returns before it has lifted the parcel.

    Every tracer registered with ``sympl.register_tracer`` before the component
    is built, any number of them, is carried by the scheme's updraughts,
    downdraughts and compensating subsidence, as the winds are. The transport
    conserves the column's mass of each tracer; rain does not wash tracers out.

    Convection weakens as the timestep grows beyond 5 minutes.
    ``EmanuelConvectionPython(mass_flux_closure="implicit")`` does not have
    this flaw to the same degree.
    """

    input_properties = {
        "air_temperature": {
            "dims": ["*", "mid_levels"],
            "units": "degK",
        },
        "specific_humidity": {
            "dims": ["*", "mid_levels"],
            "units": "kg/kg",
        },
        "eastward_wind": {
            "dims": ["*", "mid_levels"],
            "units": "m s^-1",
        },
        "northward_wind": {
            "dims": ["*", "mid_levels"],
            "units": "m s^-1",
        },
        "air_pressure": {
            "dims": ["*", "mid_levels"],
            "units": "mbar",
        },
        "air_pressure_on_interface_levels": {
            "dims": ["*", "interface_levels"],
            "units": "mbar",
        },
        "cloud_base_mass_flux": {
            "dims": ["*"],
            "units": "kg m^-2 s^-1",
        },
    }

    diagnostic_properties = {
        "convective_state": {
            "dims": ["*"],
            "units": "dimensionless",
            "dtype": np.int32,
        },
        "convective_precipitation_rate": {
            "dims": ["*"],
            "units": "mm day^-1",
        },
        "convective_downdraft_velocity_scale": {
            "dims": ["*"],
            "units": "m s^-1",
        },
        "convective_downdraft_temperature_scale": {
            "dims": ["*"],
            "units": "degK",
        },
        "convective_downdraft_specific_humidity_scale": {
            "dims": ["*"],
            "units": "kg/kg",
        },
        "cloud_base_mass_flux": {
            "dims": ["*"],
            "units": "kg m^-2 s^-1",
        },
        "atmosphere_convective_available_potential_energy": {
            "dims": ["*"],
            "units": "J kg^-1",
        },
        "air_temperature_tendency_from_convection": {
            "dims": ["*", "mid_levels"],
            "units": "degK day^-1",
        },
    }

    tendency_properties = {
        "air_temperature": {"units": "degK s^-1"},
        "specific_humidity": {"units": "kg/kg s^-1"},
        "eastward_wind": {"units": "m s^-2"},
        "northward_wind": {"units": "m s^-2"},
    }

    def __init__(
        self,
        minimum_convecting_layer=1,
        autoconversion_water_content_threshold=0.0011,
        autoconversion_temperature_threshold=-55,
        entrainment_mixing_coefficient=1.5,
        downdraft_area_fraction=0.05,
        precipitation_fraction_outside_cloud=0.12,
        speed_water_droplets=None,
        speed_snow=None,
        rain_evaporation_coefficient=1.0,
        snow_evaporation_coefficient=0.8,
        convective_momentum_transfer_coefficient=0.7,
        downdraft_surface_velocity_coefficient=10.0,
        convection_bouyancy_threshold=0.9,
        mass_flux_relaxation_rate=0.1,
        mass_flux_damping_rate=0.1,
        reference_mass_flux_timescale=300.0,
        detrain_condensate=False,
        condensate_heat_capacity=None,
        **kwargs,
    ):
        """

        Args:

            minimum_convecting_layer (int, optional):
                The least model level from which convection can be initiated. Normally set
                to :code:`1` if using bulk PBL schemes. Else, it should be set to the first
                model level at which the temperature is defined.

            autoconversion_water_content_threshold (float, optional):
                The cloud water content in :math:`kg/kg`
                above which condensate converts to precipitation in warm (above freezing)
                clouds. This value linearly reduces to zero between the freezing point and
                the :code:`autoconversion_temperature_threshold`.

            autoconversion_temperature_threshold (float, optional):
                The temperature in :math:`^\\circ C` below which
                all cloud condensate is converted to precipitation.

            entrainment_mixing_coefficient (float, optional):
                The coefficient of mixing for entrainment of environmental air into
                the cloud.

            downdraft_area_fraction (float, optional):
                The fractional area covered by unsaturated downdrafts.

            precipitation_fraction_outside_cloud (float, optional):
                The fraction of precipitation falling outside the cloud.

            speed_water_droplets (float, optional):
                The speed of descent of water droplets in :math:`Pa/s`.
                Default: Emanuel's 50 Pa/s on Earth, carried to the loaded
                planet by ``emanuel_fall_speeds``.

            speed_snow (float, optional):
                The speed of descent of snow in :math:`Pa/s`. Default:
                Emanuel's 5.5 Pa/s on Earth, carried the same way.

            rain_evaporation_coefficient (float, optional):
                Coefficient governing the rate of evaporation of rain.

            snow_evaporation_coefficient (float, optional):
                Coefficient governing the rate of evaporation of snow.

            convective_momentum_transfer_coefficient (float, optional):
                Coefficient **between 0 and 1** governing momentum transport
                by clouds. A value of 1 **shuts off** momentum transport.

            downdraft_surface_velocity_coefficient (float, optional):
                Coefficient mulitplying the downdraft mass flux to calculate
                the downdraft velocity scale.

            convection_bouyancy_threshold (float, optional):
                The maximum negative temperature perturbation in :math:`degK` a parcel can
                have below the temperature at its level of free convection.
                If difference is greater, and previous cloud base mass flux
                is zero, there is no convection.

            mass_flux_relaxation_rate (float, optional):
                Coefficient governing the rate of relaxation to subcloud-layer
                quasi-equilibrium.

            mass_flux_damping_rate (float, optional):
                Coefficient which damps the currently calculated mass flux towards
                the value from the previous time step.

            reference_mass_flux_timescale (float, optional):
                Timescale used to calculate the actual damping coefficient along with
                :code:`mass_flux_damping_rate` and the current time step.

            detrain_condensate (bool, optional):
                If True, retained (non-precipitating) condensate in detraining mixtures
                is routed into :code:`cloud_liquid_water_mixing_ratio` and
                :code:`cloud_ice_mixing_ratio` tendencies (split linearly between
                233.15 K and 268.15 K) with matching latent heating and frozen-enthalpy
                conservation. If cloud water and ice are registered tracers, this source
                is added to their transport.

            condensate_heat_capacity (float, optional):
                The heat capacity (J/kg/K) Emanuel's energetics give the condensate.
                Default: Emanuel's 2500 for water (between liquid water's 4186 and
                ice's 2108, for condensate that is part ice).

        """
        if not _FORTRAN_AVAILABLE:
            raise unavailable_error("EmanuelConvection", "EmanuelConvectionPython")

        species = get_active_condensible()
        if species != "water":
            raise ValueError(
                "EmanuelConvection (Fortran) has water's saturation formulas, "
                "Bolton's condensation level and the 273.15 K reference compiled "
                f"in, so it cannot convect with {species!r}. Use "
                "EmanuelConvectionPython for that condensible."
            )

        if (
            convective_momentum_transfer_coefficient < 0
            or convective_momentum_transfer_coefficient > 1
        ):
            raise ValueError("Momentum transfer coefficient must be between 0 and 1.")

        if downdraft_area_fraction < 0 or downdraft_area_fraction > 1:
            raise ValueError("Downdraft fraction must be between 0 and 1.")

        if (
            precipitation_fraction_outside_cloud < 0
            or precipitation_fraction_outside_cloud > 1
        ):
            raise ValueError(
                "Outside cloud precipitation fraction must be between 0 and 1."
            )

        self._con_mom_txfr = convective_momentum_transfer_coefficient
        self._downdraft_area_frac = downdraft_area_fraction
        self._precip_frac_outside_cloud = precipitation_fraction_outside_cloud
        self._min_conv_layer = minimum_convecting_layer
        self._crit_humidity = autoconversion_water_content_threshold
        self._crit_temp = autoconversion_temperature_threshold
        self._entrain_coeff = entrainment_mixing_coefficient
        default_rain, default_snow = emanuel_fall_speeds()
        self._droplet_speed = default_rain if speed_water_droplets is None else speed_water_droplets
        self._snow_speed = default_snow if speed_snow is None else speed_snow
        self._rain_evap = rain_evaporation_coefficient
        self._snow_evap = snow_evaporation_coefficient
        self._beta = downdraft_surface_velocity_coefficient
        self._dtmax = convection_bouyancy_threshold
        self._mf_damp = mass_flux_damping_rate
        self._alpha = mass_flux_relaxation_rate
        self._mf_timescale = reference_mass_flux_timescale
        self._detrain_condensate = bool(detrain_condensate)
        self._condensate_heat_capacity = condensate_heat_capacity
        self.tendency_properties = dict(self.tendency_properties)
        if self._detrain_condensate:
            self.tendency_properties["cloud_liquid_water_mixing_ratio"] = {
                "dims": ["*", "mid_levels"],
                "units": "kg/kg s^-1",
            }
            self.tendency_properties["cloud_ice_mixing_ratio"] = {
                "dims": ["*", "mid_levels"],
                "units": "kg/kg s^-1",
            }
        tracer_inputs, tracer_tendencies = emanuel_tracer_properties(
            type(self).tendency_properties, self._detrain_condensate)
        if tracer_inputs and not getattr(_emanuel_convection, "RETURNS_TRACER_TENDENCIES", False):
            raise RuntimeError(
                "The loaded climt-fortran does not return the convective tendencies "
                "of tracers; rebuild climt-fortran or use EmanuelConvectionPython.")
        self._tracers = tuple(tracer_inputs)
        self.input_properties = {**self.input_properties, **tracer_inputs}
        self.tendency_properties.update(tracer_tendencies)
        self._set_fortran_constants()
        super(EmanuelConvection, self).__init__(**kwargs)

    def _set_fortran_constants(self):
        self._g = get_constant("gravitational_acceleration", "m/s^2")
        self._Cpd = get_constant(
            "heat_capacity_of_dry_air_at_constant_pressure", "J/kg/degK"
        )
        self._Rdair = get_constant("gas_constant_of_dry_air", "J/kg/degK")
        # The condensible's constants are the ones EmanuelConvectionPython
        # uses (sympl's for water, with Emanuel's CL = 2500 by default), so
        # both schemes see the same thermodynamics.
        cond = emanuel_condensible_params(self._condensate_heat_capacity)
        self._Cpv = cond.CPV
        self._Cl = cond.CL
        self._Rcond = cond.RV
        self._Lv = cond.LV0
        self._rho_condensible = cond.ROWL
        self._Lf = float(cond.LF)
        # Fix: Pass min_conv_layer for MINORIG
        _emanuel_convection.init_emanuel_convection(
            self._min_conv_layer,  # MINORIG
            self._crit_humidity,
            self._crit_temp,
            self._entrain_coeff,
            self._downdraft_area_frac,
            self._precip_frac_outside_cloud,
            self._droplet_speed,
            self._snow_speed,
            self._rain_evap,
            self._snow_evap,
            self._con_mom_txfr,
            self._dtmax,
            self._beta,
            self._alpha,
            self._mf_damp,
            self._Cpd,
            self._Cpv,
            self._Cl,
            self._Rcond,
            self._Rdair,
            self._Lv,
            self._g,
            self._rho_condensible,
            self._mf_timescale,
        )

    @ensure_contiguous_state
    def array_call(self, raw_state, timestep):
        """
        Get convective heating and moistening.

        Args:

            raw_state (dict):
                The state dictionary of numpy arrays satisfying this
                component's input properties.

        Returns:

            tendencies (dict), diagnostics (dict):
                * The heating and moistening tendencies
                * Any diagnostics associated.

        """

        check_no_later_tracers(self)
        num_cols, num_levs = raw_state["air_temperature"].shape

        max_conv_level = num_levs - 3

        tendencies = initialize_numpy_arrays_with_properties(
            self.tendency_properties, raw_state, self.input_properties
        )
        diagnostics = initialize_numpy_arrays_with_properties(
            self.diagnostic_properties, raw_state, self.input_properties
        )

        q_sat = bolton_q_sat(
            raw_state["air_temperature"],
            raw_state["air_pressure"] * 100,
            self._Rdair,
            self._Rcond,
        )

        dt_seconds = float(timestep.total_seconds())
        keywords = {}
        if self._detrain_condensate:
            # An older climt-fortran wrapper lacks the detrainment keywords;
            # check its signature rather than catching TypeError around the
            # call, which would hide real TypeErrors raised inside it.
            try:
                params = inspect.signature(_emanuel_convection.convect).parameters
            except (TypeError, ValueError):
                params = None
            if params is not None and "detrain_condensate" not in params:
                raise RuntimeError(
                    "The loaded climt-fortran extension does not support "
                    "detrain_condensate=True; rebuild climt-fortran or use "
                    "EmanuelConvectionPython(detrain_condensate=True)."
                )
            keywords.update(
                detrain_condensate=True,
                dql=tendencies["cloud_liquid_water_mixing_ratio"],
                dqi=tendencies["cloud_ice_mixing_ratio"],
                lf=self._Lf,
            )
        if self._tracers:
            tracers = np.stack([raw_state[name] for name in self._tracers], axis=1).astype(np.float64)
            keywords.update(tracers=tracers, dtracers=np.zeros_like(tracers))
        _emanuel_convection.convect(
            num_levs,
            num_cols,
            max_conv_level,
            len(self._tracers),
            dt_seconds,
            raw_state["air_temperature"],
            raw_state["specific_humidity"],
            q_sat,
            raw_state["eastward_wind"],
            raw_state["northward_wind"],
            raw_state["air_pressure"],
            raw_state["air_pressure_on_interface_levels"],
            diagnostics["convective_state"],
            diagnostics["convective_precipitation_rate"],
            diagnostics["convective_downdraft_velocity_scale"],
            diagnostics["convective_downdraft_temperature_scale"],
            diagnostics["convective_downdraft_specific_humidity_scale"],
            raw_state["cloud_base_mass_flux"],
            diagnostics["atmosphere_convective_available_potential_energy"],
            tendencies["air_temperature"],
            tendencies["specific_humidity"],
            tendencies["eastward_wind"],
            tendencies["northward_wind"],
            **keywords,
        )
        for i, name in enumerate(self._tracers):
            # Detrained cloud water and ice add to the transport of what was there.
            tendencies[name] += keywords["dtracers"][:, i]

        diagnostics["air_temperature_tendency_from_convection"][:] = (
            tendencies["air_temperature"] * 86400.0
        )
        diagnostics["cloud_base_mass_flux"][:] = raw_state["cloud_base_mass_flux"]
        return tendencies, diagnostics
