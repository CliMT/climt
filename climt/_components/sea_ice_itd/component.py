"""ThicknessDistributionSeaIce: the thickness-distribution sea ice as a climt Stepper."""
import dataclasses
from datetime import timedelta

import numpy as np
import sympl
from sympl import Stepper, get_constant

from ..._core.diagnostic_lists import (
    LIST_SUPPLIED_QUANTITIES,
    merge_diagnostic_properties,
    run_diagnostics,
)
from ..surface_layer_diagnostics.drag import ConstantDrag
from ..._core.surface_fluxes import (LATENT_FLUX_CORRECTION, LATENT_FLUX_DERIVATIVE,
                                     SENSIBLE_FLUX_CORRECTION, SENSIBLE_FLUX_DERIVATIVE,
                                     bulk_flux_derivatives, lowest_level_air_density,
                                     lowest_level_wind_speed)
from ..._core.saturation import huang_q_sat, saturation_params
from .bins import sinh_bins
from .column import ColumnForcing, IceState, step_columns
from .ocean_coupling import form_frazil
from .params import SeaIceParameters

CATEGORIES = "sea_ice_categories"
OPEN_WATER = "open_water_area_fraction"
AREA = "sea_ice_area_fraction_in_category"
VOLUME = "sea_ice_volume_in_category"
SNOW = "snow_volume_on_sea_ice"
BIN_TEMPERATURE = "sea_ice_surface_temperature_in_category"
SST = "sea_surface_temperature"
DEEP = "deep_ocean_temperature"
CONCENTRATION = "sea_ice_concentration"
TOTAL_VOLUME = "sea_ice_volume"
MEAN_THICKNESS = "sea_ice_thickness"
SNOW_DEPTH = "surface_snow_thickness"
PASS_HEAT = "heat_flux_into_surface_below"
MECHANICAL_HEAT = "sea_ice_mechanical_volume_loss_heat_flux"
VISIBLE_ALBEDOS = ("surface_albedo_for_direct_shortwave",
                   "surface_albedo_for_diffuse_shortwave")
NEAR_INFRARED_ALBEDOS = ("surface_albedo_for_direct_near_infrared",
                         "surface_albedo_for_diffuse_near_infrared")
RADIATIVE = ("downwelling_shortwave_flux_in_air", "upwelling_shortwave_flux_in_air",
             "downwelling_longwave_flux_in_air", "upwelling_longwave_flux_in_air")
TURBULENT = ("surface_upward_sensible_heat_flux", "surface_upward_latent_heat_flux")
AIR = (("air_temperature", "degK"), ("air_pressure", "Pa"),
       ("eastward_wind", "m s^-1"), ("northward_wind", "m s^-1"))
FROZEN_SNOWFALL_INPUTS = ("snowfall_amount", "precipitation_amount")
#: Units strings in which a temperature needs no conversion to K.
KELVIN = ("degK", "K")
DQSAT_STEP = 0.01   # K, half-width of the centred difference of the saturation humidity
MECHANICS = ("volume_conserving", "toppaladoddi2023")
#: TW17's thinning k1 = 0.048 H_eq / t_R, with H_eq = 1.5 m and t_R = 1e6 s (m s-1).
TW17_THINNING = 0.048 * 1.5 / 1e6
#: TW17's export: 10 % of the ice per year (s-1).
TW17_EXPORT = 0.1 / (365.0 * 86400.0)

DRAG = "surface_drag_coefficient_for_heat_in_air"


def flux_derivative(t_ref, air_temperature, air_pressure, surface_pressure, wind_speed,
                    drag_coefficient):
    """D = d(LW↑ + SH + LH)/dT at ``t_ref`` (W m-2 K-1).

    4 σ T_ref³ plus ``bulk_flux_derivatives`` of the bulk formula, with
    ``drag_coefficient`` (``surface_drag_coefficient_for_heat_in_air``) and climt's
    ``latent_heat_of_condensation`` (the latent heat of the stack's bulk fluxes the ice is
    forced with), the air density of the lowest level and dq_sat/dT the ±0.01 K centred
    difference of the Huang saturation humidity at ``surface_pressure`` (as
    ``LandIceSurface``). ``air_temperature`` and ``air_pressure`` are the
    lowest level's.
    """
    t_ref = np.asarray(t_ref, dtype=float)
    sigma = get_constant("stefan_boltzmann_constant", "W m^-2 K^-4")
    saturation = saturation_params()
    dq_sat = (huang_q_sat(t_ref + DQSAT_STEP, surface_pressure, saturation)
              - huang_q_sat(t_ref - DQSAT_STEP, surface_pressure, saturation)
              ) / (2.0 * DQSAT_STEP)
    density = lowest_level_air_density(air_pressure, air_temperature)
    d_sensible, d_latent = bulk_flux_derivatives(
        wind_speed, density, dq_sat, bulk_coefficient=drag_coefficient,
        latent_heat=None)
    return 4.0 * sigma * t_ref ** 3 + d_sensible + d_latent


def _horizontal(units):
    return {"dims": ["*"], "units": units}


def _categories(units):
    return {"dims": [CATEGORIES, "*"], "units": units}


def _values(quantity):
    return np.asarray(getattr(quantity, "values", quantity))


def _order(dims, target):
    """Axes that take an array on ``dims`` to ``target``."""
    if sorted(dims) != sorted(target):
        raise ValueError("ThicknessDistributionSeaIce.adjust_below: fields on {} and {} do not "
                         "share their dims".format(tuple(dims), tuple(target)))
    return [list(dims).index(d) for d in target]


def _safe_ratio(num, den):
    ok = den > 0
    return np.where(ok, num / np.where(ok, den, 1.0), 0.0)


class ThicknessDistributionSeaIce(Stepper):
    """Sea ice with a thickness distribution g(h) in every sea cell (stage 1: no drift).

    Each sea cell (``area_type == "sea"``) holds an open-water fraction A and
    N thickness categories (bins), each with an area fraction a_n and a
    volume v_n per unit cell area, so A + Σ a_n = 1, and one snow volume on
    the ice. Each step it splits the cell's surface fluxes over open water and
    the bins (shortwave by each surface's albedo, the rest linearised in
    surface temperature with the flux derivative D), solves a zero-layer
    surface balance in each bin, grows and melts the ice, moves it along
    thickness (climt-fv) and spreads it by volume-conserving diffusion in
    thickness, which only opens water. The energy closes to round-off every
    step in every sea cell:

        F̄ + H_precip = (E_new − E_old)/Δt + H_ocean,
        E = −L_f (ρ_i Σ v_n + ρ_s V_s),

    reported as ``sea_ice_energy_residual``. Other columns are returned as
    given (outputs) and 0 (diagnostics).

    It is the upper surface of a ``CoupledSurface`` stack over an ocean::

        ocean = CodronOcean(ekman=False, gent_mcwilliams=False, diffusion=False,
                            minimum_temperature=None)
        CoupledSurface([Surface(ocean, "sea", interval=timedelta(hours=1), name="ocean"),
                        Surface(ThicknessDistributionSeaIce(), "sea", over="ocean"), ...])

    It reads the ocean's layer-1 temperature as ``sea_surface_temperature``
    (the stack renames the ocean's ``surface_temperature``), writes the
    cell's ``surface_temperature`` (area mean of open water and bins) and the
    four albedos, and reports ``heat_flux_into_surface_below``, the heat into
    the ocean, a mean over its step. It passes no stress down, so the ocean
    gets the atmosphere's. After each ocean step ``adjust_below`` turns any
    layer below the freezing point into new ice (frazil).

    Nothing checks that the ice and the ocean under it agree. The user must
    keep them consistent:

    - ``mixed_layer_depth``, ``deep_layer_depth``, ``sea_water_density`` and
      ``sea_water_heat_capacity`` must equal the ocean's;
    - ``coupling_interval`` must equal the ocean's ``Surface`` interval (it
      caps the basal heat flux);
    - the ocean needs ``minimum_temperature=None``, so that frazil, not a
      freezing floor, takes the heat below the freezing point;
    - ``CodronOcean`` in a single column must be a slab (``ekman=False,
      gent_mcwilliams=False, diffusion=False``).

    State fields (category fields on ``["sea_ice_categories", "*"]``):

    - in and out: ``open_water_area_fraction``,
      ``sea_ice_area_fraction_in_category``, ``sea_ice_volume_in_category``
      (m per unit cell area), ``snow_volume_on_sea_ice`` (m),
      ``sea_ice_surface_temperature_in_category`` (K, diagnostic and first
      guess only), ``surface_temperature`` and the four RRTMG albedos
      (visible value in the shortwave pair, near-infrared in the other);
    - in only: ``sea_surface_temperature``, the four radiative fluxes
      (surface = interface 0), the two turbulent fluxes, lowest-level air
      temperature, pressure and wind, ``surface_air_pressure``, the two
      precipitation rates, the two wind stresses and ``area_type``;
    - diagnostics (W m⁻² unless stated): ``heat_flux_into_surface_below``,
      ``sea_ice_concentration`` (1 − A), ``sea_ice_volume`` (m),
      ``sea_ice_thickness`` (m, Σv/Σa, 0 where no ice; ``SeaIce``'s name),
      ``surface_snow_thickness`` (m, snow over the ice-covered part; the name
      of ``SeaIce``, ``LandIce`` and ``SecondBEST``), ``sea_ice_surface_melt_heat_flux``,
      ``sea_ice_basal_heat_flux``, ``sea_ice_snowfall_heat_flux``,
      ``sea_ice_frozen_snowfall_heat_flux``, ``sea_ice_closure_heat_flux``,
      ``sea_ice_energy_residual`` and, with ``mechanics="toppaladoddi2023"``,
      ``sea_ice_mechanical_volume_loss_heat_flux``.

    ``initial_sea_ice_state(state)`` gives ice-free starting fields.
    """

    input_properties = {}       # set per instance
    diagnostic_properties = {}
    output_properties = {}

    def __init__(self, bins=None, coupling_interval=3600.0, mechanics="volume_conserving",
                 frozen_snowfall=False, implicit_surface_flux=False, diagnostics=None,
                 minimum_wind_speed=0.0, **kwargs):
        """
        Args:
            bins (ThicknessBins or None): The thickness categories; None gives
                ``sinh_bins()`` (26 bins up to 13.3 m).
            coupling_interval (float or timedelta): The interval of the ocean
                under the ice, s. Must equal that ocean's ``Surface`` interval.
            mechanics (str): ``"volume_conserving"`` (default): diffusion in
                thickness that conserves ice volume. ``"toppaladoddi2023"``:
                also TW17's thinning k₁ = 0.048·1.5 m/10⁶ s and an export of
                10 % of the ice per year, added to the growth rates of the
                bins. It removes ice volume without its latent heat, so energy
                is not conserved; that heat is reported as
                ``sea_ice_mechanical_volume_loss_heat_flux``, is not passed to
                the ocean and is counted in ``sea_ice_energy_residual``. It
                exists to reproduce TW17 only.
            frozen_snowfall (bool): For atmospheres with an ice phase
                (``SundqvistCondensation``): read ``snowfall_amount`` and
                ``precipitation_amount`` (kg m⁻² over the condensation step)
                and take the frozen part of the stratiform precipitation as
                snow that arrives frozen. If False, a state that holds
                ``snowfall_amount`` raises ``ValueError``, so the latent heat
                of fusion the atmosphere already released is never added
                twice.
            implicit_surface_flux (bool): Take the turbulent flux derivatives
                ``surface_upward_sensible_heat_flux_derivative`` and
                ``surface_upward_latent_heat_flux_derivative`` from the state
                (set by the coupling) instead of
                computing them from ``surface_drag_coefficient_for_heat_in_air``: D is then
                4 σ T_ref³ plus the two. It reports the corrections
                ``surface_upward_sensible_heat_flux_correction`` and
                ``surface_upward_latent_heat_flux_correction`` (applied minus
                given, W m-2, upward positive: ``d (T̄ - T_ref)``, d the
                derivative and T̄ the area-weighted temperature the surfaces were
                solved at, the melting bins at T_m), reported for
                ``CoupledSurface``, which returns given flux + correction to
                the air. The atmosphere then gets the turbulent part of
                D (T_ref - T̄) back, so only the longwave part
                4 σ T_ref³ (T_ref - T̄) is charged to the ocean as
                ``sea_ice_closure_heat_flux``; the energy residual still closes.
                In this mode nothing writes ``evaporation_rate`` on coupled cells (take P - E from
                the given latent flux); the model has no
                sublimation mass term, so neither the given latent flux nor its correction is taken
                from the ice or snow mass; the correction's water reaches the air through the
                flux ``CoupledSurface`` returns.
            diagnostics (list or None): without ``implicit_surface_flux``, components that
                make ``surface_drag_coefficient_for_heat_in_air``, run in order on the input
                state; ``None`` gives ``[ConstantDrag()]`` (0.0011), ``[]`` reads it from the
                state (a boundary layer's). Their outputs are used and not reported,
                so the state keeps the boundary layer's drag coefficient.
            minimum_wind_speed (float): without ``implicit_surface_flux``, the least wind
                (m s⁻¹) in the flux derivative; 0: none. Give it the value the given fluxes
                were computed with (``CoupledSurface``'s).
            **kwargs: Arguments named like the fields of ``SeaIceParameters``
                (``frazil_thickness=0.15``, ``mixed_layer_depth=...``)
                override the parameters; the rest go to ``sympl.Stepper``.
        """
        names = {field.name for field in dataclasses.fields(SeaIceParameters)}
        overrides = {name: kwargs.pop(name) for name in list(kwargs) if name in names}
        if mechanics not in MECHANICS:
            raise ValueError("ThicknessDistributionSeaIce: mechanics must be one of {}, got "
                             "{!r}".format(MECHANICS, mechanics))
        if isinstance(coupling_interval, timedelta):
            coupling_interval = coupling_interval.total_seconds()
        coupling_interval = float(coupling_interval)
        if not coupling_interval > 0:
            raise ValueError("ThicknessDistributionSeaIce: coupling_interval must be positive, "
                             "got {}".format(coupling_interval))
        self.params = SeaIceParameters(**overrides)
        self.bins = sinh_bins() if bins is None else bins
        self._coupling_interval = coupling_interval
        self._mechanics = mechanics
        self._frozen_snowfall = bool(frozen_snowfall)
        self._implicit = bool(implicit_surface_flux)
        self._min_wind = float(minimum_wind_speed)
        self._sigma = get_constant("stefan_boltzmann_constant", "W m^-2 K^-4")
        self._last = None       # the fields of the last step, for adjust_below

        prognostic = {
            OPEN_WATER: _horizontal("dimensionless"),
            AREA: _categories("dimensionless"),
            VOLUME: _categories("m"),
            SNOW: _horizontal("m"),
            BIN_TEMPERATURE: _categories("degK"),
            "surface_temperature": _horizontal("degK"),
        }
        prognostic.update({name: _horizontal("dimensionless")
                           for name in VISIBLE_ALBEDOS + NEAR_INFRARED_ALBEDOS})
        inputs = dict(prognostic)
        inputs.update({name: {"dims": ["interface_levels", "*"], "units": "W m^-2"}
                       for name in RADIATIVE})
        inputs.update({name: _horizontal("W m^-2") for name in TURBULENT})
        inputs.update({name: {"dims": ["mid_levels", "*"], "units": units}
                       for name, units in AIR})
        inputs.update({
            SST: _horizontal("degK"),
            "surface_air_pressure": _horizontal("Pa"),
            "convective_precipitation_rate": _horizontal("m s^-1"),
            "stratiform_precipitation_rate": _horizontal("m s^-1"),
            "surface_downward_eastward_stress": _horizontal("N m^-2"),
            "surface_downward_northward_stress": _horizontal("N m^-2"),
            "area_type": _horizontal("dimensionless"),
        })
        if self._frozen_snowfall:
            inputs.update({name: _horizontal("kg m^-2") for name in FROZEN_SNOWFALL_INPUTS})
        self._diagnostics = [ConstantDrag()] if diagnostics is None else list(diagnostics)
        if self._implicit and diagnostics is not None:
            raise ValueError(
                "ThicknessDistributionSeaIce: diagnostics= makes the drag coefficient the bulk "
                "fluxes use; with implicit_surface_flux=True the fluxes and the drag are the "
                "state's, so the list would be ignored")
        if not self._implicit:
            inputs["surface_drag_coefficient_for_heat_in_air"] = _horizontal("dimensionless")
        if self._implicit:
            inputs.update({SENSIBLE_FLUX_DERIVATIVE: _horizontal("W m^-2 K^-1"),
                           LATENT_FLUX_DERIVATIVE: _horizontal("W m^-2 K^-1")})
        diagnostics = {
            PASS_HEAT: _horizontal("W m^-2"),
            CONCENTRATION: _horizontal("dimensionless"),
            TOTAL_VOLUME: _horizontal("m"),
            MEAN_THICKNESS: _horizontal("m"),
            SNOW_DEPTH: _horizontal("m"),
            "sea_ice_surface_melt_heat_flux": _horizontal("W m^-2"),
            "sea_ice_basal_heat_flux": _horizontal("W m^-2"),
            "sea_ice_snowfall_heat_flux": _horizontal("W m^-2"),
            "sea_ice_frozen_snowfall_heat_flux": _horizontal("W m^-2"),
            "sea_ice_closure_heat_flux": _horizontal("W m^-2"),
            "sea_ice_energy_residual": _horizontal("W m^-2"),
        }
        if self._implicit:
            diagnostics[SENSIBLE_FLUX_CORRECTION] = _horizontal("W m^-2")
            diagnostics[LATENT_FLUX_CORRECTION] = _horizontal("W m^-2")
        if mechanics == "toppaladoddi2023":
            diagnostics[MECHANICAL_HEAT] = _horizontal("W m^-2")
        if not self._implicit:
            inputs, _ = merge_diagnostic_properties(
                inputs, self._diagnostics, parent_outputs={**diagnostics, **prognostic},
                list_supplied=LIST_SUPPLIED_QUANTITIES, parent_name="ThicknessDistributionSeaIce")
        self.input_properties = inputs
        self.output_properties = prognostic
        self.diagnostic_properties = diagnostics
        super(ThicknessDistributionSeaIce, self).__init__(**kwargs)

    def __call__(self, state, timestep):
        if not self._frozen_snowfall and "snowfall_amount" in state:
            raise ValueError(
                "ThicknessDistributionSeaIce: the state holds snowfall_amount, so the "
                "atmosphere makes snow that arrives frozen; use frozen_snowfall=True, or its "
                "latent heat of fusion would be counted twice")
        diagnostics, new_state = super(ThicknessDistributionSeaIce, self).__call__(
            state, timestep)
        self._remember(state, diagnostics, new_state)
        return diagnostics, new_state

    # --- the step ---------------------------------------------------------------------------

    def array_call(self, state, timestep):
        p = self.params
        n = self.bins.n
        if state[AREA].shape[0] != n:
            raise ValueError(
                "ThicknessDistributionSeaIce: the state has {} sea_ice_categories, the bins "
                "have {}".format(state[AREA].shape[0], n))
        sea = np.asarray(state["area_type"]).astype(str) == "sea"
        idx = np.flatnonzero(sea)

        def columns(name):
            return np.take(np.asarray(state[name], dtype=float), idx, axis=-1)

        def lowest(name):
            return columns(name)[0]

        diagnostic_names = list(self.diagnostic_properties)
        outputs = {name: np.array(state[name], dtype=float, copy=True)
                   for name in self.output_properties}
        diagnostics = {name: np.zeros(sea.shape) for name in diagnostic_names}
        if idx.size == 0:
            return diagnostics, outputs

        ice = IceState(open_water=columns(OPEN_WATER), area=columns(AREA).T,
                       volume=columns(VOLUME).T, snow_volume=columns(SNOW),
                       bin_temperature=columns(BIN_TEMPERATURE).T)
        t_ref = columns("surface_temperature")
        air_temperature = lowest("air_temperature")
        air_pressure = lowest("air_pressure")
        surface_pressure = columns("surface_air_pressure")
        wind = lowest_level_wind_speed(lowest("northward_wind"), lowest("eastward_wind"),
                                       minimum=self._min_wind)
        liquid, frozen = self._snowfall(columns, air_temperature)
        sw_down, sw_up, lw_down, lw_up = (lowest(name) for name in RADIATIVE)
        if self._implicit:
            d_sensible = columns(SENSIBLE_FLUX_DERIVATIVE)
            d_latent = columns(LATENT_FLUX_DERIVATIVE)
            longwave_derivative = 4.0 * self._sigma * t_ref ** 3
            derivative = longwave_derivative + d_sensible + d_latent
        else:
            list_out = run_diagnostics(self._diagnostics, state)
            source = list_out if DRAG in list_out else state
            drag = source[DRAG]
            drag = np.take(np.asarray(drag, dtype=float), idx, axis=-1)
            longwave_derivative = None
            derivative = flux_derivative(t_ref, air_temperature, air_pressure,
                                         surface_pressure, wind,
                                         drag)
        forcing = ColumnForcing(
            sw_down=sw_down, sw_up=sw_up, lw_down=lw_down, lw_up=lw_up,
            sensible=columns(TURBULENT[0]), latent=columns(TURBULENT[1]),
            surface_temperature=t_ref, sea_surface_temperature=columns(SST),
            air_temperature=air_temperature, air_pressure=air_pressure,
            surface_pressure=surface_pressure, wind_speed=wind,
            snowfall_liquid=liquid, snowfall_frozen=frozen,
            tau_x=columns("surface_downward_eastward_stress"),
            tau_y=columns("surface_downward_northward_stress"),
            flux_derivative=derivative, closure_derivative=longwave_derivative)
        rate = None
        if self._mechanics == "toppaladoddi2023":
            thickness = _safe_ratio(ice.volume, ice.area)
            rate = -(TW17_THINNING + TW17_EXPORT * thickness)
        # float(): under unyt, UnytTimeDelta.total_seconds() is a quantity in s.
        dt = float(timestep.total_seconds())
        new, out = step_columns(ice, forcing, self.bins, p, dt,
                                self._coupling_interval, mechanical_growth_rate=rate)

        def put(target, value):
            value = np.asarray(value)
            target[..., idx] = value.T if value.ndim == 2 else value

        put(outputs[OPEN_WATER], new.open_water)
        put(outputs[AREA], new.area)
        put(outputs[VOLUME], new.volume)
        put(outputs[SNOW], new.snow_volume)
        put(outputs[BIN_TEMPERATURE], new.bin_temperature)
        put(outputs["surface_temperature"], out.surface_temperature)
        for name in VISIBLE_ALBEDOS:
            put(outputs[name], out.albedo_visible)
        for name in NEAR_INFRARED_ALBEDOS:
            put(outputs[name], out.albedo_near_infrared)

        ice_area = new.area.sum(-1)
        values = {
            PASS_HEAT: out.heat_to_ocean,
            CONCENTRATION: 1.0 - new.open_water,
            TOTAL_VOLUME: new.volume.sum(-1),
            MEAN_THICKNESS: _safe_ratio(new.volume.sum(-1), ice_area),
            SNOW_DEPTH: _safe_ratio(new.snow_volume, 1.0 - new.open_water),
            "sea_ice_surface_melt_heat_flux": out.surface_melt_heat,
            "sea_ice_basal_heat_flux": out.basal_heat,
            "sea_ice_snowfall_heat_flux": out.snowfall_heat,
            "sea_ice_frozen_snowfall_heat_flux": out.frozen_snowfall_heat,
            "sea_ice_closure_heat_flux": out.closure_heat,
            "sea_ice_energy_residual": out.energy_residual,
            MECHANICAL_HEAT: out.mechanical_volume_loss_heat,
        }
        if self._implicit:
            change = out.surface_temperature - t_ref
            values[SENSIBLE_FLUX_CORRECTION] = d_sensible * change
            values[LATENT_FLUX_CORRECTION] = d_latent * change
        for name in diagnostic_names:
            put(diagnostics[name], values[name])
        return diagnostics, outputs

    def _snowfall(self, columns, air_temperature):
        """(liquid, frozen) snowfall, m s-1 of liquid water.

        Frozen: the stratiform rate times snowfall_amount / precipitation_amount
        (0 where that is <= 0), with ``frozen_snowfall`` only. Liquid: the rest
        of the precipitation where the lowest-level air is below
        ``snowfall_temperature``, else 0.
        """
        convective = columns("convective_precipitation_rate")
        stratiform = columns("stratiform_precipitation_rate")
        if self._frozen_snowfall:
            amount = columns("precipitation_amount")
            frozen = stratiform * _safe_ratio(columns("snowfall_amount"), amount)
        else:
            frozen = np.zeros_like(stratiform)
        cold = air_temperature < self.params.snowfall_temperature
        liquid = np.where(cold, convective + stratiform - frozen, 0.0)
        return liquid, frozen

    # --- frazil after each ocean step ---------------------------------------------------------

    def _remember(self, state, diagnostics, new_state):
        """Keep the fields of this step as returned (arrays on their own dims), for
        ``adjust_below``."""
        backend = sympl.get_backend()

        def field(quantity):
            return np.array(_values(quantity), dtype=float), tuple(backend.get_dims(quantity))

        last = {name: field(new_state[name]) for name in (OPEN_WATER, AREA, VOLUME, SNOW)}
        last.update({name: field(diagnostics[name])
                     for name in (CONCENTRATION, TOTAL_VOLUME, MEAN_THICKNESS, SNOW_DEPTH)})
        area_type = state["area_type"]
        area_dims = tuple(backend.get_dims(area_type))
        sea = _values(area_type).astype(str) == "sea"
        last["sea"] = np.transpose(sea, _order(area_dims, last[OPEN_WATER][1]))
        self._last = last

    def adjust_below(self, lower_outputs):
        """Freeze the ocean layers below the freezing point into new ice (frazil).

        Called by ``CoupledSurface`` right after each step of the ocean under
        the ice, with the ocean's new ``sea_surface_temperature`` and
        ``deep_ocean_temperature``; it works on the ice fields of the ice's own
        step in the same call. Returns ``(lower_corrections, own_updates)``:
        the layer increments that set every layer below T_f to T_f, and the
        increments of the ice fields with the new ice (open water, category
        area and volume, and the concentration, volume, mean thickness and
        snow depth recomputed from them). Raises ``RuntimeError`` if the heat
        the ocean gains, ρ_w c_w (H₁ ΔT₁ + H₂ ΔT₂), differs from the latent
        heat of the new ice, ρ_i L_f ΔV, by more than 1e-6 J m⁻² in any cell.
        """
        last = self._last
        if last is None:
            raise RuntimeError(
                "ThicknessDistributionSeaIce.adjust_below follows the ice's own step in the "
                "same call; the ice has not stepped")
        p = self.params
        n = self.bins.n
        backend = sympl.get_backend()
        open_water, hdims = last[OPEN_WATER]
        hshape = open_water.shape
        cdims = (CATEGORIES,) + hdims
        sea = last["sea"].reshape(-1)
        idx = np.flatnonzero(sea)

        def flat(array, dims):
            return np.transpose(array, _order(dims, hdims)).reshape(-1)

        def unflat(values, dims):
            return np.transpose(values.reshape(hshape), _order(hdims, dims))

        def by_column(name):
            array, dims = last[name]
            return np.transpose(array, _order(dims, cdims)).reshape(n, -1).T

        def unflat_categories(values, dims):
            return np.transpose(values.T.reshape((n,) + hshape), _order(cdims, dims))

        def layer(name):
            """The layer temperature in K on the sea-ice order, its dims and a function
            that turns an increment in K into one in the field's own units."""
            quantity = lower_outputs[name]
            dims = tuple(backend.get_dims(quantity))
            units = quantity.attrs["units"]
            values = np.asarray(_values(quantity), dtype=float)
            if units in KELVIN:
                return flat(values, dims), dims, lambda increment: increment
            kelvin = flat(np.asarray(_values(quantity.to_units("degK")), dtype=float), dims)

            def in_own_units(increment):
                # The new temperature in K, converted back, minus the old in its units.
                new = backend.create_quantity(unflat(kelvin + increment, dims), name, "degK",
                                              list(dims))
                return flat(np.asarray(_values(new.to_units(units)), dtype=float),
                            dims) - flat(values, dims)
            return kelvin, dims, in_own_units

        t1, t1_dims, t1_units = layer(SST)
        t2, t2_dims, t2_units = layer(DEEP)
        A = flat(open_water, hdims)
        a = by_column(AREA)
        v = by_column(VOLUME)
        frazil = form_frazil(A[idx], a[idx], v[idx], t1[idx], t2[idx], self.bins, p)

        d1 = np.zeros_like(t1)
        d2 = np.zeros_like(t2)
        d1[idx] = frazil.t1 - t1[idx]
        d2[idx] = frazil.t2 - t2[idx]
        A_new, a_new, v_new = A.copy(), a.copy(), v.copy()
        A_new[idx] = frazil.open_water
        a_new[idx] = frazil.area
        v_new[idx] = frazil.volume

        gained = p.sea_water_density * p.sea_water_heat_capacity * (
            p.mixed_layer_depth * d1[idx] + p.deep_layer_depth * d2[idx])
        latent = p.ice_density * p.latent_heat_of_fusion * (frazil.volume - v[idx]).sum(-1)
        worst = np.max(np.abs(gained - latent), initial=0.0)
        if worst > 1e-6:
            raise RuntimeError(
                "ThicknessDistributionSeaIce.adjust_below: the ocean's heat gain and the "
                "latent heat of the new ice differ by {:.3g} J m^-2".format(worst))

        # Diagnostics recomputed from the new ice; increments 0 off the sea.
        snow = flat(*last[SNOW])
        ice_cover = 1.0 - A_new
        recomputed = {
            CONCENTRATION: ice_cover,
            TOTAL_VOLUME: v_new.sum(-1),
            MEAN_THICKNESS: _safe_ratio(v_new.sum(-1), a_new.sum(-1)),
            SNOW_DEPTH: _safe_ratio(snow, ice_cover),
        }
        updates = {
            OPEN_WATER: unflat(A_new - A, hdims),
            AREA: unflat_categories(a_new - a, last[AREA][1]),
            VOLUME: unflat_categories(v_new - v, last[VOLUME][1]),
        }
        for name, value in recomputed.items():
            old, dims = last[name]
            old = flat(old, dims)
            increment = np.zeros_like(old)
            increment[idx] = value[idx] - old[idx]
            updates[name] = unflat(increment, dims)
        for name, increment in updates.items():
            array, dims = last[name]
            last[name] = (array + increment, dims)
        corrections = {SST: unflat(t1_units(d1), t1_dims), DEEP: unflat(t2_units(d2), t2_dims)}
        return corrections, updates


def initial_sea_ice_state(state, bins=None):
    """Ice-free starting fields for ``ThicknessDistributionSeaIce``.

    Open water everywhere (A = 1), no ice or snow, every category at the
    freezing point of sea water (``SeaIceParameters().freezing_temperature``,
    the registry's ``freezing_temperature_of_sea_water``), and
    ``sea_surface_temperature`` set to the state's ``surface_temperature`` in K
    (a start from an ocean-only run, whose surface temperature is the SST).
    Horizontal dims are those of ``surface_temperature``. Returns new
    quantities of the active sympl backend; the caller adds only the fields
    the state lacks.
    """
    bins = sinh_bins() if bins is None else bins
    backend = sympl.get_backend()
    reference = state["surface_temperature"]
    dims = tuple(backend.get_dims(reference))
    if hasattr(reference, "to_units"):
        reference = reference.to_units("degK")
    surface = np.array(_values(reference), dtype=float)
    shape = surface.shape
    categories = (bins.n,) + shape
    cat_dims = (CATEGORIES,) + dims
    freezing = SeaIceParameters().freezing_temperature

    fields = {
        OPEN_WATER: (np.ones(shape), dims, "dimensionless"),
        AREA: (np.zeros(categories), cat_dims, "dimensionless"),
        VOLUME: (np.zeros(categories), cat_dims, "m"),
        SNOW: (np.zeros(shape), dims, "m"),
        BIN_TEMPERATURE: (np.full(categories, freezing), cat_dims, "degK"),
        SST: (surface, dims, "degK"),
    }
    return {name: backend.create_quantity(array, name, units, list(field_dims))
            for name, (array, field_dims, units) in fields.items()}
