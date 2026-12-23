import numpy as np
from sympl import TendencyComponent, get_constant

from climt._core.constants import dry_air_molar_mass
from climt._core.jax_support import is_jax_array, require_x64

from ..common import (
    MOLAR_MASS,
    compute_column_amount,
    compute_heating_rate,
)
from ..optics.parmentier import (
    compute_rosseland_mean_opacity,
    compute_thermal_opacities,
    load_freedman2014_coefficients,
    load_parmentier_coefficients,
    lookup_ratio_coefficients,
)
from .kernels import DIFFUSIVITY_FACTOR, lw_transport, planck_sources_kernel


class CorkLongwaveRadiation(TendencyComponent):
    """
    Longwave radiation of the CORK (correlated-k) scheme.

    A correlated-k table may store O3, CH4 and N2O apart from its main k, with or
    without H2O and CO2 axes. Their mole fractions are then inputs, and the state
    needs a humidity only if the table has an H2O axis. The mass of these gases
    follows the molar mass of the planet's dry air, read at each call, and so
    does the H2O mole fraction that the table's H2O axis takes.

    ``diffusivity_factor`` is the two-stream diffusivity factor D (default
    1.66). ``CorkCloudOptics`` uses D too, to scale the optical depth of a
    partial cloud, so a non-default value must be passed to both.
    """

    has_jax_kernel = True

    # Class-level default, so an instance pickled before ``diffusivity_factor``
    # existed (climt <= 0.30.0) still resolves it after unpickling here instead
    # of raising AttributeError from array_call. Instances always shadow it with
    # their own value in __init__.
    _diffusivity_factor = DIFFUSIVITY_FACTOR

    def __init__(
        self,
        optics="parmentier",
        table=None,
        coefficients="solar_composition",
        rosseland_mean_fit="freedman2014",
        diffusivity_factor=DIFFUSIVITY_FACTOR,
        **kwargs,
    ):
        self._diffusivity_factor = diffusivity_factor
        self._optics_mode = optics
        self._has_co2_axis = False
        self._num_bands = 2 if optics == "parmentier" else None

        if optics == "parmentier":
            self._coefficients = load_parmentier_coefficients(coefficients)
            self._freedman_coeffs = load_freedman2014_coefficients()
            self._num_bands = 2
        elif optics == "correlated_k":
            from ..optics.correlated_k import load_k_table

            self._table = load_k_table(table)
            self._num_bands = self._table["k_coefficients"].shape[1]
            self._num_gpts = self._table["k_coefficients"].shape[2]
            self._gas_names = list(self._table["gas_names"])
            _has_h2o_axis = "h2o_vmr_grid" in self._table
            self._has_co2_axis = "co2_vmr_grid" in self._table
            _per_kg_of_air = (
                self._gas_names == ["effective"]
                or str(self._table.get("background_is_premixed", np.array("")))
                .lower() == "true"
            )
            # k per kg of air: with an H2O axis, or without any (no humidity needed).
            self._premixed_bg = _per_kg_of_air and _has_h2o_axis
            self._fully_premixed = _per_kg_of_air and not _has_h2o_axis
        else:
            raise ValueError(f"Unknown optics mode: {optics}")

        self._minor_gases = []
        if optics == "correlated_k":
            from ..optics import minor_gases

            self._minor_gases = minor_gases.minor_gas_names(self._table)
            if self._minor_gases and not (self._premixed_bg or self._fully_premixed):
                raise ValueError(
                    "minor gases (minor_k_coefficients) need a pre-mixed background "
                    "table, whose k is per kg of air")
            if self._minor_gases:
                self._minor_np = dict(
                    minor_k=np.asarray(self._table["minor_k_coefficients"], dtype=np.float64),
                    T_grid=np.asarray(self._table["temperature_grid"], dtype=np.float64),
                    p_grid_log=np.asarray(self._table["pressure_grid_log"], dtype=np.float64),
                    weights=np.asarray(self._table["gpoint_weights"], dtype=np.float64),
                    mask=minor_gases.band_mask(self._table),
                )

        self._jax_table = None

        self._diagnostics_level = kwargs.pop("diagnostics_level", 0)
        from climt._core.initialization import set_num_longwave_bands
        set_num_longwave_bands(self._num_bands)
        super(CorkLongwaveRadiation, self).__init__(**kwargs)

    @property
    def input_properties(self):
        props = {
            "air_temperature": {
                "dims": ["mid_levels", "*"],
                "units": "degK",
                "alias": "T",
            },
            "air_pressure": {
                "dims": ["mid_levels", "*"],
                "units": "Pa",
                "alias": "p",
            },
            "air_pressure_on_interface_levels": {
                "dims": ["interface_levels", "*"],
                "units": "Pa",
                "alias": "p_int",
            },
            "surface_temperature": {
                "dims": ["*"],
                "units": "degK",
                "alias": "T_surf",
            },
            "surface_longwave_emissivity": {
                "dims": ["num_longwave_bands", "*"],
                "units": "dimensionless",
                "alias": "emissivity",
            },
        }
        if self._optics_mode == "parmentier":
            props["irradiation_temperature"] = {
                "dims": ["*"],
                "units": "degK",
                "alias": "T_irr",
            }
            props["internal_temperature"] = {
                "dims": ["*"],
                "units": "degK",
                "alias": "T_int",
            }
        elif self._optics_mode == "correlated_k":
            if self._premixed_bg:
                # Background is pre-mixed; H2O VMR is the only live axis.
                props["specific_humidity"] = {
                    "dims": ["mid_levels", "*"],
                    "units": "kg/kg",
                    "alias": "h2o",
                }
                if self._has_co2_axis:
                    props["mole_fraction_of_carbon_dioxide_in_air"] = {
                        "dims": ["mid_levels", "*"],
                        "units": "mole/mole",
                        "alias": "co2",
                    }
            elif not self._fully_premixed:
                # H2O enters as specific humidity (kg/kg); all other gases are
                # mole fractions (mol/mol) per CF conventions.
                _GAS_CF_NAME = {
                    "h2o": "specific_humidity",
                    "co2": "mole_fraction_of_carbon_dioxide_in_air",
                }
                _GAS_UNITS = {"h2o": "kg/kg"}
                for gas in self._gas_names:
                    cf_name = _GAS_CF_NAME.get(gas, f"mole_fraction_of_{gas}_in_air")
                    units = _GAS_UNITS.get(gas, "mole/mole")
                    props[cf_name] = {
                        "dims": ["mid_levels", "*"],
                        "units": units,
                        "alias": gas,
                    }
        if self._optics_mode == "correlated_k":
            from ..optics.minor_gases import MINOR_GAS_STATE_NAME

            # Minor gases the table stores apart (O3, CH4, N2O): asked for
            # only when the table has them, at their runtime amounts.
            for gas in self._minor_gases:
                props[MINOR_GAS_STATE_NAME[gas]] = {
                    "dims": ["mid_levels", "*"],
                    "units": "mole/mole",
                    "alias": f"minor_{gas}",
                }
        # Cloud optical depth per band (spectrally-grey: same value across all
        # g-points within a band). Uses num_longwave_bands set at scheme init.
        props["longwave_optical_thickness_due_to_cloud"] = {
            "dims": ["mid_levels", "*", "num_longwave_bands"],
            "units": "dimensionless",
            "alias": "tau_cloud_lw",
        }
        return props

    @property
    def longwave_band_wavenumber_limits(self):
        """(nband, 2) band edges in cm^-1 of the correlated-k table, or None
        (Parmentier, or a table without edges)."""
        if self._optics_mode != "correlated_k":
            return None
        limits = self._table.get("band_wavenumber_limits")
        return None if limits is None else np.asarray(limits, dtype=float)

    def _band_edge_diagnostics(self, xp, column_shape):
        """The table's band edges as diagnostics, for cloud optics to check."""
        limits = self.longwave_band_wavenumber_limits
        if limits is None:
            return {}
        shape = (limits.shape[0],) + tuple(column_shape)
        return {
            f"longwave_band_{edge}_wavenumber": xp.broadcast_to(
                xp.asarray(limits[:, i]).reshape((-1,) + (1,) * len(column_shape)), shape)
            for i, edge in enumerate(("lower", "upper"))
        }

    @property
    def tendency_properties(self):
        return {
            "air_temperature": {"units": "degK s^-1"},
        }

    @property
    def diagnostic_properties(self):
        props = {
            "upwelling_longwave_flux_in_air": {
                "dims": ["interface_levels", "*"],
                "units": "W m^-2",
            },
            "downwelling_longwave_flux_in_air": {
                "dims": ["interface_levels", "*"],
                "units": "W m^-2",
            },
            "upwelling_longwave_flux_in_air_per_band": {
                "dims": ["interface_levels", "*", "num_longwave_bands"],
                "units": "W m^-2",
            },
            "downwelling_longwave_flux_in_air_per_band": {
                "dims": ["interface_levels", "*", "num_longwave_bands"],
                "units": "W m^-2",
            },
            "air_temperature_tendency_from_longwave": {
                "dims": ["mid_levels", "*"],
                "units": "degK day^-1",
            },
            "longwave_optical_depth_per_band": {
                "dims": ["mid_levels", "*", "num_longwave_bands"],
                "units": "dimensionless",
            },
            "longwave_transmittance_per_band": {
                "dims": ["mid_levels", "*", "num_longwave_bands"],
                "units": "dimensionless",
            },
            "air_temperature_tendency_from_longwave_per_band": {
                "dims": ["mid_levels", "*", "num_longwave_bands"],
                "units": "degK day^-1",
            },
        }
        if self.longwave_band_wavenumber_limits is not None:
            for edge in ("lower", "upper"):
                props[f"longwave_band_{edge}_wavenumber"] = {
                    "dims": ["num_longwave_bands", "*"],
                    "units": "cm^-1",
                }
        if self._diagnostics_level >= 1:
            props["lw_layer_transmittance"] = {
                "dims": ["mid_levels", "*", "num_longwave_bands"],
                "units": "dimensionless",
            }
            props["lw_up_per_gpoint"] = {
                "dims": ["interface_levels", "*", "num_longwave_bands"],
                "units": "W m^-2",
            }
            props["lw_down_per_gpoint"] = {
                "dims": ["interface_levels", "*", "num_longwave_bands"],
                "units": "W m^-2",
            }
        return props

    @property
    def num_longwave_bands(self):
        return self._num_bands

    def array_call(self, state):
        if any(is_jax_array(v) for v in state.values()):
            require_x64(*state.values())
            if self._optics_mode != "correlated_k":
                raise NotImplementedError(
                    "CorkLongwaveRadiation JAX kernel requires optics='correlated_k', "
                    f"got optics={self._optics_mode!r}."
                )
            if not (self._premixed_bg or self._fully_premixed):
                raise NotImplementedError(
                    "CorkLongwaveRadiation JAX kernel requires a pre-mixed background "
                    "correlated-k table."
                )
            k_coefficients = self._table["k_coefficients"]
            ndim = 5 if self._fully_premixed else 7
            if k_coefficients.ndim != ndim:
                raise NotImplementedError(
                    f"CorkLongwaveRadiation JAX kernel requires a {ndim}-dimensional "
                    f"pre-mixed correlated-k table {'without' if ndim == 5 else 'with'} "
                    f"an H2O axis, got {k_coefficients.ndim}-D."
                )
            # The JAX optics give every gas the column air mass, where the
            # NumPy path gives gases after the first zero amount, so a
            # multi-gas table would be silently wrong rather than refused.
            overlap = str(self._table.get("overlap_method", np.array("additive")))
            if (
                k_coefficients.shape[0] != 1
                or overlap != "additive"
                or not (self._fully_premixed or self._has_co2_axis)
            ):
                raise NotImplementedError(
                    "CorkLongwaveRadiation JAX kernel requires a single-gas, "
                    "additive-overlap correlated-k table with H2O and CO2 axes or none; "
                    f"got {k_coefficients.shape[0]} gas(es), overlap={overlap!r}."
                )
            if self._diagnostics_level != 0:
                raise NotImplementedError(
                    "CorkLongwaveRadiation JAX kernel only supports diagnostics_level=0, "
                    f"got diagnostics_level={self._diagnostics_level!r}."
                )
            if self._jax_table is None:
                from .kernels_jax import build_cork_lw_table

                self._jax_table = build_cork_lw_table(self._table)
            return self._array_call_jax(state)
        T = state["T"]
        p = state["p"]
        p_int = state["p_int"]
        T_surf = state["T_surf"]

        orig_shape_T = T.shape
        orig_shape_pint = p_int.shape
        nlev = T.shape[0]

        T_flat = T.reshape(nlev, -1)
        p_flat = p.reshape(nlev, -1)
        p_int_flat = p_int.reshape(nlev + 1, -1)
        T_surf_flat = T_surf.reshape(-1)
        ncol = T_flat.shape[1]

        sigma = get_constant("stefan_boltzmann_constant", "W/m^2/K^4")
        g = get_constant("gravitational_acceleration", "m/s^2")
        cpd = get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K")

        if self._optics_mode == "parmentier":
            T_irr_flat = state["T_irr"].reshape(-1)
            T_int_flat = state["T_int"].reshape(-1)
            tau, planck_src, surf_src = self._parmentier_optics(
                T_flat,
                p_flat,
                p_int_flat,
                T_surf_flat,
                T_irr_flat,
                T_int_flat,
                sigma,
                g,
            )
            weights = np.ones((tau.shape[0], tau.shape[1]))
        elif self._optics_mode == "correlated_k":
            ngas = len(self._gas_names)
            gas_amounts = np.zeros((ngas, nlev, ncol))
            h2o_vmr = None
            co2_vmr = None
            if self._fully_premixed:
                # k is m²/kg-of-air (all gases baked in); gas_amount = air column.
                one = np.ones((nlev, ncol))
                gas_amounts[0, :, :] = compute_column_amount(one, p_int_flat, g)
            elif self._premixed_bg:
                # Table k is m^2/kg-of-AIR with H2O as the runtime X-axis.
                # gas_amount is therefore column mass of air, not of H2O.
                # H2O enters only via specific_humidity → mole-fraction lookup
                # for the trilinear (T, logP, logX) k interpolation.
                q_h2o = state["h2o"].reshape(nlev, -1)  # kg/kg (specific humidity)
                one = np.ones_like(q_h2o)
                gas_amounts[0, :, :] = compute_column_amount(one, p_int_flat, g)
                # the planet's dry air, read at each call
                M_H2O = MOLAR_MASS["h2o"] / dry_air_molar_mass()  # ratio (dimensionless)
                # x_H2O = (q/M_H2O) / (q/M_H2O + (1-q)/M_dry); express as
                # x = q / (q + (1-q) * M_H2O/M_dry) in mass-ratio form.
                h2o_vmr = q_h2o / np.maximum(
                    q_h2o + (1.0 - q_h2o) * M_H2O, 1e-30
                )
                if self._has_co2_axis:
                    # mole_fraction_of_carbon_dioxide_in_air IS already a VMR.
                    co2_vmr = state["co2"].reshape(nlev, -1)
            else:
                m_dry = dry_air_molar_mass()
                for ig, gas in enumerate(self._gas_names):
                    q_gas_flat = state[gas].reshape(nlev, -1)
                    if gas != "h2o":
                        M_gas = MOLAR_MASS.get(gas, m_dry)
                        q_gas_flat = q_gas_flat * (M_gas / m_dry)
                    gas_amounts[ig, :, :] = compute_column_amount(
                        q_gas_flat, p_int_flat, g
                    )

            tau, planck_src, surf_src, weights = self._correlated_k_optics(
                T_flat, p_flat, gas_amounts, T_surf_flat, sigma,
                h2o_vmr=h2o_vmr, co2_vmr=co2_vmr,
            )
            if self._minor_gases:
                from ..optics.correlated_k import k_log_tp
                from ..optics.minor_gases import minor_gas_tau

                tau = minor_gas_tau(np, self._minor_np, tau, T_flat,
                                    np.log(np.maximum(p_flat, 1.0)),
                                    self._minor_mass_mixing_ratios(np, state, nlev),
                                    gas_amounts[0], k_log_tp(self._table))
        else:
            raise NotImplementedError

        nband = tau.shape[0]
        ngpt = tau.shape[1]

        emissivity = state["emissivity"].reshape(nband, ncol)

        # Add cloud optical depth per band (shape: nlev, *horiz, nband).
        # Applied uniformly across g-points within each band.
        tau_cloud_flat = state["tau_cloud_lw"].reshape(nlev, ncol, nband)  # (nlev, ncol, nband)
        # Rearrange to (nband, nlev, ncol) then broadcast over ngpt
        tau = tau + tau_cloud_flat.transpose(2, 0, 1)[:, np.newaxis, :, :]

        lw_result = lw_transport(
            T_flat,
            T_surf_flat,
            tau,
            planck_src,
            surf_src,
            emissivity,
            weights,
            sigma,
            diagnostics_level=self._diagnostics_level,
            diffusivity_factor=self._diffusivity_factor,
        )
        if self._diagnostics_level > 0:
            up_band, down_band, up_broad, down_broad, kernel_diag = lw_result
        else:
            up_band, down_band, up_broad, down_broad = lw_result

        # A non-finite result here is almost always an unstable time
        # integration upstream: the temperature profile blew up, and the
        # two-stream solve carried it into the fluxes. Returning NaN
        # tendencies makes that a blank figure in the browser and a silent
        # wrong answer everywhere else, so name it instead. The check is two
        # array reductions on already-computed arrays -- negligible against
        # the transport solve it follows.
        if not (np.all(np.isfinite(up_broad)) and np.all(np.isfinite(down_broad))):
            culprit = ("air_temperature"
                       if not np.all(np.isfinite(T_flat))
                       else "surface_temperature"
                       if not np.all(np.isfinite(T_surf_flat))
                       else "the longwave transport solve")
            raise ValueError(
                "CorkLongwaveRadiation produced non-finite longwave fluxes; "
                f"{culprit} is non-finite on input or became so. The usual "
                "cause is a time step past this configuration's stability "
                "limit -- halve it and re-run. (If you are calling the "
                "component directly on a prescribed profile, check that "
                "profile for NaN or inf.)")

        net_flux = up_broad - down_broad
        heating_rate = compute_heating_rate(net_flux, p_int_flat, g, cpd)

        # Per-band optical depth: sum over g-points (weighted)
        # tau shape: (nband, ngpt, nlev, ncol)
        D = self._diffusivity_factor
        tau_band = np.zeros((nband, nlev, ncol))
        for b in range(nband):
            for g_pt in range(ngpt):
                tau_band[b] += weights[b, g_pt] * tau[b, g_pt]
        tau_band_out = np.moveaxis(tau_band, 0, -1).reshape(orig_shape_T + (nband,))

        trans_band = np.exp(-D * tau_band)
        trans_band_out = np.moveaxis(trans_band, 0, -1).reshape(orig_shape_T + (nband,))

        # Per-band heating rate from per-band net flux divergence
        hr_band = np.zeros((nband, nlev, ncol))
        for b in range(nband):
            net_band = up_band[b] - down_band[b]  # (nlev+1, ncol)
            hr_band[b] = compute_heating_rate(net_band, p_int_flat, g, cpd) * 86400.0
        hr_band_out = np.moveaxis(hr_band, 0, -1).reshape(orig_shape_T + (nband,))

        # Reshape outputs
        tendency = heating_rate.reshape(orig_shape_T)
        up_broad_out = up_broad.reshape(orig_shape_pint)
        down_broad_out = down_broad.reshape(orig_shape_pint)
        heating_rate_kday = heating_rate.reshape(orig_shape_T) * 86400.0

        # Per-band: (nband, nlev+1, ncol) -> (nlev+1, ncol, nband) -> reshape
        up_band_out = np.moveaxis(up_band, 0, -1)  # (nlev+1, ncol, nband)
        down_band_out = np.moveaxis(down_band, 0, -1)
        target_band_shape = orig_shape_pint + (nband,)
        up_band_out = up_band_out.reshape(target_band_shape)
        down_band_out = down_band_out.reshape(target_band_shape)

        diagnostics = {
            "upwelling_longwave_flux_in_air": up_broad_out,
            "downwelling_longwave_flux_in_air": down_broad_out,
            "upwelling_longwave_flux_in_air_per_band": up_band_out,
            "downwelling_longwave_flux_in_air_per_band": down_band_out,
            "air_temperature_tendency_from_longwave": heating_rate_kday,
            "longwave_optical_depth_per_band": tau_band_out,
            "longwave_transmittance_per_band": trans_band_out,
            "air_temperature_tendency_from_longwave_per_band": hr_band_out,
            **self._band_edge_diagnostics(np, orig_shape_T[1:]),
        }
        if self._diagnostics_level > 0:
            w_sum = weights.sum(axis=1)  # (nband,)

            def _avg_layer(arr):
                avg = np.einsum("bgnc,bg->bnc", arr, weights) / w_sum[:, None, None]
                return np.moveaxis(avg, 0, -1).reshape(orig_shape_T + (nband,))

            def _avg_iface(arr):
                avg = np.einsum("bgnc,bg->bnc", arr, weights) / w_sum[:, None, None]
                return np.moveaxis(avg, 0, -1).reshape(orig_shape_pint + (nband,))

            diagnostics["lw_layer_transmittance"] = _avg_layer(kernel_diag["transmittance"])
            diagnostics["lw_up_per_gpoint"] = _avg_iface(kernel_diag["up_per_gpoint"])
            diagnostics["lw_down_per_gpoint"] = _avg_iface(kernel_diag["down_per_gpoint"])

        return ({"T": tendency}, diagnostics)

    def _minor_mass_mixing_ratios(self, xp, state, nlev):
        """(nminor, nlev, ncol) kg per kg of air of the gases the table stores apart."""
        from ..optics.minor_gases import mass_ratio

        return xp.stack([xp.asarray(state[f"minor_{gas}"]).reshape(nlev, -1) * mass_ratio(gas)
                         for gas in self._minor_gases])

    def _array_call_jax(self, state):
        import jax.numpy as jnp
        from .kernels_jax import cork_lw_jax
        sigma = get_constant("stefan_boltzmann_constant", "W/m^2/K^4")
        g = get_constant("gravitational_acceleration", "m/s^2")
        cpd = get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K")

        T = jnp.asarray(state["T"])
        orig_shape_T = T.shape
        p_int = jnp.asarray(state["p_int"])
        orig_shape_pint = p_int.shape
        nlev = T.shape[0]
        T_flat = T.reshape(nlev, -1)
        ncol = T_flat.shape[1]
        p_flat = jnp.asarray(state["p"]).reshape(nlev, -1)
        p_int_flat = p_int.reshape(nlev + 1, -1)
        T_surf_flat = jnp.asarray(state["T_surf"]).reshape(-1)
        nband = self._num_bands
        emissivity = jnp.asarray(state["emissivity"]).reshape(nband, ncol)
        h2o = co2 = None
        if self._premixed_bg:
            h2o = jnp.asarray(state["h2o"]).reshape(nlev, ncol)
            co2 = jnp.asarray(state["co2"]).reshape(nlev, ncol)
        tau_cloud = jnp.asarray(state["tau_cloud_lw"]).reshape(nlev, ncol, nband)
        minor_mmr = None
        if self._minor_gases:
            minor_mmr = self._minor_mass_mixing_ratios(jnp, state, nlev)

        tendency, up_broad, down_broad, up_band, down_band, tau = cork_lw_jax(
            T_flat, p_flat, p_int_flat, T_surf_flat, h2o, co2,
            emissivity, tau_cloud, self._jax_table, sigma, g, cpd,
            diffusivity_factor=self._diffusivity_factor, minor_mmr=minor_mmr,
            h2o_molar_mass_ratio=MOLAR_MASS["h2o"] / dry_air_molar_mass(),
        )

        weights = self._jax_table.gpoint_weights
        D = self._diffusivity_factor
        tau_band = jnp.einsum("bgnc,bg->bnc", tau, weights)          # (nband,nlev,ncol)
        trans_band = jnp.exp(-D * tau_band)
        hr_band = jnp.stack([
            self._hr_band_jax(up_band[b] - down_band[b], p_int_flat, g, cpd)
            for b in range(nband)], axis=0) * 86400.0

        def lay(a):
            return jnp.moveaxis(a, 0, -1).reshape(orig_shape_T + (nband,))

        def ifc(a):
            return jnp.moveaxis(a, 0, -1).reshape(orig_shape_pint + (nband,))

        tendency_out = tendency.reshape(orig_shape_T)
        diagnostics = {
            "upwelling_longwave_flux_in_air": up_broad.reshape(orig_shape_pint),
            "downwelling_longwave_flux_in_air": down_broad.reshape(orig_shape_pint),
            "upwelling_longwave_flux_in_air_per_band": ifc(up_band),
            "downwelling_longwave_flux_in_air_per_band": ifc(down_band),
            "air_temperature_tendency_from_longwave": tendency_out * 86400.0,
            "longwave_optical_depth_per_band": lay(tau_band),
            "longwave_transmittance_per_band": lay(trans_band),
            "air_temperature_tendency_from_longwave_per_band": lay(hr_band),
            **self._band_edge_diagnostics(jnp, orig_shape_T[1:]),
        }
        return ({"T": tendency_out}, diagnostics)

    @staticmethod
    def _hr_band_jax(net_flux, p_int, g, cpd):
        dp = p_int[1:] - p_int[:-1]
        dflux = net_flux[1:] - net_flux[:-1]
        return g / cpd * dflux / dp

    def _parmentier_optics(self, T, p, p_int, T_surf, T_irr, T_int, sigma, g):
        """Compute optical depths and sources for Parmentier mode."""
        nlev, ncol = T.shape
        nband = 2
        ngpt = 1

        tau = np.zeros((nband, ngpt, nlev, ncol))
        planck_src = np.zeros((nband, ngpt, nlev, ncol))
        surf_src = np.zeros((nband, ngpt, ncol))

        for i in range(ncol):
            # Compute T_eff per column from irradiation and internal temperatures
            # Following Lee et al. (2021) Eq. 20:
            #   T_eff^4 = T_int^4 + (1 - A_B) * mu_* * T_irr^4
            # For now, assume A_B=0 (Bond albedo) and mu_*=1/4 (global average).
            # These can be refined once the SW solver provides a proper Bond albedo.
            A_B = 0.0
            mu_star = 0.25
            T_eff = (T_int[i] ** 4 + (1.0 - A_B) * mu_star * T_irr[i] ** 4) ** 0.25
            # Floor at 100 K to avoid degenerate coefficient lookups
            T_eff = max(T_eff, 100.0)

            gv1, gv2, gv3, beta, gamma_P, R = lookup_ratio_coefficients(
                self._coefficients, T_eff
            )

            for k in range(nlev):
                kappa_R = compute_rosseland_mean_opacity(
                    T[k, i], p[k, i], self._freedman_coeffs
                )
                kappa_1, kappa_2 = compute_thermal_opacities(kappa_R, gamma_P, beta, R)

                # Layer mass: dp / g
                dp = abs(p_int[k + 1, i] - p_int[k, i])
                mass = dp / g

                tau[0, 0, k, i] = kappa_1 * mass
                tau[1, 0, k, i] = kappa_2 * mass

                planck_val = sigma * T[k, i] ** 4
                planck_src[0, 0, k, i] = beta * planck_val
                planck_src[1, 0, k, i] = (1.0 - beta) * planck_val

            surf_planck = sigma * T_surf[i] ** 4
            surf_src[0, 0, i] = beta * surf_planck
            surf_src[1, 0, i] = (1.0 - beta) * surf_planck

        return tau, planck_src, surf_src

    def _correlated_k_optics(self, T, p, gas_amounts, T_surf, sigma,
                             h2o_vmr=None, co2_vmr=None):
        from ..optics.correlated_k import (compute_ck_optical_depth,
                                           planck_temperature_grid)

        nlev, ncol = T.shape

        result = compute_ck_optical_depth(
            self._table, T, p, gas_amounts, h2o_vmr=h2o_vmr, co2_vmr=co2_vmr
        )
        if isinstance(result, tuple):
            # ESFT mode: returns (tau, combined_weights)
            tau_raw, weights = result
        else:
            # Additive mode: returns tau only
            tau_raw = result
            weights = self._table["gpoint_weights"]

        nband = tau_raw.shape[0]
        ngpt = tau_raw.shape[1]

        planck_frac = self._table["planck_fraction"]  # (nband_orig, ngpt_orig, nT)
        T_grid = planck_temperature_grid(self._table)
        nband_orig = planck_frac.shape[0]
        ngpt_orig = planck_frac.shape[1]

        overlap = str(self._table.get("overlap_method", np.array("additive")))
        ngas = self._table["k_coefficients"].shape[0]

        planck_src = np.zeros((nband, ngpt, nlev, ncol))
        surf_src = np.zeros((nband, ngpt, ncol))

        is_esft = (overlap == "esft" and ngas > 1)
        planck_sources_kernel(
            np.ascontiguousarray(planck_frac),
            np.ascontiguousarray(T_grid, dtype=np.float64),
            np.ascontiguousarray(T, dtype=np.float64),
            np.ascontiguousarray(T_surf, dtype=np.float64),
            float(sigma),
            nband, ngpt, is_esft, ngpt_orig, nband_orig,
            planck_src, surf_src,
        )

        return tau_raw, planck_src, surf_src, weights
