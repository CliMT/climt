# climt/_components/cork/sw/component.py
import numpy as np
from sympl import TendencyComponent, get_constant

from climt._core.jax_support import is_jax_array, require_x64

from ..common import (
    molar_mass_ratio,
    compute_column_amount,
    compute_heating_rate,
)
from ..optics.parmentier import (
    compute_rosseland_mean_opacity,
    load_freedman2014_coefficients,
    load_parmentier_coefficients,
    lookup_ratio_coefficients,
)
from .kernels import sw_two_stream


DEFAULT_TABLE = "earth_low_res_sw"


class CorkShortwaveRadiation(TendencyComponent):
    """CORK shortwave radiation: two-stream fluxes and heating rates.

    ``optics="correlated_k"`` reads the k table ``table``, a shipped name or a
    path. The default, ``earth_low_res_sw``, is a small Earth table (7 bands x 3
    g-points, 2000-57000 cm^-1) with H2O, CO2, O3, O2 and CH4 at the state's
    amounts, CO2 held within 10-10000 ppm. ``earth_sw`` has the same bands and
    gases with 6 g-points: against line-by-line its clear-sky fluxes err by at
    most 1.1 W m^-2 instead of 3.3, for about 6 times the time in JAX (2 in
    numba). ``CorkCloudOptics``'s default table fits both.
    """

    has_jax_kernel = True

    def __init__(
        self,
        optics="parmentier",
        table=None,
        coefficients="solar_composition",
        stellar_spectrum="sun",
        rosseland_mean_fit="freedman2014",
        **kwargs,
    ):
        self._optics_mode = optics

        if optics == "parmentier":
            self._coefficients = load_parmentier_coefficients(coefficients)
            self._freedman_coeffs = load_freedman2014_coefficients()
            self._num_bands = 3
            # Solar flux per band is computed dynamically from T_irr in array_call.
            # For Earth (non-irradiated) fallback, we store a default.
            # Compute per-band solar flux from stellar spectrum.
            # Parmentier mode: 3 equal-width visible bands spanning the full spectrum.
            from ..optics.stellar import (
                integrate_spectrum_over_bands,
                load_stellar_spectrum,
            )

            try:
                spec = load_stellar_spectrum(stellar_spectrum)
                wn = spec["wavenumber"]
                wn_lo, wn_hi = wn.min(), wn.max()
                band_width = (wn_hi - wn_lo) / 3.0
                band_limits = np.array(
                    [
                        [wn_lo, wn_lo + band_width],
                        [wn_lo + band_width, wn_lo + 2 * band_width],
                        [wn_lo + 2 * band_width, wn_hi],
                    ]
                )
                self._solar_flux_per_band = integrate_spectrum_over_bands(
                    spec, band_limits
                )
            except (FileNotFoundError, KeyError):
                self._solar_flux_per_band = np.array([1361.0 / 3.0] * 3)
        elif optics == "correlated_k":
            from ..optics.correlated_k import load_k_table

            self._table = load_k_table(DEFAULT_TABLE if table is None else table)
            self._num_bands = self._table["k_coefficients"].shape[1]
            self._num_gpts = self._table["k_coefficients"].shape[2]
            self._gas_names = list(self._table["gas_names"])
            self._solar_source = self._table["solar_source_per_gpoint"]
            self._rayleigh = self._table.get("rayleigh_coefficient", None)
            _has_h2o_axis = "h2o_vmr_grid" in self._table
            self._has_co2_axis = "co2_vmr_grid" in self._table
            self._fully_premixed = (self._gas_names == ["effective"]) and not _has_h2o_axis
            self._premixed_bg = (
                (self._gas_names == ["effective"] and _has_h2o_axis)
                or str(self._table.get("background_is_premixed", np.array("")))
                .lower() == "true"
            )
        else:
            raise ValueError(f"Unknown optics mode: {optics}")

        self._minor_gases = []
        if optics == "correlated_k":
            from ..optics import minor_gases

            self._minor_gases = minor_gases.minor_gas_names(self._table)
            if self._minor_gases and not self._premixed_bg:
                raise ValueError(
                    "minor gases (minor_k_coefficients) need a pre-mixed background "
                    "table, whose k is per kg of air")
            self._minor_np = minor_gases.table_arrays(np, self._table)

        self._jax_table = None

        self._bond_albedo_feedback = kwargs.pop("bond_albedo_feedback", False)
        self._diagnostics_level = kwargs.pop("diagnostics_level", 0)
        from climt._core.initialization import set_num_shortwave_bands

        set_num_shortwave_bands(self._num_bands)
        super(CorkShortwaveRadiation, self).__init__(**kwargs)

    @property
    def input_properties(self):
        props = {
            "air_temperature": {
                "dims": ["mid_levels", "*"],
                "units": "degK",
                "alias": "T",
            },
            "air_pressure": {"dims": ["mid_levels", "*"], "units": "Pa", "alias": "p"},
            "air_pressure_on_interface_levels": {
                "dims": ["interface_levels", "*"],
                "units": "Pa",
                "alias": "p_int",
            },
            "surface_temperature": {"dims": ["*"], "units": "degK", "alias": "T_surf"},
            "solar_zenith_angle": {"dims": ["*"], "units": "radians", "alias": "zenith"},
            "surface_albedo_for_direct_shortwave": {
                "dims": ["*"],
                "units": "dimensionless",
                "alias": "albedo",
            },
            "flux_adjustment_for_earth_sun_distance": {
                "dims": ["*"],
                "units": "dimensionless",
                "alias": "earth_sun_factor",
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
            from ..optics.minor_gases import MINOR_GAS_STATE_NAME

            # Gases the table stores apart (CO2, O3, O2, CH4): asked for only
            # when the table has them, at their runtime amounts.
            for gas in self._minor_gases:
                props[MINOR_GAS_STATE_NAME[gas]] = {
                    "dims": ["mid_levels", "*"],
                    "units": "mole/mole",
                    "alias": f"minor_{gas}",
                }
        # Cloud optical properties for SW (default zero = clear sky)
        props["shortwave_optical_thickness_due_to_cloud"] = {
            "dims": ["mid_levels", "*", "num_shortwave_bands"],
            "units": "dimensionless",
            "alias": "tau_cloud_sw",
        }
        props["single_scattering_albedo_due_to_cloud"] = {
            "dims": ["mid_levels", "*", "num_shortwave_bands"],
            "units": "dimensionless",
            "alias": "ssa_cloud",
        }
        props["cloud_asymmetry_parameter"] = {
            "dims": ["mid_levels", "*", "num_shortwave_bands"],
            "units": "dimensionless",
            "alias": "g_cloud",
        }
        return props

    @property
    def tendency_properties(self):
        return {"air_temperature": {"units": "degK s^-1"}}

    @property
    def diagnostic_properties(self):
        props = {
            "upwelling_shortwave_flux_in_air": {
                "dims": ["interface_levels", "*"],
                "units": "W m^-2",
            },
            "downwelling_shortwave_flux_in_air": {
                "dims": ["interface_levels", "*"],
                "units": "W m^-2",
            },
            "upwelling_shortwave_flux_in_air_per_band": {
                "dims": ["interface_levels", "*", "num_shortwave_bands"],
                "units": "W m^-2",
            },
            "downwelling_shortwave_flux_in_air_per_band": {
                "dims": ["interface_levels", "*", "num_shortwave_bands"],
                "units": "W m^-2",
            },
            "air_temperature_tendency_from_shortwave": {
                "dims": ["mid_levels", "*"],
                "units": "degK day^-1",
            },
            "shortwave_optical_depth_per_band": {
                "dims": ["mid_levels", "*", "num_shortwave_bands"],
                "units": "dimensionless",
            },
            "air_temperature_tendency_from_shortwave_per_band": {
                "dims": ["mid_levels", "*", "num_shortwave_bands"],
                "units": "degK day^-1",
            },
        }
        if self._diagnostics_level >= 1:
            _layer_band = {"dims": ["mid_levels", "*", "num_shortwave_bands"], "units": "dimensionless"}
            _iface_band = {"dims": ["interface_levels", "*", "num_shortwave_bands"], "units": "W m^-2"}
            props["sw_layer_diffuse_reflectance"] = _layer_band
            props["sw_layer_diffuse_transmittance"] = _layer_band
            props["sw_layer_direct_transmittance"] = _layer_band
            props["sw_direct_beam_profile"] = _iface_band
        if self._diagnostics_level >= 2:
            _layer_band = {"dims": ["mid_levels", "*", "num_shortwave_bands"], "units": "dimensionless"}
            _iface_band_dl = {"dims": ["interface_levels", "*", "num_shortwave_bands"], "units": "dimensionless"}
            props["sw_layer_direct_reflectance"] = _layer_band
            props["sw_layer_direct_source_transmittance"] = _layer_band
            props["sw_combined_albedo"] = _iface_band_dl
            props["sw_delta_scaled_optical_depth"] = _layer_band
            props["sw_delta_scaled_ssa"] = _layer_band
            props["sw_delta_scaled_asymmetry"] = _layer_band
        return props

    @property
    def num_shortwave_bands(self):
        return self._num_bands

    def array_call(self, state):
        if any(is_jax_array(v) for v in state.values()):
            require_x64(*state.values())
            if self._optics_mode != "correlated_k":
                raise NotImplementedError(
                    "CorkShortwaveRadiation JAX kernel requires optics='correlated_k', "
                    f"got optics={self._optics_mode!r}."
                )
            if not (self._premixed_bg or self._fully_premixed):
                raise NotImplementedError(
                    "CorkShortwaveRadiation JAX kernel requires a pre-mixed "
                    "correlated-k table."
                )
            k_coefficients = self._table["k_coefficients"]
            overlap = str(self._table.get("overlap_method", np.array("additive")))
            if k_coefficients.shape[0] != 1 or overlap != "additive":
                raise NotImplementedError(
                    "CorkShortwaveRadiation JAX kernel requires a single-gas, "
                    "additive-overlap correlated-k table; "
                    f"got {k_coefficients.shape[0]} gas(es), overlap={overlap!r}."
                )
            has_h2o_grid = "h2o_vmr_grid" in self._table
            if (
                k_coefficients.ndim not in (5, 6, 7)
                or (k_coefficients.ndim >= 6) != has_h2o_grid
                or (k_coefficients.ndim == 7) != self._has_co2_axis
            ):
                raise NotImplementedError(
                    "CorkShortwaveRadiation JAX kernel requires a 5-, 6- or 7-dimensional "
                    "correlated-k table whose axes match its H2O/CO2 grids; "
                    f"got {k_coefficients.ndim}-D (h2o_vmr_grid={has_h2o_grid}, "
                    f"co2_vmr_grid={self._has_co2_axis})."
                )
            if (
                "continuum_kappa" in self._table
                and np.asarray(self._table["continuum_kappa"]).ndim == 4
            ):
                raise NotImplementedError(
                    "CorkShortwaveRadiation JAX kernel does not support continuum_kappa tables."
                )
            if self._diagnostics_level != 0:
                raise NotImplementedError(
                    "CorkShortwaveRadiation JAX kernel only supports diagnostics_level=0, "
                    f"got diagnostics_level={self._diagnostics_level!r}."
                )
            if self._jax_table is None:
                from .kernels_jax import build_cork_sw_table

                self._jax_table = build_cork_sw_table(self._table)
            return self._array_call_jax(state)

        T = state["T"]
        p = state["p"]
        p_int = state["p_int"]

        orig_shape_T = T.shape
        orig_shape_pint = p_int.shape
        nlev = T.shape[0]

        T_flat = T.reshape(nlev, -1)
        p_flat = p.reshape(nlev, -1)
        p_int_flat = p_int.reshape(nlev + 1, -1)
        zenith_flat = state["zenith"].reshape(-1)
        albedo_flat = state["albedo"].reshape(-1)
        ncol = T_flat.shape[1]

        g_const = get_constant("gravitational_acceleration", "m/s^2")
        cpd = get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K")

        if self._optics_mode == "parmentier":
            from ..optics.parmentier import bond_albedo_from_fluxes

            sigma = get_constant("stefan_boltzmann_constant", "W/m^2/K^4")
            nband = self._num_bands
            ngpt = 1

            T_irr_flat = state["T_irr"].reshape(-1)
            T_int_flat = state["T_int"].reshape(-1)

            T_irr_max = T_irr_flat.max()
            if T_irr_max > 0:
                F0 = sigma * T_irr_max**4
                solar_flux_per_band = np.array([F0 / 3.0] * 3)
            else:
                solar_flux_per_band = self._solar_flux_per_band

            earth_sun_factor = float(state["earth_sun_factor"].reshape(-1)[0])
            solar_flux = (
                solar_flux_per_band.reshape(nband, 1)
                * np.ones((nband, ngpt))
                * earth_sun_factor
            )
            weights = np.ones((nband, ngpt))

            tau_cloud_flat = state["tau_cloud_sw"].reshape(nlev, ncol, nband)
            ssa_cloud_flat = state["ssa_cloud"].reshape(nlev, ncol, nband)
            g_cloud_flat = state["g_cloud"].reshape(nlev, ncol, nband)
            tau_c = tau_cloud_flat.transpose(2, 0, 1)[:, np.newaxis, :, :]
            ssa_c = ssa_cloud_flat.transpose(2, 0, 1)[:, np.newaxis, :, :]
            g_c = g_cloud_flat.transpose(2, 0, 1)[:, np.newaxis, :, :]

            kernel_diag = {}
            A_B = np.zeros(ncol)
            max_iter = 2 if self._bond_albedo_feedback else 1
            for _ in range(max_iter):
                tau, ssa, asym = self._parmentier_sw_optics(
                    T_flat, p_flat, p_int_flat, T_irr_flat, T_int_flat, g_const,
                    A_B=A_B,
                )
                tau_total = tau + tau_c
                scat_gas = tau * ssa
                scat_cloud = tau_c * ssa_c
                scat_total = scat_gas + scat_cloud
                ssa_total = np.divide(
                    scat_total, tau_total,
                    out=np.zeros_like(tau_total), where=tau_total > 0,
                )
                g_total = np.divide(
                    (scat_gas * asym + scat_cloud * g_c),
                    scat_total,
                    out=np.zeros_like(scat_total), where=scat_total > 0,
                )
                tau = tau_total
                ssa = ssa_total
                asym = g_total
                result = sw_two_stream(
                    tau, ssa, asym, zenith_flat, albedo_flat, solar_flux, weights,
                    diagnostics_level=self._diagnostics_level,
                )
                if self._diagnostics_level > 0:
                    up_band, down_band, up_broad, down_broad, kernel_diag = result
                else:
                    up_band, down_band, up_broad, down_broad = result
                A_B = bond_albedo_from_fluxes(up_broad[-1, :], down_broad[-1, :])

        elif self._optics_mode == "correlated_k":
            ngas = len(self._gas_names)
            gas_amounts = np.zeros((ngas, nlev, ncol))
            h2o_vmr = None
            co2_vmr = None
            if self._fully_premixed:
                # k is m²/kg-of-air (all gases baked in); gas_amount = air column.
                one = np.ones((nlev, ncol))
                gas_amounts[0, :, :] = compute_column_amount(one, p_int_flat, g_const)
            elif self._premixed_bg:
                # See LW component for the full rationale: k is m^2/kg-of-AIR,
                # H2O VMR is the live axis, other gases are baked in.
                q_h2o = state["h2o"].reshape(nlev, -1)
                one = np.ones_like(q_h2o)
                gas_amounts[0, :, :] = compute_column_amount(
                    one, p_int_flat, g_const
                )
                M_ratio = molar_mass_ratio("h2o")
                h2o_vmr = q_h2o / np.maximum(
                    q_h2o + (1.0 - q_h2o) * M_ratio, 1e-30
                )
                if self._has_co2_axis:
                    co2_vmr = state["co2"].reshape(nlev, -1)
            else:
                for ig, gas in enumerate(self._gas_names):
                    q_gas_flat = state[gas].reshape(nlev, -1)
                    if gas != "h2o":
                        q_gas_flat = q_gas_flat * molar_mass_ratio(gas)
                    gas_amounts[ig, :, :] = compute_column_amount(
                        q_gas_flat, p_int_flat, g_const
                    )

            from ..optics.correlated_k import compute_ck_optical_depth

            result = compute_ck_optical_depth(
                self._table, T_flat, p_flat, gas_amounts, h2o_vmr=h2o_vmr,
                co2_vmr=co2_vmr,
            )
            if isinstance(result, tuple):
                tau_abs, weights = result
            else:
                tau_abs = result
                weights = self._table["gpoint_weights"]

            if self._minor_gases:
                from ..optics.correlated_k import k_log_tp
                from ..optics.minor_gases import minor_gas_tau

                vmr = np.stack([state[f"minor_{gas}"].reshape(nlev, -1)
                                for gas in self._minor_gases])
                tau_abs = minor_gas_tau(np, self._minor_np, tau_abs, T_flat,
                                        np.log(np.maximum(p_flat, 1.0)), vmr,
                                        gas_amounts[0], k_log_tp(self._table))

            nband = tau_abs.shape[0]
            ngpt = tau_abs.shape[1]

            ssa = np.zeros((nband, ngpt, nlev, ncol))
            asym = np.zeros((nband, ngpt, nlev, ncol))
            tau = tau_abs.copy()

            if self._rayleigh is not None:
                for b in range(nband):
                    for k in range(nlev):
                        dp = abs(p_int_flat[k + 1, :] - p_int_flat[k, :])
                        tau_ray = self._rayleigh[b] * dp / g_const
                        for gp in range(ngpt):
                            tau_total = tau_abs[b, gp, k, :] + tau_ray
                            ssa[b, gp, k, :] = np.where(
                                tau_total > 0,
                                tau_ray / tau_total,
                                0.0,
                            )
                            tau[b, gp, k, :] = tau_total

            earth_sun_factor = float(state["earth_sun_factor"].reshape(-1)[0])
            if ngpt == self._solar_source.shape[1]:
                solar_flux = self._solar_source * earth_sun_factor
            else:
                # TODO: ESFT expands g-points as the outer product across gases.
                # The solar source should be replicated per original g-point index,
                # not cycled with %. Replace with a proper mapping once ESFT solar
                # distribution is specified.
                ngpt_orig = self._solar_source.shape[1]
                solar_flux = np.zeros((nband, ngpt))
                for b in range(nband):
                    for idx in range(ngpt):
                        g_idx = idx % ngpt_orig
                        solar_flux[b, idx] = (
                            self._solar_source[b, g_idx] * earth_sun_factor
                        )

            # Combine gas and cloud optical properties
            tau_cloud_flat = state["tau_cloud_sw"].reshape(nlev, ncol, nband)
            ssa_cloud_flat = state["ssa_cloud"].reshape(nlev, ncol, nband)
            g_cloud_flat = state["g_cloud"].reshape(nlev, ncol, nband)
            tau_c = tau_cloud_flat.transpose(2, 0, 1)[:, np.newaxis, :, :]
            ssa_c = ssa_cloud_flat.transpose(2, 0, 1)[:, np.newaxis, :, :]
            g_c = g_cloud_flat.transpose(2, 0, 1)[:, np.newaxis, :, :]
            tau_total = tau + tau_c
            scat_gas = tau * ssa
            scat_cloud = tau_c * ssa_c
            scat_total = scat_gas + scat_cloud
            ssa_total = np.divide(
                scat_total, tau_total, out=np.zeros_like(tau_total), where=tau_total > 0
            )
            g_total = np.divide(
                (scat_gas * asym + scat_cloud * g_c),
                scat_total,
                out=np.zeros_like(scat_total),
                where=scat_total > 0,
            )
            tau = tau_total
            ssa = ssa_total
            asym = g_total

            kernel_diag = {}
            result = sw_two_stream(
                tau, ssa, asym, zenith_flat, albedo_flat, solar_flux, weights,
                diagnostics_level=self._diagnostics_level,
            )
            if self._diagnostics_level > 0:
                up_band, down_band, up_broad, down_broad, kernel_diag = result
            else:
                up_band, down_band, up_broad, down_broad = result
        else:
            raise NotImplementedError

        net_flux = up_broad - down_broad
        heating_rate = compute_heating_rate(net_flux, p_int_flat, g_const, cpd)

        # Per-band optical depth: sum over g-points (weighted)
        tau_band = np.zeros((nband, nlev, ncol))
        for b in range(nband):
            for g_pt in range(ngpt):
                tau_band[b] += weights[b, g_pt] * tau[b, g_pt]
        tau_band_out = np.moveaxis(tau_band, 0, -1).reshape(orig_shape_T + (nband,))

        # Per-band heating rate from per-band net flux divergence
        hr_band = np.zeros((nband, nlev, ncol))
        for b in range(nband):
            net_band = up_band[b] - down_band[b]
            hr_band[b] = compute_heating_rate(net_band, p_int_flat, g_const, cpd) * 86400.0
        hr_band_out = np.moveaxis(hr_band, 0, -1).reshape(orig_shape_T + (nband,))

        tendency = heating_rate.reshape(orig_shape_T)
        up_broad_out = up_broad.reshape(orig_shape_pint)
        down_broad_out = down_broad.reshape(orig_shape_pint)
        heating_kday = heating_rate.reshape(orig_shape_T) * 86400.0

        up_band_out = np.moveaxis(up_band, 0, -1).reshape(orig_shape_pint + (nband,))
        down_band_out = np.moveaxis(down_band, 0, -1).reshape(
            orig_shape_pint + (nband,)
        )

        diagnostics = {
            "upwelling_shortwave_flux_in_air": up_broad_out,
            "downwelling_shortwave_flux_in_air": down_broad_out,
            "upwelling_shortwave_flux_in_air_per_band": up_band_out,
            "downwelling_shortwave_flux_in_air_per_band": down_band_out,
            "air_temperature_tendency_from_shortwave": heating_kday,
            "shortwave_optical_depth_per_band": tau_band_out,
            "air_temperature_tendency_from_shortwave_per_band": hr_band_out,
        }
        if self._diagnostics_level > 0:
            # Reshape kernel diagnostics to sympl-compatible shapes.
            # Kernel arrays are (nband, ngpt, nlev, ncol) or (nband, ngpt, nlev+1, ncol).
            # Compute g-point weighted average to get (nband, nlev[+1], ncol),
            # then move band axis to last position for sympl convention.
            w_sum = weights.sum(axis=1)  # (nband,)

            def _avg_layer(arr):
                # arr: (nband, ngpt, nlev, ncol) → (nband, nlev, ncol) → sympl shape
                avg = np.einsum("bgnc,bg->bnc", arr, weights) / w_sum[:, None, None]
                return np.moveaxis(avg, 0, -1).reshape(orig_shape_T + (nband,))

            def _sum_iface(arr):
                # arr: (nband, ngpt, nlev+1, ncol) → sum over g → (nband, nlev+1, ncol)
                s = arr.sum(axis=1)
                return np.moveaxis(s, 0, -1).reshape(orig_shape_pint + (nband,))

            _LAYER_KEYS = {
                "Rdif": "sw_layer_diffuse_reflectance",
                "Tdif": "sw_layer_diffuse_transmittance",
                "Tnoscat": "sw_layer_direct_transmittance",
                "Rdir": "sw_layer_direct_reflectance",
                "Tdir": "sw_layer_direct_source_transmittance",
                "tau_delta": "sw_delta_scaled_optical_depth",
                "ssa_delta": "sw_delta_scaled_ssa",
                "g_delta": "sw_delta_scaled_asymmetry",
            }
            _IFACE_KEYS = {
                "direct_beam_flux": "sw_direct_beam_profile",
                "combined_albedo": "sw_combined_albedo",
            }
            for kkey, cname in _LAYER_KEYS.items():
                if kkey in kernel_diag:
                    diagnostics[cname] = _avg_layer(kernel_diag[kkey])
            for kkey, cname in _IFACE_KEYS.items():
                if kkey in kernel_diag:
                    diagnostics[cname] = _sum_iface(kernel_diag[kkey])
        return ({"T": tendency}, diagnostics)

    def _array_call_jax(self, state):
        import jax.numpy as jnp
        from .kernels_jax import _heating_rate_jax, cork_sw_jax

        g_const = get_constant("gravitational_acceleration", "m/s^2")
        cpd = get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/K")
        h2o_ratio = molar_mass_ratio("h2o")

        T = jnp.asarray(state["T"])
        orig_shape_T = T.shape
        p_int = jnp.asarray(state["p_int"])
        orig_shape_pint = p_int.shape
        nlev = T.shape[0]
        T_flat = T.reshape(nlev, -1)
        ncol = T_flat.shape[1]
        p_flat = jnp.asarray(state["p"]).reshape(nlev, -1)
        p_int_flat = p_int.reshape(nlev + 1, -1)
        zenith_flat = jnp.asarray(state["zenith"]).reshape(-1)
        albedo_flat = jnp.asarray(state["albedo"]).reshape(-1)
        earth_sun_factor = jnp.asarray(state["earth_sun_factor"]).reshape(-1)
        nband = self._num_bands

        h2o = (
            jnp.asarray(state["h2o"]).reshape(nlev, ncol)
            if self._jax_table.ndim >= 6
            else None
        )
        co2 = (
            jnp.asarray(state["co2"]).reshape(nlev, ncol)
            if self._has_co2_axis
            else None
        )
        tau_cloud = jnp.asarray(state["tau_cloud_sw"]).reshape(nlev, ncol, nband)
        ssa_cloud = jnp.asarray(state["ssa_cloud"]).reshape(nlev, ncol, nband)
        g_cloud = jnp.asarray(state["g_cloud"]).reshape(nlev, ncol, nband)

        minor_vmr = None
        if self._minor_gases:
            minor_vmr = jnp.stack([jnp.asarray(state[f"minor_{gas}"]).reshape(nlev, ncol)
                                   for gas in self._minor_gases])

        tendency, up_broad, down_broad, up_band, down_band, tau = cork_sw_jax(
            T_flat,
            p_flat,
            p_int_flat,
            h2o,
            zenith_flat,
            albedo_flat,
            earth_sun_factor,
            tau_cloud,
            ssa_cloud,
            g_cloud,
            self._jax_table,
            g_const,
            cpd,
            h2o_ratio,
            minor_vmr=minor_vmr,
            co2=co2,
        )

        weights = self._jax_table.gpoint_weights
        tau_band = jnp.einsum("bgnc,bg->bnc", tau, weights)
        hr_band = jnp.stack(
            [
                _heating_rate_jax(up_band[b] - down_band[b], p_int_flat, g_const, cpd)
                for b in range(nband)
            ],
            axis=0,
        ) * 86400.0

        def lay(a):
            return jnp.moveaxis(a, 0, -1).reshape(orig_shape_T + (nband,))

        def ifc(a):
            return jnp.moveaxis(a, 0, -1).reshape(orig_shape_pint + (nband,))

        tendency_out = tendency.reshape(orig_shape_T)
        diagnostics = {
            "upwelling_shortwave_flux_in_air": up_broad.reshape(orig_shape_pint),
            "downwelling_shortwave_flux_in_air": down_broad.reshape(orig_shape_pint),
            "upwelling_shortwave_flux_in_air_per_band": ifc(up_band),
            "downwelling_shortwave_flux_in_air_per_band": ifc(down_band),
            "air_temperature_tendency_from_shortwave": tendency_out * 86400.0,
            "shortwave_optical_depth_per_band": lay(tau_band),
            "air_temperature_tendency_from_shortwave_per_band": lay(hr_band),
        }
        return ({"T": tendency_out}, diagnostics)

    def _parmentier_sw_optics(self, T, p, p_int, T_irr, T_int, g, A_B=None):
        """Compute SW optical depths for Parmentier mode (3 visible bands)."""
        nlev, ncol = T.shape
        nband = 3
        ngpt = 1

        tau = np.zeros((nband, ngpt, nlev, ncol))
        ssa = np.zeros((nband, ngpt, nlev, ncol))  # pure absorption for v1
        asym = np.zeros((nband, ngpt, nlev, ncol))

        if A_B is None:
            A_B = np.zeros(ncol)

        for i in range(ncol):
            # Compute T_eff per column (same formula as LW, Lee et al. 2021 Eq. 20)
            mu_star = 0.25
            T_eff = (T_int[i] ** 4 + (1.0 - A_B[i]) * mu_star * T_irr[i] ** 4) ** 0.25
            T_eff = max(T_eff, 100.0)
            gv1, gv2, gv3, beta, gamma_P, R = lookup_ratio_coefficients(
                self._coefficients, T_eff
            )
            gamma_vs = [gv1, gv2, gv3]

            for k in range(nlev):
                kappa_R = compute_rosseland_mean_opacity(
                    T[k, i], p[k, i], self._freedman_coeffs
                )
                dp = abs(p_int[k + 1, i] - p_int[k, i])
                mass = dp / g

                for b in range(3):
                    kappa_v = gamma_vs[b] * kappa_R
                    tau[b, 0, k, i] = kappa_v * mass

        return tau, ssa, asym
