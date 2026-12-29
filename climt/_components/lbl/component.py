"""Clear-sky longwave radiation computed line by line, as a diagnostic."""
import numpy as np
from sympl import DiagnosticComponent, get_constant

from ..._core.util import get_interface_values

# climt's name for the amount of each gas. H2O is a specific humidity.
STATE_NAMES = {
    "CO2": "mole_fraction_of_carbon_dioxide_in_air",
    "O3": "mole_fraction_of_ozone_in_air",
    "CH4": "mole_fraction_of_methane_in_air",
    "N2O": "mole_fraction_of_nitrous_oxide_in_air",
    "O2": "mole_fraction_of_oxygen_in_air",
    "N2": "mole_fraction_of_nitrogen_in_air",
    "H2": "mole_fraction_of_hydrogen_in_air",
}
SPECTRUM = "longwave_wavenumber"
NATIVE_SPECTRUM = "longwave_wavenumber_native"
PER_CM1 = "W m^-2 cm"       # W m-2 per cm-1


def _whole(ratio):
    """``ratio`` as an integer, or None if it is not one or is below 1."""
    n = int(round(ratio))
    return n if n >= 1 and abs(ratio - n) <= 1e-6 * n else None


class LineByLineLongwaveRadiation(DiagnosticComponent):
    """
    Clear-sky longwave spectra, fluxes and heating rates, line by line.

    Hand it a state and it returns the upward and downward spectra at every
    level, the heating rates and the outgoing longwave radiation (OLR). It is
    meant for looking at spectra and for checking other schemes, not for
    stepping a model: heating rates are diagnostics. There is no scattering and
    no cloud. Needs ``pip install climt[lbl]``. The lines of each gas are
    fetched from HITRAN when the component is first built, and kept in
    ``~/.cache/climt/hitran``.

    Every diagnostic has a name of its own, so the component can run beside
    another longwave scheme on one state.

    Args:
        gases: HITRAN molecules that absorb. H2O is read from
            ``specific_humidity``, others from their mole fraction in air.
        cia: pairs with collision-induced absorption to add, "CO2-CO2" or
            "N2-N2".
        nu_min, nu_max: range of wavenumbers, cm-1. Fluxes are those of this
            range only: at 288 K a black body emits 0.1 W m-2 outside the default.
        resolution: spacing of the wavenumbers the absorption is computed at,
            cm-1.
        output_bin_width: width of the bins that the returned spectra are
            averaged over, cm-1: a whole number of ``resolution``.
        native_range: (low, high), cm-1: also return the fluxes in this range at
            ``resolution``.
        surface_emissivity: at every wavenumber. The rest is reflected.
        n_angles: directions per hemisphere.
        diffusivity: such as 1.66, to use one direction with this path length in
            place of ``n_angles``.
        isotopologues: (1,) for each gas's most abundant one, or "all". Use "all"
            to compare with CORK or RRTMG: it lowers the OLR of a mid-latitude
            summer column by 1.7 W m-2.
        source: "hitran", or the path of a HITRAN .par file with every gas.

    ``wavenumber`` holds the centres of the output bins and ``wavenumber_edges``
    their edges; ``native_wavenumber`` the points in ``native_range``, or None.

    A second call with the same pressures and temperatures is fast even if a
    gas other than water changed (``climt.lbl.ColumnOptics``). This holds for a
    state of one column; with several, each replaces the one before.

    The temperature on the interfaces is interpolated as for RRTMG: the lowest
    is the surface temperature.
    """

    def __init__(self, gases=("H2O", "CO2", "O3", "CH4", "N2O"), cia=(), nu_min=10.0,
                 nu_max=3000.0, resolution=0.01, output_bin_width=1.0, native_range=None,
                 surface_emissivity=1.0, n_angles=4, diffusivity=None, isotopologues=(1,),
                 source="hitran", **kwargs):
        self._gases = tuple(dict.fromkeys(g.upper() for g in gases))     # each once
        amounts = dict.fromkeys(
            [*self._gases, *(gas for pair in cia for gas in pair.split("-"))])
        unknown = [g for g in amounts if g != "H2O" and g not in STATE_NAMES]
        if unknown:
            raise ValueError(f"climt has no state quantity for {', '.join(unknown)}; "
                             f"known gases: H2O, {', '.join(STATE_NAMES)}")
        self._amounts = tuple(amounts)

        if not 0.0 <= nu_min < nu_max:
            raise ValueError(f"need 0 <= nu_min < nu_max, got {nu_min} and {nu_max}")
        self._per_bin = _whole(output_bin_width / resolution)
        n_bins = _whole((nu_max - nu_min) / output_bin_width)
        if self._per_bin is None or n_bins is None:
            raise ValueError(
                f"output_bin_width ({output_bin_width}) must be a whole number of resolution "
                f"({resolution}), and nu_max - nu_min ({nu_max - nu_min}) a whole number of "
                "output_bin_width")
        self._width = float(output_bin_width)
        self._resolution = self._width / self._per_bin
        nu = nu_min + self._resolution * (np.arange(n_bins * self._per_bin) + 0.5)
        self.wavenumber_edges = nu_min + self._width * np.arange(n_bins + 1)
        self.wavenumber = nu_min + self._width * (np.arange(n_bins) + 0.5)
        self._native = None
        if native_range is not None:
            low, high = native_range
            if not nu_min <= low < high <= nu_max:
                raise ValueError(f"native_range {tuple(native_range)} must be increasing and "
                                 f"inside nu_min-nu_max, {nu_min}-{nu_max}")
            self._native = slice(*np.searchsorted(nu, (low, high)))
            if self._native.start == self._native.stop:
                raise ValueError(f"native_range {tuple(native_range)} holds no point of the "
                                 f"grid, whose spacing is {resolution}")
        self.native_wavenumber = None if self._native is None else nu[self._native]

        self._solver = dict(emissivity=surface_emissivity, n_angles=n_angles,
                            diffusivity=diffusivity)
        from ... import lbl       # here, so that `import climt` does not need the extra
        self._optics = lbl.ColumnOptics(self._gases, nu, isotopologues=isotopologues,
                                        source=source, cia=cia)
        super().__init__(**kwargs)

    @property
    def input_properties(self):
        mid, interface = ["mid_levels", "*"], ["interface_levels", "*"]
        properties = {
            "air_pressure": {"dims": mid, "units": "Pa"},
            "air_pressure_on_interface_levels": {"dims": interface, "units": "Pa"},
            "air_temperature": {"dims": mid, "units": "degK"},
            "surface_temperature": {"dims": ["*"], "units": "degK"},
        }
        for gas in self._amounts:
            if gas == "H2O":
                properties["specific_humidity"] = {"dims": mid, "units": "kg/kg"}
            else:
                properties[STATE_NAMES[gas]] = {"dims": mid, "units": "mole/mole"}
        return properties

    @property
    def diagnostic_properties(self):
        mid, interface = ["mid_levels", "*"], ["interface_levels", "*"]
        properties = {
            "upwelling_longwave_spectral_flux_in_air": {
                "dims": interface + [SPECTRUM], "units": PER_CM1},
            "downwelling_longwave_spectral_flux_in_air": {
                "dims": interface + [SPECTRUM], "units": PER_CM1},
            "longwave_spectral_heating_rate": {
                "dims": mid + [SPECTRUM], "units": "degK day^-1 cm"},
            "upwelling_longwave_flux_in_air_lbl": {"dims": interface, "units": "W m^-2"},
            "downwelling_longwave_flux_in_air_lbl": {"dims": interface, "units": "W m^-2"},
            "longwave_heating_rate_lbl": {"dims": mid, "units": "degK day^-1"},
            "outgoing_longwave_radiation_lbl": {"dims": ["*"], "units": "W m^-2"},
            "outgoing_longwave_spectral_flux": {"dims": ["*", SPECTRUM], "units": PER_CM1},
            "toa_brightness_temperature_spectrum": {"dims": ["*", SPECTRUM], "units": "degK"},
        }
        if self._native is not None:
            for name in ("upwelling_longwave_spectral_flux_in_air_native",
                         "downwelling_longwave_spectral_flux_in_air_native"):
                properties[name] = {"dims": interface + [NATIVE_SPECTRUM], "units": PER_CM1}
        return properties

    def __call__(self, state):
        diagnostics = super().__call__(state)
        coordinates = {SPECTRUM: self.wavenumber, NATIVE_SPECTRUM: self.native_wavenumber}
        for name, value in diagnostics.items():
            for dim, nu in coordinates.items():
                if dim in getattr(value, "dims", ()) and hasattr(value, "assign_coords"):
                    diagnostics[name] = value.assign_coords({dim: (dim, nu, {"units": "cm^-1"})})
        return diagnostics

    def _mole_fractions(self, state, column, molar_mass_dry_air):
        from ... import lbl
        fractions = {}
        for gas in self._amounts:
            if gas == "H2O":
                q = state["specific_humidity"][:, column]
                vapour = q / lbl.molar_mass("H2O")
                fractions[gas] = vapour / (vapour + (1.0 - q) / molar_mass_dry_air)
            else:
                fractions[gas] = state[STATE_NAMES[gas]][:, column]
        return fractions

    def array_call(self, state):
        from ... import lbl
        g = get_constant("gravitational_acceleration", "m/s^2")
        cp = get_constant("heat_capacity_of_dry_air_at_constant_pressure", "J/kg/degK")
        molar_mass_dry_air = get_constant("molar_mass_of_dry_air", "kg/mol")
        p, T = state["air_pressure"], state["air_temperature"]
        p_interface = state["air_pressure_on_interface_levels"]
        T_surface = state["surface_temperature"]
        T_interface = get_interface_values(T, T_surface, p, p_interface)

        n_layers, n_columns = T.shape
        sizes = {"mid_levels": n_layers, "interface_levels": n_layers + 1, "*": n_columns,
                 SPECTRUM: self.wavenumber.size,
                 NATIVE_SPECTRUM: 0 if self._native is None else self.native_wavenumber.size}
        out = {name: np.empty([sizes[dim] for dim in properties["dims"]])
               for name, properties in self.diagnostic_properties.items()}
        for c in range(n_columns):
            tau = self._optics.optical_depth(
                p[:, c], T[:, c], p_interface[:-1, c] - p_interface[1:, c],
                self._mole_fractions(state, c, molar_mass_dry_air), g,
                molar_mass_dry_air=molar_mass_dry_air)
            fluxes = lbl.longwave_fluxes(self._optics.nu, tau, T_interface[:, c], T_surface[c],
                                         **self._solver)
            del tau
            net = 0.0
            for direction, sign, flux in zip(("upwelling", "downwelling"), (1.0, -1.0), fluxes):
                binned = flux.reshape(n_layers + 1, -1, self._per_bin).mean(axis=-1)
                net = net + sign * binned
                out[direction + "_longwave_spectral_flux_in_air"][:, c] = binned
                out[direction + "_longwave_flux_in_air_lbl"][:, c] = (
                    flux.sum(axis=-1) * self._resolution)
                if self._native is not None:
                    out[direction + "_longwave_spectral_flux_in_air_native"][:, c] = (
                        flux[:, self._native])
            out["longwave_spectral_heating_rate"][:, c] = lbl.heating_rate(
                net, p_interface[:, c], g, cp)
            out["longwave_heating_rate_lbl"][:, c] = lbl.heating_rate(
                out["upwelling_longwave_flux_in_air_lbl"][:, c]
                - out["downwelling_longwave_flux_in_air_lbl"][:, c], p_interface[:, c], g, cp)
        out["outgoing_longwave_radiation_lbl"][:] = out["upwelling_longwave_flux_in_air_lbl"][-1]
        olr = out["upwelling_longwave_spectral_flux_in_air"][-1]
        out["outgoing_longwave_spectral_flux"][:] = olr
        out["toa_brightness_temperature_spectrum"][:] = lbl.brightness_temperature(
            self.wavenumber, olr / np.pi)
        return out
