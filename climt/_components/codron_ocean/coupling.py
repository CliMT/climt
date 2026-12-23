"""Average atmospheric surface forcing over an ocean coupling interval."""
import numpy as np

_RADIATION = (
    ("downwelling_shortwave_flux_in_air", 1.0),
    ("upwelling_shortwave_flux_in_air", -1.0),
    ("downwelling_longwave_flux_in_air", 1.0),
    ("upwelling_longwave_flux_in_air", -1.0),
)
_TURBULENT = ("surface_upward_sensible_heat_flux", "surface_upward_latent_heat_flux")


def _field(state, name, units):
    """Return (values, dims) of a state field in ``units``, for any backend."""
    arr = state[name].to_units(units)
    return np.asarray(arr.values, dtype=float), tuple(arr.dims)


class SurfaceForcingAccumulator:
    """Running mean of the net downward surface heat flux and surface stress.

    F = SW_down - SW_up + LW_down - LW_up - SH - LH, with the radiative fluxes
    taken at interface index 0 (the surface). Stresses are averaged under their
    own names: the atmosphere's stress on the surface is the stress on the ocean.

    Works with any sympl backend (DataArray or UnytStateContainer).

    ``mean()`` returns a dict of plain NumPy arrays shaped like the state's
    horizontal fields (dimension order of ``surface_upward_sensible_heat_flux``):

    - ``surface_net_downward_heat_flux``: W m^-2, positive downward into
      the surface.
    - ``surface_downward_eastward_stress`` / ``surface_downward_northward_stress``:
      N m^-2, positive = stress on the ocean in the eastward / northward
      direction.
    """

    #: The radiative flux fields ``add`` reads (on interface levels).
    radiative_fields = tuple(name for name, _ in _RADIATION)
    #: ``mean()`` returns arrays in this field's dimension order.
    reference_field = _TURBULENT[0]
    #: Units of the arrays ``mean()`` returns.
    mean_units = {
        "surface_net_downward_heat_flux": "W m^-2",
        "surface_downward_eastward_stress": "N m^-2",
        "surface_downward_northward_stress": "N m^-2",
    }

    def __init__(self, stress_names=("surface_downward_eastward_stress",
                                     "surface_downward_northward_stress")):
        self._stress_names = tuple(stress_names)
        self.reset()

    def required_fields(self):
        """Names of every state field ``add`` reads."""
        return self.radiative_fields + _TURBULENT + self._stress_names

    def reset(self):
        self.count = 0
        self._flux = None
        self._taux = None
        self._tauy = None

    def add(self, state):
        ref_dims = list(_field(state, _TURBULENT[0], "W m^-2")[1])

        def horizontal(name, units, surface=False):
            values, dims = _field(state, name, units)
            dims = list(dims)
            if surface:
                axis = dims.index("interface_levels")
                values = np.take(values, 0, axis=axis)
                dims.pop(axis)
            return np.transpose(values, [dims.index(d) for d in ref_dims])

        flux = 0.0
        for name, sign in _RADIATION:
            flux = flux + sign * horizontal(name, "W m^-2", surface=True)
        for name in _TURBULENT:
            flux = flux - horizontal(name, "W m^-2")
        taux = np.array(horizontal(self._stress_names[0], "N m^-2"), dtype=float)
        tauy = np.array(horizontal(self._stress_names[1], "N m^-2"), dtype=float)
        if self.count == 0:
            self._flux, self._taux, self._tauy = np.array(flux), taux, tauy
        else:
            self._flux = self._flux + flux
            self._taux = self._taux + taux
            self._tauy = self._tauy + tauy
        self.count += 1

    def mean(self):
        if self.count == 0:
            raise ValueError("SurfaceForcingAccumulator.mean() called before add()")
        return {
            "surface_net_downward_heat_flux": self._flux / self.count,
            "surface_downward_eastward_stress": self._taux / self.count,
            "surface_downward_northward_stress": self._tauy / self.count,
        }
