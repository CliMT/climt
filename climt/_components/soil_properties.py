"""Bare-soil hydraulic, thermal, radiative, and roughness properties by soil type."""

import numpy as np
from sympl import DiagnosticComponent

from climt._core.jax_support import numpy_unless_declared

#: Bare-soil properties indexed by CF ``soil_type`` name, in SI units matching
#: :attr:`SoilProperties.diagnostic_properties`.
SOIL_TYPES = {
    "clay": {
        "soil_porosity": 0.6,
        "albedo_of_wet_soil": 0.12,
        "soil_water_retention_exponent": 10.0,
        "soil_hydraulic_conductivity_at_saturation": 1.0e-6,
        "soil_suction_at_saturation": 1961.33,
        "thermal_conductivity_of_soil": 2.0,
        "density_of_soil": 1000.0,
        "surface_roughness_length": 0.01,
    },
    "sand": {
        "soil_porosity": 0.33,
        "albedo_of_wet_soil": 0.20,
        "soil_water_retention_exponent": 4.0,
        "soil_hydraulic_conductivity_at_saturation": 1.0e-4,
        "soil_suction_at_saturation": 1961.33,
        "thermal_conductivity_of_soil": 2.0,
        "density_of_soil": 1000.0,
        "surface_roughness_length": 0.01,
    },
}


def _to_str_array(values):
    raw = np.asarray(values)
    if raw.dtype == object:
        return np.array(
            [
                v.decode("utf-8") if isinstance(v, (bytes, np.bytes_)) else str(v)
                for v in raw.flat
            ],
            dtype=str,
        ).reshape(raw.shape)
    return raw.astype(str)


class SoilProperties(DiagnosticComponent):
    """Derive bare-soil physical properties from the CF ``soil_type`` state field.

    Maps each grid cell's categorical ``soil_type`` (``"clay"`` or ``"sand"``)
    to its hydraulic, thermal, radiative, and roughness properties in
    :data:`SOIL_TYPES`. Raises :class:`ValueError` if any cell has an unknown
    ``soil_type``.

    ``soil_type`` is a NumPy string array whatever the state's backend, and so
    are the properties NumPy arrays: under JAX they are constants.
    """

    has_jax_kernel = True

    def __init_subclass__(cls, **kwargs):
        super().__init_subclass__(**kwargs)
        numpy_unless_declared(cls)

    input_properties = {
        "soil_type": {"dims": ["*"], "units": "dimensionless"},
    }

    diagnostic_properties = {
        "soil_porosity": {"dims": ["*"], "units": "dimensionless"},
        "albedo_of_wet_soil": {"dims": ["*"], "units": "dimensionless"},
        "soil_water_retention_exponent": {"dims": ["*"], "units": "dimensionless"},
        "soil_hydraulic_conductivity_at_saturation": {
            "dims": ["*"],
            "units": "m s^-1",
        },
        "soil_suction_at_saturation": {"dims": ["*"], "units": "Pa"},
        "thermal_conductivity_of_soil": {"dims": ["*"], "units": "W m^-1 K^-1"},
        "density_of_soil": {"dims": ["*"], "units": "kg m^-3"},
        "surface_roughness_length": {"dims": ["*"], "units": "m"},
    }

    def array_call(self, state):
        soil_type = _to_str_array(state["soil_type"])
        unique_types = np.unique(soil_type)
        unknown = [str(t) for t in unique_types if t not in SOIL_TYPES]
        if unknown:
            known = ", ".join(repr(k) for k in sorted(SOIL_TYPES))
            bad = ", ".join(repr(u) for u in unknown)
            raise ValueError(
                "Unknown soil_type {}; known soil types are {}".format(bad, known)
            )

        masks = {name: soil_type == name for name in SOIL_TYPES}
        diagnostics = {}
        for prop in self.diagnostic_properties:
            arr = np.empty(soil_type.shape, dtype=np.float64)
            for name, mask in masks.items():
                if np.any(mask):
                    arr[mask] = SOIL_TYPES[name][prop]
            diagnostics[prop] = arr
        return diagnostics
