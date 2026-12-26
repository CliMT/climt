"""YSU's tuning numbers."""
from typing import NamedTuple


class YSUParams(NamedTuple):
    """What the scheme of Hong, Noh and Dudhia (2006) was tuned with.

    The defaults are the Fortran's (``ysuvdif.F90`` of ccpp-physics, lines
    59-71, and the literals 15.9, 0.15 and 5 further down), whose names follow
    each description.
    """

    #: Counter-gradient of heat, and the excess of a thermal over the air of the
    #: lowest layer, in units of (surface flux) / w_s (``afac`` and ``bfac``).
    counter_gradient_heat: float = 6.8
    #: The same for momentum. It also enters the Prandtl number.
    counter_gradient_momentum: float = 15.9
    #: K, the most a thermal can be warmer than the lowest layer (``gamcrt``).
    max_thermal_excess: float = 3.0
    #: kg/kg, the most a thermal can be moister than it (``gamcrq``).
    max_humidity_excess: float = 2.0e-3
    #: Buoyancy flux at the top over that at the surface, without shear.
    entrainment_ratio: float = 0.15
    #: Weight of u*^3 in the velocity scale of entrainment, w_m^3 = w*^3 + 5 u*^3.
    entrainment_shear: float = 5.0
    #: Weight of kappa w*^3 z/h in w_s^3 (``phifac``).
    velocity_coefficient: float = 8.0
    #: The surface layer's part of the boundary layer (``sfcfrac``).
    surface_layer_fraction: float = 0.1
    #: Bulk Ri at the top of a layer that is not convective (``brcr_sb``).
    stable_critical_richardson: float = 0.25
    #: m^2 s^-1, added to K of heat and water inside the layer, and their smallest
    #: K in the entrainment zone above it (``xkzminh``).
    min_diffusivity_heat: float = 0.01
    #: m^2 s^-1, the same for momentum (``xkzminm``).
    min_diffusivity_momentum: float = 0.1
    #: m^2 s^-1, the cap on K inside the layer and in the entrainment zone (``xkzmax``).
    max_diffusivity: float = 1000.0
