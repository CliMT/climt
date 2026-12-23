"""Raw-array surface coupler of the compiled builders (``SurfaceCoupler``).

``build`` validates a ``CoupledSurface([...])`` and compiles its models;
``core`` steps them. Neither imports JAX at module level.
"""

from .core import SurfaceCoupler

__all__ = ("SurfaceCoupler",)
