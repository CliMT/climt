"""JAX version of ``surface_layer_fields``. Imported lazily by the component."""
import jax.numpy as jnp

from climt._core.jax_support import require_x64

from .kernels import _surface_layer_fields


def surface_layer_fields_jax(t1, q1, u1, v1, p1, ps, ts, qs, over_sea,
                             z0, min_wind, kappa, g, rd):
    require_x64(t1, q1, u1, v1, p1, ps, ts, qs)
    args = [jnp.asarray(a) for a in (t1, q1, u1, v1, p1, ps, ts, qs)]
    return _surface_layer_fields(jnp, *args, jnp.asarray(over_sea),
                                 z0, min_wind, kappa, g, rd)
