import numpy as np
import pytest

from climt._core.compile import ArraySpec
from climt.io.analysis import (Derived, Snapshot, TimeMax, TimeMean, TimeMin,
                               check_unique_names)
from climt.io.schedule import Every, Monthly


def _resolve(xp):
    if xp == "jnp":
        jax = pytest.importorskip("jax")
        jax.config.update("jax_enable_x64", True)
        import jax.numpy as jnp
        return jnp
    return xp


@pytest.mark.parametrize("xp", [np, pytest.param("jnp", marks=pytest.mark.jax)])
def test_time_mean_is_the_mean_of_its_samples(xp):
    xp = _resolve(xp)
    specs = {"air_temperature": ArraySpec("degK", ("mid_levels", "lat", "lon"), (3, 2, 4))}
    a = TimeMean(["air_temperature"], emit=Every(days=1))
    carry = a.init(specs, xp)
    samples = [np.random.default_rng(i).normal(280, 5, (3, 2, 4)) for i in range(5)]
    for s in samples:
        carry = a.update(carry, {"air_temperature": xp.asarray(s)}, xp)
    out, carry = a.emit(carry, {}, xp)
    np.testing.assert_allclose(np.asarray(out["air_temperature"]), np.mean(samples, 0), rtol=1e-14)
    assert int(out["n_samples"]) == 5
    out2, _ = a.emit(carry, {}, xp)
    assert int(out2["n_samples"]) == 0


def test_nan_aware_mean():
    specs = {"x": ArraySpec("K", ("lat",), (2,))}
    a = TimeMean(["x"], emit=Every(days=1))
    c = a.init(specs, np)
    for v in ([1.0, np.nan], [3.0, np.nan]):
        c = a.update(c, {"x": np.array(v)}, np)
    out, _ = a.emit(c, {}, np)
    assert out["x"][0] == 2.0 and np.isnan(out["x"][1])
    assert int(out["n_samples"]) == 2


def test_time_min_max_and_snapshot():
    specs = {"x": ArraySpec("K", ("lat",), (2,))}
    lo, hi = TimeMin(["x"], emit=Monthly()), TimeMax(["x"], emit=Monthly())
    snap = Snapshot(["x"], emit=Every(hours=6))
    cl, ch, cs = lo.init(specs, np), hi.init(specs, np), snap.init(specs, np)
    for v in (1.0, 5.0, -2.0):
        f = {"x": np.full(2, v)}
        cl, ch, cs = lo.update(cl, f, np), hi.update(ch, f, np), snap.update(cs, f, np)
    np.testing.assert_array_equal(lo.emit(cl, {}, np)[0]["x"], [-2.0, -2.0])
    np.testing.assert_array_equal(hi.emit(ch, {}, np)[0]["x"], [5.0, 5.0])
    out, _ = snap.emit(cs, {"x": np.full(2, -2.0)}, np)
    np.testing.assert_array_equal(out["x"], [-2.0, -2.0])
    assert lo.cell_methods() == "time: minimum" and hi.cell_methods() == "time: maximum"


def test_derived_field_is_computed_before_accumulation():
    toa = Derived("toa_net_downward_radiative_flux", "W m^-2", ("lat", "lon"),
                  ["a", "b"], lambda xp, a, b: a - b)
    specs = {"a": ArraySpec("W m^-2", ("lat", "lon"), (2, 3)),
             "b": ArraySpec("W m^-2", ("lat", "lon"), (2, 3))}
    m = TimeMean([toa], emit=Every(days=1))
    c = m.init(specs, np)
    for _ in range(4):
        c = m.update(c, {"a": np.full((2, 3), 3.0), "b": np.full((2, 3), 1.0)}, np)
    out, _ = m.emit(c, {}, np)
    np.testing.assert_array_equal(out["toa_net_downward_radiative_flux"], np.full((2, 3), 2.0))
    assert int(out["n_samples"]) == 4
    assert m.output_specs(specs)["toa_net_downward_radiative_flux"] == \
        ArraySpec("W m^-2", ("lat", "lon"), (2, 3))


def test_default_names_differ_and_collisions_raise():
    a = TimeMean(["air_temperature"], emit=Monthly())
    b = TimeMean(["air_temperature"], emit=Every(days=1))
    assert a.name == "time_mean_monthly" and b.name == "time_mean_1d"
    assert Snapshot(["x"], emit=Every(hours=6)).name == "snapshot_6h"
    check_unique_names([a, b])
    with pytest.raises(ValueError, match="time_mean_monthly"):
        check_unique_names([a, TimeMean(["eastward_wind"], emit=Monthly())])


def test_name_parts_and_signature():
    class L:
        label = "zonal_mean"
    z = TimeMean(["x"], emit=Monthly(), reduce=L())
    assert z.name == "time_mean_monthly_zonal_mean"
    assert z.signature() != TimeMean(["x"], emit=Monthly()).signature()
    assert z.signature() == TimeMean(["x"], emit=Monthly(), reduce=L()).signature()


def test_cell_methods():
    assert TimeMean(["x"], emit=Monthly()).cell_methods() == "time: mean"
