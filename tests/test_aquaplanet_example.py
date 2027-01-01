"""Tests for the three-planet aquaplanet suite (examples/aquaplanet)."""
from datetime import timedelta
from pathlib import Path
import re
import sys

import numpy as np
import pytest
import xarray as xr
from sympl import AdamsBashforth, get_constant

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import climt
from climt import SocratesShortwave, get_default_state, get_grid, reset_atmospheric_properties
from climt._core.atmospheric_properties import _snapshot_stack, active_composition


def _titan_socrates_files_present():
    """Titan's SOCRATES DSA files are not in climt's download manifest; they are
    read from $TITAN_SOCRATES_DIR, which exists only on machines that have them."""
    from examples.aquaplanet.planets import PLANETS, _resolve_spectral_files

    try:
        _resolve_spectral_files(PLANETS["titan"])
    except FileNotFoundError:
        return False
    return True


needs_titan_files = pytest.mark.skipif(
    not _titan_socrates_files_present(),
    reason="Titan SOCRATES spectral files not found (set TITAN_SOCRATES_DIR)",
)
SOCRATES_PLANETS = ["earth", pytest.param("titan", marks=needs_titan_files), "trappist1e"]


@pytest.fixture(autouse=True)
def _restore_atmospheric_properties():
    depth = len(_snapshot_stack)
    yield
    from examples.aquaplanet.planets import deactivate

    deactivate()
    while len(_snapshot_stack) > depth:
        reset_atmospheric_properties()


def _unwrap_name(comp):
    inner = (
        getattr(comp, "component", None)
        or getattr(comp, "_component", None)
        or getattr(comp, "_implicit", None)
        or comp
    )
    return f"{type(comp).__name__}/{type(inner).__name__}"


@needs_titan_files
def test_every_planet_has_the_same_components():
    from examples.aquaplanet.planets import PLANETS, activate, make_physics

    names = {p: [_unwrap_name(c) for c in make_physics(activate(p))] for p in PLANETS}
    assert names["earth"] == names["titan"] == names["trappist1e"]


@pytest.mark.parametrize("planet", SOCRATES_PLANETS)
@pytest.mark.parametrize("mode", ["column", "gcm"])
def test_global_mean_instellation_is_a_quarter_of_s(planet, mode):
    from examples.aquaplanet.planets import (
        activate,
        make_physics,
        make_state,
        make_surface,
        set_instellation,
    )

    p = activate(planet)
    physics = make_physics(p)
    surface = make_surface(p)
    grid = (
        get_grid(nx=1, ny=1, nz=25, p_surf_in_Pa=p.surface_pressure)
        if mode == "column"
        else get_grid(nx=80, ny=40, nz=25, p_surf_in_Pa=p.surface_pressure)
    )
    state = make_state(p, grid, physics, surface)
    set_instellation(state, p, mode)

    cos_z = np.maximum(np.cos(state["solar_zenith_angle"].values), 0.0)
    factor = float(state["flux_adjustment_for_earth_sun_distance"].values)
    flux = p.stellar_irradiance * factor * cos_z
    if mode == "column":
        mean_flux = float(flux.mean())
    else:
        lat_rad = np.radians(state["latitude"].values)
        weights = np.cos(lat_rad)
        mean_flux = float(np.sum(flux * weights) / np.sum(weights))
    assert mean_flux == pytest.approx(p.stellar_irradiance / 4.0, rel=1e-2)


def test_trappist_night_side_gets_no_shortwave_heating():
    from examples.aquaplanet.planets import (
        activate,
        make_physics,
        make_state,
        make_surface,
        set_instellation,
    )

    p = activate("trappist1e")
    physics = make_physics(p)
    surface = make_surface(p)
    grid = get_grid(nx=80, ny=40, nz=25, p_surf_in_Pa=p.surface_pressure)
    state = make_state(p, grid, physics, surface)
    set_instellation(state, p, "gcm")

    sw = physics[0].component
    assert isinstance(sw, SocratesShortwave)
    tendencies, diagnostics = sw(state)
    zenith = state["solar_zenith_angle"].values
    night = zenith > np.pi / 2.0
    assert np.any(night)
    assert np.any(~night)
    heating = tendencies["air_temperature"].values
    assert np.all(heating[:, night] == 0.0)
    assert np.all(heating >= 0.0)
    assert float(diagnostics["downwelling_shortwave_flux_in_air"].values[:, night].max()) == 0.0


def test_missing_titan_files_name_the_variable(monkeypatch, tmp_path):
    from examples.aquaplanet.planets import activate

    monkeypatch.setenv("TITAN_SOCRATES_DIR", str(tmp_path))
    with pytest.raises(FileNotFoundError, match="TITAN_SOCRATES_DIR"):
        activate("titan")


@pytest.mark.parametrize(
    "planet,name,value",
    [
        pytest.param("titan", "mole_fraction_of_hydrogen_in_air", 1e-3, marks=needs_titan_files),
        pytest.param("titan", "mole_fraction_of_nitrogen_in_air", 0.999, marks=needs_titan_files),
        ("trappist1e", "mole_fraction_of_carbon_dioxide_in_air", 400e-6),
        ("trappist1e", "mole_fraction_of_nitrogen_in_air", 0.9996),
        ("trappist1e", "mole_fraction_of_oxygen_in_air", 0.0),
        ("earth", "mole_fraction_of_carbon_dioxide_in_air", 330e-6),
    ],
)
def test_gases_come_from_the_profile(planet, name, value):
    from examples.aquaplanet.planets import (
        activate,
        make_physics,
        make_state,
        make_surface,
    )

    p = activate(planet)
    physics = make_physics(p)
    surface = make_surface(p)
    grid = get_grid(nx=1, ny=1, nz=25, p_surf_in_Pa=p.surface_pressure)
    state = make_state(p, grid, physics, surface)
    if name in state:
        assert np.all(state[name].values == value)
    else:
        # e.g. sp_lw_17_trappist1e / sp_sw_42_trappist1e have no O2 bands;
        # verify the active profile's composition supplies the value to a
        # component that does request that gas.
        assert active_composition()[name] == value
        o2_state = get_default_state([SocratesShortwave(spectral_file="sp_sw_ga9")], grid_state=grid)
        assert np.all(o2_state[name].values == value)


def test_no_example_code_sets_a_gas():
    """In planets.py and run.py, every assignment to a 'mole_fraction_of_' field
    must live inside radiative_methane."""
    aquaplanet_dir = REPO_ROOT / "examples" / "aquaplanet"
    files = [aquaplanet_dir / "planets.py"]
    run_py = aquaplanet_dir / "run.py"
    if run_py.exists():
        files.append(run_py)

    for path in files:
        assert path.exists(), f"Expected {path} to exist"
        lines = path.read_text().splitlines()
        current_def = None
        for lineno, line in enumerate(lines, start=1):
            m = re.match(r"^def\s+(\w+)\s*\(", line)
            if m:
                current_def = m.group(1)
            if "mole_fraction_of_" in line and "=" in line and not line.lstrip().startswith("#"):
                assert current_def == "radiative_methane", (
                    f"{path.name}:{lineno} assigns a gas outside radiative_methane: {line}"
                )


@needs_titan_files
def test_planet_constants_do_not_leak():
    from examples.aquaplanet.planets import activate

    activate("titan")
    activate("earth")
    assert get_constant("molar_mass_of_dry_air", "g/mol") == pytest.approx(28.97, rel=1e-3)
    assert get_constant("gas_constant_of_dry_air", "J/kg/K") == pytest.approx(287.0, rel=1e-3)


@pytest.mark.parametrize("planet", SOCRATES_PLANETS)
def test_one_column_step_is_finite(planet):
    from examples.aquaplanet.planets import (
        activate,
        make_physics,
        make_state,
        make_surface,
        radiative_methane,
    )

    p = activate(planet)
    physics = make_physics(p)
    surface = make_surface(p)
    grid = get_grid(nx=1, ny=1, nz=25, p_surf_in_Pa=p.surface_pressure)
    state = make_state(p, grid, physics, surface)
    state.update(surface.prime(state, recompute=True))

    stepper = AdamsBashforth(*physics)
    dt = timedelta(minutes=30)
    radiative_methane(state)
    diagnostics, new_state = stepper(state, dt)
    state.update(new_state)
    state.update(diagnostics)
    state["time"] += dt
    state.update(surface(state))

    for name, field in state.items():
        if name == "time":
            continue
        arr = np.asarray(field.values)
        if np.issubdtype(arr.dtype, np.floating):
            assert np.all(np.isfinite(arr)), f"{planet}: non-finite field {name}"


def test_time_step_must_divide_the_hour(tmp_path):
    from examples.aquaplanet.run import run

    with pytest.raises(ValueError, match="divide"):
        run("earth", "column", days=1, dt_minutes=7, out=str(tmp_path))


@pytest.mark.parametrize("planet", SOCRATES_PLANETS)
def test_column_day_writes_the_floor_heat_and_profiles(planet, tmp_path):
    from climt.io import open_run
    from examples.aquaplanet.run import GLOBAL_MEANS, run

    path = run(planet, "column", days=2, dt_minutes=30, out=str(tmp_path))
    assert path.endswith(f"{planet}_column")
    ds = open_run(path)[GLOBAL_MEANS]
    assert "ocean_freezing_floor_heat_flux" in ds
    assert ds["air_temperature"].dims == ("time", "mid_levels")
    assert np.isfinite(ds["air_temperature"]).all()
    assert np.isfinite(ds["ocean_freezing_floor_heat_flux"]).all()
    # Diagnostics must not be clobbered by copy_untouched_quantities in new_state.
    toa = ds["toa_net_downward_radiative_flux"]
    assert float(toa[0]) != float(toa[1])
    if planet == "titan":
        assert float(ds["ocean_freezing_floor_heat_flux"].max()) == 0.0


@pytest.mark.parametrize("backend", ["numba", "jax"])
def test_output_plan_store(backend, tmp_path):
    # The example writes one OutputPlan store per run: daily global and zonal
    # means of the profiles, and a checkpoint at the end. CORK, because the
    # JAX backend has no SOCRATES (and SOCRATES needs the Fortran extension).
    if backend == "jax":
        jax = pytest.importorskip("jax")
        jax.config.update("jax_enable_x64", True)
    from climt.io import open_run
    from examples.aquaplanet.run import PROFILE_FIELDS, main

    run_dir = main(["--planet", "earth", "--mode", "column", "--days", "2", "--dt", "30",
                    "--radiation", "cork", "--backend", backend, "--out", str(tmp_path)])
    suffix = "_cork_jax" if backend == "jax" else "_cork"
    assert Path(run_dir) == tmp_path / f"earth_column{suffix}"
    groups = open_run(run_dir)
    for name in ("time_mean_1d_global_mean", "time_mean_1d_zonal_mean"):
        ds = groups[name]
        assert ds.sizes["time"] == 2
        for field in PROFILE_FIELDS:
            assert "mid_levels" in ds[field].dims
            assert np.isfinite(ds[field]).all()
        assert ds["n_samples"].values.tolist() == [48, 48]
    assert "lat" in groups["time_mean_1d_zonal_mean"]["air_temperature"].dims
    assert "toa_net_downward_radiative_flux" in groups["time_mean_1d_global_mean"]
    checkpoints = sorted(p.name for p in (Path(run_dir) / "checkpoints").iterdir())
    assert checkpoints == ["ckpt-2000-01-03T00:00:00"]


def test_column_steppers_step_themselves():
    # TimeDifferencingWrapper turns an implicit step into (x_implicit - x) / dt.
    # Inside sympl's order-3 Adams-Bashforth those tendencies are extrapolated
    # and grow a 2-dt mode in the lowest levels (TRAPPIST-1e's column went to
    # q = -2 g/kg on day 32 at dt = 15 min). The column must step the bare
    # Steppers itself, in list order, and keep them out of Adams-Bashforth.
    from sympl import Stepper, TimeDifferencingWrapper
    from climt import HuangCondensation, StableBoundaryLayer
    from examples.aquaplanet.planets import activate, make_physics
    from examples.aquaplanet.run import make_column_stepper

    for radiation in ("socrates", "cork"):
        physics = make_physics(activate("trappist1e", radiation=radiation), radiation=radiation)
        stepper, steppers = make_column_stepper(physics)
        assert [type(s) for s in steppers] == [HuangCondensation, StableBoundaryLayer]
        assert all(isinstance(s, Stepper) for s in steppers)
        inside = stepper.prognostic.component_list
        assert not any(isinstance(c, TimeDifferencingWrapper) for c in inside)
        assert len(inside) + len(steppers) == len(physics)


@needs_titan_files
def test_checkpoints_keep_completed_days(tmp_path):
    from climt.io import open_run
    from examples.aquaplanet.run import GLOBAL_MEANS, LOOP_STATE, run

    path = Path(run("titan", "column", days=3, dt_minutes=60, out=str(tmp_path),
                    checkpoint_every=1))
    assert open_run(path)[GLOBAL_MEANS].sizes["time"] == 3
    # Checkpoints on days 1, 2 and 3; the plan keeps the newest two, each with
    # the sympl loop's state beside it, and leaves no temporary file.
    checkpoints = sorted((path / "checkpoints").iterdir())
    assert [d.name for d in checkpoints] == ["ckpt-2000-01-03T00:00:00", "ckpt-2000-01-04T00:00:00"]
    for d in checkpoints:
        assert sorted(f.name for f in d.iterdir()) == ["checkpoint.pkl", LOOP_STATE]


@needs_titan_files
def test_a_blow_up_keeps_the_days_before_it(tmp_path, monkeypatch):
    from climt.io import open_run
    import examples.aquaplanet.run as run_module

    calls = {"n": 0}
    real = run_module.radiative_methane

    def poison_on_day_two(state):
        calls["n"] += 1
        real(state)
        if calls["n"] > 24:  # dt = 60 min: day 2 starts at call 25
            state["air_temperature"].values[...] = np.nan

    monkeypatch.setattr(run_module, "radiative_methane", poison_on_day_two)
    # The NaN surfaces as the driver's FloatingPointError or, first, as
    # CoupledSurface refusing a non-finite flux; either way day 1 is kept.
    with pytest.raises((FloatingPointError, ValueError), match="finite"):
        run_module.run("titan", "column", days=3, dt_minutes=60, out=str(tmp_path),
                       checkpoint_every=0)
    groups = open_run(tmp_path / "titan_column")
    for name in (run_module.GLOBAL_MEANS, run_module.ZONAL_MEANS):
        assert groups[name].sizes["time"] == 1
        assert np.isfinite(groups[name]["air_temperature"]).all()


@pytest.mark.parametrize("backend", ["numba", "jax"])
def test_repeating_a_run_continues_it(backend, tmp_path):
    # A run given more days continues from its last checkpoint; repeating a
    # finished run changes nothing.
    if backend == "jax":
        jax = pytest.importorskip("jax")
        jax.config.update("jax_enable_x64", True)
    from climt.io import open_run
    from examples.aquaplanet.run import GLOBAL_MEANS, main

    args = ["--planet", "earth", "--mode", "column", "--dt", "30", "--radiation", "cork",
            "--backend", backend, "--days"]
    whole = main(args + ["2", "--out", str(tmp_path / "whole")])
    main(args + ["1", "--out", str(tmp_path / "split")])
    split = main(args + ["2", "--out", str(tmp_path / "split")])
    main(args + ["2", "--out", str(tmp_path / "split")])
    a, b = open_run(whole)[GLOBAL_MEANS], open_run(split)[GLOBAL_MEANS]
    np.testing.assert_array_equal(b["time_bnds"].values, a["time_bnds"].values)
    assert b["n_samples"].values.tolist() == [48, 48]
    for name in ("air_temperature", "surface_temperature", "toa_net_downward_radiative_flux"):
        if backend == "jax":
            # The JAX model restores itself from the plan's checkpoint, bit for bit.
            np.testing.assert_array_equal(b[name].values, a[name].values)
        else:
            # The sympl loop restarts Adams-Bashforth at first order: close, not equal.
            np.testing.assert_allclose(b[name].values, a[name].values, rtol=1e-4)


def test_figure_from_minimal_files(tmp_path):
    from datetime import datetime
    from climt._core.compile import ArraySpec
    from climt.io import RunStore
    from examples.aquaplanet.figure import figure
    from examples.aquaplanet.run import GLOBAL_MEANS, ZONAL_MEANS

    pressure = np.array([100000.0, 50000.0, 10000.0])
    lat = np.array([-60.0, -20.0, 20.0, 60.0])
    profiles = {
        "air_temperature": (np.array([280.0, 250.0, 210.0]), "degK"),
        "specific_humidity": (np.array([1e-2, 2e-3, 1e-5]), "kg/kg"),
        "eastward_wind": (np.zeros(3), "m/s"),
        "cloud_area_fraction_in_atmosphere_layer": (np.full(3, 0.2), "dimensionless"),
        "air_pressure": (pressure, "Pa"),
    }
    epoch = datetime(2000, 1, 1)
    days = [datetime(2000, 1, 2), datetime(2000, 1, 3)]

    for planet in ("earth", "titan", "trappist1e"):
        for mode in ("column", "gcm"):
            store = RunStore(tmp_path / f"{planet}_{mode}", ("minimal",), epoch, "datetime")
            floor = 0.0 if planet == "titan" else 5.0
            for start, end in zip([epoch] + days[:-1], days):
                arrays = {name: v for name, (v, _) in profiles.items()}
                specs = {name: ArraySpec(u, ("mid_levels",), (3,))
                         for name, (_, u) in profiles.items()}
                for name, value, units in (
                    ("surface_temperature", 285.0, "degK"),
                    ("ocean_freezing_floor_heat_flux", floor, "W m^-2"),
                    ("toa_net_downward_radiative_flux", 0.0, "W m^-2"),
                ):
                    arrays[name] = np.array(value)
                    specs[name] = ArraySpec(units, (), ())
                store.append_grids(GLOBAL_MEANS, end, (start, end), arrays, specs, {})
                zonal = {name: np.broadcast_to(v[:, None], (3, 4)).copy()
                         for name, (v, _) in profiles.items()}
                zonal["eastward_wind"] = np.broadcast_to(
                    np.array([-5.0, 10.0, 10.0, -5.0]), (3, 4)).copy()
                zonal["latitude"] = lat
                zspecs = {name: ArraySpec(u, ("mid_levels", "lat"), (3, 4))
                          for name, (_, u) in profiles.items()}
                zspecs["latitude"] = ArraySpec("degrees_north", ("lat",), (4,))
                store.append_grids(ZONAL_MEANS, end, (start, end), zonal, zspecs, {})
            store.commit()

    out_png = tmp_path / "f.png"
    figure(str(tmp_path), str(out_png))
    assert out_png.is_file()
    assert out_png.stat().st_size > 0


@pytest.mark.parametrize("planet", SOCRATES_PLANETS)
def test_cork_swaps_only_the_radiation(planet):
    from examples.aquaplanet.planets import activate, make_physics

    soc = [
        type(
            getattr(c, "component", None)
            or getattr(c, "_component", None)
            or getattr(c, "_implicit", None)
            or c
        ).__name__
        for c in make_physics(activate(planet))
    ]
    p = activate(planet, radiation="cork")
    cork = [
        type(
            getattr(c, "component", None)
            or getattr(c, "_component", None)
            or getattr(c, "_implicit", None)
            or c
        ).__name__
        for c in make_physics(p, radiation="cork")
    ]
    assert cork[:2] == ["CorkShortwaveRadiation", "CorkLongwaveRadiation"]
    assert cork[2:] == soc[2:]


def test_unknown_radiation_is_refused():
    from examples.aquaplanet.planets import activate, make_physics

    with pytest.raises(ValueError, match="socrates"):
        make_physics(activate("earth"), radiation="rrtmg")


def test_cork_titan_needs_no_socrates_files(monkeypatch, tmp_path):
    from examples.aquaplanet.planets import activate

    monkeypatch.setenv("TITAN_SOCRATES_DIR", str(tmp_path))
    activate("titan", radiation="cork")


def test_cork_titan_radiation_ignores_methane():
    from examples.aquaplanet.planets import (
        activate,
        make_physics,
        make_state,
        make_surface,
    )

    p = activate("titan", radiation="cork")
    physics = make_physics(p, radiation="cork")
    surface = make_surface(p)
    grid = get_grid(nx=1, ny=1, nz=25, p_surf_in_Pa=p.surface_pressure)
    state = make_state(p, grid, physics, surface)

    sw = physics[0].component
    lw = physics[1].component

    if "mole_fraction_of_methane_in_air" not in state:
        ch4 = state["specific_humidity"].copy(deep=True)
        ch4.values[...] = 0.05
        ch4.attrs["units"] = "dimensionless"
        state["mole_fraction_of_methane_in_air"] = ch4

    t_sw_1, _ = sw(state)
    t_lw_1, _ = lw(state)

    state["mole_fraction_of_methane_in_air"].values[...] *= 2.0

    t_sw_2, _ = sw(state)
    t_lw_2, _ = lw(state)

    np.testing.assert_allclose(
        t_sw_2["air_temperature"].values,
        t_sw_1["air_temperature"].values,
        rtol=1e-12,
    )
    np.testing.assert_allclose(
        t_lw_2["air_temperature"].values,
        t_lw_1["air_temperature"].values,
        rtol=1e-12,
    )


def test_cork_trappist_night_side_gets_no_shortwave_heating():
    from examples.aquaplanet.planets import (
        activate,
        make_physics,
        make_state,
        make_surface,
        set_instellation,
    )

    p = activate("trappist1e", radiation="cork")
    physics = make_physics(p, radiation="cork")
    surface = make_surface(p)
    grid = get_grid(nx=80, ny=40, nz=25, p_surf_in_Pa=p.surface_pressure)
    state = make_state(p, grid, physics, surface)
    set_instellation(state, p, "gcm")

    sw = physics[0].component
    tendencies, diagnostics = sw(state)
    zenith = state["solar_zenith_angle"].values
    night = zenith > np.pi / 2.0
    assert np.any(night)
    assert np.any(~night)
    heating = tendencies["air_temperature"].values
    assert np.all(heating[:, night] == 0.0)
    assert np.all(heating >= 0.0)
    assert float(diagnostics["downwelling_shortwave_flux_in_air"].values[:, night].max()) == 0.0


@pytest.mark.parametrize("planet", ["earth", "titan", "trappist1e"])
def test_cork_column_day(planet, tmp_path):
    import json
    from climt.io import open_run
    from examples.aquaplanet.run import GLOBAL_MEANS, run

    path = run(planet, "column", days=1, dt_minutes=30, out=str(tmp_path), radiation="cork")
    assert path.endswith(f"{planet}_column_cork")
    attrs = json.loads((Path(path) / "attributes.json").read_text())
    assert attrs["radiation"] == "cork"
    assert "radiation_note" in attrs
    assert np.isfinite(open_run(path)[GLOBAL_MEANS]["air_temperature"]).all()


@needs_titan_files
def test_activate_restores_stellar_irradiance_and_preserves_outer_profile():
    from climt import load_atmospheric_properties
    from examples.aquaplanet.planets import activate, deactivate

    s0 = get_constant("stellar_irradiance", "W m^-2")
    p0 = get_constant("reference_air_pressure", "Pa")

    load_atmospheric_properties("mars")
    try:
        g_mars = get_constant("gravitational_acceleration", "m/s^2")
        p_mars = get_constant("reference_air_pressure", "Pa")
        activate("titan")
        assert get_constant("stellar_irradiance", "W m^-2") == pytest.approx(14.9)
        activate("trappist1e")
        assert get_constant("stellar_irradiance", "W m^-2") == pytest.approx(900.0)
        deactivate()
        # Outer Mars profile and pre-activate stellar_irradiance / reference_air_pressure restored.
        assert get_constant("gravitational_acceleration", "m/s^2") == pytest.approx(g_mars)
        assert get_constant("stellar_irradiance", "W m^-2") == pytest.approx(s0)
        assert get_constant("reference_air_pressure", "Pa") == pytest.approx(p_mars)
    finally:
        reset_atmospheric_properties()
    assert get_constant("reference_air_pressure", "Pa") == pytest.approx(p0)


@needs_titan_files
def test_planet_has_no_duplicate_slab_constants():
    from dataclasses import fields
    from examples.aquaplanet.planets import Planet, activate, make_surface

    names = {f.name for f in fields(Planet)}
    assert "slab_density" not in names
    assert "slab_heat_capacity" not in names

    surface = make_surface(activate("titan"))
    ocean = surface.surfaces[0].model
    assert ocean._params.sea_water_density == pytest.approx(451.0)
    assert ocean._params.sea_water_heat_capacity == pytest.approx(3469.0)


def test_jax_backend_requires_cork(tmp_path):
    from examples.aquaplanet.run import main

    with pytest.raises(ValueError, match="CORK"):
        main([
            "--planet", "earth",
            "--mode", "column",
            "--backend", "jax",
            "--radiation", "socrates",
            "--days", "1",
            "--dt", "30",
            "--out", str(tmp_path),
        ])


@pytest.mark.jax
@pytest.mark.parametrize("planet", ["earth", "titan", "trappist1e"])
def test_jax_column_day_matches_numba_cork(planet, tmp_path):
    pytest.importorskip("jax")
    import json
    from climt.io import open_run
    from examples.aquaplanet.run import GLOBAL_MEANS, run

    numba_path = run(
        planet, "column", days=1, dt_minutes=30, out=str(tmp_path),
        radiation="cork", backend="numba",
    )
    jax_path = run(
        planet, "column", days=1, dt_minutes=30, out=str(tmp_path),
        radiation="cork", backend="jax",
    )
    assert numba_path.endswith(f"{planet}_column_cork")
    assert jax_path.endswith(f"{planet}_column_cork_jax")

    attrs = json.loads((Path(jax_path) / "attributes.json").read_text())
    assert attrs["backend"] == "jax"
    assert attrs["radiation"] == "cork"
    ds_numba = open_run(numba_path)[GLOBAL_MEANS]
    ds_jax = open_run(jax_path)[GLOBAL_MEANS]
    assert ds_jax.sizes["time"] == 1
    for name, var in ds_jax.data_vars.items():
        if name != "time_bnds":
            assert np.all(np.isfinite(var.values)), f"{planet} JAX column non-finite: {name}"
    ts_numba = float(ds_numba["surface_temperature"].isel(time=-1))
    ts_jax = float(ds_jax["surface_temperature"].isel(time=-1))
    assert ts_jax == pytest.approx(ts_numba, rel=1e-5)


@pytest.mark.jax
@pytest.mark.parametrize("planet", ["earth", "titan", "trappist1e"])
def test_jax_gcm_day_writes_a_finite_store(planet, tmp_path):
    pytest.importorskip("jax")
    # build_gcm compiles gfs_dynamical_core's pure step (0.3.6 and later).
    pytest.importorskip("gfs_dynamical_core.jax.pure_step")
    import json
    from climt.io import open_run
    from examples.aquaplanet.run import GLOBAL_MEANS, ZONAL_MEANS, run

    jax_path = run(
        planet, "gcm", days=1, dt_minutes=30, out=str(tmp_path),
        radiation="cork", backend="jax",
    )
    assert jax_path.endswith(f"{planet}_gcm_cork_jax")
    attrs = json.loads((Path(jax_path) / "attributes.json").read_text())
    assert attrs["backend"] == "jax"
    assert attrs["radiation"] == "cork"
    groups = open_run(jax_path)
    assert groups[ZONAL_MEANS].sizes["lat"] == 40
    for group in (GLOBAL_MEANS, ZONAL_MEANS):
        ds = groups[group]
        assert ds.sizes["time"] == 1
        for name, var in ds.data_vars.items():
            if name != "time_bnds":
                assert np.all(np.isfinite(var.values)), f"{planet} JAX GCM non-finite: {name}"


# --------------------------------------------------------- choice of boundary layer

YSU_CHOICES = ("ysu-local", "ysu", "ysu-cloudy")


def _bare(component):
    for name in ("component", "_component", "_implicit"):
        inner = getattr(component, name, None)
        if inner is not None:
            return inner
    return component


@pytest.mark.parametrize("choice", YSU_CHOICES)
def test_boundary_layer_choice_changes_only_the_boundary_layer(choice):
    from climt import YSUBoundaryLayer
    from examples.aquaplanet.planets import activate, make_physics

    planet = activate("trappist1e")
    reference = make_physics(planet)
    physics = make_physics(planet, boundary_layer=choice)
    assert [_unwrap_name(c) for c in physics[:-1]] == [_unwrap_name(c) for c in reference[:-1]]
    assert type(physics[-1]) is type(reference[-1])

    # The same component as one built with the keywords spelled out: the three differ from
    # each other in the nonlocal terms and the cloud alone, and never return friction heat,
    # which StableBoundaryLayer does not either.
    found = _bare(physics[-1])
    expected = YSUBoundaryLayer(
        counter_gradient=choice != "ysu-local", entrainment=choice != "ysu-local",
        cloud_buoyancy=choice == "ysu-cloudy", friction_heating=False)
    assert type(found) is YSUBoundaryLayer
    switches = ("_counter_gradient", "_entrainment", "_cloud_buoyancy", "_friction_heating",
                "_surface_fluxes", "_params", "_louis")
    assert {n: getattr(found, n) for n in switches} == {n: getattr(expected, n) for n in switches}
    assert found.input_properties == expected.input_properties


def test_louis_is_the_default_boundary_layer():
    from climt import StableBoundaryLayer
    from examples.aquaplanet.planets import activate, make_physics

    planet = activate("trappist1e")
    default = make_physics(planet)
    named = make_physics(planet, boundary_layer="louis")
    assert [_unwrap_name(c) for c in default] == [_unwrap_name(c) for c in named] == [
        "UpdateFrequencyWrapper/SocratesShortwave",
        "UpdateFrequencyWrapper/SocratesLongwave",
        "TimeDifferencingWrapper/HuangCondensation",
        "EmanuelConvectionPython/EmanuelConvectionPython",
        "DiagnosticAsTendency/SimCloud",
        "TimeDifferencingWrapper/StableBoundaryLayer",
    ]
    assert type(_bare(default[-1])) is StableBoundaryLayer


def test_unknown_boundary_layer_is_refused():
    from examples.aquaplanet.planets import activate, make_physics

    with pytest.raises(ValueError, match="ysu-local"):
        make_physics(activate("trappist1e"), boundary_layer="mellor-yamada")


@pytest.mark.parametrize("planet,radiation", [
    ("trappist1e", "cork"), pytest.param("titan", "socrates", marks=needs_titan_files)])
def test_cloudy_boundary_layer_needs_radiation_that_sees_the_cloud(planet, radiation, tmp_path):
    # Clear-sky radiation does not cool a cloud's top, so the run would have the
    # buoyancy of condensation without the cooling that belongs to the same cloud.
    from examples.aquaplanet.planets import activate, make_physics
    from examples.aquaplanet.run import run

    p = activate(planet, radiation=radiation)
    with pytest.raises(ValueError, match="clear-sky"):
        make_physics(p, radiation=radiation, boundary_layer="ysu-cloudy")
    with pytest.raises(ValueError, match="clear-sky"):
        run(planet, "column", days=1, dt_minutes=30, out=str(tmp_path), radiation=radiation,
            boundary_layer="ysu-cloudy")
    assert not any(tmp_path.iterdir())


@pytest.mark.parametrize("choice", ("louis",) + YSU_CHOICES)
def test_column_day_with_each_boundary_layer(choice, tmp_path):
    import json
    from climt.io import open_run
    from examples.aquaplanet.run import GLOBAL_MEANS, main

    path = Path(main(["--planet", "trappist1e", "--mode", "column", "--days", "1", "--dt", "15",
                      "--boundary-layer", choice, "--out", str(tmp_path)]))
    assert path.name == ("trappist1e_column" if choice == "louis" else f"trappist1e_column_{choice}")
    assert json.loads((path / "attributes.json").read_text())["boundary_layer"] == choice
    ds = open_run(path)[GLOBAL_MEANS]
    for name in ("air_temperature", "specific_humidity", "surface_temperature"):
        assert np.isfinite(ds[name]).all()
    assert (ds["specific_humidity"] >= 0.0).all()


def _record_inputs(boundary_layer, monkeypatch, names):
    """The values of ``names`` that the boundary layer reads at each of its calls."""
    seen = []
    real = boundary_layer.array_call

    def spy(state, timestep):
        seen.append({name: np.array(state[name]) for name in names})
        return real(state, timestep)

    monkeypatch.setattr(boundary_layer, "array_call", spy)
    return seen


@pytest.mark.parametrize("mode", ["column", "gcm"])
def test_cloudy_boundary_layer_reads_the_present_cloud_and_heating(mode, monkeypatch):
    # UpdateFrequencyWrapper hands out the radiation of the last hour, and the heating
    # rates are diagnostics that must pass through the state to the boundary layer. In the column they are
    # this step's; GFS calls every component on the state of the start of the step,
    # which holds those of the step before.
    from examples.aquaplanet.planets import activate, make_physics, make_state, make_surface
    from examples.aquaplanet.run import make_column_stepper

    cloud = "cloud_area_fraction_in_atmosphere_layer"
    heating = {"air_temperature_tendency_from_shortwave": 0, "air_temperature_tendency_from_longwave": 1}
    planet = activate("trappist1e")
    physics = make_physics(planet, boundary_layer="ysu-cloudy")
    surface = make_surface(planet)
    dt = timedelta(minutes=15)
    if mode == "gcm":
        gfs = pytest.importorskip("gfs_dynamical_core")
        grid = get_grid(nx=32, ny=16, nz=25, p_surf_in_Pa=planet.surface_pressure)
        stepper, steppers = gfs.GFSDynamicalCore(physics, number_of_damped_levels=3), []
    else:
        grid = get_grid(nx=1, ny=1, nz=25, p_surf_in_Pa=planet.surface_pressure)
        stepper, steppers = make_column_stepper(physics)
    state = make_state(planet, grid, physics, surface, dycore=stepper if mode == "gcm" else None)
    state["specific_humidity"].values[...] *= 1.9     # from half saturated to cloudy
    state.update(surface.prime(state, recompute=True))
    seen = _record_inputs(_bare(physics[-1]), monkeypatch, (cloud, *heating))

    lag = 1 if mode == "gcm" else 0
    expected = []
    for _ in range(6):      # 90 minutes: the radiation is called twice
        diagnostics, new_state = stepper(state, dt)
        for index in heating.values():
            assert state["time"] - physics[index]._last_update_time < timedelta(hours=1)
        expected.append({cloud: diagnostics[cloud].values, **{
            name: physics[index]._cached_output[1][name].to_units("degK s^-1").values
            for name, index in heating.items()}})
        state.update(new_state)
        state.update(diagnostics)
        for component in steppers:
            diagnostics, new_state = component(state, dt)
            state.update(new_state)
            state.update(diagnostics)
        state["time"] += dt
        state.update(surface(state))
    assert len(seen) == 6
    for step in range(lag, 6):
        for name, value in expected[step - lag].items():
            np.testing.assert_allclose(seen[step][name].ravel(), value.ravel(), rtol=1e-12, err_msg=name)
            assert np.abs(value).max() > 0.0, name


def test_maps_are_written_on_request(tmp_path):
    # The day side cannot be told from the night side in global and zonal means.
    from climt.io import open_run
    from examples.aquaplanet.run import MAPS, main

    args = ["--planet", "earth", "--mode", "column", "--days", "2", "--dt", "30",
            "--radiation", "cork", "--out"]
    assert MAPS not in open_run(main(args + [str(tmp_path / "without")]))
    maps = open_run(main(args + [str(tmp_path / "with"), "--maps-every", "1"]))[MAPS]
    assert maps.sizes["time"] == 2
    for name in ("air_temperature", "specific_humidity", "surface_temperature", "longitude",
                 "surface_upward_latent_heat_flux", "toa_outgoing_longwave_flux"):
        assert np.isfinite(maps[name]).all()
        assert {"lat", "lon"} <= set(maps[name].dims)


def test_ysu_maps_hold_the_mean_and_the_largest_depth(tmp_path):
    # The mean over ten days hides a layer that is deep for an hour.
    from climt.io import open_run
    from examples.aquaplanet.run import MAPS, MAXIMA, main

    args = ["--planet", "earth", "--mode", "column", "--days", "2", "--dt", "30",
            "--radiation", "cork", "--maps-every", "1", "--out", str(tmp_path)]
    assert MAXIMA not in open_run(main(args))
    store = open_run(main(args + ["--boundary-layer", "ysu"]))
    mean, largest = store[MAPS], store[MAXIMA]
    assert mean.sizes["time"] == largest.sizes["time"] == 2
    h, deepest = mean["boundary_layer_height"], largest["boundary_layer_height"]
    assert (h > 0).all() and (deepest >= h).all() and (deepest > h).any()
    convective = largest["convective_boundary_layer_height"]
    assert (convective <= deepest).all() and (convective > 0).any()


def test_convective_depth_follows_the_flux_of_buoyancy():
    from examples.aquaplanet.planets import activate
    from examples.aquaplanet.run import _convective_depth

    activate("earth", radiation="cork")
    # Warm sea; a slightly cooler sea that evaporates, whose vapour is lighter than air; a cold sea.
    depth = _convective_depth().fn(
        np, boundary_layer_height=np.full((1, 3), 500.0), air_temperature=np.full((2, 1, 3), 290.0),
        surface_upward_sensible_heat_flux=np.array([[10.0, -3.0, -20.0]]),
        surface_upward_latent_heat_flux=np.array([[0.0, 100.0, 100.0]]))
    np.testing.assert_array_equal(depth, [[500.0, 500.0, 0.0]])


def test_convective_depth_has_the_latent_heat_of_the_condensible():
    # On Titan it differs by 5% from the registered constant, which is methane's at another temperature.
    from climt._components.ysu_boundary_layer.interface import read_constants
    from examples.aquaplanet.planets import activate
    from examples.aquaplanet.run import _convective_depth

    activate("titan", radiation="cork")
    constants = read_constants()
    assert constants.Lv > 1.04 * get_constant("latent_heat_of_condensation", "J/kg")
    # Just above and just below a buoyancy flux of zero.
    vapour = constants.eps_v * constants.Cp * 94.0 * 10.0 / constants.Lv
    depth = _convective_depth().fn(
        np, boundary_layer_height=np.full((1, 2), 500.0), air_temperature=np.full((2, 1, 2), 94.0),
        surface_upward_sensible_heat_flux=np.array([[-0.99 * vapour, -1.01 * vapour]]),
        surface_upward_latent_heat_flux=np.full((1, 2), 10.0))
    np.testing.assert_array_equal(depth, [[500.0, 0.0]])


def test_seed_changes_the_random_start_of_a_gcm(tmp_path):
    from examples.aquaplanet.planets import activate, make_physics, make_state, make_surface
    from examples.aquaplanet.run import run

    gfs = pytest.importorskip("gfs_dynamical_core")
    planet = activate("earth", radiation="cork")
    physics, surface = make_physics(planet, radiation="cork"), make_surface(planet)
    dycore = gfs.GFSDynamicalCore(physics, number_of_damped_levels=3)
    grid = get_grid(nx=32, ny=16, nz=10, p_surf_in_Pa=planet.surface_pressure)
    default, zero, one = (make_state(planet, grid, physics, surface, dycore=dycore, **kwargs)["eastward_wind"].values
                          for kwargs in ({}, dict(seed=0), dict(seed=1)))
    np.testing.assert_array_equal(default, zero)
    assert not np.allclose(zero, one)
    with pytest.raises(ValueError, match="gcm"):
        run("earth", "column", days=1, dt_minutes=30, out=str(tmp_path), radiation="cork", seed=1)


# ------------------------------------------------ 2 m fields and SPPT in the JAX GCM

@pytest.mark.jax
@pytest.mark.parametrize("boundary_layer", ["louis", "ysu"])
def test_jax_gcm_reports_2m_fields(boundary_layer):
    pytest.importorskip("jax")
    pytest.importorskip("gfs_dynamical_core.jax.pure_step")
    from examples.aquaplanet.planets import activate, make_physics, make_surface
    from examples.aquaplanet.run import _make_jax_model

    planet = activate("earth", radiation="cork")
    grid = get_grid(nx=31, ny=16, nz=10, p_surf_in_Pa=planet.surface_pressure)
    physics = make_physics(planet, radiation="cork", boundary_layer=boundary_layer)
    _, model = _make_jax_model("gcm", planet, grid, physics, make_surface(planet),
                               timedelta(minutes=30))
    drag_at_start = np.asarray(model.state["surface_drag_coefficient_for_heat_in_air"])
    model.run(3, outputs=["air_temperature"])
    before = {name: np.asarray(value) for name, value in model.state.items()}
    model.run(1, outputs=["air_temperature"])
    assert model.carry["stochastic"] is None
    # the drag it reads is what the boundary layer reports, not the default it starts from
    assert np.ptp(before["surface_drag_coefficient_for_heat_in_air"]) > 0 == np.ptp(drag_at_start)
    # a diagnostic component sees the state its step starts from
    for name, surface, lowest in (
            ("air_temperature_at_2m", "surface_temperature", "air_temperature"),
            ("specific_humidity_at_2m", "surface_specific_humidity", "specific_humidity")):
        at_2m, surface, lowest = (np.asarray(model.state[name]), before[surface],
                                  before[lowest][0])
        assert at_2m.shape == (16, 31) and np.all(np.isfinite(at_2m)), name
        margin = 1e-12 * np.abs(surface)
        assert np.all(at_2m >= np.minimum(surface, lowest) - margin), name
        assert np.all(at_2m <= np.maximum(surface, lowest) + margin), name
        assert np.any(at_2m != surface), name
    # In this light wind over a warmer sea the profile is mixed up to the lowest level, so
    # check the wiring too: the component's own values for that state and that drag.
    component = climt.SurfaceLayerDiagnostics(diagnostics=[])
    expected = component.array_call({
        name: before[name].reshape(before[name].shape[:-2] + (-1,))
        for name in component.input_properties})
    for name, values in expected.items():
        np.testing.assert_allclose(np.asarray(model.state[name]).ravel(), values, rtol=1e-12,
                                   err_msg=name)


def test_sppt_needs_the_jax_gcm(tmp_path):
    from examples.aquaplanet.run import main

    def command(mode, backend, *more):
        return ["--planet", "earth", "--mode", mode, "--backend", backend, "--radiation", "cork",
                "--days", "1", "--dt", "30", "--out", str(tmp_path), *more]

    for mode, backend in (("column", "jax"), ("gcm", "numba"), ("column", "numba")):
        with pytest.raises(ValueError, match="sppt.*gcm.*jax"):
            main(command(mode, backend, "--sppt", "0.5"))
    with pytest.raises(ValueError, match="standard_deviation"):
        main(command("gcm", "jax", "--sppt", "-0.5"))
    with pytest.raises(ValueError, match="sppt_seed"):
        main(command("gcm", "jax", "--sppt-seed", "3"))
    assert not list(tmp_path.iterdir())


@pytest.mark.jax
def test_sppt_run_has_its_own_directory(tmp_path):
    pytest.importorskip("jax")
    pytest.importorskip("gfs_dynamical_core.jax.pure_step")
    import json
    from climt.io import open_run
    from examples.aquaplanet.run import GLOBAL_MEANS, main

    path = main(["--planet", "earth", "--mode", "gcm", "--backend", "jax", "--radiation", "cork",
                 "--ny", "16", "--nz", "10", "--days", "1", "--dt", "30", "--out", str(tmp_path),
                 "--sppt", "0.5", "--sppt-seed", "3"])
    assert Path(path) == tmp_path / "earth_gcm_cork_sppt0.5_n3_jax"
    attrs = json.loads((Path(path) / "attributes.json").read_text())
    assert (attrs["sppt"], attrs["sppt_seed"]) == (0.5, 3)
    means = open_run(path)[GLOBAL_MEANS]
    assert np.all(np.isfinite(means["air_temperature"].values))


# ------------------------------------------------ random wind, and how fast clones part

SMALL_GCM = ["--planet", "earth", "--mode", "gcm", "--backend", "jax", "--radiation", "cork",
             "--ny", "16", "--nz", "10", "--days", "1", "--dt", "30"]


@pytest.mark.jax
def test_vorticity_noise_flag_reaches_the_model(tmp_path, monkeypatch):
    pytest.importorskip("jax")
    pytest.importorskip("gfs_dynamical_core.jax.pure_step")
    import json
    from examples.aquaplanet import run as driver

    given = []
    make = driver._make_jax_model

    def spy(*args, **kwargs):
        state, model = make(*args, **kwargs)
        given.append((args[-1], set(model.carry["stochastic"])))
        return state, model

    monkeypatch.setattr(driver, "_make_jax_model", spy)
    path = driver.main(SMALL_GCM + ["--out", str(tmp_path), "--sppt", "0.5", "--sppt-seed", "3",
                                    "--vorticity-noise", "2e-5", "--noise-seed", "4"])
    noises, carried = given[0]
    assert noises == (climt.SPPT(standard_deviation=0.5, seed=3),
                      climt.VorticityNoise(energy_input_rate=2e-5, seed=4))
    assert carried == {"sppt", "vorticity_noise"}
    assert Path(path) == tmp_path / "earth_gcm_cork_sppt0.5_n3_vort2e-05_n4_jax"
    attrs = json.loads((Path(path) / "attributes.json").read_text())
    assert (attrs["vorticity_noise"], attrs["noise_seed"], attrs["sppt"]) == (2e-5, 4, 0.5)


def test_vorticity_noise_needs_the_jax_gcm(tmp_path):
    from examples.aquaplanet.run import main

    column = ["column" if word == "gcm" else word for word in SMALL_GCM]
    with pytest.raises(ValueError, match="vorticity_noise.*gcm.*jax"):
        main(column + ["--out", str(tmp_path), "--vorticity-noise", "1e-5"])
    with pytest.raises(ValueError, match="energy_input_rate"):
        main(SMALL_GCM + ["--out", str(tmp_path), "--vorticity-noise=-1e-5"])
    with pytest.raises(ValueError, match="noise_seed"):
        main(SMALL_GCM + ["--out", str(tmp_path), "--noise-seed", "3"])
    assert not list(tmp_path.iterdir())


@pytest.fixture(scope="module")
def parent(tmp_path_factory):
    """The checkpoint of a day of the small GCM without noise."""
    pytest.importorskip("jax")
    pytest.importorskip("gfs_dynamical_core.jax.pure_step")
    from climt.io import latest_checkpoint
    from examples.aquaplanet.planets import deactivate
    from examples.aquaplanet.run import main

    try:
        path = main(SMALL_GCM + ["--out", str(tmp_path_factory.mktemp("parent"))])
    finally:
        deactivate()
    return latest_checkpoint(path) / "checkpoint.pkl"


@pytest.mark.jax
@pytest.mark.parametrize("method", ["sppt", "vorticity", "pressure"])
def test_members_start_equal_and_part(method, parent):
    import pickle
    from examples.aquaplanet.clone_spread import daily_plan, start_members, start_model

    model, state, carry = start_model(parent, method)
    with open(parent, "rb") as f:
        saved = pickle.load(f)["model"]
    states, carries = start_members(model, state, carry, method, [0, 1, 2])
    for name, value in saved["state"].items():
        for i in range(3):
            np.testing.assert_array_equal(states[name][i], value, err_msg=name)
    assert int(carries["step_index"]) == saved["step_index"] == 48

    # `pressure` changes the dynamics' surface pressure at the start, the noises nothing
    lnps = np.asarray(carries["spec_state"].log_surface_pressure)
    parent_lnps = np.asarray(carry["spec_state"].log_surface_pressure)
    if method == "pressure":
        from gfs_dynamical_core.jax.transforms import s2_inverse
        for i in range(3):
            added = np.asarray(s2_inverse(lnps[i] - parent_lnps, 16, "gl"))
            assert np.max(np.abs(added.imag)) < 1e-12 < np.max(np.abs(added.real))
            np.testing.assert_array_equal(lnps[i][:, 15], parent_lnps[:, 15])     # the zonal mean
        assert not np.allclose(lnps[0], lnps[1])
        assert carries["stochastic"] is None
    else:
        for i in range(3):
            np.testing.assert_array_equal(lnps[i], parent_lnps)

    f = model.ensemble_run_function(6, daily_plan(hours=3))
    states, carries, _ = f(states, model.params, carries)
    temperature = np.asarray(states["air_temperature"])
    assert np.all(np.isfinite(temperature))
    for i, j in ((0, 1), (0, 2), (1, 2)):
        assert np.max(np.abs(temperature[i] - temperature[j])) > 1e-4


@pytest.mark.jax
@pytest.mark.parametrize("method", ["sppt", "vorticity", "pressure"])
def test_amplitude_zero_continues_the_parent_bit_for_bit(method, parent, tmp_path):
    """From between two radiation steps, so that the parent's cached radiation is needed too."""
    import json
    import pickle
    import jax
    from examples.aquaplanet.clone_spread import start_members, start_model
    from examples.aquaplanet.planets import activate, make_physics, make_surface
    from examples.aquaplanet.run import _make_jax_model

    planet = activate("earth", radiation="cork")
    grid = get_grid(nx=31, ny=16, nz=10, p_surf_in_Pa=planet.surface_pressure)
    _, whole = _make_jax_model("gcm", planet, grid, make_physics(planet, radiation="cork"),
                               make_surface(planet), timedelta(minutes=30))
    with open(parent, "rb") as f:
        whole.restore(pickle.load(f)["model"])
    whole.run(3, outputs=["air_temperature"])
    checkpoint = tmp_path / "checkpoints" / "ckpt" / "checkpoint.pkl"
    checkpoint.parent.mkdir(parents=True)
    checkpoint.write_bytes(pickle.dumps({"model": whole.checkpoint()}))
    attributes = Path(parent).parents[2] / "attributes.json"
    (tmp_path / "attributes.json").write_text(json.dumps(json.loads(attributes.read_text())))

    model, state, carry = start_model(checkpoint, method, amplitude=0.0)
    assert (model.time, model.step_index) == (whole.time, whole.step_index)
    assert model.step_index == 51
    states, carries = start_members(model, state, carry, method, [2], amplitude=0.0)
    one = {name: value if name == "step_index" else jax.tree_util.tree_map(lambda x: x[0], value)
           for name, value in carries.items()}
    f = model.run_function(5, outputs=["air_temperature"])
    after, carry, _ = f({name: value[0] for name, value in states.items()}, model.params, one)
    whole.run(5, outputs=["air_temperature"])
    for name, value in whole.state.items():
        np.testing.assert_array_equal(after[name], value, err_msg=name)
    assert set(carry) == set(whole.carry)
    for name in set(carry) - {"stochastic"}:
        for a, b in zip(jax.tree_util.tree_leaves(carry[name]),
                        jax.tree_util.tree_leaves(whole.carry[name]), strict=True):
            np.testing.assert_array_equal(np.asarray(a), np.asarray(b), err_msg=name)


@pytest.mark.jax
@pytest.mark.parametrize("truncation, std", [(8, 5.2e-3), (24, 1.50e-2)])
def test_pressure_noise_has_the_size_of_plasims(truncation, std):
    """Uniform numbers in +-eps / (2 sqrt 2) on each real number of PlaSim's coefficients with
    m > 0: 5.2e-3 at a grid point at T8, 1.50e-2 at T24, for eps = 3e-3."""
    jax = pytest.importorskip("jax")
    pytest.importorskip("gfs_dynamical_core.jax.pure_step")
    jax.config.update("jax_enable_x64", True)
    from gfs_dynamical_core.jax.transforms import prebuild_kernels, s2_inverse
    from examples.aquaplanet.clone_spread import AMPLITUDES, _pressure_noise

    L = {8: 16, 24: 40}[truncation]
    prebuild_kernels(L, "gl")
    keys = jax.random.split(jax.random.PRNGKey(0), 1000)
    noise = jax.vmap(lambda key: _pressure_noise(key, AMPLITUDES["pressure"], L, truncation))(keys)
    n, m = np.meshgrid(np.arange(L), np.arange(-L + 1, L), indexing="ij")
    used = (m != 0) & (np.abs(m) <= n) & (n <= truncation)
    assert np.all(np.asarray(noise)[:, ~used] == 0.0)
    # PlaSim's P has the integral of P**2 over mu equal to 1; an orthonormal harmonic is
    # P exp(i m lambda) / sqrt(2 pi), so its coefficient is sqrt(2 pi) of PlaSim's
    plasim = np.asarray(noise)[:, used & (m > 0)] / np.sqrt(2 * np.pi)
    for part in (plasim.real, plasim.imag):
        assert np.std(part) == pytest.approx(3e-3 / np.sqrt(24), rel=0.02)
        assert np.max(np.abs(part)) == pytest.approx(3e-3 / np.sqrt(8), rel=0.01)
        each = np.std(part, axis=0) / (3e-3 / np.sqrt(24))      # of 1000 numbers: 1.4 %
        assert np.all(np.abs(each - 1) < 0.07)
    grid = np.asarray(jax.vmap(lambda one: s2_inverse(one, L, "gl"))(noise))
    assert np.max(np.abs(grid.imag)) < 1e-12
    weights = np.polynomial.legendre.leggauss(L)[1] / 2
    variance = np.sum(weights * np.mean(grid.real ** 2, axis=(0, 2)))
    assert np.sqrt(variance) == pytest.approx(std, rel=0.02)


@pytest.mark.jax
def test_batches_do_not_change_results(parent, tmp_path):
    """Nor does it matter that a run stopped and was started again."""
    from examples.aquaplanet.clone_spread import FIELDS, main, missing_members

    def command(out, members, batch, *more):
        return main(["--checkpoint", str(parent), "--method", "vorticity", "--days", "1",
                     "--members", str(members), "--batch", str(batch), "--out", str(out), *more])

    whole = command(tmp_path / "whole", 3, 3)
    command(tmp_path / "cut", 2, 2)
    kept = (tmp_path / "cut" / "member_001.nc").stat().st_mtime_ns
    cut = command(tmp_path / "cut", 3, 2)
    assert (tmp_path / "cut" / "member_001.nc").stat().st_mtime_ns == kept
    for i in range(3):
        with xr.open_dataset(Path(whole).parent / f"member_{i:03d}.nc") as a, \
                xr.open_dataset(Path(cut).parent / f"member_{i:03d}.nc") as b:
            for name in FIELDS:
                assert a[name].dims == ("day", "lat", "lon")
                np.testing.assert_allclose(a[name], b[name], rtol=1e-9, err_msg=name)
    with xr.open_dataset(whole) as a, xr.open_dataset(cut) as b:
        for name in FIELDS:
            np.testing.assert_allclose(a[f"{name}_spread"], b[f"{name}_spread"], rtol=1e-6)
            assert np.all(a[f"{name}_spread"].sel(time_mean="daily") > 0)
            assert np.all(np.isnan(a[f"{name}_spread"].sel(time_mean="7-day running")))
        height = a["geopotential_height_at_500hPa_spread"]
        assert height.units == "m" and float(height.max()) < 100.0
    # other settings do not go into the same directory
    with pytest.raises(ValueError, match="amplitude"):
        command(tmp_path / "cut", 3, 2, "--amplitude", "2e-5")
    assert missing_members(tmp_path / "cut", 4) == [3]


def test_height_at_500hpa_of_an_isothermal_atmosphere():
    from examples.aquaplanet.clone_spread import _height_at_500hpa

    interfaces = np.array([1.0e5, 8.0e4, 5.5e4, 3.0e4, 0.0])[:, None, None]
    height = _height_at_500hpa(287.0, 461.5, 9.8)(
        np, air_temperature=np.full((4, 1, 1), 280.0), specific_humidity=np.zeros((4, 1, 1)),
        air_pressure_on_interface_levels=interfaces)
    np.testing.assert_allclose(height, 287.0 * 280.0 / 9.8 * np.log(2.0), rtol=1e-12)
    # vapour makes the air lighter: 1 % of it is worth 0.61 % in temperature
    moist = _height_at_500hpa(287.0, 461.5, 9.8)(
        np, air_temperature=np.full((4, 1, 1), 280.0),
        specific_humidity=np.full((4, 1, 1), 0.01), air_pressure_on_interface_levels=interfaces)
    np.testing.assert_allclose(moist / height, 1 + 0.01 * (461.5 / 287.0 - 1), rtol=1e-12)


def test_spread_of_known_members():
    """Members that differ by a constant have that spread everywhere; members that differ from one
    cell to the next have it at the grid points and hardly in the boxes."""
    from examples.aquaplanet.clone_spread import boxes, spread

    lat = np.degrees(np.arcsin(np.polynomial.legendre.leggauss(40)[0]))
    lon = 360.0 * np.arange(79) / 79
    widths = {round((east - west) % 360.0, 6) for _, (west, east) in boxes(6.371e6)}
    assert len(boxes(6.371e6)) == 28 and widths == {round(360.0 / 28, 6)}

    offset = np.array([-1.0, 0.0, 1.0])[:, None, None, None]
    even = np.broadcast_to(offset, (3, 8, 40, 79))
    result = spread(even, lat, lon, 6.371e6)
    assert result.shape == (2, 2, 8)                  # time mean, average, day
    np.testing.assert_allclose(result[0], 1.0)
    assert np.all(np.isnan(result[1, :, :6]))
    np.testing.assert_allclose(result[1, :, 6:], 1.0)

    noise = np.random.default_rng(0).normal(size=(3, 8, 40, 79))
    points, in_boxes = spread(noise, lat, lon, 6.371e6)[0]
    assert np.all(in_boxes < 0.7 * points)
    # 7 days of independent noise average to 1 / sqrt(7) of it
    weekly = spread(noise, lat, lon, 6.371e6)[1, 0, 6:]
    np.testing.assert_allclose(weekly, points[6:] / np.sqrt(7), rtol=0.2)


def test_spread_is_of_the_right_days_and_latitudes():
    """The spread is (1 + day) (1 + latitude / 30 degrees): 2.5 at 45 N and 0.5 at 45 S, and over
    the 7 days up to day 7 and day 8 on average 4 and 5 times the first day's."""
    from examples.aquaplanet.clone_spread import spread

    lat = np.degrees(np.arcsin(np.polynomial.legendre.leggauss(40)[0]))
    lon = 360.0 * np.arange(79) / 79
    member = np.array([-1.0, 0.0, 1.0])[:, None, None, None]
    days = np.arange(1.0, 9.0)
    values = member * days[:, None, None] * (1 + lat / 30)[:, None] * np.ones(79)
    band = np.linspace(40.0, 50.0, 1001)
    area = np.cos(np.radians(band)) / np.sum(np.cos(np.radians(band)))
    at_points = np.sqrt(np.sum(area * (1 + band / 30) ** 2))
    in_boxes = np.sum(area * (1 + band / 30))
    for rows in (slice(None), slice(None, None, -1)):            # either order of latitudes
        result = spread(values[:, :, rows], lat[rows], lon, 6.371e6)
        for i, expected in enumerate((at_points, in_boxes)):
            np.testing.assert_allclose(result[0, i], expected * days, rtol=0.01)
            np.testing.assert_allclose(result[1, i, 6:], expected * np.array([4.0, 5.0]),
                                       rtol=0.01)
