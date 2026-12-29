"""CORK radiation against RRTMG on radiation states saved by an AMIP run.

::

    python scripts/experiments/cork_vs_rrtmg_amip_states.py \\
        /path/to/debug_data/ocean_ladder/huang_4yr/states

Two instants 12 h apart from each of January, April and July 2005 (samples 60
and 62 of each monthly file). Both schemes read the same saved RRTMG inputs
(water vapour, CO2, temperatures, pressures, surface temperature, albedo,
emissivity, zenith angle, cloud water paths, cloud fraction, particle sizes).

Cases, each with and without clouds:

- ``rrtmg``: RRTMG as the run used it (all gases); it must reproduce the run's
  saved TOA fluxes;
- ``rrtmg_no_o3_ch4_n2o``: the same with O3, CH4 and N2O set to zero;
- ``rrtmg_h2o_co2``: also without O2 and the halocarbons (only the gases CORK's
  Earth tables are meant to hold);
- ``cork``: CORK with the shipped Earth tables and ``CorkCloudOptics``;
- ``cork_thin``: the thin-average single-scattering albedo of droplets and ice,
  which the shipped cloud optics used until 23 Dec 2026, in place of the thick;

``rrtmg_bottom_t0`` (diagnostic) is ``rrtmg`` with the temperature of its
lowest longwave interface set to the lowest layer's, not the surface's: CORK
has one temperature per layer, so this isolates that difference.

RRTMG scales the sunlight by the Earth-Sun distance of the state's date; CORK
only by its input ``flux_adjustment_for_earth_sun_distance``, saved as 1. CORK
gets the factor RRTMG applied (its top downward flux over S0 cos(zenith)).

and each of these again ("overcast") with every cloudy layer's fraction set to 1
and its in-cloud water paths multiplied by the old fraction, which takes McICA
overlap and CORK's fraction scaling out of the comparison.

Fluxes at the top are the top model interface. ASR is net downward shortwave
there; surface net is net downward SW plus LW at the lowest interface; SW CRE is
ASR(cloudy) - ASR(clear); LW CRE is OLR(clear) - OLR(cloudy). Global means use
Gaussian area weights and the six samples equally.

Writes ``global_means.csv``, ``heating_rates.csv`` and figures to
``debug_data/cork_vs_rrtmg_amip/``.

The April shortwave split and the CO2-doubling numbers quoted with these results
were computed ad hoc; this script does not make them. RRTMG takes specific
humidity as a dry mixing ratio, so it sees up to about 2 % less water vapour
than the state holds.
"""
import argparse
import csv
import os
import sys
import time

import netCDF4
import numpy as np
from sympl import DataArray

import climt
from climt._core.util import get_interface_values

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tune_simcloud_offline as offline  # noqa: E402

OUTPUT = os.path.join(REPO, "debug_data", "cork_vs_rrtmg_amip")
MONTHS = ("2005-01", "2005-04", "2005-07")
SAMPLES = (60, 62)          # 6-hourly samples: 12 h apart
TROPOPAUSE = 100.0e2        # Pa; levels above (lower pressure) count as stratosphere

CF = "cloud_area_fraction_in_atmosphere_layer"
PATHS = ("mass_content_of_cloud_liquid_water_in_atmosphere_layer",
         "mass_content_of_cloud_ice_in_atmosphere_layer")
MISSING = ("ozone", "methane", "nitrous_oxide")
OTHER = ("oxygen", "cfc11", "cfc12", "cfc22")
FLUXES = ("downwelling_shortwave_flux_in_air", "upwelling_shortwave_flux_in_air",
          "downwelling_longwave_flux_in_air", "upwelling_longwave_flux_in_air")
CLEAR = "_assuming_clear_sky"
QUANTITIES = ("olr", "asr", "sfc_net", "sfc_sw_net", "sfc_lw_net", "toa_sw_down")


def read_sample(states_dir, month, index):
    path = os.path.join(states_dir, f"radiation_states_{month}.nc")
    with netCDF4.Dataset(path) as nc:
        nc.set_auto_mask(False)
        when = netCDF4.num2date(nc["time"][index], nc["time"].units,
                                only_use_cftime_datetimes=False, only_use_python_datetimes=True)
        inputs = offline._fields(nc["radiation_inputs"], index)
        inputs["time"] = when
        saved = {name: field.values for name, field in offline._fields(nc["run_toa_fluxes"], index).items()}
        number = int(nc["sample_index"][index])
    return number, when, inputs, saved


def replaced(state, **values):
    """A copy of `state` with the values of some DataArrays replaced."""
    new = dict(state)
    for name, value in values.items():
        new[name] = state[name].copy(data=value)
    return new


def without_clouds(state):
    return replaced(state, **{name: np.zeros_like(state[name].values) for name in (CF,) + PATHS})


def overcast(state):
    fraction = state[CF].values
    values = {name: state[name].values * fraction for name in PATHS}
    values[CF] = (fraction > 0).astype(fraction.dtype)
    return replaced(state, **values)


def without_gases(state, gases):
    names = [f"mole_fraction_of_{gas}_in_air" for gas in gases]
    if "cfc11" in gases:
        names.append("mole_fraction_of_carbon_tetrachloride_in_air")
    return replaced(state, **{name: np.zeros_like(state[name].values) for name in names})


class RRTMG:
    def __init__(self):
        with offline._solar_constant(offline.amip_runs.SOLAR_CONSTANT):
            self.components = offline.amip_runs.rrtmg_components()

    def __call__(self, state, number, seed_base=0):
        """{'cloudy': ..., 'clear': ...} of fluxes and heating rates (K/day)."""
        out = {"cloudy": {}, "clear": {}}
        for component, band in zip(self.components, ("shortwave", "longwave")):
            np.random.seed(seed_base + number)
            _, diagnostics = component(state)
            for sky, suffix in (("cloudy", ""), ("clear", CLEAR)):
                for direction in ("upwelling", "downwelling"):
                    name = f"{direction}_{band}_flux_in_air"
                    out[sky][name] = np.asarray(diagnostics[name + suffix].values)
                name = f"air_temperature_tendency_from_{band}"
                out[sky][name] = np.asarray(diagnostics[name + suffix].to_units("degK day^-1").values)
        return out


def earth_sun_factor(result, state):
    """The factor RRTMG applied to the solar constant at the state's date."""
    mu = np.cos(state["solar_zenith_angle"].values)
    ratio = (result["clear"]["downwelling_shortwave_flux_in_air"][-1][mu > 0.3]
             / (offline.amip_runs.SOLAR_CONSTANT * mu[mu > 0.3]))
    assert np.ptp(ratio) < 1e-3, np.ptp(ratio)
    return float(np.median(ratio))


def rrtmg_bottom_t0(state, number, seed_base):
    """RRTMG longwave with the lowest interface at the lowest layer's temperature."""
    longwave = climt.RRTMGLongwave(mcica=True, random_number_generator="kissvec",
                                   calculate_interface_temperature=False)
    temperature = state["air_temperature"].values
    # get_interface_values takes (level, column) arrays
    interfaces = get_interface_values(*(
        state[name].values.reshape(state[name].shape[:-2] + (-1,)) for name in
        ("air_temperature", "surface_temperature", "air_pressure", "air_pressure_on_interface_levels")
    )).reshape(state["air_pressure_on_interface_levels"].shape)
    interfaces[0] = temperature[0]
    inputs = dict(state)
    inputs["air_temperature_on_interface_levels"] = DataArray(
        interfaces, dims=state["air_pressure_on_interface_levels"].dims, attrs={"units": "degK"})
    np.random.seed(seed_base + number)
    _, diagnostics = longwave(inputs)
    return {sky: {name: np.asarray(diagnostics[name + suffix].values) for name in
                  ("upwelling_longwave_flux_in_air", "downwelling_longwave_flux_in_air",
                   "air_temperature_tendency_from_longwave")}
            for sky, suffix in (("cloudy", ""), ("clear", CLEAR))}


class CORK:
    def __init__(self, thin=False):
        self.shortwave = climt.CorkShortwaveRadiation(optics="correlated_k", table="earth_low_res_sw")
        self.longwave = climt.CorkLongwaveRadiation(optics="correlated_k", table="earth_low_res_lw")
        self.clouds = climt.CorkCloudOptics(table="earth_default_cloud_optics")
        if thin:
            path = os.path.join(os.path.dirname(climt.__file__), "_data", "cork", "cloud_optics",
                                "earth_default_cloud_optics.nc")
            with netCDF4.Dataset(path) as nc:
                nc.set_auto_mask(False)
                for phase in ("liquid", "ice"):
                    key = f"{phase}_shortwave_single_scattering_albedo"
                    albedo = np.array(nc[f"{key}_thin"][:])
                    assert albedo.shape == self.clouds._table[key].shape
                    self.clouds._table[key] = albedo

    def state(self, saved, factor):
        """CORK's inputs from the saved RRTMG inputs."""
        state = dict(saved)
        columns = state["surface_temperature"]
        nbands = self.longwave.num_longwave_bands
        assert np.all(saved["surface_longwave_emissivity"].values == 1.0)
        for name in ("direct_near_infrared", "diffuse_shortwave", "diffuse_near_infrared"):
            # CORK has one albedo; the run's four are equal
            assert np.array_equal(saved[f"surface_albedo_for_{name}"].values,
                                  saved["surface_albedo_for_direct_shortwave"].values)
        state["surface_longwave_emissivity"] = DataArray(
            np.ones((nbands,) + columns.shape), dims=("num_longwave_bands",) + columns.dims,
            attrs={"units": "dimensionless"})
        for name, edge in zip(("lower", "upper"), self.longwave.longwave_band_wavenumber_limits.T):
            state[f"longwave_band_{name}_wavenumber"] = DataArray(
                np.broadcast_to(np.asarray(edge, float)[:, None, None], (nbands,) + columns.shape).copy(),
                dims=("num_longwave_bands",) + columns.dims, attrs={"units": "cm^-1"})
        state["flux_adjustment_for_earth_sun_distance"] = columns.copy(
            data=np.full(columns.shape, factor))
        state["flux_adjustment_for_earth_sun_distance"].attrs["units"] = "dimensionless"
        return state

    def __call__(self, saved, factor):
        out = {}
        state = self.state(saved, factor)
        optics = self.clouds(state)
        for sky in ("cloudy", "clear"):
            inputs = dict(state)
            inputs.update(optics)
            if sky == "clear":
                for name in ("longwave_optical_thickness_due_to_cloud",
                             "shortwave_optical_thickness_due_to_cloud"):
                    inputs[name] = optics[name] * 0.0
            out[sky] = {}
            for component, band in ((self.shortwave, "shortwave"), (self.longwave, "longwave")):
                _, diagnostics = component(inputs)
                for name in (f"upwelling_{band}_flux_in_air", f"downwelling_{band}_flux_in_air",
                             f"air_temperature_tendency_from_{band}"):
                    out[sky][name] = np.asarray(diagnostics[name].values)
        return out


def fields(result):
    """The (lat, lon) flux quantities and (level, lat, lon) heating rates of one sky."""
    swd, swu, lwd, lwu = (result[name] for name in FLUXES)
    return {
        "olr": lwu[-1],
        "asr": swd[-1] - swu[-1],
        "sfc_sw_net": swd[0] - swu[0],
        "sfc_lw_net": lwd[0] - lwu[0],
        "sfc_net": swd[0] - swu[0] + lwd[0] - lwu[0],
        "toa_sw_down": swd[-1],
        "hr_sw": result["air_temperature_tendency_from_shortwave"],
        "hr_lw": result["air_temperature_tendency_from_longwave"],
    }


def check_no_cloud(schemes, state, number):
    """With no clouds, the clear and cloudy calls of each scheme must agree."""
    empty = without_clouds(state)
    reference = schemes["rrtmg"](empty, number)
    cork = schemes["cork"](empty, earth_sun_factor(reference, empty))
    for name, result in (("rrtmg", reference), ("cork", cork)):
        largest = max(np.abs(result["cloudy"][key] - result["clear"][key]).max() for key in result["cloudy"])
        print(f"no-cloud check, {name}: largest |cloudy - clear| = {largest:.2e}", flush=True)
        assert largest < 1e-6


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("states", help="the run's radiation_states directory")
    args = parser.parse_args()
    started = time.time()
    attributes = offline.run_attributes(args.states)
    assert float(attributes["solar_constant"]) == offline.amip_runs.SOLAR_CONSTANT
    geography = offline.saved_geography(args.states)
    latitude = geography["latitude"][:, 0]
    nodes, gauss = np.polynomial.legendre.leggauss(latitude.size)
    assert np.allclose(np.degrees(np.arcsin(nodes)), np.sort(latitude), atol=1e-6)
    weights = gauss / gauss.sum()

    rrtmg = RRTMG()
    schemes = {"rrtmg": rrtmg, "cork": CORK(), "cork_thin": CORK(thin=True)}
    zonal = {}       # (case, sky, quantity) -> list over samples of zonal means
    pressure = []
    for month in MONTHS:
        for index in SAMPLES:
            number, when, state, saved = read_sample(args.states, month, index)
            pressure.append((state["air_pressure"].values.mean(axis=2) @ weights))
            if not zonal:
                check_no_cloud(schemes, state, number)
            results = {}
            for suffix, inputs in (("", state), ("_overcast", overcast(state))):
                results["rrtmg" + suffix] = rrtmg(inputs, number, attributes["seed_base"])
                factor = earth_sun_factor(results["rrtmg" + suffix], inputs)
                results["rrtmg_no_o3_ch4_n2o" + suffix] = rrtmg(
                    without_gases(inputs, MISSING), number, attributes["seed_base"])
                results["rrtmg_h2o_co2" + suffix] = rrtmg(
                    without_gases(inputs, MISSING + OTHER), number, attributes["seed_base"])
                results["cork" + suffix] = schemes["cork"](inputs, factor)
                results["cork_thin" + suffix] = schemes["cork_thin"](inputs, factor)
            print(f"Earth-Sun factor passed to CORK: {factor:.5f}", flush=True)
            bottom = rrtmg_bottom_t0(state, number, attributes["seed_base"])
            results["rrtmg_bottom_t0"] = {sky: dict(results["rrtmg"][sky], **bottom[sky])
                                          for sky in bottom}

            off = {}
            for name, run_value in saved.items():
                base, sky = (name[:-len(CLEAR)], "clear") if name.endswith(CLEAR) else (name, "cloudy")
                off[name] = np.abs(results["rrtmg"][sky][base][-1] - run_value).max()
            print(f"{when:%Y-%m-%d %H:%M} (sample {number}): RRTMG minus the run's saved TOA fluxes, "
                  f"largest {max(off.values()):.2e} W m-2", flush=True)
            assert max(off.values()) < 1e-3, off

            for case, result in results.items():
                for sky in ("cloudy", "clear"):
                    for quantity, value in fields(result[sky]).items():
                        zonal.setdefault((case, sky, quantity), []).append(value.mean(axis=-1))
    print(f"radiation done after {time.time() - started:.0f} s", flush=True)

    zonal = {key: np.mean(values, axis=0) for key, values in zonal.items()}
    mean = {key: value @ weights for key, value in zonal.items()}
    pressure = np.mean(pressure, axis=0)
    cases = sorted({key[0] for key in zonal}, key=lambda c: (c.endswith("_overcast"), c))

    os.makedirs(OUTPUT, exist_ok=True)
    table = {}
    for case in cases:
        for sky in ("clear", "cloudy"):
            table[case, sky] = {q: float(mean[case, sky, q]) for q in QUANTITIES}
        cloudy, clear = table[case, "cloudy"], table[case, "clear"]
        table[case, "cre"] = {"olr": clear["olr"] - cloudy["olr"]}       # LW CRE at the top
        table[case, "cre"].update({q: cloudy[q] - clear[q] for q in QUANTITIES if q != "olr"})
    with open(os.path.join(OUTPUT, "global_means.csv"), "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(("case", "sky") + QUANTITIES)
        for (case, sky), row in table.items():
            writer.writerow((case, sky) + tuple(f"{row[q]:.4f}" for q in QUANTITIES))

    columns = ("olr", "asr", "sfc_net", "sfc_sw_net", "sfc_lw_net", "toa_sw_down")
    print("\nglobal means, W m-2 (sky 'cre': olr column is LW CRE, asr column is SW CRE)")
    print(f"{'case':30s}{'sky':8s}" + "".join(f"{c:>12s}" for c in columns))
    for (case, sky), row in table.items():
        print(f"{case:30s}{sky:8s}" + "".join(f"{row[c]:12.2f}" for c in columns))

    print("\nCORK minus RRTMG = missing gases (RRTMG without O3, CH4, N2O minus RRTMG) + the rest")
    for suffix in ("", "_overcast"):
        for cork in ("cork", "cork_thin"):
            for sky in ("clear", "cloudy", "cre"):
                for q in ("olr", "asr", "sfc_net", "sfc_sw_net", "sfc_lw_net"):
                    full = table["rrtmg" + suffix, sky][q]
                    gases = table["rrtmg_no_o3_ch4_n2o" + suffix, sky][q] - full
                    total = table[cork + suffix, sky][q] - full
                    other = (table["rrtmg_h2o_co2" + suffix, sky][q]
                             - table["rrtmg_no_o3_ch4_n2o" + suffix, sky][q])
                    print(f"{cork + suffix:22s}{sky:8s}{q:12s} total {total:8.2f}  gases {gases:8.2f}  "
                          f"rest {total - gases:8.2f}  (of which O2+CFCs {other:6.2f})")

    print(f"\nglobal-mean heating-rate differences, K/day (split at {TROPOPAUSE / 100:g} hPa)")
    troposphere = pressure > TROPOPAUSE
    pairs = [(a + s, b + s) for s in ("", "_overcast") for a, b in
             (("cork", "rrtmg"), ("rrtmg_no_o3_ch4_n2o", "rrtmg"), ("cork", "rrtmg_no_o3_ch4_n2o"),
              ("cork_thin", "rrtmg"))]
    pairs += [("rrtmg_bottom_t0", "rrtmg"), ("cork", "rrtmg_bottom_t0")]
    with open(os.path.join(OUTPUT, "heating_rates.csv"), "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(("pressure_hPa", "case", "sky", "shortwave", "longwave"))
        for case in cases:
            for sky in ("clear", "cloudy"):
                for k in range(pressure.size):
                    writer.writerow((f"{pressure[k] / 100:.2f}", case, sky,
                                     f"{mean[case, sky, 'hr_sw'][k]:.5f}", f"{mean[case, sky, 'hr_lw'][k]:.5f}"))
    for a, b in pairs:
        for sky in ("clear", "cloudy"):
            line = f"{a:30s}- {b:30s}{sky:7s}"
            for band in ("sw", "lw"):
                difference = mean[a, sky, "hr_" + band] - mean[b, sky, "hr_" + band]
                for region, levels in (("trop", troposphere), ("strat", ~troposphere)):
                    i = np.where(levels)[0][np.argmax(np.abs(difference[levels]))]
                    line += f"  {band} {region} {difference[i]:+6.2f} @{pressure[i] / 100:7.1f} hPa"
            print(line)

    print(f"lowest layer ({pressure[0] / 100:.0f} hPa) longwave heating, K/day, clear: " + ", ".join(
        f"{case} {mean[case, 'clear', 'hr_lw'][0]:.2f}" for case in ("rrtmg", "rrtmg_bottom_t0", "cork")))

    plot(mean, zonal, pressure, latitude)
    print(f"-> {OUTPUT} ({time.time() - started:.0f} s)")


def plot(mean, zonal, pressure, latitude):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(9, 9), sharey=True)
    for row, sky in zip(axes, ("clear", "cloudy")):
        for ax, band, title in zip(row, ("sw", "lw"), ("shortwave", "longwave")):
            for case, label, style in (("cork", "CORK - RRTMG", "-"),
                                       ("rrtmg_no_o3_ch4_n2o", "missing gases", "--"),
                                       ("cork_thin", "CORK thin average - RRTMG", ":")):
                ax.plot(mean[case, sky, "hr_" + band] - mean["rrtmg", sky, "hr_" + band],
                        pressure / 100, style, label=label)
            ax.axvline(0, color="0.7", lw=0.8)
            ax.set_title(f"{title}, {sky}")
            ax.set_xlabel("heating-rate difference (K/day)")
    axes[0, 0].set_yscale("log")
    axes[0, 0].invert_yaxis()
    axes[0, 0].set_ylabel("pressure (hPa)")
    axes[1, 0].set_ylabel("pressure (hPa)")
    axes[0, 0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(OUTPUT, "heating_rate_differences.png"), dpi=130)

    panels = (("olr", "OLR"), ("asr", "absorbed SW at the top"), ("sfc_net", "surface net (downward)"),
              ("sw_cre", "SW cloud effect"), ("lw_cre", "LW cloud effect"))

    def value(case, key):
        if key == "sw_cre":
            return zonal[case, "cloudy", "asr"] - zonal[case, "clear", "asr"]
        if key == "lw_cre":
            return zonal[case, "clear", "olr"] - zonal[case, "cloudy", "olr"]
        return zonal[case, "cloudy", key]

    fig, axes = plt.subplots(len(panels), 1, figsize=(8, 13), sharex=True)
    for ax, (key, title) in zip(axes, panels):
        for case, label, style in (("cork", "CORK - RRTMG", "-"),
                                   ("rrtmg_no_o3_ch4_n2o", "missing gases", "--"),
                                   ("cork_thin", "CORK thin average - RRTMG", ":")):
            ax.plot(latitude, value(case, key) - value("rrtmg", key), style, label=label)
        ax.axhline(0, color="0.7", lw=0.8)
        ax.set_title(title + (" (all sky)" if not key.endswith("cre") else ""))
        ax.set_ylabel("W m$^{-2}$")
    axes[0].legend(fontsize=8)
    axes[-1].set_xlabel("latitude")
    fig.tight_layout()
    fig.savefig(os.path.join(OUTPUT, "zonal_mean_differences.png"), dpi=130)


if __name__ == "__main__":
    main()
