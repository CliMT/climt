"""Build CORK's cloud optics table from SOCRATES's monochromatic scattering files.

    python scripts/cork_cloud_optics/build_table.py /path/to/socrates_2511 \
        [--longwave-table NAME_OR_PATH] [--shortwave-table NAME_OR_PATH] \
        [--solar-spectrum NAME] [--shortwave-average thin|thick] \
        [--name STEM] [--out DIR]

Reads ``data/cloud/scatter_{drop,ice}_{sw,lw}_type{5,8}``, divides the volume
coefficients by the condensate mass (volume fraction times density) and
averages them over the bands of the given CORK k tables (by default the
shipped ``earth_low_res_sw`` and ``earth_lw``). Writes
``<out>/<name>.{nc,npz}``; the defaults rebuild
``climt/_data/cork/cloud_optics/earth_default_cloud_optics.{nc,npz}``. A cloud optics
file is only usable with radiation whose k table has the same band edges.

Shortwave weight: a CORK stellar spectrum, by default ``stellar_spectra/sun.npz``.
The table for ``earth_lw`` with ``earth_sw`` was built with ``--shortwave-table earth_sw
--solar-spectrum sun_lean --shortwave-average thick --name earth_sw_cloud_optics``.
Longwave weight: the Planck function at ``PLANCK_TEMPERATURE``.

Two averages of the single-scattering albedo are built:

* thin: extinction weighted by the spectrum, single-scattering albedo by the
  extinction, asymmetry by the scattering;
* thick: the same, but the albedo from SOCRATES's thick averaging
  (``scatter_average_90.f90``), the mean reflectivity of a semi-infinite cloud.

``--shortwave-average`` (default thin) says which one the component reads; the
other is stored beside it, with its name as a suffix, for comparison. The thin
albedo makes a liquid cloud absorb far too much in a band as wide as
3250-7700 cm^-1 (``scripts/experiments/spectral/sw_cloud_average.py``).
"""

import os

import numpy as np

from sympl import get_constant

import climt  # noqa: F401  (registers the constants)
from climt._components.cork.optics.correlated_k import load_k_table
from climt._components.cork.optics.stellar import load_stellar_spectrum

SOURCE_FILES = {
    ("liquid", "shortwave"): "scatter_drop_sw_type5",
    ("liquid", "longwave"): "scatter_drop_lw_type5",
    ("ice", "shortwave"): "scatter_ice_sw_type8",
    ("ice", "longwave"): "scatter_ice_lw_type8",
}
# The densities SOCRATES itself uses.
DENSITY = {"liquid": 1000.0, "ice": 917.0}  # kg m^-3
DENSITY_SOURCE = (
    "rho_water = 1000 kg m^-3 from SOCRATES src/modules_core/rad_ccf.F90; "
    "rho_ice = 917 kg m^-3 from src/interface_core/socrates_set_cld_dim.F90")
PLANCK_TEMPERATURE = 250.0  # K
# Droplet effective radii kept (m): those present in both droplet files, within
# the range of validity of SOCRATES's GA9 fit.
DROPLET_RADII = 1e-6 * np.array(
    [1.5, 3, 6, 9, 12, 15, 18, 21, 24, 27, 30, 37.5, 50])
# Edges of the bins in effective dimension DE (m) into which the ice blocks
# (a mixture of size distributions with irregular DE) are averaged.
ICE_BIN_EDGES = 1e-6 * np.array(
    [7, 10, 14, 19, 25, 32, 42, 55, 75, 100, 140, 190, 240, 320])
POINTS_PER_BAND = 4000


def read_scattering_file(path):
    """Return the blocks of a SOCRATES monochromatic scattering file.

    Each block is a dict with ``volume_fraction``, ``size`` (effective radius
    for droplets, effective dimension DE for ice; m), ``projected_area``
    (ice only, m^2 m^-3) and ``data``, rows of wavelength (m), absorption
    (m^-1), scattering (m^-1) and asymmetry, sorted by wavelength.
    """
    keys = {"VOLUME FRACTION": "volume_fraction", "EFFECTIVE RADIUS": "size",
            "DE ": "size", "PROJECTED AREA": "projected_area"}
    blocks = []
    with open(path) as handle:
        for line in handle:
            upper = line.upper()
            if upper.startswith("NUMBER DENSITY"):
                blocks.append({"data": []})
                continue
            if not blocks:
                continue
            for start, key in keys.items():
                if upper.startswith(start):
                    blocks[-1][key] = float(line.split("=")[1].split()[0])
            fields = line.split()
            if len(fields) == 4:
                try:
                    blocks[-1]["data"].append([float(x) for x in fields])
                except ValueError:
                    pass
    for block in blocks:
        data = np.array(block["data"])
        block["data"] = data[np.argsort(data[:, 0])]
    return blocks


def spectral_weight(wavenumber, region, temperature=PLANCK_TEMPERATURE,
                    spectrum="sun"):
    """Weight (per unit wavenumber, cm^-1) used to average over a band."""
    if region == "shortwave":
        sun = load_stellar_spectrum(spectrum)
        return np.interp(wavenumber, sun["wavenumber"], sun["irradiance"])
    c2 = (get_constant("planck_constant", "J s")
          * get_constant("speed_of_light", "m/s")
          / get_constant("boltzmann_constant", "J/K"))  # m K
    nu = 100.0 * wavenumber  # m^-1
    return nu ** 3 / np.expm1(c2 * nu / temperature)


def band_average(block, density, limits, region,
                 temperature=PLANCK_TEMPERATURE, spectrum="sun"):
    """Average one block over bands.

    Args:
        limits: (nband, 2) wavenumber limits, cm^-1.

    Returns:
        dict of (nband,) arrays: mass ``extinction`` and ``absorption``
        coefficients (m^2 kg^-1), ``ssa``, ``asymmetry``, and the thick
        average's ``ssa_thick``.
    """
    mass = block["volume_fraction"] * density
    wavelength, absorption, scattering, g = block["data"].T
    nu_data = 0.01 / wavelength  # cm^-1
    order = np.argsort(nu_data)
    out = {key: [] for key in (
        "extinction", "absorption", "ssa", "asymmetry", "ssa_thick")}
    for low, high in limits:
        nu = np.linspace(low, high, POINTS_PER_BAND)
        weight = spectral_weight(nu, region, temperature, spectrum)
        weight = weight / weight.sum()
        a, s, gm = (np.interp(nu, nu_data[order], x[order])
                    for x in (absorption, scattering, g))
        absorbed = np.sum(weight * a)
        scattered = np.sum(weight * s)
        asymmetry = np.sum(weight * s * gm) / scattered
        out["extinction"].append((absorbed + scattered) / mass)
        out["absorption"].append(absorbed / mass)
        out["ssa"].append(scattered / (absorbed + scattered))
        out["asymmetry"].append(asymmetry)
        phi = np.sqrt(a / (a + s))
        psi = np.sqrt((a + s * (1.0 - gm)) / (a + s))
        r = np.sum(weight * (psi - phi) / (psi + phi))
        out["ssa_thick"].append(
            4.0 * r / ((1.0 + r) ** 2 - asymmetry * (1.0 - r) ** 2))
    return {key: np.array(value) for key, value in out.items()}


def size_table(blocks, phase, limits, region, temperature=PLANCK_TEMPERATURE,
               spectrum="sun"):
    """Band-averaged properties against particle size.

    Droplets: the mean over the size distributions of each effective radius.
    Ice: the mean over the blocks in each bin of DE; the bin's size is the
    harmonic mean of DE, since the extinction goes as 1/DE.

    Returns:
        (sizes (nsize,) in m, dict of (nband, nsize) arrays)
    """
    block_sizes = np.array([block["size"] for block in blocks])
    if phase == "liquid":
        groups = [np.flatnonzero(np.isclose(block_sizes, r, rtol=1e-3))
                  for r in DROPLET_RADII]
        sizes = DROPLET_RADII
    else:
        groups = [np.flatnonzero((block_sizes >= lo) & (block_sizes < hi))
                  for lo, hi in zip(ICE_BIN_EDGES[:-1], ICE_BIN_EDGES[1:])]
        groups = [group for group in groups if group.size]
        sizes = np.array(
            [1.0 / np.mean(1.0 / block_sizes[group]) for group in groups])
    means = []
    for group in groups:
        each = [band_average(blocks[i], DENSITY[phase], limits, region,
                             temperature, spectrum) for i in group]
        means.append({key: np.mean([e[key] for e in each], axis=0)
                      for key in each[0]})
    return sizes, {key: np.stack([m[key] for m in means], axis=1)
                   for key in means[0]}


def earth_band_limits(shortwave_table="earth_low_res_sw",
                      longwave_table="earth_lw"):
    return {
        "shortwave": load_k_table(
            shortwave_table)["band_wavenumber_limits"],
        "longwave": load_k_table(
            longwave_table)["band_wavenumber_limits"],
    }


def read_all(socrates_dir):
    return {key: read_scattering_file(
        os.path.join(socrates_dir, "data", "cloud", name))
        for key, name in SOURCE_FILES.items()}


def build_table(socrates_dir, temperature=PLANCK_TEMPERATURE,
                shortwave_table="earth_low_res_sw",
                longwave_table="earth_lw", spectrum="sun", average="thin"):
    """Return (variables, attributes); variables maps name to (dims, array)."""
    used, other = {"thin": ("ssa", "ssa_thick"),
                   "thick": ("ssa_thick", "ssa")}[average]
    other_name = "thick" if average == "thin" else "thin"
    limits = earth_band_limits(shortwave_table, longwave_table)
    blocks = read_all(socrates_dir)
    variables = {}
    for region, band in limits.items():
        variables[f"{region}_band_wavenumber_limits"] = (
            (f"{region}_band", "edge"), np.asarray(band, dtype=float))
    for (phase, region), block_list in blocks.items():
        sizes, table = size_table(
            block_list, phase, limits[region], region, temperature, spectrum)
        size_name = ("droplet_radius" if phase == "liquid"
                     else f"ice_dimension_{region}")
        variables[size_name] = ((size_name,), sizes)
        dims = (f"{region}_band", size_name)
        names = ({"mass_extinction_coefficient": "extinction",
                  "single_scattering_albedo": used,
                  "asymmetry": "asymmetry",
                  f"single_scattering_albedo_{other_name}": other}
                 if region == "shortwave"
                 else {"mass_absorption_coefficient": "absorption"})
        for name, key in names.items():
            variables[f"{phase}_{region}_{name}"] = (dims, table[key])
    attributes = {
        "source": "SOCRATES 2511 data/cloud/" + ", ".join(SOURCE_FILES.values())
                  + " (BSD 3-clause, see SOCRATES_COPYRIGHT.txt)",
        "density": DENSITY_SOURCE,
        "shortwave_weight": f"CORK stellar_spectra/{spectrum}.npz",
        "shortwave_average": average,
        "longwave_weight": f"Planck function at {temperature:g} K",
        "band_edges": f"{os.path.basename(str(shortwave_table))} and "
                      f"{os.path.basename(str(longwave_table))}",
        "units": "sizes m; mass coefficients m2 kg-1; wavenumbers cm-1",
        "ice_size": "effective dimension DE = 3/2 volume / projected area",
    }
    return variables, attributes


def write_table(variables, attributes, directory, name="earth_default_cloud_optics"):
    from scipy.io import netcdf_file

    stem = os.path.join(directory, name)
    np.savez(stem + ".npz", **{k: v for k, (_, v) in variables.items()})
    with netcdf_file(stem + ".nc", "w") as nc:
        for name, value in attributes.items():
            setattr(nc, name, value)
        for dims, value in variables.values():
            for dim, length in zip(dims, value.shape):
                if dim not in nc.dimensions:
                    nc.createDimension(dim, length)
        for name, (dims, value) in variables.items():
            nc.createVariable(name, "d", dims)[:] = value


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("socrates_dir")
    parser.add_argument("--longwave-table", default="earth_lw",
                        help="k table (name or path) whose LW bands to use")
    parser.add_argument("--shortwave-table", default="earth_low_res_sw",
                        help="k table (name or path) whose SW bands to use")
    parser.add_argument("--solar-spectrum", default="sun",
                        help="stellar spectrum weighting the SW bands; use the "
                             "SW table's own (sun_lean for earth_sw)")
    parser.add_argument("--shortwave-average", choices=("thin", "thick"),
                        default="thin", help="average of the shortwave "
                        "single-scattering albedo the component reads")
    parser.add_argument("--name", default="earth_default_cloud_optics",
                        help="file stem of the output")
    parser.add_argument("--out", default=os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "..", "..",
        "climt", "_data", "cork", "cloud_optics"))
    args = parser.parse_args()
    variables, attributes = build_table(
        args.socrates_dir, shortwave_table=args.shortwave_table,
        longwave_table=args.longwave_table, spectrum=args.solar_spectrum,
        average=args.shortwave_average)
    write_table(variables, attributes, args.out, args.name)
    for name, (_, value) in variables.items():
        if "single_scattering_albedo" in name:
            for (low, high), row in zip(
                    variables["shortwave_band_wavenumber_limits"][1], value):
                if low < 8000.0:
                    print(name, f"{low:g}-{high:g} cm-1", np.round(row, 4))
    tables = dict(shortwave_table=args.shortwave_table,
                  longwave_table=args.longwave_table,
                  spectrum=args.solar_spectrum)
    cold = build_table(args.socrates_dir, temperature=220.0, **tables)[0]
    warm = build_table(args.socrates_dir, temperature=290.0, **tables)[0]
    for phase in ("liquid", "ice"):
        name = f"{phase}_longwave_mass_absorption_coefficient"
        change = warm[name][1] / cold[name][1] - 1.0
        print(phase, "LW absorption 290 K / 220 K - 1: median",
              np.median(abs(change)), "max", abs(change).max())
