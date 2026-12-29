"""Line data for the tests of climt.lbl: a faked HITRANonline, no network."""
import os

import numpy as np
import pytest


def synthetic_record(mol, iso, nu, S, gamma_air=0.07, gamma_self=0.09, elower=100.0,
                     n_air=0.75):
    """One 160-character HITRAN record (only the fields lines.py reads are set)."""
    # F5.4 gamma_air: HITRAN drops the leading zero (".0700").
    rec = (f"{mol:2d}{iso}{nu:12.6f}{S:10.3E}{1e-1:10.3E}" + f"{gamma_air:.4f}"[1:] + f"{gamma_self:5.3f}{elower:10.4f}{n_air:4.2f}")
    return rec.ljust(160)


class SyntheticFetch:
    """Stands in for hapi.fetch_by_ids: writes a seeded synthetic line list
    (``per_cm1`` lines per cm-1 of molecule ``mol_id`` with intensities
    log-uniform in ``s_range``) over [numin, numax] to hapi's table. No
    network; the same request always gives the same lines."""

    def __init__(self, per_cm1=4.0, s_range=(1e-24, 3e-19), gamma_air=0.07, seed=0):
        self.per_cm1, self.s_range, self.gamma_air, self.seed = per_cm1, s_range, gamma_air, seed
        self.calls = []

    def __call__(self, table, ids, numin, numax, ParameterGroups=[], Parameters=[]):
        import hapi
        self.calls.append((table, list(ids), numin, numax))
        mol = next(m for (m, _), v in hapi.ISO.items() if v[0] == ids[0])
        path = os.path.join(hapi.VARIABLES["BACKEND_DATABASE_NAME"], table + ".data")
        write_synthetic_par(path, mol, numin, numax, per_cm1=self.per_cm1,
                            s_range=self.s_range, gamma_air=self.gamma_air, seed=self.seed)


def write_synthetic_par(path, mol, nu_min, nu_max, per_cm1=4.0, s_range=(1e-24, 3e-19),
                        gamma_air=0.07, seed=0, isos=(1,)):
    """A seeded synthetic HITRAN .par file: ``per_cm1`` lines per cm-1 of
    molecule ``mol`` over [nu_min, nu_max], intensities log-uniform in
    ``s_range``, lower-state energies uniform in 0-2000 cm-1, isotopologues
    drawn from ``isos``."""
    rng = np.random.default_rng(seed)
    n = max(1, int(per_cm1 * (nu_max - nu_min)))
    nu = np.sort(rng.uniform(nu_min, nu_max, n))
    lo, hi = np.log10(s_range)
    S = 10.0 ** rng.uniform(lo, hi, n)
    el = rng.uniform(0.0, 2000.0, n)
    iso = rng.choice(np.asarray(isos), n)
    with open(path, "w") as f:
        for v, s, e, i in zip(nu, S, el, iso):
            f.write(synthetic_record(mol, int(i), v, s, gamma_air, elower=e) + "\n")


@pytest.fixture
def synthetic_hitran(tmp_path, monkeypatch):
    """HITRANonline faked with SyntheticFetch, cached under tmp_path."""
    hapi = pytest.importorskip("hapi")
    monkeypatch.setenv("CLIMT_HITRAN_DIR", str(tmp_path / "hitran_cache"))
    monkeypatch.delenv("CLIMT_HITRAN_OFFLINE", raising=False)      # the fetch is faked
    f = SyntheticFetch()
    monkeypatch.setattr(hapi, "fetch_by_ids", f)
    return f


def one_line_par(path, mol=2, nu=667.0, S=1e-20, gamma_air=0.07):
    """A .par file with a single line of the main isotopologue."""
    path.write_text(synthetic_record(mol, 1, nu, S, gamma_air=gamma_air) + "\n")
    return str(path)


@pytest.fixture
def synthetic_mtckd(tmp_path, monkeypatch):
    """A small file in the MT_CKD layout, with smooth coefficients of a
    realistic size, in place of the downloaded one."""
    import xarray as xr
    pytest.importorskip("hapi")
    from climt.lbl import mtckd
    nu = np.arange(-20.0, 5000.0, 10.0)
    path = tmp_path / "mtckd.nc"
    size = 1e-22 * np.exp(-np.abs(nu) / 300.0) + 1e-27
    xr.Dataset({
        "wavenumbers": ("w", nu), "self_absco_ref": ("w", size),
        "for_absco_ref": ("w", 1e-2 * size), "for_closure_absco_ref": ("w", 1e-2 * size),
        "self_texp": ("w", np.full(nu.size, 4.0)),
        "ref_press": 1013.0, "ref_temp": 296.0}).to_netcdf(path)
    monkeypatch.setattr(mtckd, "mtckd_path", lambda offline=None: path)
    return path
