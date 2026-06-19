# YSU PBL Pure-Python/Numba Port — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Port the CCPP YSU PBL vertical-diffusion scheme (`ysuvdif.F90`) to pure Python/Numba, delivered as two interchangeable climt components, validated against the original Fortran.

**Architecture:** Three milestones. **M1** builds the Fortran reference-data harness (an instrumented copy of the scheme dumps per-stage arrays for edge-case scenarios → committed fixtures). **M2** ports the scheme into Numba-ready Python modules, each TDD-validated against its M1 fixture. **M3** wraps the original Fortran via CFFI on a `bind(C)` wrapper and exposes both `YSU` (Fortran) and `YSUPython` (port) as climt components, then runs hierarchical (single-column/RCE/aquaplanet) parity tests.

**Tech Stack:** Python 3, NumPy, Numba (`@njit`, `prange`), CFFI (out-of-line), gfortran + OpenMP, sympl/climt, pytest.

## Design reference

Full design: `docs/superpowers/specs/2026-06-19-ysu-pbl-port-design.md`. Reusable porting conventions: `~/github/other_libs/ccpp-physics/CLAUDE.md`.

**Fortran source of truth:** `~/github/other_libs/ccpp-physics/physics/PBL/YSU/ysuvdif.F90` (referred to below as `ORIG.F90`). Line numbers in tasks refer to this file. The relevant snippets are embedded verbatim in each task so this plan is self-contained, but read `ORIG.F90` when in doubt.

## Global Constraints

- **Float64 everywhere.** Integer index fields (`kpbl`) are `int32`/`int64` and must match Fortran **exactly**; floating fields match within tolerance (transcendental-heavy ~`1e-10` rel, others ~`1e-13` rel).
- **Vertical convention inside the port core and the offline driver: BTT** — `k=0` is the surface (Fortran `k=1`), 0-indexed. Direction flips happen only in the climt component wrappers (M3), never in the port core.
- **Array layout `(cols, levels)`** — matches Fortran `(im, km)`. In the port, axis 0 = column `i`, axis 1 = level `k`. Interface arrays have `km+1` along axis 1.
- **Keep explicit `i` and `k` loops.** No NumPy vectorization of the column or level loops. Every core function must be `@njit`-able; the `i` (column) loop is the future `prange` axis, so columns must stay independent.
- **Faithful port.** Replicate Fortran behavior bit-for-bit in intent, including the known quirk where `bfx0` is computed then overwritten (`ORIG.F90` 636/645, 637/646) — the overwriting line wins; add a `# faithful to Fortran: prior bfx0 discarded` comment.
- **Do NOT port** CCPP plumbing: `errmsg/errflg`, the `dtend` blocks (`ORIG.F90` 866–871, 980–1001, 1081–1091), `lssav/ldiag3d/qdiag3d/dtidx/index_of_*`.
- **Port code location:** `climt/_components/ysu/`. **Tests:** flat `tests/test_ysu_*.py` (matching repo convention). **Fixtures:** `tests/ysu_fixtures/`.
- Commit after every task with a `feat:`/`test:`/`chore:` message.

---

## File structure

```
climt/_components/ysu/
  __init__.py                  # exports YSU, YSUPython
  _port/
    __init__.py
    constants.py               # YSU_DEFAULTS dict (tuning params)
    tridiagonal.py             # tridiagonal_solve(a,b,c,rhs)
    thermo.py                  # compute_thermo(...)
    pbl_height.py              # compute_pbl_height(...)
    entrainment.py             # compute_entrainment(...)
    diffusivity.py             # compute_diffusivity(...)
    vertdiff.py                # solve_heat / solve_moisture / solve_momentum
    ysuvdif.py                 # ysuvdif_run(...) orchestrator
  _capi/
    ysuvdif.F90                # vendored copy of ORIG.F90 (unmodified)
    ysuvdif_instr.F90          # instrumented copy: per-stage dumps (M1)
    ysu_driver.F90             # scenario driver (M1)
    ysu_dump.F90               # dump helper module (M1)
    ysu_capi.F90               # bind(C) wrapper (M3)
    build_ysu_cffi.py          # CFFI out-of-line builder (M3)
  component.py                 # YSU (Fortran via CFFI) (M3)
  pure_python_component.py     # YSUPython (port) (M3)
tests/
  ysu_fixtures/                # committed reference dumps + manifests (M1)
  test_ysu_fixtures.py         # M1: fixture loader + sanity
  test_ysu_tridiagonal.py      # M2
  test_ysu_thermo.py           # M2
  test_ysu_pbl_height.py       # M2
  test_ysu_entrainment.py      # M2
  test_ysu_diffusivity.py      # M2
  test_ysu_vertdiff.py         # M2
  test_ysu_endtoend.py         # M2
  test_ysu_components.py       # M3
  ysu_helpers.py               # shared fixture-loading helpers
```

---

## MILESTONE 0 — Project setup

### Task 0: Dependencies and package skeleton

**Files:**
- Modify: `setup.py` (add `numba`, `cffi` to `install_requires`)
- Modify: `requirements_dev.txt` (add `numba`, `cffi`)
- Create: `climt/_components/ysu/__init__.py`
- Create: `climt/_components/ysu/_port/__init__.py`
- Create: `climt/_components/ysu/_capi/.gitkeep`
- Create: `tests/ysu_helpers.py`

**Interfaces:**
- Produces: importable package `climt._components.ysu._port`.

- [ ] **Step 1: Add deps.** In `setup.py`, add `"numba"` and `"cffi"` to the `install_requires` list. Append `numba` and `cffi` to `requirements_dev.txt`.

- [ ] **Step 2: Install.**
Run: `pip install numba cffi`
Expected: both install; `python -c "import numba, cffi"` exits 0.

- [ ] **Step 3: Create package init files.**
`climt/_components/ysu/__init__.py`:
```python
# YSU PBL scheme: Fortran-wrapped (YSU) and pure-Python (YSUPython) components.
# Components are added in Milestone 3.
```
`climt/_components/ysu/_port/__init__.py`:
```python
# Pure-Python/Numba port of ysuvdif.F90. climt-agnostic; BTT, (cols, levels).
```
Create empty `climt/_components/ysu/_capi/.gitkeep`.

- [ ] **Step 4: Vendor the Fortran source.**
Run: `cp ~/github/other_libs/ccpp-physics/physics/PBL/YSU/ysuvdif.F90 climt/_components/ysu/_capi/ysuvdif.F90`
Expected: file copied. This copy is never edited.

- [ ] **Step 5: Verify package imports.**
Run: `python -c "import climt._components.ysu._port; print('ok')"`
Expected: prints `ok`.

- [ ] **Step 6: Commit.**
```bash
git add setup.py requirements_dev.txt climt/_components/ysu tests/ysu_helpers.py
git commit -m "chore: scaffold ysu port package and add numba/cffi deps"
```

---

## MILESTONE 1 — Fortran reference-data harness

The instrumented scheme is a **copy** of `ORIG.F90` with `call dump(...)` inserted at stage boundaries. Stage boundaries (BTT-internal arrays, written in Fortran column-major) match the M2 module boundaries:

| Stage tag | Dumped after `ORIG.F90` line | Key fields |
| --- | --- | --- |
| `thermo` | 323 | `thx, thlix, thvx, rhox, govrth, hfx, qfx, ust, znt, zq, za, dzq, del, dza, rhox2, wspd1` |
| `pbl_height` | 597 | `kpbl, hpbl, pblflg, stable, sfcflg, hgamt, hgamq, hgamu, hgamv, thermal, thermalli, wscale, wstar3, ust3, phim, phih, zol1, brcr` |
| `entrainment` | 706 | `we, bfxpbl, hfxpbl, qfxpbl, ufxpbl, vfxpbl, delta, entfac, wm2, wstar3_2, hgamt2, cloudflg, prpbl` |
| `diffusivity` | 800 | `xkzm, xkzh, xkzq, xkzml, xkzhl, zfac, zfacent, wscalek, wscalek2` |
| `vertdiff` | 1097 | `ten_t, ten_u, ten_v, ten_q, dusfc, dvsfc, dtsfc, dqsfc, kpbl1d` |

### Task 1: Dump helper module

**Files:**
- Create: `climt/_components/ysu/_capi/ysu_dump.F90`

**Interfaces:**
- Produces (Fortran): `subroutine dump_open(dir, scen)`, `dump_r1(name,a,n)`, `dump_r2(name,a,n1,n2)`, `dump_r3(name,a,n1,n2,n3)`, `dump_i1(name,a,n)`, `dump_l1(name,a,n)`, `dump_close()`. Each appends `name dtype ndim dims...` to `<dir>/<scen>/manifest.txt` and writes `<dir>/<scen>/<name>.bin` as raw little-endian stream. Logicals dumped as int32 (0/1). The Python loader reshapes with Fortran order.

- [ ] **Step 1: Write the module.**
`ysu_dump.F90`:
```fortran
module ysu_dump
  use machine, only : kind_phys
  implicit none
  integer, save :: munit = 0
  character(len=512), save :: outdir
contains
  subroutine dump_open(dir, scen)
    character(len=*), intent(in) :: dir, scen
    outdir = trim(dir)//'/'//trim(scen)
    call execute_command_line('mkdir -p '//trim(outdir))
    open(newunit=munit, file=trim(outdir)//'/manifest.txt', status='replace', action='write')
  end subroutine
  subroutine dump_close()
    if (munit /= 0) close(munit)
    munit = 0
  end subroutine
  subroutine wbin(name, n)
    character(len=*), intent(in) :: name
    integer, intent(in) :: n
  end subroutine
  subroutine dump_r2(name, a, n1, n2)
    character(len=*), intent(in) :: name
    integer, intent(in) :: n1, n2
    real(kind=kind_phys), intent(in) :: a(n1, n2)
    integer :: u
    write(munit,'(a," f8 2 ",i0," ",i0)') trim(name), n1, n2
    open(newunit=u, file=trim(outdir)//'/'//trim(name)//'.bin', &
         access='stream', form='unformatted', status='replace')
    write(u) a
    close(u)
  end subroutine
  subroutine dump_r3(name, a, n1, n2, n3)
    character(len=*), intent(in) :: name
    integer, intent(in) :: n1, n2, n3
    real(kind=kind_phys), intent(in) :: a(n1, n2, n3)
    integer :: u
    write(munit,'(a," f8 3 ",i0," ",i0," ",i0)') trim(name), n1, n2, n3
    open(newunit=u, file=trim(outdir)//'/'//trim(name)//'.bin', &
         access='stream', form='unformatted', status='replace')
    write(u) a
    close(u)
  end subroutine
  subroutine dump_r1(name, a, n)
    character(len=*), intent(in) :: name
    integer, intent(in) :: n
    real(kind=kind_phys), intent(in) :: a(n)
    integer :: u
    write(munit,'(a," f8 1 ",i0)') trim(name), n
    open(newunit=u, file=trim(outdir)//'/'//trim(name)//'.bin', &
         access='stream', form='unformatted', status='replace')
    write(u) a
    close(u)
  end subroutine
  subroutine dump_i1(name, a, n)
    character(len=*), intent(in) :: name
    integer, intent(in) :: n
    integer, intent(in) :: a(n)
    integer :: u
    write(munit,'(a," i4 1 ",i0)') trim(name), n
    open(newunit=u, file=trim(outdir)//'/'//trim(name)//'.bin', &
         access='stream', form='unformatted', status='replace')
    write(u) a
    close(u)
  end subroutine
  subroutine dump_l1(name, a, n)
    character(len=*), intent(in) :: name
    integer, intent(in) :: n
    logical, intent(in) :: a(n)
    integer :: u, i
    integer :: tmp(n)
    do i = 1, n
      tmp(i) = 0
      if (a(i)) tmp(i) = 1
    end do
    write(munit,'(a," i4 1 ",i0)') trim(name), n
    open(newunit=u, file=trim(outdir)//'/'//trim(name)//'.bin', &
         access='stream', form='unformatted', status='replace')
    write(u) tmp
    close(u)
  end subroutine
end module ysu_dump
```

- [ ] **Step 2: Commit.**
```bash
git add climt/_components/ysu/_capi/ysu_dump.F90
git commit -m "feat: ysu reference-data dump helper (fortran)"
```

### Task 2: Instrumented scheme copy

**Files:**
- Create: `climt/_components/ysu/_capi/ysuvdif_instr.F90` (copy of `ORIG.F90` with dumps)

**Interfaces:**
- Consumes: `ysu_dump` module.
- Produces: module `ysuvdif_instr` with `subroutine ysuvdif_instr_run(...)` — same signature as `ysuvdif_run` plus leading `character(len=*) dumpdir, scen` args. Writes per-stage `.bin` + `manifest.txt`.

- [ ] **Step 1: Create the copy.**
Run: `cp climt/_components/ysu/_capi/ysuvdif.F90 climt/_components/ysu/_capi/ysuvdif_instr.F90`

- [ ] **Step 2: Rename module/subroutine.** In `ysuvdif_instr.F90`, rename `module ysuvdif` → `module ysuvdif_instr`, `subroutine ysuvdif_run` → `subroutine ysuvdif_instr_run`, and add `use ysu_dump` after `use machine`. Add `character(len=*),intent(in) :: dumpdir, scen` to the args and the dummy list, and `call dump_open(dumpdir, scen)` right after `errflg = 0` (line ~214), `call dump_close()` just before `end subroutine`. (Keep `tridin_ysu`/`tridi1n` in this module too, renamed module only.)

- [ ] **Step 3: Insert stage dumps.** After each stage boundary line, insert the dump block. Example after line 323 (`thermo` stage):
```fortran
   call dump_r2('thx',thx,im,km); call dump_r2('thlix',thlix,im,km)
   call dump_r2('thvx',thvx,im,km); call dump_r1('rhox',rhox,im)
   call dump_r1('govrth',govrth,im); call dump_r1('hfx',hfx,im)
   call dump_r1('qfx',qfx,im); call dump_r1('ust',ust,im)
   call dump_r1('znt',znt,im); call dump_r2('zq',zq,im,km+1)
   call dump_r2('za',za,im,km); call dump_r2('dzq',dzq,im,km)
   call dump_r2('del',del,im,km); call dump_r2('dza',dza,im,km)
   call dump_r2('rhox2',rhox2,im,km); call dump_r1('wspd1',wspd1,im)
```
Repeat with the field lists from the stage table above at lines 597, 706, 800, and 1097 (use `dump_i1` for `kpbl/kpbl1d`, `dump_l1` for `pblflg/stable/sfcflg/cloudflg`, `dump_r3` for `ten_q` with dims `im,km,ntrac`).

- [ ] **Step 4: Compile-check** (full build happens in Task 4).
Run: `gfortran -c -ffree-line-length-none -I. climt/_components/ysu/_capi/ysuvdif_instr.F90 -o /tmp/instr.o` (after `machine.F`/`ysu_dump` are available; if not yet, defer to Task 4 build and just eyeball).
Expected: no syntax errors once dependencies present.

- [ ] **Step 5: Commit.**
```bash
git add climt/_components/ysu/_capi/ysuvdif_instr.F90
git commit -m "feat: instrumented ysu scheme with per-stage dumps"
```

### Task 3: Scenario driver

**Files:**
- Create: `climt/_components/ysu/_capi/ysu_driver.F90`

**Interfaces:**
- Consumes: `ysuvdif_instr_run`.
- Produces: an executable that, given `<dumpdir>` as `command_argument(1)`, generates fixtures for scenarios `unstable`, `stable`, `cloudy`, `ocean`, `multitracer`. Each scenario also dumps every **input** array (so the Python tests can feed identical inputs).

- [ ] **Step 1: Write the driver.** Build synthetic `im`-column, `km`-level profiles. Suggested: `km=30`, `im=4`. For each scenario set the surface fluxes / `br` / cloud water to exercise the corresponding branch (see comments). After setting inputs, `call dump_open` for an `_inputs` sub-scenario and dump every input array, then call `ysuvdif_instr_run`. Skeleton (fill all input arrays with documented analytic profiles):
```fortran
program ysu_driver
  use machine, only : kind_phys
  use ysuvdif_instr, only : ysuvdif_instr_run
  use ysu_dump
  implicit none
  integer, parameter :: im=4, km=30, ntrac=3, ndiff=3, ntcw=2, ntiw=3
  integer, parameter :: ntoz=0, ntqv=1
  ! ... declare every argument of ysuvdif_instr_run with these dims ...
  character(len=512) :: dumpdir
  call get_command_argument(1, dumpdir)
  ! --- scenario: unstable (heat>0, br<0) ---
  call set_base_state()      ! internal subroutine: fills T,u,v,q,p,phii,phil...
  heat = 0.05_kind_phys; evap = 2.0e-5_kind_phys; br = -0.5_kind_phys
  call dump_inputs(trim(dumpdir), 'unstable')      ! dumps all inputs
  call ysuvdif_instr_run(trim(dumpdir), 'unstable', im,km, ... )
  ! --- scenario: stable (heat<=0, br>0) ---
  ! ... br = 0.5, heat = -0.01 ...
  ! --- scenario: cloudy (qx(:,:,ntcw)>0.01e-3, topdown active) ---
  ! --- scenario: ocean (landmask=0) vs default land ---
  ! --- scenario: multitracer (distinct q profiles per tracer) ---
contains
  subroutine set_base_state()
    ! Document exact analytic profiles here (e.g. T = 300 - 6.5e-3*z, etc.)
  end subroutine
  subroutine dump_inputs(d, s)
    character(len=*), intent(in) :: d, s
    call dump_open(d, trim(s)//'_inputs')
    call dump_r2('ux',ux,im,km); call dump_r2('vx',vx,im,km)
    call dump_r2('tx',tx,im,km); call dump_r3('qx',qx,im,km,ntrac)
    call dump_r2('p2d',p2d,im,km); call dump_r2('p2di',p2di,im,km+1)
    call dump_r2('pi2d',pi2d,im,km); call dump_r2('phii',phii,im,km+1)
    call dump_r2('phil',phil,im,km); call dump_r2('swh',swh,im,km)
    call dump_r2('hlw',hlw,im,km); call dump_r1('xmu',xmu,im)
    call dump_r1('psfcpa',psfcpa,im); call dump_r1('zorl',zorl,im)
    call dump_r1('stress',stress,im); call dump_r1('psim',psim,im)
    call dump_r1('psih',psih,im); call dump_i1('landmask',landmask,im)
    call dump_r1('heat',heat,im); call dump_r1('evap',evap,im)
    call dump_r1('wspd',wspd,im); call dump_r1('br',br,im)
    call dump_r1('u10',u10,im); call dump_r1('v10',v10,im)
    ! plus scalars written to manifest as 1-element arrays:
    !   karman,g,rd,cp,rv,ep1,ep2,xlv,dt  and ints im,km,ntrac,ndiff,ntcw,ntiw,ntoz,ntqv
    call dump_close()
  end subroutine
end program
```

- [ ] **Step 2: Commit.**
```bash
git add climt/_components/ysu/_capi/ysu_driver.F90
git commit -m "feat: ysu scenario driver for reference fixtures"
```

### Task 4: Build + generate fixtures

**Files:**
- Create: `climt/_components/ysu/_capi/Makefile`
- Create: `tests/ysu_fixtures/` (generated `.bin`/`manifest.txt`, committed)

**Interfaces:**
- Produces: committed fixtures under `tests/ysu_fixtures/<scenario>/` and `tests/ysu_fixtures/<scenario>_inputs/`.

- [ ] **Step 1: Locate `machine.F`.** It is `~/github/other_libs/ccpp-physics/physics/hooks/machine.F`. Copy it next to the driver: `cp ~/github/other_libs/ccpp-physics/physics/hooks/machine.F climt/_components/ysu/_capi/`.

- [ ] **Step 2: Makefile.**
```make
FC=gfortran
FFLAGS=-O2 -ffree-line-length-none -fdefault-real-8 -fdefault-double-8
ysu_driver: machine.o ysu_dump.o ysuvdif_instr.o ysu_driver.o
	$(FC) $(FFLAGS) $^ -o $@
%.o: %.F90
	$(FC) $(FFLAGS) -c $< -o $@
%.o: %.F
	$(FC) $(FFLAGS) -c $< -o $@
machine.o: machine.F
ysu_dump.o: ysu_dump.F90 machine.o
ysuvdif_instr.o: ysuvdif_instr.F90 machine.o ysu_dump.o
ysu_driver.o: ysu_driver.F90 machine.o ysu_dump.o ysuvdif_instr.o
clean:
	rm -f *.o *.mod ysu_driver
```
Note: `kind_phys` in `machine.F` is `selected_real_kind(13)` (double); `-fdefault-real-8` keeps literal constants double. Confirm the produced `.bin` reals are 8 bytes (Task 5 sanity test checks this).

- [ ] **Step 3: Build.**
Run: `cd climt/_components/ysu/_capi && make`
Expected: `ysu_driver` executable produced, no errors.

- [ ] **Step 4: Generate fixtures.**
Run: `cd climt/_components/ysu/_capi && ./ysu_driver ../../../../tests/ysu_fixtures`
Expected: `tests/ysu_fixtures/unstable/manifest.txt` etc. exist and are non-empty.

- [ ] **Step 5: Commit fixtures + build files.**
```bash
git add climt/_components/ysu/_capi/Makefile climt/_components/ysu/_capi/machine.F tests/ysu_fixtures
git commit -m "feat: build harness and generate ysu reference fixtures"
```

### Task 5: Python fixture loader + sanity test

**Files:**
- Modify: `tests/ysu_helpers.py`
- Create: `tests/test_ysu_fixtures.py`

**Interfaces:**
- Produces (Python): `load_stage(scenario) -> dict[str, np.ndarray]` and `load_inputs(scenario) -> dict[str, np.ndarray|float|int]` in `tests/ysu_helpers.py`. Arrays returned in `(cols, levels)` C-order (loader reshapes Fortran-order bins). `assert_close(name, got, ref)` applies the tolerance policy.

- [ ] **Step 1: Write the loader.** `tests/ysu_helpers.py`:
```python
import os
import numpy as np

FIX = os.path.join(os.path.dirname(__file__), "ysu_fixtures")
_DTYPE = {"f8": np.float64, "i4": np.int32}

def _load_dir(path):
    out = {}
    with open(os.path.join(path, "manifest.txt")) as f:
        for line in f:
            parts = line.split()
            name, dt, ndim = parts[0], parts[1], int(parts[2])
            dims = tuple(int(x) for x in parts[3:3 + ndim])
            raw = np.fromfile(os.path.join(path, name + ".bin"), dtype=_DTYPE[dt])
            # Fortran writes column-major; reshape with order='F' then keep (cols, levels)
            out[name] = raw.reshape(dims, order="F")
    return out

def load_stage(scenario):
    return _load_dir(os.path.join(FIX, scenario))

def load_inputs(scenario):
    return _load_dir(os.path.join(FIX, scenario + "_inputs"))

# tolerance policy
_TRANSCENDENTAL = {"wscale", "xkzm", "xkzh", "xkzq", "xkzml", "xkzhl",
                   "phim", "phih", "wscalek", "wscalek2", "we", "bfxpbl"}

def assert_close(name, got, ref):
    got = np.asarray(got); ref = np.asarray(ref)
    assert got.shape == ref.shape, f"{name}: shape {got.shape} != {ref.shape}"
    if np.issubdtype(ref.dtype, np.integer):
        assert np.array_equal(got, ref), f"{name}: integer mismatch"
        return
    rtol = 1e-10 if name in _TRANSCENDENTAL else 1e-12
    np.testing.assert_allclose(got, ref, rtol=rtol, atol=1e-30,
                               err_msg=f"{name} mismatch")
```

- [ ] **Step 2: Write the failing test.** `tests/test_ysu_fixtures.py`:
```python
import numpy as np
from tests.ysu_helpers import load_inputs, load_stage

def test_unstable_fixtures_loadable():
    inp = load_inputs("unstable")
    out = load_stage("unstable")
    assert inp["tx"].shape == inp["ux"].shape
    assert inp["tx"].dtype == np.float64
    assert inp["tx"].itemsize == 8        # confirms 8-byte reals
    assert "thx" in out and out["thx"].shape == inp["tx"].shape
    assert out["kpbl"].dtype == np.int32
```

- [ ] **Step 3: Run — expect pass** (fixtures already generated).
Run: `pytest tests/test_ysu_fixtures.py -v`
Expected: PASS. If reals are not 8 bytes, fix `FFLAGS` in Task 4 and regenerate.

- [ ] **Step 4: Commit.**
```bash
git add tests/ysu_helpers.py tests/test_ysu_fixtures.py
git commit -m "test: ysu fixture loader and sanity check"
```

---

## MILESTONE 2 — Pure-Python/Numba port

**Per-stage TDD pattern (applies to Tasks 7–11):** the failing test loads `load_inputs(scenario)`, calls the stage function, and `assert_close` against `load_stage(scenario)` fields. The implementation step translates the embedded Fortran **line-by-line**, 0-indexed, preserving loop nesting order (`for k` outer where Fortran has `do k`, `for i` inner where Fortran has `do i`; the `i` loop is `prange`-ready so keep columns independent). Convert Fortran `do k=1,km` → `for k in range(km)` and shift all `k±1` indices accordingly; interface arrays keep `km+1`.

### Task 6: Constants

**Files:**
- Create: `climt/_components/ysu/_port/constants.py`
- Create: `tests/test_ysu_constants.py`

**Interfaces:**
- Produces: `YSU_DEFAULTS: dict[str, float|int]` with every `parameter` from `ORIG.F90` 57–72.

- [ ] **Step 1: Write the failing test.** `tests/test_ysu_constants.py`:
```python
from climt._components.ysu._port.constants import YSU_DEFAULTS

def test_defaults_match_fortran():
    d = YSU_DEFAULTS
    assert d["rlam"] == 30.0
    assert d["prmin"] == 0.25 and d["prmax"] == 4.0
    assert d["brcr_sb"] == 0.25 and d["brcr_ub"] == 0.0
    assert d["afac"] == 6.8 and d["bfac"] == 6.8
    assert d["sfcfrac"] == 0.1
    assert d["h1"] == 0.33333335 and d["h2"] == 0.6666667
    assert d["imvdif"] == 1 and d["ysu_topdown_pblmix"] == 1
```

- [ ] **Step 2: Run — expect fail.**
Run: `pytest tests/test_ysu_constants.py -v`
Expected: FAIL (ImportError).

- [ ] **Step 3: Implement.** `constants.py` — transcribe `ORIG.F90` 57–72 exactly:
```python
YSU_DEFAULTS = dict(
    xkzminm=0.1, xkzminh=0.01, xkzmin=0.01, xkzmax=1000.0, rimin=-100.0,
    rlam=30.0, prmin=0.25, prmax=4.0,
    brcr_ub=0.0, brcr_sb=0.25, cori=1.0e-4,
    afac=6.8, bfac=6.8, pfac=2.0, pfac_q=2.0,
    phifac=8.0, sfcfrac=0.1,
    d1=0.02, d2=0.05, d3=0.001,
    h1=0.33333335, h2=0.6666667,
    zfmin=1.0e-8, aphi5=5.0, aphi16=16.0,
    tmin=1.0e-2, gamcrt=3.0, gamcrq=2.0e-3,
    xka=2.4e-5, rcl=1.0,
    imvdif=1, ysu_topdown_pblmix=1,
)
```

- [ ] **Step 4: Run — expect pass.**
Run: `pytest tests/test_ysu_constants.py -v`
Expected: PASS.

- [ ] **Step 5: Commit.**
```bash
git add climt/_components/ysu/_port/constants.py tests/test_ysu_constants.py
git commit -m "feat: ysu scheme constants"
```

### Task 7: Tridiagonal solver (unified)

**Files:**
- Create: `climt/_components/ysu/_port/tridiagonal.py`
- Create: `tests/test_ysu_tridiagonal.py`

**Interfaces:**
- Produces: `tridiagonal_solve(cl, cm, cu, rhs)` — Thomas algorithm, `@njit`. `cl` lower diag `(im, km)` (index 0 unused, matches Fortran `2:km+1`), `cm` main diag `(im, km)`, `cu` upper diag `(im, km)`, `rhs` `(im, km, nrhs)`. Returns `sol (im, km, nrhs)`. Replaces both `tridin_ysu` and `tridi1n`. Solves per column `i` independently (`prange`-ready).

This is the Fortran (`ORIG.F90` 1196–1259, `tridin_ysu`) generalized; `tridi1n` is the same with `r1` carried as the first RHS slab.

- [ ] **Step 1: Write the failing test.** `tests/test_ysu_tridiagonal.py`:
```python
import numpy as np
from climt._components.ysu._port.tridiagonal import tridiagonal_solve

def _dense(cl, cm, cu, i, km):
    A = np.zeros((km, km))
    for k in range(km):
        A[k, k] = cm[i, k]
        if k > 0:
            A[k, k - 1] = cl[i, k]
        if k < km - 1:
            A[k, k + 1] = cu[i, k]
    return A

def test_matches_dense_solve():
    rng = np.random.default_rng(0)
    im, km, nrhs = 3, 8, 2
    cm = 4.0 + rng.random((im, km))          # diagonally dominant
    cl = -rng.random((im, km)); cl[:, 0] = 0.0
    cu = -rng.random((im, km)); cu[:, -1] = 0.0
    rhs = rng.random((im, km, nrhs))
    sol = tridiagonal_solve(cl, cm, cu, rhs)
    for i in range(im):
        A = _dense(cl, cm, cu, i, km)
        for j in range(nrhs):
            np.testing.assert_allclose(sol[i, :, j],
                                       np.linalg.solve(A, rhs[i, :, j]), rtol=1e-11)
```

- [ ] **Step 2: Run — expect fail.**
Run: `pytest tests/test_ysu_tridiagonal.py -v`
Expected: FAIL (ImportError).

- [ ] **Step 3: Implement.** `tridiagonal.py` (translation of the `it/k/i` sweeps in `tridin_ysu`, with `au` as scratch per column):
```python
import numpy as np
from numba import njit

@njit(cache=True)
def tridiagonal_solve(cl, cm, cu, rhs):
    im, km = cm.shape
    nrhs = rhs.shape[2]
    sol = np.empty_like(rhs)
    au = np.empty((im, km))
    for i in range(im):                      # prange axis (columns independent)
        for it in range(nrhs):
            fk = 1.0 / cm[i, 0]
            au[i, 0] = fk * cu[i, 0]
            sol[i, 0, it] = fk * rhs[i, 0, it]
            for k in range(1, km - 1):
                fk = 1.0 / (cm[i, k] - cl[i, k] * au[i, k - 1])
                au[i, k] = fk * cu[i, k]
                sol[i, k, it] = fk * (rhs[i, k, it] - cl[i, k] * sol[i, k - 1, it])
            k = km - 1
            fk = 1.0 / (cm[i, k] - cl[i, k] * au[i, k - 1])
            sol[i, k, it] = fk * (rhs[i, k, it] - cl[i, k] * sol[i, k - 1, it])
            for k in range(km - 2, -1, -1):
                sol[i, k, it] = sol[i, k, it] - au[i, k] * sol[i, k + 1, it]
    return sol
```

- [ ] **Step 4: Run — expect pass.**
Run: `pytest tests/test_ysu_tridiagonal.py -v`
Expected: PASS.

- [ ] **Step 5: Commit.**
```bash
git add climt/_components/ysu/_port/tridiagonal.py tests/test_ysu_tridiagonal.py
git commit -m "feat: unified ysu tridiagonal solver"
```

### Task 8: Thermo stage

**Files:**
- Create: `climt/_components/ysu/_port/thermo.py`
- Create: `tests/test_ysu_thermo.py`

**Interfaces:**
- Produces: `compute_thermo(ux, vx, tx, qx, p2d, p2di, pi2d, phii, phil, psfcpa, zorl, stress, heat, evap, landmask, g, rd, cp, ep1, xlv, ntcw, ntiw) -> dict` returning all `thermo`-stage arrays (keys exactly as the fixture field names): `thx, thlix, thvx, rhox, govrth, hfx, qfx, ust, znt, uox, vox, xland, zq, za, dzq, del_, dza, rhox2, wspd1`. (`del` → `del_` in Python; fixture key stays `del`.) `@njit`.

**Fortran to translate** — `ORIG.F90` 226–323 (the lines below, verbatim):
```fortran
   do i=1,im
     if(landmask(i).eq.0) then
       xland(i) = 2
     else
       xland(i) = 1
     end if
   end do
   do k = 1,km
     do i = 1,im
       thx(i,k) = tx(i,k)/pi2d(i,k)
       thlix(i,k) = (tx(i,k)-xlv*qx(i,k,ntcw)/cp-2.834E6*qx(i,k,ntiw)/cp)/pi2d(i,k)
     enddo
   enddo
   do k = 1,km
     do i = 1,im
       tvcon = (1.+ep1*qx(i,k,1))
       thvx(i,k) = thx(i,k)*tvcon
     enddo
   enddo
   do i = 1,im
     tvcon = (1.+ep1*qx(i,1,1))
     rhox(i) = psfcpa(i)/(rd*tx(i,1)*tvcon)
     govrth(i) = g/thx(i,1)
     hfx(i) = heat(i)*rhox(i)*cp
     qfx(i) = evap(i)*rhox(i)
     ust(i) = sqrt(stress(i))
     znt(i) = 0.01*zorl(i)
     uox(i) = 0.0
     vox(i) = 0.0
   enddo
   do i = 1,im
     zq(i,1) = 0.
   enddo
   do k = 1,km
     do i = 1,im
       zq(i,k+1) = phii(i,k+1)*conw
       tvcon = (1.+ep1*qx(i,k,1))
       rhox2(i,k) = p2d(i,k)/(rd*tx(i,k)*tvcon)
     enddo
   enddo
   do k = 1,km
     do i = 1,im
       za(i,k) = phil(i,k)*conw
       dzq(i,k) = zq(i,k+1)-zq(i,k)
       del(i,k) = p2di(i,k)-p2di(i,k+1)
     enddo
   enddo
   do i = 1,im
     dza(i,1) = za(i,1)
   enddo
   do k = 2,km
     do i = 1,im
       dza(i,k) = za(i,k)-za(i,k-1)
     enddo
   enddo
   do i = 1,im
     wspd1(i) = sqrt( (ux(i,1)-uox(i))*(ux(i,1)-uox(i)) + (vx(i,1)-vox(i))*(vx(i,1)-vox(i)) )+1.e-9
   enddo
```
Note `conw = 1.0/g` (`ORIG.F90` 221). `qx` index `1`→`0`, `ntcw`/`ntiw` passed 0-based (caller subtracts 1).

- [ ] **Step 1: Write the failing test.** `tests/test_ysu_thermo.py`:
```python
import numpy as np
from tests.ysu_helpers import load_inputs, load_stage, assert_close
from climt._components.ysu._port.thermo import compute_thermo

SCEN = ["unstable", "stable", "cloudy", "ocean", "multitracer"]

def _call(inp):
    s = lambda k: float(inp[k].ravel()[0])
    iz = lambda k: int(inp[k].ravel()[0])
    return compute_thermo(
        inp["ux"], inp["vx"], inp["tx"], inp["qx"], inp["p2d"], inp["p2di"],
        inp["pi2d"], inp["phii"], inp["phil"], inp["psfcpa"], inp["zorl"],
        inp["stress"], inp["heat"], inp["evap"], inp["landmask"],
        s("g"), s("rd"), s("cp"), s("ep1"), s("xlv"), iz("ntcw") - 1, iz("ntiw") - 1)

import pytest
@pytest.mark.parametrize("scen", SCEN)
def test_thermo(scen):
    inp = load_inputs(scen); ref = load_stage(scen)
    got = _call(inp)
    for f in ["thx","thlix","thvx","rhox","govrth","hfx","qfx","ust","znt",
              "zq","za","dzq","del","dza","rhox2","wspd1"]:
        key = "del_" if f == "del" else f
        assert_close(f, got[key], ref[f])
```

- [ ] **Step 2: Run — expect fail.**
Run: `pytest tests/test_ysu_thermo.py -v`
Expected: FAIL (ImportError).

- [ ] **Step 3: Implement `compute_thermo`** by translating the Fortran above (allocate each output with `np.empty`/`np.zeros`, `@njit`). Remember `del_` key, `zq` has `km+1` levels.

- [ ] **Step 4: Run — expect pass.**
Run: `pytest tests/test_ysu_thermo.py -v`
Expected: PASS for all 5 scenarios.

- [ ] **Step 5: Commit.**
```bash
git add climt/_components/ysu/_port/thermo.py tests/test_ysu_thermo.py
git commit -m "feat: ysu thermo stage"
```

### Task 9: PBL-height stage

**Files:**
- Create: `climt/_components/ysu/_port/pbl_height.py`
- Create: `tests/test_ysu_pbl_height.py`

**Interfaces:**
- Consumes: outputs of `compute_thermo`, plus inputs `ux,vx,thvx,thlix,thx,qx,za,zq,br,psim,psih,u10,v10,xland,znt,heat,evap,rhox,govrth,hfx,qfx,ust,karman` and params.
- Produces: `compute_pbl_height(...) -> dict` with fixture-`pbl_height` keys: `kpbl` (int), `hpbl, pblflg, stable, sfcflg, hgamt, hgamq, hgamu, hgamv, thermal, thermalli, wscale, wstar3, ust3, phim, phih, zol1, brcr, sflux, zl1`. `@njit`. **Sequential `k` dependencies** (Richardson sweeps + top-down block) — keep `k` ordered, `i` independent.

**Fortran to translate:** `ORIG.F90` 365–597 (first-guess Richardson 389–419; similarity 421–449; counter-gradient + thermal 454–499; top-down θ_li 503–539; stable-BL 543–597). Translate verbatim; `kpbl` is a **level index** — keep it 1-based internally to mirror Fortran arithmetic (`za(i,k-1)`), then the orchestrator (Task 12) converts to 0-based at output, OR keep 0-based throughout and validate against the fixture (which stores Fortran 1-based `kpbl`). **Decision: keep `kpbl` 1-based inside the port to minimize index-arithmetic divergence; the fixture stores 1-based, so they compare directly. Document this clearly.**

- [ ] **Step 1: Write the failing test** mirroring Task 8's pattern over all 5 scenarios, asserting every `pbl_height` field (use `assert_close`; `kpbl/pblflg/stable/sfcflg` are integer-compared exactly).

- [ ] **Step 2: Run — expect fail.**
Run: `pytest tests/test_ysu_pbl_height.py -v`
Expected: FAIL (ImportError).

- [ ] **Step 3: Implement** by translating `ORIG.F90` 365–597. Pay attention to: the `definebrup` carry in the top-down loop (507–521); `brcr_sbro` ocean branch (552–559); the repeated Richardson sweeps reusing `brup/brdn/stable`.

- [ ] **Step 4: Run — expect pass.**
Run: `pytest tests/test_ysu_pbl_height.py -v`
Expected: PASS for all 5 scenarios. Debug per-field against the fixture if any mismatch (this is the most intricate stage).

- [ ] **Step 5: Commit.**
```bash
git add climt/_components/ysu/_port/pbl_height.py tests/test_ysu_pbl_height.py
git commit -m "feat: ysu pbl-height stage"
```

### Task 10: Entrainment stage

**Files:**
- Create: `climt/_components/ysu/_port/entrainment.py`
- Create: `tests/test_ysu_entrainment.py`

**Interfaces:**
- Consumes: `pbl_height` outputs + `thvx,thx,thlix,qx,pi2d,p2di,swh,hlw,xmu,ux,vx,rhox,rhox2,ust3,wstar3,wscale,hfx,qfx,wspd,za,zq,govrth,karman` and params.
- Produces: `compute_entrainment(...) -> dict` with fixture-`entrainment` keys: `we, bfxpbl, hfxpbl, qfxpbl, ufxpbl, vfxpbl, delta, entfac, wm2, wstar3_2, hgamt2, cloudflg, prpbl` plus updated `hgamt, hgamq, hgamu, hgamv, wscale`. `@njit`.

**Fortran to translate:** `ORIG.F90` 601–706, including the cloud-top radiative block (610–669) and the **faithful `bfx0` overwrite** (636/645 then 637/646 — keep both lines; the second wins; comment it). `entfac` loop 698–706.

- [ ] **Step 1: Write the failing test** over all 5 scenarios (the `cloudy` scenario is the one that exercises 610–669).
- [ ] **Step 2: Run — expect fail.** `pytest tests/test_ysu_entrainment.py -v` → FAIL.
- [ ] **Step 3: Implement** by translating 601–706.
- [ ] **Step 4: Run — expect pass.** `pytest tests/test_ysu_entrainment.py -v` → PASS.
- [ ] **Step 5: Commit.**
```bash
git add climt/_components/ysu/_port/entrainment.py tests/test_ysu_entrainment.py
git commit -m "feat: ysu entrainment stage"
```

### Task 11: Diffusivity stage

**Files:**
- Create: `climt/_components/ysu/_port/diffusivity.py`
- Create: `tests/test_ysu_diffusivity.py`

**Interfaces:**
- Consumes: `pbl_height` + `entrainment` outputs + `ux,vx,thvx,tx,qx,za,zq,dza,xkzom,xkzoh,phih,phim,zol1,zl1,sfcflg,wstar3,wstar3_2,ust3,ust,karman,hpbl,kpbl,we,cloudflg` and params.
- Produces: `compute_diffusivity(...) -> dict` with fixture-`diffusivity` keys: `xkzm, xkzh, xkzq, xkzml, xkzhl, zfac, zfacent, wscalek, wscalek2`. `@njit`.

**Fortran to translate:** below-PBL K `ORIG.F90` 710–750; free-atmosphere Richardson K 754–800. Note `xkzom=xkzminm`, `xkzoh=xkzminh` (set 358–363); the `imvdif/ntcw/ntiw` in-cloud Richardson correction 762–772.

- [ ] **Step 1: Write the failing test** over all 5 scenarios, asserting each field with `assert_close` (most are in `_TRANSCENDENTAL`).
- [ ] **Step 2: Run — expect fail.** → FAIL.
- [ ] **Step 3: Implement** translating 710–800.
- [ ] **Step 4: Run — expect pass.** → PASS.
- [ ] **Step 5: Commit.**
```bash
git add climt/_components/ysu/_port/diffusivity.py tests/test_ysu_diffusivity.py
git commit -m "feat: ysu diffusivity stage"
```

### Task 12: Vertical-diffusion solve + tendency recovery

**Files:**
- Create: `climt/_components/ysu/_port/vertdiff.py`
- Create: `tests/test_ysu_vertdiff.py`

**Interfaces:**
- Consumes: `tridiagonal_solve`, plus all prior-stage arrays.
- Produces three `@njit` functions:
  - `solve_heat(...) -> (ten_t, dtsfc, xkzh)` — `ORIG.F90` 804–865.
  - `solve_moisture(...) -> (ten_q, dqsfc, xkzq)` — `ORIG.F90` 875–1002 (uses `ndiff` RHS via `tridiagonal_solve`).
  - `solve_momentum(...) -> (ten_u, ten_v, dusfc, dvsfc, xkzm)` — `ORIG.F90` 1006–1091.
  Each assembles `ad/au/al/f*`, calls `tridiagonal_solve`, recovers tendencies (`rdt = 1/(2*dt)`). Fixture-`vertdiff` keys: `ten_t, ten_u, ten_v, ten_q, dusfc, dvsfc, dtsfc, dqsfc, kpbl1d`.

**Translation notes:** matrix assembly uses `dtodsd=dt2/del`, `dtodsu`, `dsig`, `rdz`, the `pblflg & k<kpbl` counter-gradient branch, the `entfac<4.6` entrainment-K branch, and the surface row (`ad(i,1)`, `f1(i,1)` incl. `hfx`/`qfx`/`ust` terms). `dt2 = 2*dt`. The momentum surface row uses `wspd1`/`wspd`. **Omit** all `dtend`/`lssav` blocks.

- [ ] **Step 1: Write the failing test** over all 5 scenarios asserting `ten_t, ten_u, ten_v, ten_q, dusfc, dvsfc, dtsfc, dqsfc` and `kpbl1d` (integer).
- [ ] **Step 2: Run — expect fail.** → FAIL.
- [ ] **Step 3: Implement** the three solvers translating the cited ranges; pack RHS into `(im,km,nrhs)` for `tridiagonal_solve` (heat nrhs=1, moisture nrhs=ndiff, momentum nrhs=2 with u,v).
- [ ] **Step 4: Run — expect pass.** → PASS.
- [ ] **Step 5: Commit.**
```bash
git add climt/_components/ysu/_port/vertdiff.py tests/test_ysu_vertdiff.py
git commit -m "feat: ysu vertical-diffusion solve and tendency recovery"
```

### Task 13: Orchestrator + end-to-end validation

**Files:**
- Create: `climt/_components/ysu/_port/ysuvdif.py`
- Create: `tests/test_ysu_endtoend.py`

**Interfaces:**
- Produces: `ysuvdif_run(inputs..., params=YSU_DEFAULTS) -> dict` with keys `ten_t, ten_u, ten_v, ten_q, hpbl, kpbl1d, dusfc, dvsfc, dtsfc, dqsfc`. Calls `compute_thermo → compute_pbl_height → compute_entrainment → compute_diffusivity → solve_heat → solve_moisture → solve_momentum`. Signature mirrors the ported subset of `ORIG.F90`'s `ysuvdif_run` (no CCPP plumbing). All arrays `(cols, levels)`, BTT.

- [ ] **Step 1: Write the failing test.** `tests/test_ysu_endtoend.py`:
```python
import pytest
from tests.ysu_helpers import load_inputs, load_stage, assert_close
from climt._components.ysu._port.ysuvdif import ysuvdif_run

SCEN = ["unstable", "stable", "cloudy", "ocean", "multitracer"]

@pytest.mark.parametrize("scen", SCEN)
def test_endtoend(scen):
    inp = load_inputs(scen); ref = load_stage(scen)
    out = ysuvdif_run(inp)            # helper unpacks dict → args
    for f in ["ten_t","ten_u","ten_v","ten_q","dusfc","dvsfc","dtsfc","dqsfc","kpbl1d"]:
        assert_close(f, out[f], ref[f])
    assert_close("hpbl", out["hpbl"], load_stage(scen)["hpbl"])
```

- [ ] **Step 2: Run — expect fail.** → FAIL.
- [ ] **Step 3: Implement** the orchestrator (thread stage dicts through; assemble the `ysuvdif_run(inp)` dict-unpacking convenience used by the test).
- [ ] **Step 4: Run — expect pass.** → PASS for all 5 scenarios.
- [ ] **Step 5: Commit.**
```bash
git add climt/_components/ysu/_port/ysuvdif.py tests/test_ysu_endtoend.py
git commit -m "feat: ysu orchestrator and end-to-end validation"
```

---

## MILESTONE 3 — climt components

### Task 14: `bind(C)` Fortran wrapper

**Files:**
- Create: `climt/_components/ysu/_capi/ysu_capi.F90`

**Interfaces:**
- Produces (C ABI): `void ysu_run_c(int im, int km, int ntrac, int ndiff, int ntcw, int ntiw, int ntoz, int ntqv, double dt, double* karman, ...all input arrays..., double* ten_t, ...outputs...)`. Internally: receives C row-major `(cols, levels)` pointers, presents them to `ysuvdif_run` with correct shape, reverses the level axis (TTB→BTT) **by index** when copying into Fortran work arrays (document the chosen direction explicitly), and wraps the column loop work in `!$omp parallel do`. Calls the unmodified `ysuvdif.F90`'s `ysuvdif_run` with dummy CCPP args (`errmsg`, `errflg`, `.false.` flags, absent `dtend`).

- [ ] **Step 1: Write `ysu_capi.F90`** with `iso_c_binding`, `bind(C, name="ysu_run_c")`. Map each C pointer to a Fortran array via `c_f_pointer`. Allocate BTT work copies, fill by reversing axis-1 index (`work(:, k) = cin(:, km+1-k)`), call `ysuvdif_run`, reverse outputs back. Add `!$omp parallel do` over `i` where the wrapper does per-column pre/post work.
- [ ] **Step 2: Syntax-compile.**
Run: `gfortran -c -fopenmp -ffree-line-length-none -fdefault-real-8 -I climt/_components/ysu/_capi climt/_components/ysu/_capi/ysu_capi.F90 -o /tmp/capi.o` (after building `machine.o`, `ysuvdif.o`).
Expected: compiles.
- [ ] **Step 3: Commit.**
```bash
git add climt/_components/ysu/_capi/ysu_capi.F90
git commit -m "feat: bind(C) fortran wrapper for ysu"
```

### Task 15: CFFI build

**Files:**
- Create: `climt/_components/ysu/_capi/build_ysu_cffi.py`
- Modify: `setup.py` (invoke the CFFI builder + link the Fortran objects with `-fopenmp -lgfortran`)

**Interfaces:**
- Produces: importable extension `climt._components.ysu._capi._ysu` exposing `lib.ysu_run_c` and `ffi`.

- [ ] **Step 1: Write `build_ysu_cffi.py`** using out-of-line API mode: `ffibuilder.cdef("void ysu_run_c(...);")` (the exact signature from Task 14), `ffibuilder.set_source("climt._components.ysu._capi._ysu", '#include "ysu_capi.h"', extra_objects=[machine.o, ysuvdif.o, ysu_capi.o], extra_link_args=["-fopenmp","-lgfortran"])`. Provide a tiny `ysu_capi.h` declaring `ysu_run_c`. Compile the three `.o` first (reuse the Makefile, without instrumentation) or compile them in the builder.
- [ ] **Step 2: Build the extension.**
Run: `python climt/_components/ysu/_capi/build_ysu_cffi.py`
Expected: `_ysu.*.so` produced; `python -c "from climt._components.ysu._capi import _ysu; print(_ysu.lib)"` works.
- [ ] **Step 3: Wire into `setup.py`** so `pip install -e .` builds it (follow the existing Cython/extension pattern in `setup.py`; add the CFFI builder to `cffi_modules` or a custom build step).
- [ ] **Step 4: Commit.**
```bash
git add climt/_components/ysu/_capi/build_ysu_cffi.py climt/_components/ysu/_capi/ysu_capi.h setup.py
git commit -m "feat: cffi build for ysu fortran wrapper"
```

### Task 16: `YSUPython` component

**Files:**
- Create: `climt/_components/ysu/pure_python_component.py`
- Modify: `climt/_components/ysu/__init__.py` (export `YSUPython`)
- Modify: `climt/_components/__init__.py` and `climt/__init__.py` (export `YSUPython`)
- Create: `tests/test_ysu_components.py`

**Interfaces:**
- Produces: `YSUPython(ImplicitTendencyComponent)` with `input_properties`/`diagnostic_properties`/`tendency_properties` (model after `EmanuelConvection` in `climt/_components/emanuel/component.py`; tendencies for `air_temperature`, `specific_humidity`, `eastward_wind`, `northward_wind`; diagnostics `atmosphere_boundary_layer_thickness`, PBL top index). `array_call(self, raw_state, timestep)` flips TTB→BTT (`[:, ::-1]`), pulls constants via `get_constant`, scheme params from `__init__` kwargs (defaults = `YSU_DEFAULTS`), calls `ysuvdif_run`, flips outputs back.

- [ ] **Step 1: Write the failing test.** `tests/test_ysu_components.py`:
```python
import numpy as np
from datetime import timedelta
import climt
from climt import get_default_state

def test_ysu_python_runs_single_column():
    comp = climt.YSUPython()
    state = get_default_state([comp], grid_state=climt.get_grid(nx=1, ny=1, nz=30))
    tend, diag = comp(state, timedelta(seconds=300))
    assert tend["air_temperature"].dims[-1] == "mid_levels"
    assert np.all(np.isfinite(tend["air_temperature"].values))
    assert "atmosphere_boundary_layer_thickness" in diag
```

- [ ] **Step 2: Run — expect fail.** → FAIL (AttributeError: `YSUPython`).
- [ ] **Step 3: Implement** `YSUPython` (mirror Emanuel's structure; map sympl names → `ysuvdif_run` inputs; register `von_karman_constant` via `set_constant` in `__init__` if `get_constant` raises). Export from the three `__init__.py` files.
- [ ] **Step 4: Run — expect pass.** → PASS.
- [ ] **Step 5: Commit.**
```bash
git add climt/_components/ysu tests/test_ysu_components.py climt/_components/__init__.py climt/__init__.py
git commit -m "feat: YSUPython climt component"
```

### Task 17: `YSU` (Fortran) component

**Files:**
- Create: `climt/_components/ysu/component.py`
- Modify: `__init__.py` files (export `YSU`)
- Modify: `tests/test_ysu_components.py` (add YSU run + parity test)

**Interfaces:**
- Produces: `YSU(ImplicitTendencyComponent)` — identical properties to `YSUPython`; `array_call` builds the C-contiguous input arrays and calls `_ysu.lib.ysu_run_c` (direction handled in Fortran), returns the same tendencies/diagnostics.

- [ ] **Step 1: Write the failing parity test** (append to `tests/test_ysu_components.py`):
```python
import pytest
@pytest.mark.skipif(not _has_ysu_ext(), reason="ysu CFFI ext not built")
def test_fortran_vs_python_parity_single_column():
    from datetime import timedelta
    import climt
    state = climt.get_default_state(
        [climt.YSU()], grid_state=climt.get_grid(nx=1, ny=1, nz=30))
    tf, df = climt.YSU()(state, timedelta(seconds=300))
    tp, dp = climt.YSUPython()(state, timedelta(seconds=300))
    for k in tf:
        np.testing.assert_allclose(tp[k].values, tf[k].values, rtol=1e-8, atol=1e-12)
```
(`_has_ysu_ext` tries importing `_ysu`; skip if missing.)

- [ ] **Step 2: Run — expect fail.** → FAIL (AttributeError: `YSU`).
- [ ] **Step 3: Implement** `YSU.array_call` calling `_ysu.lib.ysu_run_c` with `ffi.cast` pointers to contiguous float64 arrays; assemble outputs into tendency/diagnostic dicts.
- [ ] **Step 4: Run — expect pass.** Parity within `rtol=1e-8` single-column.
Run: `pytest tests/test_ysu_components.py -v`
Expected: PASS (or skip if ext unbuilt in CI).
- [ ] **Step 5: Commit.**
```bash
git add climt/_components/ysu tests/test_ysu_components.py climt/_components/__init__.py climt/__init__.py
git commit -m "feat: YSU fortran-wrapped climt component + parity test"
```

### Task 18: Hierarchical parity (RCE / aquaplanet)

**Files:**
- Create: `tests/test_ysu_hierarchical.py`

**Interfaces:**
- Consumes: `YSU`, `YSUPython`, and other climt components for a column model.
- Produces: multi-step parity tests in a radiative-convective column (RCE) and a small aquaplanet, asserting state divergence between `YSU` and `YSUPython` stays within tolerance over N steps.

- [ ] **Step 1: Write the test** — build an RCE column model (radiation + convection + surface + the PBL component), step both variants for ~100 steps from the same initial state, assert `max|T_python − T_fortran|` stays `< 1e-4 K` (tolerance set empirically; tighten after first run). Add a coarse aquaplanet variant (e.g. `nx=8, ny=4`) stepped fewer times.
- [ ] **Step 2: Run.**
Run: `pytest tests/test_ysu_hierarchical.py -v`
Expected: PASS (skip if CFFI ext unbuilt). Record achieved divergence in the test as a comment.
- [ ] **Step 3: Commit.**
```bash
git add tests/test_ysu_hierarchical.py
git commit -m "test: ysu hierarchical fortran-vs-python parity (RCE, aquaplanet)"
```

### Task 19: Numba parallelization pass (optional, after parity)

**Files:**
- Modify: `climt/_components/ysu/_port/*.py`

- [ ] **Step 1:** Add `parallel=True` to the core `@njit` functions and switch the column `for i in range(im)` loops to `for i in prange(im)`. Keep the validated serial version reachable (e.g. an env flag) as the oracle.
- [ ] **Step 2: Re-run all M2 tests** — `pytest tests/test_ysu_*.py -v` — to confirm `prange` did not change results.
- [ ] **Step 3: Commit.**
```bash
git add climt/_components/ysu/_port
git commit -m "perf: numba prange over columns in ysu port"
```

---

## Self-review notes (for the executor)

- **Spec coverage:** thermo→pbl→entrainment→diffusivity→vertdiff→orchestrator (Tasks 8–13) cover `ysuvdif_run`'s physics; tridiagonal unification (Task 7) covers `tridin_ysu`+`tridi1n`; components + CFFI wrapper (Tasks 14–17) cover the two-component design; validation layers covered by M1 fixtures + M2 per-stage tests + M3 hierarchical tests. CCPP plumbing intentionally excluded (Global Constraints).
- **`kpbl` indexing:** kept **1-based** inside the port (Task 9 decision) so array arithmetic matches Fortran and compares directly to the fixture; the `YSU`/`YSUPython` components expose the PBL-top index per climt's convention (document any +/−1 at the component boundary).
- **Open item:** confirm `von_karman_constant` is registered in sympl; if absent, `set_constant("von_karman_constant", 0.4, "dimensionless")` in component `__init__` (Task 16).
- **Tolerances** are starting points; record achieved per-field tolerances and tighten where possible.
```
