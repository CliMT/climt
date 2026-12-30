=============
climt-fortran
=============

Compiled Fortran extensions for `climt <https://github.com/CliMT/climt>`_.

This package holds the five compiled modules that climt's Fortran-backed
components use: ``_emanuel_convection`` (``EmanuelConvection``),
``_rrtmg_lw`` (``RRTMGLongwave``), ``_rrtmg_sw`` (``RRTMGShortwave``),
``_socrates`` (``SocratesLongwave``, ``SocratesShortwave``) and ``_ysu`` (the
YSU boundary-layer scheme).
It has no user-facing API of its own: climt finds and loads these modules
itself.

Installing
----------

Most users never install this package directly. ``pip install climt`` pulls it
in as a dependency on every platform that has pre-built wheels. Without it,
climt still imports and every pure-Python component works; the components
above raise ``climt.FortranUnavailableError`` explaining how to install it.

``climt.has_fortran_extensions()`` tells you whether the extensions loaded.

The first time climt uses Emanuel convection, RRTMG or SOCRATES after
climt-fortran is installed or upgraded, numba compiles the small wrappers that
call the Fortran code, which takes a few seconds; a line such as ``climt-fortran:
compiling the RRTMG longwave wrapper (this happens once after install; later
runs load it from cache)`` on stderr says so. numba caches the result, so
later runs start straight away.

Building from source
--------------------

You need ``gfortran``, a C compiler and ``make``. From a climt checkout::

    pip install ./fortran

or, for development, an editable install that builds the extensions in place::

    pip install -e ./fortran

``setup.py`` first builds the static Fortran libraries in ``_lib/`` with
``make``, then builds the cffi modules (``_cffi_build.py``) against them; no
Cython is needed.

To run the tests of a compiled install, use
``CLIMT_REQUIRE_FORTRAN=1 pytest fortran/tests``. The speed gates against the
1.0 Cython timings are skipped by default, because those timings were recorded
on one machine; maintainers run them with ``CLIMT_SPEED_GATES=1`` on their own
machine before tagging a release.
The compilers can be chosen with ``FC`` and ``CC`` and the optimisation flags
with ``CLIMT_OPT_FLAGS`` (default ``-O3``). On macOS the build looks for a
Homebrew ``gcc`` if ``FC`` and ``CC`` are not set; with Homebrew gcc you may
also need ``export SDKROOT="$(xcrun --show-sdk-path)"``.

The stub
--------

Setting ``CLIMT_FORTRAN_STUB=1`` builds a stub instead: a pure-Python
``py3-none-any`` wheel containing the Python wrappers in ``climt_fortran/``
but none of the compiled ``_*_cffi`` modules. It needs no compilers, and
needs neither cffi nor numpy at run time (the build still installs cffi, a
build requirement)::

    CLIMT_FORTRAN_STUB=1 pip install ./fortran

It satisfies climt's dependency on platforms where the extensions cannot be
built. climt reports it as a stub, and Fortran-backed components raise
``climt.FortranUnavailableError`` explaining how to build from source.

Licences
--------

The package itself is distributed under climt's BSD licence. The Fortran
sources under ``_lib/`` keep their original licences and copyright notices:

* RRTMG longwave, copyright Atmospheric & Environmental Research, Inc.:
  ``_lib/rrtmg_lw/LICENSE-RRTMG_LW``. Its notice allows use, copying and
  distribution as long as the software is not sold.
* RRTMG shortwave, Atmospheric & Environmental Research, Inc., BSD 3-Clause
  licence: ``_lib/rrtmg_sw/LICENSE-RRTMG_SW``.
* The Mersenne Twister in both: ``_lib/rrtmg_lw/LICENSE-MERSENNE-TWISTER``.
* SOCRATES 25.11, BSD 3-Clause licence, British Crown Copyright 1990-2025, Met
  Office: ``_lib/socrates/COPYRIGHT.txt``.
* The YSU scheme, from ccpp-physics, Apache License 2.0: ``_lib/ysu/LICENSE``
  and ``_lib/ysu/LICENSE-APACHE-2.0``.
* The convection scheme CONVECT 4.3c, by Kerry Emanuel. Its author offers it
  for download at https://emanuel.mit.edu/FORTRAN-subroutine-convect; neither
  the source nor that page states a licence.

A wheel has no ``_lib/``. It carries these licence files, and climt's own
(``LICENSE-CLIMT``), in its ``climt_fortran-<version>.dist-info`` directory,
which is installed next to the package.

Changes in 2.2.0
----------------

* Wheels for Python 3.13, 3.14 and 3.15 too.
* SOCRATES runs on OpenMP threads (``OMP_NUM_THREADS``, as RRTMG does), over blocks
  of 32 columns. The number of threads does not change the results; against 2.1.0
  the blocks change them by round-off.

Changes in 2.1.0 (27 December 2026)
-----------------------------------

* Added ``_ysu``, the YSU boundary-layer scheme of ccpp-physics, with its
  cloud-top mixing as an argument.

Changes in 2.0.0 (never released on its own; part of 2.1.0)
-----------------------------------------------------------

* Cython is gone: the modules are built with cffi, and building from source
  no longer needs Cython. ``INTERFACE_VERSION`` is now 2.
* Added ``_socrates`` wrapping the Met Office SOCRATES 25.11 radiation scheme
  (RUNES) with opaque spectrum/McICA handles, cached numba kernel wrappers
  for longwave and shortwave transfer (with GIL released), and serial
  execution due to implicit-``SAVE`` error status variables in the vendored
  upstream sources.
* ``_simple_physics`` and ``_dcmip`` were removed; climt now has numba
  versions of ``SimplePhysics`` and ``DcmipInitialConditions``.
* numba is a run-time dependency. The wrappers call Fortran from numba
  kernels, compiled once per install with numba's bundled LLVM (no system
  compiler needed) and cached; the first compile is announced by a one-line
  notice on stderr.
* RRTMG longwave and shortwave calls now release the GIL; Emanuel convection
  calls still hold it. climt-fortran is not thread-safe: do not call one
  module from two threads at once.
* Emanuel ``convect`` now accepts arrays in any memory layout (1.0 required
  C-contiguous arrays).
* RRTMG shortwave now raises an error if called before
  ``initialise_rrtm_radiation``.
* Solar variability arrays passed to the shortwave module are now validated.
* Strided ``facular_sunspot_ampl`` input now works (1.0 misread it).
