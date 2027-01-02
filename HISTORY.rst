=======
History
=======

Unreleased
----------

* **Moved** — the docs site, its figure scripts and its tests are in their own repository,
  https://github.com/CliMT/climt-docs. The address https://climt.github.io/climt/ does not change.
  ``make docs``, ``servedocs``, ``experiments`` and ``experiments-check`` are gone from climt's Makefile.
* **Added** — ``examples/simcloud_test/amip_runs.py --radiation socrates``: the JAX AMIP's physics
  (``examples/amip/physics.py``, as ``--radiation cork``) with SOCRATES's GA9 shortwave and
  longwave (maximum-random overlap) in place of CORK's radiation and ``CorkCloudOptics``, so a
  SOCRATES run differs from a CORK run in the radiation alone. ``make_physics`` takes
  ``radiation="cork"`` or ``"socrates"``; the CORK physics and the JAX driver do not change.

v.1.0.0
-------

Changes since 0.31.0. Every change in full, with the numbers behind it, is in
``HISTORY-1.0-details.rst``.

What you have to change
~~~~~~~~~~~~~~~~~~~~~~~

* **Python and packages.** Python 3.11 or newer and sympl 0.5.2 or newer. climt itself is pure Python;
  the Fortran radiation and convection are in ``climt-fortran`` (2.2 or newer), which pip installs with
  it (not in Pyodide). ``climt.list_components()`` says what can run and what is missing, and a component that
  cannot run raises ``climt.FortranUnavailableError``. Optional parts: ``climt[numba]``,
  ``climt[jax]``, ``climt[io]``, ``climt[lbl]``.
* **Renamed quantities.**

  - ``zenith_angle`` is ``solar_zenith_angle``;
  - ``eastward_wind_stress`` and ``northward_wind_stress`` are ``surface_downward_eastward_stress`` and
    ``surface_downward_northward_stress``;
  - ``sea_water_density`` is gone: ``SlabSurface`` reads ``surface_material_density`` over sea and land;
  - ``SecondBEST``'s ``surface_drag_coefficient_for_heat`` and ``surface_drag_coefficient_for_momentum`` now
    end in ``_in_air``, as elsewhere.

* **Physical constants are not keywords.** They come from sympl's registry (``set_constant``, or a planet
  profile). Gone: ``von_karman_constant`` of ``SimpleBoundaryLayer`` and ``specific_latent_heat_of_water`` of
  ``BucketHydrology``.
  ``SimplePhysics``, ``GrayLongwaveRadiation`` and ``DryConvectiveAdjustment`` read their constants when
  they are built: build a new one after changing a constant.
* **Drag, soil and albedo are components**, given to their parent as ``diagnostics=[...]``. So these
  keywords are gone: ``roughness_length`` of ``SimpleBoundaryLayer`` (it reads
  ``surface_roughness_length``, now in m), ``bulk_coefficient`` of ``BucketHydrology`` (use
  ``ConstantDrag``), the four drag coefficients of ``SimplePhysics`` (now ``ReedJablonowskiDrag``'s), and
  ``soil_type``, ``num_soil_layers``, ``soil_properties``, ``albedo``, ``surface_layer``, ``fluxes`` and
  ``subsurface`` of ``SecondBEST``. ``SecondBEST`` steps cells whose ``area_type`` is ``land``, not
  ``land_ice``, and its 2 m and 10 m diagnostics are now ``SurfaceLayerDiagnostics``'s.
* **``SlabSurface`` has no Ekman option** (``include_ekman``). Prescribe
  ``ocean_heat_transport_convergence``, or use ``CodronOcean`` for wind-driven transport.
* **Planet profiles.** ``[condensible] species`` takes sympl's names (``water``, ``methane``,
  ``carbon_dioxide``), constants are named after the species (``density_of_liquid_methane``), and
  ``triple_point_pressure_of_<species>`` is required. Gas amounts go in ``[composition]`` and the orbit in
  ``[orbit]``. An old profile is refused with a message.
* **Model top.** It belongs to the grid, ``get_grid(p_toa_in_Pa=...)``. The constant
  ``top_of_model_pressure`` is gone.
* **Default states.** ``get_default_state`` sizes the radiation bands from the components it is given, and
  raises if they disagree. Pass it every radiation component of the run.

Results that change
~~~~~~~~~~~~~~~~~~~

An Earth run repeated with 1.0 does not give the numbers of 0.31.0. The largest causes:

* **CORK shortwave.** ``earth_low_res_sw`` is a new table with H2O, CO2, O3, O2 and CH4 (it had only
  H2O). On six cloudy snapshots of an AMIP run the air absorbs 18 W m^-2 more sunlight in the global mean
  and the ground 11 less, each within 2 W m^-2 of RRTMG.
* **CORK longwave.** ``earth_low_res_lw`` is a new table; the old one's outgoing longwave was up to 5
  W m^-2 too low. Absorption is interpolated in its logarithm along the water axis, which makes moist
  columns less opaque. The Mars and TRAPPIST-1e tables are rebuilt; TRAPPIST-1e with 1 bar of CO2 loses 22
  W m^-2 less to space.
* **``SimpleBoundaryLayer``** mixes dry static energy, not temperature, so a mixed layer is dry adiabatic
  and moist convection above it can start. ``diffuse="temperature"`` is the old scheme.
* **Land.** Bare soil reflects twice as much in the near infrared as in the visible (it had the sea's
  0.06). The bucket evaporates about 10 % less for a given latent heat flux, since it uses the same latent
  heat as the rest of climt. Boundary layers over ``SecondBEST`` use its roughness length, 0.01 m.
* **Constants.** Ice melts at 273.15 K (was 273.0), sea water has a density of 1026 kg m^-3 and a heat
  capacity of 3991.87 J kg^-1 K^-1, and Emanuel's convection uses the same constants of water as the rest
  of climt. Earth's rotation rate is 7.292115e-5 s^-1.
* **Titan.** Methane's latent heat, saturation curve and freezing are derived from measured properties, and
  condensation, boundary layers and simple physics follow the planet's condensible. They treated Titan's
  methane as water. Emanuel's fall speeds are scaled to the planet's gravity and air.

New
~~~

*Radiation*

* ``SocratesLongwave`` and ``SocratesShortwave``: the Met Office's SOCRATES 25.11, with spectral files for
  Earth, and for TRAPPIST-1e and Mars downloaded on first use. Runs on OpenMP threads.
* CORK: ``earth_lw`` (now the default longwave table) and ``earth_sw``, with the common greenhouse gases at the
  amounts in the state; ``earth_high_res_lw``, downloaded on first use; and ``CorkCloudOptics`` for clouds.
* ``LineByLineLongwaveRadiation`` and ``climt.lbl``: clear-sky spectra line by line from HITRAN, to look at
  and to check other schemes against (``climt[lbl]``).
* ``python -m scripts.spectral`` in the repository builds CORK tables and SOCRATES spectral files from one
  recipe, and searches for the best bands.
* ``KeplerInstellation``: the star's position and distance for any planet with an orbit; ``planet_day``,
  ``planet_year`` and ``planet_date``.

*Clouds, condensation and convection*

* ``SimCloud`` (diagnostic clouds), ``GrundnerCloudCover``, ``SundqvistCondensation`` (prognostic cloud water
  and ice), ``HuangCondensation`` (condensation to liquid and ice) and ``InCloudWaterPath``.
* Emanuel's convection moves every tracer registered with ``sympl.register_tracer``, can detrain cloud
  condensate (``detrain_condensate=True``), and in ``EmanuelConvectionPython`` has a mass-flux closure that does
  not weaken at long timesteps (``mass_flux_closure="implicit"``).

*Surfaces and boundary layers*

* ``CoupledSurface``: runs sea, land, land ice and sea ice together, each on its own cells and interval, so that
  the air and the surface exchange the same heat and water. An opt-in mode is implicit in the air's response too.
* ``CodronOcean``: a two-layer ocean with wind-driven and eddy heat transport.
* ``ThicknessDistributionSeaIce``: sea ice with a distribution of thickness in every cell.
* ``LandIceSurface`` for ice sheets, and ``implicit_surface_flux=True`` for ``SeaIce`` and ``LandIce``.
* ``StableBoundaryLayer`` (Louis 1979, by Shijil Amin), for night sides and polar winters. It and
  ``SimpleBoundaryLayer`` mix registered tracers.
* Drag laws (``LouisDrag``, ``FriersonDrag``, ``ReedJablonowskiDrag``, ``SurfaceLayerDrag``, ``ConstantDrag``), soil
  and albedo (``SoilProperties``, ``BareSoilAlbedo``, ``MonthlyAlbedo``), and ``SurfaceLayerDiagnostics`` for 2 m and
  10 m values.

*Running models*

* ``build_column_model`` compiles a list of components into one fast column model, with numba or JAX.
  ``Scenarios`` runs many columns with different inputs and parameters at once.
* ``build_gcm`` compiles climt's physics with the GFS dynamical core in JAX. It needs
  ``gfs_dynamical_core`` 0.3.6 or newer.
* JAX versions of the convection, condensation, clouds, CORK radiation, boundary layer, land, land ice and ocean
  components. They can be differentiated with respect to the state and to tunable parameters.
* ``climt.io``: one declaration of a run's output (means, extremes, pressure levels, your own steps), written to
  zarr and parquet, with checkpoints and restarts (``climt[io]``).
* ``SimplePhysics`` and ``DcmipInitialConditions`` need no Fortran, so they run in the browser.
* Examples: Earth, Titan and TRAPPIST-1e aquaplanets from one list of components (``examples/aquaplanet``), and
  Earth with observed sea surface temperature (``examples/amip``, ``examples/simcloud_test``).

Fixed
~~~~~

* ``GridScaleCondensation``: ``precipitation_amount`` had the wrong sign and was 1000 times too small, and a dry
  layer near the model top could gain water.
* ``SecondBEST``: ``evaporation_rate`` was about 800 times too large. Its heat fluxes were right.
* ``SlabSurface`` with ``include_ekman=True`` added the Ekman heating again at every step, if its diagnostics were
  merged into the state.
* ``SimplePhysics`` with its internal sea surface temperature: ``simulate_cyclone`` did the opposite of what it said,
  and the other profile took latitude in degrees for radians.
* ``DcmipInitialConditions(add_perturbation=1)`` gave no perturbation; only ``True`` did.
* ``RRTMGShortwave``: two instances with different solar constants both used the last one built.
* ``atmosphere_convective_available_potential_energy`` from Emanuel's convection is CAPE, in J kg^-1. It was
  another sum, in K.
* ``CorkShortwaveRadiation`` with the tables of Titan and TRAPPIST-1e had half the sunlight it should.
* ``CorkLongwaveRadiation`` raises when its result is not finite, instead of returning NaN.

Known issues
~~~~~~~~~~~~

* The land mask marks Antarctic ice shelves as open sea (`#283 <https://github.com/CliMT/climt/issues/283>`_).
* ``SeaIce`` and ``LandIce`` do not set the near-infrared albedo, so ice and snow keep the sea's 0.06 there
  (`#249 <https://github.com/CliMT/climt/pull/249>`_).
* ``CorkLongwaveRadiation`` does not report clear-sky fluxes
  (`#259 <https://github.com/CliMT/climt/issues/259>`_).

v.0.31.0
--------

* **New docs section** — *A Modelling Tour of the Climate System*
  (``docs/modelling-tour/``), six in-browser pages supplying the computational
  half of the EC2213 course notes. Each page prescribes a profile and asks
  CORK's per-band diagnostics what it makes of it — the OLR spectrum behind a
  single emissivity, the window's real width, the weighting function and its
  per-band radiating levels, the analytic gray solution validated and then
  broken, the forcing per CO₂ doubling, and the water vapour feedback with the
  runaway limit. No time integration anywhere: single component calls and
  parameter sweeps only. The pages' computational core lives in importable
  Python under ``docs/modelling-tour/_tour/`` and is exercised natively by
  ``tests/test_modelling_tour.py`` — on both the 56-band table pages 1-3 run on
  and the shipped 14-band fallback — so nothing on a page is unguarded by a
  test.

* **Fix** — the live RCE walkthrough (``docs/radiative-transfer/09-live-rce.qmd``)
  now draws its profiles on a logarithmic pressure axis. On the linear axis the
  entire upper atmosphere was crushed into the top sliver of the panel, so the
  skin temperature the surrounding text discusses was not actually visible; the
  text also claimed an isothermal top for the non-grey column, which keeps
  cooling to the model lid, and now says so.

* **New feature** — ``CorkLongwaveRadiation`` takes a ``diffusivity_factor``
  constructor argument, so the two-stream diffusivity ``D`` in
  ``trans = exp(-D * tau)`` is settable per component. The default is unchanged
  at the Elsasser value 1.66; the EC2213 notes derive their equations with
  ``D = 2``, which the gray-equilibrium page needs to reproduce them exactly.
  The default also lives on the class, so a component pickled under an earlier
  climt still resolves it after unpickling here rather than raising
  ``AttributeError`` from ``array_call``.

* **New data** — the ``tour_gray_lw`` correlated-k table: single band, constant
  ``k``, calibrated at ``D = 2`` to a diffusivity-scaled column optical depth of
  ``tau_inf = 4``. ``scripts/generate_gray_default_table.py`` gains a
  ``--diffusivity`` flag (the calibration target is
  ``D * sum(k * m) == --total-optical-depth``, so it must match the ``D`` the
  component runs with) and now resolves ``--output`` by full path rather than by
  basename, so it can write outside the package data directory.

* **Performance** — ``load_k_table`` now materialises ``.npz`` correlated-k
  tables into a plain dict instead of returning numpy's lazy ``NpzFile``.
  An ``NpzFile`` re-inflates the requested array out of the zip archive on
  every ``__getitem__``, and the CORK components index the table several
  times per call, so table decompression dominated every radiation step
  (~15 ms per ``k_coefficients`` read for ``earth_low_res_lw``). Measured on
  one reference machine at nz=18, single column:
  ``CorkLongwaveRadiation`` 57.4 -> 3.6 ms/call with numba and 89.5 -> 36.8
  ms/call with ``NUMBA_DISABLE_JIT=1`` (the Pyodide/browser path);
  ``CorkShortwaveRadiation`` 12.2 -> 5.0 ms/call. Outputs are bitwise
  unchanged. The cost moves to a one-time ~18 ms at load, and the loaded
  table now holds every array in memory (~3 MB for ``earth_low_res_lw``).
  ``.nc`` tables already returned a dict, so both backends are now
  consistent; the reads also happen inside the ``importlib_resources``
  ``as_file`` block, which fixes a latent failure for zipped installs where
  the extracted temp file is removed on block exit.

v.0.30.0
--------

* **Behaviour change** — ``BucketHydrology`` surface fluxes were missing
  their air-density factors and are now dimensionally correct. The bulk
  formulae are built from one evaporative mass flux
  ``E = beta * rho * c_D * U * (q_s - q_a)``, with ``rho`` the density at
  the lowest model level from the ideal gas law. Consequences:

  - ``surface_upward_sensible_heat_flux`` gains ``rho * c_p`` and is
    about 1200x larger (it was ~0.05 W m^-2 where tens of W m^-2 are
    physical).
  - ``surface_upward_latent_heat_flux`` gains ``rho`` and is about 1.2x
    larger.
  - ``evaporation_rate``, declared ``m s^-1``, is now the
    liquid-water-equivalent depth rate ``E / rho_water`` and is about
    830x smaller. Previously it returned metres per day rather than
    millimetres per day, draining the default 0.15 m bucket in roughly
    90 minutes.

  Soil-moisture and surface-temperature evolution therefore change for
  any run with non-zero wind. ``air_pressure`` (``[mid_levels, *]``,
  ``Pa``) is a new required input. The cached regression outputs are
  unaffected because their default state has zero wind, which zeroed
  both fluxes regardless; ``tests/test_bucket_fluxes.py`` now covers the
  flux magnitudes directly.
* climt now publishes a **pure-Python wheel** (``py3-none-any``) to PyPI
  alongside the compiled platform wheels. It carries no Fortran/Cython
  extensions, so the components that need them raise a clear error on use
  (``climt.has_fortran_extensions()`` reports availability), but the rest of
  the package — including the CORK correlated-k radiation scheme — works
  anywhere Python runs, including in the browser under Pyodide. pip continues
  to prefer the compiled wheel wherever one is published for your platform.
* **Windows binaries are no longer built, tested or published.** The
  Windows CI job and the Windows release job (which uploaded a separate
  mingw-built wheel to PyPI) have both been removed. Windows users now
  install the pure-Python wheel described above: it needs no compiler,
  but the Fortran-backed components raise on use — check with
  ``climt.has_fortran_extensions()``. Building from source on Windows
  may still work but is unsupported; WSL is the recommended route for
  the compiled components. Linux (x86_64) and macOS (Apple silicon)
  compiled wheels are unaffected.
* New land-surface physics: ``BucketHydrology`` gains an optional
  two-layer (deep + shallow) mode via ``num_layers=2``, adding
  ``deep_soil_moisture_content`` / ``deep_soil_temperature`` stores and
  ``runoff_rate`` diagnostics. The ``num_layers=1`` default is
  unchanged (bit-for-bit). A stray hardcoded soil-moisture clamp that
  ignored the configured ``soil_moisture_max`` was also fixed.
* New component ``SecondBEST``: a modular, intermediate-complexity BEST
  land-surface model built as a thin ``Stepper`` orchestrator over five
  swappable process objects (``SoilProperties``, ``SurfaceAlbedo``,
  ``SurfaceLayer``, ``SurfaceFluxes``, ``SubsurfaceTransport``), each
  with a ``Best*`` default. Adds a ``soil`` vertical grid, soil-profile
  state quantities, and registers the ``von_karman_constant``.
  ``SecondBEST`` also emits stability-consistent screen-level
  diagnostics on land columns (``air_temperature_at_2m``,
  ``specific_humidity_at_2m``, ``eastward_wind_at_10m``,
  ``northward_wind_at_10m``), interpolated between the surface and the
  lowest model level using the surface layer's own stability profile.
* New components for ocean/ice surface physics: ``LandMask``,
  ``SeaIce``, ``LandIce`` and ``DataOcean``, plus a slab-ocean q-flux
  (prescribed ``ocean_heat_transport_convergence``) and optional Ekman
  heat-transport convergence in ``SlabSurface`` (``include_ekman``).
* ``SlabSurface``: when ``include_ekman=True``, the
  ``ocean_heat_transport_convergence`` diagnostic now reports the TOTAL
  ocean heat-transport convergence actually applied to sea cells
  (prescribed q-flux + Ekman), not just the prescribed input. The
  Ekman-only breakdown is still available separately as
  ``ekman_heat_transport_convergence``. With the default
  ``include_ekman=False``, Ekman is zero and this diagnostic is
  unchanged from prior releases.
* **Deprecated:** ``IceSheet`` is deprecated in favor of the new
  ``SeaIce`` (owns ``area_type == "sea_ice"``) and ``LandIce`` (owns
  ``area_type in ("land", "land_ice")``) components. ``IceSheet`` is
  now a thin dispatching shim over ``SeaIce``/``LandIce`` kept only for
  backward compatibility, and emits a ``DeprecationWarning`` on
  construction. Its numerical output is **not** bit-for-bit identical
  to the old monolith, even with default arguments, because
  ``SeaIce``/``LandIce`` carry deliberate defect fixes:

  * The basal boundary condition changed from a hardcoded freezing
    Dirichlet condition to a prescribed ocean-heat-flux Flux (Neumann)
    condition (``heat_flux_into_sea_water_due_to_sea_ice``).
  * Sea-ice thickness is now clamped to be non-negative.
  * Surface albedo is now configurable rather than hardcoded.
  * The ``surface_downward_heat_flux_in_sea_ice`` diagnostic is now
    produced only by the internal ``SeaIce`` instance, so it reads as
    the registered default of ``0.0`` on ``land``/``land_ice`` columns
    (previously computed uniformly across ``sea_ice``, ``land_ice``
    *and* ``land`` columns by the old monolith).
  * Columns with ``area_type == "sea"`` (owned by neither ``SeaIce``
    nor ``LandIce``) now pass ``surface_temperature`` straight through
    from the input instead of taking either sub-component's internally
    derived proxy value.

  Existing users of ``IceSheet`` should migrate to ``SeaIce`` and
  ``LandIce`` directly; see their docstrings for further detail on each
  fix.

v.0.17.0
--------

* Removed dycore to move it to independent package

v.0.16.15
---------

* Move to Github Actions tentatively finished!

v.0.16.11
---------

* New component BucketHydrology that implements Manabe first generation land model
* BucketHydrology calculates the sensible and latent heat flux within the component
* Conservation test for the component also added
* Moving CI to Github Actions

v.0.16.8
--------

* Fix timeout for all MAC builds

v.0.16.6
--------

* Prevent MAC OS builds from timing out

v.0.16.5
--------

* Fix formatting errors which prevent pypi deployment

v.0.16.4
--------

* Fix MCICA for the shortwave component of RRTMG
* Revise random number generation for MCICA
* Improvement of the user interface to control MCICA

v.0.16.3
--------

* update numpy requirement to avoid binary incompatibility error
* Fix error in documentation

v.0.16.2
--------

* Fix wheel build on Mac

v.0.16.1
--------

* Fixed issue with Mac build
* Few changes in the dry convection component. Significantly improves the performance.
* Changed logo!
* Fixed failing docs build

v0.16.0
-------

* Added some documentation for using RRTMG with McICA
* CI Testing for Mac and py37 added.
* Refactored initialisation code
* Enable the McICA version of RRTMG Longwave for consistency
  with the Shortwave component.
* Fix bugs in IceSheet
* Add tests to verify conservation of quantities
* Fix bugs in initialisation
* Fix energy conservation in surface flux scheme
* Enable the McICA version of RRTMG Shortwave,
  so that partial cloud fractions can be used.
* Add GMD example scripts to repository.
* Fix docs to reflect API changes after refactor.
* Fix wrong initialisation to use sigma values instead of pressure values
  of optical depth for GrayLongwaveRadiation

Breaking Changes
----------------

* The flux outputs of GrayLongwaveRadiation have been renamed to eliminate
  `on_interface_levels` to keep consistency with other components.
* All arrays are now 3/2d by default based on their expected dimensions.
* horizontal dimensions are now `lon`, `lat`, but inputs
  used by components remain the same (`latitude`, `longitude`).



v.0.14.8
--------

Many of the changes in this version come from changes in Sympl 0.4.0. We recommend
reading those changes in the Sympl documentation.

* Updated component APIs to work with Sympl 0.4.0
* Many components which previously required horizontal dimensions now use
  wildcard matches for column dimensions.
* Switched many print statements to logging calls.
* Fixed bugs in some components

Breaking Changes
----------------

* get_constant and set_constant have been removed, use the ones in Sympl.
* Emanuel convection scheme can no longer be set to perform dry adiabatic
  adjustment to the boundary layer. This has been implemented in a separate
  component.
* ClimtPrognostic, ClimtImplicitPrognostic, ClimtDiagnostic, ClimtImplicit have
  been removed. Use the base types in Sympl.
* State initialization has been entirely re-worked. get_default_state now takes in
  an optional grid state instead of options to do with the state grid. A function
  get_grid is provided which can create a grid state, or one can be created manually.
  A grid state is a state containing air pressure and sigma on mid and interface
  levels, as well as surface pressure.
* Replaced references to "thermal_capacity" with references to "heat_capacity" in
  component quantity names.

v.0.14.7
--------

* Fix issue with pip v10 and pandas 0.22 conflicts

v.0.14.3
--------

* Fix release issue because of pip API change

v.0.14.1
--------
* Fix appveyor fail due to pip changes

v.0.14.0
--------

* Fixed broken version numbers

v.0.12.0
--------

* new release to fix version numbers and create zenodo ID

v.0.9.4
-------

* Added attributes to inputs/outputs/ etc., to work with ScalingWrapper
  Added tests as well.
* Added tests for constants functions
* Fixed requirements to ensure this version of climt installs
  the correct versions of sympl and numpy.

v.0.9.3
-------

* Released because of a labelling issue. See 0.9.2 for details.

v.0.9.2
--------
* Updated documentation
* Cleaned up examples
* Added (*)_properties as a property to all components
* The gas constant for dry air in the Emanuel scheme is now renamed _Rdair
* RRTMG LW and SW are now OpenMP parallel
* Added Instellation component to calculate zenith angle
* Added tests to increase coverage
* New constants handling functionality added
* Travis builds now use stages
* Appveyor CI up and running
* Pre-installation of cython and numpy no longer necessary for source builds
* Added snow-ice component
* Ozone profiles do not need to be specified externally
* Now also tested on Python 3.6

Breaking Changes
----------------

* API for constants setting changed to `set_constant_from_dict` and `add_constants_from_dict`
* `GfsDynamicalCore` renamed to `GFSDynamicalCore` for consistency
* `get_prognostic_version` method of `ClimtImplicit` renamed to `prognostic_version`, and
  no longer accepts timestep as an argument. The current timestep should be set in
  `ClimtImplicit.current_time_step` during each iteration.
* `RRTMGShortwave` now uses sympl's solar constant by default instead of from fortran.

v.0.9.1
-------
* Held-Suarez and moist GCM with grey radiation work!
* Added DCMIP initial conditions, test 4 tried out.
* Dynamical core integrated now.
* BIG change in the build system. Tests pass on Mac as well
* Arrays can now have arbitrary dtype (to use qualitative, string, quantities)
* Added Emanuel Convection, surface energy balance model and ice sheet energy balance
* 2D coordinates are now supported for horizontal coordinates
* Replaced create_output_arrays() with a more general
  get_state_dict_for() and get_numpy_arrays_from_state()
  combination.
* State arrays now have coordinates
* Updated documentation
* RTD finally working, phew!
* Added RRTMG Longwave, Simple Physics
* Added helper functions to reduce boilerplate code in components

Breaking Changes
----------------

Latest
-------

* method to obtain piecewise constant prognostic has been renamed to
  :code:`piecewise_constant_version`
* Ozone profile has been modified
* Heating rate for RRTMG top-of-atmosphere is no longer manually set to zero
* Components no longer accept constants during initialisation. All constant handling
  is done internally.

v.0.9
------
* SlabSurface no longer uses depth_slab_surface as input
* changed order of outputs of GfsDynamicalCore and SimplePhysics to conform
  to TimeStepper order of diagnostics, new_state
* get_default_state now accepts mid_levels and interface_levels instead of z
  to specify vertical coordinates.
* mass_to_volume_mixing_ratio now uses numpy arrays instead of DataArrays.
