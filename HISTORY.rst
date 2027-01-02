=======
History
=======

Unreleased
----------

* **Fixed** — ``SeaIce``, ``LandIce`` and ``IceSheet`` set the near-infrared surface albedos
  as well as the shortwave ones, to the same values. Radiation with a near-infrared band
  (RRTMG, SOCRATES) saw ice and snow with the default near-infrared albedo, 0.06. Runs that
  couple these components to such a scheme change. (Found by Edmund Derby.)
* **Fixed** — The builder of CORK tables no longer makes the absorption between lines too high (climt issue 299).
  It computed the wings of lines every 20 points, 2 cm^-1 at the recipes' spacing of 0.1 cm^-1, and interpolated; now
  at most 0.2 cm^-1 apart. In two clear Earth columns the old distance lowered the outgoing longwave by 0.5 and
  0.9 W m^-2. Files built for SOCRATES do not change.
* **Changed** — The CORK tables of Earth, Mars, Titan and TRAPPIST-1e are rebuilt with this, so **every result with
  them moves**. In clear Earth columns the outgoing longwave rises by 0.5 to 0.8 W m^-2 and the sunlight at the ground
  by up to 0.4. Against line-by-line on two columns the outgoing longwave of ``earth_lw`` errs by at most 0.5 W m^-2
  (it was 1.1). The 8 g-point tables of TRAPPIST-1e have larger errors of their own, which the old fault partly hid: 3.7
  (Hab1, it was 3.1) and 4.8 W m^-2 (Hab2, 4.6). Mars and Titan change by less than 0.1. The new
  ``earth_high_res_lw`` is downloaded on first use, from the release ``cork-tables-v2``. It too has a bias that the
  old fault partly hid: its outgoing longwave now errs by at most 1.0 W m^-2 (it was 0.5).
* **Fixed** — ``build_column_model`` with Adams-Bashforth gives the surface the water that the air loses
  (climt issue 313). The precipitation that tendency components report (``convective_precipitation_rate``,
  ``stratiform_precipitation_rate``, ``precipitation_amount``, ``snowfall_amount``) now has the weights of their
  tendencies. Before, the ground got the rain of the last call, up to 0.12 mm in a step of 10 minutes more or less
  than left the air at order 3, and 0.35 mm at order 4. The rain in the state is now the extrapolated one, and can be
  negative for a step or two where rain stops. Columns with Euler steps and ``build_gcm`` do not change. Checkpoints of
  Adams-Bashforth columns with such rain from before cannot be continued.
* **Fixed** — ``LandMask`` marks the Antarctic ice shelves as ``land_ice`` (climt issue 283). They were ``sea``: with
  prescribed sea surface temperature and no sea ice, open water that gave the air about 200 W m^-2 in the
  polar night. 175 cells of the bundled 2-degree mask change from ``sea`` to ``land_ice``, 0.36 % of the globe, all
  south of 64 S, with their height and ice thickness (shelves: the thickness that floats at that height).
  This changes the lower boundary of every run that uses ``LandMask``, relative to climt 1.0.0 and to the atmosphere
  tagged ``amip-freeze``. Other cells of the two files are the same bit for bit.
* **Added** — ``TiedtkeForbesClouds``, a port of ECMWF's cloud scheme CLOUDSC (Tiedtke 1993; Forbes et al. 2011): a
  ``Stepper`` that carries cloud liquid, cloud ice, rain, snow and a cloud cover, for water on Earth, with NumPy and JAX. With ECMWF's constants it gives the
  numbers of ECMWF's code to round-off. Water closes; heat, with the heat of fusion of ice and snow, changes by that
  of the snow that lands. It is not a default anywhere. Snow in the air is the new quantity
  ``mass_fraction_of_snow_in_air``. Register the cover as a tracer beside the four species; ``TiedtkeForbesClouds`` warns if
  cloud is registered without it. The scheme is under the Apache Licence 2.0, which comes with climt.
* **Changed** — ``SecondBEST``'s soil has a water budget: rain wets it and evaporation dries it. Before, its water
  changed by freezing and melting only, so no dry spell could dry the soil. ``SecondBEST()`` now reads
  ``convective_precipitation_rate`` and ``stratiform_precipitation_rate`` and reports ``runoff_rate`` and the new
  quantity ``subsurface_runoff_rate``, what leaves the bottom (``drains=False`` closes it). Liquid diffuses
  and drains between the layers. Water, liquid and ice, closes to round-off in every column and step, and the
  soil loses exactly the evaporation that the air receives. A bone-dry soil no longer evaporates.
  ``SecondBEST(soil_water="fixed")`` keeps the soil's water constant apart from freezing and melting, as before.
* **Fixed** — ``SecondBEST``'s limit on evaporation lacked the square root of BEST Eq. 8.9, with both values of
  ``soil_water``. Dry soil gave the air too little water, 20 times too little in clay with steps of 10 minutes and 50
  times with an hour, and with an hour full clay and wet sand gave none at all. Clay at 0.3 m³ m⁻³ now
  evaporates 4.8 mm/day at first under 120 W m⁻² (it was 1.3), and 18 mm in 30 days without rain (10).
* **Fixed** — Dew forms on ``SecondBEST``'s soil at the potential rate (beta = 1, BEST Eq. 8.5), with both values of
  ``soil_water``. Before, none formed on unfrozen soil (climt issue 307). It wets the soil or, where the pores are
  full, runs off. In 30 days of humid air (18 g/kg) 7.3 mm form on clay, and the surface stays 1.0 K warmer
  at night. Columns and steps without dew do not change.
* **Fixed** — ``SecondBEST`` with another condensible than water. It turned mass into depth with the density of
  water, and its latent heat was not the one of the boundary layers, so that with the Titan profile the soil lost
  less than half of the methane that the air gained. Results with water do not change.
* **Added** — ``SecondBEST``, ``SoilProperties`` and ``BareSoilAlbedo`` run on JAX, and ``SecondBEST`` can be the land
  of ``build_column_model(backend="jax")`` and ``build_gcm``.
* **Added** — ``examples/amip/run.py --land second-best`` runs the JAX AMIP with ``SecondBEST`` on land
  (``--soil-levels``, default 20 over 2 m). The default is still the bucket. Its output has the soil's water, ice and
  temperature, evaporation and both runoff rates, as daily means over land and monthly maps, and the water in
  the soil at the end of each day and month, so that the water budget can be closed from the files.
* **Added** — ``build_gcm(stochastic=climt.SPPT(...))`` multiplies the summed physics tendencies of
  temperature, wind and humidity by a random pattern (SPPT). A restart repeats the run bit for bit, and
  ``JaxGCM.reseed`` gives a carry another random key. Without it results do not change. SPPT does not
  conserve water or energy: what it adds to each column is in two new quantities,
  ``tendency_of_atmosphere_mass_content_of_water_vapor_due_to_stochastic_perturbation`` and
  ``tendency_of_atmosphere_enthalpy_content_due_to_stochastic_perturbation``.
* **Added** — ``build_gcm(stochastic=climt.VorticityNoise(...))`` adds a random wind tendency without
  divergence, the same at all levels times a taper: backscatter with a constant amplitude, for where the
  physics tendencies are too small for SPPT to matter. ``stochastic=(SPPT(...), VorticityNoise(...))`` does
  both. The kinetic energy it adds to each column is the new quantity
  ``tendency_of_atmosphere_kinetic_energy_content_due_to_stochastic_perturbation``. A checkpoint now says
  which noise its run had, and a model with another kind or other settings refuses it.
* **Added** — ``examples/aquaplanet/run.py`` takes ``--vorticity-noise RATE`` and ``--noise-seed N``, and
  ``examples/aquaplanet/clone_spread.py`` measures how fast clones of one checkpoint part with SPPT, with
  the random wind, or after one perturbation of surface pressure.
* **Added** — the JAX GCM of ``examples/aquaplanet`` reports temperature and humidity at 2 m, and takes
  ``--sppt STD`` and ``--sppt-seed N``. Its checkpoints from before cannot be continued: they lack the new
  fields.
* **Added** — ``ensemble_run_function(n_steps, plan)`` of ``JaxGCM`` and ``JaxColumnModel`` steps many
  members in one call, with radiation still computed on its own steps only.
* **Added** — ``climt.io.BoxMean(lat=(south, north), lon=(west, east))``, the area-weighted mean over a box
  in an output plan. A cell counts for the area it shares with the box; ``west > east`` crosses the date line
  or Greenwich.
* **Added** — ``BulkMicrophysics``, a ``Stepper`` that carries cloud water and rain in a column and lets
  the rain fall and evaporate, for the condensible of the loaded planet. Heat (c_pd T + L_v q) and water
  close to round-off, with NumPy and JAX. A layer is all cloud or none, and there is no ice. It is not a
  default anywhere. Rain is the new quantity ``mass_fraction_of_liquid_precipitation_in_air``. The fall is
  climt-fv's ``settle_column``.
* **Fixed** — ``SurfaceLayerDiagnostics`` uses an unstable profile in unstable air (Geleyn, 1988), and
  ``air_temperature_at_2m``, ``specific_humidity_at_2m`` and the 10 m wind change there. The stable profile
  it used everywhere could overshoot the lowest level's value and was cut off at it. With ground 15 K warmer
  than air at 300 K, in a wind of 3 m s^-1, the profile alone makes 2 m warmer by 0.6 K for a roughness length
  of 1 cm and by 2.1 K for 10 cm, and the 10 m wind is 2.9 and 2.8 m s^-1 instead of 3. Over sea the 2 m
  temperature changes by about 0.02 K or less in winds from 5 m s^-1, and by up to 0.2 K in weak wind.
  Columns are judged by their drag: those whose drag is at or below neutral keep their values.
  ``C_Dh = 0`` or ``C_Dm = 0`` no longer gives NaN, and the JAX gradients of this component and of
  ``SurfaceLayerDrag`` are finite at neutral.
* **Fixed** — ``SurfaceLayerDrag`` limits the Richardson number in stable air as BEST does (Eq. 6.6):
  0.25 over sea and 25 over land. Beyond that the momentum drag over sea grew again, to 9 times its neutral
  value at a Richardson number of 1 and 49 times at 2; both coefficients now stay close to zero. Over sea
  this is not rare: with a lowest level at 60 m the limit is reached where the air is warmer than the sea by
  about 0.12 K times the square of the wind in m s^-1, 1.1 K at 3 m s^-1 and 2.9 K at 5 m s^-1. Air 2 K warmer than
  the sea at 3 m s^-1 now has 0.5 instead of 2.2 m s^-1 at 10 m. Over land it changes ``SecondBEST``, rarely. Drag at smaller Richardson numbers is the same bit for bit.
* **Fixed** — ``air_temperature_at_2m`` of ``SurfaceLayerDiagnostics`` follows the dry adiabat in a
  well-mixed layer. The profile is now that of dry static energy, T + g z / c_p, and not of temperature, which
  left out up to g (z1 - 2 m) / c_p: 0.57 K for a lowest level at 60 m. 2 m is warmer by most of that in unstable
  air and hardly changes in very stable air. The hot ground above now gives 301.2 K and 302.6 K in all, instead
  of 300 K; sea 2 K warmer than air at 298 K, in 6 m s^-1, gives 298.86 K instead of 298.38 K. g and c_p are
  those of the loaded planet. Humidity and wind do not change.
* **Changed** — climt-fv moves the heat of ``CodronOcean``: the component returns the mass fluxes of
  its currents and its diffusivity, and climt-fv's ``layered_transport`` and ``horizontal_diffusion``
  do the rest. Results are the same to round-off, with NumPy and JAX, which now run the same source.
  ``climt._components.codron_ocean.kernels_jax`` is gone: ``kernels.ocean_step`` takes JAX arrays.
  climt requires climt-fv 0.5. Two inputs are now refused. With NumPy arrays, a wind stress that is
  not finite on a sea cell raises ``ValueError`` ("flux_x and flux_y must be finite"), where NaN used to
  spread over the ocean. With diffusion on, sea in a row on a pole raises the error about
  ``substep_seconds``, where that row used to be left out of the bound. Grids of ``climt.get_grid`` have
  no such rows.
* **Fixed** — ``SeaIce``, ``LandIce`` and ``LandIceSurface`` conduct heat over the distance between
  their levels. ``n`` levels lie ``H / (n - 1)`` apart, and the solver took ``H / n``, so the ice
  conducted ``n / (n - 1)`` times too much: 49.3 W m^-2 instead of 44.4 through 1 m of ice with 20 K
  across it and the default 10 levels. Under 170 W m^-2 of longwave, the skin of 1 m of land ice on a
  base at 271.35 K is now at 249.29 K, the exact value, instead of 250.20 K. ``LandIceSurface`` has
  2000 levels by default and hardly changes (0.05 %).
* **Changed** — ``SeaIce``, ``LandIce`` and ``LandIceSurface`` step their heat with climt-fv's
  ``column_diffusion``, and results change. The skin now has the heat capacity of half a layer, so at constant
  thickness the heat of the column changes by exactly what crosses its ends; before, it did not. With 10 levels
  the skin of 1 m of ice after a day of 20 W m^-2 is within 0.1 K of the converged value instead of 1.5 K, and
  the skin of thick layers no longer oscillates in calm air. A skin that reaches the melting point within a step
  melts; it once overshot, by 3 K on 1 m of ice and by 57 K on snow. ``upward_heat_flux_at_ground_level_in_soil``
  includes the heat that brings the base of the ice to ``soil_surface_temperature``. Of 3 m of sea ice at 80 N,
  1.12 m are left after a year instead of 0.95 m with 10 levels; the number of levels matters more (0.68 m with
  40). Over Greenland the summer skin's daily range is 6.5 K instead of 6.9 K.
  Fewer than three levels raise ``ValueError``.
* **Removed** — ``climt._core.snow_ice_column`` (``solve_column``, ``Dirichlet``, ``Flux``) and its JAX twin.
  ``climt._core.ice_column.ice_step`` takes their place. ``climt._core.tridiagonal_jax`` is gone too:
  nothing in climt used it any more.
* **Fixed** — ``SecondBEST``'s soil no longer drops to freezing when it loses heat. Whenever the net
  surface flux was zero or negative, as on most nights, every layer warmer than freezing was set to
  273.15 K: soil at 290 K losing 20 W m^-2 was at 273.15 K in all layers after one 10-minute step. It
  now cools by the heat it loses (its top layer of 10 cm by 0.06 K). Runs with ``SecondBEST`` over
  land warmer than freezing change; those with ``BucketHydrology`` do not.
* **Fixed** — a ``SecondBEST`` soil of one layer keeps its heat. Its solve let heat out to a layer that
  is not there: 10 cm at 290 K without any flux were at 266 K after 30 minutes. Soils of two layers or
  more are not affected.
* **Changed** — ``SecondBEST`` steps all its columns at once, with climt-fv's ``column_diffusion``. The
  results are the same to round-off. 9000 columns take a third of the time, one column as long as before.
* **Removed** — the keyword ``diffuse`` of ``SimpleBoundaryLayer`` and ``StableBoundaryLayer``. Heat is
  mixed as dry static energy, their default since September 2026. ``diffuse='temperature'`` reproduced
  older results of ``SimpleBoundaryLayer``; it pulled a mixed layer towards one temperature, which is
  stable, instead of the dry adiabat.
* **Added** — ``SimpleBoundaryLayer(friction_heating=True)`` and ``StableBoundaryLayer(friction_heating=True)``
  warm the air by the kinetic energy that the mixing and the drag take from the wind, as
  ``YSUBoundaryLayer`` does. The default is ``False``: nothing changes.
* **Changed** — ``SimpleBoundaryLayer`` and ``FriersonDrag`` take the heights of the column from climt-fv,
  as the other boundary layers do, and the virtual temperature has ``Rv / Rd - 1`` of the active
  condensible instead of water's 0.608. On Earth a day's temperatures move by at most 0.002 K. In a
  methane atmosphere 0.608 was wrong: a day's temperatures move by up to 0.4 K and the latent heat flux
  by up to 7 W m^-2. ``FriersonDrag`` reads ``air_pressure`` too.
* **Changed** — climt requires `climt-fv <https://github.com/CliMT/climt-fv>`_ 0.4, which holds the
  numerics of its components. It is pure Python, needs NumPy only and adds 3 ms to ``import climt``.
  ``ThicknessDistributionSeaIce`` and ``YSUBoundaryLayer`` needed it before, as an optional package.
* **Changed** — ``load_atmospheric_properties`` refuses a profile that leaves out a constant every
  planet has, naming all that are missing and changing nothing: gravity, radius, rotation rate (or
  ``synchronous_rotation = true``), the dry air's molar mass, gas constant and heat capacity,
  ``reference_air_pressure`` and ``reference_air_temperature``. Before, it kept those of the planet
  loaded before it. **A custom profile that states only a few constants must be completed**; to
  change one or two of Earth's, use ``sympl.set_constant``.
* **Changed** — the constants of a condensible other than water must come from the profile that names
  it: values left in the registry by another planet, or set by hand before loading, no longer count.
  A profile without the measured ones (heat capacities, latent heats, density, freezing temperature,
  surface tension) is refused, naming them. Before, it took Titan's or failed later.
* **Fixed** — ``reset_atmospheric_properties`` brings back the name and path of the profile before,
  which error messages quote.
* **Changed** — the profiles ``trappist1e``, ``trappist1e_hab2`` and ``hot_jupiter`` state their own
  ``reference_air_pressure`` (100000 Pa) and ``reference_air_temperature`` (288.15 K, 288.15 K and
  1450 K). Loaded alone they had Earth's 101320 Pa and 288.15 K; loaded after Mars or Titan, those of
  Mars (610 Pa) or Titan (146700 Pa), without an error. Their default surface pressure is now
  100000 Pa. Emanuel's rain falls at 45.4 instead of 45.7 Pa/s on TRAPPIST-1e, and at 5.9 instead of
  13.4 Pa/s on the hot Jupiter.
* **Fixed** — the error for a constant missing from a planet's profile advised
  ``climt.set_constant``, which does not exist. It now names ``sympl.set_constant``.
* **Added** — cloud physics for models that resolve clouds, for the condensible of any planet
  whose air is known (Earth, Titan): ``climt._core.cloud_physics`` says how much vapour condenses
  (``condensing_mass``) and how fast rain forms, evaporates and falls (``rain_rates``), for NumPy
  and JAX. ``climt._core.climt_fv_cloud.box_cloud`` hands them to climt-fv's box with cloud. Single
  raindrops are in ``climt._core.raindrops``. New page ``docs/user-guide/cloud_physics.qmd``.
* **Added** — constants for falling drops: ``dynamic_viscosity_of_dry_air``,
  ``diffusion_volume_of_dry_air``, ``diffusion_volume_of_water_vapor`` and
  ``diffusion_volume_of_methane``. Earth's and Titan's profiles state the viscosity, thermal
  conductivity and diffusion volume of their air. Loading a profile that does not state them sets
  them to NaN, also sympl's ``thermal_conductivity_of_dry_air`` and a value set before loading, so
  that no planet gets another's without a sign. A profile of your own needs the three lines if you
  want rain on it.
* **Fixed** — Earth's profile states ``reference_air_pressure`` (101320 Pa) and
  ``reference_air_temperature`` (288.15 K). Loaded after Titan or Mars without a reset, Earth kept
  theirs, for instance in the default surface pressure and in Emanuel's fall speeds.
* **Added** — ``examples/simcloud_test/amip_runs.py`` takes ``--heat-convergence FILE`` with
  ``--ocean slab`` and ``codron`` too, as an optional flux correction (``slab-fixed`` still requires
  it). ``scripts/experiments/ocean_ladder_heat_sink.py`` writes the one the ocean ladder uses: a
  constant heat sink over the ice-free sea, equal to the heat the AMIP run's surface gains there
  (24 W m^-2 in a 12-month RRTMG run). Runs without the file do not change.
* **Changed** — the two Earth AMIP drivers (``examples/amip/run.py`` and
  ``examples/simcloud_test/amip_runs.py``) have the frozen atmosphere as their defaults, all in
  ``examples/amip/settings.py``. SimCloud's critical humidity is fitted to GOCCP cloud amounts
  (``linear_a_surf`` 2.377, ``linear_a_top`` 7.78, ``linear_power`` 14.08; SimCloud's own defaults
  were 36, 13 and 12), and ``qcl_val`` is 0.0655 g/kg with either radiation (``SIMCLOUD_QCL_VAL``
  replaces ``CORK_QCL_VAL``, 0.070; RRTMG runs had SimCloud's default). Two top levels are damped
  over 10 days instead of five over 2. In 13-month RRTMG runs the net cloud radiative effect over
  sea, 45S-45N, is -19.8 W m^-2 at 0.062 g/kg and -27.9 at 0.088 (CERES -20.9); 0.0655 is
  interpolated. The wind at 60S and 10 hPa in June to August rises from 11-13 to 35-43 m/s
  (ERA5 68-92). To repeat an earlier run, give its values with ``--qcl-val``, ``--linear-*``,
  ``--damped-levels`` and ``--damping-days``. The components' own defaults do not change.
* **Added** — ``YSUBoundaryLayer``, climt's port of the YSU nonlocal boundary layer (Hong, Noh and
  Dudhia 2006). Over a heated surface it mixes the whole layer, with a counter-gradient term for heat
  and momentum and entrainment through the top; elsewhere it mixes as ``StableBoundaryLayer`` does, so
  a night side stays coupled. It takes the place of ``StableBoundaryLayer`` in a column, under
  ``CoupledSurface`` or in the GFS core. It mixes dry static energy and returns the kinetic energy it
  removes as heat, so the column's energy closes to round-off; ``friction_heating=False`` gives the
  comparison with ``StableBoundaryLayer``, and ``counter_gradient=False`` and ``entrainment=False``
  switch the nonlocal terms off. It reports the fluxes between layers. climt-fv does the mixing. It runs on JAX arrays, in ``build_column_model(backend="jax")`` and
  ``build_gcm``, with gradients in the state and in every tuning number (``jax_parameters()``).
  ``report_air_response=True`` reports the air's response for an implicit surface, as
  ``StableBoundaryLayer`` does. For 18,000 columns of 28 levels it takes 0.11 s a call with NumPy and
  0.03 under ``jax.jit`` on a CPU, against 0.02 for ``StableBoundaryLayer`` with either numba or JAX.
  ``cloud_buoyancy=True`` adds the buoyancy of cloud and of radiative heating inside the layer, for an
  ocean planet; it reads ``cloud_area_fraction_in_atmosphere_layer`` and the two radiative heating
  rates. That part is climt's own, untuned, and its size is not confirmed by a case: the
  stratocumulus of DYCOMS-II RF01 gets 3.1 mm/s of entrainment in 25 m layers (2.2 in 50 m), but
  hardly less or more with the closure halved or doubled. In a conditionally unstable troposphere
  with deep cloud the layer grows into that cloud, from about half cover on in a moist tropical
  column. No default changes.
* **Added** — ``examples/aquaplanet`` can choose its boundary layer: ``--boundary-layer`` (and
  ``make_physics(..., boundary_layer=...)``) takes ``louis`` (the default, ``StableBoundaryLayer``),
  ``ysu-local``, ``ysu`` and ``ysu-cloudy``. The last is refused with radiation that does not see the
  cloud. ``--maps-every`` writes means on the model's grid, and YSU's largest depth, off by default,
  and ``--seed`` starts a GCM from other random winds. A run without these options does what it did before.
* **Added** — ``YSUBoundaryLayerFortran``, the YSU nonlocal boundary layer (Hong, Noh and Dudhia
  2006) run by the original ccpp-physics Fortran, unchanged but for its cloud-top switch, which is
  now an argument. It takes the place of ``StableBoundaryLayer`` in
  a column, under ``CoupledSurface`` or in the GFS core, with the same drag, and mixes registered
  tracers. It has no JAX path and no ``report_air_response``, returns no friction heat, and loses
  2.3% of a 200 W m^-2 sensible heat flux into a dry layer 2 km deep (60 levels, 600 s step),
  because it mixes potential temperature. Over a very stable surface its mixing nearly stops, so a
  night side can decouple. ``cloud_top_mixing=True`` adds its mixing driven by radiative cooling at
  the cloud top; the heat error then grows as the surface pressure departs from 1e5 Pa (16% missing
  at 600 hPa). No default changes. The scheme comes with ``climt-fortran`` 2.1.0; climt still
  accepts 2.0.0, without this component.
* **Fixed** — the ``climt-fortran`` wheels carry the licences of climt, RRTMG_LW, RRTMG_SW and the
  Mersenne Twister, besides those of YSU and SOCRATES.
* **Added** — four quantities for the fluxes between layers, on interface levels:
  ``upward_sensible_heat_flux_in_air_due_to_boundary_layer_mixing``,
  ``upward_water_vapor_flux_in_air_due_to_boundary_layer_mixing``,
  ``downward_eastward_momentum_flux_in_air_due_to_boundary_layer_mixing`` and
  ``downward_northward_momentum_flux_in_air_due_to_boundary_layer_mixing``. The registry also has
  ``boundary_layer_height`` and ``air_temperature_tendency_from_longwave`` and ``..._shortwave``,
  which components already reported.
* **Added** — ``EmanuelConvectionPython(mass_flux_closure="implicit")`` (numba and JAX) solves
  Emanuel's relaxation of the cloud-base mass flux with the instability that convection leaves at
  the end of the step. The default, ``"explicit"``, is Emanuel's update and gives the same results
  as before, bit for bit; its damping grows with the timestep but its forcing does not, so
  convection weakens at long steps. In a column cooled by 4.5 K/day (28 levels), the convective
  rain falls from 14.3 mm/day at a 5-minute step to 11.4 at 30 minutes and 4.8 at 60; with the
  implicit closure it goes from 14.2 to 13.6 and 13.3. In a 395-day AMIP run at 10 minutes, with a
  prototype of it, global rain was the same to 0.01 mm/day and the wettest 1% of tropical ocean
  days began at 27 mm/day instead of 25. The scheme runs twice per call, which takes 1.7 times as
  long. The Fortran ``EmanuelConvection`` does not have the option.
* **Changed** — ``StableBoundaryLayer`` and ``SimpleBoundaryLayer`` mix every tracer registered with
  ``sympl.register_tracer``, any number of them, with the diffusivity of heat and moisture and no
  surface flux. Register tracers before building the boundary layer, as for the dynamical core; one
  registered later raises an error. Runs with ``SundqvistCondensation`` change, since their cloud
  water and ice are now mixed: with the boundary layer and Sundqvist alone, the largest cloud water
  in the lowest layer after one day is 2.4 g/kg instead of 6.6. Runs without tracers, SimCloud's
  included, do not change.
* **Changed** — ``EmanuelConvection`` and ``EmanuelConvectionPython`` (numba and JAX) transport every
  tracer registered with ``sympl.register_tracer`` in their updraughts, downdraughts and compensating
  subsidence, conserving each tracer's column mass. With ``detrain_condensate=True`` the detrained
  cloud water and ice are added to that transport. Emanuel's scheme always had this code but climt
  never used it. One line of it is corrected: the downdraught took in the tracer of the level below
  the one it was passing, so a tracer with the wind's profile was moved 1-2% differently from the
  wind. Results without tracers do not change. Rebuild ``climt-fortran``
  for ``EmanuelConvection``: with tracers, an older install is refused, but an editable install whose
  compiled part alone is old gives no error and keeps the uncorrected line.
* **Changed** — ``examples/simcloud_test/amip_runs.py`` with ``--clouds sundqvist`` or ``grundner``
  steps the condensation after the dynamical core, on the state the other physics has updated. As one
  of the tendencies the core adds, its evaporation, the boundary layer's mixing and the new convective
  transport together removed more cloud water than there was, and a run from day 20 of a Sundqvist
  simulation failed within a day. SimCloud runs do not change.
* **Added** — ``get_default_state`` starts a registered tracer that climt has no default for at zero.
* **Fixed** — ``liquid_water_path`` and ``ice_water_path`` in the ``daily_means.nc`` of
  ``examples/simcloud_test/amip_runs.py`` are grid means. They were sums of the in-cloud paths
  (condensate / cover): in a 5-day Sundqvist run up to 6.0 kg m^-2 where the column held at most
  0.8; with SimCloud 0.48 against 0.47. The model runs are unchanged.
* **Fixed** — ``scripts/experiments/cloud_scheme_screen.py`` takes its condensate gate from the
  grid-mean condensate of the snapshots, so runs already made can be scored again. The gate had
  ruled out the Sundqvist and Grundner clouds on the in-cloud sum. The ``bolton`` run of
  ``cloud_scheme_screen_runs.sh`` asks for bolton condensation; since 20 December 2026 it had
  used the driver's new default, huang.
* **Added** — ``examples/simcloud_test/amip_runs.py --radiation cork``: the physics of the JAX
  AMIP (``examples/amip/run.py``), built by the same function (``examples/amip/physics.py``), with
  the Fortran dynamics, to compare the two like for like. RRTMG stays the default, and its
  results do not change.
* **Changed** — ``earth_lw`` (the default longwave table) and ``earth_low_res_lw`` have a band
  edge at 1210 cm^-1 in place of 1250, and g-points placed band by band. Doubled CH4 now adds
  0.25 to 0.64 W m^-2 at the ground of three columns, within 0.07 of line-by-line; it added up to
  0.23 too much. The outgoing flux of ``earth_lw`` errs by at most 0.5 W m^-2 (1.1 before). Its
  response to doubled CH4 is 0.2 too large on two of the three columns (0.1 before), and it errs
  more when CH4 or N2O is taken away altogether (up to 0.5). Earth results with either table move by up to
  about 0.6 W m^-2. ``earth_default_cloud_optics`` has the new bands and fits no older table.
* **Fixed** — ``atmosphere_convective_available_potential_energy`` from ``EmanuelConvection``
  and ``EmanuelConvectionPython`` (NumPy and JAX) is now CAPE: the positive area of the
  scheme's parcel from cloud base up, in J kg^-1. It was a sum in K that sets the cloud top,
  included the layer above it, and was never positive in an AMIP state (mean -0.4; now 108,
  with a maximum of 3912 J kg^-1). The scheme does not use the diagnostic, so nothing else
  changes. The Fortran part needs ``climt-fortran`` built from this version.
* **Changed** — ``earth_low_res_sw`` is a new table, and ``CorkShortwaveRadiation(
  optics="correlated_k")`` uses it when no table is named. It has H2O, CO2, O3, O2 and CH4 at
  their runtime amounts, in 7 bands x 3 g-points from 2000 to 57000 cm^-1; the old one had
  H2O only, in 3 bands from 3250 to 30000. Every Earth run with it changes: on six cloudy AMIP
  snapshots the air absorbs 18 W m^-2 more sunlight in the global mean (74.2; RRTMG 74.6),
  the surface 11 less (180.7; RRTMG 179.0), and the planet 8 more (254.9; RRTMG 253.6). A
  call takes longer in JAX (about 370 ms instead of 40 for 2048 columns x 28 levels) and less
  in numba (280 instead of 1140).
* **Added** — ``earth_sw``, the same bands and gases with 6 g-points. Against line-by-line, for
  three columns and three sun angles, its clear-sky fluxes and absorption are within 1.1
  W m^-2 (``earth_low_res_sw`` 3.3); overcast (60 g m^-2 of liquid, 20 of ice), within 4.9
  (5.5). Doubled CO2 adds 1.0 to 1.3 W m^-2 of absorbed sunlight (line-by-line 1.0 to 1.4;
  ``earth_low_res_sw`` 0.9 to 1.0). It takes about 6 times the time of ``earth_low_res_sw``
  in JAX and twice in numba.
* **Added** — a shortwave table may carry a CO2 axis on its main k (``co2_vmr_grid``), as the
  Earth longwave tables do (NumPy, numba and JAX). The Earth shortwave tables use it: with CO2
  joined to water by resort-and-rebin on 6 g-points, doubled CO2 absorbed twice too much.
* **Changed** — ``earth_default_cloud_optics`` and ``earth_high_res_cloud_optics`` have the 7
  shortwave bands of the Earth tables. They no longer fit tables with 3 shortwave bands.
* **Added** — ``CorkShortwaveRadiation`` takes CO2, O3, O2 and CH4 from the state when its
  table stores them apart (NumPy and JAX). Existing tables give the same results.
* **Added** — ``python -m scripts.spectral build`` makes shortwave tables whose g-points count
  sunlight (``stellar_weighted_k``), with a ``g_split`` per band, gases stored apart and
  ``cross_sections``; the solar spectrum ``sun_lean`` (3780 points) goes with it.
* **Fixed** — ``earth_default_cloud_optics`` and ``earth_high_res_cloud_optics`` made clouds
  absorb too much sunlight: 43 W m^-2 for 60 g m^-2 of liquid with the sun overhead, against
  line-by-line. Their single-scattering albedo is now SOCRATES's thick average (error 1 W m^-2;
  up to 15 for 200 g m^-2). On six AMIP snapshots the global mean surface shortwave rises by
  2.2 W m^-2, the absorbed shortwave at the top falls by 1.5, and the shortwave cloud effect
  goes from -38.7 to -40.2 W m^-2 (RRTMG -39.4). Every cloudy CORK run changes; the longwave
  does not. In the files, ``..._albedo_thin`` replaces ``..._albedo_thick``.
* **Added** — ``scripts/cork_cloud_optics/build_table.py --solar-spectrum`` and
  ``--shortwave-average`` (``thick``, the default, or ``thin``).
* **Added** — ``minimum_wind_speed``, the least wind the bulk heat and moisture fluxes use, in
  ``CoupledSurface([...])`` (also compiled), ``BucketHydrology``, ``LandIceSurface``,
  ``DataOcean`` and ``ThicknessDistributionSeaIce``. The default 0 leaves results unchanged.
  Both Earth AMIPs use 2 m/s: in calm air a thick ice or snow layer is unstable, since the
  emitted longwave is held between radiation calls (``docs/user-guide/sea_land_ice.qmd``).
* **Added** — ``examples/simcloud_test/amip_runs.py`` and
  ``scripts/experiments/tune_simcloud_offline.py`` take ``--linear-a-surf``, ``--linear-a-top``
  and ``--linear-power``, ``SimCloud``'s critical humidity, and
  ``scripts/experiments/fit_simcloud_cloud_amounts.py`` fits them to CALIPSO-GOCCP cloud
  amounts on saved states. The defaults are unchanged.
* **Fixed** — ``scripts/experiments/cloud_scheme_screen.py`` stopped with ``AttributeError:
  is_water``; it now takes the saturation constants from ``SimCloud``.
* **Added** — ``ConstantDrag`` has ``has_jax_kernel``, so no surface treats it as a
  special case under JAX. A subclass with its own ``array_call`` does not inherit it.
* **Added** — ``examples/amip/run.py``: an Earth AMIP (observed SST, bucket land, land ice,
  topography, CORK with ``CorkCloudOptics``) compiled by ``build_gcm(backend="jax")``. The
  values it shares with ``examples/simcloud_test/amip_runs.py`` moved to
  ``examples/amip/settings.py``.
* **Changed** — ``examples/simcloud_test/amip_runs.py`` uses ``StableBoundaryLayer``, as the
  JAX AMIP does, instead of ``SimpleBoundaryLayer`` mixing temperature. Its sensible heat flux
  falls (day 10: 10.8 to 4.2 W m^-2), and earlier runs are no like-for-like reference. Marine
  low cloud falls from 0.66 to 0.14, so ``SimCloud`` needs retuning
  (``examples/simcloud_test/README.md``). ``--start-from`` takes states saved by older code,
  which have no ``surface_roughness_length``.
* **Added** — ``DataOcean`` has a JAX path (``has_jax_kernel``) for
  ``time_interpolation="mid_month"`` and ``compute_fluxes=False``, so it can be a surface of
  the JAX ``build_column_model`` and ``build_gcm``; the coupler gives such surfaces the model
  time (``SurfaceCoupler.update(end_seconds=...)``). NumPy results are unchanged.
* **Added** — The surface coupler of ``build_column_model`` and ``build_gcm`` takes
  ``Surface(..., fluxes="bulk")`` and ``fluxes="model"``, with the drag of
  ``CoupledSurface(diagnostics=...)``.
* **Fixed** — The compiled coupler ignored
  ``CoupledSurface(surface_humidity="evaporation_efficiency")`` and wrote the saturation
  humidity; it now raises ``CompileError``.
* **Changed** — The surface coupler of ``build_column_model`` and ``build_gcm`` takes several
  surfaces in ``CoupledSurface([...])``, each on its own cells, and ``interval=None``
  (``climt._core.surface_coupling.SurfaceCoupler``, which replaces ``RawSurface``; the carry
  holds each surface's sums under ``carry["surfaces"][name]``). One-surface results are
  unchanged.
* **Added** — ``CorkCloudOptics``: cloud optical properties for the CORK radiation from
  ``SimCloud``'s fields, band averages of SOCRATES 25.11's single-scattering data (BSD
  licence, shipped with the table), with a JAX path. Built by
  ``scripts/cork_cloud_optics/build_table.py`` (``docs/user-guide/cork_clouds.qmd``).
  ``table=`` picks the file for the radiation's longwave bands:
  ``earth_default_cloud_optics`` (the default) for ``earth_lw``
  and ``earth_low_res_lw``, ``earth_high_res_cloud_optics`` for ``earth_high_res_lw``;
  ``build_table.py --longwave-table`` builds one for any k table. ``CorkLongwaveRadiation``
  reports its band edges (``longwave_band_{lower,upper}_wavenumber``), and
  ``CorkCloudOptics`` raises if they are not its table's.
* **Added** — ``python -m scripts.spectral optimize RECIPE.toml`` chooses the bands and
  g-points of a longwave CORK table: it searches for the layouts with the least error
  against line-by-line at each run time, judges them on held-out columns, and writes them
  as a table, a figure and recipes (``docs/radiative-transfer/table-generation.qmd``).
  Gases without an amount axis (O3, CH4, N2O) are mixed as CORK does at runtime, and the
  recipes store them in ``cork.minor_gases``. The error of the flux under overcast
  clouds (``[[optimize.clouds]]``) can be part of the score.
* **Added** — CORK longwave tables without a water axis can store O3, CH4 and N2O apart
  (``cork.minor_gases`` in a recipe), at runtime amounts, also over air that absorbs
  nothing: CH4 in Titan's nitrogen, for example. Such a table asks the state for no
  humidity.
* **Changed** — the mass of a gas that a CORK table stores apart follows the molar mass
  of the planet's dry air (``molar_mass_of_dry_air``) at each call, not when the
  component was built. Earth results are unchanged.
* **Changed** — the CORK table builder's molar mass of CH4 is the runtime's, 16.043
  g/mol instead of 16.04. No shipped table changes. A rebuilt Titan table would hold
  0.02 % more CH4; the shipped Earth recipes have no CH4.
* **Changed** — ``earth_low_res_lw`` is a new table: ``earth_lw`` without O3, CH4 and
  N2O (H2O and CO2 at runtime amounts, 14 bands x 3 g-points, ln-k interpolation). The
  old one (14 x 8) interpolated k linearly in T and ln p, which overestimates k between
  nodes; its OLR was up to 5.2 W m-2 too low. The new one is within 0.7 W m-2 of
  line-by-line on clear skies and about 1.5 times faster. Results that name
  ``earth_low_res_lw``, the AMIP drivers among them, move. ``earth_cloud_optics`` is
  removed: ``earth_default_cloud_optics`` has these bands.
* **New Earth CORK longwave tables, and a default** —
  ``CorkLongwaveRadiation(optics="correlated_k")`` without ``table=`` now uses
  ``earth_lw`` (14 bands x 3 g-points, 1.3 MB); before, a table had to be named.
  ``earth_high_res_lw`` (18 x 8, 17 MB) is the high-resolution option; it is not in
  the package but downloaded on first use into ``~/.cache/climt/cork`` (or
  ``$CLIMT_CORK_DATA_DIR``), so it needs a network once. Both take O3,
  CH4 and N2O from the state besides H2O and CO2. Against line-by-line on two Earth
  columns the OLR errs by at most 1.1 (``earth_lw``) and 1.0 W m^-2. ``earth_lw``
  heats 2.5 K/day too much at 2 hPa in the mid-latitude summer column (1.2 for the
  high-resolution table). ``earth_low_res_lw`` is ``earth_lw`` without them (see "Changed").
* **Added** — ``LandIce`` and ``LandIceSurface(implicit_fluxes=True)`` have a JAX path
  (``has_jax_kernel``), with ``solve_column_jax`` the JAX twin of the snow/ice column
  solver. ``LandIceSurface(implicit_fluxes=False)`` raises ``NotImplementedError`` on JAX
  arrays. NumPy results are unchanged.
* **Added** — ``BucketHydrology`` has a JAX path (``has_jax_kernel``), with one or two soil
  layers. ``lowest_level_wind_speed`` takes ``xp=np``. NumPy results are unchanged.
* **Fixed** — The Earth profile's ``planetary_rotation_rate`` is 7.292115e-5 s^-1 (was
  7.292e-5). With the rounded value ``KeplerInstellation`` lost calendar time by 2.1 degrees
  of subsolar longitude a year (31 degrees by December 2014); it now stays within 0.25
  degrees over 2000-2014. Under the Earth profile the Coriolis parameter moves by 1.6e-5
  relative. sympl's default, used when no profile is loaded, is unchanged.
* **Added** — ``EmanuelConvectionPython(minimum_convecting_layer=1)``, as
  ``EmanuelConvection`` has it. ``LagrangianPressureTendency`` has a JAX path
  (``has_jax_kernel``), so it can go into a compiled model.
* **Changed** — The saturation vapour pressure and humidity of the active
  condensible (Huang's mixed-phase fits for water, the condensible's own
  Rankine-Kirchhoff curve otherwise) live once, in ``climt._core.saturation``
  (``SaturationParams``, ``saturation_params``, ``huang_es``,
  ``huang_es_liquid``, ``huang_es_ice``, ``saturation_es``,
  ``huang_q_sat_and_slope``, ``huang_q_sat``) and its JAX twin
  ``climt._core.saturation_jax``. They were written three times inside
  SimCloud and HuangCondensation, and SurfaceSpecificHumidity, LandIceSurface,
  SeaIceITD and CodronOcean built a ``SimCloud`` only to read its
  parameters; all of them, and SecondBEST, now call the core module. Removed:
  ``climt._components.simcloud.huang_q_sat``,
  ``climt._components.simcloud.component.huang_q_sat``,
  ``climt._components.simcloud.condensation.huang_q_sat`` and
  ``_huang_q_sat_and_slope``, and
  ``climt._components.simcloud.condensation_jax.huang_q_sat_and_slope_jax``.
  Results are unchanged bit for bit.
* **Removed** — Python 3.10. climt and climt-fortran need Python 3.11 or newer, as the
  JAX path (``jax>=0.10.1``) already did.
* **Changed** — The CORK TRAPPIST-1e (Hab1, Hab2), Mars and Titan tables are rebuilt from
  HITRAN lines with every isotopologue and CO2 lines cut at 100 cm^-1. Results move most
  for 1 bar of CO2 (Hab2: OLR -22 W m^-2, surface downward LW +24 W m^-2). The Earth LW
  table is unchanged. See ``debug_data/spectral/cork_revalidation.md``.
* **Added** — ``python -m scripts.spectral build RECIPE.toml`` builds both CORK tables and
  SOCRATES spectral files (``docs/radiative-transfer/table-generation.qmd``).
* **Added** — Implicit surface-atmosphere coupling in which the surface owns the turbulent
  flux (``docs/user-guide/surface_coupling.qmd``). ``SimpleBoundaryLayer`` and
  ``StableBoundaryLayer`` take ``report_air_response=False``; with ``True`` (valid only with
  ``surface_fluxes="external"``) they report ``air_response_resistance_to_surface_flux``
  (``m^2 s kg^-1``, default ``0.0`` on the surface domain), R = γ g Δt/Δp₀, where γ is the
  lowest diagonal element of the inverse of the diffusion matrix. ``bulk_fluxes`` and
  ``bulk_flux_derivatives`` take ``air_response=0.0`` (R in series, H = c_p g ΔT/(1 + gR),
  E = β g Δq/(1 + β g R)); R = 0 reproduces the old values bit for bit.
  ``SecondBEST(air_response=True)`` (needs ``implicit_surface_flux=True``),
  ``LandIceSurface(air_response=True)`` (needs ``implicit_fluxes=True``) and
  ``CoupledSurface(..., air_response=True)`` read R from the state, and use the no-flux
  air values T₁* = T₁ − δT₁, q₁* = q₁ − δq₁ as the air values of the formulas, since the
  state's T₁ already holds the response to the flux the layer last applied. Everything else
  takes the state's values, as with R = 0: ``SecondBEST`` computes β against the state's q₁,
  and ``CoupledSurface`` with ``surface_humidity="evaporation_efficiency"`` returns the mix
  with the state's q₁ and, with R, takes β in series, E = β g (q_sat − q₁*)/(1 + β g R).
  The boundary layers report the increments: ``air_temperature_response_to_surface_flux``
  (``K``, R H/c_p) and ``specific_humidity_response_to_surface_flux`` (``kg kg^-1``, R E),
  both default ``0.0`` on the surface domain. The fixed point does not depend on R. A new
  ``Surface(model, area_type, fluxes="implicit")`` mode serves ``SeaIce``, ``LandIce`` and
  ``ThicknessDistributionSeaIce`` built with ``implicit_surface_flux=True``: it returns the
  given flux plus the surface's correction, refuses ``interval``, and with
  ``surface_humidity="evaporation_efficiency"`` its latent slope carries β (in series with R,
  L β g q_sat′/(1 + β g R)). These surfaces
  report ``surface_upward_sensible_heat_flux_correction`` and
  ``surface_upward_latent_heat_flux_correction`` (``W m^-2``, applied minus given, default
  ``0.0``), read only by ``CoupledSurface``, and are accepted in no other mode.
  ``CoupledSurface(air_response=True)`` refuses a ``fluxes="model"`` surface that does not
  take R (``BucketHydrology``). On the dry TRAPPIST-1e column (1 h step, 5 m/s, 1000 days)
  the skin and sensible flux with R and with R = 0 agree to 2e-9 K and 1e-8 W m^-2
  (277.7752 K, 8.1999 W m^-2); a thin ice skin (1 cm, 20 m lowest layer, 20 m/s, 10 days)
  stays bounded with R (224.5-257.2 K) and with R = 0 (224.5-269.8 K), where the explicit
  skin does not; the two runs differ by up to 12.6 K in the first 6 hours and by 0.2 K after
  day 2. Stationary columns (sea ice at saturation, sea ice with β = 0.4, and land whose soil
  limits evaporation) reach the same fixed point with R and with R = 0, within the 1e-4 K and
  1e-3 W m^-2 the tests allow (their last values agree to 1e-7 K and 1e-6 W m^-2). These
  modes are not hosted by ``build_column_model`` yet, so ``climt.io`` restarts of them are
  not supported.
* **Added** — ``surface_evaporation_efficiency`` (``dimensionless``, default
  ``1.0`` on the surface domain). ``BucketHydrology`` reports its
  ``beta_factor`` and ``SecondBEST`` reports its evaporation efficiency on land
  cells (``0.0`` elsewhere, matching its other diagnostics).
  ``CoupledSurface(..., surface_humidity="saturation")`` (default) returns
  ``surface_specific_humidity`` as ``q_sat``, as before; ``"evaporation_efficiency"``
  (opt-in) returns ``β q_sat + (1 - β) q_1`` (exact ``q_sat`` for ``β == 1`` and
  ``q_1`` for ``β == 0``). Either way ``fluxes="model"`` surface views get raw ``q_sat``
  so ``BucketHydrology`` does not apply ``β`` twice, and ``1.0`` is kept on
  non-reporting cells when the state lacks the field.
* **Changed** — Split ``surface_upward_turbulent_heat_flux_derivative``
  (``TURBULENT_FLUX_DERIVATIVE``) into
  ``surface_upward_sensible_heat_flux_derivative``
  (``SENSIBLE_FLUX_DERIVATIVE``) and
  ``surface_upward_latent_heat_flux_derivative`` (``LATENT_FLUX_DERIVATIVE``),
  both ``W m^-2 K^-1`` with default ``0.0`` on the surface domain.
  ``LandIce(implicit_surface_flux=True)`` and
  ``SeaIce(implicit_surface_flux=True)`` take both and sum them;
  ``LandIceSurface(implicit_fluxes=True)`` passes them separately.
* **Added** — Seven standalone land-property, albedo, and surface-drag
  ``DiagnosticComponent`` classes (all exported from ``climt``):
  ``SoilProperties`` (maps CF ``soil_type`` ``"clay"``/``"sand"`` to eight SI
  bare-soil fields including ``surface_roughness_length``),
  ``BareSoilAlbedo`` (BEST visible and near-infrared direct/diffuse albedos),
  ``MonthlyAlbedo`` (prescribes the four direct/diffuse visible and
  near-infrared albedos from a monthly climatology via ``MonthlyClimatology``),
  ``SurfaceLayerDrag`` (BEST drag), ``LouisDrag`` (Louis 1979 drag, NumPy and
  JAX), ``FriersonDrag`` (Frierson et al. 2006 drag), and
  ``ReedJablonowskiDrag`` (Reed and Jablonowski 2012 drag). Documented in
  ``docs/api/`` and under "Drag laws" in ``docs/user-guide/component_manual.qmd``.
* **Changed** — ``SecondBEST``, ``StableBoundaryLayer``,
  ``SimpleBoundaryLayer``, ``SimplePhysics``, and ``SurfaceLayerDiagnostics``
  now accept a ``diagnostics=`` list of ``DiagnosticComponent`` instances
  (via ``climt._core.diagnostic_lists``). Defaults:
  ``SecondBEST`` runs ``[SoilProperties(), SurfaceLayerDrag(minimum_wind_speed=...), BareSoilAlbedo()]``;
  ``StableBoundaryLayer`` runs ``[LouisDrag(...)]``;
  ``SimpleBoundaryLayer`` runs ``[FriersonDrag(...)]``;
  ``SimplePhysics`` runs ``[ReedJablonowskiDrag()]`` (unconditionally, even
  when ``surface_fluxes=False``);
  ``SurfaceLayerDiagnostics`` runs ``[SurfaceLayerDrag(minimum_wind_speed=...)]``.
  Any entry produced by ``diagnostics`` is exposed in
  ``diagnostic_properties``, removed from ``input_properties``, and used in
  place of ``state``; passing ``diagnostics=[]`` reads drag (or soil) fields
  from ``state``. When two components both report drag coefficients,
  ``state.update`` keeps whichever ran last while each component uses its own
  ``diagnostics`` list.
* **Changed** — Moved keywords: ``roughness_length`` was removed from
  ``StableBoundaryLayer``, ``SimpleBoundaryLayer``, and
  ``SurfaceLayerDiagnostics`` (all now read ``state["surface_roughness_length"]``);
  ``drag_coefficient_heat_fluxes``, ``base_momentum_drag_coefficient``,
  ``wind_dependent_momentum_drag_coefficient``, and
  ``maximum_momentum_drag_coefficient`` moved from ``SimplePhysics`` to
  ``ReedJablonowskiDrag``.
* **Removed** — ``SecondBEST`` removed its ``soil_type``, ``num_soil_layers``,
  ``soil_properties``, ``albedo``, ``surface_layer``, ``fluxes``, and
  ``subsurface`` keywords and the ``climt._components.second_best.processes``
  subpackage. Its four screen-level diagnostics (``air_temperature_at_2m``,
  ``specific_humidity_at_2m``, ``eastward_wind_at_10m``,
  ``northward_wind_at_10m``) were dropped and are now owned by
  ``SurfaceLayerDiagnostics`` (where ``specific_humidity_at_2m`` interpolates
  from ``surface_specific_humidity`` without the evaporative ``beta``
  correction over dry soil).
* **Changed** — ``climt._core.surface_fluxes`` is now the single bulk
  surface-flux and stress formula across boundary layers, ``SimplePhysics``,
  ``SecondBEST``, and constant-drag surfaces: ``bulk_coefficient`` no longer
  has a default in ``bulk_fluxes`` / ``bulk_flux_derivatives``, and
  ``bulk_stress`` and ``bulk_conductance`` were added.
* **Removed** — ``bulk_coefficient`` keyword of ``BucketHydrology``, the
  ``bulk_coefficient`` field of ``SeaIceParameters``, and the fixed 0.0011 of
  ``DataOcean(compute_fluxes=True)``, ``LandIceSurface(implicit_fluxes=True)``,
  ``ThicknessDistributionSeaIce`` and ``CoupledSurface``'s bulk fluxes. Each takes
  ``diagnostics=`` (``CoupledSurface([...], diagnostics=)``): the default
  ``[ConstantDrag()]`` writes ``surface_drag_coefficient_for_heat_in_air`` = 0.0011, so
  results do not move even next to a boundary layer that reports its own drag (they
  do not report the drag they used, so the state keeps the layer's);
  ``diagnostics=[]`` reads the state's value instead. ``ConstantDrag`` is new, and
  ``flux_derivative`` in ``climt._components.sea_ice_itd`` takes the drag coefficient in
  place of ``params``.
* **Changed** — Registry defaults in ``climt/_core/initialization.py``:
  ``surface_roughness_length`` units ``"dimensionless"`` -> ``"m"`` and default
  ``0.0002`` -> ``3.21e-5``; ``surface_drag_coefficient_for_heat_in_air`` and
  ``surface_drag_coefficient_for_momentum_in_air`` default
  ``0.0012`` -> ``0.0011``.
* **Changed** — In a coupled run with ``SecondBEST``, the boundary layers and
  ``SurfaceLayerDiagnostics`` now use ``SecondBEST``'s roughness length over
  land, ``surface_roughness_length = 0.01 m`` (``SoilProperties``, clay and
  sand), where they used the registry value ``3.21e-5 m``. At a lowest-level
  height of about 50 m this makes the neutral drag coefficient about 2.8
  times larger in ``a**2``, so land fluxes and stress move.
* **Changed** — ``SurfaceLayerDiagnostics`` now writes
  ``surface_drag_coefficient_for_momentum_in_air`` and
  ``surface_drag_coefficient_for_heat_in_air`` into the state by default (its
  ``SurfaceLayerDrag`` outputs). Where another component also reports them, the
  one that ran last leaves its value in the state; each component uses its own.
* **Changed** — ``z0`` is no longer one of ``StableBoundaryLayer``'s JAX
  parameters (``jax_parameters()``): roughness is read from the state.
* **Changed** — ``SimplePhysics``' drag coefficients moved to
  ``ReedJablonowskiDrag`` and are no longer per-column parameters, so they can
  no longer be varied across ``Scenario`` columns. Vary another keyword, such
  as ``top_of_boundary_layer``, instead.
* **Changed** — ``SecondBEST`` discards its ``diagnostics`` list's results
  off land. Off land, the list's quantities (roughness length, albedos, drag
  coefficients, soil fields) are NaN, not 0, so a boundary layer that reads
  them on a sea cell in a plain loop fails loudly (zero roughness had given
  ``C_h = 10`` and 2.6 kW m^-2 there). The model's own fluxes and evaporation
  rate stay 0 off land. A non-land cell's ``soil_type`` is never read (``"clay"`` stands in for it).
  Land results are unchanged. ``CoupledSurface`` merges land cells only.
* **Changed** — A ``diagnostics=`` member that writes a quantity its parent
  writes itself, or a parent input the list does not supply (anything other
  than the drag coefficients, roughness length and soil fields), raises
  ``ValueError`` naming both at construction, in all five parents.
* **Fixed** — ``SecondBEST``, ``SurfaceLayerDrag`` and
  ``SurfaceLayerDiagnostics`` read their constants at construction, not in
  ``array_call``; results are unchanged.
* **Fixed** — The near-infrared land albedo of ``BareSoilAlbedo`` is
  ``2 * visible`` (0.32 for wet clay at the default soil moisture) where the
  surface kept the sea default of 0.06. That raises the near-infrared albedo
  by 0.26. As an estimate, not an RRTMG run: with about 200 W m^-2 of
  downward surface shortwave and half of it near-infrared, the land absorbs
  about 26 W m^-2 less.
* **Fixed** — ``BareSoilAlbedo`` now writes all four RRTMG albedos including
  ``surface_albedo_for_direct_near_infrared`` and
  ``surface_albedo_for_diffuse_near_infrared`` (``2 * visible``, previously
  left at the sea default ``0.06``). ``SecondBEST`` now owns
  ``area_type == "land"`` only (``land_ice`` belongs to
  ``LandIce``/``LandIceSurface``) and calls
  ``require_liquid_condensible("SecondBEST")``.
* **Fixed** — ``SecondBEST`` now evaluates saturation specific humidity with
  ``huang_q_sat`` at ``surface_air_pressure`` instead of the local Bolton fit
  at lowest-level ``air_pressure`` (matching ``LandIceSurface``). On the
  ``TestSecondBEST`` column cache (one 10 s step):
  ``surface_upward_latent_heat_flux`` ``14.8436 -> 15.0289 W m^-2``
  (``+0.185 W m^-2``), evaporation ``0.5130 -> 0.5194 mm day^-1``
  (``+0.0064 mm day^-1``), and ``surface_temperature``
  ``285.0007135 -> 285.0007121 K`` (``-1.39e-6 K``).
* **Added** — ``climt.io``, output plans: one declaration of what a run
  writes, used unchanged by the numba ``ColumnModel``, ``JaxColumnModel``,
  ``JaxGCM`` and plain sympl loops. Everything written is an
  ``Output(name, fields, steps)``: the fields go through the steps in order,
  and what leaves the last one is written, as in ``Output("daily",
  ["air_temperature"], [PressureLevels([50000]), Mean(Every(days=1))])`` or
  ``Output("hottest_day", ["surface_temperature"], [Mean(Every(days=1)),
  Max(Monthly())])``. Steps: ``PressureLevels``, ``ZonalMean``,
  ``GlobalMean``; ``Sample``, ``Mean``, ``Min``, ``Max``, with a period
  ``Every`` or ``Monthly``; and your own, from ``Transform``, ``TimeStep`` or,
  for Python code such as a tracker, ``HostStep``. Other public names:
  ``OutputPlan``, ``Checkpoint``, ``RunInterrupted``, ``latest_checkpoint``,
  ``PlanMonitor``, ``Derived``, ``RunStore``, ``open_run`` and ``ArraySpec``.
  NaN propagates, so a blow-up stays visible; only what follows
  ``PressureLevels`` ignores it, and stores ``n_valid_<field>``. Built
  models take a plan in ``run(n_steps, outputs=plan)`` and the new
  ``run_until(end_time, outputs=plan)``; ``plan.monitor(timestep)`` drives
  it from a sympl loop; ``run_function(n_steps, plan)`` stays pure for
  ``jax.grad``. Gridded output goes to zarr and tables to parquet, with
  ``run.json`` as the commit point; checkpoints and ``resume="latest"``
  continue a run (bit for bit for the built models), and SIGTERM/SIGINT
  checkpoint at the next cut. New ``io`` extra
  (``pip install "climt[io]"``: zarr, pyarrow, xarray); ``import climt``
  imports none of them. Documented in ``docs/user-guide/output.qmd`` and
  ``docs/user-guide/output_recipes.qmd``. The classes ``TimeMean``,
  ``TimeMin``, ``TimeMax``, ``Snapshot``, ``DeviceAnalysis`` and
  ``HostAnalysis`` of earlier development versions are gone, with their
  keywords ``emit=``, ``sample=``, ``levels=`` and ``reduce=``: finish a run
  started with them on the climt that started it.
* **Changed** — ``examples/aquaplanet/run.py`` writes its output through one
  ``OutputPlan``: daily global and zonal means of the profiles, daily global
  means of the surface fields and of ``toa_net_downward_radiative_flux``,
  and a checkpoint every ``--checkpoint-every`` days, into a store at
  ``<out>/<planet>_<mode>[_cork][_jax]/`` (``run`` and ``main`` return its
  path) in place of ``<out>/<planet>_<mode>[_cork][_jax].nc``. The
  hand-written daily accumulators and the rewrite-the-netCDF checkpoint are
  gone. Repeating a command continues the run from its newest checkpoint
  (the JAX models through ``run_until``; the numba sympl loops through
  ``plan.monitor()``, saving their own state beside each checkpoint). The
  run attributes moved to ``attributes.json``. The global-mean TOA flux is
  now named ``toa_net_downward_radiative_flux`` (was ``toa_net_flux``), and
  values keep the state's units: in the same group, convective precipitation
  is in mm day^-1 (Emanuel's) and stratiform precipitation in m s^-1
  (Huang's).
  ``examples/aquaplanet/figure.py`` reads the stores with
  ``climt.io.open_run``.
* **Changed** — ``JaxColumnModel`` and ``JaxGCM`` now carry ``"time_seconds"``
  (float64 scalar seconds since ``2000-01-01`` via
  ``climt._core.planet_time.seconds_since_epoch``), advancing it by ``dt`` each
  step and passing the start-of-step value through ``run_physics_step`` (new
  required keyword-only ``time`` argument) and ``_run_scheduled_entry`` (new
  ``time`` argument) to ``call_scheduled`` for every diagnostic, tendency, and
  stepper entry (including periodic ``UpdateFrequencyWrapper`` entries).
  Documented in ``CompiledComponent.__call__`` and
  ``docs/user-guide/compiled_models_jax.qmd`` ("Time inside compiled models").
* **Changed** — ``CoupledSurface`` and ``Surface`` now accept any positive
  ``datetime.timedelta`` coupling ``interval`` (dropping the requirement that it
  divides one Earth day), and ``_boundary_at_or_after`` counts coupling
  boundaries as multiples of ``interval`` from ``2000-01-01 00:00`` via
  ``epoch_for`` so non-Earth ``planet_day()`` intervals work.
* **Added** — ``KeplerInstellation`` diagnostic component
  (``climt._components.kepler_instellation``, exported from ``climt``) using
  ``climt._core.planet_time.star_position`` to compute ``solar_zenith_angle``,
  ``flux_adjustment_for_earth_sun_distance``, and ``solar_insolation`` for any
  planet profile with an ``[orbit]`` section (NumPy and JAX,
  ``has_jax_kernel = True``). Documented alongside "Time on other planets" in
  ``docs/user-guide/insolation.qmd`` and ``docs/api/KeplerInstellation.qmd``.
* **Fixed** — ``BergerSolarInsolation`` now declares ``eccentricity`` units as
  ``dimensionless`` (was ``radians``), with unit metadata updated in
  ``tests/cached_component_output/TestBergerSolarInsolation-{3d,column}-0.cache``.
* **Added** — Planet-time helpers (``planet_day``, ``planet_year``,
  ``planet_date``, ``PlanetDate``) exported from ``climt``, and shared
  Keplerian star-position solver ``climt._core.planet_time`` (``Orbit``,
  ``OrbitNotDefinedError``, ``epoch_for``, ``seconds_since_epoch``,
  ``star_position``). ``star_position`` uses a single ``xp`` implementation
  (NumPy or JAX, with no top-level ``jax`` import) and a fixed 8-step Newton
  solve for Kepler's equation.
* **Added** — ``[orbit]`` sections in all six built-in planet profiles
  (``earth``, ``mars``, ``titan``, ``trappist1e``, ``trappist1e_hab2``,
  ``hot_jupiter``) and Earth's six orbit constants in ``CLIMT_CONSTANTS``
  (``orbital_period``, ``obliquity``, ``eccentricity``,
  ``longitude_of_perihelion``, ``solar_longitude_at_epoch``,
  ``subsolar_longitude_at_epoch``; all angles in ``degrees``).
  ``load_atmospheric_properties`` / ``reset_atmospheric_properties`` now track
  and stack active orbit state via ``active_orbit_defined()`` and
  ``active_rotation_is_synchronous()``, reject partial ``[orbit]`` sections,
  refuse ``seconds_per_day`` in any profile section (it is a unit conversion
  of 86400 s, not a planet's day), and derive ``planetary_rotation_rate = 2π /
  orbital_period`` when ``synchronous_rotation = true`` (refusing profiles that
  also state ``planetary_rotation_rate``).
* **Changed** — ``trappist1e.toml`` and ``trappist1e_hab2.toml`` now use
  ``synchronous_rotation = true`` with THAI Table 1's 6.1-day orbital period
  (Fauchez et al. 2020), deriving ``planetary_rotation_rate = 1.19216e-5 s^-1``
  (+0.18 % vs the previous rounded ``1.19e-5 s^-1``); ``hot_jupiter.toml`` sets
  ``orbital_period = 305008.9954941547 s`` and derives
  ``planetary_rotation_rate`` within ``< 1e-7`` relative of ``2.06e-5 s^-1``.
* **Added** — ``climt.build_gcm`` and ``JaxGCM`` (``climt._core.gcm_jax``)
  pairing ``climt``'s JAX physics, wrapper, parameter, and surface-coupling
  machinery with ``gfs_dynamical_core.jax.pure_step`` (``gfs_setup`` /
  ``gfs_step``). Lazily imported to keep ``import climt`` JAX-free, enforces
  ``backend="jax"``, empty ``steppers``, Gauss-Legendre grids
  (``n_lon == 2 * n_lat - 1``), and the five supported ``dycore`` options.
  Documented in ``docs/user-guide/compiled_models_jax.qmd``.
* **Changed** — A JAX model's ``params`` hold only tunable numbers. Each
  component lists in ``jax_constant_fields`` the traced fields that are physical
  constants read from the registry when it is built (Emanuel's ``CPD``, ``RD``,
  ``G``; Huang's ``Cpd``, ``Lv``, ``Lf``, ``g``, ``epsilon``, saturation curve
  and ``T_freeze``; the boundary layer's ``Rd``, ``Cp``, ``g``, ``k``, ``Lv``,
  ``eps_v``, ``P0``; Codron's sea-water density and heat capacity). They stay
  compiled in; ``with_jax_parameters`` still accepts them. The demo column has
  49 parameters, down from 71.
* **Changed** — ``JaxColumnModel`` and ``JaxGCM`` share one run implementation
  and expose ``model.carry``. ``JaxGCM.run_function``'s function, called
  without a carry, rebuilds the dynamics' spectral state from the state it is
  given (``gfs_dynamical_core.jax.pure_step.spectral_state_from_grid``); it
  used to start the dynamics from the state the model was built with.
  ``JaxGCM.initial_carry()`` with no argument does the same for the current
  ``gcm.state``, not the build-time state.
  ``build_gcm`` raises ``ImportError`` naming the version if
  ``gfs_dynamical_core`` is older than 0.3.6.
* **Changed** — The builders refuse ``UpdateFrequencyWrapper`` around a bare
  ``Stepper``, which would reset the state to its last update on every skipped
  step. Components read host-side inputs through a declared ``host_inputs``
  and ``prepare_grid`` (``CodronOcean``), not a private ``_ocean_grid``. A kernel
  error raised while tracing keeps its own type.
* **Added** — ``build_column_model(..., backend="jax")`` returning a
  ``JaxColumnModel`` with pure JAX ``lax.scan`` / ``lax.cond`` execution,
  ``params`` extraction/validation, ``run_function`` for ``jax.grad`` and
  ``jax.vmap`` ensembles, 5-day gradient and parameter-vmap tests,
  ``benchmarks/jax_column_build.py`` (results in
  ``benchmarks/results/jax_column_build.json``), and user-guide documentation
  in ``docs/user-guide/compiled_models_jax.qmd``.
* **Changed** — ``scripts/experiments/stable_boundary_layer/night_side_column.py``
  condenses with ``HuangCondensation``; the TRAPPIST-1e night-side table and
  figure in ``docs/user-guide/stable_boundary_layer.qmd`` were regenerated.
* **Fixed** — ``CodronOcean`` computes ``surface_specific_humidity`` with
  Huang's saturation formula (mixed-phase water fits, or the active
  condensible's Rankine–Kirchhoff curve on non-water planets such as Titan) on
  both NumPy and JAX paths, replacing water-only Buck ``calculate_q_sat``
  (Earth sea humidity shifts by ~1.6 % at 290 K).
* **Added** — JAX parity tests covering ``EmanuelConvectionPython`` on Titan
  (methane condensible) and ``CodronOcean`` with ``minimum_temperature`` active.
* **Added** — JAX path for ``StableBoundaryLayer`` covering all ``surface_fluxes``,
  ``diffuse`` and ``stable_function`` options via ``solve_tridiagonal_jax``.
* **Added** — JAX path for ``HuangCondensation`` (mixed-phase Huang 2018 water
  fits and Rankine–Kirchhoff saturation for other condensibles).
* **Added** — JAX path for ``CorkShortwaveRadiation`` (delta-Eddington
  two-stream with adding, Rayleigh scattering, and cloud mixing) for 5- and 6-D
  pre-mixed correlated-k tables.
* **Added** — JAX CORK optics (``compute_tau_jax``) and ``CorkLongwaveRadiation``
  JAX path now support 5-D (Titan) and 6-D (TRAPPIST-1e) correlated-k tables in
  addition to 7-D Earth tables.
* **Added** — JAX batched tridiagonal solver ``solve_tridiagonal_jax`` in
  ``climt._core.tridiagonal_jax`` (Thomas algorithm via ``jax.lax.scan``).
* **Added** — Three-planet aquaplanet suite (``examples/aquaplanet/``) running
  Earth, Titan, and TRAPPIST-1e (THAI Hab1) in both single-column and T24 GCM
  modes from one shared component list (SOCRATES radiation, ``HuangCondensation``,
  ``EmanuelConvectionPython``, ``SimCloud``, ``StableBoundaryLayer``, and a
  ``CoupledSurface``/``CodronOcean`` slab), plus ``figure.py`` for side-by-side
  column-vs-GCM comparison and a ``--radiation cork`` switch (numba CORK
  clear-sky reference for the JAX three-planet demo).
* **Added** — Profile ``[composition]`` support in
  ``load_atmospheric_properties`` / ``reset_atmospheric_properties``
  (``active_composition()``) so ``get_default_state`` populates gas mole
  fractions from the active profile without registering state quantities as
  sympl constants; ``titan.toml`` dry air updated to N2 + 0.1% H2
  (27.99 g/mol, 297.05 J/kg/K) and ``trappist1e.toml`` populated with THAI Hab1
  composition.
* **Fixed** — ``bulk_fluxes``, ``bulk_flux_derivatives``, ``CodronOcean``, and
  ``SimCloud`` (both NumPy and JAX paths) follow the active condensible (e.g.
  Titan's liquid methane density, heat capacity, latent heat, and
  Rankine–Kirchhoff saturation curve) while keeping water bit-identical.
* **Added** — ``StableBoundaryLayer``, the boundary layer of Louis (1979) written
  for climt by Shijil Amin (MS thesis, IISER Pune, 2025). Its stability functions
  never reach zero, so a cold surface stays coupled to the air where
  ``SimpleBoundaryLayer`` switches exchange off; use it for night sides and
  polar winters. Same inputs, outputs and ``surface_fluxes`` modes as
  ``SimpleBoundaryLayer``. Defaults: a long-tailed stable function (no ceiling
  on the heat flux to a cold surface), Louis's eq. 24 with its units misprint
  corrected, 1 m/s gustiness and a 1e-3 s^-1 shear floor. Docs page
  ``stable_boundary_layer.qmd`` with a TRAPPIST-1e night-side test.
* **Fixed** — ``HuangCondensation`` melts the ice it rains out: each layer
  warmer than freezing melts what it can on the way down, and the lowest layer
  melts the rest. It released the latent heat of fusion for the ice share but
  never took it back, so a column that made ice gained energy (−9.6 W m⁻² at
  the top of page 9's converged tour column). Runs with
  ``amip_runs.py --condensation huang`` (now the default) made before this fix
  had that spurious heat source.
* **Changed** — Examples, scripts, benchmarks and the modelling tour condense
  with ``HuangCondensation`` (mixed-phase saturation) instead of
  ``GridScaleCondensation``; the tour's moist equilibria were regenerated.
* **Changed** — climt needs sympl ≥ 0.5.2, which exports ``get_condensible_map``;
  climt imported it from sympl's private ``sympl._core.constants``.
* **Changed** — Gas molar masses have one value. ``CLIMT_CONSTANTS`` holds
  ``molar_mass_of_water_vapor``, ``_carbon_dioxide``, ``_ozone``, ``_methane``,
  ``_nitrous_oxide``, ``_oxygen`` and Earth's ``molar_mass_of_dry_air``, so they
  are registered on import; profiles no longer restate the gases' (their
  ``[gas_species]`` sections are gone) and state only their dry air's. CORK
  reads them from the registry (``cork.common.molar_mass_ratio``) instead of its
  own table, so on another planet it converts mole fractions with that planet's
  dry-air molar mass (it used Earth's 28.970 g mol⁻¹ everywhere). Earth results
  do not move. SOCRATES drops its fallback for a missing dry-air molar mass.
* **Changed** — The model top's pressure is part of the grid, not a constant.
  ``get_grid(p_toa_in_Pa=20.0)`` builds the grid with it, and
  ``HybridSigmaPressureDiagnosticComponent`` and ``DcmipInitialConditions``
  read it back as the top interface's ``a`` coordinate (``b`` is zero there),
  through ``climt._core.initialization.top_of_model_pressure``. The
  ``top_of_model_pressure`` constant is gone: ``get_grid`` used to overwrite
  it, so building a second grid changed the pressures diagnosed on the first.
* **Removed** — ``SlabSurface``'s Ekman option (``include_ekman``,
  ``equatorial_ekman_cap_latitude``, the ``ekman_heat_transport_convergence``
  and ``ekman_pumping`` diagnostics) and the spherical operators only it used
  (``climt._core.horizontal_operators``). Ocean heat transport enters
  ``SlabSurface`` only as the prescribed q-flux
  ``ocean_heat_transport_convergence``; use ``CodronOcean`` for wind-driven
  transport.
* **Changed** — ``SlabSurface`` reads one slab density,
  ``surface_material_density``, in sea and land columns alike (sea columns read
  ``sea_water_density``, now removed from the registry). Its default is the
  registry's ``density_of_sea_water``, 1026 kg m⁻³ (was 1000 kg m⁻³), and it can
  vary in space to represent other slabs, a swamp for instance. A default-built
  land column's slab, and ``BucketHydrology``'s soil, which read the same field,
  are 2.6 % heavier.
* **Changed** — The surface stress has one name, CF's
  ``surface_downward_eastward_stress`` / ``_northward_stress`` (the registry's
  since 2017). ``SimpleBoundaryLayer`` writes it (was ``eastward_wind_stress`` /
  ``northward_wind_stress``) and ``ThicknessDistributionSeaIce``, ``CodronOcean``
  and ``SlabSurface`` read it; under another surface it is what that surface
  passes down. The one-component ``CoupledSurface`` no longer returns the
  window-mean stress it forces the ocean with, which under one name would
  overwrite the atmosphere's.
* **Changed** — ``ThicknessDistributionSeaIce`` reports its mean ice thickness
  and snow thickness as ``sea_ice_thickness`` and ``surface_snow_thickness``,
  the names ``SeaIce`` (and for snow ``LandIce`` and ``SecondBEST``) use (were
  ``sea_ice_mean_thickness`` and ``snow_depth_on_sea_ice``).
* **Changed** — The solar zenith angle has one name, ``solar_zenith_angle``
  (CF's, and ``BergerSolarInsolation``'s since 2016). ``Instellation`` writes it
  and every shortwave scheme (RRTMG, CORK, SOCRATES) reads it; ``zenith_angle``
  is gone from the registry. ``BergerSolarInsolation`` now feeds the radiation
  directly. ``tests/test_quantity_names.py`` pins the names unified so far.
* **Fixed** — ``SlabSurface(include_ekman=True)`` reported the total q-flux
  (prescribed + Ekman) under its input's own name,
  ``ocean_heat_transport_convergence``. Merged into the state, it replaced the
  input, so the Ekman term was added again on every step (15 → 4717 → 9418 W m⁻²
  over three steps at the worst cell of a test grid). That diagnostic is
  removed: the applied q-flux is the input plus
  ``ekman_heat_transport_convergence``.
* **Changed** — ``CodronOcean(prescribed_heat_convergence=True)`` and
  ``CoupledSurface`` read the prescribed q-flux as
  ``ocean_heat_transport_convergence``, the name ``SlabSurface`` has read since
  July 2026 (was ``prescribed_ocean_heat_convergence``, removed from the
  registry).
* **Changed** — Physical constants are no longer constructor arguments.
  ``SimpleBoundaryLayer`` reads ``von_karman_constant`` from the registry (0.4,
  as before), and ``BucketHydrology`` reads ``latent_heat_of_vaporization``
  (sympl's water: 2.5 × 10⁶ J kg⁻¹; the bucket's own default was 2.26 × 10⁶, so a
  bucket built with defaults now evaporates about 10 % less water per W m⁻² of
  latent heat flux; callers that passed the registry's value, as the AMIP runs
  did, are unchanged). ``BucketHydrology`` refuses a condensible with no liquid
  phase. ``SecondBEST``'s drag diagnostics are named as the registry names them,
  ``surface_drag_coefficient_for_heat_in_air`` and ``_momentum_in_air``.
  ``EmanuelConvectionPython`` refuses the keywords ``CPD``, ``RD`` and ``G``:
  they are the registry's dry-air heat capacity, gas constant and gravity.
  ``CodronOcean`` no longer takes ``sea_water_density`` or
  ``sea_water_heat_capacity``: they are the registry's ``density_of_sea_water``
  and ``heat_capacity_of_sea_water``.
* **Changed** — The condensible is sympl's. A profile's ``[condensible]
  species`` names it as sympl does (``water``, ``methane``, ``carbon_dioxide``;
  was ``h2o``, ``ch4``, ``co2``), and the loader calls
  ``sympl.set_condensible_name``, so every component reading sympl's
  ``*_phase`` aliases (GFS's virtual temperature and moist cp, DryConvection,
  CodronOcean, ...) sees the profile's species. Before, those stayed water's
  while climt read a parallel ``*_condensible_*`` set; that set is removed, and
  each constant is stated once, under the species' own name
  (``density_of_liquid_methane``). A profile with the old names is refused with
  the new name. ``reference_surface_air_pressure`` and ``_temperature`` became
  sympl's ``reference_air_pressure`` and ``reference_air_temperature``;
  ``molar_mass_of_condensible`` became ``molar_mass_of_<species>``. Water's
  constants are sympl's (c_pv 1846 J kg⁻¹ K⁻¹, L_v 2.5 × 10⁶ J kg⁻¹; Emanuel used
  1870 and 2.501 × 10⁶), so Earth's Emanuel convection moves slightly (the
  modelling tour's 5-min column TOA imbalance: −0.57 → −0.56 W m⁻²). Emanuel's
  2500 J kg⁻¹ K⁻¹ for water condensate is now the default of a constructor
  argument, ``condensate_heat_capacity``.
* **Added** — ``triple_point_pressure_of_<species>`` is required in a profile.
  Where it is above the planet's ``reference_air_pressure`` (CO₂ on Mars) the
  condensate is the solid: climt uses its heat capacity, density and latent heat
  of sublimation, and ``LandIce`` and ``SeaIce`` refuse to run.
* **Changed** — One registry value per physical constant. climt registers
  (``climt._core.constants.CLIMT_CONSTANTS``) ``heat_capacity_of_sea_water`` =
  3991.87 J kg⁻¹ K⁻¹ (TEOS-10's cp0; was 3985), ``density_of_sea_water`` = 1026
  kg m⁻³, ``freezing_temperature_of_sea_water`` = 271.35 K,
  ``density_of_snow_on_sea_ice`` = 300 kg m⁻³ and
  ``thermal_conductivity_of_snow_on_sea_ice`` = 0.31 W m⁻¹ K⁻¹ (wind-packed snow
  on sea ice, distinct from the fresh snow of ``density_of_solid_phase_as_snow``),
  and sets the melting point of ice, ``freezing_temperature_of_liquid_phase`` (and
  ``freezing_temperature_of_liquid_water``), to 273.15 K (was sympl's 273.0); this
  moves the melting point of ``LandIceSurface``, ``SeaIce`` and SecondBEST by
  0.15 K. ``CodronOcean``'s ``sea_water_density`` and
  ``sea_water_heat_capacity`` now default to the registry (c was 3994), as do the
  physical constants of the sea ice's ``SeaIceParameters`` (ice density 916.7 kg
  m⁻³, conductivity 2.22 W m⁻¹ K⁻¹ and L_f 3.3355 × 10⁵ J kg⁻¹, were 917, 2.17 and
  3.34 × 10⁵). The default state's ``sea_water_density`` (``SlabSurface``) is the
  registry's 1026 kg m⁻³ (was 1029). ``ThicknessDistributionSeaIce`` runs under
  the unyt backend, and ``adjust_below`` reads the ocean's layer temperatures in
  their own units.

* **New feature** — ``ThicknessDistributionSeaIce``: sea ice with a thickness
  distribution in every sea cell (Toppaladoddi and Wettlaufer), stage 1, without
  drift. Each cell holds open water and 26 thickness categories with their area,
  volume and one snow depth. Ice and snow have no heat capacity, growth and melt
  move ice along thickness (climt-fv, an optional dependency), and the mechanics
  spreads it in thickness without changing its volume. The energy closes to
  round-off every step (``sea_ice_energy_residual``). It is the upper surface of a
  ``CoupledSurface`` stack over ``CodronOcean``: it passes its heat down, and after
  each ocean step turns water below freezing into new ice (``adjust_below``).
  ``initial_sea_ice_state`` starts it ice-free from an ocean-only state.
  ``mechanics="toppaladoddi2023"`` reproduces their literal thinning and export,
  which does not conserve energy. See the user guide's sea-ice page.

* **New feature** — ``SimCloud`` has a JAX kernel (``simcloud_jax``), selected
  when the state holds ``jax.Array`` values (64-bit required). It agrees with the
  NumPy reference ``simcloud_core`` to 1e-12 (relative for ``q_sat`` above 1 kg/kg), stratocumulus levels included. Its
  tunable numbers (``qcl_val``, ``park_a``, ``linear_a_surf`` and the rest) are
  traced, so cloud fields can be differentiated with respect to them, and
  changing them does not recompile; the physical constants and
  ``do_add_stratocumulus`` are static. Gradients with respect to temperature,
  humidity and the numbers stay finite on land, in columns without an
  inversion and in saturated surface air. The Lambert W in the lifting
  condensation level has an exact derivative. Results with NumPy input are
  unchanged, bit for bit.

* **New feature** — ``CoupledSurface`` also takes a list of ``Surface`` objects
  and then owns every surface of a run: sea, land, land ice, and one surface over
  another (sea ice over an ocean). Each model has its own cells and its own
  interval. The wrapper computes the turbulent fluxes after the dycore, steps the
  models with them and returns them for the boundary layer to apply over the next
  step, so the atmosphere and the surfaces exchange the same heat and water.
  ``prime`` starts or restarts a run, and ``interface_residual`` and
  ``last_closure`` check the budgets. The new ``LandIceSurface`` steps
  ``LandIce`` on the land-ice columns of a state. The one-component form is
  unchanged.

* **Changed** — the Earth driver ``examples/simcloud_test/amip_runs.py`` couples
  sea, land and land ice through one ``CoupledSurface``. ``BucketHydrology`` and
  ``SurfaceSpecificHumidity`` are no longer in its dycore list, the fluxes no
  longer lag the surface by a step, and the latent heat of the land is now the
  boundary layer's. Results change slightly for every ``--ocean`` choice.

* **Fix** — ``SecondBEST`` reports ``evaporation_rate`` in m s⁻¹ of liquid water, as
  ``BucketHydrology`` and ``bulk_fluxes`` do. It was divided by the density of air
  and so about 800 times too large. Its heat fluxes and soil are unchanged.

* **Changed** — the shared ``bulk_fluxes`` formula (``climt._core.surface_fluxes``)
  uses climt's constants and returns ``evaporation_rate`` in m s⁻¹ of liquid
  water. This changes the fluxes of ``DataOcean(compute_fluxes=True)`` slightly.

* **New feature** — ``CoupledSurface`` wraps a surface ``Stepper`` such as
  ``CodronOcean`` so that a driver couples it with ``state.update(ocean(state))``,
  the call it uses for ``DataOcean``. It averages the atmosphere's surface
  forcing (``SurfaceForcingAccumulator``) over each coupling ``interval``
  (default 1 h), steps the component on its own ``build_column_model`` on each
  boundary, and returns the component's outputs, diagnostics and mean forcing
  on its ``area_type`` cells, copying every other cell from the state. A
  checkpoint on a boundary (``state_on_boundary()``) restarts bit for bit.
  ``MonthlyClimatology`` supplies a prescribed input (for example
  ``prescribed_ocean_heat_convergence``) from a monthly file on the model grid,
  with ``DataOcean``'s mean-preserving mid-month interpolation solved with the
  calendar's month lengths (``mid_month_values`` gains ``month_lengths``).

* **New feature** — ``CodronOcean``, a two-layer "dynamical slab" ocean
  (Codron 2012; Bhatnagar et al. 2026, Case 7b defaults) with Ekman and
  Sverdrup transport, Gent–McWilliams eddy transport, horizontal diffusion and
  convective adjustment, ported from the Generic-PCM rev. 3423 Fortran as
  finite volumes on the atmosphere's grid with closed faces at land and sea
  ice. It is a sympl ``Stepper`` advanced once per coupling interval by
  ``build_column_model`` (never inside ``GFSDynamicalCore``), forced by the
  interval means from ``SurfaceForcingAccumulator``; it refuses ``Scenarios``
  and raises ``ValueError`` if ``substep_seconds`` exceeds the polar-row
  diffusion limit. NumPy kernels are the reference, with JAX kernels (parity
  ~1e-13 K under ``jax.jit``, differentiable) selected when the state holds
  ``jax.Array`` values. New default state fields ``deep_ocean_temperature``
  (290 K) and ``surface_net_downward_heat_flux``.
  ``scripts/experiments/codron_aquaplanet.py`` compares it with a pure slab
  in an aquaplanet.

* **New feature** — ``SurfaceLayerDiagnostics`` reports ``air_temperature_at_2m``,
  ``specific_humidity_at_2m``, ``eastward_wind_at_10m`` and
  ``northward_wind_at_10m`` from the BEST surface-layer profile, with NumPy
  and JAX kernels.

* **Deprecation** — ``SlabSurface(include_ekman=True)`` now emits a
  ``DeprecationWarning``: it transports the surface temperature with no return
  flow, which overstates upwelling cooling roughly 30-fold. Its numbers are
  unchanged. Use ``CodronOcean``.

* **Condensible thermodynamics for any planet; Emanuel rain on Titan** —
  user-visible changes:

  - Profiles state measured condensible properties and the loader derives
    the rest: the vapour gas constant from ``molar_mass_of_condensible``,
    and, for ``saturation_vapor_pressure = "rankine_kirchhoff"`` (the default
    for non-water condensibles), the saturation curve by Rankine–Kirchhoff
    through a stated point (``saturation_reference_*``) with Kirchhoff's
    ``L(T)``. Water keeps its empirical fits; Earth results are bit-identical.
  - ``freezing_point_of_condensible`` now only marks where condensate freezes.
    The latent heat's reference temperature
    (``latent_heat_reference_temperature_of_condensible``), homogeneous
    freezing and the latent heat of fusion are separate keys.
  - Titan: methane's latent heat is carried from its boiling point to the
    triple point (5.36e5, not 5.1e5 J/kg), ``e_s`` is anchored at the triple
    point (117 hPa, not 132), the drops are liquid CH4–N2 down to 80 K
    (not 90.69 K), and the methane convection cut-off moves from 61.5 to
    63.6 K.
  - Emanuel's fall speeds (``OMTRAIN``/``OMTSNOW``, and the Fortran
    ``speed_water_droplets``/``speed_snow``) default to Emanuel's Earth values
    carried to the loaded planet by the drag balance; unchanged on Earth,
    45.7 Pa/s for rain on TRAPPIST-1e, 5.0 Pa/s on Titan. New user-guide page
    "Falling precipitation on Earth and Titan".
  - ``GridScaleCondensation``, ``HuangCondensation``,
    ``SundqvistCondensation``, ``SimCloud``, ``SurfaceSpecificHumidity``,
    ``SimplePhysics`` and ``SimpleBoundaryLayer`` follow the active
    condensible: its saturation curve, latent heats, liquid density and gas
    constant. They were water-only before and silently treated Titan's
    methane as water. On Earth they are bit-identical. The older
    ``EmanuelConvectionPythonComponent`` now refuses a condensible other
    than water, as the Fortran ``EmanuelConvection`` does.

* **CORK band edges (SOCRATES Phase 3)** — user-visible changes:

  - Earth CORK LW results change: H2O is now interpolated in log-k on a
    10-node H2O grid. For example, moist RCE goes from 279.79 K to 278.06 K,
    and the modelling tour's runaway threshold moves from about +5 % to
    between +7 and +8 % sunlight.
  - The default TRAPPIST-1e Hab1, Hab2 and Mars tables are now the 8 g-point
    (``_g8``) variants: more accurate (mean |dQ| against line-by-line, g2 to
    g8, Hab1 0.38 to 0.29, Hab2 0.43 to 0.07, Mars 5.18 to 0.89 K/day) and
    about 2x slower per call (2.1 to 4.0 ms). ``_g2`` and ``_g8`` variants
    ship alongside.
  - The SW solar source of CORK tables is no longer divided by the number of
    g-points.
  - ``get_default_state`` sizes band dimensions from the components passed,
    and raises ``ValueError`` when they declare different band counts;
    before, the last-built component silently won.

* **SOCRATES 25.11 radiation** — new ``SocratesLongwave`` and
  ``SocratesShortwave`` components (in ``climt._components.socrates``,
  exported from ``climt``) wrapping the Met Office SOCRATES 25.11 two-stream
  RUNES code via the new ``_socrates`` CFFI extension in ``climt-fortran``,
  building on Giridharan Sankar's original SOCRATES wrapper (commits
  ``1a26803f``, ``f4675149``, ``c7ab54d6``). Default Earth spectral files
  (``sp_lw_ga9`` with 9 LW bands, ``sp_sw_ga9`` with 6 SW bands, their ``_k``
  tables, and ``mcica_data``) are packaged under ``climt/_data/socrates/``;
  planetary spectral sets for TRAPPIST-1e Hab1 (``sp_lw_17_trappist1e`` /
  ``sp_sw_42_trappist1e``), TRAPPIST-1e Hab2 (``sp_lw_17_dsa_mars`` /
  ``sp_sw_42_dsa_mars_trappist1``), and sun-lit Mars with SO2
  (``sp_lw_17_dsa_mars_so2`` / ``sp_sw_42_dsa_mars_sun_so2`` +
  ``mcica_data_mars_dsa``) are downloaded on demand from the
  ``socrates-spectra-v1`` GitHub release on ``CliMT/climt``, SHA-256
  verified, and cached in ``$CLIMT_SOCRATES_DATA_DIR``,
  ``$XDG_CACHE_HOME/climt/socrates``, or ``~/.cache/climt/socrates``.
  Dry-air mole-fraction gas inputs (11 core state gases required when listed
  in the spectral file; all other absorbers zero unless requested via
  ``trace_gases``) are converted to moist-air mass fractions using the active
  profile's ``molar_mass_of_dry_air`` (raising ``ValueError`` if any mass
  fraction exceeds 1), and climt/RRTMG in-cloud water paths (kg m^-2) and
  particle sizes (micrometres) are converted internally to RUNES gridbox-mean
  mixing ratios, phase-split cloud fractions, and metres (including
  Ebert--Curry to Fu to SOCRATES type-8 ``D_e`` scaling), with
  ``cloud_overlap_method`` (``"clear_only"``, ``"random"``,
  ``"maximum_random"``, ``"exponential_random"``), ``mcica``, ``seed``, and
  optional ``band_fluxes``. Note that SOCRATES internally hard-codes dry-air
  molar mass (``0.028966 kg mol^-1`` in ``rad_ccf.F90``) in its
  self-broadening gas fraction and H2O foreign-continuum routines.

* **New feature** — Differentiable JAX kernels for ``EmanuelConvectionPython``
  and ``CorkLongwaveRadiation`` (7-D pre-mixed correlated-k path), merged from
  ``jax-research`` behind parity tests against the numba reference kernels
  (``rtol = atol = 1e-10`` for Emanuel; ``rtol = 1e-6`` for CORK longwave) and
  available via the optional ``climt[jax]`` extra (``jax>=0.10.1``,
  ``jaxlib>=0.10.1``). JAX is imported lazily so ``import climt`` never loads
  JAX or mutates its global configuration; calling a JAX kernel with 64-bit
  mode disabled raises ``JaxPrecisionError`` with the fix, and uncovered CORK
  configurations raise explicit ``NotImplementedError`` messages. Vectorising
  the Emanuel JAX kernel's per-level loops reduced its traced graph from
  63,262 to 2,983 forward equations (180,701 to 5,152 for ``jax.grad``) and
  cut CPU gradient first-call compile time from ~751 s to ~2.5 s (pinned by
  ``tests/test_emanuel_jax_budget.py``).

* **Column models on raw arrays** — new ``climt.build_column_model`` compiles
  tendency, diagnostic and stepper components once against an example state
  and returns a ``climt.ColumnModel`` whose ``step``/``run`` reproduce the
  sympl loop (Euler or Adams-Bashforth, prescribed quantities) on NumPy
  arrays; ``run`` returns a ``climt.RunResult`` with ``to_xarray()``.
  ``GrayLongwaveRadiation`` and ``DryConvectiveAdjustment`` now read their
  constants once at construction, as ``SimplePhysics`` does: construct a new
  one after changing constants.

* **Scenarios** — ``build_column_model(..., scenarios=climt.Scenarios(n, inputs,
  parameters))`` runs ``n`` single-column scenarios as the columns of one model
  (a one-column state is expanded along ``lon``), with per-scenario inputs,
  per-column parameters and grouped parameters
  (``RRTMGShortwave.grouped_parameters = {"stellar_irradiance": ...}``; the
  non-McICA path now re-initialises the Fortran when the solar constant
  changes). ``ColumnModel.to_state(scenario=i)`` returns one column. A
  ``UnytTimeDelta`` timestep now works. A scenario input carrying units
  (a unyt array, or a ``DataArray`` with ``units``) is converted to the
  state's units at build time (e.g. ``degC`` to ``K``); a scenario parameter
  carrying units is refused.

* **Threads** — ``build_column_model(..., threads=None)`` chooses numba's
  thread count for ``ColumnModel.run`` (1 below ``PARALLEL_MIN_COLUMNS``
  columns, else ``NUMBA_NUM_THREADS``); ``run`` restores the previous count on
  exit, also on an exception. ``benchmarks/scm_build.py`` (results in
  ``benchmarks/results/scm_build.json``) shows negligible threading gains
  for the GMD column (within about 8%, with no consistent sign), since RRTMG
  runs serially; ``PARALLEL_MIN_COLUMNS``
  stays at 32.
  New user-guide page "Column ensembles" and example
  ``examples/scm_ensemble.py``.

* **RRTMGShortwave solar constant (behaviour change, sympl path too)** —
  ``RRTMGShortwave`` now re-initialises the Fortran when its solar constant
  changes, so two instances with different stellar irradiance each use their
  own value. Before, the value of the last-constructed instance was used by all.

* **Per-column Emanuel parameters** — ``EmanuelConvectionPython``'s numba
  kernel takes per-column parameter arrays (all ``EmanuelParams`` fields
  except ``IPBL``, ``MINORIG``, ``DELT0`` and ``RD``) and has serial and parallel
  variants. New ``climt.with_parameters`` returns a copy of
  a component with per-column values for its declared parameters.

* **Requires climt-fortran 2.0** — climt now needs ``climt-fortran>=2,<3``
  (interface version 2): cffi, no Cython; simple physics and dcmip removed
  from it, now numba in climt. climt-fortran 2 depends on numba, so
  installing climt where climt-fortran wheels exist pulls numba in.

* **Numba ports** — ``SimplePhysics`` and ``DcmipInitialConditions`` now run
  on numba and no longer need ``climt-fortran``, so they also work in Pyodide.
  ``SimplePhysics``'s kernel takes per-column parameter arrays. Four
  behaviour changes. ``SimplePhysics`` reads its constants once at
  construction instead of on every call, so a constant changed afterwards
  (with ``climt.set_constants_from_dict`` or ``sympl.set_constant``) does
  not reach an existing ``SimplePhysics``; construct a new one after
  changing constants. The Fortran's "Using internal values" message, printed
  on every ``SimplePhysics`` call with internal SST, is gone.
  ``DcmipInitialConditions`` reads ``add_perturbation`` as a truth value:
  the wrapper used to test ``perturb is True``, so ``add_perturbation=1`` or
  ``numpy.True_`` silently gave no perturbation. With
  ``surface_fluxes=False`` and ``boundary_layer=True``, the boundary-layer
  diffusivities Km and Ke are now zero, so the boundary layer does no
  diffusion; the Fortran read uninitialised memory there.
  The internal SST (``use_external_surface_temperature=False``) is fixed. Two
  bugs inherited from the Fortran made it wrong. ``simulate_cyclone`` was
  inverted: ``True`` gave the latitude-dependent SST of the moist baroclinic
  wave, and ``False`` gave the constant 302.15 K of the tropical cyclone test.
  The latitude-dependent formula also received latitude in degrees, though it
  is written for radians. Now ``simulate_cyclone=True`` gives the constant
  302.15 K, and ``False`` gives the latitude-dependent SST, computed in
  radians. Results with an external SST (the default) are unchanged.

* **Packaging** — climt is now a pure-Python package. The compiled extensions
  (RRTMG and Fortran Emanuel convection) moved to the companion package
  ``climt-fortran``; climt requires ``climt-fortran>=2,<3``, which pip
  installs automatically everywhere except Pyodide (emscripten). Simple
  physics and DCMIP initial conditions are numba code in climt itself, not
  in ``climt-fortran``. On platforms without binaries ``climt-fortran``
  installs as a stub. ``climt.list_components()`` reports which components
  are available and why not, and using an unavailable one raises
  ``climt.FortranUnavailableError`` (an ``ImportError``) naming the fix.
  climt itself still lists numba as the optional extra
  ``pip install "climt[numba]"``, but ``climt-fortran`` 2 requires numba, so
  any install with compiled ``climt-fortran`` has it. Python 3.10 or newer is
  declared, and ``setup.py`` is removed in favour of ``pyproject.toml``.
  ``climt.has_fortran_extensions()`` now returns ``True`` only when all the
  extension modules load; it used to check only ``_simple_physics``. The
  ``CLIMT_PURE_PYTHON`` build variable is still accepted but does nothing,
  since every climt build is now pure Python. For a development install,
  ``pip install ./fortran`` (or ``CLIMT_FORTRAN_STUB=1 pip install ./fortran``
  without a Fortran toolchain) must come before ``pip install -e .`` until
  ``climt-fortran`` 2.0.0 is published on PyPI.

* **Fix (behaviour change)** — ``SimpleBoundaryLayer`` diffuses dry static
  energy ``Cp T + g z`` instead of temperature, as Frierson, Held &
  Zurita-Gotor (2006) do. Diffusing ``T`` itself pulled a well-mixed boundary
  layer toward isothermal rather than dry-adiabatic, leaving a stable layer
  near the ground. In a moist column that layer held Emanuel convection's
  cloud-base closure negative, so the scheme barely fired. The bulk sensible
  flux now uses ``T_s - (T_0 + g z_0 / Cp)``. ``diffuse='temperature'`` keeps
  the old behaviour.

* **Fix (behaviour change)** — ``GridScaleCondensation``'s
  ``precipitation_amount`` diagnostic is now the ``kg m^-2`` accumulation it
  declares. It was ``-1/1000`` of the true value: the layer thickness was
  taken as ``p_int[k + 1] - p_int[k]`` although climt's interface pressures
  are bottom-first (so every layer contributed with the wrong sign), and the
  result was additionally divided by the density of liquid water, turning a
  mass per unit area into a depth in metres. Anyone reading that diagnostic
  saw a negative number a thousand times too small; the mm/day rate derived
  from it was wrong by the same factor.

* **Fix** — ``GridScaleCondensation`` no longer condenses in a layer whose
  saturation specific humidity is non-positive. Near the model lid (20 Pa by
  default) the Bolton denominator ``p - (1 - eps) * es`` can go negative for a
  warm layer, which made ``q_sat`` negative; a bone-dry layer then read as
  supersaturated and the component *created* water vapour and cooled the
  layer, reporting it as negative precipitation. A dry column now reports
  exactly ``0.0`` and is left untouched.

* **Fix** — ``SimpleBoundaryLayer`` and ``EmanuelConvectionPython`` coerce the
  timestep to a plain ``float`` before entering their numba kernels. Under
  sympl's ``UnytBackend``, ``UnytTimeDelta.total_seconds()`` returns a
  ``unyt_quantity`` in seconds; numba strips the units on the way in, but with
  the JIT disabled — which is every Pyodide/in-browser run, since Pyodide has
  no numba at all — the units survived into arithmetic with dimensionless
  quantities and the components died with ``unyt.UnitOperationError``. Both
  now run in the browser.

* **Fix** — ``CorkLongwaveRadiation`` raises when its longwave result is not
  finite, instead of returning NaN. A blown-up column now says so at the point
  it blows up, rather than silently producing an empty figure several steps
  later.

* **Docs** — the in-browser *Modelling Tour* pages gain their time-integration
  helpers in ``docs/modelling-tour/_tour/`` (``stepping``, ``budgets``,
  ``states``, ``assets``, ``tables``), all exercised natively by
  ``tests/test_modelling_tour.py``. The standalone live-RCE walkthrough
  (``docs/radiative-transfer/09-live-rce.qmd``) is retired into that tour.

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
