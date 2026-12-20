# AGENTS.md

Rules for anyone, person or agent, who adds to climt. They exist so that climt
keeps one name for each quantity, one value for each constant, and one place for
each kind of configuration, and so that no later refactor has to undo a
shortcut. Read this before adding a component, a state field, a constant or a
planet profile.

## Where configuration lives

The split is the one in Monteiro et al. (2018, GMD 11, 3781), Fig. 5 and §5.2:

| What | Where it goes | Examples |
|---|---|---|
| Physical constant | sympl's constants (`get_constant`, `set_constant`). climt's own constants: `CLIMT_CONSTANTS` in `climt/_core/constants.py`. A planet's values: its profile in `climt/_data/atmospheric_properties/`. | `gravitational_acceleration`, `heat_capacity_of_sea_water` |
| Condensible constant | Stored once per species, under sympl's name for it (`density_of_liquid_methane`). Read through sympl's `*_phase` aliases, or `climt._core.condensibles.condensible_constant()` for the few sympl has no alias for. | `gas_constant_of_vapor_phase`, `condensible_constant("triple_point_pressure")` |
| Algorithmic parameter | A keyword of the component's constructor. | entrainment coefficient, update interval, Emanuel's `condensate_heat_capacity` |
| Model quantity (state field) | climt's quantity registry, `default_values` in `climt/_core/initialization.py`. Use the CF standard name where one exists. | `air_temperature`, `mole_fraction_of_hydrogen_in_air` |
| Interfacial configuration | A sympl wrapper. | `TimeDifferencingWrapper`, `UpdateFrequencyWrapper` |

Never:

- pass a physical constant as a constructor keyword;
- register a state quantity (a gas amount, a field that can vary in space) as a sympl constant;
- write a physical constant as a literal in a kernel. Read it with `get_constant` when the component is built and pass it in.

## One name per quantity

Before you add a name, look for it:

1. sympl's constants: `python -c "import climt; climt.list_available_constants()"`, and sympl's condensible map (`sympl.get_condensible_map("water")`).
2. climt's registry and components: `climt._core.initialization.default_values`, and `grep -rn '"<name>"' climt` for the property dictionaries.
3. The CF standard name table.

If the quantity already has a name, use it, even if you would have chosen another.
If you find two names for one quantity, keep the older (`git log -S '"<name>"'`)
and remove the other in the same change, with its tests and docs.

A name says what the quantity is, not who computes it or who reads it. The stress
on a surface is `surface_downward_eastward_stress` whether the air exerts it or
the sea ice above passes it down; it was once also `eastward_wind_stress`, and a
coupler only translated one into the other. When you unify a pair, add it to
`tests/test_quantity_names.py`.

Two traps that one name per quantity exposes:

- A component must not write a diagnostic under the name of one of its own
  inputs. Merged into the state, it replaces the input (`SlabSurface` once
  reported its total q-flux as its input `ocean_heat_transport_convergence`,
  and the Ekman term compounded every step).
- A wrapper must not return a field the state already carries from another
  component (`CoupledSurface` does not return the window-mean stress it forces
  the ocean with).

## One value per constant

- State each constant once. A profile states only what belongs to its planet.
  Water's properties and other universal values live in sympl or
  `CLIMT_CONSTANTS`, and no profile restates them.
- A scheme's own value for a physical quantity is an algorithmic parameter, not a
  second value of the constant. Emanuel's 2500 J/kg/K for condensate is the
  default of `condensate_heat_capacity`; liquid water's heat capacity stays 4185.5.
- Compute a derived quantity where it is used; don't store it as a constant (the
  reference air density is `reference_air_pressure / (R_d reference_air_temperature)`).

## Planets and condensibles

- The condensible is sympl's. A profile names it in `[condensible] species` as
  sympl does (`water`, `methane`, `carbon_dioxide`), and the loader calls
  `sympl.set_condensible_name`. Components read the `*_phase` aliases. They read
  water's own names only when the physics is water's alone, and then they refuse
  any other condensible (as the Fortran `EmanuelConvection` does).
- A component that melts ice to liquid calls `require_liquid_condensible()`: below
  the triple-point pressure the condensate is a solid that sublimes.
- Nothing is Earth's by default inside a component: gravity, R_d, c_p and the
  reference pressure come from the registry, so loading a profile changes them.

## Conservation

- Every component that changes energy, the condensible's mass or air mass has a
  conservation test: the column budget closes to round-off, or to a bound the
  test states and the docstring explains. Patterns: `ConservationTestBase` in
  `tests/test_conservation.py`, and the closure tests of
  `tests/test_sea_ice_itd_*.py`.
- Where a component does not conserve, by design or by a known flaw, document
  it: what leaks, how much, in which units and under which conditions, in the
  component's docstring and on its docs page. Add a test that pins the size of
  the leak, so that a change to it is seen.
- A coupling between components (`CoupledSurface`, a surface passing heat to the
  one below) reports and tests its interface residual.

## Before you finish

- Run the full suite:
  `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest -q --ignore=tests/test_hd209458b_reproduction.py tests`.
  Compare failures with the base branch; report any that are new.
- If Earth results move, say which and by how much in the commit message, and
  regenerate only the cached outputs that moved. When only a name changed, rename
  the variable in `tests/cached_component_output/*.cache` instead, so the cached
  values show that nothing else did.
- Update the docs and `HISTORY.rst` for every name you add, rename or remove.

## sympl

Constants and the condensible map belong to sympl (`github.com/mcgibbon/sympl`,
released to PyPI from there). climt must not shadow a sympl name with one of its
own. A constant that every planet and model shares, but which sympl lacks, goes
to sympl. Import sympl's public names (`from sympl import get_condensible_map`),
not its private modules, where a public one exists; if climt needs a private
one, export it from sympl and raise climt's minimum sympl version.
