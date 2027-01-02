# Stable boundary layer (Shijil's scheme): original scripts

These are the original scripts of the stable boundary-layer scheme written by
Shijil Amin for an MS thesis at IISER Pune, supervised by Joy Monteiro (2025).
They are committed here unchanged, as they were found in an untracked,
git-ignored folder (`debug_data/scripts/examples/`, last edited 13–14 May
2026). The scheme is now the climt component `climt.StableBoundaryLayer`
(`climt/_components/stable_boundary_layer/`), documented in
https://climt.github.io/climt/user-guide/stable_boundary_layer.html; see the end of this file for the
night-side test that set its defaults.

- `shijil_original_component.py`: Shijil's original component, as handed
  over (file dated 8 Jun 2025; written to sit in climt as
  `climt/_components/stable_boundary_layer/component.py`, beside the simple
  boundary layer, which it was built from). This is the reference version.
- `shijilBL.py`: `StableBoundaryLayer`, 13 May 2026, Joy's later revision:
  it fixes the eq. 24 typo, follows the active condensible, and makes the
  wind floor a parameter (`wind_threshold`). It uses an older
  condensible API (`CondensibleParams`, `get_condensible_params`,
  `_sat_vap_pressure`) that no longer exists, so it doesn't import on develop.
- `ShijilBL_copy.py`: the original with 10 lines changed (absolute import,
  prints commented out, `float()` on the time step). Water only (Bolton
  saturation, hard-coded 0.608).
- `earth_radiative_convective_shijilBL.py`, `titan_radiative_convective_shijilBL.py`:
  column drivers. They use the old `picket_fence` module name (now CORK).

## Why it exists

The simple boundary layer (Frierson et al. 2006) cuts the surface off from the
atmosphere under very stable conditions, such as the night side of a tidally
locked planet. Its drag coefficient goes to zero once the bulk Richardson
number exceeds its critical value. The surface then loses heat with nothing to
replace it. Its diffusivity is also confined to a boundary layer of diagnosed
height, so the whole boundary layer can also lose contact with the free
atmosphere.

## Shijil's notes on using it (handover note)

- It is built on the simple boundary layer's template and is used the same
  way. The physics is Louis (1979); thesis Sect. 2.2 discusses the
  differences.
- In the stable regime the diffusivity drops off very fast with Ri (thesis
  Fig. 2.3) with Louis's constants. A slightly unstable layer gets far more
  diffusivity than a slightly stable one. The constants can be tuned to make
  the curve gentler.
- Stability is computed layer by layer (a Richardson number per layer), not
  once per column.
- No critical Richardson number sets the boundary-layer top. The
  diffusivity just tapers off with height.
- Wind speed in each layer and the wind difference between layers are
  floored, at 5 m/s in the original, to keep runs stable in an optically
  thin atmosphere. A floor that high weakens the effect of shear. Choose it
  from the typical winds and shear of the atmosphere being modelled.
- Also in the original, not in the note: diffusivities below 1e-3 m² s⁻¹
  are set to zero.

## The formulation (thesis Ch. 2)

Source: S. Amin, MS thesis (2025), Sect. 2.2; copy in
`~/Dropbox/IISER_Stuff/Meetings/Masters/2025/Shijil/Shijil_Masters_Modified_1.pdf`.
It follows Louis (1979), with the asymptotic stable form from Kondo et al.
(1978) and the mixing length of Blackadar (1962).

Surface drag, eqs. 2.8–2.12: C = C₀ F(Ri), with C₀ = k² (ln z/z₀)⁻²,
F = 1 − b Ri / (1 + c √|Ri|) for Ri < 0, F = 1 / (1 + b′ Ri)² for Ri > 0,
b = 2b′ = 9.4.

Diffusivity throughout the column, not only in a diagnosed boundary layer
(eqs. 2.17–2.20): K = l² |∂u/∂z| F(Ri), l = kz / (1 + kz/λ). Ri is computed
per level, and F's stable or unstable branch is picked per level. In the free
atmosphere c = 7.4 l² b [((z + Δz)/z)^(1/3) − 1]^(3/2) / (z^(1/2) Δz^(3/2)).

## Where thesis, code and Louis (1979) differ (to settle when porting)

Checked against Louis (1979) itself on 19 Dec 2026.

- **The units typo, in Louis (1979) eq. 24.** It is printed as
  c = C* l² b [(z + Δz/z)^(1/3) − 1]^(3/2) / (z^(1/2) Δz^(3/2)).
  The term (z + Δz/z) adds a length to a dimensionless ratio. The intended
  term is ((z + Δz)/z)^(1/3), the free-atmosphere analogue of the
  (z/z₀)^(1/3) in eq. 18, with z₀ → z and z → z + Δz. The thesis copies the
  misprint (eq. 2.20), and so does Shijil's original code
  (`z_int + del_z/z_int`). Joy's 13 May revision (`shijilBL.py`) corrects
  it. Keep the corrected
  form, and say so in the component's docstring.
- **c at the surface.** Louis eq. 20 is c = C* a² b (z/z₀)^(1/2), with
  C* = 7.4 for momentum and 5.3 for heat and moisture. The code matches it
  (with 7.4 for both). The thesis (eq. 2.12, c = 7.4 b C₀) drops the
  (z/z₀)^(1/2).
- **b in the surface drag.** Louis chose b = 2b′ = 9.4, so that the first
  derivative of F is continuous at Ri = 0. The thesis agrees. The code's
  surface drag uses `b = 1`, while its diffusivity uses `b = 9.4`. Louis
  says b = 9.4.
- **C* for heat.** Louis uses 5.3 for heat and moisture. The code uses 7.4
  for everything.
- **Clamps not in Louis or the thesis.** The code caps Ri at 10 (stable) and
  −5 (unstable) in the surface drag.
- **The Ri < −5 branch** computes c from `C`, which by then holds the
  unstable value instead of the neutral a².
- **λ = 100 m** in the code. This is the value Louis used in the paper's experiments.

## References

- Louis, J.-F. (1979). A parametric model of vertical eddy fluxes in the
  atmosphere. Boundary-Layer Meteorology 17, 187–202. Equations used here:
  (14), (15), (20)–(24).
- Kondo, J., Kanechika, O. and Yasuda, N. (1978). Heat and momentum transfers
  under strong stability in the atmospheric surface layer. J. Atmos. Sci. 35,
  1012–1021.
- Blackadar, A. K. (1962). The vertical distribution of wind and turbulent
  exchange in a neutral atmosphere. J. Geophys. Res. 67, 3095–3102.
- Frierson, D. M. W., Held, I. M. and Zurita-Gotor, P. (2006). A gray-radiation
  aquaplanet moist GCM. Part I. J. Atmos. Sci. 63, 2548–2566.

## Night-side test of the component (20 Dec 2026)

`night_side_column.py` runs one TRAPPIST-1e night-side column (SOCRATES
longwave, no sunlight, 1 m slab via `CoupledSurface`, T above 700 hPa relaxed
to 250 K over 5 days, wind relaxed to 2 or 5 m/s over 1 day) for 400 days;
`analyse_night_side.py` tabulates the last 30 days and draws the figures
(`debug_data/stable_boundary_layer/`, and the docs figure with a second
argument). Results and interpretation are on the docs page. In brief:

- `SimpleBoundaryLayer` at 2 m/s disconnects the surface (zero heat flux, no
  drag, surface 6 K below the lowest level); every Louis variant keeps it
  connected.
- Louis's eq. 15 delivers exactly its ceiling at 2 m/s (0.5 W/m2); the long
  tail delivers 1.5 W/m2 with b = 9.4. At 5 m/s the surface is far from any
  ceiling and the flux is limited by mixing across the inversion aloft, where
  the long tail beats Shijil's b = 1 (functions cross at Ri ~ 8.3).
- The surface temperature moves only ~0.85 K per W/m2 of sensible heat; the
  shear floor sets the heat crossing the 950–700 hPa inversion (K ~ s_min^2):
  3e-3 s^-1 warms the surface 4 K over the default 1e-3.
- No 2Δt oscillation; no over-implicit weighting added.

A first version held the wind uniform each step, which removes the shear drag
builds; all schemes then gave ~173 K with mixing aloft from the floor alone.
Its output is kept in `debug_data/stable_boundary_layer/v1_held_wind/`.

After the final review, eq. 24 takes the lower level's height (it had taken
the interface midpoint). The ten runs were repeated: no number changed (the
night-side columns are stable throughout, and eq. 24 acts only in unstable
air). The midpoint runs are in `debug_data/stable_boundary_layer/v2_midpoint_eq24/`.

On 20 Dec 2026 `night_side_column.py` switched from `GridScaleCondensation` to
`HuangCondensation` (mixed-phase saturation) and `CodronOcean` switched to
Huang's surface saturation formula; all ten runs were repeated. Surface
temperatures rose by 0.4–0.7 K across the 2 and 5 m/s runs (173.5–175.8 K; the
`3e-3` s⁻¹ shear-floor run stayed at 179.6 K with 7.5 W m⁻² downward heat flux),
and every conclusion above holds unchanged.

