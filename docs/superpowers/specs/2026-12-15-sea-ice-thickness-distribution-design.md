# Sea ice with a prognostic thickness distribution — design

Date: 2026-12-15. Status: approved by Joy 2026-12-15, then amended by the implementation plan
(`docs/superpowers/plans/2026-12-15-sea-ice-thickness-distribution.md`, "Corrections to the spec"):
§3.1 t_R, §5.2 albedo values, §5.4 surface temperature, §8 V4/V5 forcing and V6 start.
Sources (Zotero, collection `Climt_Possible_Interface`; PDFs in
`~/Dropbox/Zoterostorage/Climt_Possible_Interface/`):

| short name | reference | Zotero key |
|---|---|---|
| TW15 | Toppaladoddi & Wettlaufer 2015, PRL 115, 148501 | HRSXU4QS |
| TW17 | Toppaladoddi & Wettlaufer 2017, J. Stat. Phys. 167, 683 | CZC8FZYM |
| TMW23 | Toppaladoddi, Moon & Wettlaufer 2023, JGR Oceans 128, e2022JC019540 | 26FF3JSY |
| T25 | Toppaladoddi 2025, JFM 1014, A6 (viscous continuum theory of ice motion) | E4ILTL3J |
| TWe25 | Toppaladoddi & Wells 2025, PRE 111, 025101 (stochastic ocean heat flux) | 7YMKTIM5 |
| B26 | Bhatnagar et al. 2026, GMD 19, 3285 (Generic-PCM dynamical slab ocean) | NHEER23I |
| C12 | Codron 2012 (Ekman heat transport for slab oceans) | RWD2AEUP |
| EW09 | Eisenman & Wettlaufer 2009, PNAS 106, 28 (PDF in `00MyPapers/PolarColumn/`) | HRYWXGK4 |

Generic-PCM source (rev 3423, the B26 revision): `~/github/trunk_r3423/LMDZ.GENERIC/libf/phystd/`
(`ocean_slab_mod.F90`, `physiq_mod.F90`, `hydrol.F90`). TMW23's own solver:
`https://github.com/skleeds23/Thickness-distribution-of-sea-ice` (not yet read).

## 1. Intent

The realistic-Earth Codron run (`debug_data/codron_earth/RUNS.md`) has no sea ice. It holds
both ocean layers at the freezing point (271.35 K) and throws away the heat that takes:
0.64 W m⁻² global mean at year 6.7. Polar sea keeps the open-water albedo 0.07. Sea-ice numbers
cannot be compared with B26 or observations.

We want a sea-ice component for climt that:

- is **stable over climate time scales** (30-year coupled runs and longer) with an **exactly
  closed energy budget**: this is the requirement Joy named first;
- carries Toppaladoddi's **thickness distribution g(h)**, including the open-water fraction, as a
  prognostic variable in each sea cell. TMW23 (Sect. 5) say this has not been done in a GCM;
- is the **first use of climt-fv inside climt**;
- is an **independent climt component that runs beside `CodronOcean` in the model loop**. Joy
  prefers this to passing the ice into the ocean component, but numerical stability decides
  (§5.6 argues that beside is stable).

It is built in two stages, decided with Joy on 2026-12-15:

1. **Column**: thermodynamics, open water and mechanics in each cell, no horizontal motion.
   Prove energy closure over 30 years before anything moves.
2. **Drift**: ice moved with the surface velocity of Codron's Ekman layer, ridging where it
   converges, and a coastal cap.

## 2. Goals, non-goals, anti-goals

Goals
- G1. Energy exchanged with atmosphere and ocean equals the change in ice and snow enthalpy to
  round-off every step. No step may discard heat (the freezing-floor pattern is forbidden).
- G2. 30-year coupled Codron Earth run without blow-up or drift in ice volume after spin-up.
- G3. g(h) prognostic on thickness bins, with an open-water fraction and a thickness-dependent
  albedo, in every sea cell.
- G4. climt-fv performs the transport along thickness (stage 1) and the horizontal transport of
  ice (stage 2).
- G5 (stage 2). Ice drift driven by the same wind stress and Ekman physics that move Codron's heat.

Non-goals
- An ice rheology. T25's viscous rheology is not usable yet: its shear viscosity varies by
  ~10¹⁰ between h = 0.1 and 5 m, it holds only for ice cover above 0.8, and its two constants
  (D, f₀) are not fitted to data (T25 §4.2, §5).
- TWe25's stochastic ocean heat flux. Its mean, ρ c_p β w₀²/(γ₁ + γ₂) (TWe25 eq. 9), needs the
  thermocline gradient β and turbulence statistics we do not have. A bulk flux is used instead.
- Salinity, brine pockets, melt ponds, floe sizes, multi-layer ice temperature, shortwave
  storage in the ice, a fresh-water budget for the ocean (Codron has no salinity).
- A JAX path in v1 (§9: the code is written so it stays possible).
- Changing `CodronOcean`'s numerics, or the existing `SeaIce`, `SlabSurface`, `LandIce` components.

Anti-goals (failure even if it runs)
- Any clip, floor or cap whose energy is not routed somewhere and accounted.
- Mechanics that changes ice volume.
- Results that depend on tuning against this one Earth run.
- Regressions for runs that do not use the new component.

## 3. What the theory gives, and what we change

### 3.1 Toppaladoddi's equation

TMW23 eq. 7–8, in TW15's non-dimensional form (thickness in units of H_eq = 1.5 m, time in units
of the collision time t_R):

  ∂g/∂t = ∂/∂h[(k₁ − τ f) g] + ∂²/∂h²(k₂ g) = −∂J/∂h,  J = −(k₁ − τ f) g − k₂ ∂g/∂h

- τ f(h) is thermodynamic growth (TW15: f = 1/(S h), S the Stefan number).
- k₁ = 0.048 and k₂ = 0.025 come from fitting the winter steady state
  g = N(q) h^q e^(−h/H), with q = τ/(S k₂) and H = k₂/k₁ (TW15 eq. 10), to ICESat data:
  q = 1.849 and H = 0.783 m (TMW23 Fig. 1).
- Open water: A = g(0)·H_c with H_c = 10 cm (TMW23 eq. 13). dA/dt = −J at h = 0⁺ (eq. 12).
  g(0) = 0 is imposed while open water grows ice, eq. 14 otherwise.
- Albedo: α(h) = (α_w + α_i)/2 + (α_w − α_i)/2 · tanh(−h/Λ), Λ = 0.67 m (TMW23 eq. 15).
- Dimensional scales, using TW15's τ = t_R/t_D = 0.46 and t_D = H_eq²/κ with the thermal
  diffusivity of ice κ ≈ 1.1×10⁻⁶ m² s⁻¹: t_D ≈ 24 d, t_R ≈ 11 d. Then
  k₂ (dimensional) = 0.025·H_eq²/t_R ≈ 5×10⁻³ m² d⁻¹ and k₁ (dimensional) = 0.048·H_eq/t_R ≈ 6 mm d⁻¹.
  t_R is not stated in the papers. TMW23's solver (`FPT_MU71snow_Semtner.m`) sets t_R = L/U = 10⁶ s
  (L = 100 km, U = 0.1 m s⁻¹), which gives k₂ = 5.625×10⁻⁸ m² s⁻¹ = 4.9×10⁻³ m² d⁻¹.

### 3.2 The mechanics removes ice (identity)

Multiply the equation by h and integrate over the ice (h > 0), keeping only the mechanical terms:

  d⟨h⟩/dt (mechanics) = −k₁ (1 − A) + k₂ g(0)

In TW15's winter steady state, mean growth τ⟨f⟩ = (τ/S)⟨1/h⟩ = (τ/S)/(qH) = k₂/H = k₁. So the
mechanics destroys ice exactly as fast as freezing makes it. Dimensionally that is about
6 mm d⁻¹ ≈ 2.3 m yr⁻¹, or ρ_i L_f × 6 mm d⁻¹ ≈ 22 W m⁻² of latent heat that is never paid back.
With ice over ~4% of the globe, as on Earth, that is ≈ 1 W m⁻² global mean, more than the
freezing floor it would replace. A literal implementation therefore violates G1.

Conjecture (ours): k₁ was fitted with a growth-only f (TW15), so it stands in for every
thinning process in nature: summer melt, export and lateral melt. TMW23 keep k₁ alongside
explicit melt, which may count thinning twice. If so, with melt and (stage 2) export explicit,
k₁ should be zero and the thick tail should still come out roughly exponential. §8, test V5,
checks this and can fail.

### 3.3 How other models do it

**Generic-PCM (B26; `ocean_slab_mod.F90`, `ocean_slab_noice` and `ocean_slab_ice`).**
No thickness distribution and no mechanics.
- One category per cell: ice fraction f, mean thickness h, one ice temperature (linear profile
  down to T_freeze at the base, hence the factor 2 in B26 eq. 2), one snow layer with heat capacity.
- Growth and melt are split between area and thickness by fixed rules: below
  h_ice_thin = 0.15 m melt goes into area; above h_ice_thick = 1.5 m an increasing share of basal
  growth goes into area; new ice forms at max(0.15 m, min(1 m, h)) from the heat that takes the
  surface layer below T_freeze.
- Ocean-to-ice flux 0.0057 ρ_w c_w u* (T₁ − T_freeze), u* = max(5×10⁻⁴, √((1−f)|τ|/ρ_w)), capped so
  it cannot cool the layer below T_freeze. Leftover melt energy returns to the ocean; ice below
  1 cm or 0.1% cover is removed and its latent heat returned. Energy is closed.
- Ice temperature is stepped explicitly; it is stable because h ≥ 0.15 m is maintained. The
  relaxation time of the ice temperature, ρ_i c_i h²/(2 k_i), is ≈ 2.7 h at 15 cm and ≈ 45 s at 1 cm.
- The atmosphere sees one surface per cell: radiative T = ((1−f) T₁⁴ + f T_ice⁴)^¼, area-weighted
  albedo with α_ice(h) = α_snow − (α_snow − 0.08) e^(−h/0.3 m) (`hydrol.F90`), one turbulent flux from
  the blended temperature applied per unit area to ice and water alike.
- The ice code lives in the ocean module but runs in sequence: ice every physics step, ocean
  every coupling step with the ice-to-ocean flux accumulated in between, new ice at the coupling
  step. This is the order the beside placement gives.
- B26 Sect. 4: global extent 16–23 million km² against observed 18–27, annual bias ≈ 3 million km²;
  too much ice in the north (B26 blame missing drift, missing overturning and albedo), too little
  in the south.

**Thickness-distribution models (CICE/Icepack, SIS2). From memory, not checked against files.**
Thorndike et al. (1975) built ψ to conserve volume: ∫ψ dh = ∇·u and ∫hψ dh = 0. Ridging takes
area from thin ice and puts the same volume back as less area of thicker ice, opening water. It
is driven by the strain rates of the momentum equation; with no ice motion there is no ridging.
Growth and melt move ice between ~5 categories by a remapping that conserves area, volume and
energy (Lipscomb 2001).

No model lets mechanics remove volume.

## 4. Approaches considered

Mechanics (decided: **B**, then **C** in stage 2).
- A. Literal TMW23 equation and fit; charge the k₁ volume loss's latent heat to the ocean below.
  Faithful and closed, but an extra ≈ 22 W m⁻² ocean-to-ice flux under all ice; in TMW23 Fig. 8 a
  basal flux of 26 W m⁻² already gives open water all year. Rejected for climate runs; kept as a
  test-only mode (§5.3).
- B. Mechanics reshapes g(h) at fixed ice volume, with Toppaladoddi's k₂ as the rate, k₁ = 0.
  Stable, keeps the theory's spreading. New science: the k₁/k₂ fit does not carry over directly.
- C. k₁ reinterpreted as export: ice moved explicitly, ridging where the drift converges. Most
  physical; needs a drift velocity and coastal handling. Stage 2.

Placement (decided: **beside** the ocean).
- Inside `CodronOcean` (passed as an argument) or beside it in the loop. PCM shows the sequence
  is the same either way (§3.3); the stability arguments in §5.6 hold for beside. Inside stays
  the fallback if a coupled test shows a split instability.

Drift velocity (decided: **surface of the Ekman layer**, stage 2).
- Layer-mean Codron flow u₁ = M/(ρ_w H₁) = τ/(ρ_w f H₁): 1.4 cm s⁻¹ at 75° N for τ = 0.1 N m⁻²,
  90° right of the stress; ~10× too slow and 50–70° too far right of observed drift (≈ 2% of
  wind speed, 20–40° right). Rejected.
- Surface of the Ekman spiral (chosen, §6.1): same physics as Codron's transport, one parameter.
- Free drift with quadratic ice-ocean drag, or a fixed fraction of the 10 m wind: similar speeds,
  but not tied to Codron's transport. Not chosen.

Surface coupling (decided: **one surface per cell**, as PCM, with per-bin surface temperatures
from a linearised surface energy balance, §5.4). Per-bin atmospheric flux computation would
need changes to `BucketHydrology` and the radiation components; not chosen.

## 5. Stage 1: the column

### 5.1 State

Per sea cell (`area_type == "sea"`):
- Open-water fraction A.
- N ice bins on fixed thickness edges 0 = H₀ < H₁ < … < H_N. In bin n: ice area fraction a_n and
  ice volume per unit cell area v_n (mean thickness h_n = v_n / a_n). A + Σ a_n = 1.
  Carrying area and volume per bin (two moments, as CICE) is what makes energy exact: every
  thermodynamic change is a change of v_n with a known latent heat. g(h) is the diagnostic
  g ≈ a_n/(H_n − H_{n−1}).
- Snow volume per unit cell area on the ice, spread uniformly over the ice bins (TMW23 Sect. 3
  and PCM both use one snow depth). Snow depth h_s = snow volume/(1 − A).
- Per-bin surface temperature T_n: diagnostic, carried for output and as the next step's
  starting value.

Bins: the builder picks N and the edges, with fine bins near h = 0 (TMW23 Sect. 4 needed a finer
grid there to resolve the open-water boundary layer). Starting point: N ≈ 20–30, about 1 cm wide
near zero, widening to a top bin ending near 15 m. The results must be insensitive to doubling N
(test V7).

The ice area sits in the ice component's own state; `area_type` stays `"sea"` in every sea cell,
so `CodronOcean` steps the ocean under the ice too. The builder checks every component that
branches on `area_type == "sea_ice"` (`surface_ice.py`, `slab_surface.py`) is not used together
with the new component, or is made safe.

### 5.2 Thermodynamics per bin (zero-layer)

Zero heat capacity in ice and snow (Semtner's zero-layer model; the thermodynamics TW17 took from
EW09). Ice and snow have a temperature, but it is diagnostic: a linear profile from T_f at the
base to the surface temperature, adjusting instantly; the sensible heat ρ_i c_i h ΔT̄ is dropped.
Justified by the Stefan number S = L/(cΔT) ≈ 10 (TMW23 §4.4). Why: exact energy is trivial (all
stored heat is latent), there is no explicit-step stability limit on thin ice, and it is cheap for
N bins per cell.

The cost, for 2 m of ice: the seasonal swing in stored sensible heat is ≈ 917·2100·2·15 ≈
6×10⁷ J m⁻², the heat to melt ≈ 0.2 m, about 20% of a 1 m seasonal melt. Melt onset comes ≈ 1–2
weeks early (that heat at 50–100 W m⁻²), and the linear profile is marginal for thick ice, since
it adjusts on h²/κ ≈ 6 weeks at 2 m. TMW23 credit heat capacity for the timing of the summer second
peak. Accepted for v1 (Joy, 2026-12-15, "for now"). Deferred option if V4/V5 show the timing is
off: one heat-storing temperature per bin (as PCM), stepped implicitly, its sensible heat carried
as a tracer in the thickness transport.

For bin n with ice thickness h_n and snow depth h_s, conductance K_n = 1/(h_n/k_i + h_s/k_s).
Surface temperature T_n solves the surface energy balance

  F_n(T_n) + K_n (T_f − T_n) = 0,

with F_n the net downward flux from the atmosphere linearised as in §5.4. If T_n would exceed
T_m = 273.15 K, set T_n = T_m; the surplus F_n + K_n (T_f − T_m) melts snow first, then ice from
the top. At the base, ρ_i L_f (dv_n/dt) = a_n [K_n (T_f − T_n) − F_B], where F_B is the ocean-to-ice
flux (§5.5). Bins whose ice melts out return their area to A; any energy left goes to the ocean.

Constants (from PCM unless noted): T_f = 271.35 K, ρ_i = 917, ρ_s = 300, ρ_w = 1026 kg m⁻³,
k_i = 2.17 and k_s = 0.31 W m⁻¹ K⁻¹, L_f = 3.34×10⁵ J kg⁻¹, c_w = 3994 J kg⁻¹ K⁻¹.

Snow:
- Snowfall is the surface precipitation (`convective_precipitation_rate` +
  `stratiform_precipitation_rate`) wherever the lowest-level air temperature is below 273.15 K,
  falling on the ice area. Snow on open water goes to the ocean.
- The Earth run's condensation (`GridScaleCondensation`) and `EmanuelConvection` release only
  L_v, so precipitation arrives as liquid at 0 °C. Snow forming on the ice releases L_f into that
  bin's surface energy balance; melting snow takes it back.
- `SundqvistCondensation` (`--clouds sundqvist` or `grundner`) has an ice phase: it releases L_f in
  the air and reports `snowfall_amount`. That snow arrives frozen: it adds snow with no surface
  L_f, and where it falls into open water the ocean supplies the L_f to melt it (amended
  2026-12-15; the component's `frozen_snowfall` flag, and a refusal when the flag is off but the
  state carries `snowfall_amount`).
- Snow is converted to ice when it pushes the ice below the waterline (PCM's rule, with its energy
  accounting) — builder's choice whether in v1.
- Evaporation over ice changes no ice or snow mass (as for open water in climt). Its heat is the
  atmosphere's latent flux, already in F_n.

Albedo per bin: a thickness-dependent bare-ice albedo, and snow albedo where snow covers it.
Default: B26's spectral form, α_ice = α_max − (α_max − 0.07) e^(−h/0.3 m) with α_max = 0.65 (visible)
and 0.31 (near infrared) (B26 Sect. 2, Fig. 1a; the rev-3423 `hydrol.F90` uses the snow albedo and
0.08 instead), which gives RRTMG's visible and near-infrared albedos directly; TMW23 eq. 15 as an
option. Snow 0.95 / 0.56 (PCM's `albedo_snow_calc` weighted by a 5778 K spectrum), snow cover
fraction min(1, h_s/0.05 m) (`ocean_slab_mod.F90`).

No shortwave passes through the ice in v1.

### 5.3 Mechanics (approach B)

The equation's mechanical part with k₁ = 0: diffusion in thickness at rate k₂ (≈ 5×10⁻³ m² d⁻¹).
It must conserve ice volume and total area exactly and keep every a_n ≥ 0.

Boundary condition at h = 0 (Joy, 2026-12-15, "for now"): **g(0) = 0 always, so mechanics only
opens water**. Spreading moves ice area into A at zero thickness. In the continuum this
conserves volume with no correction: the mechanical volume tendency is k₂ g(0) (§3.2 with
k₁ = 0), which vanishes. In the discrete system, the area moved into A carries no volume: that
volume stays in the ice (bin 1 thickens), so volume is conserved to round-off. Leads close by
freezing (frazil, §5.5) in stage 1, and also by ridging in stage 2. Mechanics never takes area
out of A.

Deferred alternative: TMW23's two-way condition, A = g(0)·H_c with H_c = 10 cm, switched to
g(0) = 0 while open water is freezing (meaning frazil formed at the last ocean step). It would
let mechanics close leads. If brought in later, H_c becomes a mechanics parameter and A would be
solved in the same implicit system as the bins.

Consequence to watch in V5: with opening only, summer open water may exceed TMW23's (6.7% in
mid-August, TMW23 Fig. 4).

Diffusion is implicit along thickness (tridiagonal; climt has a TDMA utility). The explicit limit
at 1 cm bins is Δh²/(2k₂) ≈ 14 min, shorter than the coupling step.

Test-only mode `mechanics="toppaladoddi2023"`: k₁ = 0.048, k₂ = 0.025 (non-dimensional, H_eq =
1.5 m), no volume constraint, TMW23's boundary condition. It exists to check the solver against
the analytic solutions (V1, V2). It must refuse to run inside a coupled model, or warn loudly and
report the volume it destroys as a heat flux.

### 5.4 Coupling to the atmosphere: one surface per cell

The atmosphere keeps computing one set of surface fluxes per cell: radiation from the cell's
`surface_temperature` and albedos, sensible and latent heat from `BucketHydrology` (bulk
formulae with a constant exchange coefficient C and the lowest-level wind, air temperature and
density). The ice component then:

1. Splits the cell's net downward flux F̄ (as `SurfaceForcingAccumulator` defines it:
   SW↓ − SW↑ + LW↓ − LW↑ − SH − LH) over open water and the bins (index k; k = 0 is open water,
   with a_0 = A, T_0 the ocean surface temperature, α_0 the open-water albedo):
   - Shortwave by each surface's own albedo, so thin dark ice and open water absorb more than
     thick snowy ice (the albedo feedback inside a cell that TMW23 emphasise). With
     S = SW↓ − SW↑ the cell's net shortwave as the radiation computed it, and ᾱ = Σ_k a_k α_k the
     current albedos,

       S_k = S · (1 − α_k)/(1 − ᾱ).

     Σ_k a_k S_k = S exactly, so this closes even though RRTMG runs hourly
     (`RADIATION_TIME_STEP`) and the albedos change every step.
   - The rest, F̄ − S, with a linearisation in surface temperature:

       F_k = S_k + (F̄ − S) + D (T_ref − T_k),  D = 4σT_ref³ + ρ_a c_p C|U| + ρ_a L_v C|U| ∂q_sat/∂T,

     with D computed from the same inputs `BucketHydrology` uses. For stability T_ref is the cell
     surface temperature the atmosphere used for F̄. Then each bin's balance is implicit:
     T_n = (S_n + F̄ − S + D T_ref + K_n T_f)/(D + K_n), with no step-to-step gain from the flux lag
     (the gain that made `LandIce` at 0.5 m layers unstable).
2. Closes the energy exactly. Σ_k a_k F_k = F̄ + D (T_ref − Σ_k a_k T_k). The term
   D (T_ref − Σ a_k T_k) is computed every step and routed so that nothing is lost (into the
   ocean flux, or carried into the next step's balance; builder's choice). It alternates in sign
   and does not accumulate, but G1 requires it be accounted.
3. Returns to the atmosphere: `surface_temperature` = Σ_k a_k T_k, the area mean (amended: the
   radiative mean (Σ_k a_k T_k⁴)^¼ would make the closure term systematic, D·(T_rad − T̄) ≈ 20 W m⁻²
   in a half-covered cell, because the atmosphere's turbulent fluxes use the same temperature;
   the area mean underestimates upwelling longwave by ≈ 6σT̄²·Var(T), ≈ 1 W m⁻² for 5 % leads),
   the four RRTMG albedos area-weighted (exact absorbed shortwave, since SW↓ is uniform within a
   cell). `surface_specific_humidity` is set from `surface_temperature` by `SurfaceSpecificHumidity`
   inside the dycore (Huang mixed-phase saturation), so the ice does not write it.

Open water uses the ocean's surface temperature; its share A·F_0 goes to the ocean.

### 5.5 Coupling to the ocean: beside, in the loop

`CodronOcean` runs on its own `build_column_model` state and is stepped every coupling interval
(hourly in the Earth run) by the driver (`CoupledOcean` in `amip_codron.py`). The ice component is
stepped every atmosphere step (like `LandIceColumns`) and exchanges with the ocean at the coupling
step. Interface:

- The ice component reads the ocean's layer temperatures under names distinct from the
  atmosphere's `surface_temperature` (e.g. `sea_surface_temperature`, `deep_ocean_temperature`).
  The driver copies them from the ocean state. The driver must stop overwriting the ocean's SST
  with the atmosphere's `surface_temperature` (it does now, `CoupledOcean.step`).
- The ice component writes one merged heat flux into the ocean per cell, accumulated over the
  coupling interval: A·F_0 + (1 − A)·(−F_B) + leftover melt energy + the routed closure term. The
  driver hands it to `CodronOcean` as `surface_net_downward_heat_flux`.
- Ocean-to-ice flux: F_B = 0.0057 ρ_w c_w u* (T₁ − T_f), u* = max(5×10⁻⁴ m s⁻¹, √(|τ|/ρ_w)), capped so
  that over the coupling interval it cannot cool layer 1 below T_f (PCM). Full stress, because in
  free drift the water under the ice feels the wind stress.
- New ice (frazil): after each ocean step, if T₁ < T_f, the deficit ρ_w c_w H₁ (T_f − T₁) becomes ice
  volume (÷ ρ_i L_f), placed as new area at thickness h_new (default 0.10 m, TMW23's H_c; PCM uses
  0.15 m) taken from A, or thickening the thinnest ice when A is used up. T₁ is set to T_f.
- If layer 2 comes out below T_f (centred meridional fluxes can undershoot), its deficit is
  moved into layer 1's frazil budget. No floor anywhere; `freezing_floor_heating` is retired.
- The wind stress on the ocean is unchanged.

The corrected layer temperatures go back to the driver, which writes them into the ocean state.

### 5.6 Why beside is stable

- Frazil is a projection (T₁ set to T_f with the energy turned into ice): no rate, no time-step limit.
- Basal melt is capped by the heat available. Uncapped, it drains a fraction
  0.0057·u*·Δt/H₁ ≈ 0.004 of layer 1's excess heat per hourly step (u* = 0.01 m s⁻¹, H₁ = 50 m).
- Surface: implicit per bin (§5.4).
- Thickness space: implicit diffusion, positive transport (§5.7), volume-conserving mechanics.
- The remaining risk is a lag between the ice's view of T₁ (last coupling step) and the ocean's
  own update. The cap bounds it. If a coupled test shows an oscillation traced to the split, the
  fallback is Joy's other option: pass the ice into `CodronOcean`.

### 5.7 Transport along thickness: where climt-fv enters

Growth and melt move ice along h at rate f_n = (dv_n/dt)/a_n; mechanics adds diffusion. The
transport must conserve Σa_n and Σv_n exactly, keep a_n ≥ 0, and change volume only by the
thermodynamic source, so that latent heat matches the energy balance exactly.

The intended engine is climt-fv's flux-form semi-Lagrangian sweep with the ice area as its "mass"
and thickness (and snow) as its tracers, through `two_field_update`. What climt-fv v0.1.0 offers
and lacks, found while writing this:

- `ffsl_sweep` on a bounded axis requires |Courant| < 1 in mode 1 (Courant numbers) and closes
  both end faces exactly; whole-cell crossings are only on periodic axes or with precomputed mass
  fluxes (mode 2). With 1 cm bins and summer melt of a few cm d⁻¹, hourly steps can exceed one bin.
  Options: sub-step in time (cheap in 1-D), or extend climt-fv.
- `CartesianGrid` has uniform spacing only. Options: a mapped coordinate with uniform spacing
  (e.g. s = √h or asinh(h/h₀)) with the metric in the velocity and diffusion, or a non-uniform
  1-D grid added to climt-fv.
- Open water is not a bin with a thickness. Melt-out and mechanical opening through h = 0 pass
  area to A, which the closed end face forbids. Within the thickness transport A only receives
  area; area leaves A only as new ice from frazil (§5.5) and, in stage 2, by ridging. So treat A
  as an extra cell below H₀ that only receives, or handle h = 0 outside the sweep.

The builder chooses between (a) using climt-fv with sub-stepping and a mapped coordinate, and
(b) adding what is missing to climt-fv (with tests there), and records why. Lipscomb (2001)
linear remapping inside climt is the fallback only if neither meets the requirements. The first
plan task is a numerical spike in a single column against tests V1–V3.

climt-fv gate for this use (Joy, 2026-12-15): stage 1's own tests V1–V3, plus the 1-D sweep
tests the spike needs, count as the gate for the thickness-space use. The literature validation
suite (climt-fv plan 1aa7bad) gates stage 2's horizontal transport. climt-fv is an optional
import, used only by this component, until Joy decides on publishing it.

### 5.8 Parameters (defaults)

| parameter | default | source |
|---|---|---|
| k₂ (dimensional) | 5×10⁻³ m² d⁻¹ | TMW23 + §3.1 |
| k₁ | 0 (0.048 non-dim. in test mode) | §5.3 |
| h_new (frazil thickness) | 0.10 m | TMW23 H_c |
| bare-ice albedo e-folding | 0.3 m | B26 / `hydrol.F90` |
| ice-ocean heat transfer coefficient | 0.0057 | PCM |
| minimum u* | 5×10⁻⁴ m s⁻¹ | PCM |
| T_f / T_m | 271.35 / 273.15 K | B26 / PCM |
| N bins, edges | builder, ~20–30 | §5.1 |

### 5.9 Diagnostics

Open-water fraction, ice concentration (1 − A), ice thickness per bin and cell mean, volume, snow
depth, cell albedo, extent (cells with concentration > 0.15, as NSIDC), and an energy budget per
cell: surface melt, basal growth and melt, frazil, snow, routed closure term, and the residual,
which must be zero to round-off.

## 6. Stage 2: drift

### 6.1 Ice velocity from the Ekman layer's surface

Codron's surface-layer Ekman transport at ice latitudes is M = −k × τ / f
(`codron_ocean/kernels.py::wind_mass_fluxes`, where the near-equator weight is ≈ 0). Ice sits at the
top of the Ekman spiral, whose current is 45° right of the stress (left in the south) with speed
U₀ = √2 |M|/(ρ_w δ), δ the Ekman depth scale. Ekman built the theory to explain Nansen's
observation of exactly this drift. Rotating M back 45° towards τ gives

  u_ice = (τ − sgn(f) k × τ) / (ρ_w δ |f|).

With δ = 10 m, |u_ice| ≈ 10 cm s⁻¹ at 75° N for τ = 0.1 N m⁻². δ is the one new parameter. Near the
equator 1/|f| is regularised as Codron regularises it (ε = 10⁻⁵ s⁻¹).

The ice component computes this itself from the wind stress (shared code with `CodronOcean`, no
shared state), so it stays independent.

### 6.2 Transport and ridging

- Face-normal velocities on the atmosphere grid's faces; coastal faces closed with Codron's
  open-face masks.
- climt-fv split sweeps move each bin's area with its volume and snow as tracers. Courant numbers
  are small (≈ 0.02 per hourly step even in the polar row at T30), so stability is not the issue;
  climt-fv gives positivity, a sharp ice edge and consistent area–volume transport.
- Where the drift converges and Σa_n would exceed 1 − A_min, ice ridges: area taken from thin ice
  and put back as less area of thicker ice at the same volume, opening water when needed
  (Thorndike 1975; a Lipscomb et al. 2007-style redistribution is the reference).
- Coastal cap: free drift has no internal stress, so an onshore wind can thicken coastal ice
  without bound. A cap is required, e.g. no convergent inflow into a cell whose ice is compact
  and thicker than a threshold. It must conserve volume and energy.
- Whether k₂ spreading stays alongside convergence-driven ridging is decided by the stage-2
  calibration.

## 7. Dependencies and constraints

- `CodronOcean` is on `feature/codron-ocean` (1eecc291), not yet in develop. Stage-1 column code
  and tests can be built on develop; the coupled run needs the ocean (as the current Earth run
  does, in the detached worktree `~/github/climt-runs/codron-earth`).
- Earth run v2 is the control. It crashed on 2026-12-15 at day 2435 (a NetCDF "HDF error" when
  reopening `daily_means.nc` for append; the files open cleanly afterwards, so likely a program
  reading the file at the same moment) and was resumed the same day from its restart (day 2434,
  2006-08-31) to day 10950. Do not open its live NetCDF outputs while it runs; copy them first.
- Runs take turns on the 5 performance cores (`OMP_NUM_THREADS=NUMBA_NUM_THREADS=5`, set in
  `debug_data/codron_earth/launch.sh`): the ice run starts when the control finishes, or the
  control is paused.
- climt-fv (public, tag v0.1.0, GitHub only). Joy ruled on 2026-12-13 that nothing from climt-fv
  reaches climt until its literature validation suite passes (plan 1aa7bad, not executed). On
  2026-12-15 Joy agreed that for stage 1's 1-D thickness use, V1–V3 count as that gate (§5.7).
- climt is released on PyPI, which refuses direct git references as dependencies. climt-fv is
  therefore an optional dependency imported only by this component; publishing it (PyPI or
  conda-forge) before a climt release depends on it is Joy's decision.
- Pyodide: climt-fv is pure NumPy, so this does not break the Pyodide wheel.

## 8. Validation

Stage 1:
- V1. Analytic steady state: test mode with f = ε/h reproduces g = N(q) h^q e^(−h/H), q = 1.849,
  H = 0.783 m (TW15 eq. 10), converging with N.
- V2. Analytic time-dependent solution with constant growth rate (TW17 eqs. 15–17).
- V3. Conservation per step to round-off: total area, ice volume (mechanics only), and energy
  (fluxes in = latent-heat change of ice and snow + heat to the ocean).
- V4. Single column forced with the MU71 monthly fluxes as listed in TMW23's solver (EW09's Table S1
  is in its SI, not on disk), test mode, against TW17 Fig. 2 (⟨h⟩ max 2.36 m, min 1.72 m
  for ΔF₀ = 2 W m⁻²; TW17 used g(0) = 0 all year and 10% per year export). Qualitative.
- V5. Same column, approach B (k₁ = 0, volume-conserving). Tests the §3.2 conjecture: does the
  annual-mean g(h) keep a roughly exponential thick tail, with e-folding near 0.78 m? Report either
  way. A collapse or a runaway tail is a failed prediction, to be brought back to Joy.
- V6. Coupled Codron Earth run (Joy, 2026-12-15). The climate under it is still drifting (at
  year 6.6: TOA net +2.4 W m⁻², deep layer warming ~0.2 K yr⁻¹, ~4 K too warm), so an ice-volume
  trend cannot be separated from that drift within the run.
  - Start: v2's checkpoint of 2006-07-01 (day 2373), with no ice; ice forms in the first winter.
    (Amended: the day-2434 restart file has been overwritten by the running control.)
  - Window: to day 10950, the control's end (23.5 years of ice); extending both is a later choice.
  - Pass/fail: no blow-up; cumulative energy error of the ice component below 0.01 W m⁻² global
    mean (bookkeeping, unaffected by the drift).
  - Report only: ice volume and its trend, extent seasonal cycle against B26 (16–23 million km²)
    and NSIDC (18–27), each shown next to the climate's drift (TOA net, deep-layer temperature)
    and against the control (v2, freezing floor, same window). No tuning to fix extent.
- V7. Convergence: results insensitive to doubling N and halving the coupling step.

Stage 2: northern extent excess reduced relative to stage 1 (B26's drift diagnosis); no unbounded
coastal thickening over 30 years; energy as V3/V6.

## 9. Left to the builder

- Module layout (suggested `climt/_components/sea_ice_itd/`), class and field names (a new
  thickness-category dimension in climt's state), docstrings and user-guide page.
- N, the bin edges, the h-space numerical scheme (§5.7 options) and sub-stepping.
- The discrete form of the volume-conserving mechanics (§5.3).
- Where the closure term of §5.4 is routed.
- Whether snow-to-ice conversion is in v1.
- Array code written against an `xp` namespace (NumPy now, JAX later) as climt-fv is, rather
  than separate numba and JAX kernels; numba only if profiling needs it.
- The single-column forcing data, taken from EW09 (and TMW23's code if useful).
- The driver changes in `amip_codron.py` (to be kept in examples/ when cleaned, as Joy asked).

## 10. Calls made in this design (for Joy to check)

- Zero-layer thermodynamics (no heat capacity), for exact energy and thin-ice stability.
- One snow depth per cell, spread over the bins.
- Precipitation phase from the lowest-level air temperature; snow releases L_f at the surface.
- Evaporation over ice changes no mass.
- Frazil thickness 0.10 m (TMW23) rather than PCM's 0.15 m.
- B26's spectral bare-ice albedo as default, TMW23's tanh as option.
- One surface per cell with a flux-derivative split, rather than per-bin atmospheric fluxes.
- No shortwave penetration in v1.
- k₂ dimensional value from our reading of TW15's time scales (§3.1).
- Each surface absorbs shortwave by its own albedo, scaled so the cell total equals RRTMG's
  (raised by the builder check: a cell-mean split would remove the albedo feedback inside a cell).
- V6 runs the control's window (day 2373 to 10950, 23.5 years of ice), not 30 years of ice.

## 11. Decisions with Joy (2026-12-15)

- Must be stable at climate time scales; climt-fv inside climt where it fits.
- Independent component beside `CodronOcean`; inside the ocean only if stability demands.
- Mechanics: approach B (volume-conserving, k₂ only); literal TMW23 mechanics as a test mode.
- Two stages: column first, then drift from the surface of the Ekman layer (Joy's idea to tie the
  drift to the Ekman transport).
- climt-fv gate: V1–V3 gate the 1-D use; the literature suite gates stage 2; optional import.
- h = 0: opening only, g(0) = 0, "for now".
- V6: from v2's restart; pass/fail on stability and energy; extent report-only; v2 resumed as
  control; runs take turns on 5 performance cores.
