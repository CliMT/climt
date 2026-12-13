# SimCloud and the Grundner cloud cover equation in climt

**Date:** 2026-12-12 · **Branch:** `feature/simcloud-grundner` (off `develop` at `dc28dfbd`)
**Spec:** Stage 3, "SimCloud in climt", of `docs/superpowers/specs/2026-12-10-cork-consolidated-design.md`
(in the main checkout, not yet committed).

## Goal

Two cloud diagnostics that write RRTMG's (and so CORK's) cloud inputs:

1. **SimCloud** (Liu et al. 2021, GMD 14, 2801), taken from Giri's
   [CliMT/climt#211](https://github.com/CliMT/climt/pull/211) at `7baaf7da` (10 Dec), with credit.
2. **GrundnerCloudCover**, the symbolic-regression cloud cover equation of Grundner, Beucler,
   Gentine & Eyring (2024, JAMES 16, e2023MS003763), Eqs. 6, 10 and 11, with the DYAMOND
   coefficients printed in Sec. 6.

SOCRATES, the generic trace-gas default and the `rrtmg_sw` change in #211 stay out: they are
separate work.

## Scientific checks on #211 (done before porting)

| Item | In #211 at `7baaf7da` | Action |
|---|---|---|
| Γ in z_inv (Park & Shin 2019, Eq. 4) is ∂θ/∂z on a moist adiabat, (g/c_p)(1 − R) | already (g/c_p)(1 − R) | keep, add a test that it increases with T |
| Romps (2017) LCL, b term uses c_vv = 1418 | already 1418 | keep |
| Romps LCL, c_pm = (1 − q)c_pd + q·c_pv with c_pv = 1879 | uses R_v/ε = R_v²/R_d ≈ 742 | **fix**, test against Romps's own formula. Measured: the fix raises the LCL by 5–24 m (1.4–2.5%) for surface air at 290–303 K and RH 0.6–0.85. The 10–50 m in the spec is for this error and the b-term error together; #211 had already fixed the b term |
| LagrangianPressureTendency: ω at mid-level | sums the whole of layer k, so ω sits on the layer's lower interface | **fix**: half of layer k (Simmons & Burridge 1981 mid-level form) |
| SimCloudCondensation without cloud tracers | rains out the radiative-proxy condensate q_cl·CF every step, so the water sink scales with 1/Δt and acts on subsaturated air | port as is, document it, and point to HuangCondensation for condensation |

## Tasks

1. Port `simcloud/` (SimCloud, SimCloudCondensation, HuangCondensation, `huang_q_sat`),
   `LagrangianPressureTendency`, `SurfaceSpecificHumidity`, `DiagnosticAsTendency`, and the three
   new default fields. Apply the two fixes.
2. Tests: #211's `test_simcloud_components.py` and water-conservation test, plus
   - the LCL against Romps's formula with c_pv, and against a dry-adiabat-and-saturation check;
   - Γ(T) increasing with T at 700 hPa;
   - ω at mid-level matching the analytic ω of a prescribed divergent flow.
3. `GrundnerCloudCover` (DiagnosticComponent, pure numpy):
   - inputs: T, q_v, p, p_int, `cloud_liquid_water_mixing_ratio`, `cloud_ice_mixing_ratio`;
   - RH from the paper's Eq. 1 (with respect to liquid), unclipped; z from the hypsometric
     equation; ∂RH/∂z by second-order differences on the uneven grid (the paper fits splines;
     climt has no scipy dependency);
   - f = I1 + I2 + I3 (Eq. 10), RH → max(RH, c1 − c2(T − T̄)²) in I1 (Eq. 11);
     C = 0 where q_c + q_i = 0, otherwise clip(f, 0, 1) (Eq. 6, as a fraction);
   - writes `cloud_area_fraction_in_atmosphere_layer`; coefficients overridable.
4. Tests: hand-computed values for I1, I2 and I3; the I2 peak of 0.5(a6·a7)³ ≈ 0.80 at
   ∂RH/∂z = −a7; the PC2 and PC3–PC5 constraints; c1 ≈ 0.317 and c2 ≈ 1.623·10⁻⁴ K⁻² from the coefficients.
5. Export from `climt`, run the full test suite, commit.

## Not in this plan

- How much the c_pm fix changes the stratocumulus fraction on real columns (spec Stage 3, step 1).
- Cloud optics and McICA for CORK (spec Stage 3).
- ERA5-tuned Grundner coefficients: the paper gives only ratios to the DYAMOND set
  (a4 is 1.53 and a5 2.5 times smaller, a6 halved, a8 and a9 about six times larger), not values.
- Grundner was fitted at about 80 km (R2B5) on 27 layers; at T42 (about 280 km) it is used
  outside its training range, which the docstring says.
