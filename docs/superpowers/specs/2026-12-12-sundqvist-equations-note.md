# Sundqvist condensation in climt: equations note

**Date:** 2026-12-12 · **Branch:** `feature/simcloud-grundner` · **For:** Part 4 of
`2026-12-12-clouds-realistic-and-sundqvist-design.md`. Joy reviews this before any code.
**Revision 2:** the recommendation is now literal SBK89, with the moisture supply measured
through memory held in the component (Joy, 2026-12-12). The equilibrium form of revision 1
is kept as the alternative and as the test reference.

**Sources** (all in `~/Zotero/storage/Clouds/`):
- SBK89: Sundqvist, Berge & Kristjánsson (1989), *MWR* 117, 1641–1657. Equation numbers
  below are theirs, e.g. (3.13).
- RK98: Rasch & Kristjánsson (1998), *J. Climate* 11, 1587–1614.
- Z03: Zhang, Lin, Bretherton, Hack & Rasch (2003), *JGR* 108(D1), 4035.

## The core, in three sentences

1. **Picture.** SBK89's condensation is a partition of the moisture supply M, the rate at
   which all other processes push the vapour away from U·q_s at fixed relative humidity U.
   The cloudy fraction b condenses its share b·M. The rest, (1 − b)·M, moistens the clear air
   and widens the cloud, and the widened area is filled with the mean in-cloud water m/b. The
   cover law is that of a uniform (top-hat) total-water distribution (§2), so the partition is
   the derivative of that distribution's equilibrium plus the m/b filling term. Condensate m is
   a separate prognostic variable: rain-out removes water without changing the cover.
2. **Null.** The scheme departs from grid-scale saturation adjustment (`GridScaleCondensation`,
   `HuangCondensation`), in which cloud is all-or-nothing and forms only at U = 1. SBK89
   reduces to it as U₀₀ → 1.
3. **Payoff.** climt can measure M without the other processes' tendencies. The component
   remembers its last input and its own increment. The next input minus the last input, minus
   its own increment, is everything else that happened over the step: dynamics, convection,
   boundary layer and radiation. A single-column test drives the component with a known
   forcing between calls. It then checks that the measured M equals that forcing, and that the
   condensate follows a reference integration of SBK89 (3.17)–(3.20) to O(Δt) (§5).

## 1. What SBK89 does (stratiform part, §3c)

Notation is SBK89's: U is the grid-box relative humidity of *vapour*, U_s = 1 is the
relative humidity in the cloudy part, U₀ is the relative humidity in the clear part, b is
the cover, m is the grid-mean condensate mixing ratio, q_s is the saturation mixing ratio,
and A_T, A_q, A_m are the tendencies from all processes other than condensation.

- Grid RH as a weighted mean (3.11): U = b·U_s + (1 − b)·U₀.
- Clear-part RH rises with cover (3.12): U₀ = U₀₀ + b·(U_s − U₀₀).
- Together, the cover (3.13): b = 1 − √((U_s − U)/(U_s − U₀₀)), for U ≥ U₀₀.
- Budgets (3.14)–(3.16): ∂T/∂t = A_T + (L/c_p)Q − (L/c_p)E₀;
  ∂q/∂t = A_q − Q + E₀; ∂m/∂t = A_m + Q − (P − E_r) − E₀, with E₀ = E_r + E_c (3.4b).
- The moisture supply (3.18): M = A_q − (U ε L q_s/(R T²))·A_T + (U q_s/p)·∂p/∂t.
  In words, M = A_q − d(U q_s)/dt at fixed U, because dq_s/dT = ε L q_s/(R T²) and
  ∂q_s/∂p = −q_s/p.
- **The closure** (3.19): (1 − b)·∂q₀/∂t + (q_s − q₀ + m/b)·∂b/∂t = (1 − b)·M + E₀.
  Of the supply, b·M condenses in the cloudy part. The rest either moistens the clear part
  (first term) or turns clear air into cloud (second term). New cloud costs q_s − q₀ to
  saturate it plus m/b to give it the mean in-cloud condensate.
- With (3.12), this gives the RH tendency
  ∂U/∂t = 2(1 − b)(U_s − U₀₀)·[(1 − b)M + E₀] / [2 q_s (1 − b)(U_s − U₀₀) + m/b] (3.20),
  and the condensation rate Q = (M − q_s·∂U/∂t)/(1 + U ε L² q_s/(R c_p T²)) + E₀ (3.17). The
  denominator is the latent-heating feedback: condensing warms the air and raises q_s.
- Microphysics: P = c₀ m [1 − exp(−(m/(b m_r))²)] (3.1a). Flux P̃ = ∫ P dp/g from the top
  (3.1b). Coalescence F_co = 1 + C₁ P̃^½ (3.2a). Bergeron–Findeisen F_BF = 1 + C₂ (268 − T)^½
  (3.2b). c₀F = c₀·F_co·F_BF (3.2c); m_rF = m_r/(F_co·F_BF) (3.2d). Cirrus:
  F_Ci = 1/[0.15(1.07 ± y/(1 + y))], with y = x(1 + x + 4x²/3) and x = |T − 233|/17, minus
  sign for T < 233 K (3.3a,b). Rain evaporation E_r = k_E (U_s − U)(1 − b) √P̃ (3.4a).
  Advected condensate in a box with no condensation evaporates instantly (E_c, p. 1644).
- Time stepping: leapfrog, with P semi-implicit and solved by Newton (3.21)–(3.23).
- Stratiform constants (Table 1): c₀ = 10⁻⁴ s⁻¹; m_r = 3·10⁻⁴;
  C₁ = 300 (kg m⁻² s⁻¹)^−½; C₂ = 0.5 K^−½; k_E = 10⁻⁵ (kg m⁻² s⁻¹)^−½ s⁻¹;
  U₀₀ = 0.85 over sea, 0.75 over land.

**The supply is the problem.** M is built from A_q and A_T, the other processes' tendencies,
and a climt component only receives the state. The two successors do not avoid this. RK98's M
(their eq. 9) is the sum of the advective, subgrid, convective and radiative tendencies, and
their ḟ (eq. 12) is the difference in cover between two time steps. Z03's condensation rate
(their eq. 12) is linear in A_q, A_T and A_l. Both run in CAM, whose process splitting hands
each scheme the tendencies of the schemes before it. None of the three closures works from
the state alone. §3 measures M instead.

## 2. The top-hat identity (what the partition means)

Z03 (§2.2, para. 16) note that SBK89's relation between U and the cover "can be derived from
a top-hat distribution of the total water content within a grid cell". They give no width and
no condensate. The following steps are mine.

Take the subgrid total water q_t′ uniform on [q̄_t − w, q̄_t + w], at one temperature. Cloud
is where q_t′ > q_s.

1. Cover: b = (q̄_t + w − q_s)/(2w).
2. Grid-mean vapour: the clear part has mean q_s − w(1 − b) and the cloudy part holds q_s, so
   1 − U = (w/q_s)(1 − b)².
3. Hence b = 1 − √((1 − U)/(w/q_s)). **This is (3.13) when w = (1 − U₀₀)·q_s** (identity).
4. Equilibrium condensate: m_eq = b·(w b) = (1 − U₀₀)·q_s·b² (and q̄_t − q_s once b = 1).

**Partition (mechanism).** ∂m_eq/∂q̄_t = b: the equilibrium condenses a fraction b of a
moisture supply, which is SBK89's b·M. In q_s, ∂m_eq/∂q_s = −b·U + (1 − U₀₀)·b²(1 − b). The
first term is SBK89's −b·U·dq_s. The second comes from the width scaling with q_s, and is at
most 4 % of the first at U₀₀ = 0.85.

**The m/b term.** On the equilibrium state with pure moistening, SBK89 (3.20) and (3.17)
give Q/M = b(3 − 2b)/(2 − b). The equilibrium gives b. They agree if new cloud starts empty
(Z03's l̂* = 0). SBK89 fills it with m/b and so condenses (3 − 2b)/(2 − b) times faster:
1.47× at b = 0.1, 1.33× at 0.5, 1× at 1. All of these numbers were checked numerically for
b = 0.1–0.8.

**Why literal SBK89 is chosen over the equilibrium.** In SBK89, m is independent of U: rain-out
lowers m and leaves the cover. A deck can stay as wide while it thins, and each source and sink
of m is a separate term that can be switched off. That is the prognostic-condensate behaviour
the scheme is wanted for. In the equilibrium, condensate is tied to total water. The
equilibrium form (§4) stays as an option and as the test reference.

## 3. Recommended discrete equations: literal SBK89 with remembered input

One call at time tⁿ, step Δt, column by column.
- Constants c_p, L_v and L_f are climt's, held constant.
- q_s and dq_s/dT come from `_huang_q_sat_and_slope` (`simcloud/condensation.py`, mixed-phase
  Huang 2018). This slope replaces SBK89's ε L q_s/(R T²).
- f_liq(T) = clip((T − 233.15)/(268.15 − 233.15), 0, 1) is SimCloud's ramp.
- L(T) = L_v + (1 − f_liq) L_f.

**Memory (held in the component, per grid point).** From its last *update* it keeps:
- t_prev, the time of the last update;
- the input it received: q_v,prev, T_prev and p_prev;
- its own increment, output minus input: δq_v,prev and δT_prev;
- the supply it measured, M_prev.

**Step 0: decide whether to update the memory.**
- If there is no memory (first call, after a restart, or the grid shape changed), set M = 0.
- If `state["time"]` equals t_prev (a repeated call at the same time: tests, or a stepper with
  several stages), reuse M_prev and do not touch the memory. Repeated calls then give
  identical output.
- Otherwise measure M (step 1) and update the memory at the end of the call.

**Step 1: the supply** (SBK89 (3.18), with tendencies replaced by differences).

    Δq = q_v − q_v,prev − δq_v,prev        (vapour change from everything except this scheme)
    ΔT = T − T_prev − δT_prev
    Δp = p − p_prev
    M = [ Δq − U (dq_s/dT) ΔT + U (q_s/p) Δp ] / (tⁿ − t_prev)

U, q_s and dq_s/dT are taken at the current input. Subtracting the remembered increment
leaves the change from all other processes, provided the next input is the last input plus
everything that happened in between. Inside GFS, that holds up to three things:
- GFS's spectral truncation and hyperdiffusion act on the scheme's own increment;
- GFS sets negative humidity to zero;
- the T tendency goes through virtual temperature (and back) with q.

All three are small. The supply measured over the last step is condensed in this one: a
one-step lag, which every physics component inside GFS already has. In a single column driven
by a known forcing, the measured M equals that forcing exactly (test 3).

**Step 2: tidy the condensate.** Negative q_c or q_i from spectral advection are borrowed from
q_v. The water is conserved; the energy is adjusted by L_v (and L_f for ice). If q_v would go
negative, the shortfall is clipped and reported as a diagnostic (expected to be ~round-off).
Where U ≤ U₀₀ (b = 0) and m > 0, the condensate evaporates now. This is SBK89's E_c, "no
condensation is taking place", read as b = 0. It covers advected condensate, and Emanuel's
detrained condensate in dry air.

**Step 3: condensation** (SBK89 (3.13), (3.20), (3.17)). Where U > U₀₀:

    b  = 1 − √((1 − U)/(1 − U₀₀))
    ΔU = Δt · 2(1 − b)(1 − U₀₀)(1 − b) M / [ 2 q_s (1 − b)(1 − U₀₀) + m/b ]
    C  = (M Δt − q_s ΔU) / (1 + U (L/c_p) dq_s/dT)         (condensed mass, kg/kg)
    C  ← max(C, −m)                                         (cannot evaporate more than exists)

    q_v ← q_v − C;   m ← m + C;   T ← T + (L_v/c_p)·C

Departure (labelled choice): E₀ is set to zero inside (3.17) and (3.20). Rain evaporation and
E_c are applied as their own processes (steps 2 and 5), each moistening and cooling. Their
moistening does not feed this step's partition, and because the memory subtracts the scheme's
own increment, it never does. SBK89 instead feeds E₀ into the clear-air side of (3.19).

**Step 4: phase.** q_i,new = (1 − f_liq(T))·m and q_c,new = f_liq(T)·m.
T ← T + (L_f/c_p)·(q_i,new − q_i,old), the latent heat of the freezing or melting that the
repartition implies.

**Step 5: autoconversion and rain evaporation, top-down sweep** (SBK89 (3.1)–(3.4)). Carry the
precipitation flux P̃ (kg m⁻² s⁻¹), split into rain and snow by the phase it formed in. In each
layer, with Δp the layer thickness and b from (3.13) at the post-condensation U:

1. Factors: F_co = 1 + C₁ √P̃_above (3.2a). For T ≥ 250 K, F_BF = 1 + C₂ √(max(268 − T, 0))
   (3.2b). For T < 250 K our reading of p. 1644 is: m_rF uses F_Ci (3.3) in place of F_BF,
   and c₀ is multiplied by a factor rising linearly from 1 at 250 K to 5 at 232 K (held at 5
   below). This reading is ambiguous in the paper (open item 1).
2. Autoconversion, integrated with the coefficient frozen at the start of the step, so the
   result stays positive (first order): k = c₀F [1 − exp(−(m/(b·m_rF))²)], m_new = m·exp(−k Δt).
   The sweep runs only where b > 0, because step 2 has already removed m wherever b = 0.
   Remove m − m_new from q_c and q_i in proportion. Add (m − m_new)·Δp/(g Δt) to the rain
   flux (liquid part) and the snow flux (ice part).
3. Rain evaporation in the clear part (3.4a): E_r = k_E (1 − U)(1 − b) √P̃_above. It is capped
   at the flux arriving and at the saturation deficit q_s − q_v. Rain evaporates with L_v and
   snow with L_v + L_f, in proportion to the two fluxes.
4. At the surface: `precipitation_amount` = (rain + snow)·Δt (kg m⁻²) and
   `stratiform_precipitation_rate` = (rain + snow)/ρ_w (m s⁻¹, read by `BucketHydrology`),
   plus a snowfall diagnostic.

**Step 6: supersaturation guard.** Where q_v > q_s(T) (the first call, or a forcing that
outran the one-step lag), adjust to saturation by Newton with the Huang slope. Put the excess
into m, and report the amount as a diagnostic so its size is visible. SBK89 has no such step;
(3.13) is undefined for U > 1.

**Step 7: outputs and memory.** Outputs: T, q_v, q_c, q_i. Diagnostics: the precipitation
fields, cover b (only when `output_cloud_fraction=True`), and the guard diagnostics. When
step 0 said to update: store t_prev = tⁿ, the input (q_v, T, p), the increment (output minus
input) and M.

**Switches (all on by default):** autoconversion; F_co; F_BF/F_Ci (the cold factors); rain
evaporation; the m/b fill term (off gives Z03's l̂* = 0, which equals the equilibrium
partition); phase split (off means all liquid).

**Defaults:** SBK89 Table 1 stratiform values. U₀₀ = 0.85 (their sea value) as a scalar,
optional 0.75 over land from `area_type`. **Not implemented, documented:**
- U₀₀ rising toward 1 in the boundary layer and below 238 K;
- no condensation in a well-mixed boundary layer.

**Exact invariants the tests use** (identities of the steps above):
- water: Σ (q_v + q_c + q_i) Δp/g + (accumulated rain + snow) is constant;
- energy: Σ (c_p T + L_v q_v − L_f q_i) Δp/g − L_f·(accumulated snow) is constant (snow
  leaves the column unmelted).

**Placement.** Inside GFS through `TimeDifferencingWrapper`, replacing
`GridScaleCondensation` in the example. The memory makes this possible: the scheme's own
increment is subtracted, so GFS summing it with every other tendency does not contaminate M.
Running it after the dycore would also work, with the same memory.

**Restarts.** The memory is not saved, so the first call after a restart has M = 0 and only
the supersaturation guard acts. A restarted run therefore does not reproduce an unbroken run
to the bit. If that matters, the memory moves into state fields (three extra fields per level
plus M), with the same equations.

## 4. The alternative: equilibrium closure (no memory)

The equilibrium of §2 is computed from the state alone. Hold q_t = q_v + q_c + q_i and the
liquid–ice static energy s = c_p T − L_v(q_c + q_i) − L_f q_i fixed, and solve one scalar
equation for T* by Newton bracketed with bisection:

    b = clip( (q_t − q_s + (1 − U₀₀) q_s) / (2 (1 − U₀₀) q_s), 0, 1 ),   q_s = q_s(T*, p)
    m = (1 − U₀₀) q_s b²   if b < 1,   else  q_t − q_s
    c_p T* − L_v m − L_f (1 − f_liq(T*)) m = s

Steps 4–5 of §3 follow unchanged. It needs no memory and is exact across restarts. Its cover is
(3.13). Its condensation rate equals SBK89's with the m/b term switched off, exactly for
moistening and within (1 − U₀₀)·b(1 − b)/U for cooling. It loses SBK89's independence of m
from U. Its uses here:
- an option (`closure="equilibrium"`), if Joy wants it;
- in any case, the reference for test 4.

## 5. Tests that could fail

1. **Cover identity:** b equals (3.13) at the output U, to round-off.
2. **Null limit:** as U₀₀ → 1, with autoconversion off and from a supersaturated start, the
   output T and q_v equal `HuangCondensation`'s saturation adjustment (same q_s).
3. **The memory measures the supply.** Run a single column and, between calls, apply a known
   forcing (a constant A_q, then a constant A_T). The M measured from the second call on must
   equal the M of (3.18) computed from that forcing, to round-off. The condensate history must
   follow a reference integration of SBK89 (3.17)–(3.20) driven by that M, to O(Δt).
   The reference integrator lives in the tests only.
4. **Equilibrium cross-check:** the same column with the m/b switch off. Starting on the §2
   equilibrium, the condensate stays within O(Δt) of the equilibrium form under moistening, and
   within the (1 − U₀₀)b(1 − b)/U bound under cooling. With m/b on, the ratio of the
   condensation rates is (3 − 2b)/(2 − b) while the state is still on equilibrium.
5. **Memory hygiene:**
   - a repeated call at the same `time` gives identical output and leaves the memory unchanged;
   - the first call has M = 0;
   - a new grid shape resets the memory.
6. **Conservation:** the water and energy invariants to round-off, all switches on,
   Δt = 1200 s.
7. **Limits:**
   - U ≤ U₀₀ gives b = 0 and m = 0 after the call;
   - b → 1 as U → 1;
   - no autoconversion for m/b ≪ m_rF;
   - no rain evaporation at U = 1 or b = 1;
   - m ≥ 0 at Δt = 1200 s.
8. **Convergence:** halving Δt changes a 1-day single-column result by a stated small amount.
9. numba vs numpy parity, for the kernel without memory (the memory lives in Python); a GFS
   smoke run with the tracers registered.

## 6. Consequences for the rest of the spec

- Spec Part 4 "time-split closure": memory in the component is allowed, keyed on time, and the
  component's own increment is subtracted. Corrected wording: GFS is a 3-stage semi-implicit
  Runge–Kutta scheme, not leapfrog.
- Microphysics items in the spec:
  - b = 0 with m > 0 goes to E_c (step 2);
  - positivity is kept by the exponential form and the cap C ≥ −m;
  - negative tracers are borrowed from q_v;
  - saturation is Huang mixed-phase.
- Emanuel detrainment (Part 5): detrained condensate survives only where U > U₀₀. In drier air
  E_c evaporates it at the next call, recovering today's behaviour, as the spec's energy check
  expects.
- Grundner: unchanged; it reads q_c and q_i.

## Open items for Joy

1. **Cold microphysics:** is the reading of SBK89 p. 1644 in §3 step 5.1 acceptable (F_Ci in
   m_r below 250 K, c₀ × 1→5 from 250 to 232 K)? The simpler choice is to keep F_BF at all
   T < 268 K, which leaves out the cirrus factor. At 250 K the two m_r factors differ by 15 %
   (F_BF = 3.1, F_Ci = 3.6).
2. **U₀₀:** scalar 0.85, with optional 0.75 over land; confirm.
3. **Restarts:** is "M = 0 on the first call after a restart" acceptable, or should the memory
   live in state fields so that restarts reproduce to the bit?
4. **E₀ in the partition:** is applying rain evaporation and E_c outside (3.17) and (3.20)
   acceptable (§3 step 3)?
