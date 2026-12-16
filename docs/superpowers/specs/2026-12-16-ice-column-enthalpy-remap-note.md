# Ice column: what a conservative enthalpy remap needs (design note)

Status: note, not a design. Written 2026-12-16 while planning the style refactor
(`docs/superpowers/plans/2026-12-16-post-2026-style-refactor.md`, Tasks 10–12 and
"Left for later"). It records what the design must settle. It applies to `SeaIce` and
`LandIce`, which share one snow–ice column after Task 10. `ThicknessDistributionSeaIce`
uses zero-layer thermodynamics with no stored temperature profile, so it needs no remap.

## The problem in one picture

The column stores temperatures at nodes that sit at fixed fractions of the column height H
(uniform today; geometric after Task 12). When H changes (basal growth or melt, surface melt,
snowfall), the nodes keep their temperatures and move with the column. The heat content
per unit area,

    E = Σⱼ ρⱼ cⱼ (Tⱼ − T_m) Vⱼ,    with Vⱼ = wⱼ H the volume (per unit area) of node j's cell,

then changes in proportion to H. Every cell grows by the same fraction δh/H, so the
column's mean temperature is what enters or leaves. Physically, material enters or leaves
at the boundary that moved, at that boundary's temperature: new basal ice forms at the
freezing point, surface melt removes material at T_m, and snow falls at the surface
temperature.

**Null (today, an identity of the bookkeeping):** stretching changes the heat content by
ρc (T̄ − T_m) δh, where T̄ is the column-mean temperature. **Physical:** basal growth
changes it by ρc (T_f − T_m) δh, where T_f is the freezing temperature. The error per step is

    ρ c (T̄ − T_f) δh.

**Payoff (an estimate, not measured):** 2 m of sea ice, a linear profile from −20 °C at the top
to −1.8 °C at the base (mean −10.9 °C), growing 1 cm per day:
917 kg m⁻³ · 2100 J kg⁻¹ K⁻¹ · (−9.1 K) · 0.01 m per day ≈ −1.7 × 10⁵ J m⁻² per day
≈ **−2 W m⁻²** for as long as the ice grows. During growth the column loses this much heat
without any flux, and during basal melt it gains it. The test below would show it.

## What the design must settle

1. **Prognostic variable.** Carry the enthalpy of each cell relative to liquid water at the
   melting point, q = −ρ (c (T_m − T) + L_f) (J m⁻³). This puts latent and sensible heat in
   one additive quantity, so melting a cell costs −q·V and the remap conserves both.
   Temperature is then recovered from q for each cell's material. Salinity is not in the
   column today, and this note does not add it.

2. **Order within a step.**
   - (a) Diffuse on the old grid. This is Task 12's backward-Euler, finite-volume solve.
   - (b) Move the boundaries, Lagrangian:
     - Top: remove the surface melt (snow first, then ice; Task 11) and add the snowfall.
     - Base: add the basal growth or remove the basal melt.
     - Each added or removed slab carries its own enthalpy: new ice at T_f, removed material
       at its cell's q, new snow at min(T_surface, T_m).
   - (c) Remap the cell enthalpies from the moved edges to the new grid,
     ice_node_fractions(N, stretching) · H′, by overlap integration (first order,
     piecewise-constant q).
   - (d) Recover T from q, and the material of each cell from where the snow–ice interface
     falls, using Task 12's rule for cells that straddle it.

3. **Cells, not layers.** Task 12's solver keeps temperatures at interface nodes. Each node
   owns half of each neighbouring layer, so the two end nodes own half-cells. The remap must
   use the same cells, or (a) and (c) would conserve different quantities.

4. **The base condition (open, decide here).** Today `SeaIce` puts a flux condition, −q_ocean,
   at the base and grows ice from the conductive flux of the bottom layer. The usual form
   (Semtner; Bitz & Lipscomb) holds the base at T_f and grows or melts ice from the imbalance
   between the conductive flux and the ocean flux: δh = (F_cond,base − F_ocean) dt / (ρ_i L_f).
   The remap is simplest in that form, because new ice then enters at exactly the base node's
   temperature. Check which form today's code is equivalent to before choosing.

5. **Snow and its compaction.** There is no snow-to-ice conversion (flooding) in climt, and
   this note does not add one. Snowfall adds a top slab, so the snow–ice interface moves
   within the grid, and step (d) handles it.

## Tests that could fail

- **Budget over a step (the key test).** For any forcing,
  E_new − E_old = (F_top − F_base) dt + E(added slabs) − E(removed slabs), to round-off.
  E here is the enthalpy sum, including latent heat. Today's code fails it by
  ρc (T̄ − T_f) δh per step.
- **Budget over a season.** Integrate 30 days of steady basal growth with the surface fixed.
  Σ ΔE − Σ (F_top − F_base) dt must be below 10⁻⁹ of the energy throughput. Today's code
  should miss by about 2 W m⁻² × 30 days; measure this first, as the baseline.
- **Remap alone.** Remapping a profile onto the same grid returns it unchanged. Remapping
  onto any grid conserves Σ q V exactly, and with piecewise-constant q it keeps T within the
  range of the old values (monotone).

## Prior work to read first

- Bitz, C. M. & Lipscomb, W. H. (1999), "An energy-conserving thermodynamic model of sea ice",
  JGR Oceans 104(C7), 15669–15677. It is the closest prior work: layer enthalpy relative to
  melt water, with conservative redistribution after growth and melt, which CICE adopted.
  **Not in Zotero.** Add it and read the original before designing. This note's form of q
  and its step order are mine, not taken from the paper.
- CICE's vertical thermodynamics (the Bitz–Lipscomb scheme and its enthalpy remap), as a
  reference implementation to compare against.

## Scope

A change to `_core/snow_ice_column.py` and the two ice components' bottom code, after
style-refactor Task 12 has landed. It changes outputs, so it needs its own re-record commit
and its own plan.
