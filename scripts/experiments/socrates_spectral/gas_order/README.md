# Choosing the per-band gas order for SOCRATES's default gas overlap

SOCRATES's default gas overlap, `ip_overlap_k_eqv_scl` (4), treats the first gas
in each band's block 4 as the major absorber and every other gas as a grey
equivalent extinction. These scripts choose, band by band, which gas to put
first. The choice is made against exact random overlap (`ip_overlap_random`, 2)
on the TRAPPIST-1e and Mars test columns. See
`docs/superpowers/specs/2026-12-13-socrates-gas-overlap-finding.md`.

1. Build a harness library that can switch the overlap method:
   `soc_harness_overlap.f90` (the prototype harness plus `h_set_overlap`),
   compiled and linked like `scripts/socrates_spectral/harness/build_harness_prototype.sh`.
   Point `SOC_HARNESS_OVERLAP_LIB` at the result.
2. `reorder_block4.py`: writes a file with a new block 4 order. Only block 4
   changes; block 5 and `_k` are keyed by gas index (`read_block_5_0_1`).
3. `run_case.py <file> <lw|sw> <Ben1|Ben2|Hab1|Hab2|Mdry|Mwet> <overlap> <out.json>`:
   band fluxes for one column. Run each case in its own process: the prototype
   harness reuses a spectrum slot and must not load two files in one process.
4. `score.py` / `choose_gas_order.py`: per-band error of H₂O-first and
   CO₂-first against exact random overlap. A band changes only if the
   score drops by more than 0.01, where score = max-over-cases RMS heating
   error (K/day) + 0.01 × (|ΔTOA up| + |Δsurface net|) (W/m²).
   The 2026-12-13 result is in `changes.json`.

Result (2026-12-13): only Giri's `sp_lw_17_trappist1e` needed changes. Bands
6–9 (520–1110 cm⁻¹) and 17 (2000–3000 cm⁻¹) are now CO₂-first. The THAI Mars
LW file already puts CO₂ first where it matters, and in the two SW files the
order moves fluxes by less than 0.1 W/m².
