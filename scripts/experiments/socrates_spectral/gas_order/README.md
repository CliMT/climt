# Choosing the per-band gas order for SOCRATES's default gas overlap

SOCRATES's default gas overlap, `ip_overlap_k_eqv_scl` (4), treats the first gas
in each band's block 4 as the major absorber and every other gas as a grey
equivalent extinction. These scripts choose, band by band, which gas to put
first. The choice is made against exact random overlap (`ip_overlap_random`, 2)
on the TRAPPIST-1e and Mars test columns. See
`docs/superpowers/specs/2026-12-13-socrates-gas-overlap-finding.md`.

- `choose_gas_order.py <file> <lw|sw> --columns {earthlike,mars}`: runs the
  Task 1 harness (`scripts/spectral/socrates/harness`, `gas_overlap=`) on the
  file with each gas first (copies written by `reorder_block4.py`) under
  `k_eqv_scl` and on the original under random overlap, and scores each band:
  score = max-over-columns RMS band heating-rate error (K/day) + 0.01 ×
  (|ΔTOA up| + |Δsurface net|) (W/m²). A band changes only if its best first
  gas lowers the score by more than 0.01. Prints the `[socrates.gas_order]` lines
  for a recipe. Test: `tests/spectral/socrates/test_choose_gas_order.py`.
- `reorder_block4.py`: writes a file with a new block 4 order. Only block 4
  changes; block 5 and `_k` are keyed by gas index (`read_block_5_0_1`).
- Prototype record (2026-12-13, before the Task 1 harness had `gas_overlap`):
  `soc_harness_overlap.f90` (the prototype harness plus `h_set_overlap`) and
  `run_overlap_methods.py`, which compares overlap methods on Giri's TRAPPIST
  files with that library (`SOC_HARNESS_OVERLAP_LIB`). The prototype's
  `run_case.py` and `score.py` are folded into `choose_gas_order.py`.

Result (2026-12-13, `changes.json`: gas index of the new first gas per
changed band): only Giri's `sp_lw_17_trappist1e` needed changes. Bands 6–9
(520–1110 cm⁻¹) and 17 (2020–3000 cm⁻¹) are now CO₂-first. The THAI Mars LW
file already puts CO₂ first where it matters, and in the two SW files the
order moves fluxes by less than 0.1 W/m². The recipes in
`scripts/spectral/recipes/socrates/` use this result.
