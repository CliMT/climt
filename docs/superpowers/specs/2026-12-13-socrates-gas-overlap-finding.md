# SOCRATES gas overlap in PR #211: the default breaks LW stratospheric heating

Date: 2026-12-13. Measured in the SOCRATES spectral-builder worktree with a
scratch copy of the RUNES harness.

## Finding

PR #211's SOCRATES components (`lw_component.py`, `sw_component.py`,
`patchfiles/runeswrap.f90`) never pass `i_gas_overlap` to `runes`, so
`set_control` uses `ip_overlap_k_eqv_scl` (4) (`socrates_set_control.F90:270`).

This default treats only the first gas in each band's block 4 with its full
set of k-terms. Every other gas becomes one grey equivalent extinction per
k-term. Giri's `sp_lw_17_trappist1e` lists H₂O first in all 17 bands. On any
column whose upper levels are dry, CO₂ is therefore one grey absorber per band
there, and a grey absorber cannot represent band-centre heating. GA9 avoids
this by ordering gases band by band (CO₂ first in its 15 µm band).

## Numbers

Setup: Giri's TRAPPIST-1e files, one column. 61 levels from 1 Pa to 1e5 Pa;
T = 288·(p/1e5)^0.171, clipped at 180 K; `r_gas` set per planet. The reference
is exact random overlap, `ip_overlap_random` (2).

| | default `k_eqv_scl` (4) | `random_resort_rebin` (8) |
|---|---|---|
| LW Ben2 (1 bar CO₂), heating at 15–250 Pa (exact: +7 to +25 K/day) | −0.3 K/day | within 1 K/day |
| LW Ben2, top layer (exact: 39 K/day) | 1087 K/day | 40 K/day |
| LW Ben2, OLR error | −7.3 W/m² | −4.0 W/m² |
| LW Ben1 / Hab1, heating at 15–1000 Pa (exact: +0.4 to +1.0 K/day) | −0.2 to +0.06 K/day | within 0.01 K/day |
| LW Ben1 / Hab1, OLR error | −4.7 / −2.7 W/m² | −1.6 / −1.1 W/m² |
| LW, worst heating error below 100 hPa | 0.4 K/day | 0.05 K/day |
| SW Ben2, error in surface net flux | +0.03 W/m² | −5.9 W/m² |
| SW Ben1 / Hab1, error in surface net flux | ≤ 0.1 W/m² | ≤ 0.3 W/m² |

## Recommendation

Fix the files, not the callers (Joy, 2026-12-13): every spectral file must be
right under SOCRATES's default `k_eqv_scl`. To do that, list each band's
gases in block 4 with the major absorber first, as GA9 does. The fix applied
to Giri's files is below. Any RE comparison with RRTMG already made with
Giri's original TRAPPIST LW file has a wrong stratosphere on dry or CO₂-rich
columns and should be rerun with the reordered file.

## Related trap

`set_spectrum(spectrum_name=...)` on a slot already in use re-reads without
deallocating (`socrates_set_spectrum.F90:111-124`). Loading a file with more
bands after one with fewer corrupts memory. Call `deallocate_spectrum`
first, as Giri's `runeswrap.f90` does.

The script and raw output are in the session scratchpad
(`/private/tmp/claude-501/s/093803983683/scratchpad/ovl/run_ovl.py`,
`out.jsonl`), which may be cleared.

## Fix applied (2026-12-13): files reordered, no caller changes

SOCRATES reads the per-band overlap flag stored in block 4 only when the caller
asks for `ip_overlap_hybrid` (`radiance_calc.F90:889-893`), so a file cannot
override the default. Instead, each band's block 4 now lists first the gas
that should be the major absorber. Block 5 and the `_k` file are keyed by gas
index (`read_block_5_0_1`), so no k-term changes.

Choice per band, against exact random overlap on TRAPPIST Ben1, Ben2, Hab1 and
Hab2 (plus Mars dry and wet for the Mars files): see
`scripts/experiments/socrates_spectral/gas_order/`.

- `sp_lw_17_trappist1e`: bands 6–9 (520–1110 cm⁻¹) and 17 (2000–3000 cm⁻¹)
  changed to CO₂-first. Reordered file:
  `debug_data/socrates_spectral/rebuilt/sp_lw_17_trappist1e` (+ `_k`, which
  is identical to Giri's).
- The THAI Mars LW, Giri's TRAPPIST SW and the Mars SW (TRAPPIST-weighted)
  files needed no change. Under the default overlap they are within 1.1 W/m²
  and 0.08 K/day of exact random overlap on every column.

Reordered TRAPPIST LW under the **default** overlap, compared with exact
random overlap:

| column | OLR error (original → reordered) | worst heating error below 100 hPa | worst heating error above 100 hPa |
|---|---|---|---|
| Ben1 | −4.72 → −0.04 W/m² | 0.31 → 0.010 K/day | 17.0 → 0.00 K/day |
| Ben2 | −7.34 → −1.11 | 0.40 → 0.078 | 1048 → 0.07 |
| Hab1 | −2.68 → −0.59 | 0.28 → 0.044 | 15.9 → 0.00 |
| Hab2 | −4.96 → +0.10 | 0.34 → 0.024 | 1048 → 0.02 |
