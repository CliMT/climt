# SOCRATES 25.11 Ccorr_k: CIA temperature blocks mis-indexed in `calc_cia_abs_int`

Date: 14 Dec 2026. Source: `src/correlated_k/corr_k_single.f90`, `calc_cia_abs_int`, lines 2296–2335 (SOCRATES 25.11).

## The bug

For each wavenumber the routine collects the CIA blocks whose range covers it:

```fortran
DO i = 1, num_cia_lines_in_band
  IF (cia(i)%head%wavenumber_min <= waveno .AND. cia(i)%head%wavenumber_max >= waveno) THEN
    t_cia(i) = cia(i)%head%temperature     ! stored at the block's own index i
    n_t_cia = n_t_cia + 1
  END IF
END DO
CALL map_heap_func(t_cia(1:n_t_cia), map_cia(1:n_t_cia))   ! sorts only slots 1..n_t_cia
```

The temperature goes into slot `i`, but only slots `1..n_t_cia` are sorted. The two agree only when the covering blocks are the first `n_t_cia` blocks of the file. Otherwise the sort sees zeros (or the temperatures of blocks that do not cover `waveno`). The interpolation then reads `cia(map_cia(·))` for blocks that may not cover this wavenumber, at the wrong temperatures.

It matters when a CIA file holds blocks with different wavenumber ranges, and the blocks covering a given wavenumber are not the first ones in the file. In HITRAN `CO2-CO2_2018.cia` this happens at 2850.8–3000 cm⁻¹. There, our analysis found that Ccorr_k uses the 221 K block whatever the temperature. In our builder this affects only CO₂–CO₂ in TRAPPIST-1e LW band 17.

## Demonstration

`/private/tmp/claude-501/s/822249358152/scratchpad/ciatest/t.f90` copies the selection logic. It uses four blocks: two cover 1000–2850 cm⁻¹ (200 K, 250 K) and two cover 2500–3000 cm⁻¹ (221 K, 300 K). The test wavenumber is 2900 cm⁻¹.

```
original: n= 2  t_cia(1:n)=    0.0    0.0
  blocks used for lowest/highest T:  1  2
  do those blocks cover 2900?  F  F
fixed:    n= 2  t_cia(1:n)=  221.0  300.0
  blocks used for lowest/highest T:  3  4
  do those blocks cover 2900?  T  T
```

## Fix

`2026-12-14-socrates-calc-cia-abs-int.patch`, next to this file:

- Compact the covering blocks into slots `1..n_t_cia` and keep their indices in `i_cia`.
- After the sort, set `map_cia = i_cia(map_cia)`.
- Read temperatures from `cia(map_cia(·))%head%temperature`.

The patch has not been compiled inside SOCRATES (Ccorr_k is not built here). Its logic is the "fixed" branch of the test above. It is not applied to the local tree at `~/github/other_libs/socrates_2511`.

Our Python builder (`scripts/socrates_spectral/continua.py`) already selects the blocks correctly (ledger ruling, Task 7). It does not reproduce this behaviour.

## Draft email to James

> Subject: SOCRATES 25.11 Ccorr_k — CIA temperature blocks mis-indexed in calc_cia_abs_int?
>
> Hi James,
>
> I think I've found an indexing bug in Ccorr_k's CIA path, and I'd like to check it with you before relying on my reading.
>
> In `corr_k_single.f90`, `calc_cia_abs_int` (25.11, around lines 2299–2311), each CIA block that covers the current wavenumber has its temperature stored at its own index, `t_cia(i)`. But `map_heap_func` then sorts only `t_cia(1:n_t_cia)`. The two agree only if the covering blocks happen to be the first `n_t_cia` blocks of the file. When they are not, the sort sees zeros, and the interpolation reads blocks that do not cover the wavenumber, at the wrong temperatures.
>
> It shows up with HITRAN's `CO2-CO2_2018.cia`, whose blocks cover different wavenumber ranges. At 2850.8–3000 cm⁻¹, Ccorr_k appears to use the 221 K block at every temperature. A small stand-alone test of the same selection logic shows it: with two blocks covering only 1000–2850 cm⁻¹ listed first and two covering 2500–3000 cm⁻¹ listed after, the routine picks the first two blocks at 2900 cm⁻¹. Neither covers it.
>
> The fix I'd suggest is to keep a list of the covering blocks (`n_t_cia = n_t_cia + 1; t_cia(n_t_cia) = …; i_cia(n_t_cia) = i`), sort that list, and then map back with `map_cia = i_cia(map_cia)`. I've attached a patch, but I haven't compiled it inside SOCRATES.
>
> Could you confirm whether this is a bug or whether I've misread the intent? If it is a bug, is the patch the right shape?
>
> Thanks,
> Joy
>
> Attachment: 2026-12-14-socrates-calc-cia-abs-int.patch
