# SOCRATES RUNES validation harness

Runs stock SOCRATES (RUNES, clear sky, one column) on a spectral file so built
files can be checked against reference files. Validation only.

1. `./build_harness.sh` compiles `modules_core`, `radiance_core`, `interface_core`
   from `$SOCRATES_SRC` (default `/Users/joymonteiro/github/other_libs/socrates_2511`)
   plus `soc_harness.f90` into `build/libsocharness.{dylib,so}` (not committed).
2. `../tools/extract_reference.sh` extracts Giri's/THAI reference files from local
   branch `pr211` into `debug_data/socrates_spectral/reference/spectral_files_THAI/`.
3. Python: `harness.column_fluxes(source, file, p_level[Pa], t_level[K], gases_mmr,
   r_gas=..., gas_overlap="k_eqv_scl")`. `r_gas` is required (air 287.05, CO2 188.9).
   `SOC_HARNESS_LIB` overrides the library path.

Each load goes into a module-owned `StrSpecData` (one SW, one LW) that is
deallocated and reset to its default-initialised state first. The named
`spectrum_name` slots are never used: re-reading into a used slot does not
deallocate it, and default-initialised scalars left over from a previous file
changed fluxes of the next file (GA9 then Giri gave OLR 278.3 vs 276.3 W m-2) and
crashed at exit.

Tests: `PYTHONPATH=$PWD conda run -n climt-dev python -m pytest tests/spectral/socrates/test_harness.py -v`
