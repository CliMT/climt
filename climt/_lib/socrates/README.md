# Building SOCRATES for climt

The SOCRATES components (`SocratesLongwave`, `SocratesShortwave`) need a
compiled library and a small cffi module. These are not yet built by
`pip install` (climt's other compiled code now lives in the separate
`climt-fortran` package, and SOCRATES has not been moved there yet), so build
them by hand once, from the repository root:

```bash
# 1. Compile SOCRATES and the runes driver into climt/_lib/<OS>/librunes.a
mkdir -p climt/_lib/$(uname -s)
(cd climt/_lib/socrates && make CLIMT_ARCH=$(uname -s))

# 2. Build the cffi module next to the component
#    (writes climt/_components/socrates/_runes_driver_mod*.so)
pip install cffi
python climt/_components/socrates/runesbuild.py

# 3. Install climt in editable mode so it picks up the module
pip install -e .
```

The Makefile looks for NetCDF via `nf-config` or `nc-config`. Without either,
it builds only the radiation libraries.
