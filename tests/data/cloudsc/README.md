# Reference data of `CloudSC`

Columns, and what ECMWF's own code makes of them. `scripts/experiments/cloudsc/make_reference.py` made both files and says
what is in them; `tests/test_cloudsc_kernel.py` reads them.

- `ecmwf.npz`: every tenth column of `config-files/input.h5` of
  [`ecmwf-ifs/dwarf-p-cloudsc`](https://github.com/ecmwf-ifs/dwarf-p-cloudsc), commit f7ba9f85, and ECMWF's constants.
  (C) Copyright 1988- ECMWF, under the Apache Licence 2.0, as the code of that repository. The licence is in
  `climt/_components/cloudsc/LICENSE-APACHE-2.0`.
- `random.npz`: random columns made for climt, with the same constants.
