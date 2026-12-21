| Convection | How the model is run | 1 col: ms/step | 1 col: outside kernels | 16 col: ms/step | 16 col: outside kernels |
|---|---|---:|---:|---:|---:|
| Emanuel (Fortran) | sympl loop, DataArray state | 8.33 | 97% | 10.42 | 77% |
| Emanuel (Fortran) | sympl loop, unyt state | 1.63 | 84% | 3.79 | 38% |
| Emanuel (Fortran) | build_column_model | 0.31 | 23% | 2.39 | 4% |
| Emanuel (numba) | sympl loop, DataArray state | 8.88 | 96% | 11.21 | 77% |
| Emanuel (numba) | sympl loop, unyt state | 1.83 | 81% | 4.12 | 37% |
| Emanuel (numba) | build_column_model | 0.39 | 21% | 2.63 | 4% |

Milliseconds per 5-minute step of the GMD radiative-convective column (RRTMG longwave and shortwave, slab surface, SimplePhysics, 28 levels), one thread, mean of 200 steps after 20 warm-up steps, and the share of the step spent outside the components' kernels. Darwin arm64 (11 cores); python 3.11.18, numpy 2.4.6, numba 0.68.1, sympl 0.5.2, unyt 3.2.0, climt 0.31.0; commit 9a0a62f3.
