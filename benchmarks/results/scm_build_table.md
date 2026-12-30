| Convection | How the model is run | 1 col: ms/step | 1 col: outside kernels | 16 col: ms/step | 16 col: outside kernels |
|---|---|---:|---:|---:|---:|
| Emanuel (Fortran) | sympl loop, DataArray state | 8.00 | 97% | 10.07 | 77% |
| Emanuel (Fortran) | sympl loop, unyt state | 1.63 | 84% | 3.78 | 38% |
| Emanuel (Fortran) | build_column_model | 0.32 | 25% | 2.42 | 4% |
| Emanuel (numba) | sympl loop, DataArray state | 8.64 | 96% | 10.96 | 76% |
| Emanuel (numba) | sympl loop, unyt state | 1.75 | 81% | 4.01 | 37% |
| Emanuel (numba) | build_column_model | 0.39 | 22% | 2.59 | 4% |

Milliseconds per 5-minute step of the GMD radiative-convective column (RRTMG longwave and shortwave, slab surface, SimplePhysics, 28 levels), one thread, mean of 200 steps after 20 warm-up steps, and the share of the step spent outside the components' kernels. Darwin arm64 (11 cores); python 3.11.18, numpy 2.4.6, numba 0.68.1, sympl 0.5.2, unyt 3.2.0, climt 0.31.0; commit 8c36abb6.
