# YSU column prototype (throwaway)

One-column translation of ccpp-physics `ysuvdif.F90`, with a switch for each moisture term, made to see
what vapour does in the scheme before the real port is designed. Not a component; do not build on it.

- `ysu_column.py`: the scheme. With `terms=FORTRAN, dt_factor=2` it matches the Fortran fixtures of branch
  `ysu-pbl-python-port` (`check_fixtures.py <dir with the fixtures>`), tendencies to 2e-11 relative.
- `growth_test.py`, `b.py`, `c.py`, `d.py`, `e.py`, `f.py`: a layer growing 12 h under fixed surface fluxes, no other physics.
- `proto.py`, `scm.py`, `one.sh`, `g.py`: TRAPPIST-1e ocean column (CORK, Emanuel, Huang, SimCloud), output in
  `debug_data/ysu_prototype/`.

Trap: heights must be recomputed from temperature each step. With heights fixed while the air warmed, the local
(Louis) scheme formed a staircase and a false 3-15 K near-surface excess.

Cloud inside the boundary layer (26 Dec): `cloud_column.py` (schemes louis, blind, cloudtop, moist; case of Stevens & Moeng 2003),
`k.py`, `l.py`, `m.py` (the published stratocumulus case), `n.py`, `o.py` (day-side edge), `fig.py`. `fv_budget.py` gives
boundary-layer fluxes to climt-fv's `Sources` and checks the energy. Run with `./py.sh FILE`.

The closure in the form of the design (published scheme plus cloud corrections, whole arrays, NumPy and JAX): `corr.py`,
with `corr_check.py <dir with the switch-off fixtures>` (parity), `neg.py` (negative humidity, zero cloud, gradients) and
`s.py` (cloud cases). The column solve: `fv_diffusion.py`, `validate_diffusion.py`; friction heat: `friction.py`.
