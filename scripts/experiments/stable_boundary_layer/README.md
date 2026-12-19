# Stable boundary layer (Shijil's scheme): original scripts

These are the original scripts of the stable boundary-layer scheme written by
Shijil Amin for an MS thesis at IISER Pune, supervised by Joy Monteiro (2025).
They are committed here unchanged, as they were found in an untracked,
git-ignored folder (`debug_data/scripts/examples/`, last edited 13–14 May
2026). They are not yet a climt component.

- `shijilBL.py`: `StableBoundaryLayer`, 13 May 2026. It uses an older
  condensible API (`CondensibleParams`, `get_condensible_params`,
  `_sat_vap_pressure`) that no longer exists, so it doesn't import on develop.
- `ShijilBL_copy.py`: the 14 May variant, water only (Bolton saturation,
  hard-coded 0.608).
- `earth_radiative_convective_shijilBL.py`, `titan_radiative_convective_shijilBL.py`:
  column drivers. They use the old `picket_fence` module name (now CORK).

## Why it exists

The simple boundary layer (Frierson et al. 2006) cuts the surface off from the
atmosphere under very stable conditions, such as the night side of a tidally
locked planet. Its drag coefficient goes to zero once the bulk Richardson
number exceeds its critical value. The surface then loses heat with nothing to
replace it. Its diffusivity is also confined to a boundary layer of diagnosed
height, so the whole boundary layer can also lose contact with the free
atmosphere.

## The formulation (thesis Ch. 2)

Source: S. Amin, MS thesis (2025), Sect. 2.2; copy in
`~/Dropbox/IISER_Stuff/Meetings/Masters/2025/Shijil/Shijil_Masters_Modified_1.pdf`.
It follows Louis (1979), with the asymptotic stable form from Kondo et al.
(1978) and the mixing length of Blackadar (1962).

Surface drag, eqs. 2.8–2.12: C = C₀ F(Ri), with C₀ = k² (ln z/z₀)⁻²,
F = 1 − b Ri / (1 + c √|Ri|) for Ri < 0, F = 1 / (1 + b′ Ri)² for Ri > 0,
b = 2b′ = 9.4.

Diffusivity throughout the column, not only in a diagnosed boundary layer
(eqs. 2.17–2.20): K = l² |∂u/∂z| F(Ri), l = kz / (1 + kz/λ). Ri is computed
per level, and F's stable or unstable branch is picked per level. In the free
atmosphere c = 7.4 l² b [((z + Δz)/z)^(1/3) − 1]^(3/2) / (z^(1/2) Δz^(3/2)).

## Where thesis and code differ (to settle when porting)

- **c at the surface.** The thesis writes c = 7.4 b C₀ (eq. 2.12). The code
  has c = 7.4 C₀ b √(z/z₀), which is Louis's form.
- **b in the surface drag.** The thesis says b = 9.4. The code's surface drag
  uses `b = 1`, while its diffusivity uses `b = 9.4`.
- **Clamps not in the thesis.** The code caps Ri at 10 (stable) and −5
  (unstable) in the surface drag.
- **The Ri < −5 branch** computes c from `C`, which by then holds the
  unstable value instead of the neutral C₀.
- **λ = 100 m** in the code. The thesis leaves λ as an adjustable parameter.
- Joy recalls a typo in one of the references themselves: an expression
  whose units were wrong, carried through into the scheme. It isn't recorded
  in the thesis or the code. Every expression above, as written in the thesis
  and the code, is dimensionally consistent (c and F are dimensionless,
  K is in m² s⁻¹), so the typo has to be found in the original papers.
  Zotero holds Blackadar (1962), Frierson et al. (2006), Long (1986, a scan
  whose text layer is unreadable) and Zheng et al. (2017), but not Louis
  (1979) or Kondo et al. (1978).

## References

- Louis, J.-F. (1979). A parametric model of vertical eddy fluxes in the
  atmosphere. Boundary-Layer Meteorology 17, 187–202.
- Kondo, J., Kanechika, O. and Yasuda, N. (1978). Heat and momentum transfers
  under strong stability in the atmospheric surface layer. J. Atmos. Sci. 35,
  1012–1021.
- Blackadar, A. K. (1962). The vertical distribution of wind and turbulent
  exchange in a neutral atmosphere. J. Geophys. Res. 67, 3095–3102.
- Frierson, D. M. W., Held, I. M. and Zurita-Gotor, P. (2006). A gray-radiation
  aquaplanet moist GCM. Part I. J. Atmos. Sci. 63, 2548–2566.
