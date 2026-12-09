# VFR1 departures

## D1 (while writing the code, before any number with the speed removed)

**K3's HUD check, as frozen, was wrong.** The criteria said the HUD's law speed equals `V_obs 10^(-D/2)` "identically".
That holds only for the loader's own point-mass chain (`keydata.hud_row_pred`, `D_loader`). It does not hold for
the D that SR_LAW fits: HIW1's `D_B_can_central` uses HIW1's forward-modelled `V_c` (W50 with an inclination model,
shape and asymmetric-drift factors). The stored `lv` instead carries UDP1's `V_obs`, which is the same W50 through a
simpler conversion. The numbers, all from stored inputs:

| check | max abs difference | median |
|---|---|---|
| `D_kin - D_loader`, with `D_kin = 2 lv - lr - lgb - log10 nu - 1.48935` | 1.1e-4 dex | |
| `D_kin - D` (HIW1) | 0.45 dex | -0.088 dex |

What changes:

- **V_law for HUDs** is built from the stored `lgb`, `nu` and `lr`: `V_law = sqrt(10^lgb 1e-10 m/s^2 x nu x R_out)`.
  These are HIW1's own g_N and nu at R_out, and they match the frozen text's `G M_b / R_out^2` to 2e-4 dex.
- **K3 for HUDs:** `V_law / (V_obs 10^(-D_loader/2)) - 1` must be within 1e-3 (the stored inputs give 1.2e-4).
- **K-ID** reports the identity against both `D_loader` and HIW1's D.

K2 is unchanged: with V_law built from the stored features, the planted identity gives exactly 0 on every HUD row
under S1.

No word, grader, tolerance or expression changes otherwise.
