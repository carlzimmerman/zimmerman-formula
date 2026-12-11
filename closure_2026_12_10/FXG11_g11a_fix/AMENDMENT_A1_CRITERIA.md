# FXG11 A1 FROZEN CRITERIA: the own-halo ceiling, the per-bin charge the data demand, and what scales that way

Carl's decision (2026-12-10). This file is committed alone, before `fxg11_a1.py` exists. The A1 questions come from a
sibling session's reading of an untrusted DeepSeek check (FREECOLD C0_OWN_HALO_CEILING). The claim is re-derived here
on FXG11's own harness, not taken from it. **Information only: adopts nothing, changes no gate word.** kappa = 1/2,
5.41 and L* FITTED; footings never pooled.

## V1. The ceiling

- **Claim.** For a lens of fixed total enclosed mass M_tot = (1 + X) M_b (baryons plus the record's cold charge
  X M_b), ESD(R) = M_2D(<R)/(pi R^2) - Sigma(R) <= M_tot/(pi R^2), with equality when all the mass is inside R.
- **Lean (algebra).** `esd_le_point`: M_2D(<R) <= M_tot and Sigma(R) >= 0 imply ESD <= M_tot/(pi R^2).
- **Numbers.** For each G11a bin's median lens (the node at its log M_b, as FXG11 arm (a) builds it):
  - the ESD of its own rule-6 profile, through `NS["esd_at"]`, divided by the ESD of a point mass (1 + X) M_b and of
    X M_b, at B21's 15 radii;
  - the same through the full stack component `base`, divided by the stacked point-mass ESD.
- **Word.** **CEILING HOLDS** if the own-profile ratio to (1 + X) M_b lies in [0.999, 1.001] at every B21 radius
  >= 1.2 r_ta (per bin, both footings), and does not exceed 1.001 at any radius. Otherwise **CEILING FAILS**.

## V2. The extra charge each bin demands

- **Model.** Per bin b, an extra light-reading charge q_b X M_b laid uniformly in 0.8-1.0 r_ta (inside r_ta, outside
  R_set). It is point-like at R >= r_ta and changes nothing inside 0.8 r_ta. Bins take their own q_b. The column is
  the harness's unit response, masked to the bin.
- **Fit.** q_b >= 0 minimising the 48-point chi2 (B21 covariance), and the same with q_b free in sign.
- **Report.** q_b per bin, the regraded groups, chi2, and the log-slope s = d log(1 + q_b) / d log M_b (least squares
  over the four bins).

## V3. Does any derived quantity scale that way?

The candidates are computed from the record's own nodes, per bin, with no fit:
- **(i)** the uncapped law's charge at r_ta, Mph(x_ta) / X (what rule 6's cap removes);
- **(ii)** r_ta / r_M = x_ta, and its log-slope with M_b;
- **(iii)** the region share X itself, constant on the node grid.

**Word per candidate:** **SAME DIRECTION** if its log-slope with M_b has the sign of s and its value at bin 1 is
within a factor 2 of (1 + q_1); **DIFFERENT** otherwise. Both footings.

## Controls

- K0: base chi2 199.1117588282 / 195.8266541520.
- Linearity of the V2 column <= 1e-9.
- K1: plant q = (0.5, 0.3, 0.2, 0.1), recover it to 1e-6.
- MUTATE: the point-mass ESD with M_tot -> 0.9 M_tot must make V1 read CEILING FAILS.
- Lean: `esd_le_point` is added to `FXG11_core.lean`, the A1 words are added to the generated file, and the MUTATE
  twin must still exit 1.
