# FBR1 RESULT: form B's open gate rows at the adopted stiffness P9, with rule 6

2026-12-03. Criteria `FROZEN_CRITERIA.md` (0649e68bee) were committed alone first. Departure D1 (`DEPARTURES.md`): the
harness cut was moved to include KRR1's corner definitions, before any graded number.

> The registered Gaia DR4 wide-binary label is UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED. Footings never
> pooled. Rule 6 stays ADOPTED. P9 is the adopted stiffness (owner decision 2026-12-03d). Cold dark energy is a
> gravitating field component, never a particle. Nothing here says the data favour the framework or LCDM. **Adopts
> nothing.**

## The words

| row | canonical | alt | how |
|---|---|---|---|
| **G11a**, KiDS large-radius lensing (B21 raw ESD), rule 6's adopted layout at P9 | **FAILS** | **FAILS** | computed: `fbr1_g11a.py` -> `fbr1_g11a.out` / `.json`; the same word in all three R_3 variants (c, m, p) |
| G11a at P0 (superseded) | FAILS | FAILS | information only: with no clustered share outside R_3, the layout falls to KRR1's truncated halo, which STILL FAILS |
| **G13a**, outer cluster shear (row 20) at P9 | **FAILS** | **FAILS** | carried: the adopted rule-6 scorecard word (decision 2026-11-29c; SWA1 row 20, "Untouched: clusters keep the reference these lanes graded") |
| G13a at P0 (superseded) | FAILS | FAILS | information only, by monotonicity: clusters fail with the data above the prediction, and P0 removes the clustered share (STF2 C5: 4e-39 of P9's cluster count) |
| G8b (H2) at P9 | NOT DECIDED | NOT DECIDED | **obstruction named (D2):** the record's verified closed form makes every wavelength above about 1,300 AU in the Solar System Jeans-unstable at P9 (omega^2 -> -rho_0 K, e-fold about 55 Myr). The UV stays positive: no gradient instability from mu_K. Only rule 6 keeps the cold component out (G0) |
| G8b (H2) at mu_K = 0 (v3s / P0, superseded) | see AMENDMENT A1's run | | V3X's W4c(b) spectrum on a finer ladder (16 / 20 / 24); its word is added when it lands |
| G8c (H3) | FAILS (light cone, frozen) | FAILS | unchanged; the choice of criterion is the owner's: `G8C_DECISION_MEMO.md` |
| G10b, G10d | as graded | as graded | not computed; they turn on measured mass-to-light ratios and a measured IMF |

## G11a in numbers

How to read the table:
- logA is log10 of the amplitude that scales the model to the data in each radius group.
- **Positive means the model falls short of the data.** In brackets: (A - 1) / sigma. A star marks a group outside
  2 sigma.
- Every grade also needs chi^2 p >= 0.01.
- The layout is variant c; m and p (R_3 at M x 10^-0.2 / 10^+0.2) move no word.

| footing | corner | 0.08-0.13 | 0.15-0.25 | 0.28-0.45 | 0.5-1.1 Mpc | 1.3-2.7 Mpc | chi^2 / 48 |
|---|---|---|---|---|---|---|---|
| canonical | UNCORRECTED | +0.123* | +0.138* | +0.192* | +0.343 (+11.7)* | +0.483* | 382 |
| canonical | **CENTRAL** | +0.024 (+0.9) | +0.005 (+0.2) | +0.014 (+0.6) | **+0.077 (+3.3)*** | **-0.671 (-14.9)*** | 547 |
| canonical | FAVOURABLE | +0.011 | -0.003 | +0.012 | +0.139 (+5.7)* | +0.140 (+3.7)* | 186 |
| alt | **CENTRAL** | -0.015 (-0.6) | -0.014 (-0.6) | +0.005 (+0.2) | **+0.074 (+3.2)*** | **-0.673 (-15.0)*** | 549 |
| alt | FAVOURABLE | -0.029 | -0.024 | +0.002 | +0.135 (+5.6)* | +0.140 (+3.7)* | 189 |
| *KRR1, truncated halo (k = 3), canonical* | *CENTRAL* | *-0.000* | *+0.237** | *+0.492** | *+0.766 (+16.6)** | *+0.063* | *810* |
| *KRR1, canonical* | *FAVOURABLE* | *+0.010* | *+0.010* | *+0.032* | *+0.163 (+6.5)** | *+0.155 (+4.0)** | *202* |

**In plain words.**
- **The improvement.** Rule 6's layout keeps the rest of the system's share outside R_3 instead of cutting the halo
  off. That closes most of the large-radius shortfall KRR1 found:
  - At the frozen central corner, 0.5-1.1 Mpc goes from 0.77 dex short to 0.07-0.08 dex short.
  - The three inner radius groups now sit within 1 sigma, against 7-12 sigma short before.
- **Why it still fails.**
  - The 0.5-1.1 Mpc group stays short by 3.1-3.4 sigma in the CENTRAL corner, 5.5-5.8 sigma in the FAVOURABLE corner and
    11.6-11.8 sigma uncorrected.
  - At the central corner the 1.3-2.7 Mpc group is over-predicted by 0.67 dex (15 sigma). The measured neighbours now
    carry full rule-6 halos out to turnaround, and their summed lensing overshoots the data there.
  - No corner passes chi^2: the best is 186 / 48.
  - The word does not depend on the 1.3-2.7 Mpc group: 0.5-1.1 Mpc fails in every corner by itself.
- **A caveat on the corners.** KRR1's FAVOURABLE corner was built to raise the outer model, which was then too low. With
  rule 6 the central corner is already too high at 1.3-2.7 Mpc. A corner that lowers the neighbour term was not in the
  frozen harness, and it cannot rescue 0.5-1.1 Mpc, which is short in every corner.

## Checks

- **KA-R0, reproduction.** The executed harness reproduces KRR1's committed CENTRAL chi^2 exactly (810.1056 / 811.7093,
  relative difference 0).
- **The layout's known answers:**
  - KA-R1, the law inside R_3: relative difference 0.
  - KA-R2, r_M: 1.1e-4.
  - KA-R3, the Milky Way's R_set: 99.49 / 99.45 kpc.
  - KA-R4, the share at turnaround: 4.4e-16.
- **Second route.** An independent SI quadrature (Sigma from the 3D layout, scipy) at 0.56, 0.76 and 1.04 Mpc: 1.480,
  0.943, 0.567 Msun/pc^2, against the harness's 1.480, 0.944, 0.567 (max 0.07 %).
- **Twin.** The same script reading `rgk1_layout_MUTATE.npz` (R_fold in place of R_3) fails KA-R3 (R_set 185.8 kpc) and
  prints NO VERDICT (`fbr1_g11a_MUTATE.out`).
- **No Lean.** This lane deposits nothing.

## Form B's gate table after this lane (P9 adopted; nothing re-adopted)

- **Unchanged:**
  - 9 PASSES: G1, G3, G4, G5, G6, G7, G9, G12, G14.
  - 6 FAILS: G0, G2, G8, G10, G11, G13.
  - G15 NOT DECIDED.
- G11a and G13a now carry rule-6, P9 grades, and both still FAIL.
- G8 turns on H3's criterion (the owner's) and H2 (open).
- The wide-binary gates G2 and G15 are Arm A's by construction. A PROPOSED wording is in `WB_SECTOR_MEMO.md`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
