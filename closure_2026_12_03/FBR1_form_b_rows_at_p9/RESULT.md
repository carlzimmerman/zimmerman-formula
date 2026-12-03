# FBR1 RESULT: form B's open gate rows at the adopted stiffness P9, with rule 6

2026-12-03. Criteria `FROZEN_CRITERIA.md` were committed alone first (origin def8bb4cd9; local 0649e68bee; an empty duplicate 6e5f595e33 also sits on origin). Departure D1 (`DEPARTURES.md`): the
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
| G8b (H2) at mu_K = 0 (v3s / P0, superseded) | STEP 1 MET | STEP 1 MET | A1: V3X's W4c(b) spectrum on a 16 / 20 / 24 ladder. The 20 -> 24 change is 2.3 % / 2.3 % (< 5 %). Every omega^2 > 0, both matrices positive definite, precision holds. Only the tensor-speed line misses, by 1.1e-10 / 1.2e-10 (reported, a speed). The noscreen twin bites (omega^2 < 0). `fbr1_h2_ladder.out` |
| G0b at P9 | FAILS AT P9 TOO | FAILS AT P9 TOO | A3, `G0B_AT_P9.md`: JCL1's obstruction is independent of the stiffness. Its 'one length' result (the Jeans wavenumber = mu_K) is checked at P9 by D2 |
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
  - At the central corner the 1.3-2.7 Mpc group is over-predicted by 0.67 dex (15 sigma). The measured-neighbour term
    (a1) drives that in the weighted fit: with the two-halo term in its place, the same group reads 0.14 dex short.
    The audit below finds part of a1 double-counted under rule 5.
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

## The audit of G11a's mass budget (AMENDMENT A2; departure D3)

The audit was committed alone first (93731f679c). Script `fbr1_g11a_audit.py` -> `fbr1_g11a_audit.out` / `.json`; the
sign diagnostic is `fbr1_g11a_audit_diag.py`.

| check | canonical | alt |
|---|---|---|
| 1. mean density | CLEAN: a1 uses excess counts (real minus background); a uniform sheet gives ESD / Sigma 1.1e-3, the harness's own derivative error (D3) | CLEAN |
| 2. counted twice inside the lens's turnaround sphere | **MATERIAL** | **MATERIAL** |
| 3. cold mass inside r_ta / the region's charge (bins 1-4) | -4.68, -1.44, -0.11, 0.94 | the same |

**What check 2 found.**
- The reference layout's cold mass X M_b is the whole turnaround halo's charge (SRH1 line 4). Under rule 5 the
  excess neighbours inside the lens's r_ta (0.69-1.41 Mpc) are part of that charge.
- KRR1's a1 nevertheless gives each of them its own rule-6 halo. Their net excess there is negative, because B21's
  lenses are isolated, so the stack subtracts 5.68, 2.44, 1.11 and 0.06 times the lens's own cold charge inside its
  turnaround sphere.
- The rule's fix: neighbours inside r_ta carry their baryons only. It moves the CENTRAL fit by +0.013 to +0.356 dex.
  The materiality line is 0.02.
- Checks: the reproduction at zero exclusion is exact; the doubled-count twin doubles the fraction; a direct summation
  agrees to 0.
- The same convention (lens and neighbours each with layout A) is in RGK1's re-grade of scorecard rows 12 and 13.
  That is noted here and not re-graded.

**G11a after the rule's own fix: FAILS / FAILS, every R_3 variant.**

| footing | CENTRAL: 0.08-0.13 / 0.15-0.25 / 0.28-0.45 / 0.5-1.1 / 1.3-2.7 Mpc | chi^2 / 48 |
|---|---|---|
| canonical | +0.036 / +0.028 / +0.052 / **+0.142 (+6.2 sigma)** / **-0.316 (-8.6 sigma)** | 319 |
| alt | -0.003 / +0.009 / +0.043 / **+0.139 (+6.0 sigma)** / **-0.317 (-8.6 sigma)** | 317 |

- With the double count removed, 0.5-1.1 Mpc is short by 0.14 dex. Every corner now agrees on that: 0.135-0.145 dex,
  5.5-6.3 sigma. The earlier 0.077 dex was partly the double count.
- 1.3-2.7 Mpc stays over by 0.32 dex at the central corner.
- The favourable corner, which uses the two-halo term and no a1, is unchanged (chi^2 186-196).
- **G11a stands as FAILS, now on a mass budget that counts each region once.**

## Scorecard rows 12 and 13 re-graded with the audit's fix (AMENDMENT A4; D4). Information only

A4 was committed alone first (8ef7675095). Copies of RGK1's scripts are generated with asserted substitutions
(`make_fbr1_r1213.py`, with diffs). The fix: lens-neighbour pairs at d < r_ta(lens) carry their baryons only.

**The adopted scorecard words cannot move: rows 12 and 13 stay NO POWER / NO POWER.** Both rest on frozen known
answers that failed (KO2's KA-3b; ONE1's kernel KA-N), and the neighbour convention enters neither. What moves is what
RGK1 reported beside them.

**Checks:**
- The KO2 cache rebuild equals RGK1's committed rerun with 0 differences (D4).
- With the fix off, both chains reproduce RGK1's committed outputs with 0 deviation; so does the row-12 null twin
  (r_ta x 0).
- KA-X1 (the baryon point = pi) passes.
- The r_ta second route agrees (stored x_ta is where the cold mass reaches X, to 2.6e-12; `fbr1_rta_check.out`).
- Pairs inside r_ta (real + shuffles): row 12 4.05 M of 78.4 M; row 13 1.07 M of 18.3 M (canonical), 1.07 M of
  19.3 M (alt).

**Row 12** (RGK1's reported comparison; word rule |d| <= 2 consistent; d in s_tot; `fbr1_r12_grade.out`):

| type, design | canonical: committed -> fixed | alt: committed -> fixed | word moves? |
|---|---|---|---|
| late, primary | CONSISTENT, d +0.75 -> **MISSES (data above), d +2.80** (R_pred 0.140 -> -0.235) | CONSISTENT, +0.75 -> **MISSES, +2.85** (0.140 -> -0.243) | **YES, both footings** |
| late, untied | MISSES, +3.52 -> MISSES, +3.24 | the same | no |
| early, primary | MISSES, +4.92 -> MISSES, +13.92 | MISSES, +4.92 -> MISSES, +14.19 | no (further away) |
| early, untied | MISSES, +3.16 -> MISSES, +3.30 | MISSES, +3.17 -> MISSES, +3.30 | no |

R_pred is a fitted amplitude of the design's outer-field template, so it can be negative.

**Row 13** (RGK1's post hoc A1 label; `fbr1_r13_grade.out`):

| footing | committed: z all / late / early / type diff, chi^2 | fixed | label | word |
|---|---|---|---|---|
| canonical | +0.210 / -1.128 / +0.670 / +1.259, 0.91 | +0.593 / -1.297 / +1.108 / +1.574, 2.11 | PASSES -> **PASSES** | READING UNCHANGED -> **READING UNCHANGED, FRAGILE (k = 1)** |
| alt | +0.698 / -1.025 / +1.113 / +1.308, 1.36 | +1.051 / -1.188 / +1.523 / +1.605, 2.69 | PASSES -> **PASSES** | FRAGILE (k = 1) -> the same |

**For the owner's dated decision (erratum material, nothing changed here):**
- Row 12's reported late-type comparison in the primary design reads MISSES on both footings once each region is
  counted once.
- Row 13's post hoc label holds, now FRAGILE on canonical as well as alt.
- Neither adopted word (NO POWER, NO POWER) moves.

## Candidate not run: the outer cluster shear computed under rule 6

Ill-posed. Clusters are faster than v*(z), so rule 6 keeps the reference layout at every radius. That is the layout
row 20 was graded with (SWA1 row 20). The record already has the share out to turnaround (a third of the miss closed,
still FAILS) and "no mu_K fixes it" (V3S final verdict, S4).

## Form B's gate table after this lane (P9 adopted; nothing re-adopted)

- **Unchanged:**
  - 9 PASSES: G1, G3, G4, G5, G6, G7, G9, G12, G14.
  - 6 FAILS: G0, G2, G8, G10, G11, G13.
  - G15 NOT DECIDED.
- G11a and G13a now carry rule-6, P9 grades, and both still FAIL.
- G8 turns on H3's criterion (the owner's) and H2 (open).
- The wide-binary gates G2 and G15 are Arm A's by construction. A PROPOSED wording is in `WB_SECTOR_MEMO.md`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
