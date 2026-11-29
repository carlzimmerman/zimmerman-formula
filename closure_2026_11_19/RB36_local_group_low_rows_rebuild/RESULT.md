# RB36 RESULT: frozen re-grade of NGC 147 and IC 1613 (row 36), with the same input rules applied to every Local Group class

2026-11-19. TEST lane under `FROZEN_CRITERIA.md` (written before any script or number). Adopts nothing, relabels no lane,
changes no scorecard word. kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never
a particle. Footings canonical / alt, never pooled. Form B: no external field. Not committed (lane rules: no git actions).
Run: `OMP_NUM_THREADS=1 python3 -I rb36.py` (30 s) -> `rb36.out`, `rb36.json`; `--mutate` -> `rb36_MUTATE.*`.

## Lead

**Row 36 keeps a Local Group row (frozen rule).** Under the frozen rules (each dwarf's own SFH Upsilon_V, rotation through
the total line-of-sight second moment where the data favour it, all measured gas):

| object | RB2 Delta (R+2s) can / alt | RB36 primary Delta (R+2s) can / alt | word can / alt |
|---|---|---|---|
| NGC 147 | -0.560 (-0.339) / -0.590 (-0.373) | -0.164 (+0.032) / -0.196 (-0.002) | **NO LONGER LOW, FRAGILE / LOW, FRAGILE** |
| IC 1613 | -0.537 (-0.310) / -0.577 (-0.355) | -0.389 (-0.104) / -0.433 (-0.150) | **LOW, FRAGILE / LOW, FRAGILE** |

**The same rules are not free for form B.** Applied to every class, they lift everything by 0.07 to 0.15 dex:
MW classical goes from B CONSISTENT to **B FAILS HIGH on both footings** (+0.281 -> +0.355 canonical, interval
[+0.154, +0.596]; alt +0.241 -> +0.314); bright M31 deepens its FAILS HIGH (+0.273 -> +0.343 / +0.231 -> +0.301); LG
field tips to FAILS HIGH on canonical (+0.054 -> +0.142). Cassiopeia III leaves LOW on alt. So the rules move NGC 147
half out of row 36 and in exchange move row 35's high side further from B.

## What moved each object (shifts in dex, canonical; alt within 0.01)

**NGC 147 (+0.396 in all).** Kinematics carry most of it. Upsilon_V 1.17 (Weisz SFH, intermediate age; RB2 2.0) alone gives
+0.143 (the K = 0 bracket). Wheeler 2017's joint fit of Geha 2010's 520 stars (sigma 17.73, v_rot 17.05, ln B_rot 77.6)
gives sigma_tot = 21.4 km/s against RB2's 16.0: +0.25 more. The word flips back to LOW under three single brackets:
[M/H] -0.71 (-0.230), K = 0 (-0.417), and Geha's own V_rms inside 4', 19.1 +- 1.1 (-0.263). Geha's photometry (r_eff 2.03',
M_V -15.5, instead of Crnojevic's 6.7' / -16.57) helps (+0.08). The independent stellar-mass priors are heavier than the
SFH value: Geha's Chabrier ceiling Upsilon_V 2.26 gives -0.339 (LOW), Bell & de Jong (B-V)_0 0.76 gives 1.52 and -0.233
(LOW). So NGC 147 is out of LOW only with the SFH mass-to-light ratio AND the full-extent rotation.

**IC 1613 (+0.148 in all).** Upsilon_V 0.66 (SFH; RB2 2.0) and the gas the same principle requires (1.33 x 6.1e7 Msun HI
from the LVD flux, 0.30 inside r_1/2: 2.4e7 against 3.1e7 of stars) together give +0.129 (the K = 0 bracket); the gas
fraction alone swings it from +0.204 (f 0.15) to +0.088 (f 0.50). The rotation term adds only +0.02 (Wheeler's v_rot 4.99 +3.96 -6.57 is barely detected; sigma_tot 11.02, which reproduces
Kirby 2014's 10.8, KA3). Only one single bracket flips it: K = 1 (R+2s +0.101), and that mostly through the larger error
the poorly measured v_rot brings (s 0.223). Gas fraction 0.15 gives -0.333 (still LOW). The independent SED mass (Zhang 2012
via Oh 2015, 3.1e7 Msun at 731 kpc, Upsilon_V 0.33) gives -0.312, still LOW; Oh's kinematic stellar mass (2.1e7) just
reaches R+2s +0.004. **The HI says lower, not higher:** Oh 2015's asymmetric-drift-corrected rotation (16.9 km/s at 2.71 kpc,
i 48 deg) read at r_1/2 = 1.92 kpc gives Delta -0.79 (solid body) to -0.50 (flat); at i 39 deg -0.65 to -0.35. The
gas-dynamical reading does not rescue IC 1613; it deepens the shortfall unless the curve is flat and the inclination low.

**Which input matters most:** for NGC 147, the rotation (Wheeler's sigma_tot); for IC 1613, Upsilon_V, cut back by the gas
that the same principle requires. RT36's IC 1613 central reading (+0.21 for Upsilon 0.8, gas -0.03) understated the gas:
its 0.35 x M_gas was added to the Plummer total, so only half of it sat inside r_1/2.

## External field (read only, 1D actual-field approximation)

NGC 147 (e 0.17 / 0.14 a0): RB2 inputs -0.466 / -0.501; RB36 inputs -0.035 / -0.073 (R+2s +0.16 / +0.12). IC 1613 (e 0.056 /
0.050 a0): RB2 inputs -0.432 / -0.473; RB36 inputs -0.249 / -0.295 (R+2s +0.036 / -0.012). With the new inputs the law with
its field would clear NGC 147 and roughly IC 1613; form B has no field, so this is not B's reading.

## Classes (XF1's C2, B's primary cut), RB2 -> RB36

| class | canonical | alt |
|---|---|---|
| MW classical (8) | +0.281 CONSISTENT -> +0.355 [+0.154, +0.596] **FAILS HIGH** | +0.241 CONSISTENT -> +0.314 **FAILS HIGH** |
| bright M31 (25) | +0.273 FAILS HIGH -> +0.343 FAILS HIGH | +0.231 -> +0.301 FAILS HIGH |
| M31 dE (3) | -0.080 -> +0.072 CONSISTENT | -0.107 -> +0.043 CONSISTENT |
| LG field (13) | +0.054 CONSISTENT -> +0.142 **FAILS HIGH** | +0.017 -> +0.107 CONSISTENT |
| MW ultra-faint (31, rule U only) | +0.634 -> +0.657 FAILS HIGH | +0.592 -> +0.615 FAILS HIGH |
| M31 others (5) | +0.681 -> +0.708 FAILS HIGH | +0.632 -> +0.659 CONSISTENT |

The corners (all brackets toward / away from the law) do not restore MW classical's CONSISTENT (+0.300 / +0.322).
Most of the classical shift is Upsilon: Fornax 1.02, Leo I 0.81, Carina 1.03 (young populations) lift those three by
0.15 to 0.22; only Draco passes the rotation gate (ln B_rot 1.99). Andromeda II, which RB2 had at -0.113, moves to +0.283
from its strong rotation (v 11.4 vs sigma 8.0, ln B_rot 70).

LOW rows of all dSph rows: RB2 canonical Crater II, NGC 147, IC 1613 (alt + Cassiopeia III); RB36 canonical Crater II,
IC 1613 (alt + NGC 147).

## Known answers and MUTATE

KA1 PASS: with Upsilon 2, K 0, no gas, RB2's 178 per-system primary Delta and sd reproduced to 2e-16, class medians exactly.
KA2 PASS: CFG827's SFH Upsilon_V (NGC 147 1.1713, IC 1613 0.6571) to 0. KA3 PASS: IC 1613 sigma_tot 11.02 vs Kirby 10.8.
M2 BITES (RB36 path at RB2 inputs equals RB2 to 0). M1 BITES weakly: shuffling v_rot within the gate set moves NGC 147 by
-0.012 / -0.013 (it drew 16.25 for 17.05); it shows the rotation term is live, not that it is large under shuffles.

Hand estimate (frozen): IC 1613 leaves LOW: **MISS** (the gas). NGC 147 leaves LOW only through rotation, FRAGILE:
**HIT** on canonical, **MISS** on alt (R+2s -0.002). Classes up 0.05 to 0.1 dex: **HIT** (+0.07). Bright M31 FAILS HIGH
deepens: **HIT**. MW classical stays CONSISTENT or tips: tips (**HIT** on the stated alternative).

## Row 36 (frozen rule, section 3)

Both objects would have to read NO LONGER LOW (not FRAGILE) on both footings. They do not: NGC 147 reads NO LONGER LOW,
FRAGILE / LOW, FRAGILE and IC 1613 LOW, FRAGILE on both. **Row 36 does not shrink to DF2 / DF4.** IC 1613 stays a low row
on stars and gets lower on gas; NGC 147 sits at the 2 sigma line (R+2s +0.03 / -0.00) and depends on its rotation reading.

## Inputs and sources

`inputs/wheeler2017_table1.csv`: Wheeler et al. 2017 (arXiv 1511.01095) Table 1, transcribed from the PDF text today.
Geha et al. 2010 (arXiv 0911.3654) Tables 1 and 3: V_rms 19.1 +- 1.1 inside 4', <sigma> 16 +- 1, v_max 17 +- 2, (B-V)_0 0.76,
[Fe/H] -1.1, r_eff 2.03', M_V -15.5 at 675 kpc, Chabrier M/L_B,max 2.5. Oh et al. 2015 (arXiv 1502.01281) Tables 1 and 2:
IC 1613 i 48, R_max 2.71 kpc, V_max 16.9, M_gas 5.93e7, M*_KIN 1.94e7, M*_SED 2.88e7 (Zhang 2012), at 0.7 Mpc. Read et al.
2016 for i 39. Weisz et al. 2014 SFHs and E-MILES SSPs from disk through CFG827's code. LVD (Pace 2024) rows as in RB2.
Bell & de Jong 2001 coefficients from memory, PROVISIONAL (used only in a reported prior).

## Limits

Spherical equilibrium Plummer dwarfs; the Wolf estimator; gas as spherical mass with a frozen enclosed fraction (no
measured HI profile used); Wheeler's v_rot is at 90 % of the data's extent and not de-projected; one [M/H] for the SFH
conversion; the 1D EFE is an approximation. The HI rotation check reads a table value, not the curve. Literature numbers
transcribed by this lane, not independently re-measured.

kappa = 1/2 FITTED; not theory closed. Relabels nothing.
