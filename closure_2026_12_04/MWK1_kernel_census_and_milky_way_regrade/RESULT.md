# MWK1 RESULT: which kernel each of form B's gate rows used, and the Gaia DR4 Milky Way rows re-graded with form B's own law

**POST HOC, information only.** The sealed predictions (CFG553) and every registered or lane label are unchanged; this
lane changes no word in any other file. The coordinating session and the owner decide what is recorded. The Milky Way
curve and vertical force are self-built by this project and are not independent of the theory's author. kappa = 1/2
and the share 5.41 are FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

Commits: criteria 8156301d95 (alone); code 77a00a93d6; calibration and departure D1 75300a2361; swap, twin and
re-grade 2fc97d6dc3. Outputs: `mwk1_calib.out`, `mwk1_calib_kzd1.out`, `mwk1_rows_{mono,simple,nu10}.out`,
`kzd1_rerun_{mono,simple,nu10}/kzd1_dr4.out`, `mwk1_regrade.out`.

## Words

- **Record: THE MILKY WAY ROWS HOLD WITH FORM B'S OWN LAW.** Every re-graded word holds with nu_simple on both footings.
- **G12 (Gaia DR4 Milky Way curve): PASSES -> PASSES** on both footings with nu_simple (no MWB1 row EXCLUDED; LFL1 LEVEL).
- The twin misses the frozen 3x rule on five canonical numbers (below). By criteria section 5 the canonical LFL1, KDR4 and
  KZD1 words are therefore printed **WORD HOLDS (twin failed)**.

## 1. Census (stage 0)

The full table, with file:line for every row, is criteria section 1. In short:

| kernel | rows |
|---|---|
| nu_simple, or the v3s action W whose isolated static limit is exactly g^2/(a0 + g) = g_N | G1, G2 (form B's number), G3, G5 (A test), G6, G10a-d, G11a, G11c, G13a, R21, R36, RKZ |
| none (structure, data fit, carried word) | G0, G4, G7, G8, G9, G11b, G13b-d, G14, G15's label |
| **nu_mono** | **every Milky Way row**: CFG553 RM-v (`cfg553_predict.py:124`), RM-phi and PD (`cfg516_mw.py:197`, `cfg514_directional.py:197`), and through them MWB1, LFL1, KDR4 (`kdr4_scan.py:53`), KZD1, DR4MJ1, MWD1. Also G2's registered band and G15's anchor (Arm A, `aqual_efe_full_solve_2026.py:138-141`), which is not form B's prediction |

CFG553's own settings say it: `"kernel": "nu_mono 1/(1-exp(-sqrt y))"`.

## 2. Calibration (nu_mono, before any swap)

| row | result |
|---|---|
| C0 sealed tables | PASS: RM-v, RM-phi, PD (8 variants, P1 / P2 / P5, every band) and KZD1's predictions rebuilt exactly (max rel dev 0) |
| LFL1 | PASS: 7.72 (s 1.025) / 7.01 (0.988), halo 7.24, Delta -0.48 / +0.23, scalar bands, labels |
| MWB1, G12 | PASS: every row NOT DIAGNOSTIC; G12 PASSES |
| KDR4 | PASS: envelopes 0.4675-0.7350 / 0.3875-0.6075 and every mix's kappa_best, 68 % and chi2 equal |
| KZD1 | the route in criteria section 3 FAILED the vector's printed digit (chi2 2.935 against 3.0). D1: KZD1's own main re-run on its raw rows, read only, with output in this lane. PASS: labels, primary detail, headline, grid and systematics equal (max rel dev 0) |
| DR4MJ1 J3, J4 | PASS: Deltas and raw ln BF to 4 decimals, words |
| MWD1 | PASS: final words, Delta -0.43 / +1.62, the 19 FRAGILE Deltas and words, random-only word |

## 3. Re-grade: published (nu_mono) against nu_simple, same disc construction

| row | footing | published | nu_simple | word |
|---|---|---|---|---|
| LFL1 vector | canonical | chi2 7.72, Delta -0.48, LEVEL | chi2 8.43 (s 0.983), Delta -1.19, LEVEL | HOLDS (twin failed) |
| LFL1 vector | alt | 7.01, +0.23, LEVEL | 7.09 (s 0.953), +0.16, LEVEL | HOLDS |
| LFL1 P2_Vc_R0 / P2_V20 band | canonical | 217.6-234.7 / 193.9-204.8, LEVEL | 220.1-237.7 / 194.7-205.7, LEVEL | HOLDS (twin failed) |
| LFL1 P2_Vc_R0 / P2_V20 band | alt | 222.9-240.0 / 200.9-212.0, LEVEL | 225.1-242.8 / 201.5-212.8, LEVEL | HOLDS |
| MWB1 (5 rows) | both | NOT DIAGNOSTIC | NOT DIAGNOSTIC | HOLDS |
| G12 | both | PASSES | PASSES | HOLDS |
| KDR4 | canonical | envelope 0.4675-0.7350; B1_s1 0.580 (a0 1.086e-10) | 0.4800-0.7400; 0.5925 (1.109e-10) | HOLDS (twin failed): 1/2 and 0.551 inside |
| KDR4 | alt | 0.3875-0.6075; 0.4825 (1.090e-10) | 0.3975-0.6125; 0.4900 (1.107e-10) | HOLDS |
| KZD1 vector (9 cells) | canonical | chi2 RM-v 2.98, Delta -0.46 | 2.85, -0.33 | HOLDS (twin failed): NO VERDICT for form B, LEVEL |
| KZD1 vector | alt | 2.93, -0.41 | 2.84, -0.32 | HOLDS |
| KZD1 K_z(R0, 1.1) RM-v | canonical / alt | 68.2-79.9 / 69.7-81.4 | 68.9-80.7 / 70.3-82.2 | scalars HOLD (all NO VERDICT / LEVEL) |
| KZD1 headline H (RM-v band) | canonical / alt | 1.202-1.205 / 1.212-1.216 | 1.207-1.209 / 1.217-1.220 | HOLDS: LEVEL |
| DR4MJ1 J3 | canonical | Delta +1.34..+1.88 | +0.93..+1.64 | HOLDS: LEVEL |
| DR4MJ1 J3 | alt | +3.05..+3.06 | +3.21..+3.37 | HOLDS: LEVEL |
| DR4MJ1 J4 | canonical | -5.15..-5.58 | -4.01..-4.13 | HOLDS: LEVEL |
| DR4MJ1 J4 | alt | +0.34..+0.66 | +1.22..+1.42 | HOLDS: LEVEL |
| MWD1 design B | canonical | NO VERDICT (DISTANCE SCALE); as computed LEVEL (Delta -0.43); FRAGILE via gspphot (-11.24) | Delta -2.27; FRAGILE via gspphot (-15.70) **and wedge45 (-9.87)** | HOLDS |
| MWD1 design B | alt | NO VERDICT (DISTANCE SCALE); LEVEL (+1.62); not FRAGILE | +1.38; not FRAGILE (gspphot +2.34 -> -0.36) | HOLDS |

Every row: **WORD HOLDS**. No row changed its word. No row is NOT RE-GRADED (KZD1 is re-graded through D1).
Not re-graded inside rows, as stated in advance: DR4MJ1's mock-calibrated odds (mocks not re-run); MWD1's G1' and G2'
(kernel-free pipeline gates, carried).

## 4. Twin (nu_10, the n = 10 member of nu_simple's family)

- Direction, both footings: as expected. V_c(R0) bands fall by 33-38 km/s; K_z(R0, 1.1) bands fall for RM-v, RM-phi and
  PD; kappa_best rises.
- Words, both footings: LFL1 vector -> PREDICTED HALO PREFERRED (Delta -29.7 / -23.2); MWB1 slopes -> FRAMEWORK-EXCLUDED;
  G12 -> FAILS; DR4MJ1 J3 and J4 -> PREDICTED HALO PREFERRED; MWD1 as computed -> PREDICTED HALO PREFERRED. KDR4 canonical
  -> 1/2 OUTSIDE. KZD1's words do not move (its errors are too wide).
- 3x rule: met on every moved number on alt. **Not met on five canonical numbers:**
  - LFL1 s_best: +0.080 against -0.042 (nu_10 hits the census bound 1.105);
  - KDR4 kappa_best: +0.030 against +0.0125;
  - KZD1 chi2 RM-v and both Deltas: 0.29 against 0.13.
  The twin bites on these numbers in the expected direction, but by 1.9-2.4x, not 3x.

## 5. Read plainly

- Form B's own kernel lifts the record's Milky Way curve. RM-v at s = 1 rises by 3.7 km/s at 5 kpc and 0.5 km/s at
  27 kpc (canonical), so the curve declines a little more steeply. The fit then moves to a lower baryon scale (s 1.025 ->
  0.983) and a slightly higher a0 (KDR4 kappa_best rises 0.0125 / 0.0075). That runs against the naive expectation
  that a larger nu lowers a0: the shape change, not the level, drives it.
- Canonical moves toward the predicted halo (LFL1 Delta -0.48 -> -1.19; MWD1 -0.43 -> -2.27; J3 down by 0.24-0.41). Alt
  barely moves. Every |Delta| stays far from the 9 a word needs.
- MWD1 canonical's wedge-45 bracket now reads PREDICTED HALO PREFERRED (-9.87) beside GSP-Phot (-15.70). The word stays
  NO VERDICT (DISTANCE SCALE), FRAGILE.

## 6. Looked wrong in the record (report only)

- The Milky Way rows are the only form B rows built with nu_mono. CFG553 says so in its settings, but form B's adopted
  law is nu_simple, and MWR1 found the same thing today. No word moves, but the record's Milky Way numbers are not form
  B's law.
- G2's band and G15's law-first anchor come from nu_mono (Arm A), yet ARA3 grades form B against that band. A band
  built on the simple kernel was never registered. Form B's G2 number is screened, so G2 still FAILS under either kernel.
- KZD1's stored vector cannot be rebuilt from `kzd1_dr4.json` alone: the bootstrap covariance is not stored. DR4MJ1's
  covariance route gives chi2 2.935 against KZD1's 2.982. That is DR4MJ1's construction, and it is reproduced exactly.
- KZD1 RESULT prints "RM-v 1.202-1.216" for H. The stored bands are 1.2016-1.2045 (canonical) and 1.2121-1.2157 (alt),
  so the printed range spans both footings.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
