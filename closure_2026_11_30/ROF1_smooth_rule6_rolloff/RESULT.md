# ROF1 RESULT: a smooth roll-off in place of rule 6's wall at R_3

Criteria `CRITERIA.md` (sha256 1a44876023..., frozen 2026-11-30T03:19:18Z, committed alone as 7cdfd3c687 before any
script or number). Amendments A1, A2 (before any KiDS number) and A3 (POST HOC) in `AMENDMENTS.md`. TEST lane, not
blind. Footings canonical / alt, never pooled. Kappa = 1/2 and 5.41 FITTED. Cold dark energy is a gravitating field
component, never a particle. Rule 6 stays ADOPTED. Adopts nothing. Nothing here says the data favour the framework.

## The words

| key | canonical | alt |
|---|---|---|
| K1, smooth step in ln(r / R_3), width w | **CANNOT REACH 0.49** (max 0.145) | **CANNOT REACH 0.49** (max 0.141) |
| K2, continuous caustic count through R_3, R_2, R_1, R_ta | **CANNOT REACH 0.49** (max 0.158) | **CANNOT REACH 0.49** (max 0.148) |
| K3, smooth speed cut on v_L / v* | **CANNOT REACH 0.49** (0.139) | **CANNOT REACH 0.49** (0.139) |

**Lane word: NO SMOOTH KEY.** No fitted width exists, so no new constant is introduced.

Said plainly: in the family frozen here (the law's own density inside R_3, faded smoothly beyond it, with the share X
kept at turnaround as the adopted layout keeps it), the early-type KiDS outer-to-inner ratio stays between 0.06 and
0.16 for every width on both footings. The target is 0.487 +- 0.071. Widening the roll-off lifts the inner band as much
as the outer, then the share runs out (A3, post hoc): the readout's outer band, 0.4 to 3 Mpc, needs several times more
cold mass than the share holds. SPARC and the Milky Way to 82 kpc stay at the law for K1 and K2 by construction. A smooth
replacement for the wall that hits 0.49 would have to change the amount of cold mass, not where the wall sits.

## G1: early-type KiDS, primary design, noiseless R_ext (RGK1's KO2 chain); data 0.487, s_tot 0.071

| member | canonical early (d) | canonical late (d) | alt early (d) | alt late (d) |
|---|---|---|---|---|
| A (w -> 0, the adopted layout) | 0.1388 (+4.92) | 0.1402 (+0.75) | 0.1387 (+4.92) | 0.1396 (+0.75) |
| K1 w 0.25 | 0.1425 (+4.87) | 0.1423 (+0.74) | 0.1405 (+4.89) | 0.1392 (+0.75) |
| K1 w 0.5 | 0.1446 (+4.84) | 0.1404 (+0.75) | 0.1381 (+4.93) | 0.1324 (+0.79) |
| K1 w 1 | 0.1440 (+4.85) | 0.1341 (+0.78) | 0.1268 (+5.09) | 0.1164 (+0.88) |
| K1 w 2 (holds the whole share in law form: the w -> infinity limit, A2) | 0.1095 (+5.33) | 0.0952 (+0.99) | 0.0611 (+6.02) | 0.0549 (+1.22) |
| K2 w 0.5 | 0.1402 (+4.90) | 0.1412 (+0.74) | 0.1395 (+4.91) | 0.1396 (+0.75) |
| K2 w 1 | 0.1426 (+4.86) | 0.1416 (+0.74) | 0.1397 (+4.91) | 0.1375 (+0.76) |
| K2 w 2 | 0.1581 (+4.65) | 0.1516 (+0.69) | 0.1479 (+4.79) | 0.1405 (+0.75) |
| K3 w 0.3 | 0.1389 (+4.92) | 0.1402 (+0.75) | 0.1387 (+4.92) | 0.1396 (+0.75) |
| K3 w -> infinity (sigma 1/2) | 0.1387 (+4.92) | 0.1401 (+0.75) | 0.1386 (+4.92) | 0.1399 (+0.75) |

Untied B3 design (data early 0.739 +- 0.115, late 1.071 +- 0.199): every member 0.22 to 0.39, d +3.0 to +4.3.
Secondary design: 0.02 to 0.06. All per-design numbers in `rof1_grade_gridK1.out`.

## G2: SPARC and the Milky Way to 82 kpc (`rof1_light_grid.out`)

- SPARC (175 galaxies, every point, mass-to-light 0.5 / 0.3 / 0.8): max |delta log g| = 0 for every K1 and K2 member
  (no galaxy reaches R_3; worst last radius 0.767 / 0.809 / 0.727 of R_3), so the rms 0.0560 / 0.0558 is unchanged.
  K3: 0.0021 / 0.0008 at w 0.3 (passes); 0.12 / 0.13 at w -> infinity (fails).
- Milky Way 1-82 kpc: K1, K2 0 exactly (R_3 99.5 / 99.4 kpc; 85.3 at M_b -0.2 dex); K3 0.0002 at w 0.3, 0.047 / 0.030
  at w -> infinity.

## G3

- (i) Row 12 late types, primary: every member stays LAYOUT CONSISTENT (d +0.69 to +1.22); untied B3 stays above
  2 s_tot (FRAGILE flag unchanged). Early types stay LAYOUT MISSES (data above) for every member.
- (ii) Milky Way mass against layout A at 100-250 kpc: K1 w <= 1 and K2 within 0.019 dex (RSC1's 0.02 line); K1 w 2
  reaches +0.034 dex (alt, 250 kpc); K3 w -> infinity +0.046 dex at 100 kpc. Reported only (no key hit G1).
- (iii) Rows 11, 13, 21, 22, 24, 25, 39-41 not re-run (OPEN), as frozen.

## G4 forest: NOT EVALUABLE (scaling only, not a grade)

Equivalent sharp settled radius holding the same law-form charge at forest halos (log M_b 8-10, z 2.2-4.4), against
XJ1's table: A 0.40-0.50 R_fold (0.58 / 0.79, XJ1's own line); K1 w 0.25 0.56-0.70 (up to 1.5 / 2.2); w 0.5 0.80-1.00
(up to 3.7 / 5.3, LIKELY FAILS on alt); w >= 1 above 1.8 R_fold (LIKELY FAILS both); K2 w <= 1 up to 2.9 / 4.0; K2 w 2
LIKELY FAILS. So even widths that move R_ext by under 0.01 already press on the forest.

## G5 charge

Total cold mass at r_ta = X (59.49 / 59.50 M_b) for every finite-width member (KA-Q, 1e-16). Law-form charge needed,
in units of the adopted layout's C_law(R_3) (Milky Way / log M_b 10.8 z 0.25): K1 w 0.25 1.41, w 0.5 2.03, w 1 4.4,
w 2 6.3 / 7.5 (canonical; alt within 10 %); K2 w 0.5 1.18, w 1 1.55, w 2 3.8-4.1. CSD1's clock delivers 1-12 % of
C_law(R_3) already, so every K1 / K2 member needs more charge transport than the adopted layout, which is itself
unsupplied. K3 needs less (0.5-1.0).

## Known answers and twins

- KA-L1 PASS (R_3 99.48 / 99.43, R_fold 185.81 / 185.78 kpc); KA-L2 PASS (2.8e-15).
- KA-W0 PASS: the roll-off at w = 1e-6 equals layout A to 5.5e-7; through the chain layout A reproduces RGK1's
  `rgk1_ko2B_A_c.json` noiseless R exactly (0.0e+00): 0.1402 / 0.1388, 0.1396 / 0.1387.
- KA-WINF PASS (2.6e-7); KO2's KA-B4 PASS (the law planted everywhere returns 1.0); KA-B1, B1b, B2a, K2a, K3, B5, Q
  PASS; 18 of 18 and 15 of 15 checks in the two runs. KA-SP PASS (0.0e+00 against `xj1_contain.json`). KA-N on the
  confirmation run's layouts: not run, since no width was fitted (no confirmation run).
- MT1 (inverted step) bites: SPARC max |delta log g| 1.03-1.12, Milky Way 0.94-1.08. MT2 (R_1 for R_3) bites: KA-L1
  FAILS (R_set 185.8 kpc), no word printed (`rof1_layout_MUTATE.out`).
- Lean: `ROF1.lean` 9 theorems, exit 0; `ROF1_MUTATE.lean` 9 errors, exit 1.

## Priors against outcome

K1 reaches 65 %: it did not. K2 like K1 80 %: yes. K3 CANNOT REACH 95 %: yes; K3 breaks G2 40 %: only in its
w -> infinity limit. G2 holds for K1 / K2 97 %: yes. Lane word NO SMOOTH KEY 40 %: it is.

## Limits

- One family: the share kept at turnaround and the law's own density shape. A roll-off that adds cold mass beyond the
  share, or keys on type, environment or age (K4, K5), is outside it and untested.
- The readout is RGK1's (A3's convention 4 G DeltaSigma = G M(<R) / R^2, catalogued masses, spherical isolated halos).
- Width grids are coarse (4 / 3 / 2 points); A3's argument says no finer grid can reach 0.49 inside this family, but
  that argument is post hoc.
- Compute: two processes, one thread, nice 10; 6083 s and 6119 s wall.

## Files

`CRITERIA.md`, `CRITERIA_SHA256.txt`, `AMENDMENTS.md`, `rof1_roll.py`, `rof1_layout.py` (+ `.npz/.json/.out`,
`_MUTATE`), `rof1_ko2.py`, `rof1_ko2_gridK1.*`, `rof1_ko2_gridK2K3.*`, `rof1_ko2_codetest.*` (code-path test, never
graded), `rof1_light.py`, `rof1_light_grid.*`, `rof1_grade.py`, `rof1_grade_gridK1.*`, `ROF1.lean`, `ROF1_MUTATE.lean`,
`compile.txt`, `compile_MUTATE.txt`, `run_commands.txt`, `logs/`.

Kappa = 1/2 and 5.41 FITTED. Rule 6 stays ADOPTED. Adopts nothing.
