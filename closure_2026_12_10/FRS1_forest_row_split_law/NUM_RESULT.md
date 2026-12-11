# FRS1 stage 1 numbers (criteria ea1b2927ea)

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Cold dark energy. Files: `frs1.py`, `frs1.out`, `frs1.json`, `frs1_num_MUTATE.out`, `frs1_num_MUTATE.json`, `run_frs1.txt`.

## Word

**NOT EVALUABLE** (frozen section 4: a mutation does not bite). M1 moves KA3's split value by 0.010169 against the
unmutated unrounded value (0.942435) and by 0.009733 against the printed 0.942. The frozen line is "more than 0.01".
Under the stricter reading (it must bite on both) M1 does not bite. The margin is 2e-4 either way.
Before the mutations, the known answers and the class table give **FOREST ROW HOLDS AT MATTER LEVEL (split law)**:
k* = 30 per Mpc, graded classes monotone. The lane word is NOT EVALUABLE as frozen.

## Known answers (all PASS)

- KA1: single-fluid arm, H1, X22's p = -0.5, 0, 0.5, 1, 1.5, 2, 3 on both footings (c_s,need 190.014 / 201.315 from X22's
  JSON). Every class and every printed value (z3 bin range, T^2(k5) z3/z2, R_sigma8, T^2(z0) at 0.1/1/10) matches
  `X22 .out` lines 58-64 and 68-74 as a string. Example: canonical p 3 UNDECIDED, 0.998/0.989, R 0.9953.
- KA2: delta_m(z 0) = 0.787089086 in both arms (record 0.787089). T^2 == 1 exactly (bitwise) in both harnesses, both arms,
  both variables.
- KA3: H2 E-host T^2(1 h/Mpc, z 0) single | split = 0.582 | 0.942 (mu 0.3149), 0.951 | 0.972 (1.00), 0.918 | 0.963
  (0.765), all equal to CTS1. Port check: max |port - QX7 solve_gen| = 0 and max |port - CTS1 SOLVE_S_SRC| = 0.
- KA4: k_c = 0.223419 per Mpc through jeans gives R_sigma8 0.568203 and T^2(z0) 0.6116 / 0.0000 / 0.0000 (X22: 0.5682;
  0.612/0.000/0.000).
- KA5: EdS, jeans 1e8, integrated to ln a = 25: rate 0.609545. The root of p(p+1/2) = 1.5 mu_+ is 0.609545
  (mu_+ 0.450878), diff 2.9e-9.
- KA6: control k_c 1e4: max |T^2 - 1| is 4.5e-7 (H1) and 5.6e-7 (H2), PASS in every arm and both variables.

## Class table (split arm, variable A; T^2(k5) z3/z2; worst bin z3/z2)

| k_c | H1 | H2 | graded | H1 T^2(k5) | H1 worst bin | H2 T^2(k5) | H2 worst bin | single A H1/H2 | split B H1/H2 |
|---|---|---|---|---|---|---|---|---|---|
| 0.3 | FAIL | FAIL | FAIL | 0.0128/0.0103 | 0.0132/0.0106 | 0.0024/0.0019 | 0.0025/0.0020 | F/F | F/F |
| 0.5 | FAIL | FAIL | FAIL | 0.0137/0.0111 | 0.0147/0.0119 | 0.0027/0.0021 | 0.0029/0.0024 | F/F | F/F |
| 0.7 | FAIL | FAIL | FAIL | 0.0150/0.0122 | 0.0171/0.0139 | 0.0031/0.0025 | 0.0037/0.0030 | F/F | F/F |
| 1 | FAIL | FAIL | FAIL | 0.0182/0.0148 | 0.0229/0.0188 | 0.0041/0.0033 | 0.0058/0.0048 | F/F | F/F |
| 1.5 | FAIL | FAIL | FAIL | 0.0271/0.0225 | 0.0407/0.0344 | 0.0076/0.0063 | 0.0137/0.0115 | F/F | F/F |
| 2 | FAIL | FAIL | FAIL | 0.0426/0.0362 | 0.0721/0.0627 | 0.0147/0.0124 | 0.0309/0.0268 | F/F | F/F |
| 3 | FAIL | FAIL | FAIL | 0.0991/0.0876 | 0.1769/0.1612 | 0.0480/0.0424 | 0.1054/0.0958 | F/F | F/F |
| 4 | FAIL | FAIL | FAIL | 0.1871/0.1710 | 0.3107/0.2916 | 0.1136/0.1036 | 0.2221/0.2082 | F/F | F/F |
| 5.67 | FAIL | FAIL | FAIL | 0.3594/0.3400 | 0.5131/0.4948 | 0.2687/0.2539 | 0.4263/0.4108 | F/F | F/F |
| 8 | FAIL | FAIL | FAIL | 0.5610/0.5436 | 0.6968/0.6832 | 0.4781/0.4631 | 0.6315/0.6189 | F/F | F/F |
| 10 | FAIL | FAIL | FAIL | 0.6788/0.6646 | 0.7883/0.7781 | 0.6106/0.5976 | 0.7392/0.7295 | F/F | F/F |
| 14.2 | FAIL | FAIL | FAIL | 0.8182/0.8093 | 0.8860/0.8801 | 0.7751/0.7665 | 0.8576/0.8518 | F/F | F/F |
| 20 | FAIL | FAIL | FAIL | 0.9018/0.8967 | 0.9400/0.9369 | 0.8771/0.8721 | 0.9246/0.9214 | F/F | U/U |
| 30 | UND | UND | UND | 0.9546/0.9521 | 0.9727/0.9712 | 0.9427/0.9403 | 0.9655/0.9640 | U/U | U/U |
| 1e4 (control) | PASS | PASS | PASS | 1.0000/1.0000 | 1.0000/1.0000 | 1.0000/1.0000 | 1.0000/1.0000 | P/P | P/P |

## k*

- Graded (split, A, worse of H1/H2): **30** (monotone). The grid's step from FAIL to not-FAIL lies between 20 and 30.
- H1 alone: 30; H2 alone: 30; single-fluid A: 30; split B: **20**; single-fluid B: 30 (all monotone).
- For information only, not graded: H2 with k = k_h x 0.65 (CTS1's CLASS h) also gives k* 30.

## Mutations (`frs1_num_MUTATE.*`, exit 1)

- M1 (baryon row given the carrier share): 0.942435 -> 0.932267. The move is 0.010169 against the unrounded value and
  0.009733 against the printed 0.942. **Does not bite** under the stricter reading. With M1, all three KA3 split values
  differ from CTS1 at 3 decimals (0.932, 0.967, 0.957).
- M2 (jeans without h): R_sigma8 0.421265 and T^2(z0, 0.1) 0.3388. KA4 fails, so M2 **bites**.
- M3 ((1 - jeans) in the split arm): every member's class equals the single-fluid arm's (0 differences, both harnesses,
  both variables), so M3 **bites**.

## Departures

- M1 is ambiguous: "KA3's 0.942" could mean the printed value or the computed one. The first mutate run compared only with
  the printed 0.942. After seeing that number, the check was made to print both comparisons and to bite only if both
  exceed 0.01 (the stricter reading). The outcome did not change. The other reading (unrounded) would bite by 1.7e-4 and
  would leave the word FOREST ROW HOLDS AT MATTER LEVEL. That choice belongs to the criteria, not to this run.
- KA1 was checked on all seven of X22's printed rows per footing (p -0.5 and 0.5 as well), not only p 0, 1, 1.5, 2, 3.
- H2 member h: k per Mpc = k_h x 0.674 (the frozen member h) in both harnesses. KA3 uses CTS1's own 1 h/Mpc = 0.65 per Mpc.
- KA6 was required on both variables, not only A.
- H1's start is X22's single segment from a_i 1e-3 to a = 1, with LSODA at X22's tolerances.

## Limits (as frozen)

Linear and matter level only. The band and the warm-relic line are imported: the LCDM-processed reference and the
LCDM-calibrated cut. Reading them on (B) is an extrapolation. The backgrounds are X22's and CTS1's. Both starts drop the
suppression accrued before the start. Only one family is tested (constant comoving k_c). Nothing here grades galaxies or
the flux. Stage 2 is not run.

## Flags

- The single-fluid arm with a constant k_c also FAILs up to k_c 20 (k* 30). The record's 5.67 to 14.2 came from X22's
  p = 3 trajectory, so it is not the threshold for this family in X22's own grower. The split arm sits between the
  single-fluid arm and dust. At large k_c, 1/(1 + jeans) and 1 - jeans agree to first order, so k* is the same in both arms.
- A hand check of k_c 5.67 in H1: jeans(k5) = 0.30 gives a growth exponent of about 0.90 for the split law, against 1 for
  dust. Over ln 250 that gives T^2 of about 0.34; the run gives 0.36. The size of the suppression is not an artefact.
