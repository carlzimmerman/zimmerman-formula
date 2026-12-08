# RKZ4 FROZEN CRITERIA: the radial profile of the Milky Way's vertical force at 1.1 kpc

Written 2026-12-08 at about 00:12 UTC (clock read first) and committed alone, before any code of this lane exists and
before any of its numbers is computed. Opened under the owner's "keep all lanes cranking" and "we gotta figure this out
bro.." (about 00:05 UTC). kappa = 1/2 FITTED. Canonical / alt, never pooled. Form B, rule 6 and P9 stay adopted.
**Changes no gate word** (RKZ, G16, G12 stay as they read). Adopts nothing. A halo is a comparison model only.

## 1. Question

RKZ2 and RKZ3 graded one number, K_z at the Sun. The published source gives 43 rows across R of about 4.7 to 9 kpc.
The radial run is where the readings differ in kind: a round cold component adds a pull that varies slowly with R, a
disc-hugging one adds a pull that follows the disc. Standing rule of 2026-11-04: check the per-bin shape, not one
amplitude.

1. Do the 43 rows exclude form B's vertical bracket (decision 2026-11-24b, vector rule), a reading alone, or the halo?
2. What radial scale length does each reading give, against the rows' own?
3. Where on the line from the round reading to the exact field do the rows sit (a hand mix, not a prediction)?

## 2. Inputs

- **Data:** `real_research/data/mw_kz11_bovyrix2013_table3.tsv`, 43 rows (Bovy & Rix 2013, arXiv:1309.0809, Table 3;
  in the record since 2026-09-03; nothing is fetched). Columns used: R0 - R, K_z,1.1/(2 pi G), its error.
- **Frame:** the table states its rows move with R0 at fixed R0 - R. Model radius R_i = 8.122 - (R0 - R)_i, |z| = 1.1.
- **Errors, never pooled:** E1 = the table's errors; E2 = the table's errors with 5 % of K added in quadrature
  (DA1's second variant, `rebuild_2026_10_22/DA1_definition_audit/da1_d4_d5.py`). A word that differs between E1
  and E2 reads **DEPENDS ON THE ERROR ADOPTED**.
- **Models:** RKZ3's tables and constructions, unchanged
  (`closure_2026_12_07/RKZ3_vertical_bracket_settled_census/`): nine census variants (MWH1's corners H1, H2, H3 x
  local stellar column 33.06 -/0/+ 2.10) x footing; RM-v, RM-phi, the exact field; the predicted halo at four masses.
  No new solve. A row whose sphere leaves the tables is dropped and named; under 40 rows the lane is NOT EVALUABLE.

Known to the author: the 43 rows and their fit (67.55 +- 2.04, h 2.69 +- 0.14), and RKZ3's model numbers at R0.
Not known: any model number away from R0 on these corners, and any chi-squared of this lane.

## 3. Statistics and words (per footing and per error set)

For a model curve: chi2 = sum over rows of ((K_model(R_i) - K_i)/sigma_i)^2, N rows, no fitted parameter; p from
chi-squared at N. For a reading X: chi2_X = the smallest over the nine variants, p_X its p. For the halo: chi2_L = the
smallest over nine variants x four masses.

- **W1, kill-only (decision 2026-11-24b, vector rule):** **EXCLUDED (vertical)** if p_X < 0.0027 for all three
  readings (for both, if RM-phi is not built); else **NO VERDICT for form B**.
- **W2, like for like (LFL1's vector rule):** F = the bracket reading with the smallest chi2; Delta = chi2_L - chi2_F.
  In this order: **BOTH EXCLUDED** if p_F < 0.0027 and p_L < 0.0027; **FORM B PREFERRED** if Delta >= 9;
  **PREDICTED HALO PREFERRED** if Delta <= -9; else **LEVEL**.
  Printed beside it: the same label at each census variant taken alone (F and the halo on the same baryons); if the
  nine labels are not all equal the word carries "(census dependent)".
- **W3, each reading alone:** excluded (p_X < 0.0027) or not, and W2's label with F = that reading.
- **W4, shape (information, no word):** for every curve the weighted log-linear fit K = K0 exp(-(R - R0)/h) at the 43
  radii with the data's weights (DA1's fit, same code path); h_model against the rows' own h and its error; and the
  amplitude-free chi2 (one fitted factor, N - 1). Printed per reading as ranges over variants and by corner at s = 1.
  Newton on the baryons alone is printed beside them.
- **W5, the hand mix (information, no word):** K = K_RM-v + lambda (K_exact - K_RM-v) fitted to the rows at each
  variant: lambda and its error (scaled by sqrt(chi2/dof) when that exceeds 1), by corner at s = 1. lambda = 0 is the
  round reading, 1 the exact field. It is not a prediction of the record.

## 4. Controls (all must pass before stage 2; else NOT READY and no word)

- **K1 data path:** this lane's fit of the 43 rows reproduces DA1's two refits (67.55 +- 2.04, h 2.69 +- 0.14,
  chi2 30.1; and 67.36 +- 2.26, 2.71 +- 0.16, 25.3) to the printed digits.
- **K2 at the Sun:** at R = R0 every model number equals RKZ3's stored stage-1 number to 1e-9.
- **K3 away from the Sun:** on McMillan baryons at R = 5, 6, 7, 8, 9 kpc, z = 1.1, RM-v with CFG553's kernel against
  KZD1's sealed `Kz_grid` within 3 % at each radius. RM-phi is compared as it is (RKZ3's departure D1); if it misses
  3 % at any radius, RM-phi is NOT BUILT for the profile and the bracket is RM-v with the exact field.
- **K4 synthetic truths:** rows replaced by the RM-v curve of H2 at s = 1 (the table's errors, no noise) must give
  chi2 = 0 for that curve and never PREDICTED HALO PREFERRED; rows replaced by the halo M117 curve of H2 at s = 1 must
  give chi2_L = 0 and never FORM B PREFERRED. The Delta each truth gives is printed: if both are under 9 in size, W2
  carries **CANNOT PREFER**.
- **MUTATE:** the rows' radii assigned in reversed order. K1 must fail.

## 5. Order

Criteria (this file) alone. Then the script and stage 1 (controls; W4's model scale lengths may be printed; no
chi-squared against the real rows) committed. Then stage 2 once. Then a Lean certificate with a planted-false twin,
RESULT.md, push.

## 6. By-hand expectation (may be wrong)

Newton's h is near the census disc's scale length. The round readings add a slowly varying pull, so their h should be
longer than Newton's by a few tenths of a kpc; the exact field's should be nearer Newton's. An October lane saw 3.30
to 3.38 against 2.72 on halo-fitted baryons. Guess: every model's h is longer than the rows' (by 2 to 8 errors); the
light corners fail on amplitude; RM-v on the heavy corner fits best at the Sun and loses on slope; the bracket reads
NO VERDICT unless the slope excludes all three; BOTH EXCLUDED is possible.

## 7. Limits stated before the result

- Each row is one stellar population's dynamical estimate at the radius it constrains best, made with the source's own
  family of potentials; the rows share modelling choices and are not 43 independent measurements. The table's errors
  are formal.
- The model's radial run depends on the census disc's scale length as well as on the shape of the cold component.
  Results are therefore printed by corner (H1 and H2 carry the L shape, H3 the E shape), and Newton's h beside each.
- The three readings are shapes chosen by hand, not derived from the action at P9.
- Not blind in the strict sense: the rows were known before the lane opened.
