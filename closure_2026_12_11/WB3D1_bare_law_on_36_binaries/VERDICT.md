# WB3D1 VERDICT: the bare law on the public 36-binary sample with 3-D velocities

**Checked again on 2026-12-23 ([WBM1](../../closure_2026_12_23/WBM1_full_map_of_wide_pairs/CORRECTIONS.md)):** the combination with the 7,416 pairs does not stand: at least 15 of the 36 pairs are among them.

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Criteria `FROZEN_CRITERIA.md` (commit ee0bbd1050, unchanged). Numbers `wb3d1.py`, `wb3d1_forecast.out`, `wb3d1.out`,
`wb3d1_MUT.out`, `NUM_RESULT.md`. Footings never pooled. POST HOC with respect to the paper's combined values.

## The word

**canonical: NOT SEPARATED / FRAGILE / UNDER-POWERED.  alt: NOT SEPARATED / FRAGILE / UNDER-POWERED.**

The 36 binaries do not tell the bare law from Newton at the frozen lines. Newton also stands for the adopted screened
theory (gamma_v - 1 = 8.1e-6), so that theory is not excluded by this sample either.

| sample | footing | T | p_N (Newton) | p_L (bare law) | lambda-hat (0 Newton, 1 the law) |
|---|---|---|---|---|---|
| S36 | canonical | 0.942506 | 0.04602 ALLOWED | 0.24715 ALLOWED | 1.50 [0.30, 2.10] |
| S36 | alt | 1.002576 | 0.03207 ALLOWED | 0.18208 ALLOWED | 1.30 [0.25, 1.80] |
| S34 | canonical | 0.281641 | 0.08732 ALLOWED | 0.18591 ALLOWED | 0.50 [0.10, 1.00] |
| S34 | alt | -0.043333 | 0.08172 ALLOWED | 0.11307 ALLOWED | 0.40 [0.10, 0.85] |
| S75 (beside) | canonical | 4.409937 | 0.00103 EXCLUDED | 0.32953 ALLOWED | 2.70 [2.00, 3.00] |
| S75 (beside) | alt | 5.105756 | 0.00040 EXCLUDED | 0.21972 ALLOWED | 2.30 [1.65, 2.80] |

Lines: DISFAVOURED at p <= 0.02275, EXCLUDED at p <= 0.00135. On S36 Newton sits 1.68 / 1.85 sigma (one-sided) from
the data and the bare law 0.68 / 0.91 sigma.

## Reading

- **Where the data sit.** On the 36 the best-fit strength is nearer the law than Newton and its interval holds 1 and
  not 0; without the two pairs the abstract names (rows 3, 59) it sits between the two. No RESTS ON TWO SYSTEMS suffix:
  S34 has the same word.
- **FRAGILE, in one direction.** Three brackets change the S36 word on both footings, all toward the law, none toward
  Newton: no outlier allowance (B2, f_out 0: T 8.53 / 9.42, Newton EXCLUDED: the two pairs above the Newtonian escape
  speed then cannot be absorbed); the authors' uncorrected file (B5: T 10.95 / 11.50, Newton EXCLUDED); the a^-1.6
  prior (B4: p_N 0.0161 / 0.0143, LEANS TO THE BARE LAW). So the authors' own radial-velocity corrections and inflated
  errors, and the 5 % outlier allowance, are what keep Newton allowed. Nearest to Newton's side: B1 alpha 0
  (T -0.40 / -0.72, p_L 0.079 / 0.039, still ALLOWED). Narrow misses of the 2 sigma line at alt: B1 alpha 1.39
  p_N 0.02502, B3 p_N 0.02787, against 0.02275.
- **UNDER-POWERED, known in advance.** The mock stage, written before any velocity was read, gives a 3 sigma exclusion
  of Newton in 0.353 / 0.490 of bare-law samples of these 36 configurations (and of the law in 0.125 / 0.193 of
  Newtonian ones). A sample of this size and quality separates the two about half the time at best.
- **S75 is not a reading of gravity.** Newton is EXCLUDED there, but the fitted strength is above the law's with an
  interval that excludes 1, and 17 of the 75 are above the Newtonian escape speed, 13 of them among the 39 rows
  without a merit, which the authors left out of their clean sample.
- **Constant boost beside the paper.** This lane's two-datum likelihood with the outlier allowance gives
  Gamma 0.070 [0.050, 0.095] on the 36 (paper 0.102 +0.028 -0.021) and 0.025 [0.005, 0.050] on the 34 (paper 0.042
  +0.027 -0.024): the same sign, about two-thirds of the size.
- **Combination row (frozen before the read, information only, no word).** (z_DR4 + z_N)/sqrt 2 with the registered
  DR4 distances +2.19 / +2.75: S36 2.74 canonical, 3.25 alt; S34 2.51, 2.93. The DR4 label stays UNDECIDED; the row was
  frozen after the paper's combined values were read.

## Checks

- Known answers K0 to K7 all pass, written to `wb3d1_forecast.out` at 21:21:41Z; the velocity values were first read
  at 21:21:57Z; the real stage refuses to run without the forecast. Mutations bite: M1 (x 1.5) p_N = 0;
  M2 (x 0.7) p_L 0.00146666 / 0.000892023 against 0.02275.
- Lead's re-run of the final stage: `wb3d1.out` and `wb3d1.json` identical except the wall-time and memory lines;
  the forecast and mutation files byte-identical.
- Lead's independent code (own orbit sampler, direct sums with no template, the record's solver called directly with
  no table, 1.5e6 draws): T(S36) +0.981 / +1.008, T(S34) +0.248 / -0.078; per-binary differences rms 0.016 / 0.014,
  largest 0.072 at row 59 (outlier-dominated). Own mock calibration (60 per binary): Newton -2.09 +- 1.77 canonical,
  -2.43 +- 2.04 alt; bare law +2.69 +- 3.06, +4.04 +- 3.84; T_obs is 1.74 / 1.69 standard deviations above Newton.
  The same reading: under 2 sigma.
- The sign of the line-of-sight datum: the file's `vr` equals -(RV_B - RV_A) on 75 of 75 rows (checked by the lead).
- The nine downloaded files match the manifest's SHA-256 after the run; the three downloaded scripts were never run.

## Departures

- D1. The line-of-sight datum is -vr / v_c, so that it is the velocity of B relative to A like the separation; fixed
  in code before the read.
- D2. K1, K2, K6, K7 were run on both footings and K7 also on a bare-law mock (stricter than frozen).
- D3. A real datum outside the template's +-8 sigma window uses the exact sum over the library (S75 rows 18, 68, 71,
  73, 74 and B5 row 59); mocks do not, so under B2 f_out 0 some bare-law mocks have T = +inf and that distribution's
  mean is not finite; its p-values are empirical or Gaussian-tail as flagged.
- D4. The effective sample size at the real datum is under 1,000 for one S36 binary (row 59: 21 / 48); the criteria's
  alternative, template bins finer than a third of the errors (a quarter is used), holds for every binary.
- D5. The solver's B(x, mu) is not even in mu (the test-particle limit keeps the odd multipoles; an equal-mass pair
  would not). Bracket B7, the sphere average, leaves the word unchanged (T 1.06 / 1.14).
- D6. The bilinear table differs from the solver by up to 1 % near mu = 1, x = 1 (0.02 % of points); the lead's
  check uses no table and agrees.
- D7. K6 on alt: 0.033 of held-out Newtonian samples reach p_N <= 0.02275 (nominal 0.02275, line 0.05): on alt p_N is
  slightly optimistic toward exclusion; the word does not depend on it.
- D8. The part files (`wb3d1_parts/`, 1,524 files, 143 MB) are not committed. They are regenerated by `wb3d1.py`
  (fixed seeds, about 0.6 CPU hours). SHA-256 of the sorted list of their SHA-256 lines:
  5d7da9d896f7bc0321c67ae8cc8a6f864df9a8965c73fbd7be7e201fbe6af0c6.
- D9. The exceed count is taken at r = s with the nominal mass.

## Limits (as frozen)

Two velocity data per binary; the direction of the sky-plane velocity and the line-of-sight separation are not used.
The boost is applied to a Kepler orbit at each point; QUMOND solver with the bare law's nu; one uniform external field.
The sample, masses, velocity corrections and error inflation are the authors'; the literature is contested (a 2026
re-analysis of these 36 reads Newton). The values 1.1614 / 1.1917 in the closure statement of 2026-12-02 are not the
bare law's own anchors and are not used here. Gates G2 and G15 keep their words.
