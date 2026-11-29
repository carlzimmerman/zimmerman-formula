# LFL1 FROZEN CRITERIA: a like-for-like Milky Way test for Gaia DR4, prediction against prediction (pre-data)

Written 2026-11-28, before any Gaia DR4 byte exists (ESA's release page lists DR4 for 2 December 2026), before any LFL1
code and before any LFL1 number. Commissioned by the owner's "Yes, register it" (2026-11-28) to the proposal quoted in
section 0. Committed alone first. It edits no sealed file and replaces no sealed label.
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.

## 0. Why

The sealed Milky Way test (CFG553, scorer MWB1, decision 2026-11-24b) scores form B against one rival: an NFW halo
with M200 and c free, fitted to Ou+24's Gaia DR3 curve and refitted at every baryon value. Three facts, all from
sealed or deposited files, read on 2026-11-28:
- The rival is a fit to the curve it is scored on. Form B has nothing fitted to it.
- The fitted halo has M200 5.71e11 and c 18.3 at the central baryons (5.28 to 6.63e11 across the B1 and B2 variants).
  The Milky Way masses the seal note cites are 1.01 +- 0.24e12 (Deason+21), 1.08 (+0.20 / -0.14)e12 (Cautun+20) and
  1.17 (+0.21 / -0.15)e12 (Callingham+19). The fitted halo lies 1.8, 3.6 and 4.0 sigma below them. Stated in the other
  direction too: form B's mass inside 200 kpc, 1.37 / 1.51e12 (DPR1), lies 1.0 to 2.1 sigma above them.
- The seal note's version 1.1 already compared, on DR3 and post hoc, a halo predicted in advance (no parameter fitted
  to the rotation curve). With the 2 % floor and the best baryon value of the sealed band, over 37 points: form B 32.4
  (canonical) and 33.3 (alt); the predicted halo 37.4 / 40.2 / 34.0 / 32.3 for M200 0.85 / 1.01 / 1.17 / 1.38e12; the
  fitted halo 23.0 with its two fitted parameters. At the central baryons alone form B canonical reads 134.1.

**These DR3 numbers were known when this file was written. Nothing in this lane's DR3 rehearsal is a test.**

The owner decision of 2026-11-28 (D4) kept the predicted halo as information with no weight and said any scoring of it
against DR4 would be post hoc. That left the only prediction-against-prediction comparison outside the registered
record. The lead proposed, and the owner accepted with "Yes, register it": "Register a like-for-like test before
2 December: your law against the predicted halo on the same DR4 curves, with frozen inputs and a preference named only
at a chi-squared gap of 9 or more. It can go against you as well as for you."

## 1. The two models (neither has a parameter fitted to any rotation curve)

- **F, form B:** CFG553's sealed RM-v curves, both footings, never pooled, with the baryon scale s free inside the
  sealed census band, exactly as MWB1 reads them (`Sealed.curve`).
- **L, the halo predicted in advance:** the seal note's construction with its frozen inputs
  (`closure_2026_11_25/SBP1_seal_paper/SBP1_lcdm_inputs.json`, deposited in 10.5281/zenodo.24548465): an NFW halo with
  M200 one of 0.85, 1.01, 1.17, 1.38e12 Msun; c200 from Dutton & Maccio 2014 Eq. 8; contracted by Cautun et al. 2020
  Eq. 10; on CFG553's census baryons at the same five tabulated s values, recovered as that script recovers them
  (spherical enclosed mass, constant beyond 27 kpc). It is tabulated on CFG553's P2 and P5 radii at the five s values
  and interpolated as MWB1 interpolates the sealed models (linear in s, linear in R).
- **A freedom L has and F does not, stated:** for each analysis and footing, L takes the best of its four masses.
- The uncontracted halo and the two older contraction recipes of that script are not L and are not scored.
- The fitted NFW (the sealed rival) is printed beside every LFL1 row as information, with the words "two parameters
  fitted to DR3".

## 2. Data and errors: MWB1's, unchanged

- The same qualifying analyses (decisions 2026-11-24b section 4 and 2026-11-25) and the same measurement file per
  analysis that MWB1 scores. No second encoding of any analysis is made for LFL1. SB1's file is A2.8's; its
  random-errors-only variant is scored too and printed at no weight.
- The same points (radii inside the sealed 5 to 60 kpc grid), the same rescaling of radii to the model frame, the same
  covariance (per-point error and the 2 % model floor on the diagonal, the normalisation as a rank-1 term) and the same
  minimisation over s. The chi-squared is computed by MWB1's own `chi2_min`, imported unchanged.

## 3. The statistic and LFL1's label

Per analysis and footing: chi2_F; chi2_L(M) for each mass; chi2_L = the smallest of the four; Delta = chi2_L - chi2_F;
p_F and p_L from chi-squared at N points, as MWB1 does. The label, in this order:
1. **BOTH EXCLUDED** if p_F < 0.0027 and p_L < 0.0027. No preference is named. (CFG553 counts "both excluded" as a
   framework fail in its own rows; LFL1 counts it for neither side.)
2. **FORM B PREFERRED** if Delta >= 9.
3. **PREDICTED HALO PREFERRED** if Delta <= -9.
4. **LEVEL** otherwise.

Robustness, as CFG553 section 4: the label must be the same at the analysis's own R0 and at each of 8.122, 8.178,
8.275 and 8.34 kpc, else it reads "LEVEL (R0 dependent)". Across analyses the overall label is the common label, else
"LEVEL (analysis dependent)". If SB1 is the only analysis, the label carries "self-built only".

Scalar rows, where an analysis's curve reaches the radius: V_c(R0), V(20 kpc) and V at 30, 40, 50 and 60 kpc. F's band
is the sealed band. L's band is the smallest to the largest value over the five s values and the four masses (wide, by
L's freedom of mass). With d the distance to a band in units of the measurement error, as CFG553's scalar rule: FORM B
PREFERRED if d_F <= 2 and d_L >= 3; PREDICTED HALO PREFERRED if d_L <= 2 and d_F >= 3; BOTH EXCLUDED if both >= 3;
LEVEL otherwise. No slope row is scored by LFL1.

## 4. Wording

- "FORM B PREFERRED over the halo predicted in advance", never "confirmed" and never "LambdaCDM excluded": L is one
  construction (one concentration relation, one contraction recipe, four masses).
- "PREDICTED HALO PREFERRED" is printed with the same weight and is not softened.
- LEVEL is a win for neither.
- LFL1's label is always printed beside the sealed label of the same row and never replaces it.

## 5. Checks, all before any DR4 byte

- **K1 (code copy):** LFL1's copy of the seal note's halo functions reproduces the twelve Cautun rows of
  `SBP1_lcdm_predicted.json` (chi2, V at R0, V at 20 kpc; four masses, three baryon values) to a relative 1e-9.
- **K2 (same reading of form B):** LFL1's chi2_F and its fitted-NFW chi-squared for Ou+24's DR3 curve, encoded as
  MWB1's rehearsal encodes it, equal the values stored in `mwb1_dr3_rehearsal.json` to 1e-9.
- **K3 (synthetic truths, noise-free, at Ou+24's 37 radii, 1 % errors, no normalisation term):** a curve equal to F
  at s = 1 gives chi2_F = 0 and never PREDICTED HALO PREFERRED; a curve equal to L (each mass, s = 1) gives
  chi2_L = 0 and never FORM B PREFERRED; both on each footing.
- **Required precision, computed now and sealed with the result:** at Ou+24's 37 radii, the uniform fractional
  per-point error at which an F truth gives Delta = +9, and at which an L truth gives Delta = -9, per footing and
  per mass; "NOT SEPARABLE" where even a vanishing error leaves |Delta| below 9 because of the 2 % floor.
- **DR3 rehearsal, NON-SCORING:** Ou+24 through LFL1 in MWB1's encoding, and Eilers+19 likewise.
- **MUTATE 1:** F and L exchanged inside the label step; K3 must fail (DETECTED). **MUTATE 2:** the four masses
  doubled; K1 must fail (DETECTED).
- A Lean certificate of the label rule of section 3, with a twin that must fail.

## 6. Stated before any number of this lane, in both directions

- MWB1's encoding of an Ou-type analysis carries 3 % (15 % beyond 22 kpc) per point. With it the sealed scorer's DR3
  chi-squared values are near 8 for 37 points. LFL1 is therefore expected to read LEVEL on DR3 and, unless DR4's
  errors shrink, on DR4. A LEVEL of that kind says the data cannot tell the two apart; it is not support.
- The test can read against form B. At the central baryons form B canonical is far worse than every predicted halo in
  the seal note's convention (134.1 against 37.4 to 116.2); only the heavy end of the baryon band brings it level.
- L has four masses to choose from and F has none. A LEVEL or a preference for L is reported with that stated.
- At 60 kpc the sealed central values are 178.1 (form B canonical), 186.0 (alt) and 166.5 (fitted NFW); the predicted
  halo at 1.17e12 gives about 179. A sealed "FRAMEWORK-SUPPORTED vs the NFW fitted to DR3" at 30 to 60 kpc would not by
  itself be a preference over L, and LFL1's row says which it is.

## 7. Not changed

CFG553's sealed predictions and rules, MWB1, the fitted rival, every sealed label, the vertical rows (kill-only),
decision 2026-11-24b, decision 2026-11-25, SB1 and its amendments. Decision 2026-11-28's D4 is superseded in one
respect only, by a dated owner decision filed with this lane: the predicted halo now has this registered comparison.

## 8. Sources

`campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/` (FROZEN_CRITERIA.md sections 1 and 4,
cfg553_predictions.json); `closure_2026_11_24/MWB1_milky_way_dr4_scorer/` (mwb1_score.py, mwb1_dr3_rehearsal.json);
`closure_2026_11_25/SBP1_seal_paper/` (SBP1_lcdm_inputs.json, SBP1_lcdm_predicted.py and .json, SBP1_dr3_compare.out);
`closure_2026_11_12/DPR1_distinctive_predictions/dpr1_candidates.out`;
`prep_2026/gaia_dr4_prep/` (the owner decisions of 2026-11-24b, 2026-11-25 and 2026-11-28).
