# DR4ZX1 frozen criteria: does the rise of the excess go to zero together with its level across strata of astrometric cleanliness? (POST HOC)

Frozen 2026-12-03, before any script of this lane was written and before any stratum number of this lane was computed.
**POST HOC, not blind, information only, no weight for any registered label in either direction.** The registered DR4
wide-binary labels (UNDECIDED on both footings) and DR4CS1's registered word (UNDECIDED) are untouched. kappa = 1/2 and
5.41 FITTED. Canonical (a0 = 9.36e-11) and alt (a0 = 1.13e-10) footings are never pooled; the footing enters only through
the TP6 reference size. Rule 6 and P9 stay ADOPTED. Nothing is adopted. No sentence of this lane says data confirm, support,
rule out or close anything; the boost reading and the companion reading are given at equal strength.

## The question

Hidden companions raise both the flat level of the excess and its rise with separation, from one cause. A real
separation-dependent boost adds a rise that does not depend on how clean the stars' astrometry is. Across strata of
astrometric cleanliness: does the rise fall to zero together with the level, in the ratio a pure companion population
gives, or does a rise remain once the level's share is taken out?

## 0. Disclosure: what was seen before freezing (this lane is NOT blind)

- ASX1 in full (RESULT.md, asx1_run.py, asx1_t2b.py, AMENDMENT_A1_TEST2B.md): the tercile trends of the pooled 0.3-30 kAU
  level, stratified at fixed separation, for RUWE_max (+0.093 +- 0.009), astrometric_excess_noise (+0.097 +- 0.009),
  ipd_gof_harmonic_amplitude (+0.076 +- 0.010), fainter G (+0.072 +- 0.010) and others; the cleanest-third levels. These
  are the level-versus-proxy numbers this lane's strata will reproduce in finer form. Nothing on the RISE per stratum of
  these proxies was printed by ASX1.
- DR4UX1 in full: pools per sample (U close +0.0377 +- 0.0063, mid +0.0545 +- 0.0090; V close +0.0606 +- 0.0081, mid
  +0.1071 +- 0.0073; combined rise +0.0318 +- 0.0077), the TP6 shapes, and its RUWE-third information rows for V (cleanest
  third rise +0.037 +- 0.018, top third +0.139 +- 0.019).
- DR4TR1's RESULT.md and tr1_results.json (the companion forward model; its rows 5-12 hold clean/top RUWE thirds).
- DR4CP1's RESULT.md (a free-slope contamination ladder on RUWE x fainter-G cells: R0 = +0.017 +- 0.021, no power).
- TWV1 RESULT.md section A2 (row I2).
- The ratios c below, computed from DR4TR1's model output only (no data stratum).
- Data inputs were opened for their structure only (column names, the first rows, array shapes), not for any stratum value.

## 1. Inputs (no network; copies only)

Copied from ASX1's session scratch to `_external_data/dr4zx1_inputs/` (never added to git); sha256 recorded in
`INPUTS_SHA256.txt`; only the copies are read:
`asx1_t2b_asa.fits` (per-star astrometric_excess_noise, ipd_gof_harmonic_amplitude for all 101,884 stars of U and V),
`asx1_t2b_ss.fits` (not used by any word), `asx1_sample_V_copy.csv` (sample V, 27,418 pairs), `asx1_skies_U.npz` and
`asx1_skies_V.npz` (64 conditioned Newton + noise + perspective skies per sample, per-pair mock s and vtilde; only the H0
arrays are used), `asx1_cells_newton.npz` (not used by any word).
Sample U: `real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv` (23,524 pairs), read-only. The per-pair
vtilde, masses and the stars' G magnitudes come through ASX1's `load_sample` (imported, unchanged), which reads the
extract stage files read-only. Pair RUWE = `ruwe_max` from the catalogue (ASX1's `ruwe_max`).

## 2. Statistic (DR4UX1's)

- Bins (kAU): 0.3-0.5-0.75-1-1.5-2 (close pool, 5 bins) | 2-3-5-7-10-15-20-30 (wide pool, 7 bins). Only pairs with
  0.3 <= s < 30 kAU enter.
- r_b per bin = median(vtilde < VTCAP) / model median - 1 against the extended thermal model (`extended_model("thermal")`),
  as DP8's `sepbins_data` / ASX1's `cell_rb`.
- Delta_b = r_b(data subset) - mean over the 64 Newton skies of r_b(same pairs, binned by each sky's own mock s).
  sigma_b^2 = sigma_boot^2 (200 bootstrap resamples of the subset's bin, seeded) + SD_N^2 / 64.
- Per subset: close pool C, wide pool W (inverse-variance weighted means of Delta_b over their bins), level L = inverse-
  variance weighted mean over all 12 bins, rise R = W - C. Each is a fixed linear combination of the independent Delta_b,
  so var(R - c L) is computed exactly from the coefficients (covariance of R and L included).
- U and V are never mixed inside a bin; "U + V" means inverse-variance combination of the two samples' numbers.

## 3. Proxy score and strata

- Pair values: pair-max astrometric_excess_noise, pair-max ipd_gof_harmonic_amplitude (from the asa table), pair-max RUWE.
- Inside each separation bin of each sample: each of the three is turned into a rank in [0, 1] ((rank - 1) / (n - 1), ties
  averaged); Q = mean of the three ranks. Pairs with a missing value in any of the three are dropped from Q (counted).
- Strata k = 1..5: quintiles of Q inside each separation bin of each sample (so each stratum has that sample's separation
  distribution). Check K2: every stratum holds 20 % +- 1 % of the pairs of every bin.

## 4. The companion ratio c (DR4TR1, model only)

c = rise / level for a pure companion population, per sample, from DR4TR1's `tr1_results.json` rows 1-4 (U close, U mid,
V close, V mid; Delta over Newton), level = inverse-variance pool of close and mid with that sample's DR4UX1 data pool errors
(U 0.0063 / 0.0090, V 0.0081 / 0.0073). Central population C: **c_U = 0.265, c_V = 0.124**. Over the 11 non-twin populations
(C, F_lo, F_hi, P_lo, P_hi, Q_lo, Q_hi, E_lo, E_hi, corners HI, LO): c_U 0.208-0.351, c_V 0.054-0.195 (each population moves
c_U and c_V together). The run recomputes these from the json and asserts they equal the numbers here to 0.001.

## 5. Readings

- **A (clean end):** L and R in stratum 1 and in strata 1+2 together, per sample and U + V.
- **B (primary):** y_{s,k} = R_{s,k} - c_s L_{s,k} for the 10 cells (2 samples x 5 strata); R0 = inverse-variance weighted
  mean of y (weights 1/var(y) at the central c). sigma_stat from the weights. Systematic: R0 recomputed (same weights) with
  each population's (c_U, c_V); sigma_sys = the largest |R0(pop) - R0(C)|. sigma_tot = sqrt(stat^2 + sys^2). Also per sample
  (information).
- **Free line (second reading, information):** R_k = R0_free + c_free L_k by effective-variance weighted least squares
  (var R + b^2 var L - 2 b cov(R, L), iterated), on U + V's 10 cells (one line), and per sample. chi2/dof printed; errors
  inflated by sqrt(chi2/dof) when above 1.
- **TP6 reference per footing:** R0_TP6,f = the same R0 formula applied to the TP6_f template vectors (DR4UX1's
  `shapes_V["TP6_canonical"]` / `["TP6_alt"]`, the first 12 bins, used for both samples) in place of Delta, with the data's
  weights. This is what a TP6-size boost would leave in R0 after the level's share is taken out. The raw TP6 rises
  (+0.0256 / +0.0308) are printed beside.

## 6. Words, per footing (on U + V's R0 +- sigma_tot)

- **RISE EXCEEDS THE LEVEL'S SHARE:** R0 / sigma_tot >= 3.
- **RISE TRACKS THE LEVEL:** |R0| < 2 sigma_tot AND R0 + 1.645 sigma_tot < R0_TP6,f.
- **UNDECIDED:** otherwise.
- **NO WORD (twin failed)** if any of TZa, TZb, TZc misses its pass mark; the rule's bare output is then printed as
  information only.

## 7. Twins (mock samples on the real pairs' positions, separations, masses and Q strata; 10 seeds each)

Base of twin seed i (i = 0..9): Newton sky i of the 64 (per-pair mock s and vtilde); its reference is the mean of the other
63 skies (leave one out); its errors are its own bootstrap plus SD_N^2 / 63. The real pairs' Q strata label the mock pairs.
Planting acts on each mock pair's vtilde (isotropic additions use vt' = sqrt((vt + dx)^2 + dy^2), valid because the planted
vector's direction is random relative to the pair's own). Planting seeds 20261241000 + 1000 j + i (twin j).

- **Companion kick model** (TZa, TZb): a "companion" pair gets an added relative velocity per axis sigma_kick, log-uniform
  between 0.03 km/s and sigma_hi, divided by v_k = 29.785 sqrt(M_tot / s_AU) km/s (vtilde units). sigma_hi is calibrated per
  sample on paired (planted minus unplanted) Newton sky 63 with companion fraction 0.3 for all pairs, over the grid
  {0.1, 0.15, 0.2, 0.3, 0.5, 0.7, 1, 1.5, 2, 3, 5, 7, 10, 20} km/s, picking the value whose planted rise/level is closest to
  the central c_s (0.265 U, 0.124 V); the achieved c printed. Fractions per stratum f_{s,k}: f = 0.3 L_{s,k}(data) /
  L_{s,k}(planted at 0.3, paired, sky 63), clipped to [0, 1], so the mock reproduces the data's level-versus-Q trend.
- **TZa (companions only):** pass if the rule reads RISE TRACKS THE LEVEL (canonical reference) in >= 8 of 10.
- **TZb (TZa's companions plus a TP6 canonical boost):** vt multiplied by (1 + TP6_canonical shape of the pair's mock
  bin) for every pair. Pass if NOT TRACKS (canonical) in >= 8 of 10 AND |mean R0 - R0_TP6,can| < the mean single-sky
  sigma_stat AND |R0_i - R0_TP6,can| < 2 sigma_stat,i in >= 8 of 10.
- **TZc (pure Newton):** pass if |L_all| < 2 sigma_L and |R0| < 2 sigma_stat in >= 8 of 10 each.
- **TZd (separation-flat artefact, information, no pass mark):** vt multiplied by (1 + g_{s,k}), g per stratum chosen as
  g = L_{s,k}(data) / (1 + mean Newton level), so the mock level follows the data's level-versus-Q trend with no rise and no
  boost. The word it produces is reported. Stated now: a flat artefact makes the level large with no rise, so c L
  over-subtracts and R0 goes negative. A positive R0 is therefore conservative against a flat artefact, while TRACKS could
  hide a boost if part of the level is a flat artefact. The result says this whichever way TZd comes out.

## 8. Checks

- K1: unstratified C and W pools per sample reproduce DR4UX1's (U close +0.0377, mid +0.0545; V close +0.0606, mid +0.1071)
  to 0.004 (different sky seeds: ASX1's skies, not DR4UX1's). Fail -> departure recorded, run continues.
- K2: strata fractions (section 3).
- K3: c values equal section 4's.
- Second path `zx1_check.py`, written separately: its own ranks (scipy.stats.rankdata), own quintiles, own medians, own
  Newton means from the sky arrays, own bootstrap (seed 4242, 200), own linear algebra; recomputes U + V's R0 at the central
  c and its sigma_stat. Pass: |Delta R0| < 0.002 and sigma within 20 %.

## 9. Secondary readings (information, no words)

- The same strata and R0 with each proxy alone (quintiles at fixed separation of: pair-max astrometric_excess_noise, pair-max
  ipd_gof_harmonic_amplitude, pair-max RUWE, the fainter star's G).
- TWV1's I2 cut copied onto U and V: kept = both stars ipd_gof_harmonic_amplitude < 0.15; L and R in kept and removed pairs,
  per sample and U + V.
- Per-stratum L, R, C, W for U, V and U + V.

## 10. What this cannot do (said now)

- c comes from one PROVISIONAL forward model (DR4TR1, population numbers from memory, hand-set brackets, a detector model
  that leaves out close pairs' partner light). The c range is the stated systematic; the real c may lie outside it.
  Within a stratum c may differ from its population-wide value (strata select companion types); the rule assumes it does not.
- A flat artefact (section 7, TZd) biases R0 low; TRACKS is therefore not evidence against a boost.
- r_b is against thermal-eccentricity Newton; R_chance is not applied to V outside 2-30 kAU (D-UX1-01; the close bins of V
  carry little chance-pair contamination); cuts 12 and 15 not applied; statistical errors plus the c systematic only.
- The twins plant on Newton skies after conditioning (no re-conditioning on the cut set), and the TP6 plant is a per-bin
  multiplicative factor, not DR4SR1's per-pair gamma.

## 11. Files and compute

`zx1_run.py` (strata, readings, twins, secondary), `zx1_check.py` (second path); outputs `zx1_results.json/.out`,
`zx1_check.out`; `INPUTS_SHA256.txt`; RESULT.md; DEPARTURES.md (append-only). `caffeinate -i nice -n 17 python3 -I -B`,
one process, under 4 GB. No network. Local commits, explicit paths: this file alone first.
