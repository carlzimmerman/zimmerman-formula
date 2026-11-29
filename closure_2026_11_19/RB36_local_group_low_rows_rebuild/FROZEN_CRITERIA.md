# RB36 frozen criteria: a frozen re-grade of NGC 147 and IC 1613 (row 36), with the same input rules applied to every Local Group class

2026-11-19. Written before any RB36 script exists and before any RB36 number is computed. TEST lane: adopts nothing,
relabels no lane, changes no scorecard word (the CJ1 scorecard is read only). kappa = 1/2 FITTED; not theory closed.
Cold dark energy is a gravitating field component, never a particle. Footings canonical (a0 9.3603e-11 m/s^2) and alt
(1.1312e-10), graded separately, never pooled. Form B: no external field (the EFE variant is reported, read only).

## 0. Why

RB2 (closure_2026_11_09/RB2_form_b_hosted_rows) graded every dwarf with Upsilon_V = 2, no rotation and no gas.
RT36 (closure_2026_11_19/RT36_red_team_df2_df4_low_rows) found, post hoc, that NGC 147's rotation and IC 1613's
Upsilon_V, gas and rotation were the questionable inputs. RB36 freezes one set of input rules from stated principles and
applies them to every Local Group dwarf in RB2's sample, so a rule that lifts the two low rows also moves the high classes.

## 1. Law, estimator, statistics: RB2's, copied verbatim (not imported)

- Law g = nu(g_N/a0) g_N, nu(y) = 1/2 + sqrt(1/4 + 1/y); Plummer a = R_h, r_1/2 = (4/3) R_h, g_obs = 3 sigma^2 / r_1/2;
  Delta = log10 g_obs - log10 g_B(r_1/2). RB2's LVD loader, X1's MC build (seed 20261031, same call order), RB2's primary
  tidal cut (k = 3, flat V_c 200 / 230 km/s, d = X1's host distance), RB2's s_i = sqrt(sd_i^2 + (0.15 k_i)^2), XF1's C2
  class statistic (bootstrap median, 4,000 resamples, seed 11). LOW: Delta + 2 s_i < 0. Class words as RB2:
  B CONSISTENT / B FAILS HIGH / B FAILS LOW from the 95 % interval.
- Gas enters the build as extra baryons: g_N(r_1/2) = g_N,Plummer(stars) + G M_gas(<r_1/2) / r_1/2^2.

## 2. The frozen input rules (applied to every row of RB2's sample; the rows outside the reported classes are built
## with the same rules so the RNG stream is unchanged)

**U (stellar mass-to-light).** Principle: each dwarf's own resolved star-formation history, not one number for all.
- Primary: Upsilon_V from Weisz et al. 2014 SFHs x E-MILES Kroupa SSPs at [M/H] = -1.31 (CFG827's code and data, copied).
- Dwarfs without a Weisz SFH: the median SFH Upsilon_V of their own RB2 class (classes with no covered member: the median
  over all covered dwarfs).
- Brackets (reported, and used for FRAGILE): [M/H] -1.71 and -0.71; fallback Upsilon_V = 2.0 (RB2) and 2.20 (CFG827's
  13.3 Gyr burst).
- Independent prior (reported, not graded): IC 1613's SED stellar mass from Zhang et al. 2012 as tabulated by Oh et al.
  2015 (2.88e7 Msun at 0.7 Mpc, rescaled to the LVD distance; also its kinematic 1.94e7) and the SED Upsilon_V it implies
  at Oh's M_V -14.6; NGC 147's Chabrier SSP ceiling from Geha et al. 2010 (M/L_B,max 2.5 at [Fe/H] -1.1, i.e. Upsilon_V
  <= 2.26 at (B-V)_0 = 0.76) and the Bell & de Jong 2001 B-V colour relation (log Upsilon_V = -0.734 + 1.404 (B-V), minus
  0.15 dex to Kroupa; coefficients PROVISIONAL, from memory).

**K (kinematics and the estimator with rotation).** Principle: the Wolf identity holds for the luminosity-weighted total
line-of-sight second moment, so ordered motion counts through its projected second moment, and only where the data favour
rotation.
- Source: Wheeler et al. 2017 Table 1 (one homogeneous Bayesian fit of sigma and v_rot over the member stars of the primary
  spectroscopic studies: Geha et al. 2010 for NGC 147, Kirby et al. 2014 for IC 1613, and so on).
- Gate: rotation counts only where Wheeler's ln B_rot > 0 (the data favour the rotating model). Where the gate passes:
  sigma_tot^2 = sigma_W^2 + K v_W^2 with K = 1/2 (a rotation of amplitude v seen as v cos(phi) has LOS second moment
  v^2 / 2), errors propagated from Wheeler's. Where it fails, or the dwarf is not in Wheeler: RB2's LVD sigma unchanged.
- Brackets (reported, FRAGILE): K = 0 (RB2's estimator, LVD sigma); K = 1 (S_1 = sqrt(sigma^2 + v^2)); gate off (every
  Wheeler dwarf gets sigma_W^2 + v_W^2 / 2); NGC 147 with Geha's primary-source V_rms = 19.1 +- 1.1 km/s inside 4 arcmin.
- Disclosed: Wheeler's v_rot is the value at 90 % of the data's extent and is not de-projected; K = 1/2 with it overstates
  the luminosity-weighted rotation for a rising curve and understates it for an inclined disc.
- Reported, not graded: IC 1613's HI circular speed (Oh et al. 2015: V = 16.9 km/s at R_max 2.71 kpc, i = 48 deg,
  asymmetric-drift corrected) read at r_1/2 as solid body (V R/R_max) and as flat (V), and at i = 39 deg (Read et al. 2016).

**M (gas).** Principle: all measured baryons count. Every dwarf with an LVD HI mass (not an upper limit) gets
M_gas = 1.33 M_HI, with a fraction f = 0.30 inside r_1/2 (brackets 0.15 and 0.50). IC 1613: M_HI from the LVD HI flux
(484 Jy km/s, Putman et al. 2021) at the LVD distance (M_HI = 2.356e5 D^2 S). No molecular term.

**S (structure, distance, luminosity).** RB2's LVD rows, unchanged (NGC 147: Crnojevic et al. 2014 r_h 6.7', M_V -16.57).
Reported bracket for NGC 147 only: Geha et al. 2010's photometry (r_eff 2.03' from 2MASS, M_V -15.5 at 675 kpc), moved
to the LVD distance.

**E (external field).** Form B: none. Reported, read only: the 1D actual-field approximation (EFC1 / owner 11-12; e_N
solves nu(e_N) e_N = e; g = nu(g_N + e_N)(g_N + e_N) - nu(e_N) e_N) with e = V_c^2 / d (MW 200, M31 230 km/s) and
IC 1613's field 0.02 a0 plus M31's at its distance (RT36's value).

## 3. Grades and words

- **Per object (NGC 147, IC 1613), each footing:** primary Delta, s_i, LOW or not. Words:
  - **LOW STANDS**: LOW under the primary and under every bracket of section 2;
  - **LOW, FRAGILE**: LOW under the primary, not LOW under at least one bracket;
  - **NO LONGER LOW, FRAGILE**: not LOW under the primary, LOW under at least one bracket;
  - **NO LONGER LOW**: not LOW under the primary and every bracket.
  Brackets are moved one at a time from the primary (no corner combinations count for the word; the two corners
  "all toward the law" and "all away" are reported).
- **Classes** (MW classical, bright M31, M31 dE, LG field; reported: M31 others): C2 median and interval under the primary
  rules, with RB2's word beside it; the MW ultra-faints get rule U only (no Wheeler or HI entries), reported.
- **Row 36:** "shrinks to DF2 / DF4" only if both NGC 147 and IC 1613 read NO LONGER LOW (not FRAGILE) on both footings;
  if one reads NO LONGER LOW, FRAGILE the row is reported as "shrinks under the primary rules, FRAGILE"; else it stands.
- **Consistency (one-sidedness):** the shift of each class median from RB2's to RB36's is reported. If the rules lift the
  low rows but also push a class that RB2 called CONSISTENT into FAILS HIGH (or deepen a FAILS HIGH), RESULT.md says so
  in its first lines: the rule is then not free for form B.

## 4. Known answers (failure stops grading)

- **KA1:** with U = 2, K = 0 (LVD sigma) and no gas, every per-system primary Delta and sd equals rb2.json's to 1e-9 on
  both footings; the C2 class medians equal rb2.json's to 1e-9.
- **KA2:** the copied CFG827 SFH Upsilon_V for NGC 147 and IC 1613 at [M/H] -1.31 equals cfg827_results.json to 1e-9.
- **KA3:** IC 1613 sigma_tot under K = 1/2 from Wheeler's (sigma, v) is within 1 sigma of Kirby 2014's 10.8 (+1.0 -0.9)
  (a check that the decomposition preserves the total second moment of the same stars); reported either way, does not stop.
- **MUTATE (rb36_MUTATE.out):** M1 reshuffle Wheeler's v_rot across dwarfs within the gate-passing set must change the
  per-object Delta of NGC 147 (bites if |change| > 0.01 dex); M2 set every Upsilon_V to 2 and K = 0 and gas off: must
  return KA1's numbers (bites iff identical to 1e-9).

## 5. Seen before this freeze (not blind)

RT36's post hoc readings (NGC 147 rotation +0.025 / +0.08 / +0.33; IC 1613 Upsilon 0.8 +0.21, 0.5 +0.32, gas -0.03,
rotation +0.05 / +0.25), RB2's per-system numbers for all classes, CFG827's SFH Upsilon_V table (NGC 147 1.17, IC 1613
0.66, the bright M31 and MW classical values), Wheeler 2017 Table 1, Geha 2010 Tables 1 and 3, Oh 2015 Tables 1 and 2.
Hand estimate (to be marked HIT / MISS): IC 1613 leaves LOW (Upsilon 0.66 alone gives about +0.2 dex; gas pulls back
part); NGC 147 leaves LOW only through rotation, FRAGILE; bright M31 and MW classical move up by 0.05 to 0.1 dex, so the
FAILS HIGH of bright M31 deepens and MW classical stays CONSISTENT or tips.

## 6. Limits stated now

Spherical, equilibrium Plummer dwarfs; Wolf estimator; an instantaneous tidal cut; gas treated as spherical mass inside
r_1/2; Wheeler's rotation not de-projected; one metallicity for the SFH conversion. Literature values transcribed from arXiv
PDFs this day (Wheeler 2017, Geha 2010, Oh 2015) are recorded in inputs/; the Bell & de Jong coefficients are from memory
and PROVISIONAL. No LCDM-calibrated quantity enters a graded number. Nothing written outside this folder.

kappa = 1/2 FITTED; not theory closed. Relabels nothing.
