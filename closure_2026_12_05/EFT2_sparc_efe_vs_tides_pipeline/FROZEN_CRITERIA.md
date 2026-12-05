# EFT2 frozen criteria: the pasted SPARC external-field-versus-tides pipeline, built and run on data already on disk

**Status: FROZEN 2026-12-05, committed alone after INVENTORY.md (cc2e2a3127) and before any residual is formed against
environment in this lane's code.** Append-only; changes go in DEPARTURES.md, each committed alone before use.
**POST HOC, information only:** EFT1's slopes have been seen by this lane's author and by the owner; this lane changes no
row or gate word, adopts nothing, and adopts no reading of the frame question. kappa = 1/2 FITTED. Footings never pooled.
Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle.

**Seen before this file:** EFT1 (all of it); this lane's inventory (cut flow 175 -> 57; r(log e, log T) = +0.813, VIF 2.95;
distance reliability 0.96; Chae's field vs the catalogue's Spearman -0.03; every galaxy T < 0.05). No outer residual of this
lane has been formed.

## 1. The plan as pasted (a third party's specification, transcribed)

Objective: test whether the outer rotation-curve residuals of undisturbed discs follow the uniform external field
(proportional to M / D^2) or only tides (proportional to M R / D^3). a0 fixed at (1/2) c sqrt(G rho_Lambda), with a
sensitivity run at 1.2e-10 m/s^2.
1. Data: the SPARC master table, mass models and rotmod files; a public 3-D local-universe galaxy or group catalogue with
   distances and luminosities or masses (Cosmicflows-4, 2M++, or a Tully 2MRS group catalogue); each SPARC galaxy placed at
   its supergalactic Cartesian position.
2. Cuts, before any residual: quality flag 1 or 2; inclination above 30 degrees; at least 5 outer points with
   g_bar(R) < a0; the survival count logged at every cut.
3. Per galaxy at Upsilon_disk 0.5 and Upsilon_bulge 0.7 (plus a check with free Upsilon under Gaussian priors):
   g_bar(R) = [V_gas|V_gas| + Upsilon_d V_disk|V_disk| + Upsilon_b V_bul|V_bul|] / R; g_obs = V_obs^2 / R; the isolated law's
   g_iso with mu(u) = u / (1 + u); Delta_i = inverse-variance-weighted mean of log10(g_obs / g_iso) over R > 0.67 R_max; from
   the catalogue, excluding the galaxy itself and bound satellites within 2 R_max: e_i = |sum G M_j (r_j - r_i) /
   |r_j - r_i|^3| / a0 and T_i = [R_max / g_obs(R_max)] sum 2 G M_j / |r_j - r_i|^3; both with and without a halo-mass boost
   of the neighbours, both reported.
4. Weighted joint regression Delta_i = b0 + b_EFE log10 e_i + b_tidal log10 T_i, bootstrap of 5,000 resamples; a
   matched-control split: the top quartile of e_i with T_i < 0.05 against the bottom quartile of e_i, matched on baryonic mass.
5. Verdict rules: (i) b_EFE < 0 at more than 3 sigma while b_tidal is consistent with zero (or b_EFE stays beyond 3 sigma
   inside T_i < 0.05); (ii) b_EFE within 2 sigma of zero once T_i is controlled, or the signal follows T and not e;
   (iii) undecided: 2 to 3 sigma, or strong collinearity between e_i and T_i prevents separation.
Deliverables: one script `sparc_efe_vs_tides.py`, pinned dependencies, no hardcoded results; a per-galaxy CSV and JSON;
three plots: (a) Delta_i against e_i coloured by T_i; (b) the joint bootstrap distribution of (b_EFE, b_tidal) as contours;
(c) stacked outer rotation curves of high-e low-tide galaxies against isolated ones.

## 2. Changes this record makes to the pasted plan (each is a change, not the pasted text)

- **C1, data, no download.** SPARC, KT2017 and Tully 2015 are already on disk; the script takes local paths and downloads
  nothing (README says where each public file comes from). **Neighbours (PRIMARY rule "combined"):** KT2017 galaxies
  (galaxy level, each at its group's distance) with D <= 45 Mpc from the Milky Way, plus Tully 2015 nests (points at the
  luminosity-weighted position) with D > 45 Mpc; each galaxy's field summed inside a sphere of 150 Mpc around it.
  **Sensitivities:** KT2017 only; Tully 2015 only (own nest excluded when the galaxy is its brightest member, from table 5);
  spheres of 50 and 100 Mpc. Another catalogue is one more reader function. The published table's field (Chae et al. 2021,
  maxclu and noclu) is carried beside as a second e_i, with the catalogue's T_i. The owner's 19:22 UTC fetch GO was not used.
- **C2, the catalogue's frame.** Equatorial (J2000) Cartesian positions in place of supergalactic: the vector sum's
  magnitude and every distance are rotation-invariant, so e_i and T_i are identical.
- **C3, sample volume.** SPARC galaxies placed beyond 40 Mpc are not used (the near catalogue ends near 47 Mpc). Each
  galaxy is placed at the distance of its KT2017 match's group (all 57 match within 60 arcsec), so its own group's members
  sit at projected separations.
- **C4, masses.** Baryons-only: 0.6 L_K x 1.3 (stellar M/L_K 0.6, gas allowance 0.3 of stars). **"Halo-mass boost":** the
  catalogues' luminosity-based total masses (KT2017 logMK shared among members by K light; Tully 2015 Mlum), the standard
  picture's masses, tagged. Tully 2015 is rescaled from its H0 = 100 scale to the near catalogue's H0_cat (INVENTORY section 2).
- **C5, distance errors.** 100 Monte Carlo realizations, coherent per group (KT2017 e_Dist where measured, else 300 km/s /
  H0_cat; Tully 2015 300 km/s / H0_cat); per-galaxy sigma(log e), sigma(log T) and the reliability are reported.
- **C6, footings.** a0 = (1/2) c sqrt(G rho_DE) is the canonical footing 9.3603e-11 m/s^2 (**PRIMARY**); alt 1.1312e-10
  beside it; 1.2e-10 as the pasted sensitivity run; never pooled. kappa = 1/2 is FITTED.
- **C7, weights.** w_i = 1 / (sigma_Delta,i^2 + s^2), with sigma_Delta,i the inverse-variance error of Delta_i
  (sigma of log10 g_obs = 2 eV / (V ln 10)) and s the intrinsic scatter fitted by maximum likelihood to Delta alone (no
  environment). The pasted text says "weighted" without saying how.
- **C8, the cut's "outer points".** An outer point is R > 0.67 R_max; the cut needs at least 5 of them with g_bar < a0 (per
  footing); Delta averages all valid outer points. V|V| equals V^2 on disk (no negative disc or bulge velocities).
- **C9, verdict words** (the three numeric rules kept exactly; words renamed; two gaps given words; an order of evaluation):
  1. **UNIFORM-FIELD SLOPE BEYOND 3 SIGMA, TIDES FLAT** (rule i): b_EFE < 0, |b_EFE / sigma| > 3 in the joint fit, AND
     (|b_tidal / sigma| < 2 OR the e-only fit inside T_i < 0.05 gives b_EFE < 0 beyond 3 sigma).
  2. **UNDECIDED (collinearity)** (rule iii): strong collinearity, **frozen as |r(log e, log T)| > 0.8 OR VIF > 5**. The
     inventory measured r = +0.813: **this clause is the expected word for the catalogue's e and T on every footing** unless
     rule (i) holds first.
  3. **OPPOSITE SIGN (outside the pasted rules)**: b_EFE > 0 beyond 2 sigma.
  4. **NO UNIFORM-FIELD SLOPE ONCE TIDES ARE CONTROLLED** (rule ii): |b_EFE / sigma| < 2; with "(FOLLOWS TIDES)" appended
     when |b_tidal / sigma| >= 2.
  5. **UNDECIDED (2 to 3 sigma)** (rule iii).
  6. **UNDECIDED (tides load too)**: b_EFE < 0 beyond 3 sigma with b_tidal beyond 2 sigma and the T < 0.05 route failing.
  Sigma is the 5,000-resample bootstrap sd. **PRIMARY word:** canonical footing, catalogue field (combined, baryons, 150 Mpc),
  fixed Upsilon. Every other regression gets its word by the same rules as a reported sensitivity.
- **C10, power (added; the pasted text has none).** Before the data regression (section 4).
- **C11, free Upsilon is a FIT:** per galaxy, Gaussian priors N(0.50, 0.125) disc and N(0.70, 0.175) bulge, bounds
  0.05-2.0, the isolated law fitted over every valid point; Delta recomputed; reported beside, **no word**.
- **C12, the matched split:** each top-quartile-e galaxy with T < 0.05 is matched to the bottom-quartile galaxy nearest
  in log M_bar (M_bar = 0.5 L_3.6 + 1.33 M_HI), with replacement; D = mean(Delta_high - Delta_matched), bootstrap over the
  high galaxies (5,000). Reported, **no word**.
- **C13, form B and strong-equivalence meanings** (section 5) written before the data regression.

## 3. Predictions

**P1, the bare law with an external-field effect** [PREDICTION given the FITTED kappa], with e_i the kernel's Newtonian
external field (baryons; Chae's field is also Newtonian-of-baryons). Three formulas, each named:
- **(a) the record's algebraic angle average** (EFT1 / U320 `g_law_efe`);
- **(b) the one-dimensional formula on actual fields:** g (g + g_e) / (a0 + g + g_e) = g_N, g_e = nu(e_N) e_N a0;
- **(c) Chae et al. 2020 (ApJ 904, 51) eq. (6)**, nu_e(z) = 1/2 - A_e / z + sqrt((1/2 - A_e / z)^2 + B_e / z),
  A_e = e (1 + e / 2) / (1 + e), B_e = 1 + e [FROM THE LITERATURE (PROVISIONAL), read from the paper's HTML page]. The
  page describes it as an analytic one-dimensional fitting function from the simple nu with a uniform external field, not a
  fit to numerical AQUAL or QUMOND solutions; no numerically calibrated form was sourced.
The predicted deficit per galaxy (weighted like Delta over the same outer points) and its slope on the real design are
computed per formula; the boosted field is also run through each formula as an upper bracket (the bare law does not use
it). The record's actual-field reading (owner 2026-11-12) returns a baryon-sourced Newtonian field unchanged.

**P2, form B** [reading-dependent; the adopted theory does not choose]: no external-field effect. **REST**: no deficit for
any galaxy, slope 0. **SWEEP** (FCG1's L-ACT primary cell, `fcg1.json`, optional input): members graded INSIDE are
Newtonian beyond R_A; others unchanged; its projection on b_EFE and b_tidal is reported.

**P3, strong equivalence:** b_EFE = 0 at fixed tides by definition; b_tidal free (no LCDM stripping prediction is computed).

## 4. Forecast (committed alone, before the data run)

Per footing and regressor set (catalogue baryons PRIMARY, catalogue boosted, Chae maxclu), on the real Delta and errors:
- **Z:** 1,000 free joint permutations of (log e, log T) rows -> the no-effect distribution of (b_EFE, b_tidal).
- **Per formula:** b_pred (WLS slope of the noise-free deficits at the real e on the real design), its b_tidal partner, the
  bootstrap sigma of a planted dataset (deficits at a permuted e on that permuted design, 1,000 resamples), |b_pred| / sigma,
  and the **chance of clearing 3 sigma** = the fraction of Z realizations with (b_pred + b0_k - mean b0) / sigma < -3.
- **Pure-tide plants:** -beta z(log T) and -beta z(T), beta = the sd of formula (b)'s deficits; where they load (b_EFE and
  b_tidal in units of the Z sd).
- Form B SWEEP's projection.

## 5. Known answers (before the forecast is read; must pass before the data run)

KA1 a galaxy built from the law reads Delta = 0 (1e-12); KA2 g_bar equals the record grader's expression (1e-12); KA3 a
shuffled environment reads no slope (|mean b0| < 3 sd / sqrt(1000)); KA4 synthetic galaxies with each formula's planted
deficit and the real noise level recover the planted slope (300 draws, within 3 sd / sqrt(300)); KA5 every formula equals the
isolated law at e = 0, and (b) solves its own equation (1e-12); KA6 the positional match agrees with the record's CFG393 match
table for at least 95 % of the KT2017 matches.

## 6. What each word would mean (written before the data regression)

| word (PRIMARY) | P1 bare law | P2 form B, REST | P2 form B, SWEEP | P3 strong equivalence |
|---|---|---|---|---|
| UNIFORM-FIELD SLOPE BEYOND 3 SIGMA, TIDES FLAT | its sign seen; size compared with each formula's b_pred | its zero missed | compared with the SWEEP projection | its zero at fixed tides missed, unless the catalogue's T misses the real tides |
| UNDECIDED (collinearity) | nothing learned on the slope; the forecast says which formula the data could have seen | nothing learned | nothing learned | nothing learned |
| NO UNIFORM-FIELD SLOPE ONCE TIDES ARE CONTROLLED | missed for each formula whose forecast chance of clearing 3 sigma is high; untouched for a formula with no power | consistent | consistent if the SWEEP projection is within errors of 0 | consistent |
| (FOLLOWS TIDES) appended | as above | a tidal load is outside the law | as above | allowed (b_tidal free) |
| OPPOSITE SIGN | missed (every formula predicts b_EFE <= 0) | missed | missed unless the SWEEP projection is positive | missed (zero predicted); points to a covariate of e |
| UNDECIDED (2 to 3 sigma) / (tides load too) | not decided | not decided | not decided | not decided |

Results are written with what cuts against each side at equal strength, and never "confirms", "supports", "rules out",
"proves", "closes", "favours", "survives", "dead" or "wins".

## 7. Plots (data run)

matplotlib, PNG at 200 dpi and PDF. One y-axis each; units on axes; a title naming sample and footing; dark neutral text.
(a) Delta_i against log10 e_i, one sequential single-hue colour scale for log10 T_i with a colour bar, group members a
different marker shape. (b) the bootstrap cloud of (b_EFE, b_tidal) with 68 % and 95 % contours, the zero lines, and each
formula's planted expectation marked and labelled. (c) stacked residual curves log10(g_obs / g_iso) against R / R_max for
the high-e, T < 0.05 quartile and the bottom-e quartile, bootstrap bands, one dark solid and one light dashed, the isolated
law at 0, a legend with counts. Each figure is opened and checked before it is committed.

## 8. Compute

One process, `nice -n 17`, under 2 GB, minutes; outputs inside this folder; work/ git-ignored.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
