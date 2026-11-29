# KRR1 FROZEN CRITERIA: re-read the large-radius KiDS lensing for form B's rule-5 truncated halo

Written 2026-11-24 before any graded number. sha256 in FROZEN_SHA256.txt. Never edited after; changes go to AMENDMENTS.md
(POST HOC if after numbers). Scratch DATA lane, CPU only, nice 19, < 4 GB, < 2 h. Nothing committed. Adopts nothing.
kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle. Both footings,
never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2 (SRH1's exact digits as NDT1).

## 1. Data (raw ESD first)

B21 Fig-3 isolated KiDS-bright ESD_t(R) in 4 stellar-mass bins x 15 radii, ESD / bias, covariance / bias column, full
60x60. Units h70; H0 = 70 assumed for both footings (disclosed; footing h 0.674 ignored, as the record does). Graded
points: R >= 0.08 Mpc (11 radii x 4 bins = 44). Radius groups:
G100 = [0.08, 0.13] Mpc (0.089, 0.121), G200 = [0.15, 0.25] (0.164, 0.223), G300 = [0.28, 0.45] (0.304, 0.413),
G1M = [0.50, 1.10] (0.561, 0.762, 1.037), G3M = [1.30, 2.70] (1.409, 1.915, 2.604).

## 2. Models (each gives the stacked ESD, projected from its 3D M(r); point baryons; Newtonian projection)

- **Form B, T0 (graded):** M(r) = M_b [1 + min(X(x), S)], X(x) = (sqrt(1 + 4x^2) - 1)/2, x = r / r_M, r_M = sqrt(G M_b / a0),
  S = D X(x_k), D from CLA2's S1 table (NDT1's Dsup, log-interpolated 9.4 -> 10.45, clamped), x_k from RRG1 rows
  (log-interpolated in log M_b over NDT1's LMS, clamped). Graded cell z 0.3, k 2 and k 3. S2 and S3 reported.
- **Form A (reference, not a word):** M = M_b [1 + X(x)], to r = 100 Mpc.
- **LCDM comparator (graded with the same corrections, reported word):** M* point + NFW to R200c, M200c from Moster 2013
  (inverted, z = bin median), c from Duffy 2008 (200c, full sample), at H0 70, Om 0.315.
- **Stacking (base treatment for every model):** model ESD averaged over the bin's lenses in lr_lenses.npz (log Mgal
  histogram, 0.05 dex; lens z = bin median for LCDM). The QX5 single masses are used only in the known answers.

## 3. Corrections (applied to the MODEL side, identically for form B, form A and LCDM)

- **(a1) measured neighbours, primary.** SLS1's `ex230` excess pair counts (real - background, W 230, raw, no flux
  correction), per lens, mapped to each B21 bin by weighting SLS1's gM groups with the bin's log Mgal histogram (both
  types, all z, both environment halves). Each neighbour of log M_b in ME carries its theory's own halo: form B T0
  (same S rule), LCDM NFW (from M* = M_b / gas factor, inverted record's gas formula), form A law halo (linear sum,
  reported; NFS1's total-field reading = summed-field bracket reported as -0.20 x linear). Linear superposition for form B
  and LCDM (both gravitate as mass). Stacked neighbour ESD from the cylinder masses: ESD_nb(R) = M2_nb(<R)/(pi R^2) -
  Sigma_nb(R).
- **(a2) statistical two-halo, favourable bracket (MODEL-DEPENDENT).** In place of (a1): b xi_lin(r) rho_m projected,
  xi from Eisenstein-Hu no-wiggle P(k) at the footing's QX15 parameters (sigma_8 computed from A_s, reported), linear growth
  to the bin z, Tinker 2010 bias of the LCDM M200c for that M*, counted only at 3D r > r_ex (LCDM: R200c; form B: x_ta r_M
  from RRG1, i.e. outside the patch). For form B the favourable corner also adds NDT1's T1 outer reference dust (SRH1
  halo, at rest, inside r_ta). Form A gets no (a2) (it already extends to infinity).
- **(b) hosted-lens contamination.** Stack = model + c_F ESD_host, host = 3 x the lens's Mgal at offset 0.68 R_h,
  R_h = min(3 Mpc, sqrt(G Mgal / 1e-15)), with the theory's own halo. c_F central 0.013, bracket 0.005-0.024 (SLS3/SLS4).
- **(c) stellar-mass systematics (EMR1).** Lens, neighbour and host baryon masses (and M* into the SHMR) shifted by +0.095
  dex (GAMA scale) for all types, plus an IMF shift on the bin's early-type fraction (lr_lenses typ): central +0.15,
  bracket 0 to +0.24. Unfavourable end of (c): no shift at all.

Corner definitions: **CENTRAL** = (a1) + (b) 0.013 + (c) +0.095 / early +0.15. **FAVOURABLE** (to the model being
graded) = per correction the end that raises that model's ESD the most at 1-3 Mpc, chosen per model: (a1) or (a2), c_F
0.005 or 0.024, (c) top or none. **UNCORRECTED** = none of (a)-(c) (the raw re-read).

## 4. Statistic, lines, words

Per radius group g (pooled over the 4 mass bins, full covariance of the group's points): A_g = (m^T C^-1 d)/(m^T C^-1 m),
sigma_g = (m^T C^-1 m)^(-1/2). Report log10 A_g (data over model, dex). Group passes iff |A_g - 1| <= 2 sigma_g.
Global: chi2 of the 44 points against the model with no free number; passes iff p >= 0.01.
Model passes a corner iff all five groups pass and the global chi2 passes.

Words for form B (per footing, from the graded cell z 0.3, k 2 and k 3, supply S1):
- **TRUNCATION PASSES KiDS AFTER CORRECTIONS**: passes at CENTRAL for both k. Name which corrections carry it: a
  correction carries it if removing it alone (setting it to none) makes CENTRAL fail.
- **NOT SEPARATED**: fails at CENTRAL but passes at FAVOURABLE (any k), or passes at CENTRAL for one k only.
- **STILL FAILS**: fails at CENTRAL and at FAVOURABLE for both k. "By how much" = the worst group's log10 A at FAVOURABLE
  and at CENTRAL.
- **NO VERDICT**: any KA fails.
The same words are reported for LCDM (as "LCDM PASSES / NOT SEPARATED / FAILS") and form A (reference).
Say whether a pass rests on (a2), T1 or the IMF part of (c): (a2) and T1 are model-dependent; the IMF top is a
literature bracket, not a measurement; (a1), (b) and the GAMA scale are measured by the record.

## 5. Known answers (NO VERDICT if KA1-KA5 fail)

- KA1: PD1 P2 from PD1's rule (S = 10.82 M_b, z 0, QX5 points, statistic vs law): 1.34 / 1.39 within 0.01.
- KA2: NDT1 T0 S1 z 0.3 KiDS max |shift| over k 2 / 3: 1.40-1.49 / 1.44-1.53 within 0.01 (z 0 cells reported too).
- KA3: form B with S = infinity equals form A ESD to 1e-6 (relative).
- KA4: projection: point mass ESD = M / (pi R^2) and deep-law SIS ESD = v^2 / (4 G R) (v^4 = G M_b a0, far from r_M,
  r_max 100 Mpc) within 1 % at R 0.5-2.6 Mpc.
- KA5: neighbour machinery: one point neighbour of mass m at s = 0.5 Mpc gives ESD = m / (pi R^2) at R >= 0.7 Mpc and
  ~0 at R <= 0.35 Mpc within 1 % of m / (pi R^2) evaluated at R.
- KA6 (reported): sigma_8 from A_s in 0.78-0.84; NFW ESD vs the Wright & Brainerd closed form within 2 % (untruncated).

## 6. MUTATE (must bite)

- MU1 neighbour term off at CENTRAL ((a1) -> 0): form B's G3M log10 A must move by >= 0.02 dex.
- MU2 supply x 0.5 at CENTRAL: form B's G300 and G3M log10 A must each rise by >= 0.05 dex.
- MU3 truncation off: form B equals form A (KA3) and its word must change from form B's word if form B fails.
- MU4 plant: replace the data by form B's own CENTRAL model (same covariance, no noise): the word must read PASSES with
  every A_g = 1 to 1e-6; plant of the form A model must give form B a failing group if form B and form A differ by > 3
  sigma in any group.

## 7. Hand estimate (before any number)

ESD of a 2e12 Msun point mass at 1 Mpc is 0.64 Msun/pc^2 against B21 bin 4's 3.1; at 2.6 Mpc 0.09 against 0.77. So
UNCORRECTED form B is low by about 0.6-0.7 dex at 1 Mpc and 0.9 dex at 2.6 Mpc (smaller than PD1's 1.34 because
PD1 compares with the law in g space). (a1) is negative (SLS1's deficit of neighbours), so it worsens form B; (b) is
<= 2 % of a host term; (c) raises form B by <= 0.33 dex (point-mass ESD is linear in M). (a2): a b ~ 0.8 two-halo term
at 2 Mpc is ~0.3-0.8 Msun/pc^2, comparable to the data, so with (a2) + T1 the outer groups could be reached; G300 and
G1M probably still short.
- Form B: STILL FAILS 55 %, NOT SEPARATED 40 % (carried by (a2) + T1, model-dependent), PASSES 5 %.
- LCDM: 1-halo only fails G1M / G3M (85 %); at FAVOURABLE (a2) passes the outer groups (60 %).
- Form A: high-mass bins sit 1.3-1.8x above the law (SLS1 / EMR1); fails at UNCORRECTED (60 %), closer at CENTRAL.

## 8. Files

krr1.py -> krr1.json / krr1.out (all corners, KA, MU); RESULT.md; AMENDMENTS.md if needed; run_commands.txt.
