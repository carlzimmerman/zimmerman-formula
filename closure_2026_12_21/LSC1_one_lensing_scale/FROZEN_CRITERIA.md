# LSC1 frozen criteria: are the cluster samples on one lensing scale, and what does form B read when they are?

Committed alone before any script or number of this lane. kappa = 1/2, 5.41 and L* are FITTED. Footings (canonical a0 9.360324825e-11, alt
1.131203541e-10 m/s^2) are never pooled; they agree on the cluster path. Cold dark energy is a gravitating field component, never a
particle. Information only: this lane changes no gate word and adopts nothing.

## Why
CFF1 (668479d755) found that no function of the baryons fits all cluster samples, because samples disagree with each other. Two of the
disagreements may be about the shear, not about any theory:
1. The eRASS1 team compared surveys on shared clusters (arXiv 2402.08456 v1, Sec. 4.1): HSC minus KiDS +0.212 +- 0.082, DES minus KiDS
   -0.117 +- 0.066 (relative difference in lensing signal). A later HSC paper (arXiv 2504.01076, Sec. 5.1) quotes the published version as
   about 30 per cent at about 4 sigma. The published page could not be read, so 0.212 is primary and 0.30 is a variant.
2. CAG2's side numbers: on shared clusters pointed lensing gives M500 lower than the eRASS1 catalogue by 0.144 dex (LoCuSS, 15) and 0.163
   dex (CCCP, 17) while the gas agrees to 0.015 dex. "Not an aperture-matched number", never followed up.

## Not blind
Known before writing: the numbers above; RT20's KiDS-1000 against catalogue masses (heavy tercile: +0.03 / +0.01 dex at 2.06-3 Mpc, about
-0.08 at 1.42-2.06, about -0.09 at 0.46-1.42); CAG4 and ESH1's HSC against catalogue masses (+0.02 to -0.00); M3A1's row C4c (calibrated
redshifts raise the KiDS-1000 signal 9 to 15 %, logged as a bound, never applied to the gate); every level in MIC1 and CFF1.
Hand estimates: A +0.04 +- 0.04 after calibration; B -0.09; C leaves eFEDS failing and KiDS heavy near the line; D none.

## Part K: calibrate the record's KiDS stacks (this works against form B)
The record uses point redshifts Z_B in Sigma_crit and one shear bias, m = -0.01.
- KiDS-1000: factor F(z_l) from the SOM n(z) per tomographic bin, M3A1's C4c route.
- KiDS-Legacy: the n(z) files are not on disk. Each source in bin b is moved by <z>_b - <Z_B>_b, with <z>_b = 0.335, 0.477, 0.587, 0.789,
  0.940, 1.224 (arXiv 2503.19441 Table 1) and <Z_B>_b weighted from the catalogue. The same mean-shift recipe is run on KiDS-1000 (means from
  its n(z) files) and compared with the full n(z) there: R(z_l) = (F_full - 1) / (F_shift - 1). Legacy primary: F = 1 + R (F_shift - 1).
  Bracket: R = 1.
- Shear bias per bin: Legacy -0.023, -0.016, -0.011, +0.020, +0.030, +0.045 (same table); KiDS-1000 bins 3 to 5 -0.011, +0.008, +0.012
  (2402.08456 Table A.1), bins 1 and 2 set to -0.01. Applied as (1 - 0.01) / (1 + m), source weighted.
- Reported: the factor f(z_l) = F x 0.99 / (1 + m) at z_l 0.1 to 0.5 for both catalogues. It multiplies data and error alike.

## Part A: HSC against KiDS on eRASS1 clusters, our own measurement
Reference cosmology flat Omega_m 0.3, h 0.70. Bands: IN 0.46-1.42, OUT 1.42-3.05, ALL 0.46-3.05 Mpc.
- **Relay (primary).** Each survey's stack over the same template, a halo with the catalogue M500 (Diemer19 concentration, linear two-halo
  term, ESH1's code). HSC: Okabe et al.'s stacks at 0.1 < z <= 0.4 with ESH1's weights. KiDS: the record's estimator on its clusters at
  0.1 < z <= 0.4 inside the HSC clusters' M500 range, reweighted in three M500 bins to HSC's share of the template signal.
  delta = lg(HSC / template) - lg(KiDS / template). Errors: HSC's own, HSC cluster bootstrap from its per-cluster fits, KiDS cluster
  bootstrap.
- **Direct (reported).** The clusters present in both lists (30 by name): KiDS stack over the stack of HSC's own per-cluster halo fits, with
  the fit bias on HSC's own stacks removed.
- **Word** (relay, ALL, calibrated Legacy): **OFFSET CONFIRMED** if delta >= +0.04 and delta / sigma >= 2. **NO OFFSET** if delta <= +0.04
  and it is 2 sigma below the published +0.0835 +- 0.029 dex. Else **NO VERDICT**. FRAGILE if R = 1, KiDS-1000, uncalibrated Legacy, or no
  boost factor changes it.

## Part B: pointed lensing against survey lensing on heavy clusters
- P = lg(sum M_lens / sum M_cat) for LoCuSS and CCCP clusters matched to eRASS1 (CAG2's 15 + 17), both masses inside the pointed study's own
  r500; M_cat(<r) from the catalogue M500. Joint bootstrap over unique clusters, mean of the two samples.
- S = the same ratio from survey shear at catalogue M500 >= 5e14: H from HSC per-cluster fits (same aperture convention), K from the
  calibrated Legacy stack, ALL band. S = inverse-variance mean. The K ratio is in lensing signal, H and P in mass at fixed radius; both scale
  as the halo's amplitude.
- **Word: POINTED BELOW SURVEY** if P - S <= -0.05 at 3 sigma or more. **SAME SCALE** if |P - S| <= 0.04 with sigma <= 0.03. Else
  **NO VERDICT**. FRAGILE if any of these changes it: Duffy08 concentration; floors 4e14 and 6e14; aperture at the catalogue R500; LoCuSS
  only; CCCP only; HSC only; KiDS only; KiDS-1000.
- Reported: the trend of the pointed ratio with catalogue mass; X-COP's hydrostatic masses and SPT's lensing masses for matched clusters.

## Part C: form B (lambda = 1) with every sample on one scale
Measured stars, catalogue gas, both h (CFF1's table). KiDS rows: amplitude and error times f. HSC-shear rows (HSC outer and 0.5-1.4 Mpc,
eFEDS, XXL): level minus 0.0835, with 0.029 added in quadrature. HSC shape, pointed samples and X-COP unchanged.
- **Word: ONE SCALE CLOSES** if every |score| <= 2, else **DOES NOT CLOSE: (the failing samples)**. FRAGILE if the failing set changes under:
  part A's own delta; 0.114 +- 0.029; XXL not moved; KiDS-1000; GDC1 gas; HSC gas -0.092 dex; R = 1.
- Also reported: the plain mean offset of form B in dex per lensing source (pointed, KiDS, HSC).

## Part D: a physical function on one scale
CFF1's solver with part C's data. The HSC shift is free with its prior as one more score. Class C (only adds, never rises with mass) decides:
**A PHYSICAL FUNCTION EXISTS** if t* <= 2 through the real graders, else **STILL NONE**. Both layouts; class A reported.

## Checks
- KA1: ESH1's stored LCDM readings on HSC reproduced to 0.001 dex. KA2: RT20's stored KiDS-1000 heavy-tercile stack values to 1e-6 relative.
  KA3: M3A1's stored F(z_l) to 0.01. KA4: CFF1's scores at zero shift to 1e-9.
- KP: 200 mocks with the KiDS data replaced by the template lowered 0.10 dex plus its own noise: mean recovered delta within 0.015 of the
  plant, scatter within 30 % of the quoted error.
- NULL: KiDS cross shear over the template consistent with zero at 3 sigma.
- MUTATE: HSC radii divided by 0.7 (a unit slip): delta must move by more than 0.05 dex.
A failed check is reported and its part reads NOT EVALUABLE.

## What follows
Nothing is adopted. If C closes, whether the gate should be read on one lensing scale is Carl's decision, with a date. If B reads POINTED
BELOW SURVEY, no theory built from the gas can pass both groups on those clusters, and that is what gets reported.
