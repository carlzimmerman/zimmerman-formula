# CLD03 plan: eFEDS against XXL, written before any graded number

Lane text: `../FROZEN_CRITERIA.md`, CLD03. kappa = 1/2, 5.41 and L* FITTED. Footings printed side by side, never pooled. Cold dark energy, never a particle. Adopts nothing, moves no gate word.

## Not blind: what was seen before this file
- The rows (eFEDS +0.273 / +0.389, XXL -0.033), XGP1's cause table, GLC1's 0.27 dex between XXL's two mass scales, GPC1's gas comparisons (eFEDS 0.048 +- 0.033 below eRASS1; XXL 0.011 +- 0.088 above).
- By hand, from the two published gas relations at M500 2e14 (5e13), z 0.35: XMM gas in XXL (Akino et al. 2022) is 0.22 (0.17) dex above eROSITA gas in eFEDS (Chiu et al. 2022) at fixed HSC mass; at fixed gas the HSC mass differs by 0.17 to 0.22 dex.
- Checks already run: both stored rows return to 1e-4; the eFEDS gas radius is the R500 of Chiu's median mass without the core (offset 0.0001 dex); XXL signal-to-noise median 1.10, scatter 1.62 (paper 1.1, 1.6).
- Umetsu et al. 2020 (one page read): 8 log bins in 0.3 to 3 Mpc/h comoving; prior flat in the logs, M200 1e12 to 1e16 Msun/h, c200 1 to 20; linear signal-to-noise = weighted mean excess density over its shape noise; stacked M200 8.7 +- 0.8, average of single masses 8.0 +- 0.8 (1e13 Msun/h).
- **Expected:** XXL rises by 0.08 to 0.15, eFEDS moves little, 0.10 to 0.20 remains: PARTLY.

## Samples and statistic
- eFEDS: 434 clusters (contamination < 0.2). Mass: Chiu table C1, median, R > 0.5 Mpc/h, h 0.7. Gas: Bahar table 2 inside R500 (367 measured, 67 upper limits).
- XXL: the 42 clusters of the stored row (Eckert et al. 2016 gas, Umetsu et al. 2020 lensing).
- y = lg [M500 / M_pred(< R500)], R500 from the same HSC-calibrated, bias-corrected M500; baryons = gas inside it + stars from one relation (SBC1 "primary") at it. M_pred: form B with GLC3's outer gas (as JCF1), or standard cosmology M_b / (0.90 x 0.157).
- **D = y(eFEDS) - y(XXL) at the same baryon mass and redshift.** Fixed baryon mass, not fixed true mass, because both models predict mass from baryons, and because X-ray selection then drops out to first order.
- Matching: each XXL cluster takes its 5 nearest eFEDS clusters in (lg M_b / 0.15, lg(1+z) / 0.05); it counts if at least 3 lie within distance 2. Mean y of the matches; mean over XXL clusters.
- Upper limits: lg gas = a + b lg M500 + c lg(1+z) + normal scatter, fitted by likelihood with limits as limits (2 sigma: probability that a normal with mean at the true value and error limit / 2 lies below); limits replaced by 50 draws conditional on mass and redshift.

## XXL's mass level (cause a), the choice that matters
- **Primary: a stack-like fit, linear in the shear.** Each cluster's tabulated linear signal-to-noise is compared with that of an NFW halo of true mass M = 10^mu x M_pred, M solved with its own R500; mu by least squares with weights equal to the expected signal. Shear mass of a true mass M: 0.89 x (M E / 1e14)^1.09 / E x 1e14 (Umetsu's simulations as fitted by Akino et al. 2022).
  Noise per cluster: kappa0 x k(z), k from the survey geometry (22.1 galaxies per square arcmin, median source redshift 0.8), kappa0 from the clusters with signal-to-noise >= 3 and their own fitted masses.
- Second: the paper's bias-corrected, population-calibrated masses M500,MT, mean of the logs. Half the difference between the two is added to the error of D.
- If the stack-like fit fails its known answer, M500,MT becomes primary.

## Causes, one at a time from one base, then together
Base: both samples per cluster with the stored row's own recipe: ratio of sums, XXL's posterior mean masses at Eckert's r500,MT, his stars; eFEDS matched in the same way.
a statistic: median for mean; bias correction alone; M500,MT; stack-like fit; relation at fixed true mass against clusters at fixed gas; plus a mock of what the sum of posterior means returns. b aperture: r500 of the HSC mass in place of Eckert's radius. c gas: lg M_gas - 0.5 lg(L_bol R500^3) at fixed
temperature, eFEDS minus XXL, and the two papers' gas composition. d mock: one halo population, scatter in gas 0.20 (ends 0.074 and 0.39, natural log), luminosity scatter 0.7 correlated 0.9, XXL-100's flux limit and one three times deeper; the lean of D it returns is subtracted. e redshift: matched in baryons only. f stars: at the HSC mass in place of Eckert's.
**Joint: a, b, e, f as conventions; c and d at their measured value with their error (d: half its size), whatever their size or sign.**

## Errors and words
- Two-level bootstrap (XXL clusters x eFEDS clusters x draws); common calibration of each mass scale 0.045 dex each (Chiu's normalisation error 16.5 % / 1.58; Umetsu's stack 9 % and 5 % systematic; for the stack-like fit its own error and kappa0's instead of the 9 %); c's error; d's half size; half the difference of the two XXL masses.
- RECONCILED: |D| <= 0.10 and <= 2 sigma. REAL CONFLICT: |D| >= 0.15 and >= 3 sigma. PARTLY otherwise. NO POWER if sigma > 0.10. Worst of the two h.
- Second route: the two published relations at fixed true mass (2e14, 5e13, z 0.35) through the same predictor. FRAGILE if it, or any sweep, gives another word. Sweeps: 3 and 10 neighbours; limits dropped, at 1 and 3 sigma; Chiu's mass with the core and his random draw; scatter ends; z < 0.5; XXL class 1 only; stars x 1.5; M500,MT as primary; c left out.

## Checks
- Known answers: KA1 R500 (within 0.005 dex). KA2 stored rows (0.001). KA3 the limit-aware gas relation returns Chiu's eq. 70 at the pivot within 1.5 of its errors. KA4 the stack-like fit gives M200 of the 136 clusters within 1 sigma of 8.7 +- 0.8, and kappa0 within 25 % of survey numbers (shear noise 0.28 per component). KA5 42 random eFEDS clusters against the rest: D = 0 within 0.02 (200 tries); mock without scatter: 0 within 0.005.
- Mutations: eFEDS masses permuted (seed 7) raise the scatter of y by >= 0.10; eFEDS gas x 10^-0.20 moves D by >= +0.10.
- Standard cosmology: the same D, same words.

## Shifts for the shared tool
XXL row: its new y (a, b, f, no matching) minus the stored row; extra error sqrt(new^2 - 0.046^2). eFEDS rows: y of the clusters at the row's gas mass and z 0.35 (local fit) minus y of the relation, times the response of the row's excess density to mass, and the row's shear bias taken out as for XXL. c goes into the tool's eFEDS gas term only if it is 2 sigma; otherwise a second file shows it.
Both models, both h. The joint fit is reported before and after, better or worse.
