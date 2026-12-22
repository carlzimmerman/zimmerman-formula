# CLD09 plan, written before any shear about an eFEDS cluster was formed

Known when writing: the lane's text in FROZEN_CRITERIA.md, LSC1 (HSC above KiDS by 0.073 +- 0.037 dex on eRASS1 clusters), the eFEDS rows (+0.273 / +0.389 for form B). Done so far: the field cut-outs, the
known answer (13 eRASS1 clusters in the field, KiDS-Legacy, and 15, KiDS-1000: stored shear returned to 3e-13), HSC's own stacked points read off the paper's figure 11 (data over its model 1.03 +- 0.05 at 0.71 to 3.05 Mpc),
cluster counts, and the expected errors from source weights only. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy, never a particle. Information only.

## Clusters
Chiu et al. 2022 table C1 joined by name to Bahar et al. 2022 table 2. Secure ones (no star, f_cont < 0.2), 0.05 <= z <= 0.5 (the record's range), X-ray centre on a covered 1.5 arcmin cell of KiDS-Legacy, at least half of the 3 Mpc circle covered: 139.
Two mass bins on Chiu's M500 (posterior median, R > 0.5 h^-1 Mpc column, h 0.7): below and above 1e14 M_sun (56 and 83), matched to the rows "5e13" and "2e14". Reported only: three bins (13.9, 14.25), two redshift bins (0.3).
## Shear
X7's estimator with KLC1's catalogue (KiDS-Legacy), as copied in cld09_lib.py: Z_B > z_l + 0.2, Z_B <= 1.2, eight bins 0.15 to 3 Mpc, m0 = -0.01; patch leakage coefficients stored by KLC1 (never the per-tile ones); 6 accepted randoms of 10 at 1 to 3 degrees (record's rule, seed 20261221);
LSC1's calibration factor f(z_l), whole-bin n(z). Boost: source weight per covered area, clusters over randoms, per radial bin, multiplies the data. Distances: flat, Omega_m 0.3, h 0.7 for the comparison with HSC; the record's table at h 0.672 and 0.686 for form B.
**Graded band: 0.67 to 3 Mpc (four bins)**, the band of the eFEDS rows and of the paper's fit (R > 0.71 Mpc).
## Predictions
- HSC: the paper's own model for the same clusters. M_WL = b_WL(M500, z) M500 (eq. 45), NFW with Diemer and Kravtsov 2015 concentration, its miscentring (f 0.54, 0.61 scale radii), averaged over the mass posterior and the 0.238 intrinsic scatter, reduced shear.
  No neighbours' term in the primary: the paper fits an NFW alone out to 5 Mpc, so M_WL already holds it. The version with the term added is a sweep.
- Form B: the record's predictor with GLC3's outer gas (as in JCF1's rows), per cluster from Bahar's gas inside R500, stars from the function behind the rows' shares (0.37 at 2e14, 0.60 at 5e13). A gas upper limit is replaced by the expected gas below that limit: the paper's gas relation
  (eq. 70) at the cluster's mass, log-normal scatter 0.30, cut at the limit. Brackets: the limit itself; those clusters left out.
- Standard cosmology: M500 = baryons / (0.90 x 0.157), JCF1's `shear` (NFW, neighbours' term, reduced shear), own distances.
- One filter for all three: amplitude = sum W D F / sum W T F with W = 1 / error^2 and F the HSC prediction. Measured gas is noisy, and a filter built from it would bias the ratio low.
## Errors
Bootstrap over clusters (3000, seed 20261221); if 20 sets of shifted positions scatter more than 1.3 times the bootstrap, their scatter is used. HSC's calibration: 0.034 dex for all and for the heavy bin, 0.048 for the light bin (A_eta 16.5 %, B_eta 0.155 of table 2, turned into mass at fixed count
rate and into shear with slope 0.75). KiDS's own calibration 0.010. Total = quadrature.
Expected (shape noise only): 0.032 dex for all, 0.036 heavy, 0.073 light. Total for all about 0.048: -0.21 dex would show at 4.4 sigma. **The test has power.**
## Word, on r = lg(KiDS / HSC), all clusters, graded band, total error s
KIDS CONFIRMS HSC: |r| <= 0.10 and (r + 0.21) / s >= 2. KIDS READS LOWER: r <= -0.10 and r / s <= -2. KIDS READS HIGHER: r >= +0.10 and r / s >= 2. Otherwise NO POWER.
[FRAGILE] if any of these changes it: sum-over-sum estimator (the record's); bands 0.46 to 3, 0.67 to 1.42, 1.42 to 3; no boost; no randoms; field-wide randoms; no leakage correction; n(z) carried with Z_B, mean shift only; Z_B > z_l + 0.3; mass columns R > 0.2 median and R > 0.5 ensemble; no miscentring;
no scatter average; neighbours' term added; record's distance table; ExtLike >= 12 only; coverage >= 0.8; f_cont < 0.3; KiDS-1000.
## Checks
Known answer (above) and the stored leakage template. Second route for r: (a) KiDS-1000 shapes with its own factor; (b) own unbinned fit, one amplitude over all sources, with the calibrated n(z) and shear bias of each tomographic bin used directly and no radial bins. Agreement wanted: 0.03 dex for (b), 2 sigma of the paired difference for (a).
Closure: the HSC prediction put on noise-free sources must come back as 1.00 +- 0.03. Null: cross shear within 2.5 sigma of zero. Source bins (Z_B to 0.7, 0.9, 1.2) must agree with each other (p > 0.01).
Mutations: shifted positions give no signal (mean of 20 sets within 3 sigma of zero); a signal 0.21 dex lower put on the rotated real sources is called READS LOWER in at least 90 % of 100 trials, the unchanged signal CONFIRMS in at least 90 %.
## Output
r with errors, all and per mass bin; KiDS over form B and over standard cosmology on the same clusters; HSC over form B on the same clusters. shifts.json: d = w r with w the inverse-variance weight of KiDS against HSC, per row from its own mass bin, both models, both h (the ratio does not depend on h); extra error 0 (the
weighing by two surveys makes the row's error smaller, which the tool cannot take). Printed beside it: rows weighed by KiDS alone, and a joint fit in which the shear-scale terms act on the eFEDS rows in proportion to each survey's weight. d is entered whatever its sign or size.
