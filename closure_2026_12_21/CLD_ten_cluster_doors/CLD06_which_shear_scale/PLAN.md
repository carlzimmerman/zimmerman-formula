# CLD06 plan: which shear scale (written before any number of this lane is computed)

kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; moves no gate word. Sign: s_X = lg(shear of survey X / true shear), dex of
lensing signal (not mass). The tool ADDS a centre to data / prediction, so cen_X = -E[s_X].

## Seen before writing
All rows of JCF1 / LSC1; the printed survey numbers (DES - KiDS -0.117 +- 0.066, HSC - KiDS +0.212 +- 0.082, relation tables); the two comparison figures as pictures;
LSC1's bands (inside +0.125, outside +0.043). One web page (arXiv 2504.01076, Chiu et al. 2025): it reports the published version of the KiDS paper as HSC about 30 % above KiDS
at about 4 sigma in surface density while the shear profiles agree, DES against KiDS a marginal 2.3 sigma, and gives HSC's own relation (A 0.93 in the units used here at 2e14, slope 1.50, scatter 0.56).
Zenodo 22914838 page read for file name and size. No survey ratio, DES level or joint number of this lane has been computed.

## Pieces of evidence and how each enters
1. **Shared clusters (KiDS paper v1, on disk).** The axis label of its figure divides by HSC's (DES's) signal, not by KiDS's. If the digitised points return the printed means this reading is used:
   s_H - s_K = -lg(1 - 0.212), s_D - s_K = -lg(1 + 0.117). The record's reading (divide by KiDS) and the published "30 % at 4 sigma" (both readings) are variants.
2. **Fitted count-rate relations.** Posteriors from the vector figure: one-dimensional marginals plus pairwise correlations from the contours, joined by a Gaussian copula. For each relation the
   mean lensing signal at given count rate and redshift, over P(M | CR, z) = mass function x log-normal(scatter and count error), NFW of the shear mass M x exp(b_WL) (each paper's own bias table).
   Printed beside it: the plain inverse of the mean relation, and masses with and without b_WL, to show which step turns the order of the surveys round.
3. **Our own stacks (LSC1 part A)**, KiDS-Legacy and HSC over the same catalogue-mass halo. Split by radius, by cluster redshift and by KiDS field (north / south: HSC overlaps the north, DES the south).
   Boost on the data (the gate grader's convention) is the main version here.
4. **Obscuration (new).** The KiDS team injected galaxies and found that cluster galaxies hide 5 to 12 % of the sources at 1 Mpc. The record's boost factor counts sources against random points without
   this, so its KiDS signal is too low by lg(1 / detection). Their global model (R0 0.734 Mpc, exponents 0.264 and -0.146, f(z) read off their figure) is applied per cluster and radial bin; richness from
   lambda = 40 (M500 / 3e14)^0.9. Error: half of the correction (their model is for KiDS-1000, our rows are Legacy). It raises the KiDS rows, which works against form B.
5. **HSC source redshifts.** Parent n(z) of the HSC-Y3 shape catalogue (tomographic densities 3.77, 5.07, 4.00, 2.12 per arcmin^2, recalled, not on disk), the paper's selection P(z > z_l + 0.1) > 0.98 with
   scatter 0.05 (1 + z), weights <1/Sigma_crit>^2; true redshifts moved by +0.115 +- 0.055 (0.9 to 1.2) and +0.192 +- 0.088 (above 1.2). Check: source densities near 12 at low and 2 at high redshift. Enters as a
   known part of s_H, centre and error at the HSC rows' lens redshifts. Brackets: no shift above 1.5; scatter 0.04 and 0.07.
6. **Same lens galaxies.** Slope of amplitude with source redshift x difference of effective source redshift (HSC minus KiDS) at lens redshift 0.2 to 0.4; error = slope error plus the printed extra scatter between
   source bins, divided by the square root of the bins per survey, times sqrt 2.

## Likelihoods
- **W (sets the word):** unknowns s_K, s_H, s_D and one common yardstick (the count-rate masses). Data: 1; the three amplitudes over the yardstick (DES from 2; KiDS and HSC from our stacks, 3 + 4, since the papers'
  KiDS and HSC relations use the same shear); 5; 6. Shared noise is in the covariance: KiDS shape noise common to 1 and 3, HSC noise common to 1 and 3, by the fraction of shared clusters (swept 0 and x 1.5).
- **T (goes to the tool):** the same without our own stacks and without the DES relation, because the joint fit's rows ARE those KiDS and HSC stacks: entering them again would count their noise twice. The DES relation enters
  the joint fit as the extra row instead.
- Prior on each survey's remaining error: normal, width tau, tau flat between 0.01 and 0.15 dex and marginalised; printed at 0.03, 0.059, 0.12 too.
- Known double use left in T: the 48 and 125 shared clusters are partly the rows' clusters. An extended joint fit in this lane's script carries that covariance; if its p differs from the tool's by more than 0.05 that is said first.

## Word (W, against the mean of the three surveys weighted by 1 / (0.059^2 + own error^2))
HSC HIGH: HSC >= +0.03 dex above the mean and 2 sigma. KIDS LOW: KiDS <= -0.03 and 2 sigma. BOTH. Else UNDECIDED. [FRAGILE] if it changes under: the other readings of 1; T's pieces only; without 3; without the DES relation; the paper's KiDS and
HSC relations in place of our stacks; without 4; covariance 0 or x 1.5.

## DES row
Clusters: eRASS1 primary catalogue, 0.1 < z <= 0.6, EXT_LIKE >= 6, M500 1e14 to 1e15, count rate and gas > 0; two rows, split at catalogue M500 = 2.5e14. Data side: DES shear mass M x exp(b_WL) from the mean signal at
each cluster's count rate and redshift, applied as a ratio to the catalogue's own mass (joint relation, same machinery), NFW band 0.714 to 3.05 Mpc as the eFEDS row. Prediction: form B from catalogue gas (x 10^0.005), stars S1 of
mic1_inputs.py, GLC3's outskirts M1 (record's outskirts beside it). Lensing weights (1 / Sigma_crit)^2 / D_l^2, at most 150 clusters per row drawn once with a fixed seed. Both h, both footings, standard cosmology by CAG5's rule.
Same for the KiDS-only and HSC-only relations. Words as CAG5. Then the joint fit with the DES rows added (own scale term, gas and stars shared).

## Shifts
shifts.json: terms cen and tau from T; row changes for the seven KiDS rows from 4 (data up, so d > 0) with their errors, same for both models. Nothing is left out because it hurts.

## Checks
KA1 the tool unchanged. KA2 the joint relation (A 0.64, B 1.38, F -0.30, G 0.29, scatter 0.98, recalled) must return the catalogue's M500 from CR500 and z: median within 0.03 dex; if not, the ratio route is replaced by the DES masses directly.
KA3 digitised points return the printed means (0.02). KA4 LSC1's +0.073 +- 0.037 returned. KA5 HSC's relation against HSC's direct stack and KiDS's against KiDS's on the same clusters. MUTATE-1: sign of HSC - KiDS reversed must turn HSC's centre round.
MUTATE-2: DES amplitude x 2 must move the DES row by 0.10 dex or more. Second route: scales by a grid integral instead of linear algebra; DES row at fixed mass and redshift cells instead of per cluster.
Expected: mixed. If KiDS is low, form B gets worse, and that is said first.
