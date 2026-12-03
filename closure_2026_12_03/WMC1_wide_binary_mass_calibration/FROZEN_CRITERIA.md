# WMC1 frozen criteria: does DR4's own mass calibration explain the low-mass wide-binary excess?

POST HOC, information only. Written and committed alone before any WMC1 number is computed. Changes no registered
word. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## Question

AST1 (origin 154af786f4) found, unregistered, that the low-mass half of the registered DR4 primary wide-binary
catalogue (7,416 pairs, M_tot below its median 1.2535 Msun) shows larger r_b than the high-mass half:
D = +0.061 +- 0.019 at fixed s (an independent re-check reproduced +0.0611 +- 0.0183, 7 of 7 bins, and showed it
tracks mass / absolute magnitude, not apparent G or distance). The catalogue masses are an exact function of M_G
(`wide_binary_pipeline.mass_of_MG`). A relative mass error of about 12-13 % between the halves (low-mass masses too
low) would make the whole D, since vtilde scales as M_tot^-1/2.

BMS1 (origin c59caa83c0, `partA_dr4.json`, `primary_per_component`) measured r(M_G) = M_DR4 / M_chain against DR4
dynamical SB2 masses in bins of M_G: ln r = -0.098, -0.143, -0.118, -0.077, -0.098, -0.001, +0.090 for bins
0.6-3, 3-4, 4-5, 5-6, 6-7, 7-8, 8-9 (errors 0.019-0.062); 9-11.1 NOT EVALUABLE. These values were seen before this
file (they are BMS1's published result). WMC1 asks: once each star's mass is put on DR4's dynamical scale, does D
go away?

## Data and model (read-only)

- Data: `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv` (7,416 pairs); G magnitudes
  from `stage_A_nss0.npz` by source_id; M_G = G + 5 - 5 log10(d_pc).
- Model: DP8's registered model population (`dp8_sepbins.model_population()`), unchanged. Model masses are true
  masses with 5 % noise, so the model is not corrected; only the data masses are.
- r_b per bin = median(vtilde_data) / median(vtilde_model) - 1, vtilde < 6, separation edges 2-3-5-7-10-15-20-30 kAU,
  bins with < 30 data pairs dropped; bootstrap B = 400. D = inverse-variance mean over bins of (r_b low - r_b high),
  data and model both split at the data median of M_tot (recomputed after correction).

## Correction

Per star: M_corr = M_chain x r(M_G), r(M_G) = exp(ln r) interpolated linearly in M_G between BMS1 bin MG_mean values,
held flat beyond the first and last evaluable bins (so M_G > 9 takes the 8-9 value). M_tot,corr = M1,corr + M2,corr;
vtilde_corr = vtilde x (M_tot / M_tot,corr)^(1/2). Calibration error: 200 draws of every bin's ln r from N(mu,
sigma_mu), independent bins; sigma_cal = std of D_after over the draws.

## Primary statistic and words

D_before (uncorrected) and D_after (corrected, central r), at fixed s. sigma_after = sqrt(sigma_boot^2 + sigma_cal^2).
Reduction R = D_before - D_after with sigma_R = sigma_cal (the bootstrap is common to both and cancels to first order;
the code also prints a paired-bootstrap sigma_R and the larger of the two is used).

- **EXPLAINED**: |D_after| < 2 sigma_after AND R >= 2 sigma_R.
- **PARTLY EXPLAINED**: R >= 2 sigma_R AND |D_after| >= 2 sigma_after.
- **NOT EXPLAINED**: R < 2 sigma_R (the calibration does not move D measurably), whatever D_after is.
- **MADE WORSE** (a sub-case printed beside NOT EXPLAINED): D_after - D_before >= 2 sigma_R.

## Footings

At fixed s the statistic contains no a0 (the split is in mass, the bins in s); both footings give the same number by
construction and are printed as one row labelled "both". Secondary (information): the same at fixed s / r_M,
printed separately for canonical (a0 = 9.36e-11) and alt (1.13e-10). Never pooled.

## Variants (information only, printed, do not change the word)

- V1: stars with M_G > 9 (outside BMS1's reach) dropped instead of held flat.
- V2: BMS1's secondary system-light estimator in place of the primary.
- V3: overall weighted mean r_b (all pairs) before and after.

## Twins and checks (must pass for the word to stand; otherwise the word is NO WORD)

- K1: D_before reproduces AST1's +0.061 within 0.003.
- T1 (planted calibration error): subsample the model population to 7,416 pairs (fixed seed), treat it as data,
  corrupt its masses by 1 / r(M_G) (BMS1 central, applied to the model stars' M_G from `MG_of_mass`), compare with
  the uncorrupted full model. Then apply the WMC1 correction. Must read EXPLAINED in at least 8 of 10 subsample seeds.
- T2 (null): the same subsamples without corruption, correction applied anyway: |D_after| < 2 sigma_after in at
  least 8 of 10 seeds (the correction must not create an excess from nothing).
- M1 (mutant): the correction applied with the wrong sign (r -> 1/r) to the real data must not read EXPLAINED.

## What this does not do

It does not refit gamma, does not touch the registered chain or its sigma_sys (BMS1's sigma_sys term stays an owner
decision), and says nothing about form B or LCDM: both predict Newton here. It asks only whether a known data
calibration accounts for an unregistered pattern.
