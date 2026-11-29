# OCS1 independent outer cluster shear: FROZEN CRITERIA

Written 2026-11-19 before any independent data point was compared with form B or with LCDM. Not blind. kappa = 1/2 and X FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. Nothing here says the data favour the framework over LCDM. No new rule; form B's cluster prediction is used as on record.

## Target
Scorecard row 20 "Outer cluster shear" FAILS (CJ1 SCORECARD.md; ZN4, M3A1, FR1, OTA1). On the graded stack (KiDS-1000 shear around 326 eRASS1 clusters, M3 = top MGAS500 tercile, 109 clusters) the 2.06-3 Mpc bin reads A 1.61 against form B's 0.93: data above prediction by +0.24 dex. The question here: is that excess universal, or specific to the graded stack? The sibling lane RT20 red-teams the graded data; this lane uses only other shear data.

## What was looked at before freezing (disclosed)
- The record's code chain (X2, X30, X73, ZN1, ZN3, ZN4, OTA1) and RT20's frozen file (its disclosed numbers: graded M3 bin 2.06-3 Mpc 37.4 +- 2.9, bin 1.42-2.06 43.2 +- 4.2 M_sun/pc^2).
- K1 below (the record's own clusters only).
- For candidate datasets: paper texts (units, cosmology, samples, masses), and the raw PDF drawing coordinates of the Planck x HSC-Y3 stacked figure (marker pixel positions printed while writing the reader; not converted to Delta Sigma, not compared with any model).

## Predictor (`ocs1_formb.py`), reused exactly
Exec'd read-only from the record's files: F1's constants, distances DM(z, h), grids and dsig_from_sig; X2's project_floor; X73's GC2_EXT_CODE (beta-model gas, r_c = 0.15 R500, beta = 2/3, normalised to Mgas500 at R500, slope 2.7774 beyond R500 out to r_ta, x (1 + f*)) with X73's native constants and X30's r_ta_com; ZN1 zn1_fn ("fs" mode) with ZN3's three-mass shapes on ZN4's zn4_shapes.json, F3's background h; OTA1's OTA_CODE wrapper for the cold share counted once to turnaround. Newtonian projection of baryons + cold share (route E, X73's dvecN). Two variants: **ZN4 (the record's graded chain)** and **OTA1 rule** (reported). f* = 0.034 and 0.0615 (the record's two). Footings: in ZN1's "fs" mode the cluster prediction does not take the footing (OTA1 found canonical and alt agree), so canonical and alt are one number here; reported for both, never pooled.
Not ported: per-cluster miscentring and reduced-shear factors (M3A1: miscentring moves the 1.42-3 Mpc keys by < 0.04 in Z; kappa < 0.02 at 2-3 Mpc). Same omission for LCDM.

**K1 (done before freezing, record's clusters only):** M3, h 0.672, gas +0.005, W = 1/E^2 from X7's npz: predicted 2.06-3 Mpc bin 21.52 M_sun/pc^2 = 0.576 x 37.4 against the record's 0.93 / 1.61 = 0.578; bin 1.42-2.06 35.5 against 43.2 x 1.23 / 1.48 = 35.9. PASS (line 3 %).

## Datasets (independent shear; order of priority)
D1. **ACT DR5 SZ clusters x HSC-Y3** (Shirasaki et al. 2024, arXiv 2407.08201, PRD 110 103006), Fig. 7: three redshift bins (mean z 0.324, 0.567, 0.878; 32 clusters each), comoving R and Delta Sigma with h = 0.70, random-subtracted, errors from mocks (diagonal shown).
D2. **Planck PSZ2 clusters x HSC-Y3** (arXiv 2606.17984), stacked_model_fit figure: 19 clusters, per-cluster z and M_SZ tabulated (Table 1), z_eff 0.24, comoving units h = 0.70, random-subtracted, boost consistent with 1.
D3+ (only if time and a vector figure with published masses exist): CLASH (Umetsu+2016), DES Y1 / Y3 redMaPPer, HSC-XXL, eRASS1 x DES (raw reduced shear only: needs Sigma_crit per source bin, so NOT used), eRASS1 x KiDS (Kleinebreil+2024: same KiDS-1000 shear as the graded stack, so not independent; NOT used).
Numbers are read from the papers' vector PDF figures (`tools/pdfvec.py`: drawing operators, calibrated on the major tick marks of each log axis; calibration residual must be < 0.002 dex, check K2). Read-out values are saved as CSV with the calibration.

## Unit conversion (frozen)
R_phys = R_com / ((1 + z_eff) h), Delta Sigma_phys = Delta Sigma_com x h x (1 + z_eff)^2, h = 0.70 for D1 and D2.

## Baryon model per dataset (frozen brackets)
SZ-selected samples: M_SZ / M_UPP are hydrostatic-scale masses (Y-M calibrated on X-ray hydrostatic masses), so the gas comes from the X-ray hydrostatic gas fraction at that mass:
- Mgas500 = f_gas x M_SZ, **f_gas central 0.120, bracket 0.100 to 0.145** (REXCESS / Planck-XMM / X-COP hydrostatic f_gas,500 at 3-7 x 10^14 M_sun).
- R500 from M_SZ with rho_c(z) of the catalogue cosmology (h 0.70, Omega_m 0.30); then the record's qd conversion of catalogue distances (Mgas x qd^2.5, R500 x qd) at h 0.672 (the record's headline cell).
- Stars: the record's f* (0.034, 0.0615) on the gas, as in GC2.
- D1: one cluster at the bin's mean z with the bin's mean M_UPP (2.41, 2.39, 2.09 x 10^14 h^-1 M_sun). Scatter bracket: mean of predictions over a lognormal of 0.15 dex around the mean (reported).
- D2: per-cluster M_SZ and z (18 with a mass), equal-weight stack of predictions (per-cluster lensing weights not published; equal weights vs weights proportional to (1+z)^-2 reported as bracket).

## LCDM reference (identical handling)
NFW (colossus, Diemer & Joyce 2019 c(M)) + linear two-halo term (Tinker 2010 bias, colossus Planck18 linear P(k)), summed, same unit conversion, same band statistic. Two masses: (a) the paper's own lensing-calibrated mass (D1: M500 = B x M_UPP with B 1.3, 1.6, 1.6; D2: M500 = M_SZ / 0.731), which was fitted to these same data and is a calibrated reference, not a test; (b) the uncalibrated hydrostatic mass M_SZ (B = 1).

## Statistics (frozen)
- **Outer band:** data points with physical R in [1.9, 3.3] Mpc (covers the record's 2.06-3 bin; if none, the single nearest point to 2.5 Mpc). L_out = log10(sum w d / sum w p) with w = 1/sigma^2; Z_out = (sum w (d - p)) / sqrt(sum w), diagonal errors (covariance not published as numbers; off-diagonal terms make Z optimistic: stated).
- **Slope:** log-slope of data between the mid band [0.8, 1.6] Mpc and the outer band (inverse-variance means at their weighted log radii) against the predicted slope at the same radii.
- **Anchored residual:** L_out - L_mid, where L_mid is the same log ratio in [0.5, 1.4] Mpc (insensitive to the baryon normalisation).

## Words (per dataset, ZN4 chain; OTA1 reported beside)
- **STILL FAILS:** Z_out > +2 and L_out >= +0.12 dex (half the graded excess) at f_gas central, in both f* cells.
- **PASSES:** |Z_out| <= 2 in both f* cells at f_gas central.
- **FAILS LOW:** Z_out < -2 (data below form B) in both f* cells.
- **NO VERDICT:** sigma(L_out) > 0.12 dex (no power to see the graded excess), or the f* cells disagree, or a check fails.
- **FRAGILE** tag: the word changes between the f_gas bracket ends (0.100, 0.145) or between D2's two weightings.
- A dataset's redshift bins (D1) are graded separately and then combined (inverse-variance on L_out) for the dataset word.

## Universality (lane answer)
- **EXCESS UNIVERSAL:** at least two independent datasets read STILL FAILS with L_out within 0.12 dex of +0.24.
- **EXCESS NOT REPRODUCED:** every dataset with power (sigma(L_out) <= 0.12) reads PASSES or FAILS LOW, or its L_out is below +0.12 dex.
- **MIXED:** anything else. Row 20 is never edited here; its survival on independent data is reported.

## Checks
- K1 (above, PASS).
- K2: axis calibration residual < 0.002 dex per axis; each figure's legend marker excluded; number of read points equals the paper's bin count inside the axes.
- K3: the LCDM reference (a) with the paper's own calibrated mass must fit its own outer band at |Z| <= 3 (the paper fitted it, with a different model), else the read-out or units are suspect: NO VERDICT for that dataset.
- MUTATE: read D2 with the x axis taken as physical instead of comoving (no conversion): L_out must move by > 0.05 dex, else the band statistic is not reading the radius.

## Limits stated in advance
Gas is inferred from hydrostatic scaling, not measured per cluster; form B's amplitude scales close to linearly with the baryons, so the f_gas bracket maps to about +-0.08 dex. Per-cluster weights (D2) and individual masses (D1) are not public. Diagonal errors only. Read-outs from figures carry the figure's rounding of nothing (vector) but the publisher's plotting.
