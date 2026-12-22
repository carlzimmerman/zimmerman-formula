# CLD08 plan: are the clusters' stars undercounted? (written before any cluster star mass or row was computed)

kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing. Not blind: the present rows, their star responses and SBC1's bracket cells (stars x 1.5, x 1.78) are known.
Looked at before this plan, none of it a cluster star mass: the table's columns, units and footprint; its mass scale against KiDS and MaNGA galaxies; how many eRASS1 clusters it covers (198); `cld08_scale.py`.

## What S1 is, and what it is compared with
S1 = Akino et al. 2022 relation at the catalogue M500, x 1.07. That paper: red members (and members with redshifts) above 1e10 Sun inside a cylinder of radius R500, ring 2 to 4 Mpc subtracted, satellites turned into a sphere with
an NFW of c 2.8, model magnitudes, one burst at z 3, solar, Chabrier. Its line is the centre of a log-normal with scatter 0.52 in ln: the MEAN star mass at given M500 is e^(0.52^2/2) = 1.145 (+0.059 dex) above it if the scatter is real.
A stacked lensing row needs the mean, so the graded count is a ratio of sums; the ratio of medians is printed beside it.

## (a) Count
- Clusters: eRASS1 primary, z 0.03 to 0.20, MGAS500, M500, R500 > 0, PCONT < 0.5, all 8 sectors of the ring R500 to 5 Mpc (at most 3 deg) with > 200 targets per deg2 and the disc > 150. Centre = X-ray position. Redshift = BEST_Z; for photometric ones the median of
  spectroscopic galaxies inside R500 within 0.03 (1 + z), three rounds down to 0.01 (1 + z), if at least 3. h 0.7, Omega_m 0.3 as in the catalogue.
- Members: projected inside R500 (catalogue), |z - zc| < 0.01 (1 + zc). Background: same window, ring 2 to 4 Mpc, per area, taken from the whole disc. Sphere: satellites x D(c 2.8); the central galaxy whole.
- Missing spectra: every target counts. In each cell (rings 0-0.3, 0.3-0.6, 0.6-1 R500, background ring; r < 17.5, 17.5-18.5, 18.5-19.5) the members with a DESI or SDSS spectrum (flag 0, -1) are weighted by targets / targets with spectra. Cells with fewer than 4 spectra take the all-cluster value.
- Light: r magnitude + 0.08 (DECam to SDSS r for red galaxies), distance modulus, K_r(z) of `cld08_scale.py` (half of it for galaxies with G_R < 0.75), Sun 4.65.
- Star mass, primary: LOGMSTAR + 0.310 (the column is FastSpecFit's, Chabrier stars, h = 1) minus one constant that puts the table's quiescent galaxies (spectra, z 0.03-0.20, M_r < -20) on the Chabrier single-burst scale of `cld08_scale.py` (3.16 at z 0.1): ratio of sums. The same number with the
  column's own scale is printed. WEIGHT is the group finder's internal weight, not a completeness: not used.
- Faint end: satellites divided by the part of a Schechter light function (M* -21.7 - 0.8 z, alpha -1.05) above r = 19.5. Bracket alpha -0.90 / -1.20. No cut at 1e10 in the graded number; like for like with the cut printed.
- Central galaxy: brightest member (any flag) within 200 kpc. None found: Akino's central relation, share printed. Compared apart with Akino's central relation and, for light lost in big galaxies, with the Siena atlas magnitudes (SGA-2020, on disk) where matched.
- Bins lg M_gas < 12.2 (printed only), 12.2-12.8, 12.8-13.2, > 13.2. Number per bin: lg of (sum counted) / (sum of Akino's relation without light between galaxies, same clusters), bootstrap over clusters. Headline = inverse-variance mean of the three bins; a slope with lg M_gas is used for the rows
  only if it is 2 sigma from zero, clamped to 12.5-13.6.
- Error: bootstrap, plus 0.06 (burst tables on disk against the ones Akino used), 0.02 (bands), 0.02 (sphere), 0.03 (faint end), and half the difference between the two treatments of missing spectra.
- Second route: total light x colour-based ratio, lg M/L = 1.097 (g-r) + constant, same constant rule. Third, printed: the table's own assigned redshifts taken as they are.
- Variations printed: ring 3-5 Mpc; z < 0.12; c 1.8 / 3.8; PCONT < 0.1; spectroscopic cluster redshifts only.

## (b) Scale, fixed now: **+0.18 +- 0.08 dex over the Chabrier single burst** (bracket 0 to +0.29)
Mean of dynamics (+0.23: ATLAS3D +0.17, Posacki +0.16, MaNGA models on disk +0.29) and spectral lines (+0.14: centre +0.18, whole galaxy +0.09), each averaged over a cluster's light (satellites at 153 km/s, central at 280 km/s with 20 %); error = half the difference and 0.065 in quadrature.
Against it: single massive galaxies with Milky-Way-like stars (SNELLS lenses, some line studies) give 0 to +0.08. **Dynamical values assume an NFW halo**; the law's boost takes about the same share inside R_e (15 to 18 % against 11 %). Coefficients of the relations other than Kravtsov's text are recalled, not read.
The framework's own rows on the same scale: SQM1 +0.11 to +0.21 (canonical), to +0.19 (alt); EIM1 above Kroupa by +0.03 to +0.25; EMR1 +0.28 to +0.36 / +0.20 to +0.28 on GAMA's lighter scale.

## (c) Light between galaxies, fixed now: **0.18 +- 0.10 of (central + satellites) instead of 0.07: +0.044 +- 0.037 dex** (bracket 0.07 to 0.45). Values recalled except Akino's and Kravtsov's, which are on disk.

## Words, for each part and for the sum
Error >= 0.10 (what JCF1 already allows for the stars): NO POWER. Else centre >= +0.05 and >= 2 errors: STARS UNDERCOUNTED; <= -0.05 and 2 errors: OVERCOUNTED; else HOLDS.
Sum = (a) + (b) + (c); its error drops the 0.06 of (a), because the sum rests on the absolute scale of (b), whose error holds it.

## Rows
Centres enter whatever the words, because (a) and (b) share the burst scale and only their sum is physical. (a), (b), (c) on rows whose stars come from Akino's relation: KiDS (7), HSC (2), eFEDS (2), XXL, CCCP, CLASH. LoCuSS (K-band light) and SPT (fitted masses): (b), (c). X-COP: (b), and 8/12 of (a), (c) (4 of 12
clusters have Kravtsov's direct count with extrapolated centrals). Printed variant: (a) on eRASS1 rows only.
Change of a row: form B, KiDS by the stored star-share grid, others by a curve through the stored cells at stars x 1, 1.5, 1.78; standard cosmology, JCF1's stars +0.10 cells, extended with the same curvature 1 + f 10^x. Terms: sx = error of the sum. No other term is touched. Each part alone is also run.
KiDS's own 15 keys on LSC1's calibrated shear (`LEG_bin_G0`) at x 1.5, x 1.78 and at the sum, both h, both footings: a key over 2 that was not over 2 is a BREAK.

## Checks
KA1 SBC1's median star shares from my code path (0.323, terciles 0.577 / 0.318 / 0.222; HSC 0.23) to 0.002. KA2 clusters with published stars inside the footprint: Kravtsov's A2029, MKW3s, A2052 (satellites, their R500) and LoCuSS clusters with K-band light: mean lg ratio within 0.15.
MUTATE the same clusters moved to random covered positions (5 each): the sum must fall to 0 within 2 errors and below 5 % of the real one. Second route within 0.05 of the first.
