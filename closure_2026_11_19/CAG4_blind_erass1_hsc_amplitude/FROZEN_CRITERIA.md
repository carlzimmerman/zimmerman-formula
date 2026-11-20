# CAG4 (blind): form B's lensing amplitude on eRASS1 clusters with HSC-SSP shear: FROZEN CRITERIA

Written 2026-11-19 before any model number was set beside any data number. Blind lane: no sibling lane folder (ESH1*, CAG*, KXR1*, SPL1*) and no LEAD_CALL file was opened; no commit log was read. Read only: OCS1's predictor route (`ocs1_formb.py`) and RT20's LCDM chain and result (the record's KiDS stack: form B low by +0.24 dex at 2.06-3 Mpc on the top gas tercile; LCDM on catalogue M500 matches there). kappa = 1/2 and X FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. No rule is proposed or adopted; the scorecard is not touched.

## Data (own extraction, `cag4_extract.py`, done before freezing; disclosed)
Okabe et al. 2025 (arXiv 2503.09952, A&A, eRASS1 primary clusters x HSC-SSP S19A / HSC-Y3 shapes). Fig. 6: stacked Delta Sigma_+ for the 63 association clusters (not misassociated, not poor-fit) in three redshift bins, 0.1 < z <= 0.2 (26), 0.2 < z <= 0.4 (20), z > 0.4 (17), plus the 12 poor-fit clusters (not graded). 12 log bins, 0.1-3 h70^-1 Mpc (physical; edges read from the drawn horizontal bars: ..., 0.548, 0.727, 0.966, 1.282, 1.702, 2.260, 3.0), point radius = weighted harmonic mean; units 10^15 h70 M_sun Mpc^-2 (x 1000 -> M_sun pc^-2); cosmology h 0.70, Omega_m 0.30. Read from the vector PDF drawing operators: axis calibration residual 4e-6 (x) and 2e-5 (y) dex; 12 points per set; error bars symmetric (diagonal only; the paper's covariance is not published). Cluster list: the paper's Table A (78 rows: 63 other, 12 poor-fit, 3 misassociated; bin counts 26 / 20 / 17 reproduced from the table's z). Matched by name to the eRASS1 primary catalogue v3.2 (on disk): all 63 are in it; one (J085230.8+002509) has no MGAS500 (-1e11 sentinel); one (J094844.3+020019) has catalogue z 0.351 against the paper's 0.490.
Fig. 12 (poor-fit stack) curves read as polylines for the code check K2 only.

## Predictions (per cluster, stacked with the frozen weights; `cag4_models.py`)
- **form B, ZN4 chain** (the record's graded cluster chain, exec'd read-only via OCS1's `ocs1_formb.py`): catalogue MGAS500 and R500 (h 0.70) -> record's distances (x qd^2.5, x qd, h 0.672), beta-model gas + slope 2.777 beyond R500 to r_ta, stars x (1 + f*), cold dark energy share from ZN1/ZN3 "fs" on ZN4's shapes; Newtonian projection. Mapped back to the data's units: R_rec = R70 qd, Delta Sigma_70 = Delta Sigma_rec qd. f* = 0.034 and 0.0615 (both graded). Footings: canonical a0 9.3603e-11 and alt 1.132e-10 are both run (the footing argument is passed to zn1_fn); in "fs" mode the footing is expected not to enter (OCS1 / OTA1 found canonical = alt); if they differ, both are graded.
- **form B, OTA1 rule** (cold share counted once to turnaround): reported beside, not the headline.
- **Newton on baryons**: the same gas + stars profile, no cold share, Newtonian.
- **LCDM (a) WL**: the paper's per-cluster M500^WL -> NFW with Diemer & Joyce 2019 c(M) + linear two-halo (Tinker 2010 bias, colossus, flat h 0.70, Omega_m 0.30, sigma8 0.81).
- **LCDM (b) catalogue**: the same on catalogue M500.
- **LCDM (K3)**: the paper's own per-cluster NFW fits (M200^WL, c200^WL), one-halo only: the known-answer, not a test.
Missing gas: J085230.8+002509 gets MGAS500 = (median MGAS500 / M500^WL of the other matched clusters) x its M500^WL and R500 from M500^WL at its z (catalogue cosmology). For LCDM (b) it gets M500 = M500^WL. J094844.3+020019: catalogue gas and R500 used as listed; the lensing evaluated at the paper's z.
Not modelled, for every model alike: reduced shear (< 0.015 dex beyond 0.5 Mpc), miscentring (the paper finds X-ray miscentring small), neighbours' baryons for form B (RT20 sizes it at -0.006 to -0.045 dex at 2-3 Mpc; stated, not added).

## Stack weights (frozen)
Per cluster, per unit physical area: w = n_bg(z_l) <Sigma_cr^-1>^2 / D_A(z_l)^2, with a Smail source n(z) (alpha 2, beta 1.5, mean z 1.0) cut at z_s > z_l + 0.3. Bracket: equal weights.

## Bands and statistic (data's native h70 physical radii)
- **IN (level)**: points with 0.5 <= r <= 1.4 Mpc (three points per bin: 0.64, 0.85, 1.12).
- **OUT (level)**: points with 2.0 <= r <= 3.0 Mpc (one point per bin, r 2.63, annulus 2.26-3.0). Bracket OUT-WIDE: 1.7 <= r <= 3.0 (adds r 1.98, annulus 1.70-2.26).
- Per z bin and band: L = log10(sum w_i d_i / sum w_i p_i), w_i = 1/sigma_i^2; sigma_L = sqrt(1 / sum w_i) / (weighted mean d) / ln 10.
- Combined over the three z bins: inverse-variance mean of L; Z = L / sigma_L.
- **Anchored shape**: A = L_OUT - L_IN per bin, sigma_A = sqrt(sigma_OUT^2 + sigma_IN^2) (diagonal), combined inverse-variance. A is insensitive to the baryon normalisation.
- Diagonal errors only: the LSS term correlates the outer bins, so Z is optimistic (stated).

## Words (form B, ZN4 chain; applied to OUT, IN and A separately; OUT is the headline, the record's row-20 analogue)
- **STILL FAILS**: Z >= +2 and L >= +0.12 dex (half the graded +0.24 excess), in both f* cells and both footings.
- **PASSES**: |Z| <= 2 in both f* cells and both footings.
- **FAILS LOW**: Z <= -2 in both f* cells and both footings (data below form B: a failure the other way, named as such).
- **NO VERDICT**: sigma_L > 0.12 dex (no power to see half the graded excess), or the f* cells / footings disagree, or Z >= +2 with L < +0.12 dex.
- **NOT EVALUABLE**: a check K1-K3 fails, or a band holds no point.
- **FRAGILE** flag: the word changes under any one bracket: weights (equal), units (no qd map, h 0.70 native), OUT-WIDE band, sample (drop J085230.8+002509 and J094844.3+020019), f* (if the cells already disagree the word is NO VERDICT), OTA1 rule in place of ZN4 (reported; counted for FRAGILE).
- The same statistic is reported for LCDM (a), (b) and Newton on baryons, with the same words, for comparison. No word here edits any scorecard row.

## Hand estimate (before any run)
Typical cluster here: M500 2-4 x 10^14 M_sun, Mgas500 2-4 x 10^13. On the record's KiDS top tercile, data / form B was about +0.0 to +0.08 dex inside 2 Mpc and +0.24 at 2-3 Mpc. Expect here: L_IN about 0.0 +- 0.1, L_OUT about +0.2 +- 0.1, A about +0.2; LCDM (a) about 0.0 +- 0.05 in both bands; Newton on baryons about -0.9 dex (a probe on one synthetic 3 x 10^13 gas cluster gave form B / Newton about 10 at 0.5-2.6 Mpc). Power: the 2.63 Mpc points carry 0.12 / 0.07 / 0.05 dex errors (high / mid / low z), so sigma(L_OUT) about 0.036 dex combined.

## Checks
- **K1 extraction**: calibration residual < 0.002 dex per axis; 12 points per set; bin membership counts equal the paper's (26, 20, 17). (Done: PASS.)
- **K2 code and units known-answer**: my NFW Delta Sigma reproduces the paper's own NFW curve in Fig. 12 (magenta, NFW component of the poor-fit stack, M200 = 0.31 x 10^14 h70^-1 M_sun quoted, lensing-weighted z 0.19): a two-parameter fit (M200, c200) to the read curve over 0.1-3 Mpc must give max |residual| < 0.02 dex and M200 within 20 % of 0.31 x 10^14. Also the green single-NFW curve (c200 = 1.16 quoted) fitted with c fixed at 1.16 must give max |residual| < 0.02 dex.
- **K3 known-answer on the stacks**: the paper's own per-cluster NFW fits (M200^WL, c200^WL), stacked with the frozen weights, must reproduce the data's IN band: combined |L_IN| <= 0.10 dex. If it fails, the weights / units are suspect: NOT EVALUABLE.
- **K4**: the two-halo term at lg M200c 14.44, z 0.30 within a factor 1.5 of DR6's 1.29 / 1.44 / 1.60 M_sun pc^-2 at 1.42 / 2 / 3 Mpc (RT20's K3 reference); closed-form NFW against colossus's NFW to 1e-4.
- **MUTATE (must bite)**: the three data profiles cyclically permuted among the z bins (high-z data on the low-z clusters, etc.): L_IN of form B (ZN4, f* 0.034) must move by > 0.05 dex in at least two of the three bins, else the statistic is not reading the data. Run as `--mutate`, separate outputs.

## Limits stated in advance
Diagonal errors from a figure (no covariance); a single 2.26-3 Mpc annulus per bin; stack weights are a proxy (per-cluster lensing weights are not published); catalogue MGAS500 carries its own model (beta-model fit to eRASS1 counts) and Eddington bias; the redshift bins are not mass bins, so this is the whole association sample, not the record's top gas tercile.
