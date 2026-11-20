# ESH1 frozen criteria: the same eRASS1 clusters on independent shear (row 20, outer cluster shear)

Written 2026-11-19 BEFORE any model (form B, Newton-on-baryons, LCDM) was compared with these data. Data have been extracted
and looked at (not blind, as OCS1). Hash in `FROZEN_SHA256.txt`. Amendments go in `AMENDMENTS.md` before the comparison they affect.
kappa = 1/2 and X FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. Nothing here
edits the scorecard or row 20; this lane reports a word per dataset.

## Question
Row 20 FAILS because the record's own stack (326 eRASS1 clusters x KiDS-1000, top MGAS500 tercile M3) is flat at 2-3 Mpc:
+0.24 dex above form B in the 2.06-3 Mpc bin, and the shape residual (outer bin minus bin 6) is +0.16 dex. Does the same
eRASS1 cluster population, with INDEPENDENT shear, show that flat outer shape?

## Datasets (inventory made before freezing)
- **HSC (primary).** Okabe et al. 2025, A&A (arXiv 2503.09952): eRASS1 primary clusters x HSC-SSP S19A shear. 78 clusters, Table
  with name, z, richness, M500^WL, M200^WL, c200^WL, flags (63 association, 12 poor-fit, 3 misassociation). All 63 association
  clusters match the eRASS1 primary catalogue v3.2 by name (catalogue MGAS500, R500 per cluster). 41 of 63 fall in the record's M3
  MGAS500 range (above X7's 2/3 quantile 1.73e13 M_sun): 12 / 15 / 14 in the z bins (0.1-0.2] / (0.2-0.4] / > 0.4.
  Observable: stacked Delta Sigma_+ (reduced-shear estimator, Sigma_cr-weighted, w_i ~ <Sigma_cr^-1>^2 / (e_rms^2 + sigma_e^2)),
  r in h70^-1 Mpc physical, Omega_m 0.3, h 0.7. Extracted from vector figures (`esh1_extract.py`):
  - **H-Z**: fig. 6, three z bins (26 / 20 / 17 clusters), 12 log bins 0.1-3 Mpc each, diagonal errors (paper's covariance has
    shape noise + LSS + photo-z; only the diagonal is drawn). The PRIMARY dataset: the three bins graded and combined.
  - **H-A**: fig. 5 bottom, all 63 association clusters, 6 log bins. Same clusters as H-Z: a cross-check, not combined with H-Z.
  - H-poor (12 poor-fit) is NOT graded (selected on a poor NFW fit, with neighbouring haloes by the paper's own reading); reported only.
- **DES Y3** (Grandis et al. 2024, arXiv 2402.08455): only fig. 2, |raw g_t| in 5 z x 5 richness bins, with NO error bars, raw (no
  member-contamination or selection-response correction), binned in eROMaPPer richness (not in the catalogue on disk), DES footprint
  membership not on disk. **NOT EVALUABLE** for a graded word. Swing anyway: a descriptive, model-free read of the outer slope of the
  richest bins (no verdict), in `esh1_aux.py`.
- **KiDS team** (Kleinebreil et al. 2024, arXiv 2402.08456): same KiDS-1000 shear as the record's stack (not independent shear), but
  an independent PIPELINE. Fig. "comp_KiDS_DES_means": (DS_DES - DS_KiDS) / DS_DES vs R for 125 clusters seen by both surveys.
  Descriptive read of the outer bins only (no verdict on the law): does DES see less outer signal than KiDS on the same clusters?

## Models (all forward-modelled into the H-Z / H-A observable, per cluster, then stacked)
- **Form B**: the record's predictor, read only, through OCS1's `ocs1_formb.py` route (ZN4 chain "fs" mode; OTA1 rule as a
  bracket). Per cluster: Mg500 = catalogue MGAS500 x 1e11 x 10^0.005 x q^2.5, R500 = catalogue R500 x q, z = catalogue z, q = qd(z, h)
  (catalogue h 0.70 -> the record's DM(z, h)). Cells f* {0.034, 0.0615} x h {0.672, 0.686}. Footings: the cold-share function is
  called with "canonical" (a0 9.3603e-11) and with "alt" (a0 1.132e-10); if the two agree to 1e-6 one profile serves both (as OCS1/OTA1).
  Conversion to the data's units per cluster: DS_70(r) = q DS_rec(q r) (Sigma_cr scales as 1/D).
- **Newton on baryons**: the same chain's baryon mass Mb(r) alone (gas + stars, no cold share).
- **LCDM-WL**: NFW with each cluster's paper M200^WL, c200^WL (h70, rho_cr(z) of Omega_m 0.3) + linear two-halo (Tinker 2010 bias
  at M200m, Planck18 xi, colossus), the paper's "calibrated masses".
- **LCDM-cat**: NFW from catalogue M500 (Diemer & Joyce 2019 c) + two-halo, as RT20.
- **Reduced shear** for every model: f = DS / (1 - Lz Sigma), Lz = <Sigma_cr^-1> of the cluster.
- **Stack weights** per cluster: W = n_bg(z_l) <Sigma_cr^-1>^2 / D_A(z_l)^2 (sources per physical annulus x per-source weight),
  with a model HSC source n(z) ~ z^2 exp(-(z/z0)^1.5), z0 = 0.6 (median about 1.0), background z_s > z_l + 0.2 (the paper's P(z)
  cut, simplified). The same weights for every model. Model stack at each data radius r (the paper's weighted harmonic mean radius):
  sum W f(r) / sum W. Bracket: equal weights.

## Bands and statistics (HSC; r in h70^-1 Mpc, the data's own units)
- OUTER band: 1.9 <= r <= 3.05 (the record's 2.06-3 Mpc at h 0.672 is 1.98-2.88 here). H-Z: the r 1.98 and 2.63 points; H-A: r 2.35.
- ANCHOR band: 0.5 <= r <= 1.4. H-Z: r 0.64, 0.85, 1.12; H-A: r 0.76, 1.33.
- In each band: L = log10(sum w d / sum w p), w = 1/sigma^2 (OCS1's `stat`), sigma_L from the weighted mean; Z = sum w (d - p) / sqrt(sum w).
- **Primary: anchored shape residual A = L_out - L_anc**, sigma_A = sqrt(sigma_out^2 + sigma_anc^2) (diagonal, so conservative), Z_A = A / sigma_A.
  Insensitive to the gas normalisation and to the overall mass scale. Row 20's own value: A = +0.16 (bin 7 - bin 6), L_out +0.24.
- Secondary: level L_out, Z_out.
- H-Z combined: inverse-variance mean of the three bins' A (and of L_out).

## Words (per dataset, per footing; f* x h cells must agree, else NO VERDICT (cells disagree))
Shape (primary):
- **PASSES**: |Z_A| <= 2 and sigma_A <= 0.12 (form B's shape holds; row 20's shape does not replicate).
- **STILL FAILS**: Z_A > 2 and A >= +0.12 (data flatter than form B, row 20's signature replicated on independent shear).
- **FAILS LOW**: Z_A < -2 and A <= -0.12 (data steeper than form B).
- **NO VERDICT**: sigma_A > 0.12 (no power to tell 0 from +0.24 at 2 sigma); or |Z_A| > 2 with |A| < 0.12.
- **NOT EVALUABLE**: the dataset cannot be forward-modelled honestly.
Level (secondary): same words on (L_out, Z_out, sigma_L).
- **FRAGILE** flag: the word changes under any of these brackets: equal weights; OTA1 rule; reduced shear off; the one cluster with
  table-vs-catalogue dz > 0.1 (J094844.3+020019) dropped; gas mass x 10^{+-0.04}. The FRAGILE flag is reported, the central word stands.
- Power (INJ): Z_A that the row-20 shape (+0.16 dex on the outer band relative to the anchor) would give: 0.16 / sigma_A. Stated.
- The row-20 shape "replicates" only on STILL FAILS; "does not replicate" on PASSES or FAILS LOW.

## Checks
- **KA1 (known answer, the paper's own statement)**: LCDM-WL (paper masses, NFW + 2h) on H-A in the anchor band: |L_anc| <= 0.10 dex
  ("The stacked quantities coincide with the baseline with the WL mass"). Fail -> the LCDM-WL line is reported flagged; form B's
  word is not blocked (form B does not use it), but the stack machinery is then suspect and the words carry [KA1 FAIL].
- **KA2 (the paper's own fit curve)**: fig. 12's green line is the paper's single-NFW fit to the poor-fit stack, c200 = 1.16, lensing-weighted
  z 0.19. With c200 fixed at 1.16 and M200 fitted, my NFW (reduced shear incl.) reproduces the extracted curve's SHAPE with rms <= 0.01 dex.
- **KA3**: my wrapper reproduces OCS1's `formb_profile` for one cluster exactly (max |d| <= 1e-9 relative), and OCS1's stored K1 number
  (M3 2.06-3 Mpc bin pred 21.52 M_sun/pc^2 at f* 0.034, ZN4) is re-read, not recomputed (it is the same function).
- **KW**: the lensing-weighted mean z of the 72 measured clusters under my weights is within 0.04 of the paper's 0.21.
- **MUTATE (must bite)**: data radii read as h^-1 Mpc with h = 1 (r / 0.7) instead of h70^-1: A or L_out on H-A must move by > 0.05 dex.
  A second mutate: MGAS500 permuted among the 63 clusters (seed 7): H-Z per-bin form B L_out must move by > 0.05 dex in at least one bin.

## Hand estimate (before computing)
H-A falls from r DS 0.084 (r 1.33) to 0.077 (r 2.35): slope about -1.15; form B on M3-like clusters falls at about -1.1 to -1.4 there.
So: shape **PASSES** on H-A and H-Z combined, A about 0.00 +- 0.06 (no flat outer profile on HSC). Level: within +-0.15 dex of form B,
word PASSES or FRAGILE (gas-scale dependent, as OCS1). LCDM-WL: PASSES both (KA1 should hold). Newton-on-baryons: FAILS (too low by ~0.6-0.8 dex
in level; shape steeper). DES / KiDS-team: NOT EVALUABLE (descriptive only).
