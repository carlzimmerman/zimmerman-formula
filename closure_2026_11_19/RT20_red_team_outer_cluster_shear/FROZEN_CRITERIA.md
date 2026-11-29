# RT20 red team of the outer cluster shear row (scorecard row 20): FROZEN CRITERIA

Written before any corrected comparison and before any LCDM model number. Not blind. kappa = 1/2 and X = 5.41 FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. Nothing here says the data favour the framework over LCDM. Red-team of the DATA side only: no change to form B's prediction, no new rule.

## What was looked at before freezing (disclosed)
- The record's description of the data (LE1 table, X7 / F1 code, M3A1 and DR6 READMEs, OTA1 RESULT).
- The stacked M3 data vector from X7's per-cluster npz (h 0.672, W = 1/E^2, F1 boost B, X7 leakage leakP subtracted): 2.06-3 Mpc bin 37.4 +- 2.9 M_sun/pc^2, 1.42-2.06 bin 43.2 +- 4.2. These are data only; no model was evaluated against them before this file.
- M3A1's bin split: bin 2.06-3 Mpc A 1.61 against form B pred 0.93 (Z +4.41 stat-only); so form B is low by log10(1.61/0.93) = 0.238 dex there.

## The data (as on record)
eRASS1 primary clusters (v3.2 FITS, X-ray centres) in KiDS-1000 boxes, 0.05 <= z <= 0.5, 326 kept; KiDS-1000 shear, point Z_B > z_l + 0.2, inverse-Sigma_crit^2 weights, m -0.01; 8 log bins 0.15-3 Mpc physical; random subtraction (5-6 randoms per cluster at 1-3 deg); boost B = den/den_r (< 1); terciles by catalogue MGAS500; OUTER band = bins 6-7 (1.42-3 Mpc). G-OUT-M3 = top MGAS500 tercile, 109 clusters.

## Data-side effects examined (each labelled POST HOC; none is a rule)
Already measured on record and only collected here: miscentring (M3A1), boost (C4a, B = 1), n(z) / Sigma_crit (C4c), randoms (C4d), PSF leakage (C4e), Eddington on MGAS500 (C1a), correlated neighbours / two-halo (DR6, GC1).
New in this lane:
- E1 LCDM identical-chain prediction: per cluster, catalogue M500 (eRASS1, WL-calibrated LCDM masses) -> NFW (M200c via concentration), one-halo DeltaSigma at the bin's area-weighted radius, plus a linear two-halo term (Tinker 2010 bias, Planck-like linear P(k)), stacked with the SAME per-cluster weights W x B as the data. Bracket: concentration Duffy08 vs Diemer-Joyce 2019, x 0.7 / x 1.3; 1h + 2h summed (upper) vs max(1h, 2h) (lower); M500 x 10^{+-0.1}. Reduced shear: bounded, not applied (kappa < 0.02 at 2-3 Mpc).
- E2 selection / projection boost of the outer profile from the mass-proxy selection (eRASS1 is X-ray selected and optically confirmed with eROMaPPer richness): bracket 0 (pure X-ray selection) to the DES redMaPPer-level large-scale boost, taken from the literature value found in the sweep (expected order +10 to +30 % at 1-3 Mpc); applied as data / (1 + b_sel(R)), identically to form B and LCDM.
- E3 literature sweep (2025-2026) for a newer outer cluster lensing profile (eRASS1 x DES/KiDS/HSC, DES Y6, KiDS-Legacy, Euclid, HSC) that could replace the graded data.

## Rule: the identical correction
Every data-side correction is applied to the data once, and both form B and LCDM are graded against the corrected data in the same bin, with the record's stat-only s scaled by the same factor as the data (multiplicative effects). Report form B's Z (G-OUT-M3 and the 2.06-3 bin) and LCDM's Z_L = (data - LCDM)/s for the same bins, side by side.

## Words (one per lane; precedence top down)
- **FAIL EXPLAINED BY DATA SYSTEMATIC**: (i) LCDM on the uncorrected data also sits below the 2.06-3 Mpc bin by at least half form B's gap (>= 0.12 dex) at the bracket centre, AND (ii) a data-side correction with a central (not upper-bracket) value supported on record or in the literature brings form B's G-OUT-M3 to Z <= 2 without taking LCDM below -2. Both are needed: a correction that only moves data down to form B while LCDM already fits the raw data would buy form B a closure by penalising the model that fits; that is not a data systematic.
- **FAIL STANDS**: LCDM fits the uncorrected outer bin (|Z_L| <= 2 at the bracket centre) or no supported central data-side correction reaches the +0.24 dex need (sum of supported central effects, sign kept, < 0.12 dex).
- **NO VERDICT**: neither of the above holds (e.g. LCDM also misses but no supported correction closes form B), or a check fails.
- **FRAGILE** tag: if the word changes between bracket ends of E1 or E2.

## Other keys
Any correction with radial reach (E2) is also applied at its own radial shape to the MID band (bins 3-5) and the outer terciles; report G-MID-T2 / T3, G-OUT-M2 and G-OUT-Mall with ZN4's (meas, pred, s) at gas +0.005. A correction that closes G-OUT-M3 but takes a passing key over 2 is reported as BREAKS OTHERS.

## Checks
- K1: own stack of X7's npz reproduces M3A1's ratio of bin 7 to bin 6 data (A ratio 1.61 / 1.48 within 1 %).
- K2: colossus NFW DeltaSigma against a closed-form NFW DeltaSigma (Wright & Brainerd) to 1 % at 0.5-3 Mpc.
- K3: two-halo term amplitude against DR6's direct number (Delta Sigma_2h about 1.4-1.6 M_sun/pc^2 at 2-3 Mpc for M3's median) within a factor 1.5.
- MUTATE: shuffle M500 across clusters; the LCDM stack must move (bites) or the weighting is not doing anything.

## Limits stated in advance
eRASS1 M500 are calibrated on weak lensing (DES Y3, KiDS-1000, HSC) under LCDM, so LCDM's prediction is partly tuned to shear data that overlap this one; that tilts the comparison toward LCDM fitting and is reported, not corrected.
