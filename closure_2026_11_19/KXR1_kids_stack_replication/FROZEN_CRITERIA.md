# KXR1 frozen criteria: is row 20's flat outer KiDS shape a product of the record's stacking pipeline?

Written 2026-11-19 before any number below was computed in this lane and before any external profile was read.
Read before freezing (the record's own words only): RT20, OCS1, OCS1R, SHP20 RESULT.md; M3A1 README; the code of
F1 / X2 / X7 (estimator, randoms, weights). kappa = 1/2 and X are FITTED. Cold dark energy is the record's cold component,
never a particle. Not theory closed. Nothing here edits row 20 or the scorecard, and nothing here says the data favour the
framework over LCDM. Not blind (the graded numbers are known: bin 7 2.06-3 Mpc, slope -0.39 +- 0.33 vs form B -1.34).

## Object under test
The record's stack: 326 eRASS1 clusters x KiDS-1000 (X7's `x7_measure_percluster.npz`), M3 = top tercile of MGAS500
(109 clusters). Per bin j: d_j = sum_c W_cj B_j (D_cj - leakP_cj) / sum_c W_cj B_j, W = 1/E^2 (E < 1e8), B_j = sum den / sum den_r
over all 326 (the grader's `nsum`, as RT20 and M3A1). Bins: 8 log bins 0.15-3 Mpc, centres RC = geometric means.
Shape statistic: s_d = ln(d_7 / d_6) / ln(RC_7 / RC_6) (bin 6 = 1.42-2.06, bin 7 = 2.06-3 Mpc).
Form B slope s_B per cell from M3A1's stored split (pred_j = d_j x pred/A): cells f* {0.034, 0.0615} x h {0.672, 0.686}.
Footings: in the record's "fs" mode the cluster prediction does not take the footing (OTA1 / OCS1: canonical and alt agree),
so canonical a0 9.3603e-11 and alt 1.132e-10 give one number; reported for both, never pooled.
Tension: Z_B = (s_d - s_B) / sigma(s_d).

## Known answer (must pass before anything is graded)
KA1: d_7 = 37.4 and d_6 = 43.2 M_sun/pc^2 at h 0.672 (OCS1's K1, within 1 %); pred/A bin 7 = 0.578 and bin-6 pred = 35.9 (1 %);
s_d = -0.39 and s_B(f* 0.034, h 0.672) = -1.34 (within 0.02); sigma(s_d) from diagonal errors reproduces 0.33 within 0.05
(if the record's 0.33 is not reproduced by any stated diagonal rule, say so; it is not then a failed KA, but the record's 0.33
is reported as "origin not found").
KA2 (only if a re-measurement is run): my own per-cluster raw cluster-centred ESD at Z_B > z_l + 0.2 equals X7's `Draw`
for the M3 clusters, max |d| <= 1e-6 x max |Draw|.

## MUTATE (must bite)
MU1: bins 6 and 7 swapped per cluster: s_d must move by more than 0.5 (to about +0.39).
MU2 (re-measurement only): e2 sign flipped in my measurement: KA2 must FAIL.
MU3: injection: per-cluster bin-7 D rescaled so the M3 stack has s_d = s_B (-1.34): the pipeline's Z_B must return |Z| < 0.5.

## Test 2: internal nulls, covariance, splits (h 0.672 headline, h 0.686 reported)
C1 covariance of (d_6, d_7): (a) diagonal per-bin errors (record rule), (b) cluster bootstrap (2000, seed 20261119),
(c) cluster jackknife, (d) sky-patch jackknife: K = 20 deterministic k-means patches on the 326 cluster positions
(seed 20261119; K = 12 and 30 reported). sigma_hon = max over (b), (c), (d). Report the 6-7 correlation coefficient.
C1 word: slope significance HONEST if sigma_hon <= 1.25 x 0.33; else INFLATED (report the new Z_B).
N1 cross shear (Dx) in bins 6, 7 and their difference, with patch-jackknife errors: PASS if |Z| < 2.5 each; and the
cross-shear "slope effect" |dx_7 - dx_6 x (RC7/RC6)^s_B| must be below half the tangential excess
(d_7 - d_6 x (RC7/RC6)^s_B). Random-minus-random (DRR) the same.
R1 random subtraction variants: F1's 5-6 randoms (baseline), M3A1's extended randoms (Draw - Rt), none (Draw);
plus my own new randoms if re-measured.
S1 other pipeline elements: B = 1; no PSF-leakage term; equal weights per cluster per bin (W = 1/E^2 replaced by 1 within the
valid set) as a weighting bracket.
P1 splits of M3 (each half, both halves reported): redshift (median), sky N / S (KiDS-N vs KiDS-S by dec > -15),
MGAS500 (median), and, if re-measured: source cut Z_B > z_l + 0.4 vs + 0.2; centre RA_XFIT vs the catalogue detection RA/DEC;
optical (BCG) centre only if a public catalogue is obtainable within the download cap.
Per split: s_d, sigma (patch or cluster jackknife within the half, whichever larger), Z_B, and the half-vs-half difference Z.

### Words for test 2 (W2)
- REPLICATES (the flat shape survives the pipeline checks): Z_B >= 2 at sigma_hon in the headline cell; N1 passes; every R1 / S1
  variant keeps Z_B >= 2; no split pair differs at |Z| >= 2.5.
- DOES NOT REPLICATE: Z_B < 2 at sigma_hon; or N1 fails with a cross / RR slope effect at least half the tangential excess; or a
  pipeline variant that is at least as defensible as the baseline (extended randoms, Z_B > z_l + 0.4) puts s_d within 1 sigma of s_B.
- NO VERDICT: anything else (e.g. split pairs disagree at >= 2.5 with no pipeline cause).
- FRAGILE flag: added to REPLICATES if any single R1 / S1 variant or any single split half (with at least 40 % of M3's weight)
  gives Z_B < 2; added to DOES NOT REPLICATE if any single variant restores Z_B >= 2.
- NOT EVALUABLE for any sub-test whose input is not on disk and not obtainable within the 300 MB cap.

## Test 1: the eRASS1 team's own KiDS-1000 profile (Kleinebreil et al. 2025, arXiv 2402.08456; any later eRASS1 x KiDS profile)
Source: the arXiv source (vector figures) and any tables; read digitally (no hand reading). Observable: whatever stacked or
binned profile the paper shows in a mass range comparable to M3 (median M500 about 3-5e14 M_sun, z about 0.3). Where the paper
shows reduced tangential shear g_t (not Delta Sigma), compare SHAPE only: the log slope of the profile between the two radial
points nearest 1.7 and 2.5 Mpc, converted to the same radii; for g_t the Delta Sigma slope equals the g_t slope at fixed
source redshift distribution (Sigma_crit cancels in the slope), so the slope is compared directly with s_d.
- AGREES (with the record's flat shape): the team's slope is within 1.5 sigma of s_d and more than 2 sigma from s_B.
- DISAGREES: within 1.5 sigma of s_B and more than 2 sigma from s_d.
- NO VERDICT: neither (no power or in between).
- NOT EVALUABLE: no profile beyond 2 Mpc in a comparable mass range is shown, or the figure is raster-only and cannot be read
  digitally, or the paper shows only per-cluster fits/masses.
Model curves drawn in the paper are not data and are not used as data.

## Hand estimate (before any number)
C1: sky-patch jackknife sigma(s_d) 0.35-0.45 (correlated LSS and shared sources at 2-3 Mpc), correlation of bins 6-7 positive
0.1-0.3; Z_B 2.2-2.9. N1 passes. Extended randoms move s_d by < 0.1. Splits consistent; the z_l + 0.4 cut noisier (sigma about
0.45) with s_d similar. Expected W2: REPLICATES, perhaps [FRAGILE] (one half below Z 2 by noise). Test 1: expected NOT
EVALUABLE or NO VERDICT (the team fits individual clusters in 0.5-2.5 Mpc on reduced shear; a stacked profile beyond 2.5 Mpc
is unlikely to be shown).

## Limits frozen in advance
- One data set (KiDS-1000) and one cluster list; this lane cannot separate "KiDS data feature" from "true signal"; it only tests
  whether the record's pipeline makes the shape.
- Re-measurement uses the KiDS-1000 SOM-gold catalogue already on disk (no download); any cache built goes to
  `_external_data/kxr1/` and is not committed.
