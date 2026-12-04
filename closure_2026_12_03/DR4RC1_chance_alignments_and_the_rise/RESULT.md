# DR4RC1 result: do residual chance alignments carry the far sample's rise of the excess?

**POST HOC, not blind. Information only. No weight for any registered label in either direction.** The registered DR4
wide-binary labels and DR4CS1's registered word stay UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED. Footings never
pooled (no footing enters this lane). Rule 6 and P9 stay ADOPTED. Nothing is adopted. Nothing here says data confirm,
support, rule out or close anything.
Criteria `FROZEN_CRITERIA.md`, committed alone first (f51b816ef2). Code and outputs 84751f0ef4. Departures D-RC1-01 to
D-RC1-03. No network. DR4ZX1's per-sample R0 and DR4UX2's V sums of R were known before freezing.

## The words

- **V: NO WORD (twin TCa failed, 1 of 10).** The frozen rule alone gives CHANCE ALIGNMENTS DO NOT CARRY IT.
- **U + V: NO WORD (twin TCa failed, 1 of 10).** The frozen rule alone gives CHANCE ALIGNMENTS DO NOT CARRY IT.
- TCb (no plant, no trend) 8 of 10 PASS; TCc (R shuffled inside each bin removes the trend) 9 of 10 PASS. Second path PASS.

Why TCa failed: it plants chance pairs at k_tw = clip(M / D, 1, 100) times the calibrated rate. The forward model's D was
so small that k hit the cap. At 100 times the calibrated rate the planted wide-pool shift is only +0.003 (U) / +0.004 (V).
That is recovered in 10 of 10 seeds for both samples, but the tercile trend reaches 2 sigma in only 3 of 10 (V) and 1 of 10
(U + V). So the dose-response test cannot see chance pairs at 100 times their estimated rate. The forward model does not
depend on that twin. An information-only scan (D-RC1-02) found no rate at which the forward model gives the measured V - U
difference.

## In plain words

By the pipeline's own estimate, kept pairs carry very few chance alignments. In the wide pool the sum of R is 4.4 for U
(8,409 pairs) and 4.9 for V (15,360 pairs). The shifted catalogue on disk shows that R overstates the chance count on these
cut samples, by a factor of about 4 (V) to 10 (U). Chance pairs at that rate move the wide pool's r_b by about 0.0001 in
the widest bins. That is two to three orders of magnitude below V's remaining rise. The rate per pair in U is about the same
as in V (U's mean R is even higher), so scaling the rate up raises U's rise along with V's. In the forward model, no scaling
gives V a rise 0.04 above U's.

Inside the wide pool, the excess does not grow with R. U's trend is negative (-0.040 +- 0.021) and V's is flat
(+0.016 +- 0.017).

Two readings fit at equal strength.
- **Contamination reading.** Chance alignments, as R and the shifted catalogue count them, are not the contaminant behind
  V's remainder. The search for a distance-dependent artefact moves on: blending at small angles, the fainter star's
  astrometry, and companions whose rise per unit level is steeper in V than modelled.
- **Boost reading.** After the companion share and this check, V's remainder is still there. But it lives in one shell, a
  real separation-dependent boost should not depend on the shell, and nothing here explains the U-V difference.

The tight rungs (Q4) move V. With R < 0.0001, V's rise falls from +0.049 to +0.030, but fewer than one chance pair is
removed by R's own count. So whatever moves under the rung is the selection on R's features (angle, distance, crowding,
tangential speed), not chance pairs.

## Q1: chance fraction among kept pairs

R = N_s(x) / N_c(x), El-Badry et al. 2021 eq. 8: the ratio of the shifted-catalogue (chance) KDE density to the candidate
KDE density at the pair's 7 features. The features include 2 erf(z), the proper-motion difference against the escape bound
dmu_orb + 2 sigma, which every candidate and every shifted pair passes. Summed over candidates, R is the expected number of
chance pairs, if it is calibrated. Calibration factor kappa = (shifted pairs passing the same pre-cuts / 30) /
(sum R over pre-cut candidates):

| sample, pool | kept n | sum R (kept) | mean R | kappa (shifted / sum R) | calibrated fraction |
|---|---|---|---|---|---|
| U close 0.3-2 | 14,899 | 0.21 | 1.4e-5 | 0.067 +- 0.024 (8 shifted pairs in 30 realisations) | 9.5e-7 |
| U wide 2-30 | 8,409 | 4.41 | 5.2e-4 | 0.106 +- 0.004 (clipped at R <= 1: 0.62, D-RC1-01) | 5.6e-5 |
| V close 0.3-2 | 10,944 | 0.23 | 2.1e-5 | 0.280 +- 0.125 | 6.0e-6 |
| V wide 2-30 | 15,360 | 4.88 | 3.2e-4 | 0.258 +- 0.021 | 8.2e-5 |

Mean R per wide bin (2-3, 3-5, 5-7, 7-10, 10-15, 15-20, 20-30 kAU):
- U: 7.8e-5, 1.7e-4, 3.7e-4, 6.8e-4, 1.2e-3, 2.1e-3, 3.1e-3.
- V: 4.8e-5, 1.1e-4, 2.1e-4, 3.3e-4, 6.0e-4, 1.2e-3, 1.8e-3.

At fixed separation the rate per pair is not higher in V. Checks KC1 (every sample pair is a pre-cut candidate: 23,308 /
23,308 and 26,304 / 26,304), KC2 (R equals stage F's, max relative difference 0) and KC3 (every pre-cut candidate has R)
all PASS. The control velocities (shifted pairs passing the pre-cuts, RUWE and ipd) have median vtilde 0.9-1.8 per wide bin
(V's 2-3 kAU bin, 4 pairs, 0.4). That is mostly 0.5-0.9 of the escape bound, near what a field pair spread uniformly inside
the bound gives (0.71).

## Q2: dose-response (terciles of R at fixed separation, wide pool)

| sample | W, lowest third | W, middle | W, highest third | trend top - bottom |
|---|---|---|---|---|
| U | +0.079 +- 0.015 | +0.042 +- 0.016 | +0.038 +- 0.014 | **-0.040 +- 0.021 (z -1.94)** |
| V | +0.092 +- 0.011 | +0.126 +- 0.012 | +0.108 +- 0.013 | **+0.016 +- 0.017 (z +0.94)** |
| U + V | | | | **-0.007 +- 0.013 (z -0.51)** |

Median R per third: U 7.5e-6 / 7.1e-5 / 3.9e-4; V 1.0e-5 / 5.6e-5 / 2.5e-4. Second path (`rc1_check.py`): U -0.0408 +-
0.0208, V +0.0177 +- 0.0177, U + V -0.0068 +- 0.0135, PASS.

**At fixed Q (information).** R is uncorrelated with DR4ZX1's cleanliness score Q in the wide pool (Spearman +0.006 in U,
-0.007 in V; mean within bins +0.004 / -0.017). Trend inside the Q halves:
- U: low-Q -0.053 +- 0.027, high-Q -0.021 +- 0.031.
- V: low-Q +0.003 +- 0.022, high-Q +0.043 +- 0.024.
- U + V: combined -0.002 +- 0.013.

## Q3: forward model (64 Newton skies; p = kappa x R per pair; control vtilde from the shifted catalogue)

| | U | V |
|---|---|---|
| chance pairs planted per sky | 0.5 | 1.5 |
| FM Delta, 10-15 / 15-20 / 20-30 kAU | +0.00008 / +0.00014 / +0.00017 | +0.00017 / +0.00020 / +0.00021 |
| FM level, rise, R0 | +0.00001, +0.00002, +0.00002 | +0.00003, +0.00005, +0.00005 |
| FM rise with kappa = 1 (R as it stands) | +0.00032 | +0.00015 |
| measured rise (this lane's bootstrap) | +0.0145 +- 0.0110 | +0.0472 +- 0.0108 |
| DR4ZX1 R0 | +0.0016 +- 0.0110 | +0.0422 +- 0.0114 |

D = FM rise(V) - FM rise(U) = +0.00003 +- 0.00002, against the measured V - U difference of +0.0327 +- 0.0155 in rise and
M = +0.0405 +- 0.0158 in R0. D / M = 0.001.

Information scan (D-RC1-02), D at k times the calibrated rate:

| k | D |
|---|---|
| 300 | +0.005 |
| 1,000 | +0.013 (V rise +0.042, but U rise +0.029 and U level +0.010) |
| 3,000 | +0.014 |
| 10,000 | +0.019 |
| 30,000 | -0.020 |

Because U's rate scales with V's, no uniform scaling of R reproduces the V - U difference.

## Q4: tight rungs (wide pool only; close pool unchanged; unstratified R0 = rise - c L, c_U 0.265, c_V 0.124)

| rung | U wide n | U rise | U R0 | V wide n | V rise | V R0 | U + V R0 (stat, sys) |
|---|---|---|---|---|---|---|---|
| none | 8,409 | +0.015 +- 0.011 | +0.004 +- 0.011 | 15,360 | +0.049 +- 0.010 | +0.038 +- 0.010 | +0.022 +- 0.009 (0.008, 0.005) |
| R < 0.001 | 7,307 | +0.016 +- 0.011 | +0.005 +- 0.011 | 14,241 | +0.047 +- 0.011 | +0.037 +- 0.011 | +0.022 +- 0.009 |
| R < 0.0001 | 4,488 | +0.009 +- 0.014 | -0.002 +- 0.014 | 9,228 | +0.030 +- 0.012 | +0.021 +- 0.012 | +0.011 +- 0.010 (0.009, 0.004) |

Levels, U + V: +0.064 +- 0.004 (none), +0.064 +- 0.004 (R < 0.001), +0.055 +- 0.004 (R < 0.0001).

The rungs are nested subsets, so their differences are not independent. Their significance is not computed here. By R's
own count, the R < 0.0001 rung removes about 4 expected chance pairs in V (about 1 after calibration). That is far too few
to move a median by 0.02, so the change comes from the selection the rung makes.

## Caveats (all)

- kappa rests on shifted pairs that get the star-level cuts but not the triple, cluster, RV, A_V or NSS cleaning. It is
  measured over all pre-cut candidates, while kept pairs have R < 0.01. U's wide kappa is dominated by 7 candidates with
  R >= 1. The kappa = 1 variant bounds this from above, and it changes nothing in scale.
- The control velocity set is small (U 389, V 87 shifted pairs). Bins were merged to reach 30 (D-RC1-03). It does not carry
  R < 0.01's down-weighting of pairs near the escape bound, which errs toward larger chance velocities.
- Chance pairs and hidden companions can sit in the same pairs. A trend with R would not have proved chance alignments, and
  the absence of one does not show the remainder is a boost. Planting acts on Newton skies after conditioning. Statistical
  and MC errors only.
- R is estimated on this extract (parallax > 3.5 mas, |b| > 10 deg for U; the shell's extract for V), not on El-Badry's
  1 kpc sample.

## Files

`FROZEN_CRITERIA.md` (f51b816ef2); `rc1_control.py/.json/.npz/.out`, `rc1_run.py`, `rc1_results.json/.out`,
`rc1_q2_cells.npz`, `rc1_check.py/.out`, `DEPARTURES.md` (84751f0ef4); this file. Inputs: read-only (sample U, DR4ZX1's input
copies, the extracts' stage A / E / F, DR4UX2's work files). Compute: control 10 s, main run 16 s, second path about 1 min,
one process at nice 17.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. No registered label changes.
