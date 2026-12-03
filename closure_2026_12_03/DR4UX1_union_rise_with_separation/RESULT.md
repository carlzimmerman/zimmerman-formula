# DR4UX1 result: does the excess r_b rise with separation? The 250 pc sample, the 250-500 pc shell, and both combined

**POST HOC. Information only. No weight for any registered label in either direction.** The registered DR4 wide-binary labels
and DR4CS1's registered word stay UNDECIDED on both footings. Statistical errors only. kappa = 1/2 and 5.41 FITTED. Footings
never pooled. Rule 6 stays ADOPTED. Nothing is adopted. Nothing here says data confirm, support, rule out or close anything.
Criteria: `FROZEN_CRITERIA.md`, committed alone first (1423a414a5). Code and outputs: da1be9a19c. One departure (D-UX1-01).

## The words

- **Rise word, canonical footing (combined U + V): RISE PRESENT.** Combined rise +0.0318 +- 0.0077 (4.1 sigma).
- **Rise word, alt footing (combined U + V): RISE PRESENT.** The same rise (r_b carries no a0); the footing enters only the
  TP6-size reference (+0.026 canonical, +0.031 alt), which matters only for NO RISE.
- The two samples' rises differ by z = +1.92 (consistency chi2 3.70, 1 dof, p 0.054), under the 2.5-sigma line, so no SAMPLES
  DISAGREE. Each sample's own word (information): **U UNDECIDED, V RISE PRESENT** on both footings.
- Twins TWa, TWb and TWd passed, so the rise word and the W1 / W2 words stand as printed. TWc (companions) had bite: a planted
  companion population read **RISE PRESENT in 15 of 20** mock shells.

**In plain words.** Yes, in this statistic the excess grows from close (0.3-2 kAU) to wide (2-30 kAU) pairs once both samples
are used. The growth is about +0.03 in r_b (combined), +0.017 +- 0.011 in the 250 pc sample and +0.047 +- 0.011 in the shell.
That size sits close to the "slight boost" shape (TP6: +0.026 canonical / +0.031 alt) and close to the companion template
(+0.036 to +0.041). It is well below the bare law (+0.083 to +0.106) and below the registered gamma-hat shape (+0.048 to +0.055)
in the combined fit. But **a hidden-companion population produces the same rise**: in mock shells made of companions it reads
as RISE PRESENT 15 times in 20, and the TP6 and companion amplitudes are correlated at -0.97 in the joint fit. So this lane
measures a rise. It cannot say whether the rise comes from gravity or from companions. The rise also sits mostly in the
high-RUWE third (see below). Beyond that, the shell's whole level is higher than the 250 pc sample's (the mid pools differ by
4.6 sigma), and the far bins of the shell lack the R_chance cut. Both points limit how much the two samples can be treated as
the same measurement.

## Pools (Delta = measured r_b - mean of 64 conditioned Newton + noise + perspective mock skies)

| pool | U (250 pc, 23,524 pairs) | V (250-500 pc, 27,418 pairs) | combined | consistency chi2 (p) | z(V - U) |
|---|---|---|---|---|---|
| close 0.3-2 kAU | +0.0377 +- 0.0063 | +0.0606 +- 0.0081 | +0.0463 +- 0.0049 | 5.05 (0.025) | +2.25 |
| mid 2-30 kAU | +0.0545 +- 0.0090 | +0.1071 +- 0.0073 | +0.0863 +- 0.0056 | 20.71 (< 0.001) | +4.55 |
| far 30-100 kAU | -0.018 +- 0.058 | +0.138 +- 0.023 (no R cut) | +0.116 +- 0.022 | 6.25 (0.012) | +2.50 |
| **rise mid - close** | **+0.0168 +- 0.0110** | **+0.0465 +- 0.0108** | **+0.0318 +- 0.0077** | 3.70 (0.054) | +1.92 |

Template-size rises with each sample's data weights: TP6 U +0.026 / V +0.026 canonical, +0.031 / +0.030 alt; the declared shape
at the registered gamma-hat (THAT) +0.049 / +0.048 canonical, +0.055 / +0.053 alt; the bare law +0.087 / +0.083 canonical,
+0.106 / +0.103 alt; COMP +0.041 / +0.036; G018 table +0.015 / +0.017.

V per bin (`ux1_results.out`): Delta is +0.045 to +0.107 in the five close bins (2.7-4.0 sigma each), +0.082 to +0.153 at
2-30 kAU (3.1-7.0 sigma), and +0.115 / +0.117 / +0.210 at 30-40 / 40-50 / 50-100 kAU.

## Template fits (form (i): flat offset + A x template, 12 bins 0.3-30 kAU, full covariance; p_cal from 100 skies for V,
U's DR4SR1 skies paired for the joint fit)

| template | V alone: A (free), W1 / W2 | joint U + V: A (free), W1 / W2 | joint (iii) offset + COMP: A, W3 |
|---|---|---|---|
| N (no rise) | offset +0.083; FAR FROM THE DATA (chi2 32.9 / 11) | offsets +0.043 / +0.083; FAR FROM THE DATA (46.0 / 22) | N (iii): c = 0.60 +- 0.13 |
| TP6 canonical | 1.38 +- 0.29; AT THE DATA, AHEAD OF NO RISE / RISE SEEN, SIZE AS PREDICTED | **1.12 +- 0.21**; AT THE DATA, AHEAD OF NO RISE (p_cal 0.25) / RISE SEEN, SIZE AS PREDICTED | 2.53 +- 0.89, NOT SEPARABLE (corr -0.97) |
| TP6 alt | 1.12 +- 0.24; AT THE DATA, AHEAD / RISE SEEN, AS PREDICTED | **0.91 +- 0.18**; AT THE DATA, AHEAD (p_cal 0.19) / RISE SEEN, AS PREDICTED | 1.89 +- 0.74, NOT SEPARABLE |
| THAT canonical (1.1375) | 0.73 +- 0.16; AT THE DATA, AHEAD / RISE SEEN, AS PREDICTED | 0.59 +- 0.11; FAR FROM THE DATA / RISE SEEN, SIZE BELOW PREDICTION | 1.24 +- 0.46, PARTLY SEPARABLE |
| THAT alt (1.1575) | 0.64 +- 0.14; STRAINED / RISE SEEN, BELOW | 0.52 +- 0.10; FAR FROM THE DATA / RISE SEEN, BELOW | 1.09 +- 0.42, PARTLY SEPARABLE |
| G018 table | 1.77 +- 0.39; STRAINED / RISE SEEN, AS PREDICTED | 1.53 +- 0.31; STRAINED (p_cal 0.03) / RISE SEEN, AS PREDICTED | 2.01 +- 1.11, NOT SEPARABLE |
| bare law can / alt | 0.46 / 0.38; FAR / RISE SEEN, BELOW | 0.36 +- 0.07 / 0.30 +- 0.06; FAR FROM THE DATA / RISE SEEN, BELOW | 0.39 / 0.32, SEPARABLE |
| COMP (companions) | 0.73 +- 0.18; STRAINED / RISE SEEN, AS PREDICTED | 0.60 +- 0.13; STRAINED (p_cal 0.01) / RISE SEEN, BELOW | - |

The joint fit at TP6's registered size has chi2 19.1 (canonical) and 19.8 (alt) on 22 dof, against 46.0 for no rise. With a
free companion amplitude beside it, the TP6 amplitude becomes 2.5 +- 0.9 / 1.9 +- 0.7, corr -0.97: the two shapes cannot be
told apart, as DR4SR1 found for U alone.

## Twins (20 mock shells each, seeds outside the main and calibration sets)

| twin | result | pass |
|---|---|---|
| TWa: TP6 canonical x 1.038 | rise within 2 sigma of +0.0265 in 20/20 (mean +0.023); mean A 0.98, A within 2 sigma of 1 in 20/20 | PASS |
| TWb: Newton x 1.038 | not RISE PRESENT in 20/20 (NO RISE in 16/20); mean rise -0.002 | PASS |
| TWc: companions (COMP) | rise >= 2 sigma in 19/20 (bite); **RISE PRESENT in 15/20**; TP6 A >= 2 sigma in 20/20 | bite yes (information) |
| TWd: 5-7 kAU bin + 5 sigma | N p_cal < 0.01 in 20/20 | PASS |

Second path (`ux1_check.py`, own vtilde in SI, own medians and bootstrap): V close +0.0598 +- 0.0080, mid +0.1065 +- 0.0074,
rise +0.0467 +- 0.0109, all within 0.001 of the main path. PASS.

## Information rows (V, no words)

| sub-sample | close | mid | rise |
|---|---|---|---|
| RUWE cleanest third (<= 1.0127) | +0.027 +- 0.015 | +0.064 +- 0.010 | +0.037 +- 0.018 |
| RUWE top third (> 1.0386) | +0.088 +- 0.011 | +0.227 +- 0.015 | **+0.139 +- 0.019** |
| wider than 4 arcsec | +0.069 +- 0.013 | +0.105 +- 0.007 | +0.036 +- 0.015 |

As in U, both the excess and its rise sit mostly in the high-RUWE third, where the rise is about five times TP6's size. In the
cleanest third the rise is +0.037 +- 0.018 (2 sigma). In V's close bins the "top third" holds most of the pairs (400 of 472 at
0.3-0.5 kAU) and no pair below 1 kAU is wider than 4 arcsec.

## Caveats (all)

- **D-UX1-01: R_chance < 0.01 is not applied to V outside 2-30 kAU** (the pre-declared fallback; the shell's stage F holds R
  only for 2-30 kAU pairs, and recomputing it did not finish in the time box). The close pool should carry few chance pairs.
  The far pool (1,114 pairs, against 216 in U, where the R cut removed 50-90 % at 30-100 kAU) very likely carries many, so
  V's far pool and the far comparison are not usable.
- Cut 12 (NSS) and cut 15 (vtilde error) are not applied in either sample. Cut 13 is the extract fallback (it flagged 0 pairs
  in V). V's 2-30 kAU part has 15,360 pairs, all 13,111 registered pairs plus 2,249 more.
- The two samples differ in level, not only in rise: V's mid pool is 4.6 sigma and its close pool 2.3 sigma above U's (DR4NF1
  saw the far half of the 250 pc sample read higher too). Combining them "as two measurements of the same rise" assumes the
  rise is shared while the level is not; each sample gets its own offset in the joint fit.
- At 250-500 pc the close pairs are 0.6-8 arcsec apart; RUWE and ipd cuts remove more, and the survivors are mostly high-RUWE.
- The reference is thermal-eccentricity Newton. A flat offset stands for eccentricities, scale errors, blending and companions.
  A rise in r_b is not a gravity measurement: companions whose effect grows with separation give the same rise (TWc).
- Calibration used 100 skies per template for V (200 in DR4SR1). The joint p_cal pairs 100 of U's skies with V's. Mock-sky
  scatter is below the bootstrap scatter (DR4SR1), so p_cal values come out lower than the asymptotic ones.
- 12,058 of V's stars (the pairs outside 2-30 kAU) have no parallax-pm correlation row; 0 is used in the mocks.
- Statistical errors only. The shell's velocities were unsealed earlier today by DR4CS1. This lane is post hoc on results
  already seen.

## Files

`FROZEN_CRITERIA.md` (1423a414a5), `DEPARTURES.md`, `ux1_build.py/.out/.json`, `ux1_run.py`, `ux1_results.out/.json`,
`ux1_check.py/.out` (da1be9a19c), this file. Sample V (sha256 f1e214a6aaa8221a...) and the skies are in session scratch, not in git.
Compute: R route about 30 min before the stop (4 workers, about 4.6 GB peak); build 9 s; run 63 s.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing. No registered label changes.
