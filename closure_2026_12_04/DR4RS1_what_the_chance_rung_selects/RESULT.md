# DR4RS1 result: what the chance rung R < 0.0001 selects among wide-pool pairs

**POST HOC, not blind. Information only. No weight for any registered label in either direction.** The registered DR4
wide-binary labels and DR4CS1's registered word stay UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED. Footings
never pooled; no footing enters this lane (Newtonian vtilde against Newton skies), so no number here depends on the footing.
Rule 6 and P9 stay ADOPTED. Nothing is adopted. Nothing here says data confirm, support, rule out or close anything.
Criteria `FROZEN_CRITERIA.md` committed alone first (73fb611c49); code committed before the run (b84d15cca0); one run.
Departure D-RS1-01 (information-only diagnostic after the run). No network. DR4RC1's Q2 and Q4 and DR4ZX1's R0 were known
before freezing.

## The words

- **V: THE RUNG IS A SEPARATION TRIM** (at this power). Separation-matched removed - kept difference
  **D = +0.030 +- 0.016 (z +1.84)**, below the frozen 2 sigma; raw (own-weight) difference +0.041 +- 0.014. Second path
  +0.036 +- 0.018 (z +2.01), AGREE. Twins TN 10/10, TP 9/10, TS 9/10, TV 9/10, all PASS. The word sits close to its threshold:
  about three quarters of the raw difference survives matching, and the second path is at 2.0 sigma.
- **U: NO WORD (second path disagrees).** The rule alone gives THE RUNG IS A SEPARATION TRIM (raw difference also below
  2 sigma): D = +0.007 +- 0.019 (z +0.39), raw +0.011 +- 0.018; second path -0.025 +- 0.020, |D - D2| = 0.032 against a
  tolerance of 0.019. Twins TN 9/10, TP 10/10, TS 9/10, TV 9/10, all PASS.
- No feature's word was reached in either sample (the feature branch opens only at |z_D| >= 2).

## In plain words

The rung keeps 60 % of the wide pool. What it removes are mostly pairs at wide separation (removed share per wide bin, 2-3
to 20-30 kAU: U 16 % to 92 %, V 12 % to 92 %). At matched separation they are pairs with slow tangential motion and in
crowded, low-latitude fields, plus a larger parallax difference. They are not fainter and their parallax errors are no
larger. Compared bin by bin with kept pairs of the same separation, the removed pairs carry +0.030 +- 0.016 more excess in V
and +0.007 +- 0.019 in U, neither at 2 sigma. So most of what the rung did to V's rise is the trim of the widest
separations. A smaller part, below 2 sigma at this sample size, may be something else.

The features the rung selects on (tangential speed, crowding, latitude) show no excess difference of their own at matched
separation in V (|z| < 1). The one feature that does is the fainter star's magnitude, together with its twin the parallax
error (Spearman +0.92 with it): +0.084 +- 0.013 in V (6.2 sigma; 5.9 sigma after the 9-feature allowance) and +0.054 +-
0.017 in U (3.2 sigma; 2.5 after). The rung does not select on magnitude (matched standardized difference -0.00 V, -0.05 U),
and matching on magnitude leaves the rung's difference where it was. This repeats DR4CT1's finding inside the wide pool. It
is not what the rung picks.

R's own velocity term (2 erf(z)) could have made the rung select on the measured velocity itself. It does not, in practice.
For almost all wide pairs z is far below the escape bound and the term is pinned at -2 (median -2.0 in data and mocks).
Setting it to the kept median flips 0.2 % (U) and 1.3 % (V) of removed pairs. In pure Newton skies the channel gives
-0.003 (U) and -0.001 (V) on average (twin TV, naive read).

## 1. Gates

| gate | U | V |
|---|---|---|
| G0 kept wide n (Q4) | 4,488 (4,488) | 9,228 (9,228) |
| G0 kept rise (Q4) | +0.0085 +- 0.0137 (+0.009) PASS | +0.0301 +- 0.0121 (+0.030) PASS |
| FX features vs stage F Xc | 8,409 / 8,409 found, 7 / 7 columns 100 % PASS | 15,360 / 15,360, 100 % PASS |
| sample R = stage F R | 100 % | 100 % |
| CV dmu conversion | median ratio 1.0000 PASS | 1.0000 PASS |
| EG emulator (rung agreement, Spearman) | 0.958, 0.987 PASS | 0.954, 0.984 PASS |

## 2. What the rung removes (descriptive, no Delta)

Removed (R >= 1e-4) / kept wide pairs: U 3,921 / 4,488; V 6,132 / 9,228. Medians removed | kept, and the matched
standardized difference (mean within sub-bin, removed minus kept, in units of the pool SD):

| feature | U median rem / kept | U matched SMD | V median rem / kept | V matched SMD |
|---|---|---|---|---|
| s (kAU) | 7.14 / 3.14 | +0.01 | 8.39 / 3.44 | +0.01 |
| theta (arcsec) | 47.7 / 18.9 | +0.17 | 23.7 / 9.6 | +0.04 |
| distance (pc) | 172 / 183 | -0.38 | 363 / 371 | -0.16 |
| abs b (deg) | 34.2 / 44.3 | -0.63 | 28.4 / 41.2 | -0.89 |
| Sigma_18 (deg^-2) | 645 / 505 | +0.66 | 762 / 540 | +0.98 |
| v_perp1 (km/s) | 25.1 / 42.8 | **-1.13** | 25.0 / 43.2 | **-1.05** |
| G fainter star | 15.61 / 15.59 | -0.05 | 15.48 / 15.49 | -0.00 |
| sigma_dplx (mas) | 0.026 / 0.026 | +0.01 | 0.024 / 0.025 | -0.01 |
| abs dplx / sigma_dplx | 0.86 / 0.62 | +0.57 | 0.76 / 0.56 | +0.52 |
| 2 erf(z) | -2 / -2 | +0.08 | -2 / -2 | +0.21 |
| log10 R | -3.40 / -4.72 | +1.23 | -3.51 / -4.59 | +1.15 |

Rung attribution (emulator; fraction of removed pairs the emulator would keep if one R feature alone were set to the kept
median of its sub-bin): v_perp1/50 0.61 (U) / 0.58 (V); 4 log10 Sigma_18 0.26 / 0.44; |dplx|/sigma_dplx 0.17 / 0.20;
log10 theta 0.17 / 0.09; 4/plx1 0.06 / 0.09; 4 sigma_dplx 0.04 / 0.05; 2 erf(z) 0.002 / 0.013. Beyond separation, the rung
is mainly a cut on slow tangential motion and on field crowding. Both raise the density of chance partners in R's
feature space.

Within-sub-bin Spearman: theta and distance -0.97 / -0.96 (mirror images at fixed s); |b| and Sigma_18 -0.93 / -0.92;
G_faint and sigma_dplx +0.92 / +0.93; all other pairs |rho| <= 0.16.

## 3. Separation-matched removed - kept Delta (headline)

| | U | V |
|---|---|---|
| D (14 sub-bins, inverse-variance common weights) | +0.0073 +- 0.0188 (z +0.39) | +0.0300 +- 0.0163 (z +1.84) |
| second path D2 (IPW weighted medians, 28 fine sub-bins) | -0.0246 +- 0.0202 (z -1.22) DISAGREE | +0.0356 +- 0.0177 (z +2.01) AGREE |
| raw own-weight W removed / kept | +0.058 +- 0.013 / +0.046 +- 0.012 | +0.131 +- 0.011 / +0.089 +- 0.009 |
| raw difference | +0.011 +- 0.018 | +0.041 +- 0.014 |
| D-RS1-01 (information): pool-count weights | -0.010 +- 0.021 | +0.039 +- 0.018 |
| D-RS1-01: 2-7 kAU only / 7-30 kAU only | +0.021 +- 0.021 / -0.064 +- 0.047 | +0.017 +- 0.020 / +0.057 +- 0.029 |

Per sub-bin pairs removed / kept fall from 164 / 1,113 to 131 / 6 (U) and 201 / 1,954 to 327 / 25 (V). Above about 10 kAU
there are few kept pairs to match against, in U especially. That is where U's two paths part (D-RS1-01).
Per-sub-bin Deltas: `rs1_headline_cells.npz`, `rs1_results.out` section 2.

## 4. Feature table at matched separation (Delta(high half) - Delta(low half); look-elsewhere threshold |z| >= 2.77)

| feature [mocks] | U half | U z | U thirds | V half | V z | V thirds | mock-only hi-lo U / V |
|---|---|---|---|---|---|---|---|
| theta [FULL] | -0.012 +- 0.018 | -0.65 | -0.045 +- 0.021 | -0.014 +- 0.014 | -0.99 | -0.008 +- 0.017 | +0.002 / -0.002 |
| distance [FULL] | +0.017 +- 0.018 | +0.95 | +0.046 +- 0.021 | +0.008 +- 0.014 | +0.55 | +0.016 +- 0.017 | -0.003 / +0.002 |
| abs b [FULL] | +0.027 +- 0.017 | +1.58 | +0.038 +- 0.022 | +0.010 +- 0.014 | +0.69 | +0.008 +- 0.017 | +0.003 / +0.001 |
| Sigma_18 [FULL] | -0.046 +- 0.017 | -2.65 | -0.038 +- 0.022 | -0.009 +- 0.014 | -0.64 | -0.015 +- 0.018 | -0.001 / -0.001 |
| v_perp1 [PARTIAL] | +0.002 +- 0.018 | +0.13 | +0.028 +- 0.022 | -0.000 +- 0.014 | -0.03 | -0.012 +- 0.017 | +0.005 / +0.001 |
| **G fainter [FULL]** | **+0.054 +- 0.017** | **+3.16** | +0.070 +- 0.021 | **+0.084 +- 0.013** | **+6.23** | +0.102 +- 0.017 | +0.005 / +0.015 |
| sigma_dplx [FULL] | +0.054 +- 0.018 | +2.98 | +0.089 +- 0.021 | +0.078 +- 0.014 | +5.60 | +0.111 +- 0.017 | +0.004 / +0.017 |
| dplx / sigma_dplx [PARTIAL] | -0.023 +- 0.017 | -1.33 | -0.015 +- 0.022 | +0.011 +- 0.014 | +0.81 | +0.024 +- 0.017 | -0.001 / -0.005 |
| 2 erf(z) [NOT, descriptive] | +0.006 +- 0.017 | +0.37 | +0.012 +- 0.021 | +0.099 +- 0.014 | +6.91 | +0.150 +- 0.017 | -0.003 / +0.001 |

Largest eligible row: **U G_faint z +3.16 (two-sided p 1.6e-3; x 9 features 0.014, 2.45 sigma after the allowance); V
G_faint z +6.23 (p 4.7e-10; x 9, 4.2e-9, 5.9 sigma after the allowance).** These rows are not the rung's: mediation leaves the rung's
difference unchanged when matched on G_faint (rho 0.97 U, 1.08 V). The 2 erf(z) row in V is the outcome itself: its high
half is the pairs nearer the escape bound, i.e. the faster pairs, so it is descriptive only, as frozen. Most pairs tie at
exactly -2 and are split by pair order.
Mock check: the Newton skies move with a feature only for G_faint / sigma_dplx (+0.015 / +0.017 in V; +0.005 / +0.004 in U),
which the Delta rows already subtract. Every other feature's mock-only difference is within 0.005.

Mediation (D|k with terciles of k inside each sub-bin; D|rand, the mean of 5 random-tercile draws, U -0.018, V +0.032):
no feature brings V's difference down by half (rho 0.79 to 1.98; Sigma_18 raises it to +0.064 +- 0.018). Since |z_D| < 2
in both samples, the frozen rule does not use these.

## 5. Velocity channel (R's 2 erf(z), emulated for each mock pair)

| | U | V |
|---|---|---|
| D_emu (data by emulated R, mocks by the pair's label) | +0.011 +- 0.020 | +0.013 +- 0.017 |
| D_va (each sky selected by its own emulated R) | +0.003 +- 0.020 | +0.011 +- 0.017 |
| D_va1 (data by real R, skies by own emulated R) | +0.001 +- 0.020 | +0.032 +- 0.016 |
| removed fraction: data real / data emulated / mocks emulated | 0.466 / 0.458 / 0.465 | 0.399 / 0.385 / 0.394 |
| TV naive D in pure Newton skies (mean of 10, SD) | -0.003 (0.019) | -0.001 (0.016) |

The Newton skies, selected by their own emulated R, lose the same share of pairs as the data. The channel is too small to
see.

## 6. Twins

| twin | pass line | U | V |
|---|---|---|---|
| TN null (random removed set, same per-sub-bin counts) | abs z < 2 in >= 9/10 | 9/10 PASS (one +2.22) | 10/10 PASS |
| TP planted (vtilde x 1.12 in high Sigma_18 half of a Newton sky) | Sigma_18 top and >= 2.77, no uncorrelated other, >= 8/10 | 10/10 PASS (z 6.3-9.6) | 9/10 PASS (z 7.5-11.4; sky 6 theta also over) |
| TS separation leak (+0.15 at 30 kAU, no feature) | abs z_D < 2 and no feature >= 2.77, >= 8/10 | 9/10 PASS (raw mean +0.039 -> matched -0.003) | 9/10 PASS (raw mean +0.045 -> matched -0.000) |
| TV velocity channel (sky's own emulated rung) | abs z(D_va) < 2, >= 8/10 | 9/10 PASS | 9/10 PASS |

TS is the yardstick for the words. A pure separation boost gives a raw removed - kept difference (+0.039 / +0.045) of the
size seen in the data (+0.011 / +0.041), and matching takes it to zero. In V the data keep +0.030 of their +0.041 after
matching, against 0 in the twin, but at 1.84 sigma.

## Two readings, at equal strength

- **Contamination reading.** The rung's effect on V's rise is mostly the separation trim. A matched remainder of about
  +0.03 (1.8 to 2.0 sigma by the two paths) is left in V and not in U. The feature that carries excess at matched separation,
  in both samples, is the fainter star's magnitude and parallax error. That is not R's business, but it is what a
  faint-star astrometric contaminant would do, and it is stronger in V (6.2 sigma) than in U (3.2 sigma). Crowding does not
  act like a contaminant: in U the crowded half has less excess (-0.046 +- 0.017), in V no difference.
- **Boost reading.** What the rung removes carries more excess mainly because it is wider, as a real separation-dependent
  (acceleration-scale) rise requires. The separation-leak twin reproduces the raw difference's size and its disappearance
  under matching. At fixed separation a fainter companion means a lower total mass and so a lower Newtonian acceleration, so
  part of the magnitude row could be the acceleration itself. The excess still lives mainly in the far sample, and the
  parallax-error row (Spearman 0.92 with magnitude) cannot be told apart from it here.

## Caveats (all)

- POST HOC. DR4RC1's Q2 (high- against low-R terciles at bin-matched separation: U trend -0.040 +- 0.021, V +0.016 +-
  0.017) was known before freezing. It already pointed to a small matched difference.
- V's word sits near its threshold: z_D +1.84, second path +2.01, pool-count weighting +0.039 +- 0.018. "Separation trim"
  here means the matched remainder is not resolved at this sample size, not that it is zero.
- U's NO WORD comes from the second path. In U, kept pairs nearly vanish above 10 kAU (6-47 per sub-bin), so any matching
  there has little support. U's difference is +0.021 +- 0.021 at 2-7 kAU and -0.064 +- 0.047 at 7-30 kAU (D-RS1-01). Splitting
  into terciles (D|rand -0.018) moves it by 1 sigma too.
- theta and distance are mirror images at fixed separation (rho -0.97); |b| and Sigma_18 (-0.93) and G_faint and sigma_dplx
  (+0.92) are near-duplicates. The look-elsewhere count of 9 is therefore conservative.
- The mocks do not hold each pair's own barycentre motion (v_perp1 PARTIAL), its own parallax-difference draw (PARTIAL) or
  its measured velocity (2 erf(z), NOT). Crowding enters a Newtonian pair only through the per-star errors, which the mocks
  carry.
- The velocity channel uses a kNN emulator of R (95-96 % rung agreement), mock dmu from the catalogue mass and distance, and
  the real pair's sigma_dmu. R is never recomputed with its KDE.
- TP planted only Sigma_18 at a 12 % inflation, far above the data's row sizes. Recovery of other features was not tested by
  a plant. TS and TV each failed one sky (U sky 4 both, V sky 9 TS). TN's one U failure (+2.22) is a chance excursion of the
  expected size.
- Statistical and mock-scatter errors only. The removed and kept sets partition the wide pool, so their difference is
  independent, but the rung's nested comparisons in DR4RC1 Q4 are not. Mock pairs are placed in sub-bins by mock separation
  (DR4ZX1's convention), data pairs by their own.

## Files

`FROZEN_CRITERIA.md` (73fb611c49); `rs1_run.py`, `rs1_check.py`, `rs1_words.py` (b84d15cca0); `rs1_results.json/.out`,
`rs1_headline_cells.npz`, `rs1_check.json/.out`, `rs1_words.json/.out`, `DEPARTURES.md`, `rs1_diag.py/.json/.out`
(D-RS1-01); this file. Large intermediates (emulated mock R, the second path's inputs) are in `_external_data/dr4rs1_work/`,
out of git. Compute: main run 28 s, second path and words under 1 min, one process at nice 17, no network.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. No registered label changes.
