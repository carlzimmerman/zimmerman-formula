# MWD1 MAP: what the self-built DR4 Milky Way curve can and cannot decide, and the post hoc odds

2026-12-03. Step 1 of lane MWD1 (commissioned from the lead session on the owner's words "lets make it decided dude..
or differentiate statistically the changes it is form b and chances it is acdm" and "laught tonight bro").
**No new data: every number here comes from files already in the record. Everything in section 5 is POST HOC and
INFORMATION ONLY; no label changes.** Self-built only (the SB1 curve is the record's own, not independent of the
theory's author). kappa = 1/2 and the share 5.41 FITTED; footings never pooled; not theory closed. Nothing here says
the data favour the framework. "LambdaCDM" below always means one construction: the halo predicted in advance.

## 1. The chain as it ran on 2026-12-02

Ou+24's APOGEE DR17 giant catalogue (spectrophotometric parallaxes `spec_parallax`, APOGEE radial velocities, 120,309
stars) -> DR4 proper motions by the DR3-to-DR4 neighbourhood table (SPM1; 120,293 written; K4 PASS) ->
`sb1_curve_a2.py` (Ou+24 / Eilers+19 Jeans estimator, unmodified; disc sample 33,741; 41 bins) -> SMF1 (39 bins,
6.25-26.91 kpc; errors per Amendment A2.8) -> MWB1 (sealed) and LFL1 (like for like). Words: MWB1 every row NOT
DIAGNOSTIC; LFL1 LEVEL on both footings (vector chi2 form B 7.72 canonical / 7.01 alt against 7.24 for the best
predicted halo, 39 points). Result: `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/RESULT_MILKY_WAY_2026-12-02.md`
and its blind-rerun addendum (byte-identical).

**The frozen script's DR4 defect.** The scale length h of <v_R^2> is fitted over all bins; DR4 adds a 5-star bin at
R = 62 kpc that flips the slope, so h = infinity and the R/h term is dropped in every bin: the curve sits 0.9-2.4 km/s
low (4.8 km/s at 22.71 kpc). The h fit restricted to R < 34.5 kpc gives h = 21.7 kpc and the same words (LFL1 Delta
-0.73 canonical / +0.30 alt). The frozen bootstrap errors mix 86 resamples with h infinite and 14 with h finite.

## 2. The scorer LFL1, exactly

Criteria `closure_2026_11_28/LFL1_like_for_like_milky_way/FROZEN_CRITERIA.md` (DOI 10.5281/zenodo.24641587), code
`lfl1_score.py` (imports MWB1's `chi2_min` unchanged).
- chi2 per model = min over the baryon scale s (201 values across the sealed census band 0.895-1.105) of
  r^T C^-1 r, with C = diag(sigma_point^2 + (0.02 x model)^2) + (norm_frac x V)(norm_frac x V)^T. **The 0.02 is a
  model floor in the scorer itself**; the rank-1 term is a common normalisation.
- Halo chi2 = the smallest over its four masses. Delta = chi2_halo - chi2_formB.
- Word: BOTH EXCLUDED if both p < 0.0027; FORM B PREFERRED if Delta >= +9; PREDICTED HALO PREFERRED if Delta <= -9;
  else LEVEL. The word must be the same at R0 = 8.178 (analysis), 8.122, 8.275, 8.34, else LEVEL (R0 dependent).
- **Reach (DR4LFC1, origin dd7a2499f7):** a preference word inside 27 kpc is reachable at 1-2 % per-point errors when
  the true curve sits away from the centre of the baryon band (form B at s = 0.895 with 2 % + 0.5 % common: Delta
  +32.8 to +37.3 canonical, +11.2 to +11.7 alt); at the self-built curve's registered errors it reads LEVEL.

## 3. The two predictions and every parameter in each

| | form B (CFG553 sealed RM-v curves) | halo predicted in advance (LFL1's L) | NFW fitted to DR3 (MWB1's sealed rival; information) |
|---|---|---|---|
| fitted to any rotation curve | nothing | nothing | M200, c fitted to Ou+24's DR3 curve |
| fitted elsewhere | kappa = 1/2; the share 5.41 (cold dark energy, counted once) | c200(M): Dutton & Maccio 2014 Eq. 8 (simulations, mean relation; its 0.11 dex scatter is not used); contraction: Cautun+20 Eq. 10 (A 1.023, B -0.54, hydro simulations); f_b 0.157; H0 67.7 | - |
| chosen from data other than rotation curves | - | M200 in {0.85, 1.01, 1.17, 1.38}e12 (Deason+21, Cautun+20, Callingham+19; 0.85 = Deason's low edge), best of four per analysis and footing | - |
| nuisance minimised by the scorer, same for both | baryon scale s in 0.895-1.105 (census band); 2 % floor; normalisation | the same | the same |
| footings | canonical, alt (never pooled) | one curve for both footings | one |

At their best s on the DR4 curve (random-only errors, information): form B canonical (s 0.998) runs 2.5-3.5 % **below**
the 1.17e12 halo from 6 to 30 kpc, an almost constant offset that the normalisation and s absorb; form B alt (s 1.018)
sits within 1.4 % of it from 6 to 25 kpc and rises above it beyond (+2.0 % at 30, +3.0 % at 40, +4.3 % at 50, +5.7 % at
60 kpc). **Every halo mass wants the lowest baryon scale the band allows (s = 0.895; 0.913 for 1.38e12).** The DR4
curve itself sits above both from 12 to 18 kpc and falls faster than both from 18 to 25 kpc (slope 15-27.5 kpc
-0.309 +- 0.072; form B -0.157..-0.137 canonical). Table: `odds/mwd1_odds.out`, last block.

## 4. The error budget, point by point

`map/BUDGET.md`, `map/mwd1_budget.out` / `.json` (driver `map/mwd1_budget.py` on a parameterised copy of the frozen
script; the frozen curve and the h < 34.5 kpc diagnostic both reproduce with difference 0; 54 variants, existing stars
only). Systematics as one-at-a-time reruns about the h < 34.5 kpc diagnostic, percent of V, medians per zone:

| zone (kpc) | stars | random | R0 (v_y scaled) | v_y +-3 | HNU 2.5-3.5 | h (bootstrap) | distance (+-2 %, d-dependent) | quadrature | assigned in the scored file |
|---|---|---|---|---|---|---|---|---|---|
| 6-10 | 12,506 | 0.42 | 1.28 | 1.22 | 0.74 | 0.35 | 0.15 | 1.95 | 3.03 |
| 10-15 | 19,191 | 0.21 | 1.32 | 1.26 | 0.76 | 0.37 | 0.10 | 2.00 | 3.01 |
| 15-22 | 1,968 | 0.81 | 1.45 | 1.32 | 0.90 | 0.43 | 0.19 | 2.20 | 3.10 |
| 22-27.5 | 66 | 5.18 | 1.63 | 1.39 | 1.38 | 0.66 | 1.22 | 2.80 (6.5 total) | 15.62 |
| > 27.5 (not scored) | 10 | 17 | - | - | - | - | 36 | 37 | - |

- **Almost all of it is coherent across radii:** a common normalisation of 2.09 % (quadrature; 1.6 % without v_y)
  and a tilt of 0.37 % per 10 kpc; what is left bin to bin is 0.06 % or less. The scorer's normalisation term and the
  baryon scale absorb the normalisation; the per-point 3 % of A2.8 is 1.3-1.5 times the mapped total inside 22 kpc
  and is the wrong shape for a coherent error. From 22 to 27.5 kpc the assigned 15 % is 2.4 times the mapped 6.5 %.
- **The terms that change the curve's shape (and so can fake or hide a model difference) are not in that quadrature
  and are of the size of the model difference itself:** the dropped cross term, measured here for the first time in
  the record (it follows spherical alignment, k = 0.93 +- 0.09 over 25 bins; including it tilts the curve by +0.94 %
  per 10 kpc and lowers 6-9 kpc by 1.1-1.6 %; its vertical-density part is not measurable with this sample, so the
  true term lies between about -0.7 and +1 times that); the wedge (+-45 deg tilts by +0.96 % per 10 kpc; +-15 deg by
  -0.51 %, with 0.38 % bin-to-bin scatter); the tracer density scale length at its extremes (HNU 2 kpc: +2.0 % and
  +0.33 % per 10 kpc). Each is about 1 % per 10 kpc, i.e. 1-2 % end to end over 6-27 kpc.
- **Estimator effects (information):** the five lowest parallax-S/N stars per bin pull V low near R0 by up to 1.9 %
  (4.3 km/s at 7.83 kpc), as the blind rerun found; re-injecting parallax noise flattens the 15-27.5 kpc slope by
  0.043 +- 0.010 (so the noise-free slope is about 0.04 steeper still).
- **Beyond 27.5 kpc:** 10 disc stars, distance error dominated (36 %); the disc sample cannot reach there.

**Where the information is, stated plainly.** Inside 22 kpc the random error (0.2-0.8 %) is already 3 to 10 times
smaller than LFL1's own 2 % floor, and the honest systematic is a 2 % normalisation the scorer absorbs plus shape
terms of about 1 % per 10 kpc. More stars cannot move the word there. Only 22-27.5 kpc (66 stars, 5 % random) is
star-limited.

## 5. POST HOC: the odds the owner asked for (information only)

Script `odds/mwd1_odds.py` (imports LFL1 and MWB1 unchanged; its vectorised chi2 equals MWB1's `chi2_min` to 8e-16 on
every model, file and footing). Output `odds/mwd1_odds.out` / `.json`.

Three ways to state the same comparison on the existing 39 points (frozen file, R0 8.178):

| statistic | canonical | alt |
|---|---|---|
| Delta = chi2_halo(best mass, best s) - chi2_formB(best s) | -0.48 | +0.23 |
| profile likelihood ratio, form B : halo = exp(Delta / 2) | 0.79 : 1 | 1.12 : 1 |
| Bayes factor, s uniform over the census band, masses equally likely (chi2 only) | 2.35 : 1 | 3.41 : 1 |
| the same, masses weighted by the cited measurements (Gaussian 1.08 +- 0.18e12) | 2.20 : 1 | 3.20 : 1 |
| the same, with the covariance determinant (the floor is model-dependent) | 3.36 / 3.08 : 1 | 3.88 / 3.56 : 1 |
| probability of form B, equal prior odds, two named models only (Bayes factor, chi2 only, equal masses) | 0.70 | 0.77 |
| probability of form B, same, by the profile ratio | 0.44 | 0.53 |

Across the four registered R0 values the profile ratio runs 0.75-0.89 (canonical) and 1.02-1.15 (alt); the Bayes
factors 2.29-2.48 and 2.95-3.56 (chi2 only). With the random-only error variant: profile 0.69-0.91 / 0.61-0.82, Bayes
factors 3.4-3.8 / 2.4-4.0 (chi2 only).

**What these numbers mean.** Taking only these two predictions as the candidates, each given equal prior odds, the
self-built DR4 curve shifts the odds by a factor between about 0.8 and 3.9 toward form B (0.8-3.4 without the
determinant term), depending on how the nuisances are treated. The whole of the Bayes-factor edge comes from one fact:
every predicted halo fits best at the light edge of the baryon band, so averaged over the band it pays an Occam
penalty; at each model's best baryon scale the two fit equally (profile ratio about 1). On Kass and Raftery's (1995)
scale a factor below 3 is "not worth more than a bare mention" and 3-20 is "positive"; nothing here reaches "strong"
(above 20).

**What they do not mean.** Not the probability that form B is true: (i) the two named curves are not the only
possibilities (both are poor fits to the 18-25 kpc decline at small errors); (ii) "LambdaCDM" here is one construction
(one concentration relation without its scatter, one contraction recipe, four masses); (iii) the numbers depend on
the prior over the baryon scale (uniform across the census band) and on the error model (A2.8's assigned systematics);
(iv) they are post hoc: chosen after the curve was seen, so they carry no weight in the record. The registered word
stays LEVEL on both footings. Self-built only.

## 6. The ceiling of the frozen scorer on this curve

The same 39 DR4 values with smaller assigned errors (scorer unchanged, 2 % floor kept), `odds/mwd1_odds.out`:

| assigned errors | canonical Delta (word) | alt Delta (word) |
|---|---|---|
| registered: bootstrap + 3 %/15 %, normalisation 3 % | -0.48 (LEVEL) | +0.23 (LEVEL) |
| bootstrap only, normalisation 3 % | -0.55 (LEVEL) | -0.51 (LEVEL) |
| bootstrap + 2 %, normalisation 1 % | -0.61 (LEVEL) | -1.26 (LEVEL) |
| bootstrap + 1 %, normalisation 1 % | -1.21 (LEVEL) | -0.85 (LEVEL) |
| bootstrap + 0.5 %, normalisation 0.5 % | -1.76 (LEVEL) | -0.65 (LEVEL) |
| bootstrap only, no normalisation | -1.88 (LEVEL) | -0.41 (LEVEL) |

**If a better measurement reproduced today's curve, no error level would give a word: |Delta| stays below 2.**
A word needs the curve itself to move, by a systematic correction whose direction is not known in advance.
