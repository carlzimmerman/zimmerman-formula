# GFC1 frozen criteria: globular-cluster outer dispersion excess against the Galactic field strength

Frozen 2026-12-03 on the owner's word ("Yes, freeze it"). Written and committed alone, before any GFC1 script runs on
data and before any Gaia DR4 globular-cluster row or any dispersion profile is read for this lane. kappa = 1/2 and
5.41 FITTED. Footings canonical (a0 = 9.36e-11 m/s^2) / alt (1.13e-10 m/s^2), graded separately, never pooled. Rule 6
and P9 stay ADOPTED. Adopts nothing. Cold dark energy is a gravitating field component, not a particle.

## Question

DRX1 (origin d313e0f688, e86736bca4, de7682b2aa) asked whether each nearby globular cluster's outer / inner
dispersion ratio sits above Newton, and capped at 2.25 / 2.68 sigma, because errors common to every cluster
(anisotropy, profile shape) swamp a 5 % signal. GFC1 asks a different question: does the excess **track the
strength of the Galactic field at each cluster**, as form B's REST reading predicts (6-9 % for outer-disc clusters,
0.5-2 % for bulge clusters), or is it flat, as Newton (= LCDM, no dark matter in globular clusters) predicts? Common
errors cancel in a slope. Under CQ2's MOVE reading form B is Newton exactly, so this lane tests **form B REST against
Newton / LCDM / form B MOVE**. It does not choose between REST and MOVE (an owner decision); it reports which one the
data follow.

## Forecast (before data; `forecast/gfc1_forecast.py`, committed after this file)

Slope separation (form B REST slope 1 vs Newton slope 0): 2.4 / 2.8 sigma (mass-profile error 0.05, distant-cluster
statistic 3 %), 2.0 / 2.4 (5 %), 1.6-1.8 / 1.8-2.1 (mass-profile error 0.10). Below the 3-sigma gate; frozen anyway
on the owner's word. The main Newtonian look-alikes (mass segregation and tidal heating, both stronger in the more
evolved, tidally stronger bulge clusters) raise the bulge clusters' Newton ratio, which pushes the slope NEGATIVE:
the test is one-sided against Newton producing a form-B slope.

## Sample (fixed now)

The 27 clusters of `closure_2026_12_02/DRX1_dr4_reframing_search/survey_gc_forecast.out`: NGC 104, 3201, 4372,
BH 140, NGC 4833, 5139, 6121, 6171, 6218, 6254, 6266, 6304, 6352, HP 1, Ter 1, NGC 6397, Ter 5, Ter 9, NGC 6540,
VVV-CL160, NGC 6544, 6553, IC 1276, NGC 6626, 6656, 6752, 6809. Structural parameters (R_sun, R_GC, mass, rh_l, rh_m,
r_t) from `real_research/data/globular_clusters/baumgardt_gc_parameters.tsv` only.

A cluster enters the fit only if both radial bins below hold at least 40 members after cuts and the error-deconvolved
outer dispersion has a statistical error below 10 %. Clusters dropped by this rule are listed with the reason. The
lane is NOT EVALUABLE if fewer than 12 clusters survive, or fewer than 4 with predicted excess below 2 % (canonical
column) or fewer than 4 above 4 %.

## Data (needs a separate owner word to fetch)

Gaia DR4 astrometry, fetched with the DP9 login hook (no credential values in files or logs). Per cluster, a cone of
radius min(0.3 r_t, 5 rh_l) around Baumgardt's centre. Members: G < 19.5; RUWE < 1.4; parallax within 3 sigma of
1000 / R_sun(pc) (with the parallax error); proper motion within 3 sigma_tot of the cluster mean, iterated twice;
stars inside 0.5 rh_l dropped (crowding). Proper motions converted to km/s at Baumgardt's R_sun; the per-star error
is the DR4 catalogue error times 1.1 (floor inflation, fixed now). No fetch happens under this file; the fetch is a
separate owner decision.

## Statistic

Per cluster: inner bin R in [0.5, 1.5] rh_l, outer bin R in [2, 4] rh_l capped at 0.3 r_t. In each bin the intrinsic
dispersion of the TOTAL proper motion (both components, radial and tangential together, which halves the anisotropy
lever) is found by maximum likelihood with each star's own error. Q_obs = sigma_out / sigma_in.

Newton reference Q_N: `survey_newton_model_spread.py`'s `model()` (imported unedited), gamma = 4, Re = rh_l,
am_stretch = rh_m / (1.305 rh_l), isotropic, projected and averaged over each bin's member radii.

Per cluster y_i = ln(Q_obs / Q_N); per footing x_i = ln(form B / Newton excess) from `survey_gc_forecast.out` (the
smaller of the two L* window ends: the same column DRX1a used). Error e_i^2 = stat_i^2 + mass_i^2 + 0.02^2, where
stat_i is the bootstrap error of y_i (B = 400 over members), mass_i is Q_N's change for d(rh_m / rh_l) = +-0.05, and
0.02 is the per-cluster anisotropy + shape floor (uncorrelated part). A free intercept a absorbs the common part.

Fit y = a + b x by weighted least squares; sigma_b from the fit. Separately for canonical and alt.

## Words (per footing)

- **REST FOLLOWED**: b > 0 at >= 2 sigma_b AND |b - 1| < 2 sigma_b.
- **NEWTON FOLLOWED** (Newton = LCDM = form B MOVE): |b| < 2 sigma_b AND b < 1 by >= 2 sigma_b.
- **NEITHER**: b > 1 by >= 2 sigma_b, or b < 0 by >= 2 sigma_b.
- **UNDECIDED**: anything else.

The intercept a is printed, not graded (a positive a with b near 0 is a common excess that neither model predicts as a
slope; it would be reported as such). No line says the data confirm, support or rule out a theory.

## Variants (information, printed, never change a word)

- V1: rh_m / rh_l set to the catalogue median for every cluster (removes Baumgardt's kinematic N-body input from Q_N;
  circularity check).
- V2: radial and tangential components separately (anisotropy check).
- V3: the 9 nearby clusters of DRX1a alone (a level test as DRX1a framed it).
- V4: x replaced by ln(g_ext / a0) at each cluster (a model-free field trend).

## Twins and checks (all must pass, otherwise the word is NO WORD)

- K1: the forecast script reproduces the DRX1a ceiling (2.25 / 2.68 sigma for the 9 nearby clusters) from the same
  inputs.
- T1 (planted REST): mock members drawn from the Newton model times exp(x_i) in the outer bin, with each cluster's
  real member count, radii and per-star DR4 errors; 10 seeds; must read REST FOLLOWED in >= 6 of 10 (the forecast
  power at 2.4-2.8 sigma is about 65-80 %; the mark is set from it now).
- T2 (planted Newton): the same with x set to 0; must NOT read REST FOLLOWED in >= 9 of 10.
- M1 (mutant): x shuffled across clusters (10 fixed permutations) on the real data; must not read REST FOLLOWED in
  >= 8 of 10.
- M2 (mutant): the likelihood without per-star errors; must move sigma_out and sigma_in (any cluster's Q by > 1 %),
  showing the deconvolution bites.

## What this does not do

It does not refit gamma or touch any wide-binary chain; does not use the release-day pipeline; does not choose REST or
MOVE; does not score LCDM against form B beyond the statement that Newton is LCDM's own prediction for these
clusters. It is not blind to DRX1's forecasts (made from structural columns only); it is blind to every dispersion
measurement.
