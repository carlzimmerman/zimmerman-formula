# GFC2 frozen criteria: globular-cluster outer dispersion excess against the Galactic field, re-frozen

Frozen 2026-12-04 on the owner's word ("Yes, freeze GFC2"). Written and committed alone, before any GFC2 script exists
or runs. kappa = 1/2 and 5.41 FITTED. Footings canonical (a0 = 9.36e-11 m/s^2) / alt (1.13e-10 m/s^2), graded
separately, never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Cold dark energy is a gravitating field
component, not a particle.

## What GFC2 is, and what it is not blind to

GFC2 asks GFC1's question again (criteria `closure_2026_12_03/GFC1_globular_field_contrast/FROZEN_CRITERIA.md`):
does each globular cluster's outer / inner dispersion ratio, measured against Newton, **rise with the predicted
form B excess x_i** (form B REST: slope 1), or stay flat (Newton = LCDM = form B MOVE: slope 0)?

**GFC2 is NOT blind.** It uses the same 27 Gaia DR4 cones that GFC1 read (sha256 in GFC1's
`fetch/gfc1_fetch_log.txt`; no new fetch), and GFC1's frozen run, Amendment A1 and the information union have been
read (union slope -0.13 +- 0.45 / -0.14 +- 0.38, chi2 185 / 20, every cluster about 12 % below Plummer). GFC2 fixes
the three faults GFC1's RESULT named, and only those, chosen before any GFC2 number:

1. membership that holds in both rich and field-dominated cones (GFC1's frozen cut failed in 18 of 25 cones; A1's free
   mixture swapped labels in the three richest);
2. twins with field stars and with between-cluster scatter (GFC1's twins had neither);
3. a tidally truncated Newton reference (King 1966) in place of untruncated Plummer, and a fitted between-cluster
   scatter in the slope error (GFC1 had chi2 / dof 9 and no term for it).

GFC2's word is a new frozen word. It does not replace GFC1's word (NEITHER, a membership failure), which stands in
the record as frozen.

## Forecast (honest, from A1's 19 clusters and their errors; before any GFC2 number)

Slope separation (REST 1 vs Newton 0) = 1 / sigma_b, against the between-cluster scatter s_int that remains:

| s_int | 0 | 0.02 | 0.03 | 0.05 | 0.085 (GFC1 union level) |
|---|---|---|---|---|---|
| canonical | 1.8 | 1.6 | 1.4 | 1.1 | 0.7 sigma |
| alt | 2.2 | 1.9 | 1.6 | 1.3 | 0.9 sigma |

With up to 25 clusters (if the new membership recovers NGC 104, 5139, 6752 and the Terzans) the zero-scatter numbers
rise to about 2.1 / 2.5. **The expected word is UNDECIDED** unless the King reference removes most of the scatter.
Frozen anyway on the owner's word. A one-sided reading is still possible: b < 1 by 2 sigma_b needs sigma_b < 0.5,
reachable only if s_int < about 0.01.

## Sample (fixed now; as GFC1)

The same 27 clusters, Baumgardt structural columns from `real_research/data/globular_clusters/
baumgardt_gc_parameters.tsv` only (R_sun, R_GC, mass, rh_l, rh_m, r_t, sigma0), x_i per footing from
`closure_2026_12_02/DRX1_dr4_reframing_search/survey_gc_forecast.out` (the smaller L* end, as GFC1). Data: the 27
FITS cones under `real_research/data/globular_clusters/gfc1_dr4_cones/`, each checked against its logged sha256
before use (a mismatch drops that cluster as DATA CHANGED).

Star-level cuts as GFC1: G < 19.5, RUWE < 1.4 (already in the query); proper motions to km/s at Baumgardt's R_sun;
per-star errors = DR4 catalogue errors x 1.1. GFC1's hard parallax cut is REPLACED by the parallax term below.

Bins as GFC1: inner R in [0.5, 1.5] rh_l, outer R in [2, 4] rh_l capped at 0.3 r_t.

## 1. Membership: an anchored three-term mixture

**Anchor (from stars inside 0.5 rh_l, which never enter a bin).** Core stars: R < 0.5 rh_l. If fewer than 30, R < 1.0
rh_l (the anchor uses only their mean, never a dispersion); if still fewer than 30, the cluster is DROPPED (ANCHOR).
- mu_c: 2-D proper-motion mode of the core stars (histogram 0.1 mas/yr cells, smoothed 3 x 3), then the mean of core
  stars within 3 x max(sigma0, 2 km/s) (converted to mas/yr) plus 3 x their median error, iterated three times.
- plx_c: inverse-variance mean parallax of the core stars that pass that PM clip.
- K_c: the cluster colour-magnitude density, a 2-D Gaussian kernel estimate in (bp_rp, G) with bandwidths 0.05 and
  0.20 mag over the clipped core stars.
mu_c and plx_c are **held fixed** in the mixture (this is what prevents the label swap).

**Field templates (from the bin stars themselves, by EM).** K_f: the same kernel over all bin stars, each weighted by
its current field probability; field PM: one 2-D Gaussian (mean and full covariance, free) convolved with each
star's errors; field parallax: one Gaussian (mean and width, free) convolved with each star's error.

**Mixture per cluster, fitted jointly to both bins by EM (30 iterations, or until every parameter changes by
< 1e-4 relative):** each star's likelihood is
- cluster: f_b x N2(v; mu_c, (sigma_b^2 + e^2) I) x N(plx; plx_c, e_plx^2 + 0.02^2 mas^2) x K_c(bp_rp, G)
- field: (1 - f_b) x N2(v; mu_f, S_f + E) x N(plx; m_f, s_f^2 + e_plx^2) x K_f(bp_rp, G)

with b = inner / outer bin, sigma_b the intrinsic dispersion of the total proper motion in km/s (isotropic per
component, as GFC1), f_b the bin's cluster fraction. A star with no bp_rp gets CMD factor 1 in both components. K_c
and K_f are each normalised over the (bp_rp, G) box that holds the cone's stars. The M-step for sigma_b maximises the
membership-weighted likelihood with each star's error (not the weighted variance). Start: sigma_b = 0.7 sigma0, f_b =
0.5, field at the bin stars' median and 1.48 x MAD.

Q_obs = sigma_out / sigma_in.

**Membership screen (drop rules; any one drops the cluster, reason printed):** fitted sigma_in outside [0.4, 1.5] x
sigma0 (MEMBERSHIP FAILED); expected members f_b N_b below 40 in either bin; bootstrap error of ln sigma_out above
0.10 (GFC1's 10 % rule); EM not converged in 30 iterations. sigma0 enters only this screen, never the slope.

**Statistical error:** bootstrap over stars, B = 100, the whole EM refitted each time (anchor kept fixed), on ln Q
and on ln sigma_out.

## 2. Newton reference: King (1966), primary

An isotropic King (1966) model (lowered isothermal distribution function), mass follows light, solved numerically
(Poisson equation integrated outward from W0 to the tidal radius). Per cluster, W0 is chosen in [1, 12] so that the
model's r_t / R_h (R_h = the projected radius holding half the mass) equals Baumgardt's r_t / rh_l; if no W0 in
[1, 12] matches, W0 is clamped at the end and the cluster flagged (kept). The model is scaled so R_h = rh_l. Q_N is
the ratio of the projected total-proper-motion dispersions, each bin's model value being the RMS of the projected
1-D dispersion over that bin's member radii, every star weighted by its cluster probability (GFC1's D4 rule, now
weighted).

Model-error term mass_i: half the difference of ln Q_N between r_t / rh_l scaled by 0.8 and by 1.25.

Code check (K0, before any data): the solver reproduces the King-model concentration c = log10(r_t / r_0) to 1 % at
W0 = 3, 6, 9 against the analytic central-density relation, and its projected-dispersion profile falls to zero at
r_t.

## 3. Slope with fitted between-cluster scatter

y_i = ln(Q_obs / Q_N,King). e_i^2 = stat_i^2 + mass_i^2 + 0.02^2 (GFC1's floor). Fit y = a + b x_i with an
additional intrinsic scatter s_int: the variance of cluster i is e_i^2 + s_int^2; s_int >= 0 by restricted maximum
likelihood (REML: a and b integrated out); then a, b and sigma_b by weighted least squares at that s_int. Per
footing. s_int, a and chi2 / dof at s_int are printed.

## Words (per footing; GFC1's words, with sigma_b now including s_int)

- **REST FOLLOWED**: b > 0 at >= 2 sigma_b AND |b - 1| < 2 sigma_b.
- **NEWTON FOLLOWED** (Newton = LCDM = form B MOVE): |b| < 2 sigma_b AND b < 1 by >= 2 sigma_b.
- **NEITHER**: b > 1 by >= 2 sigma_b, or b < 0 by >= 2 sigma_b.
- **UNDECIDED**: anything else.
- **NOT EVALUABLE**: fewer than 12 clusters survive, or fewer than 4 with x below 2 % or fewer than 4 above 4 %
  (canonical column), as GFC1.
- **NO WORD**: any gate below fails.

No line says the data confirm, support or rule out a theory.

## Gates (all must pass for a word; per footing)

- K0: the King solver check above.
- K1: GFC1's K1 (the forecast script reproduces the DRX1a ceiling 2.25 / 2.68).
- T1 (planted REST, calibration): mocks with each surviving cluster's real radii, per-star errors (astrometric and
  photometric positions resampled from the real stars) and fitted fractions: cluster members drawn from the King
  model scaled to the fitted sigma_in, outer bin times exp(x_i + d_i) with d_i ~ N(0, s_int fitted on the real data);
  field stars drawn from the fitted field components; the whole GFC2 pipeline run on each (anchor included, core
  stars drawn the same way). 10 seeds. Passes if |b_hat - 1| < 2 sigma_b in >= 8 of 10 AND the mean of b_hat over
  the 10 lies within 0.5 sigma_b(mean) of 1.
- T2 (planted Newton, calibration): the same with x_i set to 0 in the draw; passes if |b_hat| < 2 sigma_b in >= 8 of
  10 AND does not read REST FOLLOWED in >= 9 of 10.
- T3 (power without scatter): T1 with d_i = 0; printed with its REST FOLLOWED count (information on what the
  measurement alone could do; not a gate).
- T4 (label-swap guard): in each of NGC 104, 5139, 6752 (A1's swaps), a mock with the fitted field and cluster
  components must return sigma_in within 15 % of the planted value in >= 9 of 10 seeds.
- M1 (mutant): x shuffled across clusters (10 fixed permutations) on the real data; must read REST FOLLOWED in
  <= 2 of 10.
- M2 (mutant): the mixture without the parallax and CMD terms (PM only, anchor kept); must change some cluster's Q by
  > 1 % (the anchors bite).

## Variants (information, printed, never change a word)

- V1: Q_N from GFC1's Plummer reference (imported unedited), same membership: isolates what the King change does.
- V2: King with r_t / rh_l at the catalogue median for every cluster (removes the per-cluster truncation lever).
- V3: radial and tangential components separately (anisotropy check).
- V4: x replaced by ln(g_ext / a0) at each cluster (a model-free field trend).
- V5: s_int fixed at 0 (GFC1's error model) on the GFC2 membership.

## Script review

Before the first run on data, an independent Opus review reads these criteria and the script only (no GFC2 number);
every change it causes is a dated DEPARTURE, committed before the first run, as in GFC1.

## What this does not do

It does not fetch; does not refit gamma or touch any wide-binary chain or the release-day pipeline; does not choose
REST or MOVE (owner decision CQ2); does not replace GFC1's frozen word; does not score LCDM against form B beyond the
statement that Newton is LCDM's own prediction for these clusters.
