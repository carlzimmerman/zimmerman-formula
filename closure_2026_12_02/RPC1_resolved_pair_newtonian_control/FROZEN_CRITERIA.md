# RPC1 frozen criteria: a Newtonian control for the wide-binary method, from DR4 close resolved pairs

Frozen 2026-12-02, before any DR4 `nss_resolved_pair` row was queried or read by this lane. Blind to the release-day
session's DR4 gamma-hat and fit lines: this lane never opens them. Nothing here is a registered test of form B; it is a
control of the method. kappa = 1/2 and 5.41 are FITTED. Rule 6 stays ADOPTED. Adopts nothing.

Code at freezing (uncommitted when this file is committed; any later edit is listed as a departure in RESULT.md):
`rpc1_common.py` sha256 `65b1f069...5b515f34`, `rpc1_boost_bound.py` sha256 `925a317e...a7fc8cf4dc`. Registered pipeline
imported unchanged: `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` sha256 `7c884e0e...c8cf4dc7c9` (last commit
2a18b570e8).

## 0. Why a control, and form B's boost in the window (law's own numbers, both footings)

Close pairs (50 to 400 AU) have internal accelerations far above a0: y = gN/a0 is about 150 to 10^5. Form B's law
g^2/(a0 + g) = gN gives g/gN = (1 + sqrt(1 + 4/y))/2, velocity boost sqrt(g/gN) - 1, about 1/(2y).
`rpc1_boost_bound.py` (output `rpc1_boost_bound.out/.json`), registered Newtonian MC in this lane's window, boost
evaluated at each pair's TRUE 3-D separation and with the worst-case external-field reduction y -> y - y_extN:

| footing | a0 (m/s^2) | worst pair (0.464 Msun at 400 AU) | 99th-percentile pair | shift of the median v-tilde |
|---|---|---|---|---|
| canonical | 9.36e-11 | 2.7e-3 | 2.65e-3 | 2.9e-4 |
| alt | 1.13e-10 | 3.3e-3 | 3.19e-3 | 3.6e-4 |

**Stated bound: form B moves the control statistic by less than 0.001 on either footing.** At the control's precision
(about 0.01) form B and Newton predict the same number: gamma = 1. The control cannot tell them apart and is not meant to.

## 1. Data (DR4), one async query

```
SELECT rp.source_id, rp.source_id_secondary, rp.solution_type, rp.parallax, rp.parallax_error,
       rp.separation, rp.separation_au, rp.pmra_diff, rp.pmdec_diff, rp.pmra_diff_error, rp.pmdec_diff_error,
       rp.astrometric_jitter, rp.efficiency, rp.ra_primary, rp.dec_primary, rp.position_angle,
       rp.significance_of_additional_parameters, rp.curvature_relative_motion_significance,
       g1.phot_g_mean_mag AS g_mag1, g2.phot_g_mean_mag AS g_mag2, g1.b AS b_gal,
       g1.radial_velocity AS rv1, g1.radial_velocity_error AS erv1,
       g2.radial_velocity AS rv2, g2.radial_velocity_error AS erv2,
       m1.number_of_pairs AS npairs1, m2.number_of_pairs AS npairs2
FROM gaiadr4.nss_resolved_pair AS rp
LEFT JOIN gaiadr4.gaia_source AS g1 ON g1.source_id = rp.source_id
LEFT JOIN gaiadr4.gaia_source AS g2 ON g2.source_id = rp.source_id_secondary
LEFT JOIN gaiadr4.nss_multiplicity AS m1 ON m1.source_id = rp.source_id
LEFT JOIN gaiadr4.nss_multiplicity AS m2 ON m2.source_id = rp.source_id_secondary
WHERE rp.parallax > 10 AND rp.parallax < 40 AND rp.separation >= 400 AND rp.separation < 4000
```

One query, async, anonymous; on HTTP 429 wait at least 10 minutes; never run beside a release-chain fetch if it can be
avoided. If the joins time out, fallback (a listed departure): the same `rp` query alone, then one upload query per
joined table, one at a time. Column names were checked against the release-day VOSI listing.

## 2. Cuts (primary sample)

| cut | value | registered counterpart / reason |
|---|---|---|
| distance | 25 <= 1000/parallax < 100 pc | registered < 250 pc; nearer keeps orbital motion >> errors; 25 pc = the registered MC's own floor |
| angular separation | 1.0 <= theta < 4.0 arcsec | ESA proximity bias up to ~13 microarcsec below 1 arcsec; 4 arcsec = table limit |
| projected separation | 50 <= s < 400 AU, s = theta x 1000/parallax | replaces 2-30 kAU; >= 50 AU keeps P >~ 250 yr, so 66 months is < 2 % of an orbit |
| |b| | > 15 deg (b of the primary) | registered |
| G | < 17 both (gaia_source phot_g_mean_mag) | registered |
| parallax S/N | parallax / parallax_error >= 40 (pair parallax) | registered (common parallax, so the consistency cut does not apply) |
| total mass | 0.464 < Mt < 4.31 Msun, registered rule M = mass_of_MG(G - 5 log10(d/10)) per star | registered |
| solution quality | astrometric_jitter < 0.5 mas (STOCHA false) and efficiency >= 0.05 (EFF false) | replaces RUWE / ipd_frac_multi_peak, which do not describe a joint pair solution |
| solution type | ResolvedPairLinear, ResolvedPairAcceleration, ResolvedPairJerk kept; ResolvedPairFixed kept with v-tilde = 0; DiverseAcceleration / DiverseJerk REMOVED (ESA: likely hierarchical triples) and counted | analogue of the NSS screen; Fixed pairs kept so that selecting on detected motion cannot bias v-tilde up |
| third source | npairs1 = 1 and npairs2 = 1 (no third source within 4 arcsec in `nss_multiplicity`); NULL counts as 1 | analogue of the triple search (only within 4 arcsec) |
| RV screen | where both RVs exist: reject |rv1 - rv2| > max(3 sigma, 3 v_c) | registered |
| v-tilde error | sigma(vt) <= 0.1 max(1, vt/2), from pm*_diff_error and the parallax error (not applied to Fixed rows) | registered |
| v-tilde cap | VTCAP = 6.0 in the estimator only | registered |

Not applied (listed departures): chance-alignment statistic (the table holds only pairs ESA classes as physical; chance
pairs at < 4 arcsec with common parallax within 100 pc are negligible); extinction cut (d < 100 pc); gaia_source NSS bit
(every component here is in an NSS table by construction).

## 3. Statistic

v-tilde is the registered catalogue builder's (`build_catalog.frozen_cuts`): vt = 4.74047 |d mu| d/1000 / sqrt(G Mt / s),
|d mu| = hypot(pmra_diff, pmdec_diff). The Newtonian forward model is the registered `make_population` (Kepler orbits,
isotropic orientation, 5 % mass scatter, DR4 error model) run with the lane's window through its own arguments
(dmax 100 pc, 0.05-0.4 kAU, G < 17), with the same angular, distance and mass cuts applied to its output; Newtonian
v-tilde from the registered `vtilde_of(pop, 1.0, a0)`. 3,000,000 draws per eccentricity law (seed 3 thermal, 4 flat).

Why not the registered gamma_inf fit: its bins stop at log10 y = 2.2, the shape gamma(y) -> 1 at high y gives gamma_inf no
leverage there, and its nuisance kappa is anchored exactly on the high-acceleration bins. This control measures that
anchor: a uniform velocity scale gamma at high acceleration, which is what the registered kappa is.

- **PRIMARY** (registered pieces only): gamma_th = median(vt_data)/median(vt_thermal), gamma_fl = median(vt_data)/median(vt_flat)
  (thermal = registered default, flat = registered bracket), sigma from 400 data bootstraps plus the model's finite-MC error.
  Model medians before data: thermal 0.5268, flat 0.5906 (they differ by 12 %: eccentricity is the main degeneracy).
- **SECONDARY** (point estimate): the thermal share w of an f(e) mixture is read from the data's scale-free shape ratio
  R = q75/q25 (a pure velocity scale leaves R unchanged); gamma_mix = median(vt_data)/median_model(w), w clamped to [0, 1],
  sigma from 300 bootstraps. Model R: flat 1.909, thermal 2.110.

## 4. Pass band and labels

PRIMARY label:
- **PASS**: gamma_th >= 0.95 and gamma_fl <= 1.05 (the data median lies between the two Newtonian medians, widened by the
  registered kappa window 0.95-1.05).
- **FAIL HIGH**: gamma_fl - 2 sigma > 1.05. **FAIL LOW**: gamma_th + 2 sigma < 0.95. **UNDECIDED**: otherwise.
- **NOT EVALUABLE**: N < 300 after cuts; or the Fixed share of the otherwise-selected pairs > 5 %; or the twin (section 5)
  fails at the DR4 sample size.

SECONDARY label on gamma_mix: PASS if 0.95 <= gamma_mix <= 1.05 and |gamma_mix - 1| <= 3 sigma; PASS WITH OFFSET if inside the
window but more than 3 sigma from 1; FAIL HIGH / FAIL LOW if more than 2 sigma outside the window; else UNDECIDED. If R lies
outside the model bracket [1.909, 2.110] by more than 2 sigma_R, the secondary is also printed as SHAPE OUTSIDE BRACKET
(the e-mixture does not describe the data; contamination or error broadening is then the first suspect).

The headline is the PRIMARY label. Expected under Newton and under form B (section 0): PASS on both.

Information only (no label weight): V1 0.4-1.0 arcsec (proximity-bias regime); V2 Fixed pairs excluded; V3 Linear only;
V4 s 50-150 vs 150-400 AU; V5 d < 50 pc; V6 multiplicity screen off; V7 Diverse pairs included; gamma per log10 y bin
(edges 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.5) on each footing's y (the statistic itself does not depend on a0; only the bins do).

## 5. Twin (before DR4)

T1, synthetic: registered MC catalogues (new seeds) at N = 3,000 and 10,000, truth thermal and truth flat, velocities x 1.0
and x 1.2. Required: x 1.0 reads PASS (primary and secondary); x 1.2 is detected: primary not PASS, and secondary within
max(2 sigma, 0.02) of 1.2 with label FAIL HIGH. Re-run at the DR4 primary N before the DR4 label is read; failing there
makes the DR4 label NOT EVALUABLE.
T2, DR3 analogue: the rehearsal catalogue with v x 1.2 must move both gammas up by 1.2 (code-path check).

## 6. DR3 rehearsal (NON-SCORING)

El-Badry, Rix & Heintz (2021) pairs (local copy) with 25-100 pc, 1-4 arcsec, 50-400 AU, |b| > 15, G < 17, plx S/N >= 40
both, mass range, R_chance_align < 0.01, relative motion from the two gaia_source DR3 proper motions; RUWE < 1.4 both as
printed; ipd_frac_multi_peak <= 2 both as a variant (it removes most close pairs). Same statistic. Code path only; DR3
two-source astrometry at 1-4 arcsec is known to be poorer; evidence for nothing.

## 7. What each outcome would mean for the main test (said now)

- **PASS** shows that the registered v-tilde formula, the registered mass rule and the registered Kepler projection model
  give the right absolute velocity scale, to 5 %, for DR4 pairs where gravity is Newtonian. It does NOT validate the main
  sample's contamination handling at 2-30 kAU: hidden companions, chance alignments and the triple rate all change with
  separation, and the main test uses two gaia_source solutions, not the joint resolved-pair solution.
- **FAIL HIGH** candidates, in the order to check: (1) unresolved inner companions (photocentre motion inflates d mu) --
  transfers to the main test, and there it is separation-dependent, so it can mimic a boost; (2) eccentricity flatter
  than uniform, or the registered MC's a-distribution -- transfers as a calibration error (the main test anchors kappa,
  so a uniform error is absorbed, but it raises the chance its kappa leaves 0.95-1.05, which the registered rule reads as
  "systematic-limited, no verdict"); (3) masses biased low by the registered M_G rule for these stars -- transfers;
  (4) resolved-pair-pipeline caveats -- does NOT transfer.
- **FAIL LOW** candidates: masses biased high (light of an unseen companion raises M_G-based mass), relative motion damped
  by the joint fit, superthermal eccentricities. Same transfer rules.
- **DR4 caveats that could cause a failure specific to `nss_resolved_pair`** (DR4LIT1 SCAN.md section 1B): no
  unit-weight-error renormalisation (errors and gof mis-scaled: affects the v-tilde error cut and sigma, not the median,
  unless errors are badly wrong); no chromaticity correction in the joint pair astrometry (colour-dependent relative
  position and motion offsets for pairs of unlike colour); proximity bias up to about 13 microarcsec below 1 arcsec
  (variant V1 only; tiny against mas/yr motions); no Keplerian model (Linear / Acceleration / Jerk fits average or
  expand the motion over 66 months: negligible at >= 50 AU, checked with V4); orbital curvature at short periods
  (Acceleration / Jerk pairs give the motion at the reference epoch; Fixed / Linear choice by BIC could drop slow pairs,
  hence Fixed kept and its share capped). None of these touches the main test's two-source astrometry at > 8 arcsec.
- A failure of this control does not change any registered label of the main test. It would be reported beside it as a
  method warning, with the candidate causes above checked in order.

## 8. Order and commits

This file is committed alone. Then: twin (T1), DR3 rehearsal, DR4 query, DR4 run, RESULT.md; commit and push with explicit
paths. Both footings are shown for the bound and the y bins; footings are never pooled. Adopts nothing.
