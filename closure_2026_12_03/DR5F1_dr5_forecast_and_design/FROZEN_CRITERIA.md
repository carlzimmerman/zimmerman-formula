# DR5F1 frozen criteria: what can Gaia DR5 do for the rise test in clean pairs? (FORECAST and DRAFT design)

Frozen 2026-12-03, before any forecast number of this lane was computed. **A power forecast from mock skies. It reads no new
data, forms no new velocity of any real pair beyond what DR4CP1 already formed (its data bootstrap is re-used only for the
per-cell error scale), and changes no registered word or registration.** The DR5 pre-registration
(`prep_2026/gaia_dr5_prep/PREREGISTRATION_DR5_CLEAN_SUBSET.md`, DOI 10.5281/zenodo.24764094) is not edited and its rows stand;
this lane only drafts proposed additions (`DRAFT_DR5_ADDENDUM.md`, headed DRAFT, NOT IN FORCE). kappa = 1/2 and 5.41 FITTED.
Canonical (a0 = 9.36e-11) and alt (a0 = 1.13e-10) footings are never pooled. Rule 6 stays ADOPTED. Nothing is adopted. No
sentence of this lane says data confirm, support, rule out or close anything.

## 0. Disclosure (what was seen before freezing)

DR4UX1 (all-pairs rise +0.032 +- 0.008), DR4CP1 (ladder R0 +0.017 +- 0.021; clean set +0.036 +- 0.032; power 18 / 2 / 54 of
100), DR4TS1 (third shell; tau floor; 0 clean close pairs beyond 500 pc), DR4UG1 (tau 0.107 / 0.073 in gamma), DR4TR1, DR4BF1,
the DR5 pre-registration. No forecast number of this lane.

## 1. Machinery (read-only imports, nothing edited)

- Samples U (250 pc) and V (250-500 pc), cells, clean set, Q2, bins, pools, weights, effective-variance ladder fit, the word
  rule: DR4CP1's `cp1_common`, `cp1_skies` and `cp1_run` (imported; `cp1_run.prep` for the DR4 data-bootstrap covariances;
  `fit_line`, `lr_of`, `word`). Sample V's catalogue is DR4UX1's `ux1_sample_V.csv`, kept in the session scratch (DR4CP1 read it
  from there too); its sha256 is printed and compared with DR4UX1's recorded hash if one is recorded.
- Mock skies: DR4SX1's conditioned skies through `cp1_skies.setup` / `SR.conditioned_sky`, with this lane's wrappers added in
  memory only (error scaling, screen, extra hypotheses). Main skies R = 64 (seeds 20261223000 + k) and twin skies 100 (seeds
  20261223500 + k), the same seeds and the same per-hypothesis random streams as DR4CP1 (its stream tag is identified by matching
  DR4CP1's first saved H0 sky bit for bit, stated in the result).
- Hypotheses: H0 (Newton), TP6_canonical (1.0725), TP6_alt (1.0900) (the pipeline's declared shape, DR4SR1), CMP (DR4CP1's
  RUWE-linked companions: companion if u < RUWE_max percentile rank; velocity x sqrt(1.26) and 0.100 km/s per axis added), BCMP
  (TP6_canonical x CMP), BCMPa (TP6_alt x CMP, new), BCMP0 (the BCMP code path with the TP6 factor set to 1; twin), CMPx
  (stress variant, PROVISIONAL: CMP with 0.200 km/s per axis; DR4CP1's data slope was about 3 times CMP's).

## 2. Scenarios

Every scenario is run for the three statistics of section 3, both footings, 100 twin skies each.

- **(a) DR4 as it is:** DR4 errors, no screen, tau 0. Gate (section 5).
- **(b) DR5 errors, same cuts, no screen:** star parallax errors x f_plx and proper-motion errors x f_pm in the mock noise and
  the conditioning cuts; sample growth g (variance / g, sky deviations / sqrt(g)).
- **(c) DR5 errors plus a companion screen** of efficiency e = 0.50, 0.80, 0.95 (fraction of companion-hosting pairs removed;
  e = 1.00 run as the twin). A removed pair leaves the sample. In companion-free hypotheses (H0, TP6) the same thinning is
  applied to a pseudo-companion draw of the same RUWE-rank probability, so each scenario's Newton reference is built on a
  sample thinned the same way. No false positives of the screen (PROVISIONAL; a false-positive rate only lowers N).
- **(d) (c) with a between-sample scatter tau** in the rise: tau = 0.018 (DR4's U-versus-V level, DR4TS1) and 0.009 (halved);
  tau = 0 printed beside. Each sky gets one offset per sample, N(0, tau^2), added to that sample's rise (all its cells for the
  ladder); the fit and the combination carry tau (random effects: block covariance for the ladder, weights 1 / (s_k^2 + tau^2)
  for the combined rises).

Per-cell covariance in a scenario: DR4CP1's data covariance (bootstrap + mock-mean term) times the ratio of the scenario's
H0 sky variance to the DR4 H0 sky variance (diagonals; off-diagonal scaled by the root of the product), divided by g. Bin
weights stay DR4CP1's data weights in every scenario. Twin skies carry sky scatter only, exactly as in DR4CP1 (the gate needs
this convention; stated as a caveat).

## 3. Statistics (detection = the statistic >= 3 sigma, per footing; the planted boost differs by footing)

- **S1 ladder R0** (DR4CP1's joint U + V effective-variance fit over the 18 cells, errors x sqrt(chi2 / dof) if > 1).
  Detection = RISE SURVIVES (R0 >= 3 sigma(R0)).
- **S2 all-pairs rise** (DR4UX1-type: mid minus close pool over each sample's whole kept sample with DR4CP1's pooling and fixed
  weights; U and V combined by inverse variance). Detection = RISE PRESENT (rho >= 3 s and |z(V - U)| <= 2.5).
- **S3 clean-set rise** (DR4CP1's clean set within the kept sample, combined U + V). Detection = rise >= 3 s. Information
  variant S3b: the clean set with > 2 arcsec in place of > 4 arcsec (a DR5 resolution design option).
- **Direction test** (excess along versus across the separation vector): not computed; the sky machinery returns only the
  scalar vtilde. Stated as not forecast.

Rates per scenario: **detection** = fraction of BCMP (canonical) / BCMPa (alt) skies detected; **false alarm** = fraction of
CMP skies detected (and CMPx as the stress false alarm); TP6 alone and H0 printed.

## 4. PROVISIONAL assumptions about DR5 (from memory; brackets)

1. Baseline about 10.5 yr against DR4's 5.5 yr. Parallax errors scale as T^-1/2: **f_plx 0.72** (bracket 0.65-0.80);
   proper-motion errors as T^-3/2: **f_pm 0.38** (bracket 0.30-0.50). Run: central (0.72, 0.38) and the weak end (0.80, 0.50).
2. Sample growth from the looser effect of the parallax S/N >= 40 cut and cut 5 at the same cuts: **g_U 1.05 (1.00-1.10),
   g_V 1.20 (1.00-1.40)**; better resolution of close pairs is not added to the cuts' samples (the > 4 arcsec clean rule is
   ours); its effect is shown only through S3b.
3. Companion screen sources in DR5 (epoch astrometry for all stars, more NSS orbital and acceleration solutions, more RVS
   epochs): an efficiency e is not predicted here; the bracket 0.50 / 0.80 / 0.95 is a design input. Companions with periods
   longer than the baseline and faint companions remain hardest.
4. Acceleration terms: a longer baseline averages companions with P < T out of the mean proper motion and makes curvature of
   longer periods detectable; this is folded into e, not modelled separately.
5. The companion population is DR4CP1's model (one model; it does not track faintness). CMPx is the stress variant.
6. Between-sample scatter tau: 0.018 (DR4) and 0.009 (halved); its cause is unknown (DR4UG1).

## 5. Gate and twins

- **Gate (a):** on DR4CP1's own saved skies AND on this lane's regenerated DR4 skies, S1 prints RISE SURVIVES in exactly
  18 / 2 / 54 of 100 (BCMP / CMP / TP6_canonical), and the regenerated e = 0 skies equal DR4CP1's saved arrays bit for bit for
  H0, TP6_canonical, CMP and BCMP. If the gate fails, the forecast is printed with **GATE FAILED** on every table.
- **Twin P (planted boost, perfect screen):** in (c) with e = 1.00, each statistic's BCMP / BCMPa detection rate equals its
  TP6-alone rate within 2 binomial sigma (sqrt(2 p (1 - p) / 100), at least 3 counts), and the mean statistic lies within one
  mean sigma of the planted TP6-size rise in that statistic.
- **Twin Z (zero boost):** BCMP0's detection rate equals CMP's (the false-alarm rate) within 2 binomial sigma, for every
  statistic in (a) and in (c) at e = 0.80.
- A failed twin is printed beside every table it touches; numbers are still reported.

## 6. Best design (rule fixed now)

Per footing and per tau (0, 0.009, 0.018), among statistics S1-S3 (and S3b) and screens e, the design with the highest
detection rate subject to a false alarm <= 5 of 100 (CMP) is named best; its CMPx false alarm is printed beside. **"DR5 can
decide a slight boost" only if the best design's detection is >= 80 of 100 with false alarm <= 5 of 100 at tau = 0.018**; at
tau 0.009 or 0 it is printed as conditional on the scatter shrinking. Otherwise the result says plainly that DR5, in this
forecast, cannot decide a slight boost.

## 7. Before DR5 (ground-based screen; analytic from the skies, PROVISIONAL)

From the screened skies' sigma of S2 / S3 as a function of the kept-pair number (sigma proportional to 1 / sqrt(N) at fixed
screen), the number of screened pairs needed for sigma <= R_TP6 / 3 (50 % detection) and <= R_TP6 / 3.84 (80 %), at screen
efficiency 0.80 and 0.95, tau 0 and 0.018; the cost in spectra (two or more RV epochs per star) and imaging targets, and an
order-of-magnitude telescope time with the per-target times stated as PROVISIONAL.

## 8. Files and compute

`dr5f1_skies.py` (skies), `dr5f1_power.py` (gate, twins, scenarios, best design, ground screen), outputs `dr5f1_*.json/.out`,
`RESULT.md`, `DRAFT_DR5_ADDENDUM.md`. Skies in the session scratch, never in git. `caffeinate -i nice -n 17 python3 -I -B`, at
most 3 workers. No network, no new data. Commits local with explicit paths: this file alone, then code and outputs, then the
result and the draft.
