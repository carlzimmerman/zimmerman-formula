# ASX1 result: the DR4 wide-binary excess against angle, AU and star properties

**POST HOC. Information only. No weight for any registered label in either direction** (the registered DR4 wide-binary
labels stay UNDECIDED on both footings; DR4CS1's word stays UNDECIDED). kappa = 1/2 and 5.41 FITTED. Footings never
pooled (every statistic here is footing-free; only the template columns carry a footing). Rule 6 stays ADOPTED. Adopts
nothing. Nothing here says the data confirm, support or rule out a theory.

Owner's go (2026-12-03): "Yes, start it". Criteria `FROZEN_CRITERIA.md`, committed alone first (5cdba49597), before any
binned excess of this lane. Samples: DR4SX1's U (23,524 pairs, d < 250 pc) and DR4UX1's shell sample V (27,418 pairs,
250-500 pc, sha256 f1e214a6...), both read-only; V arrived before the 17:30 UTC fallback, so the primary reading is U + V.
No network was used for tests 1 and 2; test 2b used two logged-in TAP jobs (section below).

## The words

- **Test 1 (angle against AU): NO WORD (twins TA and TU failed); the frozen rule alone gives UNDECIDED.**
  - (a) angle at fixed AU: alpha = **-0.084 +- 0.033** per decade of angle (z -2.5).
  - (b) AU at fixed angle: beta = **+0.147 +- 0.039** per decade of separation (z +3.8).
  - A planted angle-only artefact was read as ANGLE-DRIVEN in 1 of 10 skies (MIXED in 2), and a planted bare-law boost
    as AU-DRIVEN in 2 of 10. At this sample size the angle/AU test cannot reliably catch either planted pattern, so it
    gives no word. The flat-offset control (TF) and the null (TN) passed 10 of 10; the data control C1 (angle shuffled at
    fixed AU) passed (alpha +0.046 +- 0.028).
- **Test 2 (slices only artefacts should move): ARTEFACT FINGERPRINT for faintness, colour, RUWE and parallax error;
  NO TREND for sky position (|b|, ecliptic latitude) and ipd_frac_multi_peak; UNDECIDED for distance.**

- **Test 2b (Amendment A1, 3.82 sigma): ARTEFACT FINGERPRINT for astrometric_excess_noise, ipd_gof_harmonic_amplitude,
  astro_scanangle_sig35, astro_scanangle_red_chi2 and phot_g_scanangle_sig24; NO TREND for scan_direction_strength_k1-k4;
  UNDECIDED for astro_scanangle_ampl35_over_error; spurious_class NOT TESTABLE (every star 0).**

In plain words: the angle test is too weak to decide. The star-property test is not. At a fixed physical separation, the
excess sits almost entirely in the fainter, redder, higher-RUWE, larger-parallax-error stars, at 7 to 10 sigma. No
gravity template predicts that (they predict trends between -0.013 and +0.006). Sky-position slices, where scan-law artefacts would
show, are flat.

## Test 1 details

| reading | alpha (angle at fixed AU) | beta (AU at fixed angle) | rule's word |
|---|---|---|---|
| **U + V (primary)** | -0.0844 +- 0.0332 (stat 0.0332, sys 0.0009), z -2.54 | +0.1471 +- 0.0390 (stat 0.0384, sys 0.0066), z +3.77 | UNDECIDED |
| U alone (info) | -0.117 +- 0.035 (z -3.31) | +0.162 +- 0.043 (z +3.77) | MIXED |
| V alone (info) | -0.008 +- 0.066 (z -0.13) | +0.084 +- 0.092 (z +0.91) | UNDECIDED, FLAT IN BOTH |

39 fitted cells (U 22, V 17, each >= 150 pairs); chi2 37.6 / 26 (a), 25.5 / 20 (b), errors inflated by sqrt(chi2/dof).
Second path (`asx1_check.py`, own code and bootstrap): alpha -0.0806 +- 0.0333, beta +0.1430 +- 0.0390: PASS.

What each hypothesis predicts here, as slopes with the data's weights (alpha / beta): Newton, form B and LCDM 0 / 0;
declared shape T +0.027 / +0.062 canonical, +0.032 / +0.070 alt; bare law H2 +0.047 / +0.095 canonical, +0.056 / +0.118
alt; fixed added velocity COMP +0.034 / +0.047. Every gravity template predicts a slightly **positive** alpha (through
mass-distance selection at fixed AU). Twins, mean z over 10 skies (alpha / beta): angle artefact TA -3.5 / +2.5; bare law
TU +1.7 / +2.7; declared shape TU' +0.9 / +2.0; flat offset TF +0.1 / +0.1; null TN +0.2 / +0.1; distance-only noise TD
-0.4 / +0.7.

**Post hoc information (not a word, seen after the result):** the rule's two-slope words cannot separate the two
patterns, because an artefact in mas/yr also grows with AU at fixed angle (its velocity is proportional to distance).
The sign of alpha does separate them: the data's alpha (-0.084 +- 0.033) lies 3.4 sigma below the declared shape's
prediction (canonical) and 3.9 sigma below the bare law's (canonical), and on the side of the angle-artefact twin (mean
z -3.5). This is one number read after the fact; it gets no word.

Cell table (Delta = r_b measured - Newton mean of 64 conditioned skies; sigma in brackets): `asx1_results.out`.

## Test 2 details (terciles stratified at fixed s; Delta pooled 0.3-30 kAU, U + V)

| variable | bottom third | middle | top third | trend (top - bottom) | z | gravity templates' trend | word |
|---|---|---|---|---|---|---|---|
| fainter star's G | +0.031 +- 0.006 | +0.056 +- 0.006 | +0.103 +- 0.006 | +0.072 +- 0.010 | +7.4 | +0.002 to +0.003 | ARTEFACT FINGERPRINT |
| redder star's bp_rp | +0.031 +- 0.006 | +0.052 +- 0.006 | +0.113 +- 0.006 | +0.082 +- 0.009 | +8.9 | +0.003 to +0.006 | ARTEFACT FINGERPRINT |
| RUWE_max | +0.031 +- 0.006 | +0.045 +- 0.006 | +0.125 +- 0.007 | +0.093 +- 0.009 | +10.0 | -0.007 to -0.013 | ARTEFACT FINGERPRINT |
| relative parallax error | +0.026 +- 0.006 | +0.059 +- 0.006 | +0.112 +- 0.007 | +0.086 +- 0.010 | +8.5 | -0.001 to 0.000 | ARTEFACT FINGERPRINT |
| ipd_frac_multi_peak (0 / 1 / 2) | +0.065 +- 0.004 | +0.055 +- 0.011 | +0.038 +- 0.018 | -0.027 +- 0.019 | -1.4 | | NO TREND |
| \|b\| | +0.060 +- 0.006 | +0.063 +- 0.006 | +0.068 +- 0.006 | +0.008 +- 0.009 | +0.9 | | NO TREND |
| \|ecliptic latitude\| | +0.069 +- 0.006 | +0.058 +- 0.006 | +0.064 +- 0.006 | -0.005 +- 0.009 | -0.6 | | NO TREND |
| distance | +0.046 +- 0.006 | +0.067 +- 0.006 | +0.074 +- 0.006 | +0.028 +- 0.009 | +3.0 | | UNDECIDED |

Fingerprint threshold 3.6 sigma (Bonferroni over 9 variables), sigma including the flat-e / x1.3-noise sys.

**Verified hard (post hoc, `asx1_t2_split.py`, information):** with terciles stratified at fixed separation AND fixed
distance tercile, per sample, the trends stay: U faint G +0.066 +- 0.013 (5.3 sigma), red +0.077 (6.2), parallax error
+0.066 (5.4), RUWE +0.085 (7.1); V +0.079 (6.3), +0.114 (9.9), +0.093 (7.7), +0.113 (8.8). In U the brightest third shows
+0.011 +- 0.009 and the bluest third +0.009 +- 0.009, both within about 1 sigma of Newton.

What a fingerprint here can and cannot mean (as said in the criteria): faint and red at fixed distance means low mass
(M dwarfs). The trend can come from the mass-luminosity relation for M dwarfs (a mass underestimate raises vtilde), from
unresolved companions (RUWE), or from proper-motion errors that are too small for faint stars. It is non-gravitational
in all three cases; this lane does not tell them apart. The flat sky-position slices argue against scan-law artefacts.

## Test 2b: scan-direction and spurious-signal slices (Amendment A1, POST HOC)

Owner's go relayed by the coordinating session: "swing it". `AMENDMENT_A1_TEST2B.md` fixed the 11 variables and a 3.82-sigma
fingerprint line before any value was fetched. Two logged-in TAP jobs ran one after the other through the DP9 hook (22:06 to
22:45 UTC, after the release chain's G7 fetch and every other lane's TAP fetch ended; departures D-ASX1-01 to -03). Each job
uploaded the 101,884 component ids of U and V and joined `gaiadr4.all_source_astrometry` or `gaiadr4.spurious_signal`. The
section-5 rule is unchanged: same cells, same 64 Newton and template skies, same weights. The 8 earlier variables reproduce
the table above to the last digit.

| variable (pair value = larger of the two stars) | pairs U / V | trend (top - bottom) | z | templates' trend (T / H2 can) | word at 3.82 (at 3.6) |
|---|---|---|---|---|---|
| scan_direction_strength_k1 | all | -0.002 +- 0.009 | -0.2 | +0.003 / +0.003 | NO TREND (NO TREND) |
| scan_direction_strength_k2 | all | 0.000 +- 0.009 | 0.0 | -0.001 / -0.002 | NO TREND (NO TREND) |
| scan_direction_strength_k3 | all | -0.003 +- 0.009 | -0.4 | +0.001 / +0.001 | NO TREND (NO TREND) |
| scan_direction_strength_k4 | all | -0.005 +- 0.009 | -0.5 | +0.002 / +0.004 | NO TREND (NO TREND) |
| astrometric_excess_noise | all | +0.097 +- 0.009 | +11.2 | -0.009 / -0.017 | ARTEFACT FINGERPRINT (same) |
| ipd_gof_harmonic_amplitude | all | +0.076 +- 0.010 | +7.8 | -0.007 / -0.011 | ARTEFACT FINGERPRINT (same) |
| spurious_class | all | (every star is 0) | | | NOT TESTABLE (one group) |
| astro_scanangle_sig35 | 13,585 / 17,034 | +0.089 +- 0.012 | +7.8 | 0.000 / +0.001 | ARTEFACT FINGERPRINT (same) |
| astro_scanangle_ampl35_over_error | 13,585 / 17,034 | +0.040 +- 0.012 | +3.3 | -0.002 / -0.004 | UNDECIDED (UNDECIDED) |
| phot_g_scanangle_sig24 | 19,723 / 22,977 | +0.048 +- 0.010 | +4.7 | -0.001 / 0.000 | ARTEFACT FINGERPRINT (same) |
| astro_scanangle_red_chi2 | 13,585 / 17,034 | +0.086 +- 0.012 | +7.1 | -0.003 / -0.005 | ARTEFACT FINGERPRINT (same) |

The 8 earlier words are unchanged at 3.82 sigma (`asx1_t2b.out`).

In plain words: the excess does not follow how strongly the scan law is directional (k1-k4 flat, like the sky-position
slices). It does follow every measure of a poor single-star astrometric fit: excess noise, the image-shape harmonic, the
significance of scan-angle-dependent residuals, and their reduced chi^2. Gravity templates predict none of these (trends
between -0.017 and +0.006).

**Verified hard (post hoc, `asx1_t2b_split.py`, information):** with terciles stratified at fixed separation and fixed
distance tercile, and separately at fixed separation and fixed faint-G tercile, per sample:

| variable | U fixed d | U fixed G | V fixed d | V fixed G |
|---|---|---|---|---|
| astrometric_excess_noise | +0.081 (6.7) | +0.081 (6.4) | +0.104 (9.1) | +0.105 (9.0) |
| ipd_gof_harmonic_amplitude | +0.056 (4.5) | +0.059 (4.4) | +0.119 (9.3) | +0.106 (8.1) |
| astro_scanangle_sig35 | +0.066 (4.1) | +0.066 (4.3) | +0.108 (6.5) | +0.135 (8.5) |
| phot_g_scanangle_sig24 | +0.013 (0.9) | +0.022 (1.5) | +0.088 (6.0) | +0.095 (6.5) |
| astro_scanangle_red_chi2 | +0.087 (5.2) | +0.084 (5.0) | +0.085 (5.4) | +0.103 (6.2) |

Four of five hold in both samples at both controls; the photometric scan-angle signal holds in V only. In U, the cleanest
third in excess noise sits at +0.015 to +0.018 +- 0.008 and in scan-angle reduced chi^2 at +0.003 to +0.004 +- 0.012, both
within about 2 sigma of Newton.

What this can and cannot mean: these columns flag stars whose motion is not fit well by a single-star model, as expected
from unresolved companions (a third body), blended images or perturbed centroids. Like RUWE, they point to an excess carried
by poorly fitted stars and not by the gravity law. They do not separate a hidden third body from a measurement artefact.
They are information only and move no registered word.

## Not done, and every caveat

- Test 2b ran later (section below). `asx1_fetch_query.adql` is superseded by `asx1_fetch.py` (DR4 table names).
- Angle and distance are one axis at fixed AU. ANGLE-DRIVEN would have meant "angle or distance".
- Sample V: DR4UX1's fallback D-UX1-01 applies (R_chance not computed outside 2-30 kAU; the R cut is not applied there).
  Cuts 12 and 15 are not applied in either sample; cut 13 uses the extract fallback.
- Statistical errors plus the declared sys only. The model is thermal-eccentricity Newton.
- Before V arrived, the same code ran on U alone as a development run. Its numbers equal the "U alone" row above. The
  criteria were already committed.
- A_TA (the planted artefact's size) was calibrated on one mock sky to +0.045 pooled: 0.163 mas/yr at 3 arcsec.

## Files

`FROZEN_CRITERIA.md` (5cdba49597); `asx1_precount.*` (counts before freezing); `asx1_run.py`, `asx1_results.out/.json`;
`asx1_check.py/.out` (second path); `asx1_t2_split.py/.out` (post hoc split); `asx1_fetch_query.adql` (superseded); test 2b: `AMENDMENT_A1_TEST2B.md`, `DEPARTURES.md`, `asx1_fetch.py`, `asx1_fetch_login.sh`, `asx1_t2b.py/.out/.json`, `asx1_t2b_split.py/.out`. Scratch (not
committed): the 64-sky arrays for U and V, the copy of sample V. Run time 47 s (one process, nice 15).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing. No registered label changes.
