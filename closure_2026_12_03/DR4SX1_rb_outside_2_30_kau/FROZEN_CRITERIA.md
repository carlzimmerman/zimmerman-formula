# DR4SX1 frozen criteria: the binned excess r_b outside the registered 2-30 kAU window (POST HOC)

Frozen 2026-12-03, before any velocity, proper-motion difference, vtilde, r_b or gamma was computed for a pair outside
2-30 kAU. **POST HOC, information only, no weight for any registered label in either direction.** The registered DR4
wide-binary labels (UNDECIDED on both footings) are untouched. kappa = 1/2 FITTED. Canonical and alt footings are never
pooled. Nothing is adopted. No sentence of this lane says data confirm, support or rule out a theory.

Owner's question (2026-12-03 about 02:05 UTC, verbatim): "anything we can work with the data we have already fetched?"

The lane's question: does the excess over Newton switch on with separation, or is it already there in close pairs
(0.3-2 kAU, where no law of gravity in play here predicts an excess), and how does it grow from 30 to 100 kAU (where an
acceleration law and a fixed added velocity predict different growth)?

## 0. What was looked at before freezing (and nothing else)

- `sx1_precount.py` / `.out` / `.json`: counts per separation bin after the non-velocity cuts (no proper motion, radial
  velocity or velocity of any kind read; d < 250 pc applied first and asserted). After cuts 1-5, RUWE, ipd, mass, A_V and
  R_chance < 0.01: 0.3-2 kAU 15,282 pairs (3,323 / 3,608 / 2,685 / 3,544 / 2,122 in the five close bins); 2-30 kAU 8,633;
  30-40 / 40-50 / 50-70 / 70-100 kAU 117 / 52 / 42 / 13. Median angular separation 2.8 arcsec at 0.3-0.5 kAU (5th
  percentile 1.7 arcsec), 3.8 at 0.5-0.75, 5.2 at 0.75-1. RUWE >= 1.4 on either star removes 44 % at 0.3-0.5 kAU and
  23-26 % beyond 1 kAU; ipd_frac_multi_peak > 2 removes 26 % at 0.3-0.5 kAU, 15 % at 0.5-0.75, under 3 % beyond 1.5 kAU.
  G5 NSS-superset coverage (both components): 0 below 1.5 kAU, 100 % at 1.5-30 kAU, 58 % at 30-40, 0 above 40.
  Stage-G correlation coverage: 100 % at 2-30 kAU, 0 elsewhere.
- `sx1_model.py` / `.out` / `.json`: DP8's model population extended to 0.3-100 kAU (K0 below) and the thermal / flat
  model medians per bin (model only). The registered catalogue (2-30 kAU, published velocities) was read for K0 only.
- The RESULT / criteria / code of DP8, DR4NZ1, DR4HC1, DR4BT1, ARA5, DR4CS1 (harness, mocks, departures D-CS1-03 and
  D-CS1-25), RPC1, DR4SF1 and the DR4CS1 leak audit.

## 1. Sample U (uniform cuts at every separation)

Inputs: the builder's own stage F (`real_research/data/widebinaries/dr4_extract/stage_F.npz`, 307,244 candidates with
s < 200 kAU, R for every one), the 250 pc extract's stage A, the SFD A_V file.

**Distance first.** d = (1000/p1 + 1000/p2)/2 is computed for every candidate and only candidates with d < 250 pc are kept,
asserted in code, before any other quantity is formed. The 250-286 pc candidates belong to the sealed DR4CS1 shell: no
velocity, proper-motion difference, vtilde, r_b or gamma is formed for any of them, and no figure or table includes them.

**Cuts.** The frozen `build_catalog.frozen_cuts` is imported, never edited, and wrapped: its source text is executed with
exactly one line changed (`"2<s<30 kAU": (sep_au > 2000) & (sep_au < 30000)` becomes `0.3 < s < 100 kAU`, i.e.
`(sep_au > 300) & (sep_au < 100000)`), asserted to occur once. Stage G's order is the builder's (pre-cuts, cut 13 on the
pairs that pass them, then the final call).

| # | cut | in sample U |
|---|---|---|
| 1-5 | \|b\| > 15, G < 17 both, d < 250, parallax S/N >= 40 both, parallax consistency | APPLIED (frozen formulas) |
| 6 | separation | 0.3 < s < 100 kAU (the one changed line) |
| 7, 8 | RUWE < 1.4 both, ipd_frac_multi_peak <= 2 both | APPLIED (a NULL RUWE fails, as in the registered primary) |
| 9 | total mass 0.464-4.31 Msun | APPLIED |
| 10 | RV screen | APPLIED (the extract's RVs) |
| 11 (cut 12) | NSS screen (multiple-star tables) | **NOT APPLIED** anywhere in U (`non_single_star` = 0). The tables were fetched only for the G5 superset (45,944 ids), which covers 1.5-30 kAU fully, 30-40 kAU in part and nothing else. Information variant in section 6. |
| 12 (cut 13) | triple search | the registered extract-based fallback (the frozen builder's `third_star_flags`, which the registered chain uses where a cone is missing) for EVERY pair, 2-30 kAU included (the registered primary used archive cones there). One strictness addition: a neighbour whose mean distance with the primary is >= 250 pc is dropped before its proper-motion difference is formed (shell rule); this can matter only for primaries within about 2 % of 250 pc. |
| 13 | R_chance < 0.01 | APPLIED (builder's stage F) |
| 14 | A_V < 0.5 | APPLIED (SFD file covers every star) |
| 15 | vtilde-error cut (Banik eq. 10) | **NOT APPLIED** anywhere in U: the parallax-pm correlations (stage G) were fetched only for the 2-30 kAU components (26,262 stars). The frozen builder skips the cut when its input is absent, as it does on DR3. |
| - | VTCAP 6 | in the estimator, both sides (DP8) |

So U carries the same cuts at every separation. Its 2-30 kAU part differs from the registered catalogue (7,416 pairs) by
cut 12, cut 15 and the cut-13 source; the registered seven bins (DP8, 12-02) are quoted beside as the reference and the
overlap of U's 2-30 kAU part with the registered pairs is counted.

## 2. Statistic

Bins (kAU): close 0.3-0.5-0.75-1-1.5-2; registered 2-3-5-7-10-15-20-30; far (word bins) 30-40-50-100. Information
split of the last bin: 50-70-100.

r_b exactly as DP8 defines it (`dp8_sepbins.sepbins_data`, imported, never edited): median(catalogue vtilde) /
median(model vtilde) - 1 per bin, vtilde < 6 on each side, bootstrap over catalogue pairs (100, default_rng(5)), error =
SD (ddof 1) of the bootstrap medians / model median. Catalogue vtilde from the frozen pipeline's `ingest_csv`, s from
`sep_kAU`. The model population is DP8's (`make_population`, thermal, DR4 errors) **extended through its own smin_kAU /
smax_kAU arguments to 0.3-100 kAU**: four chunks of 1,250,000 draws, seeds `default_rng([20261216, k])`, k = 0..3
(2,683,923 pairs after selection). The same extended population is the denominator in every bin, the registered seven
included, so all bins of U are like for like.

**K0 (done before freezing, `sx1_model.out`):** on the registered catalogue the extended population moves DP8's seven r_b
by -0.0005, -0.0040, -0.0014, -0.0007, +0.0083, +0.0001, -0.0033 (at most 0.26 sigma_b; the size of the two populations'
own median noise, about 0.003-0.006 per bin). PASS.

Excess over Newton per bin: Delta_b = r_b(meas) - r_b(N), r_b(N) = the mean over R = 64 Newton + noise + perspective
mock skies (section 3); sigma_b^2 = sigma_boot^2 + SD_N^2 / 64. Pools: **close** (the five close bins), **mid** (the
seven registered bins, sample U), **far** (the three word bins): inverse-variance weighted means of Delta_b, error
1/sqrt(sum w). Every r_b statistic is footing-free (vtilde and s carry no a0); only the templates T and H2 depend on the
footing.

## 3. Mocks (per pair, conditioned on the cuts that act on noise or velocity)

R = 64 mock skies per hypothesis, seeds `20261205000 + k`, on U's own pairs (separation, distance, masses, position
angle, l, b from the catalogue; no velocity of the pair enters except the systemic terms below).

- Orbits: DR4NZ1's orbit pool (`nz1_run.orbit_pool(4,000,000, default_rng(nz1_run.SEED0 - 1))`, thermal), drawn
  conditional on each pair's s with DR4NZ1's sampler extended to a in [0.15, 200] kAU (the extended population's own
  range; weight u^0.6 on u in [s/200, s/0.15]). K2 below checks that the extension at [1, 60] kAU equals DR4NZ1's sampler.
- Noise: each star's 3x3 covariance (stage A errors and pmra_pmdec_corr; parallax-pm correlations from the stage-G cache
  where present, 0 elsewhere, counted).
- Perspective (DR4NZ1 D3 maths): the systemic proper motion = star 1's measured proper motion; v_r = the mean of the
  available RVs, otherwise drawn each sky from DR4CS1's velocity model (D-CS1-03).
- Observables as the builder computes them (distance from the two noisy parallaxes, s = 1000/p1 x theta, masses from G
  and the noisy distance, v_perp, vtilde).
- **Conditioning** (DR4CS1 D-CS1-25's lesson): each pair's orbit, noise, v_r draw and template draw are redrawn (at most
  25 rounds; the unresolved are counted) until the mock passes every applied cut that acts on noise or velocity: cut 3
  (d < 250), cut 4, cut 5, cut 6 (0.3-100 kAU), cut 9, and the two stage-C pair-search conditions (parallax consistency
  within 6 sigma below 4 arcsec, 3 sigma above; dmu < dmu_orb(5 Msun) + 2 sigma_dmu with the brighter star's parallax).
  The vtilde-error cut is not applied to the data, so not to the mocks. Not modelled: R_chance's relative-motion feature
  (acts only near the 5 Msun bound, like stage C), the RV screen, and companions in H0.

Hypotheses (velocity factor on each mock orbit's true relative velocity, or an added velocity):
- **H0**: Newton + noise + perspective (the r_b(N) of section 2).
- **T_f**: the pipeline's declared shape `gamma_of_y(g_true/a0_f, T_f, y_extN(a0_f))` at the orbit's true 3-D separation,
  T = 1.1375 canonical / 1.1575 alt (the 250 pc gamma-hats; canonical is the 1.137 declared-shape benchmark).
- **H2_f**: the bare law (Arm A), sqrt of ARA5's mu-averaged force boost B_M1 at the true 3-D separation (ARA5's code
  above its K0 block, executed unchanged through DR4CS1's `cs1_mocks.a5()`).
- **COMP**: a fixed added velocity, companion-like: DR4HC1's best H8 setting, an isotropic Gaussian added relative velocity
  of 0.10 km/s per axis on a random half of the pairs (frozen from DR4HC1, not tuned here).
- Information only: H0_f1.3 (proper-motion errors x 1.3), H0_flat (flat eccentricities: the same pool maths with e
  uniform), H0_noP (no perspective).

Checks (any failure of K1-K5 stops the lane before words):
- K0: section 2 (PASS before freezing).
- K1: this lane's mock function equals DR4NZ1's `mock_observables` bit for bit (variants f1.0 and PERSP) on the registered
  catalogue with DR4NZ1's realisation-0 draws.
- K2: the extended orbit sampler at [1, 60] kAU equals `nz1_run.draw_orbits` bit for bit; K3: the pool function with
  thermal e equals `nz1_run.orbit_pool` bit for bit (n = 200,000).
- K4: the wrapped `frozen_cuts` with the separation line restored to 2-30 kAU and cut 12 patched as the registered chain
  patches it (DP6's A17 source patch) reproduces the registered G8 cut flow from "d<250" through "NSS screen" exactly
  (104,007 / 94,624 / 82,920 / 13,141 / 9,963 / 9,822 / 9,816 / 9,543 / 8,951).
- K5: the mock r_b computed from the precomputed model medians equals `sepbins_data`'s ratio exactly.

## 4. Words (fixed now)

**Close word (footing-free; pooled 0.3-2 kAU excess Delta_close against Newton + noise):**
- **EXCESS ALREADY PRESENT BELOW 2 kAU**: Delta_close >= 3 sigma_close above 0. Qualifier: "AT THE 2-30 kAU LEVEL" if
  |Delta_mid - Delta_close| < 2 sigma_diff; "BELOW THE 2-30 kAU LEVEL" if Delta_mid - Delta_close >= 3 sigma_diff; "ABOVE
  THE 2-30 kAU LEVEL" if Delta_close - Delta_mid >= 3 sigma_diff; none otherwise (sigma_diff = sqrt(sigma_close^2 +
  sigma_mid^2)).
- **NO EXCESS BELOW 2 kAU**: |Delta_close| < 2 sigma_close AND Delta_mid - Delta_close >= 3 sigma_diff.
- **UNDECIDED**: otherwise.

**Far word (one per footing; how the excess grows from 30 to 100 kAU):** for each template k (ACC = T_f; FIXV = COMP; the
bare law H2_f and the shapes below as information) its shape S_k(b) = mean r_b(k) - mean r_b(H0) per bin. One amplitude
A_k is fitted on U's seven 2-30 kAU bins (A_k = sum w Delta S_k / sum w S_k^2, w = 1/sigma_b^2, sigma_A = 1/sqrt(sum w
S_k^2)). Then chi2_k = sum over the three far bins of (Delta_b - A_k S_k(b))^2 / (sigma_b^2 + sigma_A^2 S_k(b)^2), 3 dof:
- **GROWTH FOLLOWS THE ACCELERATION LAW**: p(ACC) >= 0.05 and chi2_FIXV - chi2_ACC >= 9.
- **GROWTH FOLLOWS THE FIXED ADDED VELOCITY**: p(FIXV) >= 0.05 and chi2_ACC - chi2_FIXV >= 9.
- **NEITHER TEMPLATE**: p(ACC) < 0.003 and p(FIXV) < 0.003.
- **UNDECIDED**: otherwise.
Information beside it: the unscaled chi2 of every template (as frozen, no amplitude), the bare law's scaled and unscaled
chi2, the zero excess (Delta = 0) and the flat excess (Delta = Delta_mid) chi2.

## 5. Twins (must bite; one mock sky each, seeds 20261205900 + j, outside the 64; run through the same measurement code
(bootstrap seed 5) and the same 64-sky predictions)

- **TW1 planted law**: the declared shape at gamma_inf = 1.137, canonical a0. Passes if |Delta_close| < 2 sigma and the
  close word is not EXCESS ALREADY PRESENT, Delta_mid >= 2 sigma above 0 and within 2 sigma of the T(1.137) prediction, and
  the canonical far word is not GROWTH FOLLOWS THE FIXED ADDED VELOCITY.
- **TW2 planted fixed velocity**: an isotropic Gaussian added relative velocity of 0.30 km/s per axis on every pair. Passes
  if the close word reads EXCESS ALREADY PRESENT BELOW 2 kAU and neither far word reads GROWTH FOLLOWS THE ACCELERATION LAW.
- **TW3 shuffled velocities (null)**: a Newton + noise + perspective sky whose orbit draws are permuted among the pairs of
  each bin before noise and perspective are added (conditioning then as in section 3). Passes if |Delta| < 2 sigma in the
  close, mid and far pools.
- TW2b (information): the COMP template planted; its far word is printed.
A failed close condition makes the close word "NO WORD (twin TWn failed)", with the rule's reading beside it; a failed far
condition does the same to the far word(s) concerned.

## 6. Information rows (no words)

- RUWE thirds with DR4BT1's edges on RUWE_max (cleanest <= 1.0127, top > 1.0386): Delta per bin and per pool, data and
  predictions.
- Angular separation >= 4 arcsec only (blending check for the close bins).
- Cut 12 applied where the G5 superset covers both stars (1.5-30 kAU), through the registered A17 reading
  (`cut12_nss_union.run_a17`, reading `A17_primary`): r_b with and without.
- RPC1 (3,327 DR4 resolved pairs, 50-400 AU, 25-100 pc, joint solutions): velocity scale 1.070 +- 0.013 thermal, 1.058 +-
  0.019 with the thermal share fitted, 0.955 +- 0.012 flat. Compared with the pooled close r_b (thermal, = scale - 1); the
  overlap of the two pair sets is counted by source ids.
- Eccentricity: H0_flat gives the Newtonian r_b if the true eccentricities were flat (model medians differ by about 12 %,
  the same as RPC1's bracket); the close bins' shape ratio q75/q25 of vtilde against the thermal and flat models.
- Expected chance pairs per bin (sum of R) and the counts after every cut.
- The registered seven bins (DP8, 12-02) beside U's.

## 7. What each outcome means (said now) and what this cannot do

- r_b is measured against a thermal-eccentricity Newtonian model. The eccentricity distribution of real wide binaries is
  a separation-dependent unknown at the 0.1 level in r_b (flat vs thermal moves the model median by about 12 % in every
  bin). A close-pair excess against thermal Newton can come from flatter eccentricities, unresolved inner companions,
  blending at 1-4 arcsec, or a velocity-scale or mass-scale error; it says nothing about a law. A switch-on between the
  close pool and the 2-30 kAU pool can also come from eccentricities that change with separation or from companions whose
  effect grows like sqrt(s) in vtilde. The words are statistical only.
- The far bins hold about 220 pairs; the far word may well be UNDECIDED.
- Not applied: cut 12, cut 15, the registered cone form of cut 13 (section 1). Mocks do not model R_chance's velocity
  feature, the RV screen or real companion populations.

## 8. Small fetches that would close the missing cuts (listed, not run; no network in this lane)

- Cut 12 for the components outside the G5 superset (0.3-1.5 kAU and 30-100 kAU, about 26,000-27,000 ids): the registered
  in-list query on the 16 counted tables and the all_source_flags non_single_star join; returns only member rows, a few MB.
- Cut 15: parallax_pmra_corr and parallax_pmdec_corr for the same stars from gaia_source, about 27,000 rows x 3 columns,
  under 1 MB (the 2-30 kAU cache for 26,262 stars is 631 KB).
- Cut 13 in its registered cone form: the all-source neighbour cones (30 kAU at each pair's distance) for about 15,000
  more candidate pairs; scaled from the registered 8,769 (1.1 GB by the bulk route), about 1-2 GB.

## 9. Files

Code `sx1_build.py` (sample U, K4), `sx1_run.py` (measurement, mocks, checks, twins, words); outputs `sx1_build.*`,
`sx1_results.json/.out`; RESULT.md. Scratch (git-ignored): `real_research/data/widebinaries/dr4_extract_bulk/sx1/`. At most
two processes, nice 15. Commits local, explicit paths only.
