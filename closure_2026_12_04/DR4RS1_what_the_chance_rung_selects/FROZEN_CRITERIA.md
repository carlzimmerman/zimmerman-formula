# DR4RS1 frozen criteria: what does DR4RC1's chance rung R < 0.0001 select on? (POST HOC)

Frozen 2026-12-04 (about 10:45 UTC), before any script of this lane was written and before any number of this lane was
formed. Only column names, array shapes and code were read (listed in section 0).
**POST HOC, not blind, information only, no weight for any registered label in either direction.** The registered DR4
wide-binary labels (UNDECIDED on both footings) and DR4CS1's registered word (UNDECIDED) are untouched. kappa = 1/2 and
5.41 FITTED. Canonical and alt footings are never pooled; no footing enters this lane (the statistic is r_b of Newtonian
vtilde against conditioned Newton + noise + perspective mock skies), so no number here depends on the footing; this is said
once. Rule 6 and P9 stay ADOPTED. Nothing is adopted. No sentence of this lane says data confirm, support, rule out or close
anything; the contamination reading and the boost reading are given at equal strength.

## The question

DR4RC1's table Q4: cutting the wide pool (2-30 kAU) to chance ratio R < 0.0001 takes V's wide pool from 15,360 to 9,228
pairs and V's rise from +0.049 +- 0.010 to +0.030 +- 0.012 (R0 from +0.038 to +0.021), and U's wide pool from 8,409 to
4,488 pairs and U's rise from +0.015 to +0.009. By R's own count the rung removes about 4 expected chance pairs in V (about 1
after calibration), so the change is not chance pairs. Among wide-pool pairs, is the difference between the removed 40 % and
the kept 60 % (a) only a separation trim (the rung removes the widest separations, where Delta is larger), or (b) carried by
a feature other than separation at matched separation, and if (b) which feature, in U and in V separately?

## 0. Disclosure: what was seen before freezing (this lane is NOT blind)

- DR4RC1 in full (FROZEN_CRITERIA.md, RESULT.md, rc1_run.py). Its numbers, all known before freezing:
  Q4 table (above; U + V R0 +0.022 -> +0.011 at R < 0.0001; levels U + V +0.064 -> +0.055).
  **Q2 (terciles of R inside each wide separation bin, W per tercile):** U +0.079 +- 0.015 / +0.042 +- 0.016 / +0.038 +- 0.014,
  trend top - bottom -0.040 +- 0.021; V +0.092 +- 0.011 / +0.126 +- 0.012 / +0.108 +- 0.013, trend +0.016 +- 0.017. Q2 is
  already a comparison of high-R and low-R pairs at bin-matched separation, and it shows no large high-R excess in V and an
  opposite-sign one in U. This lane's headline is therefore expected, before any run, to be small at matched separation.
  It is disclosed here and it is the main reason this lane is information only.
  Mean R per wide bin (rises with separation in both samples), sum R (U 4.41, V 4.88), kappa calibration, R vs the
  cleanliness score Q uncorrelated.
- DR4ZX1: per-sample R0 U +0.0016 +- 0.0110, V +0.0422 +- 0.0114; c_U 0.265, c_V 0.124; the definitions of the pools (close
  0.3-2 kAU = bins 0-4, wide 2-30 kAU = bins 5-11, inverse-variance weights per bin), level L, rise = W - C,
  R0 = rise - c L, and its code (rb_cells, boot_cells, newton_stack, pools).
- Context RESULT files named in the brief (DR4CT1, ASX1, DR4NF1, DR4ERR1, DR4PZ1): chance pairs, understated errors and the
  parallax zero point have been looked at and are not redone here.
- Code read: `prep_2026/gaia_dr4_prep/catalog_builder/build_catalog.py` (R's 7 features: log10 theta, 4/plx1, 4 sigma_dplx,
  4 log10 Sigma_18 [sources per deg^2 within 1 deg of the primary from `sigma18_hpx7.fits`], v_perp1/50 [primary's
  tangential speed], |dplx|/sigma_dplx, 2 erf(z) with z = (dmu - dmu_orb)/sigma_dmu, dmu_orb = 0.44428 plx1^1.5 theta^-0.5);
  `closure_2026_12_03/DR4CS1_shell_250_500pc/cs1_mocks.py` (how the H0 skies are drawn: per pair, at the pair's own true
  separation, distance, sky position, masses, magnitudes and full per-star 3x3 error covariance; perspective terms and the
  barycentre motion from a velocity model drawn at the pair's position, not its measured motion; each sky redrawn until the
  mock pair passes the builder's noise- and velocity-dependent cuts 3, 4, 5, 6, 9 and the vtilde-error cut. **The R < 0.01
  cut is not imposed on the mocks** and R is never computed for a mock pair.)
- Shapes and keys only: `asx1_skies_[UV].npz` (64 x N arrays H0_s, H0_v, ...), stage_F.npz of both extracts (a, b, th, R,
  Xc with the 7 features of every pre-cut candidate: U 307,244 rows, V 1,092,577), stage_A.npz keys, the shell's
  `sf1s_stage_f.json` record. No per-pair feature, R, velocity, r_b or Delta of this lane had been formed.
- A consequence read from the code, stated before any number: **R's seventh feature, 2 erf(z), is a function of the pair's
  measured proper-motion difference, i.e. of the measured velocity the statistic is built from.** A cut on R can therefore
  select on the outcome (pairs near the escape bound carry high R), and the mocks, which are selected by the real pair's
  label, would not follow. This lane tests that channel explicitly (section 4) and treats it as one of the features.

## 1. Inputs (no network; read-only outside this folder)

Exactly DR4RC1's loading: sample U `real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv` (R_chance
column); sample V `_external_data/dr4zx1_inputs/asx1_sample_V_copy.csv` with rows R_new = 1 taken from DR4UX2's
`work/ux2_sample_V.csv` by the two source ids (missing -> NaN); vtilde, masses and star columns through ASX1's `load_sample`;
the 64 H0 skies per sample from `asx1_skies_[UV].npz`; the per-bin model medians as DR4RC1. Per-star columns (ra, dec, pm,
errors, parallax, G) from each sample's extract stage_A.npz (U `real_research/data/widebinaries/dr4_extract/`, V the shell's
`.../dr4cs1_shell/side/.../dr4_extract/`); Sigma_18 from that extract's `sigma18_hpx7.fits` with the builder's formula
(healpy, nside 128, nest, 1 deg disc around the primary = source_id1). Stage F (Xc, R) of each sample's own build
(U `dr4_extract/stage_F.npz`, V `dr4cs1_shell/stage_F/stage_F.npz`) for the feature check and the emulator. Large
intermediates go to `_external_data/dr4rs1_work/`.

Wide pool: pairs of DR4RC1's lab0 with 2 <= s < 30 kAU (real s). **Rung:** kept = R < 1e-4; removed = R >= 1e-4 or R NaN
(as DR4RC1's Q4 treats NaN). r_b uses vtilde < VTCAP, as DR4ZX1.

## 2. Gates before any lane number is read

- **G0 (reproduction):** my wide-pool kept counts equal DR4RC1 Q4's (U 4,488, V 9,228) and the kept-set rise computed with
  DR4ZX1's machinery equals Q4's (U +0.009, V +0.030 at R < 0.0001) within 0.0006. Fail -> stop, departure, no word.
- **FX (features):** my recomputed 7 features for sample pairs agree with stage F's Xc (rows found by the pair's two source
  ids) to 1e-5 in each column for >= 99 % of found rows, per sample. Fail -> stage F's Xc used where found, departure.
- **CV (velocity conversion):** dmu from stage_A proper motions against dmu implied by the catalogue's vtilde,
  vt sqrt(G M_tot / s) / (4.74047 d / 1000): median |ratio - 1| < 0.02 per sample. Needed for section 4. Fail -> section 4
  descriptive only.
- **EG (emulator):** R is emulated as a k-nearest-neighbour (k = 10, inverse-distance weights, Euclidean in the 7 scaled
  features exactly as R's KDE uses them) mean of log10 max(R, 1e-12) over that sample's stage F candidates. Checked
  leave-self-out on the sample's wide-pool pairs: rung decision (R < 1e-4) agreement >= 85 % and Spearman(log R) >= 0.80, per
  sample. Fail -> section 4 descriptive only and the velocity branch of the word is unavailable for that sample.

## 3. Machinery (fixed)

- **Sub-bins:** each of the 7 wide bins (2-3, 3-5, 5-7, 7-10, 10-15, 15-20, 20-30 kAU) is halved at its geometric midpoint:
  14 sub-bins. A real pair's labels come from its real s; a mock pair's cell uses the mock s (DR4ZX1's convention).
  r_b(cell) = median(vtilde < VTCAP in cell) / modmed(parent bin) - 1, the mocks' r_b the same with the same pair labels.
- **Delta(cell, group)** = r_b(data) - mean over the 64 skies of r_b(mock); sigma^2 = bootstrap^2 (200 resamples, as DR4ZX1)
  + SD_skies^2 / 64. A cell enters a two-group difference only if each group has >= 5 pairs in it in the data.
- **Separation-matched difference of two groups A - B:** d_c = Delta(c, A) - Delta(c, B) per cell, combined over cells with
  common weights w_c = 1 / (sigma_A,c^2 + sigma_B,c^2), so both groups are compared at one separation distribution;
  error 1 / sqrt(sum w_c). Same weights for data and mocks by construction (the mocks enter through Delta).
- **Raw (unmatched) difference, information:** W(A) - W(B), each group's own DR4ZX1 inverse-variance wide pool on the 7 bins.
- **Headline D:** A = removed, B = kept, cells = 14 sub-bins.
- **Second path (`rs1_check.py`, separate code, no DR4ZX1 cell functions):** inverse-probability weights in 28 fine
  sub-bins (each wide bin quartered in log s): w_i = N_pool,k / N_group,k for the pair's fine sub-bin k, so each group's
  weighted separation distribution equals the whole wide pool's; vtilde divided by its bin's modmed; one weighted median per
  group over the whole wide pool, the same per-pair weights on each mock sky (mock pairs by their mock s); D2 =
  [wmed(data A) - mean_i wmed(mock_i A)] - [same for B]; error from 200 weighted bootstraps of the data plus SD_skies / 8.
  **Agreement:** |D - D2| <= 1.0 sigma(D), and the same sign whenever either is >= 2 sigma. Fail -> NO WORD for that sample.
- **Features** (each split at matched separation, i.e. at its median inside each of the 14 sub-bins; ties broken by pair
  order). Representation in the mocks (section 5) in brackets.
  1 theta (angular separation) [FULL]; 2 distance d [FULL]; 3 |b| [FULL]; 4 Sigma_18, local source density (R's crowding
  term) [FULL: the mocks have no crowding, but a Newtonian pair's velocity depends on crowding only through the per-star
  errors, which the mocks carry]; 5 v_perp1, primary's tangential speed [PARTIAL: perspective terms use a model barycentre
  velocity drawn at the position, not the pair's own]; 6 G of the fainter star [FULL]; 7 sigma_dplx, combined parallax error
  [FULL]; 8 |dplx| / sigma_dplx [PARTIAL: the real pair's parallax difference is its own noise and depth draw; the mock draws
  its own]; 9 the velocity term 2 erf(z) [NOT represented: it is the measured velocity; split rows are descriptive only; it
  enters the word only through section 4].
  At matched separation theta and d are near mirror images (theta = s / d); both are kept and both are counted.
- **Feature table, per sample:** Delta(high) - Delta(low) (matched difference, cells = 14 sub-bins), z = value / sigma.
  Second look (information only, no threshold): Delta(top third) - Delta(bottom third).
- **Mediation, per feature k:** D|k = the headline removed - kept difference with cells = 14 sub-bins x terciles of feature k
  inside each sub-bin (42 cells). Control D|rand = mean over 5 draws of random terciles inside each sub-bin (seeded).
  Reduction ratio rho_k = D|k / D|rand.
- **Look-elsewhere:** 9 features per sample. A feature row is significant if |z| >= 2.77 (two-sided p = 0.05 / 9).
  Samples are never pooled in a word.

## 4. The velocity channel (R's own velocity term)

For every mock pair on every sky: mock dmu = vt_mock sqrt(G M_tot / s_mock) / (4.74047 d / 1000) (catalogue M_tot and d:
an approximation, the mock's own distance noise is not stored), mock z with the real pair's dmu_orb (real plx1, real theta)
and sigma_dmu, feature 7 replaced by 2 erf(z_mock), features 1-6 kept, R_mock by the emulator. Then:
- D_emu: the headline with the rung defined by the emulated data R (leave-self-out) and the mocks selected by the real pair's
  label (naive, as the headline);
- **D_va (velocity-aware):** the data kept / removed by its emulated R, each mock sky's pairs kept / removed by that sky's
  own R_mock (the same selection function applied to each sky's own observables). Delta per cell uses per-sky labels.
- Information: D_va1 = data by its real R, mocks by R_mock.
- **Rung attribution (descriptive, no Delta):** for each feature 1-9 (log theta, 4/plx1, 4 sigma_dplx, 4 log10 Sigma_18,
  v_perp1/50, |dplx|/sigma_dplx, 2 erf(z)), the fraction of removed pairs that the emulator would keep if that feature alone
  were set to the kept pairs' median of that feature in the pair's sub-bin.

## 5. Descriptive section (no Delta)

Quantiles (10, 25, 50, 75, 90 %) of s, theta, d, |b|, Sigma_18, v_perp1, G_faint, sigma_dplx, |dplx|/sigma_dplx, 2 erf(z) and
log10 R for removed and kept wide pairs, per sample; the matched standardized difference of each feature (mean over
sub-bins of (mean_removed - mean_kept) / SD_pool, weighted by the pool count); the within-sub-bin Spearman matrix of the 9
features (pool-count weighted mean). Mock check: per feature, the mocks' own r_b(high) - r_b(low) (mean over 64 skies, same
weights) with SD / 8 — whether the Newtonian reference already moves with the feature.

## 6. Twins (pass lines fixed now; ten each, seeds fixed in the code)

- **TN, null (real data):** a random "removed" set with exactly the rung's removed count in each sub-bin. Pass: |z| < 2 for
  the matched difference in >= 9 of 10 draws, per sample.
- **TP, planted (mock sky i = 0..9 as data, the other 63 as reference):** vtilde x 1.12 for the pairs in the high half of
  Sigma_18 (feature 4, split as in the table). Pass in a draw: feature 4 has the largest |z| of features 1-8 and |z| >= 2.77,
  and no feature whose within-sub-bin |Spearman| with Sigma_18 is below 0.30 reaches |z| >= 2.77. Twin pass: >= 8 of 10, per
  sample.
- **TS, separation leak (mock sky i as data):** vtilde x (1 + 0.15 log10(s / 2 kAU) / log10 15) for every wide pair (a pure
  separation-dependent boost, +0.15 at 30 kAU, no feature dependence), the real rung labels. Pass in a draw: headline
  |z| < 2 and no feature 1-8 at |z| >= 2.77 (the sky reads (a)). Twin pass: >= 8 of 10, per sample. The raw difference is
  printed (it should be positive).
- **TV, velocity channel (mock sky i as data, no change):** the rung = that sky's own emulated R_mock < 1e-4; the reference
  skies selected per section 4. Pass in a draw: |z(D_va)| < 2. Twin pass: >= 8 of 10, per sample. The naive D on the same
  sky (reference skies selected by sky i's labels) is printed: the size of the velocity channel in pure Newton. Only run if
  EG passes; if not, TV is reported as not run and the velocity branch is unavailable (not a failure of the other twins).

If TN, TP or TS fails for a sample, that sample's word is NO WORD (twin failed) and every table is still reported; TV
failing removes the velocity branch only.

## 7. Words (per sample, U and V separately; never pooled)

1. **NO WORD** if G0 fails, the second path disagrees (section 3), or TN, TP or TS fails.
2. Else, with z_D = D / sigma(D): if |z_D| < 2 -> **THE RUNG IS A SEPARATION TRIM** (at this power; the raw difference
   is printed beside it, and if the raw difference is itself below 2 sigma the word carries "(raw difference also below
   2 sigma)").
3. Else (|z_D| >= 2):
   a. if EG and TV pass, |z(D_va)| < 2 and |D_va| <= 0.5 |D_emu| ->
      **A FEATURE OTHER THAN SEPARATION CARRIES IT: R'S OWN VELOCITY TERM (the rung selects on the measured velocity)**;
   b. else if some feature k of 1-8 has |z_k| >= 2.77 and |rho_k| <= 0.5 (matching on k removes at least half of D) ->
      **A FEATURE OTHER THAN SEPARATION CARRIES IT: <k>** (the smallest |rho_k| among those; the others listed);
   c. else -> **NO FEATURE STANDS OUT** (the matched difference stands; no single feature carries it).

## 8. Order and output

This file is committed alone. Then `rs1_run.py` (and `rs1_check.py`), one run, `rs1_results.json` / `.out`, `RESULT.md`
(the word per sample first, tables, two readings at equal strength, all caveats). Departures only in an append-only
`DEPARTURES.md`, each written when it happens and before the number it affects. Run as
`caffeinate -i nice -n 17 python3 -I -B rs1_run.py`; one process at a time; no network.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
