# DR4UX2 frozen criteria: the far pool (30-100 kAU) of the 250-500 pc shell with its chance-alignment cut, beside the 250 pc sample (POST HOC)

Frozen 2026-12-03 (about 18:40 UTC), before any script of this lane was written and before any number of this lane was
computed. **POST HOC, information only, no weight for any registered label in either direction.** The registered DR4
wide-binary labels (UNDECIDED on both footings) and DR4CS1's registered word (UNDECIDED) are untouched. kappa = 1/2 and
5.41 FITTED. Canonical (a0 = 9.36e-11) and alt (a0 = 1.13e-10) footings are never pooled. Rule 6 stays ADOPTED. Nothing
is adopted. No sentence of this lane says data confirm, support, rule out or close anything. Statistical errors only unless
a systematic is stated beside a number.

The question: beyond 30 kAU the explanations of the excess r_b differ most (templates on the 250 pc sample U, excess over
Newton in the far pool: declared shape at the registered gamma-hat +0.13 / +0.14, bare law +0.15 / +0.19, companion recipe
+0.21, Newton 0). DR4UX1 left the shell's far pool without its chance-alignment cut (D-UX1-01). This lane finishes that cut,
measures the far bins for the shell (V), for U and for both, and repairs DR4SX1's far rule so that its twins bite.

## 0. Disclosure: what was seen before freezing

- DR4UX1 in full (RESULT.md, FROZEN_CRITERIA.md, DEPARTURES.md, ux1_build.py, ux1_run.py, ux1_build.out, the head of
  ux1_results.out): **V's uncut far pool +0.138 +- 0.023** (1,114 pairs; per bin +0.115 / +0.117 / +0.210 at 30-40 / 40-50 /
  50-100 kAU; counts 412 / 224 / 478), its close / mid pools (+0.0606 / +0.1071), rise, template fits and twins.
- DR4SX1 in full (RESULT.md, FROZEN_CRITERIA.md section 5, sx1_run.py): **U's far pool -0.018 +- 0.058** (216 pairs; per bin
  -0.016 / +0.188 / -0.182 / -0.281 at 30-40 / 40-50 / 50-70 / 70-100 kAU), its Newton far means (+0.109 / +0.210 / +0.272,
  without perspective +0.017 / +0.028 / +0.026), the template columns, the far chi2 values, and the failed twin TW2 (0.30 km/s
  per axis on every pair read GROWTH FOLLOWS THE ACCELERATION LAW: the 5 Msun pair-search bound and the vtilde cap flatten its
  far bins at +1.26 / +1.36 / +1.23).
- DR4SR1's sr1_skies.py (templates TP6, G018t, BASE_SCALE 1.038). The builder's R_chance features (`features`: the seventh
  feature is 2 erf((dmu - dmu_orb(5 Msun)) / sigma_dmu), so R depends on the relative motion near the 5 Msun bound).
- The file listing and timestamps of DR4UX1's scratch (`ux1_Ns_chunks.npz`, written 15:52 UTC); not its contents.
- **Not seen:** any R_chance value of V outside 2-30 kAU, any count or velocity statistic of V with the R cut outside
  2-30 kAU, any r_b of V on the 50-70 / 70-100 split.

## 1. The chance-alignment cut for V outside 2-30 kAU

- Route: DR4UX1's `ux1_build.py` imported and never edited (its `main` path without `--fallback`: `rchance_rows` and
  `kr_and_R`, which use the shell's stage-F maths: the same Xc, the same leave-10 %-out folds `default_rng(B.SEED)`, the
  builder's `kde_density`, the 30 shift realisations of the shell's stage E and the per-star Sigma_18 checkpoint). The rows are
  exactly DR4UX1's: the 31,232 in-window candidates passing the non-velocity pre-cuts at 0.3-2 or 30-100 kAU without an R in
  stage F, plus the 200 KR pairs (seed 20261203). The module global `HERE` is pointed at this lane's git-ignored `work/`
  folder before any call, so nothing is written into DR4UX1's folder; outputs and checkpoints go to `work/` only.
- **Reuse of DR4UX1's 14 realisations:** copied into `work/` only if (a) the file loads, (b) its `rows` array equals this
  run's rows exactly, (c) keys r00-r13 are present with finite values of the right length, and (d) this lane recomputes
  realisations r00 and r13 and they agree with the stored arrays to a relative 1e-10 (max over rows). The sha256 of the copied
  file is printed. If any of (a)-(d) fails, all 30 are recomputed (a departure records it).
- **KR** (DR4UX1's check, unchanged): the route recomputes R for 200 already-needed pairs and must match stage F's R to a
  relative 1e-6, else stop (departure).
- **The cut:** R_chance < 0.01, applied by DR4UX1's wrapped `frozen_cuts` exactly as the registered samples apply it (the
  builder's cut "R_chance<0.01", in its place in the cut order), at every separation 0.3-100 kAU. Everything else as DR4UX1's
  sample V (cuts 12 and 15 not applied; cut 13 by the extract fallback with the [250, 500) pc neighbour filter).
- Printed per bin: pairs before and after the R cut, and **the expected number of chance pairs among the kept pairs = sum of R
  over them** (as DR4SX1 did), plus the sum of R over the removed ones.
- **Fallback:** if the 30 realisations cannot finish by 20:30 UTC, the lane stops before any far number of V is formed and
  reports the partial state (no V far numbers; U alone as information).

## 2. Bins, pools, measurement, mocks

- Bins (kAU), DR4SX1's information edges: 0.3-0.5-0.75-1-1.5-2 | 2-3-5-7-10-15-20-30 | **30-40, 40-50, 50-70, 70-100**.
  Pools: mid (the seven 2-30 kAU bins), **far (the four 30-100 kAU bins)**: inverse-variance weighted means of
  Delta_b = r_b(measured) - mean r_b(conditioned Newton mocks), sigma_b^2 = sigma_boot^2 + SD_N^2 / R.
- r_b: DR4SX1's fast ratio (`rb_fast`, equal to DP8's `sepbins_data` ratio, K5) against DR4SX1's extended thermal model
  population medians. sigma_boot: 400 joint bootstrap resamples over each sample's pairs (seed 20261223500 for V,
  20261223501 for U); the full 16-bin bootstrap covariance is kept for fits.
- Samples: **V** = DR4UX1's sample V rebuilt with the R cut of section 1 (250 <= d < 500 pc asserted); **U** = DR4SX1's
  sample U, read-only from its scratch (sha256 d33195d271bf28f6...; 23,524 pairs, d < 250 pc asserted).
- Mocks: DR4SX1's conditioned-sky machinery (`sx1_run`) and DR4SR1's templates (`sr1_skies`) imported, never edited; the
  conditioning function `cut_ok` is DR4SX1's for U and DR4UX1's `cut_ok_shell` (250 <= d < 500) for V, swapped in memory per
  sample. Main skies R = 64: U with DR4SX1's seeds 20261205000 + k (K1: this lane's U Newton means on the information edges
  must equal DR4SX1's `predictions.all_I.H0.mean` to 1e-12, else stop); V with seeds 20261223000 + k. Hypotheses on the main
  skies: H0 (Newton + noise + perspective), TP6_canonical / TP6_alt, T_canonical / T_alt (THAT: declared shape at the
  registered gamma-hat 1.1375 / 1.1575), H2_canonical / H2_alt (bare law), COMP (0.10 km/s per axis on a random half).
- **Perspective (information, printed per far bin and sample):** Newton means with perspective (H0), without it (H0_noP),
  with every pair's v_r drawn from DR4CS1's velocity model instead of the measured RV (H0_rvmod), and with the measured RVs
  shifted by an independent N(0, 5 km/s) per pair and sky (H0_rv5); 64 skies each, same seeds.
- Combination of U and V: x = sum(x_i / s_i^2) / sum(1 / s_i^2), s = 1 / sqrt(sum 1 / s_i^2); consistency chi2 (1 dof) and
  z(V - U) printed per far bin and for the pools. The samples share no pair.

## 3. Template growth fits (information, no word)

On the 11 bins 2-100 kAU (seven mid, four far), per sample and jointly (one shared A, one free flat offset per sample,
block-diagonal covariance), with C = C_boot + C_N / R + C_S / R: Delta_b = b + A S_k(b) for k in N (S = 0), TP6, THAT, BL
(per footing) and COMP; A = 1 (fixed) and A free. Printed: chi2, p (asymptotic), b, A +- sigma_A, and each template's
predicted far-minus-mid growth with the data's weights. Same on the 16 bins 0.3-100 kAU as information.

## 4. Words (fixed now), per footing, on the combined U + V far pool F +- s

- If |z(V - U)| > 2.5 for the far pool: **SAMPLES DISAGREE** (each sample's own word printed; no combined excess word).
- **FAR EXCESS PRESENT**: F >= 3 s.
- **NO FAR EXCESS**: |F| < 2 s AND |F - F_BL| >= 3 s, F_BL the bare law's far-pool excess (A = 1, same data weights and the
  same U / V combination weights) for that footing.
- **UNDECIDED** otherwise. Each sample's own word printed as information.

## 5. The repaired far rule (growth word)

DR4SX1's rule scaled a fixed template linearly. A large added velocity is not linear in the measured r_b: the 5 Msun
pair-search bound (stage C, conditioned in the mocks) and the vtilde cap (VTCAP = 6) flatten it, so it can look like a
saturating law. The repair: **both explanations become families computed through the full conditioned mock machinery**, so
the bound and the cap act on every member exactly as on the data; the rule compares the best member of each family.

- **Law family L(gamma)** (per footing): the declared shape gamma_of_y(g_N / a0, gamma, y_extN(a0)) (DR4SR1's TP mechanism)
  at gamma in {1.000, 1.025, 1.050, 1.075, 1.100, 1.1375, 1.175, 1.225, 1.300, 1.400}.
- **Added-velocity family V(sigma, f)**: an isotropic Gaussian relative velocity of sigma km/s per axis on a random fraction
  f of the pairs (DR4SX1's COMP form), f in {0.5, 1.0}, sigma in {0, 0.025, 0.05, 0.075, 0.10, 0.14, 0.20, 0.30, 0.40}.
- Member shapes S_theta(b) = mean over 64 skies of r_b(member) - r_b(H0) with common random numbers (seeds 20261223100 + k,
  per sample), on the 16 bins; between grid points the shape is interpolated linearly in gamma or sigma (fine steps of 0.0025
  in gamma, 0.0025 km/s in sigma); f is profiled over its two values.
- **Fit:** on the 11 bins 2-100 kAU, Delta_b = b + S_theta(b), b free (one per sample in the joint fit, theta shared), full
  covariance C_boot + C_N / R + C_S(theta) / R (C_S from the member's sky scatter at the nearest grid point).
  chi2_L = min over gamma, chi2_V = min over (sigma, f). **Delta = chi2_V - chi2_L.**
  dof: 11 - 2 = 9 per sample for L, 11 - 3 = 8 for V; jointly 22 - 3 = 19 for L, 22 - 4 = 18 for V.
- **Growth word (on the joint U + V fit):**
  - **GROWTH LIKE A LAW**: Delta >= 4 and p(chi2_L) >= 0.01;
  - **GROWTH LIKE ADDED VELOCITY**: Delta <= -4 and p(chi2_V) >= 0.01;
  - **UNDECIDED** otherwise (printed with "neither family fits" when both p < 0.01).
  Each sample's own reading printed as information.

## 6. Twins (each must read as itself; 20 joint twin skies each, one U sky and one V sky per twin sky, seeds 20261223900 + k,
outside the main and family seeds, measured with the data's covariances and fitted with the families of section 5)

- **TWL planted law**: the declared shape at the registered gamma-hat (canonical 1.1375 for the canonical rule, alt 1.1575
  for the alt rule) times 1.038 (a flat offset). Pass: GROWTH LIKE A LAW in >= 12 of 20 and GROWTH LIKE ADDED VELOCITY in
  <= 2 of 20.
- **TWV1 planted companion-size velocity**: COMP (0.10 km/s per axis on a random half) times 1.038. Pass: GROWTH LIKE ADDED
  VELOCITY in >= 12 of 20 and GROWTH LIKE A LAW in <= 2 of 20.
- **TWV2 planted large velocity** (DR4SX1's failed TW2: 0.30 km/s per axis on every pair). Pass: GROWTH LIKE ADDED VELOCITY in
  >= 12 of 20 and GROWTH LIKE A LAW in <= 2 of 20.
- **TWN planted Newton** times 1.038. Pass: neither growth word in >= 18 of 20.
- **TWN0 planted Newton** (no offset). Pass: the excess word is not FAR EXCESS PRESENT in >= 18 of 20 (information: how often
  it reads NO FAR EXCESS, per footing).
- **TWM mutated bin**: each TWN sky with the 40-50 kAU bin of V raised by 5 sqrt(C_bb). Pass: the N fit of section 3 (joint,
  2-100 kAU) has asymptotic p < 0.01 in >= 18 of 20.
- **Bite (information):** TWL's and TWV1's far-excess words (how often FAR EXCESS PRESENT).
Consequences: any of TWL, TWV1, TWV2, TWN failed (for a footing) -> that footing's growth word is **NO WORD (twin failed)**
with the rule's reading beside it, and the measurements are reported only. TWN0 or TWM failed -> the excess words likewise.

## 7. Second path

`ux2_check.py`: an independent short script that reads V's catalogue CSV (with the R cut) and the Newton far-bin means and
model medians written by the main run, recomputes the four far r_b values with plain numpy medians, its own bootstrap (seed
4243, 300 resamples), and the far pool; pass: value within 0.003 and error within 20 % of the main path.

## 8. Information rows (no words)

V's far pool with R < 0.001 and with R < 0.1 instead of 0.01 (sensitivity of the far value to the threshold; the R feature
depends on the relative motion near the bound, which the mocks do not model); V's far pool in the RUWE cleanest / top thirds
(DR4BT1's edges) and above 4 arcsec; U's and V's far pools per bin.

## 9. What this cannot do (said now)

- r_b is against thermal-eccentricity Newton; a flat offset stands for eccentricities, scale errors, blending and companions.
  A growth in r_b is not by itself a gravity measurement.
- The mocks do not model the R_chance selection (its relative-motion feature acts near the 5 Msun bound, where an added
  velocity puts pairs); they do model the bound itself and the vtilde cap.
- In the far bins the Newton prediction is dominated by the perspective terms, which use the measured RVs where present.
- The families are two specific shapes; a law of another shape or a velocity population of another distribution is not
  tested. Cuts 12 and 15 are not applied in either sample; cut 13 is the extract fallback.
- Statistical errors only.

## 10. Files and compute

Code `ux2_build.py` (R for V, the cut, sample V), `ux2_run.py` (measurement, skies, families, fits, words, twins),
`ux2_check.py`; outputs `ux2_*.json/.out`; RESULT.md; DEPARTURES.md (append-only) for any change. Realisation files,
catalogues and skies in `work/` (git-ignored by a `.gitignore` in this folder), never in git. `caffeinate -i nice -n 17
python3 -I -B`, at most 4 worker processes, under 10 GB. No network, no new data. Commits local, explicit paths only: this file
alone first, then code and outputs, then the result.
