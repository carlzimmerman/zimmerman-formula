# ASX1 frozen criteria: does the DR4 wide-binary excess follow ANGLE or AU? (POST HOC)

Frozen 2026-12-03 (about 15:45 UTC), before any binned excess, r_b, vtilde or velocity of this lane was formed.
**POST HOC, information only, no weight for any registered label in either direction.** The registered DR4 wide-binary
labels (UNDECIDED on both footings), DR4CS1's registered word (UNDECIDED) and every registered fit are untouched; the
release-day and DR4CS1 chains and files are read, never rerun or edited. kappa = 1/2 and 5.41 FITTED. Canonical
(a0 = 9.36e-11) and alt (a0 = 1.13e-10) footings are never pooled. Rule 6 stays ADOPTED. Adopts nothing. No sentence of
this lane says data confirm, support, rule out or close anything.

Owner's go (2026-12-03, verbatim): "Yes, start it", to "start the angle-against-separation wide-binary lane (1 and 2) now?".

The question: is the DR4 wide-binary excess over Newton (DR4SX1: +0.0377 +- 0.0063 at 0.3-2 kAU, +0.0545 +- 0.0090 at
2-30 kAU, sample U) a data artefact or gravity-like? Astrometric artefacts (blending, scan-angle errors, the DR4 proximity
bias under 1-2 arcsec, IPD) track ANGULAR separation theta. Gravity tracks PHYSICAL separation s (or g_N = G M / s^2).

## 0. Seen before freezing (and nothing else of this lane)

- DR4SX1 in full (criteria, RESULT, `sx1_run.py`), DR4CS1's RESULT (shell UNDECIDED, gamma-hat 1.0525 / 1.0450),
  DR4UX1's FROZEN_CRITERIA and code (its sample V is being built by that lane; none of its numbers seen).
- `asx1_precount.py/.out/.json`: pair COUNTS per (s x theta) cell of sample U (reads sep_kAU, theta_arcsec, d_pc only).
  Sample U spans d 8.9-250 pc, so at fixed s theta spans about 2-3 of the theta bins below.
- On-disk columns of both stage-A files: ra, dec, l, b, parallax(_error), pm(+errors, corr), phot_g_mean_mag, bp_rp, ruwe,
  ipd_frac_multi_peak, radial_velocity(_error). NOT on disk: scan_direction_strength_k1..k4, astrometric_excess_noise,
  ipd_gof_harmonic_amplitude, any spurious-signal statistic (section 7).

## 1. Samples (read-only)

- **U**: DR4SX1's sample U (`real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv`, 23,524 pairs,
  d < 250 pc, sha256 d33195d2...), the 250 pc stage A and correlation cache for the mocks, exactly as `sx1_run.py` loads them.
- **V**: DR4UX1's sample V (the 250-500 pc shell's equivalent of U: same cuts, cut 12 and 15 not applied, cut 13 by the
  extract fallback), read from DR4UX1's scratch when it exists, copied byte-for-byte into this lane's scratch with its
  sha256 printed; the shell's side-root stage A and correlation cache for the mocks, exactly as `ux1_run.py` loads them.
  **Fallback (pre-declared):** if sample V is not on disk by 17:30 UTC, the primary word is read on U alone, said in
  every table, and V is added later as information only.
- Only pairs with 0.3 <= s < 30 kAU enter test 1 (the far bins hold about 220 pairs in U and are perspective-dominated).

## 2. Statistic (DR4SX1's binned excess, on cells)

Cells: physical-separation bins (kAU) **0.3-0.5-1-2-5-10-30** (each a union of DR4SX1's bins) x angular-separation bins
(arcsec) **0-2-3-5-8-13-20-40-80-inf**, per sample.

- r_b(cell) = median(vtilde < VTCAP in the cell) / m_j - 1, m_j = the median of DR4SX1's extended thermal model population
  (`sx1_model.extended_model("thermal")`, vtilde < VTCAP) over the cell's s-bin j. Error: bootstrap of the cell's pairs,
  100 resamples, SD of the medians / m_j (DP8's form; seed `default_rng([20261203, sample, j, k])`). Check KA: on a whole
  DR4SX1 bin this function's ratio equals `sepbins_data`'s ratio exactly.
- Newton per cell: the mean over R = 64 conditioned mock skies of the same cell's r_b, computed with `sx1_run`'s machinery
  imported unchanged (orbit pool, conditional sampler, `mock_x`, conditioning on the cuts that act on noise or velocity,
  perspective). For V the conditioning function is the shell's (distance window 250 <= d < 500, all else identical; the
  same one-function replacement DR4UX1 makes). Seeds 20261231000 + k (U) and 20261232000 + k (V). Mock cells are formed
  with the mock's own observed s and the catalogue's theta (theta is measured to micro-arcsec; noise does not move it).
- **Delta(cell) = r_b(meas) - mean r_b(Newton)**, sigma^2 = sigma_boot^2 + SD_N^2 / 64.
- **Minimum count**: a cell enters the fits only if it holds >= 150 pairs (after vtilde < VTCAP) in the data. Cells below
  that are printed, never fitted.

## 3. Test 1, the two readings (primary)

x_theta = log10(median theta of the cell's pairs / 10 arcsec), x_s = log10(median s of the cell's pairs / 2 kAU).

- **(a) angle at fixed AU:** weighted least squares over the fitted cells of Delta = c_(sample, s-bin) + alpha x_theta
  (one free offset per sample and s-bin, one shared slope alpha). alpha = the change of the excess per decade of angle
  at fixed physical separation.
- **(b) AU at fixed angle:** Delta = c_(sample, theta-bin) + beta x_s (one free offset per sample and theta-bin, one
  shared slope beta). beta = the change of the excess per decade of physical separation at fixed angle.
- Weights 1/sigma^2. sigma_stat of each slope from the WLS; if chi2/dof of that fit exceeds 1 its sigma is multiplied by
  sqrt(chi2/dof) (never shrunk).
- **sigma_sys** of each slope: the same fit applied to the 64-sky mean patterns (H0_flat - H0) and (H0_f1.3 - H0) (Newton
  with flat eccentricities; proper-motion errors x 1.3); sigma_sys = the larger |slope|. **sigma_tot = sqrt(sigma_stat^2 +
  sigma_sys^2)**. Tolerances are these; never widened after the fact.
- **Look-elsewhere:** the word reads two slopes on one primary set (U + V combined, fixed above). "Present" needs |z| >=
  3.2 (two-sided family-wise p = 0.0027 over the two slopes); "absent" needs |z| < 2. Per-sample fits, the g_N variant and
  per-footing template readings are information only.

**Words (footing-free: theta, s and r_b carry no a0):**
- **ANGLE-DRIVEN** (the excess follows angle at fixed AU: an artefact): |alpha| >= 3.2 sigma_tot(alpha) AND |beta| < 2
  sigma_tot(beta).
- **AU-DRIVEN** (the excess follows physical separation at fixed angle: physics-like): |beta| >= 3.2 sigma_tot(beta) AND
  |alpha| < 2 sigma_tot(alpha). Qualifier "RISING" if beta > 0 (the sign every acceleration law gives), "FALLING" if
  beta < 0 (no gravity template here gives it).
- **MIXED**: |alpha| >= 3.2 sigma_tot AND |beta| >= 3.2 sigma_tot. (A distance-driven artefact reads here: at fixed s,
  log theta = log s - log d, so angle and distance are the same axis; at fixed theta, s is proportional to d. This lane
  cannot tell an angle artefact from a distance artefact; both are non-gravitational. Said now.)
- **UNDECIDED**: otherwise. Qualifier "FLAT IN BOTH" if |alpha| < 2 sigma_tot and |beta| < 2 sigma_tot (an offset that
  follows neither axis: eccentricity law, scale error, companions spread evenly).

What each hypothesis predicts (printed as computed slopes from the 64-sky template means, per footing):
- Newton, form B (screens wide binaries, gamma = 1) and LCDM: Delta = 0 in every cell, alpha = beta = 0.
- The declared shape T_f (gamma 1.1375 canonical / 1.1575 alt) and the bare unscreened law H2_f (Arm A, ARA5's B_M1): an
  excess that rises with s at fixed theta (beta > 0) and almost no alpha (a small alpha of either sign through mass-distance
  selection at fixed s, computed, not assumed).
- COMP (a fixed added velocity, DR4HC1's best setting): beta > 0 (vtilde grows like sqrt(s) for a fixed added velocity),
  alpha about 0: it reads physics-like here. This lane separates angle from AU, not law from companions.
- An angle artefact: alpha != 0 at fixed s, beta about 0 at fixed theta.

## 4. Twins (on mock skies; 10 skies each, seeds 20261233000 + 100 j + k, outside the 64; each must bite)

Every twin sky is measured by the same cell code (bootstrap included) against the same 64-sky Newton means, and read by
the same rule on the same sample(s) as the data (U + V, or U alone under the fallback).
- **TA, planted angle-only artefact**: an added proper-motion difference, isotropic Gaussian per axis, sigma_mu(theta) =
  A_TA x (3 arcsec / theta) mas/yr (it depends on angle only; in velocity it is 4.74 sigma_mu d). A_TA is fixed BEFORE any
  data excess by one calibration mock sky (seed 20261233999) so that the TA sky's inverse-variance pooled Delta over all
  fitted cells is +0.045 (the size of DR4SX1's published excess), by bisection. Pass: ANGLE-DRIVEN (or MIXED with |alpha|
  z at least twice |beta| z) in >= 8 of 10.
- **TU, planted AU-only boost**: the bare law H2_canonical (velocity factor at the true 3-D separation). Pass: AU-DRIVEN
  in >= 8 of 10.
- **TF, control: flat factor** 1.04 on every pair (an offset that follows neither). Pass: neither ANGLE-DRIVEN, AU-DRIVEN
  nor MIXED in >= 8 of 10.
- **TN, null**: Newton. Pass: |alpha| and |beta| < 2 sigma in >= 8 of 10.
- Information: TU' (declared shape T_canonical at 1.1375), TD (distance-only artefact: proper-motion errors multiplied by
  1 + 0.5 d / 250 pc) and its word.
- Consequence: TA or TU failed -> the word is "NO WORD (twin failed)" with the rule's reading beside it; TF or TN failed
  likewise.

**Data control C1:** theta shuffled among the pairs of each (sample, s-bin) (seed 20261234000), Newton cells rebuilt from
the same 64 skies with the shuffled theta: alpha must lie within 2 sigma_stat of 0 (else the code is wrong; stop).

## 5. Test 2 (information; words per slice, no word for the lane)

Slices of the pooled 0.3-30 kAU excess, each split into **terciles stratified at fixed s** (tercile edges computed within
each sample and s-bin, so every tercile has the same separation mix). Variables (on disk): fainter G (max of the two),
redder bp_rp (max of the two), RUWE_max, ipd_frac_multi_peak (max; values 0 / 1 / 2 used as the three groups), |b|,
ecliptic latitude |beta_ecl| (scan-law proxy), relative parallax error (max of the two parallax_error/parallax), and
d itself. Per tercile: Delta pooled over the six s-bins (inverse variance; Newton from the same 64 skies restricted to
the same pairs). Trend = Delta(top tercile) - Delta(bottom tercile), sigma from both.
- **ARTEFACT FINGERPRINT**: |trend - trend_k| >= 3.6 sigma_tot for every gravity template k (T and H2, both footings;
  3.6 sigma = 0.0027 two-sided over the 9 variables), where trend_k is the template's own tercile trend from its 64-sky
  mean. sigma_tot as in section 3 (the H0_flat / H0_f1.3 trend as sys).
- **NO TREND**: |trend| < 2 sigma_tot. **UNDECIDED**: otherwise.
- Said now: a RUWE or ipd trend is a fingerprint of unresolved companions as much as of the astrometry; both are
  non-gravitational for this purpose, and RUWE is already known from DR4SX1 (cleanest third +0.016).

## 6. Second path

`asx1_check.py`: an independent script re-reads the catalogues and the Newton cell means written by the main run,
recomputes the cell r_b with plain numpy and its own bootstrap (seed 4242, 200 resamples) and both slopes with numpy's
lstsq; pass: slopes within 0.25 sigma_stat and errors within 20 %.

## 7. Columns not on disk (test 2b, listed; one logged-in job at a time)

scan_direction_strength_k1..k4, scan_direction_mean_k1..k4, astrometric_excess_noise(_sig), ipd_gof_harmonic_amplitude,
ipd_frac_odd_win, and any DR4 spurious-signal statistic, for the component ids of U and V (about 47,000 + V's ids), by
the DP9 logged-in route. A Gaia fetch of another lane (DR4EA1) is alive at freezing, so this lane does not start one; the
exact query and the command are written to `asx1_fetch_query.adql` and RESULT.md. If they are fetched later, the slices of
section 5 apply to them unchanged (3.6 sigma becomes the Bonferroni value for the new total count of variables).

## 8. What this cannot do (said now)

- Angle and distance are one axis at fixed s; ANGLE-DRIVEN means "follows angle or distance, not physical separation".
- A fixed added velocity (companions) also rises with s: AU-DRIVEN is "physics-like" in the sense of not astrometric, not a
  gravity measurement.
- The leverage is the spread of distance within each sample (U: 9-250 pc, V: 250-500 pc); about 2-4 theta bins per s-bin.
- Cuts 12 and 15 not applied; cut 13 by the extract fallback; statistical + the declared sys only.

## 9. Files and compute

`asx1_precount.*` (counts before freezing), `asx1_run.py` (cells, skies, fits, twins, control, test 2), `asx1_check.py`,
outputs `asx1_*.json/.out`, RESULT.md, DEPARTURES.md (append-only) for any change. Large arrays in this session's scratch.
At most two processes, nice 15. Commits local with explicit paths; this lane's commits pushed by hash through a temporary
worktree.
