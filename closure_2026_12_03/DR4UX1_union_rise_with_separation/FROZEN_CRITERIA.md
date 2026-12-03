# DR4UX1 frozen criteria: the rise of the excess with separation, 250 pc sample and 250-500 pc shell (POST HOC)

Frozen 2026-12-03 (about 15:20 UTC), before any script of this lane was written and before any number of this lane was
computed. **POST HOC, information only, no weight for any registered label in either direction.** The registered DR4
wide-binary labels (UNDECIDED on both footings) and DR4CS1's registered word (UNDECIDED) are untouched. kappa = 1/2 and
5.41 FITTED. Canonical (a0 = 9.36e-11) and alt (a0 = 1.13e-10) footings are never pooled. Rule 6 stays ADOPTED. Nothing
is adopted. No sentence of this lane says data confirm, support, rule out or close anything.

The question: the only part of the excess r_b over Newton that a law of gravity can claim is the part that RISES with
separation. On the 250 pc sample (DR4SX1's sample U) that rise, mid pool (2-30 kAU) minus close pool (0.3-2 kAU), is
+0.017 +- 0.011. This lane builds the 250-500 pc shell's equivalent of sample U and measures the rise there, and for the
two samples side by side and combined as two independent measurements.

## 0. Disclosure: what was seen before freezing

- DR4SX1 in full (RESULT.md, FROZEN_CRITERIA.md, sx1_build.py, sx1_run.py): per-bin r_b, Newton means, pools (close
  +0.0377 +- 0.0063, mid +0.0545 +- 0.0090, far -0.018 +- 0.058, rise +0.017 +- 0.011), template columns, information rows.
- DR4SR1 in full (RESULT.md, FROZEN_CRITERIA.md, sr1_skies.py, the structure of sr1_results.json): fitted amplitudes
  (TP6 0.81 +- 0.32 / 0.66 +- 0.26 under a flat offset), words, twins.
- DR4CS1's RESULT.md and RUNBOOK.md: the shell's registered word UNDECIDED, gamma-hat 1.0525 / 1.0450 on 13,111 registered
  2-30 kAU pairs, r_b on it +0.089 +- 0.011. DR4NF1's commit message (near/far split; far half reads higher). The shell's
  velocities were unsealed by DR4CS1 at 12:33 UTC today.
- The shell's builder code (`fetch_build/cs1fb_build.py`, `sf1s_stage_f.py`) and the shapes of the shell's stage files:
  stage F holds 1,092,577 candidates with s < 200 kAU, but **R_chance was computed only for the 22,909 "needed" pairs
  (2-30 kAU, passing the non-velocity cuts)**; R is NaN for every other candidate (read from the code and the stage-F
  record, not from the data). The side root holds stage A, A_V and a parallax-pm correlation cache for the needed stars only.
- No shell separation, velocity, r_b or count below 2 kAU or above 30 kAU had been formed by this lane (an attempted count
  was refused by the session's permission layer before it ran).

## 1. Sample V (the shell's sample U)

Inputs (read-only): the shell's stage F (`real_research/data/widebinaries/dr4cs1_shell/stage_F/stage_F.npz`), its side-root
stage A, A_V file and correlation cache (`.../dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract/`).

- **Distance first:** d = (1000/p1 + 1000/p2)/2 is formed for every candidate and only 250 <= d < 500 pc is passed on
  (asserted) before any velocity is formed.
- **Cuts:** DR4SX1's wrapped frozen_cuts with exactly two source lines changed, each asserted to occur once: the distance
  line `"d<250"` -> `"250<=d<500"` (the shell's own patch, as `cs1fb_build.install_shell` writes it) and the separation line
  2-30 kAU -> 0.3-100 kAU (DR4SX1's patch). Everything else exactly as DR4SX1 section 1: cuts 1-5, RUWE, ipd, mass, RV screen,
  R_chance < 0.01, A_V < 0.5 APPLIED; **cut 12 (NSS screen) NOT APPLIED; cut 15 (vtilde-error cut) NOT APPLIED; cut 13 by
  the extract fallback** (`third_star_flags` with the shell-rule neighbour filter changed to keep neighbours whose mean
  distance with the primary is in [250, 500) pc, i.e. the same filter as DR4SX1 moved to the shell's window).
- **R_chance outside 2-30 kAU:** computed by this lane with the shell's own stage-F maths (`sf1s_stage_f.py`'s route,
  imported, never edited: the same Xc features already in stage F, the same leave-10 %-out folds `default_rng(BC.SEED)`,
  the builder's `kde_density`, the 30 shift realisations of the shell's stage E with its per-star Sigma_18 checkpoint) for
  the candidates that pass the non-velocity pre-cuts at 0.3-2 or 30-100 kAU and have no R yet. Output to this lane's scratch
  only. Check KR: the same route recomputes R for 200 randomly chosen already-needed pairs (seed 20261203) and must agree
  with stage F's R to a relative 1e-6 (else stop and record a departure). **Fallback (pre-declared):** if this cannot finish
  by 16:05 UTC, R_chance < 0.01 is NOT APPLIED outside 2-30 kAU in the shell, which is printed in every table, and the 2-30 kAU
  pools are shown with and without the R cut as information.
- Correlations (cut 15 absent; mocks): parallax-pm correlations from the side-root cache where present, 0 elsewhere (counted).

## 2. Statistic and mocks (DR4SX1's, unchanged except the distance window)

- Bins (kAU): 0.3-0.5-0.75-1-1.5-2 | 2-3-5-7-10-15-20-30 | 30-40-50-100. Pools: **close** (five bins), **mid** (seven),
  **far** (three): inverse-variance weighted means of Delta_b = r_b(meas) - mean r_b(Newton mocks); sigma_b^2 =
  sigma_boot^2 + SD_N^2 / R. **Rise = mid - close**, error sqrt(sigma_close^2 + sigma_mid^2).
- r_b: DP8's `sepbins_data` against DR4SX1's extended model population (`sx1_model.extended_model("thermal")`), the same
  denominator for both samples (the mocks calibrate it).
- Mocks: `sx1_run`'s conditioned sky machinery imported unchanged, with one function replaced: the conditioning `cut_ok`
  uses 250 <= dist < 500 instead of dist < 250 (all other conditions identical). R = 64 skies, seeds 20261213000 + k.
  Hypotheses: H0, T_canonical / T_alt (declared shape at the registered gamma-hat 1.1375 / 1.1575 = DR4SR1's THAT),
  TP6_canonical (1.0725) / TP6_alt (1.0900), G018t, H2_canonical / H2_alt (bare law), COMP (DR4SX1/DR4HC1 setting), as
  DR4SR1 defines them (its `boost_add` and `gamma_template`, imported).
- The 250 pc sample's numbers are taken from DR4SX1's `sx1_results.json` (pools, per-bin Delta) and DR4SR1's
  `sr1_results.json` (Delta, shapes, covariances), not recomputed.

## 3. Combination

- Close, mid, far pools and the rise are printed for the shell (V), the 250 pc sample (U), and combined:
  x_comb = sum(x_i / s_i^2) / sum(1 / s_i^2), s_comb = 1 / sqrt(sum 1 / s_i^2), with the consistency
  chi2 = sum (x_i - x_comb)^2 / s_i^2 (1 dof) and z = (x_V - x_U) / sqrt(s_V^2 + s_U^2) printed for each pool and the rise.
- The two samples share no pair (disjoint distance windows) and are treated as independent.
- TP6-size rise: the TP6 template's mid - close difference pooled with each sample's data weights; combined with the same
  inverse-variance weights as the data rise. Per footing.

## 4. Words (fixed now)

**Rise word, per footing (on the combined rise rho +- s):**
- If |z(V - U)| > 2.5 for the rise: **SAMPLES DISAGREE** (no combined word; each sample's rise printed).
- **RISE PRESENT**: rho >= 3 s.
- **NO RISE**: |rho| < 2 s AND |rho - rho_TP6| >= 2 s (rho_TP6 the combined TP6-size rise of that footing).
- **UNDECIDED**: otherwise.
The same rule is printed for each sample alone as information (no "disagree" branch).

**Template words (DR4SR1's W1-W3, rules unchanged), on the shell alone and on the joint fit:** form (i) Delta_b = b +
A S_k(b) on the 12 bins 0.3-30 kAU with the full covariance C = C_boot (400 joint bootstrap resamples over the shell's pairs,
seed 20261213500) + C_N / R + C_S / R. W1 (A = 1): AT THE DATA, AHEAD OF / LEVEL WITH / BEHIND NO RISE (p_cal >= 0.05 and
delta chi2 vs N <= -4 / |.| < 4 / >= +4), STRAINED (0.003 <= p_cal < 0.05), FAR FROM THE DATA (p_cal < 0.003). W2 (A free):
RISE SEEN AT THIS SHAPE (A / sigma_A >= 3), NO RISE SEEN (< 2), UNDECIDED; qualifier SIZE AS / BELOW / ABOVE PREDICTION
(|A - 1| / sigma_A < 2, <= -2, >= +2). W3 (form iii, offset + free COMP amplitude): SEPARABLE (sigma_A <= 1/3), PARTLY
(<= 1/2), NOT SEPARABLE. Templates: N, TP6, THAT (the declared shape at the registered gamma-hat), G018t, BL (bare law),
COMP; per footing where footing-dependent.
- p_cal for the shell: 100 calibration skies per template (seeds 20261213100 + k), each planted with template k at A = 1,
  fitted with the data covariance (DR4SR1's rule; 100 instead of 200 to fit the time box).
- **Joint fit (U + V):** one A shared, a separate free flat offset per sample, block-diagonal covariance (each sample its
  own C; U's from `sr1_results.json`), chi2 = chi2_U + chi2_V. p for the joint fit: calibrated by pairing U's calibration
  skies (DR4SR1's, read-only from its scratch) with V's, sky k with sky k for k < 100; asymptotic p printed beside.
- Offset plus companions jointly: form (iii) and also "N under (iii)" (b + c S_COMP) printed per sample and jointly.

## 5. Twins on mock shells (each must bite; 20 skies each, seeds 20261213900 + k, outside main and calibration sets)

- **TWa planted TP6 (canonical) plus a flat offset** (velocity factor 1.038 x gamma_TP6). Pass: the shell's rise lies
  within 2 sigma of the TP6-predicted rise in >= 16 of 20, AND the form-(i) A for TP6 canonical has |mean A - 1| < 0.25
  and |A - 1| < 2 sigma_A in >= 16 of 20.
- **TWb planted Newton plus offset** (factor 1.038). Pass: the shell rise word is not RISE PRESENT in >= 18 of 20 and the
  mean rise is within 0.5 of its mean sigma of zero. (Information: fraction reading NO RISE.)
- **TWc planted companions** (COMP). Printed: how often the shell rise reads RISE PRESENT and how often TP6's W2 reads
  RISE SEEN or UNDECIDED-with-z0 >= 2 (information; a "reads as a rise" fraction). Bite: COMP's planted rise is recovered
  as rise >= 2 sigma in >= 10 of 20 (else printed as "TWc has no power" and the companion fraction is quoted as such).
- **TWd mutated bin**: each TWb sky with the 5-7 kAU bin raised by 5 sqrt(C_bb). Pass: N's p_cal under (i) < 0.01 in >= 18
  of 20.
Consequences: TWa or TWb failed -> the rise word and the W2 words are "NO WORD (twin failed)" with the rule's reading beside;
TWd failed -> W1 words likewise. Twins run on the shell only (DR4SR1's twins stand for U).

## 6. Second path

`ux1_check.py`: an independent short script that reads sample V's catalogue CSV and the Newton per-bin means written by the
main run, recomputes r_b per bin with its own code (plain numpy medians against the model medians, own bootstrap with seed
4242, 200 resamples), the close and mid pools and the rise, and prints the difference from the main path (pass: values within
0.002 and errors within 20 %).

## 7. Information rows (no words)

Shell 2-30 kAU part with and without R_chance (if the fallback is used); shell's RUWE cleanest / top thirds (DR4SX1's edges)
for the close and mid pools; the far pools; DR4CS1's 13,111 registered pairs' overlap with V's 2-30 kAU part (counted).

## 8. What this cannot do (said now)

- r_b is against thermal-eccentricity Newton; a flat offset is the freedom eccentricities, scale errors, blending and
  companions each supply. A rise in r_b is not a gravity measurement; companions whose effect grows like sqrt(s) rise too.
- At 250-500 pc the 0.3-2 kAU pairs are 0.6-8 arcsec apart: blending and the RUWE / ipd cuts act more strongly than at 250 pc,
  so the close pool of V is a more selected subset. The far bins of V carry more chance pairs.
- Cuts 12 and 15 are not applied in either sample; cut 13 is the extract fallback; the mocks hold no companions except as planted.
- Statistical errors only.

## 9. Files and compute

Code `ux1_build.py` (sample V; R_chance outside 2-30 kAU), `ux1_run.py` (measurement, skies, fits, words, twins),
`ux1_check.py`; outputs `ux1_*.json/.out`; RESULT.md; DEPARTURES.md (append-only) for any change. Large arrays in the session
scratch, never in git. `caffeinate -i nice -n 17 python3 -I -B`, at most 4 worker processes, under 8 GB. No network, no new
data. Commits local, explicit paths only: this file alone first, then code and outputs, then the result.
