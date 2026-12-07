# ODS1 FROZEN CRITERIA: is Zhang+23's distance scale beyond R = 13 kpc consistent with Gaia DR4's parallaxes once selection on noisy parallaxes is removed?

Committed alone on 2026-12-07, before any ODS1 code or number exists. The go is the owner's "keep all lanes cranking"
(coordinating chat, shortly before 22:41 UTC on 2026-12-07), relayed by the coordinating session inside MWD1's scope.
- **The question** is MWD1's open one (MWD1 RESULT.md section 3; DEPARTURES D7): is the 4-23 % excess of Zhang's
  distances over DR4's corrected parallaxes at R 13-22 kpc a real scale offset, or selection on a noisy parallax?
- **Data:** only what is on disk, outside the repo: MWD1's cross-match (`mwd1_work/mwd1_xmatch.npz`, printed sha256
  prefix 4318dcaae1864c8e) and velocity file (`mwd1_work/mwd1_vel.npz`). No new fetch.
- **Not blind.** MWD1's D7 table (the selected-sample ratio by R) was seen before this file was written. Stage 2 uses
  velocities MWD1 has already read, so its words are POST HOC information.

kappa = 1/2 and the share 5.41 FITTED; footings never pooled; not theory closed. Self-built only. Nothing here says the
data favour either model. Adopts nothing. MWD1's word (NO VERDICT (DISTANCE SCALE)) is not changed by this lane.

## 1. Notation (per star)

- w_D = DR4 `parallax` - `tentative_parallax_bias` (the sign MWD1 froze), with error sigma_D = DR4 `parallax_error`.
- w_Z, sigma_Z = Zhang+23's parallax and its error (`stellar_params_est[4]`, `stellar_params_err[4]`).
- d = w_D - w_Z: the quantity tested. Under the null H0 (both unbiased, Gaussian errors), d has median 0.

## 2. The idea: bin on a parallax that carries none of d's noise

Binning or cutting on w_Z (MWD1's R, Zhang S/N) or on w_D (MWD1's G1) selects on d's own noise; both biases were seen
in D5 / D7.
- **The combination.** w_C = a w_D + (1 - a) w_Z with a = (sigma_Z^2 - c) / (sigma_D^2 + sigma_Z^2 - 2c), where c is
  the covariance of the two errors. Its noise is uncorrelated with d's, and for Gaussian errors it is independent.
- **Consequence.** Every cut and bin made on w_C (or on R computed from 1 / w_C) leaves median(d) = 0 under H0,
  whatever the true-parallax distribution.
- **Its error:** sigma_C^2 = a^2 sigma_D^2 + (1 - a)^2 sigma_Z^2 + 2 a (1 - a) c.
- **Primary error model K1 (shared DR3 noise).** Zhang's parallax uses the DR3 parallax as one input, and DR4 contains
  DR3's scans.
  - With sigma_3 = sigma_D x sqrt(66 / 34) (DR3's 34 months against DR4's 66, error proportional to N^-1/2), the
    covariance is c = sigma_Z^2 sigma_D^2 / sigma_3^2 = (34 / 66) sigma_Z^2.
  - The implied correlation c / (sigma_Z sigma_D) is capped at 0.95.
- **Brackets (each a separate run, at no weight):**
  - K0: c = 0;
  - E1: sigma_D x 1.2;
  - E2: sigma_Z x 1.2.

## 3. Sample (stage 1)

MWD1 FROZEN_CRITERIA section 3 items 1-3, except the two cuts on Zhang's parallax: cross-matched;
`quality_flags < 8`; DR4 logg 0-2.2; BP-RP >= 1.0. Also required:
- finite w_D, sigma_D, w_Z > 0 and sigma_Z;
- **w_C / sigma_C >= 5**, replacing Zhang's w / err >= 5;
- MWD1's disc cuts, with every distance taken as 1 / w_C in SB1's frame: Zhang [Fe/H] >= -0.6; |v_z| < 100 km/s
  (DR4 proper motions and RV from `mwd1_vel.npz`); |z| < 1 kpc or |z| / R < tan 6 deg; within +-30 deg of the
  Sun-centre line; R > 6 kpc.
- Stated: Zhang's [Fe/H] and parallax come from the same XP fit, so the [Fe/H] cut may carry a little of w_Z's noise.
  It is kept, so that the population stays MWD1's.

## 4. Statistic, zones and words (stage 1)

- **Per star:** f = d / w_C. A positive f means Zhang's distance is longer than DR4's corrected parallax implies.
  Under H0, median(f) = 0 in any w_C-selected set, since sign(f) = sign(d) and d is independent of w_C.
- **Zones in R = R(1 / w_C):**
  - Z0, 6-13 kpc (the reference, not part of the word);
  - Z1, 13-17 kpc;
  - Z2, 17-22 kpc;
  - Z3, 22-27.5 kpc (counted only with >= 50 stars).
- **Per zone:**
  - f_zone = median(f);
  - sigma_f = the standard deviation over 200 bootstrap resamples of the zone's stars (seed 20261207);
  - n = the zone's star count.
- **Zone word (the +-2 % is MWD1's frozen distance bracket):**
  - **WITHIN BRACKET:** |f_zone| + 2 sigma_f <= 0.02;
  - **ZHANG LONG:** f_zone - 2 sigma_f > 0.02;
  - **ZHANG SHORT:** f_zone + 2 sigma_f < -0.02;
  - **UNRESOLVED:** otherwise;
  - **NOT EVALUABLE:** n < 50.
- **Lane word (stage 1, one word, the same for both footings because no model curve enters):**
  - **ZHANG SCALE HOLDS BEYOND 13 KPC:** Z1 and Z2 (and Z3 if counted) all WITHIN BRACKET;
  - **ZHANG LONG BEYOND 13 KPC:** at least one of Z1 / Z2 / Z3 ZHANG LONG and none ZHANG SHORT;
  - **ZHANG SHORT BEYOND 13 KPC:** the mirror;
  - **MIXED:** both a LONG and a SHORT zone;
  - **UNRESOLVED:** otherwise;
  - **NOT EVALUABLE:** Z1 or Z2 has n < 50.
  - **FRAGILE** if any of K0, E1 or E2 gives a different lane word.
- **Stated with every word:** the test compares Zhang's scale with DR4's tentatively corrected parallaxes. It cannot
  say which is right.
- **Information (no word):**
  - median d in uas per zone;
  - a straight-line reading d = s x w_C + z over 1 kpc R bins of their medians, which separates a scale (s) from a
    zero point (z). w_C's noise makes s attenuated, so this is a reading, not a fit;
  - MWD1's D7 statistic (median w_D / w_Z in bins of R from 1 / w_Z, on MWD1's sample) recomputed beside it.

## 5. Twins and MUTATE (stage 1; each must bite, run before the real numbers are read)

- **Synthetic null (T-null).**
  - Truth: each sample-candidate star's true parallax is its own w_C (positive, from the real data).
  - Observations: w_D, w_Z drawn about the truth with the K1 error model (correlated Gaussian), seed 20261208.
  - The full stage 1 runs on these observations.
  - **PASS:** |f_zone| <= 2 sigma_f + 0.002 in Z0, Z1, Z2 (and Z3 if counted).
  - Information: MWD1's D7 statistic on the same synthetic data. This shows how much rise selection alone makes when
    there is no offset; the truth distribution is approximate (w_C is broader than the truth).
- **Synthetic injection (T-inject).**
  - The same as T-null, but Zhang's parallax is drawn about truth / 1.10 for stars whose true R > 13 kpc, so Zhang
    is 10 % long there.
  - **PASS:** Z2 reads ZHANG LONG, with f_zone in [0.07, 0.13].
- **MUTATE (ODS1_MUTATE=1).** The binning and S/N variable switches from w_C to w_Z (MWD1's selection), run on the
  T-null data.
  - **Bites** if any zone of Z1 / Z2 reads ZHANG LONG or ZHANG SHORT.
  - That would show that the decorrelation is what removes the selection.
- **Twin failure:** any of T-null, T-inject or the MUTATE bite failing makes the lane word "NO VERDICT (TWIN)", with
  the as-computed word printed after it.

## 6. Stage 2 (POST HOC information; MWD1's velocities were read on 2026-12-04): MWD1's curve on a DR4-anchored outer scale

- **Rescaled parallax.** For every MWD1 star, w_Z' = w_Z x (1 + f(R_C)).
  - f(R) is stage 1's primary per-bin median f in 1 kpc bins of R_C from 6 kpc, linear between bin centres, held flat
    beyond the last bin with >= 50 stars.
  - R_C is the star's R from 1 / w_C.
  - A star with no finite w_C takes f at its Zhang R.
- **Rebuild.** MWD1's run code (`mwd1_run.py` at its committed version) rebuilds the primary curve on MWD1's edges,
  with distances 1 / w_Z' and everything else as MWD1 froze it.
  - sigma_stat = hypot(max(bootstrap, sigma_mock x V), MWD1's bin-to-bin systematic).
  - norm_frac is MWD1's. The brackets are not rerun, which is stated.
- **Scoring.** LFL1 and MWB1 unchanged, once. The word per footing is printed as "POST HOC, information: <LFL1 word>
  (Delta)" beside MWD1's.
- **Code-path twin:** with f = 0 the rebuild must reproduce MWD1's `curve.json` V to 1e-9 km/s.

## 7. Lean, outputs, order

- **Lean.** `ODS1.lean` certifies the zone and lane word rules as applied, with integer literals (1e-4 units) taken
  from the output. `ODS1_MUTATE.lean` changes one literal and must fail.
- **Outputs.** `ods1.py` writes `ods1_stage1.out/json`, `ods1_twins.out/json` and `ods1_stage2.out/json`, plus the
  stage 2 measurement file.
- **Order.** This file is committed alone. Then the code, then the twins and MUTATE (synthetic), then stage 1 real,
  then stage 2. Each output is committed with explicit paths.
- **Machine.** nice 10; stop if free disk falls below 150 GB.
- **Nothing is deposited without the owner.**
