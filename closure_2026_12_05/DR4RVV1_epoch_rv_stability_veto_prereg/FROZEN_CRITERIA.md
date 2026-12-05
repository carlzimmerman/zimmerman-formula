# DR4RVV1: multi-epoch RV stability veto on the registered DR4 wide-binary sample (FROZEN CRITERIA, pre-registration)

Information only. **The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this veto reads.**
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. No sentence of this lane
says the data confirm, support, rule out, prove, favour or close anything. Owner GO for the fetch:
`closure_2026_12_05/OWNER_DECISION_2026-12-05d_EPOCH_RV_ASTROMETRY_FETCH_GO.md`.

Committed alone, 2026-12-05, before any epoch-RV value exists on disk (the fetch has not started) and before any forecast
number of this lane is computed. Seen before freezing: INVENTORY.md (on-disk columns only), DR4TIA1's results (registered
reading 1.1375 / 1.1575; companion populations fall short by 0.10-0.14; data excess in the light mass half, +0.077 vs
+0.012, and in the top RUWE third, +0.108), and a third party's suggested criteria relayed by the coordinator (section 9
says which were taken, changed or not taken).

**What is prospective and what is not.** The pair velocities are catalogue values many lanes have read; the excess is
known. What is unseen is which pairs the epoch RVs call quiet. The selection is prospective; the velocities are not.

## 1. Input: minimal assumptions about the product (UNVERIFIED claims kept out of the definitions)

Per star, per RVS transit: a time t (convertible to years), a radial velocity v (km/s), its error e (km/s); optionally a
per-transit validity code and a per-star double-lined indicator. The product's name, columns and archive limits are
UNVERIFIED. The fetch session converts whatever arrives into a normalised directory: `epoch_rv.csv` with columns
`source_id,t_yr,rv,rv_err,valid,invalid_scatter` (valid = 1 if the transit passes the product's own validity rule; if no
validity column exists, valid = 1 for all; invalid_scatter = 1 if the product marks the transit invalid for excess scatter
or a bright neighbour, else 0) and `double_lined.txt` (source_ids flagged double-lined, possibly empty, or absent if the
product has no such flag). The converter is committed BEFORE any value is read. If the product lacks per-transit times,
values or errors (for example only per-star summaries), a departure is committed alone before any value is read, mapping
section 2's lines onto what exists; if no mapping is possible every star is NOT EVALUABLE and the word is NO WORD.

## 2. Per-star statistic (valid transits only)

- Evaluable: at least N_MIN = 5 valid transits AND their time span >= 2.0 yr. Otherwise NOT EVALUABLE, with one
  exception: a star with >= 5 transits of which >= 50 % are invalid for excess scatter or a bright neighbour is RV-ACTIVE
  (never silently quiet).
- Error model: e'_i = f_b x e_i, f_b one factor per G_RVS_est bin of 1 mag (section 4, C1). No additive floor.
- L1 constancy: chi2 = sum (v_i - vbar_w)^2 / e'_i^2 about the weighted mean, dof N - 1; FAIL if p(chi2, N - 1) < 0.01.
- L2 trend (long periods drift): weighted straight line v = a + b t; FAIL if |b| / sigma_b > 4 (two-sided p 6e-5).
- L3 range, calibrated against N: R = (max - min) of (v_i - vbar_w) / e'_i; FAIL if R exceeds the 99.5th percentile of the
  range of N standard normals (tabulated by Monte Carlo, 200,000 draws per N, seed 20261205800, stored in the code).
- Double-lined: a star in `double_lined.txt` FAILS.
- A star PASSES if evaluable and it fails none of L1-L3 and is not double-lined.

## 3. Per-pair veto and the statistics read

RV-QUIET: both stars evaluable and both pass. RV-ACTIVE: either star fails (or is ACTIVE by the invalid-scatter rule).
NOT EVALUABLE (untested): otherwise (never counted as quiet). Read on each subset, through the byte copy of the registered
pipeline (DR4TIA1's `pipeline_copy`, sha256-checked; `ingest_csv`, `bin_medians` boot 200, `fit_gamma`, models as the
copy's `main()` builds them), canonical and alt separately: gamma-hat, sigma_fit, kappa; the median-excess per separation
bin (2-3, 3-5, 5-7, 7-10, 10-15, 15-20, 20-30 kAU) against Newtonian mock skies OF THE SAME PAIRS (DR4TIA1's P-0
machinery: conditioned Newtonian skies through the copy, 32 skies); the mass-half and RUWE-third excesses (DR4TIA1's
edges: M1 + M2 = 1.254 Msun; RUWE terciles 1.0127, 1.0386); QUIET minus ACTIVE for each.

## 4. Controls, calibration, matching (defined now)

- C1 error inflation, label-blind: per 1-mag G_RVS_est bin, f_b^2 = median(chi2 / dof) over every evaluable sample star in
  the bin divided by the median of chi2_(dof) / dof for that star's dof (so a population dominated by constant stars reads
  f = 1 if the errors are right). Computed by `rvv1_score.py --calibrate`, which reads epoch RVs only (no pair velocity),
  written to `calibration.json` and COMMITTED before `--counts` and `--score` may run (the script refuses otherwise).
- C2 false alarm: on the mocks, the per-star FAIL rate of single stars must be <= 0.02. On the data: the FAIL rate among
  evaluable stars in the lowest RUWE third that are not in nss_multiplicity is reported; if it exceeds 0.25 the control
  FAILS (the veto would be driven by noise).
- C3 positive control: on mocks, the veto must catch >= 50 % of evaluable injected companions with P < 1,000 d and
  K > 3 x the per-transit error. On data: evaluable nss_multiplicity stars (146 eligible on the on-disk proxy) must FAIL at
  a rate above the other evaluable stars' by more than 2 binomial sigma; if fewer than 30 are evaluable C3 is NOT EVALUABLE
  (reported, not a failure). DR4 SB1 stars outside the sample would be a better positive control but are outside the GO's
  scope (needs the owner's GO).
- C4 Newtonian control (the estimator's own Newtonian window): on the QUIET subsample the fit's normalisation kappa must lie
  in the registration's frozen window [0.95, 1.05] (KAPPA_WINDOW of the registered pipeline; Newtonian skies read 1.00,
  companion skies 1.03-1.17 in DR4TIA1), and the anchor bins' (log10 y >= 0.5) median excess against the same pairs'
  Newtonian skies must be within 2 sigma (sigma = the mock sky sd). The registered sample has no pairs below 2 kAU, and the
  resolved-pair set (RPC1, bracket 1.070 thermal to 0.955 flat) is not built through the same cuts, so neither is used as
  the control; RPC1's bracket is quoted as information only.
- Matching: the comparison is made against predictions for THE SAME QUIET PAIRS (mock skies on the realised QUIET list),
  so brightness, mass and RUWE selection enter the prediction and cannot pose as a companion veto. Secondary, reported: the
  stratified QUIET minus ACTIVE excess with weights in 12 strata (fainter-star G_RVS_est terciles of the evaluable set x
  mass half x RUWE top-third or not), each stratum's difference weighted by 1 / (its variance).

## 5. Power first (before any pair velocity of the subsample is read)

`rvv1_score.py --counts` (epoch RVs + non-velocity columns only) prints the evaluable / quiet / active / untested counts and
their G, mass and RUWE make-up, and runs the predictions on the realised QUIET list: 32 mock skies per hypothesis,
- H_N: Newton + the P-DR4 companion population (DR4TIA1, sf 0.79) with each companion's RV curve at the scanning model's
  transits, the veto applied, QUIET pairs kept (also P-C and P-LO, information);
- H_B: no companions, the pipeline's declared boost shape at the registered size (1.1375 canonical / 1.1575 alt; each
  footing's own a0).
S = (mean_B - mean_N) / sd_N (gamma-hat over skies). If S < 2 on a footing, that footing's word is NO POWER (the
evaluable count decides it; RESULT.md gives the forecast S as a function of N_quiet).
Scanning model for the mocks (PROVISIONAL): transits Poisson with mean 12 / 23 / 40 (low / central, the UNVERIFIED pasted
claim of 696 M valid transits over 30 M sources / high), uniform over 66 months; per-transit error
sigma_ep(G_RVS) = k x (0.5 + 2.5 x 10^(0.4 (G_RVS - 12))) km/s with k = 1.5 / 1 / 0.67 (low / central / high);
`--counts` uses the central case unless the data's own transit counts and errors are available, in which case the mock
transits are the star's own real times and errors (only times and errors, never values).

## 6. Words (per footing; frozen numeric lines)

g = gamma-hat on QUIET; mu_N, sd_N, mu_B, sd_B from section 5's skies on the same pairs.
- NO WORD: C1 not committed, C2 or C4 fails, C3 fails, or a twin of section 7 fails on the mocks.
- NO POWER: S < 2.
- EXCESS PERSISTS ON RV-QUIET PAIRS: (g - mu_N) / sd_N >= 2 and (mu_B - g) / sd_B < 2.
- EXCESS FALLS TO THE COMPANION PREDICTION: (mu_B - g) / sd_B >= 2 and |g - mu_N| / sd_N < 2.
- BETWEEN: anything else (stated with both distances).
Secondary, frozen, no word of their own: the light-minus-heavy mass-half excess and the top-minus-lower RUWE-third excess
on QUIET, each with its z against H_N and H_B skies. The pasted 5-sigma criterion and the "> 1.10 at > 3 sigma" line are
evaluated as information: RESULT.md states from the forecast whether they are reachable.

## 7. Twins (run on mocks now; T3 also on the data later)

- T1: Newton, no companions: QUIET minus ACTIVE gamma-hat within 2 combined SEM of 0 (both footings).
- T2: planted boost 1.10, no companions: QUIET and ACTIVE both read the boost (each mean within max(0.02, 2 SEM) of 1.10).
- T3: RV labels shuffled across stars within 0.5-mag G_RVS_est bins: mean QUIET minus ACTIVE difference over 50 shuffles
  within 2 SEM of 0 on mocks with companions; on the data the 50 shuffles give the permutation distribution for QUIET minus
  ACTIVE (information).

## 8. The scoring script

`rvv1_score.py EPOCH_DIR` with stages `--calibrate`, `--counts`, `--score`. Guard: it refuses to run unless this file's
commit exists in history, and `--counts` / `--score` refuse unless `calibration.json` is committed; `--score` refuses a
second run (it writes `score_done.json` first and refuses if it exists). Tested now on mock epoch files only; committed
before any real value is read; the first real run is the only run.

## 9. The third party's suggestions (relayed; UNVERIFIED claims)

Taken: >= 5 valid epochs spanning >= 2.0 yr; untested bucket never counted as quiet; p(chi2) < 0.01; validity filter by the
product's own code with a rule that works without the column, invalid-for-scatter stars ACTIVE not quiet; a Newtonian
control before any word; counts and power reported before pair velocities; the 23-transit central case (labelled
UNVERIFIED). Changed: the fixed 3-sigma peak-to-peak line became an N-calibrated range (a fixed line flags most single stars
at N ~ 20); the "within 1 sigma of 1.00" control became the registered estimator's own window (kappa in [0.95, 1.05] and
anchor bins against Newtonian skies of the same pairs), because the sample has no < 2 kAU pairs through the same cuts and
RPC1's pairs are not built with them; the decision lines are measured against predictions for the same quiet pairs rather
than fixed numbers; "falls" by mass-half pattern became a secondary statistic (no word of its own). Not taken as a word:
"persists if > 1.10 at > 3 sigma" and the 5-sigma line; reported as reachability.

## 10. Machine rules and departures

At most 2 processes, nice 17 under caffeinate, 2.5 GB each, memory_pressure >= 30 % free, disk >= 154 GB. No network in this
lane. Every change after this commit goes in DEPARTURES.md, committed alone before it is used, saying what had been seen.
