# DR4CP1 frozen criteria: does the rise of the excess with separation survive in pairs with no contamination? (POST HOC)

Frozen 2026-12-03, before any velocity, vtilde, r_b, Delta, level or rise of any cell or of the clean set was formed by this
lane. **POST HOC, information only, no weight for any registered label in either direction.** Both samples have been looked at
by earlier lanes. The registered DR4 wide-binary labels (UNDECIDED on both footings) and DR4CS1's registered word (UNDECIDED)
are untouched. kappa = 1/2 and 5.41 FITTED. Canonical (a0 = 9.36e-11) and alt (a0 = 1.13e-10) footings are never pooled.
Rule 6 stays ADOPTED. Nothing is adopted. No sentence of this lane says data confirm, support, rule out or close anything.
Statistical errors only unless a systematic is stated.

**The question.** A law of gravity acts on every pair alike; contamination (hidden companions, blends, underestimated errors)
does not. The excess in a sub-sample's own close pool (0.3-2 kAU), where no law of gravity in play predicts any excess, measures
that sub-sample's contamination level. The rise that survives at zero contamination is the only part gravity can claim.

## 0. Disclosure: what was seen before freezing

- DR4UX1 in full: union rise +0.0318 +- 0.0077 (U +0.017 +- 0.011, V +0.047 +- 0.011); TP6-size rise +0.026 / +0.031;
  bare law +0.083 to +0.106; joint TP6 amplitude 1.12 +- 0.21 / 0.91 +- 0.18, corr -0.97 with companions; companions read RISE
  PRESENT in 15 of 20 mock shells. V's RUWE thirds (DR4SX1's edges 1.0127 / 1.0386): cleanest close +0.027 +- 0.015, mid +0.064
  +- 0.010, **rise +0.037 +- 0.018**; top third close +0.088, mid +0.227, **rise +0.139 +- 0.019**; wider than 4 arcsec rise
  +0.036 +- 0.015. DR4SX1's U RUWE-third information rows (in sx1_results.json/RESULT.md).
- The 250 pc cleanest-RUWE-third levels: gamma 1.065 +- 0.065 canonical / 1.0775 +- 0.059 alt, r_b +0.010 +- 0.015
  (DR4BT1 / DR4HC1, as quoted in DR4CS1's criteria).
- DR4BF1's bright / faint table: r_b excess 2-30 kAU by fainter-star G tercile +0.016 / +0.034 / +0.088 (250 pc) and +0.059 /
  +0.073 / +0.136 (shell); brightest-third gamma-hat Delta -0.055 +- 0.062 (250 pc canonical), +0.093 +- 0.051 (shell); rise
  per dex in the bright thirds -0.045 +- 0.056 (250 pc) and +0.056 +- 0.042 (shell).
- DR4OF1's fits: flat offset +0.090 +- 0.004 joint; companions term (d) sigma_d 0.100 +- 0.004 km/s per axis, mu 0.26 +- 0.02
  (RUWE-linked); the excess by quintile of RUWE, fainter G, colour, mass and sigma_v / v_c. DR4RV1 and DR4SR1 RESULT files.
- **This lane's non-velocity pre-count** (`cp1_precount.py`, committed with the code; it forms no velocity): the cell edges and
  counts of section 1 below, the clean set's counts per bin, and the Q2 pass fractions (0.740 U, 0.730 V). All nine cells pass
  the minimum counts in both samples, so no cell is merged.

## 1. Samples, cells, clean set (non-velocity columns only)

- **Samples:** U = DR4SX1's sample U (`sx1_sample_U.csv`, 23,524 pairs, d < 250 pc, R_chance applied at every separation);
  V = DR4UX1's sample V (`ux1_sample_V.csv` in the session scratch, 27,418 pairs, 250-500 pc; R_chance not applied outside
  2-30 kAU, D-UX1-01). Only pairs with 0.3 <= s < 30 kAU enter. Never pooled pair by pair; combined only as stated in section 3.
- **Cells (per sample):** RUWE_max terciles x fainter-star G terciles, edges = the sample's own terciles over its 0.3-30 kAU
  pairs (`numpy.quantile` at 1/3, 2/3; a value equal to an edge goes to the lower tercile). Pre-count edges: U RUWE 1.0198 /
  1.0549, G 14.815 / 16.232; V RUWE 1.0122 / 1.0451, G 14.750 / 16.181. Nine cells per sample.
- **Minimum counts and merge rule:** a cell needs >= 150 pairs at 0.3-2 kAU and >= 300 at 2-30 kAU. A failing cell is merged
  with its G-neighbour in the same RUWE tercile (smaller close count first), else its RUWE-neighbour at the same G (code
  `cp1_common.cells_of`). Pre-count: every cell passes (U close 1,245-2,129, mid 542-1,208; V close 652-1,883, mid 1,011-2,201),
  so 9 cells per sample, 18 in all, within the 6-12 per sample allowed.
- **Clean set (per sample):** RUWE_max <= the sample's lowest RUWE tercile edge AND fainter-star G <= the sample's lowest G
  tercile edge AND angular separation > 4 arcsec AND both stars pass DR4CS1's **Q2** (not over-luminous: M_G >= ridge - 0.35 mag,
  `cs1_field.query_cuts`' Q2 lines against DR4CS1's committed field tables: `cs1_field_250pc_tables.npz` for U,
  `post_build/out/cs1_field_shell_tables.npz` for V). Q1 (RUWE against the field quantile) is replaced by the RUWE tercile.
  **Not used, for either sample: Q3 (DR3-to-DR4 motion change; no per-star S on disk for U, and the shell's Q3 was not built)
  and Q4 (VET1 flags; not on disk for sample U's stars in a matched form).** Pre-count: U clean close 827, mid 819; V clean close
  238 (all at 1-2 kAU; none below 1 kAU at > 4 arcsec), mid 1,527.

## 2. Statistic, mocks, per-cell level and rise

- r_b per bin on the 12 bins 0.3-0.5-0.75-1-1.5-2 | 2-3-5-7-10-15-20-30 kAU: DR4SX1's fast ratio (median vtilde below the cap
  over the extended thermal model's median in the bin, minus 1), the same denominator for every cell and both samples.
- Mocks: DR4SX1's conditioned per-pair skies (Newton + noise + perspective, conditioned on the velocity-acting cuts; V with
  DR4UX1's shell conditioning function). Main skies R = 64, seeds 20261223000 + k: H0, TP6_canonical (1.0725), TP6_alt (1.0900),
  H2_canonical, H2_alt (bare law). Each cell's r_b is computed in every sky, so each cell has **its own conditioned Newton mock**.
- Delta_b = r_b(data) - mean over 64 H0 skies; sigma_b^2 = SD_boot^2 + SD_N^2 / 64 (bootstrap: 400 resamples of the cell's pairs,
  seed 20261223900). A bin enters a pool only if it holds >= 10 pairs (pair count, any velocity).
- **Level L** = inverse-variance weighted mean of Delta over the close bins (0.3-2 kAU); **M** the same over the mid bins
  (2-30 kAU); **rise R = M - L**. The weights are fixed from the data's sigma_b. Var(L), Var(R), Cov(L, R) from the 400 bootstrap
  resamples (the same fixed weights) plus the mock-mean term (covariance over the 64 H0 skies / 64).
- Template-size references in the same statistic: the TP6-size rise of footing f = inverse-variance weighted mean (weights
  1 / Var(R) of the data) over cells of (TP6_f - H0) rise; the bare-law rise likewise from H2_f; joint over all 18 cells for the
  joint fit, per sample for each sample.

## 3. The ladder fit (the headline)

- Model R_i = R0 + s L_i over cells, with errors on both and their covariance: chi2(R0, s) = sum_i (R_i - R0 - s L_i)^2 /
  (Var R_i - 2 s Cov(L_i, R_i) + s^2 Var L_i) (the effective-variance form), minimised numerically; errors from the inverse
  Hessian of chi2 / 2 at the minimum. **If chi2 / dof > 1 the errors of R0 and s are multiplied by sqrt(chi2 / dof)** (stated
  before any number; printed with and without).
- **Headline: joint fit, both samples' 18 cells, one R0 and one s.** Information: U alone (9 cells), V alone (9 cells), and a
  joint fit with one R0 and a slope per sample.
- R0 carries no a0; the footing enters only through the TP6-size reference (for the words) and the printed distances.

## 4. Words for R0 (per footing, on the joint fit)

- **RISE SURVIVES IN CLEAN PAIRS**: R0 >= 3 sigma(R0), and the companions-only twin (TWc) prints this word in at most 5 of 100
  skies AND in at most 1 of its first 20 skies.
- **NO RISE IN CLEAN PAIRS**: |R0| < 2 sigma(R0) AND |R0 - R_TP6,f| >= 2 sigma(R0).
- **UNDECIDED**: otherwise.
- **NO WORD (twin failed)** if TWc fails (section 5) or TWb or TWn fail; the rule's reading is printed beside.

## 5. Power and twins (mock skies; computed before any data rise of a cell is printed)

Twin skies: 100 per scenario, seeds 20261223500 + k, each scenario run on both samples with the same seeds, analysed exactly as
the data (the data's per-cell errors and weights, the H0 mean of the main skies as the reference), and fitted jointly.
Companions = DR4OF1's term (d) at its joint fit: a pair carries a companion if u_i < p_i, p_i = RUWE_max percentile rank in its
sample; a companion pair's orbital velocity is scaled by sqrt(1 + 0.26) and gets 0.100 km/s per axis added.

- **TWb boost plus companions** (TP6_canonical boost x companions, BCMP). Power = the fraction printing RISE SURVIVES. Pass:
  mean R0 within 1 mean sigma(R0) of the planted TP6 canonical rise.
- **TWc companions alone** (CMP). Pass: RISE SURVIVES in <= 5 of 100 and <= 1 of the first 20; mean R0 within 1 mean sigma(R0)
  of zero; mean s > 0 by at least 3 standard errors of the mean (SD(s) / 10).
- **TWn Newton** (H0 at the twin seeds). Pass: |mean R0| < 0.5 mean sigma(R0) and |mean s| < 0.5 mean sigma(s).
- **TWm mutated cell**: each TWn sky with cell r1g1 of sample V's rise R raised by 5 sqrt(Var R). Caught if its standardized
  residual from the joint fit is >= 3. Pass: caught in >= 90 of 100.
- **TWt TP6 alone** (TP6_canonical; information): R0 and s printed.
- The word frequencies (RISE SURVIVES / NO RISE / UNDECIDED, per footing) for TWb, TWc, TWn and TWt are printed and go into the
  result whatever they are. **If TWb prints RISE SURVIVES in fewer than 50 of 100 skies, the result says plainly that this
  test cannot decide whether a TP6-size boost is present**, and the data are still reported.
- Data cells with |standardized residual| >= 3 are printed (information; no refit).

## 6. Clean set (information, no word)

- Its L, M and rise (section 2 pooling, fixed data weights) per sample and combined (inverse-variance on the two rises).
- TP6 amplitude with a free flat offset (DR4SR1 form (i)): Delta_b = b + A S_b (S = mean(TP6_f) - mean(H0) in the clean set's
  skies) on the clean set's bins with >= 10 pairs, covariance = bootstrap (400) + C_N / 64 + C_S / 64; per sample and jointly
  (one A, an offset per sample), per footing.
- Printed distances, per footing: from zero, from the TP6-size rise, from the bare-law rise (both in this statistic, for the
  clean set's own pairs), for R0 and for the clean set's rise.

## 7. Second path for R0

`cp1_check.py`, separate code: two coarse bins per cell (0.3-2 and 2-30 kAU, one median each against the model median over the
same range), its own reference from the saved per-pair H0 mock vtilde of the 64 main skies, its own bootstrap (seed 4242, 300
resamples), and its own fit (scipy.optimize on the effective-variance chi2, errors from 300 bootstrap refits). Pass: joint R0
within 1 sigma(R0) of the main path's and its error within a factor 1.5.

## 8. What this cannot do (said now)

- L measures contamination only as far as contamination raises the close pool; a contaminant that acts only at wide
  separation (chance pairs at 30+ kAU in V, or companions whose effect grows strongly with s) can raise R at L = 0.
- The cells are not independent of each other's mocks (the same skies), and the fit assumes a straight line in L.
- V's close pairs are 0.6-8 arcsec apart; its clean set has no pair below 1 kAU. Q3 and Q4 are not used.
- The companion twin is one population model (DR4OF1's (d)); a companion population that also tracks faintness is not mocked.
- A planted TP6 boost is canonical only; the alt footing's word uses the same twin skies (alt TP6 is slightly larger).
- Statistical errors only.

## 9. Files and compute

`cp1_common.py`, `cp1_precount.py/.out/.json`, `cp1_skies.py` (skies), `cp1_run.py` (measurement, fits, twins, words),
`cp1_check.py` (second path); outputs `cp1_*.json/.out`; RESULT.md; DEPARTURES.md (append-only). Skies and per-pair arrays in the
session scratch, never in git. `caffeinate -i nice -n 17 python3 -I -B`, at most 6 workers, under 10 GB. No network, no new
data. Commits local, explicit paths: this file alone first, then code and outputs, then the result.
