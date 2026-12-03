# DR4BF1 frozen criteria: bright versus faint Gaia DR4 wide-binary pairs

**POST HOC, information only.** No registered word changes: the 250 pc labels and DR4CS1 stay UNDECIDED on both footings.
Nothing is adopted. kappa = 1/2 FITTED. Canonical (a0 9.36e-11) and alt (a0 1.13e-10) footings are never pooled.
Statistical errors only. No line written by this lane says data confirm, support, rule out or close anything.
This file is committed alone, before any group of this lane is fitted. Later changes go in an append-only DEPARTURES.md.

## 0. Disclosure (what was seen before freezing)

The following results were read before this file was written: DR4RV1 (velocity scale 1.015 +- 0.015 for pairs with two
precise radial velocities against 1.082 +- 0.005 over all 23,308 pairs and 1.116 +- 0.007 for pairs without them),
DR4UG1 (union fainter-star-G terciles of all 20,527 pairs: middle tercile high, +0.22 / +0.19; the other two +0.0 to
+0.07; that family's scatter exceeds its errors), DR4OF1 (after its nuisance model the excess still grows toward faint,
red, low-mass pairs), DR4NF1 (near/far split) and DR4SX1 (r_b at 0.3-2 kAU). So the union apparent-magnitude pattern is
already known in outline; the per-sample terciles, the absolute-magnitude terciles, the two slopes and the bright-third
headline below are not.

## 1. Samples and groups (edges from the magnitude column alone, before any fit)

- Samples: the registered 250 pc catalogue (7,416 pairs) and the DR4CS1 shell catalogue at 250-500 pc (13,111 pairs),
  loaded exactly as DR4UG1's `ug1_common.load` (read-only import).
- Apparent family "A": per sample, terciles (equal count, `np.quantile` at 1/3 and 2/3, `np.digitize`) of
  Gfaint = max(phot_g_mean_mag1, phot_g_mean_mag2). A_0 = brightest third, A_2 = faintest.
- Absolute family "M": per sample, terciles of MGfaint = Gfaint - 5 log10(d_pc / 10) (no extinction; the fainter star of a
  pair is the same star in G and M_G since both stars share d). M_0 = brightest (most massive), M_2 = faintest.
- The edges are printed by the first step of the data script before any fit, and recorded in the result json.

## 2. Per-group quantities (frozen pipeline maths via DR4CS1's harness, read-only)

- gamma-hat per footing (harness `gamma_fit`, fit rng seeded 20261203 per fit, as DR4UG1).
- Reference: that group's own conditioned Newton mock skies (DR4CS1's `conditioned_sky`, H0, the group's own pairs;
  R = 64 realisations, seeds 20261209000 + k (250 pc) and 20261209500 + k (shell), fit rng 20261209900 + k).
  Delta = gamma-hat - mean mock gamma; sigma = max(sigma_fit, SD of mock gamma).
- r_b: DP8's registered seven-bin statistic at 2-30 kAU (harness `rb_stat`) per group; its Newton reference is the mean
  per-bin mock r_b of the same group (H0); excess per bin = data - mock mean, error = data bin sigma. Weighted mean
  excess over the seven bins. Rise = weighted least-squares slope of the per-bin excess against log10 of the bin centre
  (kAU), with its error.
- The 0.3-2 kAU bins from DR4SX1's sample are NOT run in this lane (55-minute budget); this is stated in the result as
  not done.

## 3. Headline (per footing)

- H_250 = Delta of A_0 in the 250 pc sample; H_shell = Delta of A_0 in the shell; H_comb = their inverse-variance mean
  (two independent measurements; footings never pooled).
- Sigma distances of each from: Newton (0); the slight-boost ceiling (0.0725 canonical / 0.0900 alt); the registered
  250 pc value (0.1375 / 0.1575); the bare-law band (0.1614-0.1814 / 0.1917-0.2267; 0 inside the band). All targets in
  Delta space as target minus 1.
- Words for H_comb per footing:
  - **BRIGHT PAIRS ABOVE NEWTON**: H_comb / sigma >= 3.
  - **BRIGHT PAIRS AT NEWTON**: |H_comb| / sigma < 2 AND (0.1375 or 0.1575 - H_comb) / sigma >= 2.
  - else **UNDECIDED**.
  The same rule is printed for H_250 and H_shell as information.

## 4. Trend (per footing)

- Points: the six apparent-family groups (3 per sample), x = median Gfaint of the group, y = Delta, error sigma.
  Weighted least-squares slope b_A and error. Likewise the six absolute-family groups, x = median MGfaint: b_M.
  The six points of each family are independent (terciles partition each sample; the samples are disjoint).
- Word on b_A: **EXCESS TRACKS BRIGHTNESS** if |b_A| / err >= 3; **NO TREND** if < 2; else **UNDECIDED**. The same rule
  on b_M is printed as "EXCESS TRACKS ABSOLUTE MAGNITUDE / NO TREND / UNDECIDED".
- Which carries the trend: at fixed apparent G the shell pairs are about 1.5 mag brighter in M_G than the 250 pc pairs, so
  the two samples line up on only one axis. The axis whose single line has the lower chi2 carries the trend if the
  chi2 difference is >= 4; else "CANNOT TELL". Printed with both chi2 values.

## 5. Twins (mock skies, R = 64, same seeds; per footing)

- TW1 planted uniform boost (the pipeline's declared shape at 1.1375 / 1.1575 on every pair): reads the same in all three
  groups: PASS if |b_A| / err < 2 in >= 85 % of realisations and the mean Deltas of the three A groups of each sample
  agree within 0.03.
- TW2 planted faint-only excess (gamma_inf 1.25, same shape, only on A_2 pairs; Newton elsewhere): recovered as a trend:
  PASS if b_A / err >= 3 (excess rising toward faint) in >= 80 %.
- TW3 mutated group (gamma_inf 1.40 only on A_0 of each sample): caught: PASS if A_0's Delta sits >= 3 sigma above the
  inverse-variance mean of A_1 and A_2 (sigma combined in quadrature) in >= 80 % of realisation-samples.
- Newton null (H0) for the headline: |H_comb| / sigma < 2 in >= 90 % (information on calibration).
- A failed twin is reported as failed; the word stands and the failure is a caveat.

## 6. Second path

The frozen pipeline's command line (`prep_2026/gaia_dr4_prep/wide_binary_pipeline.py --catalog`) on copies of the A_0
groups (and the A_2 groups for contrast) written to the scratch directory, at most 3 at a time. PASS if the CLI's
gamma-hat minus the same mock reference lies within sigma / 2 of the fast path's Delta for each A_0 group and footing.

## 7. Compute and files

`caffeinate -i nice -n 17 python3 -I -B`, at most 4 worker processes. Mock part files and CLI copies in the scratch
directory (not committed). Committed: this file, the scripts, compact .out and .json outputs, DEPARTURES.md if any,
RESULT.md. Repo-relative paths only.

kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.
