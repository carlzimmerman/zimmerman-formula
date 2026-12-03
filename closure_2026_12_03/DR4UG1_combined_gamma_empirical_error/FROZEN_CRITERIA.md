# DR4UG1 frozen criteria: one combined gamma from all Gaia DR4 pairs, with an empirical error

**Status: POST HOC, information only.** Written and committed alone, before any script of this lane exists and before any
split, combined or leave-one-out number is computed. Later changes go only in an append-only `DEPARTURES.md`.
Nothing here changes a registered word: the 250 pc labels stay UNDECIDED on both footings and DR4CS1 stays UNDECIDED on
both footings. The combined number is never a registered result. Nothing is adopted. kappa = 1/2 FITTED. The footings
(canonical a0 = 9.36e-11, alt a0 = 1.13e-10 m s^-2) are never pooled: every number below is computed per footing.

## 0. Disclosure (what was seen before freezing)

Seen before this file was written:
1. The registered 250 pc result (7,416 pairs): gamma-hat 1.1375 canonical / 1.1575 alt, total error 0.0629 / 0.0572, UNDECIDED.
2. DR4CS1 (`closure_2026_12_03/DR4CS1_shell_250_500pc/RESULT.md`, 13,111 pairs at 250-500 pc): gamma-hat 1.0525 / 1.0450,
   total error 0.0365 / 0.0405 (alt b' variant 0.0374), conditioned Newton reference 0.9793 / 0.9788, UNDECIDED.
3. DR4NF1 (`closure_2026_12_03/DR4NF1_near_far_split/RESULT.md`): distance-slice deltas over 0-500 pc of +0.07, +0.25,
   +0.02, +0.24, +0.13, -0.10, +0.03 (canonical), chi2 16.3 / 10.0 on 5 dof, near/far halves, matching recipes.
No sky-region, magnitude, RUWE-tercile or angular-separation split of the union, and no combination of the two samples,
has been computed by this lane or (to this lane's knowledge) any other. The distance family is therefore known to scatter
before freezing; the other four families are not. This is a look-elsewhere-free statement only for those four.

## 1. Data, fit and references (read-only; no network, no new data)

- Pairs: the 7,416 registered 250 pc pairs (`dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv`)
  and the 13,111 DR4CS1 shell pairs (DR4CS1's augmented catalogue and its unsealed velocity file, read as DR4NF1 reads
  them). Union U = 20,527 pairs. Each pair belongs to exactly one sample.
- Fit (fast path, used for every subset): the frozen pipeline's `bin_medians` (boot 200) + `fit_gamma` on its `GRID`,
  called through DR4CS1's harness `gamma_fit` (the route DR4NF1 checked against the frozen CLI), data fit rng seed 20261203.
  Identity check: the harness on the full 250 pc catalogue and on the full shell must reproduce the registered gamma-hat
  (1.1375 / 1.1575 and 1.0525 / 1.0450) to 1e-4; if not, that is recorded in DEPARTURES and the lane continues.
- Conditioned Newton reference for every subset: DR4CS1's `conditioned_sky` (H0, perspective on, builder cuts redrawn),
  250 pc pairs with distance window (0, 250) pc and shell pairs with (250, 500) pc, each from its own star errors; a mock
  union sky is the concatenation of the two samples' mock skies, so a subset spanning both samples gets one reference
  from the same mask on the mock union. R = 64 realisations, own seeds: realisation k uses seed 20261205000 + k (250 pc),
  20261205500 + k (shell), fit rng 20261205900 + k. ref_i = mean H0 gamma-hat on subset i; SD_i = its SD over R.
- Delta_i = gamma-hat_i(data) - ref_i. Per-subset error sigma_i = max(sigma_fit_i, SD_i) (DR4NF1's rule).

## 2. Split families (all edges computed on U from non-velocity columns before any velocity is read in this lane)

- D (distance, DR4NF1's slices, 7): 0-125, 125-190, 190-250, 250-310, 310-375, 375-440, 440-500 pc.
- S (sky, 8 equal-count Galactic regions): split U at the median of b into two hemispheres; inside each hemisphere split at
  the 25/50/75 % quantiles of l (deg, 0-360) into four longitude ranges. Region ids 0-3 = b >= median, l ascending; 4-7 =
  b < median, l ascending.
- G (magnitude, 3): terciles of the fainter star's G, max(G1, G2), on U.
- W (RUWE, 3): terciles of max(ruwe1, ruwe2) on U (ruwe from each sample's stage_A extract).
- A (angular separation, 3): terciles of theta = 1000 sep_kAU / d_pc (arcsec) on U.

Per family (subsets disjoint): inverse-variance mean mu_w with weights 1/sigma_i^2; chi2 = sum (Delta_i - mu_w)^2 / sigma_i^2
on n - 1 dof; analytic p; mock-null p = fraction of the R H0 mock unions whose same chi2 (mock Delta against the same
refs, same sigma rule with the mock's own sigma_fit) is >= the data chi2; DerSimonian-Laird tau^2 = max(0, (chi2 - (n-1)) /
(S1 - S2/S1)), S1 = sum w, S2 = sum w^2. tau = sqrt(tau^2) is the family's extra scatter.
Word per family and footing: **SCATTER EXCEEDS ERRORS** if analytic p < 0.05 AND mock-null p < 0.05; else **SCATTER WITHIN
ERRORS**.
tau_emp (per footing) = the largest family tau of the five (conservative; it is not shrunk with sample size). The Birge
ratio sqrt(chi2/dof) of each family is printed beside it.

## 3. The four combinations (per footing, as Delta = gamma-hat minus the Newton reference)

- (i) Two registered samples as two independent measurements: Delta_250 = 1.1375 / 1.1575 minus the 250 pc sample's own
  conditioned reference (this lane's mocks), error 0.0629 / 0.0572; Delta_shell = 1.0525 - 0.9793 / 1.0450 - 0.9788
  (DR4CS1's registered reference), error 0.0365 / 0.0405. Inverse-variance mean and error.
- (ii) As (i) with tau_emp^2 added to each sample's variance.
- (iii) One fit on U: gamma-hat(U) minus the mock-union reference, error max(sigma_fit, SD) (statistical only).
- (iv) Random-effects over the 8 sky regions: mean with weights 1/(sigma_i^2 + tau_emp^2); error sqrt(1 / sum weights).
  Printed beside it: (iv-DL) the same with the sky family's own DL tau^2, and (iv-HK) the Hartung-Knapp error.

**Headline = (iv).** Reason, fixed now: it uses every pair; each region carries its own conditioned reference; the sky
partition is the only family not chosen on any property seen in the data (D was seen; G, W, A are tied to measurement
quality and may carry a real trend rather than scatter); and its error carries the largest empirical scatter found in any
family, so it is not smaller than what the sub-sample scatter allows. (i), (ii), (iii) are printed beside it.

## 4. Distances and words for the headline (per footing)

Delta_hat, sigma_hat from (iv). Targets in Delta space (target gamma minus 1): slight-boost ceiling 0.0725 / 0.0900;
registered 250 pc value Delta_250 (as in (i)); bare-law band 0.1614-0.1814 canonical / 0.1917-0.2267 alt (distance to the
nearer edge, zero inside). Printed beside them: the recovered-scale targets from planted mocks (T' - ref for the 250 pc
size, TP6' - ref for the ceiling, gamma_inf 1.0725 / 1.0900) because a planted gamma_inf is recovered about 0.02 low.
Words:
- **ABOVE NEWTON**: Delta_hat / sigma_hat >= 3.
- **CONSISTENT WITH NEWTON**: |Delta_hat| / sigma_hat < 2 AND (Delta_250 - Delta_hat) / sigma_hat >= 2.
- **UNDECIDED** otherwise.

## 5. Leave-one-out

The headline recomputed with each sky region left out (8 rows, tau_emp unchanged), and (iii) recomputed on U minus each
distance slice (7 rows, its own mock reference). The range of each is printed. A piece "drives" the headline if removing
it moves Delta_hat by more than sigma_hat / 2 (printed, no word).

## 6. Power

With sigma_i(N) = s1 / sqrt(N_i) (s1 fitted from the regions' sigma_i and sizes) and tau_emp not shrinking, the
combination of K equal regions of a sample of N pairs has sigma^2 = s1^2 / N + tau_emp^2 / K. Printed: N needed for
sigma <= (ceiling Delta) / 3 at K = 8 and K = 32; whether any N suffices at K = 8; and N under statistical-only scaling of
(iii). Context lines from DR4JM1 and the DR5 pre-registration are quoted, not recomputed.

## 7. Twins (on mock unions; must bite)

- T1 uniform boost: planted T (gamma_inf 1.1375 / 1.1575, DR4CS1's `boost_of`) on both samples. PASS if the sky family
  reads SCATTER EXCEEDS ERRORS in <= 10 % of realisations AND |mean (iv) Delta - mean (iii) Delta| <= 0.02.
- T2 Newton sky: H0. PASS if (iv) reads |Delta| / sigma < 2 in >= 90 % of realisations and ABOVE NEWTON in <= 2 %.
- T3 sky-dependent systematic: gamma_inf 1.25 (shape of `gamma_of_y` on the footing's a0) planted in regions 0-3 (b >=
  median), Newton in 4-7 (an amplitude of the size the distance scatter suggests). PASS if the sky family reads SCATTER
  EXCEEDS ERRORS in >= 80 %.
- T4 mutated region: gamma_inf 1.40 planted in region 0 only. PASS if region 0's leave-one-out residual (Delta_0 minus the
  mean of the other seven, over its combined error) is >= 3 and is the largest of the eight in >= 80 %.
Twins on the fast path, mock seeds as in section 1 (each hypothesis its own selection stream).
Second path: the frozen pipeline's command line (`--catalog`) on copies of each sky region's catalogue and of U written to
scratch; the headline recomputed with the CLI gamma-hats and the same refs and tau_emp. PASS if it agrees with the fast
headline within sigma_hat / 2 on both footings.

## 8. Rules

No network; read-only outside this folder; the frozen pipeline only through its CLI on copies or through the harness;
never `dr4_release_day.sh` or DR4CS1's scoring command. Statistical and empirical-scatter errors only; no sigma_sys
beyond what (i)/(ii) carry from the registered totals. No line says data confirm, support, rule out or close anything.
