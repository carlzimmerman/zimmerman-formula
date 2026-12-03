# DR4SC1 frozen criteria: why does gamma-hat scatter between sub-samples?

**Status: POST HOC, information only.** Written and committed alone, before any script of this lane exists and before any
number of this lane is computed. Later changes go only in an append-only `DEPARTURES.md`. Nothing here changes a registered
word: the 250 pc labels stay UNDECIDED on both footings and DR4CS1 stays UNDECIDED on both footings. Nothing is adopted.
kappa = 1/2 FITTED (the project's constant). The frozen fit's nuisance normalisation, which the pipeline's code also calls
kappa, is a different quantity; this lane calls it **the fit's normalisation** (symbol k_fit). The footings (canonical
a0 = 9.36e-11, alt a0 = 1.13e-10 m s^-2) are never pooled: every number is computed per footing. No network, no new data.

## 0. Disclosure (what was seen before freezing)

1. DR4UG1 (`closure_2026_12_03/DR4UG1_combined_gamma_empirical_error/`, RESULT.md, ug1_data.out, ug1_data.py, ug1_mocks.py,
   ug1_common.py): every per-subset Delta and sigma of families D (7 distance slices) and G (3 terciles of the fainter star's
   G), the family chi2, DL tau (D 0.107 / 0.068, G 0.102 / 0.073 canonical / alt), the mock-null chi2 means (D 5.3 on 6 dof,
   G 2.0 on 2 dof: Newton mocks under DR4UG1's sigma rule show no excess), the combinations and twins. Also read from
   ug1_result.json: sigma_fit and the mock SD for U, D_0_125, D_375_440 and G_0-G_2 (e.g. D_375_440 canonical sits on the
   grid floor 0.90 with sigma_fit 0.020 against a mock SD 0.062; G terciles sigma_fit 0.041-0.049 against SD 0.038-0.041).
2. DR4NF1 RESULT (distance slices +0.07, +0.25, +0.02, +0.24, +0.13, -0.10, +0.03; no measured covariate explains them),
   DR4BF1 (middle brightness third +0.27 at 250 pc, +0.16 in the shell), DR4TS1 (the scatter sets a floor tau / sqrt(K)).
3. DR4TR1 RESULT and code (tr1_core.py, tr1_gamma.py, tr1_corners.json): the central companion population gives gamma-hat
   +0.034 / +0.036 (250 pc) and +0.107 / +0.104 (shell) above companion-free Newton mocks; the HI corner +0.096 / +0.100 and
   +0.287 / +0.291; per-brightness-third model values (250 pc +0.040 / +0.033 / +0.029; shell +0.100 / +0.075 / +0.103).
4. The frozen pipeline's code (bin_medians, fit_gamma with the anchored normalisation, GRID 0.90-1.50 step 0.0025).
No number of this lane (any fit with the normalisation fixed, any re-weighted fit, any companion-mock value per distance
slice or per union G tercile, any sigma_fit / SD ratio by sub-sample size, any gamma-k_fit correlation) has been computed.

## 1. Data, families, observed extra variance

- Pairs: DR4UG1's union U (7,416 registered 250 pc pairs then 13,111 DR4CS1 shell pairs = 20,527), loaded with DR4UG1's
  `ug1_common` loaders (read-only import).
- Families judged: **D** (DR4UG1's 7 distance slices) and **G** (DR4UG1's union terciles of max(G1, G2)). Masks exactly as
  `ug1_common.masks`.
- Data fit: frozen `bin_medians` (boot 200) + `fit_gamma` on `GRID`, fit rng `default_rng(20261203)` per subset, so this
  lane's frozen data fits must equal DR4UG1's per-subset gamma-hat (identity check K0: exact; a failure goes to DEPARTURES and
  the lane continues).
- References: this lane's own conditioned Newton mocks (section 3), never DR4UG1's.
- For an estimator E and a truth X: m_i(E,X) = mean over the R mock skies of X of the E-fit gamma-hat on subset i;
  s_i(E,X) = their SD. Residual r_i = g_i^E(data) - m_i(E,X); sigma_i = max(sigma_fit_i^E(data), s_i(E,X)) (DR4UG1's rule).
  Family Q = sum w (r - mu_w)^2 with w = 1 / sigma^2; **tau2(E,X) = (Q - (n - 1)) / (S1 - S2 / S1), NOT truncated at zero**
  (so it can be negative). Analytic p from chi2(n - 1).
- **Observed extra variance**: tau2_obs = tau2(F, H0) (frozen estimator against Newton references), per family and footing.
  If tau2_obs <= 0 in a family-footing, shares there are NOT EVALUABLE.
- **Share explained** by (E,X): share = 1 - tau2(E,X) / tau2_obs (can exceed 1 or be negative).
  Error: sigma_share = sqrt(a^2 + b^2) / tau2_obs, with a = SD over the X skies of tau2 computed with each X sky as pseudo-data
  (frozen-or-E fit against leave-one-out m, s of the other X skies: the noise of a tau2 estimate when X is the truth) and
  b = bootstrap SD of tau2(E,X) over resampling the R skies (Monte Carlo error of m, s).
  Also printed: p_X = fraction of X skies (frozen fit, H0 references and SDs, DR4UG1's rule) whose family Q is >= the data's Q
  ("can X alone produce this much scatter").

## 2. Candidates (estimators E and truths X)

Estimators: **F** frozen fit; **K** frozen bin medians (same bootstrap) then the gamma fit with the normalisation **fixed** at
the full-union value k_fit(U) of the same sky / data and footing (chi2(g) = sum over the deep, non-anchor usable bins of
(d - k0 M_g)^2 / s^2 with the pipeline's combined s; sigma from Delta chi2 = 1 on GRID as the frozen fit; the same fallback as
fit_gamma when anchors are missing: all usable bins); **W** re-weighted fit: each subset's pairs get weights
w = p_U(cell) / p_i(cell) over 27 cells (union terciles of total mass M1 + M2, sep_kAU, and expected velocity signal-to-noise
vSNR = sqrt(G (M1 + M2) / s) / (4.74047 d/1000 sqrt((pmra_err1^2 + pmdec_err1^2 + pmra_err2^2 + pmdec_err2^2) / 2))), capped at
10; empty cells are lost (their union fraction printed); bin medians become weighted medians (midpoint-cumulative-weight
interpolation, equal to np.median for equal weights) and the bootstrap draws the same indices as the frozen one and takes the
weighted median of each resample; the rest of fit_gamma unchanged; **KW** both. U itself has weight 1 everywhere.
Identity checks (K0): W with unit weights equals F exactly (gamma-hat and sigma_fit) on the data's U and on one mock sky; my
re-implementation of fit_gamma used for K, run with the normalisation free, equals the frozen fit_gamma exactly.

Truths (conditioned mocks): **H0** Newton; **TP6_f** uniform slight boost gamma_inf 1.0725 / 1.0900 (DR4UG1's shape);
**T_f** uniform boost at the registered 250 pc size 1.1375 / 1.1575; **C** DR4TR1's central companion population; **HI**
DR4TR1's HI corner (tr1_corners.json). Companion skies are made with DR4TR1's `cond_sky` (read-only import; its companion cuts
7, 8, 12 stand-in, 13); planted boosts with DR4CS1's `conditioned_sky` and a patched `boost_of` in this process only.

Single candidates, per family and footing:
1. **Estimator** (a) uniform truth: max(share(F,TP6), share(F,T)); (b) normalisation fixed: share(K,H0). Judged separately.
2. **Companions**: max(share(F,C), share(F,HI)) (the same population variant must qualify in both families).
3. **Composition**: share(W,H0).
Combinations: every (E,X) pair with E in {F,K,W,KW} and X in {H0,TP6,T,C,HI}; best combination = the largest share among
all 20 pairs (look-elsewhere generous by construction; disclosed).

## 3. Mocks

R = 64 realisations. Realisation k draws its orbits / noise exactly as DR4UG1's `realisation` does but with own seeds:
250 pc 20261231000 + k, shell 20261231500 + k; selection rng [seed, 77, v] with v the hypothesis index; companion draws
rng [seed, 500 + v]. Every fit uses rng default_rng([20261231900 + k, v, mask index, footing index]) for its bootstrap (F, K, W,
KW share the same bootstrap draws within a sky). Fits per sky: U, the 7 D slices, the 3 G terciles, per footing (planted
boosts only on their own footing), all four estimators; on H0 and TP6 skies also the frozen fit on random subsets of U of
size 1,000, 2,000 and 3,000 (three fixed disjoint subsets of each size, drawn once from default_rng(20261231)). Part files
per realisation in a scratch directory (checkpoints); only compact aggregates enter git.

## 4. Information tables (no word)

- sigma_fit honesty: on H0 and TP6 skies, per subset (U 20,527; samples; D slices 1,510-3,646; G 6,842; random 1,000 / 2,000
  / 3,000): SD(gamma-hat) / median(sigma_fit), fraction with |g - m| / sigma_fit > 2, fraction of fits on the grid floor
  (0.90) or ceiling (1.50), fraction using the anchor fallback, SD of k_fit, and Pearson corr(gamma-hat, k_fit) over skies.
- The data: per subset gamma-hat (F), k_fit, gamma-hat with the normalisation fixed (K), re-weighted (W), and each minus its
  own H0 reference; corr(gamma-hat, k_fit) across the subsets of each family.
- Per-subset companion means m_i(F,C) and m_i(F,HI) minus m_i(F,H0).

## 5. Words (per footing; D and G families)

- **SCATTER EXPLAINED BY THE ESTIMATOR**: candidate 1(a) or 1(b) has share >= 2/3 in both D and G (the same sub-candidate).
- **SCATTER EXPLAINED BY COMPANIONS**: candidate 2 has share >= 2/3 in both D and G (same population variant).
- **SCATTER EXPLAINED BY COMPOSITION**: candidate 3 has share >= 2/3 in both D and G.
  (If more than one single candidate qualifies, every qualifying word is printed.)
- **SCATTER PARTLY EXPLAINED**: no single candidate qualifies, but some (E,X) pair has share >= 1/2 in both D and G.
- **SCATTER NOT EXPLAINED**: otherwise.
Point estimates decide; the share errors are printed beside them. If any twin below fails on a footing, that footing reads
**NO WORD (twin failed)** with the rule's word printed beside it as information.
If a candidate explains the scatter, the RESULT gives the honest error the combined gamma should carry: DR4UG1's headline
(iv) recomputed with tau_emp replaced by the largest residual family tau (truncated at 0) after that candidate, and the
reference shifted as the candidate implies (information only).

## 6. Twins (must bite; per footing, R = 64 skies as pseudo-data)

- **TW-A Newton with honest errors**: each H0 sky against leave-one-out H0 references and SDs (F estimator, DR4UG1's rule).
  PASS if in both D and G the analytic p < 0.05 in <= 10 % of skies AND |mean tau2| <= 0.25 tau2_obs.
  (Information: the same with sigma = sigma_fit alone.)
- **TW-B planted distance-dependent systematic**: DSYS_f = gamma_inf 1.25 (gamma_of_y shape on the footing's a0) on pairs in
  D slices 125-190, 250-310 and 375-440 pc (catalogue distance), Newton elsewhere. PASS if the D family's analytic p < 0.05
  in >= 80 % of skies AND the median over skies of share(F,DSYS) (leave-one-out DSYS references; tau2_obs replaced by that
  sky's own tau2(F,H0)) is >= 2/3 AND the median share(F,TP6) for the same pseudo-data is <= 1/3.
- **TW-C mutated sub-sample**: MUT_f = gamma_inf 1.40 on the 250-310 pc slice only. PASS if that slice's leave-one-out
  residual z (Delta_j minus the inverse-variance mean of the other six, over the combined error) is >= 3 and the largest of
  the seven in >= 80 % of skies.
- **Second path**: the frozen pipeline's command line (`--catalog`) on copies of the data's D_125_190 and G_1 subsets
  written to scratch. PASS if |CLI gamma-hat - fast gamma-hat| <= sigma_fit / 2 on both footings for both subsets.

## 7. Rules

No network; read-only outside this folder; the frozen pipeline only through its CLI on copies or through DR4CS1's harness
(its model cache is only read); never `dr4_release_day.sh` or DR4CS1's scoring command. Statistical and mock scatter only.
No line says the data confirm, support, rule out or close anything. kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays
ADOPTED. Adopts nothing.
