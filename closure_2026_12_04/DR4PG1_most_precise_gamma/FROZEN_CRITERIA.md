# DR4PG1 frozen criteria: the most precise measurement of gamma on the Gaia DR4 pairs on disk

Written and committed alone, before any code, any mock sky or any number of this lane. POST HOC with respect to the Gaia DR4
release (2026-12-02); information only; it changes no registered label. The registered Gaia DR4 label stays UNDECIDED on both
footings. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Stage 0 (the
inventory of every gamma-type estimate in the record) is `INVENTORY.md` (d031824cb8).

Order: these criteria alone; then code; then mock skies, the bound, K1-K4, twins and the forecast, committed with outputs;
then ONE data run; then RESULT.md. Any change after this commit goes to an append-only `DEPARTURES.md` that says which
numbers had been seen.

## 1. Data and pairs (read only)

- Samples U (0-250 pc) and V (250-500 pc) exactly as the record loads them (`fa2_lib.load`, DR4FA2, imported read-only, with
  its hash checks). Pair configuration (separations, masses, distances, magnitudes, RUWE, error matrices) comes from
  `fa2_lib.transformed2(sample)` at a = 1, b = 0. Nothing is written under `real_research/data/`; `dr4ea1/` is never read.
- Pairs fitted: every pair with configuration separation 0.3 <= s < 30 kAU (close pool 0.3-2, wide pool 2-30). In the data and
  in every mock sky a pair enters that sky's fit only if its vtilde < 6 (the record's VTCAP).
- Three sample rows: U, V and U+V (one joint fit; a joint mock sky is U sky k with V sky k). **The headline row is U+V.**
- Configuration quantities used: x = ln vtilde (velocity: data or mock); log10 g_N = log10(G M_t / s^2) from the configuration;
  the fainter star's absolute magnitude (as `fa2_lib.quantities`); the configuration distance d; ruwe_max.

## 2. Estimands

- (i) gamma exactly as the registered pipeline defines it: the asymptotic velocity boost g_inf of the declared shape
  gamma(y) = 1 + (g_inf - 1) yE / (yE + y) (`wide_binary_pipeline.gamma_of_y`, applied to the true orbital velocity at the true
  3-D Newtonian acceleration, yE = y_extN(a0)), canonical a0 = 9.36e-11 m/s^2, alt 1.13e-10. TP6 is this shape at
  g_inf = 1.0725 (canonical) / 1.0900 (alt), so gamma = 1 + A_TP6 (g_inf,TP6 - 1) per footing: (i) and A_TP6 are one parameter,
  both printed.
- (ii) the amplitude A of each template T in {TP6, BL} per footing: the velocity factor is 1 + A (b_T - 1), where b_T is the
  template's velocity factor (TP6 as above; BL = `cs1_mocks.boost_of("H2_<footing>")`, the bare law, via `td1_lib.template_factor`).
  For BL the gamma at its reference point is the band floor: gamma_BL = 1 + A_BL x 0.1614 (canonical) / 0.1917 (alt).
- Footings are never pooled: every template is fitted per footing; the nuisance parameters are footing-free but are re-fitted in
  every fit.

## 3. The estimator (headline: rung L2)

Per pair i, the Newton distribution of x = ln vtilde conditioned on the pair is built from **2,048 Newton mock skies per sample**
(`td1_lib.sky_cx` with no companion and no template; this lane's seeds, disjoint from the record's): a histogram on a grid in x
from -7.0 to 2.2, step 0.02, smoothed with a Gaussian kernel of fixed width **h = 0.12** in x, giving the density N_i(x) and
its derivative. A uniform-in-vtilde floor on [0, 6] carries a fixed weight **eps = 0.001**.

Template response per pair: ln b_{T,i} = median over 256 paired skies (the first 256 density seeds, run once with no template
and once with template T inside the mock, same seeds) of ln(vtilde_T / vtilde_N).

Shift model: x_i is distributed as N_i(x - mu_i) with
mu_i = ln lambda_{c(i)} + ln(1 + delta_{s(i)}) + ln(1 + A (b_{T,i} - 1)).

Rungs (the ladder of what is assumed known):
- **L0** nothing free: lambda = 1, delta = 0; only A.
- **L1** a free level lambda_c per star-type cell c: 5 equal-count bins of the fainter star's absolute magnitude, edges from
  the U and V fitted pairs pooled (configuration only); delta = 0.
- **L2 (HEADLINE)** L1 plus a free acceleration-independent term delta_s per distance slice s: the record's nine slices
  0-100, 100-150, ..., 450-500 pc (configuration distance). One slice term is fixed at 0 in each fit (the levels and slices
  share one overall constant).
- **L3** L2 plus hidden companions: the density becomes (1 - eps - f_t) N_i + f_t C_i(v_c) + eps floor, with f_t free per
  RUWE tercile t (terciles of ruwe_max over the fitted pairs of the row) and one free kick v_c (km/s per axis, between 0.15 and
  2.0). C_i(v_c) is N_i's draws each given an isotropic 2-D Gaussian velocity kick of v_c per axis, converted to vtilde units
  with the pair's configuration velocity scale sqrt(G M_t / s), on 7 nodes v_c = 0.15, 0.25, 0.4, 0.6, 0.9, 1.35, 2.0 km/s
  (log-linear interpolation between nodes), smoothed as N_i.

Objective (jitter-matched kernel likelihood): O(theta) = sum_i (1/J) sum_j ln p_i(x_i + e_ij - mu_i(theta)), J = 16 fixed
Gaussian jitters e_ij of width h (fixed seed). Its estimating equation has zero mean when the data follow the model (the
jitter turns each observation into a draw from the kernel-smoothed density the tables hold), so smoothing does not bias A.
Maximised by Newton steps (L0-L2; at L3 the mixture fractions join the Newton step and v_c is profiled on [0.15, 2.0] by a
golden-section search in ln v_c). Error: the sandwich H^-1 S H^-1 with H the observed Hessian and S the sum of per-pair score
outer products; sigma_A is its A entry; the reported interval is A-hat +- sigma_A.

## 4. The information limit (Cramer-Rao bound)

At each rung, row and template: the Fisher matrix F = sum_i I_i grad(mu_i) grad(mu_i)^T at A = 0, lambda = 1, delta = 0, with
I_i = integral of N_i'^2 / N_i over the grid (location information of pair i's Newton density), and the bound
sigma_CR(A) = sqrt((F^-1)_AA). At L3 the bound is the expected Fisher matrix of the mixture model at the fiducial companion
population of the record (DR4JM1's fitted f = 0.019 / 0.039 / 0.128 per RUWE tercile and v_c = 0.57 km/s; these are record
numbers, not this lane's data), computed as the mean outer product of the per-pair scores over draws from the model (64 draws
per pair). Only the pair configuration and the Newton mock skies enter: no data velocity enters any bound. The bound is also
printed at kernel width h/2 (information). Gamma's bound is sigma_CR(A_TP6) x (g_inf,TP6 - 1).

## 5. Mock skies (all before the data run; seeds disjoint from every earlier lane)

Per sample: 2,048 density skies (D); 400 Newton calibration skies (N); 400 TP6 canonical (TP6c) and 400 TP6 alt (TP6a) skies
with the template inside the mock (amplitude 1); 200 BL canonical and 200 BL alt skies (amplitude 1); 60 companions-only
skies with the record's central companion population C (`td1_lib`'s population "C" from DR4TR1, its detector and vetoes).
Joint skies pair U sky k with V sky k.

## 6. Calibration lines (headline row U+V at L2; per template and footing; all gate the words)

- **K1** the mean of A-hat over the 400 Newton skies is within 0.2 sigma-bar of 0 (sigma-bar = mean reported sigma_A); and over
  the 400 skies with the template planted (TP6c / TP6a for TP6; the 200 BL skies for BL) within 0.2 sigma-bar of 1.
- **K2** the interval A-hat +- sigma_A covers the truth in 63-73 % of the Newton skies and of the planted skies.
- **K3** the scatter (SD) of A-hat over the Newton skies is within 25 % of sigma_CR at L2: |SD / sigma_CR - 1| <= 0.25. If not,
  the lane says the estimator is not the most precise one (or the bound is wrong) and the word is NO WORD.
- **K4** goodness of fit: the statistic is the probability-integral transform u_i = CDF_i(x_i - mu-hat_i) (the fitted model's
  CDF; at L0-L2 the unsmoothed histogram CDF with the floor) in 10 equal bins in each of 6 groups (pool close / wide x
  tercile of log10 g_N of the row's pairs): chi^2 against n_g / 10 per bin, 54 degrees of freedom, p from the chi^2
  distribution. On the Newton skies the fraction with p < 0.05 is at most 0.10.
- U and V rows and rungs L0, L1, L3 are printed beside the headline with the same lines, as information.

## 7. Twins (U+V; all gate the words)

- **(a)** planted template (TP6c, TP6a at gamma 1.0725 / 1.09; BL per footing): the mean A-hat at L2 is within 1 sigma-bar of 1.
- **(b)** companions-only skies (60 C skies): at L3 the mean A-hat is within 0.5 sigma-bar of 0 and at most 10 % of skies read
  A-hat / sigma_A >= 2. What L2 returns on the same skies is printed (not gated).
- **(c)** a planted distance-dependent, acceleration-independent excess: every mock vtilde of the Newton calibration skies 0-99
  multiplied by (1 + k_d d_i), with k_d fixed by the configuration so that the mean factor of the V pairs minus that of the U
  pairs is +0.074. Pass: the mean of the paired change of A-hat is within 0.3 sigma-bar at L2 and at least 1 sigma-bar at L0
  (the rung matters).
- **(d)** a wrong mass scale of +5 %: every mock vtilde of the Newton skies 0-99 multiplied by 1.05^(-1/2). Pass: the mean
  paired change of A-hat is within 0.3 sigma-bar at L1 and L2, and at L3 on skies 0-39.

## 8. Second path

An independently written estimator: a **binned** per-pair likelihood (each pair's 20 equal-probability bins of its own
unsmoothed Newton distribution; the probability of the observed bin under the shift mu_i from the histogram CDF; same L2
parameters; scipy BFGS; error from the numerical inverse Hessian), in its own file, not importing the main estimator. Pass on
the data (U+V, L2, each template): |A-hat_1 - A-hat_2| <= 0.3 sigma_A of the main path. Before the data run the SD of
A-hat_1 - A-hat_2 over 50 Newton skies is printed (information).

## 9. Forecast (printed before the data run, from the mock skies; per row U, V, U+V, per footing, at L2)

- Chance that the headline estimator separates Newton from TP6 at 3 sigma: on TP6-planted skies, the fraction with
  A-hat / sigma_A >= 3; on Newton skies, the fraction with (1 - A-hat) / sigma_A >= 3.
- Newton against the band floor (gamma 1.1614 / 1.1917): on BL-planted skies with the BL template, the fraction with
  A-hat_BL / sigma >= 3, and on Newton skies the fraction with (1 - A-hat_BL) / sigma >= 3; and in the declared shape, the
  fraction of Newton skies with (A-hat_TP6 + A_floor) / sigma >= 3 where A_floor = 0.1614 / 0.0725 (canonical),
  0.1917 / 0.0900 (alt) (shift of the Newton distribution; linearity checked by the TP6-planted skies).
- DR5: quoted from DR5F1 and the DR5 pre-registration (INVENTORY.md); no new DR5 number.

## 10. The one data run and the words

One run on the data: every row, rung and template; the bound beside each achieved error; goodness of fit; the second path.
Words per footing and estimand (gamma via TP6; A_BL), from the headline (U+V, L2):

- **MEASURED** when K1-K4, twins (a)-(d) and the second path all pass for that template and footing and the data's goodness of
  fit has p >= 0.01: the value, its error, and its distances in sigma from Newton (gamma 1), from TP6 (1.0725 / 1.09) and from
  the band floor (1.1614 / 1.1917) (for A_BL: from 0 and from 1).
- **NO WORD (reason)** otherwise.

No other word. Precision is not accuracy: a small error with a failed goodness of fit gets NO WORD. Two readings of any excess
are given at equal strength (a real boost; Newtonian pairs with contamination). Nothing is said to confirm, support, rule out,
close or prove anything.

## 11. Compute and files

At most 2 processes, nice 10, checkpointed parts under `work/` (git-ignored); more than 50 GB free on /. The record's
libraries (fa2_lib, td1_lib, tr1_core and what they import) are imported read-only.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
