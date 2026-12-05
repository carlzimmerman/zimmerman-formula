# DR4PG2 frozen criteria: a per-pair companion likelihood from DR4TR1's forward model, in DR4PG1's estimator

Written and committed alone, before any code of this lane and before any velocity (mock or data) has entered any number of
this lane. **POST HOC with respect to the data velocities**: DR4PG1 (`closure_2026_12_04/DR4PG1_most_precise_gamma/`) already
fitted the same pairs, so every data table of this lane is POST HOC and says so. Information only. The registered Gaia DR4
wide-binary label stays UNDECIDED on both footings whatever this lane finds. kappa = 1/2 and 5.41 FITTED. Footings never
pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

Order: these criteria alone; then code (committed before any mock sky); then tables, mock skies, calibration lines K1-K6,
twins (a)-(d), the second path on mock skies and the forecast, committed with their outputs; then AT MOST ONE data run, and
only if every mock-sky line of section 7 passed (section 9); then RESULT.md. Any change after this commit goes to an
append-only `DEPARTURES.md` that says which numbers had been seen.

## 1. Why, and what is different from DR4PG1

DR4PG1 reached the information limit on Newton mock skies (+-0.008 in gamma on U+V) but gave NO WORD: on skies of Newtonian
pairs carrying DR4TR1's central companion population "C" its headline L2 read A_TP6 = +0.57 (3.3 sigma), and its L3 rung (one
isotropic Gaussian velocity kick, a free fraction per RUWE tercile) overcorrected to -2.5. Its stated remedy is the subject
here: replace the kick by the companion forward model itself, evaluated per pair.

## 2. Inputs (read only)

- Pairs, configuration and data exactly as DR4PG1 (`pg1_lib.setup`, which calls DR4FA2's `fa2_lib.load` / `transformed2` with
  their hash checks): samples U (0-250 pc) and V (250-500 pc), separations 0.3 <= s < 30 kAU, a pair enters a fit only if its
  vtilde < 6. Only the U+V row is fitted (U and V alone are not computed in this lane).
- DR4PG1's work tables, read only: the per-pair Newton density N_i (`TN`, 2,048 density skies, kernel h = 0.12 in
  x = ln vtilde), its cumulative table (`CZN`), its density skies (`D`, used as the Newton partner of the paired template skies
  of section 4). DR4PG1's star-type cells (5 equal-count bins of the fainter star's absolute magnitude) and nine distance
  slices.
- The forward model: `td1_lib.sky_cx` (DR4TD1; DR4TR1's companion draw, H4 photocentre wobble, RUWE proxy and vetoes f7 RUWE
  >= 1.4, f8 image-blending window, f13 resolved triple; pairs that fail are redrawn, orbit and companions, as the record's
  conditioned skies do), with DR4TR1's populations `tr1_core.pop_of`. Imported read only; nothing in those folders changes.
- The data's ruwe_max per pair (a configuration quantity; no velocity). No network; `dr4ea1/` is never read; nothing is written
  outside this folder; work files under `work/` (git-ignored).

## 3. The model (headline rung "LC")

Per pair i, observed x_i = ln vtilde_i and observed RUWE bin b_i (ruwe_max in 4 bins with edges 1.0127, 1.0386, 1.15; the
first two are DR4TR1's tercile edges). Companion state s: 0 (none), 1a (unresolved-or-resolved companion on star 1 only), 1b
(star 2 only), 2 (both). The likelihood is **conditional on the observed RUWE bin**:

  p_i(x | b_i) = (1 - eps) [ pi_0 N_i(x - mu_i) + pi_1 S_{i,b}(x - mu_i) + pi_2 B_{i,b}(x - mu_i) ] + eps floor(x),

with eps = 0.001 and the uniform-in-vtilde floor on [0, 6] (DR4PG1's), and

- N_i: DR4PG1's Newton density (no companion). The RUWE proxy's single-star noise is independent of the orbit, so the
  no-companion density does not depend on the RUWE bin.
- S_{i,b}, B_{i,b}: the density of x for pair i with a companion on exactly one star (1a and 1b pooled) and on both stars,
  **given the pair passed every veto and its ruwe_max fell in bin b**, from this lane's **table skies**: 2,048 per sample, the
  full forward model `sky_cx` run for every pair with its own distance, magnitudes, masses, orbit pool and noise, with the
  central population's shape (mu_P 5.03, sd_P 2.28, flat q on [0.1, 1], e uniform on [0, 0.9]) at fraction scale 1.5 (the
  bracket's top, chosen only so that every state is well sampled; the conditional density within a state does not depend on
  the fraction scale because the redraw is a per-pair rejection on the state's own properties). Histogram on DR4PG1's grid,
  Gaussian kernel h = 0.12, with shrinkage toward the same pair's all-bin density of that state: D_{s,b} = (H_{s,b} + m D_s) /
  (n_{s,b} + m), m = 16 pseudo-draws. The companion's added mass in the wide orbit, its light (blended magnitudes into the
  configuration), its photocentre motion (added proper motion), its RUWE and every veto enter through `sky_cx` itself.
- Weights: pi_s = w_s / sum w, with w_0 = n_i(0, b) r_0, w_1 = n_i(1a, b) r_1a + n_i(1b, b) r_1b, w_2 = n_i(2, b) r_2, where
  n_i(s, b) are the table skies' counts of passing draws of pair i in state s and bin b (plus one pseudo-draw spread by the
  pair's all-bin state frequencies), and r_s = prior_f(s) / prior_1.5(s) with prior_f(1a) = q1 (1 - q2), prior_f(1b) =
  (1 - q1) q2, prior_f(2) = q1 q2, prior_f(0) = (1 - q1)(1 - q2), q_j = min(frac(M_j) f, 1) st_j, frac = DR4TR1's
  frac(m, 1), st_j = the probability that star j's companion is dynamically allowed (a < s / 3) at the central shape, by a
  64-node quadrature in q. This makes P(state | pass, bin) exact in f up to the counts' noise. The relative mix of 1a and 1b
  inside S is the table population's (an approximation, stated).
- **Free population parameter**: the fraction scale f, flat prior on [0, 2.0]. The bracket spanned by DR4TR1's ten populations
  is f in [0.75, 1.5] at fixed shape; their combined mid-pool excess runs from 0.055 (LO corner) to 0.182 (HI corner), which at
  the central shape corresponds to f of about 0.7 to 1.6. The range [0, 2] contains every one of them in amount and also
  Newton (f = 0, no companions), which the calibration skies need. The period, mass-ratio and eccentricity shape is held at the
  central population (DR4TR1: they move the excess by at most 7 %); robustness to a wrong shape is line K6.
- mu_i = ln lambda_c(i) + delta_s(i) + ln(1 + A (b_{T,i} - 1)) exactly as DR4PG1's L2 (a free level per star-type cell, a free
  term per distance slice with one slice fixed at 0, the template amplitude A). The shift applies to all three components (an
  approximation for the companion states when A != 0; planted calibration skies carry no companions; the forecast skies of
  section 8 carry both and show its size).
- Template response b_{T,i} (changed from DR4PG1, whose median-ratio response is what its K1 shortfall on planted skies
  measured): the **score-matched shift** delta_i = sum_k [psi_i(x_T,k) - psi_i(x_N,k)] / sum_k [-psi_i'(x_N,k)], psi_i =
  N_i' / N_i, averaged over 4 fixed kernel jitters, over 1,024 paired skies per sample (DR4PG1's density seeds 0-1023 run once
  with no template, DR4PG1's own `D` skies, and once with template T inside the mock, same seeds; draws with either vtilde >= 6
  dropped); b_{T,i} = exp(delta_i). TP6 per footing at g_inf 1.0725 (canonical a0 = 9.36e-11 m/s^2) / 1.0900 (alt a0 =
  1.13e-10 m/s^2); BL = the bare law per footing (`td1_lib.template_factor`). Footings never pooled.
- Objective: DR4PG1's jitter-matched kernel likelihood (J = 16 fixed Gaussian jitters of width h per pair, fixed seed),
  maximised by Newton steps over (A, levels, slices, f) jointly with the analytic second derivatives (the f-derivatives of
  pi by central differences), f clipped to [0, 2]. Error: the sandwich H^-1 S H^-1; sigma_A its A entry.
- Rungs printed beside the headline (information): L0, L1, L2 = the same code with f fixed at 0 (DR4PG1's rungs with this
  lane's template response).

## 4. Estimands (DR4PG1's, unchanged)

Per footing, never pooled: gamma in the declared shape = 1 + A_TP6 (g_inf,TP6 - 1); the amplitudes A_TP6 and A_BL; for BL the
band-floor gamma 1 + 0.1614 A_BL (canonical) / 1 + 0.1917 A_BL (alt). Also printed: the fitted f, and the fraction of fitted
pairs carrying a companion in the model (mean pi_1 + pi_2), on mocks and (if run) on the data.

## 5. Mock skies (seeds disjoint from every earlier lane; base 41,000,000,000)

Per sample (U, V), joint skies pair U sky k with V sky k. Every calibration sky is drawn with `sky_cx` and a population, so
that every pair has a ruwe_max; "no companion" skies use DR4TR1's TW0 population (fraction 0: the RUWE proxy's single-star
noise only).

| family | population | template | skies |
|---|---|---|---|
| T (tables) | central shape, f = 1.5 | none | 2,048 |
| PT_<T> (paired template, for b_T) | none (DR4PG1's D seeds) | T | 1,024 per template |
| NR (Newton) | TW0 | none | 200 |
| P_<T> (planted) | TW0 | T at amplitude 1 | 100 per template |
| C | central C (f = 1) | none | 60 |
| HI, LO | DR4TR1's HI and LO corners | none | 30 each |
| TC_<T> (forecast) | central C | T at amplitude 1 | 30 per template |

The table skies and the calibration skies never share a seed.

## 6. The information limit

sigma_CR(A) at L2 exactly as DR4PG1 (Fisher matrix from I_i = integral N_i'^2 / N_i and the design at A = 0), with this
lane's b_T. K3 compares the headline's scatter on Newton skies with it.

## 7. Lines on mock skies (U+V, headline LC; per template TP6c, TP6a, BLc, BLa; all gate the words)

sigma-bar = mean reported sigma_A over the skies of that line.

- **K1** (DR4PG1's, unchanged): |mean A-hat| on the 200 NR skies <= 0.2 sigma-bar, and |mean A-hat - 1| on the 100 planted
  skies <= 0.2 sigma-bar.
- **K2** (unchanged): A-hat +- sigma_A covers the truth in 63-73 % of the NR skies and of the planted skies.
- **K3** (unchanged): |SD(A-hat over NR) / sigma_CR(L2) - 1| <= 0.25.
- **K4** (unchanged statistic): goodness of fit by the probability-integral transform u_i = CDF_i(x_i) of the fitted model
  (the mixture CDF: DR4PG1's histogram CDF for N_i and this lane's cumulative tables for S and B, with the floor), 10 equal
  bins in each of 6 groups (pool close / wide x tercile of log10 g_N), chi^2 against n_g / 10, 54 degrees of freedom; on the
  NR skies the fraction with p < 0.05 is at most 0.10.
- **K5** (new): on the 60 C skies (Newtonian pairs with the central companions) the estimator returns no signal:
  |mean A-hat| <= 1.0 sigma-bar ("bias within one error") and the interval covers 0 in a fraction inside the 99 % binomial
  band around 0.683 for 60 skies, [0.53, 0.84].
- **K6** (new): the same on the HI and LO corner skies separately (populations the fit does not contain exactly: each differs
  from the fitted shape in period mean, mass-ratio slope and eccentricity law, and HI's amount needs f near the top of the
  range): |mean A-hat| <= 1.0 sigma-bar and coverage of 0 in [0.46, 0.90] (99 % band for 30 skies), on each.

Twins (U+V; all gate):
- **(a)** planted: |mean A-hat - 1| <= 1 sigma-bar on the planted skies at LC.
- **(b)** companions only (the 60 C skies), now required to pass: |mean A-hat| <= 0.5 sigma-bar at LC and at most 10 % of
  skies read A-hat / sigma_A >= 2. What L2 returns on the same skies is printed (not gated).
- **(c)** DR4PG1's distance-dependent, acceleration-independent excess (every mock vtilde of NR skies 0-39 multiplied by
  1 + k_d d_i, k_d = 0.074 / (mean d of V pairs - mean d of U pairs)): mean paired change of A-hat within 0.3 sigma-bar at LC
  and at least 1 sigma-bar at L0.
- **(d)** a +5 % mass scale (every vtilde of NR skies 0-39 multiplied by 1.05^(-1/2)): mean paired change within 0.3
  sigma-bar at L1, L2 and LC.

**Second path** (a different numerical route to the same likelihood, in its own file, importing none of the main path's
fitting, interpolation or weight functions; it reads the same tables): the jitter average replaced by an 8-node Gauss-Hermite
quadrature over the kernel width h (exact in expectation where the main path samples), its own linear interpolation of the
tables, its own weight computation from the stored counts and stability tables, scipy L-BFGS-B with the bound 0 <= f <= 2
and its own analytic gradient, error by the sandwich with a finite-difference Hessian of that gradient.
- On mock skies (gates the data run), per template, on NR skies 0-39 and C skies 0-29 together (70 skies):
  |mean(A1 - A2)| <= 0.1 sigma-bar_1 and SD(A1 - A2) <= 0.3 sigma-bar_1.
- On the data (gates MEASURED only): |A1 - A2| <= 0.3 sigma_A,1.

## 8. Forecast (printed before any data run; U+V, LC, per footing)

Under companions (central C), the chance of a 3-sigma separation:
- Newton against TP6: on the TC_TP6 skies the fraction with A-hat / sigma_A >= 3; on the C skies the fraction with
  (1 - A-hat_TP6) / sigma_A >= 3.
- Newton against the band floor: on the TC_BL skies the fraction with A-hat_BL / sigma >= 3; on the C skies the fraction with
  (1 - A-hat_BL) / sigma >= 3; and in the declared shape, the fraction of C skies with (A_floor - A-hat_TP6) / sigma >= 3,
  A_floor = 0.1614 / 0.0725 (canonical), 0.1917 / 0.0900 (alt).
- Mean sigma_gamma under companions; the mean A-hat on the TC skies (how far the shift approximation moves A when a template
  and companions are both present; information).

## 9. The data run and the words

**If K1, K2, K3, K4, K5, K6, any twin or the second path's mock line fails for any template, there is NO data run at all** for
this lane (the task's stricter "step 2 passed in full"); the hand-back is NO WORD naming every failed line, with the mock
numbers. Otherwise ONE data run: every template, LC and the information rungs L0-L2, the goodness of fit, the second path.

**Goodness-of-fit line on the data (stated now, before the data run):** the K4 statistic on the data at LC has p >= 0.01.

Words per footing and estimand (gamma via TP6; A_BL), from U+V at LC:
- **MEASURED** when every line, twin and the second path (mock and data lines) passes for that template and footing and the
  data's goodness of fit has p >= 0.01: then and only then the value, its error, and its distance in sigma from Newton (gamma
  1), from TP6 (1.0725 / 1.09) and from the band floor (1.1614 / 1.1917) (for A_BL: from 0 and from 1).
- **NO WORD (reason)** otherwise, naming every failed line.

Any excess is given two readings at equal strength: a real boost; Newtonian pairs with contamination. Nothing is said to
confirm, support, rule out, close or prove anything. Every data table carries "POST HOC (the data velocities were seen by
DR4PG1)".

## 10. Compute

Chunked, atomic (write to a temporary name, then rename), deterministic (fixed seeds, fixed jitters), resumable (finished
chunks skipped on rerun), checkpointed on SIGTERM; at most 4 processes, each run as `caffeinate -i nice -n 17 python3 -I -B`;
total memory under 8 GB (tables memory-mapped, shared); `memory_pressure` read before each batch, go at 20 % free or more.
Budget about 8 hours of wall time: if the mock-sky stage cannot finish in it, the hand-back is NO WORD (COMPUTE) with what was
reached and the exact remaining job list.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
