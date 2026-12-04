# DR4ERR1 frozen criteria: are the DR4 errors understated, and does that carry the far sample's rise?

**POST HOC, not blind. Information only.** DR4ZX1's per-sample R0 (U +0.0016 +- 0.0110, V +0.0422 +- 0.0114), DR4NZ1's
parallax-difference width on the registered 7,416 pairs (1.073 +- 0.015) and its proper-motion inflation scan on U, and the
existing H0_f1.3 skies of ASX1 were known before this file was written. Nothing here changes a registered label: the
registered DR4 wide-binary labels stay UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6
and P9 stay ADOPTED. Nothing is adopted. No sentence written by this lane may say that data confirm, support, rule out or
close anything.

Written before any script of this lane exists and before any z value, f value or reference sky of this lane is computed.
Before writing it, only row counts, column names and the code of the earlier lanes were read. Committed alone.

## 0. Inputs (read-only; no network; nothing fetched)

- Sample U: `real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv` (23,524 pairs, d < 250 pc).
- Sample V: `_external_data/dr4zx1_inputs/asx1_sample_V_copy.csv` (27,418 pairs, 250-500 pc). sha256 checked against
  DR4ZX1's `INPUTS_SHA256.txt` before use.
- Per-star parallax, proper motions, their errors and correlations, G: read through ASX1's `load_sample` (imported
  unchanged): U from `real_research/data/widebinaries/dr4_extract/stage_A.npz` (read-only, the live extract; nothing is
  written there), V from `real_research/data/widebinaries/dr4cs1_shell/side/.../dr4_extract/stage_A.npz`; parallax-pm
  correlations from the `stage_G_corr_primary.npz` beside each.
- Q score: DR4ZX1's `Q_score` (mean rank of astrometric_excess_noise, ipd_gof_harmonic_amplitude, RUWE max, inside each of its
  12 separation bins) from `_external_data/dr4zx1_inputs/asx1_t2b_asa.fits` and the catalogues' `ruwe_max`.
- Existing Newton skies `_external_data/dr4zx1_inputs/asx1_skies_[UV].npz` (H0 and H0_f1.3 arrays) are read only for the
  identity checks K2 / K3. All new skies are built by this lane; if saved, they go under `_external_data/dr4err1_inputs/`
  (never in git).
- c from DR4TR1 via DR4ZX1's `companion_c` (central c_U = 0.265, c_V = 0.124; population range for the systematic).
- Not touched: DR4PZ1's folder and inputs, `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/`,
  `_external_data/sb1_dr4/`, `project_apeiron`.

## 1. The pair selection's truncation of the parallax difference

Two cuts of pair selection act on the parallax difference (frozen builder, `build_catalog.py` stage C l. 163-171 and stage G
l. 334; the same conditions are DR4SX1's `cut_ok` and ASX1's `cut_ok_shell`):
- stage C: |p1 - p2| / hypot(e1, e2) < 6 if theta < 4 arcsec, < 3 otherwise;
- "plx consistency": |1000/p1 - 1000/p2| < min(4 sd, 8 pc), sd = hypot(1000 e1/p1^2, 1000 e2/p2^2).

With z = (p1 - p2) / hypot(e1, e2) (stated errors e), each pair's acceptance is |z| < T_i with
T_i = min( Zc_i , min(4 sd_i, 8) p1 p2 / (1000 hypot(e1, e2)) ), Zc_i = 6 (theta < 4") or 3.
p1 p2 and sd are taken at the observed values; the error of that is second order in (p1 - p2)/p (below 1e-3 here).
The parallax S/N >= 40 and distance-window cuts act on the mean parallax and are not treated as truncation (stated).
The true parallax difference of a bound pair (line-of-sight depth <~ s) is below 2e-3 mas and is neglected (mean of z = 0).

K0: every catalogue pair must satisfy |z_i| < T_i. Violations are counted and printed; if any, they are excluded from Q1
with a departure.

## 2. Q1: the error-understatement factor f from the pairs themselves

Estimators (stated errors multiplied by f are the true errors):
- **M1 (primary, truncated Gaussian):** z_i ~ N(0, f^2) truncated to (-T_i, T_i). Maximum likelihood,
  lnL = sum[-ln f - z_i^2 / (2 f^2) - ln(2 Phi(T_i / f) - 1)]. sigma_f from the numerical second derivative of lnL. For "all
  pairs" of each sample also a 200-draw pair bootstrap (seed 20261260000 + sample index); the larger of the two errors is the
  quoted one.
- **M2 (core plus tail, information):** (1 - eps) N(0, f_c^2) + eps N(0, f_t^2), each truncated and normalised on (-T_i, T_i);
  f_t in [f_c, 20], eps in [0, 0.5]. Report f_c, eps, f_t and f_eff = sqrt((1 - eps) f_c^2 + eps f_t^2).
- **M3 (per-star f(G), used for Q3):** per-star G bins = quintiles of the sample's 2n per-star G values (all pairs of the
  sample); one f_k per bin; Var(z_i) = (f_k(1)^2 e1^2 + f_k(2)^2 e2^2) / (e1^2 + e2^2); truncated-Gaussian ML in 5
  parameters, covariance from the numerical Hessian. Fitted per sample (U's f(G) for U, V's for V).
- Also printed for each split (information, no truncation correction): robust width 1.4826 MAD and fraction |z| < 1.

Splits (M1 on each, per sample, and U + V as information): all pairs; fainter star's G (quintiles of the sample);
angular separation theta (quintiles of the sample); DR4ZX1's Q quintiles (labels exactly as DR4ZX1 makes them, pairs at
0.3-30 kAU; the cleanest quintile Q1 reported separately and prominently); separation pool close 0.3-2 / wide 2-30 kAU
(plus "outside 0.3-30" as information); the PM-to-parallax error ratio (terciles of
hypot(pmra_e1, pmdec_e1, pmra_e2, pmdec_e2) / hypot(e1, e2) / sqrt(2)) for check A2 below.

## 3. Q2: how large is the noise?

For each of DR4ZX1's 12 bins (0.3, 0.5, 0.75, 1, 1.5, 2, 3, 5, 7, 10, 15, 20, 30 kAU) and each sample, over pairs with
vtilde < 6 (VTCAP): noise fraction F_b = sum_i sigma_vt,i^2 / sum_i vt_i^2, with
sigma_vt,i^2 = (4.74047 d_i / 1000)^2 (pmra_e1^2 + pmdec_e1^2 + pmra_e2^2 + pmdec_e2^2) / v_c,i^2 and v_c,i = v_perp_i / vt_i
(catalogue v_perp_kms, vtilde as ingested by the pipeline). Also the median sigma_vt,i and median vt_i per bin, and F_b at the
measured f(G) (information). What the mocks assume is stated from the code (DR4SX1 `mock_x`, `conditioned_sky`).

## 4. Q3: the reference rebuilt with the errors multiplied by f

Sky builder: ASX1's / DR4SX1's machinery imported unchanged (`base_draws(SEED_SKY[t] + k)`, k = 0..63, selection
`default_rng([SEED_SKY[t] + k, 77, 0])`, hypothesis H0: thermal orbits, perspective on, conditioning on the applied cuts with
the STATED errors, as the builder does). One change, in a lane copy of `mock_x` (and of `conditioned_sky`, to return the
mock parallaxes): each star's noise vector (L z) is multiplied componentwise by (fplx_star, fpm_star, fpm_star), per star
instead of one number per sky. Same seeds for every variant, so the variants are paired.

Frozen variant list (both samples unless stated):
- V1: f = 1 (must reproduce the existing Delta; K1, K2);
- V2: f(G) from M3, PM only (each star's PM noise x f_k of its own G bin; parallax noise x 1) -- the **measured f**;
- V3: f(G) + 1 sigma (each f_k + sigma_k), PM only -- the **+1 sigma end**;
- V4, V5, V6: uniform f = 1.2, 1.5, 2.0, PM only (scan);
- V2p (information): f(G) on parallax and PM;
- Q4 scan (V only, PM only, uniform): f = 1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0.

Measurement for each variant exactly as DR4ZX1: r_b per (label, bin) on the 12 bins with model medians from
`extended_model("thermal")`; Delta = r_b - mean of the 64 skies; sigma = sqrt(boot^2 + SD_sky^2 / 64), DR4ZX1's bootstrap
with its seed tags; pools C (0.3-2), W (2-30), L (0.3-30), R = W - C, inverse-variance weights.
Reported per sample and variant: unstratified L and R; unstratified R - cL; **R0 per sample on DR4ZX1's Q strata**
(`r0_of` over the 5 strata, sigma = stat (+) c-range systematic; this is the quantity of the words); R0 for U + V (10 cells).

## 5. Q4: the inverse

From the Q4 scan, f_need = the uniform PM factor at which V's strata R0 equals U's strata R0 at U's measured f(G) (V2),
by linear interpolation between scan points (and, information, the f at which V's R0 = 0, and at which it equals U's R0 at
f = 1). "Allowed by Q1" means f_need <= f_V(all, M1) + 2 sigma. Also stated against the largest f_k + 2 sigma_k of V's
f(G), against M2's f_eff, and against the f of V's dirtiest Q quintile.

## 6. The key assumption and its check

Assumption, stated plainly: the understatement measured in parallax (f from z) is applied to the proper motions, because
both come from one astrometric solution. Nothing in this lane measures the proper-motion understatement directly.
- A1 (the direct check the brief proposed): a z statistic for the proper-motion difference in the close pool after
  removing the expected orbital motion. Expected to be NOT FEASIBLE: the orbital motion of each pair is unknown (only its
  distribution), and in the close pool it is many times the stated error. The lane prints the median ratio of the circular
  orbital proper-motion scale v_c / (4.74047 d) to the stated sigma(Delta mu) per component in the close pool, per sample; if
  that ratio is above 10, A1 is declared not feasible (a 1 % error on the orbital distribution then outweighs a factor 2 in
  the noise), and no f_pm is quoted.
- A2 (indirect, information): M1 f in terciles of the PM-to-parallax error ratio. If the understatement were a property of
  the parallax alone, nothing ties it to that ratio; this only shows whether f moves with it. It does not test the
  assumption.

## 7. Words (identical on both footings: R0 carries no a0)

Let R0_V(Vx), R0_U(Vx), sigma_V, sigma_U be the strata R0 and its total sigma at variant Vx. Evaluated in this order:
- **NO WORD** if any of TEa, TEb, TEc misses its pass mark (the rule's word is still printed beside it).
- For V:
  - **ERROR CALIBRATION CARRIES THE FAR SAMPLE'S RISE**: |R0_V(V2) - R0_U(V2)| < hypot(sigma_V, sigma_U) and
    |R0_V(V2)| < sigma_V(V2);
  - **ERROR CALIBRATION CARRIES PART OF IT**: R0_V(V2) <= (2/3) R0_V(V1) and |R0_V(V2) - R0_U(V2)| >= hypot(sigma_V, sigma_U);
  - **ERROR CALIBRATION DOES NOT CARRY IT**: R0_V(V2) > (2/3) R0_V(V1) and R0_V(V3) > (2/3) R0_V(V1);
  - otherwise **UNDECIDED (between the words)**.
- For U + V (R0 over the 10 cells): CARRIES if |R0_UV(V2)| < sigma_UV(V2) and the V-U condition above holds; CARRIES PART if
  R0_UV(V2) <= (2/3) R0_UV(V1) and |R0_UV(V2)| >= sigma_UV(V2); DOES NOT CARRY if R0_UV falls by less than a third at V2 and
  at V3; otherwise UNDECIDED.

## 8. Twins (pass marks first; 10 seeds each; pass = 8 of 10)

Mock-data skies are V's conditioned Newton skies built by the lane's mock at twin seeds 20261250000 + 1000 j + i (never a
reference seed), measured with the same bootstrap and strata (the real pairs' Q labels) against references of 64 skies.
- **TEa** (planted f = 1.3): true noise = stated x 1.3 on parallax and both PM components of both stars; conditioning with the
  stated errors. Per seed pass = (i) M1 f on the mock's own z (T_i from the mock's parallaxes) within 2 sigma of 1.3
  ("within its error" read as 2 sigma, because with 1 sigma an unbiased estimator passes only 68 % of seeds and 8 of 10
  would fail by design), and (ii) R0_V against a reference rebuilt with the mock's own M3 f(G) on PM (the primary V2 recipe)
  within 2 sigma_stat of 0. Aggregate (also required): the mean over seeds of R0_V against the f = 1 reference lies within
  2 SE (SD / sqrt 10) of the expected planted value E, and E > 0, where E = R0_V of the mean of 64 f = 1.3 (all components)
  skies read as data against the f = 1 reference.
- **TEb** (f = 1): per seed (i) M1 f within 2 sigma of 1 after the truncation correction and (ii) R0_V against the f = 1
  reference within 2 sigma_stat of 0.
- **TEc** (mutant, deflated): f = 1 mock data; reference with PM noise x 1/1.3. Per seed pass = R0_V(deflated reference)
  > R0_V(f = 1 reference). Also run on the real data (information).
- **Second path** (`err1_check.py`, independent loading straight from the npz/csv files, own T_i, a different estimator:
  truncated method of moments, solving sum z_i^2 = sum f^2 [1 - 2 t_i phi(t_i) / (2 Phi(t_i) - 1)], t_i = T_i / f, by
  bisection): PASS if |f_mom - f_M1| < sigma_M1 for all pairs of U and of V.

Identity checks: K1 V1 reproduces DR4ZX1's per-sample strata R0 (+0.0016 / +0.0422), U + V R0 (+0.0231) and the unstratified
L and R of both samples to 1e-4; K2 the lane's f = 1 skies equal the stored H0 arrays (float32) exactly; K3 the lane's mock
with uniform PM f = 1.3 at the H0_f1.3 seed stream reproduces the stored H0_f1.3 arrays exactly. A failed K stops the lane
before any word.

## 9. What this cannot settle (stated in RESULT.md at equal strength)

A hidden companion moves its star's photocentre, which adds real astrometric scatter to both the parallax and the proper
motion. So f measured from parallax differences contains companions' jitter as well as plain understatement of the error.
f is therefore reported in DR4ZX1's cleanest Q quintile separately. If removing f-scaled noise lowers V's R0, the boost
reading (a rise that remains after all noise and the companion share) and the contamination reading (an additive velocity
from errors or companions that grows with distance) are both stated, with the same weight. This lane cannot tell a plain
error understatement from companion jitter, and it does not model companions' orbital motion (that is DR4TR1's c).

## 10. Compute and files

`caffeinate -i nice -n 17 python3 -I -B <script>`, one process at a time (at most 3), under 3 GB. Code `err1_run.py`
(Q1-Q4, twins), `err1_check.py` (second path); outputs `err1_results.json/.out`, `err1_check.out`; `RESULT.md`; append-only
`DEPARTURES.md`. Local commits only, explicit paths, never `_external_data`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
