# DR4FM1 frozen criteria: a companion model calibrated in the Newtonian window (0.3-2 kAU), then the wide pairs predicted with no gravity parameter

Written and committed alone, before any script that forms a velocity (mock or data) and before any number of this lane other
than the velocity-free counts of `INVENTORY.md`. **POST HOC (earlier lanes saw these velocities; INVENTORY.md section 4).
Information only.** The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane reads.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

Order of commits: (1) these criteria alone; (2) code (before any sky); (3) the mock-sky calibration with its outputs (before
any held-out or wide-pair data number); (4) the training-half fit; (5) the held-out validation; (6) the wide-pair run;
(7) RESULT.md. Any change after (1) goes to an append-only `DEPARTURES.md`, each entry committed alone before it is used,
saying which numbers had been seen.

## 1. Why, and the design

Every earlier per-pair lane lost its word because the forward model does not describe the real pairs (DR4PG1 goodness of fit
about 1e-131; DR4JM1 needs a flat k = 1.038 and misses the close-pair width; DR4TD1 / DR4TR1 name the RUWE a close partner's
light adds and a too-distance-dependent detection). Here the model is repaired and tested ONLY where every gravity model on
the table predicts Newton (0.3-2 kAU), on a training half; it is validated once on a held-out half; then, frozen, it predicts
the 2-30 kAU pairs with no gravity parameter, and the residual is compared with the registered templates.

## 2. Inputs (read only)

- Samples U and V exactly as INVENTORY.md section 1 (DR4PZ1 loader). Newtonian window: 0.3 <= s < 2 kAU (25,843 pairs).
  Wide: 2 <= s < 30 kAU (23,769). Pairs at 30-100 kAU are not used. Separation, distance and catalogue masses are the
  configuration's (data parallaxes as given, a = 1, b = 0).
- The forward model: DR4TD1's `sky_cx` conditioning and DR4TR1's companion draw with the H4 detector model (photocentre
  wobble, added mass, blended light, RUWE, vetoes f7 RUWE >= 1.4, f8 image-blending window, f13 resolved triple; pairs that
  fail the sample cuts or a veto are redrawn), copied into `fm1_lib.py` with the nuisance switches of section 4. With every
  switch at its neutral value (f, muP, gq as DR4TR1's central, bbl 0, ms 1, zp 0, alpha 1 thermal, es 1, nd 0) the copy
  differs from `td1_lib.sky_cx` only in the random stream layout and the orbit-pool size (2,000,000 instead of 4,000,000);
  check K0 in section 10 compares the two in distribution.
- No network, no fetch. `real_research/data/widebinaries/dr4ea1/` is never read. Nothing is written outside this folder;
  work files under `work/` (git-ignored, kept under 4 GB).

## 3. The split (frozen; uses no velocity)

A window pair is TRAINING if crc32 of the decimal string of its star-1 source_id is even, HELD-OUT if odd
(`fm1_lib.load_config`). Counts: TRAINING 12,745 (U 7,298, V 5,447), HELD-OUT 13,098 (U 7,601, V 5,497). The held-out data
velocities enter no number of this lane before step 5 (section 8). The wide pairs are not split; their data velocities enter
no number before step 6.

## 4. The model's nuisance components (no gravity parameter)

The vector theta, its design box (section 6) and its prior (flat priors are the design box):

| # | name | meaning | design box | prior | source |
|---|---|---|---|---|---|
| 1 | f | companion fraction scale (DR4TR1 frac(m) x f) | 0-2.5 | flat | DR4TR1 central 1, bracket 0.75-1.5 (`closure_2026_12_03/DR4TR1_hidden_triples_forward_model/tr1_core.py:22-24`) |
| 2 | muP | mean log10 (P / day) of the inner companion orbit | 4.0-6.0 | flat | DR4TR1 central 5.03, bracket 4.6-5.4 (same lines) |
| 3 | gq | mass-ratio slope, p(q) ~ q^gq on [0.1, 1] | -1-+1 | flat | DR4TR1 central 0, bracket +-0.5 (same lines) |
| 4 | bbl | blended-light RUWE term: each star's excess RUWE^2 gains bbl F / (1 + F) (2 arcsec / theta)^4, F = partner's flux / own flux | 0-1 | flat | DR4TD1 / DR4TR1 diagnosis (`closure_2026_12_04/DR4TD1_distance_trend_and_companion_model/RESULT.md:27-43`) |
| 5 | ms | one global mass scale: true pair mass = ms x catalogue mass | 0.85-1.20 | Gaussian 0.958 +- 0.040 | BMS1 r = 0.958 +- 0.010 over 56 % of the weight (`closure_2026_12_02/BMS1_binary_mass_scale_and_veto/RESULT.md:9-10`), widened x 4 for the 61.5 % of pairs extrapolated (`closure_2026_12_03/WMC1_wide_binary_mass_calibration/RESULT.md:39-40`) |
| 6 | zp | parallax zero-point offset: DR4 parallaxes too small by zp mas (mock observed parallax = true + noise - zp) | -0.04-+0.12 | Gaussian 0.036 +- 0.020 | DR4PZ1 +0.0362 / +0.0357, allowed -0.0045 to +0.0764 (`closure_2026_12_03/DR4PZ1_parallax_zero_point_propagation/RESULT.md:25-27,31-32`) |
| 7 | alpha | wide-orbit eccentricity law p(e) ~ e^alpha (thermal 1) | 0.5-2.3 | Gaussian 1.39 +- 0.12 | DR4EC1 1.39 +- 0.06, error widened x 2 (`closure_2026_12_03/DR4EC1_eccentricity_law_from_angles/RESULT.md:16-22`) |
| 8 | es | proper-motion error scale (multiplies the catalogue pm errors, which depend on magnitude) | 0.9-1.5 | flat | x 1.3 scanned (`closure_2026_12_03/DR4SX1_rb_outside_2_30_kau/RESULT.md:125`) |
| 9 | nd | astrometric excess-noise floor, mas/yr per star per axis (its velocity effect grows with distance) | 0-0.08 | flat | new |

Fixed: DR4TR1's sdP 2.28, inner eccentricity uniform on [0, 0.9], frac(m), stability a < s / 3; DR4TD1's H4 detector
calibration; perspective terms as recorded. The mass-ratio slope and period shift change the companion population; the
blend term changes only RUWE (and through the veto and the RUWE bins, which pairs carry companions); ms is a flat velocity
scale sqrt(ms); zp is a distance-dependent scale; es and nd broaden the velocity distribution. **No flat velocity scale
other than ms, and no gravity parameter, is in the model.**

## 5. Statistics (frozen)

x = ln vtilde for every pair with 0 < vtilde < 6 (data and mock alike; DR4PZ1's `observe`).

Close-window vector (41 numbers), computed separately on the TRAINING and on the HELD-OUT half, U and V pooled:
- the median (core) and the 90th percentile (tail; the 85-95 % band's centre) of x in each of: 4 RUWE bins (ruwe_max edges
  1.0127, 1.0386, 1.15), 4 distance slices (0-150, 150-250, 250-350, 350-500 pc), 3 magnitude bins (absolute G of the
  fainter star, edges 7.99 and 9.58), 5 separation bins (0.3, 0.5, 0.75, 1, 1.5, 2 kAU): 32 numbers;
- the share of the half's pairs (before the vtilde cap) in RUWE bins 2, 3 and 4, in each of 3 angular-separation bins
  (< 2.5, 2.5-4, >= 4 arcsec): 9 numbers.
The multiplicity-flag share is printed as information only (INVENTORY.md section 3: no model prediction).

Wide vector (14 numbers): the median of x in each of the 7 separation bins 2-3, 3-5, 5-7, 7-10, 10-15, 15-20, 20-30 kAU,
for U and for V separately.

## 6. Mock skies, design and emulator

Seeds: 46,100,000,000 + family id x 10,000,000 + sample x 1,000,000 + k (disjoint from DR4PG1-3 at 40-42e9); each sky is
U sky k and V sky k. Families:

| family | id | skies | truth |
|---|---|---|---|
| DES (design) | 1 | 900 | theta at a Latin hypercube over the design box (seed 46,199,000,002; alpha rounded to 0.05) |
| TPL (paired templates) | 2 | 64 per template | DES points k = 0-63 with the same seed, template at amplitude 1 |
| REP (replicates) | 9 | 48 | theta_M0 (below) |
| M0 | 3 | 30 | theta_M0 = (f 1.0, muP 5.03, gq 0, bbl 0.2, ms 0.958, zp 0.036, alpha 1.39, es 1.1, nd 0.01) |
| MHI / MLO | 4 / 5 | 15 / 15 | theta_M0 with DR4TR1's HI / LO corner population (inner eccentricity laws e < 0.5 / thermal are not in the fit's family) |
| MMS | 6 | 15 | theta_M0 with ms = 1.04 (a 4 % mass-scale error against the catalogue; 2 prior sigma from the prior centre) |
| MND | 7 | 15 | theta_M0 plus a distance-dependent pm noise 0.04 (d / 250 pc) mas/yr per star per axis (not the fit's form) |
| MP_T | 8 | 16 per template | theta_M0 with template T at amplitude 1 |
| REPD | 9 | 48 (k = 100-147) | the training fit's theta-hat (data stage; PIT information only) |

Templates (per footing, never pooled; footing enters only here): TP6 = declared shape at g_inf 1.0725 (canonical,
a0 = 9.3603e-11 m/s^2) / 1.0900 (alt, 1.1312e-10); THAT = declared shape at 1.1375 / 1.1575; BL = the bare law
(`cs1_mocks` B_M1, as every earlier lane). A template at amplitude A multiplies the wide orbit's velocity by
1 + A (b - 1), b evaluated at the true 3-D separation and the catalogue pair mass; it does not act on the photocentre wobble.

**Emulator** (main path): for each of the 96 statistics (41 + 41 + 14) a least-squares fit over the 900 DES skies on the
features of u = theta mapped to [-1, 1] on the design box: 1, u_j, u_j u_k (j <= k), u_j^3 (64 terms). **Covariance**: the
96 x 96 covariance of the DES residuals about the emulator (divided by 900 - 64), with the Hartlap factor
(900 - 64 - p - 2) / (900 - 64 - 1) on every inverse of a p x p block. **Template response**: for each template, the
paired difference Delta_T = stat(TPL k) - stat(DES k) of the 14 wide statistics, regressed linearly on u (10 terms) over
k = 0-63: Delta_T(theta).

## 7. Step 3: diagnose and fit on the TRAINING half

- Diagnosis (information): the 41 training statistics against the emulator at the prior centre (f 1, muP 5.03, gq 0, bbl 0,
  ms 0.958, zp 0.036, alpha 1.39, es 1, nd 0), as z-scores, core and tail separately, and the RUWE shares.
- Fit: chi2(theta) = r^T C_tt^-1 r (Hartlap) + sum over Gaussian priors ((theta - mu) / sd)^2, r = training statistics -
  emulator; minimised with L-BFGS-B inside the design box from 8 starts (the prior centre and 7 Latin-hypercube points,
  seed 46,199,000,003); Sigma_theta = 2 H^-1, H the finite-difference Hessian of chi2 in u (step 0.02, one-sided at a bound).
- **Which components the data ask for** (frozen): for f, bbl and nd the "off" value is 0, for es it is 1, for muP and gq it is
  DR4TR1's central (5.03, 0), for ms, zp and alpha it is the prior centre. Delta chi2 = chi2 refitted with that component
  fixed at its off value minus chi2_min. ASKED FOR if Delta chi2 >= 9; NOT ASKED FOR if < 4; WEAK between. For ms, zp and alpha
  the pull (theta-hat - mu) / sd is printed beside it.
- **The flat ~4 % scale** (reported, no word): the fitted ms (a flat mass scale), zp (a distance scale) and alpha, with
  errors and their correlations, and the information rung R-flat (every Gaussian prior replaced by the flat design box).
  It is called "a mass scale" if R-flat's ms differs from 1 by >= 3 sigma while zp stays within 2 sigma of 0.036, "a
  distance scale" if zp differs from 0.036 by >= 3 sigma while ms stays within 2 sigma of 1, "neither (absorbed by other
  components)" if neither differs by 2 sigma, "not separable" otherwise.
- Training goodness of fit (information): chi2_min - prior terms on 41 - 9 dof.
- The training fit runs whatever the calibration says (it touches no held-out or wide velocity).

## 8. Step 4: validation on the HELD-OUT half, once

r_h = held-out statistics - emulator(theta-hat); C_V = C_hh (Hartlap) + J_h Sigma_theta J_h^T (J_h the emulator's
Jacobian). Two lines, both required:
- **V1**: chi2 = r_h^T C_V^-1 r_h on 41 dof has p >= 0.05.
- **V2**: z_i = r_h,i / sqrt(C_V,ii); the number of |z_i| > 2 is at most N95, the 95th percentile of the same count over the
  30 M0 mock skies run through the same chain (fixed at the calibration commit), and max |z_i| <= 4.
(This replaces the brief's example "each per-bin statistic within 2 sigma", which a correct model fails about 85 % of the
time with 41 statistics; a probability-integral-transform chi-square per pair is computed on the REPD skies as information
only.) **If V1 or V2 fails, the word is NO WORD (MODEL DOES NOT FIT THE NEWTONIAN WINDOW)**, the failing statistics are
listed, and step 5 is not run on the data.

## 9. Step 5: the wide pairs, once

With theta-hat frozen: r_w = wide statistics - emulator(theta-hat); C_W = C_ww (Hartlap) + J_w Sigma_theta J_w^T.
- Per bin and sample: measured excess exp(data - mu_N) - 1 and predicted excess exp(mu(theta-hat) - mu_N) - 1, mu_N = the
  emulator at theta-hat with f = 0 and bbl = 0 (no companions, same nuisances); residual exp(r_w) - 1 with its error.
- **GOF0**: chi2 = r_w^T C_W^-1 r_w on 14 dof, p (the companion-only prediction's goodness of fit).
- Per template T of the footing: Delta = Delta_T(theta-hat); A = Delta^T C_W^-1 r_w / Delta^T C_W^-1 Delta,
  sigma_A = (Delta^T C_W^-1 Delta)^-1/2; GOF_T = chi2 of r_w - A Delta on 13 dof; 95 % upper limit max(A, 0) + 1.645 sigma_A.

## 10. Step 6: mock-sky calibration of the whole chain (before any held-out or wide data number)

Each mock sky of M0, MHI, MLO, MMS, MND and MP_T is treated as data: training fit, V1 / V2, wide prediction, A per
template, by the frozen code. sigma-bar = mean reported sigma_A over that family. Lines (all gate the data steps 4-5):
- **E1 (emulator)**: for each of the 96 statistics, DES residual variance / REP variance; median <= 1.25 and max <= 2.0.
- **K0 (copy)**: on 8 skies per sample, the neutral copy and `td1_lib.sky_cx` (central population, f = 1) give window and
  wide medians of x that differ by less than 2 standard errors of the difference in each of the 4 distance slices.
- **C1 null (M0)**, per template: |mean A| <= 0.5 sigma-bar; at most 4 of 30 skies with |A| / sigma_A >= 2; A +- sigma_A
  covers 0 in a fraction inside [0.46, 0.90].
- **C2 wrong populations (MHI, MLO)**: |mean A| <= 1.0 sigma-bar for each template, on each.
- **C3 mass scale (MMS)** and **C4 noise (MND)**: |mean A| <= 1.0 sigma-bar for each template.
- **C5 planted (MP_T)**: |mean A - 1| <= 0.6 sigma-bar; A +- sigma_A covers 1 in a fraction inside [0.38, 0.98].
- **C6 validation on mocks**: V1 and V2 together pass on >= 80 % of the M0 skies. (Pass rates on MHI, MLO, MMS, MND:
  information, i.e. whether the validation sees a wrong population.)
- **C7 second implementation** (`fm1_second.py`, imports none of the main path's emulator, fitting or A functions; it reads
  the stored statistics): emulator = full quadratic (55 terms) in Legendre features with ridge 1e-8 and its own residual
  covariance (Ledoit-Wolf shrinkage), its own chi2, Powell then Nelder-Mead minimisation with a tanh map to the box, its own
  finite-difference Hessian, its own GLS for A with Delta_T from a quadratic-free linear fit of its own. On M0 + MP_T (46
  skies per template): |mean(A1 - A2)| <= 0.1 sigma-bar_1 and SD(A1 - A2) <= 0.3 sigma-bar_1. On the data:
  |A1 - A2| <= 0.3 sigma_A,1 (gates the word of that template).
- **Power**: the smallest A separated from 0 at 3 sigma = 3 x the median sigma_A on M0, per template.
- Information: fitted ms on MMS, fitted nd / es on MND, fitted f on MHI / MLO, against their truths.

If E1, K0 or any of C1-C7 fails for any template, no held-out or wide data step is run (the training fit still runs as
diagnosis) and every word is NO WORD naming the failed lines.

## 11. Step 7: words (per footing, never pooled; from the three templates of that footing)

- **NO WORD (reason)**: a line of section 10 failed, or V1 / V2 failed, or the data's second-implementation line failed for a
  template of that footing. Name every failed line.
- **RESIDUAL PRESENT**: A / sigma_A >= 3 for at least one template of the footing, V1 and V2 passing, and GOF_T p >= 0.05
  for that template ("both goodness-of-fit lines").
- **NO RESIDUAL**: |A| / sigma_A < 2 for every template of the footing and GOF0 p >= 0.05; the 95 % upper limits stated. This
  is a statement about this model and these pairs, not a statement that gravity is Newtonian.
- **UNDECIDED** otherwise (including: GOF0 p < 0.05 with no template reaching 3 sigma, written "UNDECIDED (RESIDUAL NOT OF
  TEMPLATE SHAPE)").

Every output carries the header line "POST HOC (earlier lanes saw these velocities), information only; the registered
Gaia DR4 wide-binary label stays UNDECIDED on both footings". Two readings are given at equal strength (a real boost;
Newtonian pairs with hidden companions and other contamination), each with what cuts against it. No sentence says the data
confirm, support, rule out, prove, favour or close anything.

## 12. Compute and machine rules

At most 3 processes, each `caffeinate -i nice -n 17 python3 -I -B`, resident memory at most 2 GB per process (measured);
before each heavy stage `memory_pressure | tail -1` at >= 30 % free (wait and re-check otherwise); free disk >= 154 GB
(decimal) before each stage and every chunk of the sky stages (a worker pauses itself below it); `work/` under 4 GB.
Chunked, atomic (temporary name, then rename), resumable stages with a SIGTERM handler that exits cleanly. About 6 hours of
wall time: if the sky stages will not fit, sky counts are cut in a departure committed before the affected stage.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
