# DR4JM1 frozen criteria: one per-pair model with a flat scale, an eccentricity law, a hidden-companion population free per RUWE tercile and a gravity boost common to all terciles (POST HOC)

Frozen 2026-12-03 (about 04:00 UTC), before any script of this lane was written and before any number of this lane was
computed. **POST HOC, information only, no weight for any registered label in either direction.** The registered DR4
wide-binary labels stay UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED. Canonical (a0 = 9.36e-11) and alt
(a0 = 1.13e-10) footings are never pooled. Rule 6 stays ADOPTED. Nothing is adopted. No sentence of this lane says data
confirm, support, rule out or close anything: it prints measurements, distances from templates and the words below.
Statistical errors only (plus the library and grid checks stated below).

**Disclosure.** Before freezing, the author had read the results of DR4SX1 (close-pair excess +0.038 +- 0.006, 2-30 kAU
+0.055 +- 0.009, RUWE-tercile split), DR4EC1 (alpha = 1.39 / 1.37, extra broadening needed) and DR4SR1 (slight-boost shapes at
0.7-1.2 of predicted size, correlation -0.97 with a companion shape in r_b), and knows DR4BT1 and DR4HC1. Grid ranges below
were chosen with those numbers in view.

## 1. Data

- DR4SX1's sample U (`sx1_sample_U.csv`, sha256 prefix d33195d271bf28f6; every pair d < 250 pc, asserted in code before any
  velocity is formed), pairs with 0.3 <= s < 30 kAU in DR4SX1's 12 bins (0.3, 0.5, 0.75, 1, 1.5, 2, 3, 5, 7, 10, 15, 20, 30)
  and vtilde < 6 (DP8's cap). vtilde is the catalogue's (v_perp_kms, sep_kAU, M1 + M2) exactly as `wbp.ingest_csv`.
- Angle: the folded angle between the sky separation (pa_deg) and the relative proper motion (pm1 - pm2), 0-90 deg, DR4EC1's
  `fold`. Every pair is used (no S/N cut; the model carries the noise). This differs from DR4EC1 (S/N >= 5) and is declared.
- RUWE tercile from ruwe_max with DR4BT1's / DR4SX1's edges 1.0127 and 1.0386 (t1 <= 1.0127 < t2 <= 1.0386 < t3).
- Cell: 14 vtilde bins with edges 0.1 x 60^(i/14), i = 0..14 (vtilde < 0.1 joins the first bin) x 6 angle bins of 15 deg;
  84 cells per (separation bin, tercile), 36 such blocks, 3,024 cells.
- Groups: close = bins 0.3-2 kAU (5), wide = bins 2-30 kAU (7).

## 2. Model (per pair; the model histogram of a block is the mean over its pairs of each pair's conditional distribution)

Relative velocity = F x (Keplerian orbital velocity at the pair's catalogue masses and separation) + companion term, then
Gaia noise (DR4NZ1's Cholesky errors, fpm = 1.0), perspective (DR4SX1's), the applied cuts (DR4SX1's `cut_ok`) and vtilde < 6;
each pair's distribution is conditional on passing.

- F = k x [1 + A (gamma_T - 1)], gamma_T the template's factor at the draw's true 3-D separation (or, for G018t, at the
  catalogue separation), built exactly as DR4SR1 / DR4SX1 build them: TP6 = `wbp.gamma_of_y` at gamma-hat 1.0725 canonical /
  1.0900 alt (DR4SR1's TP6_canonical / TP6_alt); THAT = DR4CS1's `boost_of("T_<foot>")` (gamma-hat 1.1375 / 1.1575);
  G018t = DR4SR1's tabulated G018 factor (footing-free; reported under both footings); BL = `boost_of("H2_<foot>")` (ARA5's B_M1).
- f(e) = (1 + alpha) e^alpha, one alpha (variant: alpha_close, alpha_wide).
- Companions: a pair in tercile t carries, with probability f_t, an added relative velocity v_c x N(0,1) km/s on each sky axis
  (E, N) independently; f_1, f_2, f_3 free; v_c common. Variant: f_1 = f_2 = f_3.
- Library: K = 160 draws per pair (seeds 20261209000 + block), orbits from DR4EC1's `orbit_pool_alpha` at alpha = 1.4 (pool
  seed 20261209001, size nz.NPOOL) and reweighted by f(e)/f_1.4(e); the same draws (common random numbers) serve every grid
  point; noise, perspective and the companion's N(0,1) direction are drawn once per draw.

## 3. Grid, priors, likelihood, estimates

- Grid: k 0.98-1.10 step 0.01 (13); A -1.0 to 3.0 step 0.2 (21); alpha 0.8-2.0 step 0.15 (9); v_c in km/s
  {0.04, 0.06, 0.09, 0.13, 0.19, 0.28, 0.40, 0.60} (8, about log-uniform); f_t 0-0.70 step 0.025 (29). Flat priors over these
  ranges (log-uniform in v_c). The companion fraction enters linearly: model = (1 - f_t) M_0 + f_t M_c(v_c).
- Likelihood: Poisson on the 3,024 cells with the block totals fixed (multinomial per block), ln L = sum n ln p.
- Marginalisation: tensor-product cubic-spline upsampling x 4 of ln L along f, alpha, v_c (in ln v_c), k and A, then summing
  exp(ln L). A_hat = posterior median, sigma_A = half of the 68 % central interval; z0 = A_hat / (A_hat - q16) and
  z1 = (A_hat - 1) / (q84 - A_hat) if A_hat < 1, else (A_hat - 1) / (A_hat - q16). Profile maxima are reported too.
- Edge rule: if more than 5 % of A's (or any nuisance's) posterior mass lies within one grid step of an edge, the row says EDGE
  and the grid is extended in a departure.
- Grid check: the whole marginalisation is repeated on every second grid point in k, A, alpha and f (spacing doubled); the grid
  is fine enough if A_hat moves by under 0.2 sigma_A (equivalently: halving 2h to h moves A by under 0.2 of its error).
- Companion amplitude C = (sum_t n_t f_t / N) x v_c^2 (km/s)^2; corr(A, C) and corr(A, k) from 20,000 posterior draws
  (k, A, alpha, v_c from the f-marginal, then f_t from their conditionals).

## 4. Outputs per footing and template (TP6, THAT, G018t, BL)

A (f free per tercile; f forced equal); the fitted k, alpha, v_c, f_t; corr(A, C); the alpha-split variant (information);
goodness of fit: Poisson deviance over all cells, plus per-group median vtilde, q75/q25 and the angle histogram compared with
the model; model comparison by profile likelihood ratio LR_0 = 2 [max ln L(A free) - max ln L(A = 0)] and
LR_1 = 2 [max ln L(A free) - max ln L(A = 1)], calibrated on 50 library count skies drawn (multinomial, data block totals) at
the A = 0 fit and 50 at the A = 1 fit; the deviance and summary statistics calibrated on 50 skies at the A-free fit.
"Does companions alone explain the close-pair offset": reported as k's posterior (k - 1 in sigma) in the A = 0 fit and in the
A-free fit; "k different from 1 still needed" if k's 99.7 % interval excludes 1.

Power (TP6, each footing): 100 library count skies at A = 1 with the companions, k and alpha of the data's A-free TP6 fit
(A set to 1), at the data's block totals x 1, x 2 and x 5; fraction with z0 >= 2 and z0 >= 3.

Information rows (TP6, both footings): the registered 7,416-pair catalogue (in_registered, 2-30 kAU bins only); pairs with
theta >= 4 arcsec. Same model, same grid; no word attached beyond the information label.

## 5. Words (per template and footing; f free per tercile)

- If twin (b) fails for that template and footing: **NO WORD** (the rule's reading is printed beside it).
- **BOOST SEPARATED FROM COMPANIONS**: z0 >= 3 and twin (b) passes.
- **PREDICTED SIZE DISFAVOURED**: |z1| > 3 (may stand beside the first word).
- **NO BOOST NEEDED**: |z0| < 2 and |z1| >= 2.
- Otherwise **UNDECIDED**.
- Any EDGE row: the word is given with "(EDGE)" appended and a departure extends the grid.

## 6. Twins (genuine conditioned mock skies built with DR4SX1's `mock_x` / `cut_ok` and an independent orbit pool, one draw per
pair with rejection until the cuts and vtilde < 6 pass; seeds 20261209500 + j, outside the library; fitted with the library)

- (a) boost only: TP6 at A = 1, k = 1, alpha = 1.4, no companions (one sky per footing). Pass: |A - 1| < 2 sigma and every
  f_t's 16 % quantile below 0.025.
- (b) KEY: companions only, k, alpha, v_c, f_t from the data's A = 0 TP6 fit of that footing, A = 0; four skies per footing,
  each fitted with every template of that footing. Pass for a template: no sky with |z0| >= 3 and at most one with |z0| >= 2.
- (c) both: TP6 at A = 1 plus the companions of (b) (one sky per footing). Pass: |A - 1| < 2 sigma and v_c and the
  pair-weighted mean f within 2 sigma of the planted values.
- (d) mutation: twin (c)'s sky with the angle histogram reversed (bin j <-> 5 - j) in every cell with vtilde > 1. Pass: the
  deviance's calibrated p < 0.01 (calibration skies at the mutated sky's own fit: 30 skies; p < 1/30 if none exceeds it).
- (e) alpha: alpha = 1.8 planted, A = 0, companions of (b) (one sky per footing). Pass: |alpha - 1.8| < 2 sigma_alpha.
- Second path (independent code, no shared functions with the main fitter): TP6 canonical headline A recomputed from the
  stored library histograms and an independently re-binned data count array, with a different marginaliser (multilinear
  interpolation and Monte Carlo integration over the continuous parameters). Pass: |A - A_main| < 0.2 sigma_A. It shares the
  mock library (declared).

## 7. Compute and scope

`caffeinate -i nice -n 17 python3 -I -B`, at most 6 workers, under 8 GB total, checkpoints per template-footing. No network;
no data beyond sample U and the read-only DR4 extract; nothing at d >= 250 pc is given a velocity; nothing under the DR4CS1
shell folder is read. The mock library is kept out of git (lane `.gitignore`, regenerated from the seeds).
