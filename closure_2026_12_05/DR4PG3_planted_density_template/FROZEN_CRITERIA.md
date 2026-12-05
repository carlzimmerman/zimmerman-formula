# DR4PG3 frozen criteria: per-pair planted densities on a grid in A, in DR4PG2's companion likelihood

Written and committed alone, before any script, run or number of this lane. **POST HOC with respect to the data velocities**
(DR4PG1, `closure_2026_12_04/DR4PG1_most_precise_gamma/`, fitted the same pairs). Information only. The registered Gaia DR4
wide-binary label stays UNDECIDED on both footings whatever this lane reads. kappa = 1/2 and 5.41 FITTED. Footings never
pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

Order: these criteria alone; then code (committed before any mock sky of this lane); then node skies, tables, a smoke test
(one Newton sky, one companion sky; no code change after it, or a departure), calibration lines, twins, second path and
forecast, committed with their outputs; then AT MOST ONE data run, and only if every mock-sky line of section 7 passed; then
RESULT.md. Any change after this commit goes to an append-only `DEPARTURES.md`, each entry committed alone before it is
used, saying which numbers had been seen.

## 1. Why

DR4PG2 (`closure_2026_12_04/DR4PG2_per_pair_companion_likelihood/`, RESULT 779f66a72d) made the hidden-companion part work on
mock skies, but a planted boost read low: TP6 0.943 / 0.925, BL 0.842 / 0.802 for truth 1, and 0.68-0.78 with companions also
present; K1, K2 and (BL) twin a failed, so it made no data run. Its template entered as one per-pair shift
ln(1 + A (b - 1)) with a first-order (score-matched) response, applied alike to companion states whose photocentre wobble is
not boosted. This lane replaces that shift by the forward model itself: per-pair densities of x = ln vtilde built from mock
skies with the template planted at amplitude A inside the forward model, on a grid of A, interpolated in A, for the
no-companion state and for the companion states.

## 2. Inputs (read only) and what is shared

- Pairs, configuration, cells, slices, jitters, RUWE bins, companion-state weights, stability tables, free f: exactly
  DR4PG2's (`pg2_lib.setup`, `pg2_lib.Row`: U+V row, 0.3 <= s < 30 kAU, vtilde < 6; 5 star-type cells; 9 distance slices;
  J = 16 jitters of width h = 0.12 with DR4PG2's seed; RUWE bins with edges 1.0127, 1.0386, 1.15; weights from DR4PG2's
  counts and a_j; eps = 0.001 and the uniform-in-vtilde floor). Imported read only.
- DR4PG2's work tables, read only (definitions identical): N_TN, N_CZ (= DR4PG1's Newton tables), S_T, B_T, S_CZ, B_CZ,
  counts, aj, I. They are this lane's **node A = 0, shared by all four templates**.
- DR4PG2's mock skies, read only (definitions identical, used as this lane's calibration skies): NR (200), P_<T> (100 per
  template), C (60), HI (30), LO (30), TC_<T> (30 per template, k = 0-29), and its table skies T (k = 0-255, the A = 0
  partner of section 3.3).
- DR4PG1's density skies D (k = 0-2047), read only: the A = 0 partner of section 3.2, and a check of this lane's table code.
- The forward model `td1_lib.sky_cx` (DR4TD1) with DR4TR1's populations; nothing in those folders changes.
- No network. `dr4ea1/` is never read. Nothing is written outside this folder; work files under `work/` (git-ignored, kept
  under 40 GB).

## 3. The planted-density template

### 3.1 How the boost enters the forward model

`pg3_lib.sky_cx_A` is a copy of `td1_lib.sky_cx` / `mock_cx` with one change: the velocity factor applied to the wide orbit is
bst = A b_f + (1 - A), where b_f is `td1_lib.template_factor(T, ...)` (the template's factor at each draw's true 3-D separation;
TP6 at g_inf 1.0725 canonical / 1.0900 alt, BL the bare law per footing). It multiplies the wide orbit's velocity only.
The photocentre wobble (added proper motion), the companion's added mass in the orbit's velocity scale, the blended light,
the RUWE proxy, the vetoes f7 / f8 / f13 and the window cut are exactly as in `sky_cx` (the window cut sees the boosted
velocity, as in DR4PG2's planted skies). Checks before any table (gating the build): at A = 1 the function returns DR4PG2's
PT_<T> sky k = 0 bit for bit (TP6c and BLa, both samples); at A = 0 it returns DR4PG1's D sky k = 0 and DR4PG2's T sky k = 0
bit for bit.

### 3.2 Grids in A (per template; footings never pooled)

- TP6c, TP6a: nodes A = -0.75, 0, 0.75, 1.5, 2.25, 3.0 (spacing 0.75). They bracket Newton (0), the planted truth (1), the
  band floor in TP6 units (2.226 canonical, 2.130 alt), K8's off-grid point (1.875) and DR4PG1's data region.
- BLc, BLa: nodes A = -0.6, 0, 0.6, 1.2, 1.8 (spacing 0.6). They bracket 0, the planted truth and band floor (A_BL = 1) and
  K8's off-grid point (0.3).
- No planted truth used by any line sits on a node except A = 0.

### 3.3 Tables at the nodes

- **No-companion state** N_i(x; A_k): 2,048 skies per node and sample, DR4PG1's density seeds k = 0-2047 (`pg1_lib.sky_seed`
  family D, same srng / crng streams), no companion, template T at A_k (common random numbers across nodes); histogram,
  Gaussian kernel h = 0.12, unit mass below ln 6, first two derivatives, and the cumulative table, by DR4PG1's own functions
  (`smooth_tables`, `cum_table`). Node 0 is DR4PG1's TN / CZN (via DR4PG2's copies). Check: rebuilding node 0 from DR4PG1's
  D skies with this lane's code reproduces DR4PG1's TN to float32 rounding (max |difference| <= 1e-5 of the table's maximum).
- **Companion states** S_{i,b}(x; A_k), B_{i,b}(x; A_k) (one star / both stars, RUWE bin b): control variate on DR4PG2's
  2,048-sky tables,
  S(A_k) = S_PG2 + [S_256(A_k) - S_256(0)],
  where S_256(.) is DR4PG2's exact construction (state split, RUWE bin, kernel h, shrinkage m = 16 toward the pair's all-bin
  density of the state, unit mass below ln 6) applied to DR4PG2's table-sky seeds k = 0-255 (family T, central shape at
  f = 1.5, same srng / crng streams) run at A_k, and S_256(0) the same on DR4PG2's T skies 0-255 as stored. Same for B and
  for the cumulative tables. The difference Delta_k is stored as float16 (value only); its x-derivatives are central
  differences on the grid (step 0.02); the density used is max(S, 0). Shared between templates: node 0 only.
- Companion-state weights: DR4PG2's (counts at A = 0), unchanged. Stated approximation: the template changes P(state | pass,
  bin) only through the window cut; the state fractions in the 256-sky node skies are printed per node beside A = 0.

### 3.4 Interpolation in A

Catmull-Rom cubic on the uniform nodes: on the segment [A_j, A_j+1] with t = (A - A_j) / dA, the cubic Hermite form with
node tangents (T_{j+1} - T_{j-1}) / 2 at interior nodes and one-sided tangents T_1 - T_0, T_K - T_{K-1} at the end nodes.
Every table (N, its derivatives, its cumulative; Delta_S, Delta_B and their cumulatives) is interpolated with the same weights
w_k(A); their A-derivatives come analytically from the same form. Outside [A_min, A_max] the end segment's tangent is
continued linearly; A is clamped to [A_min - dA, A_max + dA] (a fit at the clamp is flagged). A fit whose A-hat lies outside
[A_min, A_max] is flagged "outside grid".

### 3.5 The model and the fit (headline rung LC)

  p_i(x | b_i) = (1 - eps) [ pi_0 N_i(x - mu_i; A) + pi_1 S_{i,b}(x - mu_i; A) + pi_2 B_{i,b}(x - mu_i; A) ] + eps floor,

mu_i = ln lambda_c(i) + delta_s(i) (free level per star-type cell, free term per distance slice with one slice fixed at 0, as
DR4PG2). The template enters only through the densities at A; there is no template shift in mu. pi_s(f) are DR4PG2's exact
state weights; f free on [0, 2]. Objective: DR4PG2's jitter-matched kernel likelihood (J = 16 fixed jitters). Maximised by
Newton steps over (A, levels, slices, f) with analytic first and second derivatives (A through w_k(A), w_k'(A), w_k''(A); f
through DR4PG2's polynomials), f clipped to [0, 2], DR4PG2's convergence rule. Error: the sandwich H^-1 S H^-1; sigma_A its
A entry.

**The reported error (decided now, before any number):** sigma_A is used **as reported**, with no correction. Reason: DR4PG2's
reported sigma was about 9 % above the scatter on Newton skies (where f sits at its bound 0 in about half the skies) but
matched it on companion skies (SD / sigma-bar 1.03 on C), so one mock-calibrated factor would be wrong on one of the two;
nothing is tuned after K2 is seen. SD / sigma-bar is printed for every family (information).

Rungs printed beside the headline (information, and in the twins): L0 (A only), L1 (+ cells), L2 (+ slices), all with f
fixed at 0 (no-companion density N_i(x; A) only).

## 4. Estimands (DR4PG1's, unchanged)

Per footing, never pooled: gamma in the declared shape = 1 + A_TP6 (g_inf,TP6 - 1); A_TP6 and A_BL; for BL the band-floor
gamma 1 + 0.1614 A_BL (canonical) / 1 + 0.1917 A_BL (alt). Printed beside them: the fitted f and the model share of fitted
pairs with a companion (mean pi_1 + pi_2).

## 5. Skies

| family | population | template / A | skies per sample | source |
|---|---|---|---|---|
| node N_<T>_<k> | none | T at A_k (k != 0) | 2,048 | this lane, DR4PG1's D seeds |
| node C_<T>_<k> | central shape, f = 1.5 | T at A_k (k != 0) | 256 | this lane, DR4PG2's T seeds 0-255 |
| NR | TW0 | none | 200 | DR4PG2 (read) |
| P_<T> | TW0 | T at 1 | 100 | DR4PG2 (read) |
| C | central C (f = 1) | none | 60 | DR4PG2 (read) |
| HI, LO | DR4TR1's corners | none | 30 each | DR4PG2 (read) |
| TC_<T> | central C | T at 1 | 60 | DR4PG2's k = 0-29 (read) + k = 30-59 made here with DR4PG2's `make_sky` and seed rule |
| K8m_<T> | TW0 | T at 1.875 (TP6) / 0.3 (BL) | 100 | this lane |
| K8f_<T> | TW0 | T at the band floor: 2.226 (TP6c), 2.130 (TP6a), 1.0 (BLc, BLa) | 100 | this lane |

This lane's own seeds: base 42,000,000,000 + family id x 10,000,000 + sample x 1,000,000 + k (K8m ids 1-4, K8f ids 5-8 in
template order TP6c, TP6a, BLc, BLa), srng [seed, 77, 0], crng [seed, 700 + id]; disjoint from every earlier lane. Joint
skies pair U sky k with V sky k.

## 6. The information limit

sigma_CR(A) at L2 with N_i(x; A)'s A-derivative at A = 0: I_AA,i = integral (dN_i/dA)^2 / N_i dx, with the levels and slices'
Fisher terms (DR4PG1's I_i and the cross term integral (dN_i/dA)(-N_i') / N_i dx); printed per template. K3 compares the
headline's Newton-sky scatter with it.

## 7. Lines on mock skies (U+V, headline LC, per template TP6c, TP6a, BLc, BLa; every line gates the data run)

sigma-bar = mean reported sigma_A over the skies of that line. **Copied from DR4PG2 with the same marks:**

- **K1**: |mean A-hat| on the 200 NR skies <= 0.2 sigma-bar, and |mean A-hat - 1| on the 100 P skies <= 0.2 sigma-bar.
- **K2**: A-hat +- sigma_A covers the truth in 63-73 % of the NR skies and of the P skies.
- **K3**: |SD(A-hat over NR) / sigma_CR(L2) - 1| <= 0.25.
- **K4**: PIT goodness of fit (mixture CDF: N's cumulative interpolated in A, S and B cumulatives = DR4PG2's + interpolated
  Delta, floor), 10 bins x 6 groups, chi^2 with 54 dof; on NR skies the fraction with p < 0.05 is at most 0.10.
- **K5**: on the 60 C skies |mean A-hat| <= 1.0 sigma-bar and coverage of 0 in [0.53, 0.84].
- **K6**: on HI and LO separately |mean A-hat| <= 1.0 sigma-bar and coverage of 0 in [0.46, 0.90].

**Added here:**
- **K7** (template plus central companions; the TC skies, 60): |mean A-hat - 1| <= 0.5 sigma-bar and coverage of 1 in
  [0.53, 0.84] (K5's rule for 60 skies).
- **K8** (the known answer for the interpolation): on K8m (off-grid, mid-segment) and on K8f (band floor), 100 skies each,
  |mean A-hat - A_true| <= 0.2 sigma-bar on each.

**Twins** (U+V; all gate; each says which planted error it is and must bite):
- **(a)** planted boost: |mean A-hat - 1| <= 1 sigma-bar on P skies at LC. Bite (required): P skies 0-39 fitted with the other
  footing's template of the same shape (TP6a on P_TP6c, TP6c on P_TP6a, BLa on P_BLc, BLc on P_BLa) read |mean A-hat - 1|
  >= 1 sigma-bar.
- **(b)** companions only (the 60 C skies): |mean A-hat| <= 0.5 sigma-bar at LC and at most 10 % of skies with A-hat / sigma_A
  >= 2. Bite (required): L2 on the same skies reads mean A-hat >= 1 sigma-bar.
- **(c)** distance-dependent, acceleration-independent excess (every mock vtilde of NR skies 0-39 multiplied by 1 + k_d d_i,
  k_d = 0.074 / (mean d of V - mean d of U)): mean paired change within 0.3 sigma-bar at LC; bite (required): at least
  1 sigma-bar at L0.
- **(d)** +5 % mass scale (every vtilde of NR skies 0-39 multiplied by 1.05^(-1/2)): mean paired change within 0.3 sigma-bar at
  L1, L2 and LC; bite (required, added here): at least 1 sigma-bar at L0.

**Second path** (own file, importing none of the main path's fitting, interpolation, weight or gather functions; reads the
same tables): DR4PG2's second path (8-node Gauss-Hermite over the kernel width, its own linear interpolation in x, its own
weight polynomials from the stored counts, L-BFGS-B with 0 <= f <= 2 and A bounded to [A_min, A_max], sandwich with a
finite-difference Hessian) plus its own interpolation in A (the same Catmull-Rom curve built by scipy's cubic Hermite spline
on unit vectors, and its own central differences of Delta in x). On NR skies 0-39 and C skies 0-29 (70): |mean(A1 - A2)| <=
0.1 sigma-bar_1 and SD(A1 - A2) <= 0.3 sigma-bar_1.

## 8. Forecast (printed before any data run; U+V, LC, per footing; DR4PG2's, unchanged)

On the 60 TC skies and the 60 C skies: TC_TP6 fraction with A-hat / sigma >= 3; C fraction with (1 - A-hat_TP6) / sigma >= 3;
TC_BL fraction with A-hat_BL / sigma >= 3; C fraction with (1 - A-hat_BL) / sigma >= 3; C fraction with (A_floor - A-hat_TP6) /
sigma >= 3; mean sigma_gamma under companions; mean A-hat on TC skies.

## 9. The data run and the words

If any line of section 7 (K1-K8, twins with their bites, second path) fails for any template, **there is no data run**; the
hand-back is NO WORD naming every failed line, with the residual and where it comes from (the plant, the interpolation, an
f-A degeneracy, the error calibration), with numbers. Otherwise ONE data run (`pg3_data.py`, which refuses unless
`pg3_cal.json` says every line passed, and refuses a second run): every template, LC, the rungs L0-L2 (information), the
goodness of fit, the second path.

Lines on the data (frozen now): K4's statistic at LC has p >= 0.01; |A1 - A2| <= 0.3 sigma_A,1; A-hat inside [A_min, A_max].
Words per footing and estimand (gamma via TP6; A_BL), U+V at LC:
- **READ (POST HOC)** when every mock line passed and every data line passes: the value, its error, the fitted f, the
  companion share and the goodness of fit beside it, and its distance in sigma from Newton, from TP6 and from the band floor
  (A_BL: from 0 and from 1). It is not called a measurement of gravity.
- **NO WORD (reason)** otherwise, naming every failed line.

Any excess gets two readings at equal strength: a real boost; contamination the forward model does not contain (DR4TR1 and
DR4TD1 found it misses real close pairs: the RUWE a close partner's light adds, a detector too distance-dependent). DR4PG1's
1.1065 / 1.1071 are never quoted as a measurement. Nothing is said to confirm, support, rule out, close or prove anything.
Every output carries "POST HOC (the data velocities were seen by DR4PG1)" and "registered label UNDECIDED on both footings".

## 10. Compute

Chunked, atomic (temporary name, then rename), deterministic, resumable, SIGTERM-safe; at most 4 processes, each
`caffeinate -i nice -n 17 python3 -I -B`; `memory_pressure` read before each heavy stage, go at >= 20 % free; disk >= 60 GB
free throughout; `work/` under 40 GB (node no-companion skies may be deleted once their tables are built; they are
reproducible from their seeds). Wall budget about 10 hours; if it will not fit, sky counts are cut in a departure committed
before the affected stage, never after seeing its numbers; otherwise the hand-back is NO WORD (COMPUTE) with the remaining job
list.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
