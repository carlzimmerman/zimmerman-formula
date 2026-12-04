# KLP1 -- the kernel linear programme: FROZEN CRITERIA

Committed alone, before any code of this lane exists and before any optimum is computed.
Information only. POST HOC with respect to Gaia DR4 wherever the registered slight-boost template TP6 is used.
This lane changes no gate word. kappa = 1/2 and the share 5.41 are FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED.
Form B stays the adopted form. Nothing here is adopted, closed or derived. A Lean result is "certified under the stated inputs".

Scope sentence, printed with every word: single-kernel QUMOND, no screen, no second field, discretised; AQUAL by spot check only.

## 0. What is replaced

The record's closing statement (closure_2026_12_03/CLOSING_STATEMENT.md, section (ii)) says no kernel shape alone passes G1, G3
and G6 together and keeps a boost. That rests on nine sampled kernels (ARA7 kernel-only rows; ARA3 FAMILIES.md family K).
This lane asks the same questions over whole convex classes of kernels by linear programming.

Inventory (stage 0, read before this file was written):
- Sun, G1: the engine's QUMOND route is ara7_engine.q_kt7 (commit 3c78a1c9e7): q = 1.5 int (nu(y) - 1) [yNe (3M - 5M^3) + g (1 - 3M^2)] / r du dM,
  y = sqrt(yNe^2 + g^2 + 2 yNe g M), g = r^-2, Q2 = 1.5 |q| a0^1.5 / sqrt(G M_sun). At fixed yNe it is LINEAR in nu - 1.
  (Re-derived independently for the second path from rho_ph = -div[(nu - 1) g_N] / (4 pi G) and the l = 2 interior expansion: same formula.)
- Sun, G3: ara7_engine.g3_qumond: monopole = CW1 multipole l = 0 coefficient at R / r_M, which is the LOCAL angular mean
  0.5 sum_mu w (nu(|g_N|) - 1) g_N,r (the external term sums to zero); plus the tide (2/3) |Q2| R. Bounds 1.4e-15 m/s^2 at Mars
  (1.5237 AU) and 7.0e-15 m/s^2 at Saturn (9.5826 AU). LINEAR in nu - 1 at fixed yNe (absolute values as two-sided rows).
- Wide binaries: ARA5's pipeline route (ara5.py pipe_gamma, commit 3c78a1c9e7): velocity boost sqrt(gamma_avg(x)), gamma_avg(x) =
  1 - x^2 a_0(x) (CW1 l = 0 average, x = r3d / sqrt(G M_t / a0)), injected into the frozen pipeline (binned medians, anchored
  kappa, chi2 over a gamma grid of step 0.0025). The force ratio gamma_avg is LINEAR in nu - 1 at fixed yNe; the pipeline's
  gamma_v is NOT (square root, medians, chi2 grid). A linear proxy and a monotone map are defined in section 3.
- ARA5's module reads the DR4 release catalogue at import (its sha line); this lane does not import or exec ara5.py. It copies
  the functions it needs (CW1 Solver, make_population_x, vt_custom, the pipe_gamma realisation set with its seed 20261216) into
  the lane folder with source path and commit noted, and imports only the frozen pipeline prep_2026/gaia_dr4_prep/wide_binary_pipeline.py
  read-only. The engine module ara7_engine.py is not imported for the same reason; q_kt7 is copied verbatim with its commit.
- Prior work: grep for "linprog", "linear program", "dual" in the closure folders finds only unrelated linear programmes
  (NA1 speed-grid LP, TFD2 orbit reweighting). No KLP1 commit exists.

## 1. Footings and constants (never pooled)

- canonical a0 = 9.36e-11 m/s^2; alt a0 = 1.13e-10 m/s^2. The actual external field g_e = 1.778e-10 m/s^2, eta = g_e / a0.
- In the linear programmes one a0 per footing is used for the Sun and for the binaries, with g_e = 1.778e-10 for both, so that one
  external-field tie holds per programme. The engine's own conventions (Sun a0 9.3603e-11 / 1.1312e-10 from ARA2; binaries
  g_e = 1.9 x 9.36e-11 = 1.7784e-10) differ by at most 0.2 % and are used in calibration and audit only.
- G M_sun = 6.67430e-11 x 1.98892e30 (ARA2). Binaries: the frozen pipeline's G and M_sun.
- G1 line: |Q2| <= 5.2e-27 s^-2 (Park 2026, two sigma). G3 as above. TP6 = 1.0725 canonical / 1.0900 alt
  (prep_2026/gaia_dr5_prep/PREREGISTRATION_DR5_CLEAN_SUBSET.md). Band floor of the bare law 1.1614 canonical / 1.1917 alt.
- Galaxy kernel nu_RAR(y) = 1 / (1 - exp(-sqrt y)).

## 2. Kernel classes and discretisation

Variables v_j = nu(y_j) - 1 at nodes log10 y_j = -4 + j / 16, j = 0..208 (16 nodes per dex, 1e-4 to 1e9). nu - 1 is
piecewise linear in ln y between nodes; below y_0 = 1e-4, nu - 1 = v_0 (y / y_0)^(-1/2); above 1e9, nu - 1 falls linearly in
ln y to zero one step beyond and is zero after that.
- Class B1 (closure used; strict inequalities replaced by non-strict, which leaves every supremum and infimum unchanged):
  v_j >= 0; v_{j+1} <= v_j; y nu non-decreasing on every segment, which for the piecewise-linear form is exactly
  1 + v_{j+1} + (v_{j+1} - v_j) / (ln 10 / 16) >= 0; nu -> 1 by construction. Implied box bounds written explicitly:
  v_j <= eta / y_j - 1 for y_j <= y_e and v_j <= eta / y_e - 1 above.
- Class B2 = B1 plus v_j = y_j^(-1/2) - 1 at every node with y_j <= 0.01.
- External-field tie: (1 + v(y_e)) y_e = eta with v(y_e) the piecewise-linear interpolant; for fixed y_e it is one linear
  equality. y_e is scanned on a grid and one programme is solved per y_e; the reported optimum is the best over the grid.
  - Question B: 49 points log-spaced on [eta 1e-3, eta], then 17 points log-spaced between the two neighbours of the best point.
  - Questions A and C: 41 points log-spaced over the interval of y_e for which eta / y_e lies inside the band at y_e.
- Galaxy band at t dex: nu_RAR(y_j) 10^-t <= 1 + v_j <= nu_RAR(y_j) 10^t at every node with 0.1 <= y_j <= 30 (nodes only).
- Responses: for each y_e, the Sun's q, the monopoles at Mars and Saturn, and the binary proxy are computed for each hat
  function by superposition on the engine's own quadrature (q_kt7: nr = 20000 in ln r on [1e-7, 1e5], 200 Gauss-Legendre M;
  monopole: 96 Gauss-Legendre mu as CW1; binaries: 96 Gauss-Legendre mu at every population pair).

## 3. The binary proxy and its map

Proxy P = mean of (gamma_avg - 1) over the pipeline-population pairs with log10(g_proj / a0) in [-1.5, 0.5) minus the mean
over pairs in [0.5, 2.2), pairs pooled over the four realisations of ARA5's pipe_gamma route (same seed, N_data 30,000).
Map: gamma_v = alpha + beta P, least squares per footing on the FIT set {nu_RAR, mu_2, mu_4, mu_10, beta_2.5}; TEST set
{simple, mu_exp, mu_3, mu_5}. Engine gamma_v: the seven QUMOND kernel-only rows of ARA7 (ara7_kernel_only_*.json), nu_RAR =
ARA5's M1_ArmA pipeline value (ara5.json), simple = the lane's copy of the same route (no engine row exists; the copy must
first reproduce the eight tabled values within 0.0001, else simple is dropped and the test set is three kernels).

## 4. Questions

- A (each footing, each class, t = 0.02, 0.05, 0.10, 0.15 dex; headline t = 0.05): minimise |Q2| over band kernels.
  Word: NO KERNEL IN THE BAND PASSES G1 if the minimum exceeds 5.2e-27, else A KERNEL IN THE BAND PASSES G1. Also t* = the
  smallest t (bisection to 0.001 dex on [0, 0.5]) at which the minimum reaches the line.
- B (each footing, each class): maximise P subject to G1 and G3. Word from the mapped gamma_v: BELOW TP6 / BETWEEN TP6 AND THE
  BAND / REACHES THE BAND (at or above the band floor) / INFEASIBLE (no y_e feasible).
- C (each footing, each class, each t): as B plus the band. Same words.
- Any kernel that passes G1 and G3 with mapped gamma_v >= TP6 is tabulated (nu on the grid) and labelled SURVIVOR PENDING
  AUDIT with its stage-5 rows. A candidate, not a result.

## 5. Calibration, before any optimum is looked at

- K1: the superposition Q2 reproduces the engine's QUMOND Q2 (q_kt7, copied verbatim, engine conventions) within 2 % for nu_RAR
  and for at least four of mu_2, mu_3, mu_4, mu_5, mu_10, mu_exp, on both footings. Tool check: the copied q_kt7 reproduces the
  tabled ARA7 G1 ratios within 0.1 %. If K1 fails, A-C have NO WORD.
- K2: the map fixed on the FIT set gives every TEST kernel within 0.015 of the engine gamma_v, and the same rank order for every
  pair of the nine kernels whose engine values differ by more than 0.005 (two grid steps of the pipeline; closer pairs are ties).
  If K2 fails, B and C have NO WORD; A may still be read.
- K3: doubling the y grid (32 per dex) and the y_e grid (twice the points) moves each reported optimum by less than 2 %
  (relative; when an optimum Q2 is below 1e-3 of the Park line the test is absolute against 2 % of the line).

## 6. Stages after calibration

- Solver: scipy.optimize.linprog (HiGHS); status, primal and dual recorded.
- Lean (Mathlib, exact integers / rationals): for each headline optimum (A at t = 0.05 per footing and class; B per footing and
  class) the duals are rounded to rationals, box multipliers absorb the rounding residual exactly, and Lean checks by weak
  duality that no kernel of the discretised programme (inputs: the response coefficients rounded to stated rationals) does
  better than the stated bound. Planted twin: a bound beyond the optimum must fail to compile. Compiled as
  `lake env lean <relative path>` from fable_independent_2026/lean_2026, nothing in that project edited, no lake update / clean.
  Lean certifies the discretised programme with the computed response coefficients as inputs; it does not certify the
  coefficients, the continuum limit or the map (those rest on K1, K3 and K2).
- Audit of every optimum kernel with no tuning: Q2 by the engine's KT7 route and by ARA2's AQUAL solver (spot check; ARA2's inner
  boundary assumes Newtonian behaviour at 0.01 r_M, stated per kernel); gamma_v by the copied ARA5 pipeline route; G3 by the
  copied CW1 monopole route. G6 and the SPARC grader G10a are quoted rows in the engine, not runnable on a new kernel: NOT RUN.
- Second path: an independently written response code (own derivation, own quadrature: Gauss-Legendre in ln r and mu,
  different ranges) with nodes shifted by half a step and the programme written in increments d_j = v_j - v_{j+1} >= 0, solved
  with HiGHS interior point; headline optima must agree within 2 %.
- Twins: (a) the kernel fixed to nu_RAR on every node must be INFEASIBLE in Question B; (b) with the G1 line x 100 Question B's
  optimum must rise; (c) the Lean twin above.

## 7. Rules

Work only inside closure_2026_12_04/KLP1_kernel_linear_programme/. Order: this file alone, then code, calibration and twins,
the run, RESULT.md. Departures only in an append-only DEPARTURES.md, each saying which numbers had been seen. No download, no web,
no new data. At most two processes, nice -n 10, checkpoints on disk. Wording: data never confirm, support, rule out, close or
prove anything.
