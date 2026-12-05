# BL2D2 frozen criteria: is BL2D1's grid-scale angular growth after the J <= 1/2 event a property of its scheme or of the continuum equations?

Committed ALONE, before any script, run or number of this lane. Departures go only in an append-only
`DEPARTURES.md`, each saying which numbers had been seen. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6
and P9 stay ADOPTED. Adopts nothing. Cold dark energy is a gravitating field component, never a particle. This lane
changes no gate word (G8b and its limit L5 stay as recorded).

## 0. Inventory and what was seen before this file

- Lane id free: `ls closure_2026_12_04/` has no BL2D2 folder.
- Read (not edited): BL2D1 in full (FROZEN_CRITERIA.md, DEPARTURES.md D1-D3, RESULT.md, bl2d1.py, bl2d1_grade.py,
  diag_sph.py, parts_E.jsonl); BL3 (CRITERIA.md, README.md, bl3.py, parts.jsonl event times); AC20 README (stiff-side
  gas shocks after the C1 window), AC21 README (iter_1 T1: symmetric hyperbolic, speeds v.k (x2), v.k +- c|k|,
  c = sqrt(Pi F''); f'' > 0 structurally); AC22 README; H2N3 REVIEW.md section 6 (L5 scope).
- Seen before this file (disclosed): BL3's and BL2D1's T_half / T0 values (BL2D1 RESULT.md table; parts_E.jsonl);
  BL2D1's D3 growth rates 236 / 403 / 832 at N 800 / 1600 / 3200.
- One pre-freeze algebra check, no simulation and no statistic of this lane (disclosed because it shaped the
  stabiliser choice): the frozen-coefficient symbol of a PLANAR caricature of BL2D1's stencil (cell volumes from
  one-cell edge differences, nodal gradient = two-cell average of one-cell differences, Jacobian by centred two-cell
  node differences, background gradient G frozen) has, besides the acoustic branch, an eigenvalue i G sin(theta_x)/dx
  in the radial-displacement / angular-checkerboard sector (theta_alpha = pi), where the averaged nodal gradient
  gives no acoustic restoring force. Its growth rate is Re sqrt(i G / dx), i.e. it rises like sqrt(1 / grid
  spacing) at fixed G and like 1 / grid spacing if G is grid-limited. In the continuum the same term is dominated by
  the acoustic term -c^2 k^2. This is a hypothesis for route B(i) to test on the real operator, not a result.

## 1. The system (as BL3 / BL2D1 evolve it)

- PN charge-velocity system, stiffness-only harness, Lagrangian form (AC20 / AC21 / AC22 / BL3):
  d_t Pi + div(Pi v) = 0, d_t v + (v.grad) v = -grad h, h = F'(Pi) = hfun(Pi), so the Lagrangian acceleration is
  a = -grad h with Pi = m / Vol per cell; cells with Pi_0 <= 0 carry h = 0 (soft side, ballistic).
  Code lines: `closure_2026_11_06/BL3_blend_3d/bl3.py:73-78` (1-D spherical, d = 3: a_i = -(h_{i+1/2} - h_{i-1/2}) /
  (0.5 (X_{i+1} - X_{i-1}))); `closure_2026_12_04/BL2D1_blend_nonspherical_switch_crossing/bl2d1.py:109-126`
  (axisymmetric (a, alpha) mesh: cell moment, mirror ghosts, nodal gradient J^-T (h_a, h_alpha)); hfun at
  `bl2d1.py:42-50`, blend f' from AC21 iter_6 `form.json` (`bl2d1.py:23-39`).
- Sound speed: c^2 = Pi h'(Pi) = Pi F''(Pi). Blend rows: h = b f'(Pi / b), h' = f''(Pi / b) (> 0 by AC21
  README:47; re-checked here with sympy on every piece). m6: h' = 5 Pi^4.
- Rows analysed: form_b0.8, form_b0.4, m6 (the three rows whose T0 failed in BL2D1), same data (BL3's v3s data
  Pi_0 = tanh(2.5 x) + 0.1 sin(2 x), v_0 = 0.1 cos(1.3 x) + 0.05, x = a - 1).
- The window: from the J <= 1/2 event (T_half) to the first J <= 0 event (T0) of the spherical solution at that
  resolution (BL3's values).

## 2. Route A: continuum linear analysis

A1 (analytic, sympy, `a1_symbol.py`):
- Linearise the Lagrangian system about a time-dependent background: for a displacement xi,
  delta a = -grad(delta h_L) + (grad xi)^T grad h, delta h_L = -c^2 div xi (derived in the script and checked: a
  rigid translation is an exact zero mode; recorded in the output).
- Spherical background, perturbation xi = U(a, t) P_l e_r + V(a, t) d_alpha P_l e_alpha, L = l (l + 1):
  D = (r^2 U)_r / r^2 - L V / r, U'' = d_r(c^2 D) + h_r d_r U, V'' = c^2 D / r + h_r (U - V) / r (d_r = r_a^-1 d_a).
- Frozen-coefficient symbol (k_r, K = sqrt(L) / r): characteristic polynomial of the 2 x 2 second-order symbol,
  with the order-k^1 (h_r, (c^2)_r) terms kept; its roots sigma^2 as K -> infinity by sympy series: the acoustic
  pair sigma^2 = -c^2 |k|^2 + O(k), and the remaining root's limit. BOUNDED-SYMBOL if the remaining root tends to a
  finite K-independent limit and Re sigma of the acoustic pair is O(1) (real speeds); UNBOUNDED-SYMBOL if any Re sigma
  grows like K^q, q > 0. Also: the sign of h' (so of c^2) on every blend piece and for m6, by sympy (exact
  polynomial minimum on each interval), and the soft-side (h = 0) symbol.
- Twin TA (planted error): the sign of the transverse pressure term flipped (V'' = -c^2 D / r + ...). Its symbol must
  read UNBOUNDED-SYMBOL (sigma ~ c K).

A2 (numerical, own light code `a2_per_l.py`):
- Own 1-D spherical background with BL3's scheme on BL3's label domain [0.25, 3.25] (RK4, dt = 0.1 da, t_meas hit as
  BL3). Known answer KA-A: its T_half and T0 equal BL3's parts.jsonl values to 1e-9 at N = 800, 1600, 3200 for the
  three rows (the background is BL3's).
- Linear perturbation equations of A1 for each l, discretised radially on the same Lagrangian mesh (U, V at nodes;
  D at cells with the cell-volume divergence; node gradients of cell quantities as BL3's), evolved with the same RK4
  step alongside the background, from t_a = T_half (that resolution, own background) with seeded random U, V
  (seed 12345, N(0, 1) per node, times exp(-((a - 1.05) / 0.08)^2), V scaled by 1 / sqrt(L), zero velocities) to
  t_b = T0(BL3, that N) - 2 dt.
- Norm Q(t) = sqrt(sum over nodes with |a - 1| < 0.5 of U^2 + L V^2). Growth rate
  Gamma(l) = ln(Q(t_b) / Q(t_a)) / (t_b - t_a); report also the largest log-slope over any 0.005 sub-window and the
  label where |xi| peaks at t_b (stiff side a > 1 or soft side a < 1).
- l ladder: 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024. Radial ladder: N = 3200, 6400, 12800 (the l <= 64 entries at
  N = 800 / 1600 / 3200 are compared with BL2D1's measured 2-D rates at their grid l, about 12, 32, 64).
- Floor: Gh(l) = max(Gamma(l), 10).
  - **BOUNDED**: at both N = 6400 and N = 12800, Gh(1024) <= 1.5 Gh(128), and the log-log slope q of Gh over
    l = 128, 256, 512, 1024 is <= 0.15.
  - **UNBOUNDED**: at both N = 6400 and 12800, Gh(1024) >= 2 Gh(128) and Gh non-decreasing over 128 ... 1024 (q
    reported: q >= 0.75 is "like l", Hadamard; 0.3 <= q < 0.75 is "like a power below 1", e.g. sqrt(l)).
  - otherwise **A NOT DECIDED** (which line, which N).
- Twin TA numerically: the same code with the transverse-term sign flipped must read UNBOUNDED with q >= 0.75 at
  N = 6400 (form_b0.8). If it does not, route A is BLIND -> lane NOT DECIDED.
- Route A's reading = A1 and A2 together: BOUNDED needs BOUNDED-SYMBOL and A2 BOUNDED for all three rows;
  UNBOUNDED needs A2 UNBOUNDED for any row (with the symbol stated); a disagreement between A1 and A2 -> A NOT
  DECIDED.
- Shock time (report only): the first t at which the 1-D background's max |d_a v| in |a - 1| < 0.5 at N = 12800 exceeds
  1.25 x its value at N = 6400 (gradient no longer resolution-converged), so the window is split into its smooth part
  (where A1's symmetric-hyperbolic bound applies directly) and its post-steepening part (where A2's numbers carry
  the reading, and Majda-type shock-front stability is cited, not computed).

## 3. Route B: the scheme

B(i) grid modes of BL2D1's discretised operator (`b1_gridmodes.py`):
- Background: the 2-D mesh of BL2D1 (`Sim`, sph) loaded with A2's 1-D background (positions r(a) on every ray) at
  t_f = T_half + f (T0_BL3 - T_half), f = 0.25, 0.5, 0.75, labels restricted to [0.8, 1.4] with perturbations held at
  zero on the two boundary rings, N = 800 / 1600 / 3200 with N_theta 32 / 64 / 128, rows form_b0.8, form_b0.4, m6.
- Frozen-state linear operator xi'' = A xi + S xi' with A xi = (acc(X + e xi) - acc(X)) / e, e = 1e-7 / max|xi|
  (BL2D1's acc unchanged) and S the stabiliser's linearisation (S = 0 when off). Dominant growth rate sigma_B = the
  log-slope of |xi| over the last third of an RK4 integration (dt = 0.1 da) from seeded random data, run to
  t = 40 / max(sigma estimate, 100) or 4000 steps, renormalised each step; pattern: dominant angular and radial
  periods (FFT of the final xi along alpha and a), location (a, alpha).
- Report: sigma_B (off) against 1 / d(alpha) over the three rungs (log-log slope), against BL2D1's measured rates,
  and against A2's continuum Gamma at the same grid l. **GRID MODE** if sigma_B(off) rises with slope >= 0.5 in
  1 / d(alpha) over the three rungs at every f where it is positive, with a grid-scale pattern (dominant angular
  period <= 4 cells); otherwise reported as found.

B(ii) the stabiliser (`bl2d2.py` = a copy of bl2d1.py plus the stabiliser; nothing else changes):
- **Angular hourglass viscosity.** For each node (i, j), with its own frame e_r = X / |X|, e_alpha (alpha
  increasing), scalars u_r = V.e_r, u_t = V.e_alpha; second differences in j at fixed i,
  L u_r = u_r(j+1) - 2 u_r(j) + u_r(j-1), L u_t likewise, mirror ghosts at the axes (u_r even, u_t odd);
  a_stab = nu (L u_r e_r + L u_t e_alpha), nu = min(C_s sqrt(|a| / dr), 0.6 / dt), |a| = |acc| at that node,
  dr = 0.5 |X(i+1, j) - X(i-1, j)|. Added to acc in every RK4 stage; the axis nodes keep their rho-component zero.
- **It vanishes on spherical data:** on the spherical solution every node of ring i has the same u_r and u_t = 0 (the
  velocity is radial and the same on every ray), so L u_r = L u_t = 0 for every j, including the axis nodes through
  the mirror ghosts; a_stab = 0 identically and the scheme is BL2D1's, which reduces to BL3's. Check
  (`b2_inactive.py`, before any graded run): on the sph initial data and on A2's spherical states at the three
  t_f, max |a_stab| / max |acc| <= 1e-12 for each row at N = 800 / 1600 / 3200, with C_s = 16 (the largest).
  On l1 / l2 the initial velocity is radial with a label-only magnitude, so a_stab = 0 at t = 0 there too.
- **Coefficient, fixed before any graded run by B(i), not by the known answer:** C_s = the smallest of 0.5, 1, 2, 4,
  8, 16 for which, at N = 3200 and every (row, f), sigma_B with the stabiliser is <= 150 (that is, at most 15
  e-folds over the longest window, 0.10, so a 1e-11 seed stays below 1e-4 by T0), and sigma_B(3200) <= 1.3
  sigma_B(1600) (no longer scaling as 1 / d(alpha)). If none passes -> lane NOT DECIDED (B: no stabiliser of the
  frozen family), and the KA runs are made at C_s = 16 for information.
- **Known answers (run first, outputs committed before any deformed run):** with the chosen C_s on `sph`,
  - KB-1: the first J <= 0 time equals BL3's within 2 dt at N = 1600 and 3200 for m6, form_b0.8, form_b0.4 (and at
    800);
  - KB-2: every statistic BL2D1 reproduced still does, by BL2D1's KA-a and KA-b exactly as frozen there (its
    section 4, its grading code copied unchanged apart from file names): all D runs (8 rows, 800-12800) and E runs
    (4 rows, 800-3200), T_half and now T0 too.
  - Fail -> lane NOT DECIDED (KNOWN ANSWER FAILED: which).
- **Twin TB (planted error):** `bl2d2.py` with C_s = 0 (stabiliser switched off) on `sph`, E runs of m6,
  form_b0.8, form_b0.4 at N = 1600 and 3200: T0 must equal BL2D1's early T0 (parts_E.jsonl) within 2 dt. If it does
  not, the copy drifted -> NOT DECIDED (KNOWN ANSWER FAILED: copy).
- **Deformed runs (only after KB-1, KB-2, TB pass):** BL2D1's l1 and l2 ladders, every row and rung, D and E
  (BL2D1 FROZEN_CRITERIA.md sections 2-5 unchanged: ladders, statistics, controls, twin_b0.8, lines and words), with
  the stabiliser at the chosen C_s. Graded by BL2D1's grading code (copied).

## 4. Words

- `ARTEFACT OF THE SCHEME`: route A reads BOUNDED and KB-1, KB-2, TB pass. It is followed by the deformed-run word
  from BL2D1's frozen section 5 on the stabilised scheme: `WELL-POSED ON THE LADDER (l = 1, 2)` / `ILL-POSED` (which
  geometry, row, line, rung) / `NOT DECIDED` (CONTROL, BLIND, CONVERGENCE or COMPUTE).
- `CONTINUUM GROWTH UNBOUNDED IN l`: route A reads UNBOUNDED, stated with the window (smooth part or after
  steepening), the regime (stiff side / soft side / at the switch) and the law (like l, or a lower power). Reported
  at the top; the deformed runs are then information only.
- `NOT DECIDED`: A NOT DECIDED; A and B disagree (A BOUNDED but no stabiliser passes the KA, or A UNBOUNDED while the
  stabilised scheme matches BL3); a known answer failed (KA-A, KB-1, KB-2, TB); a twin did not bite (TA). Which, is
  said.
- B(i)'s GRID MODE reading is reported with the word; it is supporting evidence, not a separate line.

## 5. Compute (strict)

- One process at a time: `caffeinate -i nice -n 17 python3 -I -B <script> ...`; under 1.5 GB; each invocation
  checkpointed to `work/` (git-ignored) and preemptible (SIGTERM -> checkpoint, exit 3; rerun resumes); each under
  about 15 minutes wall; lane under about 3 hours. `memory_pressure | tail -1` read before each run; go at >= 20 %
  free. No `pgrep -f` loops. No network.
- If the deformed ladder cannot fit, BL2D1's frozen drop order applies (D 12800 rung first, then nothing else; m6's
  crossing on two rungs is not allowed), logged in DEPARTURES.md before the affected grade is read.

## 6. Not covered (stated now)

Finite time (the window t <= T0 only); linear analysis (amplitude: the 2-D runs start from round-off and l1 / l2 at
eps = 0.1); axisymmetry only (no m != 0); the PN stiffness-only system; one data shape; shocks treated only through
the post-steepening numbers (no weak-solution theory; Majda-type shock-front stability cited, not computed); the
stabiliser is one family (angular velocity hourglass viscosity), so a NOT DECIDED from B says nothing about other
stabilisers.
