# BL2D2 result: NOT DECIDED (route A's twin did not bite in the frozen window; route B: no stabiliser of the frozen family passed its coefficient rule)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Cold dark energy is
a gravitating field component, never a particle. **This lane changes no gate word** (G8b and its limit L5 stay as
recorded). Criteria: FROZEN_CRITERIA.md (9bfcec6c28, committed alone); departure D1 in DEPARTURES.md.
Footing-independent (the harness has no a0).

## The word, and what lies under it

- **Lane word (frozen): NOT DECIDED.** Two frozen lines fail, and neither failure is a sign of continuum growth:
  - Route A2 reads BLIND. In the frozen window [T_half, T0] its numerical twin TA does not bite (q 0.23, ratio 1.70
    at N 6400). The cause is that the window is post-shock in BL3's own spherical solution (below). An
    l-independent radial growth of BL3's undissipated discrete shock dominates the norm. m6 also reads differently at
    N 6400 (UNBOUNDED) and 12800 (BOUNDED).
  - Route B's frozen coefficient rule (sigma_B <= 150 at N 3200) is met by no C_s in 0.5 ... 16. The mode that
    survives is smooth in alpha. It is the 1-D radial mode of that same discrete shock, and an angular stabiliser
    cannot touch it.
- **What the numbers show, plainly (information; not the frozen word):**
  - The grid-scale angular growth BL2D1 saw is a **grid mode of the scheme**:
    - BL2D1's own linearised operator has an alpha-checkerboard mode (angular period 2.0-2.2 cells, radial period
      about 4, largest at the axes);
    - its rate rises like 1 / d(alpha) (slope 0.71-1.39);
    - it is 4-30 times faster than the continuum rate at the same l;
    - a stabiliser that is exactly zero on spherical data removes it, and with it BL2D1's early T0 (5 of 6 sphere
      T0 values equal BL3's bit for bit).
  - The continuum equations show **no growth that rises with l** anywhere this lane could test them:
    - the frozen-coefficient symbol is bounded in K;
    - in the smooth part of the evolution the per-l growth rate is flat (and negative) to l = 1024, with the twin
      biting there;
    - in the frozen window the l-dependent excess is small and shrinks with radial resolution.
  - What stops a clean continuum statement **in the window itself**: BL3's spherical solution has already formed a
    stiff-side shock by then. Its max |dv/da| grows in proportion to N from t = 0.016 (form b 0.8), 0.009 (b 0.4)
    and 0.225 (m6), before every T_half. In the window the continuum problem is a weak-solution / shock-front problem.
    BL3's T0 there is itself a property of an undissipated discrete shock (node crossing), not of a classical
    solution.

## The system (path:line)

- Equations: d_t Pi + div(Pi v) = 0, d_t v + v.grad v = -grad h, h = F'(Pi), in Lagrangian form a = -grad h with
  Pi = m / Vol. Soft cells (Pi_0 <= 0) have h = 0.
- Code: `closure_2026_11_06/BL3_blend_3d/bl3.py:73-78` (1-D spherical) and
  `closure_2026_12_04/BL2D1_blend_nonspherical_switch_crossing/bl2d1.py:109-126` (axisymmetric). hfun is at
  `bl2d1.py:42-50`.
- Sound speed: c^2 = Pi h'(Pi). The blend is isentropic gas dynamics with pressure p' = c^2 (AC21 iter_1 T1:
  symmetric hyperbolic).

## Route A: continuum

**A1 (`a1_symbol.py`, `.out`).**
- The linearisation is delta a = -grad(delta h_L) + (grad xi)^T grad h, with delta h_L = -c^2 div xi. For
  xi = U P_l e_r + V P_l' e_alpha it gives:
  - U'' = d_r(c^2 D) + h_r U_r;
  - V'' = c^2 D / r + h_r (U - V) / r;
  - D = (r^2 U)_r / r^2 - L V / r.
- Checks: a direct sympy perturbation gives residual 0, and a rigid translation is an exact zero mode.
- Frozen symbol, with k_r fixed and K = sqrt(L) / r:
  - acoustic root s = sigma^2 = -c^2 K^2 + O(1) (real speeds);
  - the other root has no K^2 term and tends to -h_r (c^2)_r / c^2.
- Max Re sigma at fixed coefficients saturates as K goes from 10 to 1e8: 15.1; 2.37e3 for c^2 = 1e-4 near the
  switch (the radial h_r / (2 c) bound); 19.5. Reading: **BOUNDED-SYMBOL**.
- Twin TA (transverse sign flipped): sigma = c K, rising to 2.24e7 at K = 1e8. Reading: **UNBOUNDED-SYMBOL**.
- f'' >= 0 on every blend piece (so c^2 >= 0 on the stiff side). Soft side: U'' = V'' = 0.

**A2 (`a2_per_l.py`; frozen `a2_grade.out`, information `a2_info.out`).**
- KA-A holds: the own 1-D background gives T_half and T0 equal to BL3's to 1e-9 at N 800-3200.

Frozen window, Gamma(l) at l = 2 / 128 / 1024:

| row | N 6400 | N 12800 | frozen reading |
|---|---|---|---|
| form b 0.8 | 642 / 638 / 599 | 1196 / 1193 / 1205 | BOUNDED, BOUNDED |
| form b 0.4 | 455 / 450 / 453 | 732 / 732 / 713 | BOUNDED, BOUNDED |
| m6 | 57 / 58 / 280 | 260 / 260 / 318 | UNBOUNDED, BOUNDED -> A NOT DECIDED |
| twin TA (b 0.8) | 642 / 644 / 1093 | - | A NOT DECIDED -> A2 BLIND |

- The rates are l-independent and rise with radial N (form b 0.8 at l = 2: 123, 241, 375, 642, 1196 at
  N 800-12800). That is the exact tangent of BL3's 1-D scheme about its undissipated shock.
- The l-dependent excess Gamma(l) - Gamma(2):
  - form rows: at most +18 at any N;
  - m6 at l = 1024: +108, +133, +167, +223, then +58 at N 12800, falling once the radial grid resolves K.

Smooth window (D1, information), where the velocity gradient still converges:

| row, window | Gamma(l), l = 2 ... 1024 (N 6400 / 12800) | twin TA at l = 1024 |
|---|---|---|
| m6 [0.15, 0.21] | -1.6 flat / -2.0 flat (BOUNDED, q 0.000) | 893 (UNBOUNDED, q 2.19) |
| form b 0.8 [0.002, 0.011] | -10 flat / -13 flat (BOUNDED) | 835 (UNBOUNDED, q 2.27) |
| form b 0.4 [0.002, 0.008] | -20 flat / -20 flat (BOUNDED) | 383 (UNBOUNDED, q 1.67) |

**Route A reading as frozen: NOT DECIDED (A2 BLIND in the frozen window).** Information reading: bounded in l
wherever the background is classical, with the twin biting. No l-rising growth is seen in the post-shock window
beyond what shrinks under radial refinement.

## Route B: the scheme

**B(i) (`b1_report.out`, C_s = 0).**
- The frozen-state non-spherical growth of BL2D1's operator, sigma_B at N 800 / 1600 / 3200 (f = 0.5):

  | row | sigma_B |
  |---|---|
  | form b 0.8 | 310 / 753 / 1843 |
  | form b 0.4 | 268 / 497 / 1186 |
  | m6 | 538 / 1041 / 2269 |

- At all 9 (row, f) states, slope against 1 / d(alpha) is 0.71-1.39, with angular period 2.0-2.2 cells at the axes.
  Reading: **GRID MODE**.
- For comparison, A2's continuum Gamma at the matching grid l (12 / 32 / 64) is:
  - form b 0.8: 123 / 241 / 376;
  - m6: 12 / 52 / 63.
- Mechanism (pre-freeze planar algebra, section 0, now seen in the real operator):
  - the nodal gradient averages over two alpha cells, so an alpha checkerboard of radial displacement feels no
    acoustic restoring force;
  - the centred-Jacobian term (grad xi)^T grad h still acts on it, with imaginary growth i G / dr;
  - its rate is about sqrt(G / dr), and G is itself grid-limited at the shock.
  - In the continuum that term is dominated by -c^2 k^2.

**B(ii) stabiliser.**
- The angular hourglass viscosity nu (L u_r e_r + L u_t e_alpha) is zero on spherical data: the worst
  |a_stab| / |acc| is 4.1e-14 at C_s = 16 (`b2_inactive.out`).
- The frozen coefficient rule fails for every C_s (form b 0.8, f 0.25, N 3200: sigma_B about 1273 for all C_s; the
  surviving mode is smooth in alpha, radial period 4.5). So `cs_chosen.txt` = none.
- At C_s = 16 the checkerboard is gone from the form rows (angular period 65 / 129 cells). m6 keeps a weaker
  checkerboard, 85-200.

**Known answers at C_s = 16 (INFORMATION, because no coefficient was selected), `parts_E.jsonl`:**

| row | N | BL3 T0 | BL2D1 T0 | stabilised T0 | within 2 dt of BL3 |
|---|---|---|---|---|---|
| m6 | 1600 | 0.30869 | 0.29031 | 0.30869 | yes (equal) |
| m6 | 3200 | 0.30034 | 0.26322 | 0.30034 | yes (equal) |
| form b 0.8 | 1600 | 0.13938 | 0.13338 | 0.13938 | yes (equal) |
| form b 0.8 | 3200 | 0.14116 | 0.10375 | 0.14022 | **no (10 dt early, 0.7 %)** |
| form b 0.4 | 1600 | 0.10750 | 0.10750 | 0.10750 | yes |
| form b 0.4 | 3200 | 0.10488 | 0.09428 | 0.10488 | yes (equal) |

- At N 800 every T0, and v3smax at every rung, equal BL3's.
- Every T_half equals BL3's bit for bit.
- KB-2's D ladder was not rerun (the stabiliser is at most 3e-13 at t_meas there).

**Twin TB (C_s = 0, `parts_TB_E.jsonl`):** it reproduces BL2D1's early T0 exactly at 1600 and 3200 for all three
rows (0.29031, 0.26322, 0.13338, 0.10375, 0.10750, 0.09428). The twin bites.

**Deformed ladder:** not run. By the frozen order it needs a selected coefficient and passing KB-1 / KB-2.
BL2D1's l1 / l2 jump statistics stand as BL2D1 reported them (information only, measured before the growth window).

## Not covered

- Finite time and linear analysis only.
- Axisymmetry only; no azimuthal m != 0 modes.
- The PN stiffness-only system with one data shape.
- The window itself is post-shock. No weak-solution theory and no shock-front (Majda-type) stability is computed
  here, and the continuum statement there rests on A2's resolution trend, which is information.
- The stabiliser is one family (an angular velocity hourglass viscosity). It cannot touch the radial grid mode of
  the undissipated 1-D shock that BL3's scheme also carries.
- What would decide it: a 1-D and 2-D scheme with shock capturing (artificial viscosity in both, the same on the
  sphere), so that a post-shock T0 or a better window end (for example the steepening time) is a continuum
  quantity. That needs a new frozen lane.

## Compute

About 50 min in all, one process at a time, nice 17, peak well under 1 GB, memory free 93 %.
- A1: about 1 min.
- A2 and D1: about 7 min.
- B(i) and calibration: about 20 min.
- TB and the stabilised sphere E runs: about 20 min.
