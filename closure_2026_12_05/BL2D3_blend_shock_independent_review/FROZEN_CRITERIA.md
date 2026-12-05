# BL2D3 frozen criteria: independent hostile review of BL2D2's three information claims (C1 grid mode, C2 bounded symbol, C3 shock before T_half)

Committed ALONE, before any script, run or number of this lane. Departures go only in an append-only
`DEPARTURES.md`, each committed alone before it is used, each saying which numbers had been seen.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Cold dark energy is a
gravitating field component, never a particle. **This lane changes no gate word** (G8b and its limit L5 stay as the
owner recorded them, `closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md:45-49`) and edits no frozen table.
**Footing-independent:** the harness under review has no a0 (Lagrangian PN charge-velocity system with h = F'(Pi)
only); nothing in this lane depends on canonical or alternative footing.

## 0. What was read before this file (disclosed)

- BL2D2: FROZEN_CRITERIA.md, RESULT.md, DEPARTURES.md (D1) in full. Its scripts (bl2d2.py, a1_symbol.py,
  b1_gridmodes.py, a2_per_l.py) were NOT opened, and will be opened only after this lane's own numbers exist, and only
  to locate a difference (said in REVIEW.md if done).
- BL3: `closure_2026_11_06/BL3_blend_3d/bl3.py` (lines 1-245) and README.md; T_half / T0 values of the three rows at
  every N from `parts.jsonl` (b0.8: T_half 0.0677-0.0722; b0.4: 0.0449-0.0531; m6: 0.2282-0.2309).
- BL2D1: `bl2d1.py:1-200` (stencil), and the sph E-run J-event labels in `parts_E.jsonl` (T_half at label a about
  1.078 (b0.8), 1.039 (b0.4), 1.144 (m6), N 800-3200).
- `closure_2026_11_06/MS3_moving_sun_light/hydro_ms3.py:1-30, 100-175` (HLL flux), and the header of
  `closure_2026_12_04/MSC1_moving_sun_inner_core_at_p9/msc1_hydro.py` (READ ONLY; nothing there is run or copied).
- No number of this lane exists yet. BL2D2's quoted times (steepening 0.016 / 0.009 / 0.225; T_half above) are known.

## 1. The system and data (from BL3; path:line)

- Lagrangian spherical (d = 3) scheme `closure_2026_11_06/BL3_blend_3d/bl3.py:64-78`: labels a in [0.25, 3.25]
  (`:67`), cell mass m = Pi_0 x cell volume (`:69-70`), cells with m <= 0 have h = 0 (`:75-76`), a = -grad h at nodes
  (`:77`), end nodes ballistic (`:77`, a_[0] = a_[-1] = 0).
- h = F'(Pi): form rows h = b f'(Pi / b) (`:41`) with f'' the AC21 iter_6 pieces
  (`action_search_2026_11_05/AC21_smooth_3d/iter_6_fast_decay/form.json`; antiderivative `bl3.py:24-37`, f'(q) = q for
  q >= 1); m6 h = Pi^5 (`:45`).
- Data (`:51, :57`): Pi_0(a) = tanh(2.5 (a - 1)) + 0.1 sin(2 (a - 1)), v_0(a) = 0.1 cos(1.3 (a - 1)) + 0.05, X(a, 0) = a.
- Rows reviewed: form_v3s_b0.8, form_v3s_b0.4, count_m6 (BL2D2's three).
- Continuum form used here (Eulerian, r > 0): d_t Pi + v Pi_r + Pi v_r + 2 Pi v / r = 0, d_t v + v v_r + h_r = 0.
  Sound speed c^2 = Pi h'(Pi). Riemann variables w_pm = v pm phi(Pi), phi(Pi) = int_0^Pi c(p) / p dp; along
  dr/dt = v pm c: dw_pm/dt = -/+ 2 c v / r. (Derived in the script by sympy from the two equations, residual printed.)

## 2. C3 (shock before T_half): method of characteristics

**Route.** Own Massau characteristic lattice (`moc.py`), written from section 1, no code from BL2D2 or BL3:
- Feet on t = 0 in the stiff region r in [1 + x_min, 3.25], spaced uniformly in initial acoustic time
  tau = int dr / c(r, 0) with step dtau (so every lattice layer advances about dtau / 2 in time).
- Point P(j, k) = intersection of the C+ line from foot j and the C- line from foot k > j, from its two parents
  P(j, k-1) and P(j+1, k): predictor with parent speeds and sources, then two trapezoid corrector passes (second order).
  Pi from phi^-1: m6 exact power law; blend by a tabulated G(Q) = int_0^Q sqrt(f''(q) / q) dq (exact power law on the
  first piece, Gauss-Legendre on the others, 2 (sqrt Q - 1) + G(1) above q = 1), inverted by Newton with the exact
  derivative; inversion error printed (must be <= 1e-11 relative).
- Material label along the lattice: the charge M = int Pi r^2 dr from the switch obeys dM/dt = +/- c Pi r^2 along
  C+/-; M is carried along C+ and checked against the C- value (discrepancy printed); a = M_0^-1(M); classical
  J = Pi_0(a) / Pi (J <= 1/2 is BL3's T_half event in the continuum).
- Breaking: C+ lines j, j+1 have crossed when, along a C- line, t(j, k) - t(j+1, k) <= 0 (the C- line meets them in
  reversed order); likewise C- crossing along a C+ line. Crossing time per cell by linear interpolation of that time
  difference between successive lattice points; points whose parents are past a crossing are flagged and never used.
  t_b = the earliest crossing time; reported with its place (r, label a, c there, which family). Run to
  1.5 x T_half(BL3 at 51200) or the first crossing, whichever is first, and no further.
- Soft side (a < 1, h = 0): ballistic, X = a + v_0(a) t; no crossing while d_a v_0 >= 0 (checked on the grid of the
  domain [0.25, 1]; stated analytically).
- Ladder: dtau = 2e-3, 1e-3, 5e-4, 2.5e-4 (four rungs; a fifth, 1.25e-4, if memory allows); x_min = 0.02. Edge test:
  x_min = 0.04, 0.02, 0.01 at the second-finest dtau. Converged: the last two successive differences of t_b shrink by a
  factor >= 1.8 and the finest difference is <= 2 % of t_b; err_b = |t_b(finest) - t_b(next)|; Richardson value
  reported. Edge-insensitive: x_min changes t_b by <= max(err_b, 0.5 % of t_b).

**Known answers, run and committed before any graded number:**
- KA-a Burgers: planar (d = 1), h = Pi^2 (then c = sqrt 2 Pi, lambda_pm = w_pm, two uncoupled inviscid Burgers
  equations). Data w+ = 2 + 0.3 sin(2 pi x), w- = -2 + 0.2 sin(2 pi x + 1) on [0, 10]. Known t_b = 1 / (0.6 pi)
  = 0.530516 (C+ family). Pass: |t_b - known| <= 1e-3 at the finest rung and the error falls along the ladder.
- KA-b p-system, Lax: planar gamma = 2 gas (h = Pi, c^2 = Pi, phi = 2 sqrt Pi), simple wave w+ = 3,
  w- = -1 + 0.25 sin(2 pi x) on [0, 10]. Lax's breaking time for a simple wave t_b = -1 / min_x d_x lambda_-(x, 0)
  with lambda_- = (w+ + 3 w-) / 4: t_b = 1 / (0.375 pi) = 0.848826 (C- family). Pass as KA-a.
- KA-c no breaking, d = 3: homologous expansion v = H(t) r, Pi = Pi_c (1 + H_0 t)^-3, H = H_0 / (1 + H_0 t),
  H_0 = 0.5, on r in [1, 3]: once with h = Pi^5 (Pi_c = 0.9) and once with the b = 0.8 blend (Pi_c = 0.7, so Pi / b
  crosses the pieces 3 -> 2 -> 1 by t = 1.5). Run to t = 1.5. Pass: no crossing, and max relative error of Pi and v
  against the exact solution <= 1e-5 at the finest rung (this tests the d = 3 sources, the blend inversion and the
  m6 inversion).
- Twin TC (planted late breaking): KA-a's solver with Burgers data scaled so t_b = 2 x 0.0677 (later than the b0.8
  T_half) and, as its partner, t_b = 0.5 x 0.0677. Run to T_end = 0.0677: the first must read "no breaking before
  T_half", the second must read breaking at 0.03385 within 1e-3; then the first, run on to 0.2, must find 0.1354
  within 1e-3. If any of KA-a, KA-b, KA-c or TC fails: C3 reads NOT GRADED (KNOWN ANSWER: which).

**Words for C3 (per row, then overall).** Let T_h = min over BL3's ladder of T_half (b0.8 0.06771, b0.4 0.04488,
m6 0.22821).
- Row **BREAKS BEFORE T_half** if t_b converged and t_b + 2 err_b < T_h, edge-insensitive, and the breaking point is
  in |a - 1| < 0.5.
- Row **NO BREAKING BEFORE T_half** if t_b converged with t_b - 2 err_b > T_h, or the lattice reaches T_h (all of
  |a - 1| < 0.5 outside the x_min sliver covered) with no crossing at the two finest rungs.
- Otherwise row **NOT GRADED** (CONVERGENCE, EDGE or MARGIN: which).
- **C3 STANDS** if every row BREAKS BEFORE T_half, each t_b lies within [0.67, 1.5] x BL2D2's quoted time (0.016,
  0.009, 0.225), and BL3's T_half label (section 0) lies inside the domain of influence of the breaking point by
  T_half (|r_half - r_b| <= max |v| + c over the lattice x (T_h - t_b)), so the J <= 1/2 event is downstream of the
  shock.
- **C3 STANDS WITH LIMITS** if every row BREAKS BEFORE T_half but a date falls outside the [0.67, 1.5] band or the
  T_half point lies outside the domain of influence (then that row's T_half is not shown to be post-shock).
- **C3 DOES NOT STAND** if any row reads NO BREAKING BEFORE T_half (the reading is said per row).
- Any row NOT GRADED and none NO BREAKING: C3 NOT GRADED (which row, which reason).

**What happens where c -> 0 or changes sign (stated, not merged).** Per row, from exact polynomials: (i) the sign of
f'' on every piece (c^2 < 0 at Pi > 0 anywhere = LOSS OF HYPERBOLICITY); (ii) the power of c near the switch
(c ~ Pi^p) and whether the switch is a degenerate (sonic) front: c -> 0 at a material surface, both speeds -> v;
(iii) genuine nonlinearity 1 + dln c / dln Pi > 0 on every piece (if it fails somewhere, non-classical waves can
occur there; said, with the Pi range); (iv) the soft side c = 0 identically (pressureless; weakly hyperbolic, a Jordan
block in Eulerian density, no complex speed). The breaking point is classified: ORDINARY COMPRESSIVE SHOCK if c > 0
there, the family is genuinely nonlinear there and it is not within the x_min sliver; DEGENERATE FRONT if it is at the
switch (c -> 0); LOSS OF HYPERBOLICITY only if c^2 < 0 is found.

## 3. C1 (grid mode of BL2D1's scheme)

**Route.** Own frozen-coefficient (von Neumann) symbol of BL2D1's stencil (`bl2d1.py:109-126`, read for its
stencil only): on a planar toy sector (radial label x, angular label y = r alpha, periodic in y, axes and curvature
dropped), background node positions uniform, background h with gradient G along x and c^2 = Pi h', linearised by hand:
delta acc = (delta J)^T grad h - grad_nodal(delta h), delta h = -c^2 delta A / A per cell, with BL2D1's nodal
gradient (two-cell average of one-cell differences) and centred two-cell Jacobian. The 2 x 2 symbol M(theta_x,
theta_y); growth rate = max over theta of Re sqrt(mu(M)).
- Check S1 (algebra): the toy acc coded explicitly on a periodic planar mesh, finite-differenced with a Fourier mode,
  equals M to <= 1e-6 relative at 20 random (theta_x, theta_y).
- Check S2 (it is BL2D1's operator): BL2D1's own `Sim.acc` (module imported read-only, t = 0 spherical state, m6 and
  form_b0.8, N 800) applied to a mode cos(theta_x i) (-1)^j e_r and cos(theta_x i) e_r in a sector around
  alpha = pi / 2, at 5 nodes in 1.1 <= a <= 1.4: the radial response equals the toy prediction with local G, c^2,
  dr, r d alpha to <= 5 % (theta_y = pi: G term only, no acoustic restoring; theta_y = 0: acoustic plus G).
- Ladders (graded): (L-co) dr and d alpha refined together as BL2D1 (N, Nth) = (800, 32), (1600, 64), (3200, 128),
  (6400, 256); (L-alpha) dr fixed at N 1600, Nth = 32, 64, 128, 256; (L-r) Nth fixed at 64, N = 800 ... 6400. Each with
  (G1) a smooth G (t = 0 value at a = 1.2, row m6 and b0.8) and (G2) a grid-limited G = dh / (2 dr) with dh the h jump
  across a two-cell shock (dh from the t = 0 h range 0..h(Pi_0 = 0.5), stated).
- Stabiliser: BL2D2's angular hourglass viscosity as written in BL2D2 FROZEN_CRITERIA.md section 3 B(ii) (its text,
  not its code): a_stab = nu (L u_r e_r + L u_t e_alpha), L = second difference in j, nu = C_s sqrt(|acc| / dr). Its
  symbol: L -> -4 sin^2(theta_y / 2). Growth with the stabiliser from sigma^2 - nu L sigma - mu = 0 per mode, C_s = 16.
  Spherical case = theta_y = 0: L = 0 exactly.

**Words for C1.**
- **C1 STANDS** if (a) the theta_y = pi mode of the toy (S1, S2 passed) grows with no acoustic restoring force,
  (b) in L-alpha (dr fixed) the growth rate rises with 1 / d alpha with log-log slope >= 0.5 over the four rungs
  (so the 1 / d alpha law is a property of the angular resolution), (c) with the stabiliser it falls by >= 10 x on
  every rung, and (d) the stabiliser symbol is exactly zero at theta_y = 0.
- **C1 STANDS WITH LIMITS** if (a), (c), (d) hold and the 1 / d alpha slope >= 0.5 appears only when dr is refined
  with d alpha (L-co, or L-r), not in L-alpha: then "a checkerboard grid mode removed by a stabiliser zero on
  spherical data" stands, and "rate rising like 1 / d(alpha)" is a co-refinement artefact (the rate is set by dr and
  G); said with the law found.
- **C1 DOES NOT STAND** if the theta_y = pi mode has an acoustic restoring force in BL2D1's operator (S2 shows
  restoring of order c^2 / dr^2), or it does not grow, or the stabiliser does not damp it by >= 10 x, or the stabiliser
  symbol is nonzero at theta_y = 0.
- S1 or S2 fails: C1 NOT GRADED (which check).
- Information (not graded): BL2D2's sphere table in RESULT.md is read as printed (one sphere T0 differs: form b0.8,
  N 3200, 0.14022 against 0.14116); whether a stabiliser zero at theta_y = 0 can change a spherical number in finite
  precision is said in words, with the toy's theta_y -> 0 growth near a grid-limited G.

## 4. C2 (continuum symbol bounded in K)

**Route.** Own sympy derivation from the Eulerian equations of section 1 (first-order form, not BL2D2's Lagrangian
second-order form), axisymmetric, variables (delta Pi, delta v_r, delta v_alpha), frozen coefficients including every
zeroth-order term (background Pi, v_r, Pi_r, v_r', 2 v / r, curvature terms); perturbation exp(sigma t + i k_r r +
i K r alpha).
- Sign-convention checks (must hold before grading): (K1) uniform gas at rest: sigma = pm i c |k| (no growth);
  planar moving gas: sigma = -i (v pm c) k (a wave moving at v pm c); (K2) a planted c^2 < 0 (h' < 0): sigma real and
  proportional to |k| (Hadamard growth; the check must read UNBOUNDED). Fail: C2 NOT GRADED (SIGN).
- Principal part: eigenvalues -i v.k and -i v.k pm i c |k|, real speeds iff c^2 >= 0.
- Symmetriser bound: with S = diag(c^2 / Pi, Pi, Pi) the principal part is anti-Hermitian, so for every k,
  Re sigma <= lambda_max(Herm(S^1/2 B S^-1/2)) =: beta(r), K-independent, wherever c > 0. Computed in the script.
- Numbers: at t = 0 data for the three rows on 200 points of the stiff side 1 < a < 1.5 (including the switch layer,
  c down to 1e-8), max Re sigma over k direction (36 angles) at |k| = 10^1 ... 10^8.
- **C2 STANDS** if K1 and K2 pass, c^2 >= 0 everywhere on the stiff side (exact polynomial check), and at every point
  max Re sigma(|k| = 1e8) <= 1.05 max Re sigma(|k| = 1e5) and <= beta(r) + 1e-6 relative.
- **C2 STANDS WITH LIMITS** if that holds on the stiff side but the bound beta(r) grows without limit as the switch is
  approached (c -> 0), so "bounded in K" holds point by point but not uniformly in r; or if the soft side (c = 0) shows
  algebraic (Jordan-block) growth proportional to K t in the Eulerian density (stated as weak hyperbolicity; it is
  absent in Lagrangian displacement variables, which is BL2D2's form). The limit is said.
- **C2 DOES NOT STAND** if any stiff-side point has max Re sigma rising with |k| (ratio > 1.05 per three decades at
  large k) or c^2 < 0 at Pi > 0.
- Information only: the same evaluated at one classical pre-breaking state from the MOC lattice (t = 0.5 t_b), if
  available.

## 5. Information items (not graded; REVIEW.md)

1. BL3's recorded word (README.md "Label") and the lines it uses (C1-C3 jump statistics at t_meas = 0.01; crossing
   lines sigma_half, sigma_0 from T_half / T0): which survive if C3 stands, decided by t_b against t_meas = 0.01 and
   by the domain of influence of the breaking point at the switch node. No gate table edited, nothing proposed for it.
2. Jump conditions: which follow from which conservation law of the action (charge, momentum, energy, and the
   velocity / Bernoulli form of an irrotational flow); a barotropic flow cannot keep all three across a compressive
   shock; what the action does not fix.
3. Shock-capturing solver in the record: MS3's HLL (origin, conserved variables, EOS, what it would need for the
   blend). READ ONLY.
4. A proposed L5 wording (<= 6 lines) and the single calculation that would settle the post-breaking regime.

## 6. Compute and order

- At most 2 processes, `caffeinate -i nice -n 17 python3 -I -B`, about 2 hours in all; `memory_pressure | tail -1`
  before a heavy stage, go at >= 20 % free. Scratch in `work/` (git-ignored by a `.gitignore` in this folder).
- Order: this file alone; then scripts and known answers (KA-a, KA-b, KA-c, TC, S1, S2, K1, K2) with outputs; then the
  graded runs; then REVIEW.md. Lattice memory: one layer at a time (O(M) memory).

## 7. Not covered (stated now)

Spherical symmetry for C3 (no non-spherical breaking); the classical solution only up to the first crossing (nothing
after breaking is computed); the x_min sliver at the switch is not in the lattice (bounded by the edge test); C1 by a
planar toy without axes or curvature (BL2D2 locates its mode at the axes; the axis stencil is not in the toy, S2 checks
the operator only at alpha = pi / 2); C2 is a frozen-coefficient statement, not a well-posedness proof.
