# H2N2 frozen criteria: G8b (H2) step 2 by an analytic lower bound on the gradient operator, at P9 and at mu_K = 0

Committed ALONE, before any script or graded number of this lane. Departures go only in an append-only
`DEPARTURES.md`, each saying which numbers had been seen. kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical
a0 = 9.3603e-11, alt 1.1312e-10 m/s^2). Rule 6 and P9 stay ADOPTED. Adopts nothing. Cold dark energy is a gravitating
field component, never a particle.

## 0. Inventory and what this lane is NOT blind to

- **Lane id free:** `ls closure_2026_12_04` shows no H2N2 folder; `git log --all --oneline --grep=H2N2` is empty.
- **Step 2 is H2N1's definition, unchanged.** H2N1 (`closure_2026_12_04/H2N1_h2_nonradial_pi6_at_p9/`, criteria
  d10bb6a4cc, outputs 008bb4a603 / 8533354881, RESULT 38f31fb642 / 84022c4c5f) wrote step 2 from ARA2's H2 wording
  (ARA2 `FROZEN_CRITERIA.md` line 60, "positive gradient energy", "elliptic") as LINEAR positivity: pointwise G1-G5 on
  backgrounds B1-B5 for every direction, and per angular order l the khronon form A-hat_l, the gradient operator
  V_l = (M - 1) L-hat_l^-1 + diag(gamma_L Theta_i) at mu_K = 0 and the omega^2 spectrum (V x = omega^2 A^-1 x) all
  positive, with ladder and precision lines. This lane does not redefine it. BL3's sense of "non-radial" (the nonlinear
  crossing of a non-spherical switch surface, Kato theory) is not tested here either and stays open.
- **What H2N1 has shown (all read in full before this file):**
  - Pointwise G1-G5 hold on both footings at P9 and at mu_K = 0 (1073 / 1089 points, 2000 directions; worst B4 point
    s = 9.46e3 L*, q 5.7e-4 / 3.8e-4, c^2 8.41e-23 / 1.53e-23); routes agree; G2 min lambda(S_P) = 1.0.
  - Per l = 0-8 on B3 / B4 / B5, both brackets (M_lo = min M_T, M_hi = max M_L), nd 16/20/24: A-hat and V positive
    definite, V >= gamma min Theta, every omega^2 > 0. Ladder: A-hat <= 2.1 %, omega^2 <= 1.7 % (pass);
    lambda_min(V_l) misses (B4 up to 44 %, B5 up to 23 %) on both footings. Precision 30 vs 40 digits: canonical
    2.86e-11 (pass), alt 4.45e-10 (miss; it is lambda_min(A-hat) on B5 l = 1, A_min 1.6188171134770e-20 vs
    1.6188171141976e-20).
  - Smallest V_l eigenvalues: B4 6.2058e-4 / 4.0229e-4 (nd 24, l 8 lo), B5 0.500001 (both footings).
  - Its POST HOC (D5, ungraded) float64 ladder to nd 96: on B4 lambda_min(V_l) falls roughly as nd^-1.7 (canonical l 0 lo:
    1.48e-3, 9.78e-4, 7.09e-4, 4.33e-4, 2.19e-4, 1.36e-4, 7.0e-5 at nd 16, 20, 24, 32, 48, 64, 96; alt l 0 lo 9.56e-4 ->
    4.54e-5); the hi bracket 3.26e-2 -> 1.22e-3 (canonical). On B5 the lo bracket sits at 0.5 on every rung and the hi
    bracket falls 1.516 -> 0.518 (canonical), 1.245 -> 0.513 (alt) toward 0.5 = gamma_L. min_i gamma Theta_i on the
    grid: B4 3e-12 / 6.3e-13, B5 7.5e-7 / 1.6e-7 at nd 96.
  - Twins: TW1 noscreen min omega^2 -0.14744782 / -0.059234171 (FBR1's values), rho_tau < 0; TW2 Theta -> -f'' on B4,
    min omega^2 -399 / -601 / -866 (canonical) and -296 / -447 / -643 (alt) at nd 16 / 20 / 24; TW3 h < K counter-instance.
  - Lean `H2N1.lean`: the pointwise symbol statements L1-L5 certified under I1-I6; its MUTATE file fails.
- **Numbers this lane computed before this file (disclosed):** from H2N1's `domain_profiles` at nd 24 (no eigenvalue
  computed): M - 1 = 1.78e-7 / 6.33e-6 (B4 lo / hi, canonical), 1.53e-7 / 4.82e-6 (alt); B5 3.98e-4 / 102.2
  (canonical), 3.43e-4 / 75.0 (alt); min_i gamma Theta_i at nd 24 = 4.00e-12 / 8.35e-13 (B4), 1.00e-6 / 2.09e-7 (B5),
  at the outermost cell; gamma Theta = 0.5 at the innermost cell; q_min on the cell centres 5.58e-4 / 3.77e-4 (B4),
  1.25e-2 / 8.44e-3 (B5); mu^2 = (mu_K L*)^2 = 4.709e8 / 5.244e8.
- **Why H2N1's ladder missed (worked out by hand before this file, to be written in DERIVATION.md):** in the
  continuum, V = (M - 1) K L^-1 + G with L^-1 compact and G = gamma_L Theta(r) a multiplication operator. The bottom of
  the spectrum of V_l is therefore gamma_L inf Theta over the domain, and it is the bottom of the ESSENTIAL spectrum, at
  the domain edge where Theta is smallest; it is not an isolated eigenvalue. A grid reaches it only when it can localise
  a function at that edge with (M - 1) h^2 << gamma Theta there; on B4 / B5 this needs cell widths many orders below
  what any cells-per-decade ladder gives. So the plain-L2 smallest eigenvalue is pre-asymptotic on every practical rung:
  on B4 it falls as a fractional power of nd toward a limit of order 1e-12, and on B5 it sits on the plateau 0.5 set by
  the innermost cells (Theta = 1). A relative extrapolation line on that quantity tests the grid, not the operator.
  Hence the choice of weighted norm below. This choice is made with H2N1's numbers in view and is disclosed as such.

## 1. The claim to establish (per footing, per background, every l >= 1, every admissible perturbation)

With V the gradient operator of H2N1 at mu_K = 0 (Xi-sector operator after eliminating dP and dphi; in Fourier
V(xi) = Omega^2 / (rho_tau |xi|^2)), admissible perturbations = square-integrable u on the graded domain with H2N1's
boundary conditions (regular / Neumann inner face, Dirichlet outer face):

- **(C-w), primary, Theta-weighted norm:** <u, V_l u> >= c_w <u, u>_w with <u, u>_w = int gamma_L Theta(x) u^2 dV and
  **c_w = 1**, on every graded background, both footings, every l (indeed V >= G as forms on the full 3-D operator).
- **(C-2), plain L2 (volume) norm:** <u, V_l u> >= c <u, u> with **c = gamma_L inf_Omega Theta** on the graded domain
  Omega, reported per background and footing with the radius where it is attained (expected: the outer edge of the graded
  domain on B4 and B5; Theta = 1 everywhere on B3 and B2, so c = gamma_L there).
- **Sharpness (to be shown, not assumed):** c is the infimum of the L2 spectrum of V_l (bottom of the essential
  spectrum), and c_w = 1 is the infimum of the weighted spectrum. Neither is an eigenvalue in general.
- **Consequence for omega^2:** with A-hat_l > 0 (I5: rho_tau > 0) and (C-2), every omega^2 = <x, V x> / <x, A^-1 x> > 0.
- **Background inequalities (hypotheses):** I1 K > 0; I2 gamma_L > 0; I3 Theta = f''(q) >= 0, and > 0 where q > 0
  (H2N1 S4 exact Sturm counts; A q^4 on (0, 1/2], A = 734183424/8922115); I4 H >= K (W convex, M >= 1); I5 rho_tau > 0;
  I6 mu_K^2 >= 0.
- **Boundary behaviour, stated not hidden:** inf Theta over an UNBOUNDED domain is 0 on B4 and B5 (q -> 0 at large
  radius, Theta = A q^4 there), so (C-2) holds with c > 0 only on the bounded graded domains B4 [1e-2, 1e4] L*,
  B5 [1, 1e6] L*, B3 [1e-4, L*] r_M (H2N1's). The lane reports c(R) at several outer radii R inside each background's
  solved range and how it falls with R. (C-w) keeps c_w = 1 at every R (the weight carries the fall). Minkowski B1 has
  Theta = 0 and M = 1, so V = 0 identically: degenerate, c = 0, not graded (as H2N1). B2 FRW: c = gamma_L Theta(2) = 1/2
  from the symbol (one point, every direction).
- **P9, information:** the same elimination at mu_K = 1e9 / Mpc gives V9 + K L^-1 >= G K / (K + G mu^2) (the gradient
  part, with the Jeans / mass term -K L^-1 split off); c9 = inf over Omega of that multiplier is reported, not graded.
  The Jeans branch stays ungraded (a mass term the H2 wording does not cover).

## 2. Route (i), analytic (`DERIVATION.md`, every algebraic step checked by `h2n2_derivation.py`, sympy)

- D1 elimination: for the PN quadratic action with a position-dependent G(x) = gamma_L Theta(x) and H(x), the
  Xi-sector operator is T = D (H + D* G D)^-1 D* (D = div), and T^-1 = A_H^-1 + G with A_H = D H^-1 D* (Woodbury);
  checked exactly on random rational matrices (D rectangular, H SPD, G diagonal > 0) and on the Fourier symbol
  (Sherman-Morrison, H2N1 S2).
- D2 V = T^-1 - K L^-1, L = D D*: per-l identity Y^-1 - K L^-1 = K (M - 1) L^-1 + G for H = K M (H2N1's bracket form),
  exact.
- D3 I4 gives A_H <= L / K as forms (H^-1 <= 1/K pointwise), hence A_H^-1 >= K L^-1 (inverse is operator-monotone
  decreasing on positive definite operators), hence V >= G >= c. The monotonicity is a standard theorem; it is checked
  on exact random instances, not certified in Lean.
- D4 Fourier symbol at mu = 0: V(xi) = G + 1/qH - K/|xi|^2 >= G, with |xi|^2 - K qH = sum xi_i^2 (1 - K/h_i) >= 0.
- D5 P9: chi9 <= 1/G + mu^2/K, so 1/chi9 >= G K / (K + G mu^2) (residual form, exact).
- D6 discrete congruence used by route (ii): L (V - s W) L = (M - 1) K L + L (G - s W) L, W = I (L2) or W = G
  (weighted), so Sylvester inertia counts eigenvalues below s from a banded LDL^T.
- D7 sharpness: a Weyl sequence (functions supported in shrinking shells at the edge radius) drives the Rayleigh
  quotient of V to gamma_L Theta(edge); written out, with the compactness of L^-1 on the bounded domain stated.
- Route (i) PASSES if every sympy check returns residual 0 (or the exact instance inequality holds).

## 3. Route (ii), numerical (`h2n2_numeric.py`)

- Operator: H2N1's discrete V_l and A-hat_l, built by H2N1's own `domain_profiles` and `grid_r` and V3X's `tridiag`
  (imported read-only from `h2n1_numeric.py`; H2N1's background arrays COPIED into this lane's `ckpt/`, sha256 listed,
  not committed). B3, B4, B5; brackets lo / hi; l = 0..8 (l = 1..8 graded, l = 0 reported).
- Quantities per case and rung, by bisection on Sylvester inertia (banded LDL^T of the D6 congruence, mpmath):
  lambda_w = smallest eigenvalue of the pencil (V_l, G_l) (the weighted norm of (C-w)); lambda_2 = smallest eigenvalue of
  V_l (plain L2); lambda_A = smallest eigenvalue of A-hat_l (tridiagonal Sturm count). Bisection to 1e-13 relative.
- Ladder: nd = 24, 48, 96, 192 cells per decade.
- Extrapolation (fitted-exponent Richardson, i.e. Aitken): E_a from rungs (24, 48, 96), E_b from (48, 96, 192),
  E = x3 - d2^2 / (d2 - d1), d1 = x2 - x1, d2 = x3 - x2; if |d2| <= 1e-12 |x3| the sequence is converged and E = x3;
  if d2 / d1 is not in (0, 1) and not converged, the case is NOT EXTRAPOLABLE (a line miss). Also reported: two-rung
  Richardson with p = 2 from (96, 192).
- **Graded lines (every graded case: B3 / B4 / B5, lo / hi, l = 1..8, each footing):**
  - N1 every rung: lambda_w >= 1 - 1e-12, lambda_2 > 0 and lambda_2 >= gamma min_i Theta_i (1 - 1e-12) >= c,
    lambda_A > 0.
  - N2 weighted extrapolation stable: |E_b - E_a| <= 0.05 |E_b| for lambda_w.
  - N3 at or above the analytic bound within 5 %: E_b(lambda_w) >= 0.95 c_w = 0.95.
  - N4 precision: lambda_w, lambda_2, lambda_A agree between 50 and 60 digits to 1e-10 relative on every case and rung.
- **Reported, not graded:** the L2 extrapolations E_a, E_b of lambda_2 and their relation to c (pre-registered
  expectation from section 0: pre-asymptotic on B4 / B5; on B5 lo E_b ~ 0.5 >> c; on B4 E_b of order 1e-6 to 1e-5 or
  unstable); an edge-localised test function's Rayleigh quotient on the nd 192 grid against c (D7 on the grid).
- The numerical route PASSES on a footing if N1-N4 hold on every graded case of that footing.

## 4. Calibration (before any graded case is read)

- **K1:** the lane's bisection reproduces H2N1's stored lambda_min(V_l) (`ckpt/spec_*_dps30.json`, field V_min) on B4
  and B5, both brackets, l = 0..8, nd 20 and nd 24, both footings, to 1e-6 relative; and A_min there to 1e-6 relative.
- **K2 (toy with a known spectrum):** on [0.1, 1] (Neumann inner, Dirichlet outer, as the lane's operator), l = 1,
  V = 10 L^-1 + diag(D), D(r) = 0.5 (2 - r) (minimum 0.5 at the outer edge). Known: inf of the L2 spectrum = 0.5
  (Weyl, D7), inf of the weighted spectrum = 1. The extrapolation E_b of each must recover its known infimum within 1 %.
  Information row K2c: D(r) = 0.5 (0.1 / r)^8 on [0.1, 1000] with (M - 1) = 1e-6 (an edge-minimum that decays like
  B4's), reported to show how the L2 extrapolation behaves when the infimum sits in the essential spectrum.
- If K1 or K2 fails on a footing: **NOT DECIDED (CALIBRATION)** on that footing.

## 5. Twins that must bite

- **TW-S (wrong-sign Pi^6, H2N1's TW2):** Theta -> -f''(q) on B4 lo, l = 1..8. (a) The lane's analytic check must flag
  the hypothesis G >= c > 0 as violated; (b) lambda_2 < 0 on every rung 24..192; (c) H2N1's own `run_case` (redirected
  to this lane's ckpt) at nd 24 reproduces min omega^2 -865.89 / -643.37 to 1e-6 relative.
- **TW-N (no-screen, H2N1's TW1):** V3X's noscreen background, l = 0..4, nd 16, both brackets, via H2N1's `run_case`
  redirected: min omega^2 reproduces -0.14744782 / -0.059234171 (FBR1) to 1e-6 relative; the lane flags c = 0
  (gamma_L = 0) and lambda_A < 0 (I5 violated).
- **TW-L (Lean):** see section 6.
- If a twin does not bite: **NOT DECIDED (CALIBRATION)**.

## 6. Lean (Mathlib), `H2N2.lean` and `H2N2_MUTATE.lean`

- Over the reals, certified under the stated hypotheses:
  - T1 (pointwise integrand, plain norm): for m >= 0, Q >= 0 (the value of the positive compact part), and
    D_i >= c for every i in a finite index set, m Q + sum D_i u_i^2 >= c sum u_i^2.
  - T2 (weighted norm): under the same, m Q + sum D_i u_i^2 >= 1 * sum D_i u_i^2.
  - T3 (Fourier symbol): K > 0, h_i >= K, xi != 0, G >= c: G + 1/qH - K/|xi|^2 >= c, with K qH <= |xi|^2 as a lemma.
  - T4 (P9 gradient part): G >= g0 > 0, K > 0, mu^2 >= 0: G K / (K + G mu^2) >= g0 K / (K + g0 mu^2) > 0, and
    1/chi9 >= G K / (K + G mu^2) for qH > 0.
  - T5 (omega^2): a >= c b0 with c > 0, b0 > 0, b > 0 gives a / b > 0.
  - Exact-rational instances: at the worst graded point (the edge q of B4 and B5) on each footing, with q_lo a rational
    below the edge q: (1/2) A q_lo^4 >= c_rat > 0 for a stated rational c_rat, and T1 instantiated there.
- `H2N2_MUTATE.lean` must FAIL to compile: T1 with "D_i >= c" dropped; T3 with "h_i >= K" dropped; T3 with G >= c
  replaced by G <= -c. The main file also exhibits a counter-instance (G = -1: symbol < 0).
- Compile exactly as `closure_2026_12_03/KFP1_kappa_half_formula_chain/lean_run.txt`: `lake env lean <relative path>`
  from `fable_independent_2026/lean_2026`; nothing in that project edited; no `lake update`, no `lake clean`.
  `lean_run.txt`: commands, sha256 of each .lean file, full output.
- **Lean certifies** the pointwise / finite-sum implication from the hypotheses to the bound. **It does not certify**
  the elimination and integration step (D1-D3, operator monotonicity, boundary terms), that I3-I5 hold on the
  backgrounds, or the sharpness D7; those rest on the derivation, sympy and route (ii).

## 7. Words (per footing, at P9; the mu_K = 0 row is information)

H2N1's other step-2 lines that passed (pointwise G1-G5 at P9 and at mu_K = 0; A-hat and omega^2 ladders) are carried as
recorded, not re-run. This lane replaces the lambda_min(V_l) ladder line, and re-decides the alt precision miss by
N4 (lambda_A at 50 vs 60 digits).

- **STEP 2 MET:** route (i) passes, (C-w) and (C-2) hold with c > 0 on every graded background (B2-B5) of the footing,
  Lean core compiles and its MUTATE file fails, route (ii) passes N1-N4, K1-K2 pass, TW-S and TW-N bite.
- **STEP 2 FAILS:** a negative direction: a graded case with lambda_2 <= 0 or lambda_w < 1 - 1e-12 on a rung, or a
  derivation step that fails with a counter-instance on a background; given with place, l and growth rate.
- **NOT DECIDED (reason):** CALIBRATION (K1, K2, a twin), CONVERGENCE (N2, N3 or N4 missed), ANALYTIC (a route (i)
  check fails without a counter-instance, or Lean does not compile).
- If STEP 2 MET on both footings: under FBR1's rule (A1 / A5: step 1 and step 2 both met) G8b would then read as the
  two steps met. **This lane changes no word in the gate table**; G8 stays FAILS through G8c (H3), the owner's decision.
  The Jeans branch at P9 stays ungraded.

## 8. Compute and rules

- At most 2 processes, `nice -n 15`, one thread each; per-case results checkpointed to `ckpt/` (JSON per case) so a
  killed run resumes; more than 50 GB free on / checked before each run.
- Work only in this folder; record code imported read-only; commits with explicit paths only; nothing pushed;
  rebuildable arrays (`ckpt/*.npz`) not committed.
