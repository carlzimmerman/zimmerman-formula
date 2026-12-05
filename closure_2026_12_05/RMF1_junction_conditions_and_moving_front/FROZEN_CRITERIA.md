# RMF1 frozen criteria: the junction conditions of form B's action and the moving front

Committed alone, after INVENTORY.md (943ac6ddd1) and before any script or derived number of this lane. kappa = 1/2 and
5.41 FITTED. Footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2. Rule 6 and P9 stay ADOPTED.
Cold dark energy is a gravitating field component, never a particle. Adopts nothing; changes no gate word; derives
neither rule 6 nor the theory.

**Disclosure of what was seen before freezing.** Not blind. I read every file in INVENTORY.md, including CKC1's
per-cell table (5.653-128.6 / 10.62-241.5, 0 of 16) and SHK1's closure numbers. Before writing this file I sketched by
hand, without any script, that (i) for an irrotational barotropic flow the corner conditions of a variational principle
in the phase are charge + momentum + continuity of the phase, and that phase continuity across a moving surface is the
Bernoulli condition; (ii) a steady Newtonian front from cold dust to a static held state gives e2 = u^2/2 per unit
charge. So the expected outcomes are "NEITHER" for item 2 and "PRICE STANDS" for item 3a. The criteria below are written
so that the scripts can contradict those expectations.

## 0. Setting and assumptions (every word below carries them)

- S1. Action: RTS1 section 2 exactly (c = 1, K = 4 pi G); field equations E1-E5 as certified (QX17 / QX17D). F(Pi) = 0
  for Pi <= 0 (the blend, BL3), b = rho_DE, gamma_L = K L*^2 / 2, L* = 25 pc, mu_K = 1e9 per Mpc (P9).
- S2. Sigma is a smooth hypersurface; the bulk fields are piecewise smooth (C^1 up to Sigma from each side).
- S3. Class of corners: tau continuous with its gradient allowed to jump; P, lambda allowed to jump as the equations
  permit; the metric C^0 with [first fundamental form] = 0 (Israel), its normal derivatives allowed to jump.
- S4. Primary case: Sigma timelike (a front slower than light). Null and spacelike Sigma: stated, not graded.
- S5. PN reduction: weak field, |v| << c, SHK1's stiffness-only harness (W dropped), planar or locally planar front
  (front thickness and curvature radius >> nothing: the jump is local), gravity across the front not resolved (its
  potential is continuous: no surface mass, unless a surface layer is stated).
- S6. Moving front (item 3): steady, locally planar, at R_k of each CKC1 cell; upstream = the falling clock (P = 0, cold,
  the P9 stiffness enthalpy K n / mu_K^2 kept and printed); downstream = a standing state at rest (v = 0) on the law's
  layout, density rho_law(R_k) as in `ckc1.py:204`.

## 1. Item 1: the junction set (derivation; sympy)

Derive, for timelike Sigma with unit spacelike normal N, from (a) the Euler-Lagrange equations integrated across Sigma,
(b) stationarity under displacements of Sigma (Weierstrass-Erdmann), (c) the metric equation E4 with the contracted
Bianchi identity (Israel / thin shell), (d) finiteness of the action:
- J-tau: whether [tau] = 0 is required, and the normal-flux condition from E3;
- J-P: the condition from E2 (in conservative form) and from finiteness of gamma_L F(Pi);
- J-lambda: the condition from E1 and lambda's own equation;
- J-g: Israel's conditions and the surface layer, if any, that the action supplies;
- J-T: the normal components of the total stress-energy.
Each written covariantly and in SHK1's PN variables. Machine checks required (all must pass, else item 1 reads NOT
DERIVED and items 2-3 are NOT DECIDED):
- C1a: the k-essence identity for the dust sector: T^Q = (eps + p) n n + p g with p = mu^2 (Q-1)^2 / (2K),
  eps + p = Q n_c, n_c = mu^2 (Q-1)/K (residual 0).
- C1b: the canonical normal flux Theta^N_T along a tangent T of Sigma equals J^N d_T tau (residual 0), so that given
  [tau] = 0 and [J^N] = 0 the tangential energy flux is continuous.
- C1c: phase continuity across a surface moving at speed s, applied to the PN phase psi (d_t psi + v^2/2 + h + Phi = 0,
  v = grad psi), equals SHK1's closure-B jump s[v] = [v^2/2 + h] identically (residual 0).
- C1d: given [Pi w] = 0 and [Pi w^2 + p] = 0, the lab-frame energy jump of SHK1's harness equals j times the jump of
  B_w = h + w^2/2 (w = v - s, j = Pi w) (residual 0).
- C1e: in unitary gauge, the P-dependent part of the Lagrangian, N sqrt(h) (P^i d_i ln N - W - gamma F(D.P)), equals
  -N sqrt(h)(Pi + W + gamma F) up to a total divergence, and its P-variation is D_i[N (1 + gamma F')] = N K W' P-hat_i
  (residual 0 on a 1-D radial reduction).

## 2. Item 2: which closure the action selects (frozen words)

Let S_act be the subset of {charge, momentum, Bernoulli (= front-frame energy)} that item 1's junction set requires in
the PN reduction, for a jump inside the held region (Pi > 0 on both sides).
- **THE ACTION FIXES CLOSURE A** if S_act = {charge, momentum} and Bernoulli is not required.
- **THE ACTION FIXES CLOSURE B** if S_act = {charge, Bernoulli} and momentum is not required.
- **THE ACTION FIXES NEITHER** if S_act is all three (or if it excludes both pairs for another derived reason). Then
  give: the deciding equation; the count of equations against unknowns; the exact condition for a nontrivial jump;
  convexity tests (C2a-C2f) and where nontrivial extremal jumps exist for the adopted functions.
- **NOT DECIDED** if item 1's checks fail or the derivation needs an input the record does not fix (say which).

Convexity / existence tests (computed; reported with the word):
- C2a W(p) on [0, a0): sign of W''.
- C2b the law's static Lagrangian in |grad Phi| (GR term + Legendre dual): sign of L''(y) on y > 0.
- C2c the blend f on q >= 0: sign of f'' on every piece (exact rationals); f on q <= 0.
- C2d the harness isentrope p(V), V = 1/Pi: sign of p''(V) = q^4 (3 f'' + q f''') / b-units on every piece; the band
  where it is negative, compared with BL2D3's non-genuinely-nonlinear band [0.540, 0.908] (agreement to 0.002 required,
  else reported as a discrepancy).
- C2e the K(Q) dust sector and the m6 row: sign of p''(V).
- C2f equal-area chords: for the blend rows of SHK1 (b = 0.8 and 0.4 in SHK1's units are scale factors; the test is
  in q = Pi/b), the set of pairs (q1, q2), q1 != q2, with Integral_{V1}^{V2} (chord - p) dV = 0, scanned on a grid of
  q1 in (0, 3] step 0.001 with root polishing; report its range or "empty".

## 3. Item 3: the moving front, per footing (8 cells each: log M_b 9.4, 10.45, 10.7, 10.9; k = 2, 3; z 0)

**3a (graded; CKC1's held state).** Downstream EOS: CKC1's held charge at mu_in = 1.00 (canonical) / 0.765 (alt) per
Mpc, e = h/2, p = n h / 2, h = K n / mu_in^2 (the K(Q) sector exactly: relativistically e = (Q - 1)/2 per unit charge).
Unknowns: front speed V, required infall speed u (beta = u/c), upstream density n1. Equations: the item-1 set.
- Newtonian: solve; known answer KA4 below.
- Relativistic: solve the same set with T^mn and the charge current exact in beta (special-relativistic jump, metric
  continuous across Sigma); expand the required energy per unit charge and the budget in beta and give the order and
  size of the change per cell. Budget: B_N = KE_max = 60.5 G M_b / R_k (CKC1's generous budget, Newtonian);
  relativistic budget B_R = (gamma(u_av) - 1) c^2 with u_av = sqrt(2 KE_max); also reported: a bound on the
  potential-depth correction, |dB| <= KE_max^2 / c^2.
- "Payable" in a cell iff required energy per unit charge <= budget (B_N Newtonian; B_R relativistic).
- Frozen words per footing:
  - **A FRONT EXISTS AND THE INFALL PAYS FOR IT** (n of 8; n >= 1) if a solution with n1 > 0, V > 0 exists and is
    payable relativistically in at least one cell;
  - **A FRONT EXISTS BUT THE PRICE STANDS** (relative relativistic correction X; cannot pay) if a solution exists in
    every cell and none is payable;
  - **NO FRONT SATISFIES THE JUNCTION CONDITIONS** (name the failing equation) if no solution with n1 > 0, V > 0 exists;
  - **NOT DECIDED** if the known answer KA4 fails.
- Also reported (same numbers, the brief's literal framing): with the upstream speed fixed at u_av and the downstream at
  rest on the mu_in EOS, the downstream density the front makes, as a fraction of rho_law.

**3b (graded as a second sub-word; the action's own standing state at P9).** Downstream = the law on: polarization P of
the static law at R_k, charge Pi = rho_law(R_k), energy density Pi + W + gamma F, normal stress from T^W + T^P; upstream
P = 0. The polarization charge's total over a region is the slice divergence of N (1 + gamma F') P. Same unknowns and
equations, plus the charge bookkeeping of any surface layer that finite action permits. Same four words (per footing),
naming the failing equation if none.

## 4. Item 4 (plain sentences; no word)

SHK1's closures and L5 wording (information, not applied); JCL1 [E22]: COMPUTED IN THE STATED CLASS or STILL NOT
COMPUTED, with what was computed; rule 6: what the result would and would not license. What cuts for a derivation of the
fold from the action and what cuts against it, at equal strength.

## 5. Known answers (all must hold before any word is read) and twins

- KA1 canonical scalar, L = -(1/2) g^{mn} d phi d phi (strictly concave in the normal derivative across timelike Sigma):
  the corner conditions admit only [d_N phi] = 0 (no corner).
- KA2 pressureless dust (h = p = 0): the corner set admits only the trivial jump; the charge + momentum pair gives the
  sticky-dust Rankine-Hugoniot shell with energy loss m1 m2 (v1 - v2)^2 / (2 (m1 + m2)) > 0 (X14 C9's adhesion loss),
  residual 0.
- KA3 the PN reduction of the corner set contains SHK1's printed closure-A pair and closure-B pair as stated in
  `SHK1 FROZEN_CRITERIA.md:29-35` (residual 0), and BL2D3's band [0.540, 0.908] (C2d, to 0.002).
- KA4 the Newtonian front of 3a reproduces CKC1's cost / KE_max in all 16 cells to relative 1e-3 and CKC1's c_in to
  1e-3 (R_k, C_law read from `cpf1_screen.json` b2 as CKC1 did).
- KA5 the relativistic solution reduces to the Newtonian one as beta -> 0 (series, residual 0).
- Twins (each must make at least one known answer fail):
  - T1 the sign of the charge flux flipped in the jump set (j -> -j on one side);
  - T2 the sign of the momentum flux's pressure term flipped (p -> -p downstream);
  - T3 the Bernoulli jump with h's sign flipped.
  Run as `--mutate T1|T2|T3`; outputs `*_MUTATE_T*.out`.

## 6. Lean (optional)

If quick: the Newtonian and relativistic front identities of 3a (from charge + energy: e2 = u^2/2, resp. gamma - 1; with
momentum and p = n e: V = u/2, n2 = 3 n1) and the equal-area sign lemma for a convex function, with a _MUTATE twin
that must fail. Say which identities are certified and which are not.

## 7. Compute and process

Small sympy and numpy only; one process, nice 17, under 2 GB; memory >= 30 % free and disk >= 157 GB checked before
each run. Commits: these criteria alone; scripts with known answers and twins; outputs; RESULT.md. Any change after
this commit goes in DEPARTURES.md, each entry committed alone before use.
