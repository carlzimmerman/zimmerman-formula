# BHS1 departures from FROZEN_CRITERIA.md (origin a3ffa49f07)

- **D1 (memory).** The first `bhs1_derive.py` (symbolic simplify of the full EL with a generic j(|a|^2)) reached
  6.3 GB RSS after 21 min and was killed (cap 4 GB). Rewritten: J as a polynomial j1 sigma + j2 sigma^2 + j3 sigma^3 in
  the signed orthonormal acceleration sigma, numeric spot checks where sympy cannot fold square roots. Peak RSS of the
  run used: 0.17 GB. No number from the killed run is used.
- **D2 (K1).** The frozen BBM form (from memory) fails the derived equations; K1 is reported FAIL. Post hoc, the same
  shape solves them exactly with (1 + 2 r_u/r0)^2 = (2 - c14)/(2(1 - c13)); the rational values (35/64, 91/144, 5/12,
  5/8 at the tested couplings) were read off nsolve roots, so the closed form is inferred, not derived symbolically.
  It does not depend on c1 at fixed c13, c14 (checked at two c1 values).
- **D3 (sympy folding).** `G + Lambda g == 0` prints False and the stealth flux prints unsimplified because sympy does
  not reduce sqrt((Lambda r^3 + 6M)^2) for symbolic positive symbols; both are evaluated at 40 digits at three radii
  (0.0). R - 4 Lambda = 0 likewise.
- **D4 (stiffness).** gamma_L F(Pi) is not in the reduced Lagrangian. F(Pi) = [max(Pi, 0)]^2/2 is quadratic in P
  (Pi = D.P is linear), so its first variation vanishes at P = 0: the stealth result holds for any gamma_L. The held-clock
  weak-field check is the unscreened (gamma_L = 0) case.
- **D5 (P sector by its Legendre maximum).** P is eliminated through J = max_P (P.A - W) (QX17 K0). Valid where the
  P equation is algebraic (gamma_L = 0 or P = 0), which covers both families computed.
- **D6 (non-analytic J).** The law's J = (a0^2/K)[x - ln(1 + x)], x = |sigma|/a0, has a |sigma|^3 term, so it is C^2 but
  not analytic at sigma = 0. The Euler-Lagrange equations use J' and J'' only, both continuous, and J'(0) = 0; the
  polynomial check covers the dependence through sigma^3. The stealth residual is j1 x (explicit factor) for every j2,
  j3.
- **D7 (E family).** Only q = 1 (E = 1) was run in sympy. For u_t = -E, h' = sqrt(E^2 - f)/f gives Q = 1 by the same
  algebra (Lean `pg_norm` is the E = 1 case), and a unit-norm gradient is geodesic, so every E >= 1 is a stealth clock;
  E = 1 is the one at rest at infinity (de Sitter's flat slicing at large r). Hand argument, not run.
- **D8 (M2).** The ghost statement under the flipped sign rests on HLT1's chi formula, not recomputed here.
- **D9 (EHT numbers).** Quoted from memory, no network (PROVISIONAL), as the criteria allowed.
- **D10 (held-clock shadow).** 9 a0 GM/c^4 is a first-order estimate (delta f = 2 a0 r/c^2 at r = 3M, constant of the
  potential absorbed in the time scaling); no held-clock metric was solved. It is printed beside, not graded.
- **D11 (K0 converse).** The GR reduced equations are printed; their solution (Schwarzschild) is quoted, not obtained
  by dsolve.
- **D12 (C != 0 universal horizon).** The statement that u_t = 0 needs r -> 0 in the accreting branch is hand algebra in
  the test-field limit (fixed Schwarzschild), not a solved branch.

## Addendum A1 (criteria origin b645a62a47)

- **D13 (scan versions).** Three earlier versions of `bhs1_a1_scan.py` were killed before finishing. (i) State (m, w)
  with p = m/r^2: cancellation (1 - p ~ r^2), and the "saturation" seen was the 1e-9 tolerance. (ii) and (iii) State
  tau = 1 - p, but with the inverse sigma = (1 - tau)/tau, which is right only for p > 0 (fixed: sigma = p/(1 - |p|),
  the odd law), and with an exact-zero saturation event that p -> -1 approaches only asymptotically, so the solver
  stalled. No number from (i)-(iii) is used. The frozen method said rtol 1e-10; the run used Radau rtol 1e-9, atol 1e-30.
- **D14 (F range).** The frozen plan scanned "over decades". The run used F = 1e-2 to 10 (13 values, 5 launch speeds).
  Below 1e-2 the system is stiff by 1/r_C^2 (> 1e5) and the law branch is a centre (oscillatory), not an attractor.
  Small F is covered only by the theorem.
- **D15 (event threshold).** Saturation is declared at |p| within 1e-7 of 1. The 4 'solver step' outcomes have
  w^2 r = 1e-13 to 5e-8 at the stop; they are classed as the clock halting (w -> 0).
- **D16 (extension).** The two runs regular at r_C/1e3 were continued to 1e-8 r_M in `bhs1_a1_extend.py` (not frozen).
  Both saturate at 0.366 r_M.
- **D17 (stiffness).** gamma_L F(Pi) is not in the A1 reduction. The NO-GO's two inputs (Pi = 0 in a free zone at
  mu_K = 0; |P| < a0/K as W's domain) are argued, not computed.
- **D18 (C != 0 proof).** Lean proves the algebraic core (`drain_saturates`). The inputs are argued by hand:
  - w^2 <= C1/r on a region with sigma > 0 (from (w^2/2)' = sigma - Phi' with Phi' = (1 + m)/r^2);
  - m >= (8 pi F/3) r^{3/2}/sqrt(C1);
  - for a regular centre, m(0) = 0 and m' > 0 give m > 0, hence sigma > 0.

  The branch with m' < 0 (C/w > 0) has m < 0 everywhere, i.e. no law zone; it is not a join.
- **D19 (hole).** The horizon flux bound uses the weak-field P-flux law at r_h, where the field is strong. It is an
  order-of-magnitude statement.
- **D20 (scope).** Point mass only. An extended regular baryon distribution makes it worse (w is bounded at a regular
  centre); argued, not run. mu_K > 0 not run (FPC1 A5).
- **D21 (item 2).** No forced radius exists, so the Sun / binary / galaxy / satellite comparison gives r_M for
  reference only.

## Addendum A2 (moving and cosmological junctions)

- **D22 (A1's interface condition).** A1 imposed continuity of r^2 P and Phi' at a falling/held interface
  (FROZEN_CRITERIA_A1 section 2). The weak form of (A) does not force this where the clock stops (u = 0): there P may
  jump, i.e. a phantom shell is allowed. A2 therefore reports two classes, declared in its criteria. A1's NO holds in
  the Lipschitz class (L). In the weak class (W) the static join exists with a free R. A1's files are not edited; this
  is an erratum candidate for A1's word.
- **D23 (E_inf cancellation).** The first `bhs1_a2.py` run summed Phi(r_j) and the integral of sigma_f, whose +-m/r
  parts cancel. At h = 6e-6 this gave E_inf > 0 for r_j > 1.15 r_0, from cancellation error. A direct check showed
  E_inf < 0 there. The script now uses the exact rearrangement E_inf = -1/r_j - h^2 r_j^2/2 + Int (sigma_f - p), and
  only the fixed run is reported.
- **D24 (Lambda scan range).** The first run scanned r_j to 1.6 r_0 and the window reached the edge. It was extended to
  20 r_0, and the window again reaches the edge. The upper limit is physical (weak field fails as r -> c/H); it is not
  computed.
- **D25 (guess).** The by-hand guess put GM/v^2 for the Sun at 6.5 AU; it is 0.0065 AU.
- **D26 (moving body, class W).** The flowing exterior is computed as a spherical proxy (radial clock flow with
  E_inf = v^2/2). The 3-D uniform-drift exterior with shells is not solved: OPEN.
- **D27 (Lean).** `shell_K2_density`: a redundant `ring` was removed after the first compile. Unused-hypothesis
  warnings (`held_law_gauss`, `junction_sign`) are left.
- **D28 (drift launch).** The drift ODE is launched on the local regular power law; s comes from the measured local
  tail exponent k at r = 1e-5 r_M. M-b reuses the same code with c = 1.
- **D29 (code).** The O section of `bhs1_a2.py` sets its lower bound twice. The second line, m^2 + m >= R2^2, is the
  one used; the first is dead code.

## Addendum A3 (gamma_L F(Pi) kept)

- **D30 (F generic).** The frozen method named a polynomial F = f2 Pi^2 + f3 Pi^3 + f6 Pi^6. The script uses a generic
  sympy Function F and collapses F(0), F'(0), F''(0) to symbols after the substitution. This covers the polynomial
  case and every F with F(0) = 0. The visibility check uses F = Pi^2/2.
- **D31 (J1 core charge).** "A regular centre forces zero charge" is argued by hand (both signs of D lead to a
  contradiction near r = 0). Lean holds only the interface steps.
- **D32 (Lambda branch).** Not recomputed with gamma_L. The structure argument (gamma_L inactive where Pi <= 0) is
  stated, not run.
- **D33 (MUTATE run).** M-a re-runs the whole reduction with F(0) = 3/7. Its second printed line (F(0) = 0, F'(0)
  free) is the same check as the main run.
- **D34 (A4 domain and hypotheses).**
  - The frozen text named the domain f(r) > 0. The Lean domain is 0 < f < 1, because the Painleve H = s sqrt(1 - f)/f
    must be real there (s^2 = 1 covers both clock signs).
  - The frozen W'(0) = F'(0) = 0 are stated as HasDerivAt W 0 0 and HasDerivAt F 0 0 (differentiability at 0 is
    needed for the p slot).
  - K != 0 is assumed.
  - gamma_L and Lambda need no sign.
- **D35 (A4 total derivative).**
  - The frozen text allowed proving in Lean that the dropped total derivative has zero EL. That proof is not in Lean.
  - Lean proves the jet identity (`eh_total_derivative`). The dropping step sits inside the named premise
    `PalaisStaticSpherical`, beside the restriction and symmetric criticality.
  - sympy K0 (b2) confirms that the EL of dX/dr vanish identically.
- **D36 (A4 side item).**
  - The Lambda branch with gamma_L is NOT COMPUTED.
  - The by-hand premise (r_sw close to r_pk) fails for the Sun: r_pk is about 4 L*, inside LSB1's stiff zone, where
    the field is at 0.018 / 0.015 of the law at 10 L*.
  - The number needs a new boundary-value problem (LSB1's solver with the tidal term and an outer boundary below c/H).
- **D37 (A5 memory).**
  - `/usr/bin/time -l lake build BHS1` reports maximum RSS 6.35 GB, above the frozen 6 GB.
  - The physical footprint is 328 MB.
  - The RSS is dominated by memory-mapped read-only Mathlib .olean pages: a one-line Mathlib file reaches 5.73 GB on
    this machine.
  - No split per component was needed; the module compiles in about 40 s.
- **D38 (A5 sign of the gamma_L term in EP).**
  - The first Lean draft wrote EP with -gamma_L (d_m F'(Pi) + F'(Pi) A_m).
  - The variation of -gamma_L F(Pi) with Pi = nabla.P - P.A gives +gamma_L (...). K0 (d3)'s `euler_equations` on an
    accelerated clock confirm the plus sign.
  - The sign was corrected before K0 and the final build. The background result does not depend on it (the bracket
    vanishes there).
- **D39 (A5 W term).**
  - W(K|P|) is not differentiable at P = 0 in the direction sense.
  - EP carries it as -K W'(0) e_m with an arbitrary direction field e and the hypothesis W'(0) = 0.
  - Sympy does not derive this term. On the background, 0 also lies in the subgradient for any W'(0) >= 0, since
    A = 0 and lambda = 0.
- **D40 (A5 domain).**
  - The Lean domain is r in US (r > 0, 0 < f < 1) and sin theta != 0. That is the frozen domain; it includes
    sin theta < 0, a harmless superset of the usual chart.
  - sqrt(-g) is written r^2 |sin theta| in ET and Pi; both vanish identically there, so the factor does not matter.
- **D41 (A6 integration by parts).**
  - The frozen text asks for the dropped total derivatives to be written explicitly. They are written in the module
    header of `BHS1/Variations.lean` and in RESULT_A6, not as Lean terms.
  - Lean does not prove the integration-by-parts identity, i.e. that the variation of the integral equals the EL
    operator plus those divergences. The EL operators `ELg`, `ELT`, `ELP`, `ELlam` are defined by the standard
    formula E - d_c E_c + d_a d_b E_ab, with every E a Lean `deriv` of the explicit density.
- **D42 (A6 W kink).**
  - A5 carried W(K|P|) through a direction field e (D39). A6 instead proves `W_abs`: eps -> W(k|eps|) has derivative
    0 at 0 when W'(0) = 0. The P variation is then a true derivative.
  - K0 uses W = w0 + w2 x^2, written without the kink (|P|^2 is smooth).
- **D43 (A6 memory).** Maximum RSS 6.51 GB (above the frozen 6 GB, as D37); peak memory footprint 326 MB.
- **D44 (A6 clock variation form).**
  - Lean states the clock variation with (G_mn + G_nm)/2 T_n and does not assume G symmetric. For symmetric G this
    is the frozen G^mn T_n; K0 uses symmetric G.
  - The A6 chart domain is sin theta > 0 (frozen); A5's D was sin theta != 0.
- **D45 (A7 Hilbert locator).**
  - The locator is section-level: Hilbert 1915, Nachr. Ges. Wiss. Goettingen, Math.-Phys. Kl. 395-407; Wald 1984,
    Appendix E.1; Carroll 2004, section 4.3; Landau and Lifshitz, section 95.
  - Equation numbers were not checked against the books (no copy was read in this lane), so none is quoted, as the
    frozen text requires.
- **D46 (A7 form of the interchange (d)).**
  - Lean proves d/d eps of int_X L_m(j0 + eps k) at 0 equals int_X D, with L_m(j0) = 0 pointwise when
    W(0) = F(0) = 0 (`Phi_zero`). The integral is therefore the matter-action difference, and it is finite.
  - For W(0) or F(0) nonzero the matter action over all of X diverges; (c) and (d) take W(0) = F(0) = 0, as A6's
    stealth theorem already does.
  - The frozen text allowed W, F of class C^1. Lean uses less: W and F continuous, differentiable at 0, W'(0) = 0.
  - Proof route: Mathlib's `hasFDerivAt_integral_of_dominated_loc_of_lip'`. The base-point Lipschitz bound
    |L_m(eps, x)| <= C |eps| on the compact support (`lip_bound`) comes from joint continuity of the varied jet in
    (eps, x), a uniform eps-window over K with det G < 0 and Q > 0 (`window`, tube lemma), and |sqrt q - 1| <= |q - 1|.
- **D47 (A7 gravity part).**
  - `HilbertIntegrated` gives the gravity part only through its first variation `dSgrav`, an abstract function of the
    variation. Lean defines no gravity action.
  - The premise states that dSgrav equals int sqrt(-g)(G_mn + Lam g_mn) delta G^mn/(4K). That is Hilbert's theorem
    in integrated form, with its boundary divergence already integrated away.
  - Lean proves dSgrav = 0 on the hole from A5's `sds_einstein`.
- **D48 (A7 MUTATE).**
  - (M-a) copies the chart-identity proof with the flux sign flipped in J and in the flux step `hJ`. It fails at the
    final `linear_combination`.
  - (M-b) copies the combined-line proof with the dP (piK) term dropped from D. It fails at the final `ring`
    (unsolved goals).
- **D49 (A7 memory).** Maximum RSS 6.34 GB (above the frozen 6 GB, as D37 and D43); peak memory footprint 339 MB.
- **D50 (A7 K0).**
  - The first K0 run differentiated the whole density symbolically in eps with sympy. It was stopped after 11 CPU
    minutes without output.
  - The independent derivative is instead a complex-step derivative at 150 mpmath digits (h = 1e-70) of a separate
    implementation of Ldens. Its error, O(h^2), is far below the 1e-40 tolerance.
  - The bump variations in (ii) and (iii) are polynomial (1 - t^2)^4 per coordinate: C^3, not C^infinity. That is
    enough for the identity and the quadrature.
  - (iii) uses a float numpy port with complex step (h = 1e-30), tensor Gauss-Legendre with 8 x 16 x 16 x 8 nodes
    (T, r, theta, phi), and the tolerance |int D| / int |D| < 1e-8.
- **D51 (A7 build mode).**
  - Scratch compiles used `lake env lean`, which does not apply the lakefile's `relaxedAutoImplicit = false`. One
    theorem (`stealth_stationary`) had auto-bound `gam`, `dF0`, so the first `lake build` failed.
  - The binders were made explicit; the second build passed. No statement changed.
- **D52 (A8 source reading).**
  - The equation content of Carroll gr-qc/9712019v1 (4.54)-(4.67) is taken from the coordinating session's reading
    of the PDF. This lane fetched nothing and commits no PDF.
  - The Ricci convention was matched through (4.60) and A5's de Sitter sign check. Carroll's chapter-3 definition
    equations were not read, so no chapter-3 equation number is quoted.
- **D53 (A8 symmetry hypothesis).**
  - A7's `HilbertIntegrated` also covered non-symmetric delta G^mn, which is outside Carroll's (4.66).
  - A8 adds `hsym` to the premise and to `stealth_stationary` and `stealth_action_stationary`. The matter results
    (a)-(d) still hold for any delta G.
  - Memory: maximum RSS 6.51 GB (above the frozen 6 GB, as D37, D43 and D49); peak footprint 336 MB.
