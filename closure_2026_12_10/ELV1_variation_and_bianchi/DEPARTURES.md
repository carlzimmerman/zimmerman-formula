# ELV1 — departures from the brief and from FROZEN_CRITERIA.md

- **D1 (build flag).** lake 4.34 has no `-j`. Builds ran with LEAN_NUM_THREADS=2, as DRV1 D1 did. Peak RSS was
  measured: 2.81 GB, under the 6 GB cap.
- **D2 (normalisation of L).** The brief writes the kinetic term as r^2 F(phi'^2)/(8 pi G). ELV1 uses DRV1's own
  normalisation, r^2 a0^2/(8 pi G) F(phi'^2/a0^2), whose g-derivative is DRV1's `flux_from_F`. F's argument is then
  dimensionless. The two differ only by the a0 scaling that DRV1's F already assumes.
- **D3 (regularity, stated as hypotheses).**
  - Test functions are C^1 on all of R and vanish at a and b. This class is larger than C_c^infinity, so
    "stationary" is a stronger hypothesis. The fundamental lemma uses only smooth bumps, so the iff is unaffected.
  - phi is C^2 on the closed interval in the sense of a two-sided derivative at every point of [a, b], the second
    one continuous on [a, b]. This means phi is defined and differentiable just outside a and b. It is harmless
    because E2c uses every [a, b] inside (0, inf).
  - rho is continuous on [a, b].
  - g = phi' > 0 on [a, b]. This is DRV1's `StaticSphere.g_pos`. It makes the flux differentiable through
    Q(p) = p^2/(4 pi G (a0 + p)). L' is not shown to be differentiable at p = 0, and nothing needs that.
- **D4 (local form of the action principle).** The action on all of (0, inf) can diverge. Stationarity is required
  on every compact [a, b] inside (0, inf). This is the standard local Euler-Lagrange formulation.
- **D5 (scope of S2b).** The non-spherical 3-D variation was not attempted. S2b's word is PROVED (spherical), and
  the disc field equation remains DRV1's gap (ii).
- **D6 (FRW regularity).** E3a-E3d need a > 0 and a differentiable, and rho differentiable. The pressure p needs no
  regularity, because the time component involves p only algebraically. The stretch (Ricci, Einstein, Bianchi)
  needs a twice differentiable (a' and a'' named).
- **D7 (conventions in the stretch).** The sign convention is
  R_mn = d_l Gamma^l_mn - d_n Gamma^l_ml + Gamma^l_ls Gamma^s_mn - Gamma^l_ns Gamma^s_ml, which gives
  R_00 = -3 a''/a. Einstein's equation is taken as G^{mu nu} = k T^{mu nu} for any k != 0 (k = 8 pi G / c^4 in
  physical units). Lambda enters T as the perfect fluid p = -rho_Lambda, the same as a Lambda g^{mu nu} term.
- **D8 (what replaces P8).** DRV1's P8 says rho_Lambda has zero time derivative. On flat FRW it now follows from
  either of two sets of premises. The first: the Lambda component is conserved on its own
  (`lambda_rho_const`). The second: Einstein's equation for the total fluid holds and the non-Lambda sector is
  conserved on its own (`lambda_const_of_einstein`). Both carry one physics premise: Lambda exchanges no energy with
  anything else. ELV1 names that premise and does not prove it.
- **D9 (stretch scored).** The criteria scored the FRW Einstein-tensor Bianchi identity only if it was proved. It
  was proved, and it appears in RESULT.md as such. The general-spacetime identity is still not claimed.
- **D10 (mutant generation).** The mutant twins copy the library theorem block verbatim and change only the
  statement. Each mutant fails with type mismatch or no-progress errors where the unchanged proof script meets the
  false statement. The matching control copies compile.

## Addendum A1 (3-D variation)

- **D11 (region).** The region is a box. Mathlib's divergence theorem is stated on boxes, and general domains were
  not attempted. This is residual R1 in RESULT_A1.md.
- **D12 (test class and fundamental lemma).** The test functions are C^1 with compact support inside the open box.
  The fundamental lemma is Mathlib's `IsOpen.ae_eq_zero_of_integral_contDiff_smul_eq_zero`, which tests against
  smooth compactly supported functions, all of which are in this class. ELV1 upgrades its a.e. conclusion to every
  point using continuity and positivity of the measure of open sets. The equation is proved at interior points;
  the converse direction does not need the boundary.
- **D13 (extension of F).** DRV1's F is not differentiable at 0 as a function on R. A1 uses F(|s|), which agrees
  with F wherever the functional evaluates it (s = |grad psi|^2 >= 0) and is C^1 on R. The literal functional and
  the extended one are proved equal (`action_lit_eq`, `stationary_lit_iff`), so the theorem is stated for the
  literal one.
- **D14 (regularity).**
  - phi is C^2 on all of R^(n+1) and rho is continuous on the closed box.
  - Form B's instance assumes grad phi != 0 on the closed box (R2). Its flux is then C^1 on the open set where
    grad phi != 0, which contains the box.
  - The spherical consistency check needs Phi' = g > 0 on (0, inf) and q = mu(g/a0) g differentiable at r.
  - Factor convention: mu = F', not the brief's 2F' (RESULT_A1.md).

## Addendum A2 (field nulls, general domains)

- **D15 (route for nulls).** The criteria listed three fallback routes (weak form only; regularised F_eps; nulls of
  measure zero). The strong pointwise route N3 was proved, so F_eps and the measure-zero route were not attempted.
  The weak form N1 was proved as well, because it is the strongest statement for potentials that are only C^1. N4
  shows that such potentials are forced at any field null inside matter.
- **D16 (Euclidean space for the flux).** The flux is shown C^1 as a map on `EuclideanSpace ℝ (Fin (n+1))`, where
  the norm is the Euclidean |v| and is smooth away from 0. The gradient is carried there by `gradE` (a C^1 map for
  phi C^2). Partial derivatives and the divergence are still A1's coordinate ones on `Fin (n+1) → ℝ`, and
  `norm_gradE` links the two (|gradE phi x| = sqrt(gsq phi x)).
- **D17 (domains: no partition of unity).** For D2 the brief named two routes, and the second one is used: Mathlib's
  whole-space integration by parts, one coordinate at a time. It needs J differentiable only on tsupport eta, so the
  generic theorem asks for J to be C^1 on an open V containing U. The first variation (`first_variationK`) is stated
  for U measurable inside a compact K. It is used with K = closure U, which is where rho must be continuous.

## Addendum A3 (gapless health on R^3)

- **D18 (lane number).** The request named this lane "ELV1 A1". A1 and A2 already exist in this folder, so it is
  filed as A3, and its files carry `_a3` / `A3` (patch 4).
- **D19 (Hardy route).** Neon's text expands |grad psi + x psi/(2|x|^2)|^2 with the singular field x/|x|^2. Lean uses
  the regularised field x/(|x|^2 + eps), which is smooth, so ELV1 A2's `ibpU` applies. It then lets eps -> 0 by
  Fatou. The result is stated as a lintegral (`hardy3`), which also shows that psi^2/|x|^2 has a finite integral.
  The Bochner-integrable form is not stated separately.
- **D20 (energy hypotheses).** The solution is C^2 on R^4. K and G are C^1 on R^4 with zero time partials
  everywhere, and G is symmetric. The spatial support of psi is compact and locally uniform in t (one compact set
  for each unit time window); finite propagation speed, which would supply this, is not proved. The wave equation is
  stated pointwise in divergence form.
- **D21 (Morawetz scope).** M1 is proved pointwise, at any point where psi is C^2, a is C^1 and b is C^2. Neon's b
  is not C^2 at x = 0, so M2 holds at every x != 0. The integration step M3 is a named Prop, as the criteria allowed.
  M covers the isotropic constant medium; the uniaxial uniform host is left OPEN rather than handled by an unproved
  change of variables.
- **D22 (twin file names).** On the case-insensitive disk, the twin tagged M-E wrote `elv1_me_*.lean` over A2's M-e
  files. It was renamed M-En (`elv1_men_*`), and all twins were re-run, so the M-e files on disk are A2's again.

## Addendum A4 (Morawetz integration, galaxy weighted Hardy)

- **D23 (smoothing and the support class).** M3 smooths Neon's multiplier with s = sqrt(r^2 + eps^2), as the
  criteria named. The slice calculus (`Slice5`) uses the support class `SuppK Ks`: spatial support in one compact
  Ks for every t, which is the hypothesis already in A3's Prop. The null set for Fatou is {x = 0} in R^3
  (`ae_ne_zero3`).
- **D24 (lower medium bound).** The request quoted SOB1 A7's form-B flux bound (1/2) min((|a|+|b|)/(8 a0), 1/2) |b|^2.
  Lean proves the sharper linearised bound <DJ(v) xi, xi> >= (|v|/(a0+|v|)) |xi|^2 directly from A2's `Jv`
  (`formB_DJ_lower`), together with the upper bound 2|v|/a0 (`formB_DJ_upper`). The galaxy weights w_gal and W_gal
  come from these, not from A7's bound.
- **D25 (H-core constant).** H-core controls int psi^2 with a constant (field F = lambda x), as frozen; it does not
  give a 1/r^2 weight at the centre. c_core = 9 c'/(4 rho), c' = k/((R0^2 + rho^2)(a0 + k/(2 R0))).
- **D26 (H-ext not attempted).** After H-NG compiled, the exterior log-Hardy H-ext was not attempted; its word is
  OPEN (not attempted). H-NG does not refute it: H-ext asks psi supported in r > rho and a weight 1/(r^3 log^2).
- **D27 (M-host not attempted).** Integrated Morawetz for the uniform host was not attempted; OPEN (step: the linear
  change of variables y = G^(-1/2) x applied to `MorawetzIntegration`). The galaxy has no global Morawetz bound of
  A3's form, since it would control the Hardy term that `galaxy_hardy_fails` excludes; this remark is not in Lean.
- **D28 (twins).** The A4 twin header imports Integrate5, IdentityG5 and NoGo5 together and declares the section
  variables {A B R eps psi Ks} the copied blocks use. As for the earlier twins, a mutant fails in its proof script
  (M-I1 at a rewrite, M-I2 and M-Hf at the last step, M-Ng at an application, M-Id with unsolved goals); this shows
  the proof does not carry the mutated statement, not that the mutated statement is false. M-Ng's mutant statement
  is false (W = 1: the unit ball has positive Newtonian capacity), but that is not proved in Lean.

## Addendum A5 (Morawetz integration on a class with content)

- **D29 (record correction).** A4's item-1 word is withdrawn, as frozen in the A5 criteria, because NVA1 proved
  A3's class is {0}. A3's Prop and A4's theorem stay in the library unchanged, so the history and NVA1's proof still
  build; the record cites `morawetzIntegrationW_proved` from now on.
- **D30 (window shape).** The window is the open interval (-1, T+1). The slice calculus needs an open set around
  [0, T]; the margin 1 matches A3's unit time windows. The wave equation is asked only in the window. The theorem
  `morawetzW_bound` carries the explicit constant, and the Prop is its existential form.
- **D31 (time integrand).** In the Fatou step the time integrand is the slice integral over Ks, which is continuous
  for every t and equals the full slice integral inside the window. This avoids a measurability argument for the
  full integral outside the window.
- **D32 (witness).** The witness is at T = 0 for every A, B > 0, with G(u) = phi(u - 3c),
  phi(v) = S(v) S(1 - v), chi(t) = 1 - S(t - 1) and S = `Real.smoothTransition`. Its energy is shown positive at a
  point where phi' > 0, found by the mean value theorem on [0, 1/2]. The radial Laplacian is computed from Smooth5's
  lemmas at eps = 0 off the axis (r > 0); on r < c the wave vanishes identically.

## Addendum A6 (criteria `FROZEN_CRITERIA_A6.md`)

- **D33 (galaxy corollary added).** D-a is stated for a general continuous medium. A corollary not named in the
  criteria, `growth_bound_galaxy`, applies it to the record's `galG` lifted to spacetime (G(t, x) = galG(x)): G is
  continuous (`continuous_galG`) and positive semidefinite (`galG_lower` with w_gal >= 0). It keeps D-a's
  conservation premise, which for `galG` is OPEN at the centre.
- **D34 (Mathlib imports).** `Host7` imports `Mathlib.Analysis.Matrix.Order` and `Mathlib.Analysis.CStarAlgebra.Matrix`
  for U-f (the star factorisation of a non-negative matrix, under `open scoped MatrixOrder`). No other module uses
  them.
- **D35 (host statement form).** U-e takes M with det M != 0 and G = M M^T in the statement; M^{-1} is formed
  inside the proof (`Matrix.nonsing_inv_mul`). U-f supplies M for every positive definite G, so the two together
  cover the host. The bulk in U-e is read in the adapted coordinates y = M^{-1} x.
- **D36 ((c) for the host).** The criteria said the host's local energy decay follows from item 3. U-e bounds the
  time integral of the Morawetz bulk; the bulk's pointwise lower bound by the local energy is A3's
  `morawetz_neon_bulk`. The step joining them (monotonicity of the integrals) is not written as one Lean theorem; the
  word records this.
- **D37 (twin M-G1 form).** The frozen M-G1 removes the conservation premise with the proof kept. The twin replaces
  the premise by the empty statement E(t) = E(t), so that the premise's name stays bound and the failure is in the
  proof's use of conservation, not an unknown identifier.
