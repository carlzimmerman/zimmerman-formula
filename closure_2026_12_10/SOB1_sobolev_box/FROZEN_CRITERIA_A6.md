# SOB1 addendum A6: frozen criteria (S2b on R^3, uniqueness route)

Carl's decision (2026-12-11). This file is committed alone, before any A6 Lean. Information only: it adopts nothing,
changes no gate word, and edits no DRV1 / ELV1 / ELV2 file. kappa = 1/2, X = 5.41 and L* stay FITTED.

Context. A5 proved the variational route to R^3 a NO-GO, because the energy is unbounded below for M > 0. A DeepSeek
lane (SPINE2) reports that the monopole-subtracted operator is not coercive. Two routes were offered.

## Route chosen: (b) uniqueness, with existence stated as one Prop. Why not (a)

Route (a) (Perron-type barriers) needs three things that fail here:
- (i) Ordered barriers from spherical solutions require spherical densities with rho_- <= rho <= rho_+ pointwise.
  For a non-spherical rho these have masses M_- < M < M_+. Their deep-MOND tails differ in the coefficient of
  log r, so the barriers do not pin the decay.
- (ii) Dirichlet problems on boxes with non-zero boundary data. SOB1 has only H^1_0 (zero data).
- (iii) Monotone convergence in H^1_loc(R^3). Mathlib has no Sobolev spaces on R^3.
Route (b) needs none of these: it works with C^1 functions, compactly supported C^1 test functions, and Lebesgue
integrals on R^3.

## Status words

- **Uniqueness on R^3: PROVED** if U2 and U3 compile. The class is C^1 weak solutions whose difference w tends to 0
  at infinity and satisfies the decay hypothesis below.
- **S2b on R^3**:
  - PROVED ON R^3 only if existence is also proved (not attempted);
  - PROVED MODULO NAMED CLASSICAL THEOREM only if existence reduces to one named, published theorem;
  - otherwise **OPEN (existence step)**, with existence stated as the Prop `ExistsR3`, which is not an axiom and not
    a named classical theorem.
- The lead expects: uniqueness PROVED; S2b on R^3 OPEN (existence step).

## Targets (Lean module `SOB1/Unique.lean`, namespace `SOB1.R3U`, E3 = EuclideanSpace R (Fin 3))

- **Weak solution `WeakSol A rho u`.** u is C^1, and for every C^1 phi of compact support:

      int (fderiv phi x)(A(grad u x)) dx = - int rho phi dx.

- **U1 `cutoff`.** For each R > 0 there is eta_R with:
  - eta_R C^1, 0 <= eta_R <= 1;
  - eta_R = 1 on the closed ball of radius R;
  - eta_R = 0 outside the ball of radius 2R;
  - |fderiv eta_R| <= C/R, with C independent of R.
  The construction scales one `ContDiffBump`.
- **U2 `unique_R3`.** Let A : E3 -> E3 be continuous and monotone (<A p - A q, p - q> >= 0) and strictly so
  (equality only for p = q). Let u1, u2 be weak solutions for the same rho. Suppose:
  - w = u1 - u2 tends to 0 along the cocompact filter;
  - for some K, R0 and eps > 0: |w(x)| |A(grad u1 x) - A(grad u2 x)| <= K |x|^-(2+eps) for |x| >= R0.
  Then u1 = u2.
  Proof route: test with eta_R w. The annulus term is <= 8 C K vol(B1) R^-eps -> 0. The monotone integrand is
  continuous and >= 0, so it vanishes, which gives grad w = 0, so w is constant, and the limit makes the constant 0.
- **U3 `formB_unique_R3`.** SOB1's form-B flux (K.Df for `formBCoef`) is continuous, monotone and strictly monotone,
  so U2 applies to it. The decay hypothesis is mild for two deep-MOND solutions of the same mass: with
  w = O(1/r), grad u = O(1/r) and grad w = O(1/r^2), the product is O(r^-4).
- **U4.** The Prop `ExistsR3` asserts a C^1 weak solution with w-type decay against a reference. Statement
  `existsUnique_modulo`: `ExistsR3` plus U2 gives exactly one such solution in the class.

## Hygiene and MUTATE

- Lean: zero sorry, standard axioms only (`sob1_a6_axioms.lean` / `.out`).
- Build: `LEAN_NUM_THREADS=2 lake build SOB1`, peak RSS <= 6 GB.
- The lakefile is not edited; the library root `SOB1.lean` gains the import.
- MUTATE twins (`sob1_a6_mutate.py`); every control exits 0 and every mutant exits != 0:
  - **M-lim**: U2 without the hypothesis w -> 0 at infinity. False: u2 = u1 + 1.
  - **M-strict**: U2 without strict monotonicity. False: A = 0, rho = 0, u1 = 0, u2 = a bump.
  - **M-eps**: U2 with eps > 0 weakened to eps >= 0. The proof is expected to fail; the statement's truth is not
    claimed.
- A DRV1 S2b patch is written in `SOB1_SPINE_PATCH.md` (section A6) and not applied.
