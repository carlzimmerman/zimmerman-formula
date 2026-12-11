# SOB1 addendum A4 result: DRV1 row S14b on the 3-torus

Carl's decision (2026-12-10). Criteria `FROZEN_CRITERIA_A4.md` (committed alone before any A4 Lean, 5b630bc96f).
Information only: adopts nothing, changes no gate word, edits no DRV1 / HLT1 / H2N5 file. kappa = 1/2, X = 5.41 and
L* stay FITTED.

## Verdict

| domain | word |
|---|---|
| (a) T^3, constant media (the record's Minkowski / uniform-host backgrounds) | **S14b PROVED ON T^3** |
| (b) bounded domains (box / G8b's graded shell, variable media) | **PROVED MODULO NAMED CLASSICAL THEOREM** (the Prop `FormDomain`: H^1_D form domain with the Poincare-Friedrichs inequality, Necas 1967 ch. 1), plus the medium's operator bound as a hypothesis (D20) |
| (c) R^3 | **OPEN** for G8b's chain. There is no spectral gap, so J is unbounded (H2N5's L1). Mode-by-mode positivity holds for every k != 0 but is not lifted to R^3 |

- **On T^3, Lean proves three things, over complex scalars:**
  - The quadratic action is healthy mode by mode, uniformly in the wavevector.
  - G8b's three continuum hypotheses hold on the Fourier form domain.
  - G8b's chain conclusion G <= V, c0 <= V holds.
- **Beyond T^3:** the chain follows in Lean from one named `Prop` (never an axiom) and an operator bound on the medium.
- **Hygiene:**
  - Lean: zero sorry; 13/13 targets use only the standard axioms (`sob1_a4_axioms.out`).
  - Module `SOB1/Torus.lean`. `lake build SOB1` exits 0, peak RSS 3.13 GB (`sob1_a4_build.out`).
  - MUTATE: M-gap, M-HT and M-ghost all AS PREDICTED (`sob1_a4_mutate.out`).

## N1: mode-by-mode health, uniform in the wavevector

- **`km1_mode_T3`** (KM1's Minkowski scalar sector, DRV1 S14b (A2)).
  - Every m in Z^3 \ {0} has k_m != 0, so the constraint elimination is valid.
  - The reduced coefficient is A omega^2 - B |k_m|^2, with A = (8 + 12 eps)/eps > 0 and
    B = 4 (2 - alpha)/alpha > 0 for eps > 0 and 0 < alpha < 2. A and B are the same for every mode.
- **`km1_forms_T3`.** On l^2(Z^3 \ {0}; C):
  - the kinetic form A ||c||^2 is positive definite (no ghost);
  - the gradient form sums to B ||b||^2 in gradient coordinates (HasSum), and
    B (2 pi/l)^2 ||J b||^2 <= B ||b||^2 (coercive, with the torus gap).
- **`host_mode_T3`** (HLT1 B1, uniform host).
  - For q in [q_min, inf), the kinetic coefficient chi = q/(1 + G q) + mu_K^2/K >= q_min/(1 + G q_min) > 0, uniformly.
  - c^2 = rho_tau G K/(K + G mu_K^2) >= 0 for rho_tau >= 0.
  - The directional factor q of HLT1's uniaxial H enters only through its lower bound.

## N2: G8b's hypotheses on T^3

- **Setup.** Modes Lam = Z^3 \ {0} (mean-zero fields), with lam_m = |k_m|^2 = (2 pi/l)^2 |m|^2.
  - `k_gap`: lam_m >= (2 pi/l)^2.
  - `torus_parseval`: Mathlib's `UnitAddTorus.mFourierBasis` is an isometry L^2(T^3) -> l^2(Z^3; C) whose entries are
    the Fourier coefficients.
- **H-W `torus_HW`.** J b = (b_m/|k_m|):
  - ||J b|| <= (l/(2 pi)) ||b|| (Poincare);
  - J is injective;
  - sum |k_m|^2 |(J b)_m|^2 = ||b||^2 (form identity);
  - c is in range J iff sum |k_m|^2 |c_m|^2 < inf (the H^1 domain).
- **Closed form `torus_form_closed`.** q(c) = sum' |k_m|^2 |c_m|^2 in [0, inf] is lower semicontinuous on l^2, and
  q(J b) = ||b||^2.
- **H-R `torus_HR`, `AHinv_apply`, `weak_unique`.**
  - J J* is the multiplier 1/|k_m|^2 (-Laplacian^-1).
  - <w, b> = <f, J b> for all b has exactly one solution, J* f.
  - For a constant medium, J T^-1 J* is the multiplier 1/(|k_m|^2 tau_m) (A_H^-1).
- **H-T `torus_HT`.** Take a constant inverse medium with delta |v|^2 <= v^T Hinv v <= K^-1 |v|^2. Then
  tau_m = m^T Hinv m/|m|^2 lies in [delta, K^-1], so 0 <= T, delta <= T <= K^-1 (Loewner), and T is a unit
  (`cdiagUnit`).
- **`g8b_chain_T3`.** `DRV1.G8b.H2N5.Cont_chain` applied on T^3 gives G <= V and c0 <= V, for
  V = J T^-1 J* - K J J* + G and every G >= c0.

## N3: beyond T^3

- **`chain_of_isometry` (generic, proved).** For an isometric gradient Grad : W -> Y, any bounded J : W -> E, and a
  medium operator delta <= M <= K^-1 on Y:
  - T = Grad* M Grad satisfies delta <= T <= K^-1;
  - T is a unit (C*-algebra strict positivity);
  - Cont_chain's conclusion holds.
- **`FormDomain Omega C_P` (a Prop, not an axiom).** It asserts:
  - a Hilbert space W;
  - an isometry Grad : W -> L^2(Omega; C^3);
  - an injective bounded J : W -> L^2(Omega; C) with ||J w|| <= C_P ||Grad w||;
  - Grad w is the weak gradient of J w against C^1 test functions supported in Omega.
- **`chain_modulo_formDomain`.** From `FormDomain` and the medium's operator bound, G8b's chain holds on Omega.

## What this changes

- Row S14b's residual narrows. Two items are discharged on T^3 for constant media:
  - complex scalars;
  - the closed-form / representation / form-order content (H-W, H-R, H-T).
- What stays outside Lean:
  - (i) the H^1_D form domain of G8b's graded shell, with its Dirichlet outer face (`FormDomain`; the Neumann inner
    face is the natural condition and needs no trace);
  - (ii) the integration of G8b's pointwise bound into the medium's operator bound on L^2(Omega; C^3);
  - (iii) R^3;
  - (iv) KM1's sympy derivation of the quadratic action;
  - (v) non-constant backgrounds on T^3 (not diagonal in Fourier modes; they enter through (ii) and
    `chain_of_isometry`).
- S14b stays OPEN in DRV1's counts unless DRV1 grades a T^3-only word.
