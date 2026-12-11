# SOB1 addendum A8: frozen criteria (existence for S2b on R^3 by renormalised box exhaustion)

Carl's decision (2026-12-11). This file is committed alone, before any A8 Lean.
- Information only: it adopts nothing, changes no gate word, and edits no DRV1 / ELV1 / ELV2 file.
- kappa = 1/2, X = 5.41 and L* stay FITTED.

## Pre-analysis, from the record, before any A8 Lean

- **Step 1 (box problems) is already in SOB1.** The box functional carries an arbitrary background field g in
  L^2(Q; R^3):
  - `Saq K g rho a = int_Q P(Grad a + g) + <rho, U a>` (Functional.lean);
  - `aqual_existsUnique`: exactly one minimiser for every g;
  - `aqual_weak_EL`: int <Df(Grad a + g), Grad z> + <rho, U z> = 0 for every z in H^1_0(Q).
  With g = grad Phi_0 restricted to Q_n, Phi = Phi_0 + u_n solves form B's equation weakly in Q_n with source rho,
  and Phi = Phi_0 on the boundary. Subtracting the constant int_Q P(g) does not change the minimiser.
  - The renormalised functional is the Bregman part plus int (rho - rho_0) u (integrating by parts the linear term
    <Df(g), grad u>, where u is in H^1_0).
  - It is bounded below and coercive on each box: SOB1's `Phi_coercive` holds for any g.
- **Compactness on a fixed box is already in SOB1:** `rellich : IsCompactOperator B.U` (Space.lean).
  Rellich-Kondrachov is therefore not the missing fact.
- **Step 2 (a bound uniform in n).** J_n(u_n) <= J_n(0) gives Bregman(u_n) <= -int (delta rho) u_n.
  - The Bregman part is bounded below by A7's modulus: weight ~ |grad Phi_0|/a0 ~ 1/r far out, cubic/quadratic
    at the gradient.
  - The source term is bounded through the zero-monopole gauge, then 1-D Hardy for l = 0 (A7) and the S^2 gap for
    l >= 1 (A7, eigenvalue step only).
  - The 3-D statement needs the spherical-harmonic decomposition of functions on R^3 and the radial change of
    variables, neither in Mathlib (A7 D30, D31).
  - Expected: PROVED in the radial l = 0 model, uniformly in the box radius; OPEN in 3-D.
- **Step 3 (limit on every fixed box).** u_n is in H^1_0(Q_n). Restricted to Q_m it lies in H^1(Q_m), not in
  H^1_0(Q_m).
  - SOB1's spaces are per-box sine series with zero trace. There is no H^1(Q) without a boundary condition, and no
    map from H^1_0(Q_n) to H^1(Q_m), in SOB1 or in Mathlib.
  - Minty's trick itself is abstract Hilbert-space algebra and is provable here.
  - Expected: Minty PROVED abstractly; the H^1_loc glue OPEN.
- **Step 5.**
  - C^1 holds modulo Lieberman (A3's Prop). Phi = Phi_0 + u solves the constant-coefficient equation, so A3's
    instance applies locally.
  - The A6 class (|u| <= K/r, flux difference <= K/r^3) is NOT implied by a W-type integral bound.
  - Expected missing: a pointwise decay theorem.

## Words

- S2b EXISTENCE ON R^3 MODULO <one named theorem>: only if every step other than one named classical theorem is
  proved here.
- Otherwise OPEN (which steps).

The lead expects: OPEN (step 2 in 3-D; step 3, the H^1_loc glue; step 5, the decay class). Steps 1 and 4 are not
the obstruction: box existence and per-box compactness are already proved.

## Targets (Lean module `SOB1/Exhaust.lean`, namespace `SOB1.EX`)

- **X1 `box_step`**: for every g and rho, the box problem has exactly one minimiser, and it satisfies the weak EL
  (SOB1 A1-A3, restated).
- **X2 `shift_coco`, `shift_strict`, `shift_coercive`**: the renormalised flux b -> gB(a+b) - gB(a) is co-coercive
  (L = 1), strictly monotone, and has A7's modulus, at every background a.
- **X3 `absorb`**: M <= C + D sqrt M with M, D >= 0 gives M <= 2C + D^2.
- **X4 `gauge_invariance`**: int s = 0 implies int s (u - c) = int s u.
- **X5 `uniform_bound_radial`** (the l = 0 model): v(0) = 0, kappa > 0, and
  kappa int_0^T v'^2 <= int_0^T s v give int_0^T v'^2 <= (4/kappa^2) int_0^T s^2 (1+t)^2.
  The constant does not depend on T.
- **X6 `minty_trick`** (abstract real inner-product space):
  - T is monotone and continuous along lines (t -> T(a - t w) continuous at 0);
  - <a_n, z> -> <a, z> and <T a_n, z> -> <chi, z> for every z;
  - for every eps > 0, eventually <T a_n, a_n> <= <chi, a> + eps.
  Then T a = chi.

## Hygiene and MUTATE

- Lean: zero sorry, standard axioms only.
- Build: `LEAN_NUM_THREADS=2 lake build SOB1`, peak RSS <= 6 GB. The lakefile is not edited.
- MUTATE twins:
  - **M-absorb**: 2C + D^2 -> C + D^2/2 (false: C = 0, M = D^2).
  - **M-gauge**: X4 without int s = 0 (false).
  - **M-minty**: X6 without monotonicity (proof expected to fail).
  - **M-unif**: 4/kappa^2 -> 1/kappa^2 (proof expected to fail).
- The DRV1 patch goes in `SOB1_SPINE_PATCH.md` (section A8) and is not applied.
