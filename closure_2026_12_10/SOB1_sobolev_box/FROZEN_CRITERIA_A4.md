# SOB1 addendum A4: frozen criteria (DRV1 row S14b on the 3-torus)

Carl's decision (2026-12-10). This file is committed alone, before any A4 Lean. Information only: it adopts nothing,
changes no gate word, and edits no DRV1 / HLT1 / H2N5 file. kappa = 1/2, X = 5.41 and L* stay FITTED.

Context. DRV1 row S14b (continuum perturbation health) is OPEN on G8b's continuum hypotheses (H2N5):
- H-W: the H^1 form domain W, with J : W -> L^2 bounded (Poincare);
- H-R: the physical inverses are A_H^-1 = J T^-1 J* and L^-1 = J J* (representation theorem);
- H-T: pointwise H >= K and H bounded above give delta <= T <= K^-1 as operators.
Given these, G8b's continuum chain `DRV1.G8b.H2N5.Cont_chain` is already proved for bounded operators.
A4 works on the periodic 3-torus T^3, where Fourier modes diagonalise every constant-coefficient operator. All
scalars are complex, as G8b needs.

## Status words for S14b

- **S14b PROVED ON T^3**: on T^3, for the record's constant backgrounds, Lean proves three things:
  - the mode-by-mode health of the quadratic action, uniformly in the wavevector;
  - H-W, H-R and H-T on the Fourier form domain;
  - G8b's chain conclusion.
- **PROVED MODULO NAMED CLASSICAL THEOREM** (beyond T^3): the remaining analytic input is one named, published theorem,
  stated as a Lean `Prop` (never an axiom). Lean proves the chain from that `Prop` plus checkable hypotheses.
- **OPEN**: none of the above.

The word is given separately for:
- (a) T^3 with constant media;
- (b) bounded domains (box / shell, variable media);
- (c) R^3.

## Setup (Lean module `SOB1/Torus.lean`, namespace `SOB1.Torus`)

- Modes: Lam = {m in Z^3, m != 0}. The zero mode is the constant (gauge) mode, and fields are mean-zero.
- On a torus of side l, |k_m|^2 = (2 pi / l)^2 |m|^2.
- `k_gap`: |k_m|^2 >= (2 pi / l)^2 for every m != 0.
- E = W = l^2(Lam; C). `torus_parseval`: Mathlib's `mFourierBasis` (a Hilbert basis of L^2(UnitAddTorus 3) indexed
  by Z^3) identifies L^2(T^3) with l^2(Z^3; C).
- Generic part, for any index set with weights lam >= lam_min > 0 (SOB1's `Weights`):
  - `cdiag`: the complex diagonal operator with a bounded real multiplier;
  - its symmetry, its order (pointwise bounds give Loewner bounds), and its inverse (a unit when the multiplier is
    >= delta > 0).

## Targets

### N1: mode-by-mode health, uniform in the wavevector (constant backgrounds)

- **N1-T1 `km1_mode_T3`** (Minkowski scalar sector, DRV1 S14b (A2), KM1).
  - For every m in Lam, constraint elimination is valid, since k_m != 0.
  - The reduced coefficient of psi is A omega^2 - B |k_m|^2, with A = (8 + 12 eps)/eps and B = 4 (2 - alpha)/alpha.
  - For eps > 0 and 0 < alpha < 2: A > 0 and B > 0, the same constants for every m.
- **N1-T2 `km1_forms_T3`.** On l^2(Lam; C) the reduced kinetic form is A ||c||^2: positive definite, no ghost. The
  reduced gradient form q(J b) = B ||b||^2 satisfies

      q(J b) >= B (2 pi / l)^2 ||J b||^2,

  so the gradient energy is coercive with a gap, uniformly in the mode.
- **N1-T3 `host_mode_T3`** (HLT1 B1, uniform host). For every mode, the kinetic coefficient
  chi = q/(1 + G q) + mu_K^2/K satisfies chi >= q_min/(1 + G q_min) > 0, uniformly, when q lies in
  [q_min, q_max] with q_min > 0. The principal coefficient c^2 = rho_tau G K/(K + G mu_K^2) is >= 0 for rho_tau >= 0,
  the same in every direction.

### N2: G8b's hypotheses on T^3 (constant media)

- **N2-T1 H-W `torus_HW`.**
  - J b = (b_m / |k_m|)_m is a bounded operator on l^2(Lam; C): ||J b|| <= (l / 2 pi) ||b||, the Poincare inequality
    on T^3.
  - J is injective.
  - The form identity: sum_m |k_m|^2 |(J b)_m|^2 = ||b||^2.
  - The domain is characterised: c is in range J iff sum |k_m|^2 |c_m|^2 < inf.
- **N2-T2 closed form `torus_form_closed`.** The gradient form q(c) = sum' |k_m|^2 |c_m|^2 (valued in [0, inf]) is
  lower semicontinuous on l^2(Lam; C). This is Kato's closedness criterion for a nonnegative form.
- **N2-T3 H-R `torus_HR`.**
  - J J* is the multiplier 1/|k_m|^2, the inverse of -Laplacian on mean-zero fields.
  - For every f there is exactly one w in W with <w, b>_W = <f, J b>_E for all b, namely J* f (weak solutions are
    unique).
  - For a constant medium T = cdiag(tau), J T^-1 J* is the multiplier 1/(|k_m|^2 tau_m), which is A_H^-1.
- **N2-T4 H-T `torus_HT`.** Take a constant real symmetric 3x3 matrix Hinv (the inverse medium) with
  delta |v|^2 <= v^T Hinv v <= K^-1 |v|^2. Then tau_m = m^T Hinv m / |m|^2 lies in [delta, K^-1], so
  delta <= T <= K^-1 as operators and T is a unit.
- **N2-T5 `g8b_chain_T3`.** With N2-T1 to N2-T4, `DRV1.G8b.H2N5.Cont_chain` applies on T^3: G <= V and c0 <= V for
  V = J T^-1 J* - K J J* + G, for every bounded G >= c0.

### N3: beyond T^3

- **N3-T1 `chain_of_isometry`** (proved, generic). Let W, Y, E be complex Hilbert spaces, Grad : W -> Y an isometry,
  J : W -> E bounded, and M a bounded operator on Y with delta <= M <= K^-1. Then T = Grad* M Grad satisfies
  delta <= T <= K^-1, T is a unit, and Cont_chain's conclusion holds. This reduces H-T to an operator bound on the
  medium.
- **N3-T2 `FormDomain` (a `Prop`, NOT an axiom).** For a bounded Lipschitz domain Omega and its Dirichlet boundary
  part:
  - there is a Hilbert space W with an isometric gradient Grad : W -> L^2(Omega; C^3);
  - there is a bounded injective J : W -> L^2(Omega; C) with ||J w|| <= C_P ||Grad w||;
  - Grad is the weak gradient of J w.
  This is the Poincare-Friedrichs inequality with the closure of test functions (H^1_D(Omega)), as in Necas (1967),
  Direct Methods in the Theory of Elliptic Equations, ch. 1 (named without a theorem number).
  - **N3-T3 `chain_modulo_formDomain`**: from `FormDomain` and the operator bound on the medium (H-T in operator
    form), G8b's chain holds on Omega.
  - Word for (b): PROVED MODULO NAMED CLASSICAL THEOREM, with the integration of pointwise bounds named as a separate
    elementary step. That step is proved over R on boxes in SOB1.Forms (`Mop_quad`).
- **(c) R^3: OPEN** for the chain. On R^3 the spectrum has no gap, so J is not bounded and L^-1 is unbounded (H2N5's
  L1). The mode-by-mode positivity of N1 holds for every k != 0 but is not lifted to R^3 here.

## Hygiene and MUTATE

- Lean: zero sorry, standard axioms only ([propext, Classical.choice, Quot.sound]) for every target, checked by
  `sob1_a4_axioms.lean` / `.out`.
- Build: `LEAN_NUM_THREADS=2 lake build SOB1`, peak RSS <= 6 GB, with the log in `sob1_a4_build.out`.
- `FormDomain` enters only as a hypothesis.
- MUTATE twins (`sob1_a4_mutate.py`); every control exits 0 and every mutant exits != 0:
  - **M-gap**: `k_gap` with the zero mode allowed (Lam replaced by all of Z^3). False: m = 0.
  - **M-HT**: `torus_HT` with the upper bound K^-1 replaced by delta / 2. False.
  - **M-ghost**: `km1_mode_T3` with eps > 0 replaced by eps < 0. Its conclusion A > 0 is false for -2/3 < eps < 0.
- The lakefile is not edited, because the `SOB1` library globs its modules. Re-read it before any edit if one is needed.
- A DRV1 S14b patch is written in `SOB1_SPINE_PATCH.md` (section A4) and not applied.
