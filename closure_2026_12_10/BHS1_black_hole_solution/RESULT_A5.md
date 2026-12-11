# BHS1 addendum A5 — RESULT: the full 4-D field equations of (A) on the Painleve-Gullstrand SdS chart, in Lean

Criteria: `FROZEN_CRITERIA_A5.md` (committed alone first). Carl's decision (2026-12-10). Information only: adopts
nothing, changes no gate word, edits no DRV1 file. kappa = 1/2, 5.41 and L* stay POSTULATE-FITTED.

## Verdict

**S18: PROVED MODULO CovariantELForm.**

- No symmetry reduction, no reduced Lagrangian, no Palais. A4's premise `PalaisStaticSpherical` is no longer used.
  Gone with it: the restriction of (A) to the ansatz and the total-derivative drop.
- What Lean certifies from first principles on one chart (`fable_independent_2026/lean_2026/BHS1/Covariant.lean`,
  namespace `BHS1.A5`, 444 lines, 47 theorems/lemmas; standard axioms only, zero sorry):
  - the metric -(1 - v^2) dT^2 + 2 v dT dr + dr^2 + r^2 dOmega^2 as explicit real functions of x : Fin 4 -> R;
  - the inverse metric written out and proved to be the inverse (`inverse`);
  - partial derivatives = Mathlib `deriv` along coordinate lines (`pd`), with locality (`pd_congr`);
  - Christoffel symbols, Ricci tensor, Ricci scalar and G + Lam g by their textbook formulas from those derivatives.
    They are proved equal to closed forms for a general C^2 v on an open set (`Gam_cf`, `pd_Gam1`, `pd_Gam2`,
    `Ric_cf`, `Rs_cf`, `Ein_cf`);
  - for v = s sqrt(2M/r + Lam r^2/3), s^2 = 1: **G_bc + Lam g_bc = 0, all 16 components** (`sds_einstein`), wherever
    r > 0, 0 < f(r) < 1 and sin theta != 0;
  - clock T = x 0: Q = sqrt(-g^ab d_aT d_bT) = 1 at every chart point (`Q_one`), and the clock is in free fall,
    A_m = n^a nabla_a n_m = 0 (`Acc_zero`, `sds_free_fall`);
  - **`stealth_covariant`:** the covariant equations of (A) at P = 0, lambda = 0 all vanish:
    - metric `Eg` (16 components), with its mu_K, W(0) and gamma_L F(Pi) pieces kept;
    - clock `ET`: the divergence of sqrt(-g) J^a;
    - P `EP` (4 components): A_m + lambda n_m + gamma_L (d_m F'(Pi) + F'(Pi) A_m) - K W'(0) e_m;
    - multiplier `Elam`;
    - for every s = +-1, M, Lam, mu_K, gamma_L (every L*), K != 0, every W, F with W(0) = F(0) = W'(0) = 0, and every
      F'. F'(0) drops out, because Pi = 0 and A = 0;
  - `sq_density_stationary`: S (Q - 1)^2 has zero first variation where Q = 1;
  - `stealth_solves_A_covariant`: the hole solves (A) under the one named premise.
- **The named premise `CovariantELForm`:** Eg, ET, EP, Elam are (A)'s Euler-Lagrange equations at P = 0, lambda = 0.
  Its content is three textbook steps that Lean cannot state (Mathlib has no variational calculus on manifolds):
  - Hilbert's variation of sqrt(-g)(R - 2 Lam)/(4K);
  - the algebraic variations of the mu_K term;
  - the linearity of the P terms in the P jets.

  K0 below checks the last two against the action by sympy.

## K0 (sympy vs the Lean statement, term by term): PASS

`bhs1_a5_k0.py` → `.out`, `.json` (peak RSS 70 MB).
- (a)+(b) Independent sympy curvature of the same chart (general v). Every Lean table is parsed from the `.lean` source
  and differenced entry by entry; all differences are zero:
  - g, g^-1, dg/dr, dg/dtheta: 16 each;
  - Gamma, dGamma/dr, dGamma/dtheta: 64 each;
  - Ricci: 16; R: 1; G + Lam g: 16.
  - One dGamma/dtheta entry, Gamma^theta_phiphi, is zero only modulo sin^2 + cos^2 = 1, because sympy writes it as
    -cos 2theta. Lean proves that entry directly from `deriv`.
- (c) SdS: G + Lam g = 0 symbolically for s = +1 and s = -1. With the wrong f (3 Lam/2 in v) it is nonzero:
  E_TT = -Lam (Lam r^3 + 4M - 2r)/(4r) and E_thth = -Lam r^2/2.
- (d) The premise's content against the action:
  - **mu_K metric term:** d/dg^mn of mu^2 (Q-1)^2/(2K), with Q = sqrt(-g^ab T_a T_b) and 16 independent symbols g^mn,
    equals Lean's -mu^2 (Q-1) T_m T_n/(2KQ) in all 16 components.
  - **mu_K clock term:** d/d(d_mT) equals -(mu^2/K) J^m with Lean's J^m = (Q-1)/Q g^mn d_nT, in all 4 components.
  - **sqrt(-g) variation:** d sqrt(-g) = -(1/2) sqrt(-g) g_mn dg^mn at a chart point; the two sides agree to 1e-165.
  - **P sector:** Pi = nabla.P - P.A is linear homogeneous in (P, dP) on a generic jet (symbolic g^mn, Christoffels,
    A). So at P = 0: Pi = 0, the P-sector Lagrangian is -W(0) - gamma_L F(0), and only -(1/2) g_mn of that survives in
    Eg.
  - **P equation:** sympy's `euler_equations` on a 4-D static chart whose clock is ACCELERATED (A_r = f'/(2f) != 0)
    give, at P = 0, exactly sqrt(-g) g^ab (A_b + lambda n_b + gamma_L F'(0) A_b). That is Lean's EP raised, printed
    side by side. This fixed the sign of the gamma_L term (D38).

## MUTATE: PASS (fails to compile, exit 1)

`BHS1_A5_MUTATE.lean` → `bhs1_a5_mutate_lean.out`:
- (M-a) F(0) = 3/7: Eg = 0 does not follow. The residual goal is `g b c = 0 ∨ gam = 0`, so it holds only at
  gamma_L = 0.
- (M-b) wrong f (v built with 3 Lam/2, equation with Lam): ring fails on the nonzero components.

## Build

- `lake build BHS1`: "Build completed successfully (8772 jobs)", exit 0 (`bhs1_a5_build.out`). Every theorem is
  proved; none uses `sorry`.
- `bhs1_axioms.out`: 88/88 lines standard [propext, Classical.choice, Quot.sound]. That is 21 new A5 lines plus 67
  earlier ones.
- Memory (D37):
  - physical footprint 328 MB;
  - `/usr/bin/time` maximum RSS 6.35 GB, above the 6 GB line.
  - The RSS counts the memory-mapped read-only Mathlib .olean files. A bare `lake env lean` on a one-line Mathlib file
    is already 5.73 GB on this machine.
- lakefile.toml was re-read and not edited: the `BHS1` lib already exists. `BHS1.lean` gains `import BHS1.Covariant`.

## What changes for S18

- A4: reduced EL PROVED, covariant step = `PalaisStaticSpherical`, which bundles three things:
  - Palais (a literature theorem);
  - restriction of (A) to the ansatz (CAS);
  - the total-derivative drop (CAS).
- A5: the 4-D equations are evaluated directly, with no reduction. The remaining premise is `CovariantELForm`:
  - Hilbert's variation (literature; e.g. Wald 1984, appendix E);
  - the algebraic matter variations (CAS-checked against the action in K0 (d)).
- Not done: a Lean derivation of the Euler-Lagrange equations from the action itself. That needs a variational
  calculus on Lorentzian manifolds, which Mathlib lacks.
