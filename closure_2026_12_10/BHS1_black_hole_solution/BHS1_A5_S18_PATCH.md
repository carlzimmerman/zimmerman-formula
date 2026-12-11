# BHS1 A5 — proposed patch for DRV1 row S18 (NOT APPLIED; DRV1 owns its files)

Replace S18's reason (A15's Reading 2 note) with:

> **S18 (static spherical black hole of (A)): PROVED MODULO CovariantELForm.**
> - BHS1 A5 (`fable_independent_2026/lean_2026/BHS1/Covariant.lean`, `BHS1.A5.stealth_covariant`; standard axioms
>   only, zero sorry) evaluates the FULL 4-D covariant equations of (A) on the explicit Painleve-Gullstrand
>   Schwarzschild-de Sitter chart. There is no symmetry reduction, no reduced Lagrangian and no Palais step.
> - On one chart, from Mathlib real derivatives, Lean proves:
>   - the explicit inverse metric;
>   - Christoffel symbols, Ricci tensor and scalar by their textbook formulas;
>   - G_bc + Lam g_bc = 0 in all 16 components (`sds_einstein`);
>   - Q = 1 identically (`Q_one`) and a free-falling clock, A = 0 (`sds_free_fall`);
>   - every equation of (A) at P = 0, lambda = 0 vanishing: metric with its mu_K, W(0), gamma_L F(Pi) pieces; clock
>     current; P equation with gamma_L (d F'(Pi) + F'(Pi) A); multiplier.
> - The result holds for every gamma_L (every L*), Lambda, M, mu_K, K != 0, s = +-1, and every W, F with
>   W(0) = W'(0) = F(0) = 0 (F'(0) drops out), wherever r > 0, 0 < f(r) < 1 and sin theta != 0.
> - The one named premise `CovariantELForm`: these are (A)'s Euler-Lagrange equations at P = 0, lambda = 0. It covers:
>   - Hilbert's variation of sqrt(-g)(R - 2 Lam), a literature theorem;
>   - the algebraic variation of the mu_K term, checked exactly against the action in sympy;
>   - the P terms' linearity in the P jets, with the P equation checked by `euler_equations` on an accelerated clock.
>
>   `stealth_solves_A_covariant` gives the solution under it.
> - A4's `PalaisStaticSpherical` is no longer needed. Palais, the ansatz restriction and the total-derivative drop are
>   gone.
> - K0: every Lean curvature table equals sympy's entry by entry, and the EL pieces match the action term by term.
>   The MUTATE twin (F(0) = 3/7; wrong f) fails to compile.

Reading for A9 / A14's words (DRV1 decides):
- The remaining premise is a literature theorem (Hilbert) plus CAS-checked algebraic matter variations. No reduction
  or symmetry argument remains.
- What would remove it: a Lean derivation of Euler-Lagrange equations from an action on a Lorentzian manifold. Mathlib
  has no such calculus.
- If A14's disclosed word admits "a literature theorem plus a CAS-checked algebraic step", it now applies to S18.
  Otherwise S18 stays OPEN with this narrower reason: "covariant EL form of (A) = Hilbert's variation + algebraic matter
  variations (CAS)".

Side note (unchanged words): A2's Lambda-branch numbers stay NOT COMPUTED for gamma_L > 0 (A4 side item).

Counts: this patch changes no count by itself.
