# BHS1 A6 — proposed patch for DRV1 row S18 (NOT APPLIED; DRV1 owns its files)

Replace S18's reason (A5's "PROVED MODULO CovariantELForm" note) with:

> **S18 (static spherical black hole of (A)): PROVED MODULO HILBERT (literature).**
> - BHS1 A5 (`BHS1/Covariant.lean`) evaluates the full 4-D covariant field equations on the explicit
>   Painleve-Gullstrand Schwarzschild-de Sitter chart: G + Lam g = 0 in all 16 components, Q = 1, free fall.
> - BHS1 A6 (`BHS1/Variations.lean`, namespace `BHS1.A6`; standard axioms only, zero sorry) proves the matter
>   variations of (A) as Mathlib derivatives of one explicit jet density:
>   - the mu_K term at any jet: Jacobi from the written determinant; metric and clock variations;
>   - every P-sector slot at P = 0: G, dG, d_aT, d_a d_bT, P, dP, lambda. The W(K|P|) kink is handled by W'(0) = 0.
> - Lean builds the Euler-Lagrange operators from those derivatives, with the dropped total derivatives written. On the
>   chart, clock, P and lambda EL vanish, and the metric matter EL is (1/2) sqrt(-g) g (W(0) + gam F(0)) = 0.
> - `stealth_solves_A_hilbert`: for every s = +-1, M, Lam, mu_K, gamma_L (every L*), K, and W, F with
>   W(0) = W'(0) = F(0) = 0, the hole solves all of (A)'s EL equations under the single premise `HilbertVariation`.
>   That premise is Hilbert's variation of sqrt(-g)(R - 2 Lam), a literature theorem.
> - K0: sympy differentiates the same density, 61 slot comparisons, worst |diff| 7e-192; the background is symbolic.
>   MUTATE (Jacobi +1/2; -gamma_L in the P variation) fails in Lean and in sympy.

Reading for A9 / A14's words (DRV1 decides):
- A16 (af8bf7031e) sets the condition: the mu_K and P variations become Lean theorems and Hilbert alone remains.
  That condition is now met.
- The one statement outside Lean besides Hilbert is the definition of the EL operator, i.e. integration by parts with
  the total derivatives written (D41). It is a definition, not a premise about (A).
- Removing Hilbert would need a Lean variational calculus for curvature on a Lorentzian manifold. Mathlib has none.

Counts: this patch changes no count by itself; S18 moves only if DRV1 applies A14's word.
