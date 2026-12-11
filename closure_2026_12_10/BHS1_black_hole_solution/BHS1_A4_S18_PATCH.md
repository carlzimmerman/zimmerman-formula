# BHS1 A4 — proposed patch for DRV1 row S18 (NOT APPLIED; DRV1 owns its files)

Replace S18's reason with:

> **S18 (static spherical black hole of (A)): PROVED MODULO NAMED POSTULATE (Palais).**
> - BHS1 A4 (`fable_independent_2026/lean_2026/BHS1/Reduced.lean`, `BHS1.A4.stealth_reduced_EL`; standard axioms only,
>   zero sorry) proves that the four Euler-Lagrange expressions of the explicit 1-D Lagrangian of action (A) vanish on
>   Schwarzschild-de Sitter with the Painleve-Gullstrand clock (Q = 1, A = 0, P = 0, charge 0).
>   - The Lagrangian is the static spherical ansatz with a tilted clock and P a field, gamma_L F(Pi) kept.
>   - It holds for every gamma_L (so every L*), Lambda, M, mu_K, K != 0, and every W, F with
>     W(0) = W'(0) = F(0) = F'(0) = 0 (raw and blend), at every r with 0 < f(r) < 1.
>   - The expressions are built from genuine derivatives of the Lean-defined Lagrangian.
> - The jet identity removing R's second derivatives is a Lean theorem (`eh_total_derivative`).
> - The covariant-to-reduced step is ONE named premise, `PalaisStaticSpherical`. It covers three steps:
>   - restriction of (A) to the ansatz;
>   - dropping that total derivative (its EL vanish identically: sympy K0);
>   - Palais symmetric criticality for SO(3) times static time translations.
>
>   `stealth_solves_A` gives the solution under it.
> - K0 matches the Lean Lagrangian, sigma, Pi and all slot derivatives to the covariant sympy construction term by
>   term.
> - The MUTATE twin (F(0) != 0; wrong f) fails to compile.
> - The previous OPEN reason ("sympy step with no named postulate") no longer applies.
> - Add `PalaisStaticSpherical` to the premise list beside the other named premises. Like them it is a premise, not a
>   POSTULATE of physics: it is a standard theorem of the calculus of variations that Lean cannot state.

Side note for the S18 row (unchanged words):
- A2's Lambda-branch numbers are NOT COMPUTED for gamma_L > 0 (BHS1 A4 side item).
- The Sun's window start (about 4 L*) lies inside LSB1's stiff zone. The branch may shrink or vanish.
- E_inf < 0 holds on any surviving junction, so the datum E_inf = 0 still excludes it.

Counts: if DRV1 grades S18 under A9's words, S18 moves from OPEN to PROVED MODULO NAMED POSTULATE. DRV1 decides; this
patch changes no count by itself.
