# BHS1 A7 — proposed patch for DRV1 row S18 (NOT APPLIED; DRV1 owns its files)

Replace S18's reason (A6's "PROVED MODULO HILBERT (literature)" note) with:

> **S18 (static spherical black hole of (A)): PROVED MODULO HILBERT (cited, D41 proved).**
> - BHS1 A5 (`BHS1/Covariant.lean`) gives the explicit Painleve-Gullstrand Schwarzschild-de Sitter chart. On it,
>   G + Lam g = 0 in all 16 components, Q = 1, and the clock is in free fall.
> - BHS1 A6 (`BHS1/Variations.lean`) proves the slot variations of (A)'s matter density as Mathlib derivatives and
>   builds the Euler-Lagrange operators.
> - BHS1 A7 (`BHS1/Stationary.lean`, namespace `BHS1.A7`; standard axioms only, zero sorry) proves D41 on the chart.
>   For every compactly supported smooth variation of all fields (G^ab, T, P, lambda) inside the chart domain:
>   - (a) `first_var_line`: the combined-line first variation of the density.
>   - (b) `chart_identity`: that variation equals EL . delta-phi + sum_b d_b J_b, with the explicit flux
>     J_b = -gam F'(0) sqrt(-g) g^bc delta-P_c.
>   - (c) `div_integral_zero`, `matter_first_variation_zero`: int d_b J_b = 0 (Mathlib integration by parts), hence
>     int (d/d eps L_m) = 0.
>   - (d) `action_hasDeriv`: d/d eps int L_m = int d/d eps L_m (dominated differentiation).
> - `stealth_action_stationary`: the matter action has zero first variation. With `HilbertIntegrated`, the gravity
>   first variation is 0 on the hole, and the total first variation is 0. This holds for every s = +-1, M, Lam,
>   mu_K, gamma_L (every L*), K, and continuous W, F with W(0) = W'(0) = F(0) = 0.
> - The one cited statement is Hilbert's integrated variation of sqrt(-g)(R - 2 Lam): Hilbert 1915, Nachr. Ges. Wiss.
>   Goettingen, Math.-Phys. Kl. 395-407; Wald 1984 App. E.1; Carroll 2004 sec. 4.3; Landau-Lifshitz sec. 95.
>   These are section-level locators; equation numbers were not checked.
> - K0: an independent implementation of the density with a 150-digit complex-step derivative checks (a) and (b).
>   A quadrature checks int D = 0. MUTATE (flux +gam; combined variation without the dP term) fails in Lean and in
>   K0.

Reading for A14's words (DRV1 decides):
- A17 (d4411d7da6) gives the route: a precise Hilbert locator plus D41 in Lean, or D41 and Hilbert carried as one
  cited statement.
- Both parts are now done: D41 is a Lean theorem, including the interchange of d/d eps and the integral. Hilbert's
  integrated variation is the only cited statement.
- Removing Hilbert would need a Lean variational calculus for curvature on a Lorentzian manifold, which Mathlib does
  not have.

Counts: this patch changes no count by itself; S18 moves only if DRV1 applies A14's word.
