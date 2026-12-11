# SOB1 addendum A3 result: R3-H and R4-H

Carl's decision (2026-12-10). Criteria `FROZEN_CRITERIA_A3.md` (committed alone before any A3 Lean, 33bf06dd4d).
Information only: adopts nothing, changes no gate word, edits no DRV1 / ELV1 / ELV2 file. kappa = 1/2, X = 5.41 and
L* stay FITTED.

## Verdict

- **R3-H DISCHARGED for the a.e. strong form (data hypothesis: rho in H^1_0(Q)).**
  - SOB1's box minimiser satisfies div(mu(|grad u|/a0) grad u) = 4 pi G rho a.e. on every interior region, nulls
    included, with no lower bound on |grad u| (`formB_strong_EL_ae_data`). The flux mu grad u is in H^1_loc there.
  - The hypothesis moved from the solution (|grad u| >= delta) to the source (rho in H^1_0(Q)). Any C^1 density
    vanishing near the box's faces qualifies.
- **R4-H MODULO NAMED CLASSICAL THEOREM (Lieberman 1991, Thm 1.7).**
  - Form B's profile satisfies Lieberman's structure conditions with delta = 1, g0 = 2 (proved).
  - Given Lieberman's theorem, stated as the `Prop` `LiebermanC1` (not an axiom), the minimiser has a C^1
    representative on every open set whose closure lies in Q, for essentially bounded rho (`formB_C1_of_lieberman`).
  - With N1 it satisfies the field equation a.e. there (`formB_classical_modulo_lieberman`).
- **N3 (domains other than boxes, R^3 included): STILL OPEN.** Not attempted.
- **Hygiene.**
  - Lean, zero sorry: 12/12 targets use only the standard axioms (`sob1_a3_axioms.out`).
  - Modules `SOB1/Coco, NirFlux, Lieberman`. `lake build SOB1` exit 0, with the three modules recompiled, peak RSS
    3.10 GB (`sob1_a3_build.out`).
  - MUTATE: M-coco, M-rad and M-g0 all AS PREDICTED (`sob1_a3_mutate.out`).

## N1: the flux at and off nulls

- **T1 `SOB1.radial_coco`.** If g(t) = a(t) t is nondecreasing and L-Lipschitz on [0, inf), then A(w) = a(|w|) w
  satisfies ||A p - A q||^2 <= L <A p - A q, p - q>.
  - With s = |p|, t = |q|, c = <p, q>, the difference L <...> - ||...||^2 is affine in c.
  - At c = st it is L G (s - t) - G^2 with G = g(s) - g(t): non-negative, since G has the sign of s - t and
    |G| <= L |s - t|.
  - At c = -st it is L G' (s + t) - G'^2 with G' = g(s) + g(t), and 0 <= G' <= L (s + t).
  - Cauchy-Schwarz puts c in [-st, st].
- **T2 `SOB1.formB_coco`, `SOB1.formB_Df_coco`.**
  - g(t) = t^2/(a0 + t), with g(s) - g(t) = (s - t) k and 0 <= k <= 1, gives L = 1.
  - SOB1's K.Df then has L = 1/(4 pi G).
- **T3 `SOB1.Box.Cut.nirenberg_flux`.**

      int eta^2 |D_h A(Grad a)|^2 <= (2 L N ||Grad a||)^2 + 2 L ||Grad r|| ||Grad a||,  for rho = U r.

  Route:
  - The test is D_{-h}(eta^2 D_h u), as in A2.
  - Co-coercivity gives L <D_h A, D_h G> >= |D_h A|^2 pointwise on supp eta (`lower_pt_coco`), at nulls too.
  - The rho term is summed by parts onto rho (`rho_parts`) and bounded by DQ_C1 on r (`Drho_bound`), so no
    |D_h Grad a| enters it.
- **T4 `SOB1.Box.strong_EL_ae_coco`, with `flux_H1_loc_coco` and `div_ae`.** Every component of A(Grad a) has, in every
  direction, a weak derivative in L^2 against tests in {eta >= 1/2}, with int H^2 <= 4 x (the T3 constant). The weak
  divergence equals rho a.e. on {eta > 1/2}.
  - Form B, `formB_strong_EL_ae_data`: div(mu grad u)/(4 pi G) = rho a.e.
- **Not claimed: H^2_loc of u itself at nulls.** A2's H^2_loc stays conditional on |grad u| >= delta. The strong form
  does not need it.
- **Named alternative, not used.** Cianchi-Maz'ya (2018) give the flux in W^{1,2} for rho in L^2 only. With it, the
  data hypothesis rho in H^1_0 could be dropped.

## N2: classical regularity, modulo Lieberman

- **T1 `SOB1.formB_lieberman_structure`.** g(0) = 0, g > 0 on (0, inf), g' = (t^2 + 2 a0 t)/(a0 + t)^2 (HasDerivAt),
  and t g'/g = (t + 2 a0)/(a0 + t), which lies in [1, 2]. `SOB1.formB_Df_radial`: K.Df(w) = (1/(4 pi G)) (g(|w|)/|w|) w.
  Lieberman's other conditions also hold:
  - W^{1,G} contains H^1, since G(t) = int g <= t^2/2.
  - f = 4 pi G rho is bounded.
- **T2 `SOB1.Box.LiebermanC1` (a `Prop`).** For essentially bounded rho, every weak solution on the box has a C^1
  representative on each open O with closure O in Q: phi = U a and grad phi = Grad a a.e. on O. This is weaker than
  Lieberman's C^{1,alpha}_loc and follows from it.
- **T3 `SOB1.Box.formB_C1_of_lieberman`, `formB_classical_modulo_lieberman`.** These are the conditional C^1
  representative, and its pairing with N1's a.e. field equation.

## What this changes

- Row S2b:
  - On boxes, the AQUAL minimiser is a C^1 solution of the field equation a.e. modulo one named classical theorem
    (Lieberman 1991), for rho in H^1_0 and essentially bounded.
  - R3-H is no longer needed.
  - Non-box domains, R^3 included, stay OPEN, so the A9 final row S2b stays OPEN until DRV1 grades the box statement.
- Row S14b is not touched by A3. Its residual is the shell geometry with a Neumann inner face, over complex scalars.
