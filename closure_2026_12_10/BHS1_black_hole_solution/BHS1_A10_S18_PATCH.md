# BHS1 A10 — proposed patch for DRV1 row S18 (NOT APPLIED; DRV1 owns its files)

Append to S18's reason, after the A9 domain text:

> **Bifurcation sphere (BHS1 A10, Lambda = 0):**
> - **PG CLOCK: BLACK-HOLE BRANCH ONLY (no-go proved).** In Lean (`BHS1/H/Bifurcation.lean`, 13 theorems,
>   standard axioms):
>   - T_+ = 4M log V + h(r) with h finite at r = 2M, so the s = +1 PG clock -> -infinity on the past horizon and
>     at the bifurcation sphere;
>   - T_- = -(4M log(-U) + h) -> +infinity on the future horizon;
>   - the two PG configurations differ on region I by the non-constant 2 g(r).
> - **EXTENSION WITH ANOTHER CLOCK: NOT DONE IN LEAN.** The Gaussian-normal (Novikov) clock from the time-symmetric
>   slice is a smooth free-fall unit clock through the bifurcation sphere, and the Kruskal metric is vacuum there
>   (K0: sympy, numerics to 7.5e-12; textbook GR).
> - **Missing in Lean:**
>   - a Kruskal curvature engine (r(UV) implicit);
>   - the A5 reduction for a general chart;
>   - the Gaussian-normal clock.
> - The axis and r = 0 are excluded, not proved.

Reading for DRV1:
- The stealth hole certified by S18 (PG clock) is the black-hole branch, I ∪ II.
- The eternal extension carries a different clock and is not certified.

Counts: this patch changes no count. S18's status word is DRV1's to set.
