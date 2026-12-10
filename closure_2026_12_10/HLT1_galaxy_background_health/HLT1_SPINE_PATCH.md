# HLT1 proposal for DRV1 row S14b (NOT applied; DRV1's files untouched; needs Carl's decision)

**Current residual** (`closure_2026_12_10/DRV1_derivation_spine/SPINE.md`, S14b row and gap (vi)): G8b's continuum
hypotheses H-W, H-R, H-T; "the quadratic action's derivation is KM1's sympy; non-FRW backgrounds are C5's WKB
numerics".

**Proposed text for the non-FRW part.** Replace "non-FRW backgrounds are C5's WKB numerics" with:

> non-FRW static backgrounds at PN order: HLT1 (origin of this file).
> - The quadratic action about any static background is derived exactly. Its spectrum is
>   Omega^2 = rho_tau (k^2/chi - K), with chi > 0 (no ghost) and c^2 = rho_tau G K/(K + G mu_K^2) >= 0 wherever
>   rho_tau >= 0 (no gradient instability).
> - Where rho_tau < 0 (host-field lobes), the soft side is forced and the rate is bounded by K |rho_tau| (M_theta - 1).
> - SKY1's frozen pair is an artefact of the Hessian symbol.
> - Lean `HLT1.lean`: 11 theorems, standard axioms, 0 sorry.
> - Residual: beyond-PN terms (O(Phi/c^2)); the covariant quadratic action with the full metric about P0 != 0
>   (HLT1's 1+1 test field gives kappa D.P + rho_d, which the PN reduction does not carry); nonlinear stability.

**Row status.** S14b stays **OPEN**, because H-W, H-R and H-T are unchanged. The proposal narrows the non-FRW part of
its residual only. No count changes (26 / 2 / 1 / 5).

**SKY1 cross-reference.** SKY1_SPINE_PATCH.md's "Open item flagged" (the conjugate pair) can be marked closed as an
ARTEFACT (HLT1 B0), if Carl's decision adopts this.
