# Carl's decision 2026-12-10: apply HLT1's spine patch to DRV1

Asked in chat: "Should I apply HLT1's patch to the spine, so S14b's health residual covers galaxy backgrounds?"
Carl answered verbatim: "Yes, apply it"

What is decided (as proposed in closure_2026_12_10/HLT1_galaxy_background_health/HLT1_SPINE_PATCH.md, HLT1 origin 2e5433ad2e):
- Row S14b: replace "non-FRW backgrounds are C5's WKB numerics" with HLT1's text (non-FRW static backgrounds at PN order: exact quadratic action, no ghost, no gradient instability where rho_tau >= 0, bounded soft-side rate in host-field lobes; Lean HLT1, 11 theorems; residual beyond-PN, covariant full-metric quadratic action about P0 != 0, nonlinear stability).
- S14b stays OPEN (H-W, H-R, H-T unchanged); no count changes.
- SKY1's "Open item flagged" (the conjugate pair) is marked closed as an ARTEFACT (HLT1 B0).
- Changes no gate word. Applied by the session that owns DRV1, as an addendum, after its current step, together with SKY1's patch (CARLS_DECISION_2026-12-10_SKY1_PATCH_APPLY.md).
