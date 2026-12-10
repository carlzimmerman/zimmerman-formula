# Carl's decision 2026-12-10: apply SKY1's spine patch to DRV1

Asked in chat: "Should I apply SKY1's patch, moving P14 from POSTULATE to 'derived from the action, scale fitted'?"
Carl answered verbatim: "Yes, apply it"

What is decided (as proposed in closure_2026_12_10/SKY1_screen_from_the_action/SKY1_SPINE_PATCH.md, SKY1 origin 3fa3c90a7c):
- Row S12b (P14, the screen): leaves the POSTULATE column. It reads PROVED (PARTIAL): a consequence of action (A)'s stiffness term gamma_L F(Pi), gamma_L = K L*^2/2, solved numerically on record (QX17C, C6, D10, LSB1, SSG1), linear kernel in Lean (SKY1); residual = the nonlinear 3-D stiffened solve (numerics, not Lean) and the radius-step idealisation; inside L* the action gives g - g_N = G M / L*^2, not exactly 0.
- Citation fix: MUT2 erratum E2 is dropped from S12b (it concerns MUT2's body-keyed member, not form B's L*).
- Row S17 (L*) stays POSTULATE-FITTED. kappa = 1/2 and 5.41 unchanged.
- Counts after application: POSTULATE 1 (P16 only); PROVED (PARTIAL) +1.
- Changes no gate word. Applied by the session that owns DRV1, as an addendum, after its current step.
