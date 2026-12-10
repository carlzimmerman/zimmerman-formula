# SKY1 -> DRV1 spine patch (proposal only; not applied; needs Carl's decision)

SKY1 does not edit DRV1's files. This is for the session that owns DRV1. Information only; changes no gate word.

## Row S12b (P14, the screen)

- **Now:** POSTULATE (P14, physics not derived by the action; MUT2 erratum E2), stated as `P14Screen` (radius form,
  key r < L*).
- **Proposed reading:** the screen is a consequence of action (A)'s stiffness term gamma_L F(Pi), gamma_L = K L*^2/2:
  - its leaf equation is QX17 (E2), the screened constitutive law (1 + gamma_L Pi_+) A + gamma_L D Pi_+ = K W' Phat;
  - its key is the leafwise divergence Pi = D.P against L*, a scalar of the foliation;
  - linearised, its screening length is lambda = L*/sqrt(2 x0 (x0 + 2)) along the host field and L*/sqrt(2 x0)
    across it (Lean `SKY1.lam_par`, `SKY1.lam_perp`, `SKY1.pole_iff`, `SKY1.kernel_q0`; SSG1 `lam_par`,
    `lam_perp`);
  - G1, G2 and G6 were graded on the native stiffened solves (C6, CQ2, D10).
- `P14Screen`'s radius step is the Lean stand-in. MUT1's step grader gives FRZ1's row on both footings (SKY1 K2), and
  its G6 line is D10's native floor.
- **Citation fix:** MUT2 erratum E2 ("the action still lacks a covariant definition of the radius the screen uses") is
  about MUT2's body-keyed member, not form B's L*. Drop it from S12b.
- **Suggested status:** "consequence of (A)'s gamma_L term, solved numerically on record (QX17C, C6, D10, LSB1,
  SSG1); linear kernel in Lean (SKY1); residual = the nonlinear 3-D stiffened solve (numerics, not Lean) and the
  step idealisation. Inside L* the action gives g - g_N = G M/L*^2 (hedgehog), not exactly 0."
- **Counts:** if Carl agrees, P14 leaves the POSTULATE column. S12b would read PROVED (PARTIAL) or "numerical on
  record", Carl's choice. The proposed counts would be POSTULATE 1 (P16 only) and PARTIAL +1.

## Row S17 (L*)

Unchanged: **POSTULATE-FITTED**.
- L* is an independent coupling of (A): E1-E4 and Bianchi hold for every gamma_L >= 0.
- No equation fixes it, and HFX1 graded it numerology-level.
- mu_K L* = 1 is allowed (1/mu_K's bracket [0.112, 5051] pc contains the window) but would be a new postulate.

## Row S12d (PN)

Nothing to add from SKY1 beyond a note: PNX1's "Q = 1, Einstein's equations" is the fallen clock, the law's off
state, and not the screen (SKY1 question A: NO MECHANISM).

## Open item flagged (not a patch)

SKY1's M1 case ii (test field, metric fixed, frozen coefficients) gives a conjugate pair for a held clock in a uniform
field, a gradient instability in that reading alone. The coupled spectrum about a P0 != 0 background is DOF1's
"not computed here". SKY1 makes no health claim.
