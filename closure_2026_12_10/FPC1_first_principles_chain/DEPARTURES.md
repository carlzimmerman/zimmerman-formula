# FPC1 DEPARTURES from FROZEN_CRITERIA.md

Lane FPC1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.

- D1 (T5 structure): the AQUAL class (mu_q, F_q with continuity, F_q(0) = 0, F_q' = mu_q(sqrt s)) and the cap
  principle are fields of the structure (`Core`), so T2 and T3 apply to the theory's own response and Lagrangian.
  `Core` also carries `a0_pos` (it follows from the vacuum principle, but the core without it needs it) and
  `X_nonneg`. `FirstPrinciples` = `Core` + `X_measured` + `vac`. A strengthening, not a weakening.
- D2 (T6 sphere): T6 takes `FPC1.CapSphere` (DRV1's `StaticSphere` with the response left open) instead of a
  `DRV1.StaticSphere`, and converts it with `CapSphere.toStatic` once T2 fixes the response. Every DRV1 statement
  is then applied unchanged. `ofStatic` gives the reverse map, so the two are interchangeable at mu_q = muB.
- D3 (T3 form): the derivative hypothesis is `muB (Real.sqrt s)`, which is definitionally DRV1's
  `F_hasDeriv` form sqrt s / (1 + sqrt s) (`F_hasDeriv_muB` is `F_hasDeriv` itself).
- D4 (T6 scope): lensing (`StaticSphere.lensing`) is left out because it needs P12's no-slip as a per-call
  hypothesis, which the frozen input list did not name; P13 (PN), P15 (rule 5) and P16 (rule 6) are also out. All
  stand in DRV1 unchanged. The screen is instantiated (`P14Screen`).
- D5 (files): the MUTATE twins are three files under `mutate/` (`FPC1_MUTATE_M1/M2/M3.lean`) rather than one
  `FPC1_MUTATE.lean`, so one failure cannot mask another. M3's first draft failed also at a twin-construction
  artefact (a rewrite on a non-normalised derivative); fixed so each twin fails only at its false step.

## Addendum A1

Addendum A1, 2026-12-10 (FROZEN_CRITERIA_A1.md). Carl's decision (2026-12-10). Information only; adopts nothing;
changes no gate word.

- DA1-1 (EinsteinFRW fields): besides the frozen list, `G_pos` (k = 8 pi G must be nonzero for ELV1's
  `conservation_of_einstein`), `X_nonneg` (to cancel 1 + X when the conserved charge's ODE is read off the non-Lambda
  sector) and `a_zero` (normalisation, as in Background). rho_L is a function of time with derivative rho_L'; its
  constancy is a theorem and `toBackground` sets Background's constant rho_L to rho_L(0).
- DA1-2 (P9): Background's `conserved` follows from the named POSTULATE `matter_conserved` (covariant conservation of
  the non-Lambda sector), not from Einstein's equation alone: Einstein + Bianchi give only total conservation. P9 is
  restated covariantly, and its ODE form is then a theorem (ELV1's computed connection). That the clock sector adds
  only the pressureless X n is part of the content written into `efe` (QX17B's identity cited, the clock's covariant
  stress tensor not in Lean).
- DA1-3 (T8 form): T6's conclusion is restated verbatim as the Prop `T6Holds FP S B` and proved by `T6_chain`.
- DA1-4 (rule 6): joints are tied to the theory by J.H0 = FP.H0 and the cold total X M_b; `monotone_slow` added;
  `lensing_inside` left out (a fixed-form identity, not tied to a system; it stands in DRV1).
- DA1-5 (P13): the postulate is named as `P13ClockMap` (c1 = K_B, c3 = -K_B, c4 = c14 - K_B) and DRV1's statements
  are applied after substitution; `alpha2_zero_locus` left out (it is about the closed form, not a row). P-aether
  stays literature.
- DA1-6 (a0 in time): on canonical, the identification rho_L(0) = Omega_L rho_crit(H0) is a named hypothesis inside
  the conjunct (a datum identification). On alt nothing time-dependent is proved beyond rho_crit(H(t)) = total density.
- DA1-7 (T5): C = 20; the metric is written ds^2 = -(1 + 2 Phi) dt^2 + (1 - 2 Psi) dx^2 (DRV1.Lensing swaps the
  names; Phi + Psi is the same). The scratch-olean route worked (`--root=<lane>`); no self-contained fallback needed.
