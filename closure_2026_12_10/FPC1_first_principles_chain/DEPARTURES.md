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
