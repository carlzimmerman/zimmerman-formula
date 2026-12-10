# FPC1 — one machine-checked chain from stated principles plus measured data (FROZEN CRITERIA)

Lane FPC1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED on the gate card. Footings (canonical / alt) are never pooled. The cold
component is cold dark energy. Committed alone, before any Lean file of this lane exists.

## Goal

One Lean file `FPC1.lean` (namespace FPC1, imports DRV1 modules and targeted Mathlib only; never ChainCert, never bare
Mathlib) whose inputs are named principles (labelled POSTULATE) plus measured data, and in which the law's
functional form, the AQUAL Lagrangian F and kappa = 1/2 are theorems of those principles. kappa = 1/2 is then a
consequence of the vacuum postulate, which is shown EQUIVALENT to it (T4 converse); it is never called derived
without that qualifier.

## Targets (each gets PROVED or NOT PROVED)

- T1 (law from the cap principle): for g > 0, a0 > 0, gd := g - gN:
  (0 < gd and 1/gd = 1/g + 1/a0) iff gN = g^2/(a0 + g); under the cap gd < a0; and g = nuB(gN/a0) gN.
- T2 (response function forced): any mu_q : R -> R such that for every g > 0, gd := g - mu_q(g/a0) g satisfies
  0 < gd and 1/gd = 1/g + 1/a0, has mu_q x = x/(1 + x) = DRV1.muB x for all x > 0.
- T3 (Lagrangian forced): any F_q continuous on [0, inf) with F_q 0 = 0 and derivative equal to DRV1.F's
  (sqrt s / (1 + sqrt s), the exact form of `DRV1.F_hasDeriv`) at every s > 0, equals DRV1.F on [0, inf).
- T4 (kappa from the vacuum principle): for c, G, rho, a > 0, VacuumSourced a G rho c (KFP1's
  VacuumSourcedPerSteradian, same definition) implies a = (1/2) c sqrt(G rho), and the converse holds.
- T5 (structure): `FirstPrinciples` (data G, c, H0, Omega_L > 0; X_measured : X = 541/100 as a measured initial
  condition; Lstar > 0 measured coupling; a footing; a0 > 0 with the vacuum principle on that footing's rho using
  DRV1.rhoCrit), `toFormB` with kappa := 1/2, and `a0_eq : FP.a0 = (toFormB FP).a0 FP.footing`.
- T6 (chain): from FirstPrinciples (+ a DRV1.StaticSphere at (G, a0) and a DRV1.Background at (G, H0, X)) conclude by
  DRV1's own theorems, unweakened: law (rule-4 and nu forms), Newtonian limit, deep limit, BTFR limit, phantom
  non-negativity, a0's closed value on the chosen footing, dust dilution, the expansion / Omega_m share, and the
  screen (P14Screen newton_inside / law_outside). Any item that does not instantiate cleanly is left out and named in
  RESULT.md (then T6 is PROVED for the items listed, and the omission is a departure).
- T7 (independence): (a) for every kappa' > 0 a consistent model of everything except the vacuum principle has
  a0 = kappa' c sqrt(G rho); (b) for every X' >= 0 and L' > 0 the principles without `X_measured` are satisfiable
  with X = X', Lstar = L'.

## Words

Per target: PROVED (compiles, `#print axioms` lists only propext, Classical.choice, Quot.sound) or NOT PROVED
(does not compile, or sorryAx appears, or the statement had to be weakened; obstacle named). No `sorry`, no `axiom`,
no `native_decide`. Axioms of every theorem go to `fpc1_axioms.out`.

## MUTATE twins (each compiled separately; each MUST fail to compile)

- M1: the cap with 1/gd = 1/g + 2/a0 claimed to give gN = g^2/(a0 + g).
- M2: the full-sky vacuum reading (4 pi G rho L = c^2/L) claimed to give a = (1/2) c sqrt(G rho).
- M3: T3 with F_q 0 = 1 claimed to equal DRV1.F on [0, inf).
Outputs to `fpc1_mutate.out`. A twin that compiles is a MUTATE failure and is reported.

## Labels rule

Principles are labelled POSTULATE; G, c, H0, Omega_L, X, L* are measured data. Never "confirmed"; kappa = 1/2 only
"from the vacuum postulate". The record's words on G0b (NO-GO (PROVEN)), on X (read as free, Carl's decision
2026-12-10) and on L* (no mechanism: SKY1, LSM1, MCM1) are restated, not changed. DRV1's five OPEN rows (S2b,
S10c-disc, S12d, S13d, S14b) are not touched. Any deviation from this file goes to DEPARTURES.md.
