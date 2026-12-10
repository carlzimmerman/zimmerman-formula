# FPC1 addendum A1 — cosmology postulates from Einstein's equation, and the whole card (FROZEN CRITERIA)

Lane FPC1, addendum A1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* stay FITTED on the gate card; kappa = 1/2 only "from the vacuum postulate". Footings
never pooled. The cold component is cold dark energy. Committed alone, before `FPC1_A1.lean` exists.

## Goal

(1) Derive DRV1's Friedmann equation (P10) and the constancy of rho_Lambda (P8) from Einstein's equation on flat FRW,
using ELV1's machine-checked Einstein tensor (`ELV1.FRW.Gup`, `einstein`, `bianchi_frw`, `lambda_const_of_einstein`),
and package them as a constructor of `DRV1.Background`. (2) One theorem over the whole card, every extra premise a
NAMED postulate. File `FPC1_A1.lean` (imports `FPC1` via a scratch olean outside the repo, `ELV1.Bianchi`, DRV1
modules; never ChainCert, never bare Mathlib). `FPC1.lean` is not modified.

## Targets (each PROVED or NOT PROVED)

- A1-T1 `friedmann_of_einstein`: a > 0, a' = da/dt, a'' = da'/dt (ELV1's hypotheses); if
  `Gup a y mu nu = k * TT a rho p (y 0) mu nu` for all y, mu, nu (ELV1's form, c = 1 as in ELV1's metric
  -dt^2 + a^2 dx^2), then (a'/a)^2 = (k/3) rho at every t; with k = 8 pi G, (a'/a)^2 = (8 pi G/3) rho.
- A1-T2 `structure EinsteinFRW G H0 X` (a, a', a'', baryon density n, n', rho_L, rho_L', positivity, derivative
  hypotheses, Einstein's equation with total density rho_L + (n + X n) and pressure -rho_L + 0, the named POSTULATE
  that the non-Lambda sector is covariantly conserved on its own, X >= 0, normalisation a(0) = 1);
  `EinsteinFRW.toBackground : EinsteinFRW G H0 X -> DRV1.Background G H0 X` proving `friedmann`, `hubble`,
  `conserved`; `rhoL_const` (rho_L' = 0 and rho_L t = rho_L 0: P8 as a theorem). Docstring cites
  `DRV1.Cosmo.ac2q_frw_stress_zero` for the clock sector's zero FRW stress and says plainly that the covariant
  derivation of the clock's stress tensor is NOT in Lean. Any Background field that does not follow from Einstein's
  equation stays a named POSTULATE field and is reported.
- A1-T3 `EinsteinFRW.consistent`: a model exists (de Sitter at least).
- A1-T4 `T8_full_chain`: FirstPrinciples + CapSphere + EinsteinFRW (same G, H0, X) give `T6_chain` through
  `toBackground`, and in addition: lensing under a named P12 no-slip hypothesis (`StaticSphere.lensing`); rule 5
  (P15, a named counted-once hypothesis): `counted_once` and the baryon fraction 100/641; rule 6 (P16): for every
  `P16Joint`, `join`, `continuous_at_R3`, `total_slow`, `total_fast`, `vstar_falls`; a0 constant in time on the
  canonical tie (from `rhoL_const` / `a0_const_of_einstein`), with what holds on alt stated; the solar-system rows
  (P13): `alpha1_clock`, `alpha2_clock`, `cT_clock` as they stand. DRV1 statements unweakened; an item that does not
  instantiate cleanly is left out and named in RESULT_A1.md.
- A1-T5 (stretch): for |Phi|, |Psi| <= 1/4, n := sqrt((1 - 2 Psi)/(1 + 2 Phi)) obeys
  |n - (1 - (Phi + Psi))| <= C (Phi^2 + Psi^2) with an explicit C. Fermat's principle stays a named literature step.

## Words

PROVED: compiles and `#print axioms` lists only propext, Classical.choice, Quot.sound (all lines to
`fpc1_a1_axioms.out`). NOT PROVED: does not compile, sorryAx appears, or the statement had to be weakened (obstacle
named). No `sorry`, `axiom`, `native_decide`.

## MUTATE twins (each its own file under `mutate/`, compiled separately; each MUST FAIL)

- A1-M1: Friedmann with 4 pi/3 in place of 8 pi/3 (same proof script).
- A1-M2: rho_Lambda constant claimed for a component with pressure 0 instead of -rho (ELV1's script).
- A1-M3: lensing claimed without the no-slip hypothesis.
Outputs to `fpc1_a1_mutate.out`. A twin that compiles is a MUTATE failure and is reported.

## Labels

Postulates stay labelled: the clock sector's zero FRW stress (cited identity), the non-Lambda sector's separate
conservation, P12, P13, P15, P16, cap, AQUAL class, vacuum principle, footing. Deviations go to DEPARTURES.md
(section "Addendum A1", appended).
