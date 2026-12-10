# FPC1 addendum A1 RESULT

Lane FPC1, addendum A1, 2026-12-10. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* stay FITTED on the gate card; kappa = 1/2 only from the vacuum postulate. Footings
never pooled. The cold component is cold dark energy. Criteria: FROZEN_CRITERIA_A1.md (committed alone first).

## Words

| target | word | theorems |
|---|---|---|
| A1-T1 Friedmann from Einstein's equation | PROVED | `friedmann_of_einstein` (any k), `friedmann_of_einstein_G` (k = 8 pi G) |
| A1-T2 EinsteinFRW, toBackground, rho_L constant | PROVED (with one named POSTULATE field, see below) | `EinsteinFRW`, `toBackground`, `rhoL_const`, `rhoL_deriv_zero`, `conserved`, `friedmann`, `a0_const`, `rhoCrit_total`, `dm` |
| A1-T3 consistency | PROVED (de Sitter, all 16 components of Einstein's equation) | `EinsteinFRW.consistent`, `T8_consistent` |
| A1-T4 the whole card | PROVED (items listed below; `lensing_inside` and `alpha2_zero_locus` not included) | `T8_full_chain` |
| A1-T5 weak-field null slowness | PROVED with C = 20 | `null_slowness` |

A1-T1: from `Gup a y mu nu = k * TT a rho p (y 0) mu nu` (ELV1's computed Einstein tensor, c = 1 as in ELV1's metric
-dt^2 + a^2 dx^2), (a'/a)^2 = (k/3) rho at every t. Only the 00 component is used.

A1-T2: `toBackground` proves every field of `DRV1.Background`: `friedmann` (P10) from Einstein's equation, rho_L
constant (P8) from Einstein's equation + ELV1's flat-FRW Bianchi identity (`lambda_const_of_einstein`), `conserved`
(P9's ODE n' = -3 (a'/a) n) from the covariant conservation of the non-Lambda sector through ELV1's
`conservation_iff`, `hubble` by definition. One field of `EinsteinFRW` stays a named POSTULATE besides Einstein's
equation itself: `matter_conserved` (the non-Lambda sector, baryons + cold dark energy at share X, is covariantly
conserved on its own; Lambda exchanges no energy with it). Einstein's equation alone gives only the TOTAL conservation;
the split needs this premise (ELV1's `lambda_const_of_einstein` takes it). So P9 is restated covariantly, not removed.
The clock sector's zero FRW stress is QX17B's identity `DRV1.Cosmo.ac2q_frw_stress_zero`, used as cited; the
covariant derivation of the clock's stress tensor is NOT in Lean, and that the clock contributes only the pressureless
charge X n on FRW is part of the content postulated in `efe`.

A1-T4 `T8_full_chain` (FirstPrinciples + CapSphere + EinsteinFRW at the same G, H0, X + named P12, P13, P15, P16):
- (T6) `T6Holds FP S E.toBackground` = T6_chain's whole conclusion, with the background built from Einstein's equation;
- (E) Friedmann with the time-dependent rho_L, and rho_L' = 0, rho_L t = rho_L 0;
- (L) with `P12NoSlip S.g dPhi`, (dPhi + g)/2 = nu(g_N/a0) g_N (`StaticSphere.lensing`);
- (R5) with `P15CountedOnce X Mb Mtot`: Mtot = (1 + X) Mb, Mb/Mtot = 1/(1 + X) (`counted_once`) = 100/641
  (`FormB.hot_baryon_fraction`);
- (R6) every `P16Joint` with H0 matched, X M_b as the cold total: `join`, `continuous_at_R3`, `monotone_slow`,
  `total_slow`, `total_fast`, `vstar_falls`;
- (A0) a0tie(1/2, c, G, rho_L(t)) is the same at every time (ELV1 `a0_const_of_einstein`); on the canonical footing,
  with the named identification rho_L(0) = Omega_L rho_crit(H0), the principles' a0 equals that tie at every time; on
  alt, rho_crit(H(t)) is the total density n + X n + rho_L (`rhoCrit_total`), so a scale tied to rho_crit(t) would
  follow the diluting matter: the alt a0 is a constant only because it is built on today's H0;
- (P13) with `P13ClockMap c1 c3 c4 KB c14`: `alpha1_clock`, `alpha2_clock`, `cT_clock` as they stand. The
  Foster-Jacobson formulas (P-aether) stay literature, NOT FORMALIZED.
Left out: `P16Joint.lensing_inside` (its statement is a fixed-form identity in nu y, not tied to a system; it stands
in DRV1 unchanged) and `alpha2_zero_locus` (a statement about alpha2closed, not a row); both stand in DRV1.

A1-T5: for ds^2 = -(1 + 2 Phi) dt^2 + (1 - 2 Psi) dx^2 and |Phi|, |Psi| <= 1/4,
|sqrt((1 - 2 Psi)/(1 + 2 Phi)) - (1 - (Phi + Psi))| <= 20 (Phi^2 + Psi^2). Fermat's principle stays a named literature
step, NOT FORMALIZED.

## Counts and axioms

`FPC1_A1.lean` compiles (exit 0). 13 theorems + 1 definition with proof content (`toBackground`) = 14
`#print axioms` lines, every one [propext, Classical.choice, Quot.sound]; 0 sorryAx (`fpc1_a1_axioms.out`). Also 1
structure (`EinsteinFRW`) and 4 Prop definitions (`T6Holds`, `P12NoSlip`, `P15CountedOnce`, `P13ClockMap`). No
`sorry`, `axiom` or `native_decide`. `FPC1.lean` unchanged.

## MUTATE (`fpc1_a1_mutate.out`, each file compiled separately)

- A1-M1 (Friedmann with 4 pi/3): FAILS (exit 1; linarith, h gives 3 a'^2 = 8 pi G rho a^2).
- A1-M2 (rho_L constant for a pressure-0 component): FAILS (exit 1; residual -3 (a'/a) rho_L = 0).
- A1-M3 (lensing without no-slip): FAILS (exit 1; residual goal keeps dPhi).
3/3 fail as they must.

## Build commands (placeholders: <lean> = fable_independent_2026/lean_2026, <lane> = this folder, <scratch> = a
directory outside the repo)

From <lean>:
`LEAN_NUM_THREADS=2 lake env lean --root=<lane> -o <scratch>/FPC1.olean -i <scratch>/FPC1.ilean <lane>/FPC1.lean`
`LEAN_NUM_THREADS=2 LEAN_PATH=<scratch>:$(lake env printenv LEAN_PATH) lake env lean <lane>/FPC1_A1.lean`
`LEAN_NUM_THREADS=2 lake env lean <lane>/mutate/FPC1_A1_MUTATE_M<i>.lean` (i = 1, 2, 3; ELV1 / DRV1 oleans only).
ELV1 and DRV1 oleans were current; no `lake build` was needed. `lakefile.toml` not touched.

## Departures

See DEPARTURES.md, section "Addendum A1" (DA1-1 to DA1-7; none weakens a target).
