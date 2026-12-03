# KFP1 FROZEN CRITERIA: the formula chain to kappa = 1/2, every step labelled and certified

CONDITIONAL DERIVATION: kappa = 1/2 follows from premise A; premise A is not derived; kappa = 1/2 stays FITTED.

Fixed and committed alone before any Lean file, script or number of this lane exists. Owner's instruction (verbatim):
"i need first principals formauls for 1/2 derivation and certified in lean.. we can do it now". Owner, also: "Deriving ½
still requires an independent physical rule for the vacuum energy." This lane does not supply that rule. It writes out
the chain with the rule as one named open premise, so that a later lane (KVR1, or the theory session) can discharge it
with no other change.

Starting points on record: the deposited note "Premise A Is a Unit" (closure_2026_12_02/paper_premise_a_steradian/,
DOI 10.5281/zenodo.24752747) and its six lanes PEV1, CUB1, ISO1, STR1, ANU1 (closure_2026_12_01/) and LSR1
(closure_2026_12_02/); campaign_fresh_gravity/CFG894_kappa_campaign_ledger/KAPPA_CLOSURE_2026-11-03.md and
KAPPA_CAMPAIGN_RULES.md; the scoped adoption of the v3s action (finish_2026_11_04/FN1_action_call/
OWNER_DECISION_2026-11-04_ADOPT_V3S_SCOPED.md: "a0 is put in by hand").

## Labels (each step gets exactly one)

DEFINITION; IDENTITY (pure algebra); LAW OF STANDARD PHYSICS (named); RESULT OF THE ADOPTED ACTION (file cited);
PREMISE (not derived).

## Statements to be certified

Symbols: c, G, rho > 0 real; rho is rho_DE on the canonical footing and rho_crit on the alt footing (never pooled).

| id | statement | label |
|---|---|---|
| D1 | a0 = kappa c sqrt(G rho) | DEFINITION (the law; kappa FITTED) |
| D2 | Lambda = 8 pi G rho_DE / c^2 | DEFINITION (standard vacuum-energy form of the cosmological constant) |
| D3 | l = c / sqrt(G rho) | DEFINITION |
| D4 | xi defined by a0 = c^2 / (2 xi l) | DEFINITION |
| A0 | the adopted action does not fix kappa: a0 enters it by hand | RESULT OF THE ADOPTED ACTION (FN1 decision file) |
| S1 | c / l = sqrt(G rho), so a0 = kappa c^2 / l | IDENTITY |
| S2 | kappa = 1 / (2 xi) | IDENTITY |
| E1 | kappa = 1/2 <=> xi = 1 | IDENTITY |
| E2 | kappa = 1/2 <=> Lambda = 32 pi a0^2 / c^4 (kappa > 0) | IDENTITY |
| E3 | kappa = 1/2 <=> G rho_DE = 4 a0^2 / c^2 (kappa > 0) | IDENTITY |
| K1 | from rest at constant a over distance L: v^2 = 2 a L | LAW OF STANDARD PHYSICS (Newtonian kinematics) |
| K2 | v = c: a = c^2 / (2 L) | IDENTITY |
| K3 | special relativity, constant proper acceleration a from rest over distance L: gamma = 1 + a L / c^2; at a = c^2 / (2 L), gamma = 3/2 and v / c = sqrt(5) / 3 < 1 | LAW OF STANDARD PHYSICS (hyperbolic motion) + IDENTITY |
| K4 | Newtonian surface gravity GM / R^2 at R = 2 G M / c^2 equals c^2 / (2 R) | LAW OF STANDARD PHYSICS (Newton; Schwarzschild radius) + IDENTITY |
| P1 | premise A (i), the factor: a0 = c^2 / (2 L) for the vacuum's length L | PREMISE |
| C1 | thin cone of uniform density, length L, apex field per unit solid angle: dg/dOmega = integral_0^L G rho dr = G rho L | LAW OF STANDARD PHYSICS (Newton's inverse square, superposition) |
| C2 | counting the source over a solid angle Omega0 and setting Omega0 G rho L = c^2 / L gives L = c / sqrt(Omega0 G rho) | IDENTITY |
| P2 | premise A (ii), the length: VacuumSourcedPerSteradian, Omega0 = 1 sr, i.e. G rho L^2 = c^2 | PREMISE (the open one) |
| C3 | the full sky, Omega0 = 4 pi: L = l / (2 sqrt(pi)), kappa = sqrt(pi) | IDENTITY |
| T1 | P1 and P2 together give xi = 1 and kappa = 1/2 | IDENTITY (conditional) |
| G1 | general: L = c / sqrt(lambda G rho) and a0 = f c^2 / L give kappa = f sqrt(lambda); with f = 1/2, kappa = 1/2 <=> lambda = 1 | IDENTITY |
| R1 | Poisson's 4 pi G: lambda = 4 pi, kappa = sqrt(pi) | LAW (Poisson) + IDENTITY |
| R2 | Friedmann rate, H^2 = 8 pi G rho / 3, L = c / H: lambda = 8 pi / 3, kappa = sqrt(2 pi / 3) | LAW (Friedmann) + IDENTITY |
| R3 | de Sitter horizon r = sqrt(3 / Lambda) = c / H_Lambda, surface gravity c^2 / r (f = 1): kappa = sqrt(8 pi / 3) | LAW (de Sitter) + IDENTITY |
| R4 | free-fall time t_ff = sqrt(3 pi / (32 G rho)), L = c t_ff: lambda = 32 / (3 pi), kappa = sqrt(8 / (3 pi)) | LAW + IDENTITY |
| R5 | Jeans wavelength with sound speed c, L = c sqrt(pi / (G rho)): lambda = 1 / pi, kappa = 1 / (2 sqrt(pi)) | LAW + IDENTITY |
| R6 | uniform sphere at its own Schwarzschild radius: R^2 = J l^2 with J = 3 / (8 pi); its surface gravity is c^2 / (2 R) (K4), kappa = 1 / (2 sqrt(J)) = sqrt(2 pi / 3) | LAW + IDENTITY |
| R7 | Gauss-ball tidal (per-direction eigenvalue): lambda = 4 pi / 3, kappa = sqrt(pi / 3) | LAW + IDENTITY |
| R* | each of R1-R7 differs from 1/2 | IDENTITY (pi > 3, pi < 3.15) |
| N1 | a0 numbers on both footings, never pooled: H0 = 67.4 km/s/Mpc, Omega_Lambda = 0.6847, G = 6.67430e-11, c = 299792458, 1 pc = 3.0856775814913673e16 m; canonical 9.3603e-11, alt 1.1312e-10 m/s^2 (checked, not used upstream of anything) | numbers |

## Lean file KappaHalf.lean (Mathlib, `lake env lean` in fable_independent_2026/lean_2026, as PEV1 to LSR1)

- T1 the conditional theorem (P1 and P2 give kappa = 1/2);
- T2 E1, E2, E3 as iff, and S1, S2;
- T3 K2, K3, K4;
- T4 G1 and R1-R7: exact kappa and kappa != 1/2;
- T5 C1 (the integral), C2, P2 with 1 sr, C3 with the full sky;
- T6 final theorem: its only hypothesis beyond definitions and positivity of c, G, rho is the named premise
  `PremiseA` = the factor reading (P1) and `VacuumSourcedPerSteradian` (P2). No `sorry`, no `axiom` declarations;
  `#print axioms` for every theorem, expected to list only Lean's foundational propext, Classical.choice, Quot.sound
  (the premise appears as a hypothesis in the theorem's type, printed with `#check`).
- KappaHalf_MUTATE.lean changes one factor (32 pi -> 16 pi in E2) and must fail (exit 1).

## Audit

kfp1_audit.py (python3 -I -B, sympy + mpmath): every closed form and decimal in FORMULAS.md against an exact symbolic
computation; a MUTATE run (one number altered) must exit 1.

## Fixed wording

The top of FORMULAS.md and of the Lean file carries the CONDITIONAL DERIVATION line above. Nowhere is kappa called derived
from first principles. If a step the record treats as a premise turns out to be a theorem of standard physics (or the
reverse), FORMULAS.md says exactly which.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
