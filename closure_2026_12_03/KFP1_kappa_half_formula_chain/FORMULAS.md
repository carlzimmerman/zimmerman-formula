# KFP1: the formula chain to kappa = 1/2

**CONDITIONAL DERIVATION: kappa = 1/2 follows from premise A; premise A is not derived; kappa = 1/2 stays FITTED.**

Nothing here derives kappa from first principles. What it gives is the whole chain, every step labelled, every algebraic
step machine-checked in Lean (`KappaHalf.lean`, run log `lean_run.txt`), and every number checked exactly by
`kfp1_audit.py` (output `kfp1_audit.out`). Criteria were frozen first (`FROZEN_CRITERIA.md`, dc97cb206f). Lean
certificates: b200a19ca0.

Labels: **DEFINITION**, **IDENTITY** (pure algebra), **LAW** (law of standard physics, named), **ACTION** (result of the
adopted action, file cited), **PREMISE** (not derived). Lean theorem names are in brackets.

## 1. Definitions

| id | formula | label |
|---|---|---|
| D1 | a0 = kappa c sqrt(G rho) | DEFINITION. The law. kappa = 1/2 is FITTED (measured 0.417 +- 0.095 canonical, 0.345 +- 0.078 alt; CFG493) |
| D2 | Lambda = 8 pi G rho_DE / c^2 | DEFINITION (the cosmological constant of a vacuum energy density, from Einstein's equations) |
| D3 | l = c / sqrt(G rho) | DEFINITION |
| D4 | xi defined by a0 = c^2 / (2 xi l), i.e. xi = c^2 / (2 a0 l) | DEFINITION |
| A0 | the adopted v3s action takes a0 as an input: "a0 is put in by hand" | ACTION (finish_2026_11_04/FN1_action_call/OWNER_DECISION_2026-11-04_ADOPT_V3S_SCOPED.md). The action supplies no step of this chain. KT2 (rebuild_2026_10_22/KT2_mu2_action_gas_tail/) explains a factor 2 from a chi^2 portal but leaves kappa = 1/(2b) with b = 1 as premise A in a new place |

Here rho is rho_DE on the canonical footing and rho_crit on the alt footing. The two are never pooled.

## 2. Identities that hold for any kappa

| id | formula | label |
|---|---|---|
| S1 | c / l = sqrt(G rho), so a0 = kappa c^2 / l | IDENTITY [S1_c_over_ell, S1_a0_over_ell] |
| S2 | kappa = 1 / (2 xi) | IDENTITY [S2_kappa_xi] |
| E1 | kappa = 1/2 <=> xi = 1 | IDENTITY [E1_half_iff_xi_one] |
| E2 | kappa = 1/2 <=> Lambda = 32 pi a0^2 / c^4 | IDENTITY, kappa > 0 [E2_half_iff_Lambda]; in general 32 pi a0^2 / c^4 = 4 kappa^2 Lambda |
| E3 | kappa = 1/2 <=> G rho_DE = 4 a0^2 / c^2 | IDENTITY, kappa > 0 [E3_half_iff_Grho]; in general 4 a0^2 / c^2 = 4 kappa^2 G rho |

So "kappa = 1/2", "xi = 1", "Lambda = 32 pi a0^2 / c^4" and "G rho_DE = 4 a0^2 / c^2" are one statement in four forms.
None of them is a reason for the others.

## 3. The factor 1/2: premise A, part (i)

| id | formula | label |
|---|---|---|
| K1 | from rest at constant a: v = a t, x = a t^2 / 2, so v^2 = 2 a x | LAW (Newtonian kinematics) [K1_newton_kinematics] |
| K2 | v = c reached over the distance L: a = c^2 / (2 L) | IDENTITY [K2_factor_half] |
| P1 | **a0 is the uniform acceleration that takes a body from rest to c over the vacuum's length L**: c^2 = 2 a0 L | **PREMISE** (`FactorReading`) |
| K3 | special relativity, constant proper acceleration a from rest: gamma = 1 + a x / c^2. At a = c^2 / (2 L), after the distance L: gamma = 3/2, (v/c)^2 = 5/9, v = (sqrt(5)/3) c = 0.7454 c | LAW (hyperbolic motion) + IDENTITY [K3_hyperbolic, K3_gamma_three_halves] |
| K4 | Newtonian surface gravity G M / R^2 at the Schwarzschild radius R = 2 G M / c^2 equals c^2 / (2 R) | LAW (Newton; Schwarzschild radius) + IDENTITY [K4_schwarzschild_factor] |

The factor has standard-physics readings (K2, K4), which the record calls isotropic (ISO1). K3 is new here: the
kinematic reading is Newtonian only. In special relativity no constant acceleration reaches c over a finite length; the
body reaches 0.7454 c. That makes P1 a choice of reading, not a theorem of relativistic kinematics. K4 gives the same 1/2
without kinematics, but there the length is a Schwarzschild radius, not l (row R6).

## 4. The length: premise A, part (ii), counted per steradian

| id | formula | label |
|---|---|---|
| C1 | a thin cone of uniform density, length L, pulls its apex with dg/dOmega = integral_0^L G rho (r^2 / r^2) dr = G rho L | LAW (Newton's inverse square and superposition) [C1_integrand, C1_cone] |
| C2 | count the source over a solid angle Omega0 and set Omega0 G rho L = c^2 / L (the field over the length L builds a potential depth c^2). Then L = c / sqrt(Omega0 G rho) | IDENTITY [C2_solid_angle_length] |
| P2 | **Omega0 = 1 sr**: G rho L^2 = c^2, so L = l | **PREMISE** (`PerSteradianLength`) [T5_per_steradian_is_ell; T5_per_steradian_exists shows the length exists for every rho] |
| C3 | the full sky, Omega0 = 4 pi: L = l / (2 sqrt(pi)) = 0.2821 l, and with P1, kappa = sqrt(pi) = 1.7725 | IDENTITY [C3_full_sky] |

C1 is a density. It carries sr^-1 and becomes a rate only after a solid angle is multiplied in. The one isotropic,
unit-free choice is the full sky, 4 pi, which gives kappa = sqrt(pi) (C3), not 1/2. One steradian gives l, but per
square degree or per spat the same count gives a different length. That is why the record (STR1, ANU1, LSR1; the
deposited note "Premise A Is a Unit", DOI 10.5281/zenodo.24752747) calls P2 a choice of unit.

## 5. The conditional theorem and the open premise

**The open premise**, named `VacuumSourcedPerSteradian` in Lean: *there is a length L at which the vacuum's Newtonian
field counted over one steradian, (G rho L) x (1 sr), equals c^2 / L, and a0 is the uniform acceleration that carries a
body from rest to c over that L.* It is P1 and P2 for the same L, which is premise A as LSR1 states it word for word.

| id | statement | label |
|---|---|---|
| T1 | P1 and P2 for the same L give kappa = 1/2 | IDENTITY, conditional [T1_conditional] |
| T6 | for c, G, rho > 0: VacuumSourcedPerSteradian(a0) implies kappa = 1/2, xi = 1, Lambda = 32 pi a0^2 / c^4 and G rho = 4 a0^2 / c^2 | IDENTITY, conditional [T6_kappa_half_from_open_premise] |
| T6d | any rule R with R => VacuumSourcedPerSteradian closes the chain with no other change | IDENTITY [T6_discharge] |
| T6e | given D1, VacuumSourcedPerSteradian(a0) <=> kappa = 1/2 | IDENTITY [T6_premise_iff_half] |

T6e is the honest size of the gap. With the definitions in place, the open premise is exactly as strong as kappa = 1/2.
A rule that discharges it does not make the premise weaker. It has to say, from somewhere else, that the vacuum's source
counts once per steradian and that a0 is the kinematic rate over that length. P2 on its own fixes only a length
(T5_per_steradian_exists). The content lies in tying a0 to that length through P1.

## 6. What each standard isotropic length gives instead

General rule [G1_kappa_of_length]: L = c / sqrt(lambda G rho) and a0 = f c^2 / L give kappa = f sqrt(lambda). With
f = 1/2, kappa = 1/2 <=> lambda = 1 [Rstar_only_lambda_one]. Every row below is LAW (named) + IDENTITY, and every
kappa differs from 1/2 (Lean, using pi > 3 and pi < 4).

| row | length (standard law) | lambda | f | kappa, closed form | kappa | Lean |
|---|---|---|---|---|---|---|
| R1 | Poisson, nabla^2 Phi = 4 pi G rho: L = c / sqrt(4 pi G rho) | 4 pi | 1/2 | sqrt(pi) | 1.7725 | R1_poisson |
| R2 | Friedmann rate, H^2 = 8 pi G rho / 3: L = c / H | 8 pi / 3 | 1/2 | sqrt(2 pi / 3) | 1.4472 | R2_friedmann |
| R3 | de Sitter horizon r = sqrt(3 / Lambda) = c / H_Lambda, surface gravity c^2 / r | 8 pi / 3 | 1 | sqrt(8 pi / 3) | 2.8944 | R3_de_sitter |
| R4 | free-fall time t_ff = sqrt(3 pi / (32 G rho)): L = c t_ff | 32 / (3 pi) | 1/2 | sqrt(8 / (3 pi)) | 0.9213 | R4_free_fall_length, R4_free_fall |
| R5 | Jeans wavelength with sound speed c: L = c sqrt(pi / (G rho)) | 1 / pi | 1/2 | 1 / (2 sqrt(pi)) | 0.2821 | R5_jeans |
| R6 | uniform sphere at its own Schwarzschild radius: R^2 = J l^2, J = 3 / (8 pi); surface gravity c^2 / (2 R) (K4) | 8 pi / 3 | 1/2 | 1 / (2 sqrt(J)) = sqrt(2 pi / 3) | 1.4472 | R6_uniform_sphere, R6_kappa |
| R7 | Gauss-ball tidal (per-direction eigenvalue 4 pi G rho / 3) | 4 pi / 3 | 1/2 | sqrt(pi / 3) | 1.0233 | R7_tidal |
| P2 | per-steradian count (premise A) | 1 | 1/2 | 1/2 | 0.5000 | T1_conditional |

R3 at f = 1/2 is R2. R6 is the one row where both the factor 1/2 and the length come from a single standard law, and it
gives sqrt(2 pi / 3) = 1.4472, because the length carries 8 pi / 3. Every row gets its pi from Gauss's 4 pi (the full
sphere) or from a period. No standard law that rho enters gives lambda = 1.

## 7. Numbers on both footings (never pooled)

Constants: c = 299792458 m/s; G = 6.67430e-11 m^3 kg^-1 s^-2 (CODATA 2018); H0 = 67.4 km/s/Mpc; Omega_Lambda = 0.6847;
1 pc = 3.0856775814913673e16 m. H0 = 2.18429e-18 s^-1, rho_crit = 3 H0^2 / (8 pi G), rho_DE = Omega_Lambda rho_crit.

| footing | rho (kg/m^3) | l = c / sqrt(G rho) (m) | a0 = c^2 / (2 l) (m/s^2) |
|---|---|---|---|
| canonical, rho = rho_DE | 5.84245e-27 | 4.80088e26 | 9.3603e-11 |
| alt, rho = rho_crit | 8.53286e-27 | 3.97256e26 | 1.1312e-10 |

Lambda = 8 pi G rho_DE / c^2 = 1.09043e-52 m^-2, and 32 pi a0^2 / c^4 at the canonical a0 gives the same 1.09043e-52
(E2). On the canonical footing l / (c / H0) = sqrt(8 pi / (3 Omega_Lambda)) = 3.4979. These numbers are the law at
kappa = 1/2 on each footing. They come downstream of the fitted value, and the chain uses none of them.

## 8. What is and is not derived

Derived, by machine-checked algebra: the four forms of kappa = 1/2 are one statement (E1 to E3); the factor 1/2 is the
Newtonian rate that reaches c over a length (K2), and also Newtonian surface gravity at a Schwarzschild radius (K4); the
per-solid-angle field of a uniform medium is G rho L (C1); counting it over Omega0 gives the length c / sqrt(Omega0 G rho)
(C2); every standard isotropic length gives kappa from 0.2821 to 2.8944 and never 1/2 (R1 to R7); and premise A,
supplied as the single hypothesis VacuumSourcedPerSteradian, gives kappa = 1/2 (T1, T6). Not derived: premise A itself.
Its length needs the vacuum's source counted over exactly one steradian (P2), which the record shows is a choice of
unit, while the isotropic count, the full sky, gives sqrt(pi). Its factor needs a0 to be the Newtonian rate that reaches
c over that length (P1), which is a reading, not a law. This lane adds that the reading fails in special relativity (K3).
The adopted action puts a0 in by hand (A0). Given the definitions, the open premise is equivalent to kappa = 1/2 (T6e),
so the chain closes only if an independent physical rule for the vacuum energy (the target of KVR1 and the theory
session) implies VacuumSourcedPerSteradian. Until then kappa = 1/2 stays FITTED.

**Premise or theorem, checked.** No step the record treats as a premise turned out to be a theorem of standard physics.
P1 and P2 stay premises. C1 (the per-steradian density) and K2 (the kinematic factor) were already theorems on the
record, and they are proved here. One refinement goes the other way: the factor's kinematic reading, which ISO1 counts
as a standard-physics reason, holds only in Newtonian kinematics (K3).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
