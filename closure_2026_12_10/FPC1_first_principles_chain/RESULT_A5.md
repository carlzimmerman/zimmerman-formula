# FPC1 addendum A5 — P7 -> P1: the AQUAL equation with mu = x/(1+x) from action (A)'s static sector (RESULT)

Lane FPC1, addendum A5, 2026-12-10 (criteria `FROZEN_CRITERIA_A5.md`, committed alone first, 3b3beae3d2). Carl's
decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* are untouched
and stay FITTED. The link uses no footing; nothing is pooled. The cold component is cold dark energy.

**Cited, not formalised:** the reduction of the covariant action (A) (QX17 RESULT.md section 0; carrier v3s) to the
static weak-field density L_static (JOINTS J3, sympy residual 0). Checked by reading: (A) carries
+[2 mu_K^2 (Q-1)^2]/(4K) = +mu_K^2 (Q-1)^2/(2K), and with Q = 1/N, N = 1 + Phi, (Q-1)^2 = Phi^2 + O(Phi^3), so the
static mass term is +mu_K^2 Phi^2/(2K) as J3 states; the Lambda / J(Y) part gives -(a0^2/K) Fj(X) - Lambda/(2K).
The Lean starts at L_static (with the background offset C of HLT1 / FBR1; C = 0 is J3's).

## Per target

| target | word | Lean |
|---|---|---|
| L1 Fj = F/2; derivative of the gradient part | **PROVED** | `Fj_eq_half_F`, `Fj_hasDeriv` (from FPC1 `F_hasDeriv_muB`), `Lgrad_hasDeriv` (every real p, via ELV1 `Lrad_hasDeriv`: -(a0^2/K) Fj(p^2/a0^2) = -ELV1.Lrad at G = K/(4 pi)), branches `_pos`, `_neg` |
| L2 EL derived, planar and spherical | **PROVED** (function level) | `Ldens_dphi`, `Ldens_dp` (HasDerivAt); `ELplanar`, `ELsph` built from Mathlib `deriv` of L_static; `ELplanar_eq/_iff`, `ELsph_eq/_iff`: EL = 0 iff d/dx[muB(abs Phi'/a0) Phi'] + mu_K^2 (Phi + C) = K rho (both branches at once), spherical with r^2; `aqual_flux_deriv_pos`: explicit form on Phi' > 0 |
| L3 the law and the cap at mu_K = 0 | **PROVED** | `L3_law` (core `law_of_aqual`, through DRV1 `spherical_law_rule4` and FPC1 `T1_cap_iff_law`) |
| L4 the obstruction + SI instances | **PROVED** | `L4_half_gap`, `L4_term`; `L4_P9_ratio`, `L4_BBN_ratio`, `L4_KiDS_ratio`, `L4_P9`, `L4_BBN` (norm_num, pi by Mathlib `pi_lt_d2` / `pi_gt_d2`) |
| L5 the link with its condition named | **PROVED** | `ActionStatic`, `ColdTermAbsent`, `SphData`; `L5_link`, `L5_aqual_iff_cold`, `L5_cold_forces_zero`, `L5_cold_iff_muK_zero`, `L5_P16_not_enough` (+ `jointInst`, nonvacuous), `L5_consistent`, `L5_converse` |

L3's hypotheses, exactly: the functional L_static with mu_K = 0 (any C, Lambda); spherical symmetry (the radial EL
with the r^2 measure, `ELsph` = 0 at every r > 0); regularity: Phi' > 0 and Phi' differentiable at every r > 0; the
enclosed mass M' = 4 pi r^2 rho on r > 0 and g_N = (K/(4 pi)) M/r^2; DRV1's centre condition
r^2 (muB(g/a0) g - g_N) -> 0 as r -> 0+. Conclusion at every r > 0: g_N = muB(g/a0) g = g^2/(a0 + g), and
0 < g - g_N, 1/(g - g_N) = 1/g + 1/a0 (`CapPrinciple`'s identity).

## Counts

`FPC1_A5.lean` (standalone, imports `FPC1` from a scratch olean, `ELV1.Radial`, two targeted Mathlib modules):
34 theorems + 2 definitions with proof content (`unitData`, `jointInst`); `#print axioms` on all 36 lists propext,
Classical.choice, Quot.sound only; 0 sorryAx (`fpc1_a5_axioms.out`). No `sorry`, `axiom`, `native_decide`. Compiles
with exit 0, no errors, no warnings.

## MUTATE (`fpc1_a5_mutate.out`): all three FAIL, exit 1

- A5-M1 (Yukawa sign - mu_K^2 (Phi + C) in the EL): linarith fails in both directions.
- A5-M2 (law with the cold term kept, mu_K > 0): linarith fails; `L5_P16_not_enough` is a counter-instance.
- A5-M3 (mu = x/(1+x)^2 as the action's mu): residual goal -a0 - p = -a0 (off by the factor 1 + x).

## SI numbers (`fpc1_a5_si.py` -> `fpc1_a5_si.out`; G CODATA 2018, IAU pc and Msun)

rho_b = 0.1 Msun/pc^3 = 6.768e-21 kg/m^3; 4 pi G rho_b/c^2 = 6.316e-47 m^-2; (v/c)^2 = 5.385e-7 at 220 km/s. Lower
bound mu_K^2 (v/c)^2/2 (one e-fold of radius on a flat curve, any C) over the operator:

| mu_K (per Mpc) | 1/mu_K | ratio | Lean |
|---|---|---|---|
| 1e9 (FBR1's adopted point P9) | 206 AU | 4.478e12 | > 4e12 (`L4_P9_ratio`) |
| 8.89e6 (RPS1's BBN floor) | 2.32e4 AU | 3.539e8 | > 3e8 (`L4_BBN_ratio`) |
| 0.063 (RPS1's KiDS-host ceiling, control) | 3.3e12 AU | 1.777e-8 | < 2e-8 (`L4_KiDS_ratio`) |

## P16 read

`DRV1.P16Joint`'s fields (v*(0), H0, H(z), R_3, the layout shape S) say nothing about the action's static equation;
its `lensing_inside` states the law's outcome inside R_3 by construction. `L5_P16_not_enough`: for every joint there
is action data with mu_K = 1 > 0 solving the action's EL where the cold term is present and the law fails at every
r > 0. So ColdTermAbsent is not in P16Joint's fields. It is rule 6's content written at the level of the static
equation (FORM6: for a system slower than v*, the cold component is the law's own halo, unscaled, inside R_3), so it is
a reading of P16, not a new physical assumption beyond rule 6; `L5_aqual_iff_cold` shows it is exactly what rule 6
needs (necessary and sufficient, given the EL). But `L5_cold_iff_muK_zero` shows its content inside (A): with Phi' > 0
it holds iff mu_K = 0. No constant C does it (two radii suffice). Rule 6, read at the static equation, switches (A)'s
constant mu_K off inside R_3; (A) itself has one constant mu_K and cannot do that (DRV1.Rules: the joint is not
constructible in the action family).

## Converse

`L5_converse`: for F_q in the AQUAL class, CapPrinciple mu_q a0 iff F_q = 2 Fj (action (A)'s F) on [0, inf). Action
(A)'s F and "cap principle within the AQUAL class" are equivalent premises.

## What the link now says

Action (A)'s static density, with its clock's cold term absent, has the AQUAL equation with mu = x/(1+x) as its exact
Euler-Lagrange equation, and in spherical symmetry its first integral is the law, so the cap identity is a theorem of
(A)'s static sector there and CHAIN.md's links 1-3 can start from (A)'s F instead of the cap postulate (they are
equivalent premises). The condition cannot be dropped: given the EL, AQUAL holds on a region iff mu_K^2 (Phi + C) = 0
there, which for a field with g > 0 means mu_K = 0 there. At the record's adopted stiffness the term exceeds the law's
source by 4.5e12 (P9) or 3.5e8 (BBN floor) over one e-fold of a 220 km/s curve; at the KiDS-host ceiling it would be
1.8e-8, but RPS1 has the space EMPTY without rule 6. So P7 -> P1 is closed GIVEN rule 6 read as "mu_K = 0 where the law
is applied", and not without it. The reduction (A) -> L_static stays cited, the EL is at function level (not the
stationarity of an integral with the mass term), and kappa = 1/2, 5.41 and L* stay FITTED.

## Commands

`LEAN_NUM_THREADS=2 lake env lean --root=<lane> -o <scratch>/FPC1.olean -i <scratch>/FPC1.ilean <lane>/FPC1.lean`
`LEAN_NUM_THREADS=2 LEAN_PATH=<scratch>:$(lake env printenv LEAN_PATH) lake env lean <lane>/FPC1_A5.lean`
(then `-o <scratch>/FPC1_A5.olean` for the twins) and `... lake env lean <lane>/mutate/FPC1_A5_MUTATE_M<i>.lean`.
`lakefile.toml`, ELV1, DRV1 not touched.
