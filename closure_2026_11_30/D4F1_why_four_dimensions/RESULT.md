# D4F1 RESULT: is D = 4 forced, and does that make kappa = 1/2 a derivation?

**Part 1 word: D = 4 FORCED (CONDITIONAL).** Seven data-free routes give D = 4 alone, each under a named assumption.
**Part 2 word: MENU AT D = 4.** With D = 4 granted, the a0 sector's own coupling (Newton's force constant) leaves six
values, {1, 1/2, 2 pi, 1/(2 pi), 4 pi/3, 8 pi/3}, and only one of them is 1/2. Nothing in F1-F7 chooses between them.

Criteria: CRITERIA.md, frozen and committed alone (40c41cb1e2) before any script; sha256 in CRITERIA_SHA256.txt.
Script d4f1.py (imports KPE1's kpe1.py unchanged); output d4f1.out / .json, exit 0. MUTATE run d4f1_MUTATE.out / .json
exits 1 as required. Lean D4F1.lean compiles (compile.txt, exit 0, two style warnings); D4F1_MUTATE.lean (two facts
flipped) fails with 2 errors (exit 1). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED.
Adopts nothing.

## Part 1: forcing arguments (D = 3..12, integer facts Lean-certified)

| id | argument | assumption | result |
|---|---|---|---|
| F1 | GW polarisations D(D-3)/2 > 0 | gravity propagates | D >= 4 |
| F2 | attractive Newtonian limit, Poisson factor (D-3)/(D-2) > 0 | GR has a Newtonian limit | D >= 4 |
| F3 | Lovelock: Gauss-Bonnet dynamical only for D >= 5 | the gravitational action is unique | D <= 4 |
| F4 | Ehrenfest: circular orbits under F ~ r^-(D-2) stable | stable Kepler orbits exist | D <= 4 |
| F5 | deep-MOND scale invariance with g^2 = a0 g_N held fixed | the deep law keeps its square-root form in every D | D = 4 |
| F5' | the scale-invariant deep law written for general D, g^(D-2) = a0^(D-3) g_N | scale invariance only | no selection |
| F6 | Huygens: sharp signals need D - 1 odd and >= 3 | no wave tails | D even, >= 4 |
| F7 | gauge coupling dimensionless, [g^2] = L^(D-4) | classical scale invariance of the gauge sector | D = 4 |

Routes that force D = 4: F1+F3, F1+F4, F2+F3, F2+F4, F5, F7, F6+F4.

- **The plainest route is F2 + F4.** Gravity has an attractive Newtonian limit, and Kepler orbits are stable. Both are
  facts about gravity alone, and they bracket D = 4 from both sides.
- **F5 is the framework's own route** (the data-free form of H043). F5' shows where its force comes from: the
  scale-invariant deep law written for general D selects nothing. The selection comes only from holding the
  square-root exponent fixed while D changes. So F5 is as strong as the claim that the square root is fundamental and
  not D-dependent.
- None of the routes is assumption-free. "D = 4 forced" in this file always means "forced under the named assumption".

## Part 2: what forcing D = 4 does for kappa

- **R0, KPE1's full grammar at D = 4:** 2562 premises, 511 distinct kappa values, 19 equal to 1/2 (0.74 %).
- **R2, the a0 sector's own coupling.** The deep law and the BTFR are built on g_N = G M / r^2, so the coupling the
  a0 sector uses is Newton's force constant (COUPLING SUPPORTED: TRUE). With it, the six conversions give:

  | conversion | kappa |
  |---|---|
  | V1, rate c sqrt(G rho) | 1 |
  | V2, horizon surface gravity c^2 / (2L) | **1/2** |
  | V4, thermal x 2 pi | 2 pi |
  | V5, thermal / 2 pi | 1/(2 pi) = 0.159 |
  | V6, Gauss ball | 4 pi / 3 |
  | V7, escape | 8 pi / 3 |

- **What changed compared with KPE1.** KPE1 had two walls in front of 1/2: premise A (G, not 8 pi G) and the dimension
  screen S3. Granting D = 4 (Part 1) and the a0 sector's own coupling (R2) clears both. **One premise is left:** a0 must
  be the surface gravity c^2 / (2L) of a horizon at L = c / sqrt(G rho), and not the rate itself, a thermal factor or
  a ball field.
- **Why that last premise is still a posit.** None of F1-F7 involves a horizon, so none selects V2. The record also
  shows that L = c / sqrt(G rho_DE) is not the horizon of any Schwarzschild-de Sitter spacetime (k05 S2; KAP32 PH2).
  The "horizon at L" reading has no spacetime behind it.
- 1/(2 pi) on this menu is a coefficient on the rho footing. It is not Milgrom's c H0 / (2 pi), which sits on the H
  footing. The two are not to be conflated (rules section 10).

## Checks

- Known answers KA1-KA7 pass: polarisations 0 / 2 / 5 at D = 3 / 4 / 5; Poisson coupling 0 at D = 3 and 4 pi at D = 4;
  Gauss-Bonnet dynamical at 5 and topological at 4; Kepler stable and inverse-cube unstable (sympy effective
  potential); F5 gives 1/r at D = 4; R2 holds 1/2 (V2) and 1 (V1); KPE1's own KA1-KA8 pass on import.
- Twins bite: TW1 (F ~ r^-(D-1)) moves F4 to D <= 3, and F2+F4 then allows no D. TW2 (g^3 = a0 g_N^2) leaves F5 with no
  integer D. TW3 (Part 2 at D = 5) moves all six R2 values and none is 1/2: 0.921, 0.921, 5.789, 0.147, 4.546, 9.093.
  The 5.789 here is 2 pi x 0.921, a coincidence with Z; nothing upstream uses Z.
- Before the MUTATE run, two code fixes were made; neither changed a graded number. KA2 was rewritten to compute the
  Poisson coupling from kpe1.py (the first version compared constants). The argument classifier now handles an empty
  set (the first MUTATE attempt crashed on TW2; its exit 1 was that crash, not a bite).

## Limits

- Part 1 grades arguments, not nature. Each route is only as strong as its assumption: uniqueness of the action,
  stable orbits, a fixed deep-law exponent, or gauge scale invariance.
- Part 2 inherits KPE1's grammar: single-step constructions only.
- No second prediction (S4) is attempted, because no determinate 1/2 exists.

## Register

Row K849 (family PS, class menu, half 0) is appended to kappa_attempts_register.csv in a separate commit.
