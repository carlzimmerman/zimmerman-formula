# SHO19 candidates, rounds 2 and 3

Round 2 was written after round 1 was run and before any script number of round 2. Conventions as in CANDIDATES.md. Each entry changes one premise.

**Round 1 results used here.** C1, C2: no expanding empty state. C3: 5.01. C4, C5: no solution. C6: 2e-3 and mass-dependent.
**Worked by hand before writing (disclosed).** With relative strength w (expansion scalar = 3 w H^2) and u^2 = 3 w (cH/a0)^2, the time-time equation of an
empty universe is u^2/w -+ 2 Int_0^u s p'(s) ds = 0 (minus: even continuation, plus: odd). So the odd case never has a solution when the pull
does not fall, and the even case needs w > 1. kappa = sqrt(8 pi/3) sqrt(3 w)/u. For M3b I estimated s near 2, kappa near 2.4.

## Round 2

| id | from | premise that killed it | changed to | formula |
|---|---|---|---|---|
| M1 | C2 even | relative strength of expansion and acceleration is 1 | the expansion scalar is the one general relativity itself uses, K^2 - K_ij K^ij = 6H^2, so w = 2 | root of u^2/2 = 2 Int s p' ds |
| M2 | C2 even | same | the clock's plain divergence, (div u)^2 = 9H^2, so w = 3 | root of u^2/3 = 2 Int s p' ds |
| M3a | C4 | the law below the self-dual point is x/(1+x) | the RAR kernel y = x[1 - e^(-sqrt y)] | s^2 + F(s) = 2 s y(s), kappa^2 = 8 pi/s^2 |
| M3b | C4 | same | x/sqrt(1+x^2) | same |
| M4 | C3 | perfect square, b = 1 | b is whatever keeps mu <= 1 everywhere (no push) | largest b with mu <= 1; kappa^2 >= 8 pi/b |
| M5 | C6 | the galaxy's mass | the largest body the horizon allows: the balance radius equals c/H | v = c |
| D1 | new region D | the lapse carries the law | gravity with only two degrees of freedom: the action is linear in the lapse and has no lapse gradient, L = N sqrt(h) f(R3, K), constant inside f | static law from f; expected: outside a body R3 is a constant, so no sqrt(gN a0) and no a0 |

C5 gets no successor: its premise "x >= y" is the observed boost itself.

Nearest rows. M1, M2: K608, K728, K749 (free coefficients there, fixed here). M3: K151, SHO1 step 10, K040. M4: K249, K255. M5: K139, K392, K645
(also c H readings). D1: K272 (cuscuton), K609 (Horava), K485 (lapse); none has a law linear in the lapse.

## Round 3

Written after round 2 was run and before any number of round 3. Round 2 results used here: M1 10.7, M2 7.1 (far too large); M3a kappa = 0.756 canonical,
0.626 alt (V = 43.99, s = 6.63), just above the window on the canonical footing and inside it on alt; M3b 3.22; M4 only a bound, kappa >= 1.99;
M5 2.89; D1 no law.

M3a is the only entry near the window. What stands against it: its pull falls above gN = 2.54 a0 (SHO9, SHO10: unhealthy for a clock or a single
carrier), and its kernel is an input: three kernels gave "none", 0.756 and 3.22.

| id | from | premise that killed it | changed to | formula |
|---|---|---|---|---|
| M6 | M1, M2 | w is fixed by a named scalar | w free (a coupling) | which w reaches the window; expected exponentially large, from ln u = 1 + 4 pi/kappa^2 at large u |
| M7 | M3a | one carrier gives the pull | two carriers, attraction minus repulsion, each rising: P_s = Int max(p',0), P_v = Int max(-p',0); the symmetry acts on the total | same kappa as M3a; test: levels, equal fall (SHO12) |
| M8 | M3a | the kernel is given from outside | family nu = 1 + a/(e^(a sqrt y) - 1) (addendum A2), and the symmetry must hold more smoothly: S(t) = W/x, t = ln(x/s), has S' = 0 AND S''' = 0 at the self-dual point. Two equations for a and s | kappa^2 = 8 pi/s^2, a fixed |
| M9 | M3a | W has no corner at the self-dual point | a corner is allowed | b free, RAR kernel below s |
| M10 | C6 | a0 is the same everywhere | a0 and rho_Lambda both vary, flat in the logarithm | no scale in the ratio: kappa free |

Nearest rows. M6: K608, K749, SHO11 M6. M7: SHO10 M5f, SHO11, K753. M8: SHO7 (same family, fitted), K151, SHO3 C2. M9: SHO1 (end X free), K247.
M10: K206, K267. Differs in all M3a descendants: the inversion symmetry of the energy function with its constant.

If M8 has no solution or misses, the line ends there: the next premise to change would be the family itself, which is a menu.
