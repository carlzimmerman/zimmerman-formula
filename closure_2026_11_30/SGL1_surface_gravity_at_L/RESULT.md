# SGL1 RESULT: is there a physical reason a0 is the surface gravity c^2 / (2L) at L = c / sqrt(G rho)?

**Part A word: NO RHO-SOURCED HORIZON GIVES 1/2.** No horizon of any spacetime that rho sources in GR at D = 4 has
kappa = 1/2 at fixed parameters, and none sits at radius L.
**PREMISE EQUIVALENCE: TRUE.** A horizon at radius L needs a source density 3 rho / (8 pi), i.e. G in place of 8 pi G / 3.
That is KPE1's premise A again, so D4F1's "one premise left" is not a new premise. It is premise A in spacetime form.
**Part B word: MENU {1/2, 1, 2}.** The non-horizon readings of c^2 / (2L) do not agree.

Criteria: CRITERIA.md, frozen and committed alone (7bbf51043e) before any script; sha256 in CRITERIA_SHA256.txt.
Amendment A1 (2cb82d0e93, before any graded number) adds the wide closed form beside the frozen one. Script sgl1.py;
output sgl1.out / .json, exit 0. MUTATE run sgl1_MUTATE.out / .json exits 1 as required. Lean SGL1.lean compiles
(compile.txt, exit 0); SGL1_MUTATE.lean (two facts flipped) fails with 2 errors (exit 1). kappa = 1/2 and 5.41 FITTED.
Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## Part A: every horizon rho makes (G = c = rho = 1, L = 1, kappa in units of c sqrt(G rho))

| id | horizon | kappa | radius | parameters |
|---|---|---|---|---|
| A1 | de Sitter, Lambda = 8 pi G rho / c^2 | sqrt(8 pi/3) = 2.894 | 0.345 L | fixed |
| A2 | FRW apparent horizon, Hayward-Kodama, w = -1, -2/3, -1/3, 0, 1/3, 2/3, 1 | sqrt(8 pi/3) x {1, 3/4, 1/2, 1/4, 0, 1/4, 1/2} | 0.345 L for every w | fixed |
| A3 | uniform ball of density rho at its Schwarzschild radius | sqrt(8 pi/3)/2 = 1.447 | 0.345 L | fixed |
| A4 | Schwarzschild-de Sitter, mass M free | 1/2 only at M = 0.98695 M_N (hole) or 0.98298 M_N (cosmological), f-normalisation | at most 0.345 L | TUNED |
| A4 | the same, Bousso-Hawking normalisation | never 1/2 (minimum 5.075 hole, 2.903 cosmological) | at most 0.345 L | - |
| A5 | Nariai | 0 (f-norm), sqrt(8 pi) = 5.013 (Bousso-Hawking) | 0.200 L | fixed |
| A6 | Einstein static universe | no horizon | - | - |
| A7 | Rindler horizon at distance L | 1 at the observer's normalisation | L | normalisation free |
| A8 | the posit: Schwarzschild hole with r_s = L (not sourced by rho) | 1/2 | L | mass L/2 |

- **None of rho's horizons reaches L.** The largest is the de Sitter / apparent horizon at sqrt(3 / (8 pi)) L = 0.345 L
  (Lean: 3 / (8 pi) < 1). L lies outside the cosmological horizon of the space that rho itself makes.
- **None gives 1/2 at fixed parameters.** Every fixed value has kappa^2 equal to a rational multiple of pi (CLOSED FORM
  WIDE: TRUE). kappa = 1/2 would then make pi rational, which Lean rules out from irrational_pi. The frozen narrow form
  (q sqrt(8 pi / 3)) is FALSE only because of the Nariai value sqrt(8 pi), as amendment A1 said beforehand.
- **SdS reaches 1/2 only by tuning M,** and only in the f-normalisation. That matches the record (README H2; KA5
  reproduces 0.98695 M_N). The cosmological-horizon hit at 0.98298 M_N is new here and just as tuned. In the
  Bousso-Hawking normalisation no SdS horizon gets below 2.9.
- **The posit is not an object of rho's universe.** A hole with r_s = L has mass L/2 = 7.52 M_Nariai of rho's
  de Sitter space (Lean), so it has no horizon there (agrees with p06 B). It is also 3/(8 pi) of the rho-ball mass
  inside L, so rho does not source it.
- **Rindler is no exception.** A Rindler horizon at L has surface gravity c^2 / L at the observer's normalisation, and
  that normalisation is free. It can be rescaled to anything, 1/2 included, so it fixes nothing.

## Premise equivalence

In GR the radius of a horizon made by a uniform density rho_h is fixed by 8 pi G rho_h / 3. Both the ball (r_s = R) and
de Sitter (c / H) put the horizon at L exactly when rho_h = 3 rho / (8 pi) (Lean: premise_equiv). At that density the
ball gives kappa = 1/2 and de Sitter gives 1. So "a0 is the surface gravity of a horizon at L" is the same statement
as "the source enters through G instead of 8 pi G / 3". That is premise A (KPE1).

This corrects D4F1's framing, without editing D4F1's files. D4F1's R2 (Newton's force constant) clears premise A for
the rate. But putting a real horizon at L brings the Einstein coupling 8 pi G / 3 back in. The campaign stands where
KC1 (11-03) left it: one missing premise, premise A.

## Part B: non-horizon readings of c^2 / (2L)

| reading | kappa |
|---|---|
| B1 Newtonian: from rest to c over distance L (v^2 = 2 a L) | 1/2 |
| B2 Michell dark star: escape speed c at radius L | 1/2 |
| B3 L = a t^2 / 2 with t = L / c | 2 |
| B4 a = c / t with t = L / c | 1 |

Two Newtonian readings give 1/2 and two do not, so the word is MENU. B5: relativistically, proper acceleration
c^2 / (2L) held over L reaches only sqrt(5)/3 c = 0.745 c. B1's "reach c" picture is Newtonian only. B2 is the
Schwarzschild posit (A8) in Newtonian dress.

## Checks

- Known answers KA1-KA6 pass:
  - Schwarzschild c^2 / (2 r_s) and de Sitter c H from the metric functions;
  - Hayward c H at w = -1 and 0 at w = 1/3;
  - the Nariai double root;
  - the record's 0.98695 M_N (README H2), 2.894 (K327) and 1.447 (K392).
- Twins bite:
  - TW1 (Lambda = 4 pi G rho) moves A1 to 2.047.
  - TW2 (Schwarzschild c^2 / r_s) moves A3 to 2.894 and the posit to 1.
  - TW3 (target sqrt(8 pi / 3) / 4) finds untuned hits at A2 w = 0 and w = 2/3, so the engine does find a hit when one
    exists. The criteria expected w = 0; w = 2/3 gives the same |factor| 1/4.

## Limits

- GR at D = 4, with rho as the only source (plus a free point mass in A4). Horizons that depend on the expansion history
  (event and particle horizons) need Omega_m, which is data, and are out of scope.
- Part A grades surface gravities. A mechanism that sets a0 equal to one still has to be supplied. None is found.

## Register

Row K850 (family PS, class menu with Part B's options, half 1 under rules section 4) is appended to
kappa_attempts_register.csv in a separate commit.
