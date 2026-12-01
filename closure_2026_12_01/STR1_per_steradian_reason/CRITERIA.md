# STR1 frozen criteria: is there a reason to count the vacuum's gravitational source per steradian?

Frozen 2026-12-01, committed alone before any script or number of this lane exists. Never edited; any change is a new
dated section in AMENDMENTS.md, marked "before any graded number" or POST HOC. Under
`campaign_fresh_gravity/CFG894_kappa_campaign_ledger/KAPPA_CAMPAIGN_RULES.md`. kappa = 1/2 and 5.41 FITTED. Cold dark
energy is a gravitating field component, never a particle. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

## 0. Why

ISO1 (K856) pinned premise A to one ingredient: the length l = c / sqrt(G rho) without Gauss's 4 pi. The factor 1/2
has an isotropic kinematic reading. The only route ISO1 found to lambda = 1 is counting Poisson's source per unit solid
angle. The owner (2026-12-01): "look for a reason to count the source per steradian then".

Record checked first: K275 ("G per solid angle" local source, CLOSURE: a constant vacuum datum remains), K105 / K108
(Sciama / Mach integrals, rational x pi or a tuned cutoff), PEV1 Q0 (K854: unit relabelling shifts every pi-degree),
ISO1 (K856), CUB1 (K855). STR1 is new in asking which physical solid angle a principle selects.

## 1. Setup

Counting the source "per solid angle Omega" means the a0 sector's rate is s^2 = lambda G rho with lambda = Omega (in
steradians), or with the axial projection of a cap of half-angle alpha, lambda = pi sin^2(alpha). Gauss's law is the
full-sky case, Omega = 4 pi. Premise A needs lambda = 1. With ISO1's admissible factors f in {1/2, 1, 2 pi, 1 / (2 pi)},
kappa = f sqrt(lambda).

Selectors of a physical solid angle (rows):
- O1 full sky: 4 pi.
- O2 hemisphere (one-sided count): 2 pi.
- O3 cap of half-angle one radian: 2 pi (1 - cos 1).
- O4 cap whose area at distance L equals a disk pi L^2: Omega = pi.
- O5 cap whose area at distance L equals a square L^2: Omega = 1 sr.
- O6 equal partitions of the sky by Platonic face sets, N = 4, 6, 8, 12, 20: 4 pi / N.
- O7 "per steradian" read as the unit itself: Omega = 1 sr by definition.
- O8 the same count per square degree: Omega = (pi / 180)^2 sr. This is a unit-dependence control.
Each cap row (O2-O5) is scored both by magnitude (lambda = Omega) and by axial projection (lambda = pi sin^2 alpha).

## 2. Admissibility tests (declared now)

- U1 isotropy: a universal a0 set by the vacuum has no preferred direction. A selector that needs a beam direction or a
  set of axes fails. That covers O2-O6. O1 passes. O7 and O8 have no direction but go to U2.
- U2 unit independence: the selected lambda must not change when solid angle is measured in another unit (square
  degrees, or spats, where 1 spat = 4 pi sr). O1 gives 4 pi sr = 1 spat, one whole sky, in any unit. O7 and O8 fail,
  because their value is the unit.
- U3 not a posit: a square area L^2 (O5) is the 2D form of CUB1's cube, which is premise A again. O5 fails U3 as well as
  U1.
- Discrete check: no equal partition of the sky into N cells gives 1 sr per cell, because that needs N = 4 pi, which is
  not an integer. Lean certifies this with irrational_pi.

## 3. Words (frozen)

- **STERADIAN REASON FOUND**: a row passes U1-U3 with lambda = 1 and, with an admissible f, gives kappa = 1/2.
- **STERADIAN MENU**: rows pass, but none has lambda = 1.
- **NO STERADIAN REASON**: no row with lambda = 1 passes. Reported: the passing rows' kappa values, every lambda = 1 row
  and the test it fails, and the window status on both footings (canonical 0.417 +- 0.095, alt 0.345 +- 0.078, CFG493;
  never pooled).
STERADIAN MENU and NO STERADIAN REASON can both hold. The word reported is the first one that applies in the order
FOUND > NO STERADIAN REASON (if no lambda = 1 row passes) > MENU.

## 4. Known answers (all must pass, else NOT EVALUABLE)

- KA1 cap solid angle 2 pi (1 - cos alpha): alpha = pi/2 gives 2 pi, alpha = pi gives 4 pi.
- KA2 the axial projection of a hemisphere is pi, and of a full sky is 0 (the vector sum cancels).
- KA3 a cap of one radian gives 2.888 sr.
- KA4 1 sr = (180 / pi)^2 = 3282.8 square degrees.
- KA5 the full sky with f = 1 / (2 pi) gives kappa = 1 / sqrt(pi) = 0.5642, ELM1's c1.V5.

## 5. Twins (MUTATE=1; exit 1 when all bite, chain6 convention)

- TW1 drop U1 and U3: O5 passes and the word must become STERADIAN REASON FOUND.
- TW2 drop U2: O7 passes and the word must change.
- TW3 replace 4 pi by 6 in the discrete check (a sky of 6 sr): N = 6 must give 1 sr per cell.

## 6. Lean

STR1.lean (Mathlib): 4 pi is not a natural number (no equal partition gives 1 sr); the hemisphere cap formula
2 pi (1 - cos (pi / 2)) = 2 pi; and kappa^2 = 4 pi / (4 pi^2) = 1 / pi for O1 with f = 1 / (2 pi). STR1_MUTATE.lean flips
two and must fail.

## 7. Register

Row K857 (family PS), appended in a separate commit after the result.
