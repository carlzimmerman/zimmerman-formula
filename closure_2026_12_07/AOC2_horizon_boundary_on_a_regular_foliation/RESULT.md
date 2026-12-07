**AOC2: NONE. U1 NO EQUATION / U2 DECOY / U3 DECOY (rest NO EQUATION) / U4 NO EQUATION (in Form B).**

Criteria frozen first (FROZEN_CRITERIA.md, with owner decision 12-07e). D1 (post result) fixed a sign artefact in the U1(b)
grader only (aoc2.out otherwise unchanged by diff). Controls KB1-KB3 pass (static-observer accelerations of Schwarzschild
and de Sitter; h = 5.7888 at kappa 1/2; Nariai M_N = 1/(3 sqrt 3 G H), r_N = 1/(sqrt 3 H)).

| cand. | ingredient | output | kappa canonical / alt | word |
|---|---|---|---|---|
| U1 | horizon / GHY / Lambda-stationarity on a regular foliation | flat, closed and open slicings of de Sitter: the comoving clock has A = 0 exactly (sympy), so the law's sector and any boundary term built from A vanish, and no a0 enters; galaxies unchanged. Euclidean S^4 is compact, so a smooth clock has critical points (no regular foliation); the static-time foliation's A diverges on the horizon (22.3 / 707 / 22361 at 1e-3 / 1e-6 / 1e-9 from it) | - | **NO EQUATION** (U1b: DUPLICATE of AOC1 T5) |
| U2 | Rindler vs de Sitter horizon, like for like | temperature, Euclidean period, horizon distance, Wien peak: h = 1; proper distance to horizon: h = pi/2 | 2.894 / 2.396; 1.843 / 1.525 | **DECOY** |
| U3 | Nariai | Newtonian acceleration at its own horizon: h = sqrt 3; static acceleration and surface gravity at the Nariai point: 0 | 1.671 / 1.383 | **DECOY**; the zeros NO EQUATION |
| U4 | Verlinde a0 = c H0 / 6 | no Form B field equation gives it | information: 0.583 / 0.482 (in band) | **NO EQUATION** (in Form B) |

MIXED relations (no word; information). Solved correctly, each gives a0 LARGER than c H, not smaller:
- reduced Unruh wavelength 2 pi c^2/a = c/H gives a0 = 2 pi c H, h = 1/(2 pi) = 0.159, kappa_can 18.2;
- Wien peak of T_U = c/H: h = 0.126 (23.0);
- Wien peak of T_U = (pi/2) c/H: h = 0.198 (14.7);
- mean-photon wavelength of T_U = 2c/H: h = 0.137 (21.2).

The pasted texts' in-band values for these (h = 2 pi, 7.951, 5.062, 7.308) invert the solution (they put a0 = c H/(2 pi)
where the relation gives a0 = 2 pi c H). The pasted 3 sqrt 3 is G M_N H^2, the Nariai mass's Newtonian pull at r = 1/H.
There f = -0.385 < 0, so no static observer exists at that radius.

Mutation (2 pi removed from the Rindler side only): the temperature and period pairings move to h = 2 pi, kappa 0.461 /
0.381, IN BAND, and the lane word changes. So an in-band 2 pi is exactly a one-sided 2 pi.

Lean: AOC2.lean exit 0 (kappa_can^2 > 0.607^2 for h = 1, sqrt 3, pi/2); AOC2_MUTATE.lean exit 1.

Reading: on any foliation where the clock is regular, the law's sector is silent on de Sitter, so a boundary term built
from it can carry no a0. Comparing like with like at the horizon gives a0 = c H_Lambda (or a0 = c H_Lambda / sqrt 3), never
c H_Lambda / 5.79. kappa = 1/2 stays FITTED. Not covered: genuinely non-local actions, horizon screens with their own
dynamics. Adopts nothing.
