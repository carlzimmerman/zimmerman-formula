# RBS1 blind second program

Written from FROZEN_CRITERIA.md and the catalogue alone. Nothing else in the lane folder was opened. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

**Word, canonical: GAP CONFIRMED BY SPEEDS, FRAGILE. Word, alt: GAP CONFIRMED BY SPEEDS, FRAGILE.**
The lower end of X clears the line of 2.0 by about 0.02 (2.015 to 2.065 over five random seeds and both footings). With the 1000 km/s window it is 1.94 and the word becomes NOT SETTLED. What is firm: red companions are faster, X = 1 is excluded in every row run.

## Method
Lone hosts: 11,251 red, 3,588 blue; 4,805 and 1,153 of them have at least one companion (8,105 and 1,579 pairs). Fit: Gaussian of width s in dv / V_h plus a flat floor, one share per ring, each host's pairs share its weight. The weights of the red cells, the slope gamma, s, N and X are redone in each of 1000 host draws. N comes from the isotropic Jeans equation in the law's field, seen along the line of sight.

## Known answers (run before any real speed)
- Jeans code: flat speed gives V / sqrt(gamma) to 0.003 per cent.
- s = 0.75 put in, 200 mocks per footing: red 0.749 / 0.747, blue 0.751 / 0.751 back (canonical / alt); errors cover 66 to 74 per cent.
- Hosts moved by +6000 km/s: Gaussian share 0.01 +- 0.01 (red), 0.06 +- 0.03 (blue, 2.2 to 2.3 errors; passes, but not clean).
- Mocks with X = 1 read NO SUCH GAP in 99 / 98 per cent; with X = 3.3, GAP CONFIRMED in 92 / 97 (100 mocks each, 100 draws each). With the floor shares of the real fit, run after unsealing: 100 / 100 and 100 / 98.

## Numbers (brackets: 2.5 to 97.5 per cent)
| | canonical | alt |
|---|---|---|
| s red | 0.906 [0.884, 0.931] | 0.864 [0.843, 0.888] |
| s blue | 0.686 [0.652, 0.723] | 0.655 [0.622, 0.690] |
| gamma red / blue | 2.11 +- 0.03 / 2.25 +- 0.05 | the same |
| N red | 2.73 [2.47, 3.05] | 2.30 [2.07, 2.57] |
| N blue | 1.06 [0.85, 1.32] | 0.88 [0.71, 1.10] |
| **X** median, 16-84 | 2.59, 2.28 to 2.95 | 2.60, 2.28 to 2.96 |
| **X** 2.5-97.5 | **2.02 to 3.35** | **2.03 to 3.37** |
| pair weighted: X | 3.03 [2.38, 3.86] CONFIRMED | 3.05 [2.38, 3.89] CONFIRMED |
| window 1000: X | 2.51 [1.94, 3.22] NOT SETTLED | 2.52 [1.94, 3.25] NOT SETTLED |
| window 3000: X | 2.63 [2.04, 3.37] CONFIRMED | 2.64 [2.05, 3.39] CONFIRMED |

s ring by ring (30-75, 75-130, 130-200, 200-300 kpc):
| | canonical | alt | error |
|---|---|---|---|
| red | 0.996, 0.946, 0.881, 0.828 | 0.950, 0.902, 0.840, 0.790 | 0.02 to 0.03 |
| red, law at the fitted N | 0.932, 0.909, 0.900, 0.895 | 0.885, 0.866, 0.859, 0.856 | |
| blue | 0.775, 0.693, 0.627, 0.673 | 0.739, 0.661, 0.598, 0.642 | 0.03 to 0.06 |
| blue, law at the fitted N | 0.699, 0.687, 0.683, 0.681 | 0.665, 0.655, 0.652, 0.650 | |

Red speeds fall outward faster than the law with one N allows. They are higher than blue in every ring.

Colour labels shuffled in the mass and redshift cells (200 draws): X = 1.03 [0.82, 1.26]; none reaches the real X.

Extra rows, chosen after the main result was seen (canonical; alt gives the same words): z below 0.1 X 3.01 [2.19, 4.26]; z above 0.1 2.51 [1.81, 3.55] NOT SETTLED; only hosts with at most 4 pairs 2.51 [1.96, 3.24] NOT SETTLED; no unmeasured bright target within 1 Mpc 2.84 [2.14, 3.69]; red star masses +0.15 dex 1.83 [1.43, 2.37] NOT SETTLED; blue -0.2 dex 1.63 [1.28, 2.11] NOT SETTLED; GAP1's scale 2.33 [1.82, 3.02] NOT SETTLED. The mass rows keep the same hosts; they are not a new selection.

## Unclear in the criteria, and what was chosen
1. Distances: proper kpc at the host. "Nearer" host: smaller projected distance, among hosts whose window holds the galaxy.
2. "Unmeasured target that bright": apparent magnitude less than the host's plus 1.
3. Red weights: from hosts with at least one pair, since only they enter the fit. From all lone hosts: X 2.64 [2.07, 3.42].
4. gamma is the slope in space; ring counts are host weighted. The average of s_law is of its square, weighted by pair weight times the ring's share.
5. "Agree within 2 sigma": they differ by 2.5, so each colour keeps its own. With one common gamma X is larger: 2.93 [2.34, 3.67].
6. "2-sigma end": taken as the 2.5 and 97.5 per cent points. The margin is so thin that this matters.
7. The counts quoted in the criteria (about 6,900 red and 1,150 blue pairs within 2500 km/s) are not reproduced: here 8,353 and 1,668. Demanding no unmeasured bright target out to 1 Mpc, not 300 kpc, gives 5,903 and 1,151 within 2000. The two programs should compare host lists first.
8. The line of 2.0 is 2.3 / 1.15, two one-sided limits with no error of their own; the word hangs on it.

Not run here: level word, floor shape from 500 to 1000 kpc, ring cuts, other isolation, g - r colour, hosts of 10.6 to 10.9, beta rows, crowding halves.

## What could fake or hide a difference
- **Star masses.** The strongest lever: X goes nearly as one over the mass ratio. An error of 0.11 dex between the colours moves X from 2.6 to 2.0.
- **Mixture of hosts.** One Gaussian averages the square of the speed. A minority of red hosts in heavy groups would raise s for all. Dropping hosts with more than 4 pairs lowers X a little.
- **Loneliness is incomplete.** Unmeasured bright neighbours between 300 kpc and 1 Mpc are allowed. A stricter cut does not remove the gap.
- **Neighbours that are not bound.** Real infalling galaxies within about 1000 km/s are not a flat floor and enter the Gaussian. Red hosts may live in denser places. The narrow window lowers X slightly. Not tested by surroundings here.
- **Orbits and slope.** Companions of red hosts are redder (42 per cent quiescent against 22), so may have older, different orbits. A difference in beta was not run. The missed close fibre pairs flatten gamma in the inner ring for both colours.
- **Not a worry:** mass, redshift, magnitude gap and mass ratio of the companions match after weighting (0.004 dex, 0.0002, 0.05 mag, 0.101 against 0.098).
