# LOV1, second program (blind): do discs that turn faster have faster companions?

2026-12-25. Written from `FROZEN_CRITERIA.md` and the raw lists only. No other file of the lane was opened. Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled.

## Answer
**CANNOT TELL on both footings, FRAGILE** (one counted row of 20 changes the word).

| | canonical | alt |
|---|---|---|
| lone discs / hosts / companions | 9,667 / 2,682 / 4,143 | 9,669 / 2,683 / 4,144 |
| **b, read** | **+0.48 +- 0.30** | **+0.43 +- 0.29** |
| errors: shuffles / hosts / cubes | 0.25 / 0.29 / 0.30 | 0.24 / 0.29 / 0.29 |
| forecast, halos | +0.53 +- 0.19, missed by -0.2 | +0.53 +- 0.19, missed by -0.3 |
| forecast, law | +0.17 +- 0.11, missed by +1.0 | +0.16 +- 0.11, missed by +0.9 |
| word | CANNOT TELL | CANNOT TELL |

The value sits near the halo forecast, but it is only 1.6 (alt 1.5) errors from zero and one error from the law. This is no evidence for either side. In this program the two forecasts are 0.36 apart and the error of b is 0.30, so it had little power: about 1 error, not the 2.9 the criteria page hoped for.

## What was done
- **Leftover:** made here from the raw tables. Log of half the line width over sin(tilt), redshift taken off, less the law's speed at the hydrogen edge for that ordinary mass, less a smooth run (set by set) with mass, gas share, tilt and distance. Its error is the 68 per cent range of the 200 most similar discs in tilt, signal and mass. Beyond 3 errors: left out.
- **Hosts and companions:** own selection by the page's rules. **Width s0:** isotropic Jeans for a point mass under the law, companions falling as r^-2.2 out to 1,000 kpc.
- **Likelihood:** own Newton fit of all numbers together (levels, gas slope, b, 27 floor cells), tested against a plain optimiser: the same b to four decimals.
- **Forecasts:** TNG100, TNG300, EAGLE, Simba, three viewing axes each, 5 to 24 draws. Halos: box as it is. Law: disc speed set to the law's; companions within 600 kpc scaled by law over halo speed at 150 kpc. They were on disk before the reading.

| box (canonical) | halos | law | gap |
|---|---|---|---|
| TNG100 | 0.42 | 0.12 | 0.31 |
| TNG300 | 0.46 | 0.12 | 0.34 |
| EAGLE | 0.46 | 0.18 | 0.28 |
| Simba | 0.78 | 0.25 | 0.53 |

## Checks
| check | canonical | alt | |
|---|---|---|---|
| 1. shuffled leftovers read 0 | +0.012 +- 0.016 | -0.014 +- 0.018 | pass |
| 2. made-up speeds, 0 put in | +0.041 | -0.016 | pass |
| 2. made-up speeds, 0.6 put in | 0.587 | 0.609 | pass |
| 3. speed rises with host's mass | 10.6 errors | 10.7 errors | pass |
| 4. sabotage moves b | +0.337 | +0.342 | pass |
| 5. halos above law by 0.25 in every box | smallest 0.276 (EAGLE) | smallest 0.286 | pass, narrowly |

## Counted rows (b +- error; misses of halos / law in errors)
| row | canonical | alt |
|---|---|---|
| plain leftover | 0.25 +- 0.24 (-0.7 / +0.6) | 0.22 +- 0.25 (-0.7 / +0.5) |
| lone to 300 kpc | 0.43 +- 0.33 (+0.4 / +1.0) | 0.40 +- 0.31 (+0.3 / +1.0) |
| lone to 1 Mpc | 0.48 +- 0.40 (-0.4 / +0.7) | 0.47 +- 0.41 (-0.5 / +0.6) |
| lone cut 0.3 dex below | 0.27 +- 0.27 (-0.5 / +0.4) | 0.23 +- 0.30 (-0.6 / +0.3) |
| window 600 | 0.53 +- 0.36 (+0.1 / +1.0) | 0.48 +- 0.35 (-0.1 / +1.0) |
| window 1,000 | 0.47 +- 0.29 (-0.1 / +1.1) | 0.42 +- 0.35 (-0.2 / +0.8) |
| **30 to 200 kpc** | **1.18 +- 0.37 (+1.3 / +2.4) KNOWS ITS HALO** | **1.16 +- 0.35 (+1.3 / +2.5) KNOWS ITS HALO** |
| 100 to 300 kpc | 0.44 +- 0.36 (-0.1 / +0.8) | 0.41 +- 0.33 (-0.2 / +0.8) |
| beam 4 arcmin | 0.20 +- 0.36 (-0.8 / +0.1) | 0.18 +- 0.38 (-0.8 / +0.1) |
| beam 5 arcmin | 0.21 +- 0.39 (-0.7 / +0.1) | 0.19 +- 0.42 (-0.7 / +0.1) |
| no neighbour inside 3 arcmin | 0.45 +- 0.32 (-0.2 / +0.9) | 0.44 +- 0.33 (-0.2 / +0.8) |
| line width at half height | 0.45 +- 0.30 (-0.2 / +0.9) | 0.44 +- 0.29 (-0.3 / +0.9) |
| leftovers out to 5 errors | 0.37 +- 0.20 (-0.5 / +1.0) | 0.37 +- 0.20 (-0.5 / +1.1) |
| tilt above 55 | 0.33 +- 0.30 (-0.6 / +0.5) | 0.27 +- 0.32 (-0.7 / +0.3) |
| leftover error below 0.05 | 0.23 +- 0.38 (-0.5 / +0.2) | 0.16 +- 0.43 (-0.6 / 0.0) |
| no gas share beside it | 0.46 +- 0.33 (0.0 / +0.9) | 0.41 +- 0.32 (-0.2 / +0.8) |
| thirds cut at 0.03 | 0.41 +- 0.34 (-0.3 / +0.8) | 0.36 +- 0.33 (-0.4 / +0.7) |
| floor the same for all thirds | 0.38 +- 0.29 (0.0 / +1.0) | 0.33 +- 0.30 (-0.1 / +0.9) |
| floor by finer mass | 0.45 +- 0.34 (-0.2 / +0.9) | 0.41 +- 0.33 (-0.3 / +0.8) |
| crowded hosts count less | 0.46 +- 0.31 (-0.2 / +0.9) | 0.42 +- 0.29 (-0.3 / +0.8) |

Shown, not counted: below 10.4: 0.73 +- 0.61; above: 0.34 +- 0.36; FASHI 0.44 +- 0.38; ALFALFA 0.47 +- 0.45 (canonical). CGS1's own masses and distances: 0.27 +- 0.27.

## Looked at after the reading (counts for nothing; canonical, the fit's own errors)
- **By angle on the sky** (first line lies inside the page's beam cut and is not in the reading): 1.7 to 3 arcmin 1.01 +- 0.34; 3 to 4 arcmin 1.57 +- 0.46; 4 to 5: 0.50 +- 0.47; 5 to 8: -0.04 +- 0.35; beyond 8: -0.01 +- 0.40.
- **By distance:** 100 to 150 kpc 0.98 +- 0.43; 150 to 200 kpc 1.04 +- 0.44; 200 to 300 kpc -0.10 +- 0.31. Inside 200 kpc but beyond 5 arcmin it is still 0.80 +- 0.45, so angle alone does not settle it.
- **By mass:** 9.0 to 9.6 reads -2.4 +- 1.0 from 256 companions; all above 9.6 reads 0.58 +- 0.22.
- **RFS1's own leftover in this reading:** +0.36 +- 0.20 on both footings. It goes with mine at 0.98. The word would stay CANNOT TELL.

## Departures
1. Masses and distances of hosts are those of the leftover's own table (stream map), not CGS1's; shown as a row.
2. The leftover's error also follows mass, not only signal and tilt. That widens the error of b (0.30, against 0.20 with RFS1's leftover).
3. Errors of the rows rest on 60 draws of each kind, not 200. For "crowded hosts" cubes were not drawn.
4. Rows on beam, tilt, half height, no near neighbour and crowded hosts use the main forecast. "Floor by ring and finer mass" kept the thirds of d.
5. A weak pull in the fit (0.5 dex on levels, 2 on the log odds of the floor) keeps near-empty steps finite.
6. After a trial of one draw on TNG100, before any reading, the boxes' scatter was taken in mass steps instead of from nearest discs, for speed only.
7. TNG and EAGLE lists stop at 10^9.2 in stars, so hosts below about 10^9.7 have no forecast; 9 per cent of the real companions sit there.

## Doubts
1. **The radio beam.** The link is strongest just outside the 3 arcmin cut and gone beyond 5 arcmin. A companion's own hydrogen, caught at the beam's edge, widens the host's line by an amount that grows with its speed: a link with no halo behind it. Cutting at 4 arcmin takes b from 0.48 to 0.20. The one row that says KNOWS ITS HALO (inside 200 kpc) may rest on this too.
2. **The halo forecast is soft.** In 15 to 47 per cent of simulated hosts the disc's own scatter is already larger than a real host's whole scatter, so the page's recipe (add noise up to it) cannot be met. Shrinking them instead moves the halo forecast from 0.53 to 0.63. Simba stands 0.3 above the other three. The boxes' hosts also include gas-poor galaxies that a hydrogen survey would never list.
3. The bell curve plus flat floor is a rough picture of infall; the floor's thirds alone move b by 0.1.
4. The lowest masses pull the other way (-2.4), and nothing here says why.

LOV1 second program. Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled.
