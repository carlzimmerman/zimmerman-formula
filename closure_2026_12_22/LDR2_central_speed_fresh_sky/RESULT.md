# LDR2 RESULT: confirmed on fresh sky, the speed of the stars in the centre sorts big lone red galaxies; but the law misses them on both sides

2026-12-22. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical and alt are graded separately, never pooled. "Cold" always means cold dark energy, never a particle.

## Frozen word, both footings: THE CENTRE SORTS THEM, FRAGILE
Written down before any speed was read, on 451,727 SDSS galaxies outside the sky used so far. q is what the law needs over what the galaxy holds in stars and gas; the law on what they hold is q = 1. Log star mass 10.9 to 11.8.

| centre | hosts | pairs | companions' speed | q canonical | q alt | from the law (canonical) |
|---|---|---|---|---|---|---|
| slow, below 190 km/s | 1,603 | 1,425 | 146 km/s | 0.50 +- 0.07 | 0.43 +- 0.06 | 5 sigma BELOW |
| middle, 190 to 225 | 1,417 | 1,578 | 210 km/s | 1.22 +- 0.13 | 1.06 +- 0.12 | 1.8 sigma above |
| fast, above 225 | 1,340 | 2,372 | 302 km/s | 2.74 +- 0.31 | 2.41 +- 0.28 | 9 sigma above |

- At the same star mass, fast centres need 4.0 times what slow ones do, over what they hold (6.0 sigma).
- **The word for the slow class, KEEP THE LAW, is too kind.** Its line had no lower side (my mistake, DEPARTURES D2). Companions of slow-centred galaxies move about 16 per cent slower than the law says from the stars and gas those galaxies hold, 19 per cent on alt. With gas at 0.3 star masses in place of 0.9 it is still 0.65, 3.6 sigma low.
- **FRAGILE:** the word changes to NOT SETTLED for the strictest isolation (both footings: q of the fast class 2.05 and 1.80) and for z below 0.07 (alt), and to NOT CONFIRMED in a row that keeps only 103 pairs (D3). In every other row it holds. With the better half of the central speeds, post hoc, it holds too (5.5 sigma).
- Old sky (the part LDR1 used, same programs): q 0.56, 1.16, 2.09, the same order, but only 1.5 sigma at matched star mass. The two skies differ by 1.6 sigma there.

- **Red or blue label** (added after the push, post hoc, `ldr2_labels.out`): lane MSS1 found that DESI's label, on which the red call here was taught, is on another scale for galaxies with SDSS redshifts. Taught on the clean ones only, the word is the same on both footings: q 0.52, 1.22, 2.71 canonical, 5.7 sigma.

## Not at every star mass
q canonical, with the grid opened downwards (`ldr2_cells.out`, post hoc):

| log star mass | slow | middle | fast |
|---|---|---|---|
| 10.6-10.9 | 0.75 [0.65, 0.92] | 0.30 [0.21, 0.39] | too few |
| 10.9-11.1 | 0.43 [0.36, 0.52] | 0.84 [0.72, 0.99] | 0.43 [0.28, 0.61] |
| 11.1-11.3 | 0.61 [0.50, 0.68] | 1.25 [1.07, 1.45] | 2.33 [1.91, 2.96] |
| 11.3-11.8 | 0.19 [0.11, 0.31] | 1.35 [1.04, 1.75] | 3.17 [2.82, 3.74] |

The sorting is strong above log 11.1 and absent or unclear below. "Whatever their star mass", as the criteria put it, is not supported. The frozen word D (MASS ADDS NOTHING SEEN) rests on a fit with chi-square 77 for 7 and should not be relied on. Word E, whether there is a kink or a smooth rise: CANNOT TELL.

## Beside ordinary halos (no word)
Simulated lone red galaxies at SDSS depth, sorted by the mass of their halo itself, the most any galaxy property could do:

| | slow share | middle | fast | fast over slow |
|---|---|---|---|---|
| real, by central speed | 0.50 | 1.22 | 2.74 | 5.5 |
| simulated, sorted perfectly | 0.56 | 1.48 | 3.81 | 6.8 |
| simulated, 0.3 dex of noise in the sorting | 0.90 | 1.21 | 3.10 | 3.5 |
| simulated, not sorted | 1.29 | 1.38 | 1.86 | 1.4 |

(Corrected: these were 0.89, 2.23, 5.03 and so on with a sky area of 3833 square degrees, which is too large; LDR1 addendum A4, `ldr1_a4.out`. The real numbers do not depend on it.)

- The real spread is as wide as a perfect sorting by halo mass. In that sense the pattern looks like halos of different mass, which the law does not have.
- With the right area the simulated level is 1.25 +- 0.10 times the real one, not 1.8. The low side comes out as well: 0.56 for the lightest halos against 0.50 for slow centres. Ordinary halos of different mass give both sides of the pattern without anything added, to about a quarter, if the central speed follows the halo's mass closely (chi-square 10 for 3 with nothing free, 1.2 for 2 with a free level). The law gives neither side.

## How lonely is lonely (post hoc, on LDR1's deeper DESI sample)
SDSS cannot see light neighbours, so the hosts above are only roughly alone. The DESI sample can be cleaned step by step (`ldr2_lone.out`, `ldr2_simlone.out`). q canonical:

| no neighbour within | slow | middle | fast | fast over slow | simulated halos, sorted with 0.3 dex of noise |
|---|---|---|---|---|---|
| 0.5 dex of star mass | 0.80 (0.11) | 1.23 (0.09) | 2.14 (0.11) | 2.7 | 0.83, 1.45, 3.32 |
| 0.7 dex | 0.69 (0.13) | 1.04 (0.13) | 1.56 (0.14) | 2.3 | 0.74, 1.32, 2.45 |
| 1.0 dex | 0.63 (0.15) | 0.79 (0.16) | 1.06 (0.23) | 1.7 | 0.62, 1.09, 1.66 |
| "lone" by magnitude, but with a neighbour within 0.5 dex | 0.78 (0.24) | 2.11 (0.22) | 4.70 (0.16) | 6.0 | |

(In brackets: error of ln q.) Much of the need above the law comes from fast-centred galaxies that have company. For the loneliest ones the fast class is back at the law, and the sorting is 1.7 sigma at equal star mass. Simulated ordinary halos come down under the same cuts too, so this does not tell the law from halos. The cut was chosen after the numbers were seen and leaves 229 fast hosts.

By star mass alone, the same cuts (`ldr2_lonesize.out`, canonical, post hoc):

| no neighbour within | 10.6-10.9 | 10.9-11.1 | 11.1-11.3 | 11.3-11.8 | one level for all sizes |
|---|---|---|---|---|---|
| 0.5 dex, real | 0.85 (0.12) | 0.96 (0.11) | 1.23 (0.10) | 1.90 (0.13) | chi-square 25.3 for 3, fails |
| 1.0 dex, real | 0.77 (0.19) | 0.72 (0.13) | 0.79 (0.17) | 1.01 (0.38) | 0.76, chi-square 0.8 for 3, fits |
| 1.0 dex, simulated halos (right area) | 0.55 | 0.78 | 0.93 | 1.46 | nothing free: chi-square 3.4 for 4, fits |

The loneliest red galaxies lie on one curve of the law at every size, at three quarters of what they are taken to hold (alt: two thirds). That is about their stars alone with little hot gas. A lead, not a result: chosen after the fact, 2,093 pairs, and ordinary halos fit as well. With the right sky area they do so with nothing free, where the law needs its level lowered: at the level of what the galaxies are taken to hold it has chi-square 9.8 for 4 (canonical, p 0.04) and 22.5 (alt, p 0.0002). So this lead is weaker than it was when first written.

## Second program (`second_program/REPORT.md`), written from the criteria only
**Same words on both footings:** A KEEP, B LEAVE, C 5.7 sigma, THE CENTRE SORTS THEM, FRAGILE.

| | slow | middle | fast | fast over slow at equal star mass |
|---|---|---|---|---|
| this lane, q canonical | 0.50 | 1.22 | 2.74 | 4.0 (6.0 sigma) |
| second program, q canonical | 0.57 +- 0.07 | 1.18 +- 0.16 | 2.45 +- 0.30 | 3.0 (5.7 sigma) |
| second program, q alt | 0.49 +- 0.06 | 1.01 +- 0.14 | 2.13 +- 0.26 | 3.0 (5.7 sigma) |
| companions' speed, no law, km/s | 155 +- 5 | 211 +- 6 | 282 +- 9 | |

- **The low side of the slow class is there too** (4.8 and 6.1 sigma), but it has ways out: less gas is the largest (0.74 with 0.3 star masses, 0.87 with none), then purer red calls (0.80) and the two-body force (0.69). No single one reaches 1; gas 0.3, two-body force and purer reds together give 1.03 +- 0.15.
- **Word B is the weak one.** At matched star mass its fast class has q 1.72 (canonical) and 1.49 (alt), which would read OPEN. It also needs a correction for close pairs that SDSS misses: without it the fast class reads 1.55. This lane has no such correction; its row from 75 kpc outwards does not move.
- C, the difference at equal star mass, stays at 2.9 sigma or more in every row with enough pairs. It is the sturdy part.

## What it says
- One curve from stars and gas to companions' speeds, the law as written, does not describe lone red galaxies above about 1.3 x 10^11 solar masses of stars. Something that goes with the central speed is missing from it. This counts AGAINST the law as the whole story there, not for it.
- Extra cold dark energy round fast centres could cover the upper side. Nothing extra can cover the lower side: there the law already gives too much, unless those galaxies hold little hot gas and other choices lean the same way. That is the harder half for the framework, and ordinary halos have no such trouble there.
- Faster centres in heavier halos are known in the literature and expected in standard cosmology. The new part here is only the size of the split under the law, on both sides, tested on separate sky.

Termination line: LDR2; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
