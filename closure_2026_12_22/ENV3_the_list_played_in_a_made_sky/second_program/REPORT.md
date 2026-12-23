# Blind second program: ending C. Section 5 GOOD AFTER ONE NUMBER (A = 0.637, FRAGILE), section 6 RULE NOT UNDERSTOOD, and every theory graded here MISSES THE LINE

2026-12-22. Written from sections 4 to 8 of `FROZEN_CRITERIA.md` (c0d8687947) alone. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

## In plain words
- The made sky picks lenses as the real list does: the right shares pass, with the right share of satellites. Nothing was fitted for that.
- But it puts too much matter round galaxies. With no rule at all, the sky shows only 0.74 and 0.66 of it. One factor, 0.64, repairs ALL galaxies well.
- With that factor the made sky does not explain the list. Beyond 1.1 Mpc the rule takes away far more light bending in the real sky than in the made one.
- So this list cannot decide between theories by these means. The grades below use surroundings that we know are wrong for the list.

## Section 5
| check | made | real | |
|---|---|---|---|
| 1. share passing, bins 1 to 4 | 0.268 0.362 0.428 0.490 | 0.267 0.350 0.413 0.473 | holds |
| 2. satellites, list / all | 0.244 / 0.304 | 0.223 / 0.313 | holds |

| 3. ALL galaxies, sky over made sky | 0.05 to 0.4 Mpc | 0.4 to 1.1 | 1.1 to 2.6 |
|---|---|---|---|
| as it is | 0.777 +- 0.017 | 0.736 +- 0.022 | 0.663 +- 0.032 |
| after A = 0.637 +- 0.030 | 0.843 +- 0.020 | 1.003 +- 0.020 | 1.007 +- 0.011 |

**The word is FRAGILE.** A lies 1.2 errors above the floor of 0.6. With random points taken off the measured signal A is 0.573, which would read NOT GOOD ENOUGH. Other rows: no matter outside halos 0.698; concentration x 0.8 / 1.2: 0.639 / 0.635. The ending is C either way.

## Section 6 (Msun/pc^2, bins joined)
| range, Mpc | ALL | list | taken away, sky | taken away, made x A | predicted less measured list |
|---|---|---|---|---|---|
| 0.05 to 0.4 | 8.85 | 9.11 | -0.27 | 0.18 | -0.45 +- 0.30 (-1.5 errors) |
| 0.4 to 1.1 | 3.68 | 2.79 | 0.89 | 0.76 | +0.13 +- 0.09 (+1.4) |
| 1.1 to 2.6 | 1.81 | 0.62 | 1.19 | 0.72 | **+0.47 +- 0.07 (+7.1)** |

Errors are 0.03 to 0.04 of ALL, well inside the 0.20 asked. Without A (information) the outer range fits (+0.6), but the middle misses by -3.2 errors and the inner by -2.4. No single factor does all: the gaps alone ask for 0.02, 0.74 and 1.05 (`b3_where.out`).

## Section 7, line 73.68, surroundings times A
| theory | main | NWT32R's masses | satellites not cut | nothing outside halos | concentration 0.8 / 1.2 | word by the letter |
|---|---|---|---|---|---|---|
| ordinary halos | 125.1 | 122.8 | 118.3 | 107.2 | 110.6 / 146.3 | MISSES THE LINE |
| larger, canonical | 294.4 | 248.0 | 404.1 | 239.0 | 271.1 / 322.1 | MISSES THE LINE |
| larger, alt | 342.7 | 282.3 | 481.6 | 282.1 | 316.5 / 372.7 | MISSES THE LINE |
| law alone, canonical | 223.1 | 218.3 | 303.3 | 170.6 | 228.7 / 219.4 | MISSES THE LINE |
| law alone, alt | 244.6 | 221.9 | 359.1 | 186.5 | 247.9 / 242.9 | MISSES THE LINE |

- By range, main (20, 16, 12 numbers): ordinary 57 / 19 / 49; larger 84 / 47 / 173 and 97 / 60 / 197; law 41 / 25 / 162 and 34 / 31 / 187.
- Those shown bin by bin in `b3_grade.out` are too strong beyond 1.1 Mpc, just where section 6 says the made surroundings of the list are too heavy. Ordinary halos also pull too much inside 0.2 Mpc in the heaviest bin.
- These misses are therefore not evidence against any of the theories.

## Controls
| | result |
|---|---|
| 1 lone halo as a lens | PASS, 0.10 per cent at most. Two extra checks of mine, on somebody else's halo, miss 2 per cent for one mass each (2.7 and 2.3) |
| 2 random points in the made sky | PASS: -0.001 +- 0.008, -0.013 +- 0.008, -0.005 +- 0.006. It FAILED at first in the outer range (-0.015 +- 0.006); cause found and removed before any made signal was read |
| 4 gate's harness, law alone | PASS: 127.0 / 95.1. Form B's 199.1 / 195.8 was not run here |
| 5 MUTATE | fails section 5, exit 1, as it must |
| own stack against the published list | published over own 1.008 1.025 1.039 1.023 |

## Main choices
All in `CHOICES.md`, with two changes and their times. The ones that matter: 24 light cones; photometric errors from 414,897 real galaxies with DESI redshifts; a virial concentration from Duffy et al. 2008; satellites carry their peak halo cut at the present mass; light hosts stand for the missing matter (6.4 times); one factor for all surroundings.

Set in `b3_grade.py` before it ran, but missing from `CHOICES.md`: a satellite's law is cut where its mean density falls to three times that of its host inside its orbit. The error of A is not in the grades' covariance.

## The biggest doubt
**One factor for everything.** Most of the made surroundings in the middle range are the hosts of satellites. If the box has the hosts too heavy but the far matter about right, a single A is the wrong repair, and part of the 7 errors of section 6 measures that and not the rule. I did not try two factors: the criteria allow one, and the list had been seen by then.

Second: random points over the real footprint still show +0.18 +- 0.04 beyond 1.1 Mpc. They cancel in section 6, not in section 5.

## Not done
Form B; control 3 (ENV2's point-like version); the row where neighbours carry the law too; subhalos of other satellites as separate lumps; a link between colour and brightness at fixed star mass; the cause of the made sky's excess.

## Files
`b3_counts`, `b3_box` + `b3_env.c`, `b3_kernel_zero`, `b3_sky` + `b3_stack.c`, `b3_mock`, `b3_made`, `b3_controls`, `b3_sec5`, `b3_sec6`, `b3_where`, `b3_grade`, `b3_random`, run in that order. Caches in `cache/`, not committed.
