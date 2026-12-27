# HBM3 result: turbulence and curve rise that differ from galaxy to galaxy

2026-12-25. Rules `FROZEN_CRITERIA.md` (committed alone, before the program), `DEPARTURES.md` D1 to D3. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Cold dark energy, never a particle. One program, not blind; the blind second one is still owed.

## Word: LOW on both footings, not fragile. The repair WORKS, by a small margin on canonical.

log10 of the pull read over the law's pull, 95 per cent, outside errors included.

| | canonical | alt |
|---|---|---|
| A, the record's 99 | -0.28 [-0.44, -0.12] | -0.32 [-0.47, -0.16] |
| C, 44 of Zhou's | -0.30 [-0.55, -0.10] | -0.35 [-0.60, -0.18] |
| apart, in joint errors (limit 2) | 0.2 | 0.3 |
| **A + C, all 143** | **-0.35 [-0.49, -0.22]** | **-0.39 [-0.53, -0.20]** |
| the same, second seed | -0.36 [-0.49, -0.18] | -0.37 [-0.52, -0.21] |
| A + C without the six bright galaxies | -0.31 [-0.46, -0.16] | -0.36 [-0.50, -0.20] |
| the six move it by (limit 0.06) | 0.050 | 0.028 |

**The galaxies feel about 0.4 of the pull the law gives them, with nobody left out and no cut chosen by hand.** This replaces HBM2's after-the-fact -0.30 / -0.33 and its joint -0.43 / -0.48, which the six galaxies had pulled down.

All eight counted rows read LOW on both footings (`hbm3_sum.out`). Nearest the line: thin star discs, -0.27 [-0.43, -0.12] canonical, -0.28 [-0.44, -0.15] alt.

## Ordinary halos (beside, no word)
Same fit, A + C: R1 + NFW -0.32 [-0.47, -0.16], R2 + DC14 -0.22 [-0.37, -0.05]. Both miss, the second by less than the law does; the intervals overlap widely. The class does not choose.

## Controls
| | |
|---|---|
| 1. 16 planted skies with their own turbulence and rise | off +0.016 +- 0.010 (0.05); truth in the 68 per cent interval in 69 per cent, in the 95 in 94. PASS |
| 2. every second node | -0.016 (0.03). PASS |
| 3. a0 x 10 | -0.455 (-0.35 to -0.65). PASS |

The skies scatter by 0.039 against an own error of 0.042: the fit's error is honest. The page keeps 0.034 for calibration all the same.

## Limits
- **The joint number lies below both samples taken alone** (-0.35 against -0.28 and -0.30). The likely cause: the share of gas discs that follow the stars' tilt is one number for both, and the samples want different ones (A 0.59 to 0.99, C 0.01 to 0.53). Seen after the fact; not repaired here. With every gas disc following the stars the joint is -0.31 / -0.31.
- Chain noise is 0.01 to 0.03 (largest drift 0.58 of a fit's own spread), so the canonical repair test, 0.050 against 0.06, is a narrow pass.
- C without the six no longer clears the line alone on either footing (upper ends +0.04 and -0.05).
- Law-obeying skies read +0.03 in the mean, those at -0.5 read right: a lean, if any, is towards the law.
- At or near a prior's edge: star disc thickness, spread of the rise, A's survey limit.
- Point-mass pull at three half-light radii, as in RAW10.

## Files
`hbm3.py`, `core.c` (built with `clang -O3 -march=native -ffast-math -shared -o core.dylib core.c`), `hbm3_check.py`, `hbm3_all.sh`, `hbm3_plant_sum.py`, `hbm3_sum.py`, with their outputs. Tables and chains' summaries: `_external_data/hbm3/` (git-ignored).

## Addendum, 2026-12-25: the blind second program (HBM4)
**CONFIRMED on both footings**: the same word, LOW, with joint middles 0.035 (canonical) and 0.032 (alt) apart, limit 0.06. The second program reads -0.32 [-0.47, -0.16] and -0.35 [-0.50, -0.19].

**Correction: "not fragile" above does not hold on canonical.** Two counted rows change the second program's word there, so canonical is LOW, FRAGILE. Alt stays LOW in every row of both programs. Sample C alone differs by up to 0.105 between the programs, cause not found. It checks code and numerics, not the shared model. Page: `../HBM4_second_program/COMPARISON.md`.

## Correction, 2026-12-26 (HBM5): the joint numbers above are replaced
This program had a fault: in the chance for a galaxy to be found it used one line width, at the middle turbulence and rise, instead of each galaxy's own. The blind second program had a fault too (too coarse steps for the brightest lines). Both were repaired and everything was fitted again.

| A + C | above | repaired |
|---|---|---|
| canonical | -0.35 [-0.49, -0.22] | **LOW, FRAGILE, -0.314 [-0.472, -0.149]** |
| alt | -0.39 [-0.53, -0.20] | **LOW, -0.352 [-0.510, -0.187]** |

A alone is -0.256 / -0.297, C alone -0.372 / -0.412. "Not fragile" now fails on canonical in this program as well (gas discs all following the stars, and thin star discs). The joint no longer lies below both samples. The pull is just under half of the law's, not 0.4. The two ordinary halos above were not refitted; do not set them beside the new numbers. Page: `../../closure_2026_12_25/HBM5_why_the_two_programs_differ/RESULT.md`.
