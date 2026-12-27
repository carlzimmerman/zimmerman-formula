# HBM4, second program: result

**Written and scored blind to the first program.** Information only: adopts nothing, moves no gate word. The two footings
are never pooled. kappa = 1/2, 5.41 and L* are fitted.

| footing | word | A alone | C alone | A + C | joint 95 per cent range |
|---|---|---|---|---|---|
| canonical | **LOW, FRAGILE** | -0.254 +- 0.080 | -0.405 +- 0.122 | **-0.319 +- 0.079** | -0.471 to -0.161 |
| alt | **LOW** (no counted row changes it) | -0.287 +- 0.082 | -0.406 +- 0.119 | **-0.353 +- 0.079** | -0.502 to -0.193 |

D is log10 of the pull read over the pull the law gives; the errors hold the outside errors. The joint middles mean about
0.48 (canonical) and 0.44 (alt) of the law's pull. A and C agree: 1.1 and 0.9 joint errors apart.

**In plain words:** with this model of the discs, the gas at the edge of these galaxies turns more slowly than the law
asks for from their ordinary matter. On canonical that word hangs on how thick the discs are and how well gas and stars
line up.

## Counted rows (upper end of the joint 95 per cent range; the line is -0.10)
| row | canonical D | upper end | word | alt D | upper end | word |
|---|---|---|---|---|---|---|
| main | -0.319 | -0.161 | LOW | -0.353 | -0.193 | LOW |
| gas and star discs always aligned (f = 1) | -0.256 | -0.097 | **REACHES THE LINE** | -0.294 | -0.137 | LOW |
| q0 = 0.2 | -0.212 | -0.081 | **REACHES THE LINE** | -0.250 | -0.118 | LOW |
| q0 = 0.5 | -0.341 | -0.208 | LOW | -0.377 | -0.242 | LOW |
| no division by the chance to be found | -0.387 | -0.215 | LOW | -0.426 | -0.253 | LOW |
| sig0 10 +- 1.5 | -0.328 | -0.166 | LOW | -0.361 | -0.208 | LOW |
| no pressure support | -0.331 | -0.165 | LOW | -0.361 | -0.193 | LOW |
| line error 0 | -0.330 | -0.168 | LOW | -0.362 | -0.203 | LOW |
| line error 6 per cent | -0.304 | -0.152 | LOW | -0.347 | -0.190 | LOW |

Beside, no word: without the 7 bright galaxies of C, -0.289 +- 0.060 (canonical) and -0.328 +- 0.061 (alt), fit errors
only. All counted rows were run; none is missing.

## Controls: all pass
1. 16 planted skies: middle minus truth -0.001 +- 0.011; truth inside the 68 per cent interval in 50 per cent. The
   intervals may be slightly narrow; the extra scatter, 0.012, is below the 0.034 already allowed for.
2. Finer tables: shift +0.004. 3. a0 x 10: shift -0.476. 4. Two seeds: shift -0.001.

In the first full run two joint fits, one of them the canonical main row, missed the plan's convergence line. All joint
fits were run anew with a longer sampler, a choice made after the first numbers had been seen. No word changed
(`DEPARTURES.md` 3; first numbers in `out_real_first.txt`).

## Limits
- This checks the code and the arithmetic, not the model: both programs share the brief, the data table, the masses, the
  axis ratios and the calibration.
- The canonical row f = 1 misses the line by 0.003, less than the sampler's own noise (about 0.02): that row alone could
  fall either way. The row q0 = 0.2 clears it by 0.019, about the same size as that noise. FRAGILE rests on these two rows.
- The alt row q0 = 0.2 stays LOW by only 0.018. "No row changes it" is therefore a narrow statement too.
- A and C prefer different alignment of gas and stars, so the joint fit is a compromise. q0 sits high (about 0.46, prior
  top 0.5) and tA sits at the top of its prior (6.9 of 7).
- The law is taken for a point mass and with no outside pull. The size of D depends on the tilts, which are only known
  through the star axis ratios.
- LOW says the law on ordinary matter alone asks for too much here, within this model. It names no cause and favours no
  other picture.

## Blindness
Kept. No number or word of the first program was seen before this page was written. The group's shared notes folder was
left unopened, because it could hold the outcome.

## Correction, 2026-12-26 (HBM5), added by the lead
This program took too coarse steps for the brightest lines (up to 1.27 in ln L for one galaxy). Repaired: canonical LOW, FRAGILE, -0.322 [-0.470, -0.166]; alt LOW, -0.362 [-0.514, -0.202]. No main word changes. The repaired program has not been run on planted skies, so quote it only beside the first. Page: `../../closure_2026_12_25/HBM5_why_the_two_programs_differ/RESULT.md`.

**Added later on 2026-12-26:** the owed planted skies of the repaired second program are made: 16 skies, off -0.000 +- 0.010, truth in the 68 per cent interval in half of them. PASS; no word changes. Its number may be quoted alone.
