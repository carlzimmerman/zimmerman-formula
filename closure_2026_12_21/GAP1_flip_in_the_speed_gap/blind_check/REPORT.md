# GAP1 blind check: report

2026-12-21. Written from scratch from the raw catalogues, with FROZEN_CRITERIA.md and ADDENDUM_A1.md read and nothing else in the lane opened. No original number was seen.
Law footings: canonical (a0 9.3603e-11) / alt (1.1312e-10), never pooled. Information only; adopts nothing.

## Method in short
Own pair loop in C (`shear.c`), all centrals used (no 20,000 cap), 5 to 40 random points per lens, 40 patches, 3x3 jackknife covariance with the small-sample factor.
N is fitted with each lens's own star mass; its range is delta chi-square 4. A is the plain amplitude over the law at N = 1. Random points subtracted, pair-count boost applied as in the criteria.
Steps, from the repository root, with `GAP1_BLIND_TMP` set to a scratch folder: compile `shear.c` to `libshear.so` there; `prep.py`; `run_stack.py`; `part1.py`, `part2.py`, `sightlines.py`, `part5.py`, `extra.py`, `extra2.py`, `shape_colour.py`; `planted.py` and `planted_read.py`.

## Tests
- Signs: only (+e1, -e2) gives a signal, +49.8 +- 2.6 north and +44.0 +- 2.1 south, with cross 1.1 and -0.9. The other pairings give zero or the negative.
- Planted law without noise: N = 1 returns 1.00 to 1.01, N = 6 returns 6.00 to 6.08. With real shapes turned at random, all ten bins hold the planted value inside 2 sigma. A planted step 1 -> 12 at 11.3 returns 0.7 to 1.1 below and 13.8, 9.8 above.
- Projection: matches brute force to 1e-5.
- Random points: zero in the three rings (p 0.78 WIDE, 0.32 DESI).
- Cross shear: WIDE bins p 0.03, 0.07, 0.43, 0.41, 0.06 (jackknife), all five together p 0.010 with shape-noise errors. A little low. One extra cell (red, 10.9 to 11.1, lost lenses put back) reads p 4e-5 by jackknife, 0.0017 by shape noise; eight colour-mass cells together p 0.05. The signs alternate from ring to ring.

## Main numbers (canonical / alt)
WIDE, KiDS star mass:

| log M* | lenses | DeltaSigma 60-100, 100-160, 160-250 | N canonical | N alt | A canonical | A alt |
|---|---|---|---|---|---|---|
| 10.6-10.9 | 35467 | 41.4+-5.2, 22.3+-2.9, 11.3+-2.0 | 2.75 [1.96, 3.72] | 2.34 [1.65, 3.17] | 1.72+-0.15 | 1.57+-0.13 |
| 10.9-11.1 | 30117 | 51.5+-5.7, 38.3+-4.1, 23.0+-2.5 | 3.80 [2.90, 4.80] | 3.31 [2.50, 4.19] | 2.11+-0.15 | 1.93+-0.14 |
| 11.1-11.3 | 16020 | 79.9+-8.3, 44.5+-6.2, 37.9+-4.2 | 4.68 [3.59, 5.87] | 4.07 [3.14, 5.19] | 2.43+-0.18 | 2.22+-0.16 |
| 11.3-11.5 | 3936 | 106.8+-21.4, 91.1+-14.0, 58.6+-7.7 | 6.92 [5.35, 8.73] | 6.31 [4.76, 7.87] | 3.17+-0.24 | 2.91+-0.22 |
| 11.5-11.7 | 386 | 116+-95, 163+-45, 78+-26 | 8.1 [3.1, 14.3] | 7.4 [2.8, 13.2] | 3.68+-0.83 | 3.38+-0.76 |

DESI tables, colour, company, shape fits and variants are in `results.json`.

## Findings
1. No flip is seen. N rises smoothly, about as M*^0.6, from 2.8 to about 7 to 8. A constant N is rejected at 4.4 to 4.9 sigma. A single step fits no better than a smooth rise in WIDE (chi-square 27.5 against 20.9 in five bins, 37.7 against 36.8 in eleven). DESI mid prefers a step at 11.3 (27.1 against 33.3; 2 % of smooth mocks do that). The preferred step moves between 11.0 and 11.3 and its upper level between N 5 and 15, so neither shape is settled.
2. The lightest bin is already above the law on its stars alone (A 1.72 +- 0.15).
3. Colour sorts the galaxies better than mass. Red lenses are above the law on their stars in every bin. WIDE and DESI place the red-blue gap at different masses (10.9 to 11.1 against 10.6 to 10.9), so only the whole range should be quoted. Blue lenses agree with stars alone at 10.9 to 11.3: N 1.05 [0.61, 1.59] / 0.89 [0.51, 1.35] with the lost lenses put back.
4. The photometric company split is not usable (below).

## Problems in the criteria
- **Missing star masses.** MASS_MED is -99 for 30 to 34 % of the unmasked galaxies at 10.6 to 10.9, 39 % at 10.9 to 11.1, 46 % at 11.1 to 11.3, 53 % at 11.3 to 11.5, 74 % at 11.5 to 11.7 and 99 % above (binned on MASS_BEST). The counts 5951, 323, 5 come from this. MASS_BEST is present for them. Up to 11.5 the lost lenses give the same N; above 11.5 MASS_BEST looks wrong (no signal at 11.7 to 12.2).
- **FLIP SEEN needs no flip.** Any smooth rise that crosses N = 4 earns the word. The words sit on the line: canonical and alt differ, and the 11.3 bin has a widened lower end of 4.45 / 3.95.
- **N = 4 at every mass** gives a galaxy of 10.6 the gas and companions of a group. ON THE LAW there means only "not above a generous allowance".
- **Alone, by photometry.** Only 5 % of the lenses pass. A random point has 'company' 88 % of the time. Against DESI redshifts (r < 18.2, 10.6 to 11.3) 41 % of the lenses in photometric company are alone; 93 % of the truly alone are missed; of the few called alone 82 % are.
- **Central, by photometry.** 89 % pure and 53 % complete against DESI. Random points that pass it show a hole in the lensing (-1.44 +- 0.15 at 1.0 to 1.6 Mpc) but nothing inside 250 kpc, so the three rings are safe.
- **Colour at matched mass** assumes red and blue star masses share one scale. Lowering the blue ones by 0.1 dex takes the KiDS-mass WIDE result from 3.2 to 1.8 sigma; with the lost lenses put back it takes 0.2 dex to reach 2.2 sigma.

## Doubts about this measurement
- Sources at z_l + 0.4 instead of + 0.2 raise N by 15 to 40 % above 10.9 (11.3 bin: 6.9 -> 9.1). Source redshift errors near the lens probably pull N down.
- No boost lowers N by 4 to 15 %; random points inside the stricter lens mask lower it by 3 to 7 %.
- North and south differ at 11.3 to 11.5: N 10.2 [7.6, 13.1] against 5.0 [3.2, 6.9].
- DESI mid at 11.3 to 11.5 reads 15.9 [11.0, 21.3], KiDS mass 10.2, LOGMSTAR 7.1. The two star masses scatter by 0.14 to 0.16 dex against each other, so the heavy bins carry lighter galaxies and their N is probably low.
- DESI on KiDS mass at 10.6 to 10.9 fits the law's shape badly (chi-square 24 for 2) because of a high inner ring. Not explained.
- Known answers KA1 and KA5 need the record's own files and were not run. The 0.00 to 0.03 dex offset to DESI was left out.
- The lost lenses, the lighter lenses and the colour split bin by bin were added after the first numbers were seen.
