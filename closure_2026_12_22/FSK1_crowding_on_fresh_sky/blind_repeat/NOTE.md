# FSK1 blind second program

Information only. It adopts nothing and moves no gate word. kappa = 1/2, 5.41 and L* are fitted. The two footings are never pooled.

## Result
| | canonical | alt |
|---|---|---|
| old sky climb | +0.347 +- 0.083 | +0.319 +- 0.076 |
| fresh sky climb | -0.016 +- 0.131 | -0.014 +- 0.120 |
| word | NO CLIMB, FRAGILE | NO CLIMB, FRAGILE |
| A by quarter, red, fresh | 1.93 1.62 1.72 1.84 (+- 0.23 to 0.33) | 1.77 1.49 1.58 1.69 |
| star masses needed, fresh | 3.2 2.3 2.7 2.8 (+- 0.6 to 0.9) | 2.8 2.0 2.3 2.5 |
| blue climb, fresh | -0.29 +- 0.16 | -0.26 +- 0.14 |

The frozen stress rows that turn the word into NOT SETTLED: DESI window 0.005, sources behind z + 0.3, ring 60 to 100 left out. Two extra rows of mine do the same: the KiDS count alone, and a boost factor. No row gives CLIMB REPEATS.
The two skies differ by 2.3 joint errors. Their error-weighted mean is +0.24 +- 0.07 canonical. That is not evidence of a repeat: the old sky carries it.

## Method
Own code: a compiled pair loop on a grid, own cosmology, own law table (halo cut at 1000 kpc, ring means over area). Signal per ring is that of the lenses less that of random points matched in redshift slices of 0.05. A uses fixed ring weights from the jackknife covariance of all red lenses of that sky. Errors come from 20 patches in right ascension with equal numbers of red lenses.
Order run: prep (no ellipticity), old, controls, fresh. The fresh stage ran once and the program refuses to run it again.

## Checks
- Lens counts, fresh: 9,698 red and 3,784 blue, the scouted numbers. Old: 24,337 and 9,751 (scouted 24,535 and 9,825), because I ask for 60 sources in both catalogues.
- KA1: 4.2 errors on both footings. KA2: planted N = 1 gives A within 0.001. (The part of KA2 on stored sums needs shared code, so I did not do it.)
- KA3: crowding at random points -0.002 +- 0.011 fresh, -0.002 +- 0.007 old.
- KA4: cross shear p 0.66 fresh, 0.75 old. Cross-shear climb p 0.04 to 0.05 fresh (a 2 error fluctuation), 0.57 old.
- KA5: shuffled crowding gives +0.005 on both skies.
- Twins: C reads CLIMB REPEATS in 66 per cent, NO CLIMB in 3. F reads CLIMB REPEATS in 2.5 per cent.
- Sign: with e2 flipped, massive old-sky galaxies give a positive signal in all rings; unflipped they give about zero.

## Choices where the rules were open
- Usable share. My first version used the 0.1 degree cells for both surveys and FAILED KA3 on the fresh sky (-0.093, 7.7 errors), because part of the usable sky has no DESI rows. A second version still failed on the old sky (+0.024, 3.9 errors). The version kept has a Legacy mask of 0.02 degree cells with at least 3 sources, a DESI mask of the same cells with 3 rows within 0.12 degree, and a floor of 0.3 on shares. I settled this on positions alone, before any shear. The coarse version is kept as an extra row (fresh +0.06 +- 0.13, same word).
- Random points lie only where DESI has data. KA3 uses points with a Legacy circle share above 0.3.
- No boost factor in the headline, one extra row with it.
- For halves the difference is divided by 2 quarters.
- Groups: 1 Mpc on the sky and within 0.02 (1 + z).
- Stress words use the headline s_old. With the same row of the old sky as s_old the list differs in one: the row without 100 to 160 replaces the row without 60 to 100, and the boost row no longer changes.

## Not fully blind
The session handed me recent commit messages at the start. One stated the main program's old-sky climb (+0.50 canonical, +0.46 alt). The frozen file quotes RGX1's numbers. I saw no fresh-sky climb. I changed nothing to approach the old-sky number, and mine is lower.

## Doubts
- The count recipe moves the fresh climb from -0.21 (DESI count alone) to +0.13 (DESI window 0.005). That is as large as the error.
- NO CLIMB is met by 0.10 in A per quarter. The rule ignores the error of s_old. With s_old lowered by 1.2 of its own errors the word would be NOT SETTLED.
- The fresh sky is two edge strips with patchy DESI cover and few patches, so the jackknife error is itself uncertain by about 15 per cent.
- NO CLIMB does not mean that crowding has no effect. Climbs up to about +0.25 per quarter remain allowed.
