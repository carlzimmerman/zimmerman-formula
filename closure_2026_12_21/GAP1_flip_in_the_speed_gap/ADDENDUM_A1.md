# GAP1 ADDENDUM A1: a larger lens sample, and a shape reading that a thin bin cannot spoil

2026-12-21, committed alone. Written after the controls-only run of `gap1_grade.py` and **before any lens signal was printed or read** (that run shows planted signals, cross shear, boosts, error bars and lens counts only).

## Why
Twin 1 (a sharp step planted at log M* 11.3, with real noise) came back FLIP SEEN but BETWEEN instead of SHARP: the 65-lens bin is mostly noise and took part of the rise. A twin that does not bite means NO VERDICT, and the
DESI-matched sample holds 931 lenses at 11.3 to 11.5 and 65 above.

## Changes
1. **WIDE sample, now the primary for Parts 1 and 2:** all unmasked KiDS DR4 bright-sample galaxies, north and south, 0.1 < z_phot < 0.5 (scatter 0.016 (1 + z) at the heavy end against DESI). Star mass = KiDS LePhare + 0.15 plus the
   measured half offset to DESI at that KiDS mass (0.00 to 0.03 dex, so the scale is the same "mid"). Expected 151k, 68k, 27k, 5951, 323, 5 lenses before the central cut. Bins 1 and 2 are cut to 20,000 random
   lenses each (seed 20261221) to keep the run short. Five uniform randoms per lens.
   - Central: no bright-sample galaxy with a brighter r-band absolute magnitude within 1 Mpc and |dz| < 0.04 (1 + z).
   - Alone: none with more than 0.3 of the lens's r luminosity in that window; for Part 2(b) only lenses with r < 18.7.
   - Star-mass brackets: -0.15 dex, +0.15 dex, x 1.7. The 3 Mpc cut stays.
   - Jackknife: 20 patches north, 20 south.
2. **The DESI sample** is graded by the same rules and stands beside it as the check with measured redshifts. If both give a decided Part 1 word and the words differ, Part 1 is NO VERDICT. Same for Part 2.
3. **Shape** is read only from bins whose 2-sigma range of N is narrower than a factor 10. Twins are re-run on WIDE and must bite there; the DESI sample's own twins are reported.
4. Star mass is the only thing that sets a lens's place. No other rule, line or word changes.

## Expectation
Unchanged: OFF at and above 11.5 (85 %), GRADUAL (65 %), NOT SPEED ALONE (65 %).
