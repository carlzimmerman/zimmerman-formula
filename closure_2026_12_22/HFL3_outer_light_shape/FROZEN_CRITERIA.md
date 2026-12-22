# HFL3: the halo shapes again, with the faint outer light as flat as it is measured

Written and committed alone on 2026-12-22, before the numbers F below exist and before any prediction with them. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are fitted.
Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2), never pooled.

## Why

HFL1 (the theory's present field) and HFL2 (the window law) both find that nearly all of the predicted halo stretch comes from the faint outer light, and both took that light to be as flat as the inner light, with x 1.5 and x 0.7 as edges. That was a guess. It can be replaced:
D'Souza et al. 2014 ([arXiv:1404.2123](https://arxiv.org/abs/1404.2123), Fig. 3b) turned 45,508 isolated galaxies to a common long axis, added the images up by mass and type, and measured the flattening of the sum out to 25 to 85 kpc.
A halo measurement by lensing is made with galaxies turned the same way, so this is the right average: twists and wrong angles are in it.

## Known before this freeze (NOT blind)

- All of HFL1 and HFL2. Measured, red galaxies, log M* 10-10.5, 10.5-11, 11-11.5: 0.202 +- 0.039, 0.110 +- 0.022, 0.163 +- 0.022, all 0.146 +- 0.015. Predicted there, all red, canonical: present field 0.069, round reading 0.012, sharp balls (P) 0.236, S-gauss 0.187, S-poisson 0.116.
- That each prediction goes nearly in proportion to the flattening of the outer light (x 1.5 gives about x 1.5, x 0.7 about x 0.7).
- The curves of that figure: 1 - b/a of the added-up images of high-concentration galaxies beyond 12 kpc is 0.13 to 0.16 for log M* 10 to 10.6, 0.15 to 0.19 for 10.8 to 11.0 and 0.18 to 0.20 for 11.0 to 11.4; the curve for 10.6 to 10.8 is a copy of the low-concentration one and cannot be used.
- The inner shapes of red galaxies in this project's KiDS list (corrected for blur, z 0.2 to 0.62): mean 1 - b/a 0.42 to 0.45, 0.40 to 0.42 and 0.32 to 0.34 in the three mass columns.
- So by hand: outer over inner about 0.35, 0.4 and 0.6 to 0.75. My estimate for all red galaxies, canonical: P about 0.13, S-gauss 0.10, S-poisson 0.065, present field 0.04.
- I had this idea after HFL2's sharp balls came out too flat. The change moves every law the same way: it helps P and hurts the present field.

## The number F, set by somebody who does not know what it is for

F(column) = the flattening of the light beyond about 5 half-light radii along the galaxy's own long axis, over the flattening a survey fit to the main body gives, both averaged as a lensing stack averages them: < e_out e_in > / < e_in^2 >, e = 1 - b/a, e_out counted along the inner long axis.
A separate agent sets F and its range for the three mass columns from published measurements and the KiDS list. It is told nothing about halos, laws, HFL1, HFL2 or the measured numbers above. **Its values are used as they come.** My own by-hand values are printed beside and decide nothing.
If it finds that one of the columns cannot be set, that column gets no word.

## Method

Everything of HFL1 P1 and HFL2 is kept (masses, sizes, profile, tilts, estimator, radii, errors; brackets for star mass, size, light profile, mean axis ratio, mass inside the bin). Only the outer light changes: every l >= 2 moment of the star density is multiplied by F beyond 6 half-light radii, the factor
growing evenly in log radius from 1 at 1.5 half-light radii (HFL1's form). The range of F replaces the old x 1.5 / x 0.7 bracket. One bracket is added: the change-over between 1 and 4 half-light radii in place of 1.5 and 6. New tables are computed at F = 0.3 for both change-overs; between 0.3, 0.7 and 1 the signals are joined by straight lines in F.
Red galaxies only. Neighbours are left out, as before.

Laws: FLAT-A (present field), ROUND, P, S-gauss, S-poisson, T(5.55), T(178).

## Words, for each red column and all red galaxies, per footing

As in HFL2: e the measured error, [lo, hi] the brackets in quadrature around f. ON THE NUMBER: |f_obs - f| < 2 e. SHORT: f_obs - hi >= 3 e (FRAGILE 2 to 3). TOO FLAT: lo - f_obs >= 3 e (FRAGILE 2 to 3). Else WITHIN THE BRACKETS, which decides nothing.
Headlines: FLAT-A and P, all red. A word counts only after the blind repeat.

## Checks

K1. The join: a direct solve at F = 0.5 for two galaxies (small and large) and for P, S-gauss, S-poisson and FLAT-A agrees with the straight line within 3 per cent at 3 to 25 r_M.
K2. F = 1 returns HFL1's and HFL2's printed predictions to 0.001.
K3. F = 0.7 returns the printed lower edge of the outer-light bracket (HFL2: factor 0.67 to 0.70 for P).
Mutation: F applied to the round (l = 0) part as well must fail K2 or K3.

## What each answer would mean

- FLAT-A SHORT for all red: the present field does not make the measured stretch from visible matter; something stretched and unseen has to be there, or the field equation is another one.
- P ON THE NUMBER for all red and in at least two columns: the window law makes the measured stretch from visible matter alone. That is one test passed. It does not undo that the same law fails on how strongly galaxies bend light (BLW4).
- P SHORT as well: no law of this record makes it from visible matter alone.
