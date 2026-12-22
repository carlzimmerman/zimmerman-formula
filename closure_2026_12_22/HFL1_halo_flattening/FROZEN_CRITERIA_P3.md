# HFL1, P3: do the visible neighbours of red galaxies supply the missing flattening?

Written and committed 2026-12-22, before any lens-neighbour direction is compared with a galaxy's long axis.

## What is known at this moment (not blind)

- P1 and P2 are done, twice (`hfl1_predict.out`, `blind/RESULT_BLIND.md`, same words). The law's own pull around the stars gives red galaxies 0.036, 0.063, 0.086 in the three mass columns (canonical, FLAT-A) against
  0.202 +- 0.039, 0.110 +- 0.022, 0.163 +- 0.022 measured: short by 4.2, 2.1, 3.5 errors at the baseline, inside the brackets for the two heavier columns only. The round reading gives 0.003, 0.009, 0.017.
- That own part leaves out everything around the galaxy. The lenses of arXiv:2612.06413 are not isolated, and the paper names the large-scale environment as something a prediction without dark halos must include.
- From the literature: companions of red galaxies lie along the long axis (mean angle 41.5 +- 0.2 degrees, Yang et al. 2006, astro-ph/0601040).
- For the KiDS galaxies used here: counts, redshifts, masses, colours, neighbour counts around the lenses (`hfl1_p3_counts.out`), the share of true pairs the windows keep (`hfl1_p3_pairloss.out`) and check A1 (`hfl1_p3_angle_check.out`)
  have been looked at. No angle between a lens and a neighbour.
- My guess: the neighbours give between 0.02 and 0.3, more for the light red galaxies.

## Galaxies (KiDS DR4.1, 777 square degrees; another sky and another telescope than the Euclid measurement)

- Lenses: red galaxies (colours of an old galaxy, g - r within 0.2 of the red sequence at their redshift) with 20 < r < 22.5, lensfit ellipticity 0.05 to 0.95. Columns: log M* 10.0-10.5 at z 0.30-0.45 (192,228), 10.5-11.0 at z 0.30-0.50 (248,979),
  11.0-11.5 at z 0.35-0.50 (11,769). Their neighbours' effect is taken to hold for the same column at all redshifts. Redshifts from the colours of galaxies with known redshift (held-out offset below 0.006, scatter 0.02 to 0.03);
  beyond z = 0.5 they pile up and are not used. The catalogue's own Z_B is 0.05 to 0.08 too high for red galaxies.
- Neighbours, three lists: the bright sample (r < 20, any colour); red galaxies to r = 22.6; everything else in the lensing catalogue to r = 24.5. Redshift windows: 0.06 (1 + z) either side for the first two, -0.12 to +0.20 (1 + z) for the third.
  Visible matter (stars; for blue ones cold gas 1.3, 0.65, 0.33, 0 times the stars below 10^10, 10^10.5, 10^11 and above) from 10^9 to 10^12.5 Msun at the lens's redshift, 40 to 1000 kpc.

## What is measured, and the prediction

W(M, d | eps) = sum over neighbours of cos 2(direction - long axis), per lens, in five ellipticity bins (edges 0.05, 0.12, 0.2, 0.3, 0.45, 0.95). Unrelated galaxies average to zero, except that a foreground galaxy shears the lens; for the third list this is
taken out with the law's own round signal of the unrelated foreground galaxies in the window (a small term, printed). Divided by the share of true pairs the windows keep: per mass bin from the counts (95 to 740 kpc) below 10^11 Msun, 0.90 above.
S_nb(r) = Sum over eps of P(eps) eps W / (4 <eps^2>) times K(r; M, d), with P(eps) the ellipticities assumed for the Euclid lenses in P1 (mean axis ratio 0.68, scatter 0.18) and K the shape signal of one neighbour (`hfl1_p3_kernel.py`: quasi-linear law,
lens and neighbour in 3D, projected; six known answers pass, two mutations fail), in two readings:
- SHARED FIELD: the law acts on the summed pull of lens and neighbour, one neighbour at a time, line-of-sight separations spread as 1/(d^2 + l^2). This is what a field equation does.
- OWN HALOS: each neighbour carries the full halo it would have alone.
f_nb is S_nb put through the paper's fit at the paper's radii and errors, as in P1, redshifts combined as in P1. It is added to f_own of P1.
Headline rows: FLAT-A with SHARED FIELD, and ROUND with OWN HALOS (that reading gives every galaxy its own round halo). The two mixed rows are printed for information.

Brackets of the neighbour part (log ratios in quadrature, up and down separately). Up: alignment x 1.3 (outer light, which Euclid's shapes follow more, is better aligned); neighbours above 10^11 Msun of stars carry 1.5 times their stars in hot gas; all
stars x 1.7; missing faint neighbours (counts below 10^10 raised to a slope of -0.3 per dex, same alignment); kept share 15 per cent lower. Down: x 0.7 (the pull of all the others weakens each neighbour's halo); stars x 0.8; kept share 15 per cent higher.
Own part, one more downward bracket: x 0.8 (the pull of a heavy neighbour).

## Words, per mass column and for all red galaxies, footings never pooled

e' = sqrt(e^2 + e_nb^2), with e_nb from 96 sky patches. lo and hi: own and neighbour brackets added in quadrature around f_own + f_nb.
- NO POWER: e_nb > 0.05. Otherwise:
- ON THE NUMBER: |f_obs - f_own - f_nb| < 2 e'.
- WITHIN THE BRACKETS: not that, but f_obs inside [lo - 2 e', hi + 2 e'].
- STILL SHORT: f_obs - hi >= 3 e' (FRAGILE 2 to 3). TOO MUCH: lo - f_obs >= 3 e' (FRAGILE 2 to 3).
ON THE NUMBER is the only word that counts as agreement. WITHIN THE BRACKETS decides nothing.

The shape of what is left (P2 once more, headline rows): measured minus own minus neighbours, in the shape signal and in the round signal (neighbour counts above the 1.5 to 2.5 Mpc ring). f_x with error e_x: NO POWER if e_x > 0.1;
ELONGATED if f_x - 0.1 >= 3 e_x (FRAGILE 2 to 3); ROUND ENOUGH if f_x - 0.1 <= e_x; else NOT SETTLED. The line 0.1: gas at rest in a galaxy's pull follows the potential, which is about a third as flattened as the mass that makes it.

## Checks that can fail (if one fails, no word)

A1. Angles: background galaxies around bright-sample galaxies above 10^11.2 Msun of stars (z 0.1 to 0.3, 100 to 500 kpc) are stretched tangentially in the same convention, at more than 10 errors, cross part below 3. (Done: +17.6 and +0.4, PASS; with
the sign of e2 flipped it fails.)
A2. The cross statistic (sin 2) put through the same machinery: below 3 errors in each column.
A3. Shapes shuffled among the lenses of a column: f_nb below 3 errors of zero.
A4. Planted: lenses turned towards their heaviest neighbour inside 500 kpc with a chance of 0.2, at random otherwise, return that number within 3 errors.
A5. Mean angle of fainter neighbours (stars at least 0.2 dex below the lens, 100 to 500 kpc, unrelated ones taken off by the ring) around lenses above 10^11: between 40 and 43.5 degrees.
A6. Narrower and wider windows (0.04 and 0.09; -0.08 to 0.13 and -0.18 to 0.30), each with its own kept share, agree with the standard ones within 2 errors of the difference or 15 per cent.
Mutation: the sign of e2 flipped must fail A5.

## Rules

Information only: no gate word moves, nothing is adopted. kappa = 1/2, 5.41 and L* are fitted. A second agent repeats the alignment and the prediction with its own code without seeing the numbers. Anything not listed here is "after the fact".
What each answer would mean: ON THE NUMBER for FLAT-A with SHARED FIELD in all columns: the measured flattening of red galaxies follows from visible matter and the law. STILL SHORT: something unseen and elongated is there. TOO MUCH: that reading of
the law is in trouble. ROUND ENOUGH: the extra mass red galaxies need may be round, as hot gas is; ELONGATED: hot gas at rest cannot be all of it.
