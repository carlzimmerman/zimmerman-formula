# HFL1: can a galaxy's own visible mass make the flattened halos Euclid measured?

Written and committed 2026-12-22, alone, before any prediction of this lane is computed.

## What is already known (this lane is not blind to the data)

- The measurement: Euclid Collaboration, Csizi et al., arXiv:2612.06413 (3 December 2026). Halo-to-galaxy flattening ratio f_h, constant with radius,
  fitted from 40 kpc/h to r200: red galaxies 0.145 +- 0.015, blue 0.100 +- 0.051 (blue at z >= 0.4 only: 0.020 +- 0.068). Per bin, read from its
  Figs. 6 and 7. By mass (my average over redshift): red log M* 10.0-10.5 about 0.20 +- 0.04, 10.5-11.0 about 0.11 +- 0.02, 11.0-11.5 about
  0.163 +- 0.022. The lenses are NOT isolated.
- `hunt_2026/h62_phantom_ellipticity.py` (3 September 2026, three months before the data) predicted about 0.03 for discs and 0.15 to 0.21 for two
  heavy red galaxies, with a plain average of the projected flattening, not with the lensing estimator, and for no light red galaxy.
- The paper says a number for theories without dark halos is "currently lacking". It is what this lane computes.
- The points were read off the figures before this file was written. Known answer: refitting them with the paper's own template returns the printed
  f_h of the eight clean red bins within 0.3 of its printed error, and the printed errors within 5 per cent.

## The question

P1. If the extra pull is made by the galaxy's own visible mass alone, through the law, is the pull's shape flat enough?
P2. If not: what shape must the rest of the lensing mass have?
P3 (a later freeze, only if P1 is SHORT somewhere): do the visible neighbours supply it?

Laws tested, both footings of a0 (canonical 9.3603e-11, alt 1.1312e-10 m/s^2), never pooled, kernel nu = 1/2 + sqrt(1/4 + 1/y):
- FLAT-A: the non-linear field equation (the action's own field, clock at rest);
- FLAT-Q: the quasi-linear form;
- ROUND: the reading adopted 2026-12-21 for the disc of the Milky Way: only the stars and gas themselves are flattened, the extra pull is round.
Lensing is taken equal to dynamics, as form B has it.

## Estimator

For a surface density S0(r) + S2(r) cos 2 phi the combination the paper plots is
(f - f45) DeltaSigma = < A eps_g > / (4 < eps_g^2 >), A(r) = -S2(r) + 6 r^-4 Int_0^r r'^3 S2(r') dr', eps = (1-q)/(1+q).
Mass outside r cancels. The number compared is f = Sum r^2 S T w / Sum r^2 T^2 w over the paper's own radii and errors, with T the paper's template
(elliptical NFW, fitted to its own round signal). The template and the reading must pass the known-answer test above before anything else counts.

## Inputs, fixed now

- Lens masses inside each bin: the histograms of the paper's Fig. B.1 (their sums return the printed lens counts).
- Red sizes: major-axis half-light radius against mass, broken power law with scatter, quiescent rows of Table 5 of Kawinwanichakij et al. 2021
  (arXiv:2109.09766) at z = 0.3, 0.5, 0.7. Light profile: Sersic n = 4, same flattening at all radii. Flattening seen: q normal, mean 0.68, width 0.18,
  cut at eps between 0.05 and 0.95 as in the paper. No gas.
- Blue sizes: star-forming rows of the same table. Exponential disc, true thickness 0.2, random tilts, same cut. Gas (with helium): 1.3, 0.65, 0.33 of the
  star mass in the three columns 9.5-10, 10-10.5, 10.5-11, in an exponential disc twice as long.
- Star masses as the paper lists them (Chabrier).

Brackets, each as a log ratio to the baseline prediction, upward and downward ones added in quadrature separately, giving f_hi and f_lo:
1. star masses x 1.7 / x 0.8;
2. light profile: n = 6 and the measured outer light of isolated red galaxies (Wang et al. 2021, arXiv:2104.05355, Fig. 4), the larger one / n = 2.5
   (blue: gas disc three times as long / no gas);
3. sizes + 0.1 dex and the van der Wel et al. 2014 sizes (arXiv:1404.2844, Table 1), the larger one / - 0.1 dex;
4. outer light flatter than the galaxy by x 1.5 / rounder by x 0.7;
5. mean q 0.60 / 0.75;
6. masses inside the bin + 0.1 dex / - 0.1 dex;
7. an outside pull of 0.03 a0 (downward only).

## Words

P1, for each mass column (redshifts combined with inverse-variance weights), law and footing, with e the measured error:
- SHORT: f_obs - f_hi >= 3 e. SHORT, FRAGILE: 2 to 3 e.
- ENOUGH: f_obs lies inside [f_lo - 2 e, f_hi + 2 e].
- TOO FLAT: f_lo - f_obs >= 3 e (FRAGILE: 2 to 3 e).
The blue sample gets one word from its combined value, and the word for z >= 0.4 alone is given beside it.
Shape with radius, secondary: chi^2 of the measured points for the law's own profile and for the template, one free height per red mass column each:
FALLS LIKE THE LAW if the law's profile is better by 4 or more, FLATTER IN RADIUS THAN THE LAW if the template is better by 4 or more, else NOT SETTLED.

P2, red columns only: the round signal of the same lenses minus the law's own halo (stars x 1 and x 1.7) is the rest; f_x is the flattening ratio
the rest must have to carry S_obs - S_law. SATELLITE-LIKE if f_x is within 2 errors of the range 0.3 to 1.0 (satellites of red galaxies follow the light
about one to one: mean angle 41.5 +- 0.2 deg, Yang et al. 2006); TOO FLAT if above 1.0 by 3 errors; ROUND if below 0.3 by 3 errors; else NOT SETTLED.

The simulated numbers printed in the paper (0.30 to 0.35 with misaligned, 0.60 to 0.77 with aligned halos) are context, never part of a word.

## Checks that can fail

K1 known answer of the reading and template (above), all red bins with at least six points: f within 0.5 printed errors, error within 15 per cent.
K2 a spherical galaxy gives zero (below 1e-4 of the signal). K3 an elliptical NFW sent through the same projection code returns its input ratio within 1 per cent.
K4 far outside the light the relative flattening of the extra density falls as r^-2 with height 4.5 Q/r^2 (FLAT-Q) and as r^-sqrt(3) (FLAT-A), within 3 per cent.
K5 the light's own quadrupole returned by the solver equals a direct sum within 1 per cent. K6 doubling the grid moves f by less than 3 per cent.
Mutations that must break them: the inner integral dropped; the sign of the quadrupole term flipped; the slope of the kernel frozen at zero.

## Theorem to certify (Lean, with a false twin)

For any kernel nu(y) with logarithmic slope n = dln nu/dln y between -1/2 and 0 whose size does not grow with y, the extra density made by a body
seen from outside has relative quadrupole (3Q/r^2)(2 + n + n'/n), never more than 6 Q/r^2, and 4.5 Q/r^2 in the weak limit: no choice of a0, kernel or star
mass can make the far halo of a small galaxy flat. The estimator's cancellation of outside mass is certified too.

## Rules

Information only. No gate word moves, nothing is adopted, footings are never pooled. kappa = 1/2, 5.41 and L* are fitted. A second agent repeats reading and
prediction with its own code, without seeing my numbers, before anything is pushed. Everything found after this commit that is not listed here is
marked "after the fact".
