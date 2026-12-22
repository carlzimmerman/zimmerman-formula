# HFL5: how stretched is a halo of cold dark energy that forms in the theory's own field?

Written and committed alone on 2026-12-22, before any halo is simulated and before any prediction below exists. Carl's decision (2026-12-22) asks for this number. Information only: adopts nothing, moves no gate word.
kappa = 1/2, 5.41 and L* are fitted. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2), never pooled. Cold dark energy is a gravitating field component, not a particle; "particles" below are only the sampling of a simulation.

## Why, and a gap in HFL1 to HFL4

Euclid measured how far the mass around red galaxies is stretched along the galaxy: f = 0.146 +- 0.015 of the stretch of the starlight, at 43 to 200 kpc/h. HFL1 to HFL4 computed what the law makes of the visible matter alone and borrowed the shape of ordinary simulated halos for the rest.
Those lanes let the law's halo run on to all radii. **Form B as adopted does not:** by rule 6 the cold component is the law's own halo only inside the third caustic R_3, and outside it the rest of the system's share keeps the reference layout's shape.
Printed from `RGE1_euclid_lens_rows_adopted_rule/rge1_layout.py` before this file: R_3 is 39, 53, 72 kpc/h for log M_b 10.4, 10.8, 11.2 at z 0.3 and 30, 41, 56 kpc/h at z 0.7 (the same on both footings). **So nearly all of Euclid's points lie outside the edge**, where the theory has ordinary cold dark energy.
The words of HFL1 to HFL4 therefore judge the law's field without an edge. Whatever comes out here, those pages get a note saying so.

## Known before this freeze (NOT blind)

- Measured: 0.202 +- 0.039, 0.110 +- 0.022, 0.163 +- 0.022 for log M* 10-10.5, 10.5-11, 11-11.5; all red 0.146 +- 0.015.
- The law's own field without an edge gives 0.047 / 0.051 (FLAT-A) and 0.008 (ROUND). Ordinary simulated halos of red galaxies, turned against the galaxy by 35 degrees, have f = 0.195 (rescaled for real galaxies) or 0.285 (raw): Schrabback et al. 2015, arXiv:1507.04301. Sums with a law that has no edge: 0.110 / 0.105.
- `SHO24_cold_shape`: the action does not fix the shape of the cold component; it keeps a memory of how it fell in.
- From the literature: a galaxy in the middle makes an ordinary halo rounder inside, little beyond 0.3 of its radius.
- **My hand estimates.** (a) If the cold part outside R_3 keeps the ordinary shape and the inside is round, form B gives f of about 0.12 to 0.18, so it probably lands near Euclid's number before any simulation, because the rule itself puts an ordinary halo there. (b) In a halo that feels the law's nearly round pull everywhere I expect a rounder shape, R of about 0.6 to 0.9.

## The simulations

One galaxy's cold component at a time, by direct summation of all pairs, in expanding space (Planck-like: h 0.674, Om 0.315, sigma8 0.811, ns 0.965), from redshift 49 to 0.3.
- **Start:** a random density field with the standard linear spectrum on a 128^3 grid of 20 Mpc, with a peak set at the centre (top-hat 2.13 Mpc, linear height 2.6 today, no slope), a sphere of 3.9 Mpc cut out (about 65,000 points), the pull of everything outside it kept as a tidal field. Growth before a galaxy exists is the ordinary one: in the theory the falling clock is cold dust (rule 3).
- **Halos:** seeds 1, 2, 3, ... in order until 16 are accepted. A seed is dropped if at z 0.5 another halo within 1 Mpc is heavier than the central one, or if the central one has less than half of the mass set. Each accepted halo is rescaled (gravity has no scale) so that its M_200 at z 0.5 is the reference mass of a galaxy of log M_b 10.8 (B, N) or the lighter lump of reading U.
- **The galaxy** enters at z 4 at the centre of the main progenitor, free to move, and grows as exp(-0.9 (z - 0.5)) times its mass at 0.5, flat after that; its stars have R_e 4.5 kpc.

Runs, each from the same start:
| run | what pulls on the cold component |
|---|---|
| D | its own gravity only (no galaxy). The reference: this is what the 0.195 was measured on |
| N | its own gravity and the galaxy's, Newton only: the ordinary theory, like for like |
| **B** | **form B as adopted.** Inside R_3(t) the mass is the law's halo of the galaxy, round, unscaled; outside it the cold component with its own gravity (times the junction's t). Everything pulls by Newton's law, as in the rules |
| U | the form in which the law reads ordinary matter only and pulls on everything, with no edge out to 500 kpc, plus the galaxy's and the cold component's Newtonian pulls. Its lump is the lighter one that Euclid's round signal leaves over: 0.35 of the mass at 70 kpc/h (0.25 to 0.45 accepted; else the scale is corrected once) |
| LIT | no run: D with everything inside R_3 replaced by the law's round halo. This is rule 6 taken word for word |

B and U on both footings for all 16 halos.

## The number

For each halo at z 0.3, 0.5, 0.7 and 60 directions of sight: Euclid's estimator exactly as in HFL1 (A = -S2 + 6 r^-4 Int r'^3 S2 dr', fitted with the template of the same mass's round signal), at the radii and weights of each of Euclid's nine red bins, in units of r_200.
Strength C = mean of Re(f1 f2*) with f1, f2 from two random halves of the points, so that noise averages out. **R(run) = sqrt(C(run) / C(D)).** For B, N and LIT the whole mass is used; for U the cold part alone.
Predicted: **f = 0.195 R + f_in + f_turn.** f_in: the stars and the law's own stretched halo cut off at R_3 (HFL3's inputs; zero for the round reading). f_turn: what the law's stretched field does to the cold part, measured in runs with that field against runs without it, along the galaxy. For U: HFL3's sum of the law without an edge and a rest with f_x = 0.195 R + f_turn.
The galaxy is taken to be turned against its halo as in the ordinary simulations. Printed beside: R with the direction of D kept (it shows whether the field turns the halo).

## Words, per footing, for all red galaxies (columns printed beside)

e = 0.015. Range [lo, hi]: all brackets in quadrature, in ratio: the borrowed number 0.195 between 0.12 (turned by 45 degrees) and 0.285 (raw); R +- its error (16 halos, resampled); the galaxy in place at full mass from z 2; M_b x 1.7 with the halo kept; R_3 x 0.75 and x 1.33; HFL3's outer-light range for f_in; for U the lump x 0.5 and no limit at 500 kpc. Brackets are run on the first 6 halos, canonical.
- ON THE NUMBER: |0.146 - f| < 2 e. SHORT: 0.146 - hi >= 3 e (FRAGILE 2 to 3). TOO FLAT: lo - 0.146 >= 3 e (FRAGILE 2 to 3). Otherwise WITHIN THE BRACKETS, which decides nothing.
- **Headline: B with the action's own field inside (FLAT-A).** Second: B with the round reading. Then LIT, U, N.
- If B and LIT get different words, form B's word is NOT SETTLED.
- On the shape itself: ROUNDER if R <= 0.8 and at least 2 of its errors below 1; MORE STRETCHED if R >= 1.2 likewise; else KEEPS ITS SHAPE.
A word counts only after a blind repeat by another agent with its own program.

## Checks (all must pass, or no word)

K1 the pull of the program against a double-precision sum: 1e-5. K2 an even sphere expands as the background does: 0.5 per cent from z 49 to 0.3; a small wave grows as linear theory says: 3 per cent. K3 a settled round halo with and without its galaxy, in each kind of run, keeps its mass inside 50 and 150 kpc to 5 per cent and stays round (strength below 0.03) for 5 Gyr. K4 circular speed in run U and inside R_3 in run B obeys g^2/(a0 + g) = g_N to 1e-4.
K5 each accepted halo turned at random point by point gives strength zero within its noise. K6 D halos: mean minor to major axis at 0.3 of the virial radius between 0.45 and 0.70 (Allgood et al. 2006 give 0.55 to 0.6). K7 half the time step, half the softening, twice the points: R changes by less than 0.05 (3 halos each). K8 the galaxy stays within 5 kpc of the cold centre in at least 14 of 16 halos.
Mutations: the law's extra pull with its sign reversed must fail K3 or K4; the noise-correcting halves replaced by the plain square must fail K5.

## What each answer would mean

- B ON THE NUMBER: form B as adopted agrees with Euclid's halo shapes. It is **not** evidence for the law over ordinary dark matter: outside R_3 the rule itself puts an ordinary halo. N, the ordinary theory with the same simulations, is always printed beside it.
- B SHORT or TOO FLAT: rule 6 makes a wrong halo shape.
- U SHORT: a law without an edge that pulls on everything cannot reach the number even with the leftover halo computed in its own field.
- The borrowed 0.195 is the largest input. It carries the turning angle, which no simulation here checks.
