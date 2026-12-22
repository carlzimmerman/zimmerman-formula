# HFL2: how flat are the halos of the window law, against Euclid?

Written and committed 2026-12-22, alone, before any number of this lane is computed. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are fitted. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2),
never pooled. The window law belongs to `../BLW_window_law/` (its FROZEN_CRITERIA.md defines it); this lane only asks for the shape of its halos, which none of BLW1 to BLW7 does.

## The question

The window law lets the galaxy law act on the matter inside balls of every size: U = -Int dR Int d3z W(M(z,R),R), dW/dM = (G M/(pi R^5)) H(u), u = G M/(a0 R^2), H fixed by the point mass. Does the halo it gives a flattened galaxy have the
flattening that Euclid measured (arXiv:2612.06413)?

## Known before this freeze (not blind)

- The data and what the other laws give (`../HFL1_halo_flattening/`, P1): measured, red galaxies: 0.202 +- 0.039, 0.110 +- 0.022, 0.163 +- 0.022 for log M* 10-10.5, 10.5-11, 11-11.5, all 0.146 +- 0.015; blue all 0.101 +- 0.051, blue at z >= 0.4
  0.020 +- 0.069. The action's own field gives 0.069 for all red galaxies on canonical, the round reading 0.012, visible neighbours about 0.02 more.
- A hand calculation, done before this file. Balls whose edge crosses the galaxy hold a part F of its mass, and the law's square root does not average out: sqrt(F) + sqrt(1 - F) > 1. So the halo is stretched along the galaxy's long side at FIRST order in
  size over distance, not at second order as for a field equation. In the weak limit the extra density's l = 2 part is (9/4) J2 / r times its round part, with J(direction) = Int ds [sqrt(F(s)) - step(-s)] and F(s) the share of the mass beyond the
  plane at height s in that direction; J2 its l = 2 part. With half-light radii of 4 to 8 kpc this is of the order of 0.1 to 0.2 at 60 to 100 kpc.
- My guess: red galaxies between 0.08 and 0.35, blue between 0.05 and 0.3.

## Method

Everything of HFL1 P1 is kept: the lens masses, sizes, light profiles, gas, axis ratios and tilts, the paper's estimator, radii and errors, and the brackets 1 to 6 (star mass x 1.7 / x 0.8; light profile; size; outer light; mean axis ratio; mass inside the bin).
Bracket 7 (an outside pull) is dropped: BLW3 deals with it. Only the law changes: the potential of the window law is computed from the masses inside the balls, in multipoles up to l = 8 for the masses and l = 0, 2, 4 for the halo.
Lensing is taken equal to dynamics (light bends as mass pulls, as BLW5's action has it). The galaxy is alone; neighbours inside the balls are left out and named as a limit.

Members: **P**, no switch (headline). **T(5.55)** and **T(178)**, where the extra part is on only in balls whose mean baryon density is above that many times the cosmic mean: ball radius up to 50 and 15 r_M (r_M = sqrt(G M/a0)) for 10^11 Msun at z = 0.5;
the weak change with mass (M^(-1/6)) is neglected.

## Words, per column and for all red galaxies; for blue: all, and z >= 0.4

e = the measured error; [lo, hi] = the brackets in quadrature around the baseline f.
- ON THE NUMBER: |f_obs - f| < 2 e. The only word that counts as agreement, and only after a blind repeat.
- SHORT: f_obs - hi >= 3 e (FRAGILE 2 to 3). TOO FLAT: lo - f_obs >= 3 e (FRAGILE 2 to 3).
- else WITHIN THE BRACKETS: decides nothing.
The baseline gap (f_obs - f)/e is always printed. Shape with radius, red: chi^2 of the law's own profile with a free height against the paper's template with a free height, all three columns added: FALLS LIKE THE LAW if better by 4 or more, FLATTER IN
RADIUS THAN THE LAW if worse by 4 or more, else NOT SETTLED.

## Checks (all must pass, or no word)

K1. H = 1 gives back the galaxy's own quadrupole signal within 1 per cent between 5 and 100 half-light radii.
K2. A round galaxy: the round signal of the law (point mass) within 1 per cent at r > 30 half-light radii, and no shape signal (below 1e-4 of it).
K3. The hand formula above, with J from a separate direct sum over a flattened galaxy, within 3 per cent far out in the weak limit.
K4. Every grid step halved: the shape signal moves by less than 1 per cent between 1 and 30 r_M.
Mutations, each must fail a check: the weak constant of H set to 1/2 in place of 3/4 (K2); the shape signal's sign turned (K1).

## Lean

L1: for 0 <= F <= 1, sqrt F + sqrt(1 - F) >= 1, with equality only at 0 and 1 (so J > 0 in every direction in which the galaxy has any extent), while for Newton F + (1 - F) - 1 = 0. L2: the two integrals and the Laplacian that give the factor 9/4.
Its false twin must fail.

## What each answer would mean

ON THE NUMBER in every column: the window law makes the flattening of red galaxies' halos from their visible matter alone, which neither the field equation nor the round reading does. TOO FLAT: strike against the window law as it stands.
SHORT: it needs something elongated around red galaxies like the others. The halo of the Milky Way's disc is a separate test (BLW1, G16): a law that is flat here may be too flat there.
