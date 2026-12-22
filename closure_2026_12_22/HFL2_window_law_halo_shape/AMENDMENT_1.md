# HFL2, amendment 1: one check reworded, two window shapes added

Written 2026-12-22 and committed alone, after the solver was tested on known answers and before any predicted flattening of a real galaxy sample was computed. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are fitted;
footings never pooled. Nothing else in `FROZEN_CRITERIA.md` changes: same words, same lines, same brackets, headline member still P.

## What has been seen so far

Only test galaxies. For one of them (half-light radius 0.4 r_M, axis ratio 0.6) the shape signal over the round signal at 3, 6, 12, 25 r_M is 0.180, 0.143, 0.100, 0.057 under P, against 0.106, 0.059, 0.026, 0.009 for the action's own field. No f for any
sample, bin or footing has been computed.

## K2, reworded

As frozen, K2 asked a round galaxy to give the point-mass signal within 1 per cent beyond 30 half-light radii. It FAILS as worded: 8.0, 5.6 and 2.8 per cent high at 40, 100 and 250 half-light radii (half-light radius 0.1 r_M). That is the law and not
the sums: a galaxy of finite size raises the pull at first order in size over distance (J0 > 0 in my own hand formula), so the round part has no shell theorem. I overlooked this when I froze K2. In its place, both of:

K2a. A round galaxy with half-light radius 0.01 r_M gives the point-mass law within 1 per cent at 4, 10 and 25 r_M, and no shape signal (below 1e-4).
K2b. For half-light radius 0.1 r_M the excess over the point-mass law at 25 r_M equals the first-order term 3 J0/(2 pi r^2), J0 from the separate direct sum, within 10 per cent of that term.

The mutation with the weak constant of H set to 1/2 must still fail K2a.

## K1, K4: which grid

K1 is met only with grid steps 1.6 times finer than my first choice, so the finer grid is used for everything. K4 compares it with steps twice as fine again, as frozen.

## Two softer windows (new members, information beside P)

BLW1 (its CANDIDATES.md) freezes three windows: the ball, S-gauss with weight exp(-s^2/2), S-poisson with weight (1 + s^2)^-2, s = distance over R; each has its own H fixed by the point mass. BLW5 finds that sharp balls can be dangerous and that soft windows cure it. The halo shape should
tell them apart: a soft window that is much larger than the galaxy sees it at second order only, because the first-order part vanishes about the centre of mass. By hand, for S-gauss in the weak limit: rho2/rho0 = (16/3) q/r^2, with q = <r^2 P2> over the galaxy's mass (the action's
own field has between 3 and 4.5 q/r^2). So I expect S-gauss and S-poisson near the action's own field (0.07 for all red galaxies on canonical), not near P. H for both is worked out here again from the point mass and not imported.

Checks for the soft windows, all must pass or they get no word: K1 (H = 1 returns the galaxy's own quadrupole signal within 1 per cent, 5 to 30 half-light radii: the window's own long tail limits the reach), K2a, K4, and K5: the coefficient 16/3 for S-gauss within 3 per cent far out in the weak limit.
Words as for P. The lane's word stays P's.

## Expected

P between 0.08 and 0.35 for red galaxies as frozen; from the one test galaxy, about twice the action's field, so 0.12 to 0.2 for all red. S-gauss and S-poisson 0.06 to 0.10.
