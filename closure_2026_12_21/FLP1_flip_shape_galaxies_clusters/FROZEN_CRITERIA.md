# FLP1 frozen criteria: where does the missing mass change its behaviour between galaxies and clusters, and do the two have different shapes?

2026-12-21, by Carl's decision of this date. Committed alone, before any script or number. TEST lane: adopts nothing, moves no gate word. kappa = 1/2,
5.41 and L* FITTED; footings (a0 9.3603e-11 / 1.1312e-10) side by side, never pooled. Cold dark energy, never a particle.

**No LCDM halo model on either side.** Galaxies: SPARC rotation curves, gas and starlight. Clusters: X-COP gas density and hydrostatic mass from the measured
pressure (M_FORW, no halo profile). Lensing masses from NFW fits are not used. Standard cosmology is not a comparison here.

**Not blind.** SHP1 found the law's shape on SPARC (medians 1.04 and 2.21 of X at lg x 0 to 0.25 and 0.25 to 0.5). LCR1 found that the law alone needs 2.26 / 1.99
more pull in X-COP. I worked out by hand that a group at R500 has x near 10 and so may sit near the law.

## Quantities
X(r) = M_cold / M_b = M_dyn / M_b - 1 (enclosed). x = sqrt(a0 / g_bar): x = 1 is the law's radius r_M. The law: X_L = (sqrt(1 + 4 x^2) - 1) / 2.
- **Slope p = d ln X / d ln x** per system, straight line over 1 <= x <= 3.2 (both classes reach it), at least 5 points over at least 0.25 dex.
- **Excess D = lg(X / X_L)** at the largest x in that window; also d ln X / d ln r, and X itself at x = 1, 2, 3.
- Law speed v_L = (G a0 M_b)^(1/4) with M_b at the last measured radius.
SPARC: SHP1's cuts, mass-to-light 0.5 / 0.7. X-COP: the 7 with measured stars (graded); all 12 with the median star share (check).

## Part 1: is the shape different? (per footing)
Class value = median p over systems, error from 4000 bootstraps over systems. Difference d = clusters minus galaxies.
**DIFFERENT SHAPE** if |d| >= 0.3 at 3 sigma; **SAME SHAPE** if |d| < 0.3 and sigma <= 0.15 and 0 within 2 sigma; else **NO VERDICT**.

## Part 2: what sets the cold amount in clusters?
- **SET BY AMOUNT** (cold follows the baryons, X constant): median p within 2 sigma of 0 or |p| <= 0.2, and the law's own slope on the same points excluded at 3 sigma.
- **SET BY THE PULL** (the law's shape, only stronger): law's slope within 2 sigma, and 0 excluded at 3 sigma.
- **MORE CENTRAL THAN THE BARYONS**: p < -0.2 at 3 sigma. Otherwise **NEITHER**.

## Part 3: where is the flip?
Two levels of D against v_L (galaxies, X-COP, and Lovisari's 20 groups at R500, one point each, flagged: mass partly extrapolated to R500). Scan the step
speed; report the interval with Delta chi-square < 4 (each class with its own scatter), with and without the groups. Then list which of v* (669 / 808),
1.185 v* (792 / 957), and the cooling ceiling (353 / 372 median, 208 to 617 / 223 to 656) fall inside. v* is a v200 speed; it is converted to v_L at the step's M_b.
Word: **FLIP BETWEEN a AND b km/s**, or **NO STEP** (one level fits as well: Delta chi-square < 9).

## Known answers and twin (a failure: NO VERDICT for the part it feeds, unless a bug is found and disclosed)
- KA1: law masses put on SPARC's and X-COP's own baryons return the law's slope to 0.02. KA2: X = 5.41 everywhere returns p = 0 to 0.02.
- KA3: SHP1's two medians (1.04, 2.21 canonical) to 0.02. KA4: X-COP M_dyn / M_b at R500 equal RB1's loader to 1e-6.
- KA5: hydrostatic mass a second way, straight from the published gas density and temperature points, gives the same Part 2 word.
- Twin: the law's shape times 2.5 planted in X-COP must read SET BY THE PULL.

## Sweeps ([FRAGILE] if a word changes)
Mass-to-light x 0.75 / 1.25; cluster stars x 0.7 / 1.5; hydrostatic mass too low by 0 at the centre to 20 % at R500, and to 30 %; window 0.8 to 3.2 and 1 to 2.5; all 12
clusters; M_b at r_M instead of the last radius for v_L; each cluster left out.

## Expectation, written now
Part 1 DIFFERENT SHAPE (90 %). Part 2 SET BY AMOUNT (55 %), MORE CENTRAL (25 %). Part 3 the step lies above the groups, between about 650 and 950 km/s (50 %).

## What we could learn
SET BY AMOUNT: in clusters the cold dark energy is a fixed share that came in with the baryons, in galaxies the pull decides, so the switch is between two causes.
SET BY THE PULL: clusters obey the same law with something missing (baryons or a larger a0), and the switch would be the wrong idea. MORE CENTRAL: the cold part fell in
without pressure while the gas was held up. A flip that excludes v* or the cooling ceiling closes that one as the cause at z = 0. Any hit needs a blind re-run.
