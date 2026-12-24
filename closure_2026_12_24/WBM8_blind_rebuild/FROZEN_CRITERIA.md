# WBM8: second program for the rules of WBM2 and WBM3

Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED. kappa = 1/2, 5.41 and L* are FITTED.
Footings are never pooled. The rules are those of WBM2, WBM3 and WBJ1 (their FROZEN_CRITERIA.md). This page holds only my own choices
where those rules leave room. Written before any speed or angle of a real pair was read by this program. The pairs are the old ones: not new evidence.

## What I knew already (not fully blind)

The pages' own "seen before" lists. By accident, from an index of notes loaded into every session: one-line summaries of WBJ1 (a lean to the
boost canonical, neither on alt, fragile) and of WBJ2 to WBJ6 (whole speed spread on Newton's side without a fit). Nothing of WBM2's or WBM3's
answers. The hidden stars are defined in the folder of TRIP1: I read its criteria, its library code and lines of the paper on it, not its results.

## Pairs

- Near: 0 to 250 pc; far: 250 to 500 pc. Candidates: the lists of pairs before the last cut (`trials_U`, `trials_R`: star numbers only; their column of
  pairs kept is compared at the very end). I repeat every other frozen cut on them from the star tables.
- Last cut: my own copy of the builder's error of the scaled speed, 8 times 1,000 trials; kept if the mean of the 8 errors is at most 0.1 max(1, v/2).
- Parallax: Gaia's correction where on file, else the mean of the 8 nearest stars in magnitude, colour and sine of ecliptic latitude, each in units of its spread.
- Distance = mean of the two corrected distances; separation with the brighter star's corrected parallax, as in the builder.
- Motions: both stars' motions as vectors in space at the pair's distance. Common velocity = their mean plus the weighted mean of the measured radial speeds along the middle direction
  (none measured: 0, and the share is told). Each star's projection of the common velocity is taken off, the rest subtracted and laid on the sky at the middle.
- Close pairs (0.3 to 2 kAU) for the shapes: the same cuts, without the last cut and without the chance cut; rejected if a star has an orbit, an acceleration or a variable radial speed solution.

## Skies

- Each real pair keeps separation, distance, masses, brightness and Gaia errors. Orbit: eccentricity from e^alpha (up to 0.99), phase even in time, any direction; size from the law of sizes given the
  projected separation. alpha is taken at the pair's projected separation and describes all orbits of one size, before the choice of phase and view.
- Law: speed times the pipeline's gamma(y) at the true pull, target 1.1614 (canonical) and 1.1917 (alt). True mass = catalogue mass with 5 per cent scatter.
- Noise: each star's errors of motion; error of the mean distance; depth of the orbit times the pair's common motion.
- Hidden stars: TRIP1's law (outer size = separation, stability limit, even in log size from 0.1 au, thermal, mean speed over 66 months, light centre from L ~ M^4). The kick has a random direction in
  space (TRIP1's code uses a Gauss curve instead). Outer eccentricity from e^1.3 as published. A pair keeps its hidden star until it passes the cuts, so 0.179 is the share after the cuts, as the paper defines it.
- Cuts made on every sky: the finder's cut on fast pairs with the uncorrected parallax; the error of the scaled speed, with its part that grows with speed. A pair that fails is drawn again.
- 64 skies per case and gravity; the value uses 4 seeds (real pairs 32).

## Shapes and sizes

- Shapes: 16 means of q (8 bins, near and far) against 4 corners, least squares; my errors of the means come from the pairs' own scatter. Corners between -0.8 and 4. Sizes a^-1.6, 1 to 60 kAU, as WBM2.
  Shapes are measured again for every population of hidden stars.
- Sizes: as WBM3. Where the finder gives no chance R (far pairs beyond 30 kAU), the chance share comes from its shifted skies, scaled at 15 to 30 kAU. No cut on dust or known doubles, because WBM3 does not list them.
- **Main case: my measured shapes with my measured sizes**, hidden stars 0.179.

## Rows

Published shapes; sizes a^-1.6; x2 and x3 one error steeper, with either shapes; no hidden stars; 0.373; slow ones only (0.14 near, 0.25 far); 0.179 before the cuts; near alone; far alone; systematic errors doubled;
boosted sky lowered by 0.028; shapes from the other sample alone. The errors of the published shapes are not in the rules: I take 0.05, 0.07 and 0.15.

## Reading

Joint residual as in WBJ1. Share of the boost = joint residual from Newton over the joint distance of the law's sky from Newton's, systematic errors in. WBM2's words and lines, FRAGILE as there.

## Checks first

- C1: the registered list through the pipeline: within 0.02 of 1.1375 / 1.1575 and 1.0525 / 1.0450 (mean of 32 seeds; one seed gave the registered values).
- C2: planted corners (1.5, 1.4, 1.1, 1.0) come back within 2 errors of the mean of 12.
- C3: 12 planted Newton lists and 12 planted lists with the law on each footing, own directions and own corners: mean share within 0.25 of 0 and of 1, and mean distance under 0.5 errors.
- C4: planted sizes (1.6, 1.6, 1.6) and (1.4, 1.8, 2.4) come back within 2 errors of the mean of 50.
- C5: the two gravities lie 2 errors or more apart. If not, no word.

My guess: share near 0.4 +- 0.3, CANNOT TELL, moved most by the shapes.
