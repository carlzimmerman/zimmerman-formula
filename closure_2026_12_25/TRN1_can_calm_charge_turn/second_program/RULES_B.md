# TRN1B: the blind second way. Method and lines, written before any size was computed by program

2026-12-26. Read before writing this: the whole-theory page and today's decision on the clock, the results of DSP1, HTG1, FDS1, LCC8, the program fds1.c and its round partner, and the published limits named below. The first way's folder and commit were not opened. kappa = 1/2, 5.41, K, q, w_b are FITTED or set by hand and are not touched. Two footings, canonical a0 = 9.3603e-11 and alt 1.1312e-10 m/s^2, never averaged. No measured speeds are read.

**Said beforehand, from rough sums in the head:** charge can turn; halos hand it b of about 0.05 to 0.15; the gas at the edge has about a tenth of the charge's mass there, so the brake holds everything to b of about 0.05 to 0.1. Expected word: IT CAN TURN, BUT NOTHING KNOWN TURNS IT ENOUGH, TOO WEAK. The rows with gas replaced many times are the ones that may turn it.

## Q1, what is kept (q1_kept.py)
By hand from the action, then a test with numbers in a made-up uneven metric:
- C1. Loops: the circulation of pi_m = p_m + m (f y + kap) n_m round a loop of bits of one stream. Expect: kept, if the warmth is even along the loop.
- C2. On a slice n_m dx^m = 0, so the push drops out of it. Planted wrong case: a push along a direction that is not the slope of a clock must break it.
- C3. A bit's own turning L = p_phi in a field even round an axis: kept, push or no push.
- C4. A touch: charge, momentum, L about any axis kept; motion against each other lost.
- C5. Shape of settled turning: cold calm charge needs (v.grad) v = g + h. Both pulls are slopes, so the turning rate cannot change with height. Test with numbers in `flat.py`.

## Q2, inherited turning (spin_b.c, my own program; flat_b.c, my changed copy of fds1.c)
- **Halo:** grows as M(z) = M0 exp(-z) (row: exp(-z/2)), supply 20 times the ordinary mass. A shell that turns round when the halo holds M gets the mean turning j = dJ/dM, J = sqrt(2) lam M V R of the halo at the time it falls in (R: 200 times the critical density), spread over the sphere as a body that turns as a whole. On top, sideways motion of 0.35 of the circular speed in any direction, as in the theory's own program. lam = 0.035 (usual), 0.07 (twice), 0 (none).
- **spin_b.c:** bits move in three dimensions; pull and push are taken from the round mean. Touches between neighbours keep L to rounding.
- **flat_b.c:** the full flat field (pull and push on a grid in R and z), touches changed so that L is kept to rounding, spin given as above.
- **Discs:** 3e9 and 3e10 Msun, stars and gas half and half. Last ring: where the gas has 1 Msun per square parsec.
- **b** = mean turning speed of calm, settled charge at the last ring (0.85 to 1.15 of it) over the speed of a circle there. Near the plane in flat_b; in spin_b from the mean L of the shell, 1.5 L/(r V).
- **Checks:** no spin gives b = 0 within the noise; total L kept; the measured spin parameter inside R200 at the end is the one put in, within 30 per cent; with no spin the galaxy law comes out within 10 per cent.
- **Speed lost:** g_N fixed, solve g_N = g - a0 x/(a0+x), x = g (1 - b^2); D = log10 of the speed over the speed at b = 0.

## Q3, sound (ripples.py)
Small ripples of the slow equations on an even patch with density rho and push h. Check: a solve of the push's equation on a box with a small bump, against the formula. Then the drag on a moving weight, with the ripples in it, against the usual formula.

## Q4, drives (drives.py)
- **Discs:** 25 a footing: 1e9, 3e9, 1e10, 3e10, 1e11 Msun, gas over stars 0.1, 0.3, 1, 3, 10. Stars: exponential, length 2.5 kpc (M*/1e10)^0.3. Gas (1.33 times hydrogen): size where hydrogen has 1 Msun/pc^2 from log D = 0.506 log M - 3.293 (Wang and others 2016), outer fall exp(-R/(0.22 R_HI)), flat middle, total mass right. Last ring = that size.
- **Charge to be turned:** all calm charge with 0.7 to 1.3 of the last ring's radius and height up to one such radius (above and below), from the flat state (`flat.py`: the law's equation with the disc as it lies).
- **Time:** 10 billion years. Gas as today all the time (kind: gas once lay further in).
- **Drives:**
  1. Clumps: friction of clumps of 5e6 Msun (all gas in clumps), F = 4 pi G^2 M^2 rho lnLam / V^2, lnLam from the longest reach (V over the ripples' lowest rate) to the clump's size 0.2 kpc, rho the charge within 1 kpc of the plane.
  2. Arms: two arms, half of the gas's surface density, distance between arms R/2. They turn with the gas: then the ripples cannot answer (to be shown in Q3), and the largest gain is that all motion an arm makes is lost once for each arm that passes. Row: arms as slow as Omega - kappa/2, which the ripples can answer, all the time.
  3. Contact: limits for heavy cold matter, 95 per cent, Dvorkin and others 2014 (1311.2937, table I, CMB with forest), sigma/m = 3.3e-3 (n = 0), 1.4e-6 v^-1, 6.2e-10 v^-2, 1.7e-17 v^-4, 9.5e3 v^2 cm^2/g, v in c. The largest of them at the gas's speed is used. (Satellites give ten times less for n = 0: 1904.10000.)
  4. Lopsided gas, bar or inner arms, bubbles and blow-outs, falling gas, dragging of frames, uneven warmth: each sized by hand formula in the program.
  5. Inherited: b of Q2 at usual spin, the same for all discs. Not a gas drive; listed apart and added in "all together".
- **Brake:** what the charge gains the gas loses. Gas drives together may give at most half of the turning of the gas in the same ring zone, today's gas once.
- **Speed lost** at the last ring by the round formula of Q2. **Slope:** D fitted by a line in log10(gas/stars) with log M and its square beside it, 25 discs, equal weight.

## Words
As ordered: CANNOT TURN (below 1 per cent of the circular speed in every spinning case); CAN TURN, AND SOMETHING TURNS IT ENOUGH (slope -0.030 or lower, one drive or all together, limits respected, gas keeps half); CAN TURN, BUT NOTHING KNOWN TURNS IT ENOUGH: A PART (-0.011 or lower) or TOO WEAK (above -0.011); CANNOT TELL.
The word is read from "all together" on each footing.

**Rows, one change at a time; a row that changes the word makes it FRAGILE and is named:** clumps ten times heavier; gas at the edge replaced four times (five loads in all); gas gives all its turning; twice the usual spin; only the charge within a quarter radius of the plane has to turn; slow arms the ripples can answer; last ring at 1.3 of the gas's size; the flat field in place of the round formula; no inherited part; inherited spin in step with the disc's own (spin times (gas share)^0.4 at equal mass, a rough reading of how disc spin goes with gas share). Two or more changes at once are shown for information and have no vote.

No win for the law or for halos can come out of this page.

## Added before the seal, after first test runs of the programs (no size of any final run seen)
- **Sideways pushes of many lengths.** The first test of spin_b.c gave every shell a sideways push of one fixed length, as the theory's own program does. With spin the settled middle then turned the WRONG way (b = -0.10 at the last ring, 20,000 and 60,000 bits; no spin gave -0.003). Cause: with one length for all, the bits with the least motion are the ones pushed against the spin, and they sink first. That is an artefact of the one length. Now the pushes are bell-shaped with the same mean square. The one-length case is kept as a run for information (`same=1`).
- **spin_b.c** takes the push from the round mean, so nothing holds bits apart sideways; they gather in clumps and keep some motion (0.2 of the circle's speed at the last ring). So **flat_b.c leads for Q2**; spin_b.c is a check.
- **Inherited b in Q4** is read from flat_b at usual spin as a function of distance over sqrt(G M/a0), mean of the two discs, for each footing.
- **Lopsided gas:** two tenths of the gas's surface density, turning with the gas, and there one tenth of the time (such a pattern winds up in a turn or two). Bubbles: a tenth of the gas, 1e7 Msun each. Falling gas: four loads in 10 billion years, lumps of 1e7 Msun, one crossing each.
- flat.py first ran its steps too far each time and did not settle (speeds up to 4 times off); seen at once from the known answer and mended.
- Tests of drives.py on one disc (3e9 Msun, gas = stars, canonical, no inherited part) were seen: gas drives together b 0.031, brake 0.033, speed lost -0.0003 dex.
