# GOC3: is there more gas just outside light clusters than inside? Clusters that neither earlier test has used

Written 2026-12-22, committed alone, before any ring, stack or picture of these clusters was looked at and before the northern strip of the map was opened. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. No number here uses a0, so both footings read the same and are not pooled.

## Why
GOC1 (ACT map) leaned to gas that light clusters lost from their insides. GOC2 asked a second telescope and got 1.4 sigma: SHORT OUTSIDE TOO [FRAGILE]. Both together give 4.5 sigma, but after the fact, and three fifths of that is the map that gave the idea. **This test uses only what did not give the idea: GOC2's South Pole sample, already read, and clusters that neither test has read.** It is the last such set on public maps.

| explanation of the light clusters' extra weight | gas share from R500 to 2 R500, thermal pressure only |
|---|---|
| A. gas lost from the inside | 0.76 (as GOC1 read it); 0.68 (both telescopes, after the fact) |
| H. they never had it, inside or outside | as the X-ray gas inside, about 0.43 |
| B. the law's own pull added to the cold share | about 0.30 |

## Not blind to
GOC1 and GOC2 in full, so one half of the graded number is known: S = +0.134 +- 0.095. **Not seen:** any ring mean of the clusters below; any pixel north of Dec +4. Earlier lanes read this map for other ends: GO1 (2026-11-10) stacked 102 light eRASS1 groups, of which at most 51 can be in set D; FR3 read total signals of some HSC clusters.

## Clusters
eRASS1 primary v3.2 with MGAS500 > 0, PCONT < 0.1, M500 > 0.5e14, z > 0.04, **theta500 > 1.5 arcmin**, and neither in GOC1's selection (z < 0.35, theta500 > 2.5 arcmin, Dec -61 to +3) nor in GOC2's (the same cuts, RA 310 to 52.5, Dec -70 to -42), whether or not they passed the pixel cuts there. **Graded: light and medium, M500 0.5 to 2.5e14.** Heavy, above 2.5e14: the like-for-like reference. Three sets, each cluster in one only:

| set | map | sky | graded | heavy | (before pixel cuts) |
|---|---|---|---|---|---|
| S | South Pole, SPT-3G D1 | RA 310 to 52.5, Dec -70 to -42 | 140 | 190 | distant or small |
| D | ACT DR6.02 | south of Dec +3, not in S | 788 | 1,041 | distant or small |
| N | ACT DR6.02, northern strip | Dec +3 to +22.5 | 374 | 377 | 312 of the graded as near and large as GOC1's |

Northern strip: rows 8041 to 10319 of `act-planck_dr6.02_nilc_ComptonY.fits`, NASA LAMBDA, bytes 1,389,487,680 to 1,783,298,879, 393,811,200 bytes, with Carl's go of 2026-12-22.

## Method: GOC2's, nothing new
Same filter on map and model pictures (azimuthal modes m <= 230 removed, squared-cosine rise to m = 290, on every ring of constant declination), ring edges 0, .25, .5, .75, 1, 1.25, 1.5, 1.85, 2.25, 2.75, 3.35, 4, 5, 6, 7, 8 R500, weights (P500 R500 theta500)^2 / rms^2, gas shells 0-.3-1-2-4 R500, neighbours' term, 1,000 resamplings of whole clusters, no zero level. Beams 1.4 arcmin (S) and 1.6 (ACT). Ring weights from empty places (4 per cluster on ACT, 8 on the South Pole map; same size, declination within 3 degrees) plus a 40 % scatter of every shell. Pixels: S as in GOC2's amendment A1; ACT more than 90 arcmin from blank areas, at least 90 % of every ring, ring not across RA 180. Concentration (Diemer-Joyce 2019) at the weighted mean mass and redshift of each set, graded and heavy apart.
- s_out = gas share of the shell 1 to 2 R500, a floor. X = X-ray gas share inside R500 (MGAS500 / 0.156 M500). **S = s_out - X.** R = s_out / X; RR = R graded over R heavy.
- Sets are joined by the inverse variance of s_out, X and the resamplings with the same weights.
- **The graded number: GOC2's South Pole sample as it stands, S, D and N joined.**

## Word, by GOC2's rule on the graded number
- **SHORT ONLY INSIDE**: S > 0 at 3 sigma or more, and RR > 1 at 2 sigma or more. The rise is there in data that did not give the idea.
- **SHORT OUTSIDE TOO**: S below 2 sigma, and s_out at least 2 sigma below 0.76. The rise is not borne out.
- else **UNDECIDED**, and no public data are left that could decide it.
- **NO POWER**, whatever comes out, if mocks on empty sky expect less than 2.5 sigma for S when the truth is 0.76, with GOC2's half as read. Settled and committed before any cluster is read, with the odds of each word for truths 0.76, 0.68, as inside, and 0.30.

**[FRAGILE]** if the word changes in any of: no gas share below zero; rings inside 0.5 R500 left out; filter from m = 300 to 360; concentration x 0.7 and x 1.4; true mass 0.75 and 1.1 of the catalogue's (X moves with it); turbulence bracket (Nelson et al. 2014); neighbours' term all the way in; last shell 2 to 6; equal weights; CTS500 above 50 (GOC2's half) and above the set's median (new sets); PCONT < 0.02; the 5 clusters of each set left out that raise S most; clusters more than 5 sigma off removed; **new, for small clusters: beam 5 % wider and 5 % narrower (new sets)**.
**[DISPUTED]** if the blind second program reads another word.

Printed, no word: each set alone; **the new clusters alone**; the odds A (0.76) against H (as inside), from s_out; light and medium apart; medium clusters distant against near (X-ray gas, weighed gas inside, gas outside), which bears on blown out against never let in, but with errors near 12 % against an expected 7 to 10 %, so without power; all clusters of all three tests together; baryons inside 2 R500 over a full share.

## Checks
1. The strip: rows join the old strip without a step; A401, A2029 and A2063, which are not in this catalogue, peak within 1 arcmin of their places.
2. Mocks: planted 0.76, as inside, and 0.30 come back within 0.05 in every set.
3. Small sizes: fake clusters with theta500 1.5 to 2.5 arcmin planted into the map's pixels at empty places come back within 0.05.
4. Empty places: s_in and s_out within 3 sigma of 0, each set and joined.
5. North-south against east-west halves of the rings, all new graded clusters: s_out within 2 sigma.
6. Clusters moved by 1 to 3 degrees: nothing within 3 sigma.
7. Sabotage: half of the fitted gas outside R500 taken out of the rings as filtered model pictures must remove SHORT ONLY INSIDE if it stands.
8. Blind second program, from this file alone: s_out and S within 1 sigma. My numbers are committed before it is read, under a message that does not show them.

## My guess
New clusters alone S = +0.24 +- 0.10; graded number +0.18 +- 0.07. SHORT ONLY INSIDE 35 %, UNDECIDED 45 %, SHORT OUTSIDE TOO 20 %.

## What it cannot tell
Gas blown out against gas never let in. Whether all of the missing gas is there. Form B against standard cosmology, which expects the same gas: clusters count neither for nor against form B, whatever the word.
