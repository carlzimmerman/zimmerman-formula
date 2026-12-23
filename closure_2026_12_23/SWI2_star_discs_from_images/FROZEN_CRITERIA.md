# SWI2 frozen criteria: does the law miss the edges of gas-rich discs once the star discs are measured?

Written 2026-12-23, committed alone, before any real speed is set beside a star disc from an image. **Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. The law is tested on ordinary matter ALONE.

## 1. Question

SWI1 let every galaxy weigh its own stars by its inner rotation and then forecast its edge with the law. The edge miss still went with gas share, but two ASSUMED errors made up most of the doubt: star sizes wrong in step with gas share, and stars lighter per light at the edge. Here both are measured on colour images.

## 2. What is known already, so this is not blind

SWI1 on the same galaxies: -0.045 +- 0.019 and -0.050 +- 0.019 dex of speed per factor ten in gas share (blind -0.047 and -0.052 +- 0.026). Seen in this lane, no real speed used: the star discs; made-up speeds; and that in the fresh sample the stars' pull at the edge against inside, as measured, leans against SWI1's assumed one by -0.063 +- 0.023 dex per factor ten in gas share. By the law that makes the slope smaller, by an amount not worked out.

## 3. Data

- SWI1's two samples and cuts: **SPARC** 119; **fresh** 164 (Apertif, WALLABY), of which those with a whole image, 163.
- g, r, z cutouts of the DESI Legacy Imaging Surveys DR9, 256 x 256 pixels, twice the 26 mag diameter wide: `_external_data/swi2/NNN.fits`, NNN = row of `swi2_targets.csv` counted from 0 (232 galaxies: all fresh, 68 of SPARC).

## 4. Star discs

- Ellipses of the atlas's place, angle and axis ratio; sky from outside; stars and neighbours left out; Galactic dust taken off (3.214, 2.165, 1.211 times E(B-V)).
- **Fresh:** surface density of stars = r light times 10^(0.755 (g - r)) ring by ring (GSH1's colour slope). V^2 of that thin disc at the rings of the curve. Its total is free, so only its shape counts.
- **SPARC:** its own infrared disc (3.6 micron), times the change made by a star mass per light of 10^(0.2 (g - r)) where there is an image.
- Star size, where it enters a fit: half-mass axis of the measured disc over 1.678 (fresh), SPARC's disc length.

## 5. Measure

As SWI1: rings from one disc length (SWI1's list of rings, kept) to half the last radius weigh the stars with the law true, one factor per galaxy, even odds from -0.8 to +0.8 dex, ring error its own and 0.03 dex. Edge miss y = log speed of the last ring less the forecast averaged over the star factors. **Slope b** of y on GSH1's gas share x: robust, own level per 0.5 dex of mass, one slope with mass; **bs** the same with log star size in the fit. False trend from 40 made-up samples with the law true, taken off.

**Errors:** 300 redraws; and shifts that move both samples together: colour slope 1.155 for 0.755 (and 0.4 for 0.2 at 3.6 micron); sky up by its own error; stars at the edge lighter by 0.03 dex beyond what colour says; gas +0.04 dex; distances +0.03 dex; ring error 0.05; and for fresh the change of the slope when images replace infrared discs on the 68 SPARC galaxies, or its error if larger. Joined with weights one over error squared; a shared shift moves both.

h = slope expected if halos are tied to star mass: mean of made-up samples with lensing and Moster halos.

## 6. Words, joined, per footing

- **THE LAW BREAKS ON MEASURED STAR DISCS:** b at least 3 errors below zero, bs at least 2, and both samples below zero.
- **THE LAW IS STRAINED:** b at least 2 errors below zero, not BREAKS.
- **THE LAW HOLDS:** b within 2 errors of zero and more than 2 errors above h.
- **CANNOT TELL:** anything else.

FRAGILE if a row gives another word (rows named).

**Power, worked out beforehand on made-up speeds with this error list (`swi2.py power`):** joined error 0.014, h = -0.041. If the law is true: HOLDS 76 per cent, STRAINED 2, CANNOT TELL 22. If halos are tied to stars: BREAKS 40 to 43, STRAINED 41, CANNOT TELL 15 to 18, HOLDS 1.

## 7. Rows

t1 colour slope 1.5 (0.4 at 3.6 micron); t2 star discs from z light; t3 light alone, colours ignored; t4 all rings up to half the last radius weigh; t5 last ring but one as the edge; t6 above 10^10.25; t7 below; t8 mass steps 0.25; t9 gas share and mass from the weighed stars; t10 at least three weighing rings; t11 SPARC with images in place of infrared, only galaxies with one; t12 without star factors beyond 0.5 dex; t13 fresh: Apertif alone; t14 without galaxies whose total light is off the atlas by 0.2 mag.

## 8. Controls, canonical, 40 made-up samples each

1 law true: |mean| below 0.010. 2 law true and star masses wrong by 0.35 dex per factor ten: listed stars lean by -0.04 or more, weighed inside |mean| below 0.015. 3 gas without extra pull: at least 0.045 below zero. If one fails in a sample, the lane gives CANNOT TELL. 4 `mutate`: gas shares shuffled among galaxies of like mass: slope within 3 errors of zero, exit 1; if not, no word.

## 9. Second program

Another agent, from this page and the data, own photometry of the same images and own code. If the words differ, the milder stands, in the order BREAKS, STRAINED, CANNOT TELL and HOLDS, CANNOT TELL.

## 10. What the endings mean

- **BREAKS / STRAINED:** star masses, star sizes and colour gradients are not why the law on ordinary matter alone misses the edges of gas-rich discs. It does not say what the extra pull is. Halos tied to star mass expect this sign, so do other things that remember how a disc was made; no proof of either, and none of form B's cold part.
- **HOLDS:** SWI1's and GSH1 A2's trend was made by star sizes. GSH1's line widths would still have to be explained.
- **CANNOT TELL:** as before, and this lane is not run again on the same galaxies.
- No ending moves a gate. That is Carl's decision.
