# SWI1 frozen criteria: can wrong star masses save the law from the gas-share trend?

Written 2026-12-23, committed alone, before any real edge speed is set beside a forecast made this way. **Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. The law is tested on ordinary matter ALONE.

## 1. Question

GSH1: at equal ordinary mass, gas-rich discs turn slower than the law says. GSP2 left one way out open: star masses could be wrong in step with gas share. Here no galaxy's star mass is taken from its light. **Each galaxy weighs its own stars by its inner rotation, with the law true; then the law has to forecast its edge.** Second question: how much of the gas does the extra pull count?

## 2. What is known already, so this is not blind

GSH1's addendum A2 on the same galaxies with star masses from light: edge minus inside goes with gas share by -0.072 +- 0.021 (164 fresh ones) and -0.050 +- 0.014 (SPARC). Heavier stars in gas-poor discs mended the edge and spoiled the inside. Its word was FRAGILE because random star-mass errors fake a part, and because disc size takes much of the fresh slope away. Seen in this lane so far: made-up speeds only (`swi1.py plan`).

## 3. Galaxies

The two samples of GSH1 A2, built by its own programs with its own cuts (`gsh1_edge.prep`): **SPARC**, 119 (3.6 micron light, measured curves); **fresh**, 164 (Apertif 132, WALLABY 32). Ordinary mass above 10^9. Never pooled before each has its slope.

## 4. Measure

- Law: V^2 = [b + root(b^2 + 4 a0 r b)] / 2, b = stars' plus gas's own V^2 (without extra pull). Stars' part times one free factor per galaxy, even odds in the logarithm from -0.8 to +0.8 dex.
- **Rings that weigh the stars:** from one disc length to half the last radius (GSH1's "inside"). Error of a ring: its own and 0.03 dex, added in squares.
- **Edge miss y:** log speed of the last ring less the forecast, averaged over the star factors by how well they fit inside.
- **Slope b** of y on gas share x (GSH1's, from listed masses): robust, own level per 0.5 dex of mass, one slope with mass. Listed star masses enter only here.
- False trend: mean of 40 made-up samples with the law true, taken off, per sample and footing.
- **Gas weight f:** V^2 = law(stars + f gas) + (1 - f) gas; f is where the slope is zero. f = 1: the law. f = 0: gas brings its own weight and no extra pull.
- Errors: 300 redraws of galaxies; and one by one, in squares: gas masses +0.04 dex, star sizes +0.05 dex (fresh), distances +0.03 dex, ring error 0.05 for 0.03, stars at the edge lighter by 0.10 dex per light than inside, and the false trend when star sizes are wrong by 0.10 dex per factor ten in gas share.

## 5. Words, for each sample and for both joined (weights one over error squared), per footing

First word:
- **STAR MASSES DO NOT SAVE THE LAW**: b at least 3 errors below zero, and at least 2 with star size in the fit.
- **STAR MASSES COULD SAVE THE LAW**: b within 2 errors of zero and more than 2 errors above the mean of made-up samples with halos tied to star mass (Moster, lensing).
- **CANNOT TELL**: anything else.

The lane word is the word of both joined. STAR MASSES DO NOT SAVE THE LAW also asks that each sample alone lies at least 1.5 errors below zero; if not, CANNOT TELL.

Second word, from f of both joined and its error:
- **THE EXTRA PULL DOES NOT COUNT THE GAS**: 0 within 2 errors, 1 not. **COUNTS PART OF IT**: neither 0 nor 1 within 2. **COUNTS ALL OF IT**: 1 within 2 errors, 0 not. **CANNOT TELL**: both within.

FRAGILE if a row gives another word (rows named).

## 6. Rows

s1 all rings up to half the last radius; s2 rings from one to three disc lengths; s3 without the first ring that weighs; s4 last ring but one as the edge; s5 star factor held to the light within 0.2 dex; s6 above 10^10.25; s7 below; s8 mass steps of 0.25; s9 gas share and mass from the weighed stars; s10 at least three weighing rings; s11 without galaxies whose star factor lies beyond 0.5 dex.

## 7. Controls, 40 made-up samples each, other seeds, canonical

1. Law true: after the false trend |mean| below 0.010.
2. Law true, star masses wrong by 0.35 dex per factor ten in gas share: with listed stars the edge must lean by at least -0.04; weighed inside, after the false trend, |mean| below 0.015.
3. Gas without extra pull: mean at least 0.045 below zero, f within 0.15 of 0.
4. `mutate`: real speeds, gas shares shuffled among galaxies of like mass: the slope must be within 3 errors of zero; exit 1.

If 1, 2 or 3 fails in a sample, that sample gives CANNOT TELL. If `mutate` fails the lane gives no word.

## 8. Second program

Another agent, from this page and the data alone, own code. It does not read this lane's programs or results. If the words differ, the milder stands (nearer CANNOT TELL).

## 9. What the endings mean

- **DO NOT SAVE:** wrong star masses, of any size and any tie to age, colour or gas, are not the reason why the law on ordinary matter alone misses the edges. What stays open: speeds of rings that do not show the pull (warps, streams), sizes, the way from the formula to a full disc. It does not say what supplies the extra pull. Halos tied to star mass expect the same sign, so it is **no proof of them, nor of form B's cold part**.
- **COULD SAVE:** GSH1's miss may be star masses.
- **DOES NOT COUNT THE GAS** describes ordinary discs. OGW1 found that ultra-diffuse galaxies and tidal dwarfs lie below even f = 0, so f is not a new law and may not be offered as one.
- No ending moves a gate. That is Carl's decision.

## 10. Printed, no word

The level of the edge miss; its spread against the made-up one; the star factors asked for; Moster and lensing halos put through the same slope; for the fresh galaxies with a spectrum (GSP2's match), whether age still goes with the edge miss when star masses are free.
