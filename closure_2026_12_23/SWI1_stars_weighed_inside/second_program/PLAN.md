# SWI1, blind second program: choices fixed before any real edge miss

Written 2026-12-23, before this program set any real edge speed beside a forecast. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled.

Read so far: FROZEN_CRITERIA.md, GSH1's programs and RESULT_A2.md, GSP2's RESULT.md. Nothing else of this lane. From gsh1_edge.py only the builders of the galaxies, a0, the exponential disc and the halo formula are used. Layout (numbers of rings, spread of gas share) was printed; no edge miss.

## Choices the rules leave open

1. **Grid:** 41 star factors, u = -0.8 to 0.8 dex. Fit inside: chi squared of log speed over the weighing rings, ring error = its own (eV / V / ln 10) and 0.03 dex in squares, rings independent. Weight exp(-chi2 / 2). y = weighted mean of log V(last) - log forecast.
2. **Forecast:** V^2 = law(s stars + f gas) + (1 - f) gas. b and V^2 never below 1 (km/s)^2.
3. **Slope:** Huber fit (1.5 times the scaled middle deviation, up to 30 rounds), galaxies weigh alike, own level per 0.5 dex of mass from 10^9, one slope with mass. A step with fewer than 5 galaxies joins its neighbour nearer the middle. With size: log10 of the listed disc length as one more column. The word "robust" on the page allows other choices; this is mine.
4. **Made-up samples.** The listed values stay; the truth behind them is drawn looking at ALL columns of the fit (star mass, gas mass, disc length), which is the fault GSP2 warned of. Errors: star mass 0.15 dex (fresh), 0.12 (SPARC); gas 0.05; distance 0.07 (fresh), 0.05 (SPARC), moving star mass, gas, size, radii and V^2 together; star size 0.08 (fresh), 0 (SPARC). Listed (star, gas, length) taken as one Gaussian cloud; the errors are drawn given the listed values. Speeds: each ring its own error (at most 0.2 V) and 0.03 dex; a tilt error of 0.03 dex shared by all rings; a slow drift of 0.03 dex from a quarter of the last radius to the edge.
5. **False trend:** mean slope of 40 such samples with the law true, per sample, footing, row, and fit with or without size. For f: worlds in which that f is true, analysed with that f, on the grid f = -1, -0.5, 0, 0.5, 1, 1.5, 2; taken off at each f; between them straight lines.
6. **f** = where the corrected slope crosses zero, the crossing nearest to 0.5; no crossing: the end of the grid with the smaller slope.
7. **Errors.** Chance: 300 redraws. Shifts on the real slope (or f), galaxies, mass steps, gas shares and ring choice kept: gas V^2 +0.04 dex; star V^2 from a length +0.05 dex (fresh); radii, star and gas V^2 for distance +0.03 dex; ring error 0.05 for 0.03, with its own false trend; stars' V^2 at the last ring -0.10 dex; false trend with true sizes = listed x 10^(0.10 x), less the false trend without, same random numbers (SPARC: its own star curve stretched). For slope and f, all in squares.
8. **Joined:** weights one over error squared from each sample's full error. Chance parts add in squares; a shift shared by both moves both, so its parts add with weights before squaring. f joined = weighted mean of the two f. Printed as checks: the plain rule (samples independent), and the crossing of the joined slope.
9. **Halos (first word):** made-up samples with Moster and lensing halos on the true star mass (scatter 0.15 dex in halo mass, 0.11 in concentration), weighed and corrected like the real ones; the mean of the two. b must lie more than 2 errors above it for COULD SAVE.
10. **Control 2:** true stars = listed x 10^(-0.35 x): heavier in gas-poor discs, the sign that would mend GSH1's edge. "Must lean by at least -0.04" with listed stars is read before the false trend is taken off; the other reading is printed.
11. **Control 4 (mutate):** gas shares shuffled within the mass steps, real misses kept, no false trend taken off. One shuffle with a fixed seed decides, per sample and footing; 200 more printed. It ends with exit code 1.
12. **Rows:** s1 rings up to half the last radius with no inner limit. s2 one to three disc lengths, not beyond the last radius / 1.5. s3 first weighing ring dropped; galaxies left with none are out. s4 last ring removed, then the main rule with the new last ring. s5 even odds times a Gaussian of 0.2 dex round the light's value. s6, s7, s8 as written. s9 star mass = listed x 10^(mean factor); mass and gas share made again from it, for made-up samples too; mass cut not made again. s10, s11 as written (s11: mean factor; for made-up samples the galaxies stay the same as in the real one). Every row has its own false trend, halos, errors and f.
13. **Words** follow section 5 word for word. A row counts for FRAGILE if the first or the second word of both joined differs from the main one. The words of single samples are printed too.
14. **Not done:** age against edge miss (section 10): it needs GSP2's match, which is outside what this program was given.

## Order

`python3 -B blind.py controls` (made-up speeds only), then `main`, `mutate`, `rows`, then `attack` (after the fact).

## Doubts about the rules, written before the numbers

- a. "Listed star masses enter only" in x is not quite true: the range of -0.8 to 0.8 dex is centred on the listed mass, so where the inside does not weigh the stars the light comes back in. I print how much narrower the inside makes the star factor than even odds (0.47 dex), by thirds of gas share.
- b. Gas masses stand in x and in the forecast. A random gas error makes a false negative slope. The false trend holds this for 0.05 dex; 0.10 is tried in the attacks.
- c. f = 0 and a halo tied to star mass both say that the extra pull follows the stars. I put halo worlds through f to see which second word they give.

Added before any real speed: a control that fails in one sample makes the joined word CANNOT TELL too, since the joined word leans on both.
