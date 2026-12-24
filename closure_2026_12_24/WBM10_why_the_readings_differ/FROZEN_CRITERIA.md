# WBM10 frozen criteria: why do the two readings of the same wide pairs disagree?

Written 2026-12-24, committed alone before any real speed was read in this lane. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled.
**Not new evidence:** the 20,472 pairs of WBM2 to WBM9 and the 25,843 close pairs of WBJ6. Form B predicts Newton for wide pairs, so Newton is no win for it. "The law" is the form without that screening.

## What is known

The frozen fit gives a share of the boost of 0.14 / 0.14 (canonical / alt), the comparison with the 3 nearest strong partners 0.66 / 0.57 (WBM5), 0.58 / 0.52 with the colour tails balanced (WBM9). The gap is about 3 errors of made-up skies. It shrinks with more partners. Colour alone, or any other single property, is not the reason.
Both readings use the same weak pairs (gN < a0). They differ in what these are set against. **So the strong pairs (gN > 4 a0) that serve as nearest partners must be slower, against their own Newton skies, than the strong pairs as a whole.** That much follows from the numbers seen; the question is why.

- **KIND:** pairs of that kind (brightness, colour, distance, error of motion, image quality) are slow everywhere, because our masses or hidden stars go wrong with kind. Then the matched comparison is right to take them, and the fit is wrong.
- **CHANCE:** the few strong pairs that happen to serve as partners are slow by luck. Then other pairs of the same kind are not, and the comparison with few partners should not be quoted.

## The test: other pairs of the same kind

The matched reading never used the **middle pairs** (gN from 1 to 4 a0, the same wide lists: 2,108 near and 3,340 far on canonical) or, in its main form, the **close pairs** (0.3 to 2 thousand au: 14,899 and 10,944). In each pool, near and far apart, three sets of weights are made from photometry only:

- **mix:** the pool balanced to the mean properties, their squares and the colour tails of all strong pairs, so that every pool starts from the same mix of kinds;
- **all:** the pool balanced to the weak pairs (means and colour tails), every pair used;
- **near:** the 3 nearest of the pool to each weak pair, balanced likewise.

r = ln speed minus ln of the middle speed of that same pair over WBM5's 256 Newton skies. L(set) = weighted middle of r. Contrasts: **first part** L(all) - L(mix); **second part** L(near) - L(all); **whole** L(near) - L(mix). In the strong pairs the mix is simply all of them.
Middle and close pairs are put together with the inverse squares of their sky scatters, then near and far with the weights of the matched reading; divided by the law's effect on that reading, so that all is in shares. Slow partners raise the matched share, so numbers are quoted as minus the contrast.
Errors: scatter over the 256 Newton skies, or over 300 resamplings (one random weight for each pair) if larger.

**Words**, for each part and for the whole, both footings needed. T = the contrast in the strong pairs, I = in the other pairs:

- **KIND:** I is 2 or more errors from 0, with the sign of T, and within 2 errors (of the difference) of T.
- **CHANCE:** I is within 2 errors of 0 and 2 or more from T.
- **CANNOT TELL:** anything else. If middle and close pairs differ by more than 2.5 errors, the word is CANNOT TELL.

The lane word is that of the whole. **FRAGILE** if a row gives another one: middle pairs alone; close pairs alone; near alone; far alone; skies with the published orbit shapes; skies without hidden stars; masses corrected for colour and brightness (WBM9); partners not balanced (as WBM5).

## The walk (shown first, no vote)

From the fit to the matched comparison, one change at a time, each with its share and with the change and its error over the same skies: (1) the frozen fit; (2) the fit without the middle pairs; (3) middle speed of the weak over that of all strong pairs; (4) the strong pairs balanced to the weak ones; (5) 10 nearest; (6) 3 nearest, balanced; (7) 3 nearest as in WBM5.
If more than half of the gap opens in steps 1 to 3, the test above does not answer the question, and that is said first.

## A reading that uses all of it

If the three pools agree about the whole contrast (chi2 below 9.2 for 2, each zone), it is their weighted mean, and the weak pairs are read against: middle of all strong pairs plus that mean contrast. Its share, errors and word (rules of WBM5, registered systematic errors in) are given as **the joined reading**. It is one more reading of the same pairs, not a new vote. If the pools do not agree it is not formed.
Consequence laid down now: with KIND the joined reading is the one to quote; with CHANCE the joined reading beside the fit; with CANNOT TELL all three, as before.

## Checks before any real speed

- **C1 nothing planted:** on the 64 "known" skies of WBM5 the contrasts are 0 within 2.5 errors of the mean, and I falls beyond 2 errors in under 10 per cent of them.
- **C2 a kind that is planted comes back in every pool:** speeds changed by five smooth functions of kind (in turn: fainter star's brightness squared; colour times brightness; distance times error of motion; image quality squared; a bump around the weak pairs' own middle kind, 1.5 spreads wide), each scaled to the size of the gap. The other pairs give back what the strong ones give within 0.25 of it. **A function that fails is named, and the word KIND or CHANCE then holds only for the others.** If two or more fail, no word.
- **C3 balancing:** largest miss below 0.001; effective number of pairs above 400 in every set.
- **C4 the joined reading** gives 0 and 1 on the known skies of Newton and of the law within 2.5 errors of the mean.

## My guess

Part KIND, part luck: I about half of T. Word CANNOT TELL or KIND.

Seen before writing: numbers, scatters and effective numbers on made-up skies (`wbm10_power.out`), no speed. All readings of WBM5 to WBM9 were seen, among them the strong pairs' slopes with colour and brightness in the wide and the close lists.
