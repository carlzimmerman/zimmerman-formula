# WBJ3 frozen criteria: how many of our wide pairs hide a third star, read from their own speeds?

Written 2026-12-23, committed alone, before any program of this lane. **Information only: adopts nothing, moves no gate word, changes no registered label.** kappa = 1/2, 5.41 and L* are FITTED (the mass scale below is another quantity). Canonical and alt are never pooled.

## 1. Question

WBJ1's word hangs on the share of pairs with a hidden third star, taken from a paper (0.179). A bound Newtonian pair cannot look faster than 1.41 times its circular speed (the law's boost lifts that to about 1.64). A hidden star makes some pairs faster still. So the whole spread of speeds, not its middle alone, tells the share and the boost apart. What share do our pairs give, and which sky then fits?

**Seen before:** all medians; the counts above 1.41 (157 of 7,416 in U, 380 of 13,111 in R; UNB1 and this evening); DR4JM1's joint fit on U with another model (boost at the registered size disfavoured, fit poor). Not seen: any fit of this lane's model.

## 2. Model

Pairs and values: WBJ1's corrected catalogues U and R. Drawn pairs: WBJ1's skies with the builder's cut on fast pairs (WBJ1, `ADDENDUM_A.md`), kept as orbital motion, noise and hidden-star kick apart, so that one set of draws serves every model. Eight bins of acceleration (the pipeline's), 19 bins of scaled speed from 0 to 6, multinomial likelihood per acceleration bin. Three kinds of pair: clean; with a hidden star of the published population (TRIP1; share f); unrelated (even in velocity space up to the cut, share c, growing as separation^1.6). Free for each sample: f, c, the mass scale (all speeds times one factor), the slope of the eccentricities e^alpha (0 to 2.5), and the boost A (0 Newton, 1 the registered shape at its lower band edge, -1 to 2 allowed).

## 3. Numbers and words

f of each sample, with A free, from the likelihood profile. For the boost: errors = profile, with WBJ1's registered systematic errors divided by the boost's size, added as in WBJ1; U and R joined as in WBJ1. z_N = A over its error, z_B = (A - 1) over it. **Words and lines are WBJ1's:** NEWTON SIDE, BOOST SIDE, LEANS NEWTON, LEANS BOOST, NEITHER, CANNOT TELL, THE SAMPLES DISAGREE.
**Does the model describe the pairs?** p from 200 made-up samples of the best fit, each fitted again. p below 0.01 in a voting sample: the word is NO FIT, and all numbers are information only.
**Voting rows** (another word makes it FRAGILE): eccentricities thermal; kicks times 0.7; kicks times 1.4; share free apart in the two fastest-accelerated bins; no unrelated pairs; pairs above 1.41 left out; no parallax correction.

## 4. Checks (a fail means NO WORD)

- K1: 24 full skies with share 0.179 and no boost, and 24 with the boost, made the long way (WBJ1's program with the cut), read as data: mean A within 0.15 of the truth, mean f within 0.04, scatter of A over its quoted error between 0.7 and 1.4.
- K2: the engine's median speeds agree with the long way's within 1.5 per cent in every acceleration bin, without and with hidden stars, without and with the boost.

## 5. My guess

f near 0.10 in both; A about 0.4 +- 0.3; CANNOT TELL (0.4), LEANS NEWTON (0.3), NO FIT (0.3).
