# WBM3 result: very wide orbits are rarer than we assumed; with their measured number the pairs still FAVOUR NEWTON, FRAGILE

2026-12-23. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never
pooled. Rules: `FROZEN_CRITERIA.md`, committed alone first; the measured law was committed before any sky was made with it.

## Why it matters

If very wide orbits are rare, a pair seen far apart is more often a smaller orbit near its far point, where it moves slowly. Newton then expects slower wide pairs, and whatever speed they do have looks more like a
boost. All our earlier skies assumed one law, a^-1.6. [WBM2](../WBM2_every_repair_at_once/RESULT.md) showed that a wrong guess here could turn the answer.

## The law of orbit sizes, from positions alone

27,800 pairs of the pair finder, 2 to 30 thousand au, with the cuts on chance pairs and on errors undone. Number of orbits as a^-x:

| | below 5 thousand au | 5 to 15 | above 15 |
|---|---|---|---|
| **near and far together** | **1.50 +- 0.05** | **1.78 +- 0.07** | **2.13 +- 0.19** |
| near / far alone | 1.60 / 1.41 | 1.72 / 1.85 | 2.43 / 1.93 |
| out to 60 thousand au | 1.48 | 1.83 | 1.98 +- 0.08 |
| used before | 1.6 | 1.6 | 1.6 |

chi2 13.4 for 16. An outside draft on the same data has 1.40, 1.60 and 1.80 at 0.8, 3 and 12 thousand au. Chance pairs hardly matter below 30 thousand au (at most 1.4 per cent). Counted a
second way, from parallaxes, they agree with that in 21 of 22 bins; the one that does not (near, 18 to 24 thousand au, 2.1 errors) is left out, as the rules say.

## The pairs again, with this law

| orbit sizes | orbit shapes | canonical, errors from Newton / law | alt | word |
|---|---|---|---|---|
| **measured** | **measured** | **+0.5 / -3.5** | **+0.7 / -4.0** | **FAVOURS NEWTON** |
| one error steeper | measured | +0.8 / -3.0 | +0.9 / -3.3 | LEANS NEWTON |
| measured | published by others | +2.1 / -1.6 | +2.2 / -2.2 | CANNOT TELL |
| one error steeper | published by others | +2.5 / -1.3 | +2.6 / -1.8 | LEANS TO THE BOOST |

In units of the law's boost the pairs show 0.13 +- 0.25 on canonical and 0.14 +- 0.21 on alt (0 is Newton, 1 the law).

**Everything now hangs on the shapes of the widest orbits.** With the ones we measure it is Newton. With the weaker trend published from DR3 nothing can be said. Our directions
speak against the published trend (chi2 40.5 for 16 bins against 12.6), but it is one method on one set of pairs. A fresh measurement of these shapes by others would settle more than any new
reading of speeds.

## Do hidden stars fake the shapes? (afterwards, no vote)

They blur directions too, most in wide pairs. So for each kind of hidden star the shapes were read again with that kind in the made-up pairs, and the speeds after that.

| hidden stars | alpha at 0.6, 2.5, 8, 20 thousand au | word |
|---|---|---|
| in 0.179 of the pairs | 1.39, 1.54, 1.02, 0.90 | FAVOURS NEWTON |
| none | 1.39, 1.51, 1.02, 0.89 | LEANS NEWTON |
| in 0.373 | 1.40, 1.60, 0.99, 0.88 | FAVOURS NEWTON |
| only slow ones | 1.41, 1.61, 1.02, 0.88 | FAVOURS NEWTON |

The shapes do not move, whatever the hidden stars. The law stays 2.9 to 4.4 errors away.

## Checks and changes

Planted laws (1.6, 1.6, 1.6 and 1.4, 1.8, 2.4) come back within 0.03. One mistake was made and is written in `DEPARTURES.md`: the first count wiped out all pairs beyond 30 thousand au, seen
before any law was fitted. The skies still use orbits up to 60 thousand au only.

Guess beforehand: 1.5, 1.7, 1.9, and the word stays. Right, a little too flat at the end.

Files: `wbm3.py` (count, fit, sky), `wbm3_after.py` (hidden stars), each with its output.
