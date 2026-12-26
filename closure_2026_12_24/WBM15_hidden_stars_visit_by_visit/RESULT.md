# WBM15: visit by visit, fast wide pairs bend eight to ten times as often as slow ones, short of our own strict line; how many of the fast pairs hidden stars explain cannot be told

2026-12-24. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled (numbers as canonical / alt). Form B predicts Newton for wide pairs, so neither Newton nor hidden stars is a win for it. The same pairs as WBM2 to WBM14, but new data on them: every single visit of Gaia. Rules: [FROZEN_CRITERIA.md](FROZEN_CRITERIA.md), committed alone as 9798352e86 before any position was read. What went differently: [DEPARTURES.md](DEPARTURES.md).

## Short answer

A star with a hidden companion runs on a bent path. We looked for bends in 14,211 stars, both stars of 7,105 near pairs, 49 to 128 visits each.
**Of 266 fast pairs 32 bend (12.0 per cent), of their slow twins 1.2 per cent.** That is 5.4 errors at the main line. Most of these bends are real: one found in half of a fast star's visits shows at 0.75 +- 0.08 of its size in the other half.
**By the letter of our rules the word is still CANNOT TELL,** because a side check failed (two stars of a pair share a little measuring error) and then a stricter line counts, where the excess is 3.0 errors and the rules asked for 4. A second program, written blind, finds the same: 11.3 against 1.4 per cent, 5.0 errors, and 3.3 at the stricter line.
**How much of the fast pairs hidden stars explain cannot be told.** 88 per cent of the fast pairs show no bend. Most strongly bending stars were gone from our catalogue before we looked, through Gaia's own lists and our cut on image quality, and how that happened decides the answer. The two programs give 0.38 +- 0.10 and 0.53 +- 0.13 of the excess.

| Part | Question | Joint word | First program | Second program |
|---|---|---|---|---|
| A | How many pairs bend, against the record's mix of hidden stars? | **CANNOT TELL**, the programs differ | FEWER, F = 0.33 +- 0.15; stricter line 0.18 +- 0.08 | AS MANY, 0.72 +- 0.23; stricter line FEWER, 0.40 +- 0.18 |
| B | Do the fast pairs bend? | **CANNOT TELL** by the letter, in both; SEEN at the main line, in both | excess 0.108 +- 0.020; stricter line 0.039 +- 0.013 | 0.099 +- 0.020; stricter line 0.043 +- 0.013 |
| B | How much of the excess of fast pairs is that? | **HOW MUCH CANNOT BE TOLD**, in both | H = 0.38 +- 0.10 | 0.53 +- 0.13 |

FRAGILE: five of nine rows change a word here, four in the second program.

## The gates

| gate | result |
|---|---|
| G1 our straight paths give Gaia's own motions | PASS: middle difference 0.07 of an error |
| G2 noise factors 0.81 to 1.12; chance 0.0033 a star | PASS |
| G3 the two stars of a pair do not bend alike | **FAIL**: 0.048 +- 0.009. Afterwards: shared errors of the same visits, not a lasting false bend (0.008 +- 0.006 across halves) |
| G4 bends foretell the change of motion DR3 to DR4 | PASS: 1.01 +- 0.03. A weak gate, see departure 2 |

**The better check (afterwards, no vote).** Choose bends on one half of a star's visits, read them on the other half (0 = chance, near 1 = real):

| one half shows a D of | stars of fast pairs | stars of slow pairs |
|---|---|---|
| over 13.8 | **0.75 +- 0.08** (31 cases) | 0.27 +- 0.07 (57) |
| 9.2 to 13.8 | 0.14 +- 0.07 | 0.08 +- 0.02 |
| below 2 | 0.08 +- 0.05 | 0.02 +- 0.01 |

## A. How many bend?

| D | 13.8 to 20 | to 30 | to 50 | to 100 | to 200 | more |
|---|---|---|---|---|---|---|
| **pairs seen**, first / second program | 67 / 72 | 21 / 19 | 10 / 7 | 8 / 8 | 4 / 4 | 1 / 1 |
| by chance, first / second | 40 / 30 | 6 / 2 | 0.5 / 0.1 | 0 | 0 | 0 |
| record's mix without Gaia's lists, first / second | 72 / 66 | 68 / 47 | 84 / 56 | 98 / 67 | 89 / 24 | 200 / 0.6 |

- **The two programs see the same bends.** They differ in what they set against them, so A has no word.
- **Chance.** Turned signs, taken as they are, make 46 pairs over the line; the second program matched the noise better and gets 32. On its own made-up skies the first recipe gives 0.76 where the truth is 1, so the first program's F is too low.
- **Strong bends.** In the first program's skies Gaia's image number (RUWE, cut at 1.4) climbs too little with the bend: 1.06 at D of 50 to 100, where the real stars have 1.21 (`wbm15_ruwe_check.out`). So those skies keep strong bends that our own cut takes out. The second program tied RUWE to the real misfit. Its row is the better one.
- What is left falls faster than any mix: Gaia's lists had taken bending stars out (cut 12, 482 pairs; 560 before the correction, departure 11). How many hidden stars there are in the sky does not follow from this.

## B. Do the fast pairs bend?

| speed over circular | below 0.4 | 0.4 to 0.8 | 0.8 to 1.0 | 1.0 to 1.2 | 1.2 to 1.6 | above 1.6 |
|---|---|---|---|---|---|---|
| pairs | 2,284 | 3,230 | 906 | 419 | 183 | 83 |
| share that bends | 0.007 | 0.011 | 0.018 | 0.029 | **0.093** | **0.181** |

(about 0.007 of each is chance)

| row | fast bend | twins bend | excess | words |
|---|---|---|---|---|
| **main** | 0.120 | 0.012 | **0.108 +- 0.020** | SEEN / CANNOT BE TOLD |
| firm bends | 0.098 | 0.009 | 0.088 +- 0.018 | SEEN / **A PART** |
| line at 20 | 0.056 | 0.007 | 0.050 +- 0.014 | **CANNOT TELL** / CANNOT BE TOLD |
| **line at 20.7 (gate 3 asks for it)** | 0.045 | 0.007 | 0.039 +- 0.013 | **CANNOT TELL** / CANNOT BE TOLD |
| change of bend also counted | 0.139 | 0.016 | 0.123 +- 0.022 | same |
| fast from 1.4 | 0.160 | 0.013 | 0.147 +- 0.030 | same |
| both RUWE below 1.1 | 0.068 | 0.009 | 0.059 +- 0.019 | **CANNOT TELL** / CANNOT BE TOLD |
| both brighter than 15 | 0.067 | 0.004 | 0.062 +- 0.032 | **NOT SEEN** / CANNOT BE TOLD (4 pairs of 60) |
| no two-peaked or blended visit, partner beyond 5 arcsec | 0.116 | 0.010 | 0.106 +- 0.021 | same |
| twins from all pairs below 1.0 | 0.120 | 0.013 | 0.107 +- 0.021 | same |

- The excess is above zero in every row.
- **Of the pairs that truly bend, 0.47 +- 0.09 are fast.** The rules hoped this would tell slow hidden orbits (0.48) from the record's mix (0.26). It does not: in the second program's better skies they foretell 0.46 and 0.41.
- **Could hidden stars make most of the fast pairs?** In the second program's skies, with its fitted cut, the record's mix leaves 268 fast pairs, 53 of them bending; slow orbits alone leave 222, 38 of them bending. There are 266, and it sees 30 bend. So the mix makes enough fast pairs but almost twice the bends. Slow orbits come nearer on the bends and fall short on the pairs. Neither is shown.
- Of the pairs taken out only for a bent path, 0.36 were fast (59 pairs), against 0.04 in the catalogue.

## C. The fast pairs without any sign

103 fast pairs had no sign of a hidden star in WBM6. Five of them bend (0.049, clean twins 0.010; excess 0.039 +- 0.022). **98 are left with no sign at all; Newton makes 19, the law 49 / 57.** The pairs that did have a sign bend in 0.166.

## D. The boost without the bending pairs (no vote)

Leaving out the bending pairs moves the weak pairs' reading by -0.08 / -0.07 of the law's boost (as many at random: +- 0.04 / 0.05). As foretold: too little to matter.

## The second program

Written from the rules alone, with its own reader, finder, twins and made-up skies: [RESULT_SECOND.md](second_program/RESULT_SECOND.md). It saw no result of the first.

| | first | second |
|---|---|---|
| G3, the two stars of a pair bend alike | 0.048 +- 0.009, FAILS | 0.041 +- 0.011, FAILS |
| pairs that bend / firmly | 111 / - | 111 / 90 |
| fast pairs that bend, twins | 0.120, 0.012 | 0.113, 0.014 |
| excess at the main / stricter line, in errors | 5.4 / 3.0 | 5.0 / 3.3 |
| H | 0.38 +- 0.10 | 0.53 +- 0.13 |
| clean fast pairs that bend | 0.049 | 0.039 |
| fast pairs with no sign at all | 98 | 99 |
| the boost without bending pairs | -0.08 / -0.07 | -0.09 / -0.05 |

They agree on everything read from the stars. They differ in A, for the two reasons given there.

## What this means

- Fast pairs and bent paths go together. Two programs see it, for the first time here in the paths themselves and not in indirect signs. By our own strict line it is not yet proven.
- It is not shown that hidden stars make **most** fast pairs. Nor is it shown that they do not.
- The wide pairs still do not choose between Newton and the boost.

## What would settle it

The control stars: those Gaia's lists took out, and 20,000 field stars. They show how the lists cut, which H hangs on, and how often noise alone bends a path, on which the two programs disagree. 25,566 stars, about 4.6 GB to fetch, about 2 GB kept. The fetch stopped on 9 December at its own disk rule. Such a reading needs its own rules.

## Files

`wbm15_split.py` (locks the positions away), `wbm15_geo.py`, `wbm15_sky.py`, `wbm15_plan.py` (what to expect), `wbm15_find.py` (the finder), `wbm15_gates.py`, `wbm15_count.py` (A, B, C), `wbm15_rest.py` (stricter line, D), `wbm15_angle.py` (neighbours), `wbm15_g4.py`; afterwards `wbm15_half.py`, `wbm15_shared.py`, `wbm15_gone.py`, `wbm15_ruwe_check.py`; `second_program/`. The visits, the found bends and the list of the 26 fast pairs with firm bends stay outside the repository.
