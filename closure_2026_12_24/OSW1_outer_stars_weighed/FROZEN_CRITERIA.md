# OSW1 rules: do outer stars, heavier for their light than we assume, make gas-rich discs look slow at their edge?

Written 2026-12-25, before any measured rotation curve was set beside a disc with heavier outer stars. TEST lane, ideas 441 and 442 of [galaxy_spin_1000](../../galaxy_spin_1000/README.md) (its row 10). Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled.

## The idea on trial
Star masses come from light. If light far out in a disc stands for more mass than the tables say, star-rich discs gain the most mass and gas-rich discs the least. The law then expects star-rich edges to turn faster, and gas-rich discs only look slow beside them. The inside is spared. This is the one star-mass error on the list that could do that.

## Pen and paper first, no measured speed (`osw1_size.py`)
Four ways to be heavier outside. k is in dex of mass per light. Slope on gas share at the edge, wanted -0.055, of which listed errors make about -0.01 by themselves:

| shape | what it takes to make most of the trend | inside | what every edge must then do (gas-poor / gas-rich third) |
|---|---|---|---|
| RISE: k per disc length, from one length to five | 0.25 to 0.3: ten to sixteen times heavier at five lengths, 2.4 to 3.1 times the whole star mass | hardly moves | faster by +0.09 / +0.05 dex or more |
| STEP2: heavier by k from two lengths on | 0.55: 3.5 times, twice the whole star mass | up to -0.03 | +0.08 / +0.04 |
| STEP3: heavier by k from three lengths on | 1.0: ten times, 2.6 times the whole star mass | up to -0.02 | +0.10 / +0.06 |
| LATE: k per length from three to eight | **cannot**: the slope stays near zero or turns the wrong way | hardly moves | |

**So the idea makes a sharp forecast: not only does the trend go, every edge must turn faster than the listed stars say, star-rich ones by a fifth or more.** If the edges do not, only a weaker law could hide it. So two questions are asked: with the law's strength as on record, and with it free (one a0 for all discs).

## What was read before these rules (no vote, but a DO IT would have to face it)
- **For the idea:** in five face-on spirals the up-and-down motions of old stars stop falling beyond 3 to 4 disc lengths ([0910.0266](https://arxiv.org/abs/0910.0266)). The authors name a rise of mass per light as one of three causes, beside thick discs and heating. Taken at face value this is LATE with k = 0.43 (as much mass per area at eight lengths as at three), which cannot make the trend. Mass per light from colours rises again beyond about three lengths in 698 discs ([1412.3209](https://arxiv.org/abs/1412.3209)); we did not find the size.
- **Against it, the Milky Way:** its stars at the Sun, about 3.2 disc lengths out, have been counted, dead ones included: 35.5 suns per square parsec for 24.4 of V light ([astro-ph/0608193](https://arxiv.org/abs/astro-ph/0608193)). That is +0.08 dex above our recipe for that colour, error near 0.07. The three shapes that work need +0.5 to +0.8 there.
- **Against it, NGC 6946:** weighed by its stars' motions out to 3.6 lengths ([2010.03991](https://arxiv.org/abs/2010.03991)): mass per 3.6 micron light 0.48, 0.72, 0.26, 0.29, 0.47 (+- 0.17, 0.24, 0.12, 0.12, 0.40) at 0.6, 1.1, 1.6, 2.6 and 3.6 lengths. No rise.
- **Against it, our own 231 images:** discs are 0.10 mag bluer at three lengths than at one and hardly redder beyond. By our recipe that makes outer stars 0.08 dex **lighter**.

Parts of these papers were read as summaries.

## Not blind
Known: the trend at the edge and its absence inside; that 0.2 dex more star mass at the last ring would remove it ([SWI2](../../closure_2026_12_23/SWI2_star_discs_from_images/RESULT.md)); and, in SWI2's table, that edges weighed from inside sit at -0.02 to 0.00 dex of the law in all mass bins. The last point leans against the idea. **New here:** four shapes with a size, level and trend asked together, the law's strength free, a middle ring, lines from made-up skies, 71 discs SWI2 did not have.

## Discs and measure (`osw1.py`)
The 354 discs of [DSP1](../DSP1_does_the_miss_follow_spin/RESULT.md) (123 SPARC, 231 Apertif and WALLABY). No download.

Each disc weighs its own stars by its inner rings (one disc length to half the last radius) with the law true; star factor 0 +- 0.25 dex. The law then has to forecast its last ring and the ring nearest 0.7 of the way out. **Ten numbers** come out. For the edge, the 0.7 ring and the star factor each: a level, a slope on gas share and a slope on mass. For the edge also a slope on reach (last radius over disc length). They are worked out with stars heavier outside by any k of each shape and with a0 changed by any s from -0.9 to +0.2 dex. In the right place all ten are zero, apart from what listed errors leave over by themselves, taken from made-up skies.

- **misfit** = the ten numbers against zero with all their errors and links (the skies' errors, or the real discs' own scatter from 400 redraws where that is larger).
- **M** = misfit of the best place **with** outer stars at which the gas trend at the edge is gone within one error.

## Lines from 160 made-up skies per cause and footing (`osw1_rules.out`)
Causes: the law; the full field equation; a kinked curve in pull; a weaker law; loss by gas share; two ordinary halo recipes; heavier outer stars in three shapes, and in two of them with a weaker law. Errors: those of DSP1, and shared ones for all discs (stars 0.08, gas 0.04, distance 0.03 dex, stars in step with gas share 0.05).

| all 354 discs, canonical / alt | DO NOT above M = | DO IT below M = | outer stars true, told DO IT | loss by gas share true, told DO NOT | halos true, told DO NOT |
|---|---|---|---|---|---|
| **law's strength as on record** | 84 / 62 | 33 / 54 | 82 to 99 / 94 to 100 % | 95 / 99 % | 63 to 94 / 94 to 97 % |
| **law's strength free** | 44 / 56 | 27 / 24 | 81 to 99 / 67 to 100 % | 70 / 46 % | 72 to 74 / 61 to 69 % |

- **DO NOT:** M above the line that 97.5 per cent of skies with heavier outer stars stay under, and more than 9 above the best misfit found without that demand (or that of a plain loss by gas share).
- **DO IT:** M below the line that 97.5 per cent of skies with another cause stay above, and outer stars better the misfit by at least 9.
- **CANNOT TELL:** the rest. NO TREND TO EXPLAIN if the edge slope on gas share is less than two errors below its zero.

Where real scatter is larger than the skies', the lower line is worked out again with it. Both footings must agree, else both words are given.

**Rows:** SPARC alone; Apertif and WALLABY alone; old; new; above 10^9.5; tilt 45 to 75; no bulge; full field equation; last ring out; stars 0.15 dex heavier or lighter; gas 0.15 dex heavier; star discs from images; last ring from three disc lengths. FRAGILE if a row gives another word (CANNOT TELL does not count).

## Said beforehand
- **DO NOT with the strength as on record, DO IT with it free** would mean: only together with a weaker law. The strength it asks for would be given. That is not the law on record, and it would have to be tried on bent light and on the Milky Way.
- **DO NOT in both** ends outer stars as the cause in every shape tried, if one rule for outer stars holds for all discs. A weight that rises outward only in star-rich discs would not be ended. That is star masses in step with gas share, outside, and a fit of the puzzle to itself until somebody weighs outer stars.
- DO NOT is no win for the law, which asks for no trend at all.
- Second program: written from this page and the stores alone, with its own sums, fit and skies, before it is told this reading. Where the two differ on a word the lane says NOT REPEATED.
- These discs are not read a second time for this after this lane.

OSW1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
