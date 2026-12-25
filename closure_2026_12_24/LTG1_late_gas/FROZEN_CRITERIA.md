# LTG1 rules: do gas-rich discs turn slowly at their edge because their gas came late?

Written 2026-12-24, before any measured rotation curve was set beside star age in this lane. TEST lane, ideas 151, 152, 155, 182, 191, 192 and 193 of [galaxy_spin_1000](../../galaxy_spin_1000/README.md) (its row 6). Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled.

## The idea on trial
The calm charge takes time to gather round new mass. Gas that fell in within the last T billion years already pulls by itself, but the charge's own pull still answers to the older mass. Gas-rich discs then pull less at their edge, where the charge makes most of the pull. A fall from 100 kpc takes about 2 billion years (idea 193), so T is not free: **T = 2**.

## Pen and paper first, no measured speed (`ltg1_size.py`, `ltg1_limit.py`)
Star ages limit how much gas can be late, because stars cannot be born without gas.
- **If birth rates changed smoothly, no T makes the trend.** Stars were gas once too, so gas-poor discs grew as late as gas-rich ones. Slope on gas share for T from 1 to 9 billion years: +0.025 to -0.014, wanted -0.055.
- **One history can do it:** gas and star birth both jumped up in one step T ago. With the star masses of the rates' own catalogue (0.3 dex lighter than ours) and T = 2 the slope is **-0.053 at the edge of the measured curves**, nothing fitted. Gas-rich discs then had 28 per cent of today's gas before the jump, all discs together 76 per cent.
- **It hangs on the star masses.** With our listed masses the slope is -0.018, with masses weighed by motion ([SWJ1](../SWJ1_star_weights_by_gas_share/RESULT.md), 0.2 dex heavier) 0.00.
- Published hydrogen counts see no change of the total over the last 2.4 billion years ([1308.1462](https://arxiv.org/abs/1308.1462)) and none up to redshift 0.4 ([1909.05905](https://arxiv.org/abs/1909.05905)); search summaries were read, not the papers.

So late gas is alive in its kindest form, and that form makes a sharp forecast: **discs with younger stars must be slower at the edge, less so inside, and beside star age most of the gas-share trend must go.**

## Correction to the list
Row 6 said that star ages of 888 discs are on disk. That table holds star masses weighed by motion, no birth histories. The clock used here is the whole-disc colour g - r. Its link to birth rate over star mass was measured on 1,082 discs that have both (`ltg1_store.out`): -2.0 dex per mag, scatter 0.22.

## Not blind
Known before, on the line widths and companions read by [CAR1](../CAR1_what_carries_the_trend/RESULT.md) and GSP2: redder, older discs turn faster beside gas share; companions show no such slope. Set beside the forecast already (`ltg1_far_*.out`, canonical, colour slope in dex per mag beside gas share):

| | seen | law | full late gas, T = 2 | T = 3 |
|---|---|---|---|---|
| line widths, 8,516 discs | +0.111 +- 0.011 | 0.00 | +0.24 | +0.39 |
| companions | +0.02 +- 0.09 | 0.00 | +0.24 | +0.44 |

So the full effect is too strong for the widths, but some is not excluded there. These two have no vote. SWI2 read the edges of 94 discs against the 4000 Angstrom break (+0.08 +- 0.04 per unit). **New here:** star age against the edge and the inside of 288 measured curves.

## Discs and measure (`ltg1.py`)
The 354 discs of [DSP1](../DSP1_does_the_miss_follow_spin/RESULT.md) that have a whole-disc colour: **288** (57 SPARC, 180 Apertif, 51 WALLABY; 71 of them new to gas-share lanes before RGO1). No download.

miss = own level per survey + mass + mass squared + **cx** x gas share + **cc** x colour, at the last ring and inside (rings from one disc length to half the last radius). Far discs count less.

**One number A** is made from the four slopes (cx and cc at the edge, cx and cc inside): 0 = a gas-share trend without star age, 1 = the full late gas of T = 2. Its weights come from made-up skies only and guard against star masses wrong by colour, rougher star masses, ordinary halos, and a gas trend of another size. Errors by drawing the discs again, 400 times.

A plain colour slope would have been too weak: the law alone gives cc = +0.10 at the edge and +0.17 inside, because of two discs with one listed mass the redder is more often truly heavier. It would have told the truth in 4 skies of 10. A tells it in 8 to 9 of 10.

## Lines from 120 made-up skies per cause and footing (`ltg1_rules.out`)
Causes without star age: the law, the full field equation, any kinked curve in pull, loss by gas share, star masses wrong by colour (0.3 dex per mag, both ways), star masses 1.4 times as wrong, two ordinary halo recipes. Late gas: T = 2, 3 and 4 (the last with star masses 0.15 dex lighter). Shown too: T = 1 (makes less of the trend) and gas late without a trace in the stars (88 per cent of all gas).

| A, canonical / alt | no-age line | late line | right word: late gas true / not late |
|---|---|---|---|
| **all 288 discs** | 0.75 / 0.72 | 0.43 / 0.40 | 82 / 82 % and 87 / 83 % |

| A | word |
|---|---|
| at or above the no-age line | **LATE GAS SHOWS** |
| below the late line | **NO LATE GAS SEEN** |
| between | **CANNOT TELL** |

Where the real error of A is larger than the skies' spread it is used instead. Both footings must agree, else both words are given. NO TREND TO EXPLAIN if gas share alone is less than two errors below 0 at the edge.

**FRAGILE** if any voting row gives another word (CANNOT TELL does not count): full field equation, last ring out, stars 0.15 dex heavier or lighter, gas 0.15 dex heavier, red stars 0.3 dex per mag heavier or lighter, last ring from 2 disc lengths, above 10^9.5, tilt 45 to 75, no bulge, discs with images. A row votes only if skies give the right word in 3 of 4 both ways. SPARC, old, new and fresh discs alone are too weak and are shown only.

## Said beforehand
- **NO LATE GAS SEEN** ends the kindest late-gas history at full strength. It does not end late gas that left no trace in the stars: 88 per cent of all disc gas would have had to come in the last 2 billion years, against the published hydrogen counts.
- A small part (T = 1, A about 0.5) cannot be told from none by these discs.
- **LATE GAS SHOWS** would still have to face the widths, where the full effect is too strong by 6 errors, and the companions (2 errors).
- Halos tied to star mass ask for no star-age effect. NO LATE GAS SEEN is no win for the law, which asks for no trend at all.
- Second program: written from this page and the stores alone, with its own histories, fit and made-up skies, before it is told this reading. Where the two differ on a word the lane says NOT REPEATED.
- These discs are not read a second time for this after this lane.

LTG1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
