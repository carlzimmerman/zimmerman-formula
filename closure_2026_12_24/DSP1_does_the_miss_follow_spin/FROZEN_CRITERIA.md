# DSP1 rules: does the missing pull follow how much a disc spins, or how much gas it has?

Written 2026-12-24, before any measured speed was set beside spin in this lane. TEST lane, ideas 1, 2, 42, 932 and 949 of [galaxy_spin_1000](../../galaxy_spin_1000/README.md) (its front-runner). Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled.

## The idea on trial
At one ordinary mass, gas-rich discs turn slower at their edge than the law says. Gas-rich discs also have more **spin per mass** (they are larger). The front-runner says the calm charge got the same early twist as the disc and still turns a little. Turning carries part of its weight, so it pulls less. Then spin is the cause and gas share only its shadow. That can be told apart, because discs of one mass and one gas share still differ in spin.

## Not blind
Known before: the slope on gas share at the edge (about -0.055), nothing inside. Also known, and pointing the idea's way: disc length beside gas share. In SPARC the edge goes with it by -0.075 +- 0.037 (`front_runner.out`); in the 164 fresh discs "edge less inside" goes with it by -0.24, but there a wrong star size makes such a slope by itself (GSH1 A2). **New here:** true spin from stars and gas, the edge alone in the fresh discs, 71 discs no gas-share or size lane has read, lines from made-up skies, and the run in radius of the spin part.

## Discs
Ring store of [RGO1](../RGO1_rings_further_out/RESULT.md) (SPARC, Apertif, WALLABY), ordinary mass from 10^9 suns, tilt from 30 degrees, not interacting: **354 discs** (283 old, 71 new). No download.

## Spin, without any measured speed
Spin per mass = (stars x their mean radius x speed + gas the same) / whole ordinary mass, **with the law's own speeds**. Using measured speeds would tie a slow disc to a low spin by construction. Stars: exponential disc of the listed length, a bulge has none. Gas: rings fitted to the listed gas pull (`dsp1_store.py`).

## Numbers (`dsp1.py`)
miss at the last ring = own level per survey + mass + mass squared + **cx** x gas share + **cj** x log10(spin per mass). Far discs count less. Errors by drawing the discs again, 400 times.
- The front-runner asks for cj near -0.17 and cx near 0 beside it.
- If gas share is the carrier, cj is near 0 and cx stays near -0.05.

## Lines, from 120 made-up skies for each cause and footing (`dsp1_rules.out`)
Causes: the law alone, the full field equation, any kinked curve in pull, loss by gas share, loss by spin (three runs in radius), two ordinary halo recipes; some again with star sizes twice as wrong. The strength of the losses is set so that skies show the known -0.055. Every sky carries wrong star and gas masses, sizes, distances, tilts, warps, blur, own levels and speed errors.
- **No-spin line:** 2.33 spreads below the mean of the kindest cause without spin.
- **Turning range:** 95 per cent range of the skies with a turning charge.
- Where the real reading's own error is larger than the skies' spread, it is used instead.

| cj at the edge, canonical / alt | no-spin line | turning range | ordinary halos (95 %) | right word: spin true / gas true |
|---|---|---|---|---|
| **all 354 discs** | -0.083 / -0.079 | -0.237 to -0.085 / -0.243 to -0.089 | -0.02 to +0.14 / -0.01 to +0.13 | 99 % / 98 to 100 % |
| **71 new discs alone** | -0.144 / -0.137 | -0.394 to -0.108 / -0.412 to -0.125 | -0.02 to +0.23 / -0.04 to +0.23 | 94 to 98 % / 95 to 99 % |
| Apertif and WALLABY alone | -0.098 / -0.091 | -0.293 to -0.067 / -0.297 to -0.092 | 0.00 to +0.18 | 98 % / 94 to 99 % |
| all, beside a free curve in pull | -0.113 / -0.111 | -0.225 to -0.051 / -0.219 to -0.052 | -0.04 to +0.13 | 85 % / 95 % |

Too weak to vote, shown all the same: SPARC alone (one time in three), old discs alone (57 %), edge less inside (28 to 50 %, because wrong star sizes make the same slope). A law with a wrong curve in pull can move cj by 0.09 either way in the plain reading. That is what the row beside a free curve in pull is for.

## Words for cj at the edge
| cj | word |
|---|---|
| at or below the no-spin line, inside the turning range | FOLLOWS SPIN |
| below both | STEEPER THAN A TURNING CHARGE |
| at or below the no-spin line, above the range | SPIN HAS A PART |
| above the no-spin line, not above the range | CANNOT TELL |
| above both | DOES NOT FOLLOW SPIN |

**Lane word, from all 354 discs:** SPIN CARRIES IT, SPIN HAS A PART, CANNOT TELL, or SPIN DOES NOT CARRY IT; both footings must agree, else both words are given. NO TREND TO EXPLAIN if gas share alone is less than two errors below 0.
**FRAGILE** if any voting row gives another word than the main one (CANNOT TELL does not count): SPARC alone, the fresh surveys alone, old discs, **new discs**, above 10^9.5, tilt 45 to 75, no bulge, small distance errors, edge less inside, beside a free curve in pull, the full field equation, last ring out, stars 0.15 dex heavier or lighter, gas 0.15 dex heavier, star discs from images. A row votes only if made-up skies give the right word in 3 of 4 both ways.

**Run in radius** (said only if the word is FOLLOWS SPIN or SPIN HAS A PART): cj at 0.35, 0.5, 0.7, 0.85 and 1 last radii against three runs of the turning speed over the disc's own speed: the same everywhere, as radius (solid turning), as radius squared. One is ruled out if it is worse than the best by more than 6 in chi-square.

## Beside it, no vote
How much spin the charge would need against the disc's own. The same two slopes in the 8,523 discs with line widths, lines built as in [LWT1](../LWT1_line_width_reading/RESULT.md); its reading errors are not settled, so it can only colour the picture.

## Said beforehand
- SPIN CARRIES IT would not prove a turning charge: anything tied to disc size would do as well.
- SPIN DOES NOT CARRY IT kills the front-runner in the form "the charge turns by the disc's own spin". A charge that turns by gas share alone, for a reason unknown, would live on.
- Ordinary halos ask for cj a little **above** 0. If the discs show that, it is no win for the law.
- Second program: written from this page and the two stores alone, with its own spin, its own fit and its own made-up skies, before it is told this lane's reading. Where the two differ on a word the lane says NOT REPEATED.
- These discs are not read a second time for this after this lane.

DSP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
