# SRT1 rules: is the calm charge at the edge of gas-rich discs still short of rest?

Written 2026-12-25, before any measured rotation curve was set beside a disc whose charge has not settled. TEST lane, ideas 726, 840 and 876 of [galaxy_spin_1000](../../galaxy_spin_1000/README.md) (its row 7). Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled.

## The idea on trial
Calm charge gives the law only where it has come to rest. It comes to rest by many soft touches, and thin charge touches rarely. Gas-rich discs are larger at the same mass, so the charge at their edge is thinner and settles later. If it has not finished, those edges pull less and turn slowly, while the inside is spared.

## 1. The theory's own rate: answered on paper, no measured speed (`srt1_size.py`, `srt1_halos.py`)
The [law of meetings](../../closure_2026_12_23/GWP14_drag_and_breaking/RESULT.md) fixes the rate. Charge meets with odds K v0 rho per second (K = 500 cm^2/g, v0 = 200 km/s) and loses the share q = 0.15 of the motion against each other, so its warmth of motion falls at 0.139 K v0 rho. Density from the law: rho = g_c / (4 pi G r).

| at the last ring of 354 discs (2.5 / 50 / 97.5 per cent) | canonical | alt |
|---|---|---|
| settling time by the theory's own rate, Gyr | 0.11 / 0.44 / 1.8 | 0.10 / 0.40 / 1.6 |
| gas-poor / gas-rich third | 0.28 / 0.61 | 0.25 / 0.54 |
| shell that is just settling now, in last radii (idea 726) | 1.5 / 3.1 / 7 | 1.6 / 3.2 / 7 |
| **slope on gas share that this makes** (wanted about -0.045) | **-0.0005** | **-0.0003** |

The theory's own halos, run with its own program, say the same: at its own rate they sit on the law to about 0.01 dex of pull out to two middle disc edges. **Word on the own rate: IT LEAVES NOTHING UNSETTLED THAT MATTERS.** This does not wait for the discs.

## 2. A slower rate: asked of the discs
The same halos were run with touches 10, 30 and 100 times rarer and with none. Then the middle still sits on the law and the edge falls short: at 1/10 by 0.04 to 0.13 dex of pull at the middle disc edge, with no touches by 0.20 to 0.35. From these runs, never from discs, come the two numbers of a simple rule:

    V^2 = V_law^2 - 0.58 (V_law^2 - V_N^2) exp(-4 Gyr / (X t))

It follows the halos to 0.037 dex of pull. t is the settling time of the ring by one of two clocks:

- **MEET**, the touches above. X = 1 is the theory's own rate, X = 10 is ten times slower.
- **TURN**, r / V, the only time the push alone can give (idea 876: motion carried off as sound takes some number of these). The theory has no worked-out number for it.

**One free number, X, the same for all discs.** On paper MEET with X = 6 to 10 gives the trend its full size with nothing else fitted: gas-poor third -0.01 to -0.02, gas-rich third -0.04 to -0.06 dex, slope -0.035 to -0.048. TURN reaches -0.04 at most. So this is a live rival, and it makes a sharp forecast beside the trend: **at one mass and one gas share, discs whose last ring has a longer settling time must be slower**, by -0.06 to -0.10 dex per factor ten in that time (TURN -0.06).

## Discs and measure (`srt1.py`)
The 354 discs of [OSW1](../../closure_2026_12_24/OSW1_outer_stars_weighed/RESULT.md) (123 SPARC, 231 Apertif and WALLABY), its fit, its errors, its made-up skies' recipe. No download.

Each disc weighs its own stars by its inner rings with the rule on them. Then the rule forecasts the last ring and the ring nearest 0.7 of the way out. **Ten numbers** come out: for the edge, the 0.7 ring and the star factor each a level, a slope on gas share and a slope on mass; for the edge also the slope on log settling time beside gas share and mass ("clock"). In the right place all ten are zero, apart from what listed errors leave over by themselves.

- **C** = best misfit with unsettled charge, over both clocks and all X.
- **G** = misfit with a plain loss that goes with gas share, one free size. It says nothing about why.
- **none** = misfit of the law with everything at rest.

## Lines from 160 made-up skies per cause and footing (`srt1_rules.out`)
Causes made up: the law; its full field equation; a kinked curve in pull; a weaker law; a loss by gas share; two ordinary halo recipes; unsettled charge with MEET 7 and 12, TURN 30 and 60.

| all 354 discs | canonical | alt |
|---|---|---|
| **DO NOT** if | C > 23 and C > G | C > 23 and C > G |
| **DO IT** if | C < 12, C < G, and 9 better than none | C < 11, C < G, and 9 better than none |
| unsettled charge true, told DO IT (four causes) | 48 to 64 % | 40 to 61 % |
| the same, told DO NOT | 0 % | 0 % |
| loss by gas share true, told DO NOT | 62 % | 61 % |
| halos true, told DO NOT | 66 and 86 % | 80 and 88 % |

CANNOT TELL is the rest. NO TREND TO EXPLAIN if the edge slope on gas share is less than two errors below its zero. Where real scatter is larger than the skies', errors and the lower line are worked out again with it. Both footings must agree, else both words are given.

**Rows:** SPARC alone; Apertif and WALLABY alone; old; new; above 10^9.5; tilt 45 to 75; no bulge; full field equation; last ring out; stars 0.15 dex heavier or lighter; gas 0.15 dex heavier; star discs from images; last ring from three disc lengths; a0 0.1 dex higher or lower; a shallower or deeper loss (0.47, 0.67); a slower creep to rest; density from each disc's own curve. FRAGILE if a row gives another word. CANNOT TELL and NO TREND TO EXPLAIN do not count as another word, because they come from rows too weak to ask.

## Not blind
- [OSW1](../../closure_2026_12_24/OSW1_outer_stars_weighed/RESULT.md) read these discs two hours earlier, and nine of the ten numbers with it: edge level -0.017 / -0.028, gas slope -0.038 / -0.041, 0.7 ring -0.007 / -0.015 and -0.016 / -0.019. **These alone would suit a slower rate with X near 4 or 5.**
- Against it: discs measured far out for their size are if anything faster (OSW1), and larger discs are not slower ([DSP1](../../closure_2026_12_24/DSP1_does_the_miss_follow_spin/RESULT.md)).
- For it: above 10^9 suns rings further out run slower at equal pull inside each disc ([RGO1](../../closure_2026_12_24/RGO1_rings_further_out/RESULT.md)); below 10^9 they do not.
- **New here:** the slope on settling time, the rule and its shape, and one X for level, trend and clock together. Expected by the writer: the clock slope decides, more likely against.

## Said beforehand
- **The wording rule was replaced once,** on made-up skies only. The first one, borrowed from OSW1, asked for the gas trend to vanish, which a true slower rate cannot always do; DO NOT was then out of reach. Four dry runs of the whole reading on made-up speeds gave: loss by gas share CANNOT TELL, MEET 7 DO IT, TURN 30 NO TREND TO EXPLAIN / DO IT, halos DO NOT. After them, rows too weak to show a trend were taken out of FRAGILE.
- **DO IT would not rescue the theory as written.** The rate was set by hand so that galaxies up to 3e11 Msun and clusters come out right; a drag 1.5 times weaker already failed there (GWP14, row "drag 50"). A rate 6 to 10 times slower is another law of meetings and would have to pass those lanes again.
- **DO NOT** ends unsettled charge by one rate for all discs, as the main cause. It would not end charge that arrived late ([LTG1](../../closure_2026_12_24/LTG1_late_gas/RESULT.md), [GWP18](../../closure_2026_12_24/GWP18_late_growth_and_gas_share/RESULT.md)), or a rate that differs from disc to disc for another reason. It is no win for the law, which asks for no trend at all.
- Beside the word, no votes: the range of X that the discs allow beside a free loss by gas share; and a witness outside the 354, the discs below 10^9 suns, whose thin charge should make them slow the most.
- Round halos only. Beside a flat disc the cold part lies on the disc, is denser there and settles sooner. X takes up a common factor; a change with disc shape is not tested.
- Second program: written from this page and the stores alone, with its own sums, fit and skies, before it is told this reading. Where the two differ on a word the lane says NOT REPEATED.
- These discs are not read a second time for this after this lane.

SRT1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
