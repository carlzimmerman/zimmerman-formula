# EXS1 rules: do exploding stars break calm charge, so that star-rich discs pull more?

Written 2026-12-25, before any measured rotation curve was set beside the law with broken charge in it. TEST lane, ideas 234, 235 and 236 of [galaxy_spin_1000](../../galaxy_spin_1000/README.md) (its row 9). Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled.

## The idea on trial
Calm charge at rest gives the law. Broken charge has lost its push for good; it is plain cold weight and counts beside ordinary matter, so the law is met by stars + gas + broken charge (RFM3's equations: g_N + g_b = g^2 / (a0 + g)). If exploding stars break it, a galaxy that made more stars holds more of it and turns faster. **One number for all galaxies: beta = broken charge over the mass of living stars.**

## 1. On paper, no measured speed (`exs1_size.py`)
- **The theory as written: zero.** Only charge breaks charge. Ordinary matter acts on it by its pull alone, and the pull of a blast's shell moves charge by 0.001 km/s where 900 are needed. Next to a star, where falling streams cross fast enough, 1e-19 Msun are broken per star.
- **A new rule, "a blast breaks the charge it runs over while faster than 900 km/s".** A blast of 1e51 erg has gathered 84 Msun of gas by then, whatever the density. That gives beta about 0.35 / 0.40 in a round halo (canonical / alt) and at most about 6 if the cold part lies on the disc. The size is not absurd.
- **But the same touch would have broken all charge in the hot young universe.** It needs 5e4 cm^2/g. At redshift 1.2e7 protons fly at 900 km/s by their own heat and would meet each charge 6e8 times. To be harmless there it must be below 1e-4 cm^2/g, and then a blast breaks 2e-9 of what it passes. Way out: calm charge was born later than that. The theory has no such step.
- **Where broken charge goes.** It is let go at rest and falls through the middle and back. Four places are tried: **NEAR** (broken where stars are born), **R5** and **R10** (out to 5 or 10 star-disc lengths, equal amounts per length, as calm charge lies), **PUSH** (the whole calm halo, to where the push lets go, some 50 to 100 kpc: idea 235).
- **The edge.** With stars as listed, broken charge makes the wanted slope at the edge for beta 1 to 10, but nearly the same slope inside, where none is seen. With stars weighed by each disc's own inner rings **no amount at any place makes more than -0.006 of slope at the edge** (seen: about -0.04).

This already speaks against the idea at the edge. The discs, companions and light are asked all the same, because the inner weighing could hide something and because idea 236 asked for three witnesses with one number.

## 2. The edges of 354 discs (`exs1.py`)
Discs, inner weighing, errors and recipe of made-up skies as in [OSW1](../../closure_2026_12_24/OSW1_outer_stars_weighed/RESULT.md). **Ten numbers:** for the last ring, the ring nearest 0.7 of the way out and the star factor each a level, a slope on gas share and a slope on mass; for the edge also a slope on reach (last ring over disc length). Broken charge goes with each disc's own star factor.

- **C** = best misfit with broken charge over the four places and all beta. **G** = misfit with a plain loss by gas share, one free size. **none** = the law with neither.

| 160 made-up skies per cause (`exs1_rules.out`) | canonical | alt |
|---|---|---|
| **DO NOT** if | C > 19 and C > G | C > 21 and C > G |
| **DO IT** if | C < 19, C < G, and 9 better than none | C < 21, C < G, and 9 better than none |
| broken charge true (six cases), told DO IT / DO NOT | 89 to 99 % / 0 % | 89 to 99 % / 0 % |
| loss by gas share true, told DO NOT | 100 % | 100 % |
| ordinary halos true, told DO NOT | 0 to 1 % (else CANNOT TELL) | 2 to 21 % |

CANNOT TELL is the rest. NO TREND TO EXPLAIN if the edge slope on gas share is less than two errors below its zero. Where real scatter is larger than the skies', errors and the lower line are worked out again with it.

**Rows:** SPARC; Apertif and WALLABY; old; new; above 10^9.5; tilt 45 to 75; no bulge; full field equation; last ring out; stars 0.15 dex heavier or lighter; gas 0.15 heavier; star discs from images; last ring from three disc lengths; a0 0.1 dex higher or lower; broken charge that does not fall; broken charge that goes with the listed star mass. FRAGILE if a row gives DO IT where the word is DO NOT, or the other way round.

## 3. One number for three witnesses (`exs1_far.py`)
For each place a range of beta from each:
- **Companions want:** beta whose slope of companion speed on gas share, read as [CGS1](../../closure_2026_12_24/CGS1_companions_by_gas_share/RESULT.md) reads it, lies within 2 errors of what CGS1 saw (-0.059 +- 0.017).
- **Light allows:** beta whose light, on stars weighed by motion, has a misfit at most 4 above its best against [CIG2](../../closure_2026_12_24/CIG2_light_on_weighed_stars/RESULT.md)'s blue and red numbers. Broken charge inside the half-light sphere was weighed as stars there and is taken off them.
- **Discs allow:** 95 per cent range of beta from the ten numbers, beside a free loss by gas share, so that the trend itself is not asked of it.

**NO NUMBER SERVES ALL THREE** if the ranges have no beta in common at any of the four places. Else ONE NUMBER SERVES, with the place. FRAGILE if a row of CIG2, CGS1's blind program (-0.051 +- 0.018) or a row of section 2 changes that at any place.

## The lane's word, for each footing
**DO NOT** if the edges say DO NOT, or no number serves all three. **DO IT** if the edges say DO IT and one number serves. **CANNOT TELL** otherwise. A second program is written from this page and the stores alone, before it is told this reading. Where the two differ on the lane's word: NOT REPEATED. Both parts are always reported beside the word.

## Not blind
- The discs were read by OSW1 and SRT1 today. Nine of the ten numbers and the reach slope are known: edge level -0.017 / -0.028, gas -0.038 / -0.041, reach +0.061 / +0.056 (second program of OSW1: +0.025 / +0.012, not repeated), stars level +0.04 / -0.01. **The reach slope leans towards broken charge, the level against it.** So C is not known, nor whether it falls below G.
- CGS1's and CIG2's numbers are published, and what beta does to them was worked out before this page (`exs1_far_forecast.out`). So two of the three ranges are known: companions want about 4 or more at every place; light allows at most about 0.8 / 0.5 at R10 and 0.2 / 0.15 at PUSH, and any amount at NEAR and R5. **Open is what the discs allow at NEAR and R5.**
- Expected by the writer: edges DO NOT 0.75, no number 0.85, lane DO NOT 0.9 on each footing.

## Said beforehand
- Dry runs of the whole reading on made-up speeds: loss by gas share DO NOT; PUSH 2 CANNOT TELL / DO NOT; NEAR 1 and an ordinary halo recipe CANNOT TELL (one number could serve). So the rules can say other things than no.
- DO NOT ends broken charge that goes with star mass **on top of the law as it stands.** With the law's strength free the idea slides into ordinary halos tied to stars, which pass; that is not the law. How far a0 would have to fall is shown after the word, no vote.
- DO IT would not make the theory whole: it would need a new touch and an answer to the hot young universe.
- No win for the law either way. It asks for no trend at all.
- Limits: round clouds of broken charge in a flat-curve well; beta the same for all stars ever made; light worked out for the middle lens of each colour; companions with star masses as listed.
- These discs are not read again for this after this lane.

EXS1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
