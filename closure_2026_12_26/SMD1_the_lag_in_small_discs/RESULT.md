# SMD1 result: do gas-rich small discs turn slower at their edge, in discs not read before? IN NEW DISCS OF ALL MASSES THE LAG SHOWS, both footings, two programs, FRAGILE. In the small ones alone: slower than the law says, but NO WORD, the two programs differ

**Corrected the same day ([addendum](ADDENDUM_repeat_distances_maps.md)): one of the 95 discs, UGCA 320 = DDO 161, had been read before. Without it Q2 has 94 discs and reads -0.062 / -0.063 +- 0.025 (first program) and -0.078 / -0.079 +- 0.026 (second): the word LAG SHOWS stands in both, FRAGILE, and is weaker. Q1 does not change. WALLABY's nearest distances were also too long, which makes those discs look too slow. They are mended in [SMD2](../SMD2_wallaby_distances_mended/RESULT.md), whose words replace these: 93 discs, -0.064 / -0.065 +- 0.026 and -0.067 / -0.068 +- 0.025, LAG SHOWS, FRAGILE; the small discs alone, no word. The numbers below are as first published.**

26 December 2026. TEST lane, asked for by WKS1 ("more discs below 5 x 10^9 suns with measured curves and a wide spread of gas share"). Rules, programs and the list of discs were committed alone before any speed was set beside the law (ac3f62a89e). A second program was written blind to the first. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L\* are FITTED. Footings canonical / alt, never pooled.

## The words
Slope of the miss at the last ring on log gas over stars, at equal ordinary mass. The law asks for 0. The lag seen before is -0.045.

| | discs | first program, canonical | first program, alt | second program, blind, canonical / alt |
|---|---|---|---|---|
| **Q1**, 10^8 to 5 x 10^9 suns, not read before | 64 | -0.085 +- 0.038: **LAG SHOWS**, FRAGILE (4 of 13 ways) | -0.085 +- 0.039: **LAG SHOWS**, FRAGILE (4) | -0.097 +- 0.033 / the same: **NEITHER** (steeper than the lag, by a hair), FRAGILE |
| **Q2**, all masses, not read before | 95 | -0.072 +- 0.024: **LAG SHOWS**, FRAGILE (2 of 13) | -0.073 +- 0.024: **LAG SHOWS**, FRAGILE (3) | -0.087 +- 0.025 / -0.089 +- 0.024: **LAG SHOWS**, FRAGILE |
| **J**, small discs, 64 new and 147 read before (not fresh) | 211 | -0.057 +- 0.014: **LAG SHOWS**, FRAGILE (1 of 13) | -0.058 +- 0.014: **LAG SHOWS**, FRAGILE (1) | -0.058 +- 0.015 / -0.059 +- 0.015: **LAG SHOWS**, FRAGILE |

**Q1 has no word.** The rules say that when the programs differ, both are given and neither is used. They differ by very little: both find the small discs slower, 2.2 and 3.1 errors from the law. The second stands 2.01 (alt 2.05) errors beyond the lag where 2 is the line, and other random numbers tip it back in 7 of 12 tries. Neither program says that the law holds there. Q2 and J carry the same word in both programs.

## In plain words
- **Discs nobody had read for this lag in the same way.** Among 95 of them a tenfold rise in gas over stars goes with 15 per cent (first program) or 18 per cent (second) less speed at the edge than the law says. Seen before: about 10 per cent. The two agree.
- **It is not proof.** By the program's own errors the fresh discs stand 2.2 (small) and 2.9 (all) errors from the law. Drawing the discs anew gives wider errors, 0.041 and 0.031, so about 2 and 2.5 is the safer reading. The second program finds the same doubt: shuffled gas shares scatter its small-disc slope by 0.037, not 0.029.
- **WALLABY carries most of it.** Without its 27 small discs the slope is -0.044 +- 0.034 (second program -0.041 +- 0.042), which cannot tell. The WALLABY discs alone give -0.129 (small) and -0.073 (all).
- **The slow ones are the gas-richest quarter.** Three quarters of the discs sit slightly above the law (+0.02 to +0.05). The quarter with the most gas for its mass sits 0.07 (all) to 0.11 (small) below. So it looks less like a slope and more like a group of slow, gas-rich, faint discs. After the fact; a lead, not a finding.
- **Below 10^9 suns it stays open.** Only 22 new discs lie there: -0.03 +- 0.09 (second program -0.02 +- 0.06). With the old ones, 67 discs: -0.01 +- 0.04, still no lag in sight, and still not excluded. Between 10^9 and 5 x 10^9 suns the lag is there: -0.073 +- 0.015 with the old ones. **So the gap WKS1 saw, if there is one, lies below 10^9 suns.**

## What it means
- **For the law:** it misses in small discs too, in the same direction. A repair is still wanted, or a reason why the gas-richest discs are read too slow.
- **For the puzzle:** plain chance has lost ground, because discs that had no part in finding the lag show it. The cause is not found here.
- **For halos by star mass:** nothing here tells them from a law with a second scale.

## Checks (`smd1_after.py`, after the fact, not counted)
| | small discs | all |
|---|---|---|
| gas pressure of 8 to 11 km/s added for WALLABY and WHISP | -0.079 / -0.078 | -0.078 / -0.078 |
| length of the curve in disc lengths held | -0.090 | -0.103 |
| tilt held | -0.088 | -0.089 |
| distance held | -0.100 | -0.117 |
| any one disc left out | -0.099 to -0.064 | -0.089 to -0.069 |
| the three furthest off on each side left out | -0.076 | -0.082 |
| the five that pull down most left out | -0.023 | -0.044 |

(The plain line, bias not taken off: -0.080 and -0.078.) The star masses matter: stars 0.15 dex heavier everywhere give -0.074 and -0.056, lighter -0.099 and -0.086. With star masses from infrared light (AllWISE) for WALLABY, -0.069 and -0.043; but that survey misses most of the light of faint discs (0.8 dex in the small ones), so it is a poor judge here.

## The discs
- **Starlight.** 56 WALLABY images were weighed here. The program was tried on 193 atlas galaxies first: light within 0.05 to 0.06 dex, but about one in seven off by more than 0.15 dex (`smd1_light_test_first.out`). All 56 outlines were then looked at by eye. Fifteen have no red image; their light comes from green and near infrared.
- **Only 27 of the 53 usable ones are truly small.** The rest have more stars than their gas had let one hope, and count in Q2 only.
- **PROBES II gave less than hoped:** the public files hold 417 galaxies, not 631. Most of the small ones were ours already, or end inside (hydrogen-alpha light), or list no gas. Eight curves from it are used.

## Doubts
- Star-rich small discs that are measured far out are still few.
- WALLABY's beam is wide. In its small discs the last ring lies 1.2 to 8 beams out, 2.7 in the middle one. Rings from 3 beams out give the same slope for Q1 (-0.099) and -0.062 +- 0.036 for Q2.
- Two WALLABY lanes had set some of these discs beside the law before, by mass (CFG537, CFG584).

## The second program, and what it found in the first
It wrote its own discs, law, line and made-up skies from the frozen page (`second_program/NOTES.md`), without seeing the first or its numbers. Its star speeds agree with the first program's to 0.001 dex.
- **A mismatch in WALLABY's gas.** The pull uses the measured gas profile, the gas share uses the listed gas mass, and the profile holds 0.09 dex less. Bringing it to the listed mass makes the lag a little larger, not smaller (second program: -0.097 where the gas as measured gives -0.094). The earlier WALLABY discs of GSH1 and RGO1 were built the same way.
- WALLABY's speed errors already hold part of the tilt error, so tilt counts twice in the weights. This makes the errors larger, not smaller.
- The Apertif dwarfs' star masses are less sure than the table says (0.25 dex, not 0.15). Little effect.
- The rules have no name for a slope steeper than the lag. That is why Q1 has no word. Not changed after the fact.

## What would settle it now
The gas-richest small discs, seen again: a finer beam and an independent tilt for the dozen slowest. If they stay slow, the law fails there. If they rise to it, the lag is mostly gone. No rerun on these discs.

Files: `FROZEN_CRITERIA.md`, `smd1_list.py`, `smd1_fetch.py`, `smd1_light.py`, `smd1_tables.py`, `smd1_store.py`, `smd1.py` (`power`, `check`, `alarm`, `run`), `smd1_run.out`, `smd1_after.py`, `second_program/`. Images and tables from others stay outside the repository; `smd1_fetch.py` fetches the images and PROBES II again.
