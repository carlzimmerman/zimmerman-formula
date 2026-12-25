# SRT1 result: charge that is slow to settle does not make gas-rich discs slow at their edge. DO NOT, both footings, two programs

2026-12-25. TEST lane, ideas 726, 840 and 876 of [galaxy_spin_1000](../../galaxy_spin_1000/README.md) (its row 7). Rules, program and lines from made-up skies committed before the reading (8072d09cbc). A second program was written blind to the first and sealed before it read (`second_program/`). Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Pairs are canonical / alt, never pooled.

## The idea
Calm charge gives the law only once it has come to rest. Gas-rich discs are larger, so the charge at their edge is thinner and settles later. If it has not finished, those edges turn slowly.

## 1. At the theory's own rate: no, on paper alone
The theory's own touches settle the charge at the last ring in 0.44 / 0.40 Gyr (middle disc; gas-poor third 0.28 / 0.25, gas-rich third 0.61 / 0.54). That is long over. What is left makes a slope of **-0.0005 / -0.0003** dex of speed per factor ten in gas share, where about -0.045 is seen. The theory's own halos, run on both footings, sit on the law to about 0.01 dex of pull there. The shell that is only now settling (idea 726) lies at about three times the last radius.

## 2. At a slower rate: the discs say no
A rate 7 to 10 times slower gives the trend about its full size on paper. But then, **among discs of one mass and one gas share, those whose edge needs longer must be slower.** They are not:

| slope of the edge miss on settling time, dex per factor ten | canonical | alt |
|---|---|---|
| **seen, first program** | **+0.005 +- 0.015** | **+0.002 +- 0.015** |
| **seen, second program** | **+0.003 +- 0.016** | **-0.002 +- 0.016** |
| wanted: touches 7 times slower | -0.08 | -0.08 |
| wanted: 30 times r / V (motion carried off as sound, idea 876) | -0.06 | -0.06 |

Not one of the 640 / 640 made-up skies of the first program with truly unsettled charge has this slope as high as the discs have it.

| | canonical | alt | |
|---|---|---|---|
| **Lane word** | **DO NOT** / DO NOT | **DO NOT** / DO NOT | first / second program |
| C, best misfit with unsettled charge (DO NOT above) | 26 (23) / 24 (21) | 26 (23) / 24 (21) | |
| G, plain loss by gas share | 11 / 12 | 10 / 14 | |
| none, everything at rest | 28 / 25 | 29 / 27 | |
| touches 7 times slower | 82 / 68 | 79 / 59 | |
| touches 10 times slower | 99 / 83 | 99 / 73 | |

Even the best place leaves the trend standing (-0.031 of -0.038 / -0.033 of -0.042): it is a place where almost nothing is unsettled. **Not FRAGILE** by the rules page: no row of either program says DO IT.

## How firm
- **Firm:** a rate slow enough to make the trend is refused by a wide margin, and by the clock slope in both programs.
- **By a small margin:** the word itself. C lies only about 3 above its line in each program. First program: 14 / 17 readings of 21 say DO NOT, 6 / 3 CANNOT TELL (among them SPARC alone on canonical and Apertif and WALLABY alone on both), 1 / 1 NO TREND (71 new discs). Second program: 13 / 13 of 20 DO NOT, 6 / 6 CANNOT TELL, 1 / 1 NO TREND.
- **No single disc carries it:** all 354 readings with one disc left out keep DO NOT in both programs.
- Without the clock slope C sits within about 1 of its line in both programs (the first program's line was not worked out anew for that).

## After the word, no votes (`srt1_after.py`, `second_program/attack_b.out`)
- **How slow may the rate be?** With a free loss by gas share beside it, so that the trend is not asked of it: touches at most 1.1 times slower than the theory's own (second program: 1), 95 per cent. Made-up skies with a true law end at 1.5 / 1.7, so the bound is a little lucky. It rests on the simple rule below. **The discs leave the theory's own rate alone and want nothing slower.**
- **Equal discs by settling time, thirds** (first program): miss -0.004, -0.001, +0.007 / -0.003, +0.001, +0.006, each +- 0.005 or 0.006. Seven times slower wants +0.018, +0.002, -0.019.
- **Chance differences** in the rate from disc to disc, up to 0.8 dex, do not hide the slope (second program: still about -0.06).

## What it means
- **Slow settling by one rate for all discs is out as the main cause of the trend.** The theory never needed it: its own rate had closed this door on paper.
- **Not closed:** charge that arrived late or a rate that hangs on gas itself. [LTG1](../../closure_2026_12_24/LTG1_late_gas/RESULT.md) saw no late gas; [GWP18](../../closure_2026_12_24/GWP18_late_growth_and_gas_share/RESULT.md) found late growth good for about half at most.
- **No win for the law.** It asks for no trend at all and fails the same line (28 / 29 and 25 / 27).
- **The puzzle stands,** with one more clue: at equal mass and gas share the lag at the edge does not go with how thin the charge is there. It goes with gas share.

## Mistakes and doubts
- **The rules page is wrong on its witness.** It says discs below 10^9 suns should slow the most. They are measured only to a few kpc, where the charge is dense, and settle in 0.13 / 0.12 Gyr. The idea asks nothing of them, so they are no witness. For the record their edges lie -0.022 +- 0.016 / -0.035 +- 0.016 from the law (second program -0.013 +- 0.031 / -0.028 +- 0.033), 55 discs.
- **"Full size" on paper is kind to the idea.** With listed errors 7 times slower shows a slope of about -0.03, 12 times about -0.04.
- **The rule is simple.** It follows the theory's halos to 0.037 dex of pull, but in the largest ones it takes too much far out. Its shape was varied in four rows, none of which says DO IT.
- The two clocks rank edges alike (correlation 0.99): nearly one test, not two.
- Not blind to nine of the ten numbers (OSW1), as said on the rules page. The clock slope was new. The best rival, a plain loss by gas share, was shaped after the trend was known and explains nothing.
- Ordinary halos were hardly tested: made-up halo skies are told DO NOT in 66 to 88 per cent (second program 29 to 34).
- The second program had a slip in one row (slower creep to rest: G and none wrong). Mended after its reading, that row says DO NOT; the sealed file was left as it was.
- Beside a flat disc the cold part lies on the disc and is denser. That was not run.
- The halo check was redone with all 25 runs after the reading; six had been cut off by a restart. The rule's two numbers did not change.

## Files
`srt1_size.py` pen and paper; `srt1_halos.py`, `srt1_halo_check.py` the theory's own halos; `srt1.py`, `srt1_rules.out`, `srt1.out`, `srt1.json` first program; `srt1_after.py`, `srt1_after_*.out` after the word; `second_program/` the blind one with its seal. These discs are not read again for this.

SRT1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
