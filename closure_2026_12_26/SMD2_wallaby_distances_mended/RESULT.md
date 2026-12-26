# SMD2 result: the lag of gas-rich discs OUTLIVES the mending of WALLABY's distances. New discs of all masses: LAG SHOWS, both footings, two programs, FRAGILE. Small discs alone: NO WORD, the two programs differ

26 December 2026. A correction of SMD1, asked for by Carl, not a fresh reading: the same discs, with a fault in their distances mended. Rules, tables and programs were committed before any speed was read on the new distances (`FROZEN_CRITERIA.md`). Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L\* are FITTED. Footings canonical / alt, never pooled. **These words replace SMD1's.**

## The words
Slope of the miss at the last ring on log gas over stars, at equal ordinary mass. The law asks for 0; the lag seen before is -0.045.

| | discs | first program | second program, blind, own mending | joint word |
|---|---|---|---|---|
| **Q2, all masses: the main question** | 93 | -0.064 / -0.065 +- 0.026: LAG SHOWS, FRAGILE (4 of 18 ways) | -0.067 / -0.068 +- 0.025: LAG SHOWS, FRAGILE (1 of 18; alt 0 as run, but on the line) | **LAG SHOWS, FRAGILE** |
| **Q1**, 10^8 to 5 x 10^9 suns | 67 | -0.066 / -0.066 +- 0.037: CANNOT TELL | -0.080 / -0.082 +- 0.029: LAG SHOWS, FRAGILE | **none: the programs differ** |
| **J**, small discs with those read before (not fresh) | 217 | -0.054 / -0.055 +- 0.014: LAG SHOWS | -0.056 / -0.057 +- 0.015: LAG SHOWS | **LAG SHOWS** |

(J's word changes only to STEEPER THAN THE LAG, which the rules count as a lag seen; the second writer counts that as fragile.)

## In plain words
- **The wrong distances did not make the lag.** With them Q2 read -0.062 / -0.063 (first program, 94 discs); mended, -0.064 / -0.065. A tenfold rise in gas over stars goes with about 14 per cent less speed at the edge than the law says, in both programs.
- **Why so little moves.** Near discs do rise towards the law when set nearer, by 0.02 to 0.12 dex. But near discs are few (21 of 53 WALLABY discs lie below 2,000 km/s) and rise together, poor and rich in gas alike. With the law true and made-up speeds, the wrong distances give a slope of -0.001 (second program -0.001 in Q2, -0.003 in Q1). This was known and written down before the reading.
- **It is about 2.5 errors from the law, not proof.** Drawing the discs anew gives the same error, 0.025.
- **It leans on the 15 or so nearest dwarfs** (LITTLE THINGS, LVHIS): without them both programs say CANNOT TELL. In the first, so do the readings without WALLABY, with rings from 3 beams only, and with all stars 0.15 dex heavier. No way in either program reads LAG ABSENT.
- **None of the ways of setting distances changes Q2's word:** infall, 2M++ streams, speed alone, measured distances in the other surveys too, the same discs as before.

## Who is slow (`smd2_after.py`, after the fact)
- The gas-richest quarter for its mass still sits low: -0.064 / -0.083, where the other three quarters sit at +0.028 to +0.057 / +0.010 to +0.039. The gap between them did not close.
- The slow WALLABY discs come nearer the law and stay below it: KK 176 from -0.225 to -0.114, ESO 435-G039 from -0.156 to -0.088, DDO 164 from -0.235 to -0.208, UGCA 312 from -0.213 to -0.185 (canonical).

## The older lanes (`smd2_older.py`, after the fact)
RGO1's ring store holds 56 more WALLABY discs with the same fault, and EQP1, RGO1, DSP1, OSW1, LTG1, SRT1, STW1 and PLG1 read from it. The gas-share slope at the last ring of its 382 usable discs is -0.0403 as stored and -0.0408 mended (alt -0.0423 and -0.0429). Its WALLABY discs rise by about 0.01 dex as a group. **No older gas-share word needs a correction for this.** Ring-by-ring shapes do not change at all, since a distance moves the law's speed by the same factor at every ring. The older lanes were not run again one by one.

## How sure is the choice of distance?
- For groups of galaxies, both programs find the frame of the Local Group best near these fields (0.134 against 0.154 dex for the Sun's frame in the first; 0.125 against 0.140 in the second, which finds it best in 96 of 100 redraws).
- **Not for every set of judges.** Galaxy by galaxy, where cluster members count one by one, the Sun's frame does as well (0.181 against 0.187). The gain is in the south; in the north the frames tie.
- Near distances stay uncertain by about 30 per cent for a single disc. That is in the errors.
- Two discs with a measured distance were named in SMD1's addendum as some 40 per cent nearer than listed. They are not typical: red giants can be measured only in discs that are truly near. The usual shift is far smaller.

## Faults found on the way
- **The first program's infall distances leave out a rule of their paper** (a galaxy inside a cluster's cone takes the cluster's speed). Eight ring-store discs near Virgo get wrong distances by that way. It touches one counted way of J only; the second program has it right and reads the same word. In the contest the second program's infall is still behind the Local Group (0.150 against 0.125). Not changed after the fact.
- The rules did not say whose 2,000 km/s sets the error. One disc differs between the programs.
- Leaving out the repeated disc (UGCA 320) moved Q2 more than the mending did.

## What it means
- **For the law:** the easiest way out through WALLABY's distances is closed. The miss in gas-rich discs is still there and still wants a repair or a reason.
- **For the puzzle:** not solved. What is left to blame in the data is tilt, gas that moves out of step, star masses, and the few nearest dwarfs. What is left in nature is a law that misses by gas share.
- Below 10^9 suns it stays open: 22 new discs, -0.035 +- 0.06.

## What would settle it now
Fresh discs, not these again. The full WALLABY survey has begun to give out its fields (one of ours since 7 December 2026); how many new gas-rich discs it holds is not looked at yet. And the dozen slowest need a finer beam and a tilt of their own. No further rerun on these discs.

Files: `FROZEN_CRITERIA.md`; distances `smd2_contest.py`, `smd2_contest2.py`, `smd2_own.py`, `smd2_others.py`, `smd2_table.py`; reading `smd2.py`, `smd2_run.out`; after the fact `smd2_older.py`, `smd2_after.py`; `second_program/`. Sources: Cosmicflows-4 (Tully and others 2023), 2M++ (Lavaux and Hudson 2011; Carrick and others 2015), Mould and others 2000, Karachentsev and Makarov 1996, WALLABY pilot phase 2 (arXiv 2409.13130).
