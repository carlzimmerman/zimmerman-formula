# DOR1 frozen criteria: which roads were closed on wrong numbers?

2026-12-22. Committed alone, before any closed-road page was opened for this lane and before any program. An audit of the record, not a new measurement. Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings (canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2) graded apart, never pooled.

## The question
Many roads to a complete theory with form B's galaxy law carry words such as CLOSED, RULED OUT, FAILS, NO-GO, WITHDRAWN or "do not re-propose". Some shared inputs later turned out wrong. Which of these words rest on a wrong input and were never looked at again, and does the word survive the repair?

## What was read before this file
Only the pages of the faults: SDA1 and CLF4 (RESULT.md), MSS1 (RESULT.md), RAW13c (RESULT.md), the commit messages of CTS1, the notes index, and two notes (blank areas in the ACT y map; sky area of the DESI group catalogue). The notes index already says in one line each how most roads ended. RDS1 and RGS1 are not opened.

## Terms
- **Road:** a theory, a class of theories, or a mechanism that a page in the listed places closes, and that a later search is told not to try again. A gate word of the card is not a road, but a road closed by a gate counts.
- **Decider:** a number (or a theorem) without which the closing word would not have been given. A road may have several. A decider is *independent* if it fails the road by itself at the line its own page set.
- **Fault:** an input shown wrong on a page of this repository. The known list: F1 disc sizes, F2 galaxy held in place, F3 sky area, F4 mixed mass and colour scales, F5 lensing kernel, F6 raw cluster gas (area, A4), F7 blank y map areas, F8 parallax zero point. Others found by the search get F9 onward, with the page that shows them.

## Marks (one per road and footing)
1. **UNTOUCHED.** No decider uses a faulty input. Traced to the file the program reads, or the decider is a theorem or a run without the data in question.
2. **TOUCHED BUT STANDS.** A decider uses a faulty input, and either (a) with the fault repaired at its full documented size that number still fails at the line its own page set, on that footing, or (b) another, independent decider without fault fails the road. The arithmetic or the second decider is written down.
3. **WAITING.** A decider uses a faulty input, nothing independent closes the road, and the repair is running in another lane (RGS1, RDS1, MSS2), so the size of the change is not known here. The known scale is applied and it is said which way it points.
4. **REOPENED.** A decider uses a faulty input; repaired, it no longer fails at its own line (or has no power left); and nothing independent and without fault closes the road, neither on its own page nor on any other page of the record that I can find.

Also counted, apart: **ALREADY REGRADED**, where the road's own page or a later page has done the repair and changed or kept the word. These are not finds of this lane.

A deciding number that loses its force while something else still closes the road is listed as **NUMBER FALLS, ROAD STAYS SHUT** under mark 2(b). It is worth knowing, but it opens nothing.

## Three questions every REOPENED road must pass
1. Is the closing word still used to steer? (A page or the notes index still says closed, and no later page says otherwise.)
2. Does a complete theory of this kind still meet the gates that others of its family failed, as far as the record goes? If a sister result without fault kills it, it is mark 2(b).
3. Would the repair have to be stretched beyond its documented size? If yes, it is not REOPENED.

## Sizes of repair to be used
- **F1:** first the numbers SDA1 itself gives (settled discs, law alone: 16.8 / 17.7 errors become 10.7 / 11.1 from 0.55 and 6.0 / 6.3 from 0.32). Elsewhere: forecasts x 0.4 to 0.7, distances of 16 to 17 errors become 5 to 11, so by a factor 0.3 to 0.65. The harsh end counts for STANDS, both ends are shown.
- **F2:** a disc bend forecast for a galaxy with a halo of its own and a held galaxy has no force (CLF4: settled bend share at most 0.035 inside the halo's edge, NO POWER at 1 Gyr and longer). For a galaxy without such a halo F2 changes nothing (SDA1).
- **F3:** 2,680 square degrees for 3,833: numbers per volume x 1.43, simulated star masses at equal number up by 0.05 to 0.25 dex.
- **F4:** masses of the flagged galaxies down by 0.16 (red) and 0.12 dex (blue); LVM1 f 0.96 to 0.86.
- **F5:** the potential's missing k^-4: the number from the corrected kernel (GL1, GL3, CTS1 A1) is used, never a guess.
- **F6:** raw gas down by 0.084 dex; G13a's cell +1.26 / +1.55 becomes +3.21 / +3.02.
- **F7:** 30 per cent of the places blank, amplitude up by at most a factor 1 / (1 - blank share).
- **F8:** wide-binary value 1.110 / 1.145 with the correction.

## Checks
- **Known answer 1:** the rule, given only CLF2's page and the fault pages, must mark CLF2's "one stiffness fails today" REOPENED on number (CLF4 withdrew it). **Known answer 2:** SYN15's case "law alone, static field" must come out TOUCHED BUT STANDS from SDA1's own numbers. **Known answer 3:** CTS1's row R11 (dchi2 840.61 single fluid at lambda_s 20 Mpc) must come out as a number that falls on the corrected kernel.
- The marks are set by a small program from a table (road, deciders, value, line, repair), not by hand.
- **Sabotage:** (i) all repairs set to "no change": REOPENED must be empty and the known answers must fail; (ii) every independent decider dropped: the count of REOPENED must rise. Both must change the program's exit code.
- Where a lane's own program can run again with one input changed within minutes, it is run again, outputs only here or in scratch, and the old number must come back first with the old input.

## Words possible for the lane
**NO DOOR REOPENS**, **n DOORS REOPEN** (named), or **NOT COMPLETE** (if more than one in five of the listed roads cannot be traced to a file).

Odds I give beforehand: no door 0.55; one 0.27; two or more 0.13; not complete 0.05.

## What this lane cannot say
A reopened road is not a theory that works. It is a road whose closing number lost its force. Nothing here is evidence for form B or against the rival.
