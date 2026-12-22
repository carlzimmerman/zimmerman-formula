# LDR3 criteria: do the loneliest red galaxies lie on one curve of the law, or on the steeper line of ordinary halos?

2026-12-22. Written and committed before any companion speed of samples B and C was read under this rule. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical and alt are graded separately, never pooled. "Cold" always means cold dark energy, never a particle.

## Why
LDR1 and LDR2 found that lone red galaxies need more than they hold above about 1.3 x 10^11 solar masses of stars, and that much of it comes from galaxies with company. In LDR2, those with no neighbour within 1.0 dex of their star mass lay on one level of the law at every size (0.76 of what they hold). The cut was chosen after the numbers were seen, and ordinary simulated halos fitted as well (LDR1 addendum A4). Here the same cut is put to galaxies that were not in that sample.

## Samples (counts in `ldr3_prep.out`, no speeds)
Red, log star mass 10.3 to 11.8, no seen neighbour within 1.0 dex inside 1 Mpc and 1500 km/s, at redshifts where such a neighbour would be seen.
- **B**: DESI hosts without an SDSS central speed. 2,000 pairs. Star masses and colour labels all on DESI's one scale, so lane MSS1's two faults do not touch them.
- **C**: SDSS hosts outside DESI's sky, colour call taught on clean labels, log star mass from 10.6. 809 pairs.
- **A**: the sample the lead came from. Reported beside, gives no word.

**Already known:** the table for A; the needs of A and B mixed under LDR1's looser rule (a row there); LDR2's words for C's sky under a looser rule (0.5 dex). Not known: anything on B or C at 1.0 dex.

## The measure
One line through all sizes, fitted to every pair at once (30 to 300 kpc, within 2000 km/s, each host counting once): ln(need / held) = a + b (log star mass - 11). Held = weighed stars + 0.05 + 0.9 star masses of gas; hosts without a central speed take the mean over the speeds of the loneliest hosts of A at their mass. A flat floor has its own share in 4 rings x 3 star masses.
- **The law on what a galaxy holds: b = 0**, with one level between 0.65 (stars alone) and 1.05.
- **Ordinary halos:** UniverseMachine, chosen the same way, right sky area (2,650), fitted the same way: b = +1.82 (B), +2.05 (C); with 0.1 dex more noise in the star masses +1.57 and +1.72. More noise than that is not expected: two catalogues of the same galaxies differ by 0.12 to 0.13 dex, and the simulation already carries about 0.08.

## Words
Chi-square of both samples together, with the errors of invented skies (or redrawn hosts, if larger), a common error of slope 0.20, and the halos' level known to 15 per cent. D = halos (the better of 0 and 0.1 dex) less law.
- **ONE CURVE OF THE LAW**: D of 9 or more and p of the law above 0.01.
- **ORDINARY HALOS' LINE**: D of -9 or less and p of the halos above 0.01.
- **NEITHER**: both p below 0.01. **CANNOT TELL**: anything else.
- A word is FRAGILE if any counted row of `ldr3_rows.py` changes it.

## Checks done before reading (`ldr3_forecast.out`, `ldr3_moved.out`)
- Planted level 0.76 and slope 0 come back as 0.76 and -0.10 +- 0.04 (B), 0.77 and -0.08 +- 0.07 (C). Skies drawn from the simulated halos give back their line.
- Right word in 93 per cent of skies where the law is true, 97 and 85 per cent where halos are true (0 and 0.1 dex); wrong word 0.3 per cent or less. With 0.2 dex of noise the test cannot tell: a row covers it.
- Partners moved by 6000 km/s show no companions (all five sizes within 2 errors).
- A first design with separate sizes had the right word in only 30 to 64 per cent (`ldr3_first_design.out`) and was dropped before any real speed.

## How it will be told
- ONE CURVE: in clean solitude the law holds at every size on fresh galaxies, where this simulation's halos do not. It would not undo LDR1 and LDR2: company still breaks it.
- ORDINARY HALOS' LINE: the lead is dead, and the law fails for lonely red galaxies too.
- A second program, written from this page only, is run whatever the word. If it differs, that is stated in the first line.

Termination line: LDR3; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
