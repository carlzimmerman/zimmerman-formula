# SMD3, second program: notes

Written from the frozen page, the images and the public tables. The first program, its store, its light program and its readings were not opened, and I saw no number of its reading. Its three tables (light, distances, discs) were opened only after mine were on disk and before any speed was set beside the law; nothing of mine was changed because of them. `smd3b.py` was not changed after the first real speed was read.

## The reading (`smd3b_run.out`, `smd3b.json`)

| question | footing | discs | slope as read | slope less what the law reads | error | errors from the law | errors from the lag | word | changed by |
|---|---|---|---|---|---|---|---|---|---|
| **N**, the 54 alone | canonical | 54 | -0.023 | -0.013 | 0.041 | -0.3 | +0.5 | **CANNOT TELL**, not fragile | none of 13 ways |
| **N** | alt | 54 | -0.023 | -0.013 | 0.040 | -0.3 | +0.5 | **CANNOT TELL**, not fragile | none of 13 |
| **K**, with SMD2's 93, not fresh | canonical | 147 | -0.070 | -0.067 | 0.021 | -3.2 | -1.3 | **LAG SHOWS**, FRAGILE | stars 0.15 lighter: STEEPER |
| **K** | alt | 147 | -0.071 | -0.069 | 0.021 | -3.3 | -1.3 | **LAG SHOWS**, FRAGILE | stars 0.15 lighter: STEEPER |
| **A**, all, not fresh | canonical | 506 | -0.049 | -0.045 | 0.008 | -5.5 | -0.4 | **LAG SHOWS**, FRAGILE | stars 0.15 lighter: STEEPER |
| **A** | alt | 506 | -0.051 | -0.045 | 0.008 | -5.4 | -0.7 | **LAG SHOWS**, FRAGILE | stars 0.15 lighter: STEEPER |

**The odds for N, lag against law: 0.94 canonical, 0.93 alt. No lean at all.** Over the 13 ways: 0.55 to 1.94 and 0.51 to 1.59, all inside 1/3 to 3.

- The new discs by themselves say nothing. K's slope is what SMD2's second program had for the 93 alone (-0.067, -0.068); the 54 only make its error smaller (0.024 to 0.021).
- STEEPER THAN THE LAG still counts as a lag seen. No way of K or A reads CANNOT TELL or LAG ABSENT.
- K with tilt from 40 sits on the line to STEEPER (-1.93, -1.98 from the lag).
- N's slope moves with the choices: from -0.050 (stars 0.15 lighter) to +0.033 (every disc the same).

**Not counted: the first program's light in place of mine.** N: +0.004 / +0.005 +- 0.055, CANNOT TELL, odds 0.69 / 0.67. K: -0.065 / -0.067 +- 0.022, LAG SHOWS. A: -0.048 / -0.050, LAG SHOWS. No word changes.

**After the fact, not counted.** Five other sets of random numbers: same six words each time. The 54 on a level of their own: K and A still LAG SHOWS. No single disc moves N's slope by more than 0.019.

## My light beside the first table (`smd3b_compare.out`), 54 discs

| | middle, mine less the table's | robust scatter | worst |
|---|---|---|---|
| light in r | +0.030 dex | 0.032 | J133103-160750 +0.19, J133041-233009 +0.16, J132947-175747 +0.16, J130516-172641 +0.15, J132500-240035 +0.14 |
| g - r | -0.002 mag | 0.018 | J133041-233009 +0.10 |
| star mass | +0.031 dex | 0.038 | J133041-233009 +0.24, J133103-160750 +0.22, J130516-172641 +0.18 |
| half-light axis | -0.006 dex | 0.056 | J132947-175747 +0.25, J133041-233009 -0.25, J130225-174046 +0.22 |
| axis ratio | -0.03 | 0.09 | J133348-244525 -0.30 |

The star mass difference does not go with gas share (slope 0.00), so it makes no false lag. It goes a little with mass (+0.04 per dex).

**Where I think the first light is off.** (1) J133041-233009 and J133103-160750: less light and a much longer half-light axis than mine, as if the bright core had been clipped away. (2) J133348-244525: its outline has axis ratio 0.78, at 61 degrees to mine; on the picture the disc is a clean 0.48. (3) Several discs on edge are too round there (0.42 for J132947-175747, NGC 5170, where I get 0.15), and their light is low. Tilts from my pictures miss the gas tilts by more than 15 degrees in 5 discs, theirs in 10. (I made this last count after N and K were read.)

## My choices
- Stars inside a disc are masked only where I picked them by eye; other bright spots are kept as the disc's own knots. Outside the disc every sharp peak is masked. Masked pixels take the mean of their ring. Light ends where the g ring falls to 27 mag per square arcsec, plus a tail of 1 to 6 in 100.
- I looked at every outline twice. The first pass masked cores and knots in about a dozen discs, and once took two bright stars for the disc (J133208-225710). Both were mended before any speed was read.
- No sound r for 15 discs (the rules have 16: I kept r for J130223-122031, whose gap does not reach the disc). There g - r = 0.068 + 0.495 (g - z), from this lane's own 39 discs, scatter 0.014 mag. SMD1's line is 0.02 mag redder at the middle colour, 0.02 dex in star mass.
- The pixel factor (pixscale/0.262)^2 is right: with it my light over the survey catalogue's hardly goes with pixel size (power +0.16), without it the power is -1.84.
- The new discs share one level with SMD1's WALLABY discs, so "without WALLABY" takes out both. The older WALLABY discs of the ring store are a group of their own.
- The colour lines 1.10 and 0.40 turn about g - r = 0.6 and touch only discs weighed by this line.
- Gas profile brought to the listed mass, as in SMD1's second program: the gas's pull is 0.07 dex above the table's.
- The small step comes from DGT1's solver, in the form SMD1's table used. The equation of record itself differs by at most 0.0012 dex in six discs tried.
- The 2M++ distances are the first program's column, not mine. All other distances are my own; those used agree to 0.0001 dex.

## Checks before any real speed (`smd3b_check.out`)
- 54, 147 and 506 discs, as the rules say, without forcing.
- The law's speeds read 0.0000 and a lag of -0.045 reads -0.0450 when there are no errors. With errors, law true reads -0.012 (N), -0.003 (K), -0.006 (A); lag true reads -0.051, -0.042, -0.046. Shuffled gas shares: 0.000 to 0.001.
- N says CANNOT TELL 9 times in 10 whichever is true. K tells them apart half the time, A 97 in 100.

## Doubts
- **Some last-ring speeds cannot be right.** J133010-240841 (ESO 509-G 033) has 26 km/s where the law (canonical) asks for 138; J103023-302336 has 55 for 167. Both are nearly face-on and passed the survey's fit flag. The robust line gives them little weight. NGC 4902 and J131234-173225 drop by 80 km/s in the last ring alone, with errors of 70 and 90 km/s.
- A's error of 0.008 counts each disc's errors as independent. Star masses and tilts can lean together, so "5 errors" is too strong. With all stars 0.15 dex heavier A is 2.7 from the law; a larger lean of that kind would bring it nearer.
- K and A hold the discs that showed the lag in the first place. Only N is fresh.

## Faults or gaps in the rules and tables
1. SMD2's rule gives measured distances an error of 0.05. The first table gives four of the five 0.060 to 0.083. Almost no effect.
2. The rules say 10 discs hold more gas than stars. With my light it is 8.
3. The rules do not say whether the 54 share a level with SMD1's WALLABY discs, or about which colour the steeper and flatter lines turn. Both choices are above.

Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
