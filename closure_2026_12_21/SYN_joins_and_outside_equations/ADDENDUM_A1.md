# SYN addendum A1 (2026-12-21): the record check for SYN2 was wrong

Written before SYN2 committed its candidates or computed a number. Committed alone. Words and lines of `FROZEN_CRITERIA.md` are unchanged.

**Wrong statement.** Section 1, row 4: "No fast spiral with a law speed of 270 to 400 km/s is on record." The search covered only the dated closure and rebuild folders.
`campaign_fresh_gravity/` holds two graded samples of the fastest spirals:

| lane | sample | bare law, canonical / alt |
|---|---|---|
| CFG40 | Ogle+2019, 23 super spirals (H-alpha, 14 to 54 kpc) | +0.107 +- 0.075 / +0.092 +- 0.074 in log speed; nine fastest +0.170 (2.06 sigma) / +0.156 (1.92) |
| CFG41 | Di Teodoro+2023, 15 HI curves to 30-97 kpc | +0.048 raw; -0.028 +- 0.066 / -0.045 after a selection correction of 0.076 +- 0.030 |

These offsets are in log SPEED. FLP1's group numbers (+0.32 / +0.29) are in log PULL, so the offsets must be doubled before they are compared.

**What changes for SYN2.**
1. It is not blind: both samples were graded before. SYN2 says so beside its word.
2. Its work is now the joint comparison nobody made: these discs against the groups and ellipticals in one currency (log pull) and by law speed, with selection and star mass treated the same way, plus any fast spirals not yet on disk (UGC 12591 and others with measured hot haloes).
3. The word is set by galaxies whose law speed, not observed speed, is above 240 km/s, as frozen. If too few reach 270 km/s, the word is NOT EVALUABLE.
4. Lane GAP1 (525055b1b5) takes the lensing of heavy central galaxies. SYN2 does not touch lensing.

Termination line: SYN; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
