# ZUD1 DEPARTURES (2026-12-18)

Written after the first run and committed before the graded run. The first run's outputs are kept unchanged as
`zud1_run1.out` and `zud1_run1.json`.

## D1. The row rule of control K4 (a correction back to the frozen letter)

The code committed before its first run (371e633e29) dropped any row named in the paper's own Table 1 of galaxies
from earlier HI studies. The frozen K4 names only a match with a Leisman source (AGC number, or position within
1 arcmin). One ultra-diffuse row, SMDG0134058+320619, is in that Table 1 for a study that is not Leisman's
(Karunakaran et al. 2024) and is no Leisman match: the nearest Leisman source to any ultra-diffuse row is 11.4 arcmin
away. So the first run graded 111 rows where the frozen letter grades 112.

Corrected in the graded run: the row is graded and flagged, and the variant without it is reported (P1 below).
First run, for the record: chain P -0.629 / -0.668 (canonical / alt), chain Z -0.175 / -0.211, canonical NO VERDICT,
alt REPLICATES, ROBUST, lane word NO VERDICT. No other rule was changed.

## Post hoc additions (made after the first run's numbers were seen; reported, no word, cannot move the lane word)

- **P1.** Chains P and Z without the row(s) the paper's Table 1 lists. Reason: D1.
- **P2.** W50 with the per-galaxy b/a tilt on every row. Reason: chains P and Z differ in width and in tilt at once;
  with the frozen corner C1 this separates the two steps.
- **P3.** Ultra-diffuse rows minus the paper's low-surface-brightness rows, chains P and Z, with a bootstrap interval.
  Reason: the first run read the comparison rows as low as the ultra-diffuse rows in chain P.
- **P4.** Share of rows with b/a above 0.7, against randomly oriented thin discs (0.30) and against the record's
  Leisman rows with SDSS shapes. Reason: the optical tilts of the 112 have a median of 46 degrees, not 60.
- **P5.** The record's Leisman rows in the paper's convention (W20 taken as W50 + 19 km/s, RDU1's measured constant;
  cos i from the SDSS b/a of Durbala et al. 2020), and Zhou's chain Z minus that. Reason: the size comparison in the
  criteria is defined in chain P only.
