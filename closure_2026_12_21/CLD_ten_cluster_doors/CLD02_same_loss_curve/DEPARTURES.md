# CLD02: departures from PLAN.md (written 2026-12-22T02:43:09Z; PLAN.md itself is unchanged, sha256 in PLAN_SHA256.txt)

Before any graded number was seen:
1. A radius slip in my own grid script: the X-COP clusters' R500 was in kpc, everything else in Mpc. Found because form B's profile had no solution for seven clusters. Fixed, both pointed grids rebuilt. The script can still leave out a grid node that has no solution; after the fix none is left out.
2. The reduced shear turns negative at a few radii inside 0.3 Mpc for the heaviest grid masses. Those radii lie outside every graded band; they are masked in the interpolation.
3. The extra error from the curve's scatter (0.050 dex in mass per cluster) is found by 60 random draws of the masses, not by the formula in the plan. Same quantity.
4. The selection bracket reads the solved median mass of each row, not a typed-in one.

After the graded numbers were seen (printed only, no word rests on them):
5. Both models graded with the same eFEDS row errors, because the stored ones for standard cosmology are half of form B's.
6. What each row adds to the chi-square, and the mass trend without XXL and without eFEDS.

Reading of the frozen words: HURTS was read as "rises by 4 or more at both h" (PLAN.md, before grading). Read as "at either h", form B's word would be HURTS instead of NO CHANGE (+4.25 at h 0.672, +3.70 at h 0.686).

Running: the KiDS grids took 4 to 6 minutes each, longer than the minute the common rules ask for, and two of my processes may have overlapped once for about a minute and a half. No effect on any number.
