# FRS1 stage 2 verdict: the forest row at flux level, relative to dust, on the DESI DR1 flux power

2026-12-11. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Cold dark energy. Criteria: `FROZEN_CRITERIA_STAGE2.md` (commit 992e8b9ef2, committed
alone before any flux number). Numbers: `FLUX_RESULT.md`, `frs1_flux.out`.

## Words

| line | word |
|---|---|
| stage word | **FOREST ROW HOLDS AT FLUX LEVEL (split law; lognormal build; relative to dust), FRAGILE** |
| threshold, thermal state known (reading F; sets the word) | k*_flux = 100 per Mpc; the largest excluded member is 30 |
| threshold, thermal state free at the anchors (reading T; sets no class) | k*_T = 30 per Mpc; 14.2 stays excluded |
| known answers, mutations | (a), (b), (c), (d), (f) PASS; M1, M2, M3 bite |
| one-line finding | Against the DESI DR1 flux power, relative to dust built on the same noise, every member with a constant comoving Jeans wavenumber up to 30 per Mpc is excluded when the gas thermal state is known, and up to 14.2 when it is free; the members in the range the audit found compatible with galaxies (0.7 to 1) are excluded by more than four orders of magnitude over the gate. |

FRAGILE attaches to the member that sets the threshold (100), not to the excluded ones: no bracket brings any member
from 0.7 to 30 under the gate.

## Classes (reading F; Delta chi^2 on 755 points, gate 4; seed mean, 12 bins)

| k_c per Mpc | Delta chi^2 | per seed | bracket range (12 bins) | class |
|---|---|---|---|---|
| 0.7 | 158400 | 159200 / 157800 | 108100 to 184400 | EXCLUDED |
| 1 | 144000 | 142500 / 145900 | 95410 to 173600 | EXCLUDED |
| 5.67 | 14040 | 13140 / 15060 | 4569 to 22110 | EXCLUDED |
| 14.2 | 1233 | 1170 / 1315 | 142.1 to 3507 | EXCLUDED |
| 30 | 117.2 | 113.2 / 123.7 | 10.57 to 753.8 | EXCLUDED |
| 100 | 1.381 | 1.323 / 1.484 | 0.151 to 39.88 | NOT EXCLUDED, FRAGILE |
| 300 | 0.0182 | 0.0175 / 0.0198 | 0.0023 to 1.00 | NOT EXCLUDED |
| 1e4 (control) | 1.9e-7 | 3.3e-7 / 2.9e-7 | at most 2.1e-6 | NOT EXCLUDED |

Member 100 crosses the gate in two brackets: gas smoothing halved (6.446) and the cut applied to the Gaussian (39.88).
Size of the effect at z 3 (flux power ratio to dust at 0.003 / 0.01 / 0.02 s/km): member 30: 1.015 / 0.993 / 0.964;
member 100: 1.0016 / 0.9993 / 0.9961.

## Reading T (the member's gas colder and less smoothed than the reference's; three anchors, seed 0)

| k_c per Mpc | Delta chi^2_T | reading F, same blocks | tag |
|---|---|---|---|
| 5.67 | 1677 | 1956 | none |
| 14.2 | 77.9 | 173.9 | none |
| 30 | 0.927 | 17.37 | THERMALLY DEGENERATE AT THE ANCHORS |
| 100 | 0.210 | 0.210 | none |

For member 30 the minimum is at the same grid point at all three anchors: the member's gas smoothing length half the
fiducial, temperature and slope fiducial. A cut of this size can be hidden by a smaller smoothing length; a cut the size
of member 14.2's cannot, on this grid.

## What it says about the audit WID1

- The forest row is not the weak input. Stage 1 found it holding at matter level; here it holds against the flux data
  themselves in a relative build. In the family tested the forest side needs k_c of at least about 15 to 30 per Mpc if
  the thermal state is free and about 75 to 100 if it is known (lead's interpolation of the table at the gate: 75);
  the galaxy side, on WID1's arithmetic, needs at most about 0.7 to 1. The gap is 1.2 to 2 decades.
- The row is tighter than the record's 5.67 to 14.2 per Mpc for this family at both levels.
- WID1's remaining shortlist items are untouched: the late-power edge and scenario L, the KiDS host line, OSP1's H,
  and the CMB-lensing Jeans line. With the forest side standing, the galaxy-side requirements are where a wrong input
  would have to be, if there is one.

## Flagged, not explained away

- The Gaussian-cut bracket moves the members near the threshold UP by large factors (30: x 6.4; 100: x 28.9; 300:
  x 54.8). The lead wrote in the frozen limits that forcing the cut onto the lognormal field's own power overstates how
  much of a linear cut survives collapse; in this build the other reading gives the larger effect, so that sentence's
  direction was wrong. It makes the row tighter, not looser.
- For the strongly cut members the flux power ratio rises above 1 at the lowest wavenumbers (up to about 14 per cent
  at z 4.4), as expected when each field's mean flux is tuned separately; it is part of the graded difference.
- Peak memory of the full job was 48.3 GB against 14.3 GB for the anchor-only run; the cause was not isolated. The
  lead's regeneration of one anchor part peaked at 8.2 GB. No number depends on it.

## Hand estimate against the result

Written in the criteria before any flux number: 0.7, 1 and 5.67 excluded by orders of magnitude; 14.2 and 30 excluded;
100 near the gate; 300 not excluded; word HOLDS with the threshold between 30 and 300. The run landed there
(threshold member 100, Delta chi^2 1.381). Reading T's shift (to 30) was not guessed.

## Limits (as frozen)

A relative statistic that assumes dust with the fiducial gas state describes the data (the record's absolute dust fits
are NOT DIAGNOSTIC); reading F has no nuisance marginalisation and reading T is a coarse, generous, PROVISIONAL grid at
three redshifts for four members; a lognormal build, not hydrodynamics; the smoothing length and mean flux are
PROVISIONAL; the gas follows plain gravity of the charge (whether the law acts on the gas of a filament is not
addressed); one family only; nothing about galaxies is graded. NOT EXCLUDED is not a pass.

## Lead's checks

- `python3 frs1_flux.py grade` re-run: all four outputs byte-identical to the numbers agent's.
- One field part regenerated from scratch (z 3.0, seed 0, N 384, the primary's nine fields): all 2640 stored numbers
  equal to the agent's part (timings aside). The other 84 parts were not regenerated.
- Scaling: Delta chi^2 falls as k_c to the power -3.7 between 30 and 100 and -3.9 between 100 and 300, against -4
  for a small cut proportional to k_c^-2.

## Departures (numbers agent's, all on the stricter side where the text was ambiguous)

Anchor values and bracket ratios use the sum of the three anchors' own blocks, as the text says, not the joint block
(member 100: 12-bin joint 1.381, sum of own blocks 1.023); known answer (b) also required of the matter-variable,
late-start and resolution bracket fields (216 of 216 inside); (c) checked per seed; monotonicity includes the control;
"largest excluded member" read as the largest member below k*_flux; below the first transfer node T^2 is held at its
first value (zero mode only); the six anchor primary parts ran first in their own invocation so the known answers could
be checked on them; the DESI set-up function was executed from its own text (same md5, same 755 points); velocities at
seed 0 only. Where h enters: the member's Jeans factor 0.674; the early-start harness's background 0.65; the box, the
linear spectrum and the velocity scale FRZ3R's 0.6736.
