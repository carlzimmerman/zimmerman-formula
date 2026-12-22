# MBF8 matched-core check: frozen lines (committed alone, before any script or number)

POST HOC. This check was decided after the circular lanes MBF7 and MBF8 reported. It moves no word by itself.

Information only, for mu_K = 0. P9 is not evaluated. No gate word moves, and the hosted rows keep their static grading
(Carl's decision 2026-12-05c). kappa = 1/2, 5.41 and L* are FITTED. The footings are never pooled.

## Why

`../RESULT_CIRCULAR.md` section 2: in the multi-stream reading, the two circular lanes differ at the wide binary's 10 kAU
by 0.069 (canonical) and 0.062 (alt), past the frozen line of 0.05 (`../FROZEN_CRITERIA_CIRCULAR_ADDENDUM.md`). The lead
named the held core as the term:
- MBF7 copies MBF5's rigid core of 0.3 r_M and ends at 0.2370 / 0.2019;
- MBF8 used 0.25 r_M and ends at its own core's share, 0.1685 / 0.1397.

That was found from the evidence, with no run at a matched core. This check runs MBF8's solver with MBF7's core radius.

## Runs

- **Code:** MBF8's own, unchanged: `../MBF8_circular_blind/mbf8.py` and `mbf8core.c` as committed in 145d319a22,
  with the lane's own untracked build `mbf8core.so`, the one its graded runs used. The sha256 sums are checked before
  each run:
  - mbf8.py 9e567f1c8407dbb592a14265dac8ac30382e2269c49069d78c0c7ac9ddafad76
  - mbf8core.c 375d14d7420216f5d9601a83e41119926edf4c16d831df0d48db5b428cdb64fe
  - mbf8core.so 51d1d1c0a46631daada482629e7e72ed02f427ac53dc66be1fff5a19a91e439e
- Outputs go to this folder, not the lane's.
- **Graded runs:** the spec of MBF8's graded `C_WB_can_MS` and `C_WB_alt_MS`, with one change: core 0.3 r_M in place of
  0.25. Those runs are the wide binary, circular orbit, multi-stream, base grid, 6.5 t_est, with no stop at the floor.
- **Information runs:** the spec of MBF8's `P_WB_can_MS` and `P_WB_alt_MS` (the plunge, stop at the core floor), again
  with core 0.3 r_M. They give circular minus plunge at the matched core.
- Nothing else is run. Pal 4 has no held core, and it already agrees within the lines.

## Lines

- **L1 (graded).** f_EFE at 10 kAU at the end of each circular run must lie within 0.05 of MBF7's: 0.2370 on canonical,
  0.2019 on alt. Each footing is judged on its own.
- **L2 (graded).** The same per-system word: STRIPPED if f_EFE < 0.5 at 10 kAU, settled.
- **Information only:** f_EFE at 5 and 20 kAU against MBF7 (0.4104 / 0.2354 canonical, 0.3619 / 0.1949 alt); the core's
  own share at the start; r_s; circular minus plunge at the matched core.

## What the outcomes mean (fixed now)

- **L1 and L2 met on both footings.** The multi-stream gap between the lanes is the held core's radius, as named.
  `../RESULT_CIRCULAR.md` then reports the multi-stream item as resolved by a POST HOC matched-core pair. The frozen
  circular word stays as reported unless Carl adopts this post hoc run as the comparison. If he does, the multi-stream
  word reads CIRCULAR-STRIPPED on both footings. The single-stream item (MBF7's lost hold solve with the host stream)
  stays open either way.
- **L1 missed on a footing.** The core radius is not the whole term on that footing. The rest is named as far as the
  outputs allow, for example the rule at the core's surface (MBF5/MBF7 keep a rigid core, MBF8 removes charge that
  enters a core cell) or the staircase. The multi-stream item stays open.
- **A run that does not finish** (wall cap, or the hold solve lost before 6.5 t_est with f_EFE still at or above 0.5)
  makes the check NOT EVALUABLE on that footing. Its numbers are reported as they stand.

No line is changed after a number is seen.
