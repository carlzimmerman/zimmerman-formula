# REB1 AMENDMENTS

Each entry is dated and written before the numbers it touches, unless marked POST HOC.

## A1 (2026-11-30, numerical, written before any graded number; an error in the criteria)

**Error in CRITERIA.md section 5 (the wrong twin).** The criteria define the twin as "the sign of D flipped through
`RL.SIGN = -1`" and require it to fail KA-E. That cannot happen through RGE1's library as written: `rge1_layout.py`
applies `SIGN` twice on the Euclid engine path, once when the tables are built (`layout()` returns `s * (M3 - Mph)`,
line 39, and `build_tables` projects that D, line 75) and again in `AdoptedEngine.M2D` (`* SIGN[0]`, line 133). With
`SIGN = -1` the two flips cancel, so the Euclid engine's adopted mass is the primary one and KA-E would pass under the
twin. (RGE1's own twin bit only through KA2 and KA4, which use D directly; RGE1's primary numbers, run with
`SIGN = +1`, are not affected.) I read those lines after freezing. A twin that cannot fail its known answer is
logically inapplicable as frozen.

**Amendment.** The twin flips D exactly once on every path: the tables are built (separate cache) with `SIGN = -1`,
then `SIGN` is set back to +1 before any engine or layout call, and this lane's gas code multiplies the D it takes
from `RL.layout` by an explicit twin factor -1. So the Euclid engine carries P[-D], the gas solve carries the flipped
table, and the gas pressure field carries -D. The requirement is unchanged: KA-E and KA-H must fail, no label printed,
exit non-zero; otherwise the lane is NOT EVALUABLE.
