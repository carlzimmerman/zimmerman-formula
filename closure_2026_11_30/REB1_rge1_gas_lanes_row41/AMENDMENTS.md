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

## A2 (2026-11-30, numerical, written before any graded number): EXR2's plasma code

EXR2 cannot run as frozen on this disk. Its `apec()` (`exr2.py:74-83`) needs pyatomdb on an initialized `$ATOMDB`
directory (`$ATOMDB/userdata`, filemap, abundance files); the only AtomDB on disk is the bare AtomDB 3.1.3 table set
of `_external_data/exr1_erass1/atomdb/atomdb_v3.1.3` (line and continuum files), and initializing pyatomdb downloads
files, which this lane does not do. The fallback named in CRITERIA.md section 2 also needs `apec()`, so it does not
help either.

**Amendment.** EXR2's `main()` still runs in full (its data, cache, measurement, checks and words), with one more
replacement: `apec` returns the same object (`eb`, `KT`, `S`, `spec`, `version`) built from EXR1's direct reader of the
same AtomDB 3.1.3 tables (`exr1.py`'s `Apec`, H + He and metals apart; emissivity = H+He + Z x metals, energy per bin
= photons x bin centre), on EXR2's own grids. This is applied in every mode, law mode included. **KA-G3 becomes:**
law mode reproduces EXR2's committed measured stacks exactly (1e-9 relative: primary and each bracket), its committed
least predictions (Z = 0 and Z = 0.3, both footings, primary and all six brackets) within 3 %, and every committed
family and lane word; byte identity is dropped (the plasma code differs). The adopted words are read from this
route. Reported beside them, no word: the ratio-corrected predictions (adopted / law of this route, times the
committed law value).
