# ESW1 amendments

Amendments to FROZEN_CRITERIA.md (sha256 in FROZEN_SHA256.txt). None changes a rule, threshold, word or run list.

## A1 (2026-11-23 ~01:22 UTC; operational; written after the stage-(i) regrade output of existing runs was read, before any
part-B number and before any new run)

- `esw1_drive.py` (the part-A run driver, section 4's order and 7,200 s cap exactly) was written after
  `SCRIPTS_SHA256.txt` was fixed, so it is hashed here: 34979c1394068da3c3f907a04880b5d627e6727472245994fd02e5067f0f518a.
- Before hashing, the criteria sha256 label inside `esw1b_grade.py` and `esw1_ka_tables.py` had a typing error and was
  replaced by the file's true hash (a label in their output only; no computation reads it).
- Reporting only: `esw1_gradeA.py`'s "flagged summary" lines for CLA3 pool every CLA3 file within 0.15 dex of the target,
  which includes the rung-1 and rung-2 ladder files of seeds 0, 8, 16. RESULT.md quotes the flagged CLA3 values per run from
  the per-run lines instead. Flagged sets are never graded, so no word depends on this.
