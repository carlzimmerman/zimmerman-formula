# DEPARTURES — DR4LIT7

Append-only record of corrections. Nothing is deleted from this lane.

1. **2026-12-20, layout fix in `SCAN.md`, between commits `f5e4e238e1` and the result commit.** The first committed
   version emitted the 71-row Table A after the §4 Outcome section (generator ordering bug). The file was reordered
   to §1 Queries, §2 Table A (71 rows), Table A reading, §3 Table B, §4 Outcome. No row, number, query or
   qualification was changed or removed; the 71 rows are the same 71 rows, and `git diff f5e4e238e1 -- SCAN.md`
   shows only movement and the Table A heading/legend. No measured value, label, or word depends on this file.
