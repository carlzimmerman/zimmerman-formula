# P4R1 DEPARTURES

## D1 (2026-12-08; written after run 1 crashed, AFTER its one-at-a-time L* = 0 lines for the canonical footing had printed and been read)

**What failed.** Run 1 (`run1_crash.out`, kept) stopped with a KeyError at the justified corner. The canonical corner, chosen by
the frozen rule (each factor at its lowest-Delta justified level), combines E_hi with s 1.3. The table loop copied pal1.py's
coverage and built the s 1.3 table at E_mid only.

**Change (table coverage only).** s 1.3 tables are now built at every MW-field level (E_lo, E_mid, E_hi). Nothing else changes:
no cell, level, rule, threshold, input, seed or check. Cached tables are reused unchanged. The corner rule is the frozen one.

**What the author saw before this note.** The author saw the canonical one-at-a-time and stress lines of run 1, which are all
NEWTON PREFERRED. The alt lines, the corner, the information tallies and the floors had not printed. Because the corner rule
was fixed before any number, seeing these lines cannot change which corner is graded.
