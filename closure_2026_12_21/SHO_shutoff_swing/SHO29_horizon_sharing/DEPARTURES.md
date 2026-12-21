# Departures

1. Not blind. The values on record were known, and the result of the count (2 e nu = 1, pull cH) and of R2a to R2d, R3a, R3b and R3g were worked out by hand before the candidate files were written.
   The files were written before the script ran.
2. Rounds 2 and 3 were written together, not round 3 after the numbers of round 2.
3. The first run of the script had one failing check (18 checks): the algebra package did not simplify the square root of a perfect square. The check now compares squares; no number changed.
   The expansion-law result, first only printed, was made a check (19).
4. The first Lean run failed on one derivative step in `schwarzschild_first_law`; the proof was repaired, the statement not changed.
5. B1 (K603) was not recomputed; its values are quoted from the register.
