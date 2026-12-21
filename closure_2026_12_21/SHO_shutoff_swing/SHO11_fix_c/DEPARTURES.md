# SHO11 departures

1. Not blind. The target c = 1/(1 + 16 pi) and kappa(c) were known. Textbook values (1 + alpha^2, 4, 4/N, 1/(4 pi)) were known before CANDIDATES.md
   was written. M1 (one circle), M4 and the floor of M6 were worked out by hand before CANDIDATES_R2.md. Both files say so. M4's closeness to 1/2
   was seen before its entry.
2. Rounds 2 and 3 were written in one batch after round 1 had run, not after each single failure. M7's use of M6 was planned in that batch.
3. M4b was computed as an illustration first and then entered and counted.
4. The numerical check of Delta failed once (A = 2, c = 0.05) after its upper cut was lowered to y = e^18. The leading tail beyond the cut was
   added; the tolerance was not changed.
5. The first mutation run stopped at M1 because the wrong exchange has no root there. The script now reports a failed check instead.
