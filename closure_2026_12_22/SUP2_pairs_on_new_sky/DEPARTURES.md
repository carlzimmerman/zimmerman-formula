# SUP2 departures from the frozen criteria

- D1. Lone groups on KiDS sky: 220, not about 224 as counted before the freeze (a stricter mask; no lensing used).
- D2. One sky grid for north and south DECADE (continuous right ascension 95 to 455) instead of two. "North" is right ascension 95 to 285.
- D3. The law's forecast for the wide pairs uses 400 of them, not all (its scatter from pair to pair is far below the error).
- D4. The first half of part B (groups on KiDS) was read on 22 December before DECADE was on disk: Q 1.202 +- 0.481, CANNOT TELL. The frozen text allows the order; addendum A1 was written after it and says so.
- D5. Downloads come through two public doors of the same server (query service and TAP). One cell fetched through both gave the same 8,747 rows.
- D6. Addendum A2: the forecast 0.77 is for a law without an edge, not for form B as adopted.
- **D7, both programs on single galaxies (before any pair was read).** On an earlier piece of sky my signal stood 12 per cent above the blind program's. So both were run on the same blocks and the same 105,427 lone galaxies (`sup2_compare_each.out`): galaxy by galaxy the two agree (correlation 0.998 or better out to 630 kpc, 0.988 beyond; ring signals within 0.5 per cent out to 630 kpc). With each program's own random points and sample the two are within 2 per cent (`sup2_compare.out`). The 12 per cent came from other galaxies and other random points. The sign of g2 is the same in both; they write it with opposite conventions.
- **D8, a small flaw of the old shear loop.** GAP1's loop, used since KSY1, cuts its search circle without the cosine of the declination, so it misses 1.4 per cent of the sources in the outermost ring (630 to 1000 kpc), none inside. Pairs, singles and random points lose the same ones, so Q does not move at first order. Left as it is, because check (d) asks for SUP1's program unchanged.
- **Check (g): PASS**, ten of ten random cells with exactly the server's count (`sup2_counts.out`).
- **D9, the early reading** was made at 23:00 with 70 per cent of the information (375 blocks), by A3's second rule. The server had answered "too many clients" since 21:25.
- **D10, after the reading:** `sup2_singles_blind.py` (the blind program's own rings against the law) was written after S1 and S2 were read. It is for information and gives no word.
