# WBM28 departures

**D1, 2026-12-27, written before any real speed difference was opened** (07:53; the first commit was refused because another program held the repository, and the fits had started when it went in; I had looked at none of them)**.** C1 asks for the mean of 4 made-up skies for each planted answer. With 4 it fails for two of four: planted 2 comes back 2.75 (line 0.35), and T = 2.5 comes back 4.25 (line 1). One sky scatters by about 1, so 4 cannot decide a line of 0.35. I made 8 more skies for each (11 or 12 in all, `plants_sum.out`):

| planted | phi comes back | T comes back |
|---|---|---|
| none | 0.27 +- 0.08 | 0.51 +- 0.23 |
| 1 | 1.34 +- 0.16 | 1.92 +- 0.24 |
| 2 | 2.00 +- 0.31 | 3.17 +- 0.38 |
| T 2.5, rest 1 | 1.90 +- 0.33 | 3.55 +- 0.64 |

So phi keeps the line of 0.35, barely; it reads about 0.3 too high at 0 and at 1. T misses it by a hair and reads about 1 too high wherever there are hidden stars. **C1 counts as failed as written.** What follows, fixed now:

- phi may give a word. "FEWER" is then on the safe side. "MORE" is not to be given on phi under 1.35 plus 3 errors.
- ln L over phi = 0 went no higher than 2.2 in 12 skies without hidden stars; with as many as A1's it was over 4.5 in 10 of 12. So the line of 4.5 holds.
- T is shown, and beside it T less 1. No share left is quoted from T alone.

**Added later the same day:** the 48th sky came in after this page was written. With it the last line reads phi 1.81 +- 0.31, T 3.47 +- 0.59. Nothing above changes.
