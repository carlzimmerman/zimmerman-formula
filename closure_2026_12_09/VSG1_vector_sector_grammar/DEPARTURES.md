# VSG1 departures (append-only; each entry committed alone before it is used)

## D1 (written AFTER Part G's chi2 grid and 22 S4 / EXT values were seen; before any Part V number; disclosed)

**What was seen.** The first run (`run_main_first.log`, kept locally; logs are git-ignored) finished Part G's chi2 grid
on both footings. Separation-independent keys pass the seven DR4 bins widely: minimum chi2 1.762 canonical / 1.744 alt,
457 / 411 points under 14.067, all at L <= k12. Then it began JGS1's pooled S4 / EXT at the 40 lowest-chi2 points.
The first 22 values (canonical only) all read S4 1.04-1.07, EXT 1.06-1.07, far below the band 1.1614-1.1814: G2R FAILS.
That pass costs about 40 s per point. The run was stopped (SIGTERM was not honoured inside the S4 loop, so SIGKILL)
before Part V produced any number. The chi2 grid is kept in the checkpoint and reused unchanged.

**Why the frozen sampling is changed.** Criteria section 1 computes S4 / EXT at "points with chi2 <= 14.067". The code
capped that at the 40 lowest-chi2 points, which all sit at small f E (a mean boost about half the law's). The pooled
S4 rises with the pairs' mean boost f E: the bare law (f E = 1) reads 1.1469 / 1.2069 and all-Newton 0.9925 / 1.0131
(JGS1). The band lies ABOVE the bare law's S4 on canonical. So the points that could reach the band are the
chi2-passing points with the LARGEST f E, which the cap left out. All 868 passing points at 40 s each would take
about 10 h, past the 3 h budget.

**The change (sampling only; no line, grader or grid changes):** S4 / EXT are computed, per footing, at:
1. for each distinct pair set L in {0, k8, k12}, the chi2-passing point with the largest f E (ties: lowest chi2). k0
   and k4 screen no pair, so they equal L = 0; this is checked as identical chi2;
2. the minimum-chi2 point;
3. a monotonicity row at L = 0, (f, E) in {(0.5, 0.5), (0.5, 1), (1, 1), (1, 1.5)} (f E = 0.25, 0.5, 1, 1.5), which
   checks that S4 and EXT rise with f E, and where the band sits. Rows 3's points are graded with their own chi2.

**Reading rule:** if S4 and EXT at the largest-f E passing point of every L are below the band, and row 3 is monotone,
then Part G's word is NO SEPARATION-INDEPENDENT KEY PASSES G2R. This is labelled a READING through monotonicity in f E,
not a computation at each of the 868 points. If any sampled point enters the band, it is listed, and the word is G2R
PASSES FOR SOME KEY.

**Also:** the S4 loop now checks for SIGTERM and checkpoints each value. The 22 values already seen are not reused;
they are recomputed (the same seeds give the same numbers).
