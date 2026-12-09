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

## D2 (written AFTER the full main run: Part G words, Part V tallies and all controls seen; disclosed)

**What was seen.** Main run (exit 0, every control passes) word on both footings: NO MEMBER BEATS FORM B IN THIS
GRAMMAR. Part G alt: NO SEPARATION-INDEPENDENT KEY PASSES G2R. Part G canonical: the same word marked READING
INCOMPLETE. D1's reading rule fails there, because the largest-fE chi2-passing point at L = k12 (0.35|3|k12, fE 1.05,
chi2 10.39) reads S4 1.1631, inside the band (1.1614-1.1814), with EXT 1.1819, 0.0005 above it.

**The change (sampling only, canonical, L = k12):** S4 / EXT are computed at every chi2-passing grid point at k12 with
fE >= 0.8 (12 points, listed in `vsg1_d2.out`). They run in a separate script, `vsg1_d2.py`, which reuses vsg1.py's
gpool construction (JGS1 / TSS1 g2 setup exec'd from pinned source, same seeds), so the main run's outputs stay as they
are. The alt footing's three k12 points with fE >= 0.8 are run beside, for symmetry.
- Canonical Part G's word becomes G2R PASSES FOR SOME KEY if any of these points has chi2 <= 14.067 and S4 and EXT
  both in the band.
- Otherwise the word is NO SEPARATION-INDEPENDENT KEY PASSES G2R ON THE FROZEN GRID, with the window noted. A finer f E
  grid near 1.0-1.05 at k12 is not run here; it stays open.

**Also disclosed:** criteria section 1 gives carrier A's count as 3,542,940 per footing. The product of the frozen axes
is 9 x 5 x 9 x 3 x 2 x 2 x 81 x 3 = 1,180,980, which is what the code enumerates (an arithmetic slip in the criteria
text; no axis value is missing).

## D3 (written AFTER D2's numbers; disclosed)

**What was seen (`vsg1_d2.out`).** On canonical, 0.55|1.5|k12 (f 0.55, E 1.5, L = k12 = 5.62 kAU) reads chi2 9.822, S4
1.1625 and EXT 1.1808, both inside the band, so G2R PASSES. The other 11 canonical points and the 3 alt points FAIL.
S4 is not a function of f E alone: at one f E it moves by up to about 0.04 between (f, E) settings, with the random
pair mask. So D1's monotone reading is not a safe stand-in. S4 / EXT also cost about 2.6 s a point, not the 40 s D1
assumed (that estimate was wrong).

**The change:** S4 / EXT are computed at EVERY chi2-passing Part G point on both footings, 457 canonical and 411 alt,
which is criteria section 1's own wording. This is done in `vsg1_d3.py` (D2's gpool, the same seeds). Part G's word
per footing is then read straight from criteria section 3, with no reading rule.

**Post hoc, information only (does not change any word):** each passing point is rerun with mask seeds 1-5 in place of
20261209, to show how much of the pass is the mask's realisation. It reports the fraction of seeds that still pass.

## D4 (written AFTER D3's first passes were seen; post hoc, INFORMATION ONLY, changes no word)

**What was seen.** D3 finds canonical G2R passes at L = k12 (e.g. 0.6|1.3|k12, which passes under all five mask seeds).
JGS1's class words put G1 (Cassini, Park) PASSES only from k13 (6.49 kAU; Q2 0.457 / 0.604 x Park) upward; at k12 it
reads 1.19 / 1.42 x Park. The frozen L grid skipped k13-k15, so whether G1 and G2R can pass jointly is decided off the
grid.

**Information run (`vsg1_d4.py`, post hoc):**
- Part G's f x E grid at L in {k13, k14, k15}, both footings, with JGS1's bins chi2.
- S4 / EXT at every chi2-passing point, with the five-seed mask check on any pass.
- JGS1's G1, G3 and G6 class words at the same lengths, printed beside. G6 (Pal 4) FAILS at every length below 21.68 /
  22.85 pc, so a joint G1 + G2R point there trades G6, as RGT2 found for the Gaussian filter.

This changes no frozen word; it is reported as information.
