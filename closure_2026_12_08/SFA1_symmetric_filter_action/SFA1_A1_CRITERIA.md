# SFA1 addendum A1: a finer length grid for the Gaussian member (frozen criteria)

Frozen 2026-12-08 12:40 UTC, committed alone, before the addendum's script or any of its numbers.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Changes no gate word. Adopts nothing.

**Post hoc, and not blind.** Written after SFA1's stage 2 was read (RESULT on origin 447d7c8bc8). The author knows
that on SFA1's grid the Gaussian member meets every line on canonical at ell 6.49 kAU, that at 7.50 kAU canonical
is under the band (S4 1.1544, EXT 1.1555) and alt holds every row but EXT (1.1911 against 1.1917), and that alt at
6.49 kAU fails the planets (1.03) and sits above the band on S4 (1.2369). SFA1's frozen word stays NOT EVALUABLE
whatever this addendum reads.

## 1. Question

SFA1's grid steps by a factor 1.155 in ell and the pooled estimator moves by about 0.02 per step, the width of the
canonical band. Between 6.49 and 7.50 kAU, is there a length at which the Gaussian member meets every line on each
footing, and is there one length that does so on both?

## 2. What is run

SFA1's own machinery, exec'd from sfa1.py's pinned text (sha256 beginning ceac6b728fc924dc) up to its stage 1
block: the same solver, tables, outer filter, bins, pipeline, populations and seeds. Member GA only.
**Grid:** ell = 10^(k/128) kAU, k = 104 to 112: nine lengths from 6.494 to 7.499 kAU, a factor 1.018 apart. The two
ends are SFA1's grid points. Rows and lines are SFA1's, unchanged (section 4 of its criteria): bins chi2 <= 14.067,
Cassini on Park (Hees beside), planets, band on S4 and on EXT. EXT is run wherever bins, Hees and planets hold.
Runs once; the script refuses a second run.

## 3. Controls

- **KA ends:** at k = 104 and k = 112 every number equals SFA1's stage 2 row (chi2, Q2, planets to 1e-9 relative;
  each pooled fit identical).
- **KR:** one thread, niceness >= 15, peak RSS under 3.5 GB. This is TSS1's line; SFA1's 3.0 GB was set by the
  author below the pipeline's own load and failed at 3.115 GB. The change is made here, before the run.
- TWR1's own KP, K0b, K2 and ARA6's read checks pass inside the run.
A failed control: the addendum's word is NOT EVALUABLE.

## 4. Words

Per footing: **MEETS EVERY LINE** if some grid length holds bins, Park, planets, S4 and EXT; **MEETS EVERY LINE BUT
PARK** likewise with Hees; else **NO WINDOW: <rows>** with the nearest miss.
**ONE ELL ON BOTH FOOTINGS** if a common grid length earns MEETS EVERY LINE on both.
Beside any length that earns a word: **AT THE EDGE** if a band margin on EXT is under one standard error of the
sixteen, or a band margin on S4 is under 0.0025 (one step of a single population's fit), or the worst planet is
above 0.9, or chi2 is above 13.

## 5. Guess, before the run

Canonical leaves the band from above somewhere between 6.49 and about 6.9 kAU. Alt enters the band on S4 below
about 6.9 kAU only if the planets hold there (they need about 6.6 kAU), and its EXT, which runs about 0.024 under
its S4, is in the band from roughly 6.6 to 7.4 kAU. **Guess:** alt MEETS EVERY LINE at a few lengths near 6.7 to
7.2 kAU; a common length with canonical exists only near 6.6 to 6.9 kAU if at all, and would be AT THE EDGE.

## 6. Limits

All of SFA1's limits carry over: non-relativistic only; ell fitted, kernel chosen, and the Gaussian is not a
second-order local kernel; the pair convention is the record's; outer globulars see the unscreened law; the bins
fit a flat offset better; one draw of sixteen populations. A finer grid chosen after seeing the coarse rows is a
search in a fitted constant, and any length it finds is quoted with that said. No gate word changes.
