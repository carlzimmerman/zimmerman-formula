# SFA1 addendum A1 RESULT: a finer length grid for the Gaussian member

**Words (controls KA, KR and the pipeline's own pass):**
- canonical: **MEETS EVERY LINE** at ell 6.494 (AT THE EDGE), 6.612, 6.732, 6.854 (AT THE EDGE), 6.978 (AT THE EDGE) kAU.
- alt: **MEETS EVERY LINE** at ell 6.978, 7.105, 7.234, 7.365 kAU, every one AT THE EDGE.
- **ONE ELL ON BOTH FOOTINGS: 6.978 kAU (0.0338 pc), AT THE EDGE on both.**

**Read this beside it, every time:** the grid was chosen after SFA1's coarse rows were seen (a search in a fitted
constant); SFA1's own frozen word is NOT EVALUABLE (its memory control); the member that works is the Gaussian,
not the second-order local kernel, which has no window; non-relativistic only; no gate word changes.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.

## The common length

The action is SFA1's: Phi = phi_N + K Phi_ph[K phi_N], K^ = exp(-k^2 ell^2 / 2), one fitted ell. At
ell = 6.978 kAU the total Gaussian width is 9.87 kAU = 0.0478 pc. These are the action's own rows; it has no
screen function, so there is no further term to add.

| row | line | canonical | alt |
|---|---|---|---|
| DR4 seven bins, chi2 | <= 14.067 | 12.404 (p 0.088) | 13.105 (p 0.070) |
| Cassini Q2 / Park | <= 1 | 0.262 | 0.307 |
| Cassini Q2 / Hees | <= 1 | 0.152 | 0.177 |
| Earth / Mars / Saturn | <= 1 | 0.057 / 0.534 / 0.681 | 0.070 / 0.652 / 0.832 |
| pooled estimator, four populations | 1.1614-1.1814 / 1.1917-1.2267 | 1.1631 | 1.2250 |
| pooled estimator, sixteen populations | same | 1.1670 +- 0.0049 | 1.2028 +- 0.0054 |

Why AT THE EDGE: canonical's four-population value is 0.0017 above the band's floor, less than one step (0.0025)
of a single population's fit, and its sixteen-population value is 1.1 standard errors above the floor; alt's chi2
is above 13 and its four-population value is 0.0017 under the band's top. The inner four bins carry 10.4 / 8.9 of
the chi2.

## The window in ell

Canonical holds from the planets' floor up to 6.98 kAU, where the pooled estimator drops out of the band's floor
(7.105 kAU: 1.1594). Alt holds from 6.98 kAU, where its four-population value comes down into the band (6.854 kAU:
1.2287 against a top of 1.2267), to 7.365 kAU, where the sixteen-population value is 1.1930 against a floor of
1.1917. The two windows touch at one grid length. Cassini is never the binding row (0.21 to 0.38 of Park's line);
the planets and the band are.

## The guess

The criteria guessed alt near 6.7 to 7.2 kAU and a common length near 6.6 to 6.9 kAU "if at all", AT THE EDGE. Alt
came out at 6.98 to 7.37 kAU and the common length at 6.98 kAU, AT THE EDGE.

## Controls

KA: the two ends reproduce SFA1's stage 2 rows exactly (max relative difference 0, pooled fits identical). KR:
2.68 GB against 3.5 GB. TWR1's KP, K0b, K2 and ARA6's read checks pass inside the run. Lean: `SFA1_A1.lean` exit 0
(lengths meeting every line: 5 canonical, 4 alt; the common length meets every line on each footing);
`SFA1_A1_MUTATE.lean` exit 1.

## Limits

- Post hoc: nine lengths placed between two coarse points whose rows were known. One common grid length, at the
  edge on both footings, on one draw of sixteen populations. A different draw could close it or widen it.
- The Gaussian is not a second-order local kernel. SFA1's local member Y1 has no window on either footing. A
  p-fold local kernel between them is not graded.
- Non-relativistic only; the relativistic lift is another lane's (SFR1) and is not on record as a result here.
- ell is fitted (0.034 pc is not derived from anything in the framework); the kernel is chosen.
- The pair convention (one body of the pair's total mass) is the record's, not re-derived for the filter.
- Outer globular clusters are a thousand times larger than ell and see the unscreened law; G6 is not graded for
  this action (P4R1: Pal 4's rejection of the unscreened law is NOT ROBUST; RGT1 read the same row against the
  tidal screen).
- DR4's bins fit Newton plus a flat offset (chi2 5.14) better than this row (12.4 / 13.1); the excess may be
  contamination.
- Only G2's rows, the Sun's rows and the SPARC bound are graded for this action. No gate word changes. Which screen
  form B carries is Carl's decision.

## Files

`SFA1_A1_CRITERIA.md`, `sfa1_a1.py`, `sfa1_a1.out|json`, `sfa1_a1_make_lean.py`, `SFA1_A1.lean`,
`SFA1_A1_MUTATE.lean`, `SFA1_A1_lean.out`, `SFA1_A1_MUTATE_lean.out`.
