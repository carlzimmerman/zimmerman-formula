# ZUD1 ADDENDUM A1, FROZEN CRITERIA: LCDM on the paper's 48 low-surface-brightness comparison rows

2026-12-18. Append-only addendum to `FROZEN_CRITERIA.md`, which is not edited. Written and committed alone, before
the addendum's script exists and before any LCDM number on the 48 comparison rows exists.
TEST lane, not blind. Adopts nothing, relabels no lane, moves no gate word (that is Carl's decision). The ZUD1 lane
word (NO VERDICT) is not re-opened by this addendum.
kappa = 1/2 and 5.41 FITTED; not theory closed. Footings canonical / alt, never pooled. Cold dark energy is a
gravitating field component, never a particle; LCDM's component is called LCDM's halo.

## Question

ZUD1 ran LCDM's eight halo combinations on the 112 ultra-diffuse rows only. The paper's 48 comparison rows, faint
gas-rich galaxies that are not ultra-diffuse, were read by the law alone. Two questions are left open by that:

1. Do LCDM's eight combinations read the 48 comparison rows low as well, in the record's recipe (chain P) and in the
   paper's convention (chain Z)?
2. Under LCDM, do the ultra-diffuse rows stand apart from the comparison rows of the same table?

## What was seen before freezing

- All of `RESULT.md`. In particular the law on the 48 (class median, canonical / alt): chain P -0.563 [-0.634, -0.341]
  / -0.600; chain Z +0.122 [-0.076, +0.212] / +0.082. Ultra-diffuse minus comparison rows under the law (post hoc P3):
  chain P -0.065 [-0.335, +0.036], chain Z -0.292 [-0.406, -0.061]. LCDM on the 112 ultra-diffuse rows: chain P
  -0.544 to -0.690, FAILS LOW in all eight; chain Z -0.051 to -0.223, six FAIL LOW and two NO VERDICT.
- Not seen: any LCDM number on the 48 comparison rows, and the law's LCU1-graded word on them (ZUD1 reported only
  the bootstrap class medians).

## Rows

The 48 low-surface-brightness rows of the same pinned table (sha256 in `zud1_table.py`). No new download. The K4
filter of the graded run applies (a match with a Leisman source is dropped and reported; ZUD1 found none among the
160 rows). Floor: 30 graded rows in a chain, else that chain is NOT EVALUABLE.

## Chains, models, statistic (nothing new is defined)

- Chains P and Z exactly as frozen, built by ZUD1's own `build`, executed from `zud1.py` unedited up to its main block.
- LCDM: LCU1's `run_lcdm`, its eight combinations in ZUD1's order (R1 to R4, each with NFW then DC14), seeds 100 + i
  as in ZUD1, its graded statistic and its word rule (FAILS LOW: p_low < 0.00135 and median < -0.10; FAILS HIGH:
  p_low > 0.99865 and median > +0.10; FITS: 0.025 <= p_low <= 0.975; else NO VERDICT). LCDM class word per chain:
  the common word of the eight, else NO VERDICT.
- Form B on the same rows by the same graded statistic: LCU1's `run_law`, seed 11 as in ZUD1, each footing, with the
  twins Newton and MOND at 1.2e-10.

## Words of the addendum, per chain

- **SHARED LOW**: form B reads FAILS LOW on both footings and the LCDM class word is FAILS LOW.
- **NEITHER FAILS**: no form B footing and no LCDM combination reads FAILS LOW or FAILS HIGH.
- **SPLIT**: anything else. The side that fails, and in how many of the eight combinations, is stated.
- **NOT EVALUABLE**: under 30 graded rows, a control below fails, or the mutated twin does not bite.

## Class contrast under LCDM (question 2)

For each chain and each of the eight combinations: the class median of the LCDM residual on the ultra-diffuse rows
minus that on the comparison rows, with a 95 % interval from the procedure of ZUD1's `boot_diff` (4000 resamples of
both samples, each row with its own frozen error, seed 21) applied to the LCDM residuals. DISTINCT if the interval
excludes zero, else NOT DISTINCT. Reported per chain as a count out of eight. The law's own contrast is P3 above and
is not re-graded.

## Controls (all must pass)

- KA1. The executed machinery reproduces `zud1.json`: all sixteen LCDM class medians on the ultra-diffuse rows
  (eight combinations, chains P and Z) to 1e-9.
- KA2. The law's class medians on the 48 in chains P and Z, both footings, reproduce `zud1.json` to 1e-12.
- KA3. The array form of the contrast procedure reproduces `zud1.json`'s P3 (difference and both ends of the
  interval, both chains, both footings) to 1e-9.
- KA4. One comparison row by hand in SI, independent arithmetic, Newton residual in chain P: equals the module to
  1e-6 dex.
- KA5. Planted skies on the 48, chain P, combination R1 + NFW, 100 skies. Planted LCDM: each row's speed from one
  halo draw of that combination, random orientation (cos i uniform), the row's own width error, read with the chain's
  fixed tilt. It must read FAILS LOW in at most 5 % of skies, with the median of the class medians within 0.10 of
  zero. Planted Newton, same procedure: FAILS LOW in at least 95 % of skies. The grader sees a low in 48 rows when
  there is one and not otherwise.
- MUTATE (separate output files): LCDM with the halo mass set to zero equals Newton on every comparison row to
  1e-12 in both chains, and the R1 + NFW class median in chain P moves by more than 0.10 dex.

## Reported, no word

- LCDM class medians on the comparison rows by survey (19 FASHI rows, 29 ALFALFA rows), each combination and chain.
  Reason, stated before the run: AVAILABILITY A-4. All 19 FASHI comparison rows carry an r magnitude identical to
  the g magnitude, so their stellar masses may be unreliable, and combinations R1 to R3 take the halo mass from the
  stellar mass. R4 takes it from the HI mass and is the cross-check.
- Ranges of the comparison rows against the ultra-diffuse rows: baryonic mass, W50, outer radius.
- Share of rows low and high by two of their own errors under LCDM R1 + NFW.

## What each outcome means (stated in advance)

- Chain P SHARED LOW: in the record's recipe LCDM misses the ordinary faint rows as it misses the ultra-diffuse
  rows. The record's recipe then reads this whole table low under both models, and its low is not specific to the
  ultra-diffuse class under either.
- Chain P, form B FAILS LOW and LCDM does not: on the comparison rows the record's recipe separates the two,
  against the law.
- Chain P, LCDM FAILS LOW and form B does not: the reverse. (Not expected, since the law's median there is -0.56.)
- Chain Z NEITHER FAILS with the contrast DISTINCT in most combinations: in the paper's convention both models hold
  on ordinary faint rows and the ultra-diffuse class stands apart under both.
- Chain Z, one side reads FAILS HIGH: in the paper's convention that side over-shoots on ordinary faint rows; the
  convention that shrinks the ultra-diffuse low then costs that side elsewhere in the same table.

## Stated limits

48 rows, single-dish widths, optical sizes and shapes, the paper's own stellar masses; 19 of the 48 carry the A-4
oddity. The contrast interval resamples rows with their frozen errors and does not redraw halos. Nothing here can
say the data favour the framework.
